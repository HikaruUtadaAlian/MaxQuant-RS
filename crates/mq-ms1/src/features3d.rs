use mq_core::chem::{mz_to_neutral_mass, ISOTOPE_DIFF, MASS_PROTON};
use mq_io::{MsLevel, MsScan, RawRun};
use rayon::prelude::*;

use crate::deisotope::{best_unused_fitting_mass, sulphur_shift_tolerance};
use crate::error::Ms1Error;

const DEFAULT_MS1_PPM_TOL: f64 = 7.0;
const REFINEMENT_PPM_TOL: f64 = 10.0;
const SECOND_PEPTIDE_MIN_DIFF_PPM: f64 = 15.0;
const DEFAULT_ISOLATION_HALF_WINDOW_TH: f64 = 0.7;
const RT_FEATURE_PAD_MIN: f64 = 0.3;
const MAX_MS1_CHARGE: u8 = 6;
const MAX_MS1_ISOTOPES: usize = 12;

/// Detected 3D LC-MS elution feature (monoisotopic isotope envelope linked across consecutive MS1 scans).
#[derive(Clone, Debug, PartialEq)]
pub struct Ms1Feature {
    pub id: u32,
    pub monoisotopic_mz: f64,
    pub neutral_mass: f64,
    pub charge: u8,
    pub rt_apex_min: f64,
    pub rt_start_min: f64,
    pub rt_end_min: f64,
    pub intensity_sum: f64,
    pub intensity_apex: f64,
    pub n_isotopes: u8,
}

/// Collection of 3D MS1 features for a single LC-MS run, sorted ascending by `monoisotopic_mz`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ms1FeatureMap {
    pub features: Vec<Ms1Feature>,
}

impl Ms1FeatureMap {
    /// Returns the subslice of features with `monoisotopic_mz` in `[min_mz, max_mz]` in `O(log F)`.
    pub fn query_mz_range(&self, min_mz: f64, max_mz: f64) -> &[Ms1Feature] {
        if self.features.is_empty() || !min_mz.is_finite() || !max_mz.is_finite() || min_mz > max_mz
        {
            return &[];
        }
        let lo = self
            .features
            .partition_point(|f| f.monoisotopic_mz < min_mz);
        let hi = self
            .features
            .partition_point(|f| f.monoisotopic_mz <= max_mz);
        if lo <= hi && hi <= self.features.len() {
            &self.features[lo..hi]
        } else {
            &[]
        }
    }

    /// Finds the best matching 3D `Ms1Feature` within `±ppm_tol` and `[rt_start - rt_pad_min, rt_end + rt_pad_min]`.
    pub fn find_best_feature(
        &self,
        target_mz: f64,
        charge: Option<u8>,
        rt_min: f64,
        ppm_tol: f64,
        rt_pad_min: f64,
    ) -> Option<&Ms1Feature> {
        if !(target_mz.is_finite() && target_mz > 0.0 && ppm_tol.is_finite() && ppm_tol >= 0.0) {
            return None;
        }
        let dm = target_mz * ppm_tol * 1e-6;
        let candidates = self.query_mz_range(target_mz - dm, target_mz + dm);

        candidates
            .iter()
            .filter(|f| {
                let charge_ok = charge.is_none_or(|z| z == 0 || f.charge == z);
                let rt_ok = !rt_min.is_finite()
                    || (rt_min >= f.rt_start_min - rt_pad_min
                        && rt_min <= f.rt_end_min + rt_pad_min);
                let ppm_ok = ((f.monoisotopic_mz - target_mz).abs() / target_mz) * 1e6 <= ppm_tol;
                charge_ok && rt_ok && ppm_ok
            })
            .min_by(|a, b| {
                let da = (a.monoisotopic_mz - target_mz).abs();
                let db = (b.monoisotopic_mz - target_mz).abs();
                da.total_cmp(&db)
                    .then_with(|| {
                        let rta = (a.rt_apex_min - rt_min).abs();
                        let rtb = (b.rt_apex_min - rt_min).abs();
                        rta.total_cmp(&rtb)
                    })
                    .then_with(|| b.intensity_sum.total_cmp(&a.intensity_sum))
            })
    }

    /// Matches an MS2 scan's trigger `target_mz` against co-eluting 3D `Ms1Feature`s within `±ppm_tol`
    /// using a strict 3-tier hierarchy:
    /// 1. Direct `M+0` monoisotopic match (`m = 0`) with matching `known_charge` (never overridden by neighbor `M+1`!).
    /// 2. `M+1 .. M+3` C13 trigger back-stepping with matching `known_charge` (only if `target_mz` was not already
    ///    back-stepped below `isolation_window` center by the vendor header).
    /// 3. Multi-scan `>= 3`-isotope `z >= 2` peptide feature rescue when Xcalibur mis-assigned precursor charge.
    pub fn find_best_precursor_feature_with_isotopes(
        &self,
        target_mz: f64,
        known_charge: Option<u8>,
        rt_min: f64,
        isolation_window: Option<(f64, f64)>,
        ppm_tol: f64,
        rt_pad_min: f64,
    ) -> Option<&Ms1Feature> {
        if !(target_mz.is_finite() && target_mz > 0.0 && ppm_tol.is_finite() && ppm_tol >= 0.0) {
            return None;
        }
        let known_z = known_charge.filter(|&z| z > 0);

        // Tier 1: Exact M+0 monoisotopic match at known charge (or any charge if precursor charge is unknown)
        if let Some(m0_hit) =
            self.find_best_feature(target_mz, known_z, rt_min, ppm_tol, rt_pad_min)
        {
            return Some(m0_hit);
        }

        let already_backstepped = isolation_window.is_some_and(|(a, b)| {
            a.is_finite() && b.is_finite() && (0.5 * (a + b) - target_mz) > 0.15
        });
        if already_backstepped {
            return None;
        }

        let dm = target_mz * ppm_tol * 1e-6;
        let min_mono = (target_mz - 3.0 * ISOTOPE_DIFF - dm).max(0.0);
        let candidates = self.query_mz_range(min_mono, target_mz + dm);

        // Tier 2: M+1..M+3 C13 back-stepping preserving known charge (or any charge if unknown)
        let mut best_t2: Option<&Ms1Feature> = None;
        let mut best_t2_w = f64::NEG_INFINITY;
        for f in candidates {
            if let Some(sz) = known_z {
                if f.charge != sz {
                    continue;
                }
            }
            let rt_ok = !rt_min.is_finite()
                || (rt_min >= f.rt_start_min - rt_pad_min && rt_min <= f.rt_end_min + rt_pad_min);
            if !rt_ok || f.charge == 0 || f.n_isotopes < 2 {
                continue;
            }
            let max_iso = f.n_isotopes.saturating_sub(1).min(3);
            let step = ISOTOPE_DIFF / f64::from(f.charge);
            for m in 1..=max_iso {
                let iso_mz = f.monoisotopic_mz + f64::from(m) * step;
                let ppm_err = ((iso_mz - target_mz).abs() / target_mz) * 1e6;
                if ppm_err <= ppm_tol {
                    let w = f.intensity_sum.max(1.0)
                        / ((1.0 + 0.35 * f64::from(m)) * (1.0 + 0.20 * ppm_err));
                    if w > best_t2_w {
                        best_t2_w = w;
                        best_t2 = Some(f);
                    }
                }
            }
        }
        if best_t2.is_some() {
            return best_t2;
        }

        // Tier 3: Rescue off-by-one (±1) mis-assigned Xcalibur charge only via genuine multi-scan >=3-isotope z>=2 peptide hills
        if let Some(sz) = known_z {
            let mut best_t3: Option<&Ms1Feature> = None;
            let mut best_t3_w = f64::NEG_INFINITY;
            for f in candidates {
                if f.charge < 2
                    || f.n_isotopes < 3
                    || f.rt_end_min <= f.rt_start_min
                    || (i16::from(f.charge) - i16::from(sz)).abs() != 1
                {
                    continue;
                }
                let rt_ok = !rt_min.is_finite()
                    || (rt_min >= f.rt_start_min - rt_pad_min
                        && rt_min <= f.rt_end_min + rt_pad_min);
                if !rt_ok {
                    continue;
                }
                let max_iso = f.n_isotopes.saturating_sub(1).min(2);
                let step = ISOTOPE_DIFF / f64::from(f.charge);
                for m in 0..=max_iso {
                    let iso_mz = f.monoisotopic_mz + f64::from(m) * step;
                    let ppm_err = ((iso_mz - target_mz).abs() / target_mz) * 1e6;
                    if ppm_err <= ppm_tol {
                        let w = f.intensity_sum.max(1.0)
                            / ((1.0 + 0.35 * f64::from(m)) * (1.0 + 0.20 * ppm_err));
                        if w > best_t3_w {
                            best_t3_w = w;
                            best_t3 = Some(f);
                        }
                    }
                }
            }
            return best_t3;
        }

        None
    }

    /// Refines an MS2 scan's primary precursor `(monoisotopic_mz, charge, intensity_sum)` and
    /// discovers co-isolated Second-Peptide candidate `(monoisotopic_mz, charge, intensity_sum)` features
    /// inside `scan.isolation_window` (default `±0.7 Th` around `scan.precursor_mz`).
    pub fn refine_and_find_second_peptides(
        &self,
        scan: &MsScan,
        primary_matched_mz: Option<f64>,
    ) -> (Option<PrecursorCandidate>, Vec<PrecursorCandidate>) {
        let Some(raw_prec_mz) = scan.precursor_mz.filter(|m| m.is_finite() && *m > 0.0) else {
            return (None, Vec::new());
        };

        let known_z = scan.precursor_charge.filter(|&z| z > 0);
        let best_primary = self.find_best_precursor_feature_with_isotopes(
            raw_prec_mz,
            known_z,
            scan.rt_min,
            scan.isolation_window,
            REFINEMENT_PPM_TOL,
            RT_FEATURE_PAD_MIN,
        );
        let refined = best_primary.map(|f| (f.monoisotopic_mz, f.charge, f.intensity_sum));

        // 2. Co-isolated Second-Peptide discovery within isolation_window (default ±0.7 Th)
        let (iso_lo, iso_hi) = match scan.isolation_window {
            Some((a, b)) if a.is_finite() && b.is_finite() => (a.min(b), a.max(b)),
            _ => (
                raw_prec_mz - DEFAULT_ISOLATION_HALF_WINDOW_TH,
                raw_prec_mz + DEFAULT_ISOLATION_HALF_WINDOW_TH,
            ),
        };

        let ref_primary_mz = primary_matched_mz
            .filter(|m| m.is_finite() && *m > 0.0)
            .or_else(|| refined.map(|(m, _, _)| m))
            .unwrap_or(raw_prec_mz);

        let mut primary_charges: [u8; 3] = [0, 0, 0];
        let mut n_pcharges = 0_usize;
        if let Some(pf) = best_primary {
            primary_charges[n_pcharges] = pf.charge;
            n_pcharges += 1;
        }
        if let Some(sz) = scan.precursor_charge.filter(|&z| z > 0) {
            if !primary_charges[..n_pcharges].contains(&sz) {
                primary_charges[n_pcharges] = sz;
                n_pcharges += 1;
            }
        }
        if let Some(pmz) = primary_matched_mz.filter(|m| m.is_finite() && *m > 0.0) {
            if let Some(mf) = self.find_best_feature(
                pmz,
                None,
                scan.rt_min,
                SECOND_PEPTIDE_MIN_DIFF_PPM,
                RT_FEATURE_PAD_MIN,
            ) {
                if n_pcharges < primary_charges.len()
                    && !primary_charges[..n_pcharges].contains(&mf.charge)
                {
                    primary_charges[n_pcharges] = mf.charge;
                    n_pcharges += 1;
                }
            }
        }
        let known_pcharges = &primary_charges[..n_pcharges];

        let mut second_peptides: Vec<(f64, u8, f64)> = Vec::new();
        for f in self.query_mz_range(iso_lo, iso_hi) {
            // Require either multi-scan 3D elution profile or >=3-isotope 2D envelope
            if f.rt_end_min <= f.rt_start_min && f.n_isotopes < 3 {
                continue;
            }
            if scan.rt_min.is_finite()
                && !(scan.rt_min >= f.rt_start_min - RT_FEATURE_PAD_MIN
                    && scan.rt_min <= f.rt_end_min + RT_FEATURE_PAD_MIN)
            {
                continue;
            }
            if best_primary.is_some_and(|pf| pf.id == f.id) {
                continue;
            }
            let diff_ppm = ((f.monoisotopic_mz - ref_primary_mz).abs() / ref_primary_mz) * 1e6;
            if diff_ppm <= SECOND_PEPTIDE_MIN_DIFF_PPM {
                continue;
            }

            // Exclude C13 isotopologues (M-2 .. M+4) relative to primary precursor
            let is_c13 = (-2..=4_i8).filter(|&k| k != 0).any(|k| {
                let matches_charge_c13 = |z: u8| -> bool {
                    if z == 0 {
                        return false;
                    }
                    let iso_mz = ref_primary_mz + f64::from(k) * (ISOTOPE_DIFF / f64::from(z));
                    let tol = (iso_mz * SECOND_PEPTIDE_MIN_DIFF_PPM * 1e-6)
                        .max(sulphur_shift_tolerance(z));
                    (f.monoisotopic_mz - iso_mz).abs() <= tol
                };
                matches_charge_c13(f.charge)
                    || known_pcharges.iter().copied().any(matches_charge_c13)
            });
            if is_c13 {
                continue;
            }

            second_peptides.push((f.monoisotopic_mz, f.charge, f.intensity_sum));
        }

        second_peptides.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| a.0.total_cmp(&b.0)));
        second_peptides.truncate(3);

        (refined, second_peptides)
    }
}

#[derive(Copy, Clone, Debug)]
struct ScanEnvelope {
    mono_mz: f64,
    charge: u8,
    intensity_sum: f64,
    n_isotopes: u8,
}

#[derive(Clone, Debug)]
struct ActiveHill {
    charge: u8,
    weighted_mz_num: f64,
    intensity_sum: f64,
    current_mz: f64,
    rt_start_min: f64,
    rt_end_min: f64,
    rt_apex_min: f64,
    intensity_apex: f64,
    max_n_isotopes: u8,
    n_scans: u32,
    last_ms1_ord: usize,
}

impl ActiveHill {
    fn new(env: ScanEnvelope, rt_min: f64, ms1_ord: usize) -> Self {
        Self {
            charge: env.charge,
            weighted_mz_num: env.mono_mz * env.intensity_sum,
            intensity_sum: env.intensity_sum,
            current_mz: env.mono_mz,
            rt_start_min: rt_min,
            rt_end_min: rt_min,
            rt_apex_min: rt_min,
            intensity_apex: env.intensity_sum,
            max_n_isotopes: env.n_isotopes,
            n_scans: 1,
            last_ms1_ord: ms1_ord,
        }
    }

    fn push(&mut self, env: ScanEnvelope, rt_min: f64, ms1_ord: usize) {
        self.weighted_mz_num += env.mono_mz * env.intensity_sum;
        self.intensity_sum += env.intensity_sum;
        if self.intensity_sum > 0.0 {
            self.current_mz = self.weighted_mz_num / self.intensity_sum;
        }
        self.rt_end_min = rt_min;
        if env.intensity_sum > self.intensity_apex {
            self.intensity_apex = env.intensity_sum;
            self.rt_apex_min = rt_min;
        }
        self.max_n_isotopes = self.max_n_isotopes.max(env.n_isotopes);
        self.n_scans += 1;
        self.last_ms1_ord = ms1_ord;
    }
}

/// Fallible validated 3D MS1 feature detector.
pub fn try_detect_ms1_features_3d(run: &RawRun, ppm_tol: f64) -> Result<Ms1FeatureMap, Ms1Error> {
    if !(ppm_tol.is_finite() && ppm_tol > 0.0) {
        return Err(Ms1Error::InvalidTolerance(ppm_tol));
    }
    for scan in &run.scans {
        if scan.ms_level == MsLevel::Ms1 && scan.mzs.len() != scan.intensities.len() {
            return Err(Ms1Error::PeakLengthMismatch {
                scan: scan.scan_number,
                mzs_len: scan.mzs.len(),
                intensities_len: scan.intensities.len(),
            });
        }
    }
    Ok(detect_ms1_features_3d(run, ppm_tol))
}

/// Detects 3D MS1 features in parallel across `rayon` (`z = 1..=6`, `float32` sulfur-shift tolerance,
/// and multi-scan RT hill linking allowing 1 missed MS1 scan gap).
pub fn detect_ms1_features_3d(run: &RawRun, ppm_tol: f64) -> Ms1FeatureMap {
    let eff_ppm = if ppm_tol.is_finite() && ppm_tol > 0.0 {
        ppm_tol
    } else {
        DEFAULT_MS1_PPM_TOL
    };

    let mut ms1_scans: Vec<&MsScan> = run
        .scans
        .iter()
        .filter(|s| s.ms_level == MsLevel::Ms1)
        .collect();
    if ms1_scans.is_empty() {
        return Ms1FeatureMap::default();
    }
    ms1_scans.sort_by(|a, b| {
        a.rt_min
            .total_cmp(&b.rt_min)
            .then_with(|| a.scan_number.cmp(&b.scan_number))
    });

    // 1. Intra-file rayon parallel MS1 scan deisotoping across z = 1..=6
    let per_scan: Vec<(f64, Vec<ScanEnvelope>)> = ms1_scans
        .par_iter()
        .map(|scan| (scan.rt_min, deisotope_ms1_scan(scan, eff_ppm)))
        .collect();

    let min_scans_required = if per_scan.len() >= 2 { 2_u32 } else { 1_u32 };

    // 2. Link consecutive MS1 deisotoped monoisotopic peaks across retention time (allowing 1 missed MS1 scan gap)
    let mut active_by_charge: [Vec<ActiveHill>; (MAX_MS1_CHARGE as usize) + 1] =
        std::array::from_fn(|_| Vec::new());
    let mut finished: Vec<ActiveHill> = Vec::new();
    let mut by_z_buf: [Vec<ScanEnvelope>; (MAX_MS1_CHARGE as usize) + 1] =
        std::array::from_fn(|_| Vec::new());

    for (ms1_ord, (rt_min, envelopes)) in per_scan.into_iter().enumerate() {
        // Retire active hills with > 1 missed MS1 scan gap (ms1_ord - last_ms1_ord > 2)
        for tracks in &mut active_by_charge[1..] {
            let mut write_idx = 0_usize;
            for read_idx in 0..tracks.len() {
                if ms1_ord - tracks[read_idx].last_ms1_ord > 2 {
                    finished.push(tracks[read_idx].clone());
                } else {
                    if write_idx != read_idx {
                        tracks.swap(write_idx, read_idx);
                    }
                    write_idx += 1;
                }
            }
            tracks.truncate(write_idx);
        }

        for z_vec in &mut by_z_buf[1..] {
            z_vec.clear();
        }
        for env in envelopes {
            let z_idx = usize::from(env.charge);
            if (1..=usize::from(MAX_MS1_CHARGE)).contains(&z_idx) {
                by_z_buf[z_idx].push(env);
            }
        }

        for z_idx in 1..=usize::from(MAX_MS1_CHARGE) {
            let z_envs = &mut by_z_buf[z_idx];
            if z_envs.is_empty() {
                continue;
            }
            // Match stronger envelopes first so dominant hills never lose a shared boundary to noise
            z_envs.sort_by(|a, b| {
                b.intensity_sum
                    .total_cmp(&a.intensity_sum)
                    .then_with(|| a.mono_mz.total_cmp(&b.mono_mz))
            });

            let tracks = &mut active_by_charge[z_idx];
            let existing_len = tracks.len();

            for &env in z_envs.iter() {
                let search_margin = env.mono_mz * eff_ppm * 1.05 * 1e-6;
                let lo = tracks[..existing_len]
                    .partition_point(|t| t.current_mz < env.mono_mz - search_margin);

                let mut best_track_idx = None;
                let mut best_abs_diff = f64::INFINITY;

                for (t_idx, track) in tracks[..existing_len].iter().enumerate().skip(lo) {
                    if track.current_mz > env.mono_mz + search_margin {
                        break;
                    }
                    if track.last_ms1_ord == ms1_ord {
                        continue;
                    }
                    let tol_da = track.current_mz * eff_ppm * 1e-6;
                    let diff = (env.mono_mz - track.current_mz).abs();
                    if diff <= tol_da && diff < best_abs_diff {
                        best_abs_diff = diff;
                        best_track_idx = Some(t_idx);
                    }
                }

                if let Some(t_idx) = best_track_idx {
                    tracks[t_idx].push(env, rt_min, ms1_ord);
                } else {
                    tracks.push(ActiveHill::new(env, rt_min, ms1_ord));
                }
            }

            tracks.sort_by(|a, b| a.current_mz.total_cmp(&b.current_mz));
        }
    }

    for tracks in &mut active_by_charge[1..] {
        finished.append(tracks);
    }

    let mut features: Vec<Ms1Feature> = finished
        .into_iter()
        .filter(|h| {
            (h.n_scans >= min_scans_required || h.max_n_isotopes >= 3) && h.intensity_sum > 0.0
        })
        .map(|h| {
            let mono_mz = h.weighted_mz_num / h.intensity_sum;
            Ms1Feature {
                id: 0,
                monoisotopic_mz: mono_mz,
                neutral_mass: mz_to_neutral_mass(mono_mz, h.charge),
                charge: h.charge,
                rt_apex_min: h.rt_apex_min,
                rt_start_min: h.rt_start_min,
                rt_end_min: h.rt_end_min,
                intensity_sum: h.intensity_sum,
                intensity_apex: h.intensity_apex,
                n_isotopes: h.max_n_isotopes,
            }
        })
        .collect();

    features.sort_by(|a, b| {
        a.monoisotopic_mz
            .total_cmp(&b.monoisotopic_mz)
            .then_with(|| a.rt_apex_min.total_cmp(&b.rt_apex_min))
            .then_with(|| a.charge.cmp(&b.charge))
    });

    for (idx, feat) in features.iter_mut().enumerate() {
        feat.id = idx as u32;
    }

    Ms1FeatureMap { features }
}

/// `(monoisotopic_mz, charge, intensity_sum)` precursor tuple returned by 3D MS1 refinement.
pub type PrecursorCandidate = (f64, u8, f64);

struct Ms1PeakView<'a> {
    mzs: &'a [f64],
    ints: &'a [f32],
    errors: &'a [f64],
    global_max_err: f64,
}

fn trace_ms1_chain(
    view: &Ms1PeakView<'_>,
    used: &[bool],
    m0_idx: usize,
    z: u8,
    chain: &mut Vec<usize>,
) -> Option<(f64, f64)> {
    let mzs = view.mzs;
    let ints = view.ints;
    let errors = view.errors;
    let global_max_err = view.global_max_err;
    if used[m0_idx] {
        return None;
    }
    let int0 = f64::from(ints[m0_idx]);
    let approx_neutral = (mzs[m0_idx] - MASS_PROTON).max(80.0) * f64::from(z);
    let lambda = (approx_neutral * 0.00054).clamp(0.04, 3.5);

    let min_m1 = if z >= 3 {
        (0.18 * lambda).clamp(0.08, 0.25)
    } else if z == 2 {
        (0.15 * lambda).clamp(0.04, 0.15)
    } else {
        0.02
    };
    let max_m1 = (2.6 * lambda).max(1.4);

    let m1_idx = best_unused_fitting_mass(mzs, errors, used, m0_idx, z, global_max_err)?;
    let int1 = f64::from(ints[m1_idx]);
    if !(int1 >= min_m1 * int0 && int1 <= max_m1 * int0) {
        return None;
    }

    chain.clear();
    chain.push(m0_idx);
    chain.push(m1_idx);

    let mut curr_idx = m1_idx;
    let mut prev_int = int1;
    let mut max_int = int0.max(int1);

    while chain.len() < MAX_MS1_ISOTOPES {
        let Some(next_idx) =
            best_unused_fitting_mass(mzs, errors, used, curr_idx, z, global_max_err)
        else {
            break;
        };
        let next_int = f64::from(ints[next_idx]);
        let step_k = chain.len(); // 2 for M1->M2, 3 for M2->M3, ...
        let allowed_upper = if step_k == 2 {
            (1.1 * lambda).max(1.0) * prev_int
        } else {
            prev_int
        };
        if next_int <= allowed_upper && next_int >= 0.01 * max_int {
            chain.push(next_idx);
            curr_idx = next_idx;
            prev_int = next_int;
            max_int = max_int.max(next_int);
        } else {
            break;
        }
    }

    let min_isotopes = if z >= 4 { 3_usize } else { 2_usize };
    if chain.len() < min_isotopes {
        return None;
    }

    // Compute Poisson averagine envelope cosine similarity & total intensity
    let mut dot = 0.0_f64;
    let mut norm_obs_sq = 0.0_f64;
    let mut norm_theo_sq = 0.0_f64;
    let mut theo_k = 1.0_f64;
    let mut sum_intensity = 0.0_f64;

    for (k, &idx) in chain.iter().enumerate() {
        if k > 0 {
            theo_k *= lambda / (k as f64);
        }
        let obs_k = f64::from(ints[idx]);
        sum_intensity += obs_k;
        dot += obs_k * theo_k;
        norm_obs_sq += obs_k * obs_k;
        norm_theo_sq += theo_k * theo_k;
    }

    let denom = (norm_obs_sq * norm_theo_sq).sqrt();
    if denom <= 0.0 {
        return None;
    }
    let cos_sim = dot / denom;
    if cos_sim < 0.72 {
        return None;
    }

    let score = sum_intensity * cos_sim.powi(4);
    Some((sum_intensity, score))
}

fn deisotope_ms1_scan(scan: &MsScan, ppm_tol: f64) -> Vec<ScanEnvelope> {
    let len = scan.mzs.len().min(scan.intensities.len());
    if len < 2 {
        return Vec::new();
    }

    let mut peaks: Vec<(f64, f32)> = Vec::with_capacity(len);
    for i in 0..len {
        let mz = scan.mzs[i];
        let intensity = scan.intensities[i];
        if mz.is_finite() && mz > 0.0 && intensity.is_finite() && intensity > 0.0 {
            peaks.push((mz, intensity));
        }
    }
    if peaks.len() < 2 {
        return Vec::new();
    }
    if !peaks.windows(2).all(|w| w[0].0 <= w[1].0) {
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    let n = peaks.len();
    let mzs: Vec<f64> = peaks.iter().map(|p| p.0).collect();
    let ints: Vec<f32> = peaks.iter().map(|p| p.1).collect();
    let errors: Vec<f64> = mzs.iter().map(|&m| m * ppm_tol * 1e-6).collect();
    let global_max_err = errors.last().copied().unwrap_or(0.0);

    let view = Ms1PeakView {
        mzs: &mzs,
        ints: &ints,
        errors: &errors,
        global_max_err,
    };
    let no_used = vec![false; n];
    let mut chain = Vec::with_capacity(MAX_MS1_ISOTOPES);
    let mut candidates: Vec<(f64, usize, u8, usize)> = Vec::new();

    for z in (1..=MAX_MS1_CHARGE).rev() {
        for m0_idx in 0..n {
            if let Some((_sum_int, score)) = trace_ms1_chain(&view, &no_used, m0_idx, z, &mut chain)
            {
                candidates.push((score, chain.len(), z, m0_idx));
            }
        }
    }

    // Rank highest-scoring / longest / higher-charge / lowest-m0 envelopes first
    candidates.sort_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then_with(|| b.1.cmp(&a.1))
            .then_with(|| b.2.cmp(&a.2))
            .then_with(|| a.3.cmp(&b.3))
    });

    let mut used = vec![false; n];
    let mut envelopes = Vec::new();

    for &(_seed_score, _seed_len, z, m0_idx) in &candidates {
        if used[m0_idx] {
            continue;
        }
        let Some((sum_intensity, _live_score)) =
            trace_ms1_chain(&view, &used, m0_idx, z, &mut chain)
        else {
            continue;
        };

        for &idx in &chain {
            used[idx] = true;
        }

        envelopes.push(ScanEnvelope {
            mono_mz: mzs[m0_idx],
            charge: z,
            intensity_sum: sum_intensity,
            n_isotopes: (chain.len().min(usize::from(u8::MAX))) as u8,
        });
    }

    envelopes
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::chem::{mz_to_neutral_mass, ISOTOPE_DIFF};
    use mq_core::ScanNumber;
    use mq_io::{FragMethod, MassAnalyzer, MsLevel};

    #[test]
    fn detect_ms1_features_3d_links_hills_across_1_scan_gap_refines_precursor_and_finds_second_peptides(
    ) {
        let mut scans = Vec::new();
        let mut scan_no = 1_u32;

        // Early non-coeluting Feature D at RT 5.0..=5.3
        for k in 0..4_u32 {
            let rt = 5.0 + f64::from(k) * 0.1;
            let amp = 8_000.0_f32;
            let m0 = 500.5500_f64;
            let step_z2 = ISOTOPE_DIFF / 2.0;
            scans.push(MsScan {
                scan_number: ScanNumber(scan_no),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m0 + step_z2, m0 + 2.0 * step_z2],
                intensities: vec![amp, amp * 0.55, amp * 0.16],
                ..MsScan::default()
            });
            scan_no += 1;
        }

        // Main LC window RT 10.0..=10.8
        let mut expected_sum_a = 0.0_f64;
        let mut expected_apex_a = 0.0_f64;
        for k in 0..=8_u32 {
            let rt = 10.0 + f64::from(k) * 0.1;
            let mut pairs: Vec<(f64, f32)> = Vec::new();

            // Feature A (z = 2, mono = 500.2500), dropped in k == 3 (1 missed MS1 scan!)
            if k != 3 {
                let dt = (rt - 10.4) / 0.22;
                let base_a = (40_000.0 * (-0.5 * dt * dt).exp()) as f32;
                let jitter = if k.is_multiple_of(2) { 0.0004 } else { -0.0004 };
                let m0 = 500.2500 + jitter;
                let step = ISOTOPE_DIFF / 2.0;
                let i0 = base_a;
                let i1 = base_a * 0.54;
                let i2 = base_a * 0.15;
                let env_sum = f64::from(i0) + f64::from(i1) + f64::from(i2);
                expected_sum_a += env_sum;
                expected_apex_a = expected_apex_a.max(env_sum);
                pairs.push((m0, i0));
                pairs.push((m0 + step, i1));
                pairs.push((m0 + 2.0 * step, i2));
            }

            // Feature B (z = 3, mono = 500.6200) across k = 1..=7
            if (1..=7).contains(&k) {
                let dt = (rt - 10.5) / 0.20;
                let base_b = (18_000.0 * (-0.5 * dt * dt).exp()) as f32;
                let m0 = 500.6200;
                let step = ISOTOPE_DIFF / 3.0;
                pairs.push((m0, base_b));
                pairs.push((m0 + step, base_b * 0.82));
                pairs.push((m0 + 2.0 * step, base_b * 0.34));
            }

            // Feature C (z = 4, mono = 715.3600) across k = 2..=6
            if (2..=6).contains(&k) {
                let base_c = 15_000.0_f32;
                let m0 = 715.3600;
                let step = ISOTOPE_DIFF / 4.0;
                pairs.push((m0, base_c));
                pairs.push((m0 + step, base_c * 1.25));
                pairs.push((m0 + 2.0 * step, base_c * 0.78));
                pairs.push((m0 + 3.0 * step, base_c * 0.31));
            }

            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            scans.push(MsScan {
                scan_number: ScanNumber(scan_no),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: pairs.iter().map(|p| p.0).collect(),
                intensities: pairs.iter().map(|p| p.1).collect(),
                ..MsScan::default()
            });
            scan_no += 1;
        }

        let ms2_scan = MsScan {
            scan_number: ScanNumber(scan_no),
            ms_level: MsLevel::Ms2,
            rt_min: 10.42,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(500.2524), // +4.8 ppm from Feature A (500.2500)
            precursor_charge: None,
            precursor_intensity: 10_000.0,
            isolation_window: None, // defaults to ±0.7 Th -> [499.5524, 500.9524]
            inv_k0: None,
            mzs: vec![175.1190, 350.2100],
            intensities: vec![5_000.0, 8_000.0],
        };
        scans.push(ms2_scan.clone());

        let run = RawRun {
            name: "test_3d_run".to_string(),
            scans,
        };

        let fmap = detect_ms1_features_3d(&run, 7.0);
        assert_eq!(fmap.features.len(), 4);
        assert!(fmap
            .features
            .windows(2)
            .all(|w| w[0].monoisotopic_mz <= w[1].monoisotopic_mz));

        let feat_a = fmap
            .features
            .iter()
            .find(|f| (f.monoisotopic_mz - 500.2500).abs() < 0.002 && f.rt_apex_min > 9.0)
            .expect("Feature A detected");
        assert_eq!(feat_a.charge, 2);
        assert!((feat_a.monoisotopic_mz - 500.2500).abs() < 0.0005);
        assert!((feat_a.neutral_mass - mz_to_neutral_mass(feat_a.monoisotopic_mz, 2)).abs() < 1e-9);
        assert!((feat_a.rt_start_min - 10.0).abs() < 1e-6);
        assert!((feat_a.rt_end_min - 10.8).abs() < 1e-6);
        assert!((feat_a.rt_apex_min - 10.4).abs() < 1e-6);
        assert!((feat_a.intensity_sum - expected_sum_a).abs() / expected_sum_a < 1e-5);
        assert!((feat_a.intensity_apex - expected_apex_a).abs() / expected_apex_a < 1e-5);
        assert_eq!(feat_a.n_isotopes, 3);

        // Inject a synthetic spurious C13 M+1 feature at 500.2500 + ISOTOPE_DIFF/2 to prove C13 rejection
        let mut fmap_with_c13 = fmap.clone();
        fmap_with_c13.features.push(Ms1Feature {
            id: 99,
            monoisotopic_mz: 500.2500 + ISOTOPE_DIFF / 2.0,
            neutral_mass: mz_to_neutral_mass(500.2500 + ISOTOPE_DIFF / 2.0, 2),
            charge: 2,
            rt_apex_min: 10.4,
            rt_start_min: 10.1,
            rt_end_min: 10.7,
            intensity_sum: 99_999.0,
            intensity_apex: 30_000.0,
            n_isotopes: 2,
        });
        fmap_with_c13
            .features
            .sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));

        let (refined, second_peps) = fmap_with_c13.refine_and_find_second_peptides(&ms2_scan, None);
        let (ref_mz, ref_z, ref_int) = refined.expect("refined primary precursor");
        assert_eq!(ref_z, 2);
        assert!(
            (ref_mz - 500.2500).abs() < 0.0005,
            "refined m/z should correct +4.8 ppm trigger offset to sub-ppm: got {ref_mz}"
        );
        assert!((ref_int - expected_sum_a).abs() / expected_sum_a < 1e-5);

        assert_eq!(second_peps.len(), 1);
        assert_eq!(second_peps[0].1, 3);
        assert!((second_peps[0].0 - 500.6200).abs() < 1e-4);
        assert!(second_peps[0].2 > 10_000.0);
    }

    #[test]
    fn refine_and_find_second_peptides_backsteps_c13_trigger_and_preserves_known_charge() {
        // True z = 3 peptide feature at monoisotopic m/z 510.2700 (M+1 = 510.2700 + ISOTOPE_DIFF/3 = 510.6045)
        let mono_z3 = 510.2700_f64;
        let m1_z3 = mono_z3 + ISOTOPE_DIFF / 3.0;
        let fmap = Ms1FeatureMap {
            features: vec![
                Ms1Feature {
                    id: 0,
                    monoisotopic_mz: mono_z3,
                    neutral_mass: mz_to_neutral_mass(mono_z3, 3),
                    charge: 3,
                    rt_apex_min: 12.3,
                    rt_start_min: 12.0,
                    rt_end_min: 12.6,
                    intensity_sum: 250_000.0,
                    intensity_apex: 95_000.0,
                    n_isotopes: 4,
                },
                // Stray z = 1 background hill sitting right at m1_z3 (must NOT overwrite known z = 3!)
                Ms1Feature {
                    id: 1,
                    monoisotopic_mz: m1_z3,
                    neutral_mass: mz_to_neutral_mass(m1_z3, 1),
                    charge: 1,
                    rt_apex_min: 12.3,
                    rt_start_min: 11.8,
                    rt_end_min: 12.8,
                    intensity_sum: 500_000.0,
                    intensity_apex: 150_000.0,
                    n_isotopes: 2,
                },
            ],
        };

        let ms2_on_c13 = MsScan {
            scan_number: ScanNumber(5449),
            ms_level: MsLevel::Ms2,
            rt_min: 12.32,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(m1_z3 + 0.0003), // Xcalibur triggered on +1 C13 peak of z=3!
            precursor_charge: Some(3),
            precursor_intensity: 80_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };

        let (refined, _sec) = fmap.refine_and_find_second_peptides(&ms2_on_c13, None);
        let (ref_mz, ref_z, _ref_int) = refined.expect("must refine C13 trigger back to M+0");
        assert_eq!(
            ref_z, 3,
            "must preserve known FTMS precursor charge z=3 instead of overwriting with z=1 background"
        );
        assert!(
            (ref_mz - mono_z3).abs() < 1e-4,
            "must back-step M+1 C13 trigger ({m1_z3}) to monoisotopic M+0 ({mono_z3}), got {ref_mz}"
        );
    }

    #[test]
    fn refine_prefers_m0_over_louder_neighbor_m1_and_rescues_misassigned_z3_to_3isotope_z2() {
        // Case 1 (Scan 10599 bug): true M+0 feature at 775.8961 (int 2e6) co-elutes with a 50x louder
        // neighbor feature at 775.8961 - ISOTOPE_DIFF/2 (775.3944, int 1e8, n_isotopes=4).
        // Because sel_mz = 775.8964 already matches true M+0 (m=0) within 10 ppm, it MUST NOT be stolen by neighbor's M+1!
        let true_m0 = 775.8961_f64;
        let louder_neighbor_m0 = true_m0 - ISOTOPE_DIFF / 2.0;

        // Case 2 (Scan 5480 bug): Xcalibur triggered on M+1 (561.3052) and mis-assigned z = 3,
        // while the only co-eluting 3D feature is a genuine 3-isotope multi-scan z = 2 feature at 560.8035!
        let z2_m0 = 560.8035_f64;
        let z2_m1 = z2_m0 + ISOTOPE_DIFF / 2.0;

        let mut features = vec![
            Ms1Feature {
                id: 0,
                monoisotopic_mz: z2_m0,
                neutral_mass: mz_to_neutral_mass(z2_m0, 2),
                charge: 2,
                rt_apex_min: 15.0,
                rt_start_min: 14.8,
                rt_end_min: 15.2,
                intensity_sum: 900_000.0,
                intensity_apex: 400_000.0,
                n_isotopes: 4,
            },
            Ms1Feature {
                id: 1,
                monoisotopic_mz: louder_neighbor_m0,
                neutral_mass: mz_to_neutral_mass(louder_neighbor_m0, 2),
                charge: 2,
                rt_apex_min: 25.0,
                rt_start_min: 24.7,
                rt_end_min: 25.3,
                intensity_sum: 100_000_000.0,
                intensity_apex: 40_000_000.0,
                n_isotopes: 4,
            },
            Ms1Feature {
                id: 2,
                monoisotopic_mz: true_m0,
                neutral_mass: mz_to_neutral_mass(true_m0, 2),
                charge: 2,
                rt_apex_min: 25.0,
                rt_start_min: 24.8,
                rt_end_min: 25.2,
                intensity_sum: 2_000_000.0,
                intensity_apex: 800_000.0,
                n_isotopes: 3,
            },
        ];
        features.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        let fmap = Ms1FeatureMap { features };

        let scan_10599 = MsScan {
            scan_number: ScanNumber(10599),
            ms_level: MsLevel::Ms2,
            rt_min: 25.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(775.8964),
            precursor_charge: Some(2),
            precursor_intensity: 500_000.0,
            isolation_window: Some((775.3975, 777.3975)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (ref_10599, _) = fmap.refine_and_find_second_peptides(&scan_10599, None);
        let (mz1, z1, _) = ref_10599.expect("refined 10599");
        assert_eq!(z1, 2);
        assert!(
            (mz1 - true_m0).abs() < 1e-4,
            "m=0 feature ({true_m0}) must never be stolen by louder neighbor M+1 ({louder_neighbor_m0}), got {mz1}"
        );

        let scan_5480 = MsScan {
            scan_number: ScanNumber(5480),
            ms_level: MsLevel::Ms2,
            rt_min: 15.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(z2_m1),
            precursor_charge: Some(3),
            precursor_intensity: 300_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (ref_5480, _) = fmap.refine_and_find_second_peptides(&scan_5480, None);
        let (mz2, z2, _) = ref_5480.expect("refined 5480");
        assert_eq!(
            z2, 2,
            "must rescue mis-assigned z=3 to multi-scan >=3-isotope z=2 feature"
        );
        assert!((mz2 - z2_m0).abs() < 1e-4);

        // Case 3 (Scan 17272 bug): known z = 4 must NOT jump by |Δz| = 2 onto a z = 2 feature!
        let scan_17272 = MsScan {
            precursor_charge: Some(4),
            ..scan_5480
        };
        let (ref_17272, _) = fmap.refine_and_find_second_peptides(&scan_17272, None);
        assert!(
            ref_17272.is_none(),
            "known z=4 precursor must never be corrupted to z=2 (|Δz|=2), got {ref_17272:?}"
        );
    }
}
