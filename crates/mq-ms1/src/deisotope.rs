use mq_core::chem::{mz_to_neutral_mass, ISOTOPE_DIFF, MASS_H, MASS_PROTON, SULPHUR_SHIFT};
use mq_core::{MsmsAnalyzerParams, ScanNumber, Tolerance};
use mq_io::{AplSpectrum, FragMethod, MassAnalyzer, MsLevel, MsScan};
use rayon::prelude::*;

use crate::error::Ms1Error;

const MS2_MIN_MASS_FOR_DEISOTOPE_AND_SLIDING_TOPX: f64 = 250.0;
const MS2_MAX_ISOTOPE_CHARGE: u8 = 4;
const MS2_LOCAL_MIN_CORR2: f64 = 1.2;

/// Deisotoped, charge-normalized (`MH+`), and `TopX / 100 Da`-ranked MS2 spectrum ready for Andromeda scoring.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedMs2Spectrum {
    pub scan_number: ScanNumber,
    pub rt_min: f64,
    pub analyzer: MassAnalyzer,
    pub frag: FragMethod,
    pub precursor_mz: f64,
    pub precursor_charge: u8,
    pub precursor_neutral_mass: f64,
    pub precursor_intensity: f64,
    pub inv_k0: Option<f64>,
    pub mzs: Vec<f64>,
    pub intensities: Vec<f32>,
    /// `0`-based (`0..topx as i32`) intensity rank within each `window_da` (`100 Da`) bin
    /// `[floor(mz / window_da) * window_da, ...)`. `0` is the #1 most intense peak in that bin.
    pub topx_ranks: Vec<i32>,
}

impl PreparedMs2Spectrum {
    /// Clones this prepared peaklist with a refined or Second-Peptide precursor `(m/z, charge, intensity)`.
    pub fn with_precursor(
        &self,
        precursor_mz: f64,
        precursor_charge: u8,
        precursor_intensity: f64,
    ) -> Self {
        let eff_z = if precursor_charge > 0 {
            precursor_charge
        } else {
            2
        };
        let eff_mz = if precursor_mz.is_finite() && precursor_mz > 0.0 {
            precursor_mz
        } else {
            0.0
        };
        let neutral_mass = if eff_mz > 0.0 {
            mz_to_neutral_mass(eff_mz, eff_z)
        } else {
            0.0
        };
        Self {
            scan_number: self.scan_number,
            rt_min: self.rt_min,
            analyzer: self.analyzer,
            frag: self.frag,
            precursor_mz: eff_mz,
            precursor_charge: eff_z,
            precursor_neutral_mass: neutral_mass,
            precursor_intensity,
            inv_k0: self.inv_k0,
            mzs: self.mzs.clone(),
            intensities: self.intensities.clone(),
            topx_ranks: self.topx_ranks.clone(),
        }
    }

    /// Produces a residual MS2 spectrum for Second-Peptide search by removing peaks matching
    /// any `matched_mzs` within `tol` and recomputing `0`-based `topx_ranks` per `window_da` bin.
    pub fn without_matched_peaks(
        &self,
        matched_mzs: &[f64],
        tol: Tolerance,
        topx: usize,
        window_da: f64,
    ) -> Self {
        let mut sorted_targets: Vec<f64> = matched_mzs
            .iter()
            .copied()
            .filter(|m| m.is_finite() && *m > 0.0)
            .collect();
        sorted_targets.sort_by(f64::total_cmp);

        let mut remaining: Vec<(f64, f32)> = Vec::with_capacity(self.mzs.len());
        let len = self.mzs.len().min(self.intensities.len());
        for i in 0..len {
            let mz = self.mzs[i];
            if !peak_matches_any_sorted(mz, &sorted_targets, tol) {
                remaining.push((mz, self.intensities[i]));
            }
        }

        let (mzs, intensities, topx_ranks) = if topx == 0 {
            (Vec::new(), Vec::new(), Vec::new())
        } else {
            calc_spec_topx_ranks(&remaining, window_da)
        };

        Self {
            scan_number: self.scan_number,
            rt_min: self.rt_min,
            analyzer: self.analyzer,
            frag: self.frag,
            precursor_mz: self.precursor_mz,
            precursor_charge: self.precursor_charge,
            precursor_neutral_mass: self.precursor_neutral_mass,
            precursor_intensity: self.precursor_intensity,
            inv_k0: self.inv_k0,
            mzs,
            intensities,
            topx_ranks,
        }
    }
}

fn peak_matches_any_sorted(obs_mz: f64, sorted_targets: &[f64], tol: Tolerance) -> bool {
    if sorted_targets.is_empty() {
        return false;
    }
    let pos = sorted_targets.partition_point(|&t| t < obs_mz);
    if pos < sorted_targets.len() && tol.matches(obs_mz, sorted_targets[pos]) {
        return true;
    }
    if pos > 0 && tol.matches(obs_mz, sorted_targets[pos - 1]) {
        return true;
    }
    false
}

/// Computes the exact Stock MaxQuant `float32`-truncated sulfur-shift isotope tolerance:
/// `(double)(float)(Molecule.sulphurShift / charge)`.
#[inline]
pub fn sulphur_shift_tolerance(charge: u8) -> f64 {
    if charge == 0 {
        return 0.0;
    }
    ((SULPHUR_SHIFT / f64::from(charge)) as f32) as f64
}

/// Finds the first peak index `i > idx` in ascending-sorted `masses` matching the `+1` isotope step
/// `masses[idx] + ISOTOPE_DIFF / charge` within `errors[idx].max(sulphur_tol).max(errors[i])`,
/// matching Stock MaxQuant `SpectrumDeIsotoping.FindFirstFittingMass`.
pub fn find_first_fitting_mass(
    masses: &[f64],
    errors: &[f64],
    idx: usize,
    charge: u8,
) -> Option<usize> {
    if charge == 0 || idx >= masses.len() || errors.len() < masses.len() {
        return None;
    }
    let tail_len = masses.len() - (idx + 1);
    if tail_len == 0 {
        return None;
    }
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);

    if tail_len <= 64 {
        for i in (idx + 1)..masses.len() {
            let tol = base_err.max(errors[i]);
            if (target_mass - masses[i]).abs() <= tol {
                return Some(i);
            }
        }
        return None;
    }

    let max_err = errors[idx + 1..masses.len()]
        .iter()
        .copied()
        .fold(base_err, f64::max);
    find_first_fitting_mass_bounded(masses, errors, idx, charge, max_err)
}

#[inline]
pub(crate) fn find_first_fitting_mass_bounded(
    masses: &[f64],
    errors: &[f64],
    idx: usize,
    charge: u8,
    global_max_err: f64,
) -> Option<usize> {
    if charge == 0 || idx + 1 >= masses.len() || errors.len() < masses.len() {
        return None;
    }
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);
    let max_tol = base_err.max(global_max_err);

    let lower = target_mass - max_tol;
    let upper = target_mass + max_tol;
    let start = idx + 1 + masses[idx + 1..].partition_point(|&m| m < lower);

    for i in start..masses.len() {
        let m = masses[i];
        if m > upper {
            break;
        }
        let tol = base_err.max(errors[i]);
        if (target_mass - m).abs() <= tol {
            return Some(i);
        }
    }
    None
}

/// Collects all peak indices `i > idx` in ascending-sorted `masses` matching the `+1` isotope step
/// `masses[idx] + ISOTOPE_DIFF / charge`, matching Stock MaxQuant `SpectrumDeIsotoping.CollectFittingMasses`.
pub fn collect_fitting_masses(
    masses: &[f64],
    errors: &[f64],
    idx: usize,
    charge: u8,
) -> Vec<usize> {
    let Some(first) = find_first_fitting_mass(masses, errors, idx, charge) else {
        return Vec::new();
    };
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);

    let mut out = vec![first];
    for i in (first + 1)..masses.len() {
        let tol = base_err.max(errors[i]);
        if (target_mass - masses[i]).abs() <= tol {
            out.push(i);
        } else if masses[i] > target_mass && (masses[i] - target_mass) > tol && i > first + 16 {
            // Confirm remaining errors cannot reach target_mass
            let rem_max = errors[i..masses.len()]
                .iter()
                .copied()
                .fold(base_err, f64::max);
            if masses[i] - target_mass > rem_max {
                break;
            }
        }
    }
    out
}

/// Fallible validated MS2 deisotoping and `TopX / 100 Da` peaklist preparation.
pub fn try_deisotope_ms2_to_peaklist(
    scan: &MsScan,
    params: &MsmsAnalyzerParams,
    tmt_reporter_cutoff_mz: Option<f64>,
) -> Result<PreparedMs2Spectrum, Ms1Error> {
    if scan.mzs.len() != scan.intensities.len() {
        return Err(Ms1Error::PeakLengthMismatch {
            scan: scan.scan_number,
            mzs_len: scan.mzs.len(),
            intensities_len: scan.intensities.len(),
        });
    }
    if scan
        .precursor_mz
        .filter(|m| m.is_finite() && *m > 0.0)
        .is_none()
    {
        return Err(Ms1Error::MissingPrecursorMz(scan.scan_number));
    }
    if matches!(scan.precursor_charge, Some(0)) {
        return Err(Ms1Error::InvalidCharge(0));
    }
    if !(params.window_da.is_finite() && params.window_da > 0.0) {
        return Err(Ms1Error::InvalidWindowWidth(params.window_da));
    }
    if !(params.deisotoping_tol.value.is_finite() && params.deisotoping_tol.value > 0.0) {
        return Err(Ms1Error::InvalidTolerance(params.deisotoping_tol.value));
    }

    Ok(deisotope_ms2_to_peaklist(
        scan,
        params,
        tmt_reporter_cutoff_mz,
    ))
}

/// Deisotopes an MS2 `MsScan`, surgically removing configured isobaric reporter ion peaks
/// (`target_mz` and `target_mz + ISOTOPE_DIFF` within `±exclusion_half_da`) while preserving
/// nearby diagnostic ions (such as `acK*` at `126.09134 Da`) and low-mass `y_1` / `a_2` ions.
pub fn deisotope_ms2_excluding_reporters(
    scan: &MsScan,
    params: &MsmsAnalyzerParams,
    reporter_target_mzs: &[f64],
    exclusion_half_da: f64,
) -> PreparedMs2Spectrum {
    if reporter_target_mzs.is_empty() || !(exclusion_half_da.is_finite() && exclusion_half_da > 0.0)
    {
        return deisotope_ms2_to_peaklist(scan, params, None);
    }

    let is_reporter_peak = |mz: f64| -> bool {
        reporter_target_mzs.iter().any(|&rep_mz| {
            (mz - rep_mz).abs() <= exclusion_half_da
                || (mz - (rep_mz + ISOTOPE_DIFF)).abs() <= exclusion_half_da
                || (mz - (rep_mz + 2.0 * ISOTOPE_DIFF)).abs() <= exclusion_half_da
        })
    };

    let len = scan.mzs.len().min(scan.intensities.len());
    let mut mzs = Vec::with_capacity(len);
    let mut intensities = Vec::with_capacity(len);
    for i in 0..len {
        let mz = scan.mzs[i];
        if !is_reporter_peak(mz) {
            mzs.push(mz);
            intensities.push(scan.intensities[i]);
        }
    }

    let mut clean_scan = scan.clone();
    clean_scan.mzs = mzs;
    clean_scan.intensities = intensities;
    deisotope_ms2_to_peaklist(&clean_scan, params, None)
}

/// Deisotopes an MS2 `MsScan` matching Stock MaxQuant CIL `[5030] MsmsFileWriting::ProcessMsmsSpectrum`
/// + `[563] AndromedaScorePositioning::CalcSpecTopx`:
/// 1. `[5035] Deisotope` + `[806..817] SpectrumDeIsotoping` (`min_mz >= 250.0`, `z = 1..=4`,
///    collapsing `1 <= cluster_z <= precursor_charge` to `MH+` and keeping `cluster_z > precursor_charge` uncollapsed),
/// 2. `[5042] RemovePrecursor` (removing only the closest peak within `match_tolerance` of discrete
///    `precursor_mz + j * MASS_H / precursor_charge` for `j = -z ..= z + 1`),
/// 3. `MqUtil [2581/2584] TopX(topx, window_da)` -> `TopXIndices(topx, window_da, 250.0)` (keeping all
///    `< 250 Da` peaks and centered sliding `TopX` for `>= 250 Da`) followed by `[563] CalcSpecTopx(window_da)` greedy `0`-based ranking.
pub fn deisotope_ms2_to_peaklist(
    scan: &MsScan,
    params: &MsmsAnalyzerParams,
    tmt_reporter_cutoff_mz: Option<f64>,
) -> PreparedMs2Spectrum {
    let precursor_charge = scan.precursor_charge.filter(|&z| z > 0).unwrap_or(2);
    let precursor_mz = scan
        .precursor_mz
        .filter(|m| m.is_finite() && *m > 0.0)
        .or_else(|| {
            scan.isolation_target_mz
                .filter(|m| m.is_finite() && *m > 0.0)
        })
        .unwrap_or(0.0);
    let precursor_neutral_mass = if precursor_mz > 0.0 {
        mz_to_neutral_mass(precursor_mz, precursor_charge)
    } else {
        0.0
    };
    // Stock `[4993] MsmsFileWriting::PrepareMsms` calls `spectrum.RemoveBelow2(10.0)` unconditionally,
    // plus any explicit caller cutoff.
    let min_mz = tmt_reporter_cutoff_mz
        .filter(|c| c.is_finite() && *c > 0.0)
        .map_or(10.0_f64, |c| c.max(10.0_f64));

    // 0. Collect valid finite positive peaks >= min_mz (`RemoveBelow2(10.0)`), and EnsureMonotony [5032]
    let len = scan.mzs.len().min(scan.intensities.len());
    let mut raw_peaks: Vec<(f64, f32)> = Vec::with_capacity(len);
    for i in 0..len {
        let mz = scan.mzs[i];
        let intensity = scan.intensities[i];
        if !(mz.is_finite() && mz >= min_mz && intensity.is_finite() && intensity > 0.0) {
            continue;
        }
        raw_peaks.push((mz, intensity));
    }

    if !raw_peaks.windows(2).all(|w| w[0].0 < w[1].0) {
        raw_peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        raw_peaks.dedup_by(|b, a| b.0 == a.0);
    }

    // 1. Stock `[5035] Deisotope` (`[806..817]` + `[5037] CalcStartInds` + `[2532] GetFullIsotopePatternMzEstimate` + `[5040] RemoveRedundancies`)
    let mut peaks = if params.deisotoping && raw_peaks.len() >= 2 {
        let mut collapsed = deisotope_ms2_stock(&raw_peaks, precursor_charge, params);
        collapsed.retain(|&(mz, _)| mz >= min_mz);
        collapsed
    } else {
        raw_peaks
    };

    // 2. Stock `[4993] PrepareMsms` + `[5042] RemovePrecursor`:
    // Runs ONLY when `fragType == FragMethod::Etd` (`fragType == 1` in CIL `[4993]`), NEVER on HCD/CID!
    if matches!(scan.frag, FragMethod::Etd) && precursor_mz > 0.0 && !peaks.is_empty() {
        remove_precursor_isotopes_stock(
            &mut peaks,
            precursor_mz,
            precursor_charge,
            params.match_tolerance,
        );
    }

    // 3. Stage A `MqUtil [2581/2584] TopXIndices(topx, window_da, 250.0)` + Stage B `[563] CalcSpecTopx(window_da)`
    let (mzs, intensities, topx_ranks) = if params.topx == 0 || peaks.is_empty() {
        (Vec::new(), Vec::new(), Vec::new())
    } else {
        let apl_peaks = filter_msms_topx_sliding(
            &peaks,
            params.topx,
            params.window_da,
            MS2_MIN_MASS_FOR_DEISOTOPE_AND_SLIDING_TOPX,
        );
        calc_spec_topx_ranks(&apl_peaks, params.window_da)
    };

    PreparedMs2Spectrum {
        scan_number: scan.scan_number,
        rt_min: scan.rt_min,
        analyzer: scan.analyzer,
        frag: scan.frag,
        precursor_mz,
        precursor_charge,
        precursor_neutral_mass,
        precursor_intensity: scan.precursor_intensity,
        inv_k0: scan.inv_k0,
        mzs,
        intensities,
        topx_ranks,
    }
}

/// Exact Stock MaxQuant `[5042] MsmsFileWriting::RemovePrecursor` + `[2585] MsmsSpectrum::GetMatchInd`.
fn remove_precursor_isotopes_stock(
    peaks: &mut Vec<(f64, f32)>,
    precursor_mz: f64,
    precursor_charge: u8,
    match_tol: Tolerance,
) {
    if peaks.is_empty() || precursor_mz <= 0.0 || precursor_charge == 0 {
        return;
    }
    let tol_da = if match_tol.in_ppm {
        precursor_mz * match_tol.value * 1e-6
    } else {
        match_tol.value
    };
    if !(tol_da.is_finite() && tol_da >= 0.0) {
        return;
    }
    let z_i32 = i32::from(precursor_charge);
    let z_f64 = f64::from(precursor_charge);
    let mut remove_mask = vec![false; peaks.len()];
    let mut any_removed = false;

    for j in (-z_i32)..=(z_i32 + 1) {
        let target_mz = precursor_mz + f64::from(j) * MASS_H / z_f64;
        if let Some(best_idx) = closest_peak_within_da(peaks, target_mz, tol_da) {
            if !remove_mask[best_idx] {
                remove_mask[best_idx] = true;
                any_removed = true;
            }
        }
    }

    if any_removed {
        let mut idx = 0_usize;
        peaks.retain(|_| {
            let keep = !remove_mask[idx];
            idx += 1;
            keep
        });
    }
}

#[inline]
fn closest_peak_within_da(peaks: &[(f64, f32)], target_mz: f64, tol_da: f64) -> Option<usize> {
    if peaks.is_empty() {
        return None;
    }
    let pos = peaks.partition_point(|p| p.0 < target_mz);
    let best = if pos == 0 {
        0
    } else if pos >= peaks.len() {
        peaks.len() - 1
    } else if peaks[pos].0 == target_mz || peaks[pos].0 + peaks[pos - 1].0 < 2.0 * target_mz {
        pos
    } else {
        pos - 1
    };
    ((peaks[best].0 - target_mz).abs() <= tol_da).then_some(best)
}

/// Exact Stock MaxQuant `[5035] MsmsFileWriting::Deisotope` + `MsLib [806..817] SpectrumDeIsotoping`.
fn deisotope_ms2_stock(
    sorted_peaks: &[(f64, f32)],
    precursor_charge: u8,
    params: &MsmsAnalyzerParams,
) -> Vec<(f64, f32)> {
    let n = sorted_peaks.len();
    if n < 2 {
        return sorted_peaks.to_vec();
    }
    let mzs: Vec<f64> = sorted_peaks.iter().map(|p| p.0).collect();
    let ints: Vec<f32> = sorted_peaks.iter().map(|p| p.1).collect();
    let errors: Vec<f64> = mzs
        .iter()
        .map(|&m| params.deisotoping_tol.abs_da(m).max(0.0))
        .collect();

    // 1. `[809] CalcClusterIndices`: connected components across z = 1..=4 for peaks >= 250.0 Da
    let mut parent: Vec<usize> = (0..n).collect();
    let find_root = |parent: &mut [usize], mut x: usize| -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    };

    for i in 1..n {
        let mi = mzs[i];
        if mi < MS2_MIN_MASS_FOR_DEISOTOPE_AND_SLIDING_TOPX {
            continue;
        }
        let ei = errors[i];
        let lo = mzs[..i]
            .partition_point(|&m| m < (mi - 1.1).max(MS2_MIN_MASS_FOR_DEISOTOPE_AND_SLIDING_TOPX));
        for j in lo..i {
            let mj = mzs[j];
            if mj < MS2_MIN_MASS_FOR_DEISOTOPE_AND_SLIDING_TOPX {
                continue;
            }
            let dm = mi - mj;
            if dm > 1.5 {
                continue;
            }
            let max_err = ei.max(errors[j]);
            if fits_ms2_mass_difference(dm, max_err) {
                let ri = find_root(&mut parent, i);
                let rj = find_root(&mut parent, j);
                if ri != rj {
                    parent[ri] = rj;
                }
            }
        }
    }

    let mut comp_map: Vec<Option<usize>> = vec![None; n];
    let mut clusters: Vec<Vec<usize>> = Vec::new();
    for i in 0..n {
        let r = find_root(&mut parent, i);
        if let Some(cid) = comp_map[r] {
            clusters[cid].push(i);
        } else {
            let cid = clusters.len();
            comp_map[r] = Some(cid);
            clusters.push(vec![i]);
        }
    }
    clusters.retain(|c| c.len() >= 2);
    if clusters.is_empty() {
        return sorted_peaks.to_vec();
    }

    // 2. `[806, 807, 808] FindIsotopeClusters` / `ImproveIsotopeClusterIndices` / `SplitIsotopeCluster`
    let mut cluster_charges: Vec<u8> = vec![0; clusters.len()];
    loop {
        let mut changed = false;
        let mut next_clusters: Vec<Vec<usize>> = Vec::with_capacity(clusters.len());
        let mut next_charges: Vec<u8> = Vec::with_capacity(clusters.len());

        for (cluster, z) in clusters.into_iter().zip(cluster_charges) {
            if z > 0 {
                if cluster.len() > 1 {
                    next_clusters.push(cluster);
                    next_charges.push(z);
                } else {
                    changed = true;
                }
                continue;
            }

            if cluster.len() > 100 {
                changed = true;
                let mid = cluster.len() / 2;
                if mid > 1 {
                    next_clusters.push(cluster[..mid].to_vec());
                    next_charges.push(0);
                }
                if cluster.len() - mid > 1 {
                    next_clusters.push(cluster[mid..].to_vec());
                    next_charges.push(0);
                }
                continue;
            }

            let (best_local, best_z) = best_ms2_subcluster(&cluster, &mzs, &errors, &ints);
            if best_local.len() == cluster.len() {
                changed = true;
                next_clusters.push(cluster);
                next_charges.push(best_z);
            } else {
                changed = true;
                let mut in_best = vec![false; cluster.len()];
                for &li in &best_local {
                    in_best[li] = true;
                }
                if best_local.len() > 1 {
                    let matched: Vec<usize> = best_local.iter().map(|&li| cluster[li]).collect();
                    next_clusters.push(matched);
                    next_charges.push(best_z);
                }
                let complement: Vec<usize> = cluster
                    .iter()
                    .enumerate()
                    .filter_map(|(li, &gi)| (!in_best[li]).then_some(gi))
                    .collect();
                if complement.len() > 1 {
                    next_clusters.push(complement);
                    next_charges.push(0);
                }
            }
        }

        clusters = next_clusters;
        cluster_charges = next_charges;
        if !changed {
            break;
        }
    }

    // 3. `[5038] GetSingletons` + `[5039] GetClusterMassesAndIntensities`
    let mut in_cluster = vec![false; n];
    for c in &clusters {
        for &idx in c {
            in_cluster[idx] = true;
        }
    }

    let mut out: Vec<(f64, f32)> = Vec::with_capacity(n);
    for i in 0..n {
        if !in_cluster[i] {
            out.push((mzs[i], ints[i]));
        }
    }

    for (cluster, z) in clusters.iter().zip(cluster_charges.iter().copied()) {
        if z > 0 && precursor_charge > 0 && z <= precursor_charge {
            let zf = f64::from(z);
            let first_mass = (mzs[cluster[0]] - MASS_PROTON) * zf;
            let start_ind = calc_ms2_cluster_start_ind_stock(first_mass, cluster, &ints);
            let cluster_mz =
                full_isotope_pattern_mz_estimate_stock(&mzs, &ints, cluster, start_ind, z);
            let mh_plus = (cluster_mz - MASS_PROTON) * zf + MASS_PROTON;
            let total_int: f64 = cluster.iter().map(|&idx| f64::from(ints[idx])).sum();
            out.push((mh_plus, total_int as f32));
        } else {
            for &idx in cluster {
                out.push((mzs[idx], ints[idx]));
            }
        }
    }

    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    remove_redundancies_ms2_stock(&mut out, params.deisotoping_tol);
    out
}

/// Exact Stock MaxQuant `MqUtil [2526..2528] MolUtil::GetAverageIsotopePattern` + `[4575] Molecule::GetIsotopeDistribution`.
pub(crate) fn averagine_isotope_pattern_stock(
    mass: f64,
    include_sulfur: bool,
) -> (Vec<f64>, Vec<f64>) {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};

    type AveraginePatternCache = HashMap<(i32, bool), (Vec<f64>, Vec<f64>)>;
    static CACHE: OnceLock<Mutex<AveraginePatternCache>> = OnceLock::new();
    let ind = ((mass + 25.0) / 50.0) as i32;
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Ok(guard) = cache.lock() {
        if let Some(found) = guard.get(&(ind, include_sulfur)) {
            return found.clone();
        }
    }

    let bin_mass = ((f64::from(ind) + 0.5) * 50.0).max(100.0);
    const MASS_C: f64 = 12.0;
    const MASS_N: f64 = 14.003_074_004_8;
    const MASS_O: f64 = 15.994_914_619_56;
    const MASS_S: f64 = 31.972_071_00;
    let averagine_total =
        4.9384 * MASS_C + 7.7583 * MASS_H + 1.3577 * MASS_N + 1.4773 * MASS_O + 0.0417 * MASS_S;
    let denom = if include_sulfur {
        averagine_total
    } else {
        averagine_total - 0.0417 * MASS_S
    };
    let scale = bin_mass / denom;
    let n_c = (4.9384 * scale).round_ties_even().max(0.0) as u32;
    let n_h = (7.7583 * scale).round_ties_even().max(0.0) as u32;
    let n_n = (1.3577 * scale).round_ties_even().max(0.0) as u32;
    let n_o = (1.4773 * scale).round_ties_even().max(0.0) as u32;
    let n_s = if include_sulfur {
        (0.0417 * scale).round_ties_even().max(0.0) as u32
    } else {
        0
    };

    const ISO_C: &[(f64, f64)] = &[(12.0, 0.9893), (13.003_354_837_8, 0.0107)];
    const ISO_H: &[(f64, f64)] = &[(1.007_825_032_07, 0.999_885), (2.014_101_777_8, 0.000_115)];
    const ISO_N: &[(f64, f64)] = &[(14.003_074_004_8, 0.996_36), (15.000_108_898_2, 0.003_64)];
    const ISO_O: &[(f64, f64)] = &[
        (15.994_914_619_56, 0.997_57),
        (16.999_131_70, 0.000_38),
        (17.999_161_00, 0.002_05),
    ];
    const ISO_S: &[(f64, f64)] = &[
        (31.972_071_00, 0.9499),
        (32.971_458_76, 0.0075),
        (33.967_866_90, 0.0425),
        (35.967_080_76, 0.0001),
    ];

    let mut dist = vec![(0.0_f64, 1.0_f64)];
    for &(elem, count) in &[
        (ISO_C, n_c),
        (ISO_H, n_h),
        (ISO_N, n_n),
        (ISO_O, n_o),
        (ISO_S, n_s),
    ] {
        if count > 0 {
            let elem_pow = pow_isotope_dist(elem, count);
            dist = convolve_isotope_dists(&dist, &elem_pow);
        }
    }

    let masses: Vec<f64> = dist.iter().map(|p| p.0).collect();
    let probs: Vec<f64> = dist.iter().map(|p| p.1).collect();
    if let Ok(mut guard) = cache.lock() {
        guard.insert((ind, include_sulfur), (masses.clone(), probs.clone()));
    }
    (masses, probs)
}

fn convolve_isotope_dists(a: &[(f64, f64)], b: &[(f64, f64)]) -> Vec<(f64, f64)> {
    let mut raw: Vec<(f64, f64)> = Vec::with_capacity(a.len() * b.len());
    for &(ma, pa) in a {
        for &(mb, pb) in b {
            let p = pa * pb;
            if p >= 1e-9 {
                raw.push((ma + mb, p));
            }
        }
    }
    if raw.is_empty() {
        return vec![(0.0, 1.0)];
    }
    raw.sort_by(|x, y| x.0.total_cmp(&y.0));
    // Merge peaks within `0.2 Da` (`[2526]` `GetIsotopeDistribution(0.2)`) and prune `< 1e-6` (`[4579]`)
    let mut merged: Vec<(f64, f64)> = Vec::with_capacity(raw.len());
    let (mut cur_w_mass, mut cur_p) = (raw[0].0 * raw[0].1, raw[0].1);
    let mut anchor_m = raw[0].0;
    for &(m, p) in &raw[1..] {
        if m - anchor_m <= 0.2 {
            cur_w_mass += m * p;
            cur_p += p;
            anchor_m = cur_w_mass / cur_p;
        } else {
            if cur_p >= 1e-6 {
                merged.push((cur_w_mass / cur_p, cur_p));
            }
            cur_w_mass = m * p;
            cur_p = p;
            anchor_m = m;
        }
    }
    if cur_p >= 1e-6 {
        merged.push((cur_w_mass / cur_p, cur_p));
    }
    if merged.is_empty() {
        merged.push((raw[0].0, raw[0].1));
    }
    merged
}

fn pow_isotope_dist(base_elem: &[(f64, f64)], mut exp: u32) -> Vec<(f64, f64)> {
    let mut acc = vec![(0.0_f64, 1.0_f64)];
    let mut cur = base_elem.to_vec();
    while exp > 0 {
        if exp & 1 == 1 {
            acc = convolve_isotope_dists(&acc, &cur);
        }
        exp >>= 1;
        if exp > 0 {
            cur = convolve_isotope_dists(&cur, &cur);
        }
    }
    acc
}

/// Exact Stock MaxQuant `[5037] MsmsFileWriting::CalcStartInds` + `[1480] MqUtil.Num.NumUtils::Fit`.
fn calc_ms2_cluster_start_ind_stock(first_mass: f64, cluster: &[usize], ints: &[f32]) -> i32 {
    if cluster.len() < 2 {
        return 0;
    }
    let (_theo_masses, theo_probs) = averagine_isotope_pattern_stock(first_mass, true);
    if theo_probs.is_empty() {
        return 0;
    }
    let obs: Vec<f64> = cluster.iter().map(|&idx| f64::from(ints[idx])).collect();
    let n_theo = theo_probs.len() as i32;
    let n_obs = obs.len() as i32;
    let norm_theo = theo_probs.iter().map(|x| x * x).sum::<f64>().sqrt();
    let norm_obs = obs.iter().map(|x| x * x).sum::<f64>().sqrt();
    let denom = norm_theo * norm_obs;
    if denom <= 0.0 {
        return 0;
    }

    let mut best_cos = f64::NEG_INFINITY;
    let mut best_shift = 0_i32;
    // Stock `[1480] NumUtils::Fit`: `for (int shift = -theo.Length + 1; shift < obs.Length - 1; shift++)`
    for shift in (-n_theo + 1)..(n_obs - 1).max(-n_theo + 2) {
        let mut dot = 0.0_f64;
        for (ti, &tp) in theo_probs.iter().enumerate() {
            let oi = (ti as i32) + shift;
            if oi >= 0 && oi < n_obs {
                dot += tp * obs[oi as usize];
            }
        }
        let cos = dot / denom;
        if cos > best_cos {
            best_cos = cos;
            best_shift = shift;
        }
    }
    -best_shift
}

/// Exact Stock MaxQuant `[2524..2525] MolUtil::GetAverageDifferenceToMonoisotope`.
pub(crate) fn average_diff_to_monoisotope_stock(mass: f64, iso_index: i32) -> f64 {
    if iso_index == 0 {
        return 0.0;
    }
    let ind = ((mass + 25.0) / 50.0) as i32;
    let bin_mass = (f64::from(ind) + 0.5) * 50.0;
    let (masses, _probs) = averagine_isotope_pattern_stock(bin_mass, false);
    if masses.len() < 2 {
        return 0.0;
    }
    if iso_index > 0 && (iso_index as usize) < masses.len() {
        masses[iso_index as usize] - masses[0]
    } else {
        f64::from(iso_index) * (masses[1] - masses[0])
    }
}

/// Exact Stock MaxQuant `[2532] MolUtil::GetFullIsotopePatternMzEstimate`.
fn full_isotope_pattern_mz_estimate_stock(
    mzs: &[f64],
    ints: &[f32],
    cluster: &[usize],
    start_ind: i32,
    charge: u8,
) -> f64 {
    let zf = f64::from(charge.max(1));
    let mut sum_wm = 0.0_f64;
    let mut sum_w = 0.0_f64;
    for (i, &idx) in cluster.iter().enumerate() {
        let iso_idx = (i as i32) + start_ind;
        if iso_idx >= 0 {
            let mass_i = (mzs[idx] - MASS_PROTON) * zf;
            let diff = average_diff_to_monoisotope_stock(mass_i, iso_idx);
            let w = f64::from(ints[idx]);
            sum_wm += w * (mass_i - diff);
            sum_w += w;
        }
    }
    if sum_w == 0.0 {
        for (i, &idx) in cluster.iter().enumerate() {
            let iso_idx = (i as i32) + start_ind;
            let mass_i = (mzs[idx] - MASS_PROTON) * zf;
            let step1 = average_diff_to_monoisotope_stock(mass_i, 1);
            let w = f64::from(ints[idx]);
            sum_wm += w * (mass_i - f64::from(iso_idx) * step1);
            sum_w += w;
        }
    }
    if sum_w > 0.0 {
        (sum_wm / sum_w) / zf + MASS_PROTON
    } else {
        mzs[cluster[0]]
    }
}

/// Exact Stock MaxQuant `[5040] MsmsFileWriting::RemoveRedundancies`:
/// Merges adjacent sorted deisotoped `1+` peaks matching within `deisotoping_tol` via
/// intensity-weighted `m/z` and summed intensity.
fn remove_redundancies_ms2_stock(peaks: &mut Vec<(f64, f32)>, tol: Tolerance) {
    if peaks.len() < 2 {
        return;
    }
    let mut merged: Vec<(f64, f32)> = Vec::with_capacity(peaks.len());
    let mut i = 0_usize;
    while i < peaks.len() {
        let mut j = i;
        while j + 1 < peaks.len() && tol.matches(peaks[j].0, peaks[j + 1].0) {
            j += 1;
        }
        if j == i {
            merged.push(peaks[i]);
            i += 1;
        } else {
            let mut sum_wm = 0.0_f64;
            let mut sum_w = 0.0_f64;
            for &(mz, inten) in &peaks[i..=j] {
                let w = f64::from(inten);
                sum_wm += w * mz;
                sum_w += w;
            }
            let out_mz = if sum_w > 0.0 {
                sum_wm / sum_w
            } else {
                peaks[i].0
            };
            merged.push((out_mz, sum_w as f32));
            i = j + 1;
        }
    }
    *peaks = merged;
}

#[inline]
fn fits_ms2_mass_difference(dm: f64, max_err: f64) -> bool {
    for z in 1..=MS2_MAX_ISOTOPE_CHARGE {
        let zf = f64::from(z);
        let tol = (SULPHUR_SHIFT / zf).max(max_err);
        if (dm - ISOTOPE_DIFF / zf).abs() <= tol {
            return true;
        }
    }
    false
}

/// Exact Stock MaxQuant `[808] SplitIsotopeCluster` + `[812..817] GetMatches`.
fn best_ms2_subcluster(
    cluster: &[usize],
    mzs: &[f64],
    errors: &[f64],
    ints: &[f32],
) -> (Vec<usize>, u8) {
    let mut best_local: Vec<usize> = Vec::new();
    let mut best_z = 0_u8;

    for z in (1..=MS2_MAX_ISOTOPE_CHARGE).rev() {
        for seed in 0..cluster.len() {
            let cand = get_ms2_cluster_matches(cluster, seed, z, mzs, errors, ints);
            if cand.len() > best_local.len() {
                best_local = cand;
                best_z = z;
            }
        }
    }

    if best_local.is_empty() && !cluster.is_empty() {
        best_local.push(0);
        best_z = 1;
    }
    (best_local, best_z)
}

fn get_ms2_cluster_matches(
    cluster: &[usize],
    seed_local: usize,
    z: u8,
    mzs: &[f64],
    errors: &[f64],
    ints: &[f32],
) -> Vec<usize> {
    let zf = f64::from(z);
    let sulphur_tol = sulphur_shift_tolerance(z);
    let seed_gi = cluster[seed_local];
    let seed_mz = mzs[seed_gi];
    let seed_err = errors[seed_gi].max(sulphur_tol);

    let find_first_at_target = |target_mz: f64| -> Option<usize> {
        for (li, &gi) in cluster.iter().enumerate() {
            if li == seed_local {
                continue;
            }
            let tol = seed_err.max(errors[gi]);
            if (target_mz - mzs[gi]).abs() <= tol {
                return Some(li);
            }
        }
        None
    };

    let mut fwd = Vec::new();
    let mut step = 1_i32;
    while let Some(hit_li) = find_first_at_target(seed_mz + f64::from(step) * ISOTOPE_DIFF / zf) {
        fwd.push(hit_li);
        step += 1;
    }

    let mut back = Vec::new();
    step = 1;
    while let Some(hit_li) = find_first_at_target(seed_mz - f64::from(step) * ISOTOPE_DIFF / zf) {
        back.push(hit_li);
        step += 1;
    }

    let total_len = back.len() + 1 + fwd.len();
    let mut cand = Vec::with_capacity(total_len);
    for &li in back.iter().rev() {
        cand.push(li);
    }
    let mut seed_pos = cand.len();
    cand.push(seed_local);
    cand.extend_from_slice(&fwd);

    if is_ms2_local_minimum(&cand, seed_pos, cluster, ints) {
        return Vec::new();
    }

    // `[814] GetLocalMinima`: split at deep interior minima where min(left_max, right_max) / val >= corr2 (1.2)
    if cand.len() >= 3 {
        let mut left_bound = 0_usize;
        let mut right_bound = cand.len() - 1;
        for m in 1..(cand.len() - 1) {
            if !is_ms2_local_minimum(&cand, m, cluster, ints) {
                continue;
            }
            let val = f64::from(ints[cluster[cand[m]]]);
            if val <= 0.0 {
                continue;
            }
            let left_max = cand[..m]
                .iter()
                .map(|&li| f64::from(ints[cluster[li]]))
                .fold(f64::NEG_INFINITY, f64::max);
            let right_max = cand[(m + 1)..]
                .iter()
                .map(|&li| f64::from(ints[cluster[li]]))
                .fold(f64::NEG_INFINITY, f64::max);
            if left_max.min(right_max) / val >= MS2_LOCAL_MIN_CORR2 {
                if m < seed_pos {
                    left_bound = left_bound.max(m);
                } else if m > seed_pos {
                    right_bound = right_bound.min(m);
                }
            }
        }
        if left_bound > 0 || right_bound + 1 < cand.len() {
            cand = cand[left_bound..=right_bound].to_vec();
            seed_pos -= left_bound;
            let _ = seed_pos;
        }
    }

    // `[812] IL_0230..02ae`: for `z * seed_mz < 1000.0`, trim any leading peaks before cluster argmax!
    if zf * seed_mz < 1000.0 && cand.len() > 1 {
        let mut max_val = f64::NEG_INFINITY;
        let mut max_pos = 0_usize;
        for (pos, &li) in cand.iter().enumerate() {
            let v = f64::from(ints[cluster[li]]);
            if v > max_val {
                max_val = v;
                max_pos = pos;
            }
        }
        if max_pos > 0 {
            cand.drain(0..max_pos);
        }
    }

    cand
}

#[inline]
fn is_ms2_local_minimum(cand: &[usize], idx: usize, cluster: &[usize], ints: &[f32]) -> bool {
    if idx == 0 || idx + 1 >= cand.len() {
        return false;
    }
    let cur = ints[cluster[cand[idx]]];
    let prev = ints[cluster[cand[idx - 1]]];
    let next = ints[cluster[cand[idx + 1]]];
    prev >= cur && next > cur
}

/// Stage A (`MqUtil [2581, 2584] MsmsSpectrum::TopXIndices(topx, window, minMass=250.0)`):
/// Unconditionally retains all peaks `< min_mass` (`250.0 Da`), and for peaks `>= min_mass` retains
/// peak `i` iff fewer than edge-adjusted `limit` peaks inside `[mz_i - window/2, mz_i + window/2]`
/// have strictly greater intensity.
fn filter_msms_topx_sliding(
    sorted_peaks: &[(f64, f32)],
    topx: usize,
    window_da: f64,
    min_mass: f64,
) -> Vec<(f64, f32)> {
    if topx == 0 || sorted_peaks.is_empty() {
        return Vec::new();
    }
    let eff_window = if window_da.is_finite() && window_da > 0.0 {
        window_da
    } else {
        100.0
    };
    let half = 0.5 * eff_window;
    let min_m = sorted_peaks[0].0;
    let max_m = sorted_peaks[sorted_peaks.len() - 1].0;
    let topx_i32 = topx as i32;
    let topx_f64 = topx as f64;

    let mut out = Vec::with_capacity(sorted_peaks.len());
    let mut lo = 0_usize;
    let mut hi = 0_usize;

    for (i, &(mz, intensity)) in sorted_peaks.iter().enumerate() {
        if mz < min_mass {
            out.push((mz, intensity));
            continue;
        }
        let left_mz = mz - half;
        let right_mz = mz + half;
        while lo < sorted_peaks.len() && sorted_peaks[lo].0 < left_mz {
            lo += 1;
        }
        if hi < lo {
            hi = lo;
        }
        while hi + 1 < sorted_peaks.len() && sorted_peaks[hi + 1].0 <= right_mz {
            hi += 1;
        }

        let mut limit = topx_i32;
        if left_mz < min_m {
            limit -= (((min_m - left_mz) / eff_window) * topx_f64).round_ties_even() as i32;
        }
        if right_mz > max_m {
            limit -= (((right_mz - max_m) / eff_window) * topx_f64).round_ties_even() as i32;
        }
        let limit = limit.max(1);

        let mut higher = 0_i32;
        for (j, &(_, int_j)) in sorted_peaks[lo..=hi].iter().enumerate() {
            if lo + j != i && f64::from(int_j) > f64::from(intensity) {
                higher += 1;
            }
        }
        if higher < limit {
            out.push((mz, intensity));
        }
    }

    out
}

/// Stage B (`MsLib [563, 564] AndromedaScorePositioning::CalcSpecTopx`):
/// Preserves all peaks in `sorted_peaks` (never dropping `>= topx` peaks, so scan mass bounds and
/// `specPeakUsed` remain exact) and assigns `0`-based descending intensity ranks inside greedy
/// `[masses[start], masses[start] + window_da]` intervals re-anchored at the next actual peak.
fn calc_spec_topx_ranks(
    sorted_peaks: &[(f64, f32)],
    window_da: f64,
) -> (Vec<f64>, Vec<f32>, Vec<i32>) {
    if sorted_peaks.is_empty() {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let eff_window = if window_da.is_finite() && window_da > 0.0 {
        window_da
    } else {
        100.0
    };
    let n = sorted_peaks.len();
    let mut out_mzs = Vec::with_capacity(n);
    let mut out_ints = Vec::with_capacity(n);
    for &(mz, intensity) in sorted_peaks {
        out_mzs.push(mz);
        out_ints.push(intensity);
    }
    let mut out_ranks = vec![0_i32; n];
    let mut order_buf: Vec<usize> = Vec::new();

    let mut start = 0_usize;
    for i in 0..n {
        // Exact Stock MsLib `[563] AndromedaScorePositioning::CalcSpecTopx`:
        // Checks `if (i == n - 1) { Calc(start, i); break; }` BEFORE splitting at `masses[start] + window`.
        if i + 1 < n && sorted_peaks[i].0 > sorted_peaks[start].0 + eff_window {
            assign_window_ranks(sorted_peaks, start, i, &mut order_buf, &mut out_ranks);
            start = i;
        }
    }
    assign_window_ranks(sorted_peaks, start, n, &mut order_buf, &mut out_ranks);

    (out_mzs, out_ints, out_ranks)
}

#[inline]
fn assign_window_ranks(
    peaks: &[(f64, f32)],
    start: usize,
    end: usize,
    order_buf: &mut Vec<usize>,
    out_ranks: &mut [i32],
) {
    let len = end.saturating_sub(start);
    if len == 0 {
        return;
    }
    if len == 1 {
        out_ranks[start] = 0;
        return;
    }
    order_buf.clear();
    order_buf.extend(start..end);
    // Stock `[564] Calc`: `OrderValues(-intensities)` -> descending intensity, ties broken by ascending index
    order_buf.sort_by(|&a, &b| peaks[b].1.total_cmp(&peaks[a].1).then_with(|| a.cmp(&b)));
    for (rank, &idx) in order_buf.iter().enumerate() {
        out_ranks[idx] = rank as i32;
    }
}

/// Converts a pre-deisotoped Stock MaxQuant `.apl` `AplSpectrum` into a `PreparedMs2Spectrum`
/// with `0`-based `TopX` ranks assigned via `[563] CalcSpecTopx(window_da)`.
pub fn prepared_ms2_from_apl(
    apl: &AplSpectrum,
    analyzer: MassAnalyzer,
    frag: FragMethod,
    topx: usize,
    window_da: f64,
) -> PreparedMs2Spectrum {
    let precursor_charge = if apl.charge > 0 { apl.charge } else { 2 };
    let precursor_mz = if apl.precursor_mz.is_finite() && apl.precursor_mz > 0.0 {
        apl.precursor_mz
    } else {
        0.0
    };
    let precursor_neutral_mass = if precursor_mz > 0.0 {
        mz_to_neutral_mass(precursor_mz, precursor_charge)
    } else {
        0.0
    };

    let len = apl.mzs.len().min(apl.intensities.len());
    let mut peaks: Vec<(f64, f32)> = Vec::with_capacity(len);
    for i in 0..len {
        let mz = apl.mzs[i];
        let intensity = apl.intensities[i];
        if mz.is_finite() && mz > 0.0 && intensity.is_finite() && intensity > 0.0 {
            peaks.push((mz, intensity));
        }
    }
    if !peaks.windows(2).all(|w| w[0].0 <= w[1].0) {
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    let (mzs, intensities, topx_ranks) = if topx == 0 {
        (Vec::new(), Vec::new(), Vec::new())
    } else {
        calc_spec_topx_ranks(&peaks, window_da)
    };

    PreparedMs2Spectrum {
        scan_number: ScanNumber(apl.scan_number),
        rt_min: 0.0,
        analyzer,
        frag,
        precursor_mz,
        precursor_charge,
        precursor_neutral_mass,
        precursor_intensity: 0.0,
        inv_k0: None,
        mzs,
        intensities,
        topx_ranks,
    }
}

/// Deisotopes and prepares all MS2 scans in `scans` in parallel across `rayon`.
pub fn prepare_ms2_spectra_parallel(
    scans: &[MsScan],
    params_for_analyzer: impl Fn(MassAnalyzer) -> MsmsAnalyzerParams + Sync,
    tmt_reporter_cutoff_mz: Option<f64>,
) -> Vec<PreparedMs2Spectrum> {
    scans
        .par_iter()
        .filter(|s| s.ms_level == MsLevel::Ms2)
        .map(|scan| {
            let params = params_for_analyzer(scan.analyzer);
            deisotope_ms2_to_peaklist(scan, &params, tmt_reporter_cutoff_mz)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::chem::ISOTOPE_DIFF;
    use mq_io::MsLevel;

    #[test]
    fn find_first_fitting_mass_obeys_exact_float32_sulphur_shift_truncation_boundary() {
        let m0 = 500.0_f64;
        // Per-peak errors (1 ppm = 0.0005 Da) are smaller than sulphur_tol (~0.0036..0.0109 Da),
        // so sulphur_tol governs the match boundary.
        let tol_1ppm = Tolerance::ppm(1.0);

        // 1. Charge z = 1: IEEE-754 f32 cast rounds UP relative to f64 SULPHUR_SHIFT
        //    (0.010913535952568054 vs 0.010913535600000301)!
        let f64_tol_z1 = SULPHUR_SHIFT / 1.0;
        let f32_tol_z1 = ((SULPHUR_SHIFT / 1.0) as f32) as f64;
        assert!(f32_tol_z1 > f64_tol_z1);
        assert_eq!(sulphur_shift_tolerance(1).to_bits(), f32_tol_z1.to_bits());

        let target_z1 = m0 + ISOTOPE_DIFF;
        // Peak strictly between f64_tol_z1 and f32_tol_z1 MUST match (exact C# parity; naive f64 fails!).
        let m_between_z1 = target_z1 + 0.5 * (f64_tol_z1 + f32_tol_z1);
        assert!((m_between_z1 - target_z1).abs() > f64_tol_z1);
        assert!((m_between_z1 - target_z1).abs() < f32_tol_z1);
        let masses_accept_z1 = [m0, m_between_z1];
        let errors_accept_z1 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_between_z1)];
        assert_eq!(
            find_first_fitting_mass(&masses_accept_z1, &errors_accept_z1, 0, 1),
            Some(1),
            "peak between f64 and f32 sulphur_tol at z=1 must be accepted like C# Stock MaxQuant"
        );

        // Peak just outside f32_tol_z1 MUST be rejected!
        let m_outside_z1 = target_z1 + f32_tol_z1 + 1e-11;
        let masses_reject_z1 = [m0, m_outside_z1];
        let errors_reject_z1 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_outside_z1)];
        assert_eq!(
            find_first_fitting_mass(&masses_reject_z1, &errors_reject_z1, 0, 1),
            None
        );

        // 2. Charge z = 3: IEEE-754 f32 cast rounds DOWN relative to f64 (SULPHUR_SHIFT / 3.0)
        //    (0.003637845083051920 vs 0.0036378452000001003)!
        let f64_tol_z3 = SULPHUR_SHIFT / 3.0;
        let f32_tol_z3 = ((SULPHUR_SHIFT / 3.0) as f32) as f64;
        assert!(f32_tol_z3 < f64_tol_z3);
        assert_eq!(sulphur_shift_tolerance(3).to_bits(), f32_tol_z3.to_bits());

        let target_z3 = m0 + ISOTOPE_DIFF / 3.0;
        // Peak strictly between f32_tol_z3 and f64_tol_z3 MUST be rejected (exact C# parity; naive f64 fails!).
        let m_between_z3 = target_z3 + 0.5 * (f32_tol_z3 + f64_tol_z3);
        assert!((m_between_z3 - target_z3).abs() > f32_tol_z3);
        assert!((m_between_z3 - target_z3).abs() < f64_tol_z3);
        let masses_reject_z3 = [m0, m_between_z3];
        let errors_reject_z3 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_between_z3)];
        assert_eq!(
            find_first_fitting_mass(&masses_reject_z3, &errors_reject_z3, 0, 3),
            None,
            "peak between f32 and f64 sulphur_tol at z=3 must be rejected like C# Stock MaxQuant"
        );

        // Peak just inside f32_tol_z3 MUST match!
        let m_inside_z3 = target_z3 + f32_tol_z3 - 1e-12;
        let masses_accept_z3 = [m0, m_inside_z3];
        let errors_accept_z3 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_inside_z3)];
        assert_eq!(
            find_first_fitting_mass(&masses_accept_z3, &errors_accept_z3, 0, 3),
            Some(1)
        );
    }

    #[test]
    fn deisotope_ms2_collapses_c13_shifts_z2_chains_to_mh_plus_and_ranks_topx() {
        // Precursor: z = 3 at m/z 600.3000 -> max_frag_z = 2 when higher_charges = true.
        // Stock MaxQuant SpectrumDeIsotoping invariant (Cox, Neuhauser & Mann 2011; verified on
        // PXD029508 Scan 13028/11897 & PXD036307 Scan 11291/4578):
        // Multi-peak z >= 2 fragment C13 isotope envelopes collapse and shift to singly-charged
        // MH+ = (m0 - H+) * z + H+ (839.4127), while un-deisotoped singlet 2+ peaks stay at native 2+ m/z!
        let precursor_mz = 600.3000_f64;
        let precursor_charge = 3_u8;

        // 1) TMT6plex reporter ions < 136.0 Da (must be removed when cutoff = Some(136.0))
        let tmt_126 = (126.127726, 95_000.0_f32);
        let tmt_131 = (131.138180, 88_000.0_f32);

        // 2) Singly-charged y-ion >= 250 Da (M0=275.1190, M1=275.1190+ISOTOPE_DIFF -> summed 4400)
        //    plus sub-250 Da peaks (unconditionally kept by TopXIndices(minMass=250.0) without deisotoping):
        let b1_a = (147.1128_f64, 9_000.0_f32); // rank 0 in [147.11, 247.11]
        let b1_b = (158.0924_f64, 1_500.0_f32); // rank 1 in [147.11, 247.11]
        let b1_c = (185.1285_f64, 600.0_f32); // rank 2 in [147.11, 247.11]
        let y2_m0 = (275.1190_f64, 4_000.0_f32);
        let y2_m1 = (275.1190_f64 + ISOTOPE_DIFF, 400.0_f32);

        // 3) Doubly-charged fragment envelope (z=2) around m/z 420.2100 (neutral ~838 Da < 1000 Da, so M0 > M1):
        //    M0 = 420.2100 (int 6500), M1 = 420.2100 + ISOTOPE_DIFF/2 (int 5000),
        //    M2 = 420.2100 + ISOTOPE_DIFF (int 2200, monotonic decay).
        //    Must collapse and shift to MH+ = (420.2100 - H+) * 2 + H+ = 839.412724 (summed int 13,700)!
        let z2_m0_mz = 420.2100_f64;
        let expected_mh_plus = (z2_m0_mz - MASS_PROTON) * 2.0 + MASS_PROTON;
        let z2_m0 = (z2_m0_mz, 6_500.0_f32);
        let z2_m1 = (z2_m0_mz + ISOTOPE_DIFF / 2.0, 5_000.0_f32);
        let z2_m2 = (z2_m0_mz + ISOTOPE_DIFF, 2_200.0_f32);

        // Other singlet peaks in [375.12, 475.12]:
        let y3_a = (412.2150_f64, 20_000.0_f32);
        let y3_b = (442.2620_f64, 7_000.0_f32);
        let y3_c = (445.2800_f64, 2_000.0_f32);

        // 4) Discrete uncollapsed residual precursor isotopes j=-2, 0, +4 (z+1) within 20 ppm of 600.3000 + j*MASS_H/3 (must be removed!)
        let prec_m2 = (600.3000_f64 - 2.0 * MASS_H / 3.0, 15_000.0_f32);
        let prec_p0 = (600.3000_f64, 120_000.0_f32);
        let prec_p4 = (600.3000_f64 + 4.0 * MASS_H / 3.0, 30_000.0_f32);

        let raw_peaks = vec![
            tmt_126, tmt_131, b1_a, b1_b, b1_c, y2_m0, y2_m1, y3_a, z2_m0, z2_m1, z2_m2, y3_b,
            y3_c, prec_m2, prec_p0, prec_p4,
        ];

        let scan = MsScan {
            scan_number: ScanNumber(42),
            ms_level: MsLevel::Ms2,
            rt_min: 18.5,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Etd,
            is_centroided: true,
            precursor_mz: Some(precursor_mz),
            isolation_target_mz: None,
            precursor_charge: Some(precursor_charge),
            precursor_intensity: 500_000.0,
            isolation_window: Some((599.6, 601.0)),
            inv_k0: Some(0.98),
            mzs: raw_peaks.iter().map(|p| p.0).collect(),
            intensities: raw_peaks.iter().map(|p| p.1).collect(),
        };

        let mut params = MsmsAnalyzerParams::default_ftms();
        params.topx = 3;
        params.window_da = 100.0;

        let prep = deisotope_ms2_to_peaklist(&scan, &params, Some(136.0));

        assert_eq!(prep.scan_number, ScanNumber(42));
        assert_eq!(prep.precursor_charge, 3);
        assert!(prep.mzs.windows(2).all(|w| w[0] < w[1]));
        assert!(prep.mzs.iter().all(|&m| m >= 136.0));
        assert!(!prep.mzs.iter().any(|&m| (m - prec_m2.0).abs() < 1e-3));
        assert!(!prep.mzs.iter().any(|&m| (m - prec_p0.0).abs() < 1e-3));
        assert!(!prep.mzs.iter().any(|&m| (m - prec_p4.0).abs() < 1e-3));

        assert_eq!(prep.mzs.len(), 8);
        assert!((prep.mzs[0] - 147.1128).abs() < 1e-9);
        assert_eq!(prep.topx_ranks[0], 0);
        assert!((prep.mzs[1] - 158.0924).abs() < 1e-9);
        assert_eq!(prep.topx_ranks[1], 1);
        assert!((prep.mzs[2] - 185.1285).abs() < 1e-9);
        assert_eq!(prep.topx_ranks[2], 2);
        assert!((prep.mzs[3] - 275.1190).abs() < 2e-4);
        assert!((prep.intensities[3] - 4_400.0).abs() < 1e-2);
        assert!(
            (prep.mzs[7] - expected_mh_plus).abs() < 2e-4,
            "z=2 isotope chain on z=3 precursor must shift to MH+ m/z {expected_mh_plus}, got {}",
            prep.mzs[7]
        );
        assert!((prep.intensities[7] - 13_700.0).abs() < 1e-2);
        // Stock [563] CalcSpecTopx merges final peak [7] (13,700) into Window 3 [4..8) behind 412.215 (20,000) -> rank 1
        assert_eq!(prep.topx_ranks[7], 1);

        // Same MH+ shift invariant holds when higher_charges = false:
        let mut params_no_hc = params.clone();
        params_no_hc.higher_charges = false;
        let prep_mh = deisotope_ms2_to_peaklist(&scan, &params_no_hc, Some(136.0));
        assert_eq!(prep_mh.mzs.len(), 8);
        assert!(
            (prep_mh.mzs[7] - expected_mh_plus).abs() < 2e-4,
            "when higher_charges=false, expected shifted MH+ m/z {expected_mh_plus}, got {}",
            prep_mh.mzs[7]
        );
        assert!((prep_mh.intensities[7] - 13_700.0).abs() < 1e-2);
    }

    #[test]
    fn prepared_ms2_from_apl_preserves_predeisotoped_peaks_and_assigns_0based_topx_ranks() {
        let apl = AplSpectrum {
            header: "RawFile: run01 Index: 777 Precursor: 0".to_string(),
            raw_file: Some("run01".to_string()),
            scan_number: 777,
            precursor_mz: 512.2718,
            charge: 2,
            mzs: vec![210.11, 235.14, 260.17, 290.20, 512.28],
            intensities: vec![100.0, 900.0, 400.0, 700.0, 350.0],
        };

        let prep = prepared_ms2_from_apl(&apl, MassAnalyzer::Ftms, FragMethod::Hcd, 3, 100.0);
        assert_eq!(prep.scan_number, ScanNumber(777));
        assert_eq!(prep.precursor_charge, 2);
        assert!((prep.precursor_mz - 512.2718).abs() < 1e-12);
        // Stock [563] CalcSpecTopx preserves all .apl peaks and merges final peak [4] into [0..5)
        assert_eq!(prep.mzs, vec![210.11, 235.14, 260.17, 290.20, 512.28]);
        assert_eq!(prep.topx_ranks, vec![4, 0, 2, 1, 3]);
    }

    #[test]
    fn try_deisotope_ms2_validates_errors_cleanly() {
        let params = MsmsAnalyzerParams::default_ftms();
        let missing_prec = MsScan {
            ms_level: MsLevel::Ms2,
            precursor_mz: None,
            ..MsScan::default()
        };
        assert_eq!(
            try_deisotope_ms2_to_peaklist(&missing_prec, &params, None),
            Err(Ms1Error::MissingPrecursorMz(ScanNumber(1)))
        );

        let mismatch = MsScan {
            ms_level: MsLevel::Ms2,
            precursor_mz: Some(500.0),
            mzs: vec![200.0, 300.0],
            intensities: vec![100.0],
            ..MsScan::default()
        };
        assert_eq!(
            try_deisotope_ms2_to_peaklist(&mismatch, &params, None),
            Err(Ms1Error::PeakLengthMismatch {
                scan: ScanNumber(1),
                mzs_len: 2,
                intensities_len: 1,
            })
        );
    }

    #[test]
    fn deisotope_ms2_collapses_heavy_z2_fragment_with_1_57x_m1_peak_onto_mh_plus_even_on_z2_precursor(
    ) {
        // Real PXD029508 Scan 4964 (y8(2+) M1/M0 = 1.565) & Scan 13028 (z = 2 precursor with y12(2+)/y13(2+)):
        // Heavy 2+ fragment isotope envelope must collapse (up to 1.75x M1/M0) and shift to MH+ on BOTH z=2 and z=3!
        let y8_2p_m0 = 545.7920_f64;
        let expected_mh_plus = (y8_2p_m0 - MASS_PROTON) * 2.0 + MASS_PROTON;
        let scan = MsScan {
            scan_number: ScanNumber(13028),
            ms_level: MsLevel::Ms2,
            rt_min: 22.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(853.9153),
            isolation_target_mz: None,
            precursor_charge: Some(3),
            precursor_intensity: 200_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![147.1128, y8_2p_m0, y8_2p_m0 + ISOTOPE_DIFF / 2.0],
            intensities: vec![15_000.0, 8_174.0, 12_796.0],
        };
        let params = MsmsAnalyzerParams::default_ftms();
        let prep = deisotope_ms2_to_peaklist(&scan, &params, None);
        assert_eq!(
            prep.mzs.len(),
            2,
            "1.565x M1 peak on heavy 1090 Da 2+ fragment (z=3 precursor) must collapse and shift to MH+, got {:?}",
            prep.mzs
        );
        assert!(
            (prep.mzs[1] - expected_mh_plus).abs() < 5e-5,
            "expected shifted MH+ m/z {expected_mh_plus} on z=3 precursor, got {}",
            prep.mzs[1]
        );
        assert!((prep.intensities[1] - 20_970.0).abs() < 1.0);

        // Stock [5035]: `clusterCharge <= precursorCharge` collapses z=2 clusters onto MH+ on z=2 precursors too
        // (while leaving z=2 clusters uncollapsed on z=1 precursors), and rejects 11.5 ppm offsets (> 10.0 ppm sulphur_tol/2).
        let mut scan_z2_prec = scan.clone();
        scan_z2_prec.precursor_charge = Some(2);
        let prep_z2_prec = deisotope_ms2_to_peaklist(&scan_z2_prec, &params, None);
        assert_eq!(
            prep_z2_prec.mzs.len(),
            2,
            "Stock [5035] clusterCharge <= precursorCharge must collapse z=2 cluster on z=2 precursor"
        );
        let mut scan_z1_prec = scan.clone();
        scan_z1_prec.precursor_charge = Some(1);
        let prep_z1_prec = deisotope_ms2_to_peaklist(&scan_z1_prec, &params, None);
        assert_eq!(
            prep_z1_prec.mzs.len(),
            3,
            "z=1 precursor must leave z=2 cluster uncollapsed as singletons"
        );

        let wide_11_5ppm_m1 = y8_2p_m0 + ISOTOPE_DIFF / 2.0 + y8_2p_m0 * 11.5e-6;
        let mut scan_wide = scan.clone();
        scan_wide.mzs = vec![147.1128, y8_2p_m0, wide_11_5ppm_m1];
        let prep_wide = deisotope_ms2_to_peaklist(&scan_wide, &params, None);
        assert_eq!(
            prep_wide.mzs.len(),
            3,
            "11.5 ppm 2+ offset (> 10.0 ppm sulphur_tol/2) must NOT be collapsed"
        );
    }

    #[test]
    fn deisotope_ms2_excluding_reporters_strips_tmt_channels_and_preserves_ack_diagnostic_ion() {
        // Real Scan 9775 pattern: acK* at 126.09124, TMT6-126..131 + C13 132.1415, y1(P) at 116.0707
        let reporters = [
            126.127726, 127.124761, 128.134436, 129.131471, 130.141145, 131.138180,
        ];
        let scan = MsScan {
            scan_number: ScanNumber(9775),
            ms_level: MsLevel::Ms2,
            rt_min: 30.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(732.3851),
            isolation_target_mz: None,
            precursor_charge: Some(3),
            precursor_intensity: 500_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![
                116.07066, // y1(P) - preserve
                126.09124, // acK* diagnostic - preserve!
                126.12760, // TMT6-126 - strip
                127.12450, // TMT6-127 - strip
                131.13788, // TMT6-131 - strip
                132.10190, // y1(I/L) - preserve!
                132.14150, // TMT6-131 C13 - strip
                143.11790, // acK immonium - preserve
            ],
            intensities: vec![
                15_000.0, 29_210.0, 335_000.0, 325_000.0, 432_000.0, 18_000.0, 25_000.0, 22_000.0,
            ],
        };
        let mut params = MsmsAnalyzerParams::default_ftms();
        params.topx = 12;
        let prep = deisotope_ms2_excluding_reporters(&scan, &params, &reporters, 0.015);
        assert!(
            prep.mzs.iter().any(|&m| (m - 126.09124).abs() < 1e-4),
            "acK* diagnostic ion 126.09124 must be preserved, got {:?}",
            prep.mzs
        );
        assert!(
            prep.mzs.iter().any(|&m| (m - 116.07066).abs() < 1e-4),
            "low-mass y1(P) 116.07066 must be preserved"
        );
        assert!(
            prep.mzs.iter().any(|&m| (m - 132.10190).abs() < 1e-4),
            "y1(I/L) 132.10190 must be preserved"
        );
        assert!(
            !prep.mzs.iter().any(|&m| (m - 126.12760).abs() < 1e-3),
            "TMT6-126 reporter peak must be excluded, got {:?}",
            prep.mzs
        );
        assert!(
            !prep.mzs.iter().any(|&m| (m - 132.14150).abs() < 1e-3),
            "TMT6-131 C13 peak must be excluded, got {:?}",
            prep.mzs
        );
    }

    #[test]
    fn partition_topx_anchors_100da_windows_at_lowest_spectrum_mz_matching_stock_scan_7176() {
        // Stock [563] CalcSpecTopx greedy 100 Th windows re-anchor at the next actual peak > masses[start] + 100.0:
        // [120.08] -> re-anchors at 245.13 -> [245.13, 295.18, 315.20, 340.26] (all <= 345.13)!
        let peaks = vec![
            (120.08_f64, 5_000.0_f32),
            (245.13_f64, 9_000.0_f32),
            (295.18_f64, 8_000.0_f32),
            (315.20_f64, 1_000.0_f32),
            (340.26_f64, 2_000.0_f32),
        ];
        let (mzs, _ints, ranks) = calc_spec_topx_ranks(&peaks, 100.0);
        assert_eq!(mzs, vec![120.08, 245.13, 295.18, 315.20, 340.26]);
        assert_eq!(ranks, vec![0, 0, 1, 3, 2]);
    }

    #[test]
    fn collapse_ms2_isotopes_does_not_steal_1plus_backbone_peak_via_2pct_half_dalton_grass() {
        // Stock [808 / 812 / 814] GetLocalMinima(corr2 = 1.2): a strong 1+ fragment envelope
        // [M0=450.25 (50k), M1=451.2534 (12.5k), M2=452.2567 (1.8k)] with a 3.5k random noise valley
        // at +0.5017 Da splits the z=2 candidate at the 3.5k valley (min(50k, 12.5k)/3.5k = 3.57 >= 1.2 -> len=2),
        // so the monotonic 3-peak z=1 envelope (len=3 > 2) wins and keeps 450.25 at 1+!
        let m0 = 450.2500_f64;
        let scan = MsScan {
            scan_number: ScanNumber(4964),
            ms_level: MsLevel::Ms2,
            rt_min: 18.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(650.3500),
            isolation_target_mz: None,
            precursor_charge: Some(3),
            precursor_intensity: 300_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![
                m0,
                m0 + ISOTOPE_DIFF / 2.0,
                m0 + ISOTOPE_DIFF,
                m0 + 2.0 * ISOTOPE_DIFF,
            ],
            intensities: vec![50_000.0, 3_500.0, 12_500.0, 1_800.0],
        };
        let params = MsmsAnalyzerParams::default_ftms();
        let prep = deisotope_ms2_to_peaklist(&scan, &params, None);
        assert!(
            prep.mzs.iter().any(|&m| (m - m0).abs() < 1e-4),
            "1+ backbone peak {m0} must not be teleported to 2*m0-H+ by half-Dalton valley grass, got {:?}",
            prep.mzs
        );
    }

    #[test]
    fn low_mass_147da_y1_lysine_does_not_absorb_unrelated_50pct_148da_peak_as_c13() {
        // Real Scan 2990 (PXD036307 VAVATPAKK) failure mode: at 147.1128 Da (6 carbons, expected C13 ~ 7%),
        // an unrelated 55% peak at 148.1162 Da (4_000 vs 7_340) is NOT a C13 isotope and must NOT inflate
        // 147.1128 intensity from 7_340 to 11_340 above neighbor 8_280 peaks!
        let y1_k = 147.1128_f64;
        let scan = MsScan {
            scan_number: ScanNumber(2990),
            ms_level: MsLevel::Ms2,
            rt_min: 11.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(478.7924),
            isolation_target_mz: None,
            precursor_charge: Some(2),
            precursor_intensity: 500_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![y1_k, y1_k + ISOTOPE_DIFF],
            intensities: vec![7_340.0, 4_000.0],
        };
        let params = MsmsAnalyzerParams::default_ftms();
        let prep = deisotope_ms2_to_peaklist(&scan, &params, None);
        assert_eq!(
            prep.mzs.len(),
            2,
            "unrelated 55% peak at 148.116 must remain separate from 147.113"
        );
        assert!((prep.intensities[0] - 7_340.0).abs() < 1.0);
    }

    #[test]
    fn deisotope_ms2_removes_only_discrete_precursor_isotopes_within_match_tol_and_collapses_z3_fragments(
    ) {
        use mq_core::chem::MASS_H;

        // Reproduces PXD036307 Scan 6343 & Scan 9162 (z = 3, precursor_mz = 660.9887):
        // 1. Stock [5042] RemovePrecursor removes ONLY the single closest peak within `match_tolerance`
        //    (20 ppm) of discrete `precursor_mz + j * MASS_H / z` (`j = -z ..= z + 1`), preserving
        //    intense co-isolated non-isotope peaks inside ±1.5 Da (660.3654, 660.8455, 661.3291+shift, 661.8249)!
        // 2. Stock [5035] Deisotope collapses `1 <= cluster_z <= precursor_charge` (including z = 3
        //    fragment clusters like y11(3+) at 419.9104 on Scan 9162 and 775.4301(3+) on Scan 6343) to MH+!
        let prec_mz = 660.9887_f64;
        let z3_frag_m0 = 419.9104_f64;
        let expected_z3_mh = (z3_frag_m0 - MASS_PROTON) * 3.0 + MASS_PROTON;

        let scan_etd = MsScan {
            scan_number: ScanNumber(6343),
            ms_level: MsLevel::Ms2,
            rt_min: 22.4,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Etd,
            is_centroided: true,
            precursor_mz: Some(prec_mz),
            isolation_target_mz: Some(prec_mz),
            precursor_charge: Some(3),
            precursor_intensity: 800_000.0,
            isolation_window: Some((660.3, 661.7)),
            inv_k0: None,
            mzs: vec![
                z3_frag_m0,
                z3_frag_m0 + ISOTOPE_DIFF / 3.0,
                z3_frag_m0 + 2.0 * ISOTOPE_DIFF / 3.0,
                660.3654, // co-isolated non-isotope (-0.623 Da) -> MUST KEEP
                660.8455, // co-isolated non-isotope (-0.143 Da) -> MUST KEEP
                660.9854, // discrete j=0 precursor (-5.0 ppm) -> REMOVE on ETD, KEEP on HCD!
                prec_mz + 2.0 * MASS_H / 3.0, // discrete j=+2 precursor (0 ppm) -> REMOVE on ETD!
                661.5500, // co-isolated non-isotope (+0.561 Da) -> MUST KEEP
                661.8249, // co-isolated non-isotope (+0.836 Da) -> MUST KEEP
            ],
            intensities: vec![
                14_000.0, 11_000.0, 4_500.0, 7_997.0, 5_831.0, 1_462.7, 2_100.0, 10_223.5, 2_252.5,
            ],
        };
        let params = MsmsAnalyzerParams::default_ftms();
        let prep = deisotope_ms2_to_peaklist(&scan_etd, &params, None);

        for keep_mz in [660.3654, 660.8455, 661.5500, 661.8249] {
            assert!(
                prep.mzs.iter().any(|&m| (m - keep_mz).abs() < 1e-4),
                "co-isolated non-isotope peak {keep_mz} inside ±1.5 Da must be preserved by Stock [5042], got {:?}",
                prep.mzs
            );
        }
        assert!(
            !prep.mzs.iter().any(|&m| (m - 660.9854).abs() < 1e-3),
            "discrete j=0 precursor peak 660.9854 within 20 ppm must be removed on ETD"
        );
        assert!(
            prep.mzs.iter().any(|&m| (m - expected_z3_mh).abs() < 0.01),
            "z=3 fragment cluster on z=3 precursor must collapse to MH+ ~ {expected_z3_mh}, got {:?}",
            prep.mzs
        );
        let mut scan_hcd = scan_etd;
        scan_hcd.frag = FragMethod::Hcd;
        let prep_hcd = deisotope_ms2_to_peaklist(&scan_hcd, &params, None);
        assert!(
            prep_hcd.mzs.iter().any(|&m| (m - 660.9854).abs() < 1e-3),
            "Stock [4993] PrepareMsms preserves discrete precursor peaks on HCD/CID"
        );
    }

    #[test]
    fn deisotope_ms2_keeps_all_sub_250da_peaks_and_uses_centered_sliding_topx_plus_greedy_calc_spec_topx(
    ) {
        // Exact Stock `MqUtil [2581/2584] TopX(topx=2, window=100.0)` -> `TopXIndices(2, 100.0, 250.0)`
        // + `MsLib [563] CalcSpecTopx(100.0)`:
        // 1. All peaks with m/z < 250.0 Da survive unconditionally into `.apl` (preserving low-mass
        //    scan bounds and a2/b2 ranks), receiving 0-based ranks 0..3 inside Window 1.
        // 2. Above 250.0 Da, CalcSpecTopx re-anchors greedily at the next actual peak > masses[start] + 100.0.
        let scan = MsScan {
            scan_number: ScanNumber(10648),
            ms_level: MsLevel::Ms2,
            rt_min: 30.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(594.2856),
            isolation_target_mz: None,
            precursor_charge: Some(3),
            precursor_intensity: 500_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![
                126.0915, 147.1128, 159.0763, 187.0712, 346.2448, 383.7074, 461.2704,
            ],
            intensities: vec![
                6_125.0, 45_851.0, 35_917.0, 49_436.0, 63_840.0, 21_426.0, 48_128.0,
            ],
        };
        let mut params = MsmsAnalyzerParams::default_ftms();
        params.topx = 2;
        params.window_da = 100.0;

        let prep = deisotope_ms2_to_peaklist(&scan, &params, None);
        assert_eq!(
            prep.mzs.len(),
            7,
            "all 4 peaks < 250 Da and all 3 top-ranked >= 250 Da peaks must survive, got {:?}",
            prep.mzs
        );
        // Stock [563] CalcSpecTopx merges final peak [6] (48,128) into Window 2 [4..7) -> [0, 2, 1]
        assert_eq!(prep.topx_ranks, vec![3, 1, 2, 0, 0, 2, 1]);
    }

    #[test]
    fn deisotope_ms2_averagine_calc_start_inds_ignores_pre_m0_noise_above_1000da_merges_redundancies_and_restricts_precursor_removal_to_etd(
    ) {
        // 1. Stock `[5037] CalcStartInds` + `[2532] GetFullIsotopePatternMzEstimate`:
        //    On a `>= 1000 Da` fragment (`b8 = 1206.6368 Da` on PXD051809 SC=17363), `[812] GetMatches`
        //    does NOT trim pre-argmax peaks (`1206.64 >= 1000`), so a small noise peak at `M - 1` (`1205.6335`)
        //    enters the `1+` cluster `[1205.6335 (8%), 1206.6368 (100%), 1207.6397 (67%), 1208.6426 (24%)]`.
        //    Averagine cosine `Fit [1480]` returns `start_ind = -1`, skipping index 0 and collapsing to
        //    `~1206.6368 Da` (within 0.005 Da), NOT shifting `-1.003 Da` to `1205.6335 Da`!
        // 2. Stock `[5040] RemoveRedundancies`:
        //    A co-present `2+` cluster of the same `b8` fragment (`603.8220, 604.3235`) collapses to
        //    `~1206.6368 Da` and merges with the `1+` peak into ONE deduplicated peak with summed intensity!
        // 3. Stock `[4993] PrepareMsms` (`IL_050a, IL_055b`):
        //    - `RemoveBelow2(10.0)` drops `8.5 Da` noise.
        //    - `doRemovePrecursor = (fragType == ETD)`: HCD keeps a peak at `precursor_mz` (`620.3100`),
        //      whereas ETD removes it!
        let b8_mh = 1206.6368_f64;
        let b8_2p = (b8_mh + MASS_PROTON) * 0.5;
        let prec_mz = 620.3100_f64;
        let hcd_scan = MsScan {
            scan_number: ScanNumber(17363),
            ms_level: MsLevel::Ms2,
            rt_min: 44.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(prec_mz),
            isolation_target_mz: Some(prec_mz),
            precursor_charge: Some(3),
            precursor_intensity: 1e6,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![
                8.5000, // < 10.0 Da -> removed by RemoveBelow2(10.0)
                b8_2p,
                b8_2p + 0.5 * 1.00287,
                prec_mz, // HCD -> MUST NOT remove precursor peak!
                b8_mh - 1.00335,
                b8_mh,
                b8_mh + 1.00287,
                b8_mh + 2.0 * 1.00287,
            ],
            intensities: vec![
                5_000.0, 20_000.0, 13_400.0, 15_000.0, 8_000.0, 100_000.0, 67_000.0, 24_000.0,
            ],
        };
        let params = MsmsAnalyzerParams::default_ftms();
        let prep_hcd = deisotope_ms2_to_peaklist(&hcd_scan, &params, None);

        assert!(
            !prep_hcd.mzs.iter().any(|&m| m < 10.0),
            "RemoveBelow2(10.0) must drop < 10 Da peaks, got {:?}",
            prep_hcd.mzs
        );
        assert!(
            prep_hcd.mzs.iter().any(|&m| (m - prec_mz).abs() < 1e-4),
            "Stock [4993] HCD must NOT remove precursor peak {prec_mz}, got {:?}",
            prep_hcd.mzs
        );
        let near_b8: Vec<(f64, f32)> = prep_hcd
            .mzs
            .iter()
            .copied()
            .zip(prep_hcd.intensities.iter().copied())
            .filter(|&(m, _)| (m - b8_mh).abs() < 1.5)
            .collect();
        assert_eq!(
            near_b8.len(),
            1,
            "1+ and 2+ clusters of b8 must collapse via CalcStartInds and merge into 1 peak via RemoveRedundancies, got {near_b8:?}"
        );
        assert!(
            (near_b8[0].0 - b8_mh).abs() < 0.005,
            "CalcStartInds (start_ind=-1) must preserve monoisotopic b8={b8_mh:.4} without -1 Da shift, got {:.4}",
            near_b8[0].0
        );

        let mut etd_scan = hcd_scan;
        etd_scan.frag = FragMethod::Etd;
        let prep_etd = deisotope_ms2_to_peaklist(&etd_scan, &params, None);
        assert!(
            !prep_etd.mzs.iter().any(|&m| (m - prec_mz).abs() < 1e-3),
            "Stock [4993] ETD MUST remove precursor peak {prec_mz}, got {:?}",
            prep_etd.mzs
        );
    }

    #[test]
    fn deisotope_ms2_preserves_and_collapses_upper_half_of_over_100_peak_connected_cluster() {
        // Stock MsLib `[808] SplitIsotopeCluster` + `[807] ImproveIsotopeClusterIndices`
        // (reproducing PXD051809 sc=15790 `_SFFQIM(ox)FK(ac)IETK_`):
        // When a connected MS2 cluster has > 100 peaks (e.g. 108 peaks chained within 1.1 Da),
        // Stock splits into BOTH `cluster[..mid]` AND `cluster[mid..]` with `charge = 0` so
        // 2+ fragment envelopes in the upper half (`indices >= 54`) are still recursively deisotoped to MH+!
        let step_z4 = ISOTOPE_DIFF * 0.25;
        let mut mzs = Vec::with_capacity(110);
        let mut intensities = Vec::with_capacity(110);
        for i in 0..84_usize {
            mzs.push(300.0 + (i as f64) * step_z4);
            // Sawtooth non-Averagine grass intensities that chain into one connected component
            intensities.push(if i % 2 == 0 { 1_200.0 } else { 80.0 });
        }
        // Connect smoothly into an intense 2+ fragment isotope envelope in the upper half (`indices 84..86`)
        let b8_2p = 300.0 + 85.0 * step_z4; // ~321.32 Da (in upper half of 108-peak cluster!)
        let b8_mh = 2.0 * b8_2p - MASS_PROTON; // ~641.63 Da collapsed MH+
        mzs.push(300.0 + 84.0 * step_z4);
        intensities.push(100.0);
        mzs.push(b8_2p);
        intensities.push(250_000.0);
        mzs.push(b8_2p + 0.5 * 1.00287);
        intensities.push(110_000.0);
        mzs.push(b8_2p + 1.00287);
        intensities.push(28_000.0);
        // Extend connected component past 100 peaks total (`108` peaks)
        let tail_base = b8_2p + 1.00287;
        for j in 1..=20_usize {
            mzs.push(tail_base + (j as f64) * step_z4);
            intensities.push(if j % 2 == 0 { 900.0 } else { 70.0 });
        }
        assert!(mzs.len() > 105);

        let scan = MsScan {
            scan_number: ScanNumber(15790),
            ms_level: MsLevel::Ms2,
            rt_min: 38.5,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(812.4200),
            isolation_target_mz: Some(812.4200),
            precursor_charge: Some(2),
            precursor_intensity: 5e6,
            mzs,
            intensities,
            ..MsScan::default()
        };
        let prep = deisotope_ms2_to_peaklist(&scan, &MsmsAnalyzerParams::default_ftms(), None);
        assert!(
            prep.mzs.iter().any(|&m| (m - b8_mh).abs() < 0.01),
            "2+ fragment envelope in upper half (cluster[mid..]) of >100-peak MS2 connected cluster must collapse to MH+={b8_mh:.4}, got {:?}",
            prep.mzs
        );
    }

    #[test]
    fn calc_spec_topx_ranks_merges_final_peak_into_preceding_window_matching_stock() {
        // Stock MsLib `[563] AndromedaScorePositioning::CalcSpecTopx` checks
        // `if (i == n - 1) { Calc(start, i); break; }` BEFORE `if (masses[i] > masses[start] + window)`.
        // Thus a final peak exceeding `masses[start] + 100.0` is ranked inside the preceding
        // `[start..n)` window rather than starting a singleton window with rank 0!
        let peaks_3 = [(100.0, 1000.0_f32), (150.0, 500.0), (250.0, 100.0)];
        let (_, _, ranks_3) = calc_spec_topx_ranks(&peaks_3, 100.0);
        assert_eq!(
            ranks_3,
            vec![0, 1, 2],
            "final peak at 250.0 (> 100.0 + 100.0) must merge into [0..3) with rank 2, not singleton rank 0"
        );

        // Non-final peak at 250.0 DOES start a new window, and the final peak at 400.0 merges with it.
        let peaks_4 = [
            (100.0, 1000.0_f32),
            (150.0, 500.0),
            (250.0, 800.0),
            (400.0, 200.0),
        ];
        let (_, _, ranks_4) = calc_spec_topx_ranks(&peaks_4, 100.0);
        assert_eq!(
            ranks_4,
            vec![0, 1, 0, 1],
            "non-final peak 2 starts new window [2..4) and final peak 3 merges into it with rank 1"
        );
    }
}
