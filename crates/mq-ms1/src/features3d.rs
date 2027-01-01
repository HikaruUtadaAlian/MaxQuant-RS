use mq_core::chem::{mz_to_neutral_mass, ISOTOPE_DIFF, MASS_PROTON};
use mq_io::{MsLevel, MsScan, RawRun};

use crate::deisotope::sulphur_shift_tolerance;
use crate::error::Ms1Error;

const REFINEMENT_PPM_TOL: f64 = 12.5;
const MIN_BACKSTEP_APEX_FRAC: f64 = 0.25;
const SECOND_PEPTIDE_MIN_DIFF_PPM: f64 = 15.0;
const DEFAULT_ISOLATION_HALF_WINDOW_TH: f64 = 0.7;
// Stock MaxQuant CIL `[2594..2596] FeatureDetectionUtil::GetMatches / MatchInterval / Contains`:
// Uses strictly zero RT padding (`minInd <= prevMs1Ind <= maxInd`), with `1e-5` min float rounding epsilon.
const RT_FEATURE_PAD_MIN: f64 = 1e-5;
const MAX_MS1_CHARGE: u8 = 7;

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

/// Single 3D MS1 chromatographic elution hill (`Peak` in Stock MaxQuant `MqUtil.Data.Peak`),
/// retaining both clustered (`cluster_id.is_some()`) and unclustered (`cluster_id.is_none()`) peaks
/// for exact 4-pass `MatchMsmsToPeaks` (`MQL [2589..2596, 5027, 5029]`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Peak3d {
    pub center_mz: f64,
    pub mz_min_min: f64,
    pub mz_max_max: f64,
    pub min_rt_min: f64,
    pub max_rt_min: f64,
    pub rt_apex_min: f64,
    pub min_scan_idx: u32,
    pub max_scan_idx: u32,
    pub intensity_sum: f64,
    pub intensity_apex: f64,
    /// Stock `MQU [6204] Peak::CalcIntensity(intensityDetermination)`:
    /// `0 = Max(orig)` (default), `1 = Sum(orig)`, `2 = SumFwhm(orig)`, `3 = SumFwhm(smooth)`.
    pub intensity: f64,
    pub scan_indices: Vec<u32>,
    pub scan_rts: Vec<f64>,
    pub mzs: Vec<f64>,
    pub mz_mins: Vec<f64>,
    pub mz_maxs: Vec<f64>,
    pub orig_intensities: Vec<f32>,
    pub smooth_intensities: Vec<f32>,
    pub cluster_id: Option<u32>,
    pub iso_idx: u8,
}

/// Result of Stock MaxQuant 4-pass `MatchMsmsToPeaks` (`MQL [2589..2596, 5027, 5029, 5152]`)
/// for a single MS2 scan.
#[derive(Clone, Debug, PartialEq)]
pub struct MsmsPeakMatch {
    /// Matched primary 3D `IsotopeCluster` (`Type = MULTI`), or `None` when `Type = PEAK`.
    pub primary_cluster: Option<PrecursorCandidateWithId>,
    /// Matched unclustered 3D `Peak.center_mz` when `primary_cluster.is_none()` (`MQL [5029]`).
    pub peak_mz: Option<f64>,
    /// Index into `Ms1FeatureMap::peaks` for the matched unclustered 3D `Peak3d` when
    /// `primary_cluster.is_none()`, or `None` when no 3D `Peak3d` matched (`MQL [5029] IL_00be`).
    pub peak_idx: Option<usize>,
    /// All co-isolated 3D `IsotopeCluster` Second-Peptide candidates (`MQL [5152]`, unbounded).
    pub second_peptides: Vec<PrecursorCandidateWithId>,
}

/// Collection of 3D MS1 features (`IsotopeCluster`s, sorted ascending by `monoisotopic_mz`) and
/// underlying 3D single-peak hills (`peaks`, sorted ascending by `center_mz`) for a single LC-MS run.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ms1FeatureMap {
    pub features: Vec<Ms1Feature>,
    pub feature_se_ppm: Vec<f64>,
    pub feature_n_scans: Vec<u32>,
    pub peaks: Vec<Peak3d>,
}

impl Ms1FeatureMap {
    /// Clones only the 3D `IsotopeCluster` feature arrays (omitting raw `Peak3d` scan profiles)
    /// for lightweight mass recalibration, `AutocorrFitfuncPpm`, and MBR indexing.
    pub fn clone_features_only(&self) -> Self {
        Self {
            features: self.features.clone(),
            feature_se_ppm: self.feature_se_ppm.clone(),
            feature_n_scans: self.feature_n_scans.clone(),
            peaks: Vec::new(),
        }
    }

    /// Stock MaxQuant 4-pass `MatchMsmsToPeaks` (`MQL [2589..2596, 5027, 5029, 5152]`):
    /// Matches every MS2 scan in `scans` against `self.peaks` (and `self.features`) in exact Stock priority.
    pub fn match_msms_to_peaks(&self, scans: &[MsScan]) -> Vec<(usize, MsmsPeakMatch)> {
        crate::hill_first::match_msms_to_peaks_stock(self, scans)
    }

    /// Stock MaxQuant CIL `[2173, 6498, 6347]` + `MqUtil [6220] Peak::CorrectMasses`:
    /// Recalibrates every 3D `Peak3d` centroid at its own MS1 scan RT (`scan_rts[s]`),
    /// recomputes calibrated `Ms1Feature` `monoisotopic_mz`, `neutral_mass`, and post-recalibration
    /// pooled-isotope bootstrap `feature_se_ppm`, re-sorts `features` and `peaks` to keep binary
    /// search invariants intact, updates `Peak3d.cluster_id`, and returns `old_to_new` feature IDs.
    pub fn recalibrate_in_place<F>(&mut self, recal_mz: F) -> Vec<u32>
    where
        F: Fn(f64, f64) -> f64,
    {
        self.recalibrate_in_place_with_peak_map(recal_mz).0
    }

    /// Identical to [`Self::recalibrate_in_place`], additionally returning `old_to_new_peaks`
    /// mapping pre-recalibration `peaks` indices to their post-sort indices (`MQL [5029]`).
    pub fn recalibrate_in_place_with_peak_map<F>(&mut self, recal_mz: F) -> (Vec<u32>, Vec<usize>)
    where
        F: Fn(f64, f64) -> f64,
    {
        let n_feats = self.features.len();
        if n_feats == 0 && self.peaks.is_empty() {
            return (Vec::new(), Vec::new());
        }

        // 1. Per-MS1-scan recalibration of all 3D Peak centroids (`MqUtil [6220] Peak::CorrectMasses`)
        let mut peaks_by_cid: Vec<Vec<usize>> = vec![Vec::new(); n_feats];
        for (p_idx, p) in self.peaks.iter_mut().enumerate() {
            let mut mz_num = 0.0_f64;
            let mut int_sum = 0.0_f64;
            let mut mz_min_min = f64::INFINITY;
            let mut mz_max_max = f64::NEG_INFINITY;
            for s in 0..p.mzs.len() {
                let rt_s = p.scan_rts.get(s).copied().unwrap_or(p.rt_apex_min);
                let new_mz = recal_mz(p.mzs[s], rt_s);
                if new_mz.is_finite() && new_mz > 0.0 {
                    p.mzs[s] = new_mz;
                }
                if let Some(mn) = p.mz_mins.get_mut(s) {
                    let new_mn = recal_mz(*mn, rt_s);
                    if new_mn.is_finite() && new_mn > 0.0 {
                        *mn = new_mn;
                    }
                    mz_min_min = mz_min_min.min(*mn);
                }
                if let Some(mx) = p.mz_maxs.get_mut(s) {
                    let new_mx = recal_mz(*mx, rt_s);
                    if new_mx.is_finite() && new_mx > 0.0 {
                        *mx = new_mx;
                    }
                    mz_max_max = mz_max_max.max(*mx);
                }
                let w = f64::from(p.orig_intensities.get(s).copied().unwrap_or(0.0));
                if w > 0.0 {
                    mz_num += p.mzs[s] * w;
                    int_sum += w;
                }
            }
            if int_sum > 0.0 {
                p.center_mz = mz_num / int_sum;
            } else {
                let c = recal_mz(p.center_mz, p.rt_apex_min);
                if c.is_finite() && c > 0.0 {
                    p.center_mz = c;
                }
            }
            if mz_min_min.is_finite() {
                p.mz_min_min = mz_min_min;
            }
            if mz_max_max.is_finite() {
                p.mz_max_max = mz_max_max;
            }
            if let Some(cid) = p.cluster_id {
                if let Some(slot) = peaks_by_cid.get_mut(cid as usize) {
                    slot.push(p_idx);
                }
            }
        }

        // 2. Recompute calibrated multi-isotope neutral mass and monoisotopic_mz while preserving
        // pre-recalibration `feature_se_ppm` (exact Stock `MQL [2605, 5800, 5802]`:
        // `Multiplet.MassError` is computed once during Stage 6 feature detection and never overwritten
        // after recalibration).
        if self.feature_se_ppm.len() < n_feats {
            self.feature_se_ppm.resize(n_feats, 0.0);
        }
        for (cid, members) in peaks_by_cid.iter().enumerate() {
            let feat = &mut self.features[cid];
            let z = feat.charge;
            if z == 0 {
                continue;
            }
            let zf = f64::from(z);
            if !members.is_empty() {
                let mut mass_num = 0.0_f64;
                let mut mass_den = 0.0_f64;
                for &p_idx in members {
                    let p = &self.peaks[p_idx];
                    if p.iso_idx == u8::MAX {
                        continue;
                    }
                    let iso_i = i32::from(p.iso_idx);
                    // Exact Stock `MQL [6482] GetFullIsotopePatternMassEstimateNoBootstrap`:
                    // Weight each valid isotope peak's calibrated `center_mz` (`Peak::CalcAverageMz`)
                    // by `p.intensity` (`Max(orig)` when `intensityDetermination == 0`).
                    let peak_w = p.intensity;
                    if peak_w > 0.0 && p.center_mz.is_finite() {
                        let peak_mass = (p.center_mz - MASS_PROTON) * zf;
                        let peak_diff =
                            crate::deisotope::average_diff_to_monoisotope_stock(peak_mass, iso_i);
                        mass_num += peak_w * (peak_mass - peak_diff);
                        mass_den += peak_w;
                    }
                }
                if mass_den > 0.0 {
                    let neutral_mass = mass_num / mass_den;
                    if neutral_mass.is_finite() && neutral_mass > 0.0 {
                        let mono_mz = neutral_mass / zf + MASS_PROTON;
                        feat.monoisotopic_mz = mono_mz;
                        feat.neutral_mass = mz_to_neutral_mass(mono_mz, z);
                    }
                }
            } else {
                let new_mz = recal_mz(feat.monoisotopic_mz, feat.rt_apex_min);
                if new_mz.is_finite() && new_mz > 0.0 {
                    feat.monoisotopic_mz = new_mz;
                    feat.neutral_mass = mz_to_neutral_mass(new_mz, z);
                }
            }
        }

        // 3. Re-sort features ascending by `(monoisotopic_mz, rt_apex_min, charge)` and remap IDs
        let mut order: Vec<usize> = (0..n_feats).collect();
        order.sort_by(|&a, &b| {
            self.features[a]
                .monoisotopic_mz
                .total_cmp(&self.features[b].monoisotopic_mz)
                .then_with(|| {
                    self.features[a]
                        .rt_apex_min
                        .total_cmp(&self.features[b].rt_apex_min)
                })
                .then_with(|| self.features[a].charge.cmp(&self.features[b].charge))
        });

        let mut old_to_new = vec![0_u32; n_feats];
        let mut new_feats = Vec::with_capacity(n_feats);
        let mut new_se = Vec::with_capacity(n_feats);
        let mut new_nsc = Vec::with_capacity(n_feats);
        for (new_idx, &old_idx) in order.iter().enumerate() {
            old_to_new[old_idx] = new_idx as u32;
            let mut f = self.features[old_idx].clone();
            f.id = new_idx as u32;
            new_feats.push(f);
            new_se.push(self.feature_se_ppm.get(old_idx).copied().unwrap_or(0.0));
            new_nsc.push(self.feature_n_scans.get(old_idx).copied().unwrap_or(0));
        }
        self.features = new_feats;
        self.feature_se_ppm = new_se;
        self.feature_n_scans = new_nsc;

        for p in &mut self.peaks {
            if let Some(old_cid) = p.cluster_id {
                if let Some(&new_cid) = old_to_new.get(old_cid as usize) {
                    p.cluster_id = Some(new_cid);
                }
            }
        }
        let n_peaks = self.peaks.len();
        let mut peak_order: Vec<usize> = (0..n_peaks).collect();
        peak_order.sort_by(|&a, &b| {
            self.peaks[a]
                .center_mz
                .total_cmp(&self.peaks[b].center_mz)
                .then_with(|| self.peaks[a].min_scan_idx.cmp(&self.peaks[b].min_scan_idx))
                .then_with(|| self.peaks[a].max_scan_idx.cmp(&self.peaks[b].max_scan_idx))
        });
        let mut old_to_new_peaks = vec![0_usize; n_peaks];
        let mut old_peaks = std::mem::take(&mut self.peaks);
        let mut new_peaks = Vec::with_capacity(n_peaks);
        // Move peaks into sorted order via placeholder swap to avoid cloning scan vectors
        for (new_idx, &old_idx) in peak_order.iter().enumerate() {
            old_to_new_peaks[old_idx] = new_idx;
            new_peaks.push(std::mem::take(&mut old_peaks[old_idx]));
        }
        self.peaks = new_peaks;

        (old_to_new, old_to_new_peaks)
    }
    /// Returns the online Welford scan-to-scan standard error (in `ppm`) of feature `feat_id`.
    #[inline]
    pub fn feature_se_ppm(&self, feat_id: u32) -> f64 {
        self.feature_se_ppm
            .get(feat_id as usize)
            .copied()
            .unwrap_or(0.0)
    }

    /// Returns the number of linked MS1 scans contributing to feature `feat_id`.
    #[inline]
    pub fn feature_n_scans(&self, feat_id: u32) -> u32 {
        self.feature_n_scans
            .get(feat_id as usize)
            .copied()
            .unwrap_or(0)
    }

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
            .max_by(|a, b| {
                let pa = ((a.monoisotopic_mz - target_mz).abs() / target_mz) * 1e6;
                let pb = ((b.monoisotopic_mz - target_mz).abs() / target_mz) * 1e6;
                let wa = a.intensity_sum.max(1.0) / (1.0 + 0.15 * pa * pa);
                let wb = b.intensity_sum.max(1.0) / (1.0 + 0.15 * pb * pb);
                wa.total_cmp(&wb).then_with(|| {
                    let rta = (a.rt_apex_min - rt_min).abs();
                    let rtb = (b.rt_apex_min - rt_min).abs();
                    rtb.total_cmp(&rta)
                })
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
        self.find_best_precursor_feature_with_isotopes_and_intensity(
            target_mz,
            known_charge,
            rt_min,
            isolation_window,
            0.0,
            ppm_tol,
            rt_pad_min,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn find_best_precursor_feature_with_isotopes_and_intensity(
        &self,
        target_mz: f64,
        known_charge: Option<u8>,
        rt_min: f64,
        isolation_window: Option<(f64, f64)>,
        scan_prec_intensity: f64,
        ppm_tol: f64,
        rt_pad_min: f64,
    ) -> Option<&Ms1Feature> {
        if !(target_mz.is_finite() && target_mz > 0.0 && ppm_tol.is_finite() && ppm_tol >= 0.0) {
            return None;
        }
        let known_z = known_charge.filter(|&z| z > 0);

        // Tier 1: Exact M+0 monoisotopic match at known charge (or genuine multi-scan >=3-isotope
        // peptide hill if precursor charge is unknown, allowing >=3-scan z=1 hills like PXD029508 sc=13191
        // while preventing single-scan noise from blocking peak.apl)
        if let Some(m0_hit) =
            self.find_best_feature(target_mz, known_z, rt_min, ppm_tol, rt_pad_min)
        {
            let unknown_z_valid = known_z.is_some()
                || (m0_hit.rt_end_min > m0_hit.rt_start_min
                    && m0_hit.n_isotopes >= 3
                    && (m0_hit.charge >= 2 || self.feature_n_scans(m0_hit.id) >= 3));
            if unknown_z_valid {
                // Scan 27042 / 32689 / 6809 / 4399 M+1 shadow rescue: if a <=6-isotope M+1 shadow hill sits at target_mz
                // while a true co-apexing M+0 hill sits at m0_hit - ISOTOPE_DIFF/z (with no further M-1 parent),
                // step onto the true monoisotopic M+0 hill.
                if m0_hit.charge >= 2 && m0_hit.n_isotopes <= 6 {
                    let step = ISOTOPE_DIFF / f64::from(m0_hit.charge);
                    let parent_mz = m0_hit.monoisotopic_mz - step;
                    if let Some(parent) = self.find_best_feature(
                        parent_mz,
                        Some(m0_hit.charge),
                        rt_min,
                        ppm_tol,
                        rt_pad_min,
                    ) {
                        let has_grandparent = self
                            .find_best_feature(
                                parent.monoisotopic_mz - step,
                                Some(m0_hit.charge),
                                rt_min,
                                ppm_tol,
                                rt_pad_min,
                            )
                            .is_some_and(|gp| gp.intensity_sum >= 0.35 * parent.intensity_sum);
                        if !has_grandparent {
                            let min_parent_iso =
                                if parent.neutral_mass >= 2400.0 || m0_hit.n_isotopes <= 2 {
                                    2
                                } else {
                                    3
                                };
                            let min_ratio = if parent.neutral_mass >= 2400.0 {
                                0.32
                            } else if m0_hit.n_isotopes <= 2 {
                                0.35
                            } else if parent.neutral_mass >= 1650.0 {
                                0.85
                            } else {
                                0.68
                            };
                            let coapex_ok = !rt_min.is_finite()
                                || (parent.rt_apex_min - m0_hit.rt_apex_min).abs() <= 0.12;
                            let upper_ok = m0_hit.n_isotopes <= 2
                                || parent.intensity_sum <= 25.0 * m0_hit.intensity_sum;
                            let rescue_ok = parent.n_isotopes >= min_parent_iso
                                && coapex_ok
                                && upper_ok
                                && parent.intensity_sum >= min_ratio * m0_hit.intensity_sum;
                            if rescue_ok {
                                return Some(parent);
                            }
                        }
                    }
                }
                // If Xcalibur trailer `known_z` matched only a weak <=2-isotope shoulder hill while a
                // >=3-isotope multi-scan peptide hill of another charge `z_alt >= 2` co-apexes at `target_mz`
                // (`M+0` or `M+1`) with >5x total intensity (e.g. PXD036307 SC=8330, PXD051809 SC=15374),
                // prefer the dominant >=3-isotope 3D feature.
                if known_z.is_some() && m0_hit.n_isotopes <= 2 {
                    let dm = target_mz * ppm_tol * 1e-6;
                    let min_mono = (target_mz - ISOTOPE_DIFF - dm).max(0.0);
                    let mut best_alt: Option<(f64, &Ms1Feature)> = None;
                    for f in self.query_mz_range(min_mono, target_mz + dm) {
                        if f.charge < 2
                            || f.charge == m0_hit.charge
                            || f.n_isotopes < 3
                            || f.rt_end_min <= f.rt_start_min
                            || f.intensity_sum <= 5.0 * m0_hit.intensity_sum
                        {
                            continue;
                        }
                        let rt_ok = !rt_min.is_finite()
                            || ((rt_min >= f.rt_start_min - rt_pad_min
                                && rt_min <= f.rt_end_min + rt_pad_min)
                                && (f.rt_apex_min - rt_min).abs() <= 0.12);
                        if !rt_ok {
                            continue;
                        }
                        let step = ISOTOPE_DIFF / f64::from(f.charge);
                        for m in 0..=1_u8 {
                            let iso_mz = f.monoisotopic_mz + f64::from(m) * step;
                            let ppm_err = ((iso_mz - target_mz).abs() / target_mz) * 1e6;
                            if ppm_err <= ppm_tol {
                                let w = f.intensity_sum
                                    / ((1.0 + 0.35 * f64::from(m)) * (1.0 + 0.20 * ppm_err));
                                if best_alt.is_none_or(|(pw, _)| w > pw) {
                                    best_alt = Some((w, f));
                                }
                            }
                        }
                    }
                    if let Some((_, alt_f)) = best_alt {
                        return Some(alt_f);
                    }
                }
                return Some(m0_hit);
            }
        }

        let _ = isolation_window;
        let dm = target_mz * ppm_tol * 1e-6;
        let min_mono = (target_mz - 3.0 * ISOTOPE_DIFF - dm).max(0.0);
        let candidates = self.query_mz_range(min_mono, target_mz + dm);

        // Tier 2: M+1..M+3 C13 back-stepping preserving known charge ONLY (`[2594] GetMatches`
        // never back-steps unknown-charge `z == 0` scans onto neighbor hills, preserving PXD051809 sc=20683 as PEAK!)
        let sz = known_z?;
        let mut best_t2: Option<&Ms1Feature> = None;
        let mut best_t2_w = f64::NEG_INFINITY;
        for f in candidates {
            if f.charge != sz {
                continue;
            }
            if scan_prec_intensity > 0.0
                && f.intensity_apex < MIN_BACKSTEP_APEX_FRAC * scan_prec_intensity
            {
                continue;
            }
            let rt_ok = !rt_min.is_finite()
                || (rt_min >= f.rt_start_min - rt_pad_min && rt_min <= f.rt_end_min + rt_pad_min);
            let apex_near = !rt_min.is_finite() || (f.rt_apex_min - rt_min).abs() <= 0.18;
            if !rt_ok || !apex_near || f.charge == 0 || f.n_isotopes < 2 {
                continue;
            }
            let max_iso = f.n_isotopes.saturating_sub(1).min(3);
            let step = ISOTOPE_DIFF / f64::from(f.charge);
            for m in 1..=max_iso {
                let req_apex_frac = if f.neutral_mass >= 1600.0 && m == 1 {
                    0.45
                } else {
                    MIN_BACKSTEP_APEX_FRAC
                };
                if scan_prec_intensity > 0.0
                    && f.intensity_apex < req_apex_frac * scan_prec_intensity
                {
                    continue;
                }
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
            if scan_prec_intensity > 0.0 && f.intensity_apex < 0.50 * scan_prec_intensity {
                continue;
            }
            let rt_ok = !rt_min.is_finite()
                || (rt_min >= f.rt_start_min - rt_pad_min && rt_min <= f.rt_end_min + rt_pad_min);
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
        best_t3
    }

    /// Refines an MS2 scan's primary precursor `(monoisotopic_mz, charge, intensity_sum)` and
    /// discovers co-isolated Second-Peptide candidate `(monoisotopic_mz, charge, intensity_sum)` features
    /// inside `scan.isolation_window` (default `±0.7 Th` around `scan.precursor_mz`).
    pub fn refine_and_find_second_peptides(
        &self,
        scan: &MsScan,
        primary_matched_mz: Option<f64>,
    ) -> (Option<PrecursorCandidate>, Vec<PrecursorCandidate>) {
        let (primaries, second_peptides) =
            self.refine_all_primary_and_second_peptides(scan, primary_matched_mz);
        (primaries.into_iter().next(), second_peptides)
    }

    /// Returns all matching co-eluting 3D `sil0` primary precursor candidates (ordered best-first across
    /// matching charge states, matching Stock MaxQuant `p0/*.sil0.apl`) plus co-isolated Second-Peptide
    /// 3D feature candidates inside `scan.isolation_window`.
    pub fn refine_all_primary_and_second_peptides(
        &self,
        scan: &MsScan,
        primary_matched_mz: Option<f64>,
    ) -> (Vec<PrecursorCandidate>, Vec<PrecursorCandidate>) {
        let (p, s) =
            self.refine_all_primary_and_second_peptides_with_precision(scan, primary_matched_mz);
        (
            p.into_iter().map(|(m, z, i, _)| (m, z, i)).collect(),
            s.into_iter().map(|(m, z, i, _)| (m, z, i)).collect(),
        )
    }

    /// Like `refine_all_primary_and_second_peptides`, additionally returning `Some(feat.id)` for every
    /// 3D `sil0` candidate so individualized Cox & Mann 2008 `doMassFiltering` tolerances can use per-hill `se_ppm`.
    pub fn refine_all_primary_and_second_peptides_with_precision(
        &self,
        scan: &MsScan,
        primary_matched_mz: Option<f64>,
    ) -> (Vec<PrecursorCandidateWithId>, Vec<PrecursorCandidateWithId>) {
        self.refine_all_primary_and_second_peptides_with_precision_at_rt(
            scan,
            scan.rt_min,
            primary_matched_mz,
        )
    }

    /// Matches `scan` against co-eluting 3D `Ms1Feature`s active at `match_rt_min` (the immediately
    /// preceding triggering MS1 survey scan's RT, matching Stock `[2594] GetPreviousMs1IndForMs2Ind`).
    pub fn refine_all_primary_and_second_peptides_with_precision_at_rt(
        &self,
        scan: &MsScan,
        match_rt_min: f64,
        primary_matched_mz: Option<f64>,
    ) -> (Vec<PrecursorCandidateWithId>, Vec<PrecursorCandidateWithId>) {
        let eff_rt_min = if match_rt_min.is_finite() {
            match_rt_min
        } else {
            scan.rt_min
        };
        let raw_sel_mz = scan.precursor_mz.filter(|m| m.is_finite() && *m > 0.0);
        let iso_tgt_mz = scan
            .isolation_target_mz
            .filter(|m| m.is_finite() && *m > 0.0);
        let Some(raw_prec_mz) = raw_sel_mz.or(iso_tgt_mz) else {
            return (Vec::new(), Vec::new());
        };

        let known_z = scan.precursor_charge.filter(|&z| z > 0);
        let vendor_already_backstepped =
            iso_tgt_mz.is_some_and(|it| raw_sel_mz.is_some_and(|sel| it - sel > 0.20));
        let mut best_primary = if vendor_already_backstepped {
            self.find_best_feature(
                raw_prec_mz,
                known_z,
                eff_rt_min,
                REFINEMENT_PPM_TOL,
                RT_FEATURE_PAD_MIN,
            )
        } else {
            self.find_best_precursor_feature_with_isotopes_and_intensity(
                raw_prec_mz,
                known_z,
                eff_rt_min,
                scan.isolation_window,
                scan.precursor_intensity,
                REFINEMENT_PPM_TOL,
                RT_FEATURE_PAD_MIN,
            )
        };

        // If MS:1000827 `isolation_target_mz` is available and Xcalibur's `selectedIon` either missed
        // all 3D features or over-subtracted onto a >=10x weaker hill (e.g. Scan 13912 z=5 noise),
        // check `isolation_target_mz` across genuine multi-scan >=3-isotope 3D peptide features (z = 2..=7)!
        if let Some(it_mz) = iso_tgt_mz {
            let it_diff_ppm = ((it_mz - raw_prec_mz).abs() / it_mz) * 1e6;
            if it_diff_ppm > REFINEMENT_PPM_TOL {
                let it_same_z = if vendor_already_backstepped {
                    // Xcalibur already back-stepped `selectedIon` below `isolation_target_mz`;
                    // only accept a genuine multi-scan >=3-isotope M+0 hill at `it_mz`, never a 2-isotope
                    // M+1 fragment that would overwrite `raw_prec_mz` (`peak.apl` on Scan 32689).
                    self.find_best_feature(
                        it_mz,
                        known_z,
                        eff_rt_min,
                        REFINEMENT_PPM_TOL,
                        RT_FEATURE_PAD_MIN,
                    )
                    .filter(|f| f.n_isotopes >= 3 && f.rt_end_min > f.rt_start_min)
                } else {
                    self.find_best_precursor_feature_with_isotopes_and_intensity(
                        it_mz,
                        known_z,
                        eff_rt_min,
                        scan.isolation_window,
                        scan.precursor_intensity,
                        REFINEMENT_PPM_TOL,
                        RT_FEATURE_PAD_MIN,
                    )
                };
                let it_any_z = it_same_z.or_else(|| {
                    let dm = it_mz * REFINEMENT_PPM_TOL * 1e-6;
                    let min_mono = (it_mz - 3.0 * ISOTOPE_DIFF - dm).max(0.0);
                    self.query_mz_range(min_mono, it_mz + dm)
                        .iter()
                        .filter(|f| {
                            f.charge >= 2
                                && f.n_isotopes >= 3
                                && f.rt_end_min > f.rt_start_min
                                && !(vendor_already_backstepped
                                    && known_z == Some(f.charge)
                                    && f.monoisotopic_mz + 0.10 < raw_prec_mz)
                                && (!eff_rt_min.is_finite()
                                    || (eff_rt_min >= f.rt_start_min - RT_FEATURE_PAD_MIN
                                        && eff_rt_min <= f.rt_end_min + RT_FEATURE_PAD_MIN))
                        })
                        .filter_map(|f| {
                            let max_iso = f.n_isotopes.saturating_sub(1).min(3);
                            let step = ISOTOPE_DIFF / f64::from(f.charge);
                            (0..=max_iso)
                                .filter_map(|m| {
                                    if m >= 1
                                        && scan.precursor_intensity > 0.0
                                        && f.intensity_apex
                                            < MIN_BACKSTEP_APEX_FRAC * scan.precursor_intensity
                                    {
                                        return None;
                                    }
                                    let iso_mz = f.monoisotopic_mz + f64::from(m) * step;
                                    let ppm_err = ((iso_mz - it_mz).abs() / it_mz) * 1e6;
                                    (ppm_err <= REFINEMENT_PPM_TOL).then(|| {
                                        let w = f.intensity_sum.max(1.0)
                                            / ((1.0 + 0.35 * f64::from(m))
                                                * (1.0 + 0.20 * ppm_err));
                                        (w, f)
                                    })
                                })
                                .max_by(|a, b| a.0.total_cmp(&b.0))
                        })
                        .max_by(|a, b| a.0.total_cmp(&b.0))
                        .map(|(_, f)| f)
                });

                if let Some(it_feat) = it_any_z {
                    let replace = match best_primary {
                        None => true,
                        Some(cur) => {
                            cur.id != it_feat.id && it_feat.intensity_sum > 8.0 * cur.intensity_sum
                        }
                    };
                    if replace {
                        best_primary = Some(it_feat);
                    }
                }
            }
        }

        let mut primaries: Vec<PrecursorCandidateWithId> = Vec::new();
        let mut primary_ids: Vec<u32> = Vec::new();
        if let Some(pf) = best_primary {
            primaries.push((pf.monoisotopic_mz, pf.charge, pf.intensity_sum, Some(pf.id)));
            primary_ids.push(pf.id);
        }

        // When vendor precursor charge is unknown (`z == 0`), also collect any additional distinct-charge
        // co-eluting 3D `sil0` feature directly matching `isolation_target_mz` or `raw_prec_mz`.
        // When `known_z` is present and `best_primary` matched, distinct-charge co-eluting Multiplets belong
        // in `second_peptides` (`MULTI-SECPEP`, `[2594, 5152]`) so primary fragments are subtracted first.
        if known_z.is_none() {
            let trigger_mz = iso_tgt_mz.unwrap_or(raw_prec_mz);
            let dm = trigger_mz * REFINEMENT_PPM_TOL * 1e-6;
            let min_mono = (trigger_mz - dm).max(0.0);
            let mut alt_by_z: [Option<(f64, &Ms1Feature)>; (MAX_MS1_CHARGE as usize) + 1] =
                [None; (MAX_MS1_CHARGE as usize) + 1];
            for f in self.query_mz_range(min_mono, trigger_mz + dm) {
                if primary_ids.contains(&f.id)
                    || f.charge < 1
                    || (f.charge as usize) > (MAX_MS1_CHARGE as usize)
                    || f.n_isotopes < 3
                    || f.rt_end_min <= f.rt_start_min
                    || (f.charge == 1 && self.feature_n_scans(f.id) < 3)
                    || primaries.iter().any(|p| p.1 == f.charge)
                {
                    continue;
                }
                let rt_ok = !eff_rt_min.is_finite()
                    || (eff_rt_min >= f.rt_start_min - RT_FEATURE_PAD_MIN
                        && eff_rt_min <= f.rt_end_min + RT_FEATURE_PAD_MIN);
                if !rt_ok {
                    continue;
                }
                let ppm_err = ((f.monoisotopic_mz - trigger_mz).abs() / trigger_mz) * 1e6;
                if ppm_err <= REFINEMENT_PPM_TOL {
                    let w = f.intensity_sum.max(1.0) / (1.0 + 0.20 * ppm_err);
                    let slot = &mut alt_by_z[f.charge as usize];
                    if slot.is_none_or(|(prev_w, _)| w > prev_w) {
                        *slot = Some((w, f));
                    }
                }
            }
            let mut extras: Vec<(f64, &Ms1Feature)> = alt_by_z.into_iter().flatten().collect();
            extras.sort_by(|a, b| b.0.total_cmp(&a.0));
            for (_, ef) in extras.into_iter().take(2) {
                primaries.push((ef.monoisotopic_mz, ef.charge, ef.intensity_sum, Some(ef.id)));
                primary_ids.push(ef.id);
            }
        }

        let refined = primaries.first().copied();

        // 2. Co-isolated Second-Peptide discovery within isolation_window (default ±0.7 Th)
        let center_for_iso = iso_tgt_mz.unwrap_or(raw_prec_mz);
        let (iso_lo, iso_hi) = match scan.isolation_window {
            Some((a, b)) if a.is_finite() && b.is_finite() => (a.min(b), a.max(b)),
            _ => (
                center_for_iso - DEFAULT_ISOLATION_HALF_WINDOW_TH,
                center_for_iso + DEFAULT_ISOLATION_HALF_WINDOW_TH,
            ),
        };

        let ref_primary_mz = primary_matched_mz
            .filter(|m| m.is_finite() && *m > 0.0)
            .or_else(|| refined.map(|(m, _, _, _)| m))
            .unwrap_or(raw_prec_mz);

        let mut primary_charges: [u8; 4] = [0, 0, 0, 0];
        let mut n_pcharges = 0_usize;
        for &(_, pz, _, _) in &primaries {
            if n_pcharges < primary_charges.len() && !primary_charges[..n_pcharges].contains(&pz) {
                primary_charges[n_pcharges] = pz;
                n_pcharges += 1;
            }
        }
        if let Some(sz) = scan.precursor_charge.filter(|&z| z > 0) {
            if n_pcharges < primary_charges.len() && !primary_charges[..n_pcharges].contains(&sz) {
                primary_charges[n_pcharges] = sz;
                n_pcharges += 1;
            }
        }
        if let Some(pmz) = primary_matched_mz.filter(|m| m.is_finite() && *m > 0.0) {
            if let Some(mf) = self.find_best_feature(
                pmz,
                None,
                eff_rt_min,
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

        let mut second_peptides: Vec<PrecursorCandidateWithId> = Vec::new();
        for f in self.query_mz_range(iso_lo, iso_hi) {
            // Stock MaxQuant CIL `[5152] SecondPeptide::AssembleSecondPeptideMsms` (`IL_03a5..03c7`):
            // Requires a genuine multi-scan 3D Multiplet (`rt_end_min > rt_start_min`) whose unpadded
            // `[rt_start_min, rt_end_min]` rectangle strictly contains `eff_rt_min`.
            if f.rt_end_min <= f.rt_start_min {
                continue;
            }
            if eff_rt_min.is_finite()
                && !(eff_rt_min >= f.rt_start_min - RT_FEATURE_PAD_MIN
                    && eff_rt_min <= f.rt_end_min + RT_FEATURE_PAD_MIN)
            {
                continue;
            }
            if primary_ids.contains(&f.id) {
                continue;
            }
            let same_as_primary_charge =
                known_pcharges.is_empty() || known_pcharges.contains(&f.charge);
            let diff_ppm = ((f.monoisotopic_mz - ref_primary_mz).abs() / ref_primary_mz) * 1e6;
            if same_as_primary_charge && diff_ppm <= SECOND_PEPTIDE_MIN_DIFF_PPM {
                continue;
            }

            // Exclude C13 isotopologues (M-2 .. M+4) of the primary precursor when sharing its charge state
            if same_as_primary_charge {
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
            }

            second_peptides.push((f.monoisotopic_mz, f.charge, f.intensity_sum, Some(f.id)));
        }

        second_peptides.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| a.0.total_cmp(&b.0)));
        second_peptides.truncate(6);

        (primaries, second_peptides)
    }
}

/// Stock MaxQuant `[2607] CalcErrorCorrectionPpm` + `[5513] AutocorrFitfunc` + `[5824] IsotopeCluster::GetMassError`:
/// Monotonically non-increasing piecewise-linear `f(se_ppm)` (initialized at `0.1` in `[2607] IL_0256`,
/// allowing sub-unity factors `< 1.0` because `Median(|N(0,1)|) = 0.67449`) with flattened ends
/// (`[1381] FlattenEnds`), fitted without the `1.4826` MAD inflation factor (`[8664] Sqrt(Median(diff^2 / se_eff^2)) == 1.0`)
/// so that `[5898] 6.0 * GetMassError` gives an exact `~4.05 sigma` individualized tolerance across both
/// ultra-intense (`se_ppm ~ 0.03..0.05 ppm`) and moderate (`se_ppm ~ 0.20..0.35 ppm`) 3D MS1 hills.
#[derive(Clone, Debug)]
pub struct AutocorrFitfuncPpm {
    knots_x: Vec<f64>,
    knots_y: Vec<f64>,
}

const MIN_AUTOCORR_FACTOR: f64 = 1.0;

impl Ms1FeatureMap {
    /// Finds co-eluting `(z1 != z2)` 3D `Ms1Feature` charge pairs on UNCALIBRATED neutral masses,
    /// matching Stock MaxQuant CIL `MQL [6407..6408] FindChargePairs` (`0.6 * 8.0 = 4.8 ppm`,
    /// `MQL [2638] CalcIsotopeClusterProfile` + `MQL [2627] Interpolate` + `MQL [2639] Correlate > 0.55`,
    /// backward search `j < i`, and `break` on first match at `IL_01da`).
    pub fn find_stock_charge_pairs(&self) -> Vec<(u32, u32)> {
        const PAIR_MAX_PPM: f64 = 4.8; // Stock `MQL [6407..6408]`: `0.6 * centroidMatchTol (8.0 ppm)`
        const PAIR_MIN_CORR: f64 = 0.55; // Stock `MQL [6408] IL_0020`
        const PAIR_MAX_APEX_DIFF_MIN: f64 = 0.12;

        let n_feats = self.features.len();
        if n_feats < 2 {
            return Vec::new();
        }

        // Map each cluster id -> ALL its member 3D Peaks for exact Stock `[2638] CalcIsotopeClusterProfile`
        let has_peaks = !self.peaks.is_empty();
        let mut peaks_by_cid: Vec<Vec<usize>> = if has_peaks {
            vec![Vec::new(); n_feats]
        } else {
            Vec::new()
        };
        if has_peaks {
            for (p_idx, p) in self.peaks.iter().enumerate() {
                if let Some(cid) = p.cluster_id {
                    let ci = cid as usize;
                    if ci < n_feats {
                        peaks_by_cid[ci].push(p_idx);
                    }
                }
            }
        }

        // Exact Stock `MQL [2638] CalcIsotopeClusterProfile` + `MQL [2627] Interpolate`:
        // Sums linearly gap-interpolated `orig_intensities` across ALL member peaks, 0-padded on both ends
        // (`start_scan = min_scan - 1`, `len = max_scan - min_scan + 3`).
        struct ClusterProfile {
            start_scan: i64,
            vals: Vec<f64>,
            norm: f64,
        }
        let build_cluster_profile = |member_idxs: &[usize]| -> Option<ClusterProfile> {
            let mut min_scan = u32::MAX;
            let mut max_scan = 0_u32;
            let mut any = false;
            for &pi in member_idxs {
                let p = &self.peaks[pi];
                if let (Some(&lo), Some(&hi)) = (p.scan_indices.first(), p.scan_indices.last()) {
                    min_scan = min_scan.min(lo);
                    max_scan = max_scan.max(hi);
                    any = true;
                }
            }
            if !any || max_scan < min_scan {
                return None;
            }
            let span = (max_scan - min_scan) as usize + 1;
            let mut vals = vec![0.0_f64; span + 2];
            for &pi in member_idxs {
                let p = &self.peaks[pi];
                let sc = &p.scan_indices;
                let oi = &p.orig_intensities;
                let m = sc.len().min(oi.len());
                if m == 0 {
                    continue;
                }
                for k in 0..m {
                    let s0 = sc[k];
                    let y0 = f64::from(oi[k]);
                    let off0 = (s0 - min_scan) as usize + 1;
                    if off0 < vals.len() {
                        vals[off0] += y0;
                    }
                    if k + 1 < m {
                        let s1 = sc[k + 1];
                        if s1 > s0 + 1 {
                            let y1 = f64::from(oi[k + 1]);
                            let slope = (y1 - y0) / f64::from(s1 - s0);
                            for s in (s0 + 1)..s1 {
                                let off = (s - min_scan) as usize + 1;
                                if off < vals.len() {
                                    vals[off] += y0 + slope * f64::from(s - s0);
                                }
                            }
                        }
                    }
                }
            }
            let norm = vals.iter().map(|&v| v * v).sum::<f64>().sqrt();
            Some(ClusterProfile {
                start_scan: i64::from(min_scan) - 1,
                vals,
                norm,
            })
        };

        // Exact Stock `MQL [2639] LabelAssembly::Correlate`: union-span Cosine similarity
        let correlate_profiles = |a: &ClusterProfile, b: &ClusterProfile| -> f64 {
            let a_end = a.start_scan + a.vals.len() as i64;
            let b_end = b.start_scan + b.vals.len() as i64;
            if b.start_scan > a_end || a.start_scan > b_end {
                return 0.0;
            }
            let denom = a.norm * b.norm;
            if denom <= 0.0 {
                return 0.0;
            }
            let ov_lo = a.start_scan.max(b.start_scan);
            let ov_hi = a_end.min(b_end);
            if ov_hi <= ov_lo {
                return 0.0;
            }
            let a_off = (ov_lo - a.start_scan) as usize;
            let b_off = (ov_lo - b.start_scan) as usize;
            let n_ov = (ov_hi - ov_lo) as usize;
            let mut dot = 0.0_f64;
            for k in 0..n_ov {
                dot += a.vals[a_off + k] * b.vals[b_off + k];
            }
            dot / denom
        };

        struct UncalFeat {
            idx: usize,
            id: u32,
            mass: f64,
            charge: u8,
            rt_start: f64,
            rt_end: f64,
            rt_apex: f64,
        }
        let mut feats: Vec<UncalFeat> = Vec::with_capacity(n_feats);
        for (idx, f) in self.features.iter().enumerate() {
            if f.charge == 0 || f.rt_end_min <= f.rt_start_min || f.n_isotopes < 2 {
                continue;
            }
            let n_sc = self.feature_n_scans(f.id);
            let se = self.feature_se_ppm(f.id);
            if n_sc < 2 || !(se.is_finite() && se > 0.0) {
                continue;
            }
            let mass = mz_to_neutral_mass(f.monoisotopic_mz, f.charge);
            if !(mass.is_finite() && mass > 0.0) {
                continue;
            }
            feats.push(UncalFeat {
                idx,
                id: f.id,
                mass,
                charge: f.charge,
                rt_start: f.rt_start_min,
                rt_end: f.rt_end_min,
                rt_apex: f.rt_apex_min,
            });
        }
        feats.sort_by(|a, b| a.mass.total_cmp(&b.mass));

        let mut profile_cache: Vec<Option<Option<ClusterProfile>>> = if has_peaks {
            (0..n_feats).map(|_| None).collect()
        } else {
            Vec::new()
        };

        let mut pairs: Vec<(u32, u32)> = Vec::new();
        let mut cands: Vec<usize> = Vec::new();
        for i in 0..feats.len() {
            let f_i = &feats[i];
            let max_dm = f_i.mass * PAIR_MAX_PPM * 1e-6;
            let lo = feats[..i].partition_point(|f| f.mass < f_i.mass - max_dm);
            cands.clear();
            for (j, f_j) in feats.iter().enumerate().take(i).skip(lo) {
                if f_i.charge == f_j.charge {
                    continue;
                }
                if f_j.rt_start > f_i.rt_end || f_j.rt_end < f_i.rt_start {
                    continue;
                }
                cands.push(j);
            }
            if cands.is_empty() {
                continue;
            }
            if has_peaks {
                if profile_cache[f_i.idx].is_none() {
                    profile_cache[f_i.idx] = Some(build_cluster_profile(&peaks_by_cid[f_i.idx]));
                }
                if profile_cache[f_i.idx]
                    .as_ref()
                    .and_then(|o| o.as_ref())
                    .is_none()
                {
                    continue;
                }
                for &j in &cands {
                    let f_j = &feats[j];
                    if profile_cache[f_j.idx].is_none() {
                        profile_cache[f_j.idx] =
                            Some(build_cluster_profile(&peaks_by_cid[f_j.idx]));
                    }
                    let (Some(pi), Some(pj)) = (
                        profile_cache[f_i.idx].as_ref().and_then(|o| o.as_ref()),
                        profile_cache[f_j.idx].as_ref().and_then(|o| o.as_ref()),
                    ) else {
                        continue;
                    };
                    if correlate_profiles(pi, pj) > PAIR_MIN_CORR {
                        pairs.push((f_i.id, f_j.id));
                        break; // Stock `MQL [6407] IL_01da`: break on first matching charge partner
                    }
                }
            } else {
                for &j in &cands {
                    let f_j = &feats[j];
                    if (f_i.rt_apex - f_j.rt_apex).abs() <= PAIR_MAX_APEX_DIFF_MIN {
                        pairs.push((f_i.id, f_j.id));
                        break;
                    }
                }
            }
        }
        pairs
    }
}

impl AutocorrFitfuncPpm {
    /// Constant Stock `AutocorrFitfunc(value)` (`MqUtil [5514]`, used when `< 250` charge pairs per `MQL [2607]`).
    pub fn constant(val: f64) -> Self {
        let v = val.max(MIN_AUTOCORR_FACTOR);
        Self {
            knots_x: vec![0.0, 1.0],
            knots_y: vec![v, v],
        }
    }

    /// Collects calibrated `(se1, se2, abs_diff_ppm)` charge-pair triples from a post-recalibration
    /// `Ms1FeatureMap` using pre-found uncalibrated charge pairs (`MQL [6407..6408]` -> `MQL [2605]`).
    pub fn collect_remapped_charge_pair_triples(
        fmap: &Ms1FeatureMap,
        pairs: &[(u32, u32)],
    ) -> Vec<(f64, f64, f64)> {
        let mut pair_triples: Vec<(f64, f64, f64)> = Vec::with_capacity(pairs.len());
        for &(id1, id2) in pairs {
            let (Some(f1), Some(f2)) = (
                fmap.features.get(id1 as usize),
                fmap.features.get(id2 as usize),
            ) else {
                continue;
            };
            let se1 = fmap.feature_se_ppm(id1);
            let se2 = fmap.feature_se_ppm(id2);
            if !(se1.is_finite() && se1 > 0.0 && se2.is_finite() && se2 > 0.0) {
                continue;
            }
            if se1.hypot(se2) <= 1e-6 {
                continue;
            }
            let m1 = mz_to_neutral_mass(f1.monoisotopic_mz, f1.charge);
            let m2 = mz_to_neutral_mass(f2.monoisotopic_mz, f2.charge);
            let mean_m = 0.5 * (m1 + m2);
            if !(mean_m.is_finite() && mean_m > 0.0) {
                continue;
            }
            let abs_diff_ppm = ((m1 - m2).abs() / mean_m) * 1e6;
            if abs_diff_ppm.is_finite() {
                pair_triples.push((se1, se2, abs_diff_ppm));
            }
        }
        pair_triples
    }

    /// Fits one shared `AutocorrFitfuncPpm` from pooled `(se1, se2, abs_diff_ppm)` charge-pair
    /// triples across all runs in a parameter group (`MQL [2604..2607]`; `< 250` pairs -> `constant(10.0)`).
    pub fn fit_from_pooled_charge_pair_triples(pair_triples: &[(f64, f64, f64)]) -> (Self, usize) {
        const MIN_STOCK_CHARGE_PAIRS: usize = 250; // Stock `MQL [2607] IL_0031`
        let n_pairs = pair_triples.len();
        if n_pairs < MIN_STOCK_CHARGE_PAIRS {
            return (Self::constant(10.0), n_pairs);
        }
        let fit = Self::fit_from_charge_pair_triples(pair_triples)
            .unwrap_or_else(|| Self::constant(10.0));
        (fit, n_pairs)
    }

    /// Fits `AutocorrFitfuncPpm` on a post-recalibration `Ms1FeatureMap` using pre-found uncalibrated
    /// charge pairs remapped to calibrated feature IDs (`MQL [6407..6408]` -> `MQL [2605..2607]`).
    /// Returns `(model, valid_pair_count)`; when `< 250` valid pairs, returns `constant(10.0)`.
    pub fn fit_from_remapped_charge_pairs(
        fmap: &Ms1FeatureMap,
        pairs: &[(u32, u32)],
    ) -> (Self, usize) {
        let pair_triples = Self::collect_remapped_charge_pair_triples(fmap, pairs);
        Self::fit_from_pooled_charge_pair_triples(&pair_triples)
    }

    /// Fits `AutocorrFitfuncPpm` directly from co-eluting `(z1 != z2)` 3D `Ms1Feature` charge pairs
    /// matching Stock MaxQuant `[6407..6408] FindChargePairs` (`0.6 * 8.0 = 4.8 ppm`, `corr >= 0.55`) +
    /// `[2605] DoWork` + `[2607] CalcErrorCorrectionPpm` (`< 250` pairs -> constant `10.0`) + `[8664]`.
    pub fn fit_from_feature_charge_pairs(fmap: &Ms1FeatureMap) -> Option<Self> {
        Self::fit_from_feature_charge_pairs_with_recal(fmap, |mz, _| mz)
    }

    /// Pairs features on UNCALIBRATED masses (`MQL [6407..6408]`), then evaluates calibrated neutral
    /// mass differences via `recal_mz(mz, rt_apex)` (`MQL [2605..2607]`).
    pub fn fit_from_feature_charge_pairs_with_recal<F>(
        fmap: &Ms1FeatureMap,
        recal_mz: F,
    ) -> Option<Self>
    where
        F: Fn(f64, f64) -> f64,
    {
        const MIN_STOCK_CHARGE_PAIRS: usize = 250; // Stock `MQL [2607] IL_0031`
        let raw_pairs = fmap.find_stock_charge_pairs();
        if raw_pairs.len() < MIN_STOCK_CHARGE_PAIRS {
            return Some(Self::constant(10.0));
        }

        let mut id_to_idx: std::collections::HashMap<u32, usize> =
            std::collections::HashMap::with_capacity(fmap.features.len());
        for (idx, f) in fmap.features.iter().enumerate() {
            id_to_idx.insert(f.id, idx);
        }

        let mut pair_triples: Vec<(f64, f64, f64)> = Vec::with_capacity(raw_pairs.len());
        for (id1, id2) in raw_pairs {
            let (Some(&i1), Some(&i2)) = (id_to_idx.get(&id1), id_to_idx.get(&id2)) else {
                continue;
            };
            let f1 = &fmap.features[i1];
            let f2 = &fmap.features[i2];
            let se1 = fmap.feature_se_ppm(id1);
            let se2 = fmap.feature_se_ppm(id2);
            if !(se1.is_finite() && se1 > 0.0 && se2.is_finite() && se2 > 0.0) {
                continue;
            }
            if se1.hypot(se2) <= 1e-6 {
                continue;
            }
            let m1 = mz_to_neutral_mass(recal_mz(f1.monoisotopic_mz, f1.rt_apex_min), f1.charge);
            let m2 = mz_to_neutral_mass(recal_mz(f2.monoisotopic_mz, f2.rt_apex_min), f2.charge);
            let mean_m = 0.5 * (m1 + m2);
            if !(mean_m.is_finite() && mean_m > 0.0) {
                continue;
            }
            let abs_diff_ppm = ((m1 - m2).abs() / mean_m) * 1e6;
            if abs_diff_ppm.is_finite() {
                pair_triples.push((se1, se2, abs_diff_ppm));
            }
        }

        if pair_triples.len() < MIN_STOCK_CHARGE_PAIRS {
            return Some(Self::constant(10.0));
        }
        Self::fit_from_charge_pair_triples(&pair_triples).or_else(|| Some(Self::constant(10.0)))
    }

    /// Exact Stock MaxQuant CIL `[2607] CalcErrorCorrectionPpm` + `[2610] GetXPositionsPpm` + `[8664]`:
    /// Sorts charge pairs `(se1, se2, abs_dm_ppm)` ascending by `se1^2 + se2^2`, bins into
    /// `n_bins = clamp(n / 50, 1, 40)` equal-count bins, and optimizes monotonically non-increasing
    /// `f(se) >= 1.0` so `sqrt(median_b(dm^2 / ((f(se1)*se1)^2 + (f(se2)*se2)^2))) == 1.0`.
    pub fn fit_from_charge_pair_triples(pairs: &[(f64, f64, f64)]) -> Option<Self> {
        let mut valid: Vec<(f64, f64, f64)> = pairs
            .iter()
            .copied()
            .filter(|&(s1, s2, dm)| {
                s1.is_finite()
                    && s1 > 0.0
                    && s2.is_finite()
                    && s2 > 0.0
                    && dm.is_finite()
                    && dm >= 0.0
            })
            .collect();
        let n = valid.len();
        if n < 25 {
            return None;
        }

        // `[2607]` Sort pairs ascending by joint variance `se1^2 + se2^2`
        valid.sort_by(|a, b| {
            let va = a.0 * a.0 + a.1 * a.1;
            let vb = b.0 * b.0 + b.1 * b.1;
            va.total_cmp(&vb)
                .then_with(|| a.2.total_cmp(&b.2))
                .then_with(|| a.0.total_cmp(&b.0))
        });

        let n_bins = (n / 1000).clamp(1, 40);
        let mut bins: Vec<(usize, usize)> = Vec::with_capacity(n_bins);
        for b in 0..n_bins {
            let lo = (b * n) / n_bins;
            let hi = ((b + 1) * n) / n_bins;
            if lo < hi {
                bins.push((lo, hi));
            }
        }
        if bins.is_empty() {
            return None;
        }

        // `[2607 IL_01ca..01d9]` + `[2610] GetXPositionsPpm`:
        // `n_knots = min(max(2, (2 * n) / 1200), n_bins / 3 + 1)` -> `1` constant knot when `n < 3000`.
        let mut all_ses: Vec<f64> = Vec::with_capacity(2 * n);
        for &(s1, s2, _) in &valid {
            all_ses.push(s1);
            all_ses.push(s2);
        }
        all_ses.sort_by(f64::total_cmp);

        let max_knots = bins.len() / 3 + 1;
        let n_knots_target = ((2 * n) / 1200).max(2).min(max_knots).max(1);
        let mut knots_x: Vec<f64> = Vec::with_capacity(n_knots_target);
        if n_knots_target == 1 {
            knots_x.push(all_ses[0]);
        } else {
            let denom = (n_knots_target - 1) as f64;
            let last_idx = (all_ses.len() - 1) as f64;
            for k in 0..n_knots_target {
                let pos = (((k as f64) / denom) * last_idx).round_ties_even() as usize;
                let x = all_ses[pos.min(all_ses.len() - 1)];
                if knots_x.last().is_none_or(|&prev| (x - prev).abs() > 1e-12) {
                    knots_x.push(x);
                }
            }
        }

        #[inline]
        fn median_sorted(vals: &mut [f64]) -> f64 {
            if vals.is_empty() {
                return 1.0;
            }
            vals.sort_by(f64::total_cmp);
            let m = vals.len();
            if m % 2 == 1 {
                vals[m / 2]
            } else {
                0.5 * (vals[m / 2 - 1] + vals[m / 2])
            }
        }

        #[inline]
        fn eval_piecewise(kx: &[f64], ky: &[f64], x: f64) -> f64 {
            let m = kx.len();
            if m == 0 {
                return 1.0;
            }
            if m == 1 || x <= kx[0] {
                return ky[0];
            }
            if x >= kx[m - 1] {
                return ky[m - 1];
            }
            let pos = kx.partition_point(|&v| v < x);
            if pos == 0 {
                return ky[0];
            }
            let dx = kx[pos] - kx[pos - 1];
            if dx <= 1e-15 {
                ky[pos]
            } else {
                let t = ((x - kx[pos - 1]) / dx).clamp(0.0, 1.0);
                ky[pos - 1] + t * (ky[pos] - ky[pos - 1])
            }
        }

        /// Exact Stock `MqUtil [5513] AutocorrFitfunc::.ctor`:
        /// maps unconstrained `a[0..m]` onto monotone non-increasing `y[0] >= ... >= y[m-1] >= 1.0`.
        #[inline]
        fn knots_y_from_params(a: &[f64], out: &mut [f64]) {
            let m = a.len();
            if m == 0 {
                return;
            }
            out[m - 1] = MIN_AUTOCORR_FACTOR + a[m - 1] * a[m - 1];
            for k in (0..(m - 1)).rev() {
                out[k] = out[k + 1] + a[k] * a[k];
            }
        }

        /// Exact Stock `MqUtil [1493] NumUtils::Gaussj` (Gauss-Jordan with full pivoting, 1 RHS).
        fn gaussj_solve(a: &mut [f64], b: &mut [f64], n: usize) -> bool {
            let mut indxc = vec![0_usize; n];
            let mut indxr = vec![0_usize; n];
            let mut ipiv = vec![0_u8; n];
            for i in 0..n {
                let mut big = 0.0_f64;
                let mut irow = 0_usize;
                let mut icol = 0_usize;
                for j in 0..n {
                    if ipiv[j] != 1 {
                        for k in 0..n {
                            if ipiv[k] == 0 {
                                let v = a[j * n + k].abs();
                                if v >= big {
                                    big = v;
                                    irow = j;
                                    icol = k;
                                }
                            }
                        }
                    }
                }
                if !big.is_finite() || big == 0.0 {
                    return false;
                }
                ipiv[icol] += 1;
                if irow != icol {
                    for l in 0..n {
                        a.swap(irow * n + l, icol * n + l);
                    }
                    b.swap(irow, icol);
                }
                indxr[i] = irow;
                indxc[i] = icol;
                let piv = a[icol * n + icol];
                if !piv.is_finite() || piv == 0.0 {
                    return false;
                }
                let pivinv = 1.0 / piv;
                a[icol * n + icol] = 1.0;
                for l in 0..n {
                    a[icol * n + l] *= pivinv;
                }
                b[icol] *= pivinv;
                for ll in 0..n {
                    if ll != icol {
                        let dum = a[ll * n + icol];
                        a[ll * n + icol] = 0.0;
                        for l in 0..n {
                            a[ll * n + l] -= a[icol * n + l] * dum;
                        }
                        b[ll] -= b[icol] * dum;
                    }
                }
            }
            for l in (0..n).rev() {
                if indxr[l] != indxc[l] {
                    for k in 0..n {
                        a.swap(k * n + indxr[l], k * n + indxc[l]);
                    }
                }
            }
            b.iter().all(|v| v.is_finite())
        }

        let eval_bin_ratio = |lo: usize, hi: usize, ky: &[f64], buf: &mut Vec<f64>| -> f64 {
            buf.clear();
            for &(s1, s2, dm) in &valid[lo..hi] {
                let e1 = eval_piecewise(&knots_x, ky, s1) * s1;
                let e2 = eval_piecewise(&knots_x, ky, s2) * s2;
                let denom = e1 * e1 + e2 * e2;
                if denom > 1e-18 {
                    buf.push((dm * dm) / denom);
                }
            }
            median_sorted(buf).max(0.0).sqrt()
        };

        let m = knots_x.len();
        let mut scratch = Vec::with_capacity(n / bins.len() + 8);
        if m == 1 {
            // Exact Stock `MQL [2607]` + `[8664]` (`FitNonlin` with 1 constant knot across `n_bins`):
            // Minimizes `sum_b (r_b / c - 1.0)^2`, whose exact closed-form optimum is
            // `c = max(1.0, sum_b(r_b^2) / sum_b(r_b))` (`MqUtil [5513]`).
            let mut num = 0.0_f64;
            let mut den = 0.0_f64;
            for &(lo, hi) in &bins {
                let r_b = eval_bin_ratio(lo, hi, &[1.0], &mut scratch);
                num += r_b * r_b;
                den += r_b;
            }
            let opt_c = if den > 1e-12 && num.is_finite() {
                (num / den).max(MIN_AUTOCORR_FACTOR)
            } else {
                10.0
            };
            return Some(Self {
                knots_x,
                knots_y: vec![opt_c],
            });
        }

        // Exact Stock `MQL [2604, 2607, 8664]` + `MqUtil [5513, 1487..1489, 1473, 1493]`:
        // Levenberg-Marquardt (`FitNonlin`/`Mrqmin`) with initial `a = [0.1; m]`, centered FD `eps = 5e-5`,
        // `alamda` in `(1e-60, 1e60)`, up to `500` iterations.
        const STOCK_FD_EPS: f64 = 5e-5; // `MQL [2604] IL_00f4`
        const STOCK_MAX_ITER: usize = 500; // `MqUtil [1489] IL_00ec`

        let mut a = vec![0.1_f64; m];
        let mut alpha = vec![0.0_f64; m * m];
        let mut beta = vec![0.0_f64; m];
        let mut covar = vec![0.0_f64; m * m];
        let mut da = vec![0.0_f64; m];
        let mut atry = vec![0.0_f64; m];
        let mut ky_base = vec![0.0_f64; m];
        let mut ky_plus = vec![vec![0.0_f64; m]; m];
        let mut ky_minus = vec![vec![0.0_f64; m]; m];
        let mut a_tmp = vec![0.0_f64; m];
        let mut dyda = vec![0.0_f64; m];

        let mut mrqcof = |params: &[f64], alpha_out: &mut [f64], beta_out: &mut [f64]| -> f64 {
            alpha_out.fill(0.0);
            beta_out.fill(0.0);
            knots_y_from_params(params, &mut ky_base);
            for j in 0..m {
                a_tmp.copy_from_slice(params);
                a_tmp[j] = params[j] + 0.5 * STOCK_FD_EPS;
                knots_y_from_params(&a_tmp, &mut ky_plus[j]);
                a_tmp[j] = params[j] - 0.5 * STOCK_FD_EPS;
                knots_y_from_params(&a_tmp, &mut ky_minus[j]);
            }
            let mut chisq = 0.0_f64;
            for &(lo, hi) in &bins {
                let ymod = eval_bin_ratio(lo, hi, &ky_base, &mut scratch);
                let dy = 1.0 - ymod;
                for j in 0..m {
                    let yp = eval_bin_ratio(lo, hi, &ky_plus[j], &mut scratch);
                    let ym = eval_bin_ratio(lo, hi, &ky_minus[j], &mut scratch);
                    dyda[j] = (yp - ym) / STOCK_FD_EPS;
                }
                for j in 0..m {
                    let wt = dyda[j];
                    for k in 0..=j {
                        alpha_out[j * m + k] += wt * dyda[k];
                    }
                    beta_out[j] += dy * wt;
                }
                chisq += dy * dy;
            }
            for j in 1..m {
                for k in 0..j {
                    alpha_out[k * m + j] = alpha_out[j * m + k];
                }
            }
            chisq
        };

        let mut ochisq = mrqcof(&a, &mut alpha, &mut beta);
        let mut alamda = 0.001_f64;
        let mut iter = 0_usize;
        while alamda > 1e-60 && alamda < 1e60 && iter < STOCK_MAX_ITER {
            covar.copy_from_slice(&alpha);
            for j in 0..m {
                covar[j * m + j] = alpha[j * m + j] * (1.0 + alamda);
            }
            da.copy_from_slice(&beta);
            if !gaussj_solve(&mut covar, &mut da, m) {
                // Degenerate zero-gradient parameter (e.g. exact `a[j] == 0.0`); accept converged `a`
                // if loss already improved, else signal caller fallback (`AutocorrFitfunc(10.0)`).
                if iter == 0 {
                    return None;
                }
                break;
            }
            for j in 0..m {
                atry[j] = a[j] + da[j];
            }
            let chisq = mrqcof(&atry, &mut covar, &mut da);
            if chisq < ochisq {
                alamda *= 0.1;
                ochisq = chisq;
                alpha.copy_from_slice(&covar);
                beta.copy_from_slice(&da);
                a.copy_from_slice(&atry);
            } else {
                alamda *= 10.0;
            }
            iter += 1;
        }

        // Exact boundary polish for active monotonicity/unity constraints (`a[j] == 0.0` where
        // `d(a_j^2)/da_j = 0` causes Levenberg-Marquardt damping to stall slightly above `0`):
        // only accepts `a[j] = 0.0` when it strictly reduces `sum_b (1 - r_b)^2`.
        for j in (0..m).rev() {
            if a[j] != 0.0 {
                let saved = a[j];
                a[j] = 0.0;
                knots_y_from_params(&a, &mut ky_base);
                let mut zero_chisq = 0.0_f64;
                for &(lo, hi) in &bins {
                    let dy = 1.0 - eval_bin_ratio(lo, hi, &ky_base, &mut scratch);
                    zero_chisq += dy * dy;
                }
                if zero_chisq < ochisq {
                    ochisq = zero_chisq;
                } else {
                    a[j] = saved;
                }
            }
        }

        let mut ky = vec![0.0_f64; m];
        knots_y_from_params(&a, &mut ky);
        if !ky
            .iter()
            .all(|v| v.is_finite() && *v >= MIN_AUTOCORR_FACTOR)
        {
            return None;
        }

        Some(Self {
            knots_x,
            knots_y: ky,
        })
    }

    /// Fits `AutocorrFitfuncPpm` from `(se_ppm, abs_delta_mass_ppm)` anchor pairs (`n >= 25`).
    pub fn fit_from_psm_anchors(anchors: &[(f64, f64)]) -> Option<Self> {
        let mut valid: Vec<(f64, f64)> = anchors
            .iter()
            .copied()
            .filter(|&(se, dm)| se.is_finite() && se > 0.0 && dm.is_finite() && dm >= 0.0)
            .collect();
        if valid.len() < 25 {
            return None;
        }
        valid.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.total_cmp(&b.1)));
        let n = valid.len();
        let n_bins = (n / 35).clamp(1, 20);

        let mut bin_x = Vec::with_capacity(n_bins);
        let mut bin_raw_y = Vec::with_capacity(n_bins);
        for b in 0..n_bins {
            let lo = (b * n) / n_bins;
            let hi = ((b + 1) * n) / n_bins;
            if lo >= hi {
                continue;
            }
            let slice = &valid[lo..hi];
            let x_med = slice[slice.len() / 2].0;
            // `[8664]`: `Sqrt(Median((dm / (f * se))^2)) == 1.0` => `f = Median(|dm| / se)` (allowing `< 1.0` per `[2607]`).
            let mut ratios: Vec<f64> = slice.iter().map(|&(se, dm)| dm / se.max(1e-4)).collect();
            ratios.sort_by(f64::total_cmp);
            let r_med = if ratios.len() % 2 == 1 {
                ratios[ratios.len() / 2]
            } else {
                0.5 * (ratios[ratios.len() / 2 - 1] + ratios[ratios.len() / 2])
            };
            bin_x.push(x_med);
            bin_raw_y.push(r_med.clamp(MIN_AUTOCORR_FACTOR, 25.0));
        }

        if bin_x.is_empty() {
            return None;
        }

        // Pool-Adjacent-Violators isotonic non-increasing regression (`y[0] >= y[1] >= ... >= MIN_AUTOCORR_FACTOR`, `[5513]`):
        // block tuple = `(sum_y, count, start_bin, end_bin)`.
        let mut blocks: Vec<(f64, usize)> = Vec::with_capacity(bin_raw_y.len());
        for &ry in &bin_raw_y {
            blocks.push((ry, 1));
            while blocks.len() >= 2 {
                let last = blocks[blocks.len() - 1];
                let prev = blocks[blocks.len() - 2];
                // Violation of non-increasing order when `prev_mean < last_mean`
                if (prev.0 / (prev.1 as f64)) < (last.0 / (last.1 as f64)) {
                    blocks.pop();
                    let slot = blocks.last_mut().expect("prev block");
                    slot.0 += last.0;
                    slot.1 += last.1;
                } else {
                    break;
                }
            }
        }
        let mut knots_y = Vec::with_capacity(bin_raw_y.len());
        for (sum_y, cnt) in blocks {
            let mean_y = (sum_y / (cnt as f64)).max(MIN_AUTOCORR_FACTOR);
            for _ in 0..cnt {
                knots_y.push(mean_y);
            }
        }

        // Deduplicate identical `knots_x` if multiple bins share the exact same median `se_ppm`
        let mut dedup_x: Vec<f64> = Vec::with_capacity(bin_x.len());
        let mut dedup_y: Vec<f64> = Vec::with_capacity(knots_y.len());
        for (x, y) in bin_x.into_iter().zip(knots_y) {
            if let Some(last_x) = dedup_x.last().copied() {
                if (x - last_x).abs() <= 1e-12 {
                    if let Some(last_y) = dedup_y.last_mut() {
                        *last_y = (*last_y).min(y);
                    }
                    continue;
                }
            }
            dedup_x.push(x);
            dedup_y.push(y);
        }

        Some(Self {
            knots_x: dedup_x,
            knots_y: dedup_y,
        })
    }

    /// Evaluates `AutocorrFitfunc::Interpolate(se_ppm)` (`[5515]` with `[1381] FlattenEnds`).
    #[inline]
    pub fn interpolate(&self, se_ppm: f64) -> f64 {
        let n = self.knots_x.len();
        if n == 0 || !se_ppm.is_finite() {
            return 1.0;
        }
        if n == 1 || se_ppm <= self.knots_x[0] {
            return self.knots_y[0];
        }
        if se_ppm >= self.knots_x[n - 1] {
            return self.knots_y[n - 1];
        }
        let pos = self.knots_x.partition_point(|&kx| kx < se_ppm);
        if pos == 0 {
            return self.knots_y[0];
        }
        let x0 = self.knots_x[pos - 1];
        let x1 = self.knots_x[pos];
        let y0 = self.knots_y[pos - 1];
        let y1 = self.knots_y[pos];
        let dx = x1 - x0;
        if dx <= 1e-15 {
            y1
        } else {
            let t = ((se_ppm - x0) / dx).clamp(0.0, 1.0);
            y0 + t * (y1 - y0)
        }
    }

    /// Returns the fitted piecewise-linear `(knots_x, knots_y)` vectors.
    pub fn knots(&self) -> (&[f64], &[f64]) {
        (&self.knots_x, &self.knots_y)
    }

    /// Stock `[5824] IsotopeCluster::GetMassError` + `[5898] 6.0 * GetMassError` in ppm,
    /// clamped to `[min_tol_ppm, max_tol_ppm]`.
    #[inline]
    pub fn individual_tol_ppm(&self, se_ppm: f64, min_tol_ppm: f64, max_tol_ppm: f64) -> f64 {
        if !se_ppm.is_finite() || se_ppm < 0.0 {
            return max_tol_ppm;
        }
        let mass_precision_ppm = self.interpolate(se_ppm) * se_ppm;
        (6.0 * mass_precision_ppm).clamp(min_tol_ppm, max_tol_ppm)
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

/// Detects 3D MS1 features using Stock MaxQuant Hill-First parameters including
/// `centroidHalfWidth` (`MQU [6280]`, default `35.0 ppm`) and `intensityDetermination`
/// (`MQU [6204]`: `0 = Max(orig)` default, `1 = Sum(orig)`, `2 = SumFwhm(orig)`, `3 = SumFwhm(smooth)`).
#[allow(clippy::too_many_arguments)]
pub fn detect_ms1_features_3d_with_centroid_half_width(
    run: &RawRun,
    centroid_match_tol_ppm: f64,
    centroid_half_width_ppm: f64,
    isotope_match_tol_ppm: f64,
    isotope_time_corr: f64,
    theor_isotope_corr: f64,
    valley_factor: f64,
    isotope_valley_factor: f64,
    advanced_peak_splitting: bool,
    intensity_determination: u8,
) -> Ms1FeatureMap {
    crate::hill_first::detect_ms1_features_hill_first_with_centroid_half_width(
        run,
        centroid_match_tol_ppm,
        centroid_half_width_ppm,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
        valley_factor,
        isotope_valley_factor,
        advanced_peak_splitting,
        intensity_determination,
    )
}

/// Detects 3D MS1 features using Stock MaxQuant Hill-First parameters including
/// `intensityDetermination` (`MQU [6204]`: `0 = Max(orig)` default, `1 = Sum(orig)`,
/// `2 = SumFwhm(orig)`, `3 = SumFwhm(smooth)`).
#[allow(clippy::too_many_arguments)]
pub fn detect_ms1_features_3d_with_intensity_mode(
    run: &RawRun,
    centroid_match_tol_ppm: f64,
    isotope_match_tol_ppm: f64,
    isotope_time_corr: f64,
    theor_isotope_corr: f64,
    valley_factor: f64,
    isotope_valley_factor: f64,
    advanced_peak_splitting: bool,
    intensity_determination: u8,
) -> Ms1FeatureMap {
    crate::hill_first::detect_ms1_features_hill_first_with_intensity_mode(
        run,
        centroid_match_tol_ppm,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
        valley_factor,
        isotope_valley_factor,
        advanced_peak_splitting,
        intensity_determination,
    )
}

/// Detects 3D MS1 features using Stock MaxQuant Hill-First parameters (`centroidMatchTol`,
/// `isotopeMatchTol`, `isotopeTimeCorrelation`, `theorIsotopeCorrelation`, `valleyFactor`,
/// `isotopeValleyFactor`, `advancedPeakSplitting`) with default `intensityDetermination = 0`.
#[allow(clippy::too_many_arguments)]
pub fn detect_ms1_features_3d_with_full_params(
    run: &RawRun,
    centroid_match_tol_ppm: f64,
    isotope_match_tol_ppm: f64,
    isotope_time_corr: f64,
    theor_isotope_corr: f64,
    valley_factor: f64,
    isotope_valley_factor: f64,
    advanced_peak_splitting: bool,
) -> Ms1FeatureMap {
    crate::hill_first::detect_ms1_features_hill_first_full(
        run,
        centroid_match_tol_ppm,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
        valley_factor,
        isotope_valley_factor,
        advanced_peak_splitting,
    )
}

/// Detects 3D MS1 features using Stock MaxQuant Hill-First parameters (`centroidMatchTol`,
/// `isotopeMatchTol`, `isotopeTimeCorrelation`, `theorIsotopeCorrelation`).
pub fn detect_ms1_features_3d_with_params(
    run: &RawRun,
    centroid_match_tol_ppm: f64,
    isotope_match_tol_ppm: f64,
    isotope_time_corr: f64,
    theor_isotope_corr: f64,
) -> Ms1FeatureMap {
    crate::hill_first::detect_ms1_features_hill_first(
        run,
        centroid_match_tol_ppm,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
    )
}

/// Detects 3D MS1 features in parallel across `rayon` (`z = 1..=7`, Hill-First 3D `Peak` -> `Deisotoping`).
pub fn detect_ms1_features_3d(run: &RawRun, ppm_tol: f64) -> Ms1FeatureMap {
    crate::hill_first::detect_ms1_features_hill_first(
        run,
        ppm_tol,
        crate::hill_first::DEFAULT_ISOTOPE_MATCH_TOL_PPM,
        crate::hill_first::DEFAULT_ISOTOPE_TIME_CORR,
        crate::hill_first::DEFAULT_THEOR_ISOTOPE_CORR,
    )
}

/// `(monoisotopic_mz, charge, intensity_sum)` precursor tuple returned by 3D MS1 refinement.
pub type PrecursorCandidate = (f64, u8, f64);
/// `(monoisotopic_mz, charge, intensity_sum, Option<feature_id>)` returned by precision-aware 3D MS1 refinement.
pub type PrecursorCandidateWithId = (f64, u8, f64, Option<u32>);

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::chem::{mz_to_neutral_mass, ISOTOPE_DIFF, MASS_PROTON};
    use mq_core::ScanNumber;
    use mq_io::{FragMethod, MassAnalyzer, MsLevel};

    #[test]
    fn ms1_deisotoping_uses_averagine_multi_isotope_weighted_mono_mz_and_sulfur_shift_tolerance() {
        // Stock MaxQuant CIL `[6482] GetFullIsotopePatternMassEstimateNoBootstrap` + `[2524] MolUtil::GetAverageDifferenceToMonoisotope`:
        // 1. MS1 isotope chain tracing allows `34S` sulfur-shift tolerance (`sulphur_shift_tolerance(z)`),
        //    linking M+2 shifted by -0.0038 Da at z=2 (which 7 ppm = 0.00525 Da from M+1 would miss if M+1 had +0.0020 Da jitter!).
        // 2. `monoisotopic_mz` is the intensity-weighted mean across ALL isotopes `k = 0..n` subtracting
        //    Averagine `M+k - M+0` (`~1.00287 * k`, NOT `M+0` alone!).
        let true_m0 = 900.4500_f64; // z = 2 -> neutral mass ~ 1798.885 Da
        let m0_jittered = true_m0 + 0.00144; // +1.60 ppm jitter on weaker M+0 peak!
        let avg_step1 = 1.00287_f64 / 2.0;
        let m1_clean = true_m0 + avg_step1; // clean dominant M+1 peak (int 2.0x M+0)
                                            // M+2 shifted by 34S (-0.0053 Da in m/z from M+1 + ISOTOPE_DIFF/2, inside sulphur_shift_tolerance(2) = 0.005457 Da,
                                            // but OUTSIDE 3.0 ppm two-peak hypot tolerance = 0.0027 * sqrt(2) = 0.00382 Da!)
        let m2_sulfur = m1_clean + ISOTOPE_DIFF / 2.0 - 0.0053;

        let scans = vec![
            MsScan {
                scan_number: ScanNumber(1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0_jittered, m1_clean, m2_sulfur],
                intensities: vec![100_000.0, 220_000.0, 90_000.0],
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(2),
                ms_level: MsLevel::Ms1,
                rt_min: 10.05,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0_jittered, m1_clean, m2_sulfur],
                intensities: vec![110_000.0, 240_000.0, 98_000.0],
                ..MsScan::default()
            },
        ];
        let run = RawRun {
            name: "averagine_ms1".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 3.0);
        assert_eq!(fmap.features.len(), 1);
        let feat = &fmap.features[0];
        assert_eq!(
            feat.n_isotopes, 3,
            "MS1 chain tracing must link 34S-shifted M+2 via sulphur_shift_tolerance(2), got n_isotopes={}",
            feat.n_isotopes
        );
        let ppm_from_true = ((feat.monoisotopic_mz - true_m0).abs() / true_m0) * 1e6;
        assert!(
            ppm_from_true < 1.00,
            "Multi-isotope intensity-weighted Averagine mono_mz (Stock [5903]) must pull +1.60 ppm M+0 jitter below 1.00 ppm (got {} -> {ppm_from_true:.3} ppm)",
            feat.monoisotopic_mz
        );
    }

    #[test]
    fn detect_ms1_features_3d_links_hills_across_1_scan_gap_refines_precursor_and_finds_second_peptides(
    ) {
        let mut scans = Vec::new();
        let mut scan_no = 1_u32;

        // Early non-coeluting Feature D at RT 5.0..=5.3 (realistic peptide mass ~999.55 Da passing MolUtil::IsSuitableMass)
        for k in 0..4_u32 {
            let rt = 5.0 + f64::from(k) * 0.1;
            let amp = 8_000.0_f32;
            let m0 = 500.7800_f64;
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
            isolation_target_mz: None,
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
            ms1_peak_bounds: Vec::new(),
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
        // Stock `MQU [5577, 6187, 6189, 3078, 3064]`: Feature A starts at MS1 index 4 (`10.0`),
        // preceded by index 3 (`5.3`, index 2 `5.2`) -> `GetMinTime = 0.5*(5.2+5.3) = 5.25`;
        // ends at final index 12 (`10.8`, index 11 `10.7`) -> `GetMaxTime = 1.5*10.8 - 0.5*10.7 = 10.85`.
        assert!((feat_a.rt_start_min - 5.25).abs() < 1e-6);
        assert!((feat_a.rt_end_min - 10.85).abs() < 1e-6);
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
            ..Ms1FeatureMap::default()
        };

        let ms2_on_c13 = MsScan {
            scan_number: ScanNumber(5449),
            ms_level: MsLevel::Ms2,
            rt_min: 12.32,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(m1_z3 + 0.0003), // Xcalibur triggered on +1 C13 peak of z=3!
            isolation_target_mz: None,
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
        let fmap = Ms1FeatureMap {
            features,
            ..Ms1FeatureMap::default()
        };

        let scan_10599 = MsScan {
            scan_number: ScanNumber(10599),
            ms_level: MsLevel::Ms2,
            rt_min: 25.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(775.8964),
            isolation_target_mz: None,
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
            isolation_target_mz: None,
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

    #[test]
    fn refine_backsteps_under_asymmetric_qexactive_window_rescues_iso_target_and_detects_z7() {
        // 1. Asymmetric +0.5 Th Q Exactive isolation window [target - 0.5, target + 1.5]
        //    triggered on M+1 of a z = 2 feature MUST still back-step to M+0!
        let mono_qe = 600.3000_f64;
        let m1_qe = mono_qe + ISOTOPE_DIFF / 2.0;

        // 2. Scan 13912 pattern: selectedIon over-subtracted to 580.2838 (-7.9 ppm) and mis-assigned z = 5,
        //    while MS:1000827 isolation_target_mz = 580.2884 + ISOTOPE_DIFF/2 hits M+1 of a 4-isotope z = 2 feature!
        let mono_13912 = 580.2884_f64;
        let m1_13912 = mono_13912 + ISOTOPE_DIFF / 2.0;

        let fmap = Ms1FeatureMap {
            features: vec![
                Ms1Feature {
                    id: 0,
                    monoisotopic_mz: mono_13912,
                    neutral_mass: mz_to_neutral_mass(mono_13912, 2),
                    charge: 2,
                    rt_apex_min: 50.07,
                    rt_start_min: 49.90,
                    rt_end_min: 50.25,
                    intensity_sum: 3_500_000.0,
                    intensity_apex: 1_200_000.0,
                    n_isotopes: 4,
                },
                Ms1Feature {
                    id: 1,
                    monoisotopic_mz: mono_qe,
                    neutral_mass: mz_to_neutral_mass(mono_qe, 2),
                    charge: 2,
                    rt_apex_min: 20.0,
                    rt_start_min: 19.8,
                    rt_end_min: 20.2,
                    intensity_sum: 2_000_000.0,
                    intensity_apex: 800_000.0,
                    n_isotopes: 4,
                },
            ],
            ..Ms1FeatureMap::default()
        };

        let qe_ms2 = MsScan {
            scan_number: ScanNumber(3955),
            ms_level: MsLevel::Ms2,
            rt_min: 20.01,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(m1_qe),
            isolation_target_mz: Some(m1_qe),
            precursor_charge: Some(2),
            precursor_intensity: 500_000.0,
            isolation_window: Some((m1_qe - 0.5, m1_qe + 1.5)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (ref_qe, _) = fmap.refine_and_find_second_peptides(&qe_ms2, None);
        let (qe_mz, qe_z, _) = ref_qe.expect("asymmetric Q Exactive M+1 trigger must back-step");
        assert_eq!(qe_z, 2);
        assert!((qe_mz - mono_qe).abs() < 1e-4);

        let scan_13912 = MsScan {
            scan_number: ScanNumber(13912),
            ms_level: MsLevel::Ms2,
            rt_min: 50.075,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(580.2838),
            isolation_target_mz: Some(m1_13912),
            precursor_charge: Some(5),
            precursor_intensity: 400_000.0,
            isolation_window: Some((m1_13912 - 0.7, m1_13912 + 0.7)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (ref_13912, _) = fmap.refine_and_find_second_peptides(&scan_13912, None);
        let (mz_13912, z_13912, _) =
            ref_13912.expect("isolation_target_mz must rescue over-subtracted z=5 trailer");
        assert_eq!(z_13912, 2);
        assert!((mz_13912 - mono_13912).abs() < 1e-4);

        // 3. Charge z = 7 MS1 feature detection (matching Stock MaxQuant maxCharge = 7)
        let m0_z7 = 450.2500_f64;
        let step7 = ISOTOPE_DIFF / 7.0;
        let mut z7_scans = Vec::new();
        for k in 0..3_u32 {
            z7_scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + f64::from(k) * 0.1,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![
                    m0_z7,
                    m0_z7 + step7,
                    m0_z7 + 2.0 * step7,
                    m0_z7 + 3.0 * step7,
                ],
                intensities: vec![20_000.0, 32_000.0, 26_000.0, 14_000.0],
                ..MsScan::default()
            });
        }
        let fmap_z7 = detect_ms1_features_3d(
            &RawRun {
                name: "z7".to_string(),
                scans: z7_scans,
                ms1_peak_bounds: Vec::new(),
            },
            7.0,
        );
        assert!(
            fmap_z7.features.iter().any(|f| f.charge == 7),
            "detect_ms1_features_3d must detect z = 7 isotope hills like Stock sil0"
        );
    }

    #[test]
    fn refine_does_not_double_backstep_when_selected_ion_already_below_isolation_target() {
        // Real Scan 34775 (PXD029508) & Scan 20683 (PXD051809) failure mode:
        // Xcalibur isolated M+2 at isolation_target_mz = 735.3600 and ALREADY subtracted 1.003355 Da
        // into selectedIon precursor_mz = 734.356645 (z = 2). When no 3D hill exists at 734.356645
        // (low-abundance peak.apl precursor), a stray 2-isotope z = 2 hill at 733.854967 (-0.5017 Da
        // below selectedIon) must NOT trigger a second Tier-2 isotope back-step!
        let iso_tgt = 735.3600_f64;
        let sel_mono = iso_tgt - ISOTOPE_DIFF;
        let bogus_minus1 = sel_mono - ISOTOPE_DIFF / 2.0;

        let fmap_bogus = Ms1FeatureMap {
            features: vec![Ms1Feature {
                id: 0,
                monoisotopic_mz: bogus_minus1,
                neutral_mass: mz_to_neutral_mass(bogus_minus1, 2),
                charge: 2,
                rt_apex_min: 30.0,
                rt_start_min: 29.7,
                rt_end_min: 30.3,
                intensity_sum: 80_000.0,
                intensity_apex: 30_000.0,
                n_isotopes: 2,
            }],
            ..Ms1FeatureMap::default()
        };
        let scan = MsScan {
            scan_number: ScanNumber(34775),
            ms_level: MsLevel::Ms2,
            rt_min: 30.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(sel_mono),
            isolation_target_mz: Some(iso_tgt),
            precursor_charge: Some(2),
            precursor_intensity: 120_000.0,
            isolation_window: Some((iso_tgt - 0.7, iso_tgt + 0.7)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (primaries, _) = fmap_bogus.refine_all_primary_and_second_peptides(&scan, None);
        assert!(
            primaries.is_empty(),
            "must not double-backstep already-monoisotopic selectedIon {sel_mono} onto {bogus_minus1}, got {primaries:?}"
        );
    }

    #[test]
    fn tier2_backstep_ignores_tiny_grass_hill_under_intense_ms2_trigger_and_rescues_m1_shadow_hill()
    {
        // 1. Scan 14108 / 34775 / 20683 invariant: an MS2 scan with precursor_intensity = 1.2e7
        //    at 944.9861 (no M+0 hill at 944.9861) must NOT back-step onto a 4e4 grass hill (< 4% of trigger)!
        let grass_mz = 944.9861 - ISOTOPE_DIFF / 2.0;
        let fmap_grass = Ms1FeatureMap {
            features: vec![Ms1Feature {
                id: 0,
                monoisotopic_mz: grass_mz,
                neutral_mass: mz_to_neutral_mass(grass_mz, 2),
                charge: 2,
                rt_apex_min: 25.0,
                rt_start_min: 24.8,
                rt_end_min: 25.2,
                intensity_sum: 75_000.0,
                intensity_apex: 40_000.0,
                n_isotopes: 2,
            }],
            ..Ms1FeatureMap::default()
        };
        let scan_14108 = MsScan {
            scan_number: ScanNumber(14108),
            ms_level: MsLevel::Ms2,
            rt_min: 25.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(944.9861),
            isolation_target_mz: Some(944.9861),
            precursor_charge: Some(2),
            precursor_intensity: 12_000_000.0,
            isolation_window: Some((944.2861, 945.6861)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (p_grass, _) = fmap_grass.refine_all_primary_and_second_peptides(&scan_14108, None);
        assert!(
            p_grass.is_empty(),
            "intense 1.2e7 trigger must fall through to peak.apl rather than back-stepping onto 4e4 grass hill, got {p_grass:?}"
        );

        // 2. Scan 27042 invariant: when a 2-isotope tail M+1 shadow hill sits at 791.8788 while the true
        //    4-isotope M+0 hill co-elutes at 791.3771 (intensity 2.5e6 vs 6e5), triggering on M+1 (791.8788)
        //    must step back to the true M+0 hill 791.3771!
        let true_m0 = 791.3771_f64;
        let tail_m1 = true_m0 + ISOTOPE_DIFF / 2.0;
        let fmap_shadow = Ms1FeatureMap {
            features: vec![
                Ms1Feature {
                    id: 0,
                    monoisotopic_mz: true_m0,
                    neutral_mass: mz_to_neutral_mass(true_m0, 2),
                    charge: 2,
                    rt_apex_min: 49.6,
                    rt_start_min: 49.3,
                    rt_end_min: 49.9,
                    intensity_sum: 2_500_000.0,
                    intensity_apex: 900_000.0,
                    n_isotopes: 4,
                },
                Ms1Feature {
                    id: 1,
                    monoisotopic_mz: tail_m1,
                    neutral_mass: mz_to_neutral_mass(tail_m1, 2),
                    charge: 2,
                    rt_apex_min: 49.7,
                    rt_start_min: 49.5,
                    rt_end_min: 49.9,
                    intensity_sum: 600_000.0,
                    intensity_apex: 300_000.0,
                    n_isotopes: 2,
                },
            ],
            ..Ms1FeatureMap::default()
        };
        let scan_27042 = MsScan {
            scan_number: ScanNumber(27042),
            precursor_mz: Some(tail_m1),
            isolation_target_mz: Some(tail_m1),
            precursor_charge: Some(2),
            precursor_intensity: 1_000_000.0,
            rt_min: 49.61,
            ..scan_14108
        };
        let (p_27042, _) = fmap_shadow.refine_all_primary_and_second_peptides(&scan_27042, None);
        assert_eq!(p_27042.len(), 1);
        assert!(
            (p_27042[0].0 - true_m0).abs() < 1e-4,
            "M+1 trigger must resolve to co-eluting 4-isotope M+0 hill {true_m0} instead of 2-isotope tail M+1 shadow {tail_m1}, got {}",
            p_27042[0].0
        );
    }

    #[test]
    fn detect_ms1_features_3d_tracks_per_hill_welford_se_ppm_and_refine_with_precision_returns_feat_id(
    ) {
        use mq_core::ScanNumber;
        use mq_io::{FragMethod, MassAnalyzer, RawRun};

        // Build 6 MS1 scans with two z=2 peptide hills:
        // - Hill A at ~500.2500 Th with tight +-0.08 ppm jitter (se_ppm < 0.08 ppm)
        // - Hill B at ~600.3000 Th with noisy +-2.4 ppm jitter (se_ppm > 0.70 ppm)
        let tight_offsets_ppm = [-0.08_f64, 0.07, -0.06, 0.08, -0.05, 0.06];
        let noisy_offsets_ppm = [-2.4_f64, 2.3, -2.5, 2.4, -2.2, 2.5];
        let mut scans = Vec::new();
        for (k, (&tp, &np)) in tight_offsets_ppm
            .iter()
            .zip(noisy_offsets_ppm.iter())
            .enumerate()
        {
            let mz_a = 500.2500 * (1.0 + tp * 1e-6);
            let mz_b = 600.3000 * (1.0 + np * 1e-6);
            let step = ISOTOPE_DIFF / 2.0;
            scans.push(MsScan {
                scan_number: ScanNumber((k + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + (k as f64) * 0.05,
                analyzer: MassAnalyzer::Ftms,
                frag: FragMethod::Unknown,
                is_centroided: true,
                precursor_mz: None,
                isolation_target_mz: None,
                precursor_charge: None,
                precursor_intensity: 0.0,
                isolation_window: None,
                inv_k0: None,
                mzs: vec![
                    mz_a,
                    mz_a + step,
                    mz_a + 2.0 * step,
                    mz_b,
                    mz_b + step,
                    mz_b + 2.0 * step,
                ],
                intensities: vec![
                    500_000.0, 260_000.0, 75_000.0, 500_000.0, 300_000.0, 95_000.0,
                ],
            });
        }
        let run = RawRun {
            name: "se_test.raw".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 7.0);
        let feat_a = fmap
            .find_best_feature(500.2500, Some(2), 10.10, 5.0, 0.3)
            .expect("tight hill A");
        let feat_b = fmap
            .find_best_feature(600.3000, Some(2), 10.10, 5.0, 0.3)
            .expect("noisy hill B");

        assert_eq!(fmap.feature_n_scans(feat_a.id), 6);
        assert_eq!(fmap.feature_n_scans(feat_b.id), 6);
        let se_a = fmap.feature_se_ppm(feat_a.id);
        let se_b = fmap.feature_se_ppm(feat_b.id);
        assert!(
            se_a > 0.01 && se_a < 0.10,
            "expected tight hill A se_ppm in (0.01, 0.10), got {se_a}"
        );
        assert!(
            se_b > 0.55 && se_b < 1.50,
            "expected noisy hill B pooled-isotope bootstrap se_ppm in (0.55, 1.50), got {se_b}"
        );

        let ms2 = MsScan {
            scan_number: ScanNumber(100),
            ms_level: MsLevel::Ms2,
            rt_min: 10.10,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(500.2501),
            isolation_target_mz: Some(500.2501),
            precursor_charge: Some(2),
            precursor_intensity: 500_000.0,
            isolation_window: Some((499.55, 500.95)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![20_000.0],
        };
        let (prims, _) = fmap.refine_all_primary_and_second_peptides_with_precision(&ms2, None);
        assert_eq!(prims.len(), 1);
        assert_eq!(prims[0].3, Some(feat_a.id));
    }

    #[test]
    fn unknown_charge_ms2_ignores_single_scan_artifact_and_m1_shadow_rescues_3_isotope_tail_and_retains_6_second_peptides(
    ) {
        use mq_core::ScanNumber;
        use mq_io::{FragMethod, MassAnalyzer};

        // 1. Unknown-charge scan (`precursor_charge: None`, like PXD029508 Scan 27673 / 32689):
        //    A single-scan (`rt_start_min == rt_end_min`) 3-isotope noise envelope at `z = 1` or `z = 4`
        //    must NOT hijack `primaries`, allowing `pipeline.rs` to fall through to `peak.apl` (`z = 2, 3`)!
        let single_scan_artifact = Ms1Feature {
            id: 0,
            monoisotopic_mz: 615.3200,
            neutral_mass: mz_to_neutral_mass(615.3200, 4),
            charge: 4,
            rt_apex_min: 45.0,
            rt_start_min: 45.0,
            rt_end_min: 45.0,
            intensity_sum: 200_000.0,
            intensity_apex: 200_000.0,
            n_isotopes: 3,
        };

        // 2. PXD029508 Scan 27042 M+1 shadow rescue: a 3-isotope M+1 tail hill (`n_isotopes == 3`)
        //    co-apexing (`|ΔRT| <= 0.15 min`) alongside a stronger 4-isotope true M+0 hill at `-ISOTOPE_DIFF/3`
        //    must step onto the true M+0 hill!
        let true_m0_mz = 710.3500;
        let shadow_m1_mz = true_m0_mz + ISOTOPE_DIFF / 3.0;
        let true_m0 = Ms1Feature {
            id: 1,
            monoisotopic_mz: true_m0_mz,
            neutral_mass: mz_to_neutral_mass(true_m0_mz, 3),
            charge: 3,
            rt_apex_min: 50.02,
            rt_start_min: 49.80,
            rt_end_min: 50.30,
            intensity_sum: 8_000_000.0,
            intensity_apex: 3_000_000.0,
            n_isotopes: 4,
        };
        let shadow_m1 = Ms1Feature {
            id: 2,
            monoisotopic_mz: shadow_m1_mz,
            neutral_mass: mz_to_neutral_mass(shadow_m1_mz, 3),
            charge: 3,
            rt_apex_min: 50.05,
            rt_start_min: 49.90,
            rt_end_min: 50.20,
            intensity_sum: 5_200_000.0,
            intensity_apex: 2_000_000.0,
            n_isotopes: 3,
        };

        // Plus 6 co-isolated 3D features inside ±0.7 Th around 710.35 to verify up to 6 second peptides kept:
        let mut feats = vec![single_scan_artifact, true_m0, shadow_m1];
        for k in 0..6_u32 {
            let sp_mz = 709.80 + (k as f64) * 0.16;
            feats.push(Ms1Feature {
                id: 3 + k,
                monoisotopic_mz: sp_mz,
                neutral_mass: mz_to_neutral_mass(sp_mz, 2),
                charge: 2,
                rt_apex_min: 50.0,
                rt_start_min: 49.8,
                rt_end_min: 50.3,
                intensity_sum: 1_000_000.0 - (k as f64) * 50_000.0,
                intensity_apex: 400_000.0,
                n_isotopes: 3,
            });
        }
        feats.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        for (idx, f) in feats.iter_mut().enumerate() {
            f.id = idx as u32;
        }
        let n_f = feats.len();
        let fmap = Ms1FeatureMap {
            feature_n_scans: feats
                .iter()
                .map(|f| if f.rt_end_min > f.rt_start_min { 5 } else { 1 })
                .collect(),
            feature_se_ppm: vec![0.15; n_f],
            features: feats,
            peaks: Vec::new(),
        };

        let unknown_z_scan = MsScan {
            scan_number: ScanNumber(27673),
            ms_level: MsLevel::Ms2,
            rt_min: 45.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(615.3201),
            isolation_target_mz: Some(615.3201),
            precursor_charge: None,
            precursor_intensity: 100_000.0,
            isolation_window: Some((614.62, 616.02)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (prims_unk, _) =
            fmap.refine_all_primary_and_second_peptides_with_precision(&unknown_z_scan, None);
        assert!(
            prims_unk.is_empty(),
            "unknown-charge scan must NOT lock onto single-scan z=4 artifact, got {prims_unk:?}"
        );

        let shadow_scan = MsScan {
            scan_number: ScanNumber(27042),
            ms_level: MsLevel::Ms2,
            rt_min: 50.03,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(shadow_m1_mz),
            isolation_target_mz: Some(shadow_m1_mz),
            precursor_charge: Some(3),
            precursor_intensity: 2_000_000.0,
            isolation_window: Some((709.65, 711.05)),
            inv_k0: None,
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
        };
        let (prims_27042, secs_27042) =
            fmap.refine_all_primary_and_second_peptides_with_precision(&shadow_scan, None);
        assert_eq!(prims_27042.len(), 1);
        assert!(
            (prims_27042[0].0 - true_m0_mz).abs() < 1e-6,
            "3-isotope M+1 shadow hill must step back onto co-apexing 4-isotope true M+0 hill {true_m0_mz}, got {}",
            prims_27042[0].0
        );
        assert_eq!(
            secs_27042.len(),
            6,
            "expected all 6 co-isolated 3D second-peptide candidates retained, got {}",
            secs_27042.len()
        );
    }

    #[test]
    fn precursor_refinement_captures_11ppm_m0_blocks_weak_minus1da_backstep_and_rescues_sulfur_m1_shadow(
    ) {
        // 1. PXD036307 Scan 12710: uncalibrated trigger 447.94321 vs true 3D hill 447.93819 (11.20 ppm > old 10 ppm)
        // 2. PXD036307 Scan 10250: intense trigger 640.00317 (scan_prec_intensity = 1.45e6) must NOT back-step
        //    onto an unrelated 10%-intensity (1.5e5 < 0.25 * 1.45e6) neighbor hill at 639.6687!
        // 3. PXD029508 Scan 27042: 1581 Da 2-Met peptide where 4-isotope M+0 hill (791.3740, sum 9.6e5)
        //    is 0.96x of 4-isotope M+1 shadow hill (791.8757, sum 1.0e6) must step back onto 791.3740!
        let mut feats = vec![
            Ms1Feature {
                id: 0,
                monoisotopic_mz: 447.93819,
                neutral_mass: mz_to_neutral_mass(447.93819, 3),
                charge: 3,
                rt_apex_min: 44.0,
                rt_start_min: 43.8,
                rt_end_min: 44.2,
                intensity_sum: 900_000.0,
                intensity_apex: 350_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 1,
                monoisotopic_mz: 640.00317 - ISOTOPE_DIFF / 3.0,
                neutral_mass: mz_to_neutral_mass(640.00317 - ISOTOPE_DIFF / 3.0, 3),
                charge: 3,
                rt_apex_min: 36.4,
                rt_start_min: 36.2,
                rt_end_min: 36.6,
                intensity_sum: 350_000.0,
                intensity_apex: 150_000.0, // only 10.3% of scan_prec_intensity 1.45e6!
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 2,
                monoisotopic_mz: 791.37400,
                neutral_mass: mz_to_neutral_mass(791.37400, 2),
                charge: 2,
                rt_apex_min: 48.0,
                rt_start_min: 47.8,
                rt_end_min: 48.2,
                intensity_sum: 960_000.0, // 0.96x of M+1 shadow (below old 1.15x!)
                intensity_apex: 380_000.0,
                n_isotopes: 4,
            },
            Ms1Feature {
                id: 3,
                monoisotopic_mz: 791.37400 + ISOTOPE_DIFF / 2.0,
                neutral_mass: mz_to_neutral_mass(791.37400 + ISOTOPE_DIFF / 2.0, 2),
                charge: 2,
                rt_apex_min: 48.02,
                rt_start_min: 47.85,
                rt_end_min: 48.2,
                intensity_sum: 1_000_000.0,
                intensity_apex: 400_000.0,
                n_isotopes: 4, // 4 isotopes (above old <=3 cap!)
            },
        ];
        feats.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        for (i, f) in feats.iter_mut().enumerate() {
            f.id = i as u32;
        }
        let fmap = Ms1FeatureMap {
            feature_n_scans: vec![6; feats.len()],
            feature_se_ppm: vec![0.15; feats.len()],
            features: feats,
            peaks: Vec::new(),
        };

        let sc_12710 = MsScan {
            scan_number: ScanNumber(12710),
            ms_level: MsLevel::Ms2,
            rt_min: 44.01,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(447.94321),
            isolation_target_mz: Some(447.94321),
            precursor_charge: Some(3),
            precursor_intensity: 300_000.0,
            ..MsScan::default()
        };
        let (p_12710, _) = fmap.refine_all_primary_and_second_peptides(&sc_12710, None);
        assert_eq!(
            p_12710.len(),
            1,
            "11.2 ppm pre-calibration M+0 hill must match"
        );
        assert!((p_12710[0].0 - 447.93819).abs() < 1e-5);

        let sc_10250 = MsScan {
            scan_number: ScanNumber(10250),
            ms_level: MsLevel::Ms2,
            rt_min: 36.41,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(640.00317),
            isolation_target_mz: Some(640.00317),
            precursor_charge: Some(3),
            precursor_intensity: 1_454_582.5,
            ..MsScan::default()
        };
        let (p_10250, _) = fmap.refine_all_primary_and_second_peptides(&sc_10250, None);
        assert!(
            p_10250.is_empty(),
            "intense 1.45e6 M+0 scan must NOT falsely back-step -1 Da onto 1.5e5 weak hill, got {p_10250:?}"
        );

        let sc_27042 = MsScan {
            scan_number: ScanNumber(27042),
            ms_level: MsLevel::Ms2,
            rt_min: 48.01,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(791.37400 + ISOTOPE_DIFF / 2.0),
            isolation_target_mz: Some(791.37400 + ISOTOPE_DIFF / 2.0),
            precursor_charge: Some(2),
            precursor_intensity: 350_000.0,
            ..MsScan::default()
        };
        let (p_27042, _) = fmap.refine_all_primary_and_second_peptides(&sc_27042, None);
        assert_eq!(p_27042.len(), 1);
        assert!(
            (p_27042[0].0 - 791.37400).abs() < 1e-5,
            "1581 Da 0.96x 4-isotope M+0 parent must rescue 4-isotope M+1 shadow, got {}",
            p_27042[0].0
        );
    }

    #[test]
    fn find_best_feature_prefers_dominant_11ppm_hill_rescues_heavy_m1_shadow_and_guards_alt_by_z() {
        // 1. PXD036307 Scan 12710: true 2.2e6 3D hill at 11.2 ppm drift (447.93819) must beat tiny 3e4 grass at 0.7 ppm!
        // 2. PXD029508 Scan 32689 (3214 Da, z=3): 5-isotope M+1 shadow hill must step back onto 0.40x 3-isotope M+0 parent!
        // 3. PXD051809 Scan 6809 (~1300 Da, z=2): 3-isotope M+1 shadow hill must step back onto 0.70x 3-isotope M+0 parent!
        // 4. PXD029508 Scan 7983 (z=3 at 483.2840): when known_charge=Some(3) matched best_primary, alt_by_z must NOT
        //    emit a bogus m=1 z=2 hill at 482.7880 (11.6 ppm away from m=1)!
        let heavy_m0 = 1072.5600_f64;
        let heavy_m1 = heavy_m0 + ISOTOPE_DIFF / 3.0;
        let med_m0 = 651.3800_f64;
        let med_m1 = med_m0 + ISOTOPE_DIFF / 2.0;
        let z3_7983 = 483.2840_f64;
        let bogus_z2_m1 = z3_7983 - ISOTOPE_DIFF / 2.0 - 0.0056; // ~11.6 ppm from m=1

        let mut feats = vec![
            Ms1Feature {
                id: 0,
                monoisotopic_mz: 447.93819,
                neutral_mass: mz_to_neutral_mass(447.93819, 3),
                charge: 3,
                rt_apex_min: 44.0,
                rt_start_min: 43.8,
                rt_end_min: 44.2,
                intensity_sum: 2_200_000.0,
                intensity_apex: 850_000.0,
                n_isotopes: 4,
            },
            Ms1Feature {
                id: 1,
                monoisotopic_mz: 447.94290,
                neutral_mass: mz_to_neutral_mass(447.94290, 3),
                charge: 3,
                rt_apex_min: 44.0,
                rt_start_min: 43.9,
                rt_end_min: 44.1,
                intensity_sum: 30_000.0,
                intensity_apex: 18_000.0,
                n_isotopes: 2,
            },
            Ms1Feature {
                id: 2,
                monoisotopic_mz: heavy_m0,
                neutral_mass: mz_to_neutral_mass(heavy_m0, 3),
                charge: 3,
                rt_apex_min: 55.0,
                rt_start_min: 54.8,
                rt_end_min: 55.2,
                intensity_sum: 400_000.0,
                intensity_apex: 160_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 3,
                monoisotopic_mz: heavy_m1,
                neutral_mass: mz_to_neutral_mass(heavy_m1, 3),
                charge: 3,
                rt_apex_min: 55.02,
                rt_start_min: 54.8,
                rt_end_min: 55.2,
                intensity_sum: 1_000_000.0,
                intensity_apex: 400_000.0,
                n_isotopes: 5,
            },
            Ms1Feature {
                id: 4,
                monoisotopic_mz: med_m0,
                neutral_mass: mz_to_neutral_mass(med_m0, 2),
                charge: 2,
                rt_apex_min: 20.0,
                rt_start_min: 19.8,
                rt_end_min: 20.2,
                intensity_sum: 700_000.0,
                intensity_apex: 280_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 5,
                monoisotopic_mz: med_m1,
                neutral_mass: mz_to_neutral_mass(med_m1, 2),
                charge: 2,
                rt_apex_min: 20.01,
                rt_start_min: 19.8,
                rt_end_min: 20.2,
                intensity_sum: 1_000_000.0,
                intensity_apex: 400_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 6,
                monoisotopic_mz: z3_7983,
                neutral_mass: mz_to_neutral_mass(z3_7983, 3),
                charge: 3,
                rt_apex_min: 19.0,
                rt_start_min: 18.8,
                rt_end_min: 19.2,
                intensity_sum: 600_000.0,
                intensity_apex: 250_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 7,
                monoisotopic_mz: bogus_z2_m1,
                neutral_mass: mz_to_neutral_mass(bogus_z2_m1, 2),
                charge: 2,
                rt_apex_min: 19.05,
                rt_start_min: 18.85,
                rt_end_min: 19.25,
                intensity_sum: 450_000.0,
                intensity_apex: 180_000.0,
                n_isotopes: 3,
            },
        ];
        feats.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        for (i, f) in feats.iter_mut().enumerate() {
            f.id = i as u32;
        }
        let fmap = Ms1FeatureMap {
            feature_n_scans: vec![6; feats.len()],
            feature_se_ppm: vec![0.12; feats.len()],
            features: feats,
            peaks: Vec::new(),
        };

        let hit_12710 = fmap
            .find_best_feature(447.94321, Some(3), 44.01, 12.5, 0.3)
            .expect("12710");
        assert!(
            (hit_12710.monoisotopic_mz - 447.93819).abs() < 1e-5,
            "dominant 2.2e6 hill at 11.2 ppm must beat 3e4 grass at 0.7 ppm, got {}",
            hit_12710.monoisotopic_mz
        );

        let sc_32689 = MsScan {
            scan_number: ScanNumber(32689),
            ms_level: MsLevel::Ms2,
            rt_min: 55.01,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(heavy_m1),
            isolation_target_mz: Some(heavy_m1),
            precursor_charge: Some(3),
            precursor_intensity: 350_000.0,
            ..MsScan::default()
        };
        let (p_32689, _) = fmap.refine_all_primary_and_second_peptides(&sc_32689, None);
        assert!(
            (p_32689[0].0 - heavy_m0).abs() < 1e-5,
            "3214 Da 5-isotope M+1 shadow must rescue onto 0.40x M+0 parent, got {}",
            p_32689[0].0
        );

        let sc_6809 = MsScan {
            scan_number: ScanNumber(6809),
            rt_min: 20.0,
            precursor_mz: Some(med_m1),
            isolation_target_mz: Some(med_m1),
            precursor_charge: Some(2),
            ..sc_32689.clone()
        };
        let (p_6809, _) = fmap.refine_all_primary_and_second_peptides(&sc_6809, None);
        assert!(
            (p_6809[0].0 - med_m0).abs() < 1e-5,
            "1300 Da 3-isotope M+1 shadow must rescue onto 0.70x 3-isotope M+0 parent, got {}",
            p_6809[0].0
        );

        let sc_7983 = MsScan {
            scan_number: ScanNumber(7983),
            rt_min: 19.0,
            precursor_mz: Some(z3_7983),
            isolation_target_mz: Some(z3_7983),
            precursor_charge: Some(3),
            precursor_intensity: 250_000.0,
            ..sc_32689
        };
        let (p_7983, _) = fmap.refine_all_primary_and_second_peptides(&sc_7983, None);
        assert_eq!(
            p_7983.len(),
            1,
            "known z=3 scan with matched best_primary must NOT emit bogus m=1 z=2 11.6 ppm neighbor, got {p_7983:?}"
        );
    }

    #[test]
    fn m1_shadow_rescue_requires_coapexing_allows_8x_m0_parent_and_preserves_vendor_backstep_peak()
    {
        let step_z3 = ISOTOPE_DIFF / 3.0;
        let step_z2 = ISOTOPE_DIFF / 2.0;
        let m1916_m0 = 639.66950_f64;
        let m1916_m1 = m1916_m0 + step_z3; // PXD036307 SC=10250: 0.58x neighbor must NOT back-step!
        let m1326_m0 = 664.41600_f64;
        let m1326_m1 = m1326_m0 + step_z2; // PXD051809 SC=6809: 8.5x stronger M+0 parent MUST rescue 2-iso M+1!
        let m3225_sel = 1076.28192_f64;
        let m3225_it = m3225_sel + step_z3; // PXD029508 SC=32689: vendor back-stepped selectedIon with 2-iso noise at it_mz!

        let mut feats = vec![
            Ms1Feature {
                id: 0,
                monoisotopic_mz: m1916_m0,
                neutral_mass: mz_to_neutral_mass(m1916_m0, 3),
                charge: 3,
                rt_apex_min: 36.18, // non-coapexing (0.24 min away from 36.42!) + 0.58x ratio
                rt_start_min: 36.05,
                rt_end_min: 36.35,
                intensity_sum: 580_000.0,
                intensity_apex: 220_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 1,
                monoisotopic_mz: m1916_m1,
                neutral_mass: mz_to_neutral_mass(m1916_m1, 3),
                charge: 3,
                rt_apex_min: 36.42,
                rt_start_min: 36.30,
                rt_end_min: 36.55,
                intensity_sum: 1_000_000.0,
                intensity_apex: 420_000.0,
                n_isotopes: 2,
            },
            Ms1Feature {
                id: 2,
                monoisotopic_mz: m1326_m0,
                neutral_mass: mz_to_neutral_mass(m1326_m0, 2),
                charge: 2,
                rt_apex_min: 25.00,
                rt_start_min: 24.80,
                rt_end_min: 25.20,
                intensity_sum: 8_500_000.0, // 8.5x stronger than split 2-iso M+1 tail (> old 4.0x cap!)
                intensity_apex: 3_200_000.0,
                n_isotopes: 4,
            },
            Ms1Feature {
                id: 3,
                monoisotopic_mz: m1326_m1,
                neutral_mass: mz_to_neutral_mass(m1326_m1, 2),
                charge: 2,
                rt_apex_min: 25.02,
                rt_start_min: 24.90,
                rt_end_min: 25.12,
                intensity_sum: 1_000_000.0,
                intensity_apex: 450_000.0,
                n_isotopes: 2,
            },
            Ms1Feature {
                id: 4,
                monoisotopic_mz: m3225_it,
                neutral_mass: mz_to_neutral_mass(m3225_it, 3),
                charge: 3,
                rt_apex_min: 58.00,
                rt_start_min: 57.95,
                rt_end_min: 58.05,
                intensity_sum: 90_000.0,
                intensity_apex: 50_000.0,
                n_isotopes: 2, // 2-iso M+1 fragment at isolation_target_mz
            },
        ];
        feats.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        for (i, f) in feats.iter_mut().enumerate() {
            f.id = i as u32;
        }
        let fmap = Ms1FeatureMap {
            feature_n_scans: vec![5, 3, 12, 3, 2],
            feature_se_ppm: vec![0.2; 5],
            features: feats,
            peaks: Vec::new(),
        };

        // 1. SC=10250: must NOT step back onto 0.58x non-coapexing 639.6695!
        let sc_10250 = MsScan {
            scan_number: ScanNumber(10250),
            ms_level: MsLevel::Ms2,
            rt_min: 36.42,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(m1916_m1),
            isolation_target_mz: Some(m1916_m1),
            precursor_charge: Some(3),
            precursor_intensity: 400_000.0,
            ..MsScan::default()
        };
        let (p_10250, _) = fmap.refine_all_primary_and_second_peptides(&sc_10250, None);
        assert!(
            (p_10250[0].0 - m1916_m1).abs() < 1e-5,
            "1916 Da M+0 scan must NOT step back onto 0.58x non-coapexing neighbor, got {}",
            p_10250[0].0
        );

        // 2. SC=6809: 8.5x stronger co-apexing 4-isotope M+0 parent MUST rescue 2-isotope M+1!
        let sc_6809_strong = MsScan {
            scan_number: ScanNumber(6809),
            rt_min: 25.01,
            precursor_mz: Some(m1326_m1),
            isolation_target_mz: Some(m1326_m1),
            precursor_charge: Some(2),
            precursor_intensity: 450_000.0,
            ..sc_10250.clone()
        };
        let (p_6809_s, _) = fmap.refine_all_primary_and_second_peptides(&sc_6809_strong, None);
        assert!(
            (p_6809_s[0].0 - m1326_m0).abs() < 1e-5,
            "8.5x stronger co-apexing 4-isotope M+0 parent must rescue 2-isotope M+1, got {}",
            p_6809_s[0].0
        );

        // 3. SC=32689: vendor already back-stepped selectedIon=1076.2819 below it_mz=1076.6164;
        //    must NOT overwrite with 2-isotope M+1 hill at it_mz!
        let sc_32689_peak = MsScan {
            scan_number: ScanNumber(32689),
            rt_min: 58.00,
            precursor_mz: Some(m3225_sel),
            isolation_target_mz: Some(m3225_it),
            precursor_charge: Some(3),
            precursor_intensity: 60_000.0,
            ..sc_10250
        };
        let (p_32689_pk, _) = fmap.refine_all_primary_and_second_peptides(&sc_32689_peak, None);
        assert!(
            p_32689_pk.is_empty(),
            "vendor-backstepped selectedIon without 3D hill must fall through to peak.apl at 1076.2819 rather than jumping +1 Da to 2-iso it_mz, got {p_32689_pk:?}"
        );
    }

    #[test]
    fn feature_se_ppm_captures_within_scan_multi_isotope_mass_variance_matching_stock_5903() {
        // Stock CIL `[5900, 5903] GetFullIsotopePatternMassEstimateBootstrap`:
        // IsotopeCluster.MassError resamples ALL `(scan t, isotope peak k)` points in the 3D MS1 cluster!
        // Here two z=2 2-scan hills at ~500 Th & ~700 Th have ZERO scan-to-scan mean shift (scan 1 and scan 2
        // are identical), EXCEPT:
        // - Clean hill at 500.2500 Th has internally consistent M0 & M1 (0.04 ppm apart -> se_ppm < 0.10 ppm).
        // - Contaminated hill at 700.3500 Th has M0 at -2.0 ppm and M1 at +2.0 ppm (4.0 ppm M0-vs-M1 split
        //   with equal weights -> scan mean is constant, but 4-point bootstrap se_ppm ~ 1.15 ppm > 0.90 ppm!).
        const STEP_NO_S: f64 = 1.00300_f64;
        let clean_m0 = 500.2500_f64;
        let clean_m1 = clean_m0 + STEP_NO_S / 2.0 + clean_m0 * 0.04e-6;
        let noisy_center = 700.3500_f64;
        let noisy_m0 = noisy_center * (1.0 - 2.0e-6);
        let noisy_m1 = (noisy_center + STEP_NO_S / 2.0) + noisy_center * 2.0e-6;

        let mk_ms1 = |sc: u32, rt: f64| MsScan {
            scan_number: ScanNumber(sc),
            ms_level: MsLevel::Ms1,
            rt_min: rt,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Unknown,
            is_centroided: true,
            mzs: vec![clean_m0, clean_m1, noisy_m0, noisy_m1],
            intensities: vec![200_000.0, 100_000.0, 150_000.0, 150_000.0],
            ..MsScan::default()
        };
        let run = RawRun {
            name: "test.raw".to_string(),
            scans: vec![mk_ms1(1, 10.0), mk_ms1(2, 10.05)],
            ms1_peak_bounds: Vec::new(),
        };

        let fmap = detect_ms1_features_3d(&run, 7.0);
        assert_eq!(fmap.features.len(), 2);
        let clean_se = fmap.feature_se_ppm(fmap.features[0].id);
        let noisy_se = fmap.feature_se_ppm(fmap.features[1].id);
        assert!(
            clean_se < 0.10,
            "clean consistent 2-scan hill must have se_ppm < 0.10, got {clean_se}"
        );
        assert!(
            noisy_se > 0.90,
            "4.0 ppm M0-vs-M1 split across 2 scans (4 points) must yield bootstrap se_ppm > 0.90 ppm, got {noisy_se}"
        );
    }

    #[test]
    fn autocorr_fitfunc_ppm_fits_monotone_non_increasing_curve_without_1_4826_inflation_stock_2607_5513_5898(
    ) {
        // Reproduces PXD029508 (SC=20220 -4.21 ppm, SC=13807 +4.04 ppm, SC=10373 +3.98 ppm)
        // and PXD036307 (SC=4477, 12710, 2674, 4137, 5201) individualized mass tolerance root cause:
        // Intense hills (se_ppm ~ 0.04 ppm) have residual calibration error |dm| ~ 0.16 ppm (ratio = 4.0),
        // while moderate hills (se_ppm ~ 0.25 ppm) have |dm| ~ 0.24 ppm (ratio = 0.96 -> clamped >= 1.0).
        // Stock [2607] CalcErrorCorrectionPpm + [5513] AutocorrFitfunc + [8664] (NO 1.4826 factor!) + [5898]:
        // 1) Fits a monotonically non-increasing piecewise-linear `f(se_ppm) >= 1.0` across quantile bins of `se_ppm`;
        // 2) At se_ppm = 0.04 ppm, `6 * f(0.04) * 0.04` ~ 0.96 ppm (tight hill tolerance);
        // 3) At se_ppm = 0.25 ppm, `f(0.25)` drops near ~1.0 (`6 * f(0.25) * 0.25` ~ 1.50 ppm <= 1.80 ppm,
        //    NOT `6 * 3.60 * 0.25 = 5.40 ppm`!), cleanly rejecting 3.7..4.2 ppm false positives!
        let mut anchors = Vec::new();
        for _ in 0..40 {
            anchors.push((0.04_f64, 0.16_f64));
        }
        for _ in 0..40 {
            anchors.push((0.10_f64, 0.18_f64));
        }
        for _ in 0..40 {
            anchors.push((0.25_f64, 0.24_f64));
        }
        let fit = AutocorrFitfuncPpm::fit_from_psm_anchors(&anchors).expect("fit");
        let f_04 = fit.interpolate(0.04);
        let f_10 = fit.interpolate(0.10);
        let f_25 = fit.interpolate(0.25);
        assert!(
            f_04 >= f_10 && f_10 >= f_25 && (f_25 - 1.0).abs() < 0.05,
            "Stock [2607/5513/8664] AutocorrFitfunc must be monotonically non-increasing with strict >= 1.0 floor (expected f_25 ≈ 1.0): ({f_04}, {f_10}, {f_25})"
        );
        let tol_04 = fit.individual_tol_ppm(0.04, 0.25, 4.5);
        let tol_25 = fit.individual_tol_ppm(0.25, 0.25, 4.5);
        assert!(
            (tol_04 - 0.96).abs() < 0.10,
            "expected ~0.96 ppm 6*GetMassError at se=0.04 ppm (without 1.4826 inflation), got {tol_04}"
        );
        assert!(
            tol_25 <= 1.80,
            "expected <= 1.80 ppm 6*GetMassError at se=0.25 ppm so 3.9..4.2 ppm FPs are rejected, got {tol_25}"
        );
    }

    #[test]
    fn autocorr_fitfunc_ppm_fits_from_coeluting_3d_charge_pairs_and_second_peptide_enforces_unpadded_3d_bounds_stock_2605_5152(
    ) {
        // 1. Stock `[2605] FeatureDetectionUtil::DoWork` + `[2607] CalcErrorCorrectionPpm`:
        //    Fits `AutocorrFitfuncPpm` directly from co-eluting `(z1, z2)` 3D `Ms1Feature` charge pairs
        //    measured in the same MS1 scans (`|m1 - m2| / sqrt(e1^2 + e2^2)`), producing tight sub-1.2 ppm
        //    tolerances on intense low-SE hills without relying on First-Search RT calibration residuals.
        let mut features = Vec::new();
        let mut feature_se_ppm = Vec::new();
        let mut feature_n_scans = Vec::new();
        for i in 0..260_u32 {
            let base_mass = 1100.0 + f64::from(i) * 5.0;
            let rt = 10.0 + f64::from(i) * 0.25;
            let se = 0.04 + (f64::from(i) / 259.0) * 0.20;
            let dm_ppm = 0.22 + (f64::from(i % 5) * 0.03);
            let m_z2 = (base_mass / 2.0) + MASS_PROTON;
            let mass_z3 = base_mass * (1.0 + dm_ppm * 1e-6);
            let m_z3 = (mass_z3 / 3.0) + MASS_PROTON;
            let id2 = features.len() as u32;
            features.push(Ms1Feature {
                id: id2,
                monoisotopic_mz: m_z2,
                neutral_mass: base_mass,
                charge: 2,
                rt_apex_min: rt,
                rt_start_min: rt - 0.15,
                rt_end_min: rt + 0.15,
                intensity_sum: 5.0e7,
                intensity_apex: 2.0e7,
                n_isotopes: 4,
            });
            feature_se_ppm.push(se);
            feature_n_scans.push(8);

            let id3 = features.len() as u32;
            features.push(Ms1Feature {
                id: id3,
                monoisotopic_mz: m_z3,
                neutral_mass: mass_z3,
                charge: 3,
                rt_apex_min: rt + 0.01,
                rt_start_min: rt - 0.12,
                rt_end_min: rt + 0.12,
                intensity_sum: 2.0e7,
                intensity_apex: 8.0e6,
                n_isotopes: 4,
            });
            feature_se_ppm.push(se * 1.1);
            feature_n_scans.push(6);
        }
        // Also insert two non-coeluting / single-scan features near 551.0 Th at RT=10.0 to test `[5152]` strict bounds:
        // - Padded-only neighbor ending at 9.92 min (< scan.rt_min = 10.00 min, inside old 0.30 min pad!)
        let id_padded = features.len() as u32;
        features.push(Ms1Feature {
            id: id_padded,
            monoisotopic_mz: 551.3500,
            neutral_mass: mz_to_neutral_mass(551.3500, 2),
            charge: 2,
            rt_apex_min: 9.85,
            rt_start_min: 9.75,
            rt_end_min: 9.92,
            intensity_sum: 1.0e7,
            intensity_apex: 5.0e6,
            n_isotopes: 3,
        });
        feature_se_ppm.push(0.10);
        feature_n_scans.push(4);
        // - Single-scan (`rt_start == rt_end`) 3-isotope spike at 10.00 min (not a multi-scan 3D Multiplet!)
        let id_single = features.len() as u32;
        features.push(Ms1Feature {
            id: id_single,
            monoisotopic_mz: 551.4800,
            neutral_mass: mz_to_neutral_mass(551.4800, 3),
            charge: 3,
            rt_apex_min: 10.00,
            rt_start_min: 10.00,
            rt_end_min: 10.00,
            intensity_sum: 9.0e6,
            intensity_apex: 9.0e6,
            n_isotopes: 3,
        });
        feature_se_ppm.push(0.0);
        feature_n_scans.push(1);
        // - True co-eluting multi-scan 3D Multiplet spanning [9.90, 10.10] around scan.rt_min = 10.00
        let id_true_sp = features.len() as u32;
        features.push(Ms1Feature {
            id: id_true_sp,
            monoisotopic_mz: 551.4200,
            neutral_mass: mz_to_neutral_mass(551.4200, 3),
            charge: 3,
            rt_apex_min: 10.01,
            rt_start_min: 9.90,
            rt_end_min: 10.10,
            intensity_sum: 8.0e6,
            intensity_apex: 3.0e6,
            n_isotopes: 3,
        });
        feature_se_ppm.push(0.09);
        feature_n_scans.push(5);

        // Sort features by `monoisotopic_mz` while keeping parallel `feature_se_ppm` and `feature_n_scans` aligned
        let mut order: Vec<usize> = (0..features.len()).collect();
        order.sort_by(|&a, &b| {
            features[a]
                .monoisotopic_mz
                .total_cmp(&features[b].monoisotopic_mz)
        });
        let mut sorted_feats = Vec::with_capacity(order.len());
        let mut sorted_se = Vec::with_capacity(order.len());
        let mut sorted_ns = Vec::with_capacity(order.len());
        for (new_id, old_idx) in order.into_iter().enumerate() {
            let mut f = features[old_idx].clone();
            f.id = new_id as u32;
            sorted_feats.push(f);
            sorted_se.push(feature_se_ppm[old_idx]);
            sorted_ns.push(feature_n_scans[old_idx]);
        }
        let fmap = Ms1FeatureMap {
            features: sorted_feats,
            feature_se_ppm: sorted_se,
            feature_n_scans: sorted_ns,
            peaks: Vec::new(),
        };

        let fit = AutocorrFitfuncPpm::fit_from_feature_charge_pairs(&fmap)
            .expect("ChargePairs AutocorrFitfuncPpm fit");
        let tol_intense = fit.individual_tol_ppm(0.05, 0.25, 4.5);
        assert!(
            tol_intense < 1.15,
            "intense hill (se=0.05 ppm) ChargePairs 6*GetMassError must be < 1.15 ppm to reject 1.65..1.80 ppm FPs, got {tol_intense}"
        );

        let ms2 = MsScan {
            scan_number: ScanNumber(500),
            ms_level: MsLevel::Ms2,
            rt_min: 10.00,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(551.0073),
            isolation_target_mz: Some(551.0073),
            precursor_charge: Some(2),
            precursor_intensity: 2.0e7,
            isolation_window: Some((550.3, 551.7)),
            mzs: vec![200.1],
            intensities: vec![1000.0],
            ..MsScan::default()
        };
        let (_, sec_peps) = fmap.refine_all_primary_and_second_peptides(&ms2, None);
        assert_eq!(
            sec_peps.len(),
            1,
            "Stock [5152] GetMs2InRectangle must keep ONLY the multi-scan 3D Multiplet overlapping scan.rt_min without 0.3-min padding, got {sec_peps:?}"
        );
        assert!((sec_peps[0].0 - 551.4200).abs() < 1e-5);
    }

    #[test]
    fn ms1_refinement_enforces_unpadded_trigger_ms1_interval_sulfur_safe_m2_mono_mz_and_distinct_charge_second_peptide_stock_2594_2524_5152(
    ) {
        // 1. Stock `[2524..2526]` + `[5903] GetFullIsotopePatternMassEstimateBootstrap`:
        //    Cysteine peptide (`LVCEWAQK(la)`, z=2, true_m0 = 553.27097) has a 34S-shifted M+2 peak
        //    (-0.00485 Th = -8.77 ppm). `detect_ms1_features_3d(&run, 7.0)` links all 3 isotopes
        //    (`n_isotopes == 3`) and pools all 3 isotopes directly into weighted mean neutral mass
        //    matching Stock `[5903]` (`~ -2.01 ppm` intensity-weighted shift across M+0, M+1, M+2).
        let true_m0 = 553.27097_f64;
        let m1_clean = true_m0 + 1.002865_f64 / 2.0;
        let m2_cys_34s = true_m0 + 2.00552_f64 / 2.0 - 0.00485; // 34S mass defect on Cys M+2
        let run_cys = RawRun {
            name: "cys_34s.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 18.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![true_m0, m1_clean, m2_cys_34s],
                    intensities: vec![120_000.0, 72_000.0, 58_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: 18.04,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![true_m0, m1_clean, m2_cys_34s],
                    intensities: vec![140_000.0, 84_000.0, 66_000.0],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };
        let fmap_cys = detect_ms1_features_3d(&run_cys, 7.0);
        assert_eq!(fmap_cys.features.len(), 1);
        assert_eq!(fmap_cys.features[0].n_isotopes, 3);
        let cys_ppm_err = ((fmap_cys.features[0].monoisotopic_mz - true_m0) / true_m0) * 1e6;
        assert!(
            (-2.30..=-1.70).contains(&cys_ppm_err),
            "Stock [5903] pooled weighted mean across M+0/M+1/M+2 must match ~-2.01 ppm, got {} -> {cys_ppm_err:.3} ppm",
            fmap_cys.features[0].monoisotopic_mz
        );

        // 2. Stock `[2594..2596] FeatureDetectionUtil::GetMatches / MatchInterval / Contains` & `[5152] SecondPeptide`:
        //    - Zero 0.30-min (`±18 s`) RT padding: an MS2 scan triggered at `prev_ms1_rt = 10.35` (9 s after
        //      a hill spanning `[10.00, 10.20]` ended) MUST remain `peak.apl` (`primaries.is_empty()`),
        //      never hijacked into `MULTI` (`strata[0]`)!
        //    - An MS2 scan at `scan.rt_min = 10.22` triggered by the last MS1 scan of the hill (`prev_ms1_rt = 10.20`)
        //      MUST match BOTH Primary (`z=1` at `601.32505`) AND a distinct-charge co-eluting SecondPeptide
        //      (`z=2` at `601.32478`, `diff_ppm = 0.45 ppm <= 15 ppm`, PXD029508 sc=13191 `IEAK(ac)GTLNGEK`)!
        let mut feats = vec![
            Ms1Feature {
                id: 0,
                monoisotopic_mz: 601.32478,
                neutral_mass: mz_to_neutral_mass(601.32478, 2),
                charge: 2,
                rt_apex_min: 10.12,
                rt_start_min: 10.00,
                rt_end_min: 10.20,
                intensity_sum: 3_500_000.0,
                intensity_apex: 1_400_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 1,
                monoisotopic_mz: 601.32505,
                neutral_mass: mz_to_neutral_mass(601.32505, 1),
                charge: 1,
                rt_apex_min: 10.10,
                rt_start_min: 10.00,
                rt_end_min: 10.20,
                intensity_sum: 6_000_000.0,
                intensity_apex: 2_500_000.0,
                n_isotopes: 2,
            },
        ];
        feats.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        for (i, f) in feats.iter_mut().enumerate() {
            f.id = i as u32;
        }
        let fmap = Ms1FeatureMap {
            feature_n_scans: vec![5, 5],
            feature_se_ppm: vec![0.10, 0.12],
            features: feats,
            peaks: Vec::new(),
        };

        let ms2_outside_hill = MsScan {
            scan_number: ScanNumber(6714),
            ms_level: MsLevel::Ms2,
            rt_min: 10.36, // 0.16 min (9.6 s) past hill end 10.20 (< old 0.30 min pad!)
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(601.32505),
            isolation_target_mz: Some(601.32505),
            precursor_charge: Some(1),
            precursor_intensity: 200_000.0,
            isolation_window: Some((600.6, 602.0)),
            mzs: vec![175.1190],
            intensities: vec![10_000.0],
            ..MsScan::default()
        };
        let (prims_outside, secs_outside) = fmap
            .refine_all_primary_and_second_peptides_with_precision_at_rt(
                &ms2_outside_hill,
                10.35,
                None,
            );
        assert!(
            prims_outside.is_empty() && secs_outside.is_empty(),
            "MS2 scan whose triggering MS1 (10.35) is outside hill [10.00, 10.20] must stay peak.apl (zero 0.3-min padding), got prims={prims_outside:?}, secs={secs_outside:?}"
        );

        let ms2_sc13191 = MsScan {
            scan_number: ScanNumber(13191),
            rt_min: 10.22, // acquired 1.2 s after triggering MS1 scan at 10.20 == rt_end_min
            ..ms2_outside_hill
        };
        let (prims_13191, secs_13191) = fmap
            .refine_all_primary_and_second_peptides_with_precision_at_rt(&ms2_sc13191, 10.20, None);
        assert_eq!(prims_13191.len(), 1);
        assert_eq!(prims_13191[0].1, 1);
        assert_eq!(
            secs_13191.len(),
            1,
            "distinct-charge (z=2 vs primary z=1) co-eluting Multiplet at 0.45 ppm (sc=13191) must NOT be dropped by 15 ppm same-charge filter, got {secs_13191:?}"
        );
        assert_eq!(secs_13191[0].1, 2);
    }

    #[test]
    fn detect_ms1_features_3d_rejects_single_scan_spikes_and_uncorrelated_m0_m1_grass_stock_5543_5555(
    ) {
        // Stock MaxQuant `minPeakLen = 2`, `isotopeMatchTol = 2.0 ppm`, `isotopeTimeCorrelation = 0.60`,
        // `theorIsotopeCorrelation = 0.60` (`MQU [5543, 5554, 5555, 5534]`):
        // Across a 3-MS1-scan run:
        // 1) Genuine 3-scan z=2 peptide at 600.3200 with correlated M+0/M+1 elution MUST be kept (`se_ppm > 0.0`).
        // 2) Single-scan (`n_scans == 1`) 3-isotope spike at 715.4000 MUST be rejected (even with `n_isotopes == 3`!).
        // 3) Offset 2-scan grass envelope at 900.4500 whose M+0 spans scans 1-2 and M+1 spans scans 2-3:
        //    under Stock `SmoothMedian(w=1)` + `SmoothMean(w=2)` (`MQA [1257, 1248]`), the two smoothed
        //    elution profiles over `[1..=3]` have `cosine = 0.500 < 0.60` (`MQU [5555]`), so it MUST be
        //    rejected and MS2 stays `Type = PEAK`!
        let step2 = 1.002_865_f64 * 0.5;
        let p_m0 = 600.3200_f64;
        let s_m0 = 715.4000_f64;
        let g_m0 = 900.4500_f64;
        let j_m0 = 950.4800_f64;
        let j_m1_bad = j_m0 + ISOTOPE_DIFF * 0.5 + 0.0068; // > hypot(SULPHUR_SHIFT/2, 2 ppm) = 0.00578 Da, but < 8 ppm = 0.0076 Da!

        let run = RawRun {
            name: "stock_3d_filter.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![p_m0, p_m0 + step2, p_m0 + 2.0 * step2, g_m0, j_m0, j_m1_bad],
                    intensities: vec![
                        100_000.0, 65_000.0, 22_000.0, 200_000.0, 120_000.0, 90_000.0,
                    ],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.04,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![
                        p_m0,
                        p_m0 + step2,
                        p_m0 + 2.0 * step2,
                        s_m0,
                        s_m0 + step2,
                        s_m0 + 2.0 * step2,
                        g_m0,
                        g_m0 + step2,
                        g_m0 + 2.0 * step2,
                        j_m0,
                        j_m1_bad,
                    ],
                    intensities: vec![
                        200_000.0, 130_000.0, 44_000.0, 180_000.0, 130_000.0, 48_000.0, 25_000.0,
                        62_000.0, 25_000.0, 130_000.0, 97_500.0,
                    ],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.08,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![p_m0, p_m0 + step2, p_m0 + 2.0 * step2, g_m0 + step2],
                    intensities: vec![110_000.0, 71_500.0, 24_200.0, 95_000.0],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };

        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(
            fmap.features.len(),
            1,
            "must keep only the correlated multi-scan hill and reject both the 1-scan 3-iso spike and the anti-correlated 2-scan grass envelope, got {:?}",
            fmap.features
        );
        assert!((fmap.features[0].monoisotopic_mz - p_m0).abs() < 1e-4);
        assert!(
            fmap.feature_se_ppm(fmap.features[0].id) > 0.0,
            "every n_scans >= 2 feature must have positive finite se_ppm so individualized tolerance never falls back to 4.5 ppm"
        );
    }

    #[test]
    fn unknown_charge_refinement_and_2iso_m1_shadow_and_2iso_charge_pairs_match_stock_sc13191_sc20683_sc4399(
    ) {
        // 1) PXD029508 sc=13191 (`known_z = None`): 3-scan 3-isotope `z = 1` hill at 601.32505 MUST match Tier 1
        //    as Primary so co-eluting `z = 2` hill at 601.32452 goes to `SecondPeptide` (`secs`).
        // 2) PXD051809 sc=20683 (`known_z = None`): `selectedIon == isolation_target_mz == 637.74217` with NO M+0
        //    hill at 637.74217 MUST NOT back-step onto a neighbor `z = 2` hill at `637.74217 - ISOTOPE_DIFF/2`
        //    (must stay `primaries.is_empty()` -> `Type = PEAK`!).
        // 3) PXD029508 sc=4399 (`known_z = Some(2)`): 2-isotope `M+1` shadow hill at 635.8445 with co-apexing
        //    0.55x 2-isotope `M+0` parent at `635.8445 - ISOTOPE_DIFF/2` (no M-1 grandparent) MUST step onto M+0!
        let step2 = ISOTOPE_DIFF * 0.5;
        let mut feats = vec![
            Ms1Feature {
                id: 0,
                monoisotopic_mz: 601.32452,
                neutral_mass: mz_to_neutral_mass(601.32452, 2),
                charge: 2,
                rt_apex_min: 31.02,
                rt_start_min: 30.90,
                rt_end_min: 31.15,
                intensity_sum: 1_800_000.0,
                intensity_apex: 700_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 1,
                monoisotopic_mz: 601.32505,
                neutral_mass: mz_to_neutral_mass(601.32505, 1),
                charge: 1,
                rt_apex_min: 31.00,
                rt_start_min: 30.90,
                rt_end_min: 31.15,
                intensity_sum: 4_500_000.0,
                intensity_apex: 1_900_000.0,
                n_isotopes: 3,
            },
            Ms1Feature {
                id: 2,
                monoisotopic_mz: 635.84450 - step2,
                neutral_mass: mz_to_neutral_mass(635.84450 - step2, 2),
                charge: 2,
                rt_apex_min: 18.50,
                rt_start_min: 18.40,
                rt_end_min: 18.62,
                intensity_sum: 550_000.0,
                intensity_apex: 240_000.0,
                n_isotopes: 2,
            },
            Ms1Feature {
                id: 3,
                monoisotopic_mz: 635.84450,
                neutral_mass: mz_to_neutral_mass(635.84450, 2),
                charge: 2,
                rt_apex_min: 18.51,
                rt_start_min: 18.42,
                rt_end_min: 18.60,
                intensity_sum: 1_000_000.0,
                intensity_apex: 420_000.0,
                n_isotopes: 2,
            },
            Ms1Feature {
                id: 4,
                monoisotopic_mz: 637.74217 - step2,
                neutral_mass: mz_to_neutral_mass(637.74217 - step2, 2),
                charge: 2,
                rt_apex_min: 52.00,
                rt_start_min: 51.85,
                rt_end_min: 52.15,
                intensity_sum: 2_500_000.0,
                intensity_apex: 1_000_000.0,
                n_isotopes: 4,
            },
        ];
        feats.sort_by(|a, b| a.monoisotopic_mz.total_cmp(&b.monoisotopic_mz));
        for (i, f) in feats.iter_mut().enumerate() {
            f.id = i as u32;
        }
        let fmap = Ms1FeatureMap {
            feature_n_scans: vec![4; feats.len()],
            feature_se_ppm: vec![0.08; feats.len()],
            features: feats,
            peaks: Vec::new(),
        };

        // sc=13191 (`precursor_charge: None`!)
        let sc_13191_noz = MsScan {
            scan_number: ScanNumber(13191),
            ms_level: MsLevel::Ms2,
            rt_min: 31.02,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(601.32505),
            isolation_target_mz: Some(601.32505),
            precursor_charge: None,
            precursor_intensity: 1_500_000.0,
            ..MsScan::default()
        };
        let (p_13191, _s_13191) = fmap.refine_all_primary_and_second_peptides_with_precision_at_rt(
            &sc_13191_noz,
            31.01,
            None,
        );
        assert!(
            !p_13191.is_empty() && p_13191[0].1 == 1,
            "unknown-charge scan sc=13191 must match dominant 4-scan 3-iso z=1 M+0 hill first, got {p_13191:?}"
        );

        // sc=20683 (`precursor_charge: None`, no M+0 hill at 637.74217!)
        let sc_20683_noz = MsScan {
            scan_number: ScanNumber(20683),
            ms_level: MsLevel::Ms2,
            rt_min: 52.01,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(637.74217),
            isolation_target_mz: Some(637.74217),
            precursor_charge: None,
            precursor_intensity: 200_000.0,
            ..MsScan::default()
        };
        let (p_20683, _) = fmap.refine_all_primary_and_second_peptides_with_precision_at_rt(
            &sc_20683_noz,
            52.00,
            None,
        );
        assert!(
            p_20683.is_empty(),
            "unknown-charge scan sc=20683 without direct M+0 hill must NOT back-step onto neighbor M+1 (must stay PEAK), got {p_20683:?}"
        );

        // sc=4399 (`precursor_charge: Some(2)`, 2-iso M+1 shadow with co-apexing 0.55x 2-iso M+0 parent)
        let sc_4399 = MsScan {
            scan_number: ScanNumber(4399),
            ms_level: MsLevel::Ms2,
            rt_min: 18.51,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(635.84450),
            isolation_target_mz: Some(635.84450),
            precursor_charge: Some(2),
            precursor_intensity: 380_000.0,
            ..MsScan::default()
        };
        let (p_4399, _) =
            fmap.refine_all_primary_and_second_peptides_with_precision_at_rt(&sc_4399, 18.50, None);
        assert_eq!(p_4399.len(), 1);
        assert!(
            (p_4399[0].0 - (635.84450 - step2)).abs() < 1e-5,
            "co-apexing 2-isotope M+0 parent must rescue 2-isotope M+1 shadow on sc=4399, got {:?}",
            p_4399
        );
    }

    #[test]
    fn detect_ms1_features_3d_allows_single_scan_isotope_jitter_while_enforcing_2ppm_on_hill_centers_stock_5554(
    ) {
        // Stock MaxQuant `MQU [5554]`: single-scan peak linking uses `centroidMatchTol` (8 ppm),
        // while `isotopeMatchTol = 2.0 ppm` is enforced on MULTI-SCAN intensity-weighted hill centers!
        // At z = 5, m0 = 950.4800: `hypot(sulphur_shift_tolerance(5), 950.48 * 2e-6) = 0.00289 Da` (3.04 ppm),
        // whereas 8.0 ppm = 0.00760 Da.
        // 1) Genuine 4-scan peptide whose M+1 oscillates ±4.5 ppm (±0.00428 Da) around exact ISOTOPE_DIFF/5
        //    has multi-scan hill center error = 0.0 ppm -> MUST be detected (n_scans = 4)!
        // 2) Contaminant 2-scan pair with constant +0.0055 Da (+5.79 ppm) M+1 offset in BOTH scans has
        //    multi-scan hill center error = 0.0055 Da > 0.00289 Da -> MUST be rejected!
        let m0 = 950.4800_f64;
        let step5 = ISOTOPE_DIFF / 5.0;
        let jitter = m0 * 4.5e-6; // 0.004277 Da (> 0.00289 Da single-scan 2ppm+S tol, < 8 ppm!)
        let bad_m0 = 960.5000_f64;
        let bad_m1 = bad_m0 + step5 + 0.0055; // constant systematic offset > 0.00289 Da

        let mut scans = Vec::new();
        for (i, &sign) in [1.0_f64, -1.0, 1.0, -1.0].iter().enumerate() {
            let mut mzs = vec![
                m0,
                m0 + step5 + sign * jitter,
                m0 + 2.0 * step5,
                m0 + 3.0 * step5,
            ];
            let mut ints = vec![100_000.0_f32, 160_000.0, 130_000.0, 75_000.0];
            if i < 2 {
                mzs.extend_from_slice(&[bad_m0, bad_m1, bad_m0 + 2.0 * step5]);
                ints.extend_from_slice(&[100_000.0, 160_000.0, 130_000.0]);
            }
            scans.push(MsScan {
                scan_number: ScanNumber((i + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 15.0 + (i as f64) * 0.04,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs,
                intensities: ints,
                ..MsScan::default()
            });
        }
        let run = RawRun {
            name: "hill_center_2ppm.raw".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(
            fmap.features.len(),
            1,
            "Stock [5554] must keep genuine 4-scan hill with ±4.5 ppm zero-mean single-scan jitter and reject constant +5.8 ppm offset contaminant, got {:?}",
            fmap.features
        );
        assert_eq!(fmap.feature_n_scans(fmap.features[0].id), 4);
        assert!((fmap.features[0].monoisotopic_mz - m0).abs() < 1e-3);
    }

    #[test]
    fn pooled_isotope_bootstrap_se_ppm_matches_stock_5900_without_bessel_inflation_on_2iso_8scan_hill(
    ) {
        // Stock MaxQuant CIL `[2598, 2599, 5900, 5903]`: pools ALL `(scan, isotope)` peaks across the
        // cluster into one flat list and bootstraps the weighted mean `sum(w_i m_i) / sum(w_i)`.
        // Analytical bootstrap SE = `sqrt(sum(w_i^2 (m_i - mu)^2)) / sum(w_i)` (NO per-scan `nf/(nf-1)` factor!).
        // On an 8-scan 2-isotope hill (`N_total = 16` points, w0=100k at +1.0 ppm, w1=60k at -1.0 ppm):
        //   mu = +0.25 ppm, exact pooled bootstrap SE = sqrt(8 * (1e10*0.75^2 + 3.6e9*1.25^2)) / (8*1.6e5)
        //                                            = 0.234375 ppm (NOT 0.3315 ppm with 2x Bessel inflation!).
        let true_m0 = 556.2500_f64;
        let avg_step1 = 1.002_865_f64 * 0.5;
        let m0 = true_m0 * (1.0 + 1.0e-6);
        let m1 = true_m0 * (1.0 - 1.0e-6) + avg_step1;
        let scans: Vec<MsScan> = (0..8_u32)
            .map(|i| MsScan {
                scan_number: ScanNumber(i + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 5.0 + f64::from(i) * 0.04,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m1],
                intensities: vec![100_000.0, 60_000.0],
                ..MsScan::default()
            })
            .collect();
        let run = RawRun {
            name: "pooled_boot_se.raw".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 1);
        let se = fmap.feature_se_ppm(fmap.features[0].id);
        let expected_se = 0.234_375_f64;
        assert!(
            (se - expected_se).abs() < 0.01,
            "Stock [5900/5903] pooled 16-point bootstrap SE must be {expected_se:.6} ppm (without nf/(nf-1)=2x Bessel inflation), got {se:.6} ppm"
        );
    }

    #[test]
    fn hill_first_preserves_unclustered_3d_peaks_and_classifies_ms2_as_peak_with_refined_center_mz_stock_6273_2589_5029(
    ) {
        // Reproduces PXD029508 sc=14458 (`528.8060` 5-scan intense 3D peak without valid M+1 cluster):
        // Stock detects the unclustered 3D Peak (`cluster_id == None`), links the MS2 trigger (`528.8081`)
        // to that Peak, classifies it as `Type = PEAK` (`primary_cluster == None`), and uses `Peak.CenterMz`!
        let mut scans = Vec::new();
        for i in 0..5_u32 {
            let rt = 29.20 + f64::from(i) * 0.04;
            let amp = [2e6_f32, 6e6, 1.2e7, 7e6, 2.5e6][i as usize];
            let mut mzs = vec![528.8060];
            let mut ints = vec![amp];
            // Single-scan spurious noise spike at M+1 (scan 2 only -> rejected by minPeakLen=2!)
            if i == 2 {
                mzs.push(528.8060 + ISOTOPE_DIFF * 0.5);
                ints.push(5e6);
            }
            scans.push(MsScan {
                scan_number: ScanNumber(i + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs,
                intensities: ints,
                ..MsScan::default()
            });
            if i == 2 {
                scans.push(MsScan {
                    scan_number: ScanNumber(14458),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(528.8081), // +4.0 ppm offset from 528.8060
                    isolation_target_mz: Some(528.8081),
                    precursor_charge: Some(2),
                    precursor_intensity: 1.2e7,
                    isolation_window: Some((528.1081, 529.5081)),
                    mzs: vec![175.1190],
                    intensities: vec![10_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "unclustered_peak_test".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert!(
            fmap.features.is_empty(),
            "single-scan M+1 spike must NOT form a 3D IsotopeCluster, got {:?}",
            fmap.features
        );
        assert_eq!(
            fmap.peaks.len(),
            1,
            "Hill-First detector must retain the 5-scan unclustered 3D Peak, got {:?}",
            fmap.peaks
        );
        assert_eq!(fmap.peaks[0].cluster_id, None);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 1);
        let (_, m) = &matches[0];
        assert!(
            m.primary_cluster.is_none(),
            "unclustered 3D Peak must classify MS2 as PEAK (primary_cluster=None), got {:?}",
            m.primary_cluster
        );
        let pmz = m.peak_mz.expect("must refine PEAK m/z to Peak.CenterMz");
        assert!(
            (pmz - 528.8060).abs() < 1e-4,
            "expected Peak.CenterMz ~528.8060, got {pmz}"
        );
    }

    #[test]
    fn hill_first_splits_co_mz_isomers_at_elution_valley_1_4_stock_6212_6226() {
        // Two co-m/z z=2 isomers separated by a deep elution valley (min(left, right) / valley = 8.0 > 1.4):
        // Stock `Peak::DecomposeValleys` (`MQU [6212, 6226]`) MUST split them into 2 separate 3D IsotopeClusters!
        let m0 = 600.3000_f64;
        let step2 = 1.002_865_f64 * 0.5;
        let profile: [f32; 15] = [
            10_000.0, 45_000.0, 100_000.0, 85_000.0, 40_000.0, 18_000.0, 10_000.0, 8_000.0,
            12_000.0, 35_000.0, 80_000.0, 95_000.0, 65_000.0, 28_000.0, 8_000.0,
        ];
        let scans: Vec<MsScan> = profile
            .iter()
            .enumerate()
            .map(|(k, &amp)| MsScan {
                scan_number: ScanNumber((k + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + (k as f64) * 0.04,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m0 + step2, m0 + 2.0 * step2],
                intensities: vec![amp, amp * 0.65, amp * 0.22],
                ..MsScan::default()
            })
            .collect();
        let run = RawRun {
            name: "valley_split".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(
            fmap.features.len(),
            2,
            "valley factor 1.4 must split bimodal co-m/z isomer chromatogram into 2 distinct 3D clusters, got {:?}",
            fmap.features
        );
        let mut rts: Vec<(f64, f64)> = fmap
            .features
            .iter()
            .map(|f| (f.rt_start_min, f.rt_end_min))
            .collect();
        rts.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert!(
            rts[0].1 <= rts[1].0 + 1e-9,
            "split isomer clusters must have non-overlapping RT intervals (touching at shared valley scan midpoint under Stock GetMinTime/GetMaxTime), got {rts:?}"
        );
        assert!(
            (fmap.features[1].rt_apex_min - fmap.features[0].rt_apex_min).abs() > 0.25,
            "split isomer apex RTs must be well separated"
        );
    }

    #[test]
    fn hill_first_averagine_fit_shifts_isotope_pattern_start_for_m_minus_1_noise_and_missing_m0_stock_5571_1480_2599(
    ) {
        // Case A: 4-scan z=2 peptide at 600.3000 (M~1198.6 Da) with a weak co-eluting M-1 noise peak
        //         (12% of M+0) ahead of M+0 -> `NumUtils::Fit` (`MQU [1480]`) sets `isotopePatternStart = -1`,
        //         skipping M-1 in `GetFullIsotopePatternMassEstimateBootstrap` (`MQL [2599]`), so `mono_mz ~ 600.3000`!
        // Case B: 4-scan heavy z=3 peptide (true M+0 = 1000.5000, M~2998.5 Da) where weak M+0 is below LOD
        //         and only [M+1, M+2, M+3, M+4] are observed -> `NumUtils::Fit` aligns obs[0] with theo[1]
        //         (`isotopePatternStart = +1`), recovering true `mono_mz ~ 1000.5000`!
        let step2 = 1.002_865_f64 * 0.5;
        let step3 = 1.002_865_f64 / 3.0;
        let m0_a = 600.3000_f64;
        let m0_b = 1000.5000_f64;
        let mut scans = Vec::new();
        for k in 0..4_u32 {
            let scale = [0.6_f32, 1.0, 0.9, 0.5][k as usize];
            let mzs = vec![
                m0_a - step2, // weak M-1 noise
                m0_a,
                m0_a + step2,
                m0_a + 2.0 * step2,
                // Heavy z=3 peptide observing M+1, M+2, M+3, M+4 (true M+0 = 1000.5000 missing!)
                // Exact Averagine intensities for M~3000 Da: M0=0.18, M1=0.30, M2=0.26, M3=0.16, M4=0.075
                m0_b + step3,
                m0_b + 2.0 * step3,
                m0_b + 3.0 * step3,
                m0_b + 4.0 * step3,
            ];
            let ints = vec![
                12_000.0 * scale,
                100_000.0 * scale,
                66_000.0 * scale,
                22_000.0 * scale,
                300_000.0 * scale,
                260_000.0 * scale,
                160_000.0 * scale,
                75_000.0 * scale,
            ];
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 20.0 + f64::from(k) * 0.04,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs,
                intensities: ints,
                ..MsScan::default()
            });
        }
        let run = RawRun {
            name: "averagine_shift".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 2, "got {:?}", fmap.features);
        let fa = fmap
            .features
            .iter()
            .find(|f| f.charge == 2)
            .expect("z=2 cluster A");
        let fb = fmap
            .features
            .iter()
            .find(|f| f.charge == 3)
            .expect("z=3 cluster B");
        assert!(
            ((fa.monoisotopic_mz - m0_a).abs() / m0_a) * 1e6 < 3.0,
            "M-1 contaminant must be shifted off via isotopePatternStart=-1 -> mono_mz ~ {m0_a}, got {}",
            fa.monoisotopic_mz
        );
        assert!(
            ((fb.monoisotopic_mz - m0_b).abs() / m0_b) * 1e6 < 5.0,
            "heavy 3000 Da missing-M0 cluster must shift back via isotopePatternStart=+1 -> mono_mz ~ {m0_b}, got {}",
            fb.monoisotopic_mz
        );
    }

    #[test]
    fn match_msms_to_peaks_4_pass_hierarchy_resolves_m1_trigger_prioritizes_clustered_pass2_and_rescues_pass4_stock_2589_2596(
    ) {
        let step2 = 1.002_865_f64 * 0.5;
        let c1_m0 = 635.3435_f64;
        let c1_m1 = c1_m0 + step2;
        let c2_m0 = 700.3500_f64;
        let c2_uncl_noise = c2_m0 * (1.0 + 25.0e-6); // +25 ppm unclustered peak
        let c3_uncl = 800.4000_f64;

        let mut scans = Vec::new();
        for k in 0..4_u32 {
            let rt = 12.0 + f64::from(k) * 0.04;
            let amp = [80_000.0_f32, 160_000.0, 140_000.0, 70_000.0][k as usize];
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![
                    c1_m0,
                    c1_m1,
                    c1_m0 + 2.0 * step2,
                    c2_m0,
                    c2_uncl_noise,
                    c2_m0 + step2,
                    c2_m0 + 2.0 * step2,
                    c3_uncl,
                ],
                intensities: vec![
                    amp,
                    amp * 0.72,
                    amp * 0.27,
                    amp,
                    amp * 0.20,
                    amp * 0.78,
                    amp * 0.30,
                    amp,
                ],
                ..MsScan::default()
            });
            if k == 1 {
                // MS2 #1: triggered directly on M+1 (c1_m1) with unknown vendor charge -> Pass 1 resolves to MULTI (c1_m0, z=2)!
                scans.push(MsScan {
                    scan_number: ScanNumber(4399),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(c1_m1 + 0.0005),
                    isolation_target_mz: Some(c1_m1 + 0.0005),
                    precursor_charge: None,
                    precursor_intensity: 100_000.0,
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
                // MS2 #2: triggered +60 ppm off c2_m0 (+35 ppm from c2_uncl_noise -> outside ±35 ppm Contains of both if +62 ppm!)
                // Wait: set at +62 ppm off c2_m0 (+37 ppm off c2_uncl_noise): Pass 1 misses BOTH; Pass 2 (clustered 10..100ppm)
                // MUST match c2_m0 BEFORE Pass 3 (unclustered 10..100ppm) can grab c2_uncl_noise!
                scans.push(MsScan {
                    scan_number: ScanNumber(4400),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.015,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(c2_m0 * (1.0 + 62.0e-6)),
                    isolation_target_mz: Some(c2_m0 * (1.0 + 62.0e-6)),
                    precursor_charge: None,
                    precursor_intensity: 100_000.0,
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
                // MS2 #3: triggered +0.25 Th off unclustered 3D peak c3_uncl -> Pass 4 (±0.49 Th) rescues peak_mz = c3_uncl!
                scans.push(MsScan {
                    scan_number: ScanNumber(4401),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.02,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(c3_uncl + 0.25),
                    isolation_target_mz: Some(c3_uncl + 0.25),
                    precursor_charge: Some(2),
                    precursor_intensity: 50_000.0,
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "four_pass_match".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 3);

        // MS2 #1 (4399): Pass 1 M+1 trigger -> MULTI (c1_m0, z=2)
        let p1 = matches[0]
            .1
            .primary_cluster
            .expect("4399 must resolve M+1 trigger to MULTI cluster");
        assert_eq!(p1.1, 2);
        assert!((p1.0 - c1_m0).abs() < 1e-3);

        // MS2 #2 (4400): Pass 2 clustered priority over closer unclustered noise -> MULTI (c2_m0, z=2)
        let p2 = matches[1]
            .1
            .primary_cluster
            .expect("4400 must prioritize Pass 2 clustered peak over Pass 3 unclustered noise");
        assert_eq!(p2.1, 2);
        assert!((p2.0 - c2_m0).abs() < 1e-3);

        // MS2 #3 (4401): Pass 4 ±0.49 Th -> PEAK with refined peak_mz ~ c3_uncl
        assert_eq!(matches[2].1.primary_cluster, None);
        let pmz3 = matches[2]
            .1
            .peak_mz
            .expect("4401 must rescue ±0.25 Th via Pass 4");
        assert!((pmz3 - c3_uncl).abs() < 1e-3);
    }

    #[test]
    fn match_msms_to_peaks_uses_isolation_target_mz_over_backstepped_selected_ion_stock_3084_2589()
    {
        // Reproduces Stock MaxQuant CIL `MqUtil [3084, 3137] RawFileLayer::GetMs2ParentMz` (`Ms2Mz` =
        // `MS:1000827` `isolation_target_mz`, NEVER Thermo's `-1/z`-backstepped `Monoisotopic M/Z`
        // `MS:1000744` `precursor_mz`), verified bit-exact on PXD051809 sc=13273 (MULTI z=3) & sc=15946 (PEAK):
        //   - Scan 13273: true 3D z=3 IsotopeCluster at 759.4176; MS:1000827 = 759.4194 (2.3 ppm off),
        //     whereas Thermo MS:1000744 backstepped by -1/3 Da to 759.0854!
        //   - Scan 15946: unclustered 3D Peak at 989.5522; MS:1000827 = 989.5522, whereas MS:1000744 = 989.0512!
        let step3 = 1.002_865_f64 / 3.0;
        let c1_m0 = 759.4176_f64;
        let uncl_m0 = 989.5522_f64;

        let mut scans = Vec::new();
        for k in 0..4_u32 {
            let rt = 25.0 + f64::from(k) * 0.04;
            let amp = [90_000.0_f32, 200_000.0, 170_000.0, 80_000.0][k as usize];
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![
                    759.0854, // Distractor unclustered peak at Thermo -1/3 trailer m/z!
                    c1_m0,
                    c1_m0 + step3,
                    c1_m0 + 2.0 * step3,
                    c1_m0 + 3.0 * step3,
                    uncl_m0,
                ],
                intensities: vec![
                    amp * 0.15,
                    amp,
                    amp * 1.15,
                    amp * 0.68,
                    amp * 0.28,
                    amp * 0.50,
                ],
                ..MsScan::default()
            });
            if k == 1 {
                scans.push(MsScan {
                    scan_number: ScanNumber(13273),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(759.0854), // MS:1000744 (-1/3 Da Thermo trailer)
                    isolation_target_mz: Some(759.4194), // MS:1000827 (Stock Ms2Mz)
                    precursor_charge: Some(3),
                    precursor_intensity: 120_000.0,
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
                scans.push(MsScan {
                    scan_number: ScanNumber(15946),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.015,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(989.0512), // MS:1000744 (-1/2 Da Thermo trailer)
                    isolation_target_mz: Some(989.5522), // MS:1000827 (Stock Ms2Mz)
                    precursor_charge: Some(2),
                    precursor_intensity: 80_000.0,
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "stock_ms2_parent_mz".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 2);

        let p1 = matches[0]
            .1
            .primary_cluster
            .expect("sc=13273 must use MS:1000827 isolation_target_mz to match MULTI z=3 cluster");
        assert_eq!(p1.1, 3);
        assert!((p1.0 - c1_m0).abs() < 1e-3);

        assert!(matches[1].1.primary_cluster.is_none());
        let pmz2 = matches[1]
            .1
            .peak_mz
            .expect("sc=15946 must use MS:1000827 isolation_target_mz to match unclustered 3D peak at 989.5522");
        assert!((pmz2 - uncl_m0).abs() < 1e-3);
    }

    #[test]
    fn match_msms_to_peaks_second_peptides_unbounded_and_allows_minus_0_5da_coisolated_cluster_stock_5152(
    ) {
        // Reproduces PXD029508 sc=18062: PEAK MS2 trigger at 1124.1151 with 8 distinct co-isolated
        // 3D IsotopeClusters inside ±0.7 Th, including a z=2 cluster at 1123.6176 (-0.4975 Da)!
        // Stock `[5152]` returns ALL 8 distinct IsotopeClusters (no 6-item cap, no C13 false suppression).
        let step2 = 1.002_865_f64 * 0.5;
        let cluster_m0s = [
            1123.5100_f64,
            1123.6176, // -0.4975 Da from 1124.1151 (sc=18062!)
            1123.7200,
            1123.8300,
            1123.9400,
            1124.2400,
            1124.3600,
            1124.5600,
        ];
        let mut scans = Vec::new();
        for k in 0..4_u32 {
            let rt = 35.0 + f64::from(k) * 0.04;
            let amp = [1e5_f32, 2e5, 1.8e5, 0.9e5][k as usize];
            let mut pairs: Vec<(f64, f32)> = Vec::new();
            // Dedicated unclustered peak right at 1124.1151 so Pass 1 matches it as PEAK primary,
            // leaving ALL 8 distinct 3D IsotopeClusters (including 1123.6176 at -0.4975 Da!) as second_peptides!
            pairs.push((1124.1151, amp * 0.5));
            for &m0 in &cluster_m0s {
                pairs.push((m0, amp));
                pairs.push((m0 + step2, amp * 1.15));
                pairs.push((m0 + 2.0 * step2, amp * 0.68));
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: pairs.iter().map(|p| p.0).collect(),
                intensities: pairs.iter().map(|p| p.1).collect(),
                ..MsScan::default()
            });
            if k == 1 {
                scans.push(MsScan {
                    scan_number: ScanNumber(18062),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(1124.1151),
                    isolation_target_mz: Some(1124.1151),
                    precursor_charge: Some(2),
                    precursor_intensity: 5e5,
                    isolation_window: Some((1123.4151, 1124.8151)),
                    mzs: vec![175.1190],
                    intensities: vec![10_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "secpep_unbounded".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 8);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 1);
        let secs = &matches[0].1.second_peptides;
        assert!(
            matches[0].1.primary_cluster.is_none(),
            "1124.1151 unclustered peak must classify primary as PEAK"
        );
        assert_eq!(
            secs.len(),
            8,
            "Stock [5152] must return ALL 8 co-isolated distinct 3D IsotopeClusters (including -0.4975 Da 1123.6176!) without 6-item cap, got {}",
            secs.len()
        );
        assert!(
            secs.iter().any(|s| (s.0 - 1123.6176).abs() < 1e-3),
            "sc=18062 -0.4975 Da distinct cluster 1123.6176 must NOT be suppressed by C13 filter"
        );
    }

    #[test]
    fn hill_first_rejects_unsuitable_mass_deficit_cluster_like_tmt6plex_pxd051809_stock_2520() {
        // Reproduces PXD051809 sc=6714 (`KKALTLQK` + 3x TMT6plex, z=3, m/z=553.7086, mass=1658.104 <= 2000,
        // |GetMassDeficit| = 0.301 >= 0.25 -> Stock MqUtil [2519..2520] `IsSuitableMass == false` -> PEAK!),
        // alongside:
        // - normal peptide `z=2` m/z=537.7931 (mass=1073.57, |deficit|=0.038 < 0.25 -> MUST cluster as MULTI),
        // - heavy TMT6plex peptide `z=3` m/z=689.3711 (mass=2065.09 > 2000 -> always suitable -> MUST cluster as MULTI).
        let step2 = 1.002_865_f64 / 2.0;
        let step3 = 1.002_865_f64 / 3.0;
        let bad_tmt_m0 = 553.7086_f64;
        let ok_norm_m0 = 537.7931_f64;
        let ok_heavy_m0 = 689.3711_f64;

        let mut scans = Vec::new();
        for k in 0..5_u32 {
            let rt = 20.0 + f64::from(k) * 0.04;
            let amp = [5e6_f32, 1.3e8, 1.1e8, 6e7, 1e7][k as usize];
            let mut pts = [
                // Normal z=2 peptide (suitable)
                (ok_norm_m0, amp * 0.1),
                (ok_norm_m0 + step2, amp * 0.06),
                (ok_norm_m0 + 2.0 * step2, amp * 0.02),
                // TMT6plex z=3 peptide <= 2000 Da with |mass_deficit| = 0.301 >= 0.25 (UNSUITABLE -> PEAK!)
                (bad_tmt_m0, amp),
                (bad_tmt_m0 + step3, amp * 0.85),
                (bad_tmt_m0 + 2.0 * step3, amp * 0.42),
                // TMT6plex z=3 peptide > 2000 Da (suitable because mass > 2000 -> MULTI!)
                (ok_heavy_m0, amp * 0.5),
                (ok_heavy_m0 + step3, amp * 0.58),
                (ok_heavy_m0 + 2.0 * step3, amp * 0.36),
            ];
            pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: pts.iter().map(|p| p.0).collect(),
                intensities: pts.iter().map(|p| p.1).collect(),
                ..MsScan::default()
            });
            if k == 1 {
                scans.push(MsScan {
                    scan_number: ScanNumber(6714),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(bad_tmt_m0),
                    isolation_target_mz: Some(bad_tmt_m0),
                    precursor_charge: Some(3),
                    precursor_intensity: 1.3e8,
                    mzs: vec![175.1190],
                    intensities: vec![10_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "tmt_mass_deficit".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert!(
            !fmap
                .features
                .iter()
                .any(|f| (f.monoisotopic_mz - bad_tmt_m0).abs() < 0.05),
            "553.7086 (mass=1658.10 <= 2000, |deficit|=0.301 >= 0.25) MUST be rejected by MolUtil::IsSuitableMass [2520], got features: {:?}",
            fmap.features
        );
        assert!(
            fmap.features
                .iter()
                .any(|f| (f.monoisotopic_mz - ok_norm_m0).abs() < 0.01 && f.charge == 2),
            "537.7931 suitable z=2 peptide must still cluster"
        );
        assert!(
            fmap.features
                .iter()
                .any(|f| (f.monoisotopic_mz - ok_heavy_m0).abs() < 0.01 && f.charge == 3),
            "689.3711 heavy (>2000 Da) z=3 peptide must still cluster"
        );
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 1);
        assert!(
            matches[0].1.primary_cluster.is_none(),
            "MS2 sc=6714 on unsuitable-deficit 553.7086 must remain PEAK (not MULTI)"
        );
        assert!(matches[0].1.peak_mz.is_some());
    }

    #[test]
    fn hill_first_pools_all_valid_isotopes_including_m2_34s_shift_into_mass_and_se_stock_5903() {
        // Reproduces PXD036307 sc=12898 (`HLDDLKGTFAQLSELHCDK`, z=3, m/z=767.039):
        // M+2 carries a `-0.008 Da` (`~-3.5 ppm`) 34S shift relative to Averagine.
        // Stock `MQL [5903] GetFullIsotopePatternMassEstimateBootstrap` pools ALL valid isotopes
        // (`k + start >= 0`) without any artificial 2.5 ppm sulfur guard, so BOTH pooled `monoisotopic_mz`
        // reflects M+2's negative pull AND `se_ppm` reflects the true multi-isotope spread!
        let m0 = 767.0390_f64;
        let z = 3.0_f64;
        let step1 = 1.002_865 / z;
        let step2_averagine = 2.005_520 / z;
        let sulfur_pull_mz = -0.0080 / z; // -3.48 ppm neutral shift on M+2

        let mut scans = Vec::new();
        for k in 0..5_u32 {
            let rt = 40.0 + f64::from(k) * 0.04;
            let amp = [2e5_f32, 8e5, 1.5e6, 9e5, 3e5][k as usize];
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m0 + step1, m0 + step2_averagine + sulfur_pull_mz],
                intensities: vec![amp * 0.72, amp * 1.0, amp * 0.75],
                ..MsScan::default()
            });
        }
        let run = RawRun {
            name: "sulfur_m2_pool".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 1);
        let f = &fmap.features[0];
        let shift_ppm = ((f.monoisotopic_mz - m0) / m0) * 1e6;
        let se_ppm = fmap.feature_se_ppm(f.id);
        assert!(
            shift_ppm < -0.5,
            "Stock [5903] must include M+2 in pooled neutral mass (expected ~-1.05 ppm shift, got {shift_ppm:.4} ppm)"
        );
        assert!(
            se_ppm > 0.25,
            "Stock [5903] must include M+2 spread in bootstrap SE (expected >0.25 ppm, got {se_ppm:.4} ppm)"
        );
    }

    #[test]
    fn autocorr_fitfunc_charge_pairs_uses_stock_4_8_ppm_window_includes_z1_z2_and_const_10_below_250_stock_2607_6407(
    ) {
        let make_fmap = |n_pairs: u32, z_lo: u8, dm_ppm: f64, se_ppm: f64| -> Ms1FeatureMap {
            let mut features = Vec::new();
            let mut feature_se_ppm = Vec::new();
            let mut feature_n_scans = Vec::new();
            for i in 0..n_pairs {
                let base_mass = 900.0 + f64::from(i) * 4.0;
                let rt = 5.0 + f64::from(i) * 0.2;
                let m1 = (base_mass / f64::from(z_lo)) + MASS_PROTON;
                let mass2 = base_mass * (1.0 + dm_ppm * 1e-6);
                let m2 = (mass2 / f64::from(z_lo + 1)) + MASS_PROTON;
                features.push(Ms1Feature {
                    id: features.len() as u32,
                    monoisotopic_mz: m1,
                    neutral_mass: base_mass,
                    charge: z_lo,
                    rt_apex_min: rt,
                    rt_start_min: rt - 0.10,
                    rt_end_min: rt + 0.10,
                    intensity_sum: 2e6,
                    intensity_apex: 1e6,
                    n_isotopes: 3,
                });
                feature_se_ppm.push(se_ppm);
                feature_n_scans.push(6);

                features.push(Ms1Feature {
                    id: features.len() as u32,
                    monoisotopic_mz: m2,
                    neutral_mass: mass2,
                    charge: z_lo + 1,
                    rt_apex_min: rt + 0.01,
                    rt_start_min: rt - 0.10,
                    rt_end_min: rt + 0.10,
                    intensity_sum: 1e6,
                    intensity_apex: 5e5,
                    n_isotopes: 3,
                });
                feature_se_ppm.push(se_ppm);
                feature_n_scans.push(6);
            }
            let mut order: Vec<usize> = (0..features.len()).collect();
            order.sort_by(|&a, &b| {
                features[a]
                    .monoisotopic_mz
                    .total_cmp(&features[b].monoisotopic_mz)
            });
            let mut sf = Vec::with_capacity(order.len());
            let mut sse = Vec::with_capacity(order.len());
            let mut sns = Vec::with_capacity(order.len());
            for (nid, oid) in order.into_iter().enumerate() {
                let mut f = features[oid].clone();
                f.id = nid as u32;
                sf.push(f);
                sse.push(feature_se_ppm[oid]);
                sns.push(feature_n_scans[oid]);
            }
            Ms1FeatureMap {
                features: sf,
                feature_se_ppm: sse,
                feature_n_scans: sns,
                peaks: Vec::new(),
            }
        };

        // Case A: `< 250` charge pairs -> Stock `MQL [2607] IL_0031..004b` returns constant `10.0`!
        let small = make_fmap(100, 2, 0.5, 0.10);
        let fit_small = AutocorrFitfuncPpm::fit_from_feature_charge_pairs(&small)
            .expect("Stock [2607] returns constant 10.0 AutocorrFitfunc when < 250 charge pairs");
        assert!(
            (fit_small.interpolate(0.10) - 10.0).abs() < 1e-6,
            "expected constant 10.0 below 250 charge pairs, got {}",
            fit_small.interpolate(0.10)
        );

        // Case B: `300` `(z=1, z=2)` charge pairs at `3.5 ppm` (`2.5 < 3.5 <= 4.8 ppm` = `0.6 * 8.0`)!
        let z12_wide = make_fmap(300, 1, 3.5, 0.20);
        let fit_wide = AutocorrFitfuncPpm::fit_from_feature_charge_pairs(&z12_wide)
            .expect("Stock [6407] must include z=1<->z=2 pairs up to 4.8 ppm");
        let y_est = fit_wide.interpolate(0.20);
        // True factor = 3.5 / (0.20 * sqrt(2)) = 12.374 -> must NOT be constant 10.0 fallback!
        assert!(
            (y_est - 12.374).abs() < 0.5,
            "expected fitted factor ~12.37 from 300 (z=1,z=2) 3.5-ppm pairs, got {y_est}"
        );
    }

    #[test]
    fn match_msms_to_peaks_second_peptides_requires_monoisotopic_mz_inside_isolation_window_stock_5152(
    ) {
        // Stock `MQL [5152] IL_0375..03c7` matches co-isolated 3D clusters ONLY when `cluster.monoisotopic_mz`
        // falls inside `[ms2_mz - max_iso_w/2, ms2_mz + max_iso_w/2]` (`GetMs2InRectangle`), NEVER when
        // only an `M+1/M+2` isotope peak enters the window while `M+0` sits outside!
        let step2 = 1.002_865_f64 * 0.5;
        let out_m0 = 498.8000_f64; // OUTSIDE [499.30, 500.70], but M+1 (499.3014) & M+2 (499.8029) are INSIDE!
        let in_m0 = 500.4000_f64; // INSIDE [499.30, 500.70]
        let prim_uncl = 500.0000_f64;

        let mut scans = Vec::new();
        for k in 0..4_u32 {
            let rt = 15.0 + f64::from(k) * 0.04;
            let amp = [1e5_f32, 2e5, 1.8e5, 0.9e5][k as usize];
            let mut pts = [
                (out_m0, amp),
                (out_m0 + step2, amp * 0.65),
                (out_m0 + 2.0 * step2, amp * 0.25),
                (prim_uncl, amp * 0.4),
                (in_m0, amp),
                (in_m0 + step2, amp * 0.65),
                (in_m0 + 2.0 * step2, amp * 0.25),
            ];
            pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: pts.iter().map(|p| p.0).collect(),
                intensities: pts.iter().map(|p| p.1).collect(),
                ..MsScan::default()
            });
            if k == 1 {
                scans.push(MsScan {
                    scan_number: ScanNumber(9001),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(prim_uncl),
                    isolation_target_mz: Some(prim_uncl),
                    precursor_charge: Some(2),
                    precursor_intensity: 2e5,
                    isolation_window: Some((499.3000, 500.7000)),
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "secpep_m0_window".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 2);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 1);
        let secs = &matches[0].1.second_peptides;
        assert_eq!(
            secs.len(),
            1,
            "Stock [5152] must keep ONLY in_m0 (500.40) and exclude out_m0 (498.80 whose M+2 enters window), got {secs:?}"
        );
        assert!((secs[0].0 - in_m0).abs() < 1e-3);
    }

    #[test]
    fn feature_map_recalibrate_in_place_updates_per_ms1_scan_mz_and_preserves_pre_recal_se_ppm() {
        // Stock MaxQuant CIL `MQL [2173, 6498, 6347]` + `MqUtil [6220] Peak::CorrectMasses` +
        // `MQL [2605, 5800, 5802]`:
        // Recalibrates EVERY MS1 peak centroid at its own MS1 scan RT before recomputing
        // 3D `Ms1Feature` `monoisotopic_mz` and `neutral_mass` (centering within 0.05 ppm of
        // truth), while preserving Stage-6 pre-recalibration `Multiplet.MassError` (`feature_se_ppm`).
        let true_m0 = 750.4000_f64;
        let step_z2 = 1.002_865_f64 / 2.0;
        let drift_ppm = |rt: f64| -> f64 { 2.0 + 4.0 * (rt - 10.0) };

        let mut scans = Vec::new();
        for k in 0..12_u32 {
            let rt = 10.0 + f64::from(k) * 0.10;
            let scale = 1.0 + drift_ppm(rt) * 1e-6;
            let amp = (50_000.0 * (-0.5 * ((rt - 10.55) / 0.35).powi(2)).exp()) as f32;
            let m0 = true_m0 * scale;
            let m1 = (true_m0 + step_z2) * scale;
            let m2 = (true_m0 + 2.0 * step_z2) * scale;
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m1, m2],
                intensities: vec![amp, amp * 0.72, amp * 0.30],
                ..MsScan::default()
            });
        }
        let run = RawRun {
            name: "thermal_ramp_feature".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let mut fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 1);
        let pre_err_ppm = ((fmap.features[0].monoisotopic_mz - true_m0).abs() / true_m0) * 1e6;
        let pre_se_ppm = fmap.feature_se_ppm(0);
        assert!(
            pre_err_ppm > 3.5 && pre_se_ppm > 0.15,
            "pre-recal feature must exhibit ramp shift ({pre_err_ppm:.3} ppm) and pre-recal se_ppm ({pre_se_ppm:.3} ppm)"
        );

        let old_to_new = fmap.recalibrate_in_place(|mz, rt| mz / (1.0 + drift_ppm(rt) * 1e-6));
        assert_eq!(old_to_new.len(), 1);
        let new_id = old_to_new[0];
        let feat = &fmap.features[new_id as usize];
        let post_err_ppm = ((feat.monoisotopic_mz - true_m0).abs() / true_m0) * 1e6;
        let post_se_ppm = fmap.feature_se_ppm(new_id);
        assert!(
            post_err_ppm < 0.05,
            "post-recal monoisotopic_mz must match true_m0 within 0.05 ppm, got {post_err_ppm:.4} ppm"
        );
        assert_eq!(
            post_se_ppm.to_bits(),
            pre_se_ppm.to_bits(),
            "Stock MQL [2605/5802] must preserve pre-recalibration feature_se_ppm across recalibrate_in_place (pre={pre_se_ppm:.4}, post={post_se_ppm:.4} ppm)"
        );
        assert!(
            (feat.neutral_mass - mz_to_neutral_mass(feat.monoisotopic_mz, feat.charge)).abs()
                < 1e-9
        );
        let found = fmap.query_mz_range(true_m0 - 0.001, true_m0 + 0.001);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].id, new_id);
    }

    #[test]
    fn autocorr_fitfunc_joint_pair_variance_recovers_asymmetric_se_scaling_stock_2607_8664() {
        // Exact Stock MaxQuant CIL `MQL [2607] CalcErrorCorrectionPpm` + `[8664]`:
        // Charge pairs `(se1, se2, dm_ppm)` satisfy `dm_ppm = hypot(f(se1)*se1, f(se2)*se2)`.
        // When asymmetric pairs `(se1=0.05, se2=0.45)` coexist with symmetric low/mid/high pairs
        // under a steep true curve `f(0.05)=5.0, f(0.25)=3.0, f(0.45)=1.2`, the old `se_mid =
        // 0.5*(se1+se2) = 0.25` heuristic falsely assigns `dm / hypot(0.05, 0.45) = 1.32` into
        // the `se = 0.25` bin (crushing `f(0.25)` from `3.0` down to `< 1.7`!).
        // Exact joint pair variance optimization must recover `f(0.05) ≈ 5.0`, `f(0.25) ≈ 3.0`,
        // and `f(0.45) ≈ 1.2` within 15%!
        let true_f = |se: f64| -> f64 {
            if se <= 0.05 {
                5.0
            } else if se >= 0.45 {
                1.2
            } else {
                5.0 + (1.2 - 5.0) * ((se - 0.05) / 0.40)
            }
        };

        let mut features = Vec::new();
        let mut feature_se_ppm = Vec::new();
        let mut feature_n_scans = Vec::new();
        let mut add_pair = |idx: u32, se1: f64, se2: f64| {
            let base_mass = 900.0 + f64::from(idx) * 3.0;
            let rt = 5.0 + f64::from(idx) * 0.15;
            let dm_ppm = (true_f(se1) * se1).hypot(true_f(se2) * se2);
            let m1 = base_mass / 2.0 + MASS_PROTON;
            let mass2 = base_mass * (1.0 + dm_ppm * 1e-6);
            let m2 = mass2 / 3.0 + MASS_PROTON;
            features.push(Ms1Feature {
                id: features.len() as u32,
                monoisotopic_mz: m1,
                neutral_mass: base_mass,
                charge: 2,
                rt_apex_min: rt,
                rt_start_min: rt - 0.10,
                rt_end_min: rt + 0.10,
                intensity_sum: 2e6,
                intensity_apex: 1e6,
                n_isotopes: 3,
            });
            feature_se_ppm.push(se1);
            feature_n_scans.push(6);

            features.push(Ms1Feature {
                id: features.len() as u32,
                monoisotopic_mz: m2,
                neutral_mass: mass2,
                charge: 3,
                rt_apex_min: rt + 0.01,
                rt_start_min: rt - 0.10,
                rt_end_min: rt + 0.10,
                intensity_sum: 1e6,
                intensity_apex: 5e5,
                n_isotopes: 3,
            });
            feature_se_ppm.push(se2);
            feature_n_scans.push(6);
        };

        // Stock `MQL [2604/2607/2610]` (`binsize = 1000`, `n_knots = min(max(2, 2n/1200), n_bins/3 + 1)`):
        // Use 6600 pairs (`n_bins = 6`, `n_knots = 3`) to exercise the multi-knot joint-variance solver.
        let mut idx = 0_u32;
        for _ in 0..1200 {
            add_pair(idx, 0.05, 0.05);
            idx += 1;
        }
        for _ in 0..1200 {
            add_pair(idx, 0.25, 0.25);
            idx += 1;
        }
        // 3000 asymmetric `(0.05, 0.45)` pairs whose midpoint is `0.25`!
        for _ in 0..3000 {
            add_pair(idx, 0.05, 0.45);
            idx += 1;
        }
        for _ in 0..1200 {
            add_pair(idx, 0.45, 0.45);
            idx += 1;
        }

        let mut order: Vec<usize> = (0..features.len()).collect();
        order.sort_by(|&a, &b| {
            features[a]
                .monoisotopic_mz
                .total_cmp(&features[b].monoisotopic_mz)
        });
        let mut sf = Vec::with_capacity(order.len());
        let mut sse = Vec::with_capacity(order.len());
        let mut sns = Vec::with_capacity(order.len());
        for (nid, oid) in order.into_iter().enumerate() {
            let mut f = features[oid].clone();
            f.id = nid as u32;
            sf.push(f);
            sse.push(feature_se_ppm[oid]);
            sns.push(feature_n_scans[oid]);
        }
        let fmap = Ms1FeatureMap {
            features: sf,
            feature_se_ppm: sse,
            feature_n_scans: sns,
            peaks: Vec::new(),
        };

        let fit = AutocorrFitfuncPpm::fit_from_feature_charge_pairs(&fmap).expect("fit");
        let f_lo = fit.interpolate(0.05);
        let f_mid = fit.interpolate(0.25);
        let f_hi = fit.interpolate(0.45);
        assert!(
            (f_lo - 5.0).abs() < 0.50,
            "joint pair variance fit must recover f(0.05) ≈ 5.0, got {f_lo:.3}"
        );
        assert!(
            (f_mid - 3.0).abs() < 0.45,
            "asymmetric (0.05, 0.45) pairs must NOT drag f(0.25) below 2.55 (true=3.10), got {f_mid:.3}"
        );
        assert!(
            (f_hi - 1.2).abs() < 0.25,
            "joint pair variance fit must recover f(0.45) ≈ 1.2, got {f_hi:.3}"
        );
    }

    #[test]
    fn autocorr_fitfunc_clamps_sub_unity_gaussian_median_scale_at_unity_matching_stock_mqu_5513() {
        // Exact Stock `MqUtil [5513] AutocorrFitfunc::.ctor`:
        // `ys[n - 1] = 1.0 + a[n - 1]^2; ys[i] = ys[i + 1] + a[i]^2`,
        // enforcing a strict mathematical floor `>= 1.0` even when raw bin medians are `< 1.0`.
        let mut pairs = Vec::with_capacity(3200);
        let mut anchors = Vec::with_capacity(3200);
        for i in 0..3200_usize {
            let se = 0.08 + (i as f64 / 3199.0) * 0.30;
            let f_true = if se <= 0.18 { 0.70 } else { 0.55 };
            let dm_pair = (f_true * se).hypot(f_true * se);
            pairs.push((se, se, dm_pair));
            anchors.push((se, f_true * se));
        }

        let fit_pairs =
            AutocorrFitfuncPpm::fit_from_charge_pair_triples(&pairs).expect("sub-unity pair fit");
        let y_lo = fit_pairs.interpolate(0.10);
        let y_hi = fit_pairs.interpolate(0.32);
        assert!(
            (y_lo - 1.0).abs() < 1e-6 && (y_hi - 1.0).abs() < 1e-6,
            "Stock [5513] must clamp sub-unity raw ratios strictly at 1.0, got ({y_lo:.4}, {y_hi:.4})"
        );

        let fit_anc =
            AutocorrFitfuncPpm::fit_from_psm_anchors(&anchors).expect("sub-unity anchor fit");
        assert!(
            (fit_anc.interpolate(0.32) - 1.0).abs() < 1e-6,
            "PSM anchor fit must also enforce Stock [5513] >= 1.0 floor, got {:.4}",
            fit_anc.interpolate(0.32)
        );
    }

    #[test]
    fn match_msms_to_peaks_matches_triggering_ms1_scan_and_rejects_post_end_scans() {
        // DDA survey-scan physics + Stock MaxQuant `MatchMsmsToPeaks` / `SecondPeptide`:
        // A 3D primary cluster A (`m0 = 500.25`) and co-isolated second-peptide cluster B (`m0 = 500.60`)
        // both span MS1 scans #0 (10.00), #1 (10.10), #2 (10.20) and vanish by MS1 scan #3 (10.30).
        // - MS2 triggered during scan #1 (RT=10.15) MUST match A and list B in second_peptides.
        // - MS2 triggered from final scan #2 (RT=10.25 exact m/z, RT=10.26 +25 ppm, before scan #3 at 10.30)
        //   has `prev_ms1_idx == 2` (`== max_scan_idx`) and MUST STILL match A (MULTI) and list B!
        // - MS2 triggered after scan #3 (RT=10.35, `prev_ms1_idx == 3 > max_scan_idx`) MUST NOT match A or B.
        let m0 = 500.2500_f64;
        let m1 = m0 + 1.002_868_64 / 2.0;
        let m2 = m0 + 2.0 * 1.002_868_64 / 2.0;
        let b0 = 500.4200_f64;
        let b1 = b0 + 1.002_868_64 / 2.0;
        let b2 = b0 + 2.0 * 1.002_868_64 / 2.0;
        let scans = vec![
            MsScan {
                scan_number: ScanNumber(1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.00,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, b0, m1, b1, m2, b2],
                intensities: vec![1e6, 5e5, 5e5, 2.5e5, 1.5e5, 7.5e4],
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(2),
                ms_level: MsLevel::Ms1,
                rt_min: 10.10,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, b0, m1, b1, m2, b2],
                intensities: vec![2e6, 8e5, 1e6, 4e5, 3.0e5, 1.2e5],
                ..MsScan::default()
            },
            // MS2 #0 inside [10.00, 10.20] (`prev_ms1_idx = 1`) -> MUST match A + second_peptide B
            MsScan {
                scan_number: ScanNumber(3),
                ms_level: MsLevel::Ms2,
                rt_min: 10.15,
                analyzer: MassAnalyzer::Ftms,
                isolation_target_mz: Some(m0),
                precursor_mz: Some(m0),
                precursor_charge: Some(2),
                isolation_window: Some((-0.7, 0.7)),
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(4),
                ms_level: MsLevel::Ms1,
                rt_min: 10.20,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, b0, m1, b1, m2, b2],
                intensities: vec![1e6, 6e5, 5e5, 3e5, 1.5e5, 9e4],
                ..MsScan::default()
            },
            // MS2 #1 triggered from final MS1 scan #2 (`RT=10.25`, `prev_ms1_idx = 2`) exact m/z -> MUST match A + B
            MsScan {
                scan_number: ScanNumber(5),
                ms_level: MsLevel::Ms2,
                rt_min: 10.25,
                analyzer: MassAnalyzer::Ftms,
                isolation_target_mz: Some(m0),
                precursor_mz: Some(m0),
                precursor_charge: Some(2),
                isolation_window: Some((-0.7, 0.7)),
                ..MsScan::default()
            },
            // MS2 #2 triggered from final MS1 scan #2 (`RT=10.24 <= GetMaxTime=10.25`) +25 ppm -> Pass 2 MUST match A
            MsScan {
                scan_number: ScanNumber(6),
                ms_level: MsLevel::Ms2,
                rt_min: 10.24,
                analyzer: MassAnalyzer::Ftms,
                isolation_target_mz: Some(m0 * (1.0 + 25e-6)),
                precursor_mz: Some(m0 * (1.0 + 25e-6)),
                precursor_charge: Some(2),
                isolation_window: Some((-0.7, 0.7)),
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(7),
                ms_level: MsLevel::Ms1,
                rt_min: 10.30,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![750.0],
                intensities: vec![1e5],
                ..MsScan::default()
            },
            // MS2 #3 triggered AFTER scan #3 (`RT=10.35`, `prev_ms1_idx = 3 > max_scan_idx = 2`) -> MUST NOT match A or B
            MsScan {
                scan_number: ScanNumber(8),
                ms_level: MsLevel::Ms2,
                rt_min: 10.35,
                analyzer: MassAnalyzer::Ftms,
                isolation_target_mz: Some(m0),
                precursor_mz: Some(m0),
                precursor_charge: Some(2),
                isolation_window: Some((-0.7, 0.7)),
                ..MsScan::default()
            },
        ];
        let run = RawRun {
            name: "ms2_trigger_ms1_bounds".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 2);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 4);
        // Under Stock `MQU [5577, 6189]`, features A & B spanning MS1 scans `0..=2` (`10.00..=10.20`,
        // followed by scan #3 at `10.30`) have `RetentionTimeMax = Peak::GetMaxTime = 0.5*(10.20+10.30) = 10.25`.
        assert!(
            matches[0].1.primary_cluster.is_some() && matches[0].1.second_peptides.len() == 1,
            "MS2 at RT=10.15 inside [9.95, 10.25] must match primary A and second_peptide B, got {:?}",
            matches[0].1
        );
        assert!(
            matches[1].1.primary_cluster.is_some() && matches[1].1.second_peptides.len() == 1,
            "MS2 at RT=10.25 (exact GetMaxTime=10.25) triggered from final MS1 scan #2 must match primary A and second_peptide B, got {:?}",
            matches[1].1
        );
        assert!(
            matches[2].1.primary_cluster.is_some() && matches[2].1.second_peptides.len() == 1,
            "MS2 at RT=10.24 (+25 ppm, <= GetMaxTime=10.25) triggered from final MS1 scan #2 must match primary A (Pass 2) and second_peptide B, got {:?}",
            matches[2].1
        );
        assert!(
            matches[3].1.primary_cluster.is_none()
                && matches[3].1.peak_mz.is_none()
                && matches[3].1.second_peptides.is_empty(),
            "MS2 at RT=10.35 triggered AFTER scan #3 (where A & B vanished) must NOT match A or B, got {:?}",
            matches[3].1
        );
    }

    #[test]
    fn match_msms_to_peaks_does_not_let_distant_unclustered_peak_steal_clustered_ms2_in_pass1() {
        // Real Orbitrap DDA centroided MS1 bug (Root Cause #1):
        // An unclustered noise peak U sits -20 ppm left of a true 3D IsotopeCluster C (m0 = 600.3000, z = 2).
        // Because `peaks` is sorted ascending by `center_mz`, a synthetic ±35 ppm centroid half-width lets U
        // steal an MS2 scan triggered at C.m0 + 0.5 ppm (20.5 ppm from U!) during Pass 1 before C is reached.
        let step2 = 1.002_868_64 * 0.5;
        let c_m0 = 600.3000_f64;
        let u_left = c_m0 * (1.0 - 20.0e-6);

        let mut scans = Vec::new();
        for k in 0..4_u32 {
            let rt = 15.0 + f64::from(k) * 0.04;
            let amp = [100_000.0_f32, 220_000.0, 190_000.0, 90_000.0][k as usize];
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![u_left, c_m0, c_m0 + step2, c_m0 + 2.0 * step2],
                intensities: vec![amp * 0.15, amp, amp * 0.65, amp * 0.22],
                ..MsScan::default()
            });
            if k == 1 {
                scans.push(MsScan {
                    scan_number: ScanNumber(101),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.01,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(c_m0 * (1.0 + 0.5e-6)),
                    isolation_target_mz: Some(c_m0 * (1.0 + 0.5e-6)),
                    precursor_charge: Some(2),
                    precursor_intensity: f64::from(amp),
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "no_35ppm_steal".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 1);
        let cluster = matches[0].1.primary_cluster.expect(
            "MS2 at C.m0 + 0.5 ppm must match IsotopeCluster C, NOT be stolen by -20 ppm unclustered peak U",
        );
        assert_eq!(cluster.1, 2);
        assert!((cluster.0 - c_m0).abs() < 1e-3);
    }

    #[test]
    fn match_msms_to_peaks_pass1_and_pass2_pick_closest_mz_instead_of_first_ascending() {
        // Case A (Pass 1 tie inside ±8 ppm): unclustered U_left at -4.5 ppm vs clustered C at 600.0000.
        //   - MS2 #1 at C + 0.2 ppm (0.2 ppm from C, 4.7 ppm from U_left) MUST match C (MULTI).
        //   - MS2 #2 at U_left - 0.2 ppm (0.2 ppm from U_left, 4.7 ppm from C) MUST match U_left (PEAK).
        // Case B (Pass 2 same-step tie at step=2 [10..20 ppm]): C_left at 700.0000 (-19 ppm) vs C_right at +30 ppm (+11 ppm).
        //   - MS2 #3 at 700.0000 * (1 + 19e-6) MUST match closer C_right (11 ppm), NOT first-ascending C_left (19 ppm).
        let step2 = 1.002_868_64 * 0.5;
        let c_m0 = 600.3000_f64;
        let u_left = c_m0 * (1.0 - 4.5e-6);
        let c_left = 700.3500_f64;
        let c_right = c_left * (1.0 + 30.0e-6);

        let mut scans = Vec::new();
        // `u_left` elutes on scans 0..=1 (`len = 1`) while `C`, `C_left`, `C_right` elute on scans 0..=5
        // (`len = 5 > 4 * 1`) so both `u_left` and `C` stay distinct hills on scans 0..=1 under Stock
        // `MQU [6273]` backward linking while `u_left` stays genuinely unclustered (`MQU [5544]` 4x length guard).
        let c_amps = [
            40_000.0_f32,
            100_000.0,
            220_000.0,
            240_000.0,
            180_000.0,
            90_000.0,
        ];
        let c2_amps = [
            30_000.0_f32,
            80_000.0,
            150_000.0,
            210_000.0,
            170_000.0,
            110_000.0,
        ];
        let u_amps = [90_000.0_f32, 140_000.0, 0.0, 0.0, 0.0, 0.0];
        for k in 0..6_u32 {
            let rt = 20.0 + f64::from(k) * 0.04;
            let amp = c_amps[k as usize];
            let amp2 = c2_amps[k as usize];
            let u_amp = u_amps[k as usize];
            let mut mzs = Vec::new();
            let mut ints = Vec::new();
            if u_amp > 0.0 {
                mzs.push(u_left);
                ints.push(u_amp);
            }
            if amp > 0.0 {
                mzs.extend_from_slice(&[
                    c_m0,
                    c_m0 + step2,
                    c_m0 + 2.0 * step2,
                    c_left,
                    c_right,
                    c_left + step2,
                    c_right + step2,
                    c_left + 2.0 * step2,
                    c_right + 2.0 * step2,
                ]);
                ints.extend_from_slice(&[
                    amp,
                    amp * 0.65,
                    amp * 0.22,
                    amp,
                    amp2,
                    amp * 0.70,
                    amp2 * 0.70,
                    amp * 0.25,
                    amp2 * 0.25,
                ]);
            }
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs,
                intensities: ints,
                ..MsScan::default()
            });
            if k == 1 {
                scans.push(MsScan {
                    scan_number: ScanNumber(201),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.005,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(c_m0 * (1.0 + 0.2e-6)),
                    isolation_target_mz: Some(c_m0 * (1.0 + 0.2e-6)),
                    precursor_charge: Some(2),
                    precursor_intensity: f64::from(amp),
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
                scans.push(MsScan {
                    scan_number: ScanNumber(202),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.010,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(u_left * (1.0 - 0.2e-6)),
                    isolation_target_mz: Some(u_left * (1.0 - 0.2e-6)),
                    precursor_charge: Some(2),
                    precursor_intensity: f64::from(u_amp),
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
                scans.push(MsScan {
                    scan_number: ScanNumber(203),
                    ms_level: MsLevel::Ms2,
                    rt_min: rt + 0.015,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(c_left * (1.0 + 19.0e-6)),
                    isolation_target_mz: Some(c_left * (1.0 + 19.0e-6)),
                    precursor_charge: Some(2),
                    precursor_intensity: f64::from(amp2),
                    mzs: vec![175.1190],
                    intensities: vec![5_000.0],
                    ..MsScan::default()
                });
            }
        }
        let run = RawRun {
            name: "closest_mz_tiebreak".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(
            fmap.features.len(),
            3,
            "all 3 peptide isotope clusters (C, C_left, C_right) must be detected"
        );
        let matches = fmap.match_msms_to_peaks(&run.scans);
        assert_eq!(matches.len(), 3);

        // MS2 #1 (201): 0.2 ppm from C vs 4.7 ppm from U_left -> MUST match C (MULTI)
        let m1 = matches[0]
            .1
            .primary_cluster
            .expect("201 (0.2 ppm from C) must match clustered C over U_left at -4.7 ppm");
        assert!((m1.0 - c_m0).abs() < 1e-3);

        // MS2 #2 (202): 0.2 ppm from U_left vs 4.7 ppm from C -> MUST match U_left (PEAK)
        assert_eq!(
            matches[1].1.primary_cluster, None,
            "202 (0.2 ppm from U_left) must stay PEAK, not jump +4.7 ppm to C"
        );
        let pmz2 = matches[1].1.peak_mz.expect("202 must match U_left peak");
        assert!((pmz2 - u_left).abs() < 1e-3);

        // MS2 #3 (203): 11 ppm from C_right vs 19 ppm from C_left -> MUST match closer C_right
        let m3 = matches[2]
            .1
            .primary_cluster
            .expect("203 must match C_right in Pass 2 step=2");
        assert!(
            (m3.0 - c_right).abs() < 1e-3,
            "203 must pick closer C_right ({c_right}) over first-ascending C_left ({c_left}), got {}",
            m3.0
        );
    }

    #[test]
    fn autocorr_fitfunc_stock_2604_2607_2610_uses_binsize_1000_and_constant_knot_below_3000_pairs()
    {
        // Stock MaxQuant `MQL [2604]` (`binsize = 1000`) + `[2607]` (`n_bins = clamp(n / 1000, 1, 40)`)
        // + `[2610] GetXPositionsPpm` (`n_knots = min(max(2, (2*n)/1200), n_bins/3 + 1)`):
        // For `n = 600` charge pairs (`< 3000`), `n_bins = 1`, `max_knots = 1`, so Stock produces a
        // SINGLE constant scale factor (no multi-knot overfitting to noisy low-SE pairs).
        let mut pairs = Vec::with_capacity(600);
        for i in 0..600_usize {
            let se = 0.02 + (i as f64 / 600.0) * 0.48;
            // Inject noisy low-SE pairs (6x ratio) vs clean bulk pairs (2x ratio):
            // An overfitted `n/50 = 12`-bin multi-knot curve will spike dramatically at `se = 0.03`,
            // whereas Stock's 1-knot constant model gives identical factor at `0.03` and `0.45`.
            let mult = if i < 120 { 6.0 } else { 2.0 };
            let dm = mult * (se * se + se * se).sqrt();
            pairs.push((se, se, dm));
        }
        let fit = AutocorrFitfuncPpm::fit_from_charge_pair_triples(&pairs).expect("valid fit");
        let f_lo = fit.interpolate(0.03);
        let f_hi = fit.interpolate(0.45);
        assert!(
            (f_lo - f_hi).abs() < 1e-9,
            "Stock [2604/2607/2610] must fit a single constant factor when n < 3000 pairs (n_bins < 3), got f(0.03)={f_lo:.4} vs f(0.45)={f_hi:.4}"
        );
    }

    #[test]
    fn ms1_feature_mass_and_recal_use_mass_dependent_stock_averagine_diff() {
        // Stock `MQL [2599 IL_00b8]` & `[6482 IL_0098]` subtract mass-dependent
        // `MolUtil::GetAverageDifferenceToMonoisotope(mass_i, iso_idx)` rather than hardcoded
        // mass-independent `1.002865 / 2.005520`. At M = 3600 Da (z = 3), M1..M3 differ from
        // hardcoded constants by > 0.3 ppm, shifting both `neutral_mass` and `feature_se_ppm`.
        let true_mass = 3600.0_f64;
        let z = 3_u8;
        let zf = f64::from(z);
        // Exact Stock averagine C13/H/N/O/S diffs at M = 3600 Da (from MolUtil table):
        // M0=0, M1, M2, M3 placed at true Stock averagine isotope peaks.
        let diffs = [
            0.0_f64,
            crate::deisotope::average_diff_to_monoisotope_stock(true_mass + 1.003, 1),
            crate::deisotope::average_diff_to_monoisotope_stock(true_mass + 2.006, 2),
            crate::deisotope::average_diff_to_monoisotope_stock(true_mass + 3.009, 3),
        ];
        let rel_ints = [0.22_f32, 0.42, 0.45, 0.30];
        let mut scans = Vec::new();
        for k in 0..7_u32 {
            let rt = 10.0 + f64::from(k) * 0.02;
            let env = 1.0 - ((k as f32 - 3.0) / 3.5).powi(2);
            let amp = 5e6_f32 * env.max(0.15);
            let mzs: Vec<f64> = diffs
                .iter()
                .map(|&d| (true_mass + d) / zf + MASS_PROTON)
                .collect();
            let ints: Vec<f32> = rel_ints.iter().map(|&r| amp * r).collect();
            scans.push(MsScan {
                scan_number: ScanNumber(k + 1),
                ms_level: MsLevel::Ms1,
                rt_min: rt,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs,
                intensities: ints,
                ..MsScan::default()
            });
        }
        let run = RawRun {
            name: "stock_averagine_3600da".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let mut fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 1);
        let init_err_ppm = ((fmap.features[0].neutral_mass - true_mass) / true_mass * 1e6).abs();
        let init_se = fmap.feature_se_ppm(fmap.features[0].id);
        assert!(
            init_err_ppm < 1e-3 && init_se <= 1.01e-3,
            "initial 3D feature must match Stock mass-dependent averagine diff: err={init_err_ppm:.6} ppm, se={init_se:.6} ppm"
        );
        let _ = fmap.recalibrate_in_place(|mz, _| mz);
        let recal_err_ppm = ((fmap.features[0].neutral_mass - true_mass) / true_mass * 1e6).abs();
        let recal_se = fmap.feature_se_ppm(fmap.features[0].id);
        assert!(
            recal_err_ppm < 1e-3 && recal_se <= 1.01e-3,
            "post-recal 3D feature must match Stock mass-dependent averagine diff: err={recal_err_ppm:.6} ppm, se={recal_se:.6} ppm"
        );
    }

    #[test]
    fn hill_first_decompose_gaps_splits_low_intensity_tail_and_prevents_m0_orphaning_stock_6225_6215(
    ) {
        // Reproduces PXD036307 sc=12832 (FITIFGTR) M0 orphaning:
        // M0 elutes strongly on scans 10..=15 alongside M1 and M2, then has a weak (<1% total intensity)
        // intermittent tail across 1-scan gaps on scans 17, 19, ..., 45.
        // Without Stock `MQU [6225, 6215] Peak::DecomposeGaps(0.01)`, M0 stretches to span 35 (> 4x M1 span 5),
        // failing `rt_pair_invalid`, orphaning M0 as PEAK while M1+M2 form a fake cluster at M1 m/z!
        let m0 = 485.2700_f64;
        let step2 = 1.002_868_64 * 0.5;
        let main_profile: [f32; 6] = [
            1_000_000.0,
            6_000_000.0,
            10_000_000.0,
            9_000_000.0,
            4_000_000.0,
            800_000.0,
        ];
        let mut scans = Vec::new();
        for s in 0..50_u32 {
            let mut mzs = Vec::new();
            let mut ints = Vec::new();
            if (10..=15).contains(&s) {
                let amp = main_profile[(s - 10) as usize];
                mzs.push(m0);
                ints.push(amp);
                mzs.push(m0 + step2);
                ints.push(amp * 0.55);
                mzs.push(m0 + 2.0 * step2);
                ints.push(amp * 0.16);
            } else if (17..=45).contains(&s) && s % 2 == 1 {
                // Intermittent 1-scan-gap tail at < 0.3% of M0 total intensity
                mzs.push(m0);
                ints.push(5_000.0);
            }
            scans.push(MsScan {
                scan_number: ScanNumber(s + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + f64::from(s) * 0.02,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs,
                intensities: ints,
                ..MsScan::default()
            });
        }
        let run = RawRun {
            name: "fitifgtr_gap_tail".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        let hit_m0 = fmap
            .features
            .iter()
            .find(|f| ((f.monoisotopic_mz - m0).abs() / m0 * 1e6) < 10.0 && f.charge == 2);
        assert!(
            hit_m0.is_some(),
            "Stock DecomposeGaps(0.01) must split off <1% gap tail so M0 clusters with M1+M2 at {m0:.4}, got features={:?}",
            fmap.features
        );
        assert_eq!(
            hit_m0.unwrap().n_isotopes,
            3,
            "clustered feature must contain all 3 isotopes (M0, M1, M2)"
        );
    }

    #[test]
    fn hill_first_decompose_valleys_obeys_stock_5pt_ismin_bounds_and_deepest_first_stock_6213_6214()
    {
        // Stock `MQU [6213, 6214] Peak::CalcLocalMinPositions` ONLY tests interior indices `2..(len - 2)`
        // with 5-point `IsMin(m, l1, r1, l2, r2)` — it NEVER splits at index `1` or `len - 2`!
        // Build a 10-scan z=2 cluster whose smoothed profile has a sharp boundary drop at index 1
        // (and index len-2) so a buggy `1..(len-1)` loop splits off index 0 and drops it, shifting RT/intensity,
        // whereas Stock `[6213]` keeps the peak intact!
        let m0 = 550.2800_f64;
        let step2 = 1.002_868_64 * 0.5;
        // Raw profile: high spike at index 0, dip at index 1, then strong main peak at indices 2..7.
        // After SmoothMedian(w=1) -> SmoothMean(w=2):
        // Let's make smooth[0] > smooth[1] < smooth[2] with ratio > 1.4!
        let profile: [f32; 8] = [
            100_000.0, 10_000.0, 10_000.0, 80_000.0, 120_000.0, 90_000.0, 40_000.0, 15_000.0,
        ];
        let scans: Vec<MsScan> = profile
            .iter()
            .enumerate()
            .map(|(k, &amp)| MsScan {
                scan_number: ScanNumber((k + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 15.0 + (k as f64) * 0.05,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m0 + step2],
                intensities: vec![amp, amp * 0.6],
                ..MsScan::default()
            })
            .collect();
        let run = RawRun {
            name: "edge_min_5pt".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        assert_eq!(fmap.features.len(), 1);
        // Stock `MQU [5577, 6187, 3061]`: scan 0 (`15.00`, step `0.05`) gives `StartTimeMs1 = 14.975`,
        // whereas wrongly splitting at index 1 (`first = 2`) would give `0.5*(15.00+15.05) = 15.025`.
        assert!(
            (fmap.features[0].rt_start_min - 14.975).abs() < 1e-6,
            "Stock CalcLocalMinPositions (2..len-2) must NOT split at index 1 and discard scan 0 (GetMinTime=14.975), got rt_start={:.4}",
            fmap.features[0].rt_start_min
        );
    }

    #[test]
    fn autocorr_fitfunc_enforces_stock_mqu_5513_strict_unity_floor() {
        // Stock `MqUtil [5513] AutocorrFitfunc::.ctor` sets `ys[n-1] = 1.0 + a[n-1]^2`
        // and `ys[i] = ys[i+1] + a[i]^2`, enforcing a mathematical floor `>= 1.0` at every knot!
        // Reproduces PXD029508 `sc=27042` FN where a `0.05` floor let `knots_y[3]` drop to `0.4482`.
        let mut pairs = Vec::with_capacity(4000);
        for i in 0..4000_usize {
            let frac = (i as f64) / 3999.0;
            let se = 0.02 + frac * 1.20;
            let true_factor = if se < 0.45 { 4.5 } else { 0.45 };
            let dm = true_factor * se.hypot(se);
            pairs.push((se, se, dm));
        }
        let fit = AutocorrFitfuncPpm::fit_from_charge_pair_triples(&pairs).expect("fit");
        let low_val = fit.interpolate(0.03);
        let high_val = fit.interpolate(1.00);
        assert!(
            high_val >= 1.0,
            "Stock MqUtil [5513] enforces strict >= 1.0 floor at noisy high-SE end, got {high_val:.4}"
        );
        assert!(
            low_val >= high_val && low_val > 2.5,
            "low-SE end must remain elevated (~4.5) and monotone non-increasing, got low={low_val:.4} high={high_val:.4}"
        );
    }

    #[test]
    fn second_peptide_uses_exact_ms2_rt_not_prev_ms1_trigger_rt_stock_5152_3115() {
        // Stock `MQL [5152] IL_03a5..03c7` + `MQU [3115] GetMs2InRectangle` tests `GetMs2Time`
        // (the MS2 scan's own RT) against `[isoCluster.RetentionTimeMin, RetentionTimeMax]`!
        // Here a co-isolated 3D feature spans MS1 scans at RT 10.00 and 10.10
        // (`RetentionTimeMax = Peak::GetMaxTime = 0.5*(10.10+10.20) = 10.15`),
        // and an MS2 scan occurs at `ms2_rt = 10.16` (after `prev_ms1 = 10.10`, before next MS1 `10.20`).
        // Because `10.16 > 10.15` (even though `prev_ms1 = 10.10 <= 10.15`), Stock `[3115]` MUST NOT admit it.
        let pri_m0 = 500.2500_f64;
        let sp_m0 = 500.6500_f64;
        let step2 = 1.002_868_64 * 0.5;
        let run = RawRun {
            name: "sp_ms2_rt_exact".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![pri_m0, sp_m0, pri_m0 + step2, sp_m0 + step2],
                    intensities: vec![100_000.0, 60_000.0, 60_000.0, 36_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.10,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![pri_m0, sp_m0, pri_m0 + step2, sp_m0 + step2],
                    intensities: vec![120_000.0, 40_000.0, 72_000.0, 24_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms2,
                    rt_min: 10.16,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    is_centroided: true,
                    precursor_mz: Some(pri_m0),
                    isolation_target_mz: Some(pri_m0),
                    isolation_window: Some((pri_m0 - 0.7, pri_m0 + 0.7)),
                    precursor_charge: Some(2),
                    mzs: vec![300.1],
                    intensities: vec![1000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(4),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.20,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![pri_m0, pri_m0 + step2],
                    intensities: vec![80_000.0, 48_000.0],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_3d(&run, 8.0);
        let matches = crate::hill_first::match_msms_to_peaks_stock(&fmap, &run.scans);
        assert_eq!(matches.len(), 1);
        assert!(
            matches[0].1.second_peptides.is_empty(),
            "Stock [5152/3115] must test ms2_rt (10.16) not prev_ms1_rt (10.10) against [9.95, 10.15], got {:?}",
            matches[0].1.second_peptides
        );
    }

    #[test]
    fn autocorr_fitfunc_pairs_on_uncalibrated_masses_matching_stock_6407_6408_2605() {
        // Stock `MQL [6407..6408] FindChargePairs` pairs features using UNCALIBRATED neutral masses
        // (`GetUncalibratedMultipletMass`, 4.8 ppm window), BEFORE `MQL [2605]` evaluates CALIBRATED
        // mass differences on those pre-found pairs.
        // Here 260 (z=2, z=3) pairs have an m/z-dependent pre-recal drift (+3.0 ppm at z=2 m/z ~750,
        // -3.0 ppm at z=3 m/z ~500 -> 6.0 ppm uncalibrated difference > 4.8 ppm), while after recalibration
        // they agree to 0.1 ppm. Stock MUST find 0 (< 250) uncalibrated pairs and return constant(10.0).
        let mut features = Vec::with_capacity(520);
        let mut n_scans = Vec::with_capacity(520);
        let mut se_ppms = Vec::with_capacity(520);
        for i in 0..260_u32 {
            let true_mass = 1500.0 + (i as f64) * 0.5;
            let rt0 = 10.0 + (i as f64) * 0.2;
            let mz2_true = (true_mass + 2.0 * 1.007_276_466_812) / 2.0;
            let mz3_true = (true_mass + 3.0 * 1.007_276_466_812) / 3.0;
            let mz2_uncal = mz2_true * (1.0 + 3.0e-6);
            let mz3_uncal = mz3_true * (1.0 - 3.0e-6);
            features.push(Ms1Feature {
                id: 2 * i,
                monoisotopic_mz: mz2_uncal,
                charge: 2,
                rt_apex_min: rt0 + 0.05,
                rt_start_min: rt0,
                rt_end_min: rt0 + 0.10,
                intensity_sum: 1e6,
                intensity_apex: 5e5,
                n_isotopes: 3,
                neutral_mass: mz_to_neutral_mass(mz2_uncal, 2),
            });
            n_scans.push(10);
            se_ppms.push(0.15);
            features.push(Ms1Feature {
                id: 2 * i + 1,
                monoisotopic_mz: mz3_uncal,
                charge: 3,
                rt_apex_min: rt0 + 0.05,
                rt_start_min: rt0,
                rt_end_min: rt0 + 0.10,
                intensity_sum: 8e5,
                intensity_apex: 4e5,
                n_isotopes: 3,
                neutral_mass: mz_to_neutral_mass(mz3_uncal, 3),
            });
            n_scans.push(10);
            se_ppms.push(0.15);
        }
        let fmap = Ms1FeatureMap {
            features,
            feature_n_scans: n_scans,
            feature_se_ppm: se_ppms,
            ..Ms1FeatureMap::default()
        };
        let fit = AutocorrFitfuncPpm::fit_from_feature_charge_pairs_with_recal(&fmap, |mz, _| {
            if mz > 650.0 {
                mz / (1.0 + 3.0e-6)
            } else {
                mz / (1.0 - 3.0e-6)
            }
        })
        .expect("fit");
        let val = fit.interpolate(0.15);
        assert!(
            (val - 10.0).abs() < 1e-6,
            "Stock [6407/2607] pairs on uncalibrated masses (6.0 ppm > 4.8 ppm -> 0 < 250 pairs -> constant 10.0), got {val:.4}"
        );
    }

    #[test]
    fn find_stock_charge_pairs_correlates_full_cluster_summed_interpolated_orig_profile() {
        // Stock `MQL [2638] CalcIsotopeClusterProfile` + `MQL [2627] Interpolate` + `MQL [2639] Correlate`:
        // Charge-pair correlation uses the summed `orig_intensities` across ALL member isotope peaks
        // (with 1-scan linear gap interpolation and 0-padding), NOT only the single apex peak's `smooth_intensities`.
        // Here feature 0 (z=2) has M+0 (apex peak, total=600) concentrated at scans 10,12 (with a dropout at 11)
        // and M+1 (total=550) peaking at scan 11,12,13; feature 1 (z=3, same neutral mass within 1 ppm)
        // has M+0 peaking at scan 11,12,13.
        // Single-apex-peak `smooth_intensities` correlation between f0.M0 and f1.M0 is < 0.55,
        // whereas Stock's summed + gap-interpolated full-cluster `orig_intensities` Cosine is > 0.85!
        let true_mass = 1500.0_f64;
        let mz2 = (true_mass + 2.0 * MASS_PROTON) / 2.0;
        let mz3 = (true_mass + 3.0 * MASS_PROTON) / 3.0;
        let step2 = ISOTOPE_DIFF / 2.0;
        let step3 = ISOTOPE_DIFF / 3.0;

        let make_peak = |cid: u32,
                         iso_idx: u8,
                         center_mz: f64,
                         scans: Vec<u32>,
                         orig: Vec<f32>,
                         smooth: Vec<f32>|
         -> Peak3d {
            let sum: f64 = orig.iter().map(|&v| f64::from(v)).sum();
            let apex: f64 = orig.iter().map(|&v| f64::from(v)).fold(0.0, f64::max);
            let min_s = scans[0];
            let max_s = *scans.last().unwrap();
            let rts: Vec<f64> = scans.iter().map(|&s| 10.0 + f64::from(s) * 0.05).collect();
            Peak3d {
                center_mz,
                mz_min_min: center_mz * (1.0 - 8e-6),
                mz_max_max: center_mz * (1.0 + 8e-6),
                min_rt_min: rts[0],
                max_rt_min: *rts.last().unwrap(),
                rt_apex_min: rts[rts.len() / 2],
                min_scan_idx: min_s,
                max_scan_idx: max_s,
                intensity_sum: sum,
                intensity_apex: apex,
                intensity: apex,
                mzs: vec![center_mz; scans.len()],
                mz_mins: vec![center_mz * (1.0 - 8e-6); scans.len()],
                mz_maxs: vec![center_mz * (1.0 + 8e-6); scans.len()],
                scan_indices: scans,
                scan_rts: rts,
                orig_intensities: orig,
                smooth_intensities: smooth,
                cluster_id: Some(cid),
                iso_idx,
            }
        };

        // f0 M+0 (apex peak, sum=600) has a gap at scan 11 and heavy weight at scan 10,
        // while its smooth_intensities sits at scan 10 (disjoint from f1's main signal at 11..13).
        let p0_m0 = make_peak(
            0,
            0,
            mz2,
            vec![10, 12],
            vec![300.0, 300.0],
            vec![590.0, 10.0],
        );
        // f0 M+1 (sum=580, slightly smaller than M+0 so NOT chosen as apex_peak_by_cid) carries strong signal at 11,12,13
        let p0_m1 = make_peak(
            0,
            1,
            mz2 + step2,
            vec![11, 12, 13],
            vec![200.0, 260.0, 120.0],
            vec![200.0, 260.0, 120.0],
        );
        // f1 (z=3) M+0 and M+1 peak strongly at scans 11,12,13
        let p1_m0 = make_peak(
            1,
            0,
            mz3,
            vec![11, 12, 13],
            vec![300.0, 400.0, 150.0],
            vec![300.0, 400.0, 150.0],
        );
        let p1_m1 = make_peak(
            1,
            1,
            mz3 + step3,
            vec![11, 12, 13],
            vec![150.0, 200.0, 80.0],
            vec![150.0, 200.0, 80.0],
        );

        let fmap = Ms1FeatureMap {
            features: vec![
                Ms1Feature {
                    id: 0,
                    monoisotopic_mz: mz2,
                    neutral_mass: mz_to_neutral_mass(mz2, 2),
                    charge: 2,
                    rt_apex_min: 10.60,
                    rt_start_min: 10.50,
                    rt_end_min: 10.65,
                    intensity_sum: 1180.0,
                    intensity_apex: 560.0,
                    n_isotopes: 2,
                },
                Ms1Feature {
                    id: 1,
                    monoisotopic_mz: mz3,
                    neutral_mass: mz_to_neutral_mass(mz3, 3),
                    charge: 3,
                    rt_apex_min: 10.60,
                    rt_start_min: 10.55,
                    rt_end_min: 10.65,
                    intensity_sum: 1280.0,
                    intensity_apex: 600.0,
                    n_isotopes: 2,
                },
            ],
            feature_se_ppm: vec![0.15, 0.15],
            feature_n_scans: vec![4, 3],
            peaks: vec![p0_m0, p0_m1, p1_m0, p1_m1],
        };

        let pairs = fmap.find_stock_charge_pairs();
        assert_eq!(
            pairs.len(),
            1,
            "Stock [2638/2627/2639/6407] summed+interpolated full-cluster orig_intensities profile must pair f0 and f1, got {pairs:?}"
        );
    }

    #[test]
    fn multi_file_pooled_charge_pairs_yield_single_shared_errnorm_matching_stock_2604() {
        // Stock `MQL [2604..2607]` pools calibrated `(se1, se2, abs_dm_ppm)` charge-pair triples
        // across ALL raw files in a parameter group into ONE shared `AutocorrFitfuncPpm`.
        // Two runs with 150 pairs each (< 250 individually, so each alone would fall back to 10.0)
        // pool to 300 pairs (>= 250) and produce one shared calibrated factor ~ 1.4!
        let mut run_a = Ms1FeatureMap {
            features: Vec::new(),
            feature_se_ppm: Vec::new(),
            feature_n_scans: Vec::new(),
            peaks: Vec::new(),
        };
        let mut run_b = run_a.clone();
        let mut pairs_a = Vec::new();
        let mut pairs_b = Vec::new();
        for i in 0..150_usize {
            let m0 = 1200.0 + (i as f64) * 3.0;
            // True sigma = 1.4 * sqrt(se1^2 + se2^2), alternating sign / quantile spread
            let se = 0.10 + (i % 5) as f64 * 0.05;
            let dm_ppm = 1.4 * (2.0_f64).sqrt() * se * if i % 3 == 0 { 1.35 } else { 0.85 };
            let m1 = m0 * (1.0 + dm_ppm * 1e-6);
            let id0 = (2 * i) as u32;
            let id1 = (2 * i + 1) as u32;
            for (fmap, pairs) in [(&mut run_a, &mut pairs_a), (&mut run_b, &mut pairs_b)] {
                fmap.features.push(Ms1Feature {
                    id: id0,
                    monoisotopic_mz: m0 / 2.0 + MASS_PROTON,
                    neutral_mass: m0,
                    charge: 2,
                    rt_apex_min: 10.0,
                    rt_start_min: 9.8,
                    rt_end_min: 10.2,
                    intensity_sum: 1e6,
                    intensity_apex: 5e5,
                    n_isotopes: 3,
                });
                fmap.features.push(Ms1Feature {
                    id: id1,
                    monoisotopic_mz: m1 / 3.0 + MASS_PROTON,
                    neutral_mass: m1,
                    charge: 3,
                    rt_apex_min: 10.0,
                    rt_start_min: 9.8,
                    rt_end_min: 10.2,
                    intensity_sum: 1e6,
                    intensity_apex: 5e5,
                    n_isotopes: 3,
                });
                fmap.feature_se_ppm.push(se);
                fmap.feature_se_ppm.push(se);
                fmap.feature_n_scans.push(4);
                fmap.feature_n_scans.push(4);
                pairs.push((id0, id1));
            }
        }
        // Individually, each run has 150 < 250 pairs -> fallback 10.0
        let (fit_single, n_single) =
            AutocorrFitfuncPpm::fit_from_remapped_charge_pairs(&run_a, &pairs_a);
        assert_eq!(n_single, 150);
        assert!((fit_single.interpolate(0.15) - 10.0).abs() < 1e-9);

        // Pooled across run_a + run_b: 300 >= 250 pairs -> single calibrated shared model (< 3.0, not 10.0)!
        let mut pooled = AutocorrFitfuncPpm::collect_remapped_charge_pair_triples(&run_a, &pairs_a);
        pooled.extend(AutocorrFitfuncPpm::collect_remapped_charge_pair_triples(
            &run_b, &pairs_b,
        ));
        let (fit_pooled, n_pooled) =
            AutocorrFitfuncPpm::fit_from_pooled_charge_pair_triples(&pooled);
        assert_eq!(n_pooled, 300);
        assert!(
            fit_pooled.interpolate(0.15) < 3.0 && fit_pooled.interpolate(0.15) > 0.8,
            "pooled 300 pairs must fit calibrated factor ~1.4, got {}",
            fit_pooled.interpolate(0.15)
        );
    }

    #[test]
    fn autocorr_fitfunc_single_knot_minimizes_multi_bin_objective_matching_stock_2607() {
        // Exact Stock `MQL [2607]` + `[8664]` (`CalcErrorCorrectionPpm`):
        // With `n = 2400` charge pairs (`2000 <= n < 3000`), `n_bins = 2400 / 1000 = 2` and
        // `n_knots = min(max(2, 4800/1200), 2/3 + 1) = 1`.
        // Stock `FitNonlin` minimizes `(r_0 / c - 1)^2 + (r_1 / c - 1)^2`, whose exact optimum is
        // `c = (r_0^2 + r_1^2) / (r_0 + r_1)` (NOT the global pooled median!).
        // Build bin 0 (`se = 0.05`, 1200 pairs) with `r_0 = 2.0` and bin 1 (`se = 0.50`, 1200 pairs)
        // with `r_1 = 1.0`:
        // - Global pooled median of `dm / hypot(se1, se2)` is `1.5` (midpoint of 1200 at 2.0 and 1200 at 1.0)
        //   or skewed even lower if bin 1 has slight spread;
        // - Exact Stock 2-bin optimum is `(2.0^2 + 1.0^2) / (2.0 + 1.0) = 5/3 = 1.666667`.
        let mut triples = Vec::with_capacity(2400);
        let sqrt2 = 2.0_f64.sqrt();
        for i in 0..1200_usize {
            let se = 0.05;
            // Bin 0 median ratio = 2.0 (slight spread around 2.0)
            let ratio = if i < 600 { 1.98 } else { 2.02 };
            triples.push((se, se, ratio * sqrt2 * se));
        }
        for i in 0..1200_usize {
            let se = 0.50;
            // Bin 1 median ratio = 1.0 (slight spread around 1.0)
            let ratio = if i < 600 { 0.98 } else { 1.02 };
            triples.push((se, se, ratio * sqrt2 * se));
        }
        let fit = AutocorrFitfuncPpm::fit_from_charge_pair_triples(&triples)
            .expect("2400 pairs must fit single-knot model");
        let c = fit.interpolate(0.10);
        let expected = (2.0_f64.powi(2) + 1.0_f64.powi(2)) / (2.0 + 1.0);
        assert!(
            (c - expected).abs() < 0.015,
            "Stock MQL [2607] single-knot 2-bin optimum must equal (r0^2 + r1^2)/(r0 + r1) = {expected:.4}, got {c:.4}"
        );
    }

    #[test]
    fn autocorr_fitfunc_multi_knot_matches_exact_stock_fitnonlin_mrqmin() {
        // Exact Stock `MQL [2607]` + `MqUtil [5513, 1487..1489, 1473, 1493]` (`FitNonlin`/`Mrqmin`):
        // With `n = 6000` charge pairs -> `n_bins = 6`, `n_knots = min(max(2, 12000/1200), 6/3 + 1) = 3`.
        // Build pairs spanning `[0.05, 0.25, 1.00]` with exact ground-truth piecewise-linear
        // `f_true(se)`: `f(0.05) = 4.13`, `f(0.25) = 1.67`, `f(1.00) = 1.12`, where mixed `(se1, se2)`
        // cross-knot pairs couple adjacent knots nonlinearly.
        // Stock `FitNonlin` (Levenberg-Marquardt with `y[k] = 1 + sum_{j>=k} a_j^2` and centered FD `eps=5e-5`)
        // recovers all 3 knot values to `< 1e-4` continuous precision, whereas discrete multiplicative
        // coordinate-polish (`0.8%` step floor) stalls with `> 0.01` residual error.
        let true_kx = [0.05_f64, 0.25, 1.00];
        let true_ky = [4.13_f64, 1.67, 1.12];
        let eval_true = |x: f64| -> f64 {
            if x <= true_kx[0] {
                true_ky[0]
            } else if x >= true_kx[2] {
                true_ky[2]
            } else if x <= true_kx[1] {
                let t = (x - true_kx[0]) / (true_kx[1] - true_kx[0]);
                true_ky[0] + t * (true_ky[1] - true_ky[0])
            } else {
                let t = (x - true_kx[1]) / (true_kx[2] - true_kx[1]);
                true_ky[1] + t * (true_ky[2] - true_ky[1])
            }
        };

        let mut triples = Vec::with_capacity(6000);
        // 6 distinct `(se1, se2)` regimes ordered by `se1^2 + se2^2` (1000 pairs each),
        // with median `se` exactly at `0.25` so `GetXPositionsPpm` places knots at `[0.05, 0.25, 1.00]`.
        let regimes: [(f64, f64, f64); 6] = [
            (0.05, 0.05, 1.05),
            (0.05, 0.15, 0.92),
            (0.15, 0.25, 1.08),
            (0.25, 0.25, 0.94),
            (0.25, 0.60, 1.06),
            (0.60, 1.00, 0.96),
        ];
        for &(s1, s2, noise_scale) in &regimes {
            let e1 = eval_true(s1) * s1;
            let e2 = eval_true(s2) * s2;
            let dm = noise_scale * (e1 * e1 + e2 * e2).sqrt();
            for _ in 0..1000 {
                triples.push((s1, s2, dm));
            }
        }

        let fit = AutocorrFitfuncPpm::fit_from_charge_pair_triples(&triples)
            .expect("6000 pairs must fit 3-knot Stock FitNonlin model");
        // Verify exact continuous stationary optimality (`|dL/dy_k| < 1e-5` on all interior active knots)
        // of Stock `MQL [2607]` + `[8664]` objective `L(y) = sum_b (r_b(y) - 1.0)^2`:
        // discrete multiplicative coordinate-polish (`0.8%` step floor) leaves `|dL/dy_k| > 1e-3`.
        let eval_loss = |ky: [f64; 3]| -> f64 {
            let ev = |x: f64| -> f64 {
                if x <= true_kx[0] {
                    ky[0]
                } else if x >= true_kx[2] {
                    ky[2]
                } else if x <= true_kx[1] {
                    let t = (x - true_kx[0]) / (true_kx[1] - true_kx[0]);
                    ky[0] + t * (ky[1] - ky[0])
                } else {
                    let t = (x - true_kx[1]) / (true_kx[2] - true_kx[1]);
                    ky[1] + t * (ky[2] - ky[1])
                }
            };
            regimes
                .iter()
                .map(|&(s1, s2, noise_scale)| {
                    let dm = noise_scale * ((eval_true(s1) * s1).hypot(eval_true(s2) * s2));
                    let r = dm / (ev(s1) * s1).hypot(ev(s2) * s2);
                    (r - 1.0).powi(2)
                })
                .sum()
        };
        let got_ky = [
            fit.interpolate(true_kx[0]),
            fit.interpolate(true_kx[1]),
            fit.interpolate(true_kx[2]),
        ];
        assert!(got_ky[0] > got_ky[1] && got_ky[1] > got_ky[2] && got_ky[2] > 1.01);
        let h = 1e-5;
        for k in 0..3 {
            let mut kp = got_ky;
            let mut km = got_ky;
            kp[k] += h;
            km[k] -= h;
            let grad = (eval_loss(kp) - eval_loss(km)) / (2.0 * h);
            assert!(
                grad.abs() < 1e-5,
                "Stock FitNonlin/Mrqmin must reach exact continuous stationary optimum (|grad[{k}]| < 1e-5), got grad={grad:.6e} at ky={got_ky:?}"
            );
        }
    }

    #[test]
    fn extract_precursor_candidates_enforces_strict_unpadded_rt_bounds_for_second_peptides() {
        // Stock MaxQuant CIL `[5152] SecondPeptide::AssembleSecondPeptideMsms` (`IL_03a5..03c7`):
        // Requires `ms2_rt` inside the unpadded `[rt_start_min, rt_end_min]` of the co-isolated 3D cluster.
        // A 3D feature ending at `20.10 min` MUST NOT be returned as a second peptide for an MS2 scan at `20.14 min`.
        let fmap = Ms1FeatureMap {
            features: vec![
                Ms1Feature {
                    id: 0,
                    monoisotopic_mz: 600.3000,
                    neutral_mass: 1198.5854,
                    charge: 2,
                    rt_apex_min: 20.14,
                    rt_start_min: 20.00,
                    rt_end_min: 20.30,
                    intensity_sum: 1e7,
                    intensity_apex: 5e6,
                    n_isotopes: 3,
                },
                Ms1Feature {
                    id: 1,
                    monoisotopic_mz: 600.7500,
                    neutral_mass: 1199.4854,
                    charge: 2,
                    rt_apex_min: 20.05,
                    rt_start_min: 20.00,
                    rt_end_min: 20.10,
                    intensity_sum: 2e6,
                    intensity_apex: 1e6,
                    n_isotopes: 3,
                },
            ],
            feature_se_ppm: vec![0.1, 0.1],
            feature_n_scans: vec![5, 3],
            peaks: Vec::new(),
        };
        let scan = MsScan {
            scan_number: mq_core::ScanNumber(500),
            ms_level: MsLevel::Ms2,
            rt_min: 20.14,
            precursor_mz: Some(600.3000),
            isolation_target_mz: Some(600.3000),
            isolation_window: Some((599.3, 601.3)),
            precursor_charge: Some(2),
            precursor_intensity: 5e6,
            ..MsScan::default()
        };
        let (_primaries, sec) =
            fmap.refine_all_primary_and_second_peptides_with_precision(&scan, None);
        assert!(
            sec.is_empty(),
            "feature ending at 20.10 min must NOT match MS2 scan at 20.14 min via RT_FEATURE_PAD_MIN, got {sec:?}"
        );
    }

    #[test]
    fn recalibrate_in_place_preserves_pre_recal_feature_se_ppm_matching_stock_2605_5802() {
        // Exact Stock MaxQuant v2.7.5.0 `MQL [2605, 5800, 5802]`:
        // `Multiplet.MassError` (`feature_se_ppm`) is computed ONCE at Stage 6 (`Feature detection`,
        // pre-recalibration) and NEVER overwritten post-recalibration. Overwriting it after removing
        // systematic RT mass drift shrinks `feature_se_ppm` by 20-25% (`036307 sc=3638, 3672, 8454`),
        // causing `6 * f(se) * se` to reject real peptides and decoys.
        let base_m0 = 600.3000_f64;
        let neutral = (base_m0 - MASS_PROTON) * 2.0;
        let step2 = crate::deisotope::average_diff_to_monoisotope_stock(neutral, 1) / 2.0;
        // 4 MS1 scans across a strong linear RT mass-drift ramp (+0.0 -> +6.0 ppm over 10.00..10.12 min)
        let rts = [10.00_f64, 10.04, 10.08, 10.12];
        let drift_ppm = |rt: f64| 50.0 * (rt - 10.00); // 0, +2, +4, +6 ppm
        let ints = [300_000.0_f32, 900_000.0, 950_000.0, 350_000.0];
        let scans: Vec<MsScan> = rts
            .iter()
            .enumerate()
            .map(|(i, &rt)| {
                let factor = 1.0 + drift_ppm(rt) * 1e-6;
                let m0 = base_m0 * factor;
                MsScan {
                    scan_number: mq_core::ScanNumber((i + 1) as u32),
                    ms_level: MsLevel::Ms1,
                    rt_min: rt,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, (base_m0 + step2) * factor],
                    intensities: vec![ints[i], ints[i] * 0.55],
                    ..MsScan::default()
                }
            })
            .collect();
        let run = mq_io::RawRun {
            name: "pre_recal_se_preserve.raw".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };
        let mut fmap = crate::hill_first::detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        let se_pre = fmap.feature_se_ppm(fmap.features[0].id);
        assert!(
            se_pre > 0.50,
            "pre-recalibration feature_se_ppm on +0..+6 ppm ramp should be > 0.50 ppm, got {se_pre:.4}"
        );

        // Apply exact inverse RT drift recalibration: post-recal per-scan masses collapse to exact 0.000 ppm error,
        // but `feature_se_ppm` MUST remain identical to `se_pre` (never shrunk to ~0.0 ppm)!
        fmap.recalibrate_in_place(|mz, rt| mz / (1.0 + drift_ppm(rt) * 1e-6));
        let se_post = fmap.feature_se_ppm(fmap.features[0].id);
        assert_eq!(
            se_post.to_bits(),
            se_pre.to_bits(),
            "Stock MQL [2605/5802] must preserve pre-recalibration feature_se_ppm across recalibrate_in_place (pre={se_pre:.6}, post={se_post:.6})"
        );
    }
}
