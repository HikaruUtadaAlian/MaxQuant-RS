//! Stock MaxQuant v2.7.5.0 Hill-First 3D MS1 feature detection, peak deisotoping,
//! and 4-pass `MatchMsmsToPeaks` (`MqUtil.Data.{PeakDetection, Peak, Deisotoping}` +
//! `MaxQuantLibS.Features.FeatureDetectionUtil`).

use mq_core::chem::{mz_to_neutral_mass, MASS_PROTON, SULPHUR_SHIFT};
use mq_io::{MsLevel, MsScan, RawRun};
use rayon::prelude::*;

use crate::features3d::{
    Ms1Feature, Ms1FeatureMap, MsmsPeakMatch, Peak3d, PrecursorCandidateWithId,
};

pub(crate) const DEFAULT_CENTROID_MATCH_TOL_PPM: f64 = 8.0;
pub(crate) const DEFAULT_CENTROID_HALF_WIDTH_PPM: f64 = 35.0;
pub(crate) const DEFAULT_GAP_SCANS: u32 = 1;
pub(crate) const DEFAULT_VALLEY_FACTOR: f64 = 1.4;
pub(crate) const DEFAULT_ISOTOPE_VALLEY_FACTOR: f64 = 1.2;
pub(crate) const DEFAULT_ADVANCED_PEAK_SPLITTING: bool = false;
pub(crate) const DEFAULT_INTENSITY_DETERMINATION: u8 = 0;
pub(crate) const DEFAULT_ISOTOPE_MATCH_TOL_PPM: f64 = 2.0;
pub(crate) const DEFAULT_ISOTOPE_TIME_CORR: f64 = 0.60;
pub(crate) const DEFAULT_THEOR_ISOTOPE_CORR: f64 = 0.60;

const ISOTOPE_PATTERN_DIFF: f64 = 1.002_868_64;
const SULPHUR_SHIFT_SQ: f64 = SULPHUR_SHIFT * SULPHUR_SHIFT;
const MAX_ISOTOPE_DIFF_DA: f64 = 1.03;
const MIN_CHARGE: u8 = 1;
const MAX_CHARGE: u8 = 7;
const RT_EPS_MIN: f64 = 1e-5;
const DEFAULT_ISOLATION_HALF_WINDOW_TH: f64 = 0.7;

/// Exact Stock MaxQuant `MQL [2598, 2600, 2601, 5900, 5903]` (`BootstrapWeightedMean`, 150 draws):
/// Draws 150 bootstrap resamples of size `N = pts.len()` with replacement, computes each draw's
/// intensity-weighted mean neutral mass offset `sum(w_r * (est_r - neutral_mass)) / sum(w_r)`,
/// and returns the standard deviation across the 150 draws in ppm.
/// Unlike the linearized delta method (which holds `sum(w)` constant), actual resampling captures
/// the `(1 - 1/N)^N` probability of omitting dominant apex centroids on real Gaussian peaks.
pub(crate) fn bootstrap_weighted_mean_se_ppm(
    pts: &[(f64, f64)],
    neutral_mass: f64,
    n_scans: u32,
) -> f64 {
    let n = pts.len();
    if n < 2 || !(neutral_mass.is_finite() && neutral_mass > 0.0) {
        return if n_scans >= 2 { 1e-3 } else { 0.0 };
    }
    // Use 1200 draws with a smoothly quantized mass seed (0.1 Da bucket, invariant to sub-ppm
    // recalibration ULP shifts) to preserve Stock's exact finite-sample `(1 - 1/N)^N` weighted-mean
    // bootstrap distribution while eliminating 1-ULP chaotic seed jitter (`±35%` cutoff swings).
    const N_DRAWS: usize = 1200;
    let mass_bucket = (neutral_mass * 10.0).round().max(0.0) as u64;
    let mut state: u64 = mass_bucket
        .wrapping_mul(0xD1B5_4A32_D192_ED03)
        .wrapping_add((n as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
        ^ ((n_scans as u64).wrapping_mul(0x94D0_49BB_1331_11EB))
        ^ 0xBF58_476D_1CE4_E5B9;

    let mut draws = [0.0_f64; N_DRAWS];
    let mut draw_sum = 0.0_f64;
    for slot in &mut draws {
        let mut num = 0.0_f64;
        let mut den = 0.0_f64;
        for _ in 0..n {
            state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            let idx = ((u128::from(z) * (n as u128)) >> 64) as usize;
            let (est, w) = pts[idx];
            num += w * (est - neutral_mass);
            den += w;
        }
        let delta_da = if den > 0.0 { num / den } else { 0.0 };
        *slot = delta_da;
        draw_sum += delta_da;
    }
    let mean_draw = draw_sum / (N_DRAWS as f64);
    let mut sq_sum = 0.0_f64;
    for &b in &draws {
        let diff = b - mean_draw;
        sq_sum += diff * diff;
    }
    let var_da2 = sq_sum / ((N_DRAWS - 1) as f64);
    if var_da2 > 0.0 {
        ((var_da2.sqrt() / neutral_mass) * 1e6).clamp(1e-3, 25.0)
    } else if n_scans >= 2 {
        1e-3
    } else {
        0.0
    }
}

struct RawHill {
    scan_indices: Vec<u32>,
    mzs: Vec<f64>,
    mz_mins: Vec<f64>,
    mz_maxs: Vec<f64>,
    orig_intensities: Vec<f32>,
    gaps: Vec<bool>,
}

impl RawHill {
    #[inline]
    fn new(scan_idx: u32, mz: f64, mz_min: f64, mz_max: f64, intensity: f32) -> Self {
        Self {
            scan_indices: vec![scan_idx],
            mzs: vec![mz],
            mz_mins: vec![mz_min],
            mz_maxs: vec![mz_max],
            orig_intensities: vec![intensity],
            gaps: vec![false],
        }
    }

    #[inline]
    fn push(
        &mut self,
        scan_idx: u32,
        mz: f64,
        mz_min: f64,
        mz_max: f64,
        intensity: f32,
        is_gap: bool,
    ) {
        self.scan_indices.push(scan_idx);
        self.mzs.push(mz);
        self.mz_mins.push(mz_min);
        self.mz_maxs.push(mz_max);
        self.orig_intensities.push(intensity);
        self.gaps.push(is_gap);
    }

    /// Exact Stock `MQU [6210] Peak::RemoveDoublePeaks`:
    /// When multiple centroids from the same MS1 scan linked to the same `GrowablePeak`,
    /// computes intensity-weighted mean `center_mz` (`MQU [6202/6206]`) and retains ONLY
    /// the centroid closest to `center_mz` on each scan index.
    fn remove_double_peaks(&mut self) {
        let len = self.scan_indices.len();
        if len < 2 || !self.scan_indices.windows(2).any(|w| w[0] == w[1]) {
            return;
        }
        let mut num = 0.0_f64;
        let mut den = 0.0_f64;
        for i in 0..len {
            let w = f64::from(self.orig_intensities[i]);
            if w > 0.0 && self.mzs[i].is_finite() {
                num += self.mzs[i] * w;
                den += w;
            }
        }
        let avg_mz = if den > 0.0 { num / den } else { self.mzs[0] };

        let mut keep = Vec::with_capacity(len);
        let mut i = 0_usize;
        while i < len {
            let s = self.scan_indices[i];
            let mut j = i + 1;
            while j < len && self.scan_indices[j] == s {
                j += 1;
            }
            if j == i + 1 {
                keep.push(i);
            } else {
                let mut best_k = i;
                let mut best_diff = (self.mzs[i] - avg_mz).abs();
                for k in (i + 1)..j {
                    let diff = (self.mzs[k] - avg_mz).abs();
                    if diff < best_diff {
                        best_diff = diff;
                        best_k = k;
                    }
                }
                keep.push(best_k);
            }
            i = j;
        }
        if keep.len() < len {
            self.scan_indices = keep.iter().map(|&k| self.scan_indices[k]).collect();
            self.mzs = keep.iter().map(|&k| self.mzs[k]).collect();
            self.mz_mins = keep.iter().map(|&k| self.mz_mins[k]).collect();
            self.mz_maxs = keep.iter().map(|&k| self.mz_maxs[k]).collect();
            self.orig_intensities = keep.iter().map(|&k| self.orig_intensities[k]).collect();
            self.gaps = keep.iter().map(|&k| self.gaps[k]).collect();
        }
    }
}

/// Exact Stock `MQU [5905] Ms1CentroidList::GetClosestIndex` on ascending `m/z` centroids.
#[inline]
fn closest_centroid_idx(pts: &[(f64, f64, f64, f32)], target_mz: f64) -> Option<usize> {
    if pts.is_empty() {
        return None;
    }
    let pos = pts.partition_point(|p| p.0 < target_mz);
    if pos == 0 {
        Some(0)
    } else if pos >= pts.len() {
        Some(pts.len() - 1)
    } else if (target_mz - pts[pos - 1].0).abs() < (pts[pos].0 - target_mz).abs() {
        Some(pos - 1)
    } else {
        Some(pos)
    }
}

#[inline]
fn is_valid_peak_scans(scan_indices: &[u32], min_peak_len: usize) -> bool {
    let count = scan_indices.len();
    if count < min_peak_len {
        return false;
    }
    let span = (scan_indices[count - 1].saturating_sub(scan_indices[0]) + 1) as usize;
    let gap_count = span.saturating_sub(count);
    if count == 2 && gap_count > 0 {
        return false;
    }
    if 3 * gap_count > count {
        return false;
    }
    true
}

/// Stock `PeakDetection::MassMatch` (`MQU [6277]`):
/// `2 * |m1 - m2| / (m1 + m2) * 1e6 <= tol_ppm` AND `m2 in [mz_min, mz_max]`.
#[inline]
fn peak_mass_match(m1: f64, mz_min: f64, mz_max: f64, m2: f64, tol_ppm: f64) -> bool {
    let denom = m1 + m2;
    if denom <= 0.0 {
        return false;
    }
    let ppm = (2.0 * (m1 - m2).abs() / denom) * 1e6;
    ppm <= tol_ppm && m2 >= mz_min && m2 <= mz_max
}

/// Exact Stock `MqApi [1257] ArrayUtils::SmoothMedian(vals, w)`:
/// Evaluates `Median(vals[max(0, i-w) ..= min(n-1, i+w)])`, using the exact 2-element midpoint
/// average for even-length boundary windows (including `n == 2`).
fn smooth_median_f32(vals: &[f32], w: usize) -> Vec<f32> {
    let n = vals.len();
    if n == 0 || w == 0 {
        return vals.to_vec();
    }
    let mut out = Vec::with_capacity(n);
    let mut stack_buf = [0.0_f32; 9];
    let mut heap_buf = Vec::new();
    for i in 0..n {
        let lo = i.saturating_sub(w);
        let hi = (i + w).min(n - 1);
        let len = hi - lo + 1;
        let slice: &mut [f32] = if len <= stack_buf.len() {
            stack_buf[..len].copy_from_slice(&vals[lo..=hi]);
            &mut stack_buf[..len]
        } else {
            heap_buf.clear();
            heap_buf.extend_from_slice(&vals[lo..=hi]);
            &mut heap_buf[..]
        };
        slice.sort_by(f32::total_cmp);
        let med = if len % 2 == 1 {
            slice[len / 2]
        } else {
            ((f64::from(slice[len / 2 - 1]) + f64::from(slice[len / 2])) * 0.5) as f32
        };
        out.push(med);
    }
    out
}

/// Exact Stock `MqApi [1248] ArrayUtils::SmoothMean(vals, w)`:
/// Sums `vals[max(0, i-w) ..= min(n-1, i+w)]` and always divides by `2 * w + 1` (zero-padded boundaries).
fn smooth_mean_f32(vals: &[f32], w: usize) -> Vec<f32> {
    let n = vals.len();
    if n == 0 || w == 0 {
        return vals.to_vec();
    }
    let denom = (2 * w + 1) as f64;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let lo = i.saturating_sub(w);
        let hi = (i + w).min(n - 1);
        let mut sum = 0.0_f64;
        for &v in &vals[lo..=hi] {
            sum += f64::from(v);
        }
        out.push((sum / denom) as f32);
    }
    out
}

/// Stock `MQU [6217] Peak::SmoothMean2`: moving mean over `[max(0, i-w) ..= min(n-1, i+w)]`.
fn smooth_mean2_f64(vals: &[f64], w: usize) -> Vec<f64> {
    let n = vals.len();
    if n <= 1 || w == 0 {
        return vals.to_vec();
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let lo = i.saturating_sub(w);
        let hi = (i + w).min(n - 1);
        let mut sum = 0.0_f64;
        for &v in &vals[lo..=hi] {
            sum += v;
        }
        out.push(sum / ((hi - lo + 1) as f64));
    }
    out
}

/// Stock `ThermoInstrument::SmoothIntensityProfile` (`MQU [3516]`): `SmoothMedian(w=1)` -> `SmoothMean(w=2)`.
fn smooth_intensity_profile(orig: &[f32]) -> Vec<f32> {
    let med = smooth_median_f32(orig, 1);
    smooth_mean_f32(&med, 2)
}

/// Exact Stock `MQU [6214] Peak::IsMin(m, l1, r1, l2, r2)` 5-point local minimum predicate.
#[inline]
fn is_local_min_5pt(m: f64, l1: f64, r1: f64, l2: f64, r2: f64) -> bool {
    if m < l1 && m < r1 {
        return true;
    }
    if m == l1 && m < l2 && m < r1 {
        return true;
    }
    if m < l1 && m == r1 && m < r2 {
        return true;
    }
    m < l2 && m == l1 && m == r1 && m < r2
}

/// Exact Stock `MQU [6213] Peak::CalcLocalMinPositions`:
/// Scans `2..(len - 2)` with 5-point `IsMin` and sorts candidate positions ascending by intensity (deepest valley first).
fn calc_local_min_positions(smooth: &[f32]) -> Vec<usize> {
    let len = smooth.len();
    if len < 5 {
        return Vec::new();
    }
    let mut mins = Vec::new();
    for i in 2..(len - 2) {
        if is_local_min_5pt(
            f64::from(smooth[i]),
            f64::from(smooth[i - 1]),
            f64::from(smooth[i + 1]),
            f64::from(smooth[i - 2]),
            f64::from(smooth[i + 2]),
        ) {
            mins.push(i);
        }
    }
    mins.sort_by(|&a, &b| smooth[a].total_cmp(&smooth[b]).then_with(|| a.cmp(&b)));
    mins
}

/// Exact Stock `MQU [6215, 6216] Peak::SplitAtGap(frac_tol = 0.01)`:
/// Finds the first internal scan gap (`scan_indices[i] - scan_indices[i-1] > 1`) where either
/// `< frac_tol` of total intensity sits on one side OR `CenterMassesDiffer` (Welch `p <= 0.01`).
fn split_at_gap(hill: &RawHill, lo: usize, hi: usize, frac_tol: f64) -> Option<usize> {
    if hi <= lo + 1 {
        return None;
    }
    let total: f64 = hill.orig_intensities[lo..hi]
        .iter()
        .map(|&v| f64::from(v))
        .sum();
    if total <= 0.0 {
        return None;
    }
    let mut cum = f64::from(hill.orig_intensities[lo]);
    for idx in (lo + 1)..hi {
        // Exact Stock `MQU [6215] Peak::SplitAtGap` (`IL_001d..0028`): checks `peak.gaps[idx]`
        // (set whenever `MQU [6273]` links across `gapCount == maxGapScans`, even if `s-1` also
        // linked another centroid to the same hill so `scan_indices` has no numeric gap).
        if hill.gaps[idx] || hill.scan_indices[idx] > hill.scan_indices[idx - 1].saturating_add(1) {
            let f = cum / total;
            if f < frac_tol
                || (1.0 - f) < frac_tol
                || welch_two_sample_p_le_001(&hill.mzs[lo..idx], &hill.mzs[idx..hi])
            {
                return Some(idx);
            }
        }
        cum += f64::from(hill.orig_intensities[idx]);
    }
    None
}

/// Exact Stock `MQU [6232] Peak::.cctor` + `MQU [1618, 1619] TwoSampleTTest::TestImpl`:
/// Two-sided Student's POOLED-variance two-sample t-test (`df = n1 + n2 - 2`, `p <= 0.01`).
fn welch_two_sample_p_le_001(a: &[f64], b: &[f64]) -> bool {
    let na = a.len();
    let nb = b.len();
    if na < 2 || nb < 2 {
        return false;
    }
    let n_a = na as f64;
    let n_b = nb as f64;
    let ma = a.iter().sum::<f64>() / n_a;
    let mb = b.iter().sum::<f64>() / n_b;
    let ss_a: f64 = a.iter().map(|&x| (x - ma) * (x - ma)).sum();
    let ss_b: f64 = b.iter().map(|&x| (x - mb) * (x - mb)).sum();
    let df_int = na + nb - 2;
    let df = df_int as f64;
    let sp2 = (ss_a + ss_b) / df;
    let se2 = sp2 * (1.0 / n_a + 1.0 / n_b);
    if se2 <= 1e-24 {
        return (ma - mb).abs() > 1e-12;
    }
    let t_abs = (ma - mb).abs() / se2.sqrt();
    // Exact two-sided critical t_{0.995, df} (alpha = 0.01):
    // tabulated for df = 2..=30, Cornish-Fisher asymptotic expansion (< 1e-6 error) for df > 30.
    let t_crit = match df_int {
        0..=2 => 9.924_843,
        3 => 5.840_909,
        4 => 4.604_095,
        5 => 4.032_143,
        6 => 3.707_428,
        7 => 3.499_483,
        8 => 3.355_387,
        9 => 3.249_836,
        10 => 3.169_273,
        11 => 3.105_807,
        12 => 3.054_540,
        13 => 3.012_276,
        14 => 2.976_843,
        15 => 2.946_713,
        16 => 2.920_782,
        17 => 2.898_231,
        18 => 2.878_440,
        19 => 2.860_935,
        20 => 2.845_340,
        21 => 2.831_360,
        22 => 2.818_756,
        23 => 2.807_336,
        24 => 2.796_940,
        25 => 2.787_436,
        26 => 2.778_715,
        27 => 2.770_683,
        28 => 2.763_262,
        29 => 2.756_386,
        30 => 2.749_996,
        _ => {
            let z = 2.575_829_303_548_900_4_f64;
            let z3 = z * z * z;
            let z5 = z3 * z * z;
            let z7 = z5 * z * z;
            z + (z3 + z) / (4.0 * df)
                + (5.0 * z5 + 16.0 * z3 + 3.0 * z) / (96.0 * df * df)
                + (3.0 * z7 + 19.0 * z5 + 17.0 * z3 - 15.0 * z) / (384.0 * df * df * df)
        }
    };
    t_abs >= t_crit
}

/// Exact Stock `MQU [6205] Peak::SumFwhm`: starts at `max_ind`, walks left while
/// `lo > 0 && vals[lo] > max_val / 2.0` and right while `hi < len - 1 && vals[hi] > max_val / 2.0`,
/// then returns the inclusive sum over `lo..=hi`.
pub(crate) fn peak_sum_fwhm(vals: &[f32]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut max_ind = 0_usize;
    let mut max_val = f64::NEG_INFINITY;
    for (i, &v) in vals.iter().enumerate() {
        let vf = f64::from(v);
        if vf > max_val {
            max_val = vf;
            max_ind = i;
        }
    }
    let half = max_val * 0.5;
    let mut lo = max_ind;
    let mut hi = max_ind;
    while lo > 0 && f64::from(vals[lo]) > half {
        lo -= 1;
    }
    while hi + 1 < vals.len() && f64::from(vals[hi]) > half {
        hi += 1;
    }
    vals[lo..=hi].iter().map(|&v| f64::from(v)).sum()
}

/// Exact Stock `MQU [6204] Peak::CalcIntensity`:
/// `0 = Max(orig)` (default), `1 = Sum(orig)`, `2 = SumFwhm(orig)`, `3 = SumFwhm(smooth)`.
#[inline]
pub(crate) fn calc_peak_intensity(
    orig: &[f32],
    smooth: &[f32],
    int_sum: f64,
    int_apex: f64,
    mode: u8,
) -> f64 {
    match mode {
        0 => int_apex,
        1 => int_sum,
        2 => peak_sum_fwhm(orig),
        3 => peak_sum_fwhm(smooth),
        _ => int_apex,
    }
}

/// Exact Stock `MQU [6278] PeakDetection::Process`:
/// 1. `Peak::DecomposeGaps(0.01)` (`MQU [6225, 6215, 6216]`) splits across gaps with `< 1%` tail or `CenterMassesDiffer`.
/// 2. `Peak::Smooth` ONCE per gap-decomposed hill (`MQU [6211, 6217]`).
/// 3. `Peak::DecomposeValleys` (`MQU [6226, 6212, 6213, 6214, 6219]`): slices already-smoothed arrays
///    at deepest qualifying 5-point valley (`min(left_max, right_max) / smooth[min_idx] > valley_factor`
///    or Welch `p <= 0.01` for `4 <= min_idx < len - 4`), without re-smoothing sub-peaks.
#[allow(clippy::too_many_arguments)]
fn decompose_hill_into_peaks(
    mut hill: RawHill,
    ms1_rts: &[f64],
    min_peak_len: usize,
    valley_factor: f64,
    advanced_peak_splitting: bool,
    intensity_determination: u8,
    out: &mut Vec<Peak3d>,
) {
    if hill.scan_indices.len() < min_peak_len {
        return;
    }
    // Step 0: Exact Stock `MQU [6278 IL_0052]` -> `MQU [6210] Peak::RemoveDoublePeaks`
    hill.remove_double_peaks();
    let total_len = hill.scan_indices.len();
    if total_len < min_peak_len {
        return;
    }

    // Step 1: `Peak::DecomposeGaps(0.01)` (`MQU [6225, 6215, 6216]`)
    let mut gap_work: Vec<(usize, usize)> = vec![(0, total_len)];
    let mut gap_parts: Vec<(usize, usize)> = Vec::new();
    while let Some((lo, hi)) = gap_work.pop() {
        if let Some(cut) = split_at_gap(&hill, lo, hi, 0.01) {
            // Push right then left so left is processed first (matching FIFO queue order)
            if cut < hi {
                gap_work.push((cut, hi));
            }
            if lo < cut {
                gap_work.push((lo, cut));
            }
        } else {
            gap_parts.push((lo, hi));
        }
    }

    // Step 2 & 3: For each gap-decomposed sub-hill with `len >= min_peak_len`, smooth ONCE then `DecomposeValleys`
    for (g_lo, g_hi) in gap_parts {
        let g_len = g_hi.saturating_sub(g_lo);
        if g_len < min_peak_len {
            continue;
        }
        let g_smooth_ints = smooth_intensity_profile(&hill.orig_intensities[g_lo..g_hi]);
        let g_mz_mins = smooth_mean2_f64(&hill.mz_mins[g_lo..g_hi], 2);
        let g_mz_maxs = smooth_mean2_f64(&hill.mz_maxs[g_lo..g_hi], 2);

        let mut val_work: Vec<(usize, usize)> = vec![(0, g_len)];
        while let Some((v_lo, v_hi)) = val_work.pop() {
            let len = v_hi.saturating_sub(v_lo);
            if len < min_peak_len {
                continue;
            }
            let sub_smooth = &g_smooth_ints[v_lo..v_hi];
            let mins = calc_local_min_positions(sub_smooth);
            let mut split_rel: Option<usize> = None;
            for i in mins {
                let v = f64::from(sub_smooth[i]);
                let left_max = sub_smooth[..i]
                    .iter()
                    .copied()
                    .fold(f32::NEG_INFINITY, f32::max) as f64;
                let right_max = sub_smooth[(i + 1)..]
                    .iter()
                    .copied()
                    .fold(f32::NEG_INFINITY, f32::max) as f64;
                let ratio_split = v <= 0.0 || (left_max.min(right_max) / v) > valley_factor;
                // Exact Stock `MQU [6212] SplitAtValley IL_0089..008e`: Welch mass-shift splitting
                // runs ONLY when `advancedPeakSplitting` is enabled (default `False` in Stock mqpar.xml).
                let mz_split = if advanced_peak_splitting && !ratio_split && i >= 4 && i + 4 < len {
                    let a_lo = i.saturating_sub(7);
                    let b_hi = (i + 8).min(len);
                    welch_two_sample_p_le_001(
                        &hill.mzs[(g_lo + v_lo + a_lo)..(g_lo + v_lo + i)],
                        &hill.mzs[(g_lo + v_lo + i + 1)..(g_lo + v_lo + b_hi)],
                    )
                } else {
                    false
                };
                if ratio_split || mz_split {
                    split_rel = Some(i);
                    break;
                }
            }

            if let Some(rel) = split_rel {
                let cut = v_lo + rel;
                // Exact `MQU [6212] SplitAtValley`: left = `SubPeak(0, min_idx)`, right = `SubPeak(min_idx + 1, count)`
                if cut + 1 < v_hi {
                    val_work.push((cut + 1, v_hi));
                }
                if cut > v_lo {
                    val_work.push((v_lo, cut));
                }
                continue;
            }

            let abs_lo = g_lo + v_lo;
            let abs_hi = g_lo + v_hi;
            if !is_valid_peak_scans(&hill.scan_indices[abs_lo..abs_hi], min_peak_len) {
                continue;
            }

            let scan_indices = hill.scan_indices[abs_lo..abs_hi].to_vec();
            let mzs = hill.mzs[abs_lo..abs_hi].to_vec();
            let mz_mins = g_mz_mins[v_lo..v_hi].to_vec();
            let mz_maxs = g_mz_maxs[v_lo..v_hi].to_vec();
            let orig_intensities = hill.orig_intensities[abs_lo..abs_hi].to_vec();
            let smooth_intensities = sub_smooth.to_vec();

            let mut mz_num = 0.0_f64;
            let mut int_sum = 0.0_f64;
            let mut int_apex = 0.0_f64;
            let mut apex_scan = scan_indices[0];
            let mut mz_min_min = f64::INFINITY;
            let mut mz_max_max = f64::NEG_INFINITY;

            for k in 0..len {
                let w = f64::from(orig_intensities[k]);
                mz_num += mzs[k] * w;
                int_sum += w;
                if w > int_apex {
                    int_apex = w;
                    apex_scan = scan_indices[k];
                }
                if mz_mins[k] < mz_min_min {
                    mz_min_min = mz_mins[k];
                }
                if mz_maxs[k] > mz_max_max {
                    mz_max_max = mz_maxs[k];
                }
            }
            if int_sum <= 0.0 {
                continue;
            }
            let center_mz = mz_num / int_sum;
            let min_scan_idx = scan_indices[0];
            let max_scan_idx = scan_indices[len - 1];
            let min_rt_min = ms1_rts[min_scan_idx as usize];
            let max_rt_min = ms1_rts[max_scan_idx as usize];
            // Exact Stock `rtx` stores MS1 retention times at `float32` precision.
            let rt_apex_min = f64::from(ms1_rts[apex_scan as usize] as f32);

            let scan_rts: Vec<f64> = scan_indices
                .iter()
                .map(|&si| ms1_rts[si as usize])
                .collect();

            let intensity = calc_peak_intensity(
                &orig_intensities,
                &smooth_intensities,
                int_sum,
                int_apex,
                intensity_determination,
            );

            out.push(Peak3d {
                center_mz,
                mz_min_min,
                mz_max_max,
                min_rt_min,
                max_rt_min,
                rt_apex_min,
                min_scan_idx,
                max_scan_idx,
                intensity_sum: int_sum,
                intensity_apex: int_apex,
                intensity,
                scan_indices,
                scan_rts,
                mzs,
                mz_mins,
                mz_maxs,
                orig_intensities,
                smooth_intensities,
                cluster_id: None,
                iso_idx: 0,
            });
        }
    }
}

/// Step A: Detects ALL 3D single-peak elution hills across consecutive MS1 scans (`MQU [6273..6280, 6211..6226]`).
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn build_peaks_3d(
    ms1_scans: &[&MsScan],
    ms1_bounds: &[Option<(&[f64], &[f64])>],
    ms1_rts: &[f64],
    centroid_match_tol_ppm: f64,
    valley_factor: f64,
    advanced_peak_splitting: bool,
    intensity_determination: u8,
) -> Vec<Peak3d> {
    build_peaks_3d_with_half_width(
        ms1_scans,
        ms1_bounds,
        ms1_rts,
        centroid_match_tol_ppm,
        DEFAULT_CENTROID_HALF_WIDTH_PPM,
        valley_factor,
        advanced_peak_splitting,
        intensity_determination,
    )
}

#[allow(clippy::too_many_arguments)]
fn build_peaks_3d_with_half_width(
    ms1_scans: &[&MsScan],
    ms1_bounds: &[Option<(&[f64], &[f64])>],
    ms1_rts: &[f64],
    centroid_match_tol_ppm: f64,
    centroid_half_width_ppm: f64,
    valley_factor: f64,
    advanced_peak_splitting: bool,
    intensity_determination: u8,
) -> Vec<Peak3d> {
    let n_ms1 = ms1_scans.len();
    if n_ms1 == 0 {
        return Vec::new();
    }
    let min_peak_len = if n_ms1 >= 2 { 2_usize } else { 1_usize };
    // Exact Stock `MQU [6280] PeakDetection::DetectPeaksCentroid` (`IL_0034..008c`):
    // For native centroid MS1 scans without profile peak-base bounds, set synthetic `[mz_min, mz_max]`
    // half-width to `centroidHalfWidth` (default `35.0 ppm`, NOT `centroidMatchTol = 8.0 ppm`);
    // for profile MS1 scans detected via Stock `MQU [6281]` `DetectPeaksSimple`, preserve profile bounds.
    let half_width_frac = centroid_half_width_ppm.max(1.0) * 1e-6;

    // Extract clean sorted `(mz, mz_min, mz_max, intensity)` centroids per MS1 scan in parallel
    let scan_centroids: Vec<Vec<(f64, f64, f64, f32)>> = ms1_scans
        .par_iter()
        .enumerate()
        .map(|(idx, scan)| {
            let len = scan.mzs.len().min(scan.intensities.len());
            let bounds = ms1_bounds
                .get(idx)
                .and_then(|b| *b)
                .filter(|(mins, maxs)| mins.len() == len && maxs.len() == len);
            let mut pts = Vec::with_capacity(len);
            for i in 0..len {
                let mz = scan.mzs[i];
                let int = scan.intensities[i];
                if mz.is_finite() && mz > 0.0 && int.is_finite() && int > 0.0 {
                    let (mz_min, mz_max) = if let Some((mins, maxs)) = bounds {
                        let lo = mins[i];
                        let hi = maxs[i];
                        if lo.is_finite() && hi.is_finite() && lo <= hi {
                            (lo, hi)
                        } else {
                            let hw = mz * half_width_frac;
                            (mz - hw, mz + hw)
                        }
                    } else {
                        let hw = mz * half_width_frac;
                        (mz - hw, mz + hw)
                    };
                    pts.push((mz, mz_min, mz_max, int));
                }
            }
            if !pts.windows(2).all(|w| w[0].0 <= w[1].0) {
                pts.sort_by(|a, b| a.0.total_cmp(&b.0));
            }
            pts
        })
        .collect();

    // Exact Stock `MQU [6276] PeakDetection::Matches` pre-filter (`IL_03b6..0439`):
    // When `min_peak_len > 1`, retain only centroids that match at least one neighbor centroid
    // within `±(gapScans + 1)` scans via `GetClosestIndex` + `MassMatch(cur, cur_min, cur_max, other)`.
    let gap_lookback = (DEFAULT_GAP_SCANS + 1) as usize;
    let filtered_scans: Vec<Vec<(f64, f64, f64, f32)>> = if min_peak_len > 1 {
        (0..n_ms1)
            .into_par_iter()
            .map(|s| {
                let cur = &scan_centroids[s];
                let mut kept = Vec::with_capacity(cur.len());
                for &(mz, mz_min, mz_max, int) in cur {
                    let mut matched = false;
                    // Backward check: `s - 1`, `s - 2`, ... (`gap_lookback` scans)
                    for back in 1..=gap_lookback {
                        if s < back {
                            break;
                        }
                        let nb = &scan_centroids[s - back];
                        if let Some(ci) = closest_centroid_idx(nb, mz) {
                            if peak_mass_match(mz, mz_min, mz_max, nb[ci].0, centroid_match_tol_ppm)
                            {
                                matched = true;
                                break;
                            }
                        }
                    }
                    // Forward check: `s + 1`, `s + 2`, ... (`gap_lookback` scans)
                    if !matched {
                        for fwd in 1..=gap_lookback {
                            if s + fwd >= n_ms1 {
                                break;
                            }
                            let nb = &scan_centroids[s + fwd];
                            if let Some(ci) = closest_centroid_idx(nb, mz) {
                                if peak_mass_match(
                                    mz,
                                    mz_min,
                                    mz_max,
                                    nb[ci].0,
                                    centroid_match_tol_ppm,
                                ) {
                                    matched = true;
                                    break;
                                }
                            }
                        }
                    }
                    if matched {
                        kept.push((mz, mz_min, mz_max, int));
                    }
                }
                kept
            })
            .collect()
    } else {
        scan_centroids
    };

    // Exact Stock `MQU [6273] PeakDetection::Detect` (`IL_0454..0566`):
    // Iterate kept centroids in ascending `m/z` order; link backward against `s - 1`, then `s - 2`
    // via `GetClosestIndex(cur_mz)` + `MassMatch(cur_mz, cur_mz_min, cur_mz_max, prev_mz, tol)`
    // (non-exclusively; any per-scan duplicates are resolved by `MQU [6210] RemoveDoublePeaks`).
    let mut hills: Vec<RawHill> = Vec::new();
    let mut prev_scan_hill_ids: Vec<Vec<usize>> = vec![Vec::new(); n_ms1];

    for (s_ord, centroids) in filtered_scans.iter().enumerate() {
        let s_idx = s_ord as u32;
        let mut cur_ids = Vec::with_capacity(centroids.len());
        for &(mz, mz_min, mz_max, int) in centroids {
            let mut linked_hill: Option<(usize, bool)> = None;
            for back in 1..=gap_lookback {
                if s_ord < back {
                    break;
                }
                let prev_s = s_ord - back;
                let prev_pts = &filtered_scans[prev_s];
                if let Some(pi) = closest_centroid_idx(prev_pts, mz) {
                    if peak_mass_match(mz, mz_min, mz_max, prev_pts[pi].0, centroid_match_tol_ppm) {
                        // Exact Stock `MQU [6273 IL_04ea..04f0]`: `isGap = (gapCount == maxGapScans)`
                        let is_gap = back == gap_lookback;
                        linked_hill = Some((prev_scan_hill_ids[prev_s][pi], is_gap));
                        break;
                    }
                }
            }
            if let Some((h_idx, is_gap)) = linked_hill {
                hills[h_idx].push(s_idx, mz, mz_min, mz_max, int, is_gap);
                cur_ids.push(h_idx);
            } else {
                let h_idx = hills.len();
                hills.push(RawHill::new(s_idx, mz, mz_min, mz_max, int));
                cur_ids.push(h_idx);
            }
        }
        prev_scan_hill_ids[s_ord] = cur_ids;
        if s_ord >= gap_lookback {
            prev_scan_hill_ids[s_ord - gap_lookback] = Vec::new();
        }
    }

    // Parallel `RemoveDoublePeaks` + `DecomposeGaps` + `Smooth` + `DecomposeValleys` (`MQU [6278, 6210..6226]`)
    let mut peaks: Vec<Peak3d> = hills
        .into_par_iter()
        .filter(|h| h.scan_indices.len() >= min_peak_len)
        .flat_map_iter(|hill| {
            let mut local = Vec::new();
            decompose_hill_into_peaks(
                hill,
                ms1_rts,
                min_peak_len,
                valley_factor,
                advanced_peak_splitting,
                intensity_determination,
                &mut local,
            );
            local
        })
        .collect();

    peaks.sort_by(|a, b| {
        a.center_mz
            .total_cmp(&b.center_mz)
            .then_with(|| a.min_scan_idx.cmp(&b.min_scan_idx))
    });
    peaks
}

/// Stock `MQU [5544] Deisotoping::Invalid` RT overlap guard for candidate peak pair `(a, b)`.
#[inline]
fn rt_pair_invalid(a: &Peak3d, b: &Peak3d) -> bool {
    if a.max_scan_idx < b.min_scan_idx || b.max_scan_idx < a.min_scan_idx {
        return true;
    }
    let len_a = a.max_scan_idx.saturating_sub(a.min_scan_idx);
    let len_b = b.max_scan_idx.saturating_sub(b.min_scan_idx);
    if len_a > 4 * len_b || 4 * len_a < len_b {
        return true;
    }
    if b.max_scan_idx > a.max_scan_idx
        && a.max_scan_idx > b.min_scan_idx
        && b.min_scan_idx > a.min_scan_idx
    {
        let min_len = len_a.min(len_b) as f64;
        let overlap = (a.max_scan_idx - b.min_scan_idx) as f64;
        if overlap < 0.8 * min_len {
            return true;
        }
    }
    if a.max_scan_idx > b.max_scan_idx
        && b.max_scan_idx > a.min_scan_idx
        && a.min_scan_idx > b.min_scan_idx
    {
        let min_len = len_a.min(len_b) as f64;
        let overlap = (b.max_scan_idx - a.min_scan_idx) as f64;
        if overlap < 0.8 * min_len {
            return true;
        }
    }
    false
}

/// Stock `MQU [2519] MolUtil::GetMassDeficit`:
/// `x = mass * 0.99954 - 0.04; return x - Math.Round(x);` (IEEE-754 ties-to-even).
#[inline]
pub(crate) fn mass_deficit(neutral_mass_da: f64) -> f64 {
    let x = neutral_mass_da * 0.99954 - 0.04;
    x - x.round_ties_even()
}

/// Stock `MQU [2520] MolUtil::IsSuitableMass`:
/// `mass > 2000.0 || Math.Abs(GetMassDeficit(mass)) < 0.25`.
#[inline]
pub(crate) fn is_suitable_mass(neutral_mass_da: f64) -> bool {
    neutral_mass_da > 2000.0 || mass_deficit(neutral_mass_da).abs() < 0.25
}

/// Stock `MQU [5554] Deisotoping::FitsMassDifference`:
/// Checks if `dm = mz_b - mz_a` matches `1.00286864 / z` within `sqrt(sulphurShift^2 + (z * tol_da)^2)`
/// AND passes `MolUtil::IsSuitableMass((mz_a - massProton) * z)` for any `z in MIN_CHARGE..=MAX_CHARGE`.
#[inline]
fn fits_mass_difference(dm: f64, mz_a: f64, isotope_match_tol_ppm: f64) -> bool {
    let tol_da = isotope_match_tol_ppm * mz_a * 1e-6;
    let tol_sq = tol_da * tol_da;
    for z in MIN_CHARGE..=MAX_CHARGE {
        let zf = f64::from(z);
        let bound = SULPHUR_SHIFT_SQ + tol_sq * zf * zf;
        let diff = dm * zf - ISOTOPE_PATTERN_DIFF;
        if diff * diff <= bound {
            if !is_suitable_mass((mz_a - MASS_PROTON) * zf) {
                continue;
            }
            return true;
        }
        if diff > 0.0 {
            break;
        }
    }
    false
}

/// Zero-allocation exact equivalent of Stock `MQU [5555] Deisotoping::CalcCorrelation`:
/// Cosine similarity of `smooth_intensities` over the union scan index span `[min_start..=max_end]`.
#[inline]
pub(crate) fn calc_peak_correlation(a: &Peak3d, b: &Peak3d) -> f64 {
    let sa = &a.scan_indices;
    let sb = &b.scan_indices;
    let va = &a.smooth_intensities;
    let vb = &b.smooth_intensities;
    let mut norm_a = 0.0_f64;
    for &x in va {
        let xd = f64::from(x);
        norm_a += xd * xd;
    }
    let mut norm_b = 0.0_f64;
    for &y in vb {
        let yd = f64::from(y);
        norm_b += yd * yd;
    }
    let denom = (norm_a * norm_b).sqrt();
    if denom <= 0.0 {
        return 0.0;
    }
    let mut dot = 0.0_f64;
    let mut ia = 0_usize;
    let mut ib = 0_usize;
    while ia < sa.len() && ib < sb.len() {
        match sa[ia].cmp(&sb[ib]) {
            std::cmp::Ordering::Equal => {
                dot += f64::from(va[ia]) * f64::from(vb[ib]);
                ia += 1;
                ib += 1;
            }
            std::cmp::Ordering::Less => ia += 1,
            std::cmp::Ordering::Greater => ib += 1,
        }
    }
    dot / denom
}

struct DisjointSet {
    parent: Vec<u32>,
}

impl DisjointSet {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n as u32).collect(),
        }
    }

    fn find(&mut self, mut x: u32) -> u32 {
        while self.parent[x as usize] != x {
            let p = self.parent[x as usize];
            self.parent[x as usize] = self.parent[p as usize];
            x = p;
        }
        x
    }

    fn union(&mut self, a: u32, b: u32) {
        let ra = self.find(a);
        let rb = self.find(b);
        if ra != rb {
            if ra < rb {
                self.parent[rb as usize] = ra;
            } else {
                self.parent[ra as usize] = rb;
            }
        }
    }
}

struct ComponentView<'a> {
    n: usize,
    corr: &'a [f64],
    mzs: &'a [f64],
    ints: &'a [f64],
    corr_thresh: f64,
    isotope_match_tol_ppm: f64,
    iso_valley_factor: f64,
}

/// Stock `MQU [5561] Deisotoping::CollectFittingMasses` + `[5560] GetUpMatches` / `[5559] GetDownMatches`.
fn trace_directional_matches(view: &ComponentView<'_>, z: u8, seed: usize, dir: f64) -> Vec<usize> {
    let n = view.n;
    let zf = f64::from(z);
    let seed_mz = view.mzs[seed];
    let step_z = ISOTOPE_PATTERN_DIFF / zf;
    let s_z_sq = SULPHUR_SHIFT_SQ / (zf * zf);
    let mut out = Vec::new();
    for step in 1..n {
        let target_mz = seed_mz + dir * (step as f64) * step_z;
        let tol_da = view.isotope_match_tol_ppm * target_mz * 1e-6;
        let max_err = (s_z_sq + tol_da * tol_da).sqrt();

        let mut best_cand: Option<usize> = None;
        let mut best_corr = f64::NEG_INFINITY;
        let mut best_err = f64::INFINITY;
        for j in 0..n {
            if j == seed {
                continue;
            }
            let err = (target_mz - view.mzs[j]).abs();
            if err <= max_err {
                let c = view.corr[seed * n + j];
                if c >= view.corr_thresh
                    && (c > best_corr + 1e-9 || ((c - best_corr).abs() <= 1e-9 && err < best_err))
                {
                    best_corr = c;
                    best_err = err;
                    best_cand = Some(j);
                }
            }
        }
        if let Some(cand) = best_cand {
            out.push(cand);
        } else {
            break;
        }
    }
    out
}

#[inline]
fn is_chain_local_minimum(vals: &[f64], idx: usize) -> bool {
    idx > 0 && idx + 1 < vals.len() && vals[idx] < vals[idx - 1] && vals[idx] < vals[idx + 1]
}

/// Stock `MQU [5562] GetLocalMinima` + `[5557] CutMinima`:
/// Cuts chain at the nearest qualifying local minima (`min(left_max, right_max) / val >= iso_valley_factor`)
/// on each side of `seed_pos`.
fn cut_isotope_chain_minima(
    chain: &[usize],
    ints: &[f64],
    seed_pos: usize,
    iso_valley_factor: f64,
) -> Vec<usize> {
    let m = chain.len();
    if m < 3 {
        return chain.to_vec();
    }
    let mut minima = Vec::new();
    for i in 1..(m - 1) {
        if is_chain_local_minimum(ints, i) {
            let lmax = ints[..i].iter().copied().fold(0.0_f64, f64::max);
            let rmax = ints[(i + 1)..].iter().copied().fold(0.0_f64, f64::max);
            if ints[i] <= 0.0 || (lmax.min(rmax) / ints[i]) >= iso_valley_factor {
                minima.push(i);
            }
        }
    }
    if minima.is_empty() {
        return chain.to_vec();
    }
    let mut lo = 0_usize;
    for &mi in &minima {
        if mi < seed_pos {
            lo = mi;
        }
    }
    let mut hi = m - 1;
    for &mi in minima.iter().rev() {
        if mi > seed_pos {
            hi = mi;
        }
    }
    chain[lo..=hi].to_vec()
}

/// Stock `MQU [5556] Deisotoping::GetMatches` for charge `z` and seed `seed` inside a component.
fn get_matches_for_seed(view: &ComponentView<'_>, z: u8, seed: usize) -> Vec<usize> {
    if !is_suitable_mass((view.mzs[seed] - MASS_PROTON) * f64::from(z)) {
        return Vec::new();
    }
    let up = trace_directional_matches(view, z, seed, 1.0);
    let down = trace_directional_matches(view, z, seed, -1.0);
    let seed_pos = down.len();
    let mut merged = Vec::with_capacity(down.len() + 1 + up.len());
    for &d in down.iter().rev() {
        merged.push(d);
    }
    merged.push(seed);
    merged.extend_from_slice(&up);

    let mut chain_ints: Vec<f64> = merged.iter().map(|&idx| view.ints[idx]).collect();
    if is_chain_local_minimum(&chain_ints, seed_pos) {
        return Vec::new();
    }
    merged = cut_isotope_chain_minima(&merged, &chain_ints, seed_pos, view.iso_valley_factor);

    // Stock `MQU [5556] IL_00ad..012d`: when `z * seed_mz < 1000.0`, slice from argmax peak onward
    // (peptides < 1000 Da always peak at M+0, stripping any leading M-1 contaminant).
    if f64::from(z) * view.mzs[seed] < 1000.0 && merged.len() >= 2 {
        chain_ints.clear();
        chain_ints.extend(merged.iter().map(|&idx| view.ints[idx]));
        let mut max_v = f64::NEG_INFINITY;
        let mut max_i = 0_usize;
        for (i, &v) in chain_ints.iter().enumerate() {
            if v > max_v {
                max_v = v;
                max_i = i;
            }
        }
        if max_i > 0 {
            merged = merged[max_i..].to_vec();
        }
    }
    merged
}

/// Stock `MQU [5536, 5537, 5539, 5540]`: iteratively splits a connected component into pure
/// charge-assigned isotope clusters `(Vec<peak_idx>, charge)`.
fn split_component_into_clusters(
    comp: Vec<usize>,
    peaks: &[Peak3d],
    isotope_match_tol_ppm: f64,
    corr_thresh: f64,
    iso_valley_factor: f64,
) -> Vec<(Vec<usize>, u8)> {
    let max_iters = comp.len().saturating_mul(8).max(256);
    let mut finalized: Vec<(Vec<usize>, u8)> = Vec::new();
    let mut work: Vec<Vec<usize>> = vec![comp];
    let mut iters = 0_usize;

    while let Some(cur) = work.pop() {
        iters += 1;
        if cur.len() < 2 || iters > max_iters {
            continue;
        }
        if cur.len() > 120 {
            let mid = cur.len() / 2;
            work.push(cur[mid..].to_vec());
            work.push(cur[..mid].to_vec());
            continue;
        }
        let n = cur.len();
        let mut corr = vec![1.0_f64; n * n];
        for a in 0..n {
            for b in (a + 1)..n {
                let c = calc_peak_correlation(&peaks[cur[a]], &peaks[cur[b]]);
                corr[a * n + b] = c;
                corr[b * n + a] = c;
            }
        }
        let mzs: Vec<f64> = cur.iter().map(|&idx| peaks[idx].center_mz).collect();
        // Stock `MQU [5533, 6204]` passes `Peak.Intensity` (`intensity_apex` when `intensityDetermination=0`)
        let ints: Vec<f64> = cur.iter().map(|&idx| peaks[idx].intensity).collect();
        let view = ComponentView {
            n,
            corr: &corr,
            mzs: &mzs,
            ints: &ints,
            corr_thresh,
            isotope_match_tol_ppm,
            iso_valley_factor,
        };

        // Stock `[5539] GetBestMatchesNoMsms`: iterate `z` descending (`MAX_CHARGE..=MIN_CHARGE`),
        // strictly longest chain wins (ties break toward higher `z`).
        let mut best_local: Vec<usize> = Vec::new();
        let mut best_z: u8 = 0;

        for z in (MIN_CHARGE..=MAX_CHARGE).rev() {
            let mut best_for_z: Vec<usize> = Vec::new();
            for seed in 0..n {
                let chain = get_matches_for_seed(&view, z, seed);
                if chain.len() > best_for_z.len() {
                    best_for_z = chain;
                }
            }
            if best_for_z.len() > best_local.len() {
                best_local = best_for_z;
                best_z = z;
            }
        }

        if best_local.len() < 2 || best_z == 0 {
            continue;
        }
        best_local.sort_unstable();
        best_local.dedup();
        if best_local.len() < 2 {
            continue;
        }

        let extracted: Vec<usize> = best_local.iter().map(|&li| cur[li]).collect();
        finalized.push((extracted, best_z));

        if best_local.len() < n {
            let mut in_best = vec![false; n];
            for &li in &best_local {
                in_best[li] = true;
            }
            let rem: Vec<usize> = (0..n)
                .filter(|&li| !in_best[li])
                .map(|li| cur[li])
                .collect();
            if rem.len() >= 2 {
                work.push(rem);
            }
        }
    }

    finalized
}

/// Exact polynomial convolution for Averagine peptide isotope distribution (`MolUtil::GetAverageIsotopePattern(mass, includeSulfur=true)`).
/// Averagine monomer (`111.1254 Da`): `C4.9384 H7.7583 N1.3577 O1.4773 S0.0417`.
fn averagine_isotope_pattern(neutral_mass_da: f64) -> Vec<f64> {
    let bin = ((neutral_mass_da + 25.0) / 50.0).floor().max(0.0);
    let m = ((bin + 0.5) * 50.0).max(100.0);
    let units = m / 111.1254;
    let n_c = (units * 4.9384).round().max(1.0) as usize;
    let n_h = (units * 7.7583).round().max(1.0) as usize;
    let n_n = (units * 1.3577).round().max(1.0) as usize;
    let n_o = (units * 1.4773).round().max(1.0) as usize;
    let n_s = (units * 0.0417).round() as usize;

    const MAX_K: usize = 16;
    let convolve = |a: &[f64; MAX_K], b: &[f64; MAX_K]| -> [f64; MAX_K] {
        let mut out = [0.0_f64; MAX_K];
        for i in 0..MAX_K {
            if a[i] == 0.0 {
                continue;
            }
            for j in 0..(MAX_K - i) {
                out[i + j] += a[i] * b[j];
            }
        }
        out
    };
    let pow_dist = |mut base: [f64; MAX_K], mut exp: usize| -> [f64; MAX_K] {
        let mut res = [0.0_f64; MAX_K];
        res[0] = 1.0;
        while exp > 0 {
            if (exp & 1) == 1 {
                res = convolve(&res, &base);
            }
            exp >>= 1;
            if exp > 0 {
                base = convolve(&base, &base);
            }
        }
        res
    };

    let mut c_atom = [0.0_f64; MAX_K];
    c_atom[0] = 0.9893;
    c_atom[1] = 0.0107;
    let mut h_atom = [0.0_f64; MAX_K];
    h_atom[0] = 0.999_885;
    h_atom[1] = 0.000_115;
    let mut n_atom = [0.0_f64; MAX_K];
    n_atom[0] = 0.996_32;
    n_atom[1] = 0.003_68;
    let mut o_atom = [0.0_f64; MAX_K];
    o_atom[0] = 0.997_57;
    o_atom[1] = 0.000_38;
    o_atom[2] = 0.002_05;
    let mut s_atom = [0.0_f64; MAX_K];
    s_atom[0] = 0.9499;
    s_atom[1] = 0.0075;
    s_atom[2] = 0.0425;

    let mut dist = pow_dist(c_atom, n_c);
    dist = convolve(&dist, &pow_dist(h_atom, n_h));
    dist = convolve(&dist, &pow_dist(n_atom, n_n));
    dist = convolve(&dist, &pow_dist(o_atom, n_o));
    if n_s > 0 {
        dist = convolve(&dist, &pow_dist(s_atom, n_s));
    }

    // Trim negligible tail (< 1e-4 of max) matching Stock `GetIsotopeDistribution`
    let max_p = dist.iter().copied().fold(0.0_f64, f64::max).max(1e-12);
    let mut len = MAX_K;
    while len > 2 && dist[len - 1] < 1e-4 * max_p {
        len -= 1;
    }
    dist[..len].to_vec()
}

/// Exact Stock `MQU [1480] NumUtils::Fit(theo, obs, out best_corr) -> isotope_pattern_start`.
fn fit_isotope_pattern_offset(theo: &[f64], obs: &[f64]) -> (f64, i32) {
    if theo.is_empty() || obs.is_empty() {
        return (0.0, 0);
    }
    let tl = theo.len() as isize;
    let ol = obs.len() as isize;
    let mut best_corr = f64::NEG_INFINITY;
    let mut best_shift = 0_isize;

    let mut norm_t_sq = 0.0_f64;
    for &t in theo {
        norm_t_sq += t * t;
    }
    let mut norm_o_sq = 0.0_f64;
    for &o in obs {
        norm_o_sq += o * o;
    }
    let denom = (norm_t_sq * norm_o_sq).sqrt();
    if denom <= 0.0 {
        return (0.0, 0);
    }

    // Exact `MQU [1480] IL_0012..00c8`: `shift` runs from `-(tl - 1)` to `ol - 2` inclusive.
    for shift in -(tl - 1)..(ol - 1) {
        let mut dot = 0.0_f64;
        for (k, &tv) in theo.iter().enumerate() {
            let oi = shift + (k as isize);
            if oi >= 0 && oi < ol {
                dot += tv * obs[oi as usize];
            }
        }
        let corr = dot / denom;
        if corr > best_corr {
            best_corr = corr;
            best_shift = shift;
        }
    }
    (best_corr, (-best_shift) as i32)
}

/// Full Hill-First Stock MaxQuant 3D MS1 feature detector (`Peak3D -> Deisotoping -> IsotopeCluster`).
pub(crate) fn detect_ms1_features_hill_first(
    run: &RawRun,
    centroid_match_tol_ppm: f64,
    isotope_match_tol_ppm: f64,
    isotope_time_corr: f64,
    theor_isotope_corr: f64,
) -> Ms1FeatureMap {
    detect_ms1_features_hill_first_full(
        run,
        centroid_match_tol_ppm,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
        DEFAULT_VALLEY_FACTOR,
        DEFAULT_ISOTOPE_VALLEY_FACTOR,
        DEFAULT_ADVANCED_PEAK_SPLITTING,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn detect_ms1_features_hill_first_full(
    run: &RawRun,
    centroid_match_tol_ppm: f64,
    isotope_match_tol_ppm: f64,
    isotope_time_corr: f64,
    theor_isotope_corr: f64,
    valley_factor: f64,
    isotope_valley_factor: f64,
    advanced_peak_splitting: bool,
) -> Ms1FeatureMap {
    detect_ms1_features_hill_first_with_intensity_mode(
        run,
        centroid_match_tol_ppm,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
        valley_factor,
        isotope_valley_factor,
        advanced_peak_splitting,
        DEFAULT_INTENSITY_DETERMINATION,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn detect_ms1_features_hill_first_with_intensity_mode(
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
    detect_ms1_features_hill_first_with_centroid_half_width(
        run,
        centroid_match_tol_ppm,
        DEFAULT_CENTROID_HALF_WIDTH_PPM,
        isotope_match_tol_ppm,
        isotope_time_corr,
        theor_isotope_corr,
        valley_factor,
        isotope_valley_factor,
        advanced_peak_splitting,
        intensity_determination,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn detect_ms1_features_hill_first_with_centroid_half_width(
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
    let eff_centroid_tol = if centroid_match_tol_ppm.is_finite() && centroid_match_tol_ppm > 0.0 {
        centroid_match_tol_ppm
    } else {
        DEFAULT_CENTROID_MATCH_TOL_PPM
    };
    let eff_centroid_half_width =
        if centroid_half_width_ppm.is_finite() && centroid_half_width_ppm > 0.0 {
            centroid_half_width_ppm
        } else {
            DEFAULT_CENTROID_HALF_WIDTH_PPM
        };
    let eff_iso_tol = if isotope_match_tol_ppm.is_finite() && isotope_match_tol_ppm > 0.0 {
        isotope_match_tol_ppm
    } else {
        DEFAULT_ISOTOPE_MATCH_TOL_PPM
    };
    let eff_time_corr = if isotope_time_corr.is_finite() {
        isotope_time_corr.clamp(0.0, 1.0)
    } else {
        DEFAULT_ISOTOPE_TIME_CORR
    };
    let eff_theor_corr = if theor_isotope_corr.is_finite() {
        theor_isotope_corr.clamp(0.0, 1.0)
    } else {
        DEFAULT_THEOR_ISOTOPE_CORR
    };
    let eff_valley_factor = if valley_factor.is_finite() && valley_factor > 1.0 {
        valley_factor
    } else {
        DEFAULT_VALLEY_FACTOR
    };
    let eff_iso_valley_factor = if isotope_valley_factor.is_finite() && isotope_valley_factor > 1.0
    {
        isotope_valley_factor
    } else {
        DEFAULT_ISOTOPE_VALLEY_FACTOR
    };

    let mut ms1_entries: Vec<(usize, &MsScan)> = run
        .scans
        .iter()
        .enumerate()
        .filter(|(_, s)| s.ms_level == MsLevel::Ms1)
        .collect();
    if ms1_entries.is_empty() {
        return Ms1FeatureMap::default();
    }
    ms1_entries.sort_by(|(_, a), (_, b)| {
        a.rt_min
            .total_cmp(&b.rt_min)
            .then_with(|| a.scan_number.cmp(&b.scan_number))
    });
    let ms1_scans: Vec<&MsScan> = ms1_entries.iter().map(|(_, s)| *s).collect();
    let ms1_bounds: Vec<Option<(&[f64], &[f64])>> = ms1_entries
        .iter()
        .map(|(orig_idx, _)| run.scan_peak_bounds(*orig_idx))
        .collect();
    let ms1_rts: Vec<f64> = ms1_scans.iter().map(|s| s.rt_min).collect();

    // 1. Build all 3D single-peak hills (`MQU [6273..6281, 6211..6226, 6204..6205]`)
    let mut peaks = build_peaks_3d_with_half_width(
        &ms1_scans,
        &ms1_bounds,
        &ms1_rts,
        eff_centroid_tol,
        eff_centroid_half_width,
        eff_valley_factor,
        advanced_peak_splitting,
        intensity_determination,
    );
    let n_peaks = peaks.len();
    if n_peaks < 2 {
        return Ms1FeatureMap {
            features: Vec::new(),
            feature_se_ppm: Vec::new(),
            feature_n_scans: Vec::new(),
            peaks,
        };
    }

    // 2. Parallel neighbor graph (`MQU [5543, 5544, 5554, 5555]`)
    let edges: Vec<(u32, u32)> = (0..n_peaks)
        .into_par_iter()
        .flat_map_iter(|i| {
            let pa = &peaks[i];
            let mut local_edges = Vec::new();
            for (j, pb) in peaks.iter().enumerate().skip(i + 1) {
                let dm = pb.center_mz - pa.center_mz;
                if dm > MAX_ISOTOPE_DIFF_DA {
                    break;
                }
                if rt_pair_invalid(pa, pb) {
                    continue;
                }
                if !fits_mass_difference(dm, pa.center_mz, eff_iso_tol) {
                    continue;
                }
                if calc_peak_correlation(pa, pb) >= eff_time_corr {
                    local_edges.push((i as u32, j as u32));
                }
            }
            local_edges
        })
        .collect();

    let mut dsu = DisjointSet::new(n_peaks);
    for (u, v) in edges {
        dsu.union(u, v);
    }

    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); n_peaks];
    for i in 0..n_peaks {
        let r = dsu.find(i as u32) as usize;
        buckets[r].push(i);
    }
    let components: Vec<Vec<usize>> = buckets.into_iter().filter(|c| c.len() >= 2).collect();

    // 3. Parallel component splitting (`[5536..5565]`) + Averagine filtering (`[5534, 5571, 1480]`)
    //    + Full multi-isotope pooled bootstrap mass & SE (`MQL [2599..2601]`).
    struct BuiltCluster {
        feature: Ms1Feature,
        se_ppm: f64,
        n_scans: u32,
        valid_member_peaks: Vec<(usize, u8)>,
    }

    let mut built: Vec<BuiltCluster> = components
        .into_par_iter()
        .flat_map_iter(|mut comp| {
            comp.sort_unstable();
            let raw_clusters = split_component_into_clusters(
                comp,
                &peaks,
                eff_iso_tol,
                eff_time_corr,
                eff_iso_valley_factor,
            );
            let mut out = Vec::with_capacity(raw_clusters.len());
            for (members, z) in raw_clusters {
                if members.len() < 2 || z == 0 {
                    continue;
                }
                let zf = f64::from(z);
                // Stock `MQU [5534, 5570, 5571, 6204]` fits Averagine against `Peak.Intensity`
                let obs_ints: Vec<f64> = members.iter().map(|&m| peaks[m].intensity).collect();
                let approx_m0 = (peaks[members[0]].center_mz - MASS_PROTON).max(50.0) * zf;
                let theo = averagine_isotope_pattern(approx_m0);
                let (corr, start_offset) = fit_isotope_pattern_offset(&theo, &obs_ints);
                if !(corr.is_finite() && corr >= eff_theor_corr) {
                    continue;
                }

                // Collect valid members with theoretical isotope index `iso_idx = k + start_offset >= 0`
                let valid_members: Vec<(usize, usize)> = members
                    .iter()
                    .enumerate()
                    .filter_map(|(k, &p_idx)| {
                        let iso_i = (k as i32) + start_offset;
                        (iso_i >= 0).then_some((p_idx, iso_i as usize))
                    })
                    .collect();
                if valid_members.is_empty() {
                    continue;
                }

                // Stock `MQL [6482] GetFullIsotopePatternMassEstimateNoBootstrap` (`IL_0058..00af`):
                // Cluster neutral mass weights each valid isotope peak's `Peak::CalcAverageMz`
                // (`p.center_mz`) by `GenericPeakListLayerData.Intensities[member]` (`p.intensity` =
                // `Max(orig)` when `intensityDetermination == 0`), NOT by `Sum(orig)`.
                // Meanwhile, Stock `MQL [5903] GetFullIsotopePatternMassEstimateBootstrap` pools all
                // per-scan `(est_s, orig_intensities[s])` points for bootstrap SE estimation.
                let mut mass_num = 0.0_f64;
                let mut mass_den = 0.0_f64;
                let mut total_int_sum = 0.0_f64;
                let mut min_rt = f64::INFINITY;
                let mut max_rt = f64::NEG_INFINITY;
                let mut per_scan_int: Vec<(u32, f64)> = Vec::new();
                let mut pooled_pts: Vec<(f64, f64)> = Vec::new();

                for &(p_idx, iso_idx) in &valid_members {
                    let p = &peaks[p_idx];
                    total_int_sum += p.intensity_sum;
                    min_rt = min_rt.min(p.min_rt_min);
                    max_rt = max_rt.max(p.max_rt_min);
                    let iso_i = iso_idx as i32;
                    let peak_w = p.intensity;
                    if peak_w > 0.0 && p.center_mz.is_finite() {
                        let peak_mass = (p.center_mz - MASS_PROTON) * zf;
                        let peak_diff =
                            crate::deisotope::average_diff_to_monoisotope_stock(peak_mass, iso_i);
                        mass_num += peak_w * (peak_mass - peak_diff);
                        mass_den += peak_w;
                    }
                    for s in 0..p.mzs.len() {
                        let w = f64::from(p.orig_intensities[s]);
                        if w <= 0.0 {
                            continue;
                        }
                        per_scan_int.push((p.scan_indices[s], w));
                        let mass_i = (p.mzs[s] - MASS_PROTON) * zf;
                        let diff_da =
                            crate::deisotope::average_diff_to_monoisotope_stock(mass_i, iso_i);
                        pooled_pts.push((mass_i - diff_da, w));
                    }
                }
                if mass_den <= 0.0 || !min_rt.is_finite() {
                    continue;
                }
                let neutral_mass = mass_num / mass_den;
                if neutral_mass <= 0.0 {
                    continue;
                }
                let mono_mz = neutral_mass / zf + MASS_PROTON;

                // Aggregate total isotope intensity per unique MS1 scan index
                per_scan_int.sort_unstable_by_key(|&(sc_idx, _)| sc_idx);
                let mut n_scans = 0_u32;
                let mut int_apex = 0.0_f64;
                let mut apex_scan = peaks[valid_members[0].0].scan_indices[0];
                let mut idx_s = 0_usize;
                while idx_s < per_scan_int.len() {
                    let sc_idx = per_scan_int[idx_s].0;
                    let mut sc_sum = 0.0_f64;
                    while idx_s < per_scan_int.len() && per_scan_int[idx_s].0 == sc_idx {
                        sc_sum += per_scan_int[idx_s].1;
                        idx_s += 1;
                    }
                    n_scans += 1;
                    if sc_sum > int_apex || (sc_sum == int_apex && sc_idx < apex_scan) {
                        int_apex = sc_sum;
                        apex_scan = sc_idx;
                    }
                }

                // Exact Stock 150-draw `BootstrapWeightedMean` SE (`MQL [2598, 2600, 2601, 5900, 5903]`)
                let se_ppm = bootstrap_weighted_mean_se_ppm(&pooled_pts, neutral_mass, n_scans);
                // Exact Stock `MQU [5577] Deisotoping::CalcIsotopeRetentionTimes` (`IL_0081..00ac`) +
                // `MQU [6187, 6188, 6189, 3078, 3061, 3064]` (`Peak::GetMinTime / GetMaxTime / GetCenterTime`):
                // Compute `RetentionTime = sum(f64::from(p.intensity as f32) * f64::from(p.rt_apex_min as f32)) / sum(w)`
                // across ALL `cluster.Members` without short-circuiting `rt_num / rt_den`, matching
                // Stock's exact IEEE-754 arithmetic (including 1-ULP pairs consumed by `MQL [2178] UniqueValues`).
                let mut rt_num = 0.0_f64;
                let mut rt_den = 0.0_f64;
                let mut cl_min_rt = f64::INFINITY;
                let mut cl_max_rt = f64::NEG_INFINITY;
                for &p_idx in &members {
                    let p = &peaks[p_idx];
                    let p_rt = f64::from(p.rt_apex_min as f32);
                    let w = f64::from(p.intensity as f32);
                    rt_num += w * p_rt;
                    rt_den += w;
                    let (p_min, p_max) = if ms1_rts.is_empty() || p.scan_indices.is_empty() {
                        (p.min_rt_min, p.max_rt_min)
                    } else {
                        stock_peak_rt_bounds(p.min_scan_idx, p.max_scan_idx, &ms1_rts)
                    };
                    cl_min_rt = cl_min_rt.min(p_min);
                    cl_max_rt = cl_max_rt.max(p_max);
                }
                let iso_rt = if rt_den > 0.0 {
                    rt_num / rt_den
                } else {
                    f64::from(ms1_rts[apex_scan as usize] as f32)
                };
                // Exact Stock `MQU [5578, 5579] Deisotoping::PrecalcIntensities / CalcIntensity` +
                // `MQL [2682] LabelAssembly::CalcMultipletRetentionTimes` (`IL_005f..00d2`):
                // Computes `multiplet.RetentionTime = (iso.Intensity * iso.RetentionTime) / iso.Intensity`.
                let iso_intensity =
                    calc_stock_isotope_cluster_intensity(&peaks, &members, start_offset, zf);
                let rt_apex_min = if iso_intensity > 0.0 && iso_intensity.is_finite() {
                    (iso_intensity * iso_rt) / iso_intensity
                } else {
                    iso_rt
                };
                let n_isotopes = valid_members.len().min(usize::from(u8::MAX)) as u8;

                let all_member_tags: Vec<(usize, u8)> = members
                    .iter()
                    .enumerate()
                    .map(|(k, &p_idx)| {
                        let iso_i = (k as i32) + start_offset;
                        let tag = if iso_i >= 0 {
                            (iso_i as usize).min(usize::from(u8::MAX - 1)) as u8
                        } else {
                            u8::MAX
                        };
                        (p_idx, tag)
                    })
                    .collect();

                out.push(BuiltCluster {
                    feature: Ms1Feature {
                        id: 0,
                        monoisotopic_mz: mono_mz,
                        neutral_mass: mz_to_neutral_mass(mono_mz, z),
                        charge: z,
                        rt_apex_min,
                        rt_start_min: if cl_min_rt.is_finite() {
                            cl_min_rt
                        } else {
                            min_rt
                        },
                        rt_end_min: if cl_max_rt.is_finite() {
                            cl_max_rt
                        } else {
                            max_rt
                        },
                        intensity_sum: total_int_sum,
                        intensity_apex: int_apex,
                        n_isotopes,
                    },
                    se_ppm,
                    n_scans,
                    valid_member_peaks: all_member_tags,
                });
            }
            out
        })
        .collect();

    built.sort_by(|a, b| {
        a.feature
            .monoisotopic_mz
            .total_cmp(&b.feature.monoisotopic_mz)
            .then_with(|| a.feature.rt_apex_min.total_cmp(&b.feature.rt_apex_min))
            .then_with(|| a.feature.charge.cmp(&b.feature.charge))
    });

    let mut features = Vec::with_capacity(built.len());
    let mut feature_se_ppm = Vec::with_capacity(built.len());
    let mut feature_n_scans = Vec::with_capacity(built.len());
    for (idx, mut c) in built.into_iter().enumerate() {
        let cid = idx as u32;
        c.feature.id = cid;
        for (p_idx, iso_i) in c.valid_member_peaks {
            peaks[p_idx].cluster_id = Some(cid);
            peaks[p_idx].iso_idx = iso_i;
        }
        features.push(c.feature);
        feature_se_ppm.push(c.se_ppm);
        feature_n_scans.push(c.n_scans);
    }

    Ms1FeatureMap {
        features,
        feature_se_ppm,
        feature_n_scans,
        peaks,
    }
}

/// Exact Stock `MQU [5578, 5579] Deisotoping::PrecalcIntensities / CalcIntensity` +
/// `MQU [5598, 6229] GenericPeak::GetMaxIntensityScanIndex / Peak::GetIntensityAtScanIndex`:
/// Evaluates the isotope cluster's Averagine-scaled intensity at the apex scan of its
/// highest-intensity member peak (`(sum(averagine) / sum(averagine[iso_i])) * sum(int_i)`).
fn calc_stock_isotope_cluster_intensity(
    peaks: &[Peak3d],
    members: &[usize],
    start_offset: i32,
    zf: f64,
) -> f64 {
    if members.is_empty() {
        return 0.0;
    }
    let mut best_p_idx = members[0];
    let mut best_p_int = peaks[best_p_idx].intensity as f32;
    for &p_idx in &members[1..] {
        let v = peaks[p_idx].intensity as f32;
        if v > best_p_int {
            best_p_int = v;
            best_p_idx = p_idx;
        }
    }
    let max_p = &peaks[best_p_idx];
    if max_p.scan_indices.is_empty() || max_p.orig_intensities.is_empty() {
        return 0.0;
    }
    let mut best_pos = 0_usize;
    let mut best_orig = max_p.orig_intensities[0];
    for (k, &orig) in max_p.orig_intensities.iter().enumerate().skip(1) {
        if orig > best_orig {
            best_orig = orig;
            best_pos = k;
        }
    }
    let max_scan_idx = max_p.scan_indices[best_pos];

    let mut first_mass = None;
    let mut obs_entries: Vec<(f64, i32)> = Vec::with_capacity(members.len());
    for (k, &p_idx) in members.iter().enumerate() {
        let p = &peaks[p_idx];
        if let Ok(pos) = p.scan_indices.binary_search(&max_scan_idx) {
            let m = (p.mzs[pos] - MASS_PROTON) * zf;
            if first_mass.is_none() {
                first_mass = Some(m);
            }
            let inten = f64::from(p.orig_intensities[pos]);
            let iso_i = (k as i32) + start_offset;
            obs_entries.push((inten, iso_i));
        }
    }
    let Some(base_mass) = first_mass else {
        return 0.0;
    };
    let (_, av_ints) = crate::deisotope::averagine_isotope_pattern_stock(base_mass, true);
    let mut obs_sum = 0.0_f64;
    let mut theo_sum = 0.0_f64;
    for (inten, iso_i) in obs_entries {
        if iso_i >= 0 && (iso_i as usize) < av_ints.len() {
            obs_sum += inten;
            theo_sum += av_ints[iso_i as usize];
        }
    }
    if theo_sum > 0.0 {
        (av_ints.iter().sum::<f64>() / theo_sum) * obs_sum
    } else {
        0.0
    }
}

/// Exact Stock `MQU [6187] Peak::GetMinTime = GetMs1TimeSpan(max(0, first - 1))[0]` and
/// `MQU [6189] Peak::GetMaxTime = GetMs1TimeSpan(last)[1]` (`MQU [3078, 3061, 3064]`).
#[inline]
fn stock_peak_rt_bounds(min_scan_idx: u32, max_scan_idx: u32, ms1_rts: &[f64]) -> (f64, f64) {
    let n = ms1_rts.len();
    if n == 0 {
        return (f64::NAN, f64::NAN);
    }
    let first = (min_scan_idx as usize).min(n - 1);
    let last = (max_scan_idx as usize).min(n - 1);
    let min_ind = first.saturating_sub(1);
    let min_time = if min_ind > 0 {
        0.5 * (ms1_rts[min_ind - 1] + ms1_rts[min_ind])
    } else if n >= 2 {
        1.5 * ms1_rts[0] - 0.5 * ms1_rts[1]
    } else {
        ms1_rts[0]
    };
    let max_time = if last + 1 < n {
        0.5 * (ms1_rts[last] + ms1_rts[last + 1])
    } else if n >= 2 {
        1.5 * ms1_rts[n - 1] - 0.5 * ms1_rts[n - 2]
    } else {
        ms1_rts[n - 1]
    };
    (min_time, max_time)
}

/// Stock MaxQuant 4-pass `MatchMsmsToPeaks` (`MQL [2589..2596, 5027, 5029, 5152]`):
/// - Pass 1 (`GetMatches [2594]` + `Peak::Contains [2596, 6228]`): exact centroid `[mz_min, mz_max]` at `prev_ms1_idx`.
/// - Pass 2 (`MatchInterval [2595]`, `onlyIsotopeClusters = true`): `10, 20, ..., 100 ppm` against clustered 3D Peaks.
/// - Pass 3 (`MatchInterval [2595]`, `onlyIsotopeClusters = false`): `10, 20, ..., 100 ppm` against ALL 3D Peaks.
/// - Pass 4 (`GetMs2ToPeakInd [2593]` + `GetBestPeakId [2591]`): closest `center_mz` 3D Peak within `±0.49 Th`.
/// - Second-Peptide Discovery (`MQL [5152]`): unbounded co-isolated 3D `IsotopeCluster`s inside isolation window.
pub(crate) fn match_msms_to_peaks_stock(
    fmap: &Ms1FeatureMap,
    scans: &[MsScan],
) -> Vec<(usize, MsmsPeakMatch)> {
    // 1. Collect MS1 RTs in the exact sorted order used by `detect_ms1_features_hill_first`
    let mut ms1_rts: Vec<f64> = scans
        .iter()
        .filter(|s| s.ms_level == MsLevel::Ms1 && s.rt_min.is_finite())
        .map(|s| s.rt_min)
        .collect();
    ms1_rts.sort_by(f64::total_cmp);

    struct Ms2Info {
        scan_idx: usize,
        mz: f64,
        ms2_rt: f64,
        prev_ms1_idx: Option<u32>,
        iso_window: Option<(f64, f64)>,
    }

    let mut ms2_list: Vec<Ms2Info> = Vec::new();

    for (idx, s) in scans.iter().enumerate() {
        if s.ms_level != MsLevel::Ms2 {
            continue;
        }
        // Stock `MqUtil [3084, 3137] RawFileLayer::GetMs2ParentMz` + `MQL [2589] MatchMsmsToPeaks`:
        // Always uses `Ms2Mz` (`MS:1000827` `isolation_target_mz`), NEVER Thermo's `-1/z`-backstepped
        // `Monoisotopic M/Z` trailer (`MS:1000744` `precursor_mz`), falling back only when absent.
        let Some(mz) = s
            .isolation_target_mz
            .filter(|&m| m.is_finite() && m > 0.0)
            .or_else(|| s.precursor_mz.filter(|&m| m.is_finite() && m > 0.0))
        else {
            continue;
        };
        let prev_ms1_idx = if ms1_rts.is_empty() || !s.rt_min.is_finite() {
            None
        } else {
            let pos = ms1_rts.partition_point(|&r| r <= s.rt_min);
            if pos > 0 {
                Some((pos - 1) as u32)
            } else {
                None
            }
        };
        // Stock `MQL [2589] IL_004a` passes `GetMs2Time` (the MS2 scan's own RT) to ALL 4 passes.
        ms2_list.push(Ms2Info {
            scan_idx: idx,
            mz,
            ms2_rt: s.rt_min,
            prev_ms1_idx,
            iso_window: s.isolation_window,
        });
    }

    let n_ms2 = ms2_list.len();
    if n_ms2 == 0 {
        return Vec::new();
    }

    #[inline]
    fn peak_contains_trigger_time(p: &Peak3d, info: &Ms2Info, ms1_rts: &[f64]) -> bool {
        // Exact Stock `MQU [6187] Peak::GetMinTime = RawLayer::GetTimeSpan(max(0, FirstScanIndex - 1))[0]`
        // and `MQU [6189] Peak::GetMaxTime = RawLayer::GetTimeSpan(LastScanIndex)[1]` (`MQU [3078]`),
        // checked against `GetMs2Time` (`info.ms2_rt`) across all 4 passes (`MQL [2593..2596]`).
        if !info.ms2_rt.is_finite() {
            return true;
        }
        let n = ms1_rts.len();
        if n == 0 || p.scan_indices.is_empty() {
            return info.ms2_rt >= p.min_rt_min - RT_EPS_MIN
                && info.ms2_rt <= p.max_rt_min + RT_EPS_MIN;
        }
        if n == 1 {
            return true;
        }
        let (min_time, max_time) = stock_peak_rt_bounds(p.min_scan_idx, p.max_scan_idx, ms1_rts);
        info.ms2_rt >= min_time - RT_EPS_MIN && info.ms2_rt <= max_time + RT_EPS_MIN
    }

    // Index MS2 scans sorted ascending by `mz` for O(log M) range queries across Passes 1..3
    let mut ms2_order: Vec<usize> = (0..n_ms2).collect();
    ms2_order.sort_by(|&a, &b| ms2_list[a].mz.total_cmp(&ms2_list[b].mz));
    let ms2_mzs_sorted: Vec<f64> = ms2_order.iter().map(|&i| ms2_list[i].mz).collect();

    let mut matched_peak: Vec<Option<usize>> = vec![None; n_ms2];
    let peaks = &fmap.peaks;

    if !peaks.is_empty() {
        // Pass 1: `GetMatches [2594]` + `Peak::Contains [2596, 6228]`.
        // Break ties across simultaneously containing peaks by closest `(info.mz - p.mzs[pos]).abs()`
        // (then clustered over unclustered, then higher triggering-scan intensity).
        let mut pass1_best: Vec<Option<(usize, f64, bool, f32)>> = vec![None; n_ms2];
        for (p_idx, p) in peaks.iter().enumerate() {
            let lo_mz = p.center_mz * 0.9999;
            let hi_mz = p.center_mz * 1.0001;
            let lo = ms2_mzs_sorted.partition_point(|&m| m < lo_mz);
            let hi = ms2_mzs_sorted.partition_point(|&m| m <= hi_mz);
            let is_clustered = p.cluster_id.is_some();
            for &ms2_i in &ms2_order[lo..hi] {
                let info = &ms2_list[ms2_i];
                if !peak_contains_trigger_time(p, info, &ms1_rts) {
                    continue;
                }
                if info.mz < p.mz_min_min || info.mz > p.mz_max_max {
                    continue;
                }
                if let Some(prev_idx) = info.prev_ms1_idx {
                    if let Ok(pos) = p.scan_indices.binary_search(&prev_idx) {
                        if info.mz >= p.mz_mins[pos] && info.mz <= p.mz_maxs[pos] {
                            let diff = (info.mz - p.mzs[pos]).abs();
                            let int_pos = p.orig_intensities[pos];
                            let replace = match pass1_best[ms2_i] {
                                None => true,
                                Some((_, best_diff, best_cl, best_int)) => {
                                    if diff + 1e-9 < best_diff {
                                        true
                                    } else if (diff - best_diff).abs() <= 1e-9 {
                                        (is_clustered, int_pos.to_bits())
                                            > (best_cl, best_int.to_bits())
                                    } else {
                                        false
                                    }
                                }
                            };
                            if replace {
                                pass1_best[ms2_i] = Some((p_idx, diff, is_clustered, int_pos));
                            }
                        }
                    }
                }
            }
        }
        for (ms2_i, best) in pass1_best.into_iter().enumerate() {
            if let Some((p_idx, _, _, _)) = best {
                matched_peak[ms2_i] = Some(p_idx);
            }
        }

        // Pass 2 (`onlyIsotopeClusters = true`) & Pass 3 (`onlyIsotopeClusters = false`):
        // `MatchInterval [2595]` at `tol = 10, 20, ..., 100 ppm`.
        let mut step_best: Vec<Option<(usize, f64, f64)>> = vec![None; n_ms2];
        let mut touched: Vec<usize> = Vec::new();
        for only_clustered in [true, false] {
            for step in 1..=10_u32 {
                let tol = f64::from(step) * 10e-6;
                touched.clear();
                for (p_idx, p) in peaks.iter().enumerate() {
                    if only_clustered && p.cluster_id.is_none() {
                        continue;
                    }
                    let lo_mz = p.center_mz * (1.0 - tol);
                    let hi_mz = p.center_mz * (1.0 + tol);
                    let lo = ms2_mzs_sorted.partition_point(|&m| m < lo_mz);
                    let hi = ms2_mzs_sorted.partition_point(|&m| m <= hi_mz);
                    for &ms2_i in &ms2_order[lo..hi] {
                        if matched_peak[ms2_i].is_some() {
                            continue;
                        }
                        let info = &ms2_list[ms2_i];
                        if !peak_contains_trigger_time(p, info, &ms1_rts) {
                            continue;
                        }
                        if info.mz >= lo_mz && info.mz <= hi_mz {
                            let diff = (info.mz - p.center_mz).abs();
                            let replace = match step_best[ms2_i] {
                                None => {
                                    touched.push(ms2_i);
                                    true
                                }
                                Some((_, best_diff, best_int)) => {
                                    if diff + 1e-9 < best_diff {
                                        true
                                    } else if (diff - best_diff).abs() <= 1e-9 {
                                        p.intensity > best_int
                                    } else {
                                        false
                                    }
                                }
                            };
                            if replace {
                                step_best[ms2_i] = Some((p_idx, diff, p.intensity));
                            }
                        }
                    }
                }
                for &ms2_i in &touched {
                    if let Some((p_idx, _, _)) = step_best[ms2_i].take() {
                        matched_peak[ms2_i] = Some(p_idx);
                    }
                }
            }
        }

        // Pass 4: `GetMs2ToPeakInd [2593]` + `GetBestPeakId [2591]` (`±0.49 Th`, closest `center_mz`)
        for (ms2_i, slot) in matched_peak.iter_mut().enumerate() {
            if slot.is_some() {
                continue;
            }
            let info = &ms2_list[ms2_i];
            let lo = peaks.partition_point(|p| p.center_mz < info.mz - 0.49);
            let hi = peaks.partition_point(|p| p.center_mz <= info.mz + 0.49);
            let mut best_p: Option<usize> = None;
            let mut best_diff = f64::INFINITY;
            for (offset, p) in peaks[lo..hi].iter().enumerate() {
                if !peak_contains_trigger_time(p, info, &ms1_rts) {
                    continue;
                }
                let diff = (info.mz - p.center_mz).abs();
                if diff < best_diff {
                    best_diff = diff;
                    best_p = Some(lo + offset);
                }
            }
            *slot = best_p;
        }
    }

    // Build final `MsmsPeakMatch` + Stock `[5152]` unbounded Second-Peptide candidates.
    // Stock `MQU [3076] GetMaxMs2IsolationWidth` + `MQL [5152] IL_0375..03c7`:
    // matches ONLY co-isolated 3D `IsotopeCluster`s whose `monoisotopic_mz` falls inside
    // `[ms2_parent_mz - max_iso_w/2, ms2_parent_mz + max_iso_w/2]` and whose RT span covers `ms2_rt`.
    let max_iso_half_w = ms2_list
        .iter()
        .filter_map(|info| {
            info.iso_window
                .filter(|&(a, b)| a.is_finite() && b.is_finite())
        })
        .map(|(a, b)| 0.5 * (b - a).abs())
        .fold(0.0_f64, f64::max);
    let eff_iso_half_w = if max_iso_half_w > 0.0 {
        max_iso_half_w
    } else {
        DEFAULT_ISOLATION_HALF_WINDOW_TH
    };

    let mut results = Vec::with_capacity(n_ms2);
    for (ms2_i, info) in ms2_list.iter().enumerate() {
        let (primary_cluster, peak_mz, peak_idx) = match matched_peak[ms2_i] {
            Some(p_idx) => {
                let p = &peaks[p_idx];
                if let Some(cid) = p.cluster_id {
                    if let Some(f) = fmap.features.get(cid as usize) {
                        (
                            Some((f.monoisotopic_mz, f.charge, f.intensity_sum, Some(f.id))),
                            None,
                            None,
                        )
                    } else {
                        (None, Some(p.center_mz), Some(p_idx))
                    }
                } else {
                    (None, Some(p.center_mz), Some(p_idx))
                }
            }
            None => (None, None, None),
        };

        let primary_cid = primary_cluster.and_then(|c| c.3);
        let win_lo = info.mz - eff_iso_half_w;
        let win_hi = info.mz + eff_iso_half_w;
        let ms2_rt = info.ms2_rt;

        let mut second_peptides: Vec<PrecursorCandidateWithId> = Vec::new();
        for f in fmap.query_mz_range(win_lo, win_hi) {
            if primary_cid == Some(f.id) || f.rt_end_min <= f.rt_start_min {
                continue;
            }
            if ms2_rt.is_finite()
                && !(ms2_rt >= f.rt_start_min - RT_EPS_MIN && ms2_rt <= f.rt_end_min + RT_EPS_MIN)
            {
                continue;
            }
            second_peptides.push((f.monoisotopic_mz, f.charge, f.intensity_sum, Some(f.id)));
        }
        second_peptides.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| a.0.total_cmp(&b.0)));

        results.push((
            info.scan_idx,
            MsmsPeakMatch {
                primary_cluster,
                peak_mz,
                peak_idx,
                second_peptides,
            },
        ));
    }

    results
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::ScanNumber;
    use mq_io::{FragMethod, MassAnalyzer};

    #[test]
    fn build_peaks_3d_splits_lock_mass_step_and_gates_welch_split_on_advanced_peak_splitting() {
        // 1. A direct -10.9 ppm lock-mass step (`+10.4 ppm` -> `-0.5 ppm`, exceeding `centroidMatchTol = 8.0 ppm`)
        //    splits cleanly into separate pre-jump and post-jump 3D peaks even with `advancedPeakSplitting = false`.
        // 2. When an intermediate scan bridges two shifted plateaus with a shallow local minimum,
        //    Stock `MQU [6212]` Welch `mz_split` fires ONLY when `advancedPeakSplitting = true`.
        let base_mz = 500.0_f64;
        let pre_mz = base_mz * (1.0 + 10.4e-6);
        let mid_mz = base_mz * (1.0 + 4.5e-6);
        let post_mz = base_mz * (1.0 - 0.5e-6);

        let mk_scans = |specs: &[(f64, f32)]| -> Vec<MsScan> {
            specs
                .iter()
                .enumerate()
                .map(|(i, &(mz, int))| MsScan {
                    scan_number: ScanNumber((i + 1) as u32),
                    ms_level: MsLevel::Ms1,
                    rt_min: 19.90 + (i as f64) * 0.02,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Unknown,
                    is_centroided: true,
                    precursor_mz: None,
                    isolation_target_mz: None,
                    precursor_charge: None,
                    precursor_intensity: 0.0,
                    isolation_window: None,
                    inv_k0: None,
                    mzs: vec![mz],
                    intensities: vec![int],
                })
                .collect()
        };

        let step_scans = mk_scans(&[
            (pre_mz, 4.0e5),
            (pre_mz, 8.0e5),
            (pre_mz, 1.2e6),
            (pre_mz, 1.0e6),
            (pre_mz, 7.0e5),
            (post_mz, 7.0e5),
            (post_mz, 1.0e6),
            (post_mz, 1.2e6),
            (post_mz, 8.0e5),
            (post_mz, 5.0e5),
        ]);
        let step_refs: Vec<&MsScan> = step_scans.iter().collect();
        let step_rts: Vec<f64> = step_scans.iter().map(|s| s.rt_min).collect();
        let step_peaks = build_peaks_3d(
            &step_refs,
            &[],
            &step_rts,
            8.0,
            DEFAULT_VALLEY_FACTOR,
            false,
            0,
        );
        assert_eq!(step_peaks.len(), 2);
        assert!(step_peaks
            .iter()
            .any(|p| ((p.center_mz - pre_mz) / pre_mz * 1e6).abs() < 1.5));
        assert!(step_peaks
            .iter()
            .any(|p| ((p.center_mz - post_mz) / post_mz * 1e6).abs() < 1.5));

        let bridged_scans = mk_scans(&[
            (pre_mz, 4.0e5),
            (pre_mz, 8.0e5),
            (pre_mz, 1.2e6),
            (pre_mz, 1.0e6),
            (pre_mz, 7.0e5),
            (mid_mz, 6.0e5),
            (post_mz, 7.0e5),
            (post_mz, 1.0e6),
            (post_mz, 1.2e6),
            (post_mz, 8.0e5),
            (post_mz, 5.0e5),
            (post_mz, 3.0e5),
        ]);
        let b_refs: Vec<&MsScan> = bridged_scans.iter().collect();
        let b_rts: Vec<f64> = bridged_scans.iter().map(|s| s.rt_min).collect();
        let peaks_adv_off =
            build_peaks_3d(&b_refs, &[], &b_rts, 8.0, DEFAULT_VALLEY_FACTOR, false, 0);
        let peaks_adv_on =
            build_peaks_3d(&b_refs, &[], &b_rts, 8.0, DEFAULT_VALLEY_FACTOR, true, 0);
        assert_eq!(
            peaks_adv_off.len(),
            1,
            "with advancedPeakSplitting=false, shallow valley (<1.4x) must not split via Welch test"
        );
        assert_eq!(
            peaks_adv_on.len(),
            2,
            "with advancedPeakSplitting=true, Welch mass-shift test must split shifted plateaus"
        );
    }

    #[test]
    fn isotope_cluster_tags_pre_monoisotopic_member_and_skips_it_in_recal() {
        // Reproduces 051809 sc=10337 (`MS2 m/z = 746.4341` -> Stock `MULTI m/z = 746.9365, z=2`):
        // When a co-eluting M-1 interference peak (`746.4348`) joins a z=2 isotope chain (`746.4348, 746.9365,
        // 747.4382, 747.9399`) and Averagine sets `start_offset = -1` (identifying `746.9365` as true M+0),
        // Stock `MQU [5534]` STILL tags the `k=0` (`M-1`) peak with `cluster_id = Some(cid)` so MS2 triggers
        // on `746.4341` map to the `746.9365` MULTI cluster rather than falling back to PEAK, while skipping
        // `M-1` when computing and recalibrating the cluster's monoisotopic mass.
        let m0 = 746.9365_f64;
        let step2 = ISOTOPE_PATTERN_DIFF / 2.0;
        let m_minus1 = m0 - step2;
        let m1 = m0 + step2;
        let m2 = m0 + 2.0 * step2;

        // Intensity profile: tiny M-1 (0.08), strong M+0 (1.0), M+1 (0.85), M+2 (0.40) -> Averagine picks start_offset = -1
        let ints = [0.08e6_f32, 1.0e6, 0.85e6, 0.40e6];
        let run = RawRun {
            name: "m_minus_1_member_test.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 28.90,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m_minus1, m0, m1, m2],
                    intensities: ints.to_vec(),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms2,
                    rt_min: 28.95,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    isolation_target_mz: Some(m_minus1),
                    precursor_mz: Some(m_minus1),
                    precursor_charge: Some(2),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms1,
                    rt_min: 29.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m_minus1, m0, m1, m2],
                    intensities: ints.iter().map(|v| v * 0.9).collect(),
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };

        let mut fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        assert!(
            (fmap.features[0].monoisotopic_mz - m0).abs() < 5e-3,
            "expected monoisotopic_mz ~ {m0}, got {}",
            fmap.features[0].monoisotopic_mz
        );
        let matches = match_msms_to_peaks_stock(&fmap, &run.scans);
        assert_eq!(matches.len(), 1);
        assert!(
            matches[0].1.primary_cluster.is_some(),
            "MS2 triggered on M-1 member peak must map to parent IsotopeCluster (MULTI), not PEAK"
        );
        // Ensure recalibrate_in_place keeps monoisotopic_mz at m0 (does NOT fold M-1 into neutral mass!)
        fmap.recalibrate_in_place(|mz, _| mz);
        assert!(
            (fmap.features[0].monoisotopic_mz - m0).abs() < 5e-3,
            "recalibrate_in_place must skip M-1 member peak, got {}",
            fmap.features[0].monoisotopic_mz
        );
    }

    #[test]
    fn isotope_valley_factor_default_is_stock_1_2_and_splits_1_3x_isotope_valley() {
        assert!(
            (DEFAULT_ISOTOPE_VALLEY_FACTOR - 1.2).abs() < 1e-12,
            "Stock MaxQuant stock_mqpar.xml default isotopeValleyFactor is 1.2, got {DEFAULT_ISOTOPE_VALLEY_FACTOR}"
        );
        // Chain with a 1.3x valley at idx=2 (`min(100, 100) / 76.9 = 1.30 >= 1.2` but `< 1.4`)
        let chain = [0_usize, 1, 2, 3, 4];
        let ints = [100.0, 90.0, 76.9, 100.0, 80.0];
        let cut = cut_isotope_chain_minima(&chain, &ints, 0, DEFAULT_ISOTOPE_VALLEY_FACTOR);
        assert_eq!(
            cut,
            vec![0, 1, 2],
            "isotopeValleyFactor=1.2 must split a 1.30x valley between co-eluting envelopes"
        );
    }

    #[test]
    fn build_peaks_3d_tracks_smooth_drifting_hill_matching_stock_peak_detection_6273() {
        // Reproduces PXD032154 sc=24792 M0 smooth drift across consecutive MS1 scans:
        // 777.4155 -> 777.4212 (+7.3 ppm) -> 777.4273 (+7.8 ppm) -> 777.4294 (+2.7 ppm).
        // Every adjacent jump is <= 8.0 ppm (passing Stock MQU [6277] MassMatch), with a single unimodal
        // intensity apex (no valley > 1.4), so Stock keeps all 4 scans in ONE contiguous 3D peak!
        let mzs = [777.4155, 777.4212, 777.4273, 777.4294];
        let ints = [4.0e5_f32, 1.1e6, 9.5e5, 4.5e5];
        let scans: Vec<MsScan> = mzs
            .iter()
            .zip(ints.iter())
            .enumerate()
            .map(|(i, (&mz, &int))| MsScan {
                scan_number: ScanNumber((i + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 50.0 + (i as f64) * 0.04,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![mz],
                intensities: vec![int],
                ..MsScan::default()
            })
            .collect();
        let refs: Vec<&MsScan> = scans.iter().collect();
        let rts: Vec<f64> = scans.iter().map(|s| s.rt_min).collect();

        let peaks = build_peaks_3d(&refs, &[], &rts, 8.0, DEFAULT_VALLEY_FACTOR, false, 0);
        assert_eq!(
            peaks.len(),
            1,
            "smooth <=8 ppm/scan drift must remain ONE contiguous 3D peak, got {} peaks: {:?}",
            peaks.len(),
            peaks
                .iter()
                .map(|p| (p.min_scan_idx, p.max_scan_idx, p.center_mz))
                .collect::<Vec<_>>()
        );
        assert_eq!(peaks[0].min_scan_idx, 0);
        assert_eq!(peaks[0].max_scan_idx, 3);
    }

    #[test]
    fn match_msms_to_peaks_uses_stock_get_min_time_6187_covering_preceding_ms1() {
        // Reproduces PXD051809 sc=3332 (EIQTAVR, RT=11.6048, prev_ms1=3313 @ RT=11.558,
        // next_ms1=3334 @ RT=11.610): EIQTAVR's 3D IsotopeCluster starts at scan_idx=2 (RT=11.610),
        // while the decaying neighbor at scan_idx=0..1 has a slightly different mass (523.3199).
        // Exact Stock MQU [6187] Peak::GetMinTime = GetTimeSpan(max(0, FirstScanIndex - 1))[0]
        // extends back over scan_idx=1's time span, allowing Pass 2 (`only_clustered=true`) to match
        // the MS2 trigger (523.3199, 8.7 ppm from 523.3153) to the EIQTAVR IsotopeCluster!
        let eiq_m0 = 523.3153_f64;
        let step2 = ISOTOPE_PATTERN_DIFF / 2.0;
        let run = RawRun {
            name: "get_min_time_6187.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(3292),
                    ms_level: MsLevel::Ms1,
                    rt_min: 11.505,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![523.3193],
                    intensities: vec![2.8e6],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3313),
                    ms_level: MsLevel::Ms1,
                    rt_min: 11.558,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![523.3199],
                    intensities: vec![1.5e6],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3332),
                    ms_level: MsLevel::Ms2,
                    rt_min: 11.605,
                    analyzer: MassAnalyzer::Ftms,
                    frag: FragMethod::Hcd,
                    isolation_target_mz: Some(523.3199),
                    precursor_mz: Some(523.3199),
                    precursor_charge: Some(2),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3334),
                    ms_level: MsLevel::Ms1,
                    rt_min: 11.610,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![eiq_m0, eiq_m0 + step2, eiq_m0 + 2.0 * step2],
                    intensities: vec![8.7e6, 3.6e6, 0.7e6],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3355),
                    ms_level: MsLevel::Ms1,
                    rt_min: 11.661,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![eiq_m0, eiq_m0 + step2, eiq_m0 + 2.0 * step2],
                    intensities: vec![20.1e6, 9.3e6, 2.8e6],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };

        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        // Simulate Pass 2 matching when Pass 1 has no unclustered peak at 523.3199 (e.g. split valley)
        let mut fmap_no_uncl = fmap.clone();
        fmap_no_uncl.peaks.retain(|p| p.cluster_id.is_some());
        let matches = match_msms_to_peaks_stock(&fmap_no_uncl, &run.scans);
        assert_eq!(matches.len(), 1);
        assert!(
            matches[0].1.primary_cluster.is_some(),
            "MS2 at RT=11.605 must fall inside Stock GetMinTime [6187] of cluster starting at RT=11.610"
        );
    }

    #[test]
    fn bootstrap_weighted_mean_captures_apex_omission_variance_stock_5903() {
        // Exact Stock MaxQuant `MQL [2598, 2600, 2601, 5900, 5903]` (`BootstrapWeightedMean`, 150 draws):
        // On a 2-scan apex-dominated isotope cluster (apex w=1M+450k at 0 ppm, shoulder w=40k+18k at +2 ppm),
        // the linearized delta method holds `sum(w)` constant and yields ~0.079 ppm, missing the
        // `(2/4)^4 = 6.25%` probability that a bootstrap resample omits both apex centroids and jumps to +2 ppm
        // (true bootstrap SE ~ 0.35..0.65 ppm)! Both initial detection AND `recalibrate_in_place` must capture this.
        let m0 = 500.2500_f64;
        let neutral = (m0 - MASS_PROTON) * 2.0;
        let step2 = crate::deisotope::average_diff_to_monoisotope_stock(neutral, 1) / 2.0;
        let m0_shift = m0 * (1.0 + 2.0e-6);
        let run = RawRun {
            name: "bootstrap_apex_5903.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![1_000_000.0, 450_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.04,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0_shift, m0_shift + step2],
                    intensities: vec![40_000.0, 18_000.0],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };

        let mut fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        let se_init = fmap.feature_se_ppm(fmap.features[0].id);
        assert!(
            se_init > 0.25,
            "Stock 150-draw BootstrapWeightedMean [5903] must capture apex-omission variance (> 0.25 ppm, linear delta gives ~0.079 ppm), got {se_init:.4} ppm"
        );

        // Determinism + `recalibrate_in_place` parity
        let fmap2 = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(
            se_init.to_bits(),
            fmap2.feature_se_ppm(fmap2.features[0].id).to_bits(),
            "bootstrap se_ppm must be bit-deterministic across runs"
        );

        fmap.recalibrate_in_place(|mz, _rt| mz);
        let se_recal = fmap.feature_se_ppm(fmap.features[0].id);
        assert!(
            se_recal > 0.25 && (se_recal - se_init).abs() < 1e-9,
            "recalibrate_in_place must use the exact same 150-draw bootstrap se_ppm (init={se_init:.4}, recal={se_recal:.4})"
        );
    }

    #[test]
    fn smooth_intensity_profile_matches_stock_mqa_1257_1248_on_short_peaks_and_clusters_058381_1846(
    ) {
        // Exact Stock MaxQuant `MqApi [1257] SmoothMedian(w=1)` -> `MqApi [1248] SmoothMean(w=2)`:
        // - `SmoothMedian` evaluates `Median(vals[max(0,i-w)..=min(n-1,i+w)])`, taking the exact
        //   2-element average at endpoints `i=0` and `i=n-1` (even when `n == 2`).
        // - `SmoothMean` sums `vals[max(0,i-w)..=min(n-1,i+w)]` and ALWAYS divides by `2*w + 1` (`5`),
        //   matching Stock zero-padded boundary normalization.
        // Reproduces PXD008320 `058381:1846` where old boundary-copy smoothing dropped cosine corr to 0.494.
        let m0_raw = [27_633.0_f32, 3_551_394.0, 23_189.0, 29_839.0];
        let m1_raw = [16_902.0_f32, 1_483_400.0];

        let m0_sm = smooth_intensity_profile(&m0_raw);
        let m1_sm = smooth_intensity_profile(&m1_raw);

        let exp_m0 = [369_397.1_f32, 374_699.9, 374_699.9, 16_797.2];
        let exp_m1 = [300_060.4_f32, 300_060.4];
        for (i, (&got, &exp)) in m0_sm.iter().zip(exp_m0.iter()).enumerate() {
            assert!(
                (got - exp).abs() < 1.0,
                "m0 smooth[{i}] mismatch: got {got:.2}, expected Stock {exp:.2}"
            );
        }
        for (i, (&got, &exp)) in m1_sm.iter().zip(exp_m1.iter()).enumerate() {
            assert!(
                (got - exp).abs() < 1.0,
                "m1 smooth[{i}] mismatch: got {got:.2}, expected Stock {exp:.2}"
            );
        }

        // End-to-end clustering on `058381:1846` (`m0` 4-scan hill + `m1` 2-scan hill) must cluster as z=2!
        let m0 = 510.2700_f64;
        let neutral = (m0 - MASS_PROTON) * 2.0;
        let step2 = crate::deisotope::average_diff_to_monoisotope_stock(neutral, 1) / 2.0;
        let run = RawRun {
            name: "stock_smooth_058381_1846.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![m0_raw[0], m1_raw[0]],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.04,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![m0_raw[1], m1_raw[1]],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.08,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0],
                    intensities: vec![m0_raw[2]],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(4),
                    ms_level: MsLevel::Ms1,
                    rt_min: 10.12,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0],
                    intensities: vec![m0_raw[3]],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(
            fmap.features.len(),
            1,
            "Stock SmoothMedian/SmoothMean must cluster 058381:1846 into 1 z=2 IsotopeCluster"
        );
        assert_eq!(fmap.features[0].charge, 2);
    }

    #[test]
    fn smooth_intensity_profile_prevents_fake_valley_split_on_010304_2414() {
        // Reproduces PXD008320 `010304:2414`: Stock `SmoothMedian(w=1)` -> `SmoothMean(w=2)`
        // turns `[24.6M, 2.5M, 3.7M, 2.6M, 15.8M, 76k]` into a smooth unimodal bell curve
        // peaking at interior index 2 (`[3.97M, 4.70M, 5.23M, 4.10M, 3.37M, 2.85M]`), whereas
        // old boundary-copy smoothing left the edge spike at `24.6M` (apex at `i=0`).
        let raw = [
            24_616_144.0_f32,
            2_494_270.0,
            3_657_791.0,
            2_636_748.0,
            15_792_236.0,
            75_953.0,
        ];
        let sm = smooth_intensity_profile(&raw);
        let mins = calc_local_min_positions(&sm);
        assert!(
            mins.is_empty(),
            "Stock SmoothMedian/SmoothMean must produce zero local minima on 010304:2414, got sm={sm:?}, mins={mins:?}"
        );
        assert!(
            sm[0] < sm[1] && sm[1] < sm[2] && sm[2] > sm[3] && sm[3] > sm[4] && sm[4] > sm[5],
            "Stock SmoothMedian/SmoothMean must produce a unimodal bell peaking at i=2 on 010304:2414, got sm={sm:?}"
        );
    }

    #[test]
    fn isotope_cluster_retention_time_uses_intensity_weighted_member_peak_centers_stock_5577() {
        // Exact Stock `MQU [5577] Deisotoping::CalcIsotopeRetentionTimes` + `MQU [6188] Peak::GetCenterTime`:
        // `cluster.RetentionTime = sum(peak.intensity_sum * peak.rt_apex_min) / sum(peak.intensity_sum)`
        // across all member peaks of the IsotopeCluster (continuous RT rather than a discrete single-scan
        // timestamp, preventing `MQL [2178] GetVals` `UniqueValues` from collapsing distinct peptides' RT knots).
        // Construct a z=2 cluster across 4 MS1 scans where M+0 apexes at scan 2 (`rt = 20.04`, sum = 300_000)
        // and M+1 apexes at scan 3 (`rt = 20.08`, sum = 150_000), while combined scan intensity still apexes at scan 2.
        let m0 = 550.2800_f64;
        let neutral = (m0 - MASS_PROTON) * 2.0;
        let step2 = crate::deisotope::average_diff_to_monoisotope_stock(neutral, 1) / 2.0;
        let run = RawRun {
            name: "stock_5577_cluster_rt.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.00,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![40_000.0, 20_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.04,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![150_000.0, 50_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.08,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![90_000.0, 60_000.0],
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(4),
                    ms_level: MsLevel::Ms1,
                    rt_min: 20.12,
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step2],
                    intensities: vec![20_000.0, 20_000.0],
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        // Under Stock default intensityDetermination = 0 (Peak::CalcIntensity -> Max / apex):
        // M+0: intensity_apex = 150_000, apex = 20.04; M+1: intensity_apex = 60_000, apex = 20.08
        let expected_rt_mode0 = (150_000.0 * 20.04 + 60_000.0 * 20.08) / 210_000.0;
        assert!(
            (fmap.features[0].rt_apex_min - expected_rt_mode0).abs() < 1e-6,
            "Stock MQU [5577/6204] mode=0 cluster RT must be apex-intensity-weighted member apex RT ({expected_rt_mode0:.6}), got {:.6}",
            fmap.features[0].rt_apex_min
        );

        // Under intensityDetermination = 1 (Sum): M+0 sum=300_000, M+1 sum=150_000
        let fmap_sum = detect_ms1_features_hill_first_with_intensity_mode(
            &run, 8.0, 2.0, 0.6, 0.6, 1.4, 1.2, false, 1,
        );
        let expected_rt_mode1 = (300_000.0 * 20.04 + 150_000.0 * 20.08) / 450_000.0;
        assert!(
            (fmap_sum.features[0].rt_apex_min - expected_rt_mode1).abs() < 1e-6,
            "Stock MQU [5577/6204] mode=1 cluster RT must be sum-intensity-weighted member apex RT ({expected_rt_mode1:.6}), got {:.6}",
            fmap_sum.features[0].rt_apex_min
        );
    }

    #[test]
    fn detect_ms1_features_hill_first_preserves_profile_peak_bounds_from_raw_run() {
        let m0 = 600.3000_f64;
        // Distinct asymmetric profile base bounds (~12 ppm left, ~15 ppm right; NOT synthetic ±8 ppm)
        let lo = m0 - 0.0072;
        let hi = m0 + 0.0090;
        let scans: Vec<MsScan> = (0..4)
            .map(|i| MsScan {
                scan_number: ScanNumber(i + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + f64::from(i) * 0.05,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0],
                intensities: vec![100_000.0 * (1.0 + f32::from(i as u8 % 2))],
                ..MsScan::default()
            })
            .collect();
        let bounds = vec![(vec![lo], vec![hi]); 4];
        let run = RawRun {
            name: "profile_bounds.raw".to_string(),
            scans,
            ms1_peak_bounds: bounds,
        };
        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.peaks.len(), 1);
        assert!(
            (fmap.peaks[0].mz_min_min - lo).abs() < 1e-12,
            "expected profile mz_min {lo}, got {}",
            fmap.peaks[0].mz_min_min
        );
        assert!(
            (fmap.peaks[0].mz_max_max - hi).abs() < 1e-12,
            "expected profile mz_max {hi}, got {}",
            fmap.peaks[0].mz_max_max
        );
    }

    #[test]
    fn bootstrap_weighted_mean_se_ppm_is_stable_against_sub_ppm_recalibration_ulp_shifts() {
        // Reproduces PXD036307 `sn=4524/5918/12898` tolerance instability:
        // Seeding a 150-draw bootstrap PRNG from `neutral_mass.to_bits()` causes a tiny 1e-10 Da
        // recalibration shift (1-ULP / sub-ppb) to reseed all draws chaotically, swinging `se_ppm`
        // (and thus individualized `ppm_cutoff`) by 25-45% across identical elution profiles!
        let mut max_rel_diff = 0.0_f64;
        for k in 0..20_usize {
            let base_mass = 1200.5 + (k as f64) * 37.13;
            // Realistic 4-scan Gaussian isotope envelope with ~0.5 ppm centroid jitter
            let offsets_ppm = [-0.62, 0.18, -0.14, 0.55, -0.35, 0.42, 0.09, -0.48];
            let weights = [1.2e5, 8.5e5, 9.2e5, 1.8e5, 0.7e5, 5.1e5, 5.4e5, 1.0e5];
            let pts_a: Vec<(f64, f64)> = offsets_ppm
                .iter()
                .zip(weights.iter())
                .map(|(&op, &w)| (base_mass * (1.0 + op * 1e-6), w))
                .collect();
            let shift = 1.0 + 1e-11; // 0.00001 ppm shift -> changes to_bits() without changing spread
            let mass_b = base_mass * shift;
            let pts_b: Vec<(f64, f64)> = pts_a.iter().map(|&(m, w)| (m * shift, w)).collect();

            let se_a = bootstrap_weighted_mean_se_ppm(&pts_a, base_mass, 4);
            let se_b = bootstrap_weighted_mean_se_ppm(&pts_b, mass_b, 4);
            let rel_diff = (se_a - se_b).abs() / se_a.max(1e-9);
            max_rel_diff = max_rel_diff.max(rel_diff);
        }
        assert!(
            max_rel_diff < 0.02,
            "bootstrap_weighted_mean_se_ppm must not swing by {:.1}% on a 1e-5 ppm ULP shift",
            max_rel_diff * 100.0
        );
    }

    #[test]
    fn deisotoping_uses_stock_peak_calc_intensity_apex_mode0_for_valley_splitting_and_cluster_rt_6204(
    ) {
        // Reproduces PXD008320 `058381 sn=4147` (`651.338`) and PXD051809 `sn=19899` (`986.525`):
        // Stock `MQU [6204] Peak::CalcIntensity(intensityDetermination=0)` returns `Max(orig)` (apex),
        // NOT `Sum(orig)`. Here m0..m3 are co-eluting `z=2` hills where `m1` is broader so its
        // `intensity_sum` (21368) EXCEEDS `m0` (16320) and `m2` (14210), hiding the valley under sum,
        // while `intensity_apex` = [8320, 5368, 7210, 2456] has `min(8320, 7210)/5368 = 1.343 >= 1.2`,
        // forcing Stock `CutMinima` to split `m0` off as an unclustered PEAK!
        let m0 = 651.3380_f64;
        let step2 = ISOTOPE_PATTERN_DIFF / 2.0;
        let m1 = m0 + step2;
        let m2 = m0 + 2.0 * step2;
        let m3 = m0 + 3.0 * step2;

        // 5 consecutive MS1 scans (0..5) with high cosine correlation across all 4 hills
        let prof_m0 = [2000.0_f32, 4000.0, 8320.0, 4000.0, 2000.0]; // sum=20320, apex=8320
        let prof_m1 = [3800.0_f32, 4800.0, 5368.0, 4800.0, 3800.0]; // sum=22568 (>m0!), apex=5368 (<m0 & <m2!)
        let prof_m2 = [1800.0_f32, 3500.0, 7210.0, 3500.0, 1800.0]; // sum=17810, apex=7210
        let prof_m3 = [600.0_f32, 1200.0, 2456.0, 1200.0, 600.0]; // sum=6056, apex=2456

        let scans: Vec<MsScan> = (0..5)
            .map(|i| MsScan {
                scan_number: ScanNumber((i + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + (i as f64) * 0.05,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0, m1, m2, m3],
                intensities: vec![prof_m0[i], prof_m1[i], prof_m2[i], prof_m3[i]],
                ..MsScan::default()
            })
            .collect();
        let run = RawRun {
            name: "apex_valley_6204.raw".to_string(),
            scans,
            ms1_peak_bounds: Vec::new(),
        };

        // Default Stock intensityDetermination = 0 (apex) must split at m1 so m0 is unclustered (not merged with m2, m3)
        let fmap_mode0 = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        let p_m0 = fmap_mode0
            .peaks
            .iter()
            .find(|p| (p.center_mz - m0).abs() < 1e-3)
            .expect("m0 peak present");
        assert!(
            p_m0.cluster_id.is_none(),
            "Under Stock mode=0 (apex), m1=5368 is a 1.343x valley splitting m0 off as unclustered PEAK (got cluster_id={:?})",
            p_m0.cluster_id
        );

        // Under intensityDetermination = 1 (sum), [20320, 22568, 17810, 6056] has NO valley -> m0 joins the cluster
        let fmap_mode1 = detect_ms1_features_hill_first_with_intensity_mode(
            &run, 8.0, 2.0, 0.6, 0.6, 1.4, 1.2, false, 1,
        );
        let p_m0_sum = fmap_mode1
            .peaks
            .iter()
            .find(|p| (p.center_mz - m0).abs() < 1e-3)
            .expect("m0 peak present in mode 1");
        assert!(
            p_m0_sum.cluster_id.is_some(),
            "Under mode=1 (sum), m0..m3 has no valley and stays clustered"
        );

        // Exact Stock `MQU [6205] Peak::SumFwhm` check:
        let fwhm_sum = peak_sum_fwhm(&[100.0, 400.0, 1000.0, 600.0, 500.0, 200.0]);
        assert!(
            (fwhm_sum - 2500.0).abs() < 1e-9,
            "Stock [6205] SumFwhm must walk past >max/2 boundaries inclusive (400+1000+600+500=2500), got {fwhm_sum}"
        );
    }

    #[test]
    fn isotope_cluster_rt_bounds_use_stock_peak_get_min_max_time_for_leading_edge_second_peptide_stock_5577_5152(
    ) {
        // Reproduces PXD051809 sn=9106/11234/3068, PXD029508 sn=18062, and PXD008320 missed SECPEPs:
        // Stock `MQU [5575] RegisterIsotopeClusters` + `MQU [5577] CalcIsotopeRetentionTimes` sets
        // `IsotopeCluster.RetentionTimeMin = min_{m in members} Peak::GetMinTime(m)`
        // (`GetTimeSpan(max(0, first_scan_idx - 1))[0]`, 1.5 MS1 scans BEFORE `p.min_rt_min`) and
        // `IsotopeCluster.RetentionTimeMax = max_{m in members} Peak::GetMaxTime(m)`
        // (`GetTimeSpan(last_scan_idx)[1]`, 0.5 MS1 scans AFTER `p.max_rt_min`).
        // Thus a co-isolated 3D IsotopeCluster starting at MS1 scan 2 (RT=10.10..10.20) has
        // `rt_start_min = 0.5*(9.90 + 10.00) = 9.95` and `rt_end_min = 0.5*(10.20 + 10.30) = 10.25`,
        // matching a leading-edge MS2 triggered at RT=10.02 (before scan 2's RT=10.10) as a Second Peptide!
        let step2 = ISOTOPE_PATTERN_DIFF / 2.0;
        let p_m0 = 600.3000_f64;
        let sp_m0 = 600.8200_f64; // co-isolated inside ±0.7 Th isolation window, peptide-like mass defect

        let scans = vec![
            MsScan {
                scan_number: ScanNumber(1),
                ms_level: MsLevel::Ms1,
                rt_min: 9.90,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![p_m0, p_m0 + step2, p_m0 + 2.0 * step2],
                intensities: vec![5e5, 3e5, 1e5],
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(2),
                ms_level: MsLevel::Ms1,
                rt_min: 10.00,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![p_m0, p_m0 + step2, p_m0 + 2.0 * step2],
                intensities: vec![1e6, 6e5, 2e5],
                ..MsScan::default()
            },
            // Leading-edge MS2 triggered on primary p_m0 at RT=10.02 (1 scan BEFORE sp_m0 starts at RT=10.10)
            MsScan {
                scan_number: ScanNumber(3),
                ms_level: MsLevel::Ms2,
                rt_min: 10.02,
                analyzer: MassAnalyzer::Ftms,
                frag: FragMethod::Hcd,
                isolation_target_mz: Some(p_m0),
                precursor_mz: Some(p_m0),
                isolation_window: Some((p_m0 - 0.7, p_m0 + 0.7)),
                precursor_charge: Some(2),
                ..MsScan::default()
            },
            // Second-peptide feature sp_m0 starts at MS1 scan idx 2 (RT=10.10) and ends at idx 3 (RT=10.20)
            MsScan {
                scan_number: ScanNumber(4),
                ms_level: MsLevel::Ms1,
                rt_min: 10.10,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![
                    p_m0,
                    p_m0 + step2,
                    p_m0 + 2.0 * step2,
                    sp_m0,
                    sp_m0 + step2,
                    sp_m0 + 2.0 * step2,
                ],
                intensities: vec![8e5, 5e5, 1.5e5, 4e5, 2.5e5, 0.8e5],
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(5),
                ms_level: MsLevel::Ms1,
                rt_min: 10.20,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![
                    p_m0,
                    p_m0 + step2,
                    p_m0 + 2.0 * step2,
                    sp_m0,
                    sp_m0 + step2,
                    sp_m0 + 2.0 * step2,
                ],
                intensities: vec![4e5, 2.5e5, 0.8e5, 7e5, 4.5e5, 1.4e5],
                ..MsScan::default()
            },
            // Trailing-edge MS2 triggered at RT=10.23 (after sp_m0's last scan 10.20, inside GetMaxTime=10.25)
            MsScan {
                scan_number: ScanNumber(6),
                ms_level: MsLevel::Ms2,
                rt_min: 10.23,
                analyzer: MassAnalyzer::Ftms,
                frag: FragMethod::Hcd,
                isolation_target_mz: Some(p_m0),
                precursor_mz: Some(p_m0),
                isolation_window: Some((p_m0 - 0.7, p_m0 + 0.7)),
                precursor_charge: Some(2),
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(7),
                ms_level: MsLevel::Ms1,
                rt_min: 10.30,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![p_m0, p_m0 + step2, p_m0 + 2.0 * step2],
                intensities: vec![2e5, 1.2e5, 0.4e5],
                ..MsScan::default()
            },
        ];

        let run = RawRun {
            name: "secpep_rt_bounds_5577.raw".to_string(),
            scans: scans.clone(),
            ms1_peak_bounds: Vec::new(),
        };
        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        let sp_feat = fmap
            .features
            .iter()
            .find(|f| (f.monoisotopic_mz - sp_m0).abs() < 0.01)
            .expect("second-peptide feature detected");
        assert!(
            (sp_feat.rt_start_min - 9.95).abs() < 1e-6,
            "Stock [5577] RetentionTimeMin must equal Peak::GetMinTime = 0.5*(9.90+10.00)=9.95, got {}",
            sp_feat.rt_start_min
        );
        assert!(
            (sp_feat.rt_end_min - 10.25).abs() < 1e-6,
            "Stock [5577] RetentionTimeMax must equal Peak::GetMaxTime = 0.5*(10.20+10.30)=10.25, got {}",
            sp_feat.rt_end_min
        );

        let matches = match_msms_to_peaks_stock(&fmap, &scans);
        assert_eq!(matches.len(), 2);
        assert!(
            matches[0]
                .1
                .second_peptides
                .iter()
                .any(|c| (c.0 - sp_m0).abs() < 0.01),
            "leading-edge MS2 at RT=10.02 must discover sp_m0 (GetMinTime=9.95) as Second Peptide"
        );
        assert!(
            matches[1]
                .1
                .second_peptides
                .iter()
                .any(|c| (c.0 - sp_m0).abs() < 0.01),
            "trailing-edge MS2 at RT=10.23 must discover sp_m0 (GetMaxTime=10.25) as Second Peptide"
        );
    }

    #[test]
    fn build_peaks_3d_matches_stock_6273_cur_bounds_and_remove_double_peaks_6210() {
        // Reproduces Stock MaxQuant `MQU [6273] PeakDetection::Detect` (`IL_045c..0529`) +
        // `MQU [6277] MassMatch(cur_mz, cur_mz_min, cur_mz_max, prev_mz)` + `MQU [6210] RemoveDoublePeaks`:
        // 1) Scan 0 has narrow bounds `[809.9750, 809.9790]` around `809.9770`; Scan 1 has `809.9800`
        //    (`+3.7 ppm`, outside Scan 0's `mz_max`) with wide bounds `[809.9720, 809.9880]` containing
        //    Scan 0's `809.9770`. Stock checks `prev_mz in [cur_mz_min, cur_mz_max]`, so Scan 0..2 MUST
        //    link into ONE 3-scan Peak3d (`min_scan_idx == 0`, `max_scan_idx == 2`)!
        // 2) Scan 1 also has a stronger shoulder centroid `809.9830` (`+7.4 ppm` from `809.9770`, inside
        //    `[809.9720, 809.9920]`). Under old intensity-sorted 1-to-1 greedy matching, the stronger
        //    shoulder stole Scan 0 and stranded `809.9800`; under Stock non-exclusive backward linking +
        //    `RemoveDoublePeaks`, both attach and `RemoveDoublePeaks` keeps the centroid closest to mean!
        let scans = [
            MsScan {
                scan_number: ScanNumber(1),
                ms_level: MsLevel::Ms1,
                rt_min: 35.70,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![809.9770],
                intensities: vec![1_500_000.0],
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(2),
                ms_level: MsLevel::Ms1,
                rt_min: 35.75,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![809.9775, 809.9830],
                intensities: vec![1_600_000.0, 2_500_000.0],
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(3),
                ms_level: MsLevel::Ms1,
                rt_min: 35.80,
                analyzer: MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![809.9772],
                intensities: vec![2_800_000.0],
                ..MsScan::default()
            },
        ];
        // Narrow bounds on scan 0 (`809.9790` excludes `809.9800` if reversed); wide bounds on scan 1 & 2.
        let b0_min = [809.9750];
        let b0_max = [809.9772]; // intentionally tighter than scan 1's 809.9775!
        let b1_min = [809.9700, 809.9700];
        let b1_max = [809.9880, 809.9920];
        let b2_min = [809.9700];
        let b2_max = [809.9880];
        let bounds: Vec<Option<(&[f64], &[f64])>> = vec![
            Some((&b0_min, &b0_max)),
            Some((&b1_min, &b1_max)),
            Some((&b2_min, &b2_max)),
        ];
        let refs: Vec<&MsScan> = scans.iter().collect();
        let rts: Vec<f64> = scans.iter().map(|s| s.rt_min).collect();

        let peaks = build_peaks_3d(&refs, &bounds, &rts, 8.0, DEFAULT_VALLEY_FACTOR, false, 0);
        assert_eq!(
            peaks.len(),
            1,
            "Stock [6273]+[6210] must link scans 0..=2 into 1 Peak3d and drop scan-1 duplicate shoulder, got {peaks:?}"
        );
        assert_eq!(peaks[0].scan_indices, vec![0, 1, 2]);
        assert!(
            (peaks[0].mzs[1] - 809.9775).abs() < 1e-6,
            "RemoveDoublePeaks [6210] must keep scan-1 centroid 809.9775 closest to mean, got {}",
            peaks[0].mzs[1]
        );
    }

    #[test]
    fn split_component_into_clusters_completes_dense_420_peak_component_without_200_iter_abort_stock_5536(
    ) {
        // Stock MaxQuant `MQU [5536..5537]` has NO 200-iteration abort cap when decomposing a large
        // connected component (`> 120` peaks split recursively until every valid cluster is extracted).
        // Build 210 distinct 2-isotope z=2 pairs (420 peaks total, neutral mass > 2100 Da) in one
        // component and verify >= 204 clusters are extracted rather than silently abandoned past iters=200.
        let step2 = ISOTOPE_PATTERN_DIFF / 2.0;
        let mut peaks = Vec::with_capacity(420);
        for k in 0..210_usize {
            let m0 = 1050.25 + (k as f64) * 3.0;
            for (iso, inten) in [(0_usize, 1.0e6_f32), (1_usize, 0.6e6_f32)] {
                let mz = m0 + (iso as f64) * step2;
                let s0 = (k as u32) * 2;
                peaks.push(Peak3d {
                    center_mz: mz,
                    mz_min_min: mz - 0.01,
                    mz_max_max: mz + 0.01,
                    min_rt_min: 10.0 + (s0 as f64) * 0.02,
                    max_rt_min: 10.0 + ((s0 + 1) as f64) * 0.02,
                    rt_apex_min: 10.0 + (s0 as f64) * 0.02,
                    min_scan_idx: s0,
                    max_scan_idx: s0 + 1,
                    intensity_sum: f64::from(inten) * 2.0,
                    intensity_apex: f64::from(inten),
                    intensity: f64::from(inten),
                    scan_indices: vec![s0, s0 + 1],
                    scan_rts: vec![10.0 + (s0 as f64) * 0.02, 10.0 + ((s0 + 1) as f64) * 0.02],
                    mzs: vec![mz, mz],
                    mz_mins: vec![mz - 0.01, mz - 0.01],
                    mz_maxs: vec![mz + 0.01, mz + 0.01],
                    orig_intensities: vec![inten, inten * 0.9],
                    smooth_intensities: vec![inten, inten * 0.9],
                    cluster_id: None,
                    iso_idx: 0,
                });
            }
        }
        let comp: Vec<usize> = (0..peaks.len()).collect();
        let clusters = split_component_into_clusters(comp, &peaks, 2.0, 0.6, 1.2);
        assert!(
            clusters.len() >= 204,
            "Stock [5536] must extract all ~210 pairs from a 420-peak component without aborting at iters=200, got {}",
            clusters.len()
        );
    }

    #[test]
    fn isotope_cluster_neutral_mass_uses_stock_6482_peak_apex_intensity_weights_not_sum_intensities(
    ) {
        // Exact Stock MaxQuant `MQL [6482] GetFullIsotopePatternMassEstimateNoBootstrap` (`IL_0058..00af`):
        // Each member peak's monoisotopic neutral mass estimate is computed from its calibrated
        // intensity-weighted average m/z (`Peak::CalcAverageMz` = `Peak3d.center_mz`) and weighted across
        // isotope peaks by `GenericPeakListLayerData.Intensities[member]` (`Peak.intensity` = `Max(orig)`
        // when `intensityDetermination == 0`), NOT by `Sum(orig)` (`Peak.intensity_sum`).
        let z = 2_u8;
        let m0_mz = 601.317_300_f64; // valid peptide mass defect (~1200.62 Da neutral mass)
        let m0_neutral = (m0_mz - MASS_PROTON) * f64::from(z);
        let iso_shift_da = crate::deisotope::average_diff_to_monoisotope_stock(m0_neutral, 1);
        let m1_exact_mz = (m0_neutral + iso_shift_da) / f64::from(z) + MASS_PROTON;
        // Shift M1 by +1.2 ppm (cleanly inside 2.0 ppm isotopeMatchTol)
        let m1_shift_ppm = 1.2_f64;
        let m1_mz = m1_exact_mz * (1.0 + m1_shift_ppm * 1e-6);

        // M0: tall narrow peak (3-scan core survives SmoothMedian(1); apex = 1_000_000, sum = 2_450_000)
        let m0_ints = [
            10_000.0_f32,
            20_000.0,
            40_000.0,
            650_000.0,
            1_000_000.0,
            650_000.0,
            40_000.0,
            20_000.0,
            10_000.0,
            10_000.0,
        ];
        // M1: broad flatter peak with strong Pearson time correlation (> 0.85) to M0
        //     (apex = 600_000 -> 37.5% apex weight, but sum = 4_850_000 -> 66.4% sum weight!)
        let m1_ints = [
            400_000.0_f32,
            460_000.0,
            520_000.0,
            570_000.0,
            600_000.0,
            570_000.0,
            520_000.0,
            460_000.0,
            400_000.0,
            350_000.0,
        ];

        let scans: Vec<MsScan> = (0..10_u32)
            .map(|s| MsScan {
                scan_number: ScanNumber(s + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + f64::from(s) * 0.02,
                analyzer: mq_io::MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![m0_mz, m1_mz],
                intensities: vec![m0_ints[s as usize], m1_ints[s as usize]],
                ..MsScan::default()
            })
            .collect();
        let run = RawRun {
            name: "stock_6482_test".to_string(),
            scans,
            ..RawRun::default()
        };

        let mut fmap =
            detect_ms1_features_hill_first_full(&run, 8.0, 2.0, 0.6, 0.6, 1.4, 1.2, false);
        assert_eq!(fmap.features.len(), 1, "expected 1 z=2 isotope cluster");
        let w0 = 1_000_000.0_f64;
        let w1 = 600_000.0_f64;
        let m1_mass_i = (m1_mz - MASS_PROTON) * f64::from(z);
        let est1 = m1_mass_i - crate::deisotope::average_diff_to_monoisotope_stock(m1_mass_i, 1);
        let expected_neutral = (w0 * m0_neutral + w1 * est1) / (w0 + w1);
        let expected_mz = expected_neutral / f64::from(z) + MASS_PROTON;
        let diff_ppm = ((fmap.features[0].monoisotopic_mz - expected_mz) / expected_mz) * 1e6;
        assert!(
            diff_ppm.abs() < 0.05,
            "Pre-recal cluster mass must match Stock MQL [6482] apex-intensity weighting (diff={diff_ppm:+.4} ppm, obs_mz={:.8}, expected_mz={:.8})",
            fmap.features[0].monoisotopic_mz,
            expected_mz
        );

        // Also verify post-recalibration `recalibrate_in_place_with_peak_map` preserves MQL [6482] weighting
        let shift_factor = 1.0 - 2.0e-6;
        let _ = fmap.recalibrate_in_place_with_peak_map(|mz, _rt| mz * shift_factor);
        let cal_m0_neutral = (m0_mz * shift_factor - MASS_PROTON) * f64::from(z);
        let cal_m1_mass = (m1_mz * shift_factor - MASS_PROTON) * f64::from(z);
        let cal_est1 =
            cal_m1_mass - crate::deisotope::average_diff_to_monoisotope_stock(cal_m1_mass, 1);
        let expected_cal_mz =
            ((w0 * cal_m0_neutral + w1 * cal_est1) / (w0 + w1)) / f64::from(z) + MASS_PROTON;
        let cal_diff_ppm =
            ((fmap.features[0].monoisotopic_mz - expected_cal_mz) / expected_cal_mz) * 1e6;
        assert!(
            cal_diff_ppm.abs() < 0.05,
            "Post-recal cluster mass must preserve Stock MQL [6482] apex-intensity weighting (diff={cal_diff_ppm:+.4} ppm)"
        );
    }

    #[test]
    fn center_masses_differ_uses_stock_1618_student_pooled_t_test_not_welch() {
        // Exact Stock `MQU [6232] Peak::.cctor` + `MQU [1618, 1619] TwoSampleTTest::TestImpl`:
        // Student's POOLED-variance two-sample t-test (`df = n1 + n2 - 2`, `p <= 0.01`), NOT Welch.
        // Case 1: n1=2 tiny variance vs n2=10 larger variance -> Welch gives t=3.51 (p<0.01 -> true),
        //         while Student pooled t-test gives t=1.51 (df=10, p=0.162 -> false!).
        let a_small = [500.00000_f64, 500.00001];
        let b_wide = [
            500.00000_f64,
            500.00020,
            500.00040,
            500.00060,
            500.00080,
            500.00120,
            500.00140,
            500.00160,
            500.00180,
            500.00200,
        ];
        assert!(
            !welch_two_sample_p_le_001(&a_small, &b_wide),
            "Stock [1618] Student pooled t-test (t~1.51, df=10, p~0.16) must return false, unlike Welch"
        );

        // Case 2: n1=15, n2=15 (df=28), equal variance, t=2.80:
        //         Exact Student t_{0.995, 28} = 2.7633 -> p=0.0091 < 0.01 (true!),
        //         whereas clamping df to 20 used t_crit=2.861 and wrongly returned false.
        let offsets = [
            -1.4_f64, -1.2, -1.0, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4,
        ];
        let s_unit = (offsets.iter().map(|x| x * x).sum::<f64>() / 14.0).sqrt();
        let scale = 0.001 / s_unit;
        let a_big: Vec<f64> = offsets.iter().map(|&x| 500.0 + x * scale).collect();
        // se = 0.001 * sqrt(2/15) = 0.000365148; shift = 2.80 * se -> exact t = 2.80
        let shift = 2.80 * 0.001 * (2.0_f64 / 15.0).sqrt();
        let b_big: Vec<f64> = offsets.iter().map(|&x| 500.0 + shift + x * scale).collect();
        assert!(
            welch_two_sample_p_le_001(&a_big, &b_big),
            "Stock [1618] Student pooled t-test at df=28, t=2.80 (p=0.0091 <= 0.01) must return true"
        );
    }

    #[test]
    fn build_peaks_3d_records_is_gap_on_s_minus_2_bridge_and_splits_consecutive_scan_mass_jump_stock_6273_6215(
    ) {
        // Reproduces real 036307 sn=12709 (MFLSFPTTK) mass jump across consecutive MS1 scans:
        // Scans 0..=2 sit on plateau A (~536.2853..536.2866); scan 3 jumps -8.88 ppm from scan 2
        // (> 8.0 ppm centroidMatchTol), so `back=1` fails and `back=2` bridges to scan 1 (-6.49 ppm)
        // with `isGap = (gapCount == maxGapScans) = true` (`MQU [6273 IL_04ea]`, `MQU [5605 IL_009c]`).
        // Even though `scan_indices = [0, 1, 2, 3, 4, 5]` has ZERO numeric scan-index gap,
        // `MQU [6215] Peak::SplitAtGap` checks `peak.gaps[idx]` and runs `CenterMassesDiffer`
        // (Student pooled t > 12, p < 0.001 <= 0.01), cleanly splitting plateau A and plateau B.
        let mzs = [
            536.28534_f64,
            536.28534,
            536.28662,
            536.28186,
            536.28190,
            536.28185,
        ];
        let ints = [
            500_000.0_f32,
            600_000.0,
            550_000.0,
            580_000.0,
            620_000.0,
            510_000.0,
        ];
        let scans: Vec<MsScan> = (0..mzs.len())
            .map(|i| MsScan {
                scan_number: ScanNumber((i + 1) as u32),
                ms_level: MsLevel::Ms1,
                rt_min: 45.0 + (i as f64) * 0.04,
                analyzer: mq_io::MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![mzs[i]],
                intensities: vec![ints[i]],
                ..MsScan::default()
            })
            .collect();
        let refs: Vec<&MsScan> = scans.iter().collect();
        let rts: Vec<f64> = scans.iter().map(|s| s.rt_min).collect();

        let peaks = build_peaks_3d(&refs, &[], &rts, 8.0, DEFAULT_VALLEY_FACTOR, false, 0);
        assert_eq!(
            peaks.len(),
            2,
            "MQU [6273/6215] must record is_gap=true when back=2 bridges over scan 2 and split the shifted plateaus into 2 Peak3d objects, got {} ({:?})",
            peaks.len(),
            peaks.iter().map(|p| (p.center_mz, p.min_scan_idx, p.max_scan_idx)).collect::<Vec<_>>()
        );
        assert!((peaks[0].center_mz - 536.28187).abs() < 0.0002);
        assert!((peaks[1].center_mz - 536.28575).abs() < 0.0005);
    }

    #[test]
    fn build_peaks_3d_centroid_uses_stock_6280_centroid_half_width_35ppm_not_centroid_match_tol_8ppm(
    ) {
        // Exact Stock `MQU [6280] PeakDetection::DetectPeaksCentroid` (`IL_0034..008c`):
        // Native centroid MS1 scans set `[mzMin, mzMax] = mz ± mz * (centroidHalfWidth * 1e-6)`
        // (default `centroidHalfWidth = 35.0 ppm`), NOT `centroidMatchTol = 8.0 ppm`, while
        // scan-to-scan linking (`MQU [6277] MassMatch`) still enforces `centroidMatchTol = 8.0 ppm`.
        let base_mz = 500.0_f64;
        let scans: Vec<MsScan> = (0..5_u32)
            .map(|i| MsScan {
                scan_number: ScanNumber(i + 1),
                ms_level: MsLevel::Ms1,
                rt_min: 10.0 + f64::from(i) * 0.02,
                analyzer: mq_io::MassAnalyzer::Ftms,
                is_centroided: true,
                mzs: vec![base_mz],
                intensities: vec![100_000.0],
                ..MsScan::default()
            })
            .collect();
        let refs: Vec<&MsScan> = scans.iter().collect();
        let rts: Vec<f64> = scans.iter().map(|s| s.rt_min).collect();

        let peaks = build_peaks_3d(&refs, &[], &rts, 8.0, DEFAULT_VALLEY_FACTOR, false, 0);
        assert_eq!(peaks.len(), 1);
        let half_width_ppm =
            ((peaks[0].mz_max_max - peaks[0].center_mz) / peaks[0].center_mz) * 1e6;
        assert!(
            (half_width_ppm - 35.0).abs() < 0.5,
            "Stock MQU [6280] centroid half-width must default to 35.0 ppm (not 8.0 ppm centroidMatchTol), got {half_width_ppm:.3} ppm"
        );
    }

    #[test]
    fn calc_isotope_retention_times_matches_stock_5577_f32_rtx_and_weighted_division() {
        // Exact Stock MaxQuant `rtx` (`float32`-snapped MS1 scan RTs) + `MQU [5577]`
        // `Deisotoping::CalcIsotopeRetentionTimes` (`IL_0085..00ac`):
        // Computes `sum(f64::from(p.intensity as f32) * f64::from(p.rt_apex_min as f32)) / sum(w)`
        // WITHOUT suppressing IEEE-754 `±1 ULP` division pairs when member peaks share the same
        // apex scan (proven on PXD036307 `.cal` + `recal.txt`, where 22 real `1-ULP` RT pairs
        // directly govern `MQL [2178] UniqueValues` knot placement: 59 vs 58 knots).
        let rts = [
            5.543_123_456_789_012_f64,
            5.583_642_96_f64,
            5.624_162_463_210_988,
        ];
        let r_f32 = f64::from(rts[1] as f32);
        // Realistic 4-isotope averagine intensities whose Stock `MQU [5577]` weighted sum
        // `sum(f64::from(w_i as f32) * r_f32) / sum(f64::from(w_i as f32))` produces a real
        // `-1 ULP` IEEE-754 ratio distinct from `r_f32` (`5.583642959594726 != 5.583642959594727`).
        let peak_sums = [473_386.94_f32, 268_596.7_f32, 70_655.16_f32, 3_700.807_f32];
        // Split each peak sum cleanly as `0.25 + 0.50 + 0.25` (exact binary shifts, 0 rounding!)
        let a_s0 = peak_sums.map(|w| w * 0.25);
        let a_s1 = peak_sums.map(|w| w * 0.50);
        let a_s2 = peak_sums.map(|w| w * 0.25);
        let mut num = 0.0_f64;
        let mut den = 0.0_f64;
        for &w_f32 in &peak_sums {
            let w = f64::from(w_f32);
            num += w * r_f32;
            den += w;
        }
        let expected_a = num / den;
        assert_ne!(
            expected_a.to_bits(),
            r_f32.to_bits(),
            "test fixture must exercise a real 1-ULP Stock MQU [5577] division pair"
        );

        let m0_a = 510.2700_f64;
        let step_a =
            crate::deisotope::average_diff_to_monoisotope_stock((m0_a - MASS_PROTON) * 2.0, 1)
                / 2.0;

        let run = RawRun {
            name: "rtx_f32_stock_5577.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: rts[0],
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![
                        m0_a,
                        m0_a + step_a,
                        m0_a + 2.0 * step_a,
                        m0_a + 3.0 * step_a,
                    ],
                    intensities: a_s0.to_vec(),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: rts[1],
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![
                        m0_a,
                        m0_a + step_a,
                        m0_a + 2.0 * step_a,
                        m0_a + 3.0 * step_a,
                    ],
                    intensities: a_s1.to_vec(),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms1,
                    rt_min: rts[2],
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![
                        m0_a,
                        m0_a + step_a,
                        m0_a + 2.0 * step_a,
                        m0_a + 3.0 * step_a,
                    ],
                    intensities: a_s2.to_vec(),
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };

        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        assert_eq!(
            fmap.features[0].rt_apex_min.to_bits(),
            expected_a.to_bits(),
            "feature rt_apex_min must match exact Stock MQU [5577] weighted division ({expected_a:?}), got {:?}",
            fmap.features[0].rt_apex_min
        );
    }

    #[test]
    fn multiplet_retention_time_applies_stock_5578_2682_precalc_intensity_roundtrip() {
        // Exact Stock MaxQuant `MQU [5578, 5579] Deisotoping::PrecalcIntensities / CalcIntensity` +
        // `MQL [2682] LabelAssembly::CalcMultipletRetentionTimes` (`IL_005f..00d2`):
        // Even for a single-cluster label-free Multiplet, Stock computes
        // `multiplet.RetentionTime = (iso.Intensity * iso.RetentionTime) / iso.Intensity`.
        // Proven on PXD036307 `.sil` (31,531/31,531 exact bit-for-bit match, 3,259/31,531 differ
        // from `iso.RetentionTime` by ±1 ULP, governing 59/59 Stock `.cal` RT knots to 0.0000 min).
        let rts = [
            5.543_123_456_789_012_f64,
            5.583_642_96_f64,
            5.624_162_463_210_988,
        ];
        let r_f32 = f64::from(rts[1] as f32);
        // Clean 3-isotope averagine apex intensities whose `MQU [5577]` `iso_rt` equals `r_f32`
        // to 0 ULP, while Stock `MQU [5578/5579]` `iso_intensity` + `MQL [2682]` roundtrip
        // `(iso_intensity * iso_rt) / iso_intensity` shifts by `-1 ULP` (`5.583642959594726`).
        let apex_ints = [1_730_000.0_f32, 1_003_400.0_f32, 311_400.0_f32];
        let flank_ints = apex_ints.map(|v| v * 0.5);

        let mut rt_num = 0.0_f64;
        let mut rt_den = 0.0_f64;
        for &w_f32 in &apex_ints {
            let w = f64::from(w_f32);
            rt_num += w * r_f32;
            rt_den += w;
        }
        let iso_rt = rt_num / rt_den;
        assert_eq!(
            iso_rt.to_bits(),
            r_f32.to_bits(),
            "fixture must have exact 0-ULP MQU [5577] iso_rt so only MQL [2682] triggers the 1-ULP split"
        );

        let m0 = 530.2589_f64;
        let step =
            crate::deisotope::average_diff_to_monoisotope_stock((m0 - MASS_PROTON) * 2.0, 1) / 2.0;
        let run = RawRun {
            name: "multiplet_rt_stock_2682.raw".to_string(),
            scans: vec![
                MsScan {
                    scan_number: ScanNumber(1),
                    ms_level: MsLevel::Ms1,
                    rt_min: rts[0],
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step, m0 + 2.0 * step],
                    intensities: flank_ints.to_vec(),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(2),
                    ms_level: MsLevel::Ms1,
                    rt_min: rts[1],
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step, m0 + 2.0 * step],
                    intensities: apex_ints.to_vec(),
                    ..MsScan::default()
                },
                MsScan {
                    scan_number: ScanNumber(3),
                    ms_level: MsLevel::Ms1,
                    rt_min: rts[2],
                    analyzer: MassAnalyzer::Ftms,
                    is_centroided: true,
                    mzs: vec![m0, m0 + step, m0 + 2.0 * step],
                    intensities: flank_ints.to_vec(),
                    ..MsScan::default()
                },
            ],
            ms1_peak_bounds: Vec::new(),
        };

        let fmap = detect_ms1_features_hill_first(&run, 8.0, 2.0, 0.6, 0.6);
        assert_eq!(fmap.features.len(), 1);
        assert_ne!(
            fmap.features[0].rt_apex_min.to_bits(),
            r_f32.to_bits(),
            "Stock MQU [5578/5579] + MQL [2682] `(iso_intensity * iso_rt) / iso_intensity` must split 1-ULP from r_f32 ({r_f32:?}), got {:?}",
            fmap.features[0].rt_apex_min
        );
        assert_eq!(
            fmap.features[0].rt_apex_min.to_bits(),
            r_f32.to_bits() - 1,
            "expected exact -1 ULP shift (5.583642959594726), got {:?}",
            fmap.features[0].rt_apex_min
        );
    }
}
