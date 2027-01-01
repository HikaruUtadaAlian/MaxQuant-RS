use mq_core::ScanNumber;

/// Mass spectrometry scan stage.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum MsLevel {
    #[default]
    Ms1,
    Ms2,
    Ms3,
}

/// Mass analyzer family used for tolerance and scoring dispatch.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum MassAnalyzer {
    Ftms,
    Itms,
    Tof,
    #[default]
    Unknown,
}

/// Ion fragmentation / activation method.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub enum FragMethod {
    Hcd,
    Cid,
    Etd,
    #[default]
    Unknown,
}

/// Single centroided mass spectrum scan in memory.
#[derive(Clone, Debug, PartialEq)]
pub struct MsScan {
    pub scan_number: ScanNumber,
    pub ms_level: MsLevel,
    pub rt_min: f64,
    pub analyzer: MassAnalyzer,
    pub frag: FragMethod,
    pub is_centroided: bool,
    pub precursor_mz: Option<f64>,
    pub isolation_target_mz: Option<f64>,
    pub precursor_charge: Option<u8>,
    pub precursor_intensity: f64,
    pub isolation_window: Option<(f64, f64)>,
    pub inv_k0: Option<f64>,
    pub mzs: Vec<f64>,
    pub intensities: Vec<f32>,
}

impl Default for MsScan {
    fn default() -> Self {
        Self {
            scan_number: ScanNumber(1),
            ms_level: MsLevel::Ms1,
            rt_min: 0.0,
            analyzer: MassAnalyzer::Unknown,
            frag: FragMethod::Unknown,
            is_centroided: true,
            precursor_mz: None,
            isolation_target_mz: None,
            precursor_charge: None,
            precursor_intensity: 0.0,
            isolation_window: None,
            inv_k0: None,
            mzs: Vec::new(),
            intensities: Vec::new(),
        }
    }
}

/// In-memory collection of scans belonging to a single LC-MS(/MS) acquisition run.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RawRun {
    pub name: String,
    pub scans: Vec<MsScan>,
    /// Per-scan Stock `DetectPeaksSimple` profile peak-base bounds `(mz_mins, mz_maxs)`
    /// parallel to `scans` (empty outer vec when no profile MS1 scans were detected).
    pub ms1_peak_bounds: Vec<(Vec<f64>, Vec<f64>)>,
}

impl RawRun {
    /// Returns the profile-derived `(mz_mins, mz_maxs)` peak-base arrays for `scan_idx`
    /// when present and length-matched to `self.scans[scan_idx].mzs`.
    pub fn scan_peak_bounds(&self, scan_idx: usize) -> Option<(&[f64], &[f64])> {
        let scan = self.scans.get(scan_idx)?;
        let (mins, maxs) = self.ms1_peak_bounds.get(scan_idx)?;
        if !mins.is_empty() && mins.len() == scan.mzs.len() && maxs.len() == scan.mzs.len() {
            Some((mins.as_slice(), maxs.as_slice()))
        } else {
            None
        }
    }
}

/// Output of Stock MaxQuant `MQU [6281] PeakDetection::DetectPeaksSimple` +
/// `MQU [6285] PeakDetection::CalcCenterMass` on a profile MS1 spectrum.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ProfilePeakDetection {
    pub mzs: Vec<f64>,
    pub mz_mins: Vec<f64>,
    pub mz_maxs: Vec<f64>,
    pub intensities: Vec<f32>,
}

/// Exact Stock MaxQuant `MQU [6285] PeakDetection::CalcCenterMass`:
/// - `min_ind == max_ind` -> `masses[max_ind]`
/// - `min_ind == center_ind` or `max_ind == center_ind` -> 2-point intensity-weighted mean
/// - Otherwise: up to 5-point (`[max(min_ind, center_ind-2)..=min(max_ind, center_ind+2)]`)
///   unweighted quadratic least-squares fit of `ln(intensity)` vs `(mz - masses[center_ind])`,
///   returning `masses[center_ind] - 0.5 * b / a`.
#[inline]
fn calc_center_mass_mq(
    min_ind: usize,
    center_ind: usize,
    max_ind: usize,
    masses: &[f64],
    ints: &[f32],
) -> f64 {
    if min_ind == max_ind {
        return masses[max_ind];
    }
    if min_ind == center_ind || max_ind == center_ind {
        let (m1, m2, y1, y2) = if min_ind == center_ind {
            (
                masses[center_ind],
                masses[center_ind + 1],
                f64::from(ints[center_ind]),
                f64::from(ints[center_ind + 1]),
            )
        } else {
            (
                masses[center_ind - 1],
                masses[center_ind],
                f64::from(ints[center_ind - 1]),
                f64::from(ints[center_ind]),
            )
        };
        return (m1 * y1 + m2 * y2) / (y1 + y2);
    }

    let lo = center_ind.saturating_sub(2).max(min_ind);
    let hi = (center_ind + 2).min(max_ind);
    let count = hi - lo + 1;

    let mut s0 = 0.0_f64;
    let mut s1 = 0.0_f64;
    let mut s2 = 0.0_f64;
    let mut s3 = 0.0_f64;
    let mut s4 = 0.0_f64;
    let mut sy = 0.0_f64;
    let mut sxy = 0.0_f64;
    let mut sx2y = 0.0_f64;
    let center_mz = masses[center_ind];

    for k in 0..count {
        let idx = lo + k;
        let dx = masses[idx] - center_mz;
        let dx2 = dx * dx;
        let log_y = f64::from(ints[idx]).ln();
        s0 += 1.0;
        s1 += dx;
        s2 += dx2;
        s3 += dx2 * dx;
        s4 += dx2 * dx2;
        sy += log_y;
        sxy += log_y * dx;
        sx2y += log_y * dx2;
    }

    let c10 = s2 * s3 - s4 * s1;
    let c20 = s1 * s3 - s2 * s2;
    let c11 = s4 * s0 - s2 * s2;
    let c12 = s1 * s2 - s0 * s3;
    let c22 = s0 * s2 - s1 * s1;

    let b_num = c10 * sy + c11 * sxy + c12 * sx2y;
    let a_num = c20 * sy + c12 * sxy + c22 * sx2y;
    center_mz - (b_num / a_num) * 0.5
}

/// Exact Stock MaxQuant `MQU [6281] PeakDetection::DetectPeaksSimple` on a profile MS1 spectrum.
///
/// Finds 4-point local maxima (`y2 > 0 && ((y2 > y1 && y2 > y3) || (y2 > y0 && y2 == y1 && y2 > y3))`),
/// walks monotonically downward to footpoints `[min_ind, max_ind]`, rejects spikes with
/// `max_ind - min_ind <= 2`, trims outer footpoints, sums interior `f32` intensities, computes
/// the 5-point log-quadratic centroid via [`calc_center_mass_mq`], and preserves exact profile
/// peak-base bounds `[mz_min, mz_max]`.
pub fn detect_peaks_simple_mq(
    mzs: &[f64],
    intensities: &[f32],
    intensity_threshold: f64,
) -> ProfilePeakDetection {
    let n = mzs.len().min(intensities.len());
    if n <= 4 {
        return ProfilePeakDetection::default();
    }

    let is_sorted = mzs[..n].windows(2).all(|w| w[0] <= w[1]);
    if !is_sorted {
        let mut pairs: Vec<(f64, f32)> = mzs[..n]
            .iter()
            .copied()
            .zip(intensities[..n].iter().copied())
            .filter(|(m, y)| m.is_finite() && y.is_finite())
            .collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let sm: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let si: Vec<f32> = pairs.iter().map(|p| p.1).collect();
        return detect_peaks_simple_mq_sorted(&sm, &si, intensity_threshold);
    }

    detect_peaks_simple_mq_sorted(&mzs[..n], &intensities[..n], intensity_threshold)
}

fn detect_peaks_simple_mq_sorted(
    masses: &[f64],
    ints: &[f32],
    intensity_threshold: f64,
) -> ProfilePeakDetection {
    let n = masses.len().min(ints.len());
    if n <= 4 {
        return ProfilePeakDetection::default();
    }

    let mut out_mzs = Vec::with_capacity(n / 4);
    let mut out_mins = Vec::with_capacity(n / 4);
    let mut out_maxs = Vec::with_capacity(n / 4);
    let mut out_ints = Vec::with_capacity(n / 4);

    let mut y0 = f64::from(ints[0]);
    let mut y1 = f64::from(ints[1]);
    let mut y2 = f64::from(ints[2]);
    let mut y3 = f64::from(ints[3]);

    for i in 2..(n - 2) {
        let is_max = y2 > 0.0 && ((y2 > y1 && y2 > y3) || (y2 > y0 && y2 == y1 && y2 > y3));
        if is_max {
            let mut min_ind = i;
            while min_ind > 0 && ints[min_ind - 1] != 0.0 && ints[min_ind - 1] < ints[min_ind] {
                min_ind -= 1;
            }
            let mut max_ind = i;
            while max_ind < n - 1 && ints[max_ind + 1] != 0.0 && ints[max_ind + 1] < ints[max_ind] {
                max_ind += 1;
            }
            if max_ind - min_ind > 2 {
                if max_ind > i && min_ind < i {
                    max_ind -= 1;
                    min_ind += 1;
                } else if max_ind > i {
                    max_ind = i + 1;
                } else if min_ind < i {
                    min_ind = i - 1;
                }

                let mut sum: f32 = 0.0;
                for &v in &ints[min_ind..=max_ind] {
                    sum += v;
                }
                let mut centroid = calc_center_mass_mq(min_ind, i, max_ind, masses, ints);
                if !centroid.is_nan() && !f64::from(sum).is_nan() {
                    let mz_min = if min_ind > 0 {
                        0.5 * (masses[min_ind] + masses[min_ind - 1])
                    } else {
                        1.5 * masses[0] - 0.5 * masses[1]
                    };
                    let mz_max = if max_ind < n - 1 {
                        0.5 * (masses[max_ind] + masses[max_ind + 1])
                    } else {
                        1.5 * masses[max_ind] - 0.5 * masses[max_ind - 1]
                    };
                    if centroid < mz_min || centroid > mz_max {
                        centroid = 0.5 * (mz_min + mz_max);
                        sum = 0.0;
                    }
                    if f64::from(sum) > intensity_threshold {
                        out_mzs.push(centroid);
                        out_mins.push(mz_min);
                        out_maxs.push(mz_max);
                        out_ints.push(sum);
                    }
                }
            }
        }
        y0 = y1;
        y1 = y2;
        y2 = y3;
        y3 = f64::from(ints[i + 2]);
    }

    ProfilePeakDetection {
        mzs: out_mzs,
        mz_mins: out_mins,
        mz_maxs: out_maxs,
        intensities: out_ints,
    }
}

/// Centroids profile-mode `(m/z, intensity)` samples using 3-point parabolic vertex interpolation
/// around local maxima.
///
/// For local maxima `i` where `intensities[i] > 0.0`, `intensities[i] >= intensities[i - 1]`,
/// and `intensities[i] > intensities[i + 1]` (plus boundary maxima), computes
/// `delta = 0.5 * (yl - yr) / (yl - 2.0 * yc + yr)` clamped to `[-0.5, 0.5]` when `i > 0`,
/// `i + 1 < len`, and both adjacent `m/z` spacings are within `(0.0, 0.1]` Da; otherwise retains
/// `mzs[i]`.
pub fn centroid_profile_peaks(mzs: &[f64], intensities: &[f32]) -> (Vec<f64>, Vec<f32>) {
    let len = mzs.len().min(intensities.len());
    if len == 0 {
        return (Vec::new(), Vec::new());
    }

    // Ensure ascending m/z order if the caller passed unsorted samples.
    let is_sorted = mzs[..len].windows(2).all(|w| w[0] <= w[1]);
    if !is_sorted {
        let mut pairs: Vec<(f64, f32)> = mzs[..len]
            .iter()
            .copied()
            .zip(intensities[..len].iter().copied())
            .filter(|(m, y)| m.is_finite() && y.is_finite())
            .collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let sorted_mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let sorted_ints: Vec<f32> = pairs.iter().map(|p| p.1).collect();
        return centroid_sorted_profile(&sorted_mzs, &sorted_ints);
    }

    centroid_sorted_profile(&mzs[..len], &intensities[..len])
}

fn centroid_sorted_profile(mzs: &[f64], intensities: &[f32]) -> (Vec<f64>, Vec<f32>) {
    let len = mzs.len();
    if len == 1 {
        if intensities[0] > 0.0 && intensities[0].is_finite() && mzs[0].is_finite() {
            return (vec![mzs[0]], vec![intensities[0]]);
        }
        return (Vec::new(), Vec::new());
    }

    let mut out_mzs = Vec::new();
    let mut out_ints = Vec::new();

    for i in 0..len {
        let yc_f32 = intensities[i];
        let mz_c = mzs[i];
        if !(yc_f32 > 0.0 && yc_f32.is_finite() && mz_c.is_finite()) {
            continue;
        }

        let step_l = if i > 0 {
            mz_c - mzs[i - 1]
        } else {
            f64::INFINITY
        };
        let step_r = if i + 1 < len {
            mzs[i + 1] - mz_c
        } else {
            f64::INFINITY
        };
        let left_adj = (0.0..=0.1).contains(&step_l) && step_l > 0.0;
        let right_adj = (0.0..=0.1).contains(&step_r) && step_r > 0.0;

        let eff_left = if left_adj { intensities[i - 1] } else { 0.0 };
        let eff_right = if right_adj { intensities[i + 1] } else { 0.0 };

        if !(yc_f32 >= eff_left && yc_f32 > eff_right) {
            continue;
        }

        let centroid_mz = if left_adj && right_adj {
            let yl = f64::from(intensities[i - 1].max(0.0));
            let yc = f64::from(yc_f32);
            let yr = f64::from(intensities[i + 1].max(0.0));
            let denom = yl - 2.0 * yc + yr;
            if denom.abs() > 1e-12 && denom.is_finite() {
                let delta = (0.5 * (yl - yr) / denom).clamp(-0.5, 0.5);
                let step = if delta < 0.0 { step_l } else { step_r };
                mz_c + delta * step
            } else {
                mz_c
            }
        } else {
            mz_c
        };

        out_mzs.push(centroid_mz);
        out_ints.push(yc_f32);
    }

    (out_mzs, out_ints)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn centroid_profile_peaks_interpolates_synthetic_gaussian_profiles_to_sub_ppm() {
        let mu1 = 500.0234_f64;
        let sigma1 = 0.015_f64;
        let amp1 = 10_000.0_f64;

        let mu2 = 750.5168_f64;
        let sigma2 = 0.018_f64;
        let amp2 = 25_000.0_f64;

        let mut mzs = Vec::new();
        let mut intensities = Vec::new();

        // Peak 1 sampled on 0.01 Da grid [499.96 ..= 500.08] with zero flanks
        for k in -6..=6_i32 {
            let mz = 500.02 + f64::from(k) * 0.01;
            let y = if k.abs() == 6 {
                0.0
            } else {
                let z = (mz - mu1) / sigma1;
                (amp1 * (-0.5 * z * z).exp()) as f32
            };
            mzs.push(mz);
            intensities.push(y);
        }

        // Peak 2 sampled on 0.01 Da grid [750.45 ..= 750.58] with zero flanks
        for k in -7..=6_i32 {
            let mz = 750.52 + f64::from(k) * 0.01;
            let y = if k == -7 || k == 6 {
                0.0
            } else {
                let z = (mz - mu2) / sigma2;
                (amp2 * (-0.5 * z * z).exp()) as f32
            };
            mzs.push(mz);
            intensities.push(y);
        }

        let (c_mzs, c_ints) = centroid_profile_peaks(&mzs, &intensities);
        assert_eq!(c_mzs.len(), 2);
        assert_eq!(c_ints.len(), 2);

        // Discrete grid points are 0.0034 Da and 0.0032 Da off; parabolic vertex must be < 0.0004 Da!
        assert!(
            (c_mzs[0] - mu1).abs() < 4e-4,
            "expected ~{mu1}, got {}",
            c_mzs[0]
        );
        assert!(
            (c_mzs[1] - mu2).abs() < 4e-4,
            "expected ~{mu2}, got {}",
            c_mzs[1]
        );
        assert!(c_ints[0] > 9_500.0 && c_ints[1] > 24_000.0);
    }

    #[test]
    fn centroid_profile_peaks_handles_plateaus_boundaries_and_sparse_centroids() {
        // 1. Symmetric 2-point flat-top plateau at 200.01 and 200.02 -> single centroid at 200.015
        let mzs_plateau = [200.00, 200.01, 200.02, 200.03];
        let ints_plateau = [50.0_f32, 100.0, 100.0, 50.0];
        let (cm, ci) = centroid_profile_peaks(&mzs_plateau, &ints_plateau);
        assert_eq!(cm.len(), 1);
        assert!((cm[0] - 200.015).abs() < 1e-12);
        assert_eq!(ci[0], 100.0);

        // 2. Boundary peaks (index 0 and len-1) + wide-spaced (> 0.1 Da) spikes preserved identically
        let mzs_sparse = [100.0, 100.01, 300.5, 450.25, 600.0, 600.01];
        let ints_sparse = [80.0_f32, 10.0, 500.0, 250.0, 20.0, 90.0];
        let (cm2, ci2) = centroid_profile_peaks(&mzs_sparse, &ints_sparse);
        assert_eq!(cm2, vec![100.0, 300.5, 450.25, 600.01]);
        assert_eq!(ci2, vec![80.0, 500.0, 250.0, 90.0]);

        // 3. Empty and all-zero inputs
        assert_eq!(centroid_profile_peaks(&[], &[]), (vec![], vec![]));
        assert_eq!(
            centroid_profile_peaks(&[100.0, 101.0], &[0.0, 0.0]),
            (vec![], vec![])
        );
    }

    #[test]
    fn detect_peaks_simple_mq_matches_stock_log_quadratic_summed_intensity_and_base_bounds() {
        // Synthetic Orbitrap profile peak: exact Gaussian sampled on 0.003 Da grid with zero flanks.
        let mu = 500.2536_f64;
        let sigma = 0.008_f64;
        let amp = 100_000.0_f64;
        let mut mzs = Vec::new();
        let mut ints = Vec::new();
        for k in -5..=5_i32 {
            let mz = 500.253 + f64::from(k) * 0.003;
            let y = if k.abs() == 5 {
                0.0_f32
            } else {
                let z = (mz - mu) / sigma;
                (amp * (-0.5 * z * z).exp()) as f32
            };
            mzs.push(mz);
            ints.push(y);
        }

        // Append a narrow 3-point noise spike (span = max_ind - min_ind = 2 <= 2) that Stock rejects,
        // and a 6-point flat-top plateau peak (y0 < y1 == y2 > y3) that Stock accepts.
        let spike_mzs = [510.000, 510.003, 510.006, 510.009, 510.012];
        let spike_ints = [0.0_f32, 10.0, 500.0, 10.0, 0.0];
        mzs.extend_from_slice(&spike_mzs);
        ints.extend_from_slice(&spike_ints);

        let flat_mzs = [
            520.000, 520.003, 520.006, 520.009, 520.012, 520.015, 520.018, 520.021, 520.024,
        ];
        let flat_ints = [
            0.0_f32, 100.0, 1000.0, 5000.0, 5000.0, 1000.0, 100.0, 10.0, 0.0,
        ];
        mzs.extend_from_slice(&flat_mzs);
        ints.extend_from_slice(&flat_ints);

        let out = detect_peaks_simple_mq(&mzs, &ints, 0.0);
        assert_eq!(
            out.mzs.len(),
            2,
            "Gaussian + flat-top accepted; 3-pt spike rejected"
        );
        assert_eq!(out.mz_mins.len(), 2);
        assert_eq!(out.mz_maxs.len(), 2);
        assert_eq!(out.intensities.len(), 2);

        // 5-pt log-quadratic fit on an exact Gaussian recovers mu to < 1e-6 Da (< 0.002 ppm)
        assert!(
            (out.mzs[0] - mu).abs() < 1e-6,
            "expected log-quadratic centroid ~{mu}, got {}",
            out.mzs[0]
        );
        // Stock trims 1 point off each flank of [1..=9] -> sums indices [2..=8]
        let expected_sum: f32 = ints[2..=8].iter().copied().fold(0.0_f32, |a, b| a + b);
        assert!(
            (out.intensities[0] - expected_sum).abs() < 1e-2,
            "expected summed profile intensity {expected_sum}, got {}",
            out.intensities[0]
        );
        let expected_min = 0.5 * (mzs[2] + mzs[1]);
        let expected_max = 0.5 * (mzs[8] + mzs[9]);
        assert!((out.mz_mins[0] - expected_min).abs() < 1e-12);
        assert!((out.mz_maxs[0] - expected_max).abs() < 1e-12);

        // Stock MQU [6281]+[6285] on flat-top peak: strict left walk stops at i (520.012),
        // right walk reaches +3 -> trimmed to [i, i+1] -> 2-point weighted average of i & i+1
        let expected_flat = (520.012 * 5000.0 + 520.015 * 1000.0) / 6000.0;
        assert!(
            (out.mzs[1] - expected_flat).abs() < 1e-12,
            "flat-top centroid expected {expected_flat}, got {}",
            out.mzs[1]
        );
    }
}
