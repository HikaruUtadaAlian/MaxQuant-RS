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
}
