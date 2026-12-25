/// Checks whether an observed 4D-PASEF `1/K0` (`Vs/cm^2`) matches a reference `1/K0`
/// within relative percentage tolerance `tol_pct` (e.g. `1.5` for `±1.5%`).
#[inline]
pub fn match_4d_feature_im(obs_inv_k0: f64, ref_inv_k0: f64, tol_pct: f64) -> bool {
    if !(obs_inv_k0.is_finite()
        && ref_inv_k0.is_finite()
        && tol_pct.is_finite()
        && obs_inv_k0 > 0.0
        && ref_inv_k0 > 0.0
        && tol_pct >= 0.0)
    {
        return false;
    }
    let rel_pct = ((obs_inv_k0 - ref_inv_k0).abs() / ref_inv_k0) * 100.0;
    rel_pct <= tol_pct
}

/// Linear cross-run ion-mobility (`1/K0`) calibrator (`aligned = slope * obs + intercept`).
#[derive(Copy, Clone, Debug)]
pub struct LinearImCalibrator {
    pub slope: f64,
    pub intercept: f64,
}

impl Default for LinearImCalibrator {
    fn default() -> Self {
        Self {
            slope: 1.0,
            intercept: 0.0,
        }
    }
}

impl LinearImCalibrator {
    pub fn fit(pairs_obs_ref: &[(f64, f64)]) -> Self {
        if pairs_obs_ref.is_empty() {
            return Self::default();
        }
        if pairs_obs_ref.len() == 1 {
            return Self {
                slope: 1.0,
                intercept: pairs_obs_ref[0].1 - pairs_obs_ref[0].0,
            };
        }
        let n = pairs_obs_ref.len() as f64;
        let mut sx = 0.0_f64;
        let mut sy = 0.0_f64;
        for &(x, y) in pairs_obs_ref {
            sx += x;
            sy += y;
        }
        let mx = sx / n;
        let my = sy / n;
        let mut num = 0.0_f64;
        let mut den = 0.0_f64;
        for &(x, y) in pairs_obs_ref {
            let dx = x - mx;
            num += dx * (y - my);
            den += dx * dx;
        }
        if den <= 1e-12 {
            Self {
                slope: 1.0,
                intercept: my - mx,
            }
        } else {
            let slope = (num / den).clamp(0.5, 2.0);
            let intercept = my - slope * mx;
            Self { slope, intercept }
        }
    }

    #[inline]
    pub fn align(self, obs_inv_k0: f64) -> f64 {
        self.slope * obs_inv_k0 + self.intercept
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pasef_im_matching_and_linear_recalibration_align_systematic_1_k0_drift() {
        let pairs = [(0.80, 0.816), (1.00, 1.020), (1.20, 1.224)]; // +2% systematic drift
        let cal = LinearImCalibrator::fit(&pairs);
        let aligned = cal.align(1.10);
        assert!((aligned - 1.122).abs() < 1e-4);
        assert!(match_4d_feature_im(aligned, 1.122, 1.0));
        assert!(!match_4d_feature_im(0.95, 1.122, 1.0));
    }
}
