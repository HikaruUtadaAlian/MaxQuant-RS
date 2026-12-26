use mq_core::chem::mz_to_neutral_mass;

const MIN_POINTS_FOR_2D_SPLINE: usize = 15;
const MAX_CLAMP_PPM: f64 = 25.0;
const BACKFIT_ITERATIONS: usize = 3;
const HUBER_IRLS_ITERATIONS: usize = 3;

/// High-confidence First-Search PSM calibration point (`ppm_err = (obs_mz - theo_mz) / theo_mz * 1e6`).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct CalPoint {
    pub obs_mz: f64,
    pub theo_mz: f64,
    pub rt_min: f64,
    pub weight: f64,
}

impl CalPoint {
    /// Raw relative precursor mass error in parts-per-million (`ppm`).
    #[inline]
    pub fn ppm_error(&self) -> f64 {
        ((self.obs_mz - self.theo_mz) / self.theo_mz) * 1e6
    }
}

/// Additive 2D nonlinear `(m/z, RT)` systematic precursor mass recalibrator
/// (`ppm_hat(mz, rt) = median_global + f_rt(rt) + f_mz(mz)`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MassRecalibrator {
    pub median_global: f64,
    pub rt_knots: Vec<(f64, f64)>,
    pub mz_knots: Vec<(f64, f64)>,
}

#[derive(Copy, Clone)]
struct CleanSample {
    mz: f64,
    rt: f64,
    ppm: f64,
    weight: f64,
}

impl MassRecalibrator {
    /// Identity recalibrator (`0.0 ppm` shift everywhere).
    pub const fn identity() -> Self {
        Self {
            median_global: 0.0,
            rt_knots: Vec::new(),
            mz_knots: Vec::new(),
        }
    }

    /// Fits an additive 2D smooth calibration model from First-Search target PSMs.
    ///
    /// When fewer than `15` valid points are supplied, falls back gracefully to the weighted
    /// median constant `ppm` offset (`0.0` if empty).
    pub fn fit(points: &[CalPoint]) -> Self {
        if points.is_empty() {
            return Self::identity();
        }

        let mut samples = Vec::with_capacity(points.len());
        for p in points {
            if !(p.obs_mz.is_finite()
                && p.obs_mz > 0.0
                && p.theo_mz.is_finite()
                && p.theo_mz > 0.0
                && p.rt_min.is_finite()
                && p.weight.is_finite()
                && p.weight > 0.0)
            {
                continue;
            }
            let raw_ppm = p.ppm_error();
            if !raw_ppm.is_finite() {
                continue;
            }
            let clamped_ppm = raw_ppm.clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM);
            let eff_weight = if raw_ppm.abs() > MAX_CLAMP_PPM {
                p.weight * 0.1
            } else {
                p.weight
            };
            samples.push(CleanSample {
                mz: p.obs_mz,
                rt: p.rt_min,
                ppm: clamped_ppm,
                weight: eff_weight,
            });
        }

        if samples.is_empty() {
            return Self::identity();
        }

        if points.len() < MIN_POINTS_FOR_2D_SPLINE || samples.len() < MIN_POINTS_FOR_2D_SPLINE {
            let pairs: Vec<(f64, f64)> = samples.iter().map(|s| (s.ppm, s.weight)).collect();
            let med = weighted_median(&pairs).clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM);
            return Self {
                median_global: med,
                rt_knots: Vec::new(),
                mz_knots: Vec::new(),
            };
        }

        let n = samples.len();
        let rts: Vec<f64> = samples.iter().map(|s| s.rt).collect();
        let mzs: Vec<f64> = samples.iter().map(|s| s.mz).collect();
        let ppms: Vec<f64> = samples.iter().map(|s| s.ppm).collect();
        let weights: Vec<f64> = samples.iter().map(|s| s.weight).collect();

        let n_rt_knots = (n / 6).clamp(4, 16);
        let n_mz_knots = (n / 8).clamp(4, 12);

        let rt_xs = build_quantile_knot_abscissas(&rts, n_rt_knots);
        let mz_xs = build_quantile_knot_abscissas(&mzs, n_mz_knots);

        let init_pairs: Vec<(f64, f64)> =
            ppms.iter().copied().zip(weights.iter().copied()).collect();
        let mut median_global = weighted_median(&init_pairs);
        let mut rt_knots: Vec<(f64, f64)> = Vec::new();
        let mut mz_knots: Vec<(f64, f64)> = Vec::new();
        let mut residuals = vec![0.0_f64; n];
        let mut center_pairs = Vec::with_capacity(n);

        for _ in 0..BACKFIT_ITERATIONS {
            if rt_xs.len() >= 2 {
                for i in 0..n {
                    residuals[i] =
                        ppms[i] - median_global - interp_piecewise_linear(&mz_knots, mzs[i]);
                }
                rt_knots = fit_robust_1d_knots(&rts, &residuals, &weights, &rt_xs);

                center_pairs.clear();
                for i in 0..n {
                    center_pairs.push((interp_piecewise_linear(&rt_knots, rts[i]), weights[i]));
                }
                let shift = weighted_median(&center_pairs);
                for knot in &mut rt_knots {
                    knot.1 -= shift;
                }
                median_global += shift;
            }

            if mz_xs.len() >= 2 {
                for i in 0..n {
                    residuals[i] =
                        ppms[i] - median_global - interp_piecewise_linear(&rt_knots, rts[i]);
                }
                mz_knots = fit_robust_1d_knots(&mzs, &residuals, &weights, &mz_xs);

                center_pairs.clear();
                for i in 0..n {
                    center_pairs.push((interp_piecewise_linear(&mz_knots, mzs[i]), weights[i]));
                }
                let shift = weighted_median(&center_pairs);
                for knot in &mut mz_knots {
                    knot.1 -= shift;
                }
                median_global += shift;
            }
        }

        // Final global intercept recentering on total additive residuals
        center_pairs.clear();
        for i in 0..n {
            let pred = median_global
                + interp_piecewise_linear(&rt_knots, rts[i])
                + interp_piecewise_linear(&mz_knots, mzs[i]);
            center_pairs.push((ppms[i] - pred, weights[i]));
        }
        median_global =
            (median_global + weighted_median(&center_pairs)).clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM);

        Self {
            median_global,
            rt_knots,
            mz_knots,
        }
    }

    /// Predicts systematic `ppm` drift at `(obs_mz, rt_min)`, clamped to `[-25.0, 25.0]`.
    pub fn predict_ppm(&self, obs_mz: f64, rt_min: f64) -> f64 {
        let rt_term = interp_piecewise_linear(&self.rt_knots, rt_min);
        let mz_term = interp_piecewise_linear(&self.mz_knots, obs_mz);
        (self.median_global + rt_term + mz_term).clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM)
    }

    /// Subtracts predicted systematic `ppm` drift from `obs_mz`:
    /// `obs_mz / (1.0 + self.predict_ppm(obs_mz, rt_min) * 1e-6)`.
    #[inline]
    pub fn recalibrate_mz(&self, obs_mz: f64, rt_min: f64) -> f64 {
        obs_mz / (1.0 + self.predict_ppm(obs_mz, rt_min) * 1e-6)
    }

    /// Recalibrates `obs_mz` at `(rt_min, charge)` and returns the recalibrated neutral mass (Da).
    #[inline]
    pub fn recalibrate_precursor_mass(&self, obs_mz: f64, rt_min: f64, charge: u8) -> f64 {
        mz_to_neutral_mass(self.recalibrate_mz(obs_mz, rt_min), charge)
    }

    /// Computes `(median_abs_ppm_before, median_abs_ppm_after)` over `points`.
    pub fn median_abs_ppm_before_after(&self, points: &[CalPoint]) -> (f64, f64) {
        let mut before = Vec::with_capacity(points.len());
        let mut after = Vec::with_capacity(points.len());

        for p in points {
            if !(p.obs_mz.is_finite()
                && p.obs_mz > 0.0
                && p.theo_mz.is_finite()
                && p.theo_mz > 0.0
                && p.rt_min.is_finite())
            {
                continue;
            }
            let b = p.ppm_error().abs();
            let recal_mz = self.recalibrate_mz(p.obs_mz, p.rt_min);
            let a = (((recal_mz - p.theo_mz) / p.theo_mz) * 1e6).abs();
            if b.is_finite() && a.is_finite() {
                before.push(b);
                after.push(a);
            }
        }

        (
            unweighted_median(&mut before),
            unweighted_median(&mut after),
        )
    }
}

/// Computes Cox & Mann 2008 (`doMassFiltering`) post-calibration MAD-derived precursor `ppm` window
/// (`4.2 * 1.4826 * median(|ppm|)` clamped to `[2.2, default_max_ppm]`), falling back to `default_max_ppm`
/// when `< 40` high-confidence anchor peptides are available.
pub fn adaptive_calibrated_ppm_cutoff(anchor_abs_ppms: &[f64], default_max_ppm: f64) -> f64 {
    if anchor_abs_ppms.len() < 40 || default_max_ppm <= 2.2 {
        return default_max_ppm;
    }
    let mut clean: Vec<f64> = anchor_abs_ppms
        .iter()
        .copied()
        .filter(|v| v.is_finite() && *v >= 0.0)
        .collect();
    if clean.len() < 40 {
        return default_max_ppm;
    }
    let med = unweighted_median(&mut clean);
    let sigma = 1.4826 * med;
    (4.2 * sigma).clamp(2.2, default_max_ppm)
}

fn build_quantile_knot_abscissas(values: &[f64], target_knots: usize) -> Vec<f64> {
    if values.len() < 2 || target_knots < 2 {
        return Vec::new();
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);

    let min_v = sorted[0];
    let max_v = sorted[sorted.len() - 1];
    if max_v - min_v <= 1e-9 {
        return Vec::new();
    }

    let mut knots = Vec::with_capacity(target_knots);
    let last_idx = (sorted.len() - 1) as f64;
    let denom = (target_knots - 1) as f64;

    for k in 0..target_knots {
        let pos = (k as f64) * last_idx / denom;
        let lo = (pos.floor() as usize).min(sorted.len() - 1);
        let hi = (lo + 1).min(sorted.len() - 1);
        let frac = pos - (lo as f64);
        let x = sorted[lo] + frac * (sorted[hi] - sorted[lo]);
        if knots
            .last()
            .is_none_or(|&prev: &f64| (x - prev).abs() > 1e-9)
        {
            knots.push(x);
        }
    }

    if knots.len() < 2 {
        Vec::new()
    } else {
        knots
    }
}

fn fit_robust_1d_knots(
    xs: &[f64],
    ys: &[f64],
    weights: &[f64],
    knot_xs: &[f64],
) -> Vec<(f64, f64)> {
    let n = xs.len();
    if n < 2 || knot_xs.len() < 2 {
        return Vec::new();
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| xs[a].total_cmp(&xs[b]));

    // Global robust residual scale (MAD) for Huber M-estimation
    let y_pairs: Vec<(f64, f64)> = ys.iter().copied().zip(weights.iter().copied()).collect();
    let y_med = weighted_median(&y_pairs);
    let abs_dev_pairs: Vec<(f64, f64)> = ys
        .iter()
        .copied()
        .zip(weights.iter().copied())
        .map(|(y, w)| ((y - y_med).abs(), w))
        .collect();
    let mad_sigma = (1.4826 * weighted_median(&abs_dev_pairs)).max(0.15);
    let huber_c = 1.345 * mad_sigma;

    let k_nn = ((n * 2) / knot_xs.len()).clamp(7, n);

    let mut out = Vec::with_capacity(knot_xs.len());
    let mut local_pairs = Vec::with_capacity(k_nn);
    let mut win_indices = Vec::with_capacity(k_nn);
    let mut kern_weights = Vec::with_capacity(k_nn);

    for &xk in knot_xs {
        // Locate k_nn nearest sorted neighbors around xk
        let center = order.partition_point(|&idx| xs[idx] < xk);
        let mut left = center;
        let mut right = center;
        while right - left < k_nn {
            if left == 0 {
                right += 1;
            } else if right >= n {
                left -= 1;
            } else {
                let dl = (xk - xs[order[left - 1]]).abs();
                let dr = (xs[order[right]] - xk).abs();
                if dl <= dr {
                    left -= 1;
                } else {
                    right += 1;
                }
            }
        }

        let bandwidth = (xk - xs[order[left]])
            .abs()
            .max((xs[order[right - 1]] - xk).abs())
            .max(1e-6);

        win_indices.clear();
        kern_weights.clear();
        local_pairs.clear();

        for &idx in &order[left..right] {
            let u = ((xs[idx] - xk).abs() / (bandwidth * 1.001)).min(1.0);
            let one_minus_u3 = 1.0 - u * u * u;
            let tricube = one_minus_u3 * one_minus_u3 * one_minus_u3;
            let wk = weights[idx] * tricube.max(1e-4);
            win_indices.push(idx);
            kern_weights.push(wk);
            local_pairs.push((ys[idx], wk));
        }

        // High-breakdown weighted-median initial intercept before Huber local-linear IRLS
        let mut a = weighted_median(&local_pairs);
        let mut b = 0.0_f64;

        for _ in 0..HUBER_IRLS_ITERATIONS {
            let mut sw = 0.0_f64;
            let mut swx = 0.0_f64;
            let mut swxx = 0.0_f64;
            let mut swy = 0.0_f64;
            let mut swxy = 0.0_f64;

            for (j, &idx) in win_indices.iter().enumerate() {
                let dx = xs[idx] - xk;
                let y = ys[idx];
                let r = (y - (a + b * dx)).abs();
                let w_huber = if r <= huber_c { 1.0 } else { huber_c / r };
                let w = kern_weights[j] * w_huber;

                sw += w;
                swx += w * dx;
                swxx += w * dx * dx;
                swy += w * y;
                swxy += w * dx * y;
            }

            let det = sw * swxx - swx * swx;
            if sw > 1e-12 && det > 1e-12 * sw * sw {
                a = (swxx * swy - swx * swxy) / det;
                b = (sw * swxy - swx * swy) / det;
            } else if sw > 1e-12 {
                a = swy / sw;
                b = 0.0;
            }
        }

        out.push((xk, a.clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM)));
    }

    out
}

#[inline]
fn interp_piecewise_linear(knots: &[(f64, f64)], x: f64) -> f64 {
    if knots.is_empty() || !x.is_finite() {
        return 0.0;
    }
    if x <= knots[0].0 {
        return knots[0].1;
    }
    let last = knots.len() - 1;
    if x >= knots[last].0 {
        return knots[last].1;
    }
    let hi = knots.partition_point(|&(kx, _)| kx < x);
    if hi == 0 {
        return knots[0].1;
    }
    let (x0, y0) = knots[hi - 1];
    let (x1, y1) = knots[hi];
    let span = x1 - x0;
    if span <= 1e-12 {
        y0
    } else {
        y0 + ((x - x0) / span) * (y1 - y0)
    }
}

fn weighted_median(pairs: &[(f64, f64)]) -> f64 {
    let mut clean: Vec<(f64, f64)> = pairs
        .iter()
        .copied()
        .filter(|(v, w)| v.is_finite() && w.is_finite() && *w > 0.0)
        .collect();
    if clean.is_empty() {
        return 0.0;
    }
    clean.sort_by(|a, b| a.0.total_cmp(&b.0));

    let total_w: f64 = clean.iter().map(|p| p.1).sum();
    if total_w <= 0.0 {
        return clean[clean.len() / 2].0;
    }
    let half_w = 0.5 * total_w;
    let mut cum_w = 0.0_f64;

    for i in 0..clean.len() {
        cum_w += clean[i].1;
        if (cum_w - half_w).abs() <= 1e-12 * total_w && i + 1 < clean.len() {
            return 0.5 * (clean[i].0 + clean[i + 1].0);
        }
        if cum_w > half_w {
            return clean[i].0;
        }
    }

    clean[clean.len() - 1].0
}

fn unweighted_median(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(f64::total_cmp);
    let mid = vals.len() / 2;
    if vals.len().is_multiple_of(2) {
        0.5 * (vals[mid - 1] + vals[mid])
    } else {
        vals[mid]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mass_recalibrator_removes_2d_nonlinear_curved_rt_and_mz_drift_below_0_35_ppm() {
        let mut points = Vec::with_capacity(240);
        let mut clean_eval_points = Vec::with_capacity(240);

        for i in 0..240_usize {
            let frac = (i as f64) / 239.0;
            let rt_min = 5.0 + 85.0 * frac;
            let pseudo_u = ((i * 73 + 19) % 97) as f64 / 96.0;
            let theo_mz = 380.0 + 620.0 * pseudo_u + 140.0 * frac;

            let u_mz = (theo_mz - 700.0) / 350.0;
            let true_drift_ppm = 7.5 + 2.8 * (rt_min / 14.0).sin() - 1.6 * (rt_min / 29.0).cos()
                + 1.9 * u_mz * u_mz
                - 1.1 * u_mz;

            let jitter_ppm = (((i * 37 + 11) % 41) as f64 / 20.0 - 1.0) * 0.20;
            let outlier_ppm = if i % 20 == 13 {
                if i % 40 == 13 {
                    32.0
                } else {
                    -28.0
                }
            } else {
                0.0
            };

            let total_ppm = true_drift_ppm + jitter_ppm + outlier_ppm;
            let obs_mz = theo_mz * (1.0 + total_ppm * 1e-6);
            let weight = 60.0 + ((i * 17) % 80) as f64;

            let cp = CalPoint {
                obs_mz,
                theo_mz,
                rt_min,
                weight,
            };
            points.push(cp);
            if outlier_ppm == 0.0 {
                clean_eval_points.push(cp);
            }
        }

        let recal = MassRecalibrator::fit(&points);
        let (before_all, after_all) = recal.median_abs_ppm_before_after(&points);
        let (before_clean, after_clean) = recal.median_abs_ppm_before_after(&clean_eval_points);

        assert!(
            before_all > 6.0 && before_clean > 6.0,
            "expected ~7.5 ppm initial systematic drift, got before_all={before_all}, before_clean={before_clean}"
        );
        assert!(
            after_all < 0.35 && after_clean < 0.35,
            "expected residual median abs error < 0.35 ppm, got after_all={after_all:.4}, after_clean={after_clean:.4}"
        );
    }

    #[test]
    fn mass_recalibrator_falls_back_gracefully_on_small_samples_and_empty_input() {
        let empty_recal = MassRecalibrator::fit(&[]);
        assert_eq!(empty_recal.predict_ppm(500.0, 20.0), 0.0);
        assert_eq!(empty_recal.recalibrate_mz(500.1234, 20.0), 500.1234);
        assert_eq!(empty_recal.median_abs_ppm_before_after(&[]), (0.0, 0.0));

        let mut small = Vec::new();
        for i in 0..8 {
            let theo_mz = 450.0 + f64::from(i) * 40.0;
            let ppm = 6.0 + (f64::from(i) - 3.5) * 0.04;
            small.push(CalPoint {
                obs_mz: theo_mz * (1.0 + ppm * 1e-6),
                theo_mz,
                rt_min: 10.0 + f64::from(i) * 5.0,
                weight: 100.0,
            });
        }
        small.push(CalPoint {
            obs_mz: 600.0 * (1.0 - 40.0 * 1e-6),
            theo_mz: 600.0,
            rt_min: 25.0,
            weight: 10.0,
        });
        assert!(small.len() < 15);

        let small_recal = MassRecalibrator::fit(&small);
        assert!(small_recal.rt_knots.is_empty());
        assert!(small_recal.mz_knots.is_empty());
        assert!((small_recal.predict_ppm(500.0, 12.0) - 6.0).abs() < 0.15);
        assert_eq!(
            small_recal.predict_ppm(400.0, 5.0),
            small_recal.predict_ppm(1200.0, 80.0)
        );

        let (before, after) = small_recal.median_abs_ppm_before_after(&small);
        assert!(before > 5.8);
        assert!(after < 0.15);
    }

    #[test]
    fn adaptive_calibrated_ppm_cutoff_tightens_window_from_mad_and_preserves_small_samples() {
        // Small sample (<40 anchors) must fall back to default_max_ppm (4.5)
        let small: Vec<f64> = (0..20).map(|i| f64::from(i) * 0.02).collect();
        assert_eq!(adaptive_calibrated_ppm_cutoff(&small, 4.5), 4.5);

        // Real Orbitrap distribution (median |ppm| ~ 0.38 ppm -> sigma ~ 0.56 ppm -> 4.2*sigma ~ 2.36 ppm,
        // rejecting 2.93 ppm and 3.68 ppm decoy outliers!)
        let mut anchors: Vec<f64> = (0..100).map(|i| (f64::from(i) / 99.0) * 0.76).collect();
        anchors.push(3.8); // outlier does not perturb median
        let cut = adaptive_calibrated_ppm_cutoff(&anchors, 4.5);
        assert!(
            (2.2..=2.6).contains(&cut),
            "expected ~2.36 ppm individualized cutoff, got {cut}"
        );
    }
}
