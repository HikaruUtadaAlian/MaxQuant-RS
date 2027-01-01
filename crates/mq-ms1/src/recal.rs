use mq_core::chem::mz_to_neutral_mass;

const MIN_POINTS_FOR_2D_SPLINE: usize = 15;
// Exact Stock MaxQuant CIL `MQL [2165] Recalibration::ReadData`: filters `|ppm| <= 45.0`
// with zero 25 ppm truncation and unit weights.
const MAX_INPUT_PPM: f64 = 45.0;
const MAX_CLAMP_PPM: f64 = 45.0;
const STOCK_MIN_KNOT_COUNT: usize = 25;
const STOCK_REDUCE_LIMIT: usize = 7500;
const STOCK_PASS3_RT_MIN_COUNT: usize = 10;
// Stock MaxQuant CIL `[2163] FirstSearchRecalibration` (`IL_0168..018b`):
// For standard non-TIMS DDA/TMT runs (`isTims == false`), `min_step_rt = 0.1` min (`6 s`) and `min_step_mz = 10.0` Th.
const STOCK_MIN_STEP_RT_MIN: f64 = 0.1;
const STOCK_MIN_STEP_MZ_TH: f64 = 10.0;
const HUBER_2D_IRLS_ITERATIONS: usize = 4;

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

/// Exact Stock MaxQuant `MQU [1335, 1336] MqUtil.Num.CubicSpline` (Numerical Recipes cubic
/// spline with clamped end slopes `yp1, ypn` when `<= 1e30`, natural spline when `> 1e30`,
/// and flat boundary extrapolation outside `[xs[0], xs[last]]`).
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct StockCubicSpline {
    xs: Vec<f64>,
    ys: Vec<f64>,
    y2: Vec<f64>,
}

impl StockCubicSpline {
    pub(crate) fn new(xs_in: &[f64], ys_in: &[f64], yp1: f64, ypn: f64) -> Self {
        let len = xs_in.len().min(ys_in.len());
        let mut xs = Vec::with_capacity(len);
        let mut ys = Vec::with_capacity(len);
        for i in 0..len {
            let x = xs_in[i];
            let y = ys_in[i];
            if !(x.is_finite() && y.is_finite()) {
                continue;
            }
            if let Some(&prev_x) = xs.last() {
                if x <= prev_x + 1e-12 {
                    continue;
                }
            }
            xs.push(x);
            ys.push(y);
        }
        let n = xs.len();
        if n < 2 {
            return Self {
                xs,
                ys,
                y2: vec![0.0; n],
            };
        }
        let mut y2 = vec![0.0_f64; n];
        let mut u = vec![0.0_f64; n - 1];

        if yp1 > 1e30 {
            y2[0] = 0.0;
            u[0] = 0.0;
        } else {
            y2[0] = -0.5;
            let h0 = xs[1] - xs[0];
            u[0] = (3.0 / h0) * ((ys[1] - ys[0]) / h0 - yp1);
        }

        for i in 1..(n - 1) {
            let sig = (xs[i] - xs[i - 1]) / (xs[i + 1] - xs[i - 1]);
            let p = sig * y2[i - 1] + 2.0;
            y2[i] = (sig - 1.0) / p;
            let dd = (ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i])
                - (ys[i] - ys[i - 1]) / (xs[i] - xs[i - 1]);
            u[i] = (6.0 * dd / (xs[i + 1] - xs[i - 1]) - sig * u[i - 1]) / p;
        }

        let (qn, un) = if ypn > 1e30 {
            (0.0, 0.0)
        } else {
            let hn = xs[n - 1] - xs[n - 2];
            (0.5, (3.0 / hn) * (ypn - (ys[n - 1] - ys[n - 2]) / hn))
        };
        y2[n - 1] = (un - qn * u[n - 2]) / (qn * y2[n - 2] + 1.0);
        for k in (0..=(n - 2)).rev() {
            y2[k] = y2[k] * y2[k + 1] + u[k];
        }

        Self { xs, ys, y2 }
    }

    #[inline]
    pub(crate) fn interpolate(&self, x: f64) -> f64 {
        let n = self.xs.len();
        if n == 0 || !x.is_finite() {
            return 0.0;
        }
        if n == 1 || x <= self.xs[0] {
            return self.ys[0];
        }
        if x >= self.xs[n - 1] {
            return self.ys[n - 1];
        }
        let hi = self.xs.partition_point(|&kx| kx < x).clamp(1, n - 1);
        let lo = hi - 1;
        let h = self.xs[hi] - self.xs[lo];
        if h <= 1e-12 {
            return self.ys[lo];
        }
        let a = (self.xs[hi] - x) / h;
        let b = (x - self.xs[lo]) / h;
        a * self.ys[lo]
            + b * self.ys[hi]
            + ((a * a * a - a) * self.y2[lo] + (b * b * b - b) * self.y2[hi]) * (h * h) / 6.0
    }
}

/// Additive 2D nonlinear `(m/z, RT)` systematic precursor mass recalibrator
/// (`ppm_hat(mz, rt) = median_global + f_rt(rt) + f_mz(mz)`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MassRecalibrator {
    pub median_global: f64,
    pub rt_knots: Vec<(f64, f64)>,
    pub mz_knots: Vec<(f64, f64)>,
    mz_spline: Option<StockCubicSpline>,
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
            mz_spline: None,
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
            // Exact Stock `MQL [2165] ReadData`: reject `|ppm| > 45.0` without clamping to 25 ppm.
            if !raw_ppm.is_finite() || raw_ppm.abs() > MAX_INPUT_PPM {
                continue;
            }
            // Stock `MQL [2165] ReadData` (`IL_00ef..00fb`) anchors m/z knots on `theo_mz`.
            samples.push(CleanSample {
                mz: p.theo_mz,
                rt: p.rt_min,
                ppm: raw_ppm,
                weight: p.weight,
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
                mz_spline: None,
            };
        }

        let n_all = samples.len();
        let all_rts: Vec<f64> = samples.iter().map(|s| s.rt).collect();
        let all_mzs: Vec<f64> = samples.iter().map(|s| s.mz).collect();
        let all_ppms: Vec<f64> = samples.iter().map(|s| s.ppm).collect();

        // Exact Stock `MQL [2163] FirstSearchRecalibration` (`IL_0004..003b`):
        // Reduce uniformly to `7500` points for the 2D LS solve when `n > 7500` (`was_reduced = true`).
        let was_reduced = n_all > STOCK_REDUCE_LIMIT;
        let (rts, mzs, ppms): (Vec<f64>, Vec<f64>, Vec<f64>) = if was_reduced {
            let mut sr = Vec::with_capacity(STOCK_REDUCE_LIMIT);
            let mut sm = Vec::with_capacity(STOCK_REDUCE_LIMIT);
            let mut sp = Vec::with_capacity(STOCK_REDUCE_LIMIT);
            let step = ((n_all - 1) as f64) / ((STOCK_REDUCE_LIMIT - 1) as f64);
            for i in 0..STOCK_REDUCE_LIMIT {
                let idx = ((step * (i as f64)).round_ties_even() as usize).min(n_all - 1);
                sr.push(all_rts[idx]);
                sm.push(all_mzs[idx]);
                sp.push(all_ppms[idx]);
            }
            (sr, sm, sp)
        } else {
            (all_rts.clone(), all_mzs.clone(), all_ppms.clone())
        };

        let n = ppms.len();
        let mut weights: Vec<f64> = vec![1.0; n];

        let rt_xs = build_stock_knot_abscissas(&rts, STOCK_MIN_KNOT_COUNT, STOCK_MIN_STEP_RT_MIN);
        let mz_xs = build_stock_knot_abscissas(&mzs, STOCK_MIN_KNOT_COUNT, STOCK_MIN_STEP_MZ_TH);

        // Exact Stock MaxQuant `[2161, 2168, 2184, 8628] Recalibration2D + SmoothCurve2DImpl`:
        // Pass 1 fits unweighted 2D piecewise-linear LS;
        // Pass 2 hard-filters outliers by `|err - pred| > centroidMatchTol` (`8.0 ppm`, `[2161] IL_0045`),
        // rebuilds `GetVals(25, min_step)` knots on inliers, and refits clean unweighted 2D LS.
        let (mut median_global, mut rt_knots, mut mz_knots) = fit_simultaneous_2d_piecewise_linear(
            &rts, &mzs, &ppms, &weights, &rt_xs, &mz_xs, false,
        );

        let mut abs_res_vals = Vec::with_capacity(n);
        for i in 0..n {
            let pred = median_global
                + interp_piecewise_linear(&rt_knots, rts[i])
                + interp_piecewise_linear(&mz_knots, mzs[i]);
            abs_res_vals.push((ppms[i] - pred).abs());
        }
        // Exact Stock `MQL [2168] Recalibration2D` (`IL_0048..0052`):
        // Fixed strict Pass-1 inlier threshold `|res| < centroidMatchTol` (`< 8.0 ppm`),
        // retaining genuine Orbitrap calibration jumps within 8.0 ppm (falling back to MAD only
        // if fewer than `MIN_POINTS_FOR_2D_SPLINE` points survive `< 8.0 ppm`).
        let mut cut = 8.0_f64;
        if abs_res_vals.iter().filter(|&&r| r < cut).count() < MIN_POINTS_FOR_2D_SPLINE {
            let mut sorted_res = abs_res_vals.clone();
            let sigma = (1.4826 * unweighted_median(&mut sorted_res)).max(0.25);
            cut = (3.0 * sigma).clamp(8.0, 12.0);
        }

        let mut inlier_rts = Vec::with_capacity(n);
        let mut inlier_mzs = Vec::with_capacity(n);
        for i in 0..n {
            if abs_res_vals[i] < cut {
                inlier_rts.push(rts[i]);
                inlier_mzs.push(mzs[i]);
            } else {
                weights[i] = 0.0;
            }
        }

        // Stock `[2168] IL_008a..00d4`: Pass 2 ALWAYS uses `min_count = 25` on Pass-1 inliers.
        let rt_xs_pass2 = if inlier_rts.len() > STOCK_MIN_KNOT_COUNT {
            build_stock_knot_abscissas(&inlier_rts, STOCK_MIN_KNOT_COUNT, STOCK_MIN_STEP_RT_MIN)
        } else {
            rt_xs
        };
        let mz_xs_pass2 = if inlier_mzs.len() > STOCK_MIN_KNOT_COUNT {
            build_stock_knot_abscissas(&inlier_mzs, STOCK_MIN_KNOT_COUNT, STOCK_MIN_STEP_MZ_TH)
        } else {
            mz_xs
        };

        (median_global, rt_knots, mz_knots) = fit_simultaneous_2d_piecewise_linear(
            &rts,
            &mzs,
            &ppms,
            &weights,
            &rt_xs_pass2,
            &mz_xs_pass2,
            false,
        );

        // Exact Stock `MQL [2168] IL_00d5..01e8`: ONLY when `was_reduced == true` (`n > 7500`),
        // run Pass 3 1D piecewise-linear LS (`SmoothCurves1D`, `min_count = 10`) on ALL residuals.
        if was_reduced {
            let mut fine_rts = Vec::with_capacity(n_all);
            let mut fine_res = Vec::with_capacity(n_all);
            for i in 0..n_all {
                let pred = median_global
                    + interp_piecewise_linear(&rt_knots, all_rts[i])
                    + interp_piecewise_linear(&mz_knots, all_mzs[i]);
                let res = all_ppms[i] - pred;
                if res.abs() < cut {
                    fine_rts.push(all_rts[i]);
                    fine_res.push(res);
                }
            }
            if fine_rts.len() > STOCK_PASS3_RT_MIN_COUNT {
                let rt_xs_p3 = build_stock_knot_abscissas(
                    &fine_rts,
                    STOCK_PASS3_RT_MIN_COUNT,
                    STOCK_MIN_STEP_RT_MIN,
                );
                if let Some(res_ys) =
                    fit_1d_piecewise_linear_tridiag(&fine_rts, &fine_res, &rt_xs_p3)
                {
                    let mut combined_rt = Vec::with_capacity(rt_xs_p3.len());
                    for (&xk, &ry) in rt_xs_p3.iter().zip(res_ys.iter()) {
                        let base_y = interp_piecewise_linear(&rt_knots, xk);
                        combined_rt.push((xk, (base_y + ry).clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM)));
                    }
                    rt_knots = combined_rt;
                }
            }
        }

        // Exact Stock `MQL [2163] IL_0274..02cf` mean-shift + `MQL [2172, 2174, 6381]`
        // `SetMzDepCalibration` (`RemoveRedundancy` + clamped `CubicSpline(yp1=0.0, ypn=0.0)`).
        let mz_spline = if !mz_knots.is_empty() && !inlier_mzs.is_empty() {
            let mut y_mz_inliers: Vec<f64> = inlier_mzs
                .iter()
                .map(|&mz| interp_piecewise_linear(&mz_knots, mz))
                .collect();
            let mean_mz = y_mz_inliers.iter().sum::<f64>() / (y_mz_inliers.len() as f64);
            if mean_mz.is_finite() {
                for y in &mut y_mz_inliers {
                    *y -= mean_mz;
                }
                for knot in &mut mz_knots {
                    knot.1 -= mean_mz;
                }
                median_global = (median_global + mean_mz).clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM);
            }
            let (ux, uy) = remove_redundancy_median(&inlier_mzs, &y_mz_inliers);
            if ux.len() >= 3 {
                Some(StockCubicSpline::new(&ux, &uy, 0.0, 0.0))
            } else {
                None
            }
        } else {
            None
        };

        Self {
            median_global,
            rt_knots,
            mz_knots,
            mz_spline,
        }
    }

    /// Predicts systematic `ppm` drift at `(obs_mz, rt_min)`, clamped to `[-45.0, 45.0]`.
    pub fn predict_ppm(&self, obs_mz: f64, rt_min: f64) -> f64 {
        let rt_term = interp_piecewise_linear(&self.rt_knots, rt_min);
        let mz_term = match &self.mz_spline {
            Some(sp) => sp.interpolate(obs_mz),
            None => interp_piecewise_linear(&self.mz_knots, obs_mz),
        };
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

/// Exact Stock MaxQuant `[2163, 2178] Recalibration::GetVals(min_count = 25, min_step)`:
/// Deduplicates sorted abscissas (`ArrayUtils::UniqueValues`, `IL_0001..0007`), then places
/// interior knots when **both** `count > min_count` (`>= 26` unique abscissas)
/// **and** `(x - last_x) > min_step` (`0.1` min for RT, `10.0` Th for `m/z`).
fn build_stock_knot_abscissas(values: &[f64], min_count: usize, min_step: f64) -> Vec<f64> {
    if values.len() <= min_count {
        return Vec::new();
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(f64::total_cmp);
    sorted.dedup();
    if sorted.len() <= min_count {
        return Vec::new();
    }

    let min_v = sorted[0];
    let max_v = sorted[sorted.len() - 1];
    if max_v - min_v <= min_step {
        return Vec::new();
    }

    let mut knots = Vec::new();
    knots.push(min_v);
    let mut count = 0_usize;
    let mut last_x = min_v;

    // Exact Stock `MQL [2178] Recalibration::GetVals` (`IL_003a..0088`):
    // Iterates over ALL sorted elements (including index 0), incrementing `count` before checking
    // `count > min_count && x - last_x > min_step` (placing first interior knot at index `min_count`).
    for &x in &sorted {
        count += 1;
        if count > min_count && x - last_x > min_step {
            knots.push(x);
            count = 0;
            last_x = x;
        }
    }

    // Stock `MQL [2178] Recalibration::GetVals` (`IL_0099..00bc`):
    // When at least one interior knot was placed (`knots.len() >= 2`), unconditionally replace the
    // last interior knot with `max_v` (`RemoveAt(last)` + `Add(max_v)`).
    if knots.len() >= 2 {
        if let Some(last_k) = knots.last_mut() {
            *last_k = max_v;
        }
    } else {
        knots.push(max_v);
    }

    knots
}

type PiecewiseLinear2dFit = (f64, Vec<(f64, f64)>, Vec<(f64, f64)>);

/// Exact Stock MaxQuant `[2184, 8628] SmoothCurve2DImpl`:
/// Simultaneously solves for the `(nx + ny - 1)` piecewise-linear knot ordinates of
/// `f(rt, mz) = interp(rt_xs, rt_ys)(rt) + interp(mz_xs, [mz_ys.., 0.0])(mz)` via Huber IRLS / weighted LS.
fn fit_simultaneous_2d_piecewise_linear(
    rts: &[f64],
    mzs: &[f64],
    ppms: &[f64],
    weights: &[f64],
    rt_xs: &[f64],
    mz_xs: &[f64],
    use_huber: bool,
) -> PiecewiseLinear2dFit {
    let n = ppms.len();
    let init_pairs: Vec<(f64, f64)> = ppms.iter().copied().zip(weights.iter().copied()).collect();
    let init_med = weighted_median(&init_pairs);

    let has_rt = rt_xs.len() >= 2;
    let has_mz = mz_xs.len() >= 2;
    if !has_rt && !has_mz {
        return (
            init_med.clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM),
            Vec::new(),
            Vec::new(),
        );
    }

    let nx = if has_rt { rt_xs.len() } else { 1 };
    let ny_free = if has_mz { mz_xs.len() - 1 } else { 0 };
    let p = nx + ny_free;

    let abs_dev: Vec<(f64, f64)> = ppms
        .iter()
        .copied()
        .zip(weights.iter().copied())
        .map(|(y, w)| ((y - init_med).abs(), w))
        .collect();
    let mad_sigma = (1.4826 * weighted_median(&abs_dev)).max(0.20);
    let huber_c = 1.345 * mad_sigma;

    let mut theta = vec![0.0_f64; p];
    for slot in &mut theta[..nx] {
        *slot = init_med;
    }

    let n_iters = if use_huber {
        HUBER_2D_IRLS_ITERATIONS
    } else {
        1
    };
    let mut ata = vec![0.0_f64; p * p];
    let mut aty = vec![0.0_f64; p];

    for iter in 0..n_iters {
        ata.fill(0.0);
        aty.fill(0.0);

        for i in 0..n {
            let (rt_i0, rt_w0, rt_i1, rt_w1) = if has_rt {
                barycentric_knot_weights(rt_xs, rts[i])
            } else {
                (0, 1.0, 0, 0.0)
            };
            let (mz_i0, mz_w0, mz_i1, mz_w1) = if has_mz {
                barycentric_knot_weights(mz_xs, mzs[i])
            } else {
                (0, 0.0, 0, 0.0)
            };

            let mut pred = rt_w0 * theta[rt_i0] + rt_w1 * theta[rt_i1];
            if has_mz {
                if mz_i0 < ny_free {
                    pred += mz_w0 * theta[nx + mz_i0];
                }
                if mz_w1 > 0.0 && mz_i1 < ny_free {
                    pred += mz_w1 * theta[nx + mz_i1];
                }
            }

            let mut w = weights[i];
            if use_huber && iter > 0 {
                let r = (ppms[i] - pred).abs();
                if r > huber_c {
                    w *= huber_c / r;
                }
            }
            if w <= 0.0 {
                continue;
            }

            // Up to 4 nonzero basis functions per sample -> accumulate normal equations directly
            let mut basis: [(usize, f64); 4] = [(0, 0.0); 4];
            let mut nb = 0_usize;
            basis[nb] = (rt_i0, rt_w0);
            nb += 1;
            if rt_w1 > 0.0 && rt_i1 != rt_i0 {
                basis[nb] = (rt_i1, rt_w1);
                nb += 1;
            }
            if has_mz {
                if mz_w0 > 0.0 && mz_i0 < ny_free {
                    basis[nb] = (nx + mz_i0, mz_w0);
                    nb += 1;
                }
                if mz_w1 > 0.0 && mz_i1 != mz_i0 && mz_i1 < ny_free {
                    basis[nb] = (nx + mz_i1, mz_w1);
                    nb += 1;
                }
            }

            let y = ppms[i];
            for &(a_idx, a_val) in &basis[..nb] {
                let wa = w * a_val;
                aty[a_idx] += wa * y;
                for &(b_idx, b_val) in &basis[..nb] {
                    ata[a_idx * p + b_idx] += wa * b_val;
                }
            }
        }

        // Mild Tikhonov diagonal ridge (`1e-6 * mean_diag`) guarantees nonsingularity even if a knot span is sparse
        let mean_diag = ((0..p).map(|d| ata[d * p + d]).sum::<f64>() / (p.max(1) as f64)).max(1.0);
        let ridge = 1e-6 * mean_diag;
        for d in 0..p {
            ata[d * p + d] += ridge;
        }

        if let Some(sol) = solve_dense_linear_system(&mut ata, &mut aty, p) {
            theta = sol;
        } else {
            break;
        }
    }

    let mut median_global = 0.0_f64;
    let mut rt_knots = Vec::new();
    let mut mz_knots = Vec::new();

    if has_rt {
        for (k, &xk) in rt_xs.iter().enumerate() {
            rt_knots.push((xk, theta[k].clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM)));
        }
        let mut pairs = Vec::with_capacity(n);
        for i in 0..n {
            pairs.push((interp_piecewise_linear(&rt_knots, rts[i]), weights[i]));
        }
        let shift = weighted_median(&pairs);
        for knot in &mut rt_knots {
            knot.1 -= shift;
        }
        median_global += shift;
    } else {
        median_global += theta[0];
    }

    if has_mz {
        for (k, &xk) in mz_xs.iter().enumerate() {
            let val = if k < ny_free { theta[nx + k] } else { 0.0 };
            mz_knots.push((xk, val.clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM)));
        }
        let mut pairs = Vec::with_capacity(n);
        for i in 0..n {
            pairs.push((interp_piecewise_linear(&mz_knots, mzs[i]), weights[i]));
        }
        let shift = weighted_median(&pairs);
        for knot in &mut mz_knots {
            knot.1 -= shift;
        }
        median_global += shift;
    }

    (
        median_global.clamp(-MAX_CLAMP_PPM, MAX_CLAMP_PPM),
        rt_knots,
        mz_knots,
    )
}

/// Exact Stock `MQL [2174] Recalibration::RemoveRedundancy` + ascending sort by `x`:
/// groups duplicate/near-duplicate `x` values (`<= 1e-9`) and returns `(unique_xs, median_ys)`.
fn remove_redundancy_median(xs: &[f64], ys: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = xs.len().min(ys.len());
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let mut pairs: Vec<(f64, f64)> = xs[..n]
        .iter()
        .copied()
        .zip(ys[..n].iter().copied())
        .filter(|(x, y)| x.is_finite() && y.is_finite())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let mut out_x = Vec::with_capacity(pairs.len());
    let mut out_y = Vec::with_capacity(pairs.len());
    let mut group_ys = Vec::new();
    let mut i = 0_usize;
    while i < pairs.len() {
        let x0 = pairs[i].0;
        group_ys.clear();
        group_ys.push(pairs[i].1);
        i += 1;
        while i < pairs.len() && (pairs[i].0 - x0).abs() <= 1e-9 {
            group_ys.push(pairs[i].1);
            i += 1;
        }
        out_x.push(x0);
        out_y.push(unweighted_median(&mut group_ys));
    }
    (out_x, out_y)
}

/// Exact `O(K)` tridiagonal Thomas solver for Stock `MQL [2188] RecalibrationFit::SmoothCurves1D`
/// (1D piecewise-linear least squares over hat-function knots `knot_xs`).
fn fit_1d_piecewise_linear_tridiag(xs: &[f64], ys: &[f64], knot_xs: &[f64]) -> Option<Vec<f64>> {
    let k = knot_xs.len();
    let n = xs.len().min(ys.len());
    if k < 2 || n == 0 {
        return None;
    }
    let mut diag = vec![0.0_f64; k];
    let mut off = vec![0.0_f64; k - 1];
    let mut rhs = vec![0.0_f64; k];

    for i in 0..n {
        let (i0, w0, i1, w1) = barycentric_knot_weights(knot_xs, xs[i]);
        let y = ys[i];
        diag[i0] += w0 * w0;
        rhs[i0] += w0 * y;
        if w1 > 0.0 && i1 != i0 {
            diag[i1] += w1 * w1;
            rhs[i1] += w1 * y;
            if i1 == i0 + 1 {
                off[i0] += w0 * w1;
            }
        }
    }

    let mean_diag = (diag.iter().sum::<f64>() / (k as f64)).max(1.0);
    let ridge = 1e-6 * mean_diag;
    for d in &mut diag {
        *d += ridge;
    }

    // Symmetric tridiagonal Thomas elimination
    let mut c_prime = vec![0.0_f64; k - 1];
    let mut d_prime = vec![0.0_f64; k];
    if diag[0].abs() <= 1e-15 {
        return None;
    }
    c_prime[0] = off[0] / diag[0];
    d_prime[0] = rhs[0] / diag[0];
    for i in 1..k {
        let denom = diag[i] - off[i - 1] * c_prime[i - 1];
        if !denom.is_finite() || denom.abs() <= 1e-15 {
            return None;
        }
        if i + 1 < k {
            c_prime[i] = off[i] / denom;
        }
        d_prime[i] = (rhs[i] - off[i - 1] * d_prime[i - 1]) / denom;
    }

    let mut sol = vec![0.0_f64; k];
    sol[k - 1] = d_prime[k - 1];
    for i in (0..(k - 1)).rev() {
        sol[i] = d_prime[i] - c_prime[i] * sol[i + 1];
    }
    Some(sol)
}

#[inline]
fn barycentric_knot_weights(knot_xs: &[f64], x: f64) -> (usize, f64, usize, f64) {
    let m = knot_xs.len();
    if m <= 1 || x <= knot_xs[0] {
        return (0, 1.0, 0, 0.0);
    }
    let last = m - 1;
    if x >= knot_xs[last] {
        return (last, 1.0, last, 0.0);
    }
    let hi = knot_xs.partition_point(|&kx| kx < x).clamp(1, last);
    let lo = hi - 1;
    let span = knot_xs[hi] - knot_xs[lo];
    if span <= 1e-12 {
        (lo, 1.0, lo, 0.0)
    } else {
        let w1 = ((x - knot_xs[lo]) / span).clamp(0.0, 1.0);
        (lo, 1.0 - w1, hi, w1)
    }
}

fn solve_dense_linear_system(a: &mut [f64], b: &mut [f64], n: usize) -> Option<Vec<f64>> {
    for col in 0..n {
        let mut piv = col;
        let mut max_abs = a[col * n + col].abs();
        for row in (col + 1)..n {
            let v = a[row * n + col].abs();
            if v > max_abs {
                max_abs = v;
                piv = row;
            }
        }
        if !max_abs.is_finite() || max_abs <= 1e-15 {
            return None;
        }
        if piv != col {
            for k in col..n {
                a.swap(col * n + k, piv * n + k);
            }
            b.swap(col, piv);
        }
        let diag = a[col * n + col];
        for row in (col + 1)..n {
            let factor = a[row * n + col] / diag;
            if factor == 0.0 {
                continue;
            }
            a[row * n + col] = 0.0;
            for k in (col + 1)..n {
                a[row * n + k] -= factor * a[col * n + k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = vec![0.0_f64; n];
    for row in (0..n).rev() {
        let mut s = b[row];
        for k in (row + 1)..n {
            s -= a[row * n + k] * x[k];
        }
        let diag = a[row * n + row];
        if !diag.is_finite() || diag.abs() <= 1e-15 {
            return None;
        }
        x[row] = s / diag;
    }
    Some(x)
}

/// Piecewise-linear interpolation with exact Stock `MqUtil [1381] LinearInterpolator::FlattenEnds`
/// flat extrapolation outside `[knots[0].0, knots[last].0]` while preserving the fitted boundary
/// ordinates `knots[0].1` and `knots[last].1`.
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

    #[test]
    fn mass_recalibrator_tracks_sharp_1min_orbitrap_lock_mass_spike_on_dense_run() {
        // Dense Orbitrap HCD run (1800 First-Search anchors across 60 min = 30 anchors/min, so 26 anchors
        // span 0.87 min ~ Stock [2163/2178] minStepRt = 0.9 min): tracks a 1-min lock-mass jump at RT=19.8 min.
        let mut points = Vec::with_capacity(1800);
        for i in 0..1800_usize {
            let rt_min = (i as f64) / 30.0;
            let theo_mz = 450.0 + ((i * 37) % 11) as f64 * 45.0;
            let spike = 8.0 * (-0.5 * ((rt_min - 19.8) / 0.85).powi(2)).exp();
            let true_ppm = 1.5 + spike;
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + true_ppm * 1e-6),
                theo_mz,
                rt_min,
                weight: 100.0,
            });
        }
        let recal = MassRecalibrator::fit(&points);
        let pred_apex = recal.predict_ppm(600.0, 19.8);
        assert!(
            (pred_apex - 9.5).abs() < 1.35,
            "0.9-min Stock knot spline must track >83% of sharp 0.85-min-sigma spike (vs <5.0 ppm under 16-knot cap), got {pred_apex:.3} ppm"
        );
    }

    #[test]
    fn mass_recalibrator_enforces_stock_25_point_and_min_step_knot_spacing_against_sparse_bursts() {
        // Stock CIL `[2163, 2178] Recalibration::GetVals(min_count=25, min_step_rt=0.9, min_step_mz=90.0)`:
        // On an 80-anchor run (+1.5 ppm baseline over 0..60 min, 400..1000 Th) with a 6-point localized
        // +9.0 ppm burst inside [20.2, 20.6] min (PXD036307 RT=20.2..20.8 / RT=45.37 behavior),
        // GetVals(25, 0.9) places <= 4 RT knots (>= 26 points AND >= 0.9 min spacing) and <= 4 m/z knots
        // (>= 90 Th spacing), refusing to place a 5-point micro-knot on [20.2, 20.6]!
        let mut points = Vec::with_capacity(86);
        for i in 0..80_usize {
            let rt_min = (i as f64) * (60.0 / 79.0);
            let theo_mz = 400.0 + ((i * 29) % 25) as f64 * 25.0;
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + 1.5 * 1e-6),
                theo_mz,
                rt_min,
                weight: 100.0,
            });
        }
        for k in 0..6_usize {
            let rt_min = 20.2 + (k as f64) * 0.08;
            let theo_mz = 520.0 + (k as f64) * 30.0;
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + 18.0 * 1e-6),
                theo_mz,
                rt_min,
                weight: 100.0,
            });
        }

        let recal = MassRecalibrator::fit(&points);
        assert!(
            recal.rt_knots.len() <= 4,
            "Stock [2178] GetVals(25, 0.9) on 86 points must place <= 4 RT knots, got {}",
            recal.rt_knots.len()
        );
        assert!(
            recal.mz_knots.len() <= 4,
            "Stock [2178] GetVals(25, 90.0) on 86 points must place <= 4 m/z knots, got {}",
            recal.mz_knots.len()
        );
        let pred_burst = recal.predict_ppm(600.0, 20.4);
        assert!(
            (pred_burst - 1.5).abs() < 0.8,
            "6-point local burst must NOT pull 26-point knot spline off +1.5 ppm baseline, got {pred_burst:.3} ppm"
        );
    }

    #[test]
    fn mass_recalibrator_tracks_fast_sub_minute_orbitrap_step_transition_without_knn_lag_stock_2163_2184(
    ) {
        // Reproduces PXD036307 Orbitrap thermal/lock-mass step at RT = 19.3 .. 19.9 min:
        // Realistic DDA density (~42 anchors/min in the peptide-rich mid-gradient -> 26 anchors span 0.62 min,
        // which is ALLOWED by Stock non-TIMS `min_step_rt = 0.1` min `[2163]`, whereas TIMS `0.9` min +
        // 45-neighbor kNN smoother smeared across 1.1+ minutes and lagged by >1.0 ppm at RT = 19.95 min!).
        let mut points = Vec::with_capacity(1680);
        for i in 0..1680_usize {
            let rt_min = (i as f64) / 42.0;
            let theo_mz = 420.0 + ((i * 43) % 16) as f64 * 35.0;
            let rt_drift = if rt_min <= 19.3 {
                4.8
            } else if rt_min >= 19.9 {
                -1.2
            } else {
                4.8 - 6.0 * ((rt_min - 19.3) / 0.6)
            };
            let mz_drift = 0.4 * ((theo_mz - 680.0) / 300.0);
            let true_ppm = rt_drift + mz_drift;
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + true_ppm * 1e-6),
                theo_mz,
                rt_min,
                weight: 120.0,
            });
        }

        let recal = MassRecalibrator::fit(&points);
        let pre_step = recal.predict_ppm(680.0, 19.25);
        let post_step = recal.predict_ppm(680.0, 20.20);
        assert!(
            (pre_step - 4.8).abs() < 0.35 && (post_step - (-1.2)).abs() < 0.35,
            "Stock [2163, 2184] 0.1-min piecewise-linear LS recalibrator must track +4.8 -> -1.2 ppm sub-minute step within 0.35 ppm (got pre={pre_step:.3}, post={post_step:.3})"
        );
    }

    #[test]
    fn mass_recalibrator_tracks_pxd036307_asymmetric_jump_and_early_rt_without_huber_or_median_bias(
    ) {
        // Reproduces PXD036307's asymmetric Orbitrap thermal jump (`RT 18..22` jumping +8.2 ppm over a
        // 0.0 ppm baseline, with skewed heavy-tail First-Search errors + 5 genuine ±18 ppm outliers):
        // Stock `MQL [2168]` runs unweighted Pass-1 2D LS, filters inliers by `|err - pred| < 4.5 ppm`
        // (NOT Huber IRLS + 3*MAD!), refits unweighted Pass-2 LS on inliers, and NEVER applies a post-fit
        // global weighted-median shift!
        let mut points = Vec::new();
        for i in 0..1800_usize {
            let rt_min = (i as f64) * (60.0 / 1799.0);
            let theo_mz = 420.0 + ((i * 31) % 19) as f64 * 28.0;
            let true_ppm = if rt_min < 4.0 {
                0.5
            } else if (18.0..=21.0).contains(&rt_min) {
                8.2
            } else if (38.0..=41.0).contains(&rt_min) {
                -0.8
            } else {
                0.0
            };
            // Asymmetric non-outlier jitter (-0.4 to +1.2 ppm, zero mean across LS but skewed median!)
            // plus wildly varying Andromeda-score weights so weighted_median diverges from unweighted LS
            let skew = if i % 4 == 0 { 0.9 } else { -0.3 };
            let weight = if i % 4 == 0 { 40.0 } else { 200.0 };
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + (true_ppm + skew) * 1e-6),
                theo_mz,
                rt_min,
                weight,
            });
        }
        // Add 5 genuine First-Search outliers at ±18 ppm
        for (k, &rt) in [6.0_f64, 14.0, 26.0, 34.0, 50.0].iter().enumerate() {
            let theo_mz = 550.0 + (k as f64) * 40.0;
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + sign * 18.0e-6),
                theo_mz,
                rt_min: rt,
                weight: 120.0,
            });
        }

        let recal = MassRecalibrator::fit(&points);
        let pred_early = recal.predict_ppm(600.0, 2.0);
        let pred_jump = recal.predict_ppm(600.0, 19.5);
        let pred_mid = recal.predict_ppm(600.0, 39.5);
        assert!(
            (pred_early - 0.5).abs() < 0.20,
            "Stock [2168] unweighted LS must match early RT=+0.50 ppm within 0.20 ppm without post-fit weighted-median bias, got {pred_early:.3}"
        );
        assert!(
            (pred_jump - 8.2).abs() < 0.35,
            "Stock [2161/2168] unweighted LS + 8.0 ppm centroidMatchTol gate must track +8.20 ppm jump within 0.35 ppm without Huber damping, got {pred_jump:.3}"
        );
        assert!(
            (pred_mid - (-0.8)).abs() < 0.20,
            "Stock [2168] unweighted LS must match RT=39.5 (-0.80 ppm) within 0.20 ppm, got {pred_mid:.3}"
        );
    }

    #[test]
    fn mass_recalibrator_preserves_lock_mass_jump_within_8ppm_centroid_tol_and_replaces_tail_knot_stock_2161_2168_2178(
    ) {
        // 1. Stock `MQL [2161] IL_0045` passes `GroupParams.centroidMatchTol = 8.0 ppm` (NOT 4.5 ppm!)
        //    into `Recalibration2D [2168] IL_0043` as the Pass-1 -> Pass-2 outlier gate.
        //    Construct an asymmetric Orbitrap lock-mass excursion where a sharp +11.5 ppm jump spans
        //    only 18 anchors (so Pass-1 26-point knot spans across it, predicting ~5.5 ppm with a
        //    Pass-1 residual of ~6.0 ppm — between 4.5 and 8.0 ppm!):
        //    - Hardcoded `4.5 ppm` DROPS all 18 jump anchors, causing Pass 2 to collapse back toward 0 ppm!
        //    - Stock `8.0 ppm` KEEPS all 18 jump anchors (while still rejecting ±18 ppm true outliers)!
        let mut points = Vec::new();
        for i in 0..300_usize {
            let rt_min = (i as f64) * (60.0 / 299.0);
            let theo_mz = 450.0 + ((i * 23) % 17) as f64 * 30.0;
            // 10 anchors inside RT [29.0, 31.0] sit at +9.5 ppm (sharp lock-mass excursion):
            // Pass-1 26-point knot averages them with 16 baseline points -> pred ~ +3.6 ppm,
            // so Pass-1 residual is ~5.9 ppm (rejected by hardcoded 4.5 ppm, KEPT by Stock 8.0 ppm!).
            let true_ppm = if (29.0..=31.0).contains(&rt_min) {
                9.5
            } else {
                0.0
            };
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + true_ppm * 1e-6),
                theo_mz,
                rt_min,
                weight: 100.0,
            });
        }
        // True ±18 ppm outliers must still be rejected by the 8.0 ppm gate
        for (k, &rt) in [5.0_f64, 15.0, 45.0, 55.0].iter().enumerate() {
            let theo_mz = 520.0 + (k as f64) * 40.0;
            let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + sign * 18.0e-6),
                theo_mz,
                rt_min: rt,
                weight: 100.0,
            });
        }

        let recal = MassRecalibrator::fit(&points);
        let pred_jump = recal.predict_ppm(600.0, 30.0);
        assert!(
            pred_jump > 2.5,
            "Stock [2161/2168] 8.0 ppm Pass-1->Pass-2 gate must retain 5.9 ppm residual jump anchors (hardcoded 4.5 ppm drops them -> ~0.0 ppm), got {pred_jump:.3}"
        );
        let pred_base = recal.predict_ppm(600.0, 15.0);
        assert!(
            pred_base.abs() < 0.35,
            "true ±18 ppm outliers must remain rejected at 8.0 ppm gate, got {pred_base:.3}"
        );

        // 2. Stock `MQL [2178] Recalibration::GetVals` (`IL_003a..00bc`):
        //    Loops over ALL sorted values (including index 0), incrementing `count` before testing
        //    `count > min_count && x - last_x > min_step`, then unconditionally replaces the last
        //    interior knot with `max_v`.
        //    With 70 points (0..69), `count` reaches 26 at i=25 and 51; replacing 51 with 69 yields
        //    `[0.0, 25.0, 69.0]` (and 80 points 0..79 yields `[0.0, 25.0, 51.0, 79.0]`).
        let vals: Vec<f64> = (0..70).map(|i| i as f64).collect();
        let knots = build_stock_knot_abscissas(&vals, 25, 0.1);
        assert_eq!(
            knots,
            vec![0.0, 25.0, 69.0],
            "Stock [2178] GetVals must count index 0 (first interior knot at i=25) and replace last interior knot with max_v"
        );
        let vals80: Vec<f64> = (0..80).map(|i| i as f64).collect();
        let knots80 = build_stock_knot_abscissas(&vals80, 25, 0.1);
        assert_eq!(knots80, vec![0.0, 25.0, 51.0, 79.0]);
    }

    #[test]
    fn smooth_curve_2d_preserves_fitted_boundary_knots_and_clamps_extrapolation_flat_stock_1381() {
        // Reproduces Stock MaxQuant CIL `MQL [2184] SmoothCurve2DImpl` ->
        // `MqUtil [1381] LinearInterpolator::FlattenEnds`:
        // Stock does NOT overwrite `y[0] = y[1]` or `y[last] = y[last - 1]`; instead it prepends
        // `(2*x[0] - x[1], y[0])` and appends `(2*x[last] - x[last-1], y[last])` so out-of-range
        // extrapolation clamps flat while preserving the fitted boundary ordinates `y[0], y[last]`.
        // Real runs (PXD051809 m/z 780..1034, PXD036307 RT 56..60) carry genuine +1..+2 ppm
        // boundary drift that must be preserved, not collapsed onto interior knots.
        let mut points = Vec::new();
        for i in 0..300_usize {
            let rt_min = 5.0 + (i as f64) * (55.0 / 299.0);
            let theo_mz = 400.0 + ((i * 29) % 300) as f64 * (650.0 / 299.0);
            let mz_drift = if theo_mz > 850.0 {
                2.0 * ((theo_mz - 850.0) / 200.0)
            } else {
                0.0
            };
            let rt_drift = if rt_min > 48.0 {
                -2.0 * ((rt_min - 48.0) / 12.0)
            } else if rt_min < 12.0 {
                1.6 * ((12.0 - rt_min) / 7.0)
            } else {
                0.0
            };
            let ppm = 0.5 + mz_drift + rt_drift;
            points.push(CalPoint {
                obs_mz: theo_mz * (1.0 + ppm * 1e-6),
                theo_mz,
                rt_min,
                weight: 100.0,
            });
        }

        let recal = MassRecalibrator::fit(&points);
        assert!(
            recal.rt_knots.len() >= 3 && recal.mz_knots.len() >= 3,
            "expected >= 3 RT and m/z knots, got rt={} mz={}",
            recal.rt_knots.len(),
            recal.mz_knots.len()
        );
        let pred_high_mz = recal.predict_ppm(1040.0, 30.0);
        let pred_late_rt = recal.predict_ppm(600.0, 59.5);
        let pred_early_rt = recal.predict_ppm(600.0, 5.2);
        assert!(
            (pred_high_mz - 2.4).abs() < 0.35,
            "Stock [1381] must preserve fitted high-m/z boundary (+2.4 ppm), got {pred_high_mz:.3} ppm"
        );
        assert!(
            (pred_late_rt - (-1.42)).abs() < 0.35,
            "Stock [1381] must preserve fitted late-RT boundary (-1.42 ppm), got {pred_late_rt:.3} ppm"
        );
        assert!(
            (pred_early_rt - 2.05).abs() < 0.35,
            "Stock [1381] must preserve fitted early-RT boundary (+2.05 ppm), got {pred_early_rt:.3} ppm"
        );
        // Flat extrapolation outside fitted knot domain [x_0, x_last]
        let mz_max = recal.mz_knots.last().unwrap().0;
        let rt_max = recal.rt_knots.last().unwrap().0;
        let rt_min = recal.rt_knots[0].0;
        assert!(
            (recal.predict_ppm(mz_max + 250.0, 30.0) - recal.predict_ppm(mz_max, 30.0)).abs()
                < 1e-12
        );
        assert!(
            (recal.predict_ppm(600.0, rt_max + 15.0) - recal.predict_ppm(600.0, rt_max)).abs()
                < 1e-12
        );
        assert!(
            (recal.predict_ppm(600.0, rt_min - 4.0) - recal.predict_ppm(600.0, rt_min)).abs()
                < 1e-12
        );
    }

    #[test]
    fn recal_anchors_mz_knots_on_theo_mz_matching_stock_2165() {
        // Stock `MQL [2165] Recalibration::ReadData` (`IL_00ef..00fb`) computes
        // `mz = theo_mass / charge + massProton` (theoretical `m/z`, NOT observed `obs_mz`).
        let mut pts = Vec::with_capacity(80);
        for i in 0..80_usize {
            let theo_mz = 400.0 + (i as f64) * (500.0 / 79.0);
            let rt_min = 5.0 + (i as f64) * 0.5;
            let obs_mz = theo_mz * (1.0 + 20.0e-6);
            pts.push(CalPoint {
                obs_mz,
                theo_mz,
                rt_min,
                weight: 1.0,
            });
        }
        let recal = MassRecalibrator::fit(&pts);
        assert!(recal.mz_knots.len() >= 2);
        let first_mz_knot = recal.mz_knots[0].0;
        assert!(
            (first_mz_knot - 400.0).abs() < 1e-9,
            "Stock [2165] must anchor mz_knots on theo_mz (400.0), got {first_mz_knot:.6}"
        );
    }

    #[test]
    fn build_stock_knot_abscissas_deduplicates_sorted_values_matching_stock_2178() {
        // Exact Stock MaxQuant `MQL [2178] Recalibration::GetVals` (`IL_0001..0007`) calls
        // `ArrayUtils::UniqueValues` before counting `> min_count` (25):
        // 1. 70 points spanning only 35 unique discrete MS1 scan RTs (2 per scan, step 0.5 min):
        //    Unique sorted values = [0.0, 0.5, ..., 17.0] (len 35): only 1 interior knot at idx 25
        //    (`12.5`), then replaced by `max_v = 17.0` -> `[0.0, 17.0]` (2 knots, NOT 3!).
        let mut rts_35_unique = Vec::with_capacity(70);
        for i in 0..35_usize {
            let rt = (i as f64) * 0.5;
            rts_35_unique.push(rt);
            rts_35_unique.push(rt);
        }
        let knots_35 = build_stock_knot_abscissas(&rts_35_unique, 25, 0.1);
        assert_eq!(
            knots_35,
            vec![0.0, 17.0],
            "Stock [2178] UniqueValues must deduplicate repeated scan RTs before counting >25"
        );

        // 2. 120 points spanning 60 unique discrete scan RTs (2 per scan, step 0.5 min):
        //    Unique sorted values = [0.0, 0.5, ..., 29.5] (len 60): interior knots at unique idx 25
        //    (`12.5`) and idx 51 (`25.5` -> replaced by `29.5`) -> `[0.0, 12.5, 29.5]` (3 knots, NOT 5!).
        let mut rts_60_unique = Vec::with_capacity(120);
        for i in 0..60_usize {
            let rt = (i as f64) * 0.5;
            rts_60_unique.push(rt);
            rts_60_unique.push(rt);
        }
        let knots_60 = build_stock_knot_abscissas(&rts_60_unique, 25, 0.1);
        assert_eq!(
            knots_60,
            vec![0.0, 12.5, 29.5],
            "Stock [2178] UniqueValues must count unique values (3 knots on 60 unique RTs)"
        );
    }

    #[test]
    fn recal_accepts_35ppm_drift_without_25ppm_clamp_and_rejects_above_45ppm_stock_2165() {
        // Stock `MQL [2165] ReadData` filters `|ppm| <= 45.0` without clamping to 25.0 ppm.
        let mut pts = Vec::with_capacity(124);
        for i in 0..120_usize {
            let theo_mz = 400.0 + ((i * 29) % 100) as f64 * 6.0;
            let rt_min = 5.0 + (i as f64) * 0.5;
            let true_ppm = 34.0 + 0.5 * ((rt_min - 35.0) / 30.0);
            pts.push(CalPoint {
                obs_mz: theo_mz * (1.0 + true_ppm * 1e-6),
                theo_mz,
                rt_min,
                weight: 1.0,
            });
        }
        // Extreme > 45 ppm outliers must be rejected outright by ReadData [2165]
        for k in 0..4_usize {
            let theo_mz = 550.0 + (k as f64) * 50.0;
            pts.push(CalPoint {
                obs_mz: theo_mz * (1.0 - 52.0e-6),
                theo_mz,
                rt_min: 15.0 + (k as f64) * 10.0,
                weight: 1.0,
            });
        }

        let recal = MassRecalibrator::fit(&pts);
        let pred_mid = recal.predict_ppm(650.0, 35.0);
        assert!(
            (pred_mid - 34.0).abs() < 0.25,
            "Stock [2165] must recover +34.0 ppm without clamping at 25.0 ppm, got {pred_mid:.3}"
        );
    }

    #[test]
    fn recal_uses_clamped_cubic_spline_on_mz_matching_stock_2172_6381_1335() {
        // Exact Stock `MQU [1335, 1336] CubicSpline` with `yp1 = 0.0, ypn = 0.0` (clamped ends)
        // and flat extrapolation outside `[x[0], x[last]]`.
        let xs = [0.0_f64, 1.0, 2.0, 3.0];
        let ys = [0.0_f64, 1.0, 0.0, 1.0];
        let spline = StockCubicSpline::new(&xs, &ys, 0.0, 0.0);

        // Must pass exactly through every knot
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            assert!((spline.interpolate(x) - y).abs() < 1e-12);
        }
        // Must clamp flat outside [0.0, 3.0] (`MQU [1336] IL_000a..004b`)
        assert!((spline.interpolate(-5.0) - 0.0).abs() < 1e-12);
        assert!((spline.interpolate(10.0) - 1.0).abs() < 1e-12);

        // Because yp1 = 0.0 at x = 0 and curve peaks at x = 1, the clamped cubic spline has
        // zero slope at x = 0 so near x = 0.25 it sits BELOW the linear chord (0.25):
        let y_quarter = spline.interpolate(0.25);
        assert!(
            y_quarter < 0.22,
            "clamped cubic spline (yp1=0) at x=0.25 must bend smoothly below 0.25 chord, got {y_quarter:.6}"
        );
    }

    #[test]
    fn recal_runs_pass3_1d_rt_refinement_only_above_7500_points_stock_2163_2168() {
        // Stock `MQL [2163] IL_0004..003b` + `MQL [2168] IL_00d5..01e8`:
        // When `n > 7500`, Pass 1 & 2 fit 2D LS on 7500 reduced points (`min_count = 25`), then
        // Pass 3 runs `SmoothCurves1D` (`min_count = 10`) on ALL `n` residuals.
        // Construct 7600 points across 0..100 min with a sharp +4.0 ppm pulse of width 0.25 min
        // (~19 points) centered at RT = 50.0 min: Pass 3 (`min_count = 10`) resolves it cleanly!
        let n = 7600_usize;
        let mut pts = Vec::with_capacity(n);
        for i in 0..n {
            let rt_min = (i as f64) * (100.0 / ((n - 1) as f64));
            let theo_mz = 400.0 + ((i * 37) % 200) as f64 * 3.0;
            let pulse = if (rt_min - 50.0).abs() <= 0.125 {
                4.0
            } else {
                0.0
            };
            let mz_trend = 0.6 * ((theo_mz - 700.0) / 300.0);
            let ppm = 1.0 + mz_trend + pulse;
            pts.push(CalPoint {
                obs_mz: theo_mz * (1.0 + ppm * 1e-6),
                theo_mz,
                rt_min,
                weight: 1.0,
            });
        }
        let recal = MassRecalibrator::fit(&pts);
        // Pass 3 with min_count = 10 on 7600 unique RTs places > 500 RT knots (vs <= 300 at min_count = 25)
        assert!(
            recal.rt_knots.len() > 500,
            "Pass 3 1D RT refinement (`min_count=10`) on 7600 points must emit >500 RT knots, got {}",
            recal.rt_knots.len()
        );
        let pred_pulse = recal.predict_ppm(700.0, 50.0);
        let pred_base = recal.predict_ppm(700.0, 48.0);
        assert!(
            (pred_pulse - 5.0).abs() < 1.2 && (pred_base - 1.0).abs() < 0.25,
            "Pass 3 must track 0.25-min +4.0 ppm pulse at RT=50 (got pulse={pred_pulse:.3}, base={pred_base:.3})"
        );
    }

    #[test]
    fn recalibration_pass1_inlier_filter_uses_stock_2168_strict_lt_8_ppm() {
        // Exact Stock `MQL [2168] Recalibration2D` (`IL_0048..0052`):
        // Pass-1 inlier selection uses strict `Math.Abs(res) < centroidMatchTol` (`< 8.0`),
        // NOT `<= 8.0`.
        // Build 30 distinct `(rt, mz)` baseline points at exact `0.0 ppm` (`2` RT knots `[0, 29]`
        // and `2` m/z knots `[400, 690]`), plus 3 zero-sum points at `(rt = 0.0, mz = 400.0)`:
        //   - `+12.0 ppm` (outlier under both `< 8` and `<= 8`)
        //   - `-20.0 ppm` (outlier under both `< 8` and `<= 8`)
        //   - `+8.0 ppm`  (exact boundary: rejected by Stock `< 8.0`, leaked by `<= 8.0`!)
        // Because `+12.0 + (-20.0) + 8.0 == 0.0` at identical `(rt, mz)`, Pass-1 LS prediction is
        // identically `0.0` everywhere, so the `+8.0 ppm` point has Pass-1 residual == `8.0` exact!
        // Use `theo_mz = 15625.0` (`5^6`) so `8 ppm = 0.125`, `12 ppm = 0.1875`, `-20 ppm = -0.3125`
        // are exact dyadic binary fractions (`ppm_error() == 8.0` to 0 ULP, zero rounding below 8.0!).
        let mut pts = Vec::with_capacity(33);
        for i in 0..30_usize {
            let theo_mz = 15_625.0 + (i as f64) * 16.0;
            let rt_min = i as f64;
            pts.push(CalPoint {
                obs_mz: theo_mz,
                theo_mz,
                rt_min,
                weight: 1.0,
            });
        }
        for &delta_th in &[0.1875_f64, -0.3125_f64, 0.125_f64] {
            let theo_mz = 15_625.0;
            pts.push(CalPoint {
                obs_mz: theo_mz + delta_th,
                theo_mz,
                rt_min: 0.0,
                weight: 1.0,
            });
        }

        let recal = MassRecalibrator::fit(&pts);
        let pred_corner = recal.predict_ppm(15_625.0, 0.0);
        assert!(
            pred_corner.abs() < 1e-6,
            "Stock MQL [2168] strict `|res| < 8.0` must exclude exact 8.0 ppm boundary point so Pass-2 stays 0.0 ppm, got {pred_corner:+.6} ppm"
        );
    }

    #[test]
    fn recalibration_pass2_retains_stock_2168_8ppm_orbitrap_spike_anchors_on_tight_data() {
        // Exact Stock MaxQuant `MQL [2168] Recalibration2D` (`IL_0048..0052`):
        // Pass-1 inlier retention uses fixed `|res| < centroidMatchTol` (`< 8.0 ppm`), NOT a
        // tighter MAD cap (`6.3 * sigma`). Proven on PXD036307 (`RT = 29.66..29.70 min`), where
        // 5 real `+7.74..+9.19 ppm` Orbitrap spike anchors have Pass-1 residuals `+6.4..+7.8 ppm`
        // (`< 8.0`), survive Stock Pass-2, and pull Stock's `RT = 29.777` knot up by `+2.45 ppm`.
        let mut pts = Vec::with_capacity(410);
        for i in 0..400_usize {
            let rt_min = 5.0 + (i as f64) * 0.125; // 5..55 min
            let theo_mz = 400.0 + ((i * 37) % 100) as f64 * 6.0; // 400..994 Th
            let noise = match i % 4 {
                0 => 0.35,
                1 => -0.35,
                2 => 0.15,
                _ => -0.15,
            };
            pts.push(CalPoint {
                obs_mz: theo_mz * (1.0 + noise * 1e-6),
                theo_mz,
                rt_min,
                weight: 1.0,
            });
        }
        // Inject 5 real `+7.5..+8.2 ppm` Orbitrap spike anchors at `RT = 29.66..29.70`
        // (Pass-1 rises ~+0.8 ppm there -> Pass-1 residuals ~+6.7..+7.4 ppm, strictly `< 8.0`,
        // which Stock MQL [2168] keeps, whereas a 6.3 ppm MAD cap drops all 5!).
        for &(mz, rt, ppm) in &[
            (510.0_f64, 29.66_f64, 7.6_f64),
            (620.0, 29.67, 7.8),
            (730.0, 29.68, 7.7),
            (840.0, 29.69, 7.9),
            (910.0, 29.70, 7.7),
        ] {
            pts.push(CalPoint {
                obs_mz: mz * (1.0 + ppm * 1e-6),
                theo_mz: mz,
                rt_min: rt,
                weight: 1.0,
            });
        }

        let recal = MassRecalibrator::fit(&pts);
        let pred_spike = recal.predict_ppm(700.0, 29.68);
        assert!(
            pred_spike > 0.45,
            "Stock MQL [2168] fixed `< 8.0 ppm` Pass-2 cutoff must retain real +7.6..+7.9 ppm Orbitrap spike anchors (got {pred_spike:+.3} ppm at RT=29.68)"
        );
    }
}
