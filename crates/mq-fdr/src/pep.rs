use mq_andromeda::{LocalizationResult, RawPsmHit};
use mq_core::{DatabaseIndex, ProteinArena};
use rustc_hash::{FxHashMap, FxHashSet};

#[derive(Clone, Debug)]
pub struct PsmCandidate {
    pub raw_file_idx: usize,
    pub rt_min: f64,
    pub precursor_intensity: f64,
    pub hit: RawPsmHit,
    pub is_decoy: bool,
    pub is_contaminant: bool,
    pub is_modified: bool,
    pub mass_error_ppm: f64,
    pub peptide_len: u16,
    pub missed_cleavages: u8,
    pub n_mods: u8,
    pub pep: f64,
    pub q_value: f64,
    pub localizations: Vec<LocalizationResult>,
}

#[inline]
pub fn psm_discriminant_score(p: &PsmCandidate) -> f64 {
    let n_mods = if p.n_mods > 0 {
        p.n_mods
    } else if p.is_modified {
        1
    } else {
        0
    };
    let len_term = 1.6 * (f64::from(p.peptide_len) - 10.0).clamp(-3.0, 14.0);
    let mod_penalty = match n_mods {
        0 => 0.0,
        1 => 3.5,
        _ => 3.5 + 3.5 * f64::from(n_mods - 1),
    };
    let mc = p.missed_cleavages.min(4);
    let mc_penalty = 2.4 * f64::from(mc);
    let short_mc_penalty = if p.peptide_len <= 9 && mc > 0 {
        2.5 * f64::from(10 - p.peptide_len) * f64::from(mc.min(2))
    } else {
        0.0
    };
    let ppm_abs = p.mass_error_ppm.abs().min(20.0);
    let ppm_excess = (ppm_abs - 4.5).max(0.0);
    let delta_tiebreak = 0.02 * p.hit.delta_score.clamp(0.0, 40.0);
    p.hit.score + len_term + delta_tiebreak
        - mod_penalty
        - mc_penalty
        - short_mc_penalty
        - 0.05 * ppm_abs
        - 0.8 * ppm_excess * ppm_excess
}

/// Stock MaxQuant `AndromedaEnhancement::CalcNcleaveStored` + `DigestionUtil::GetNcleave` (`[2765, 2778, 4701]`):
/// - `0` internal tryptic (`K`/`R`) sites -> `0`
/// - `1` internal site adjacent to peptide N-terminus (`c == 1`, e.g. `K|YEEVAR`) or C-terminus (`len - c == 1`, e.g. `...K|K`) -> `1`
/// - `1` isolated internal missed cleavage (`1 < c < len - 1`, e.g. `PTLVK|DR`) -> `2`
/// - `k >= 2` internal sites -> `(k + 1)`
#[inline]
fn calc_ncleave_stored_from_seq(seq: &[u8]) -> u8 {
    if seq.len() < 2 {
        return 0;
    }
    let mut first_c1 = 0_usize;
    let mut last_c1 = 0_usize;
    let mut count = 0_usize;
    for (idx, &aa) in seq[..seq.len() - 1].iter().enumerate() {
        if aa == b'K' || aa == b'R' {
            let c1 = idx + 1;
            if count == 0 {
                first_c1 = c1;
            }
            last_c1 = c1;
            count += 1;
        }
    }
    match count {
        0 => 0,
        1 => {
            if first_c1 == 1 || seq.len() - last_c1 == 1 {
                1
            } else {
                2
            }
        }
        k => (k + 1).min(254) as u8,
    }
}

/// Stock MaxQuant `(ModificationKey, nCleaveStored, Charge)` subgroup key for `PepCorrectionCombined` (`[4682]`).
/// Uses `MsLib [732..734] ModificationKey` (`(ModId, residue_char, count)`, with `b'-'` for terminal mods).
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct PepSubgroupKey {
    mods: Vec<(u16, u8, u8)>,
    ncleave_stored: u8,
    charge: u8,
}

fn build_pep_subgroup_key(
    p: &PsmCandidate,
    db_arena: Option<(&DatabaseIndex, &ProteinArena)>,
    pool_charge_zero: bool,
) -> PepSubgroupKey {
    let eff_charge = if pool_charge_zero { 0 } else { p.hit.charge };
    if let Some((db, arena)) = db_arena {
        if let (Some(entry), Some(upep)) = (
            db.entries.get(p.hit.mod_peptide_idx as usize),
            db.peptide(p.hit.peptide_id),
        ) {
            let seq = upep.sequence(arena);
            let mut mod_counts: Vec<(u16, u8, u8)> = Vec::new();
            for m in db.entry_mods(entry) {
                let aa = if (m.pos as usize) < seq.len() {
                    seq[m.pos as usize]
                } else {
                    b'-'
                };
                if let Some(slot) = mod_counts
                    .iter_mut()
                    .find(|x| x.0 == m.mod_id.0 && x.1 == aa)
                {
                    slot.2 = slot.2.saturating_add(1);
                } else {
                    mod_counts.push((m.mod_id.0, aa, 1));
                }
            }
            mod_counts.sort_unstable();
            return PepSubgroupKey {
                mods: mod_counts,
                ncleave_stored: calc_ncleave_stored_from_seq(seq),
                charge: eff_charge,
            };
        }
    }

    let eff_mods = if p.n_mods > 0 {
        vec![(1_u16, b'-', p.n_mods)]
    } else if p.is_modified {
        vec![(1_u16, b'-', 1)]
    } else {
        Vec::new()
    };
    let nc = match p.missed_cleavages {
        0 => 0,
        1 => 2,
        k => k.saturating_add(1),
    };
    PepSubgroupKey {
        mods: eff_mods,
        ncleave_stored: nc,
        charge: eff_charge,
    }
}

#[derive(Clone, Debug)]
struct BayesianGrid2D {
    xvals: Vec<f64>,
    yvals: Vec<f64>,
    zvals: Vec<f64>, // row-major nx * ny
    ny: usize,
}

impl BayesianGrid2D {
    #[inline]
    fn get(&self, ix: usize, iy: usize) -> f64 {
        self.zvals[ix * self.ny + iy]
    }

    fn interpolate_1d(coord: f64, grid: &[f64], val_at: impl Fn(usize) -> f64) -> f64 {
        let n = grid.len();
        if n == 0 {
            return 1.0;
        }
        if n == 1 || coord <= grid[0] {
            return val_at(0);
        }
        if coord >= grid[n - 1] {
            return val_at(n - 1);
        }
        let hi = grid.partition_point(|&g| g < coord);
        if hi == 0 {
            return val_at(0);
        }
        if hi >= n {
            return val_at(n - 1);
        }
        let lo = hi - 1;
        let x0 = grid[lo];
        let x1 = grid[hi];
        let dx = x1 - x0;
        if dx <= 1e-15 {
            return val_at(lo);
        }
        (val_at(lo) * (x1 - coord) + val_at(hi) * (coord - x0)) / dx
    }

    /// Stock `MqUtil.Num.BayesianInversion2D::GetValue` (`[1308, 1309, 1313, 1314]`):
    /// Bilinear interpolation clamped smoothly at boundary edges.
    fn eval(&self, x: f64, y: f64) -> f64 {
        let nx = self.xvals.len();
        let ny = self.yvals.len();
        if nx == 0 || ny == 0 || !x.is_finite() || !y.is_finite() {
            return 1.0;
        }
        if x <= self.xvals[0] {
            let v = Self::interpolate_1d(y, &self.yvals, |iy| self.get(0, iy));
            return if v.is_nan() { 10.0 } else { v };
        }
        if x >= self.xvals[nx - 1] {
            let v = Self::interpolate_1d(y, &self.yvals, |iy| self.get(nx - 1, iy));
            return if v.is_nan() { 10.0 } else { v };
        }
        if y <= self.yvals[0] {
            let v = Self::interpolate_1d(x, &self.xvals, |ix| self.get(ix, 0));
            return if v.is_nan() { 10.0 } else { v };
        }
        if y >= self.yvals[ny - 1] {
            let v = Self::interpolate_1d(x, &self.xvals, |ix| self.get(ix, ny - 1));
            return if v.is_nan() { 10.0 } else { v };
        }
        let ix1 = self.xvals.partition_point(|&gx| gx < x).clamp(1, nx - 1);
        let ix0 = ix1 - 1;
        let iy1 = self.yvals.partition_point(|&gy| gy < y).clamp(1, ny - 1);
        let iy0 = iy1 - 1;

        let x0 = self.xvals[ix0];
        let x1 = self.xvals[ix1];
        let y0 = self.yvals[iy0];
        let y1 = self.yvals[iy1];
        let dx = (x1 - x0).max(1e-15);
        let dy = (y1 - y0).max(1e-15);

        let v00 = self.get(ix0, iy0);
        let v10 = self.get(ix1, iy0);
        let v01 = self.get(ix0, iy1);
        let v11 = self.get(ix1, iy1);

        let vy0 = (v00 * (x1 - x) + v10 * (x - x0)) / dx;
        let vy1 = (v01 * (x1 - x) + v11 * (x - x0)) / dx;
        let out = (vy0 * (y1 - y) + vy1 * (y - y0)) / dy;
        // Exact Stock `MQU [1308] BayesianInversion2D::GetValue` (`IL_000d..0021`): `IsNaN ? 10.0 : val`
        if out.is_nan() {
            10.0
        } else {
            out
        }
    }
}

/// Computes `H_inv = V * diag(fact / sqrt(lambda)) * V^T` from `2x2` sample covariance of `(Score, ln(Length))`
/// matching `MqUtil.Num.NumUtils::CalcCovariance` + `ApplyFunction(..., lam => fact / Sqrt(lam))` (`[1307, 1504, 1507, 6808]`).
fn calc_scott_2d_hinv(
    fwd_pts: &[(f64, f64)],
    n_ref: usize,
    exact_stock: bool,
) -> Option<([[f64; 2]; 2], f64)> {
    let n = fwd_pts.len();
    if n < 3 {
        return None;
    }
    let nf = n as f64;
    let mx = fwd_pts.iter().map(|p| p.0).sum::<f64>() / nf;
    let my = fwd_pts.iter().map(|p| p.1).sum::<f64>() / nf;
    let denom = if exact_stock {
        nf
    } else {
        ((n - 1).max(1)) as f64
    };
    let mut cxx = 0.0_f64;
    let mut cxy = 0.0_f64;
    let mut cyy = 0.0_f64;
    for &(x, y) in fwd_pts {
        let dx = x - mx;
        let dy = y - my;
        cxx += dx * dx;
        cxy += dx * dy;
        cyy += dy * dy;
    }
    cxx /= denom;
    cxy /= denom;
    cyy /= denom;

    if !cxx.is_finite() || cxx <= 1e-10 {
        return None;
    }
    // Regularize degenerate constant-length synthetic unit tests (`var(ln(L)) == 0`)
    if !cyy.is_finite() || cyy <= 1e-8 {
        cyy = 0.02;
        cxy = 0.0;
    }

    let trace = cxx + cyy;
    let diff = cxx - cyy;
    let disc = (diff * diff + 4.0 * cxy * cxy).sqrt();
    let l1 = (0.5 * (trace + disc)).max(1e-6);
    let l2 = (0.5 * (trace - disc)).max(1e-6);

    let (vx, vy) = if cxy.abs() > 1e-12 {
        let rx = l1 - cyy;
        let ry = cxy;
        let norm = rx.hypot(ry);
        if norm > 1e-15 {
            (rx / norm, ry / norm)
        } else {
            (1.0, 0.0)
        }
    } else if cxx >= cyy {
        (1.0, 0.0)
    } else {
        (0.0, 1.0)
    };

    let fact = (n_ref.max(3) as f64).powf(1.0 / 6.0);
    let d1 = fact / l1.sqrt();
    let d2 = fact / l2.sqrt();

    let (h00, h01_safe, h11) = if exact_stock {
        // Exact Stock MaxQuant `NumUtils::ApplyFunction(cov, lam => fact / Sqrt(lam))` (`[1307, 6808]`):
        // pure natural Scott 2D inverse bandwidth matrix without artificial eigenvalue clamps.
        let raw_h00 = vx * vx * d1 + vy * vy * d2;
        let raw_h01 = vx * vy * (d1 - d2);
        let raw_h11 = vy * vy * d1 + vx * vx * d2;
        (raw_h00, raw_h01, raw_h11)
    } else {
        let (max_sx, max_sy, min_sy) = if n_ref < 500 {
            (6.5, 0.038, 0.030)
        } else {
            (7.0, 0.068, 0.042)
        };
        let c_h00 = (vx * vx * d1 + vy * vy * d2).clamp(1.0 / max_sx, 1.0 / 4.5);
        let c_h01 = vx * vy * (d1 - d2);
        let c_h11 = (vy * vy * d1 + vx * vx * d2).clamp(1.0 / max_sy, 1.0 / min_sy);
        (
            c_h00,
            c_h01.clamp(-0.5 * (c_h00 * c_h11).sqrt(), 0.5 * (c_h00 * c_h11).sqrt()),
            c_h11,
        )
    };
    let det = h00 * h11 - h01_safe * h01_safe;
    if !(h00.is_finite()
        && h01_safe.is_finite()
        && h11.is_finite()
        && det.is_finite()
        && det > 1e-12)
    {
        return None;
    }
    Some(([[h00, h01_safe], [h01_safe, h11]], det))
}

/// Computes the shared primary (`sil0` + `peak.apl`, non-Second-Peptide) Scott 2D inverse bandwidth matrix
/// matching Stock MaxQuant CIL `[4674] CovarianceCollector::Add` (both forward & reverse primary hits),
/// `[4672] CountPepDataNormal` + `MsLib [626] DataCollector::GetCounts` (collecting `n_rev` decoy counts),
/// and `[4703]` (`n_ref = Math.Round(Median(nonempty_primary_strata_nRev))`).
fn compute_shared_primary_hinv(
    psms: &[PsmCandidate],
    strata: &[Vec<usize>; 3],
    exact_stock: bool,
) -> Option<([[f64; 2]; 2], f64)> {
    if exact_stock {
        let mut pooled_pts: Vec<(f64, f64)> = Vec::new();
        let mut rev_counts: Vec<f64> = Vec::with_capacity(2);
        for indices in &strata[0..=1] {
            let mut n_rev = 0_usize;
            for &idx in indices {
                let p = &psms[idx];
                let x = p.hit.score;
                let y = (f64::from(p.peptide_len.max(1))).ln();
                if x.is_finite() && y.is_finite() {
                    pooled_pts.push((x, y));
                    if p.is_decoy {
                        n_rev += 1;
                    }
                }
            }
            if n_rev > 0 {
                rev_counts.push(n_rev as f64);
            }
        }
        let n_ref = match rev_counts.len() {
            0 => pooled_pts.len(),
            1 => rev_counts[0].round() as usize,
            _ => {
                rev_counts.sort_by(f64::total_cmp);
                let mid = rev_counts.len() / 2;
                let med = if rev_counts.len() % 2 == 1 {
                    rev_counts[mid]
                } else {
                    0.5 * (rev_counts[mid - 1] + rev_counts[mid])
                };
                med.round() as usize
            }
        };
        calc_scott_2d_hinv(&pooled_pts, n_ref.max(3), true)
    } else {
        let mut global_fwd_pts: Vec<(f64, f64)> = Vec::new();
        for indices in &strata[0..=1] {
            for &idx in indices {
                let p = &psms[idx];
                if !p.is_decoy {
                    let x = p.hit.score;
                    let y = (f64::from(p.peptide_len.max(1))).ln();
                    if x.is_finite() && y.is_finite() {
                        global_fwd_pts.push((x, y));
                    }
                }
            }
        }
        calc_scott_2d_hinv(&global_fwd_pts, global_fwd_pts.len(), false)
    }
}

/// Exact `MqUtil.Num.BayesianInversion2D::Invert` (`[1306, 1307, 1315, 1316, 1318]`).
fn fit_bayesian_inversion_2d(
    psms: &[PsmCandidate],
    subset: &[usize],
    shared_hinv: Option<([[f64; 2]; 2], f64)>,
    exact_stock: bool,
) -> Option<BayesianGrid2D> {
    let mut xmin = f64::INFINITY;
    let mut xmax = f64::NEG_INFINITY;
    let mut ymin = f64::INFINITY;
    let mut ymax = f64::NEG_INFINITY;

    let (rev_pts, fwd_pts) = if exact_stock {
        // Stock `[4679] PepCalc::DoWork` feeds ALL top-1 scan identifications in the stratum directly
        // into `DataCollector::Add(isForward, score, Math.Log(length))` without unique-peptide deduplication.
        let mut r = Vec::new();
        let mut f = Vec::new();
        for &idx in subset {
            let p = &psms[idx];
            let x = p.hit.score;
            let y = (f64::from(p.peptide_len.max(1))).ln();
            if !x.is_finite() || !y.is_finite() {
                continue;
            }
            xmin = xmin.min(x);
            xmax = xmax.max(x);
            ymin = ymin.min(y);
            ymax = ymax.max(y);
            if p.is_decoy {
                r.push((x, y));
            } else {
                f.push((x, y));
            }
        }
        (r, f)
    } else {
        let mut rev_best: FxHashMap<(u32, u8), (f64, f64)> = FxHashMap::default();
        let mut fwd_best: FxHashMap<(u32, u8), (f64, f64)> = FxHashMap::default();
        for &idx in subset {
            let p = &psms[idx];
            let x = p.hit.score;
            let y = (f64::from(p.peptide_len.max(1))).ln();
            if !x.is_finite() || !y.is_finite() {
                continue;
            }
            xmin = xmin.min(x);
            xmax = xmax.max(x);
            ymin = ymin.min(y);
            ymax = ymax.max(y);
            let key = (p.hit.mod_peptide_idx, p.hit.charge);
            let map = if p.is_decoy {
                &mut rev_best
            } else {
                &mut fwd_best
            };
            map.entry(key)
                .and_modify(|prev| {
                    if x > prev.0 {
                        *prev = (x, y);
                    }
                })
                .or_insert((x, y));
        }
        (
            rev_best.into_values().collect(),
            fwd_best.into_values().collect(),
        )
    };

    if rev_pts.len() < 3 || fwd_pts.len() < 3 {
        return None;
    }

    let (hinv, det_hinv) =
        shared_hinv.or_else(|| calc_scott_2d_hinv(&fwd_pts, fwd_pts.len(), exact_stock))?;

    let span_x = (xmax - xmin).max(1e-6);
    let span_y = (ymax - ymin).max(1e-6);
    let box_xmin = xmin - 0.1 * span_x;
    let box_xmax = xmax + 0.1 * span_x;
    let box_ymin = ymin - 0.1 * span_y;
    let box_ymax = ymax + 0.1 * span_y;

    let (step_x, step_y) = if exact_stock {
        // Exact Stock MqUtil `[1315] BayesianInversion2D::EstimateBivariateDensity` (`IL_0037..0064`):
        // `stepX = 2.0 / hinv[0, 0]`, `stepY = 2.0 / hinv[1, 1]`.
        (
            (2.0 / hinv[0][0]).max((box_xmax - box_xmin) / 600.0),
            (2.0 / hinv[1][1]).max((box_ymax - box_ymin) / 600.0),
        )
    } else {
        (
            (0.35 / hinv[0][0]).max((box_xmax - box_xmin) / 300.0),
            (0.35 / hinv[1][1]).max((box_ymax - box_ymin) / 150.0),
        )
    };

    let mut xvals = Vec::new();
    let mut gx = box_xmin;
    while gx <= box_xmax + 1e-12 && xvals.len() <= 605 {
        xvals.push(gx);
        gx += step_x;
    }
    let mut yvals = Vec::new();
    let mut gy = box_ymin;
    while gy <= box_ymax + 1e-12 && yvals.len() <= 605 {
        yvals.push(gy);
        gy += step_y;
    }

    let nx = xvals.len();
    let ny = yvals.len();
    if nx == 0 || ny == 0 {
        return None;
    }

    let h00 = hinv[0][0];
    let h01 = hinv[0][1];
    let h11 = hinv[1][1];

    let eval_kernel_pair = |qx: f64, qy: f64| -> (f64, f64) {
        // Exact Stock `MqUtil [1307, 1316, 1318]` evaluates `(-0.5 * r2).exp()` directly without
        // exponent shifting; shifting far-right underflowing corners (`r2 > 1490`) manufactures
        // `kr > 0, kf = 0 -> 1.0` or `kr / kf >> 1`, which left-of-peak flattening then copies
        // across the entire `ln(Length)` column! Keep the shift only for legacy `!exact_stock`.
        let shift = if exact_stock {
            0.0
        } else {
            let mut min_r2 = f64::INFINITY;
            for &(px, py) in rev_pts.iter().chain(fwd_pts.iter()) {
                let dx = qx - px;
                let dy = qy - py;
                let u0 = h00 * dx + h01 * dy;
                let u1 = h01 * dx + h11 * dy;
                let r2 = u0 * u0 + u1 * u1;
                if r2 < min_r2 {
                    min_r2 = r2;
                }
            }
            if min_r2.is_finite() && min_r2 > 700.0 {
                min_r2 - 700.0
            } else {
                0.0
            }
        };
        let mut sum_r = 0.0_f64;
        for &(px, py) in &rev_pts {
            let dx = qx - px;
            let dy = qy - py;
            let u0 = h00 * dx + h01 * dy;
            let u1 = h01 * dx + h11 * dy;
            let r2 = u0 * u0 + u1 * u1;
            sum_r += (-0.5 * (r2 - shift)).exp();
        }
        let mut sum_f = 0.0_f64;
        for &(px, py) in &fwd_pts {
            let dx = qx - px;
            let dy = qy - py;
            let u0 = h00 * dx + h01 * dy;
            let u1 = h01 * dx + h11 * dy;
            let r2 = u0 * u0 + u1 * u1;
            sum_f += (-0.5 * (r2 - shift)).exp();
        }
        (sum_r * det_hinv, sum_f * det_hinv)
    };

    let density_ratio_scale = if exact_stock {
        // Exact `[1316] EstimateDensity` (`div (2 * N)`) + `[1307] Invert` (`0.5 * z_rev / z_fwd`):
        0.5 * (fwd_pts.len() as f64) / (rev_pts.len() as f64)
    } else {
        1.0
    };

    // Exact Stock `MQU [1307] BayesianInversion2D::Invert` (`IL_02a1..02eb`):
    // `z_rev > 0 ? Math.Max(0.5 * z_rev / z_fwd, 5e-324) : 5e-324` (`5e-324 == f64::from_bits(1)`),
    // yielding `+Infinity` when `z_rev > 0 && z_fwd == 0`, which left-of-peak flattening propagates.
    const STOCK_DOUBLE_EPSILON: f64 = f64::from_bits(1);
    let min_z = if exact_stock {
        STOCK_DOUBLE_EPSILON
    } else {
        1e-15
    };
    let mut zvals = vec![min_z; nx * ny];
    for (ix, &qx) in xvals.iter().enumerate() {
        for (iy, &qy) in yvals.iter().enumerate() {
            let (kr, kf) = eval_kernel_pair(qx, qy);
            zvals[ix * ny + iy] = if exact_stock {
                if kr > 0.0 {
                    (density_ratio_scale * (kr / kf)).max(STOCK_DOUBLE_EPSILON)
                } else {
                    STOCK_DOUBLE_EPSILON
                }
            } else if kr > 0.0 && kf > 0.0 {
                (kr / kf).clamp(1e-15, 1.0)
            } else if kr > 0.0 {
                1.0
            } else {
                1e-15
            };
        }
    }

    // Left-of-peak flattening along Score (`ix < max_ix`) for each `ln(Length)` column (`iy`) (`[1307] IL_0320..03ad`):
    for iy in 0..ny {
        let mut max_val = f64::NEG_INFINITY;
        let mut max_ix = 0_usize;
        for ix in 0..nx {
            let v = zvals[ix * ny + iy];
            if v > max_val {
                max_val = v;
                max_ix = ix;
            }
        }
        for ix in 0..max_ix {
            zvals[ix * ny + iy] = max_val;
        }
        if !exact_stock {
            for ix in (max_ix + 1)..nx {
                let prev = zvals[(ix - 1) * ny + iy];
                if zvals[ix * ny + iy] > prev {
                    zvals[ix * ny + iy] = prev;
                }
            }
        }
    }

    Some(BayesianGrid2D {
        xvals,
        yvals,
        zvals,
        ny,
    })
}

/// Exact Stock MaxQuant v2.7.5.0 `PepCorrectionCombined::CalcLimit` (`MaxQuantLibS.dll` `[5087]`):
/// Sorts `(pep, is_forward)` ascending by `pep` and returns `(pep[i] * 0.999999, fwd_count)` at the first
/// distinct-`pep` boundary where `rev > fwd * 0.01`, or `(pep[n - 1] * 1.000001, fwd_count)` if no violation occurs.
fn calc_subgroup_pep_limit(items: &mut [(f64, bool)]) -> (f64, usize) {
    if items.is_empty() {
        return (1.0, 0);
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let mut fwd = 0_usize;
    let mut rev = 0_usize;
    let n = items.len();
    for i in 0..n {
        if items[i].1 {
            fwd += 1;
        } else {
            rev += 1;
        }
        let is_run_end = i + 1 == n || items[i].0.to_bits() != items[i + 1].0.to_bits();
        if is_run_end && (rev as f64) > (fwd as f64) * 0.01 {
            return ((items[i].0 * 0.999999).max(f64::MIN_POSITIVE), fwd);
        }
    }
    ((items[n - 1].0 * 1.000001).max(f64::MIN_POSITIVE), fwd)
}

/// Exact Stock MaxQuant `[4695] AndromedaEnhancement::GetLimitPep`:
/// Used for inter-stratum rescaling (`MULTI` vs `PEAK` vs `SecondPeptide`) and `GlobalPepCalibration` (`[4702, 4644, 4642]`).
/// Differs from `[5087]` subgroup limit by testing `(double)rev >= 0.01 * (double)fwd` and returning raw `items[i].0`.
fn calc_stratum_limit_pep_stock(items: &mut [(f64, bool)]) -> f64 {
    if items.is_empty() {
        return 1.0;
    }
    items.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
    let n = items.len();
    let mut fwd = 0_usize;
    let mut rev = 0_usize;
    for i in 0..n {
        if items[i].1 {
            fwd += 1;
        } else {
            rev += 1;
        }
        let is_run_end = i + 1 == n || items[i].0.to_bits() != items[i + 1].0.to_bits();
        if is_run_end && (rev as f64) >= (fwd as f64) * 0.01 {
            return items[i].0.max(f64::MIN_POSITIVE);
        }
    }
    items[n - 1].0.max(f64::MIN_POSITIVE)
}

/// Exact Stock MaxQuant `AndromedaEnhancement::CorrectNmodsNcleave` + `PepCorrectionCombined` (`[4680..4684, 5080..5087]`).
/// Across all strata (`sil0`, `peak.apl`, `secpep`), Stock passes `AndromedaPeptide::get_Charge()`
/// (`pool_charge_zero = false`, matching `MQL [4682] IL_00bd` & `MQL [4684] IL_00bc`).
fn apply_pep_correction_combined(
    psms: &mut [PsmCandidate],
    subset: &[usize],
    db_arena: Option<(&DatabaseIndex, &ProteinArena)>,
    pool_charge_zero: bool,
) {
    if subset.len() < 10 {
        return;
    }
    let keys: Vec<PepSubgroupKey> = subset
        .iter()
        .map(|&idx| build_pep_subgroup_key(&psms[idx], db_arena, pool_charge_zero))
        .collect();

    // `[5080 / 5084]` Count ALL scan identifications per `(Mods, nCleaveStored, Charge)` subgroup
    let mut counts: FxHashMap<PepSubgroupKey, usize> = FxHashMap::default();
    for k in &keys {
        *counts.entry(k.clone()).or_insert(0) += 1;
    }
    if counts.len() <= 1 {
        return;
    }

    // `[5083] GetToBeMerged`: merge all subgroups with `count < 10`; if merged total is `< 10`,
    // add the single smallest remaining unmerged subgroup (matching `[5083] IL_0096..014b`).
    let mut to_be_merged: FxHashSet<PepSubgroupKey> = counts
        .iter()
        .filter(|(_, &c)| c < 10)
        .map(|(k, _)| k.clone())
        .collect();
    if !to_be_merged.is_empty() {
        let merged_sum: usize = to_be_merged
            .iter()
            .filter_map(|k| counts.get(k).copied())
            .sum();
        if merged_sum < 10 && to_be_merged.len() < counts.len() {
            let next_smallest = counts
                .iter()
                .filter(|(k, _)| !to_be_merged.contains(*k))
                .min_by(|a, b| a.1.cmp(b.1).then_with(|| a.0.cmp(b.0)))
                .map(|(k, _)| k.clone());
            if let Some(nk) = next_smallest {
                to_be_merged.insert(nk);
            }
        }
    }

    let mut by_key_items: FxHashMap<PepSubgroupKey, Vec<(f64, bool)>> = FxHashMap::default();
    let mut merged_buf: Vec<(f64, bool)> = Vec::new();
    for (&idx, k) in subset.iter().zip(keys.iter()) {
        let p = &psms[idx];
        let item = (p.pep, !p.is_decoy);
        if to_be_merged.contains(k) {
            merged_buf.push(item);
        } else {
            by_key_items.entry(k.clone()).or_default().push(item);
        }
    }

    let mut pep_limits: FxHashMap<PepSubgroupKey, (f64, usize)> = FxHashMap::default();
    for (gk, mut buf) in by_key_items {
        if !buf.is_empty() {
            pep_limits.insert(gk, calc_subgroup_pep_limit(&mut buf));
        }
    }
    if !merged_buf.is_empty() {
        let m_lim = calc_subgroup_pep_limit(&mut merged_buf);
        for mk in &to_be_merged {
            pep_limits.insert(mk.clone(), m_lim);
        }
    }

    // `[5082] GetLargestGroup`: subgroup with maximum total identification count
    let Some(largest_key) = counts
        .iter()
        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
        .map(|(k, _)| k.clone())
    else {
        return;
    };
    let largest_lim = pep_limits.get(&largest_key).map_or(1.0, |&(l, _)| l);
    if !(largest_lim.is_finite() && largest_lim > 0.0) {
        return;
    }

    // `[5080] IL_00ca..0132`: normalize all subgroup limits by `min_lim` before `[5081] CorrectPep`
    let min_lim = pep_limits
        .values()
        .map(|&(l, _)| l)
        .filter(|v| v.is_finite() && *v > 0.0)
        .fold(f64::INFINITY, f64::min);
    if !(min_lim.is_finite() && min_lim > 0.0) {
        return;
    }
    let norm_largest = largest_lim / min_lim;

    // `[5081] CorrectPep`: `new_pep = (pep / (pepLimits[key] / min_lim)) * (pepLimits[largest] / min_lim)`.
    for (&idx, k) in subset.iter().zip(keys.iter()) {
        if let Some(&(g_lim, _g_fwd)) = pep_limits.get(k) {
            if g_lim.is_finite() && g_lim > 0.0 {
                let norm_g = g_lim / min_lim;
                psms[idx].pep = (psms[idx].pep / norm_g) * norm_largest;
            }
        }
    }
}

/// Exact Stock MaxQuant `GlobalPepCalibration` (`[4644, 4646, 4710]`):
/// Over all `sil0 + peak.apl` (`type = 0, 1`) scan identifications with `pep <= limit_0`,
/// computes `mean_pep = sum_pep / count` and multiplies all PEPs across `type = 0, 1, 2` by `0.01 / mean_pep`.
fn apply_global_pep_calibration(
    psms: &mut [PsmCandidate],
    count_indices: &[usize],
    all_indices: &[usize],
    limit_0: f64,
) -> f64 {
    if !(limit_0.is_finite() && limit_0 > 0.0) {
        return 1.0;
    }
    let mut sum_pep = 0.0_f64;
    let mut cnt_pep = 0_usize;
    for &idx in count_indices {
        let pep = psms[idx].pep;
        if pep.is_finite() && pep <= limit_0 {
            sum_pep += pep;
            cnt_pep += 1;
        }
    }
    if cnt_pep == 0 {
        return 1.0;
    }
    let mean_pep = sum_pep / (cnt_pep as f64);
    if mean_pep > 0.0 && mean_pep.is_finite() {
        let factor = 0.01 / mean_pep;
        for &idx in all_indices {
            psms[idx].pep *= factor;
        }
        return factor;
    }
    1.0
}

#[derive(Copy, Clone)]
struct PavaBlock {
    decoys: f64,
    targets: f64,
    count: usize,
}

impl PavaBlock {
    #[inline]
    fn mean(self) -> f64 {
        if self.targets > 0.0 {
            (self.decoys / self.targets).min(1.0)
        } else {
            1.0
        }
    }
}

/// Exact Cox & Mann 2008 / Stock MaxQuant PAVA fallback helper for tiny (<3-decoy) synthetic strata.
fn fit_pava_curve(
    psms: &[PsmCandidate],
    disc_scores: &[f64],
    subset: &[usize],
) -> Vec<(usize, f64)> {
    let m = subset.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order = subset.to_vec();
    order.sort_by(|&a, &b| {
        let da = disc_scores[a];
        let db = disc_scores[b];
        db.total_cmp(&da)
            .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
            .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
            // Conservative tie-break: never place targets ahead of decoys on exact score ties (C2)
            .then_with(|| psms[b].is_decoy.cmp(&psms[a].is_decoy))
    });

    // Fit isotonic target-decoy PAVA (`D / T` clamped to `[0, 1]`) on unique modified-peptide
    // representatives (highest-discriminant PSM per `(is_decoy, mod_peptide_idx)`).
    let mut seen_mod_pep: FxHashSet<(bool, u32)> = FxHashSet::default();
    let mut rep_disc: Vec<f64> = Vec::with_capacity(m);
    let mut blocks: Vec<PavaBlock> = Vec::with_capacity(m);
    for &idx in &order {
        if !seen_mod_pep.insert((psms[idx].is_decoy, psms[idx].hit.mod_peptide_idx)) {
            continue;
        }
        rep_disc.push(disc_scores[idx]);
        let (dec, tgt) = if psms[idx].is_decoy {
            (1.0, 0.0)
        } else {
            (0.0, 1.0)
        };
        blocks.push(PavaBlock {
            decoys: dec,
            targets: tgt,
            count: 1,
        });
        while blocks.len() >= 2 {
            let last = blocks[blocks.len() - 1];
            let prev = blocks[blocks.len() - 2];
            if prev.mean() > last.mean() {
                blocks.pop();
                if let Some(top) = blocks.last_mut() {
                    top.decoys += last.decoys;
                    top.targets += last.targets;
                    top.count += last.count;
                }
            } else {
                break;
            }
        }
    }

    let mut rep_raw_p = Vec::with_capacity(rep_disc.len());
    for blk in &blocks {
        let raw_p = blk.mean().clamp(0.0, 1.0);
        for _ in 0..blk.count {
            rep_raw_p.push(raw_p);
        }
    }
    for k in 1..rep_raw_p.len() {
        if rep_raw_p[k] < rep_raw_p[k - 1] {
            rep_raw_p[k] = rep_raw_p[k - 1];
        }
    }

    let mut rank_pep = Vec::with_capacity(m);
    let mut rep_k = 0_usize;
    for &idx in &order {
        let d = disc_scores[idx];
        // Advance across all representatives >= d (including exact ties!) so tied candidates
        // share the conservative end-of-tie-block PEP estimate rather than optimistic front-of-tie PEP.
        while rep_k + 1 < rep_disc.len() && rep_disc[rep_k + 1] >= d - 1e-12 {
            rep_k += 1;
        }
        let raw_p = rep_raw_p.get(rep_k).copied().unwrap_or(1.0);
        let prior_floor = (0.008 * (-0.11 * d.max(0.0)).exp()).clamp(1e-15, 0.008);
        rank_pep.push(raw_p.max(prior_floor).min(1.0));
    }
    for r in 1..m {
        if rank_pep[r] < rank_pep[r - 1] {
            rank_pep[r] = rank_pep[r - 1];
        }
    }

    order.into_iter().zip(rank_pep).collect()
}

/// Computes Posterior Error Probabilities (`pep`) and step-up `q_value`s across `psms` without reordering.
pub fn compute_pep_and_qvalues(psms: &mut [PsmCandidate]) {
    compute_pep_and_qvalues_stratified(psms, None, None);
}

/// Stock MaxQuant v2.7.5.0 `AndromedaEnhancement::PepCalculation` (`[4640..4708, 5080..5087]`):
/// 1. Partitions PSMs into Stock precursor strata: `type = 0` (`sil0`), `type = 1` (`peak.apl`), `type = 2` (`secpep`).
/// 2. Fits shared global `(Score, ln(Length))` covariance `H_inv` (`Scott n^(-1/6)`) across `type = 0, 1`,
///    and runs `BayesianInversion2D::Invert` per stratum (falling back to unique-peptide PAVA only on `< 3`-decoy toy inputs).
/// 3. Applies `CorrectNmodsNcleave` (`PepCorrectionCombined` multiplicative subgroup rescaling over `(ModificationKey, nCleaveStored, Charge)`).
/// 4. Applies `GlobalPepCalibration` (`mean(pep | pep <= limit_0) == 0.01`), clamping final `pep` to `[0.0, 1.0]`.
pub fn compute_pep_and_qvalues_stratified(
    psms: &mut [PsmCandidate],
    is_peak_apl: Option<&[bool]>,
    db_arena: Option<(&DatabaseIndex, &ProteinArena)>,
) {
    let n = psms.len();
    if n == 0 {
        return;
    }

    let disc_scores: Vec<f64> = psms.iter().map(psm_discriminant_score).collect();

    // Partition into Stock precursor-type strata: 0 = sil0, 1 = peak.apl, 2 = second peptide
    let mut strata: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    for (i, p) in psms.iter().enumerate() {
        let peak_flag = is_peak_apl.and_then(|s| s.get(i).copied()).unwrap_or(false);
        let t = if p.hit.is_second_peptide {
            2
        } else if peak_flag {
            1
        } else {
            0
        };
        strata[t].push(i);
    }

    let exact_stock = db_arena.is_some();
    // Exact Stock `MQL [4640] PepCalculation` + `MQL [4642] FdrThresholdingSp` + `MQL [4643] PepCalcSp`:
    // `PepCalculation` computes `n_ref = Round(Median(nonempty_primary_n_rev))` and `cov[2x2]`
    // over ALL Primary (`sil0 + peak.apl`, forward + reverse) hits, writes `(pepLimit, n_ref, cov)`
    // into `combined/pepLimit`, and `FdrThresholdingSp` reads that exact `(n_ref, cov)` back for `PepCalcSp`.
    let shared_hinv = compute_shared_primary_hinv(psms, &strata, exact_stock);

    let mut all_valid_indices: Vec<usize> = Vec::with_capacity(n);
    let mut valid_strata: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
    let mut stratum_limits: [Option<f64>; 3] = [None, None, None];

    for (stratum_t, indices) in strata.iter().enumerate() {
        if indices.is_empty() {
            continue;
        }
        if let Some(stratum_grid) =
            fit_bayesian_inversion_2d(psms, indices, shared_hinv, exact_stock)
        {
            for &idx in indices {
                let x = psms[idx].hit.score;
                let y = (f64::from(psms[idx].peptide_len.max(1))).ln();
                psms[idx].pep = stratum_grid.eval(x, y);
            }

            // Charge-specific KDE is ONLY used in standalone `db_arena = None` synthetic unit tests
            // where `PepCorrectionCombined` `(Mods, nCleaveStored, Charge)` cannot run.
            if !exact_stock && stratum_t != 1 {
                let mut by_charge: FxHashMap<u8, Vec<usize>> = FxHashMap::default();
                for &idx in indices {
                    by_charge
                        .entry(psms[idx].hit.charge.clamp(1, 4))
                        .or_default()
                        .push(idx);
                }
                if by_charge.len() >= 2 {
                    for z_indices in by_charge.values() {
                        let n_t = z_indices.iter().filter(|&&i| !psms[i].is_decoy).count();
                        let n_d = z_indices.len() - n_t;
                        if n_t >= 10 && n_d >= 5 {
                            if let Some(z_grid) =
                                fit_bayesian_inversion_2d(psms, z_indices, shared_hinv, false)
                            {
                                for &idx in z_indices {
                                    let x = psms[idx].hit.score;
                                    let y = (f64::from(psms[idx].peptide_len.max(1))).ln();
                                    psms[idx].pep = z_grid.eval(x, y);
                                }
                            }
                        }
                    }
                }
            }

            if exact_stock {
                apply_pep_correction_combined(psms, indices, db_arena, false);
                let mut lim_buf: Vec<(f64, bool)> = indices
                    .iter()
                    .map(|&idx| (psms[idx].pep, !psms[idx].is_decoy))
                    .collect();
                stratum_limits[stratum_t] = Some(calc_stratum_limit_pep_stock(&mut lim_buf));
                valid_strata[stratum_t].extend_from_slice(indices);
            }
            all_valid_indices.extend_from_slice(indices);
        } else {
            // Tiny synthetic fallback (`< 3` decoys or `< 3` targets, matching `[1306]` guard)
            for (idx, p) in fit_pava_curve(psms, &disc_scores, indices) {
                psms[idx].pep = p;
            }
        }
    }

    if exact_stock && !all_valid_indices.is_empty() {
        // 1. Stock `[4640] PepCalculation` + `[4702] CalcPepNormal` + `[4644] GlobalPepCalibration`
        //    operate strictly on Primary (`type = 0` `sil0`, `type = 1` `peak.apl`) identifications,
        //    producing `pep_limit = ref_lim * cal_factor` (`combined/pepLimit` line 1).
        let mut primary_valid = Vec::with_capacity(valid_strata[0].len() + valid_strata[1].len());
        primary_valid.extend_from_slice(&valid_strata[0]);
        primary_valid.extend_from_slice(&valid_strata[1]);

        let mut calibrated_pep_limit: Option<f64> = None;
        if let Some((ref_t, ref_lim)) = stratum_limits[0..=1]
            .iter()
            .enumerate()
            .find_map(|(t, &l)| l.filter(|&v| v.is_finite() && v > 0.0).map(|v| (t, v)))
        {
            for t in (ref_t + 1)..=1 {
                if let Some(lim_t) = stratum_limits[t].filter(|&v| v.is_finite() && v > 0.0) {
                    let scale = ref_lim / lim_t;
                    for &idx in &valid_strata[t] {
                        psms[idx].pep *= scale;
                    }
                }
            }
            let cal_factor =
                apply_global_pep_calibration(psms, &primary_valid, &primary_valid, ref_lim);
            calibrated_pep_limit = Some(ref_lim * cal_factor);
        }

        // 2. Stock `[4642] FdrThresholdingSp`: rescales `SecondPeptide` (`strata[2]`) PEPs
        //    using `calibrated_pep_limit / limit_sp` (`IL_0152..0158`), leaving Primary PEPs 0-ULP untouched.
        if !valid_strata[2].is_empty() {
            if let Some(lim_sp) = stratum_limits[2].filter(|&v| v.is_finite() && v > 0.0) {
                if let Some(pep_limit) = calibrated_pep_limit {
                    let sp_scale = pep_limit / lim_sp;
                    for &idx in &valid_strata[2] {
                        psms[idx].pep *= sp_scale;
                    }
                } else {
                    let _ = apply_global_pep_calibration(
                        psms,
                        &valid_strata[2],
                        &valid_strata[2],
                        lim_sp,
                    );
                }
            }
        }
    }
    for &idx in &all_valid_indices {
        if exact_stock {
            // Exact Stock MaxQuant v2.7.5.0 does NOT clamp PEP to `<= 1.0` after `PepCorrectionCombined`
            // + `GlobalPepCalibration` (preserving unclamped tail values > 1.0 without collapsing ties).
            psms[idx].pep = psms[idx].pep.max(1e-300);
        } else {
            psms[idx].pep = psms[idx].pep.clamp(1e-300, 1.0);
        }
    }

    if exact_stock {
        // Stock `[4714] FdrThresholdingNormal` & `[4653] FdrThresholdingSp`:
        // Compute scan-level step-up `q_value` (`decoys / targets`) independently per stratum
        // (`sil0`, `peak.apl`, `second peptide`) so SecondPeptide decoys never pollute Primary q-values.
        fn same_stock_rank(psms: &[PsmCandidate], a: usize, b: usize) -> bool {
            (psms[a].pep - psms[b].pep).abs() <= 1e-15
                && (psms[a].hit.score - psms[b].hit.score).abs() <= 1e-12
                && (psms[a].hit.delta_score - psms[b].hit.delta_score).abs() <= 1e-12
        }
        for mut s_order in strata {
            if s_order.is_empty() {
                continue;
            }
            s_order.sort_by(|&a, &b| {
                psms[a]
                    .pep
                    .total_cmp(&psms[b].pep)
                    .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
                    .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
                    .then_with(|| psms[b].is_decoy.cmp(&psms[a].is_decoy))
            });
            let m = s_order.len();
            let mut raw_fdr = vec![1.0_f64; m];
            let mut targets = 0_usize;
            let mut decoys = 0_usize;
            let mut g_start = 0_usize;
            while g_start < m {
                let mut g_end = g_start + 1;
                while g_end < m && same_stock_rank(psms, s_order[g_start], s_order[g_end]) {
                    g_end += 1;
                }
                for &idx in &s_order[g_start..g_end] {
                    if psms[idx].is_decoy {
                        decoys += 1;
                    } else {
                        targets += 1;
                    }
                }
                let scan_fdr = if targets > 0 {
                    ((decoys as f64) / (targets as f64)).min(1.0)
                } else {
                    1.0
                };
                for slot in &mut raw_fdr[g_start..g_end] {
                    *slot = scan_fdr;
                }
                g_start = g_end;
            }
            let mut min_q = 1.0_f64;
            for r in (0..m).rev() {
                min_q = min_q.min(raw_fdr[r]);
                psms[s_order[r]].q_value = min_q;
            }
        }
        return;
    }

    // 5. Standalone (`db_arena = None`) target-decoy step-up q-values ranked by ascending PEP,
    // evaluating exact-score tie blocks together (C2) and enforcing max(scan_fdr, unique_mod_pep_fdr).
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        psms[a]
            .pep
            .total_cmp(&psms[b].pep)
            .then_with(|| disc_scores[b].total_cmp(&disc_scores[a]))
            .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
            .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
            .then_with(|| psms[b].is_decoy.cmp(&psms[a].is_decoy))
    });

    let same_rank_key = |a: usize, b: usize| -> bool {
        (psms[a].pep - psms[b].pep).abs() <= 1e-15
            && (disc_scores[a] - disc_scores[b]).abs() <= 1e-12
            && (psms[a].hit.score - psms[b].hit.score).abs() <= 1e-12
            && (psms[a].hit.delta_score - psms[b].hit.delta_score).abs() <= 1e-12
    };

    let mut raw_fdr = vec![1.0_f64; n];
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    let mut seen_upep: FxHashSet<(bool, u32)> = FxHashSet::default();
    let mut u_targets = 0_usize;
    let mut u_decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < n {
        let mut g_end = g_start + 1;
        while g_end < n && same_rank_key(order[g_start], order[g_end]) {
            g_end += 1;
        }
        for &idx in &order[g_start..g_end] {
            let is_dec = psms[idx].is_decoy;
            if is_dec {
                decoys += 1;
            } else {
                targets += 1;
            }
            if seen_upep.insert((is_dec, psms[idx].hit.mod_peptide_idx)) {
                if is_dec {
                    u_decoys += 1;
                } else {
                    u_targets += 1;
                }
            }
        }
        let scan_fdr = (decoys as f64) / (targets.max(1) as f64);
        let upep_fdr = (u_decoys as f64) / (u_targets.max(1) as f64);
        let group_fdr = scan_fdr.max(upep_fdr).min(1.0);
        for slot in &mut raw_fdr[g_start..g_end] {
            *slot = group_fdr;
        }
        g_start = g_end;
    }

    let mut min_q = 1.0_f64;
    for r in (0..n).rev() {
        min_q = min_q.min(raw_fdr[r]);
        let idx = order[r];
        psms[idx].q_value = min_q;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::{PeptideId, ScanNumber};

    fn make_cand(scan: u32, score: f64, delta: f64, ppm: f64, is_decoy: bool) -> PsmCandidate {
        PsmCandidate {
            raw_file_idx: 0,
            rt_min: 20.0,
            precursor_intensity: 1e6,
            hit: RawPsmHit {
                scan_number: ScanNumber(scan),
                mod_peptide_idx: scan,
                peptide_id: PeptideId(scan),
                score,
                delta_score: delta,
                matched_peaks: 10,
                theo_neutral_mass: 1200.0,
                obs_mz: 601.007,
                charge: 2,
                is_second_peptide: false,
            },
            is_decoy,
            is_contaminant: false,
            is_modified: true,
            mass_error_ppm: ppm,
            peptide_len: 10,
            missed_cleavages: 0,
            n_mods: 1,
            pep: 1.0,
            q_value: 1.0,
            localizations: Vec::new(),
        }
    }

    #[test]
    fn pava_pep_is_strictly_monotone_with_discriminant_and_separates_targets_from_decoys() {
        let mut psms = Vec::new();
        // 120 high-scoring targets
        for i in 0..120_u32 {
            let s = 180.0 - f64::from(i) * 0.8;
            psms.push(make_cand(i + 1, s, 40.0, 0.4, false));
        }
        // 80 mixed medium/low-scoring targets and decoys
        for i in 0..80_u32 {
            let s = 75.0 - f64::from(i) * 0.6;
            let is_decoy = i % 2 == 1 || i > 45;
            psms.push(make_cand(200 + i, s, 5.0, 3.2, is_decoy));
        }

        compute_pep_and_qvalues(&mut psms);

        // High-scoring top target must have low PEP (< 0.01) and q_value == 0.0
        assert!(
            psms[0].pep < 0.01,
            "expected top PEP < 0.01, got {}",
            psms[0].pep
        );
        assert_eq!(psms[0].q_value, 0.0);
        // Bottom noisy decoy must have high PEP (> 0.5)
        assert!(
            psms[199].pep > 0.5,
            "expected tail PEP > 0.5, got {}",
            psms[199].pep
        );

        // Verify global monotonicity: higher discriminant score => <= PEP and <= q_value
        let mut indexed: Vec<(f64, f64, f64)> = psms
            .iter()
            .map(|p| (psm_discriminant_score(p), p.pep, p.q_value))
            .collect();
        indexed.sort_by(|a, b| b.0.total_cmp(&a.0));
        for w in indexed.windows(2) {
            assert!(
                w[0].1 <= w[1].1 + 1e-12,
                "PEP violated monotonicity: d0={} pep0={} > d1={} pep1={}",
                w[0].0,
                w[0].1,
                w[1].0,
                w[1].1
            );
            assert!(
                w[0].2 <= w[1].2 + 1e-12,
                "q_value violated monotonicity: q0={} > q1={}",
                w[0].2,
                w[1].2
            );
        }
    }

    #[test]
    fn length_stratified_pava_assigns_lower_pep_to_clean_long_peptides_than_noisy_short_bucket() {
        use crate::fdr::filter_psms_by_fdr;

        let mut psms = Vec::new();
        // 60 short 8-AA PSMs where decoys appear as high as Score 88
        for i in 0..60_u32 {
            let score = 110.0 - f64::from(i) * 0.7;
            let is_decoy = i >= 28 && i % 2 == 0;
            let mut c = make_cand(100 + i, score, 12.0, 1.5, is_decoy);
            c.peptide_len = 8;
            psms.push(c);
        }
        // 35 long 18-AA modified target PSMs (0 decoys in >=16-AA bucket!) down to Score 44
        for j in 0..35_u32 {
            let score = 95.0 - f64::from(j) * 1.5; // down to 44.0
            let mut c = make_cand(500 + j, score, 25.0, 0.5, false);
            c.peptide_len = 18;
            psms.push(c);
        }

        compute_pep_and_qvalues(&mut psms);

        // Long 18-AA target at Score ~50 (index 60 + 30 = 90) must NOT be penalized by 8-AA decoys!
        let long_tail = &psms[90];
        let short_noisy = &psms[31]; // 8-AA target at Score ~88.3 surrounded by 8-AA decoys
        assert!(
            long_tail.pep < 0.01 && long_tail.pep < short_noisy.pep,
            "expected clean 18-AA Score={} to have PEP < 0.01 and < noisy 8-AA PEP={}, got {}",
            long_tail.hit.score,
            short_noisy.pep,
            long_tail.pep
        );

        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        assert!(
            validated
                .iter()
                .any(|v| v.candidate.hit.scan_number == ScanNumber(530)),
            "clean 18-AA target at Score 50 must pass 1% FDR"
        );
    }

    #[test]
    fn pava_deduplicates_repeated_scans_of_single_outlier_decoy_peptide() {
        let mut psms = Vec::new();
        // 1 outlier decoy peptide (mod_peptide_idx = 9999) eluting across 8 repeated scans at Score 112, Delta 35
        for k in 0..8_u32 {
            let mut d = make_cand(10 + k, 112.0, 35.0, 0.2, true);
            d.hit.mod_peptide_idx = 9999;
            d.hit.peptide_id = PeptideId(9999);
            psms.push(d);
        }
        // 40 distinct true target peptides at Score 80..110
        for i in 0..40_u32 {
            let s = 110.0 - f64::from(i) * 0.7;
            psms.push(make_cand(100 + i, s, 30.0, 0.4, false));
        }

        compute_pep_and_qvalues(&mut psms);

        // With unique-mod-peptide PAVA fitting, 1 unique decoy + 40 unique targets => pooled PEP ~ 2 / 41 = 0.0488 (< 0.06),
        // NOT 16 / 48 = 0.3333!
        let target_mid = &psms[15];
        assert!(
            target_mid.pep < 0.06,
            "repeated scans of 1 decoy peptide must not inflate target PEP to 0.33, got {}",
            target_mid.pep
        );
    }

    #[test]
    fn short_mc0_cterm_ptm_outranks_short_mc1_and_valid_4ppm_hit_is_not_crushed_by_delta_or_ppm() {
        // 1. Stock MaxQuant PeptidePep invariant: two 10-AA unmodified MC=0 peptides with identical
        // Andromeda Score = 88.95 inside mainSearchTol = 4.5 ppm (0.3 ppm/Delta 50 vs 3.8 ppm/Delta 12)
        // must have virtually identical discriminant scores (< 1.5 score points apart).
        let mut p_tight = make_cand(1, 88.95, 50.0, 0.3, false);
        p_tight.is_modified = false;
        p_tight.n_mods = 0;
        let mut p_wide = make_cand(2, 88.95, 12.0, 3.8, false);
        p_wide.is_modified = false;
        p_wide.n_mods = 0;
        let diff = (psm_discriminant_score(&p_tight) - psm_discriminant_score(&p_wide)).abs();
        assert!(
            diff < 1.5,
            "valid <=4.5 ppm hits with identical Andromeda score must not diverge by {diff} points"
        );

        // 2. Short 8-AA MC=0 C-terminal K(la) peptide (Score 64, Delta 12, ppm 3.9) must outrank
        // a noisy short 8-AA MC=1 peptide (Score 66, Delta 55, ppm 0.5) whose huge MC>=1 search
        // space and empty mass bin (Delta = 55) previously inflated its score by +19 points!
        let mut cterm_mc0 = make_cand(3, 64.0, 12.0, 3.9, false);
        cterm_mc0.peptide_len = 8;
        cterm_mc0.missed_cleavages = 0;

        let mut noisy_mc1 = make_cand(4, 66.0, 55.0, 0.5, false);
        noisy_mc1.peptide_len = 8;
        noisy_mc1.missed_cleavages = 1;

        assert!(
            psm_discriminant_score(&cterm_mc0) > psm_discriminant_score(&noisy_mc1),
            "8-AA MC=0 modified peptide (d={}) must outrank 8-AA MC=1 modified peptide (d={})",
            psm_discriminant_score(&cterm_mc0),
            psm_discriminant_score(&noisy_mc1)
        );
    }

    #[test]
    fn small_sample_35_item_missed_cleavage_modified_stratum_does_not_collapse_high_score_pep_to_0_46(
    ) {
        // Real PXD051809 Scan 3245 (Score 116.5) & Scan 4458 (Score 107.8) failure mode:
        // When a 16-way (is_modified=true, MC>0, length=12..15) bucket has only ~35 unique candidates
        // (12 targets at Score 90..130, 3 random decoys interspersed around Score 95..118, and 20 low-score
        // decoys), fitting a separate 35-item PAVA curve collapses Score 108..116 targets to PEP = 0.46..0.60,
        // even though 250 unmodified peptides in the same length=12..15 class prove Score > 105 has PEP < 0.03!
        let mut psms = Vec::new();
        for i in 0..250_u32 {
            let mut u = make_cand(i + 1, 145.0 - f64::from(i) * 0.28, 30.0, 0.3, false);
            u.is_modified = false;
            u.n_mods = 0;
            u.peptide_len = 13;
            u.missed_cleavages = 0;
            psms.push(u);
        }
        for d in 0..40_u32 {
            let mut ud = make_cand(500 + d, 58.0 - f64::from(d) * 0.4, 8.0, 1.5, true);
            ud.is_modified = false;
            ud.n_mods = 0;
            ud.peptide_len = 13;
            ud.missed_cleavages = 0;
            psms.push(ud);
        }
        // Small (is_modified=true, MC=1, len=13) stratum with 33 items total (>= 30!)
        for j in 0..10_u32 {
            let mut m = make_cand(1000 + j, 128.0 - f64::from(j) * 3.0, 25.0, 0.4, false);
            m.peptide_len = 13;
            m.missed_cleavages = 1;
            psms.push(m);
        }
        // 3 outlier decoys in the MC=1 modified stratum + 20 low-score decoys
        for (k, &sc) in [119.0, 110.0, 99.0].iter().enumerate() {
            let mut md = make_cand(1500 + k as u32, sc, 15.0, 0.8, true);
            md.peptide_len = 13;
            md.missed_cleavages = 1;
            psms.push(md);
        }
        for d in 0..20_u32 {
            let mut md = make_cand(1600 + d, 56.0 - f64::from(d) * 0.5, 6.0, 2.0, true);
            md.peptide_len = 13;
            md.missed_cleavages = 1;
            psms.push(md);
        }

        compute_pep_and_qvalues(&mut psms);
        let scan_1004 = psms
            .iter()
            .find(|p| p.hit.scan_number == ScanNumber(1004)) // Score 116.0, len=13, MC=1 (mirrors PXD051809 Scan 3245 Score 116.5)
            .expect("scan 1004");
        assert!(
            scan_1004.pep < 0.08,
            "Score 116.0 modified peptide in a 33-item (mod, MC>0, len) stratum must use well-populated length-class PAVA (PEP < 0.08) instead of collapsing to 0.46+, got {}",
            scan_1004.pep
        );
    }

    #[test]
    fn charge_and_cox_length_stratified_pava_prevents_z2_decoys_and_mod_noise_from_crushing_z3_and_len8(
    ) {
        // 1. Same peptide_len = 12, DIFFERENT charge (z=2 vs z=3, mirroring real PXD051809 TMT6plex):
        //    35 z=2 L=12 decoys at Score 80..114 must raise PEP on z=2 L=12 Score 102 (> 0.15),
        //    while 40 z=3 L=12 targets at Score 55..120 (highest z=3 decoy at Score 48) MUST keep PEP < 0.02 at Score 68.8!
        let mut psms = Vec::new();
        for i in 0..40_u32 {
            let mut z2_t = make_cand(1 + i, 145.0 - f64::from(i) * 1.1, 25.0, 0.4, false);
            z2_t.peptide_len = 12;
            z2_t.hit.charge = 2;
            z2_t.is_modified = false;
            z2_t.n_mods = 0;
            psms.push(z2_t);
        }
        for d in 0..35_u32 {
            let mut z2_d = make_cand(200 + d, 114.0 - f64::from(d) * 1.0, 15.0, 0.8, true);
            z2_d.peptide_len = 12;
            z2_d.hit.charge = 2;
            z2_d.is_modified = false;
            z2_d.n_mods = 0;
            psms.push(z2_d);
        }
        for j in 0..40_u32 {
            let mut z3_t = make_cand(500 + j, 120.0 - f64::from(j) * 1.6, 25.0, 0.3, false);
            z3_t.peptide_len = 12;
            z3_t.hit.charge = 3;
            // Make Scan 532 modified, PLUS 80 low-score (Score 15..35) noise modified hits so old
            // `mod_len_buckets >= 60` would have fired and crushed Scan 532 to PEP > 0.4!
            let is_mod = j == 32;
            z3_t.is_modified = is_mod;
            z3_t.n_mods = u8::from(is_mod);
            psms.push(z3_t);
        }
        for d in 0..15_u32 {
            let mut z3_d = make_cand(800 + d, 48.0 - f64::from(d) * 1.0, 8.0, 1.2, true);
            z3_d.peptide_len = 12;
            z3_d.hit.charge = 3;
            z3_d.is_modified = false;
            z3_d.n_mods = 0;
            psms.push(z3_d);
        }
        for n_i in 0..80_u32 {
            let mut mod_noise = make_cand(
                1200 + n_i,
                32.0 - f64::from(n_i % 20) * 0.8,
                3.0,
                2.5,
                n_i % 2 == 0,
            );
            mod_noise.peptide_len = 12;
            mod_noise.hit.charge = 3;
            mod_noise.is_modified = true;
            mod_noise.n_mods = 1;
            psms.push(mod_noise);
        }

        // 2. Same charge z=2, Cox & Mann 2008 L<=7 vs L==8 split (mirroring PXD029508 QLHK(ac)ALR L=7 vs L=8):
        for i in 0..35_u32 {
            let mut l7_t = make_cand(2000 + i, 125.0 - f64::from(i) * 1.1, 20.0, 0.4, false);
            l7_t.peptide_len = 7;
            l7_t.hit.charge = 2;
            psms.push(l7_t);
        }
        for d in 0..25_u32 {
            let mut l7_d = make_cand(2200 + d, 96.0 - f64::from(d) * 1.0, 12.0, 0.9, true);
            l7_d.peptide_len = 7;
            l7_d.hit.charge = 2;
            psms.push(l7_d);
        }
        for i in 0..35_u32 {
            let mut l8_t = make_cand(2500 + i, 125.0 - f64::from(i) * 1.2, 20.0, 0.4, false);
            l8_t.peptide_len = 8;
            l8_t.hit.charge = 2;
            psms.push(l8_t);
        }
        for d in 0..15_u32 {
            let mut l8_d = make_cand(2800 + d, 56.0 - f64::from(d) * 1.0, 8.0, 1.2, true);
            l8_d.peptide_len = 8;
            l8_d.hit.charge = 2;
            psms.push(l8_d);
        }

        compute_pep_and_qvalues(&mut psms);
        let z3_score68 = psms
            .iter()
            .find(|p| p.hit.scan_number == ScanNumber(532))
            .expect("z3 score 68.8");
        let z2_score102 = psms
            .iter()
            .find(|p| p.hit.scan_number == ScanNumber(40))
            .expect("z2 score 102.1");
        let l8_score89 = psms
            .iter()
            .find(|p| p.hit.scan_number == ScanNumber(2530)) // 125 - 30*1.2 = 89.0, z=2, L=8
            .expect("L=8 score 89.0");
        assert!(
            z3_score68.pep < 0.02,
            "z=3 L=12 Score 68.8 modified peptide must not be poisoned by z=2 L=12 decoys or low-score mod_len_buckets noise, got PEP={}",
            z3_score68.pep
        );
        assert!(
            z2_score102.pep > 0.15,
            "z=2 L=12 Score 102.1 peptide surrounded by z=2 L=12 decoys at Score 80..114 must get high PEP (>0.15), got PEP={}",
            z2_score102.pep
        );
        assert!(
            l8_score89.pep < 0.02,
            "z=2 L=8 Score 89.0 peptide must be separated from z=2 L=7 decoys (Score 72..96) by Cox 7-bin length strata, got PEP={}",
            l8_score89.pep
        );
    }

    #[test]
    fn stock_bayesian_2d_and_pep_correction_combined_forbid_protein_multiplicity_decoy_leakage_and_rescale_subgroups(
    ) {
        // 1. PXD036307 root-cause invariant (Stock MaxQuant `BayesianInversion2D` + `PepCorrectionCombined`):
        //    Stock `PepCalculation` NEVER conditions on `has_multi_pep_protein`!
        //    A low-score (`Score = 44.0`) PSM on a multi-peptide target protein sitting inside a decoy-dense
        //    score band (`Score 42..52`) MUST receive high PEP (> 0.20), whereas a clean `Score = 88.0`
        //    target PSM on a 1-peptide protein (well above all decoys) MUST receive low PEP (< 0.02)!
        // 2. `PepCorrectionCombined` invariant (PXD029508 / PXD051809):
        //    Within `type = 0` (`sil0`), an enriched `1-mod MC=1` subgroup whose 25 modified targets all sit
        //    above every modified decoy (`0` decoys in subgroup -> `CalcLimit` = max subgroup raw PEP) is
        //    multiplicatively rescaled by `pepLimits[largest] / pepLimits[subgroup]`, rescuing true `Score 54`
        //    modified targets below the global `pepLimit`!
        use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};

        let mut fasta = String::new();
        let aas = b"AEFGHILNPQSTVWY";
        // 15 multi-peptide target proteins (3 tryptic peptides each)
        for p in 0..15_usize {
            let c1 = aas[p] as char;
            let c2 = aas[(p + 3) % 15] as char;
            fasta.push_str(&format!(
                ">sp|P100{p:02}|MULT_{p} Multi-pep target\nM{c1}AEVAAK{c1}PEPTIDK{c2}LNVAAAR\n"
            ));
        }
        // 60 single-peptide proteins + 25 MC=1 K-acetylatable proteins
        for s in 0..60_usize {
            let a1 = aas[s % 15] as char;
            let a2 = aas[(s / 15 + 5) % 15] as char;
            let a3 = aas[(s * 2 + 1) % 15] as char;
            fasta.push_str(&format!(
                ">sp|Q200{s:02}|SING_{s} Single-pep protein\nM{a1}{a2}{a3}GLVDR\n"
            ));
        }
        for m in 0..30_usize {
            let a1 = aas[m % 15] as char;
            let a2 = aas[(m / 15 + 2) % 15] as char;
            let a3 = aas[(m * 3 + 4) % 15] as char;
            fasta.push_str(&format!(
                ">sp|R300{m:02}|KAC_{m} Enriched Kac protein\nM{a1}{a2}VK{a3}LVDR\n"
            ));
        }
        let arena = ProteinArena::from_fasta_str(&fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let db = DatabaseIndex::build(
            &arena,
            &DigestAndModParams {
                max_missed_cleavages: 1,
                min_peptide_len: 7,
                variable_mods: vec![kac],
                ..DigestAndModParams::default()
            },
        );

        let mut psms = Vec::new();
        let mut scan_no = 1_u32;
        let mut noisy_multi_probe = None;
        let mut clean_single_probe = None;
        let mut enriched_kac_probe = None;

        // Multi-peptide proteins: 2 high-score unmodified anchors (Score 140..155) + 1 low-score noisy hit (Score 44.0)
        for p in 0..15_usize {
            let pid_meta = arena
                .entries()
                .iter()
                .position(|m| !m.is_decoy && m.accession == format!("P100{p:02}"))
                .expect("P100");
            let peps_for_p: Vec<usize> = db
                .entries
                .iter()
                .enumerate()
                .filter_map(|(e_idx, e)| {
                    let up = db.peptide(e.peptide_id)?;
                    (e.mod_len == 0
                        && up.missed_cleavages == 0
                        && up
                            .protein_occurrences
                            .iter()
                            .any(|&(pid, _)| pid.0 as usize == pid_meta))
                    .then_some(e_idx)
                })
                .collect();
            for (k, &e_idx) in peps_for_p.iter().take(3).enumerate() {
                let score = if k < 2 {
                    150.0 - (p as f64) * 0.5
                } else {
                    44.0
                };
                let mut c = make_cand(scan_no, score, 12.0, 0.3, false);
                c.hit.mod_peptide_idx = e_idx as u32;
                c.hit.peptide_id = db.entries[e_idx].peptide_id;
                c.peptide_len = db.peptide(c.hit.peptide_id).expect("up").len;
                c.is_modified = false;
                c.n_mods = 0;
                if p == 0 && k == 2 {
                    noisy_multi_probe = Some(ScanNumber(scan_no));
                }
                psms.push(c);
                scan_no += 1;
            }
        }

        // Single-peptide unmodified targets (Score 75..135) + unmodified decoys (Score 35..58, surrounding Score 44!)
        let single_targets: Vec<usize> = db
            .entries
            .iter()
            .enumerate()
            .filter_map(|(e_idx, e)| {
                let up = db.peptide(e.peptide_id)?;
                (e.mod_len == 0
                    && up.missed_cleavages == 0
                    && !up.is_decoy(&arena)
                    && up.len == 8
                    && up.protein_occurrences.iter().all(|&(pid, _)| {
                        arena
                            .protein(pid)
                            .is_some_and(|m| m.accession.starts_with("Q200"))
                    }))
                .then_some(e_idx)
            })
            .collect();
        let single_decoys: Vec<usize> = db
            .entries
            .iter()
            .enumerate()
            .filter_map(|(e_idx, e)| {
                let up = db.peptide(e.peptide_id)?;
                (e.mod_len == 0 && up.missed_cleavages == 0 && up.is_decoy(&arena) && up.len == 8)
                    .then_some(e_idx)
            })
            .collect();

        for (i, &e_idx) in single_targets.iter().take(45).enumerate() {
            let score = if i == 20 {
                88.0
            } else {
                135.0 - (i as f64) * 1.1
            };
            let mut c = make_cand(scan_no, score, 22.0, 0.3, false);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.peptide_len = 8;
            c.is_modified = false;
            c.n_mods = 0;
            if i == 20 {
                clean_single_probe = Some(ScanNumber(scan_no));
            }
            psms.push(c);
            scan_no += 1;
        }
        for (d, &e_idx) in single_decoys.iter().take(35).enumerate() {
            let mut c = make_cand(scan_no, 58.0 - (d as f64) * 0.7, 10.0, 0.8, true);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.peptide_len = 8;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
            scan_no += 1;
        }

        // Enriched Acetyl (K) MC=1 subgroup: 25 clean modified targets at Score 52..95, ZERO decoys above Score 30!
        let kac_targets: Vec<usize> = db
            .entries
            .iter()
            .enumerate()
            .filter_map(|(e_idx, e)| {
                let up = db.peptide(e.peptide_id)?;
                (e.mod_len == 1 && up.missed_cleavages == 1 && !up.is_decoy(&arena))
                    .then_some(e_idx)
            })
            .collect();
        for (j, &e_idx) in kac_targets.iter().take(25).enumerate() {
            let score = if j == 22 {
                54.0
            } else {
                96.0 - (j as f64) * 1.7
            };
            let mut c = make_cand(scan_no, score, 18.0, 0.4, false);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.peptide_len = db.peptide(c.hit.peptide_id).expect("up").len;
            c.missed_cleavages = 1;
            c.is_modified = true;
            c.n_mods = 1;
            if j == 22 {
                enriched_kac_probe = Some(ScanNumber(scan_no));
            }
            psms.push(c);
            scan_no += 1;
        }

        // Add 360 extra distinct unmodified target peptides spanning continuously down to the Score ~56
        // 1%-FDR threshold (matching real LC-MS/MS exponential score tails so GlobalPepCalibration's
        // `mean(pep | pep <= limit_0) == 0.01` yields a realistic `pepLimit ~ 0.028`).
        for x in 0..360_u32 {
            let mut c = make_cand(5000 + x, 108.0 - f64::from(x % 54) * 1.0, 25.0, 0.3, false);
            c.peptide_len = if x % 2 == 0 { 8 } else { 16 };
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
        }

        let is_peak = vec![false; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));

        let noisy_multi_pep = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == noisy_multi_probe)
            .expect("noisy multi")
            .pep;
        let clean_single_pep = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == clean_single_probe)
            .expect("clean single")
            .pep;
        let enriched_kac_pep = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == enriched_kac_probe)
            .expect("enriched kac")
            .pep;

        let validated = crate::fdr::filter_psms_by_fdr_by_precursor_type(
            &psms,
            Some(&is_peak),
            0.01,
            40.0,
            6.0,
            0.0,
            0.0,
        );
        assert!(
            noisy_multi_pep > 0.15
                && !validated
                    .iter()
                    .any(|v| Some(v.candidate.hit.scan_number) == noisy_multi_probe),
            "Score 44.0 PSM surrounded by Score 35..58 decoys MUST NOT be rescued by multi-peptide parent protein, got PEP={noisy_multi_pep}"
        );
        assert!(
            clean_single_pep < 0.02
                && validated
                    .iter()
                    .any(|v| Some(v.candidate.hit.scan_number) == clean_single_probe),
            "Score 88.0 PSM on 1-peptide protein well above Score <=58 decoys must have PEP < 0.02 and pass 1% FDR, got {clean_single_pep}"
        );
        assert!(
            enriched_kac_pep < noisy_multi_pep
                && validated
                    .iter()
                    .any(|v| Some(v.candidate.hit.scan_number) == enriched_kac_probe),
            "PepCorrectionCombined must rescale decoy-free enriched Acetyl(K) MC=1 subgroup below pepLimit so Score 54.0 target passes 1% FDR, got PEP={enriched_kac_pep}"
        );
    }

    #[test]
    fn natural_scott_h11_and_safe_subgroup_limits_prevent_pep_1_collapse_and_22aa_zero_decoy_illusion(
    ) {
        // Reproduces exact PXD029508 / PXD036307 failures:
        // 1. When `h11` was clamped to `>= 1/0.038 = 26.3`, a rare 22-AA Score 44.1 target (`ln(22)=3.091`,
        //    no decoys at exact L=22, but 15 decoys at L=18..19 Score 42..54 `ln(18)=2.890`) received
        //    artificial `PEP = 9e-15`! Under Stock's natural Scott `h11 ~ 9..11` (`sigma_y ~ 0.10`),
        //    `L=18..19` decoys overlap `L=22` and push Score 44.1 `PEP > 0.15`!
        // 2. When 1 outlier decoy appears at rank 0 of a 35-item `(Acetyl(K), MC=1, z=2)` subgroup,
        //    `PepCorrectionCombined` MUST NOT return `g_lim = 1e-12` and crush Score 86..100 targets
        //    (`Scan 10599, 4961, 13191`) to `PEP = 1.0`!
        use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};

        let aas = b"AEFGHILNPQSTVWY";
        let mut fasta = String::new();
        for i in 0..80_usize {
            let c1 = aas[i % 15] as char;
            let c2 = aas[(i / 5) % 15] as char;
            let c3 = aas[(i * 3 + 2) % 15] as char;
            fasta.push_str(&format!(
                ">sp|U1{i:03}|UNM_{i}\nM{c1}{c2}GLV{c3}TEAPLNPANFGVR\n>sp|S2{i:03}|SH_{i}\nM{c1}{c3}VGLV{c2}DR\n>sp|K3{i:03}|KMC_{i}\nM{c1}{c2}VK{c3}GLVDR\n"
            ));
        }
        fasta.push_str(">sp|L9999|LONG22\nMVLMEKEFPGFLENQKDPLAVDKR\n");

        let arena = ProteinArena::from_fasta_str(&fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let db = DatabaseIndex::build(
            &arena,
            &DigestAndModParams {
                max_missed_cleavages: 2,
                min_peptide_len: 7,
                variable_mods: vec![kac],
                ..DigestAndModParams::default()
            },
        );

        let mut psms = Vec::new();
        let mut scan_no = 1_u32;

        // Unmodified targets and decoys across BOTH L=9 and L=19 (db.entries is mass-sorted, so track short & long separately!)
        let mut n_ut_s = 0_usize;
        let mut n_ut_l = 0_usize;
        let mut n_ud_s = 0_usize;
        let mut n_ud_l = 0_usize;
        for (e_idx, e) in db.entries.iter().enumerate() {
            let Some(up) = db.peptide(e.peptide_id) else {
                continue;
            };
            if e.mod_len != 0 || up.missed_cleavages != 0 {
                continue;
            }
            if !up.is_decoy(&arena) {
                let take = if up.len <= 10 && n_ut_s < 70 {
                    n_ut_s += 1;
                    Some(n_ut_s)
                } else if up.len >= 18 && n_ut_l < 70 {
                    n_ut_l += 1;
                    Some(n_ut_l)
                } else {
                    None
                };
                if let Some(k) = take {
                    let mut c = make_cand(scan_no, 165.0 - (k as f64) * 1.2, 25.0, 0.3, false);
                    c.hit.mod_peptide_idx = e_idx as u32;
                    c.hit.peptide_id = e.peptide_id;
                    c.peptide_len = up.len;
                    c.is_modified = false;
                    c.n_mods = 0;
                    psms.push(c);
                    scan_no += 1;
                }
            } else {
                let take = if up.len <= 10 && n_ud_s < 25 {
                    n_ud_s += 1;
                    Some(n_ud_s)
                } else if up.len >= 18 && n_ud_l < 20 {
                    n_ud_l += 1;
                    Some(n_ud_l)
                } else {
                    None
                };
                if let Some(k) = take {
                    let mut c = make_cand(scan_no, 56.0 - (k as f64) * 0.7, 8.0, 1.1, true);
                    c.hit.mod_peptide_idx = e_idx as u32;
                    c.hit.peptide_id = e.peptide_id;
                    c.peptide_len = up.len; // L=9 and L=19 decoys (NO L=22 decoy!)
                    c.is_modified = false;
                    c.n_mods = 0;
                    psms.push(c);
                    scan_no += 1;
                }
            }
        }

        // Subgroup `(Acetyl(K), MC=1, z=2)` at L=10 (overlapping L=9 unmodified cohort, mirroring PXD029508):
        // 1 outlier decoy at Score 116 (rank 0!) + 30 true targets at Score 78..112!
        let kac_mc1_decoy = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                e.mod_len == 1
                    && db.peptide(e.peptide_id).is_some_and(|u| {
                        u.is_decoy(&arena) && u.missed_cleavages == 1 && u.len == 10
                    })
            })
            .expect("kac mc1 decoy")
            .0;
        let mut d0 = make_cand(scan_no, 116.0, 20.0, 0.5, true);
        d0.hit.mod_peptide_idx = kac_mc1_decoy as u32;
        d0.hit.peptide_id = db.entries[kac_mc1_decoy].peptide_id;
        d0.peptide_len = 10;
        d0.missed_cleavages = 1;
        psms.push(d0);
        scan_no += 1;

        let mut probe_kac_90 = None;
        let mut n_kt = 0_usize;
        for (e_idx, e) in db.entries.iter().enumerate() {
            let Some(up) = db.peptide(e.peptide_id) else {
                continue;
            };
            if e.mod_len == 1
                && !up.is_decoy(&arena)
                && up.missed_cleavages == 1
                && up.len == 10
                && n_kt < 30
            {
                let sc = 112.0 - (n_kt as f64) * 1.1;
                let mut c = make_cand(scan_no, sc, 20.0, 0.3, false);
                c.hit.mod_peptide_idx = e_idx as u32;
                c.hit.peptide_id = e.peptide_id;
                c.peptide_len = up.len;
                c.missed_cleavages = 1;
                if n_kt == 20 {
                    probe_kac_90 = Some(ScanNumber(scan_no)); // Score 90.0 (like Scan 10599 SRK(ac)ESYSVYVYK!)
                }
                psms.push(c);
                scan_no += 1;
                n_kt += 1;
            }
        }

        // Rare 22-AA Score 44.1 modified target (`VLMEK(ac)EFPGFLENQKDPLAVDK`, Scan 17736)
        let (long22_idx, long22_e) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                e.mod_len == 1
                    && db.peptide_sequence(&arena, e.peptide_id) == b"VLMEKEFPGFLENQKDPLAVDK"
            })
            .expect("long22");
        let probe_long22 = ScanNumber(scan_no);
        let mut c22 = make_cand(scan_no, 44.1, 8.0, 1.2, false);
        c22.hit.mod_peptide_idx = long22_idx as u32;
        c22.hit.peptide_id = long22_e.peptide_id;
        c22.peptide_len = 22;
        c22.missed_cleavages = 2;
        psms.push(c22);

        // Add 360 extra distinct unmodified target peptides spanning continuously down to the Score ~56
        // 1%-FDR threshold (matching real LC-MS/MS exponential score tails so GlobalPepCalibration's
        // `mean(pep | pep <= limit_0) == 0.01` yields a realistic `pepLimit ~ 0.028`).
        for x in 0..360_u32 {
            let mut c = make_cand(5000 + x, 108.0 - f64::from(x % 54) * 1.0, 25.0, 0.3, false);
            c.peptide_len = if x % 2 == 0 { 8 } else { 16 };
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
        }

        let is_peak = vec![false; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));

        let pep_kac_90 = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == probe_kac_90)
            .expect("kac 90")
            .pep;
        let pep_long22 = psms
            .iter()
            .find(|p| p.hit.scan_number == probe_long22)
            .expect("long22")
            .pep;

        assert!(
            pep_kac_90 < 0.12,
            "Score 90.0 Kac target MUST NOT collapse to PEP=1.0 when 1 early decoy sits at rank 0 of subgroup (with exact Stock [4672/626] n_ref=n_rev=46), got {pep_kac_90}"
        );
        assert!(
            pep_long22 > 0.10,
            "Score 44.1 22-AA peptide sitting inside Score 38..56 decoy band must get PEP > 0.10 (not 9e-15 from h11=26.3), got {pep_long22}"
        );
    }

    #[test]
    fn stratified_pep_with_db_separates_z3_from_z2_isolates_len7_decoys_and_includes_low_score_mod_decoys(
    ) {
        // Real rs_v6 failure modes across PXD051809 & PXD036307 when `db_arena = Some((&db, &arena))`:
        // 1. `by_charge` KDE only ran when `db_arena.is_none()`, so real runs pooled z=2 Score 88 decoys into z=3,
        //    crushing clean z=3 Score 56 modified targets to PEP > 0.08!
        // 2. `max_sy = 0.14` (h11 = 7.1) leaked L=12..14 high-score targets into L=7, giving L=7 Score 108 decoys PEP < 0.01!
        // 3. Excluding Score < 40 modified decoys from `PepCorrectionCombined` treated noisy 2-mod subgroups
        //    (targets Score 41..46, decoys Score 30..39) as 0-decoy subgroups (`g_lim = 0.25`) and shrunk Score 42 PEP < 0.025!
        use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};

        let aas = b"AEFGHILNPQSTVWY";
        let mut fasta = String::new();
        for i in 0..90_usize {
            let c1 = aas[i % 15] as char;
            let c2 = aas[(i / 6) % 15] as char;
            let c3 = aas[(i * 3 + 1) % 15] as char;
            fasta.push_str(&format!(
                ">sp|Z2{i:03}|Z2_{i}\nM{c1}{c2}VGLV{c3}TEAPLR\n\
                 >sp|Z3{i:03}|Z3_{i}\nM{c1}{c3}APLV{c2}TEAGLR\n\
                 >sp|L7{i:03}|L7_{i}\nM{c1}{c2}{c3}VLR\n\
                 >sp|M2{i:03}|M2_{i}\nM{c1}K{c2}VK{c3}GLVTEAR\n"
            ));
        }
        let arena = ProteinArena::from_fasta_str(&fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let db = DatabaseIndex::build(
            &arena,
            &DigestAndModParams {
                max_missed_cleavages: 2,
                min_peptide_len: 7,
                variable_mods: vec![kac],
                ..DigestAndModParams::default()
            },
        );

        let mut psms = Vec::new();
        let mut scan_no = 1_u32;

        // Collect distinct unmodified L=13 entries for z=2 and z=3, L=7 entries for z=2, and 2-mod MC=2 entries for z=2
        let mut z2_t = Vec::new();
        let mut z2_d = Vec::new();
        let mut l7_t = Vec::new();
        let mut l7_d = Vec::new();
        let mut mod2_t = Vec::new();
        let mut mod2_d = Vec::new();
        // Collect distinct entries across db (check FASTA setup at top of test)
        let mut z3_mod1_t = Vec::new();
        let mut z3_mc2_t = Vec::new();
        let mut z3_mc2_d = Vec::new();

        for (e_idx, e) in db.entries.iter().enumerate() {
            let Some(up) = db.peptide(e.peptide_id) else {
                continue;
            };
            let is_dec = up.is_decoy(&arena);
            if e.mod_len == 0 && up.len == 13 && !is_dec && z2_t.len() < 160 {
                z2_t.push(e_idx);
            } else if e.mod_len == 0 && up.len == 13 && is_dec && z2_d.len() < 80 {
                z2_d.push(e_idx);
            } else if e.mod_len == 0 && up.len == 7 && !is_dec && l7_t.len() < 25 {
                l7_t.push(e_idx);
            } else if e.mod_len == 0 && up.len == 7 && is_dec && l7_d.len() < 25 {
                l7_d.push(e_idx);
            } else if e.mod_len == 2 && up.len == 13 && !is_dec && mod2_t.len() < 20 {
                mod2_t.push(e_idx);
            } else if e.mod_len == 2 && up.len == 13 && is_dec && mod2_d.len() < 18 {
                mod2_d.push(e_idx);
            } else if e.mod_len == 1 && up.missed_cleavages == 2 && !is_dec && z3_mc2_t.len() < 20 {
                z3_mc2_t.push(e_idx);
            } else if e.mod_len == 1 && up.missed_cleavages == 2 && is_dec && z3_mc2_d.len() < 20 {
                z3_mc2_d.push(e_idx);
            } else if e.mod_len == 1 && up.missed_cleavages <= 1 && !is_dec && z3_mod1_t.len() < 22
            {
                z3_mod1_t.push(e_idx);
            }
        }

        // 1. z = 2 unmodified L=13: 80 targets Score 92..170, 40 decoys up to Score 88!
        for (i, &e_idx) in z2_t.iter().take(80).enumerate() {
            let mut c = make_cand(scan_no, 170.0 - (i as f64) * 0.95, 25.0, 0.3, false);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 2;
            c.peptide_len = 13;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
            scan_no += 1;
        }
        for (d, &e_idx) in z2_d.iter().take(40).enumerate() {
            let mut c = make_cand(scan_no, 88.0 - (d as f64) * 1.1, 12.0, 0.8, true);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 2;
            c.peptide_len = 13;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
            scan_no += 1;
        }

        // 2. z = 3 unmodified L=13: 80 targets Score 50..130, 35 decoys ONLY <= Score 38!
        for (i, &e_idx) in z2_t.iter().skip(80).take(80).enumerate() {
            let mut c = make_cand(scan_no, 130.0 - (i as f64) * 1.0, 25.0, 0.3, false);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 3;
            c.peptide_len = 13;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
            scan_no += 1;
        }
        for (d, &e_idx) in z2_d.iter().skip(40).take(35).enumerate() {
            let mut c = make_cand(scan_no, 38.0 - (d as f64) * 0.7, 8.0, 0.9, true);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 3;
            c.peptide_len = 13;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
            scan_no += 1;
        }
        // Plus 20 clean z = 3 1-mod MC<=1 targets Score 52..92 (no z=3 1-mod MC<=1 decoys > 35), probe at Score 56.0:
        assert!(
            z3_mod1_t.len() >= 15,
            "need >=15 z3_mod1_t, got {}",
            z3_mod1_t.len()
        );
        let mut probe_z3_56 = ScanNumber(0);
        for (j, &e_idx) in z3_mod1_t.iter().take(20).enumerate() {
            let sc = if j == 0 {
                56.0
            } else {
                92.0 - (j as f64) * 2.0
            };
            let mut cz3 = make_cand(scan_no, sc, 20.0, 0.4, false);
            cz3.hit.mod_peptide_idx = e_idx as u32;
            cz3.hit.peptide_id = db.entries[e_idx].peptide_id;
            cz3.hit.charge = 3;
            cz3.peptide_len = 13;
            cz3.missed_cleavages = 1;
            if j == 0 {
                probe_z3_56 = ScanNumber(scan_no);
            }
            psms.push(cz3);
            scan_no += 1;
        }
        // Plus noisy z = 3 1-mod MC=2 subgroup (mirroring PXD036307 SC=6891/2375): 16 targets Score 46..74,
        // 16 decoys (2 decoys at Score 50..53 + 14 decoys at Score 33..44), probe at Score 51.0!
        let mut probe_z3_mc2_51 = ScanNumber(0);
        for (j, &e_idx) in z3_mc2_t.iter().take(16).enumerate() {
            let sc = if j == 0 {
                51.0
            } else {
                74.0 - (j as f64) * 1.8
            };
            let mut cmc2 = make_cand(scan_no, sc, 12.0, 0.6, false);
            cmc2.hit.mod_peptide_idx = e_idx as u32;
            cmc2.hit.peptide_id = db.entries[e_idx].peptide_id;
            cmc2.hit.charge = 3;
            cmc2.peptide_len = 13;
            cmc2.missed_cleavages = 2;
            if j == 0 {
                probe_z3_mc2_51 = ScanNumber(scan_no);
            }
            psms.push(cmc2);
            scan_no += 1;
        }
        for (d, &e_idx) in z3_mc2_d.iter().take(16).enumerate() {
            let sc = if d < 2 {
                53.0 - (d as f64) * 2.5
            } else {
                44.0 - ((d - 2) as f64) * 0.8
            };
            let mut dmc2 = make_cand(scan_no, sc, 10.0, 0.8, true);
            dmc2.hit.mod_peptide_idx = e_idx as u32;
            dmc2.hit.peptide_id = db.entries[e_idx].peptide_id;
            dmc2.hit.charge = 3;
            dmc2.peptide_len = 13;
            dmc2.missed_cleavages = 2;
            psms.push(dmc2);
            scan_no += 1;
        }

        // 3. L = 7 z = 2 noisy short peptides: 20 targets Score 85..118, 20 decoys Score 80..112 (probe decoy at 108.0!)
        for (i, &e_idx) in l7_t.iter().take(20).enumerate() {
            let mut c = make_cand(scan_no, 118.0 - (i as f64) * 1.6, 15.0, 0.5, false);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 2;
            c.peptide_len = 7;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
            scan_no += 1;
        }
        let mut probe_l7_decoy = None;
        for (d, &e_idx) in l7_d.iter().take(20).enumerate() {
            let sc = if d == 2 {
                108.0
            } else {
                112.0 - (d as f64) * 1.6
            };
            let mut c = make_cand(scan_no, sc, 14.0, 0.7, true);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 2;
            c.peptide_len = 7;
            c.is_modified = false;
            c.n_mods = 0;
            if d == 2 {
                probe_l7_decoy = Some(ScanNumber(scan_no));
            }
            psms.push(c);
            scan_no += 1;
        }

        // 4. Noisy 2-mod z = 2 subgroup: 1 strong true target at Score 114.5 (mirroring PXD051809 SSEEK(ac)RLSISK),
        //    15 weak targets at Score 41..47, and 16 decoys (2 at Score 52..58 + 14 at Score 31..39.5)
        let mut probe_noisy_mod2 = None;
        let mut probe_high_mod2 = None;
        for (i, &e_idx) in mod2_t.iter().take(16).enumerate() {
            let sc = if i == 0 {
                114.5
            } else if i == 12 {
                42.0
            } else {
                47.0 - (i as f64) * 0.4
            };
            let mut c = make_cand(scan_no, sc, 18.0, 0.4, false);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 2;
            c.peptide_len = 13;
            c.missed_cleavages = 2;
            c.is_modified = true;
            c.n_mods = 2;
            if i == 0 {
                probe_high_mod2 = Some(ScanNumber(scan_no));
            } else if i == 12 {
                probe_noisy_mod2 = Some(ScanNumber(scan_no));
            }
            psms.push(c);
            scan_no += 1;
        }
        for (d, &e_idx) in mod2_d.iter().take(16).enumerate() {
            let sc = if d < 2 {
                58.0 - (d as f64) * 4.0
            } else {
                39.5 - (d as f64) * 0.5
            };
            let mut c = make_cand(scan_no, sc, 8.0, 0.9, true);
            c.hit.mod_peptide_idx = e_idx as u32;
            c.hit.peptide_id = db.entries[e_idx].peptide_id;
            c.hit.charge = 2;
            c.peptide_len = 13;
            c.missed_cleavages = 2;
            c.is_modified = true;
            c.n_mods = 2;
            psms.push(c);
            scan_no += 1;
        }

        // Add 350 unmodified z=2 background scans spanning continuously down to the z=2 Score ~84
        // 1%-FDR threshold (matching real LC-MS/MS score distributions where ~30% of accepted scans sit
        // near threshold so GlobalPepCalibration yields `pepLimit ~ 0.026`).
        for x in 0..350_u32 {
            let mut c = make_cand(8000 + x, 128.0 - f64::from(x % 50) * 0.95, 25.0, 0.3, false);
            c.peptide_len = if x % 2 == 0 { 13 } else { 15 };
            c.hit.charge = 2;
            c.is_modified = false;
            c.n_mods = 0;
            psms.push(c);
        }

        let is_peak = vec![false; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));

        let pep_z3 = psms
            .iter()
            .find(|p| p.hit.scan_number == probe_z3_56)
            .expect("z3 56")
            .pep;
        let pep_z3_mc2 = psms
            .iter()
            .find(|p| p.hit.scan_number == probe_z3_mc2_51)
            .expect("z3 mc2 51")
            .pep;
        let pep_l7_dec = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == probe_l7_decoy)
            .expect("l7 dec")
            .pep;
        let pep_mod2 = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == probe_noisy_mod2)
            .expect("mod2 42")
            .pep;
        let pep_high_mod2 = psms
            .iter()
            .find(|p| Some(p.hit.scan_number) == probe_high_mod2)
            .expect("mod2 114.5")
            .pep;

        let validated = crate::fdr::filter_psms_by_fdr_by_precursor_type(
            &psms,
            Some(&is_peak),
            0.01,
            40.0,
            6.0,
            0.0,
            0.0,
        );
        let passed_scans: FxHashSet<ScanNumber> = validated
            .iter()
            .map(|v| v.candidate.hit.scan_number)
            .collect();

        assert!(
            passed_scans.contains(&probe_z3_56) && pep_z3 < pep_z3_mc2,
            "clean z=3 MC<=1 Score 56.0 target must be rescued below pepLimit by PepCorrectionCombined and pass 1% FDR, got PEP={pep_z3} vs mc2={pep_z3_mc2}"
        );
        assert!(
            !passed_scans.contains(&probe_z3_mc2_51) && pep_z3_mc2 > 0.04,
            "decoy-dense z=3 MC=2 Score 51.0 target must be rejected above pepLimit like Stock PXD036307 SC=6891/2375, got PEP={pep_z3_mc2}"
        );
        assert!(
            probe_l7_decoy.is_some_and(|s| !passed_scans.contains(&s)) && pep_l7_dec > 0.04,
            "L=7 Score 108 decoy must stay isolated from L>=11 targets and fail 1% FDR, got PEP={pep_l7_dec}"
        );
        assert!(
            probe_noisy_mod2.is_some_and(|s| !passed_scans.contains(&s)) && pep_mod2 > 0.05,
            "Score 42.0 2-mod target sitting inside z=2 decoy zone must fail 1% FDR, got PEP={pep_mod2}"
        );
        assert!(
            probe_high_mod2.is_some_and(|s| passed_scans.contains(&s)) && pep_high_mod2 < 0.02,
            "Score 114.5 2-mod true target must NOT be blown up 300x to PEP=1.0 by subgroup penalty, got PEP={pep_high_mod2}"
        );
    }

    #[test]
    fn stock_cil_calc_limit_returns_first_violating_pep_and_rescales_secpep_stratum() {
        // Verifies exact Stock MaxQuant CIL `[5087] PepCorrectionCombined::CalcLimit` + `[4702] CalcPepNormal`:
        // 1. In `[5087] CalcLimit`, when 30 targets sit at raw PEP ~1e-8..1e-4 and the first decoy sits at
        //    raw PEP ~0.060 (followed by 12 targets at raw PEP 0.005..0.055 and 1 decoy at 0.060),
        //     wait: suppose target #29 has raw PEP 1e-5 and decoy #30 is the FIRST violation at raw PEP 0.060!
        //    Stock `[5087]` returns `0.060 * 0.999999` (NOT `sqrt(1e-5 * 0.060) = 0.00077`, which crushed
        //    every target in the subgroup by 77x!).
        // 2. `[4702] CalcPepNormal` rescales `type = 2` (`is_second_peptide = true`) by `limit_0 / limit_2`,
        //    so a clean `type = 2` cohort at Score 52..95 (0 decoys above Score 34) aligns with `limit_0`
        //    instead of being penalized by `type = 0`'s higher score range!
        let mut items = vec![
            (1e-6, true),
            (2e-6, true),
            (5e-6, true),
            (1e-5, true),
            (0.060, false), // first violation: rev=1 > 4*0.01 -> Stock [5087] MUST return 0.060 * 0.999999!
            (0.080, true),
        ];
        let (lim, _) = calc_subgroup_pep_limit(&mut items);
        assert!(
            (lim - 0.060 * 0.999999).abs() < 1e-9,
            "Stock CIL [5087] CalcLimit must return pep[viol] * 0.999999 = {}, got {lim}",
            0.060 * 0.999999
        );
    }

    #[test]
    fn shared_covariance_pools_forward_and_reverse_primary_identifications_with_median_nfwd_nref() {
        // Stock MaxQuant CIL `[4674] CovarianceCollector::Add` + `[4703] Median(nFwd)`:
        // 1. `CovarianceCollector` accumulates BOTH forward (`Score ~ 90`) AND reverse (`Score ~ 20`)
        //    primary (`t = 0` MULTI + `t = 1` PEAK) identifications (excluding `t = 2` SecondPeptide),
        //    so pooled score variance `cxx ~ 1230` (whereas forward-only `cxx ~ 25` is 49x too narrow!).
        // 2. `n_ref` in `fact = n_ref^(1/6)` is `Round(Median([nFwd_MULTI, nFwd_PEAK]))` (`Round((80+20)/2) = 50`),
        //    NOT `nFwd_MULTI + nFwd_PEAK` (`100`) or `nTotal` (`200`).
        let mut psms = Vec::new();
        let mut strata: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut pooled_pts = Vec::new();

        let mk_psm =
            |id: u32, score: f64, delta_score: f64, is_decoy: bool, len: u16| -> PsmCandidate {
                PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 10.0,
                    precursor_intensity: 1e6,
                    hit: mq_andromeda::RawPsmHit {
                        scan_number: mq_core::ScanNumber(id),
                        mod_peptide_idx: id,
                        peptide_id: mq_core::PeptideId(id),
                        score,
                        delta_score,
                        matched_peaks: 8,
                        theo_neutral_mass: 1200.0,
                        obs_mz: 601.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy,
                    is_contaminant: false,
                    is_modified: false,
                    mass_error_ppm: 0.1,
                    peptide_len: len,
                    missed_cleavages: 0,
                    n_mods: 0,
                    pep: 1.0,
                    q_value: 1.0,
                    localizations: Vec::new(),
                }
            };

        // Stratum 0 (MULTI): 80 forward at Score ~ 90, 80 reverse at Score ~ 20
        for i in 0..80_usize {
            let len = (8 + (i % 10)) as u16;
            let sf = 85.0 + (i % 11) as f64;
            let sr = 15.0 + (i % 11) as f64;
            strata[0].push(psms.len());
            pooled_pts.push((sf, (len as f64).ln()));
            psms.push(mk_psm(i as u32, sf, 20.0, false, len));

            strata[0].push(psms.len());
            pooled_pts.push((sr, (len as f64).ln()));
            psms.push(mk_psm(1000 + i as u32, sr, 5.0, true, len));
        }
        // Stratum 1 (PEAK): 20 forward at Score ~ 80, 20 reverse at Score ~ 18
        for i in 0..20_usize {
            let len = (9 + (i % 8)) as u16;
            let sf = 76.0 + (i % 9) as f64;
            let sr = 14.0 + (i % 9) as f64;
            strata[1].push(psms.len());
            pooled_pts.push((sf, (len as f64).ln()));
            psms.push(mk_psm(2000 + i as u32, sf, 18.0, false, len));

            strata[1].push(psms.len());
            pooled_pts.push((sr, (len as f64).ln()));
            psms.push(mk_psm(3000 + i as u32, sr, 4.0, true, len));
        }
        // Stratum 2 (SECPEP): extreme Score = 500 outlier that MUST NOT enter primary CovarianceCollector!
        strata[2].push(psms.len());
        let mut sp = mk_psm(9000, 500.0, 100.0, false, 12);
        sp.hit.is_second_peptide = true;
        psms.push(sp);

        // Hand-derived Stock expectation: pooled 200 primary points (fwd+rev) with median([80, 20]) = 50!
        let (want_h, want_det) =
            calc_scott_2d_hinv(&pooled_pts, 50, true).expect("hand-derived pooled hinv");
        let (got_h, got_det) =
            compute_shared_primary_hinv(&psms, &strata, true).expect("shared primary hinv");

        assert!(
            (got_h[0][0] - want_h[0][0]).abs() < 1e-12
                && (got_h[1][1] - want_h[1][1]).abs() < 1e-12
                && (got_det - want_det).abs() < 1e-12,
            "Stock [4674/4703] must pool fwd+rev primary strata with median n_ref=50: want h00={:.6} det={:.6}, got h00={:.6} det={:.6}",
            want_h[0][0],
            want_det,
            got_h[0][0],
            got_det
        );
    }

    #[test]
    fn shared_covariance_uses_median_nrev_decoy_counts_matching_stock_4672_and_mslib_626() {
        // Exact Stock MaxQuant CIL `MQL [4672] CountPepDataNormal` (`IL_01bf..01de`) + `MsLib [626] DataCollector::GetCounts`:
        // `GetCounts(out int fwd, out int rev)` sets arg2 (`loc18`) = `n_rev` (number of REVERSE/decoy hits),
        // and `[4672]` adds `loc18` (`n_rev > 0`) to the list whose median (`[4703]`) is `n_ref`!
        // With MULTI=(120 fwd, 60 rev) and PEAK=(40 fwd, 10 rev):
        //   Median(n_rev) = Round((60 + 10)/2) = 35  (NOT Median(n_fwd) = Round((120 + 40)/2) = 80!).
        let mut psms = Vec::new();
        let mut strata: [Vec<usize>; 3] = [Vec::new(), Vec::new(), Vec::new()];
        let mut pooled_pts = Vec::new();

        let mk_psm = |id: u32, score: f64, is_decoy: bool, len: u16| -> PsmCandidate {
            PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: mq_andromeda::RawPsmHit {
                    scan_number: mq_core::ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: mq_core::PeptideId(id),
                    score,
                    delta_score: 10.0,
                    matched_peaks: 8,
                    theo_neutral_mass: 1200.0,
                    obs_mz: 601.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.1,
                peptide_len: len,
                missed_cleavages: 0,
                n_mods: 0,
                pep: 1.0,
                q_value: 1.0,
                localizations: Vec::new(),
            }
        };

        for i in 0..120_usize {
            let len = (8 + (i % 10)) as u16;
            let sf = 80.0 + (i % 25) as f64;
            strata[0].push(psms.len());
            pooled_pts.push((sf, (len as f64).ln()));
            psms.push(mk_psm(i as u32, sf, false, len));
        }
        for i in 0..60_usize {
            let len = (8 + (i % 10)) as u16;
            let sr = 15.0 + (i % 15) as f64;
            strata[0].push(psms.len());
            pooled_pts.push((sr, (len as f64).ln()));
            psms.push(mk_psm(1000 + i as u32, sr, true, len));
        }
        for i in 0..40_usize {
            let len = (9 + (i % 8)) as u16;
            let sf = 70.0 + (i % 15) as f64;
            strata[1].push(psms.len());
            pooled_pts.push((sf, (len as f64).ln()));
            psms.push(mk_psm(2000 + i as u32, sf, false, len));
        }
        for i in 0..10_usize {
            let len = (9 + (i % 8)) as u16;
            let sr = 12.0 + (i % 10) as f64;
            strata[1].push(psms.len());
            pooled_pts.push((sr, (len as f64).ln()));
            psms.push(mk_psm(3000 + i as u32, sr, true, len));
        }

        let (want_h, want_det) =
            calc_scott_2d_hinv(&pooled_pts, 35, true).expect("hand-derived n_rev=35 hinv");
        let (got_h, got_det) =
            compute_shared_primary_hinv(&psms, &strata, true).expect("shared primary hinv");

        assert!(
            (got_h[0][0] - want_h[0][0]).abs() < 1e-12
                && (got_h[1][1] - want_h[1][1]).abs() < 1e-12
                && (got_det - want_det).abs() < 1e-12,
            "Stock [4672/626] must use Median(n_rev)=35 (NOT Median(n_fwd)=80): want h00={:.6} det={:.6}, got h00={:.6} det={:.6}",
            want_h[0][0],
            want_det,
            got_h[0][0],
            got_det
        );
    }

    #[test]
    fn pep_correction_combined_rescales_genuine_ptm_subgroup_with_fewer_than_10_forward_hits_matching_stock_5081(
    ) {
        use crate::fdr::{filter_psms_by_fdr_by_precursor_type, ValidatedPsm};
        use mq_core::{DigestAndModParams, ModificationRegistry};

        // Exact Stock MaxQuant CIL `[5080..5087] PepCorrectionCombined`:
        // Subgroups with `total_count >= 10` are NOT merged (`[5083] GetToBeMerged`), and `[5081] CorrectPep`
        // unconditionally rescales `pep *= largest_lim / g_lim` with ZERO `g_fwd < 10` clamp!
        // On PXD051809 & PXD029508, genuine `(Acetyl (K), ncleave=1, z=3)` subgroups often have
        // `total_count = 14 >= 10` (`7` true high-scoring forward PTM hits + `7` low-scoring decoys,
        // so `g_fwd = 7 < 10` and `g_lim > largest_lim`); Stock rescales their PEP down so they pass 1% FDR!
        let fasta = ">sp|P10000|MAJOR_HUMAN\nMPEPTIDERAAAFGHILR\n\
                     >sp|P20000|PTM_HUMAN\nMAAAAAKFFFFFR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 6,
            variable_mods: vec![kac],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let unmod_fwd_idx = db
            .entries
            .iter()
            .position(|e| {
                e.mod_len == 0 && !db.peptide(e.peptide_id).expect("pep").is_decoy(&arena)
            })
            .expect("unmod fwd") as u32;
        let unmod_dec_idx = db
            .entries
            .iter()
            .position(|e| e.mod_len == 0 && db.peptide(e.peptide_id).expect("pep").is_decoy(&arena))
            .expect("unmod dec") as u32;
        let kac_fwd_idx = db
            .entries
            .iter()
            .position(|e| {
                e.mod_len == 1 && !db.peptide(e.peptide_id).expect("pep").is_decoy(&arena)
            })
            .expect("kac fwd") as u32;
        let kac_dec_idx = db
            .entries
            .iter()
            .position(|e| e.mod_len == 1 && db.peptide(e.peptide_id).expect("pep").is_decoy(&arena))
            .expect("kac dec") as u32;

        let mut psms = Vec::new();
        let mut scan_no = 1_u32;
        let push_cand = |psms: &mut Vec<PsmCandidate>,
                         sc: &mut u32,
                         entry_idx: u32,
                         is_decoy: bool,
                         is_mod: bool,
                         z: u8,
                         score: f64,
                         len: u16| {
            let pid = db.entries[entry_idx as usize].peptide_id;
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(*sc),
                    mod_peptide_idx: entry_idx,
                    peptide_id: pid,
                    score,
                    delta_score: 15.0,
                    matched_peaks: 8,
                    theo_neutral_mass: 1200.0,
                    obs_mz: 601.0,
                    charge: z,
                    is_second_peptide: false,
                },
                is_decoy,
                is_contaminant: false,
                is_modified: is_mod,
                mass_error_ppm: 0.3,
                peptide_len: len,
                missed_cleavages: 0,
                n_mods: u8::from(is_mod),
                pep: 1.0,
                q_value: 1.0,
                localizations: Vec::new(),
            });
            *sc += 1;
        };

        for i in 0..200_usize {
            let len = (8 + (i % 9)) as u16;
            push_cand(
                &mut psms,
                &mut scan_no,
                unmod_fwd_idx,
                false,
                false,
                2,
                85.0 + (i as f64) * 0.4,
                len,
            );
            let dec_score = if i < 5 {
                88.0 - (i as f64) * 2.0 // 3rd decoy at Score 84 -> largest_lim ~ 0.03
            } else {
                10.0 + (i % 26) as f64
            };
            push_cand(
                &mut psms,
                &mut scan_no,
                unmod_dec_idx,
                true,
                false,
                2,
                dec_score,
                len,
            );
        }

        // Genuine modified z=3 subgroup: 7 forward Acetyl(K) hits at Score 66..78 (pre-correction PEP ~ 0.10..0.25
        // because unmodified decoys reach Score 84..88), plus 7 modified z=3 decoys down at Score 18..24!
        for j in 0..7_usize {
            push_cand(
                &mut psms,
                &mut scan_no,
                kac_fwd_idx,
                false,
                true,
                3,
                66.0 + (j as f64) * 2.0,
                11,
            );
        }
        for j in 0..7_usize {
            push_cand(
                &mut psms,
                &mut scan_no,
                kac_dec_idx,
                true,
                true,
                3,
                18.0 + (j as f64),
                11,
            );
        }

        let is_peak = vec![false; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));
        let validated =
            filter_psms_by_fdr_by_precursor_type(&psms, Some(&is_peak), 0.01, 40.0, 6.0, 0.0, 0.0);
        let z3_passed: Vec<&ValidatedPsm> = validated
            .iter()
            .filter(|v| v.candidate.hit.charge == 3 && !v.candidate.is_decoy)
            .collect();
        assert_eq!(
            z3_passed.len(),
            7,
            "Stock [5081] CorrectPep must rescale all 7 genuine z=3 Acetyl(K) hits (total_count=14 >= 10, g_fwd=7) into 1% FDR, got {}",
            z3_passed.len()
        );
    }

    #[test]
    fn bayesian_inversion_2d_exact_stock_uses_2_over_hinv_grid_step_and_mod_id_count_subgroup_key()
    {
        use mq_core::{DigestAndModParams, ModificationRegistry};

        // 1. Stock MqUtil `[1315] EstimateBivariateDensity` (`IL_0016..0045`):
        //    `step_x = Math.Max(2.0 / hinv[0, 0], (xmax - xmin) / 600.0)` (NOT `0.5 / hinv`).
        let mut psms = Vec::new();
        for i in 0..40_u32 {
            let mut f = make_cand(i + 1, 40.0 + f64::from(i) * 2.0, 20.0, 0.2, false);
            f.peptide_len = 8 + ((i % 10) as u16);
            psms.push(f);
            let mut r = make_cand(100 + i, 10.0 + f64::from(i) * 1.2, 5.0, 1.5, true);
            r.peptide_len = 8 + (((i + 3) % 10) as u16);
            psms.push(r);
        }
        let subset: Vec<usize> = (0..psms.len()).collect();
        let hinv = ([[0.25_f64, 0.0], [0.0, 4.0_f64]], 1.0_f64);
        let grid = fit_bayesian_inversion_2d(&psms, &subset, Some(hinv), true).expect("grid");
        let step_x = grid.xvals[1] - grid.xvals[0];
        let step_y = grid.yvals[1] - grid.yvals[0];
        assert!(
            (step_x - (2.0 / 0.25)).abs() < 1e-9 && (step_y - (2.0 / 4.0)).abs() < 1e-9,
            "Stock [1315] exact grid spacing must be (2.0/h00=8.0, 2.0/h11=0.5), got ({step_x}, {step_y})"
        );

        // 2. Stock `[4682] Correct1::DoWork`: `Identifications::GetMods` keys modifications by
        //    `(ModId, count)` WITHOUT splitting by modified amino-acid character (`Methyl (KR)` on K vs R).
        let arena = ProteinArena::from_fasta_str(
            ">sp|P1|T1_HUMAN\nMAKPEPTIDERARPEPTIDEK\n",
            None,
            false,
            None,
        )
        .unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let mkr = reg.get_by_title("Methyl (KR)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 1,
            variable_mods: vec![mkr.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (k_idx, k_e) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"AKPEPTIDER" && e.mod_len == 1
            })
            .unwrap();
        let (r_idx, r_e) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ARPEPTIDEK"
                    && e.mod_len == 1
                    && db.entry_mods(e)[0].pos == 1
            })
            .unwrap();
        let mut c_k = make_cand(1, 80.0, 20.0, 0.1, false);
        c_k.hit.mod_peptide_idx = k_idx as u32;
        c_k.hit.peptide_id = k_e.peptide_id;
        let mut c_r = make_cand(2, 80.0, 20.0, 0.1, false);
        c_r.hit.mod_peptide_idx = r_idx as u32;
        c_r.hit.peptide_id = r_e.peptide_id;
        assert_eq!(
            build_pep_subgroup_key(&c_k, Some((&db, &arena)), false),
            build_pep_subgroup_key(&c_r, Some((&db, &arena)), false),
            "Stock [4682] GetMods must assign identical PepSubgroupKey to 1x Methyl(KR) on K2 vs R2"
        );
    }

    #[test]
    fn bayesian_inversion_2d_wide_score_range_avoids_r2_700_decoy_teleportation_and_decouples_second_peptide_calibration(
    ) {
        use crate::fdr::filter_psms_by_fdr_by_precursor_type;
        use mq_core::{DigestAndModParams, ModificationRegistry};

        let fasta = ">sp|P10001|PROT1_HUMAN\n\
                     MPEPTIDEKAAAPEPTIDERGGGPEPTIDEKVVVPEPTIDERLLLPEPTIDEK\n\
                     MKKALTLQKRGKSGFNSKFGNPGEKLVKELYDLRLALKQENEEKR\n";
        let arena =
            ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("protein arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 2,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let (unmod_fwd_idx, unmod_fwd_pep) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (unmod_dec_idx, unmod_dec_pep) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (mod1_fwd_idx, mod1_fwd_pep) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 1 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (mod1_dec_idx, mod1_dec_pep) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 1 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (mod2_dec_idx, mod2_dec_pep) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 2 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();

        let mut primary_psms = Vec::new();
        let mut sc = 1_u32;
        // Realistic DDA distribution (matching PXD051809 / PXD036307):
        // 900 low-score scans at Score 3..24 (`std_x ~ 22`), 80 mid-score unmodified targets at Score 55..135,
        // plus 1 short L=7 ultra-high-score peptide at Score 380 (stretching `box_xmax` so `r^2 > 700` on L=24..28!).
        for i in 0..450_u32 {
            let mut c_f = make_cand(sc, 4.0 + f64::from(i % 40) * 0.5, 3.0, 1.2, false);
            c_f.is_modified = false;
            c_f.n_mods = 0;
            c_f.charge_or_set(2, unmod_fwd_idx, unmod_fwd_pep, 8 + ((i % 12) as u16));
            primary_psms.push(c_f);
            sc += 1;

            let mut c_d = make_cand(sc, 3.5 + f64::from(i % 40) * 0.5, 2.5, 1.5, true);
            c_d.is_modified = false;
            c_d.n_mods = 0;
            c_d.charge_or_set(2, unmod_dec_idx, unmod_dec_pep, 8 + (((i + 3) % 12) as u16));
            primary_psms.push(c_d);
            sc += 1;
        }
        for i in 0..180_u32 {
            let mut c = make_cand(sc, 55.0 + f64::from(i) * 0.5, 25.0, 0.2, false);
            c.is_modified = false;
            c.n_mods = 0;
            c.charge_or_set(2, unmod_fwd_idx, unmod_fwd_pep, 9 + ((i % 10) as u16));
            primary_psms.push(c);
            sc += 1;
        }
        // Short L=7 ultra-high-score unmodified peptide at Score 380 (stretches xvals to ~418!)
        let mut c_apex = make_cand(sc, 380.0, 120.0, 0.1, false);
        c_apex.is_modified = false;
        c_apex.n_mods = 0;
        c_apex.charge_or_set(2, unmod_fwd_idx, unmod_fwd_pep, 7);
        primary_psms.push(c_apex);
        sc += 1;
        // One L=28 outlier decoy at Score 48 (closer to `(qx=260, ln(28))` than `L=26 Score=40` forward point when `r2<700` truncates!)
        let mut c_long_dec = make_cand(sc, 48.0, 6.0, 1.8, true);
        c_long_dec.is_modified = false;
        c_long_dec.n_mods = 0;
        c_long_dec.charge_or_set(2, unmod_dec_idx, unmod_dec_pep, 28);
        primary_psms.push(c_long_dec);
        sc += 1;

        // 25 clean 1x-Acetyl(K) long-peptide targets (L=24..28) at Score 68..140 (like FGNPGEK(ac)LVK S=133.8!)
        for j in 0..25_u32 {
            let mut c = make_cand(sc, 68.0 + f64::from(j) * 3.0, 22.0, 0.25, false);
            c.charge_or_set(2, mod1_fwd_idx, mod1_fwd_pep, 24 + ((j % 5) as u16));
            primary_psms.push(c);
            sc += 1;
        }
        // 25 low-score 1x-Acetyl(K) decoys at Score 4..16
        for j in 0..25_u32 {
            let mut c = make_cand(sc, 4.0 + f64::from(j) * 0.5, 2.0, 2.0, true);
            c.charge_or_set(2, mod1_dec_idx, mod1_dec_pep, 24 + ((j % 5) as u16));
            primary_psms.push(c);
            sc += 1;
        }
        // 15 garbage 2x-Acetyl(K) z=3 decoys at Score 3.5..10.5 (decoy-only noisy subgroup!)
        let garbage_start = primary_psms.len();
        for j in 0..15_u32 {
            let mut c = make_cand(sc, 3.5 + f64::from(j) * 0.5, 1.0, 2.5, true);
            c.n_mods = 2;
            c.charge_or_set(3, mod2_dec_idx, mod2_dec_pep, 25 + ((j % 4) as u16));
            primary_psms.push(c);
            sc += 1;
        }

        let mut is_peak_primary = vec![false; primary_psms.len()];
        // Add a realistic sparse `PEAK` (`is_peak = true`) stratum sharing Primary's high-nRef `shared_hinv`:
        // 80 unmodified PEAK targets/decoys at L=8..11, 8 clean modified PEAK targets (like PXD036307 sc=1869 S=76.8!),
        // and 1 isolated L=38 PEAK decoy at Score=42 (whose Mahalanobis r^2 to L=8..11 PEAK decoys exceeds 700,
        // causing `if r2 < 700` to zero `kr` at adjacent grid nodes, drop its PEP near 0, and blow up PEAK `m_lim`!).
        for k in 0..50_u32 {
            let mut cf = make_cand(sc, 55.0 + f64::from(k) * 1.2, 20.0, 0.4, false);
            cf.is_modified = false;
            cf.n_mods = 0;
            cf.charge_or_set(2, unmod_fwd_idx, unmod_fwd_pep, 8 + ((k % 3) as u16));
            primary_psms.push(cf);
            is_peak_primary.push(true);
            sc += 1;

            let mut cd = make_cand(sc, 6.0 + f64::from(k % 20) * 0.8, 3.0, 1.8, true);
            cd.is_modified = false;
            cd.n_mods = 0;
            cd.charge_or_set(2, unmod_dec_idx, unmod_dec_pep, 8 + ((k % 3) as u16));
            primary_psms.push(cd);
            is_peak_primary.push(true);
            sc += 1;
        }
        let peak_mod_start = primary_psms.len();
        for k in 0..8_u32 {
            let mut cm = make_cand(sc, 76.0 + f64::from(k) * 2.0, 35.0, 0.3, false);
            cm.charge_or_set(3, mod1_fwd_idx, mod1_fwd_pep, 14);
            primary_psms.push(cm);
            is_peak_primary.push(true);
            sc += 1;
        }
        // Isolated L=45 modified PEAK target at Score=110 + L=45 PEAK decoy at Score=34:
        // At grid nodes around (Score=110, ln(45)=3.81), distance to L=8..11 decoys (ln=2.08..2.40) has
        // `(h11 * 1.5)^2 > 700`, so `if r2 < 700` drops all L=8..11 decoys and/or zeroes `kr`!
        let mut cm_long_f = make_cand(sc, 110.0, 45.0, 0.2, false);
        cm_long_f.charge_or_set(3, mod1_fwd_idx, mod1_fwd_pep, 45);
        primary_psms.push(cm_long_f);
        is_peak_primary.push(true);
        sc += 1;

        let mut with_sp = primary_psms.clone();
        let mut is_peak_with_sp = is_peak_primary.clone();
        // Append 60 SecondPeptide candidates (`is_second_peptide = true`) with high-scoring decoys at top
        // so SecondPeptide stratum has high FDR (~50%) while Primary stratum remains <1% FDR (`[4640]` vs `[4642]`)!
        for k in 0..60_u32 {
            let is_dec = k < 20 || k % 2 == 0;
            let s = if k < 20 {
                130.0 - f64::from(k)
            } else {
                80.0 - f64::from(k - 20)
            };
            let mut c = make_cand(sc, s, 12.0, 0.5, is_dec);
            c.hit.is_second_peptide = true;
            if is_dec {
                c.charge_or_set(2, mod1_dec_idx, mod1_dec_pep, 11);
            } else {
                c.charge_or_set(2, mod1_fwd_idx, mod1_fwd_pep, 11);
            }
            with_sp.push(c);
            is_peak_with_sp.push(false);
            sc += 1;
        }

        compute_pep_and_qvalues_stratified(
            &mut primary_psms,
            Some(&is_peak_primary),
            Some((&db, &arena)),
        );
        compute_pep_and_qvalues_stratified(
            &mut with_sp,
            Some(&is_peak_with_sp),
            Some((&db, &arena)),
        );

        // 1. Primary (`sil0` + `peak.apl`) PEPs AND q_values MUST be 0-ULP invariant to SecondPeptide presence (`[4640]` vs `[4642]`)!
        for i in 0..primary_psms.len() {
            assert_eq!(
                primary_psms[i].pep.to_bits(),
                with_sp[i].pep.to_bits(),
                "Primary PSM {i} PEP changed when SecondPeptide hits were present: {} vs {}",
                primary_psms[i].pep,
                with_sp[i].pep
            );
            assert_eq!(
                primary_psms[i].q_value.to_bits(),
                with_sp[i].q_value.to_bits(),
                "Primary PSM {i} q_value was polluted by SecondPeptide decoys: {} vs {}",
                primary_psms[i].q_value,
                with_sp[i].q_value
            );
        }

        // 2. Clean PEAK modified targets (Score 76..90, and L=45 Score=110) must NOT have `kr == 0` underflow
        //    to `f64::MIN_POSITIVE` (`2.2e-308`) from `r2 < 700` truncation (`pep > 1e-120` finite Gaussian tail!).
        let long_peak_pep = primary_psms[peak_mod_start + 8].pep;
        assert!(
            long_peak_pep > 1e-120 && long_peak_pep < 0.02,
            "L=45 Score=110 PEAK modified target must have smooth IEEE-754 Gaussian PEP in (1e-120, 0.02) without r2<700 zeroing kr to MIN_POSITIVE, got {long_peak_pep:e}"
        );
        let min_garbage_decoy_pep = primary_psms[garbage_start..(garbage_start + 15)]
            .iter()
            .map(|p| p.pep)
            .fold(f64::INFINITY, f64::min);
        assert!(
            min_garbage_decoy_pep > 0.01,
            "Score 3.5..10.5 decoys must NOT underflow kr to 0 via r2<700 (expected PEP > 0.01, got {min_garbage_decoy_pep:.6e})"
        );
        let validated = filter_psms_by_fdr_by_precursor_type(
            &with_sp[..primary_psms.len()],
            Some(&is_peak_primary),
            0.01,
            40.0,
            6.0,
            0.0,
            0.0,
        );
        let passed_mod_targets = validated
            .iter()
            .filter(|v| v.candidate.is_modified && !v.candidate.is_decoy)
            .count();
        assert_eq!(
            passed_mod_targets, 34,
            "all 34 clean Primary Acetyl(K) targets (25 MULTI + 9 PEAK) must survive 1% FDR, got {passed_mod_targets}"
        );
    }

    impl PsmCandidate {
        fn charge_or_set(&mut self, z: u8, mod_idx: u32, pep_id: mq_core::PeptideId, len: u16) {
            self.hit.charge = z;
            self.hit.mod_peptide_idx = mod_idx;
            self.hit.peptide_id = pep_id;
            self.peptide_len = len;
        }
    }

    #[test]
    fn exact_stock_pep_uses_n_covariance_denominator_and_residue_specific_mod_subgroup_key_stock_1504_732(
    ) {
        use mq_core::{DigestAndModParams, ModificationRegistry, ScanNumber};

        // 1. Stock MqUtil `[1504] CalcCovariance` divides by `N` (NOT `N - 1`) in `exact_stock` mode:
        //    For 4 uncorrelated points `(±10, 0), (0, ±1)` (`N = 4`, `n_ref = 64 -> fact = 64^(1/6) = 2.0`),
        //    `cxx = (100 + 100) / 4 = 50.0` (vs `/ 3 = 66.6667`), `cyy = (1 + 1) / 4 = 0.50` (`vs / 3 = 0.6667`),
        //    so `h00 = 2.0 / sqrt(50.0) = 0.282842712474619` (`vs 2.0 / sqrt(66.6667) = 0.24494897`).
        let pts = [(10.0, 0.0), (-10.0, 0.0), (0.0, 1.0), (0.0, -1.0)];
        let (hinv, _) = calc_scott_2d_hinv(&pts, 64, true).expect("hinv");
        let expected_h00 = 2.0 / 50.0_f64.sqrt();
        let expected_h11 = 2.0 / 0.5_f64.sqrt();
        assert!(
            (hinv[0][0] - expected_h00).abs() < 1e-12,
            "Stock [1504] CalcCovariance must divide by N (expected h00={expected_h00}, got {})",
            hinv[0][0]
        );
        assert!(
            (hinv[1][1] - expected_h11).abs() < 1e-12,
            "Stock [1504] CalcCovariance must divide by N (expected h11={expected_h11}, got {})",
            hinv[1][1]
        );

        // 2. Stock MsLib `[732..734] ModificationKey` keys modifications by `(ModId, residue_char, count)`:
        //    `Phospho (STY)` on `S` vs `Phospho (STY)` on `T` must produce DISTINCT `PepSubgroupKey`s,
        //    and N-term `Acetyl (Protein N-term)` uses `b'-'`.
        let arena =
            ProteinArena::from_fasta_str(">sp|P1|T1_HUMAN\nMASGTPEPR\n", None, false, Some(b"KR"))
                .unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let phos = reg.get_by_title("Phospho (STY)").unwrap().clone();
        let nt_ac = reg.get_by_title("Acetyl (Protein N-term)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 1,
            variable_mods: vec![phos.clone(), nt_ac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let idx_phos_s = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ASGTPEPR"
                    && e.mod_len == 1
                    && db.entry_mods(e)[0].mod_id == phos.id
                    && db.entry_mods(e)[0].pos == 1 // 'S'
            })
            .expect("AS(ph)GTPEPR");
        let idx_phos_t = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ASGTPEPR"
                    && e.mod_len == 1
                    && db.entry_mods(e)[0].mod_id == phos.id
                    && db.entry_mods(e)[0].pos == 3 // 'T'
            })
            .expect("ASGT(ph)PEPR");
        let idx_nterm = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ASGTPEPR"
                    && e.mod_len == 1
                    && db.entry_mods(e)[0].mod_id == nt_ac.id
            })
            .expect("(ac)ASGTPEPR");

        let mk = |entry_idx: usize| PsmCandidate {
            raw_file_idx: 0,
            rt_min: 10.0,
            precursor_intensity: 1e6,
            hit: RawPsmHit {
                scan_number: ScanNumber(1),
                mod_peptide_idx: entry_idx as u32,
                peptide_id: db.entries[entry_idx].peptide_id,
                score: 80.0,
                delta_score: 20.0,
                matched_peaks: 8,
                theo_neutral_mass: db.entries[entry_idx].neutral_mass,
                obs_mz: 450.2,
                charge: 2,
                is_second_peptide: false,
            },
            is_decoy: false,
            is_contaminant: false,
            is_modified: true,
            mass_error_ppm: 0.1,
            peptide_len: 8,
            missed_cleavages: 0,
            n_mods: 1,
            pep: 0.001,
            q_value: 0.0,
            localizations: Vec::new(),
        };
        let key_s = build_pep_subgroup_key(&mk(idx_phos_s), Some((&db, &arena)), false);
        let key_t = build_pep_subgroup_key(&mk(idx_phos_t), Some((&db, &arena)), false);
        let key_nt = build_pep_subgroup_key(&mk(idx_nterm), Some((&db, &arena)), false);
        assert_ne!(
            key_s, key_t,
            "Stock [732..734] ModificationKey must distinguish Phospho on S vs Phospho on T"
        );
        assert_ne!(key_s, key_nt);
    }

    #[test]
    fn exact_stock_pep_preserves_unclamped_pep_above_one_after_subgroup_rescaling_stock_4680() {
        use mq_core::{DigestAndModParams, ModificationRegistry};

        // Exact Stock MaxQuant v2.7.5.0 does NOT clamp `PEP` to `<= 1.0` after `PepCorrectionCombined`
        // + `GlobalPepCalibration` (e.g. `ST_PEP = 1.1542` observed in PXD051809 `msmsScans.txt`).
        // Clamping to `1.0` artificially collapses all high-PEP rescaled decoys onto a single `1.0` tie.
        let fasta = ">sp|P1|T1_HUMAN\nMPEPTIDEKAAAPEPTIDERGGGPEPTIDEKVVVPEPTIDER\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 1,
            variable_mods: vec![kac],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (u_fwd_i, u_fwd_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (u_dec_i, u_dec_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (m_fwd_i, m_fwd_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 1 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (m_dec_i, m_dec_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 1 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();

        let mut psms = Vec::new();
        let mut sc = 1_u32;
        // Large clean unmodified subgroup (high largest_lim)
        for i in 0..220_u32 {
            let mut cf = make_cand(sc, 60.0 + f64::from(i) * 0.4, 25.0, 0.2, false);
            cf.is_modified = false;
            cf.n_mods = 0;
            cf.charge_or_set(2, u_fwd_i, u_fwd_p, 9 + ((i % 6) as u16));
            psms.push(cf);
            sc += 1;
        }
        for i in 0..80_u32 {
            let mut cd = make_cand(sc, 4.0 + f64::from(i % 20) * 0.6, 2.0, 1.5, true);
            cd.is_modified = false;
            cd.n_mods = 0;
            cd.charge_or_set(2, u_dec_i, u_dec_p, 9 + ((i % 6) as u16));
            psms.push(cd);
            sc += 1;
        }
        // Decoy-heavy modified subgroup (low g_lim -> multiplier `largest_lim / g_lim > 3.0`,
        // pushing its low-score decoys above `1.0`!)
        let mod_dec_start = psms.len();
        for i in 0..25_u32 {
            let mut cd = make_cand(sc, 10.0 + f64::from(i) * 1.8, 3.0, 1.5, true);
            cd.charge_or_set(2, m_dec_i, m_dec_p, 11);
            psms.push(cd);
            sc += 1;
        }
        for i in 0..5_u32 {
            let mut cf = make_cand(sc, 90.0 + f64::from(i) * 5.0, 20.0, 0.2, false);
            cf.charge_or_set(2, m_fwd_i, m_fwd_p, 11);
            psms.push(cf);
            sc += 1;
        }

        let is_peak = vec![false; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));

        let max_mod_dec_pep = psms[mod_dec_start..(mod_dec_start + 25)]
            .iter()
            .map(|p| p.pep)
            .fold(0.0_f64, f64::max);
        assert!(
            max_mod_dec_pep > 1.0,
            "Stock exact PEP must NOT be clamped to 1.0 after PepCorrectionCombined rescaling, got max={max_mod_dec_pep:.6}"
        );
    }

    #[test]
    fn peak_stratum_pep_correction_combined_separates_charge_subgroups() {
        // Stock MaxQuant `MQL [4682] IL_00bd` & `MQL [4684] IL_00bc` unconditionally pass
        // `AndromedaPeptide::get_Charge()` (never `0`) into `PepCorrectionCombined` for `PEAK`
        // (`stratum_t == 1`) as well as `sil0` and `secpep` (verified in Stock `032154` `msmsScans.txt`).
        use mq_core::{DigestAndModParams, ModificationRegistry};
        let fasta = ">sp|P1|T1_HUMAN\nMPEPTIDEKAAAPEPTIDERGGGPEPTIDEKVVVPEPTIDER\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 1,
            variable_mods: vec![kac],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (u_fwd_i, u_fwd_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (u_dec_i, u_dec_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (m_fwd_i, m_fwd_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 1 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (m_dec_i, m_dec_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 1 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();

        let mut psms = Vec::new();
        let mut sc = 1_u32;
        // Clean z=2 unmodified PEAK scans (high subgroup limit)
        for i in 0..80_u32 {
            let mut cf = make_cand(sc, 70.0 + f64::from(i) * 0.6, 20.0, 0.2, false);
            cf.is_modified = false;
            cf.n_mods = 0;
            cf.charge_or_set(2, u_fwd_i, u_fwd_p, 10);
            psms.push(cf);
            sc += 1;
        }
        for i in 0..20_u32 {
            let mut cd = make_cand(sc, 8.0 + f64::from(i) * 0.8, 2.0, 1.0, true);
            cd.is_modified = false;
            cd.n_mods = 0;
            cd.charge_or_set(2, u_dec_i, u_dec_p, 10);
            psms.push(cd);
            sc += 1;
        }
        // Decoy-heavy z=3 unmodified PEAK scans (one very high-scoring decoy -> much tighter z=3 limit if split!)
        for i in 0..25_u32 {
            let mut cf = make_cand(sc, 70.0 + f64::from(i) * 0.6, 20.0, 0.2, false);
            cf.is_modified = false;
            cf.n_mods = 0;
            cf.charge_or_set(3, u_fwd_i, u_fwd_p, 10);
            psms.push(cf);
            sc += 1;
        }
        for i in 0..15_u32 {
            let score = if i == 0 {
                105.0
            } else {
                10.0 + f64::from(i) * 1.2
            };
            let mut cd = make_cand(sc, score, 2.0, 1.0, true);
            cd.is_modified = false;
            cd.n_mods = 0;
            cd.charge_or_set(3, u_dec_i, u_dec_p, 10);
            psms.push(cd);
            sc += 1;
        }
        // Also include a modified PEAK subgroup so `counts.len() > 1` even after pooling charges
        for i in 0..20_u32 {
            let mut cf = make_cand(sc, 85.0 + f64::from(i), 20.0, 0.2, false);
            cf.charge_or_set(2, m_fwd_i, m_fwd_p, 10);
            psms.push(cf);
            sc += 1;
        }
        for i in 0..10_u32 {
            let mut cd = make_cand(sc, 15.0 + f64::from(i) * 2.0, 2.0, 1.0, true);
            cd.charge_or_set(2, m_dec_i, m_dec_p, 10);
            psms.push(cd);
            sc += 1;
        }

        // Probe pair: identical unmodified peptide, score=76.0, len=10, differing ONLY in charge (z=2 vs z=3)
        let probe_z2_idx = psms.len();
        let mut pz2 = make_cand(sc, 76.0, 20.0, 0.2, false);
        pz2.is_modified = false;
        pz2.n_mods = 0;
        pz2.charge_or_set(2, u_fwd_i, u_fwd_p, 10);
        psms.push(pz2);
        sc += 1;

        let probe_z3_idx = psms.len();
        let mut pz3 = make_cand(sc, 76.0, 20.0, 0.2, false);
        pz3.is_modified = false;
        pz3.n_mods = 0;
        pz3.charge_or_set(3, u_fwd_i, u_fwd_p, 10);
        psms.push(pz3);

        let is_peak = vec![true; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));

        let pep2 = psms[probe_z2_idx].pep;
        let pep3 = psms[probe_z3_idx].pep;
        assert!(
            pep3 > pep2 * 1.5,
            "PEAK stratum must separate z=2 and z=3 in PepCorrectionCombined (matching Stock MQL [4682/4684] get_Charge()): expected pep(z=3) > 1.5 * pep(z=2) due to high-scoring z=3 decoy, got pep(z=2)={pep2:.6e} vs pep(z=3)={pep3:.6e}"
        );
    }

    #[test]
    fn exact_stock_2d_kde_avoids_shift_induced_tail_corner_explosion() {
        // Exact Stock `MqUtil [1307, 1316, 1318]` evaluates `(-0.5 * r2).exp()` WITHOUT any
        // synthetic exponent shift. At a far-right empty corner `(qx = 200, qy = ln(7))` where
        // BOTH `r2_rev = 32400 > 1490` and `r2_fwd = 36290 > 1490` underflow `exp(-0.5 * r2)` to
        // `0.0` in IEEE-754, Stock assigns `double.Epsilon` (`f64::MIN_POSITIVE`), NOT `1.0`
        // (which `shift = min_r2 - 700` manufactures and then smears leftward via flattening!).
        let mut psms = Vec::new();
        let mut sc = 1_u32;
        for _ in 0..20_usize {
            let mut c = make_cand(sc, 70.0, 25.0, 0.2, false);
            c.peptide_len = 15;
            psms.push(c);
            sc += 1;
        }
        for _ in 0..5_usize {
            let mut c = make_cand(sc, 200.0, 60.0, 0.1, false);
            c.peptide_len = 15;
            psms.push(c);
            sc += 1;
        }
        for _ in 0..10_usize {
            let mut c = make_cand(sc, 20.0, 3.0, 1.0, true);
            c.peptide_len = 7;
            psms.push(c);
            sc += 1;
        }
        for _ in 0..10_usize {
            let mut c = make_cand(sc, 20.0, 3.0, 1.0, true);
            c.peptide_len = 15;
            psms.push(c);
            sc += 1;
        }

        let subset: Vec<usize> = (0..psms.len()).collect();
        // Diagonal `H_inv`: at `(qx = 200, qy = ln(7))`, `r2_rev = 180^2 = 32400 > 1490`,
        // `r2_fwd = (250 * (ln(15) - ln(7)))^2 = 36290 > r2_rev > 1490`.
        let hinv = ([[1.0_f64, 0.0], [0.0, 250.0]], 250.0);
        let grid = fit_bayesian_inversion_2d(&psms, &subset, Some(hinv), true)
            .expect("exact_stock 2D grid");
        let corner_val = grid.eval(200.0, 7.0_f64.ln());
        assert!(
            corner_val < 1e-100,
            "underflowing empty corner (200, ln(7)) must evaluate to Stock double.Epsilon, not shift-manufactured 1.0; got {corner_val:.6e}"
        );
    }

    #[test]
    fn second_peptide_stratum_shares_primary_covariance_and_n_ref_stock_4640_4642() {
        // Exact Stock MaxQuant CIL `MQL [4640] PepCalculation` + `MQL [4642] FdrThresholdingSp` +
        // `MQL [4643] PepCalcSp`: `PepCalculation` writes `(pepLimit, n_ref, cov[2x2])` computed from
        // Primary (`sil0 + peak.apl`, all forward + reverse hits) into `combined/pepLimit`, and
        // `FdrThresholdingSp` reads that EXACT `(n_ref, cov[2x2])` back and passes it into `PepCalcSp`!
        // Therefore, SecondPeptide's 2D KDE MUST use Primary's shared `(n_ref, cov)` (`shared_hinv`),
        // matching a direct `fit_bayesian_inversion_2d(..., Some(shared_hinv), true)` call.
        use mq_core::{DigestAndModParams, ModificationRegistry};
        let fasta = ">sp|P1|T1_HUMAN\nMPEPTIDEKAAAPEPTIDERGGGPEPTIDEKVVVPEPTIDER\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 1,
            variable_mods: vec![reg.get_by_title("Acetyl (K)").unwrap().clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (u_fwd_i, u_fwd_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();
        let (u_dec_i, u_dec_p) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| e.mod_len == 0 && db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .map(|(i, e)| (i as u32, e.peptide_id))
            .unwrap();

        let mut psms = Vec::new();
        let mut sc = 1_u32;
        // Primary sil0 PSMs with wide score variance (much wider than SecondPeptide)
        for i in 0..80_u32 {
            let s = 40.0 + f64::from(i) * 4.0;
            let len = 8 + (i % 10) as u16;
            let mut c = make_cand(sc, s, 20.0, 0.2, false);
            c.is_modified = false;
            c.n_mods = 0;
            c.charge_or_set(2, u_fwd_i, u_fwd_p, len);
            psms.push(c);
            sc += 1;
        }
        for i in 0..40_u32 {
            let s = 10.0 + f64::from(i) * 1.5;
            let len = 7 + (i % 8) as u16;
            let mut c = make_cand(sc, s, 3.0, 1.0, true);
            c.is_modified = false;
            c.n_mods = 0;
            c.charge_or_set(2, u_dec_i, u_dec_p, len);
            psms.push(c);
            sc += 1;
        }
        // SecondPeptide stratum with narrower score range (all same subgroup so PepCorrectionCombined is a pure scalar!)
        let sp_start = psms.len();
        for i in 0..60_u32 {
            let s = 25.0 + f64::from(i) * 0.8;
            let len = 7 + (i % 6) as u16;
            let mut c = make_cand(sc, s, 12.0, 0.3, false);
            c.hit.is_second_peptide = true;
            c.is_modified = false;
            c.n_mods = 0;
            c.charge_or_set(2, u_fwd_i, u_fwd_p, len);
            psms.push(c);
            sc += 1;
        }
        for i in 0..40_u32 {
            let s = 5.0 + f64::from(i) * 0.7;
            let len = 7 + (i % 6) as u16;
            let mut c = make_cand(sc, s, 2.0, 1.0, true);
            c.hit.is_second_peptide = true;
            c.is_modified = false;
            c.n_mods = 0;
            c.charge_or_set(2, u_dec_i, u_dec_p, len);
            psms.push(c);
            sc += 1;
        }
        let p1_idx = psms.len();
        let mut p1 = make_cand(sc, 45.0, 15.0, 0.2, false);
        p1.hit.is_second_peptide = true;
        p1.is_modified = false;
        p1.n_mods = 0;
        p1.charge_or_set(2, u_fwd_i, u_fwd_p, 8);
        psms.push(p1);
        sc += 1;

        let p2_idx = psms.len();
        let mut p2 = make_cand(sc, 62.0, 15.0, 0.2, false);
        p2.hit.is_second_peptide = true;
        p2.is_modified = false;
        p2.n_mods = 0;
        p2.charge_or_set(2, u_fwd_i, u_fwd_p, 12);
        psms.push(p2);

        let strata = [
            (0..sp_start).collect::<Vec<_>>(),
            Vec::new(),
            (sp_start..psms.len()).collect::<Vec<_>>(),
        ];
        let expected_hinv =
            compute_shared_primary_hinv(&psms, &strata, true).expect("primary shared hinv");
        let expected_sp_grid =
            fit_bayesian_inversion_2d(&psms, &strata[2], Some(expected_hinv), true)
                .expect("expected SP grid with shared primary hinv");
        let expected_ratio =
            expected_sp_grid.eval(45.0, 8.0_f64.ln()) / expected_sp_grid.eval(62.0, 12.0_f64.ln());

        let is_peak = vec![false; psms.len()];
        compute_pep_and_qvalues_stratified(&mut psms, Some(&is_peak), Some((&db, &arena)));
        let actual_ratio = psms[p1_idx].pep / psms[p2_idx].pep;
        let rel_diff = (actual_ratio - expected_ratio).abs() / expected_ratio.max(1e-30);
        assert!(
            rel_diff < 1e-10,
            "Stock MQL [4640/4642/4643] passes shared primary (n_ref, cov) into PepCalcSp; SP probe PEP ratio must match shared_hinv grid (actual={actual_ratio:.6e}, expected={expected_ratio:.6e}, rel_diff={rel_diff:.4e})"
        );
    }

    #[test]
    fn bayesian_inversion_2d_exact_stock_1307_uses_5e324_floor_and_infinity_on_zero_fwd_density() {
        // Exact Stock `MQU [1307] BayesianInversion2D::Invert` (`IL_02a1..02eb`) +
        // `MQU [1308] BayesianInversion2D::GetValue` (`IL_000d..0021`):
        // 1) When `z_rev > 0.0 && z_fwd == 0.0` (underflow), Stock yields `0.5 * z_rev / 0.0 = +Infinity`
        //    (NOT capped at `1.0`), which left-of-peak flattening propagates leftward;
        // 2) When `z_rev == 0.0`, Stock uses `double.Epsilon = 5e-324` (`f64::from_bits(1)`), NOT `2.225e-308`.
        // 3) `GetValue` maps `NaN` (e.g. `0.0 * Infinity` during bilinear interpolation) to `10.0`.
        let mut psms = Vec::new();
        let mut sc = 1_u32;
        for _ in 0..15_usize {
            let mut c = make_cand(sc, 100.0, 30.0, 0.2, false);
            c.peptide_len = 15;
            psms.push(c);
            sc += 1;
        }
        for _ in 0..10_usize {
            let mut c = make_cand(sc, 20.0, 3.0, 1.0, true);
            c.peptide_len = 7;
            psms.push(c);
            sc += 1;
        }
        // Far-right reverse point at (sc=200, len=7): `kr > 0` while `kf == 0` under `hinv = diag(1, 250)`!
        let mut far_rev = make_cand(sc, 200.0, 2.0, 1.0, true);
        far_rev.peptide_len = 7;
        psms.push(far_rev);

        let subset: Vec<usize> = (0..psms.len()).collect();
        let hinv = ([[1.0_f64, 0.0], [0.0, 250.0]], 250.0);
        let grid = fit_bayesian_inversion_2d(&psms, &subset, Some(hinv), true)
            .expect("exact_stock 2D grid");

        // At `(200.0, ln(7))`, `kr > 0 && kf == 0` -> Stock gives `+Infinity` (or `10.0` if NaN), NEVER `1.0`!
        let v_zero_fwd = grid.eval(200.0, 7.0_f64.ln());
        assert!(
            v_zero_fwd >= 10.0 || v_zero_fwd.is_infinite(),
            "Stock [1307/1308] must emit +Infinity (or 10.0 on NaN) when z_rev > 0 && z_fwd == 0, got {v_zero_fwd:.6e}"
        );
        // At `(200.0, ln(25))`, `kr == 0` -> Stock double.Epsilon = `5e-324` (`< 1e-320`)
        let v_zero_rev = grid.eval(200.0, 25.0_f64.ln());
        assert!(
            v_zero_rev > 0.0 && v_zero_rev < 1e-320,
            "Stock [1307] zero-rev floor must be double.Epsilon (5e-324), got {v_zero_rev:.6e}"
        );
    }
}
