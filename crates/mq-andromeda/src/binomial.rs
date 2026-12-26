use std::cell::RefCell;

use mq_core::Tolerance;

const MAX_CACHE_N: usize = 500;
const MAX_CACHE_TOPX: usize = 64;

struct LazyScoreTable {
    // Indexed by `topx - 1` (`0..64`), lazily allocated per `topx` into a triangular
    // table of length `MAX_CACHE_N * (MAX_CACHE_N + 1) / 2` initialized to `f64::NAN`.
    by_topx: Vec<Option<Vec<f64>>>,
}

impl LazyScoreTable {
    fn new() -> Self {
        Self {
            by_topx: vec![None; MAX_CACHE_TOPX],
        }
    }

    #[inline]
    fn tri_index(n: usize, k: usize) -> usize {
        // 1 <= k <= n < MAX_CACHE_N
        n * (n + 1) / 2 + k
    }

    #[inline]
    fn get_or_compute(&mut self, n: i32, k: i32, topx: i32) -> f64 {
        let n_u = n as usize;
        let k_u = k as usize;
        let t_idx = (topx - 1) as usize;
        let slot = &mut self.by_topx[t_idx];
        let table = slot.get_or_insert_with(|| {
            let len = MAX_CACHE_N * (MAX_CACHE_N + 1) / 2 + MAX_CACHE_N;
            vec![f64::NAN; len]
        });
        let idx = Self::tri_index(n_u, k_u);
        let cached = table[idx];
        if !cached.is_nan() {
            return cached;
        }
        let val = andromeda_score_func(n, k, topx, 100.0);
        table[idx] = val;
        val
    }
}

thread_local! {
    static SCORE_CACHE: RefCell<LazyScoreTable> = RefCell::new(LazyScoreTable::new());
}

/// Lanczos `Gammln` matching `MsLib.Search.AndromedaScoreFunction.Gammln`.
#[inline]
pub fn gammln(x: f64) -> f64 {
    const COF: [f64; 6] = [
        76.180_091_729_471_46,
        -86.505_320_329_416_78,
        24.014_098_240_830_91,
        -1.231_739_572_450_155,
        0.001_208_650_973_866_179,
        -5.395_239_384_953e-06,
    ];
    let mut y = x;
    let mut tmp = x + 5.5;
    tmp -= (x + 0.5) * tmp.ln();
    let mut ser = 1.000_000_000_190_015_f64;
    for &c in &COF {
        y += 1.0;
        ser += c / y;
    }
    -tmp + (2.506_628_274_631_000_7_f64 * ser / x).ln()
}

/// Natural log binomial term `-ln(C(n, k) * p^k * q^(n - k))` matching MaxQuant `LnProb`.
#[inline]
pub fn ln_prob(n: f64, k: f64, lnp: f64, lnq: f64) -> f64 {
    (-k) * lnp - (n - k) * lnq - gammln(n + 1.0) + gammln(k + 1.0) + gammln(n - k + 1.0)
}

/// Exact `AndromedaScoreFunction.ScoreFuncImpl`: `-10 * log10(sum_{i=k}^n P(i))`.
pub fn andromeda_score_func(n: i32, k: i32, topx: i32, topx_window: f64) -> f64 {
    if k <= 0 || n <= 0 || topx <= 0 || topx_window <= 0.0 {
        return 0.0;
    }
    let k_eff = k.min(n);
    let p = (f64::from(topx) / topx_window).min(0.5);
    let lnp = p.ln();
    let lnq = (1.0 - p).ln();
    let n_f = f64::from(n);

    let mut sum = 0.0_f64;
    for i in k_eff..=n {
        sum += (-ln_prob(n_f, f64::from(i), lnp, lnq)).exp();
    }
    let score = if sum > 0.0 {
        -10.0 * sum.ln() / std::f64::consts::LN_10
    } else {
        // Guard extreme tail underflow below 1e-308 using the dominant k_eff log term
        10.0 * ln_prob(n_f, f64::from(k_eff), lnp, lnq) / std::f64::consts::LN_10
    };
    if score <= 0.0 {
        0.0
    } else {
        score
    }
}

/// Thread-local memoized Andromeda binomial score lookup (`0 ULP` identical to `andromeda_score_func`).
#[inline]
pub fn cached_andromeda_score(n: i32, k: i32, topx: i32, topx_window: f64) -> f64 {
    if k <= 0 || n <= 0 || topx <= 0 || topx_window <= 0.0 {
        return 0.0;
    }
    let k_eff = k.min(n);
    if topx_window == 100.0
        && (n as usize) < MAX_CACHE_N
        && (1..=MAX_CACHE_TOPX as i32).contains(&topx)
    {
        SCORE_CACHE.with(|cell| cell.borrow_mut().get_or_compute(n, k_eff, topx))
    } else {
        andromeda_score_func(n, k_eff, topx, topx_window)
    }
}

/// Exact `AndromedaScorePositioning.GetMinTopx` using IEEE-754 banker's rounding (`round_ties_even`).
#[inline]
pub fn get_min_topx(precursor_mass: f64) -> i32 {
    if precursor_mass <= 800.0 {
        4
    } else if precursor_mass >= 1600.0 {
        1
    } else {
        (4.0 - (precursor_mass - 800.0) / 800.0 * 3.0).round_ties_even() as i32
    }
}

/// Exact `AndromedaScore.ClosestIndexM` preserving `arr[lo] + arr[lo - 1] < 2.0 * value`.
#[inline]
pub fn closest_index_m(arr: &[f64], value: f64) -> Option<usize> {
    let len = arr.len();
    if len == 0 {
        return None;
    }
    if value <= arr[0] {
        return Some(0);
    }
    if value >= arr[len - 1] {
        return Some(len - 1);
    }
    let lo = arr.partition_point(|&x| x < value);
    if lo == 0 {
        Some(0)
    } else if lo >= len {
        Some(len - 1)
    } else if arr[lo] == value || arr[lo] + arr[lo - 1] < 2.0 * value {
        Some(lo)
    } else {
        Some(lo - 1)
    }
}

/// Safe-Rust `ScoreQSearchEngineM` / `ScoreQSafeFast` kernel over theoretical ions and `0`-based `spec_topx`.
#[allow(clippy::too_many_arguments)]
pub fn score_ions_against_spectrum(
    ion_mzs: &[f64],
    dependent_parent: &[i16],
    spec_mzs: &[f64],
    spec_topx_0based: &[i32],
    tol: Tolerance,
    topx: i32,
    topx_window: f64,
    precursor_mass: f64,
) -> (f64, usize) {
    if ion_mzs.is_empty()
        || spec_mzs.is_empty()
        || spec_mzs.len() != spec_topx_0based.len()
        || ion_mzs.len() != dependent_parent.len()
        || topx <= 0
    {
        return (0.0, 0);
    }

    let max_q = (topx as usize).clamp(1, MAX_CACHE_TOPX);
    let min_q = (get_min_topx(precursor_mass).max(1) as usize).min(max_q);

    let first_spec_mz = spec_mzs[0];
    let last_spec_mz = spec_mzs[spec_mzs.len() - 1];
    // Pad scan mass range by tolerance at the boundary peaks so a fragment matching
    // `spec_mzs[0]` or `spec_mzs[last]` within `tol` is always included in `n`.
    let (min_bound, max_bound) = if tol.in_ppm {
        let eps = (tol.value * 1e-6).clamp(0.0, 0.5);
        (
            first_spec_mz / (1.0 + eps) - 1e-6,
            last_spec_mz / (1.0 - eps) + 1e-6,
        )
    } else {
        (
            first_spec_mz - tol.value - 1e-6,
            last_spec_mz + tol.value + 1e-6,
        )
    };

    let mut stack_ranks = [i32::MAX; 256];
    let mut heap_ranks = Vec::new();
    let parent_ranks: &mut [i32] = if ion_mzs.len() <= stack_ranks.len() {
        &mut stack_ranks[..ion_mzs.len()]
    } else {
        heap_ranks.resize(ion_mzs.len(), i32::MAX);
        &mut heap_ranks
    };

    let mut n_base_1p = 0_i32;
    let mut n_base_2p = 0_i32;
    let mut n_add = [0_i32; MAX_CACHE_TOPX + 1];
    let mut k_add_1p = [0_i32; MAX_CACHE_TOPX + 1];
    let mut k_add_2p = [0_i32; MAX_CACHE_TOPX + 1];
    let max_q_i32 = max_q as i32;

    // Pass 1: primary backbone ions (`dependent_parent == -1` for 1+, `-2` for 2+)
    for (i, (&mz, &dep)) in ion_mzs.iter().zip(dependent_parent.iter()).enumerate() {
        if dep >= 0 || mz < min_bound || mz > max_bound {
            continue;
        }
        let is_2plus = dep <= -2;
        if is_2plus {
            n_base_2p += 1;
        } else {
            n_base_1p += 1;
        }
        if let Some(peak_idx) = closest_index_m(spec_mzs, mz) {
            if tol.matches(spec_mzs[peak_idx], mz) {
                let r = spec_topx_0based[peak_idx];
                if r >= 0 && r < max_q_i32 {
                    parent_ranks[i] = r;
                    if is_2plus {
                        k_add_2p[(r as usize) + 1] += 1;
                    } else {
                        k_add_1p[(r as usize) + 1] += 1;
                    }
                }
            }
        }
    }

    // Pass 2: dependent neutral-loss ions (`dependent_parent >= 0`)
    for (&mz, &dep) in ion_mzs.iter().zip(dependent_parent.iter()) {
        if dep < 0 || mz < min_bound || mz > max_bound {
            continue;
        }
        let Some(&p_rank) = parent_ranks.get(dep as usize) else {
            continue;
        };
        if p_rank >= max_q_i32 {
            continue;
        }
        // Parent matched at rank `p_rank` -> this dependent ion enters `n` for all `q >= p_rank + 1`
        n_add[(p_rank as usize) + 1] += 1;
        if let Some(peak_idx) = closest_index_m(spec_mzs, mz) {
            if tol.matches(spec_mzs[peak_idx], mz) {
                let d_rank = spec_topx_0based[peak_idx];
                if d_rank >= 0 && d_rank < max_q_i32 {
                    let active_q = (p_rank.max(d_rank) as usize) + 1;
                    k_add_1p[active_q] += 1;
                }
            }
        }
    }

    // Cox et al. 2011 (Andromeda): for z >= 3 with 2+ fragments enabled, evaluate both
    // 1+-only `(n_1, k_1)` and 1+/2+ `(n_1 + n_2, k_1 + k_2)` and take the maximum score.
    let mut cur_n1 = n_base_1p;
    let mut cur_k1 = 0_i32;
    let mut cur_k2 = 0_i32;
    let mut best_score = 0.0_f64;
    let mut best_k = 0_usize;

    for q in 1..=max_q {
        cur_n1 += n_add[q];
        cur_k1 += k_add_1p[q];
        cur_k2 += k_add_2p[q];
        if q >= min_q {
            let total_matched_at_q = (cur_k1 + cur_k2) as usize;
            if cur_k1 > 0 && cur_n1 > 0 {
                let s1 = cached_andromeda_score(cur_n1, cur_k1, q as i32, topx_window);
                if s1 > best_score {
                    best_score = s1;
                    best_k = total_matched_at_q;
                }
            }
            if n_base_2p > 0 && (cur_k1 + cur_k2) > 0 {
                let n12 = cur_n1 + n_base_2p;
                let k12 = cur_k1 + cur_k2;
                let s12 = cached_andromeda_score(n12, k12, q as i32, topx_window);
                if s12 > best_score || (s12 == best_score && total_matched_at_q > best_k) {
                    best_score = s12;
                    best_k = total_matched_at_q;
                }
            }
        }
    }

    (best_score, best_k)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lanczos_gammln_and_binomial_score_match_stock_maxquant_0_ulp() {
        // 5! = 120 -> ln(120) = 4.787491742782046
        let g6 = gammln(6.0);
        assert!(
            (g6 - 120.0_f64.ln()).abs() < 1e-11,
            "gammln(6.0)={g6} vs ln(120)"
        );

        let s_exact = andromeda_score_func(24, 10, 8, 100.0);
        let s_cached = cached_andromeda_score(24, 10, 8, 100.0);
        assert_eq!(s_exact.to_bits(), s_cached.to_bits());
        assert!(
            s_exact > 50.0,
            "expected high Andromeda score, got {s_exact}"
        );
        assert_eq!(cached_andromeda_score(24, 0, 8, 100.0), 0.0);
    }

    #[test]
    fn get_min_topx_uses_ieee754_bankers_rounding_at_1200_da() {
        // At mass = 1200.0: 4.0 - (400/800)*3.0 = 2.5 -> round_ties_even() == 2!
        assert_eq!(get_min_topx(700.0), 4);
        assert_eq!(get_min_topx(800.0), 4);
        assert_eq!(get_min_topx(1200.0), 2);
        assert_eq!(get_min_topx(1600.0), 1);
        assert_eq!(get_min_topx(2200.0), 1);
    }

    #[test]
    fn closest_index_m_obeys_maxquant_midpoint_tie_breaking() {
        let peaks = [100.0, 200.0, 300.0];
        // Exact midpoint 150.0: 200.0 + 100.0 < 2 * 150.0 is 300 < 300 (false) -> prev index 0!
        assert_eq!(closest_index_m(&peaks, 150.0), Some(0));
        assert_eq!(closest_index_m(&peaks, 150.0001), Some(1));
        assert_eq!(closest_index_m(&[], 150.0), None);
    }

    #[test]
    fn score_ions_against_spectrum_gates_dependent_losses_on_parent_match() {
        // Primary ion 0 at 300.0 (matched), primary ion 1 at 500.0 (unmatched),
        // dependent loss 2 (parent=0) at 236.0 (matched -> counted in n & k),
        // dependent loss 3 (parent=1) at 436.0 (even if peak exists at 436.0, parent 1 didn't match -> NOT counted in n or k!).
        let ion_mzs = [300.0, 500.0, 236.0, 436.0];
        let dep_parent = [-1_i16, -1, 0, 1];
        let spec_mzs = [236.001, 300.001, 436.001];
        let spec_topx = [0_i32, 1, 2];

        let (score, matched) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs,
            &spec_topx,
            Tolerance::daltons(0.02),
            8,
            100.0,
            1000.0,
        );
        assert_eq!(
            matched, 2,
            "only primary 0 and its dependent loss 2 may match"
        );
        // n should be 3 (primary 0, primary 1, dependent 2), k = 2 at best cutoff
        assert!(score > 10.0, "expected positive score, got {score}");
    }
}
