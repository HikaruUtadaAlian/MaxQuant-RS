use std::cell::RefCell;

use mq_core::Tolerance;

use crate::fragments::{MOD_DEP_LOSS_BIT, PRIMARY_NL1_TAG, PRIMARY_NL2_TAG};

const DEP_PARENT_MASK: i16 = 0x3FFF;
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

    let mut stack_matched = [false; 256];
    let mut heap_matched = Vec::new();
    let ion_matched: &mut [bool] = if ion_mzs.len() <= stack_matched.len() {
        &mut stack_matched[..ion_mzs.len()]
    } else {
        heap_matched.resize(ion_mzs.len(), false);
        &mut heap_matched
    };

    // Stock `[517] CountMatchesQSearchEngineM` & `[551] CountMatchesQSafe` `specPeakUsed`:
    // each experimental peak in `spec_mzs` can be claimed by at most one theoretical ion.
    let mut stack_used = [false; 512];
    let mut heap_used = Vec::new();
    let spec_used: &mut [bool] = if spec_mzs.len() <= stack_used.len() {
        &mut stack_used[..spec_mzs.len()]
    } else {
        heap_used.resize(spec_mzs.len(), false);
        &mut heap_used
    };

    let max_q_i32 = max_q as i32;

    let mut has_nl1 = false;
    let mut has_nl2 = false;
    for &dep in dependent_parent {
        if dep == PRIMARY_NL1_TAG || dep >= MOD_DEP_LOSS_BIT {
            has_nl1 = true;
        } else if dep == PRIMARY_NL2_TAG {
            has_nl2 = true;
        }
    }

    // Stock `MsLib [478] ScoreSearchEngineRemainingImpl1` + `[517] CountMatchesQSearchEngineM`:
    // Evaluates up to 3 independent branches with a fresh `specPeakUsed` array per branch:
    //   Branch 0: `(loss1=false, loss2=false)` -> intact primaries (`-1/-2`) + standard `-H2O/-NH3` deps
    //   Branch 1: `(loss1=true,  loss2=false)` -> Branch 0 + `y*/b*` (`-3`) + `y*/b* - H2O/NH3` (`MOD_DEP_LOSS_BIT | star`)
    //   Branch 2: `(loss1=true,  loss2=true)`  -> Branch 1 + `y**/b**` (`-4`)
    // Returns `Math.Max` across active branches (0 overhead when `!has_nl1 && !has_nl2`).
    let mut best_score = 0.0_f64;
    let mut best_k = 0_usize;

    let mut eval_branch = |branch: u8| {
        if branch > 0 {
            ion_matched.fill(false);
            spec_used.fill(false);
        }
        let mut n_tot = 0_i32;
        let mut k_hist = [0_i32; MAX_CACHE_TOPX + 1];

        // Pass 1: active primary ions (`dep < 0`)
        for (i, (&mz, &dep)) in ion_mzs.iter().zip(dependent_parent.iter()).enumerate() {
            let active = match dep {
                -1 | -2 => true,
                PRIMARY_NL1_TAG => branch >= 1,
                PRIMARY_NL2_TAG => branch >= 2,
                _ => false,
            };
            if !active {
                continue;
            }
            n_tot += 1;
            if mz < min_bound || mz > max_bound {
                continue;
            }
            if let Some(peak_idx) = closest_index_m(spec_mzs, mz) {
                if (spec_mzs[peak_idx] - mz).abs() < tol.abs_da(mz) {
                    ion_matched[i] = true;
                    let r = spec_topx_0based[peak_idx];
                    if r >= 0 && r < max_q_i32 && !spec_used[peak_idx] {
                        spec_used[peak_idx] = true;
                        k_hist[(r as usize) + 1] += 1;
                    }
                }
            }
        }

        // Pass 2: active dependent neutral-loss ions (`dep >= 0`)
        for (&mz, &dep) in ion_mzs.iter().zip(dependent_parent.iter()) {
            if dep < 0 {
                continue;
            }
            if dep >= MOD_DEP_LOSS_BIT && branch < 1 {
                continue;
            }
            let p_idx = (dep & DEP_PARENT_MASK) as usize;
            if !ion_matched.get(p_idx).copied().unwrap_or(false) {
                continue;
            }
            n_tot += 1;
            if mz < min_bound || mz > max_bound {
                continue;
            }
            if let Some(peak_idx) = closest_index_m(spec_mzs, mz) {
                if (spec_mzs[peak_idx] - mz).abs() < tol.abs_da(mz) {
                    let d_rank = spec_topx_0based[peak_idx];
                    if d_rank >= 0 && d_rank < max_q_i32 && !spec_used[peak_idx] {
                        spec_used[peak_idx] = true;
                        k_hist[(d_rank as usize) + 1] += 1;
                    }
                }
            }
        }

        if n_tot <= 0 {
            return;
        }
        let mut cur_k = 0_i32;
        for (q, &k_bin) in k_hist.iter().enumerate().take(max_q + 1).skip(1) {
            cur_k += k_bin;
            if q >= min_q && cur_k > 0 {
                let s = cached_andromeda_score(n_tot, cur_k, q as i32, topx_window);
                let k_u = cur_k as usize;
                if s > best_score || (s == best_score && k_u > best_k) {
                    best_score = s;
                    best_k = k_u;
                }
            }
        }
    };

    eval_branch(0);
    if has_nl1 || has_nl2 {
        eval_branch(1);
    }
    if has_nl2 {
        eval_branch(2);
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

    #[test]
    fn z3_with_2plus_ions_scores_combined_trial_space_matching_stock_andromeda_scan_11291() {
        // Real PXD036307 Scan 11291 ground truth: 56 1+ trials (11 matched at rank <= 1 -> q = 2,
        // 1+-only score = 83.33) + 29 2+ trials (4 matched at rank <= 1 -> q = 2) => Stock Andromeda
        // `[477 / 515 / 533]` evaluates max(Score(56,11,2)=83.33, Score(85,15,2)=98.035028) = 98.035028!
        let mut ion_mzs = Vec::new();
        let mut dep_parent = Vec::new();
        let mut spec_mzs = Vec::new();
        let mut spec_topx = Vec::new();

        for i in 0..56_usize {
            let mz = 200.0 + (i as f64) * 20.0;
            ion_mzs.push(mz);
            dep_parent.push(-1_i16);
            if i < 11 {
                spec_mzs.push(mz);
                spec_topx.push((i % 2) as i32); // ranks 0 and 1 -> q = 2
            }
        }
        for j in 0..29_usize {
            let mz2 = 205.0 + (j as f64) * 20.0;
            ion_mzs.push(mz2);
            dep_parent.push(-2_i16);
            if j < 4 {
                spec_mzs.push(mz2);
                spec_topx.push((j % 2) as i32); // 4 matched 2+ ions at ranks 0 and 1 -> q = 2
            }
        }
        let mut zipped: Vec<(f64, i32)> = spec_mzs.into_iter().zip(spec_topx).collect();
        zipped.push((150.0, 11));
        zipped.push((1400.0, 11));
        zipped.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (spec_mzs, spec_topx): (Vec<f64>, Vec<i32>) = zipped.into_iter().unzip();

        let (score, matched) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs,
            &spec_topx,
            Tolerance::ppm(20.0),
            12,
            100.0,
            2033.036,
        );
        let expected_stock = andromeda_score_func(85, 15, 2, 100.0);
        assert_eq!(matched, 15);
        assert!(
            (score - expected_stock).abs() < 1e-6,
            "expected Stock combined (n=85,k=15,q=2) score {expected_stock:.6} (~98.035028), got {score:.6}"
        );
    }

    #[test]
    fn stock_binomial_always_includes_2plus_and_h2o_nh3_losses_while_branching_only_on_mod_dep_losses_and_1to1_peaks(
    ) {
        // Exact Stock MaxQuant CIL `[478] ScoreSearchEngineRemainingImpl1` + `[515] ScoreFuncM` + `[517] specPeakUsed`:
        // 1. 1+ primary ions (18, 12 matched), 2+ primary ions (8, 0 matched), and standard -H2O/-NH3
        //    dependent losses on matched 1+ parents (6, 0 matched) are ALWAYS in the trial space:
        //    n_base = 18 + 8 + 6 = 32, k = 12 at q = 4 -> Score(32, 12, 4) (NEVER inflated Score(18, 12, 4)!).
        // 2. Modification-specific dependent losses (`0x4000 | parent_idx`, e.g., Oxidation(M) -64 Da):
        //    - When 4 mod-dependent losses have 0 matches, `Math.Max(Score(32,12,4), Score(36,12,4))` picks `Score(32,12,4)`.
        //    - When 4 mod-dependent losses all match at ranks 0..3, `Math.Max(Score(32,12,4), Score(36,16,4))` picks `Score(36,16,4)`.
        // 3. `[517]` `specPeakUsed`: 2 theoretical ions matching the same experimental peak only increment `k` once.
        let mut ion_mzs = Vec::new();
        let mut dep_parent = Vec::new();
        let mut peaks: Vec<(f64, i32)> = vec![(120.0, 7), (950.0, 7)];

        for i in 0..18_usize {
            let mz = 200.0 + (i as f64) * 30.0;
            ion_mzs.push(mz);
            dep_parent.push(-1_i16);
            if i < 12 {
                peaks.push((mz, (i % 4) as i32));
            }
        }
        for j in 0..8_usize {
            ion_mzs.push(210.0 + (j as f64) * 25.0);
            dep_parent.push(-2_i16);
        }
        for d in 0..6_usize {
            ion_mzs.push(182.0 + (d as f64) * 30.0);
            dep_parent.push(d as i16);
        }
        for m in 0..4_usize {
            ion_mzs.push(780.0 + (m as f64) * 25.0);
            dep_parent.push((0x4000 | m) as i16);
        }

        let mut peaks_no_mod = peaks.clone();
        peaks_no_mod.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (spec_mzs, spec_topx): (Vec<f64>, Vec<i32>) = peaks_no_mod.into_iter().unzip();

        let (score_no_mod, matched_no_mod) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs,
            &spec_topx,
            Tolerance::ppm(20.0),
            8,
            100.0,
            1656.949,
        );
        let expected_base = andromeda_score_func(32, 12, 4, 100.0);
        assert_eq!(matched_no_mod, 12);
        assert!(
            (score_no_mod - expected_base).abs() < 1e-6,
            "Stock [478/515] must include 2+ and -H2O/-NH3 in n=32 while skipping unmatched mod-dep losses -> Score(32,12,4)={expected_base:.6}, got {score_no_mod:.6}"
        );

        // Now add peaks matching the 4 mod-dependent losses: must pick Score(36, 16, 4)!
        let mut peaks_with_mod = peaks;
        for m in 0..4_usize {
            peaks_with_mod.push((780.0 + (m as f64) * 25.0, (m % 4) as i32));
        }
        peaks_with_mod.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (spec_mzs_mod, spec_topx_mod): (Vec<f64>, Vec<i32>) =
            peaks_with_mod.into_iter().unzip();
        let (score_with_mod, matched_with_mod) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs_mod,
            &spec_topx_mod,
            Tolerance::ppm(20.0),
            8,
            100.0,
            1656.949,
        );
        let expected_with_mod = andromeda_score_func(36, 16, 4, 100.0);
        assert_eq!(matched_with_mod, 16);
        assert!(
            (score_with_mod - expected_with_mod).abs() < 1e-6,
            "Stock [478] must pick Score(36,16,4)={expected_with_mod:.6} when mod-dep losses match, got {score_with_mod:.6}"
        );

        // Verify 1-to-1 `specPeakUsed`: 2 distinct theoretical ions matching 1 experimental peak => k = 1!
        let dup_ions = [150.0, 300.000, 300.002, 500.0];
        let dup_dep = [-1_i16, -1, -1, -1];
        let dup_spec = [150.0, 300.001, 500.0];
        let dup_ranks = [7_i32, 0, 7];
        let (dup_score, dup_k) = score_ions_against_spectrum(
            &dup_ions,
            &dup_dep,
            &dup_spec,
            &dup_ranks,
            Tolerance::ppm(20.0),
            4,
            100.0,
            1600.0,
        );
        let expected_1to1 = andromeda_score_func(4, 1, 1, 100.0);
        assert_eq!(
            dup_k, 1,
            "single experimental peak at 300.001 must not be matched twice"
        );
        assert!((dup_score - expected_1to1).abs() < 1e-6);
    }

    #[test]
    fn dependent_losses_of_any_topx_matched_parent_enter_n_across_all_q_matching_stock_scan_2990() {
        // Real PXD036307 Scan 2990 (VAVATPAKK): 16 primary 1+ ions, of which 11 match at ranks 0..4 (q = 5)
        // contributing 11 dependent neutral losses, PLUS 1 primary ion (y_2) matching at rank = 6 (q = 7)
        // whose dependent y_2-NH3 loss enters `n` across ALL `q` (making n = 27 at q = 5 on K9(la) -> 86.793867,
        // and n = 28 on K8(la) where y_1 also matched at rank = 7 -> 84.567757, resolving K9 > K8!).
        let mut ion_mzs = Vec::new();
        let mut dep_parent = Vec::new();
        let mut spec_mzs = Vec::new();
        let mut spec_topx = Vec::new();

        // 16 primary ions at 200..500 Da: first 9 match at ranks 0..4, 10th (y_2) matches at rank 6 (q = 7)
        for i in 0..16_usize {
            let mz = 200.0 + (i as f64) * 20.0;
            ion_mzs.push(mz);
            dep_parent.push(-1_i16);
            if i < 9 {
                spec_mzs.push(mz);
                spec_topx.push((i % 5) as i32);
            } else if i == 9 {
                spec_mzs.push(mz);
                spec_topx.push(6); // rank 6 -> q = 7 (still inside Top 12!)
            }
        }
        // 10 dependent losses attached to matched primaries 0..9, plus 1 dependent loss attached to primary 9 (rank 6):
        // 3 of the dependent losses on primaries 0..2 match at ranks 2..3 -> total k = 9 + 3 = 12 at q = 5!
        for d in 0..11_usize {
            let p_idx = (d.min(9)) as i16;
            let dmz = 550.0 + (d as f64) * 15.0;
            ion_mzs.push(dmz);
            dep_parent.push(p_idx);
            if d < 3 {
                spec_mzs.push(dmz);
                spec_topx.push(2);
            }
        }
        spec_mzs.insert(0, 150.0);
        spec_topx.insert(0, 11);
        spec_mzs.push(800.0);
        spec_topx.push(11);

        let (score_k9, matched_k9) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs,
            &spec_topx,
            Tolerance::ppm(20.0),
            12,
            100.0,
            954.575,
        );
        let expected_stock_2990 = andromeda_score_func(27, 12, 5, 100.0);
        assert_eq!(matched_k9, 12);
        assert!(
            (score_k9 - expected_stock_2990).abs() < 1e-6,
            "dependent loss of rank-6 parent must enter n at q=5 giving Stock (27,12,5)=86.793867, got {score_k9:.6}"
        );
    }

    #[test]
    fn out_of_scan_range_theoretical_ions_still_count_toward_n_matching_stock_517_and_552() {
        // Stock MsLib `[517] CountMatchesQSearchEngineM` (`IL_00d6..01b4`) and
        // `[552] CountMatchesQSafeFast` (`IL_00e6..01ca`) increment `n` for EVERY non-skipped
        // theoretical ion BEFORE checking `[spec_mzs[0] - tol, spec_mzs[last] + tol]`.
        // Here 10 primary ions lie inside `[200, 380]` (6 matched at rank 0), PLUS 8 primary ions
        // lie at `120.0..134.0` (< first peak 200.0) and `1500.0..1650.0` (> last peak 400.0),
        // PLUS 1 dependent loss at `182.0` (< first peak 200.0) attached to matched primary 0.
        // Total `n` MUST be `10 + 8 + 1 = 19` (NOT `10`!), with `k = 6` at `q = 4`.
        let mut ion_mzs = vec![126.0913, 143.1179];
        let mut dep = vec![-1_i16, -1_i16];
        let mut spec_mzs = Vec::new();
        let mut spec_ranks = Vec::new();
        for i in 0..10_usize {
            let mz = 200.0 + (i as f64) * 20.0;
            ion_mzs.push(mz);
            dep.push(-1_i16);
            if i < 6 {
                spec_mzs.push(mz);
                spec_ranks.push(0);
            }
        }
        spec_mzs.push(400.0);
        spec_ranks.push(3);
        for k in 0..6_usize {
            ion_mzs.push(1500.0 + (k as f64) * 30.0);
            dep.push(-1_i16);
        }
        // Dependent loss of matched primary ion index 2 (200.0 Da -> 181.989 Da < spec_mzs[0]=200.0)
        ion_mzs.push(181.9894);
        dep.push(2_i16);

        let (score, matched) = score_ions_against_spectrum(
            &ion_mzs,
            &dep,
            &spec_mzs,
            &spec_ranks,
            Tolerance::ppm(20.0),
            8,
            100.0,
            790.0, // min_q = 4
        );
        let expected = andromeda_score_func(19, 6, 4, 100.0);
        assert_eq!(matched, 6);
        assert!(
            (score - expected).abs() < 1e-6,
            "expected Stock [517/552] full-n score(19, 6, 4)={expected:.6}, got {score:.6}"
        );
    }

    #[test]
    fn score_ions_unlocks_dependent_loss_n_when_parent_matches_sub250da_peak_with_rank_ge_topx_matching_sc1701(
    ) {
        // Exact Stock MsLib `[517] CountMatchesQSearchEngineM` (`IL_020a..0313`) & `[551] CountMatchesQSafe`:
        // Reproduces PXD036307 sc=1701 (`ADEVAPAKK`, z=2, precursor_mass = 1012.555 Da, topx = 12):
        // - Isomer A (`_ADEVAPAKK(la)_`): 26 backbone/loss trials (`y_1 = 219.134` unmatched), 9 matches at q = 3
        //   -> `Score(26, 9, 3) = 74.12734...`
        // - Isomer B (`_ADEVAPAK(la)K_`): 26 backbone/loss trials where `y_1 = 147.1128 Da` (< 250 Da, kept by
        //   `[2584] TopXIndices(minMass=250.0)` with 100 Da window rank `14 >= topx(12)`) matches within `< 20 ppm`,
        //   setting `ionMatched[y1_idx] = true` UNCONDITIONALLY (`IL_0313`) without incrementing `k[1..=12]`,
        //   which UNLOCKS dependent loss `y_1 - NH3 = 130.0863 Da` into `n` (`n = 27, k = 9, q = 3`)!
        //   -> `Score(27, 9, 3) = 72.48471...`, `score_a - score_b = 1.64263...` (`ST = 1.64263`!).
        let mut ions_a = Vec::new();
        let mut dep_a = Vec::new();
        let mut peaks: Vec<(f64, i32)> = vec![(110.0, 13), (147.1128, 14), (980.0, 11)];

        ions_a.push(219.1340);
        dep_a.push(-1_i16);
        for i in 1..26_usize {
            let mz = 260.0 + (i as f64) * 25.0;
            ions_a.push(mz);
            dep_a.push(-1_i16);
            if i <= 9 {
                peaks.push((mz, ((i - 1) % 3) as i32));
            }
        }
        ions_a.push(202.1075);
        dep_a.push(0_i16);

        let mut ions_b = ions_a.clone();
        let dep_b = dep_a.clone();
        ions_b[0] = 147.1128;
        ions_b[26] = 130.0863;

        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (spec_mzs, spec_topx): (Vec<f64>, Vec<i32>) = peaks.into_iter().unzip();

        let (score_a, k_a) = score_ions_against_spectrum(
            &ions_a,
            &dep_a,
            &spec_mzs,
            &spec_topx,
            Tolerance::ppm(20.0),
            12,
            100.0,
            1012.555,
        );
        let (score_b, k_b) = score_ions_against_spectrum(
            &ions_b,
            &dep_b,
            &spec_mzs,
            &spec_topx,
            Tolerance::ppm(20.0),
            12,
            100.0,
            1012.555,
        );
        assert_eq!(k_a, 9);
        assert_eq!(k_b, 9);
        assert!(
            (score_a - andromeda_score_func(26, 9, 3, 100.0)).abs() < 1e-5,
            "expected Score(26,9,3)=74.12734, got {score_a:.6}"
        );
        assert!(
            (score_b - andromeda_score_func(27, 9, 3, 100.0)).abs() < 1e-5,
            "y_1 match at rank 14 >= topx(12) must set ionMatched=true and unlock y_1-NH3 into n=27 -> Score(27,9,3)=72.48471, got {score_b:.6}"
        );
        assert!(
            ((score_a - score_b) - 1.64263).abs() < 1e-4,
            "expected Stock sc=1701 isomer score diff 1.64263, got {:.6}",
            score_a - score_b
        );

        let exact_edge_ions = [100.0, 300.0, 500.0, 700.0];
        let exact_edge_dep = [-1_i16; 4];
        let exact_edge_spec = [95.0, 300.5, 705.0];
        let exact_edge_ranks = [11_i32, 0, 11];
        let (edge_score, edge_k) = score_ions_against_spectrum(
            &exact_edge_ions,
            &exact_edge_dep,
            &exact_edge_spec,
            &exact_edge_ranks,
            Tolerance::daltons(0.5),
            12,
            100.0,
            900.0,
        );
        assert_eq!(
            edge_k, 0,
            "Stock [517] uses strict `< tol`, so exact +0.5 Da boundary must not match (got score={edge_score}, k={edge_k})"
        );
    }

    #[test]
    fn phospho_three_branch_scoring_scores_star_and_double_star_without_intact_parent() {
        // Stock MSL [478] evaluates 3 independent branches:
        //   Branch 0: intact primaries (-1/-2) + standard deps (0..0x3FFF)
        //   Branch 1: Branch 0 + NL1 primaries (-3, y*/b*) + NL1 deps (MOD_DEP_LOSS_BIT | nl1_idx, y*-H2O)
        //   Branch 2: Branch 1 + NL2 primaries (-4, y**/b**)
        // Construct 10 intact primaries (NONE matched!), 6 NL1 primaries (-3, ALL 6 matched!),
        // 2 NL1-H2O deps attached to NL1 primaries 10 & 11 (BOTH matched!), and 4 NL2 primaries (-4, 0 matched).
        let mut ion_mzs = Vec::new();
        let mut dep_parent = Vec::new();
        let mut peaks: Vec<(f64, i32)> = vec![(120.0, 7), (980.0, 7)];

        for i in 0..10_usize {
            ion_mzs.push(200.0 + (i as f64) * 25.0);
            dep_parent.push(-1_i16);
        }
        for j in 0..6_usize {
            let mz = 470.0 + (j as f64) * 25.0;
            ion_mzs.push(mz);
            dep_parent.push(-3_i16);
            peaks.push((mz, (j % 2) as i32)); // ranks 0..1 -> q = 2
        }
        // 2 NL1-H2O dependent losses gated on NL1 primaries at indices 10 and 11
        for d in 0..2_usize {
            let mz = 452.0 + (d as f64) * 25.0;
            ion_mzs.push(mz);
            dep_parent.push(((10 + d) as i16) | MOD_DEP_LOSS_BIT);
            peaks.push((mz, (d % 2) as i32));
        }
        // 4 unmatched NL2 primaries (-4)
        for m in 0..4_usize {
            ion_mzs.push(750.0 + (m as f64) * 25.0);
            dep_parent.push(-4_i16);
        }

        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (spec_mzs, spec_topx): (Vec<f64>, Vec<i32>) = peaks.clone().into_iter().unzip();

        // With 0 intact matches and 0 NL2 matches, Branch 1 wins: n = 10 + 6 + 2 = 18, k = 8, q = 2!
        let (s1, k1) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs,
            &spec_topx,
            Tolerance::ppm(20.0),
            8,
            100.0,
            1650.0,
        );
        let expected_b1 = andromeda_score_func(18, 8, 2, 100.0);
        assert_eq!(k1, 8, "Branch 1 must match all 6 y* + 2 y*-H2O ions");
        assert!(
            (s1 - expected_b1).abs() < 1e-6,
            "expected Branch 1 Score(18,8,2)={expected_b1:.6}, got {s1:.6}"
        );

        // Now add peaks matching all 4 NL2 primaries (-4): Branch 2 wins: n = 18 + 4 = 22, k = 12, q = 2!
        for m in 0..4_usize {
            peaks.push((750.0 + (m as f64) * 25.0, (m % 2) as i32));
        }
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (spec_mzs2, spec_topx2): (Vec<f64>, Vec<i32>) = peaks.into_iter().unzip();
        let (s2, k2) = score_ions_against_spectrum(
            &ion_mzs,
            &dep_parent,
            &spec_mzs2,
            &spec_topx2,
            Tolerance::ppm(20.0),
            8,
            100.0,
            1650.0,
        );
        let expected_b2 = andromeda_score_func(22, 12, 2, 100.0);
        assert_eq!(
            k2, 12,
            "Branch 2 must match all 6 y* + 2 y*-H2O + 4 y** ions"
        );
        assert!(
            (s2 - expected_b2).abs() < 1e-6,
            "expected Branch 2 Score(22,12,2)={expected_b2:.6}, got {s2:.6}"
        );
    }
}
