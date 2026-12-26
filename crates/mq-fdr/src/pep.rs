use mq_andromeda::{LocalizationResult, RawPsmHit};
use rustc_hash::FxHashSet;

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
    pub pep: f64,
    pub q_value: f64,
    pub localizations: Vec<LocalizationResult>,
}

#[inline]
pub fn psm_discriminant_score(p: &PsmCandidate) -> f64 {
    let len_bonus = 1.6 * (f64::from(p.peptide_len) - 10.0).clamp(-3.0, 14.0);
    let ppm_abs = p.mass_error_ppm.abs().min(20.0);
    let ppm_excess = (ppm_abs - 1.5).max(0.0);
    let mod_prior_penalty = if p.is_modified { 3.5 } else { 0.0 };
    p.hit.score + 0.35 * p.hit.delta_score + len_bonus
        - mod_prior_penalty
        - 0.25 * ppm_abs
        - 0.9 * ppm_excess * ppm_excess
        - 0.4 * f64::from(p.missed_cleavages)
}

#[derive(Copy, Clone)]
struct PavaBlock {
    sum_z: f64,
    count: usize,
}

impl PavaBlock {
    #[inline]
    fn mean(self) -> f64 {
        self.sum_z / (self.count as f64)
    }
}

#[inline]
fn length_bucket(pep_len: u16) -> usize {
    match pep_len {
        0..=8 => 0,
        9..=11 => 1,
        12..=15 => 2,
        _ => 3,
    }
}

fn fit_pava_curve(psms: &[PsmCandidate], subset: &[usize]) -> Vec<(usize, f64)> {
    let m = subset.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order = subset.to_vec();
    order.sort_by(|&a, &b| {
        let da = psm_discriminant_score(&psms[a]);
        let db = psm_discriminant_score(&psms[b]);
        db.total_cmp(&da)
            .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
            .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
            // Conservative tie-break: never place targets ahead of decoys on exact score ties (C2)
            .then_with(|| psms[b].is_decoy.cmp(&psms[a].is_decoy))
    });

    // Fit isotonic PAVA on unique modified-peptide representatives (highest-discriminant PSM per
    // `mod_peptide_idx`) so a single eluting contaminant/decoy triggered across multiple consecutive
    // MS2 scans does not multiply its decoy weight in the score->PEP calibration curve.
    let mut seen_mod_pep: FxHashSet<u32> = FxHashSet::default();
    let mut rep_disc: Vec<f64> = Vec::with_capacity(m);
    let mut blocks: Vec<PavaBlock> = Vec::with_capacity(m);
    for &idx in &order {
        if !seen_mod_pep.insert(psms[idx].hit.mod_peptide_idx) {
            continue;
        }
        rep_disc.push(psm_discriminant_score(&psms[idx]));
        let z = if psms[idx].is_decoy { 2.0 } else { 0.0 };
        blocks.push(PavaBlock { sum_z: z, count: 1 });
        while blocks.len() >= 2 {
            let last = blocks[blocks.len() - 1];
            let prev = blocks[blocks.len() - 2];
            if prev.mean() > last.mean() {
                blocks.pop();
                if let Some(top) = blocks.last_mut() {
                    top.sum_z += last.sum_z;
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
        let d = psm_discriminant_score(&psms[idx]);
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

/// Computes length-conditioned PAVA isotonic Posterior Error Probabilities (`pep`) and
/// target-decoy step-up `q_value`s across `psms` without reordering the slice.
pub fn compute_pep_and_qvalues(psms: &mut [PsmCandidate]) {
    let n = psms.len();
    if n == 0 {
        return;
    }

    // 1. Global fallback PAVA curve across all PSMs
    let all_indices: Vec<usize> = (0..n).collect();
    for (idx, p) in fit_pava_curve(psms, &all_indices) {
        psms[idx].pep = p;
    }

    // 2. Peptide-length-class PAVA curves (matching Cox & Mann 2008 Nature Biotech PeptidePep
    // stratification across 4 peptide length classes, avoiding small-sample PAVA collapse on rare PTMs)
    let mut len_buckets: [Vec<usize>; 4] = std::array::from_fn(|_| Vec::new());
    for (i, psm) in psms.iter().enumerate() {
        len_buckets[length_bucket(psm.peptide_len)].push(i);
    }
    for b_indices in &len_buckets {
        if b_indices.len() >= 25 {
            for (idx, p) in fit_pava_curve(psms, b_indices) {
                psms[idx].pep = p;
            }
        }
    }

    // 3. Target-decoy step-up q-values ranked by ascending PEP (tie-break descending discriminant),
    // evaluating exact-score tie blocks together so indistinguishable target/decoy ties share the
    // group's cumulative D/T ratio (C2).
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        psms[a]
            .pep
            .total_cmp(&psms[b].pep)
            .then_with(|| {
                psm_discriminant_score(&psms[b]).total_cmp(&psm_discriminant_score(&psms[a]))
            })
            .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
            .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
            .then_with(|| psms[b].is_decoy.cmp(&psms[a].is_decoy))
    });

    let same_rank_key = |a: usize, b: usize| -> bool {
        (psms[a].pep - psms[b].pep).abs() <= 1e-15
            && (psm_discriminant_score(&psms[a]) - psm_discriminant_score(&psms[b])).abs() <= 1e-12
            && (psms[a].hit.score - psms[b].hit.score).abs() <= 1e-12
            && (psms[a].hit.delta_score - psms[b].hit.delta_score).abs() <= 1e-12
    };

    let mut raw_fdr = vec![1.0_f64; n];
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < n {
        let mut g_end = g_start + 1;
        while g_end < n && same_rank_key(order[g_start], order[g_end]) {
            g_end += 1;
        }
        for &idx in &order[g_start..g_end] {
            if psms[idx].is_decoy {
                decoys += 1;
            } else {
                targets += 1;
            }
        }
        let group_fdr = ((decoys as f64) / (targets.max(1) as f64)).min(1.0);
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
}
