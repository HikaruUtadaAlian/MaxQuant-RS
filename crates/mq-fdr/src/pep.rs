use mq_andromeda::{LocalizationResult, RawPsmHit};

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
    p.hit.score + 0.35 * p.hit.delta_score
        - 0.25 * p.mass_error_ppm.abs().min(20.0)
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

/// Computes PAVA isotonic Posterior Error Probabilities (`pep`) and target-decoy
/// step-up `q_value`s across `psms` without reordering the slice.
pub fn compute_pep_and_qvalues(psms: &mut [PsmCandidate]) {
    let n = psms.len();
    if n == 0 {
        return;
    }

    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| {
        let da = psm_discriminant_score(&psms[a]);
        let db = psm_discriminant_score(&psms[b]);
        db.total_cmp(&da)
            .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
            .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
            .then_with(|| psms[a].is_decoy.cmp(&psms[b].is_decoy))
    });

    // 1. Pool-Adjacent-Violators Algorithm (PAVA) enforcing non-decreasing local error rate
    //    `z = 2.0` for decoy, `0.0` for target (reflecting 1:1 target-decoy symmetry).
    let mut blocks: Vec<PavaBlock> = Vec::with_capacity(n);
    for &idx in &order {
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

    let mut rank_pep = Vec::with_capacity(n);
    let mut cursor = 0_usize;
    for blk in &blocks {
        let raw_p = blk.mean().clamp(0.0, 1.0);
        for _ in 0..blk.count {
            let d = psm_discriminant_score(&psms[order[cursor]]).max(0.0);
            // Smooth monotonic high-score prior floor so ultra-high-scoring PSMs remain
            // differentiated (`~1e-12 .. 1e-3`) instead of collapsing to literal `0.0`.
            let prior_floor = (0.008 * (-0.11 * d).exp()).clamp(1e-15, 0.008);
            rank_pep.push(raw_p.max(prior_floor).min(1.0));
            cursor += 1;
        }
    }

    // Enforce exact IEEE-754 non-decreasing monotonicity across rank order
    for r in 1..n {
        if rank_pep[r] < rank_pep[r - 1] {
            rank_pep[r] = rank_pep[r - 1];
        }
    }

    // 2. Target-decoy step-up q-values (`decoys / targets.max(1)` + reverse cumulative min)
    let mut raw_fdr = Vec::with_capacity(n);
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    for &idx in &order {
        if psms[idx].is_decoy {
            decoys += 1;
        } else if !psms[idx].is_contaminant {
            targets += 1;
        }
        raw_fdr.push(((decoys as f64) / (targets.max(1) as f64)).min(1.0));
    }

    let mut min_q = 1.0_f64;
    for r in (0..n).rev() {
        min_q = min_q.min(raw_fdr[r]);
        let idx = order[r];
        psms[idx].pep = rank_pep[r];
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
}
