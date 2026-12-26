use crate::pep::{psm_discriminant_score, PsmCandidate};

#[derive(Clone, Debug)]
pub struct ValidatedPsm {
    pub psm_id: u32,
    pub candidate: PsmCandidate,
}

/// Applies modified/unmodified score & delta-score floors first, then recomputes
/// target-decoy step-up `q_value` and filters at `q_value <= psm_fdr`.
pub fn filter_psms_by_fdr(
    psms: &[PsmCandidate],
    psm_fdr: f64,
    min_score_mod: f64,
    min_delta_mod: f64,
    min_score_unmod: f64,
    min_delta_unmod: f64,
) -> Vec<ValidatedPsm> {
    let mut eligible: Vec<usize> = psms
        .iter()
        .enumerate()
        .filter_map(|(i, p)| {
            let ok = if p.is_modified {
                p.hit.score >= min_score_mod && p.hit.delta_score >= min_delta_mod
            } else {
                p.hit.score >= min_score_unmod && p.hit.delta_score >= min_delta_unmod
            };
            if ok {
                Some(i)
            } else {
                None
            }
        })
        .collect();

    if eligible.is_empty() {
        return Vec::new();
    }

    eligible.sort_by(|&a, &b| {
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

    let m = eligible.len();
    let mut raw_fdr = vec![1.0_f64; m];
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < m {
        let mut g_end = g_start + 1;
        while g_end < m && same_rank_key(eligible[g_start], eligible[g_end]) {
            g_end += 1;
        }
        for &idx in &eligible[g_start..g_end] {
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

    let mut q_vals = vec![1.0_f64; m];
    let mut min_q = 1.0_f64;
    for r in (0..m).rev() {
        min_q = min_q.min(raw_fdr[r]);
        q_vals[r] = min_q;
    }

    // Strict empirical modified-peptide subgroup FDR (no ad-hoc decoy zeroing or exemptions: C1)
    let has_unmod = eligible.iter().any(|&idx| !psms[idx].is_modified);
    let mod_positions: Vec<usize> = (0..m).filter(|&r| psms[eligible[r]].is_modified).collect();
    let mut mod_q_ok = vec![true; m];
    if has_unmod && mod_positions.len() >= 25 {
        let mut mod_raw = vec![1.0_f64; mod_positions.len()];
        let mut m_targets = 0_usize;
        let mut m_decoys = 0_usize;
        let mut mg_start = 0_usize;
        while mg_start < mod_positions.len() {
            let mut mg_end = mg_start + 1;
            while mg_end < mod_positions.len()
                && same_rank_key(
                    eligible[mod_positions[mg_start]],
                    eligible[mod_positions[mg_end]],
                )
            {
                mg_end += 1;
            }
            for &r in &mod_positions[mg_start..mg_end] {
                if psms[eligible[r]].is_decoy {
                    m_decoys += 1;
                } else {
                    m_targets += 1;
                }
            }
            let mfdr = ((m_decoys as f64) / (m_targets.max(1) as f64)).min(1.0);
            for slot in &mut mod_raw[mg_start..mg_end] {
                *slot = mfdr;
            }
            mg_start = mg_end;
        }
        let mut min_mq = 1.0_f64;
        for (k, &r) in mod_positions.iter().enumerate().rev() {
            min_mq = min_mq.min(mod_raw[k]);
            mod_q_ok[r] = min_mq <= psm_fdr;
            if min_mq > q_vals[r] {
                q_vals[r] = min_mq;
            }
        }
    }

    let mut out = Vec::new();
    for (r, &idx) in eligible.iter().enumerate() {
        if q_vals[r] <= psm_fdr && mod_q_ok[r] {
            let mut cand = psms[idx].clone();
            cand.q_value = q_vals[r];
            out.push(ValidatedPsm {
                psm_id: out.len() as u32,
                candidate: cand,
            });
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pep::compute_pep_and_qvalues;
    use mq_andromeda::RawPsmHit;
    use mq_core::{PeptideId, ScanNumber};

    #[test]
    fn filter_psms_by_fdr_enforces_modified_score_floors_and_1pct_fdr() {
        let mut psms = Vec::new();
        for i in 0..150_u32 {
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i + 1),
                    mod_peptide_idx: i,
                    peptide_id: PeptideId(i),
                    score: 140.0 - f64::from(i) * 0.5,
                    delta_score: 25.0,
                    matched_peaks: 9,
                    theo_neutral_mass: 1100.0,
                    obs_mz: 551.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.5,
                peptide_len: 9,
                missed_cleavages: 0,
                pep: 1.0,
                q_value: 1.0,
                localizations: Vec::new(),
            });
        }
        // Add a high-score modified PSM with low delta_score (< 6.0) that MUST be rejected by min_delta_mod
        psms.push(PsmCandidate {
            hit: RawPsmHit {
                scan_number: ScanNumber(999),
                score: 130.0,
                delta_score: 2.0,
                ..psms[0].hit
            },
            ..psms[0].clone()
        });
        // Add 20 low-score decoys below score 60
        for d in 0..20_u32 {
            psms.push(PsmCandidate {
                is_decoy: true,
                hit: RawPsmHit {
                    scan_number: ScanNumber(500 + d),
                    score: 58.0 - f64::from(d),
                    delta_score: 10.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }

        compute_pep_and_qvalues(&mut psms);
        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        assert!(
            validated.len() >= 140,
            "expected >=140 passing target PSMs, got {}",
            validated.len()
        );
        assert!(
            validated
                .iter()
                .all(|v| v.candidate.hit.scan_number != ScanNumber(999)),
            "delta_score < 6.0 modified PSM must be filtered out"
        );
        let decoys = validated.iter().filter(|v| v.candidate.is_decoy).count();
        let targets = validated.iter().filter(|v| !v.candidate.is_decoy).count();
        assert!((decoys as f64) / (targets.max(1) as f64) <= 0.010001);
    }

    #[test]
    fn separate_modified_fdr_prevents_unmodified_psms_from_subsidizing_modified_decoys() {
        let mut psms = Vec::new();
        // 500 clean unmodified target PSMs (0 unmodified decoys!)
        for i in 0..500_u32 {
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i + 1),
                    mod_peptide_idx: i,
                    peptide_id: PeptideId(i),
                    score: 130.0 - f64::from(i) * 0.1,
                    delta_score: 30.0,
                    matched_peaks: 10,
                    theo_neutral_mass: 1200.0,
                    obs_mz: 601.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.4,
                peptide_len: 11,
                missed_cleavages: 0,
                pep: 1e-5,
                q_value: 0.0,
                localizations: Vec::new(),
            });
        }
        // 50 clean modified target PSMs
        for j in 0..50_u32 {
            let id = 1000 + j;
            psms.push(PsmCandidate {
                is_modified: true,
                peptide_len: 12,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    score: 140.0 - f64::from(j) * 1.2,
                    delta_score: 25.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }
        // 5 noisy short modified decoys at Score 68..72 (if pooled with 500 unmodified targets,
        // 5 / 550 = 0.0091 <= 0.01 would wrongly let ALL 5 modified decoys pass -> 10% modified FDR!)
        for d in 0..5_u32 {
            let id = 2000 + d;
            psms.push(PsmCandidate {
                is_decoy: true,
                is_modified: true,
                peptide_len: 8,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    score: 72.0 - f64::from(d),
                    delta_score: 12.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }

        compute_pep_and_qvalues(&mut psms);
        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        let mod_decoys = validated
            .iter()
            .filter(|v| v.candidate.is_modified && v.candidate.is_decoy)
            .count();
        let mod_targets = validated
            .iter()
            .filter(|v| v.candidate.is_modified && !v.candidate.is_decoy)
            .count();
        assert_eq!(mod_targets, 50);
        assert!(
            (mod_decoys as f64) / (mod_targets.max(1) as f64) <= 0.02,
            "modified subgroup must not absorb >1-2% decoys via unmodified FDR credit: got {mod_decoys} decoys / {mod_targets} targets"
        );
    }

    #[test]
    fn c1_small_sample_50_modified_targets_plus_1_top_decoy_is_strictly_rejected_at_1pct_fdr() {
        // GPT-6.3xhigh Astra C1 counterexample: 50 modified targets + 1 modified decoy at top rank
        // has empirical D/T >= 1/50 = 2.0% > 1.0% everywhere and MUST NOT zero out the decoy count!
        let mut psms = Vec::new();
        for i in 0..400_u32 {
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i + 1),
                    mod_peptide_idx: i,
                    peptide_id: PeptideId(i),
                    score: 140.0 - f64::from(i) * 0.15,
                    delta_score: 30.0,
                    matched_peaks: 10,
                    theo_neutral_mass: 1200.0,
                    obs_mz: 601.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.3,
                peptide_len: 11,
                missed_cleavages: 0,
                pep: 0.001,
                q_value: 0.0,
                localizations: Vec::new(),
            });
        }
        psms.push(PsmCandidate {
            is_decoy: true,
            is_modified: true,
            pep: 0.02,
            hit: RawPsmHit {
                scan_number: ScanNumber(3000),
                mod_peptide_idx: 3000,
                peptide_id: PeptideId(3000),
                score: 160.0,
                delta_score: 35.0,
                ..psms[0].hit
            },
            ..psms[0].clone()
        });
        for j in 0..50_u32 {
            let id = 1000 + j;
            psms.push(PsmCandidate {
                is_modified: true,
                pep: 0.02,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    score: 150.0 - f64::from(j) * 1.2,
                    delta_score: 25.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }

        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        let mod_targets = validated
            .iter()
            .filter(|v| v.candidate.is_modified && !v.candidate.is_decoy)
            .count();
        assert_eq!(
            mod_targets, 0,
            "50 modified targets behind 1 top decoy has minimum D/T = 1/50 = 2% > 1% and must not be exempted to 0% FDR: got {mod_targets}"
        );
    }

    #[test]
    fn c2_tied_targets_and_decoys_do_not_receive_optimistic_zero_qvalue() {
        let mut psms = Vec::new();
        for i in 0..6_u32 {
            let is_decoy = i >= 4;
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i + 1),
                    mod_peptide_idx: i + 1,
                    peptide_id: PeptideId(i + 1),
                    score: 95.0,
                    delta_score: 20.0,
                    matched_peaks: 8,
                    theo_neutral_mass: 1100.0,
                    obs_mz: 551.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.2,
                peptide_len: 10,
                missed_cleavages: 0,
                pep: 1.0,
                q_value: 1.0,
                localizations: Vec::new(),
            });
        }

        compute_pep_and_qvalues(&mut psms);
        for (i, p) in psms.iter().enumerate() {
            assert!(
                p.q_value >= 0.49,
                "tied candidate {i} (is_decoy={}) must have group q_value >= 0.5, got {}",
                p.is_decoy,
                p.q_value
            );
        }
        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        assert!(
            validated.is_empty(),
            "tied 4-target/2-decoy group (D/T = 0.5) must not pass 1% FDR: got {}",
            validated.len()
        );
    }
}
