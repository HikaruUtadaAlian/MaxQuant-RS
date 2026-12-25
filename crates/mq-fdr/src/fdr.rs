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
            .then_with(|| psms[a].is_decoy.cmp(&psms[b].is_decoy))
    });

    let m = eligible.len();
    let mut raw_fdr = Vec::with_capacity(m);
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    for &idx in &eligible {
        if psms[idx].is_decoy {
            decoys += 1;
        } else if !psms[idx].is_contaminant {
            targets += 1;
        }
        raw_fdr.push(((decoys as f64) / (targets.max(1) as f64)).min(1.0));
    }

    let mut q_vals = vec![1.0_f64; m];
    let mut min_q = 1.0_f64;
    for r in (0..m).rev() {
        min_q = min_q.min(raw_fdr[r]);
        q_vals[r] = min_q;
    }

    let mut out = Vec::new();
    for (r, &idx) in eligible.iter().enumerate() {
        if q_vals[r] <= psm_fdr {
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
}
