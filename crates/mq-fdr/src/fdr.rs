use rustc_hash::FxHashSet;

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
    let mut seen_upep: FxHashSet<(bool, u32)> = FxHashSet::default();
    let mut u_targets = 0_usize;
    let mut u_decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < m {
        let mut g_end = g_start + 1;
        while g_end < m && same_rank_key(eligible[g_start], eligible[g_end]) {
            g_end += 1;
        }
        for &idx in &eligible[g_start..g_end] {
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

    let mut q_vals = vec![1.0_f64; m];
    let mut min_q = 1.0_f64;
    for r in (0..m).rev() {
        min_q = min_q.min(raw_fdr[r]);
        q_vals[r] = min_q;
    }

    // Stock MaxQuant global peptide FDR + marginal PEP ceiling (`pepLimit` ~ 0.03-0.04 at 1% FDR):
    // rejects high-PEP outliers subsidized by abundant unmodified peptides without prematurely
    // chopping <100-site modified cohorts before 1% ProteinGroup and 1% Site-level FDR run.
    let max_pep = if psm_fdr <= 0.05 {
        (4.0 * psm_fdr).clamp(0.04, 1.0)
    } else {
        1.0
    };

    let mut out = Vec::new();
    for (r, &idx) in eligible.iter().enumerate() {
        if q_vals[r] <= psm_fdr && psms[idx].pep <= max_pep {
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

/// Stock MaxQuant v2.7.5.0 `AndromedaEnhancement::FdrThresholdingNormal` (`[4654, 4714, 4662..4666]`) +
/// `Identifications::FillProteinToPepTable` (`[4850]`):
/// With `useFileSpecificThreshold = true` (`[4654] IL_005b`), evaluates `FindReverseHitThresholdValue`
/// (`decoys / targets <= psm_fdr`) independently per `(raw_file_idx, precursor_type)` stratum
/// (`type = 0` `sil0`, `type = 1` `peak.apl`, `type = 2` `second peptide`), retains PSMs with
/// `pep <= pep_threshold_{file,t}`, and then enforces modified/unmodified score & delta-score floors.
pub fn filter_psms_by_fdr_by_precursor_type(
    psms: &[PsmCandidate],
    is_peak_apl: Option<&[bool]>,
    psm_fdr: f64,
    min_score_mod: f64,
    min_delta_mod: f64,
    min_score_unmod: f64,
    min_delta_unmod: f64,
) -> Vec<ValidatedPsm> {
    if psms.is_empty() {
        return Vec::new();
    }

    let mut strata: std::collections::BTreeMap<(usize, u8), Vec<usize>> =
        std::collections::BTreeMap::new();
    for (i, p) in psms.iter().enumerate() {
        let peak_flag = is_peak_apl.and_then(|s| s.get(i).copied()).unwrap_or(false);
        let t: u8 = if p.hit.is_second_peptide {
            2
        } else if peak_flag {
            1
        } else {
            0
        };
        strata.entry((p.raw_file_idx, t)).or_default().push(i);
    }

    // Because `ApplyReverseHitThreshold [4660]` accepts ALL entries with `pep <= pep_threshold`,
    // `FindReverseHitThresholdValue [4656]` MUST evaluate every tie block sharing the exact same
    // `pep` value together so a `pep == 1.0` plateau containing 3+ decoys can never set
    // `pep_threshold = 1.0` after counting only its first decoy!
    let same_pep_key = |a: usize, b: usize| -> bool {
        psms[a].pep.to_bits() == psms[b].pep.to_bits() || (psms[a].pep - psms[b].pep).abs() <= 1e-15
    };

    let mut passed_with_q: Vec<(usize, f64)> = Vec::new();

    for mut order in strata.into_values() {
        if order.is_empty() {
            continue;
        }
        order.sort_by(|&a, &b| {
            psms[a]
                .pep
                .total_cmp(&psms[b].pep)
                .then_with(|| psms[b].hit.score.total_cmp(&psms[a].hit.score))
                .then_with(|| psms[b].hit.delta_score.total_cmp(&psms[a].hit.delta_score))
                .then_with(|| psms[b].is_decoy.cmp(&psms[a].is_decoy))
        });

        // Exact Stock MaxQuant `FindReverseHitThresholdValue` + `ApplyReverseHitThreshold` (`[4656, 4660, 4714]`):
        // Evaluates scan-level cumulative `(total - fwd) / fwd <= psm_fdr` across all identifications in
        // this precursor-type stratum (`sil0`, `peak.apl`, `second peptide` independently), finds the
        // maximum `pep` satisfying `decoys / targets <= psm_fdr`, and retains all scans with `pep <= max_ok_pep`
        // that pass modified (`Score >= 40, Delta >= 6`) / unmodified (`Score >= 0, Delta >= 0`) floors.
        let m = order.len();
        let mut raw_fdr = vec![1.0_f64; m];
        let mut targets = 0_usize;
        let mut decoys = 0_usize;
        let mut pep_threshold: Option<f64> = None;

        let mut g_start = 0_usize;
        while g_start < m {
            let mut g_end = g_start + 1;
            while g_end < m && same_pep_key(order[g_start], order[g_end]) {
                g_end += 1;
            }
            for &idx in &order[g_start..g_end] {
                if psms[idx].is_decoy {
                    decoys += 1;
                } else {
                    targets += 1;
                }
            }
            let scan_fdr = if targets > 0 {
                (decoys as f64) / (targets as f64)
            } else {
                f64::INFINITY
            };
            if targets > 0 && scan_fdr <= psm_fdr {
                pep_threshold = Some(psms[order[g_end - 1]].pep);
            }
            let clamped = scan_fdr.min(1.0);
            for slot in &mut raw_fdr[g_start..g_end] {
                *slot = clamped;
            }
            g_start = g_end;
        }

        let Some(max_ok_pep) = pep_threshold else {
            continue;
        };

        let mut q_vals = vec![1.0_f64; m];
        let mut min_q = 1.0_f64;
        for r in (0..m).rev() {
            min_q = min_q.min(raw_fdr[r]);
            q_vals[r] = min_q;
        }

        for (r, &idx) in order.iter().enumerate() {
            let p = &psms[idx];
            if p.pep <= max_ok_pep {
                let score_ok = if p.is_modified {
                    p.hit.score >= min_score_mod && p.hit.delta_score >= min_delta_mod
                } else {
                    p.hit.score >= min_score_unmod && p.hit.delta_score >= min_delta_unmod
                };
                if score_ok {
                    passed_with_q.push((idx, q_vals[r]));
                }
            }
        }
    }

    // Sort accepted PSMs deterministically ascending by PEP (matching previous output ordering)
    passed_with_q.sort_by(|&(a, _), &(b, _)| {
        psms[a]
            .pep
            .total_cmp(&psms[b].pep)
            .then_with(|| {
                psm_discriminant_score(&psms[b]).total_cmp(&psm_discriminant_score(&psms[a]))
            })
            .then_with(|| a.cmp(&b))
    });

    let mut out = Vec::with_capacity(passed_with_q.len());
    for (idx, q) in passed_with_q {
        let mut cand = psms[idx].clone();
        cand.q_value = q;
        out.push(ValidatedPsm {
            psm_id: out.len() as u32,
            candidate: cand,
        });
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
                n_mods: 1,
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
                n_mods: 0,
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
        // GPT-6.3xhigh Astra C1 counterexample: an enriched PTM cohort of 50 modified targets + 1 modified
        // decoy at top rank has empirical D/T >= 1/50 = 2.0% > 1.0% everywhere and MUST NOT zero out the decoy count!
        let mut psms = Vec::new();
        let proto = PsmCandidate {
            raw_file_idx: 0,
            rt_min: 15.0,
            precursor_intensity: 1e6,
            hit: RawPsmHit {
                scan_number: ScanNumber(3000),
                mod_peptide_idx: 3000,
                peptide_id: PeptideId(3000),
                score: 160.0,
                delta_score: 35.0,
                matched_peaks: 10,
                theo_neutral_mass: 1200.0,
                obs_mz: 601.0,
                charge: 2,
                is_second_peptide: false,
            },
            is_decoy: true,
            is_contaminant: false,
            is_modified: true,
            mass_error_ppm: 0.3,
            peptide_len: 11,
            missed_cleavages: 0,
            n_mods: 1,
            pep: 0.02,
            q_value: 0.0,
            localizations: Vec::new(),
        };
        psms.push(proto.clone());
        for j in 0..50_u32 {
            let id = 1000 + j;
            psms.push(PsmCandidate {
                is_decoy: false,
                is_modified: true,
                pep: 0.02,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    score: 150.0 - f64::from(j) * 1.2,
                    delta_score: 25.0,
                    ..proto.hit
                },
                ..proto.clone()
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
                n_mods: 1,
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

    #[test]
    fn unique_modified_peptide_fdr_prevents_repeated_scans_from_subsidizing_extra_decoy_peptides() {
        let mut psms = Vec::new();
        // 40 unique modified target peptides, each eluting across 5 repeated MS2 scans (200 scans total)
        let mut scan_no = 1_u32;
        for pep_i in 0..40_u32 {
            for rep in 0..5_u32 {
                psms.push(PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 20.0 + f64::from(rep) * 0.1,
                    precursor_intensity: 2e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(scan_no),
                        mod_peptide_idx: 100 + pep_i,
                        peptide_id: PeptideId(100 + pep_i),
                        score: 120.0 - f64::from(pep_i) * 0.5,
                        delta_score: 30.0,
                        matched_peaks: 10,
                        theo_neutral_mass: 1200.0,
                        obs_mz: 601.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: true,
                    mass_error_ppm: 0.4,
                    peptide_len: 12,
                    missed_cleavages: 0,
                    n_mods: 1,
                    pep: 1e-4,
                    q_value: 0.0,
                    localizations: Vec::new(),
                });
                scan_no += 1;
            }
        }
        // 2 unique modified decoy peptides (1 scan each) at PEP 0.03:
        // Scan-level D/T = 2 / 200 = 1.0% (would pass!), but unique-peptide D/T = 1 / 40 = 2.5% > 1.0%!
        for d in 0..2_u32 {
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: 0.03 + f64::from(d) * 0.002,
                hit: RawPsmHit {
                    scan_number: ScanNumber(900 + d),
                    mod_peptide_idx: 900 + d,
                    peptide_id: PeptideId(900 + d),
                    score: 65.0 - f64::from(d),
                    delta_score: 12.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }
        // 3 distinct tail target peptides behind the 2 decoys at PEP 0.04
        for t in 0..3_u32 {
            psms.push(PsmCandidate {
                is_decoy: false,
                pep: 0.04 + f64::from(t) * 0.001,
                hit: RawPsmHit {
                    scan_number: ScanNumber(950 + t),
                    mod_peptide_idx: 950 + t,
                    peptide_id: PeptideId(950 + t),
                    score: 62.0 - f64::from(t),
                    delta_score: 10.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }

        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        assert_eq!(
            validated.len(),
            200,
            "repeated scans of 40 unique peptides must not subsidize decoys (1/40 = 2.5% > 1% unique-peptide FDR), got {}",
            validated.len()
        );
        assert!(validated.iter().all(|v| !v.candidate.is_decoy));
    }

    #[test]
    fn small_75_site_modified_cohort_with_1_mid_rank_decoy_is_not_chopped_while_high_pep_outliers_are_rejected(
    ) {
        // Real PXD051809 Stock MaxQuant parity: 75 true modified peptides (PEP <= 0.025) alongside
        // 400 clean unmodified peptides (PEP <= 0.001) and 1 single modified decoy at rank 26 (PEP = 0.022).
        // Global unique-peptide D/T = 1 / 475 = 0.21% <= 1.0%, so all 75 true modified peptides pass
        // global 1% FDR + PEP ceiling (<= 0.04), whereas a separate modified-only 1% FDR chop (1/75 = 1.33%)
        // would falsely destroy 50 of the 75 true modified sites!
        // Conversely, any candidate whose marginal PAVA PEP exceeds 0.04 (e.g. PEP = 0.111 on PXD036307
        // Scan 8622 decoy PTLVKDR) MUST be rejected even when 400 unmodified peptides give q_value < 0.01!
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
                    score: 140.0 - f64::from(i) * 0.1,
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
                n_mods: 0,
                pep: 0.0005,
                q_value: 0.0,
                localizations: Vec::new(),
            });
        }
        for j in 0..75_u32 {
            let id = 1000 + j;
            psms.push(PsmCandidate {
                is_modified: true,
                n_mods: 1,
                pep: 0.001 + f64::from(j) * 0.0003, // 0.001 .. 0.0232 <= 0.0264
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    score: 135.0 - f64::from(j) * 0.9,
                    delta_score: 25.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
        }
        // Single mid-rank modified decoy at PEP = 0.010 (like PXD051809 TNFSVTFYSPGKDR before ProteinGroup filter)
        psms.push(PsmCandidate {
            is_decoy: true,
            is_modified: true,
            n_mods: 1,
            pep: 0.010,
            hit: RawPsmHit {
                scan_number: ScanNumber(2500),
                mod_peptide_idx: 2500,
                peptide_id: PeptideId(2500),
                score: 84.7,
                delta_score: 18.0,
                ..psms[0].hit
            },
            ..psms[0].clone()
        });
        // Noisy short modified decoy/outlier at PEP = 0.111 (like PXD036307 Scan 8622 PTLVKDR):
        // Global D/T = 2 / 475 = 0.42% <= 1%, yet PEP = 0.111 > 0.04 MUST reject it!
        psms.push(PsmCandidate {
            is_decoy: true,
            is_modified: true,
            n_mods: 1,
            pep: 0.111,
            hit: RawPsmHit {
                scan_number: ScanNumber(2600),
                mod_peptide_idx: 2600,
                peptide_id: PeptideId(2600),
                score: 52.0,
                delta_score: 8.0,
                ..psms[0].hit
            },
            ..psms[0].clone()
        });

        let validated = filter_psms_by_fdr(&psms, 0.01, 40.0, 6.0, 0.0, 0.0);
        let mod_targets = validated
            .iter()
            .filter(|v| v.candidate.is_modified && !v.candidate.is_decoy)
            .count();
        assert_eq!(
            mod_targets, 75,
            "all 75 low-PEP true modified peptides in a <100-site cohort must survive global 1% FDR like Stock PXD051809, got {mod_targets}"
        );
        assert!(
            validated
                .iter()
                .all(|v| v.candidate.hit.scan_number != ScanNumber(2600)),
            "high-PEP (0.111 > 0.04) modified outlier must be rejected even when unmodified peptides keep global D/T < 1%"
        );
    }

    #[test]
    fn stock_fdr_thresholding_normal_evaluates_sil0_peak_apl_and_second_peptides_separately() {
        // Stock MaxQuant `AndromedaEnhancement::FdrThresholdingNormal` (`[4714]`) applies
        // `FindReverseHitThresholdValue` independently to `type = 0` (`sil0`), `type = 1` (`peak.apl`),
        // and `type = 2` (`second peptide`).
        // Therefore, 300 clean `sil0` PSMs (`0` decoys) MUST NEVER subsidize a noisy `peak.apl`
        // (`3` decoys / `15` targets = 20% FDR) or `second peptide` (`3` decoys / `15` targets = 20% FDR) pool!
        use crate::fdr::filter_psms_by_fdr_by_precursor_type;

        let mut psms = Vec::new();
        let mut is_peak_apl = Vec::new();
        for i in 0..300_u32 {
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 2e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i + 1),
                    mod_peptide_idx: i + 1,
                    peptide_id: PeptideId(i + 1),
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
                is_modified: true,
                mass_error_ppm: 0.3,
                peptide_len: 12,
                missed_cleavages: 0,
                n_mods: 1,
                pep: 0.001,
                q_value: 0.0,
                localizations: Vec::new(),
            });
            is_peak_apl.push(false);
        }
        // Noisy peak.apl stratum (top 3 hits are decoys at PEP 0.004, followed by 15 targets at PEP 0.008 -> D/T >= 20% everywhere!)
        for d in 0..3_u32 {
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: 0.004 + f64::from(d) * 0.0005,
                hit: RawPsmHit {
                    scan_number: ScanNumber(1000 + d),
                    mod_peptide_idx: 1000 + d,
                    peptide_id: PeptideId(1000 + d),
                    score: 90.0 - f64::from(d),
                    delta_score: 18.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak_apl.push(true);
        }
        for t in 0..15_u32 {
            psms.push(PsmCandidate {
                is_decoy: false,
                pep: 0.008 + f64::from(t) * 0.0005,
                hit: RawPsmHit {
                    scan_number: ScanNumber(1100 + t),
                    mod_peptide_idx: 1100 + t,
                    peptide_id: PeptideId(1100 + t),
                    score: 82.0 - f64::from(t),
                    delta_score: 15.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak_apl.push(true);
        }
        // Noisy second-peptide stratum (top 2 hits are decoys at PEP 0.005, followed by 15 targets at PEP 0.009 -> D/T >= 13% everywhere!)
        for d in 0..2_u32 {
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: 0.005 + f64::from(d) * 0.0005,
                hit: RawPsmHit {
                    scan_number: ScanNumber(2000 + d),
                    mod_peptide_idx: 2000 + d,
                    peptide_id: PeptideId(2000 + d),
                    score: 88.0 - f64::from(d),
                    delta_score: 18.0,
                    is_second_peptide: true,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak_apl.push(false);
        }
        for t in 0..15_u32 {
            psms.push(PsmCandidate {
                is_decoy: false,
                pep: 0.009 + f64::from(t) * 0.0005,
                hit: RawPsmHit {
                    scan_number: ScanNumber(2100 + t),
                    mod_peptide_idx: 2100 + t,
                    peptide_id: PeptideId(2100 + t),
                    score: 80.0 - f64::from(t),
                    delta_score: 14.0,
                    is_second_peptide: true,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak_apl.push(false);
        }

        let validated = filter_psms_by_fdr_by_precursor_type(
            &psms,
            Some(&is_peak_apl),
            0.01,
            40.0,
            6.0,
            0.0,
            0.0,
        );
        assert_eq!(
            validated.len(),
            300,
            "300 clean sil0 targets must pass while 20%-FDR peak.apl and 13%-FDR second-peptide pools are independently rejected, got {}",
            validated.len()
        );
    }

    #[test]
    fn stock_fdr_thresholding_normal_applies_exact_per_stratum_scan_fdr_without_artificial_0_042_pep_cap(
    ) {
        // Stock MaxQuant CIL `[4656] FindReverseHitThresholdValue` + `[4660] ApplyReverseHitThreshold` + `[4714]`:
        // 1. Evaluates scan-level cumulative `(total - fwd) / fwd <= peptideFdr` independently per stratum
        //    (`sil0`, `peak.apl`, `second peptide`) — NO hardcoded `max_pep = 0.042` ceiling!
        //    When 200 clean `sil0` scan identifications (`0` decoys) have calibrated PEPs up to `0.049`,
        //    all 200 must pass `1%` FDR (`0 / 200 <= 0.01`).
        // 2. Repeated MS2 scans of abundant peptides (`250` target scans across `30` peptides + `2` decoy scans
        //    at PEP `0.035`, `2 / 250 = 0.80% <= 1.0%`) pass scan-level `[4656] FindReverseHitThresholdValue`,
        //    while a 3rd decoy scan (`3 / 252 = 1.19% > 1.0%`) and any tail above it are strictly rejected!
        let mut psms = Vec::new();
        let mut is_peak = Vec::new();
        for i in 0..250_u32 {
            let upep_id = (i % 30) + 1;
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 2e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i + 1),
                    mod_peptide_idx: upep_id,
                    peptide_id: PeptideId(upep_id),
                    score: 130.0 - f64::from(i) * 0.3,
                    delta_score: 25.0,
                    matched_peaks: 10,
                    theo_neutral_mass: 1200.0,
                    obs_mz: 601.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.2,
                peptide_len: 12,
                missed_cleavages: 0,
                n_mods: 1,
                pep: 0.0005 + f64::from(i) * 0.00019, // reaches 0.0478 > 0.042!
                q_value: 0.0,
                localizations: Vec::new(),
            });
            is_peak.push(false);
        }
        // 2 decoy scans at PEP 0.0485, 0.0490 -> 2 / 250 = 0.80% <= 1.0%, followed by 2 target scans at 0.0495
        for d in 0..2_u32 {
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: 0.0485 + f64::from(d) * 0.0005,
                hit: RawPsmHit {
                    scan_number: ScanNumber(800 + d),
                    mod_peptide_idx: 800 + d,
                    peptide_id: PeptideId(800 + d),
                    score: 52.0,
                    delta_score: 10.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak.push(false);
        }
        for t in 0..2_u32 {
            psms.push(PsmCandidate {
                is_decoy: false,
                pep: 0.0495 + f64::from(t) * 0.0002,
                hit: RawPsmHit {
                    scan_number: ScanNumber(850 + t),
                    mod_peptide_idx: 850 + t,
                    peptide_id: PeptideId(850 + t),
                    score: 50.0,
                    delta_score: 9.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak.push(false);
        }
        // 2 more decoys at PEP 0.055 -> 4 / 252 = 1.59% > 1.0% + 5 tail targets at PEP 0.060 (must be rejected!)
        for d in 0..2_u32 {
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: 0.055 + f64::from(d) * 0.001,
                hit: RawPsmHit {
                    scan_number: ScanNumber(900 + d),
                    mod_peptide_idx: 900 + d,
                    peptide_id: PeptideId(900 + d),
                    score: 46.0,
                    delta_score: 8.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak.push(false);
        }
        for t in 0..5_u32 {
            psms.push(PsmCandidate {
                is_decoy: false,
                pep: 0.060 + f64::from(t) * 0.002,
                hit: RawPsmHit {
                    scan_number: ScanNumber(950 + t),
                    mod_peptide_idx: 950 + t,
                    peptide_id: PeptideId(950 + t),
                    score: 44.0,
                    delta_score: 8.0,
                    ..psms[0].hit
                },
                ..psms[0].clone()
            });
            is_peak.push(false);
        }

        let validated =
            filter_psms_by_fdr_by_precursor_type(&psms, Some(&is_peak), 0.01, 40.0, 6.0, 0.0, 0.0);
        let kept_targets = validated.iter().filter(|v| !v.candidate.is_decoy).count();
        let kept_decoys = validated.iter().filter(|v| v.candidate.is_decoy).count();
        assert_eq!(
            kept_targets, 252,
            "all 252 target scans at scan-level D/T = 2/252 = 0.79% <= 1.0% (including PEP 0.043..0.0497) must pass like Stock [4656], got {kept_targets}"
        );
        assert_eq!(kept_decoys, 2);
    }

    #[test]
    fn fdr_by_precursor_type_retains_valid_small_peak_and_secpep_strata_under_single_decoy_while_keeping_global_1pct_fdr(
    ) {
        // Real Stock MaxQuant PXD051809 (PEAK: 1 decoy / 65 targets at PEP <= 0.025) & PXD036307
        // (MULTI-SECPEP: 1 decoy / 70 targets at PEP <= 0.026) alongside 500 sil0 targets (2 decoys):
        // Global unique-peptide D/T = 4 / 635 = 0.63% <= 1.0% and global pepLimit ~ 0.028.
        // Small auxiliary PEAK / SECPEP strata (< 100 targets) have ~53% Poisson probability of 1 random
        // decoy below pepLimit (1/65 = 1.54% > 1.0%) and MUST NOT lose half their true sites!
        let mut psms = Vec::new();
        let mut is_peak = Vec::new();
        let proto = PsmCandidate {
            raw_file_idx: 0,
            rt_min: 20.0,
            precursor_intensity: 1e6,
            hit: RawPsmHit {
                scan_number: ScanNumber(1),
                mod_peptide_idx: 1,
                peptide_id: PeptideId(1),
                score: 95.0,
                delta_score: 25.0,
                matched_peaks: 10,
                theo_neutral_mass: 1200.0,
                obs_mz: 601.0,
                charge: 2,
                is_second_peptide: false,
            },
            is_decoy: false,
            is_contaminant: false,
            is_modified: true,
            mass_error_ppm: 0.3,
            peptide_len: 12,
            missed_cleavages: 0,
            n_mods: 1,
            pep: 0.001,
            q_value: 0.0,
            localizations: Vec::new(),
        };

        // 500 sil0 targets (PEP 0.0005 .. 0.028) + 2 sil0 decoys (PEP 0.015, 0.024) + 10 high-PEP decoys (0.045..0.09)
        for i in 0..500_u32 {
            psms.push(PsmCandidate {
                pep: 0.0005 + f64::from(i) * 0.000055,
                hit: RawPsmHit {
                    scan_number: ScanNumber(1 + i),
                    mod_peptide_idx: 1 + i,
                    peptide_id: PeptideId(1 + i),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        for (k, &dp) in [0.015, 0.024].iter().enumerate() {
            let id = 2000 + k as u32;
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: dp,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        for d in 0..10_u32 {
            let id = 2100 + d;
            psms.push(PsmCandidate {
                is_decoy: true,
                pep: 0.032 + f64::from(d) * 0.005,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }

        // 65 PEAK modified targets (PEP 0.002 .. 0.025) + 45 PEAK unmodified background scans (PEP 0.0008 .. 0.009)
        // + 1 mid-rank PEAK decoy at PEP 0.012 -> stratum scan D/T = 1 / 110 = 0.91% <= 1.0%!
        for u in 0..45_u32 {
            let id = 2800 + u;
            psms.push(PsmCandidate {
                is_modified: false,
                n_mods: 0,
                pep: 0.0008 + f64::from(u) * 0.00018,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(true);
        }
        for j in 0..65_u32 {
            let id = 3000 + j;
            psms.push(PsmCandidate {
                pep: 0.002 + f64::from(j) * 0.00035,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(true);
        }
        psms.push(PsmCandidate {
            is_decoy: true,
            pep: 0.012,
            hit: RawPsmHit {
                scan_number: ScanNumber(3900),
                mod_peptide_idx: 3900,
                peptide_id: PeptideId(3900),
                ..proto.hit
            },
            ..proto.clone()
        });
        is_peak.push(true);

        // 70 SECPEP modified targets + 40 SECPEP unmodified background scans + 1 mid-rank SECPEP decoy
        // -> stratum scan D/T = 1 / 110 = 0.91% <= 1.0%!
        for u in 0..40_u32 {
            let id = 3920 + u;
            psms.push(PsmCandidate {
                is_modified: false,
                n_mods: 0,
                pep: 0.0008 + f64::from(u) * 0.0002,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    is_second_peptide: true,
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        for j in 0..70_u32 {
            let id = 4000 + j;
            psms.push(PsmCandidate {
                pep: 0.002 + f64::from(j) * 0.00034,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    is_second_peptide: true,
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        psms.push(PsmCandidate {
            is_decoy: true,
            pep: 0.014,
            hit: RawPsmHit {
                scan_number: ScanNumber(4900),
                mod_peptide_idx: 4900,
                peptide_id: PeptideId(4900),
                is_second_peptide: true,
                ..proto.hit
            },
            ..proto.clone()
        });
        is_peak.push(false);

        let validated =
            filter_psms_by_fdr_by_precursor_type(&psms, Some(&is_peak), 0.01, 40.0, 6.0, 0.0, 0.0);
        let peak_targets = validated
            .iter()
            .filter(|v| {
                !v.candidate.is_decoy && (3000..3065).contains(&v.candidate.hit.scan_number.0)
            })
            .count();
        let sec_targets = validated
            .iter()
            .filter(|v| {
                !v.candidate.is_decoy
                    && v.candidate.is_modified
                    && v.candidate.hit.is_second_peptide
            })
            .count();
        let tot_dec = validated.iter().filter(|v| v.candidate.is_decoy).count();
        let tot_tgt = validated.iter().filter(|v| !v.candidate.is_decoy).count();

        assert_eq!(
            peak_targets, 65,
            "all 65 PEAK targets below global pepLimit must survive 1 random decoy, got {peak_targets}"
        );
        assert_eq!(
            sec_targets, 70,
            "all 70 SECPEP targets below global pepLimit must survive 1 random decoy, got {sec_targets}"
        );
        assert!(
            (tot_dec as f64) / (tot_tgt.max(1) as f64) <= 0.010001,
            "global D/T must remain <= 1.0%, got {tot_dec}/{tot_tgt}"
        );
    }

    #[test]
    fn filter_psms_by_fdr_by_precursor_type_evaluates_pep_tie_plateau_atomically() {
        let mut psms = Vec::new();
        for i in 0..105_u32 {
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(i),
                    mod_peptide_idx: i,
                    peptide_id: PeptideId(i),
                    charge: 2,
                    obs_mz: 500.0,
                    theo_neutral_mass: 998.0,
                    score: 120.0 + f64::from(i),
                    delta_score: 20.0,
                    matched_peaks: 12,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.1,
                peptide_len: 10,
                missed_cleavages: 0,
                n_mods: 0,
                pep: 1e-4 + f64::from(i) * 1e-5,
                q_value: 0.0,
                localizations: Vec::new(),
            });
        }
        // 3 decoys + 1 weak target ALL clamped to `pep == 1.0` with distinct scores!
        // Must NOT set `pep_threshold = 1.0` after processing only the 1st decoy (`1/105 < 1%`)!
        for (k, (sc, dec)) in [(59.0, true), (57.0, true), (55.0, true), (22.0, false)]
            .into_iter()
            .enumerate()
        {
            let id = 500 + k as u32;
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    charge: 2,
                    obs_mz: 500.0,
                    theo_neutral_mass: 998.0,
                    score: sc,
                    delta_score: 5.0,
                    matched_peaks: 6,
                    is_second_peptide: false,
                },
                is_decoy: dec,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.1,
                peptide_len: 10,
                missed_cleavages: 0,
                n_mods: 0,
                pep: 1.0,
                q_value: 1.0,
                localizations: Vec::new(),
            });
        }
        let validated =
            filter_psms_by_fdr_by_precursor_type(&psms, None, 0.01, 40.0, 6.0, 0.0, 0.0);
        assert_eq!(validated.len(), 105);
        assert!(validated.iter().all(|v| v.candidate.pep < 0.01));
    }

    #[test]
    fn stock_fdr_thresholding_normal_evaluates_each_raw_file_independently_mql_4654_4662() {
        // Exact Stock MaxQuant CIL `MQL [4654] IL_005b` (`useFileSpecificThreshold = true`) ->
        // `MQL [4714, 4662, 4663..4666]` (`FdrThresholdingNormal1/2`):
        // Computes `FindReverseHitThresholdValue` and applies `ApplyReverseHitThreshold`
        // independently per `(raw_file_idx, precursor_type)`.
        // File 0's 800 clean `sil0` targets MUST NEVER subsidize File 1's noisy tail above File 1's own 1% FDR!
        let mut psms = Vec::new();
        let mut is_peak = Vec::new();
        let proto = PsmCandidate {
            raw_file_idx: 0,
            rt_min: 15.0,
            precursor_intensity: 1e6,
            hit: RawPsmHit {
                scan_number: ScanNumber(1),
                mod_peptide_idx: 1,
                peptide_id: PeptideId(1),
                score: 95.0,
                delta_score: 25.0,
                matched_peaks: 10,
                theo_neutral_mass: 1200.0,
                obs_mz: 601.0,
                charge: 2,
                is_second_peptide: false,
            },
            is_decoy: false,
            is_contaminant: false,
            is_modified: true,
            mass_error_ppm: 0.2,
            peptide_len: 12,
            missed_cleavages: 0,
            n_mods: 1,
            pep: 0.001,
            q_value: 0.0,
            localizations: Vec::new(),
        };

        // File 0 (like 010304): 800 clean sil0 targets (PEP 0.0001..0.0290) + 1 decoy at PEP 0.0291
        for i in 0..800_u32 {
            psms.push(PsmCandidate {
                raw_file_idx: 0,
                pep: 0.0001 + f64::from(i) * (0.0289 / 799.0),
                hit: RawPsmHit {
                    scan_number: ScanNumber(1 + i),
                    mod_peptide_idx: 1 + i,
                    peptide_id: PeptideId(1 + i),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        psms.push(PsmCandidate {
            raw_file_idx: 0,
            is_decoy: true,
            pep: 0.0291,
            hit: RawPsmHit {
                scan_number: ScanNumber(999),
                mod_peptide_idx: 999,
                peptide_id: PeptideId(999),
                ..proto.hit
            },
            ..proto.clone()
        });
        is_peak.push(false);

        // File 1 (like 058381): 150 clean sil0 targets (PEP 0.0001..0.0230) + 1 decoy at 0.0232 (1/150 = 0.67% <= 1%),
        // followed by 3 decoys at 0.0240..0.0248 (4/150 = 2.67% > 1%) and 20 noisy targets at 0.0255..0.0285!
        for i in 0..150_u32 {
            let id = 2000 + i;
            psms.push(PsmCandidate {
                raw_file_idx: 1,
                pep: 0.0001 + f64::from(i) * (0.0229 / 149.0),
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        psms.push(PsmCandidate {
            raw_file_idx: 1,
            is_decoy: true,
            pep: 0.0232,
            hit: RawPsmHit {
                scan_number: ScanNumber(2500),
                mod_peptide_idx: 2500,
                peptide_id: PeptideId(2500),
                ..proto.hit
            },
            ..proto.clone()
        });
        is_peak.push(false);
        for d in 0..3_u32 {
            let id = 2600 + d;
            psms.push(PsmCandidate {
                raw_file_idx: 1,
                is_decoy: true,
                pep: 0.0240 + f64::from(d) * 0.0004,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }
        for t in 0..20_u32 {
            let id = 2700 + t;
            psms.push(PsmCandidate {
                raw_file_idx: 1,
                is_decoy: false,
                pep: 0.0255 + f64::from(t) * 0.00015,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id),
                    mod_peptide_idx: id,
                    peptide_id: PeptideId(id),
                    ..proto.hit
                },
                ..proto.clone()
            });
            is_peak.push(false);
        }

        let validated =
            filter_psms_by_fdr_by_precursor_type(&psms, Some(&is_peak), 0.01, 40.0, 6.0, 0.0, 0.0);
        let f0_targets = validated
            .iter()
            .filter(|v| v.candidate.raw_file_idx == 0 && !v.candidate.is_decoy)
            .count();
        let f1_targets = validated
            .iter()
            .filter(|v| v.candidate.raw_file_idx == 1 && !v.candidate.is_decoy)
            .count();
        let f1_decoys = validated
            .iter()
            .filter(|v| v.candidate.raw_file_idx == 1 && v.candidate.is_decoy)
            .count();

        assert_eq!(f0_targets, 800, "File 0 must keep all 800 clean targets");
        assert_eq!(
            f1_targets, 150,
            "File 1 must cut at its own 1% FDR (0.0232) and reject the 20 noisy tail targets (0.0255..0.0285), got {f1_targets}"
        );
        assert_eq!(
            f1_decoys, 1,
            "File 1 must retain only the 1 decoy at 0.0232, got {f1_decoys}"
        );
    }
}
