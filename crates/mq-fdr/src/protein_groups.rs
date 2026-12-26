use mq_core::{DatabaseIndex, PeptideId, ProteinArena, ProteinId};
use rustc_hash::FxHashMap;

use crate::fdr::ValidatedPsm;

#[derive(Clone, Debug)]
pub struct ProteinGroupRecord {
    pub id: u32,
    pub protein_ids: Vec<ProteinId>,
    pub majority_protein_ids: Vec<ProteinId>,
    pub peptide_ids: Vec<PeptideId>,
    pub unique_peptide_count: usize,
    pub razor_and_unique_peptide_count: usize,
    pub best_pep: f64,
    pub score: f64,
    pub q_value: f64,
    pub is_decoy: bool,
    pub is_contaminant: bool,
}

#[inline]
fn is_sorted_subset(sub: &[PeptideId], sup: &[PeptideId]) -> bool {
    if sub.len() > sup.len() {
        return false;
    }
    let mut i = 0_usize;
    let mut j = 0_usize;
    while i < sub.len() && j < sup.len() {
        if sub[i] == sup[j] {
            i += 1;
            j += 1;
        } else if sub[i].0 > sup[j].0 {
            j += 1;
        } else {
            return false;
        }
    }
    i == sub.len()
}

/// Greedy Occam's-razor parsimony protein grouping and 1% Protein FDR filter.
pub fn assemble_razor_protein_groups(
    psms: &[ValidatedPsm],
    db: &DatabaseIndex,
    arena: &ProteinArena,
    protein_fdr: f64,
) -> Vec<ProteinGroupRecord> {
    if psms.is_empty() {
        return Vec::new();
    }

    // 1. Best PEP per distinct validated `PeptideId`
    let mut pep_best_pep: FxHashMap<PeptideId, f64> = FxHashMap::default();
    for v in psms {
        let pid = v.candidate.hit.peptide_id;
        let p_val = v.candidate.pep.clamp(1e-15, 1.0);
        pep_best_pep
            .entry(pid)
            .and_modify(|cur| {
                if p_val < *cur {
                    *cur = p_val;
                }
            })
            .or_insert(p_val);
    }

    // 2. Build protein -> sorted distinct validated `PeptideId` list
    let mut prot_peptides: FxHashMap<ProteinId, Vec<PeptideId>> = FxHashMap::default();
    for &pep_id in pep_best_pep.keys() {
        let Some(upep) = db.peptide(pep_id) else {
            continue;
        };
        // If any target protein contains this peptide, attach it to non-decoy proteins;
        // attach to decoy proteins only when the peptide is exclusively decoy.
        let is_decoy_pep = upep.is_decoy(arena);
        for &(prot_id, _) in &upep.protein_occurrences {
            let Some(meta) = arena.protein(prot_id) else {
                continue;
            };
            if !is_decoy_pep && meta.is_decoy {
                continue;
            }
            prot_peptides.entry(prot_id).or_default().push(pep_id);
        }
    }

    if prot_peptides.is_empty() {
        return Vec::new();
    }

    for list in prot_peptides.values_mut() {
        list.sort_unstable_by_key(|p| p.0);
        list.dedup();
    }

    // 3. Merge proteins with identical peptide sets into equivalence classes
    let mut by_pep_set: FxHashMap<Vec<PeptideId>, Vec<ProteinId>> = FxHashMap::default();
    for (prot_id, peps) in &prot_peptides {
        by_pep_set.entry(peps.clone()).or_default().push(*prot_id);
    }

    struct RawGroup {
        peptides: Vec<PeptideId>,
        proteins: Vec<ProteinId>,
        merged_into_superset: bool,
    }

    let mut raw_groups: Vec<RawGroup> = by_pep_set
        .into_iter()
        .map(|(peptides, mut proteins)| {
            proteins.sort_unstable_by_key(|p| p.0);
            RawGroup {
                peptides,
                proteins,
                merged_into_superset: false,
            }
        })
        .collect();

    // Sort descending by peptide count, tie-break by lowest leading ProteinId
    raw_groups.sort_by(|a, b| {
        b.peptides
            .len()
            .cmp(&a.peptides.len())
            .then_with(|| a.proteins[0].0.cmp(&b.proteins[0].0))
    });

    // 4. Merge pure-subset protein groups into the largest superset group (Occam's razor)
    let n_raw = raw_groups.len();
    for sub_idx in 1..n_raw {
        let mut target_sup = None;
        for sup_idx in 0..sub_idx {
            if raw_groups[sup_idx].merged_into_superset {
                continue;
            }
            if is_sorted_subset(&raw_groups[sub_idx].peptides, &raw_groups[sup_idx].peptides) {
                target_sup = Some(sup_idx);
                break;
            }
        }
        if let Some(sup_idx) = target_sup {
            let sub_prots = raw_groups[sub_idx].proteins.clone();
            raw_groups[sup_idx].proteins.extend_from_slice(&sub_prots);
            raw_groups[sub_idx].merged_into_superset = true;
        }
    }

    let surviving: Vec<(Vec<PeptideId>, Vec<ProteinId>)> = raw_groups
        .into_iter()
        .filter(|g| !g.merged_into_superset)
        .map(|g| (g.peptides, g.proteins))
        .collect();

    // 5. Assign each peptide to its unique group or highest-peptide-count Razor group
    let mut pep_to_groups: FxHashMap<PeptideId, Vec<usize>> = FxHashMap::default();
    for (g_idx, (peps, _)) in surviving.iter().enumerate() {
        for &p in peps {
            pep_to_groups.entry(p).or_default().push(g_idx);
        }
    }

    let mut group_unique_counts = vec![0_usize; surviving.len()];
    let mut group_razor_peps: Vec<Vec<PeptideId>> = vec![Vec::new(); surviving.len()];

    for (&pep_id, owners) in &pep_to_groups {
        if owners.len() == 1 {
            let g = owners[0];
            group_unique_counts[g] += 1;
            group_razor_peps[g].push(pep_id);
        } else if !owners.is_empty() {
            // Surviving groups are already ordered descending by total mapped peptide count
            // and ascending by leading ProteinId, so `owners[0]` is the exact Razor winner!
            let winner = owners[0];
            group_razor_peps[winner].push(pep_id);
        }
    }

    // 6. Materialize `ProteinGroupRecord`s with at least 1 razor/unique peptide
    let mut candidates = Vec::new();
    for (g_idx, (all_peps, mut prots)) in surviving.into_iter().enumerate() {
        let mut assigned_peps = std::mem::take(&mut group_razor_peps[g_idx]);
        if assigned_peps.is_empty() {
            continue;
        }
        assigned_peps.sort_unstable_by_key(|p| p.0);

        // Sort member proteins descending by their individual mapped peptide count
        prots.sort_by(|a, b| {
            let ca = prot_peptides.get(a).map_or(0, Vec::len);
            let cb = prot_peptides.get(b).map_or(0, Vec::len);
            cb.cmp(&ca).then_with(|| a.0.cmp(&b.0))
        });
        prots.dedup();

        let lead_count = prot_peptides.get(&prots[0]).map_or(1, Vec::len).max(1);
        let majority_protein_ids: Vec<ProteinId> = prots
            .iter()
            .copied()
            .filter(|p| prot_peptides.get(p).map_or(0, Vec::len) * 2 >= lead_count)
            .collect();

        let mut log10_pep_sum = 0.0_f64;
        for &pid in &assigned_peps {
            let p_pep = pep_best_pep
                .get(&pid)
                .copied()
                .unwrap_or(1.0)
                .clamp(1e-15, 1.0);
            log10_pep_sum += p_pep.log10();
        }
        let best_pep = 10.0_f64.powf(log10_pep_sum.max(-300.0)).clamp(1e-300, 1.0);
        let score = (-10.0 * log10_pep_sum).max(0.0);

        let is_decoy = !majority_protein_ids.is_empty()
            && majority_protein_ids
                .iter()
                .all(|&pid| arena.protein(pid).map(|m| m.is_decoy).unwrap_or(false));
        let is_contaminant = !is_decoy
            && majority_protein_ids.iter().any(|&pid| {
                arena
                    .protein(pid)
                    .map(|m| m.is_contaminant)
                    .unwrap_or(false)
            });

        let _ = all_peps;
        candidates.push(ProteinGroupRecord {
            id: 0,
            protein_ids: prots,
            majority_protein_ids,
            razor_and_unique_peptide_count: assigned_peps.len(),
            unique_peptide_count: group_unique_counts[g_idx],
            peptide_ids: assigned_peps,
            best_pep,
            score,
            q_value: 1.0,
            is_decoy,
            is_contaminant,
        });
    }

    // 7. Target-decoy step-up Protein Group FDR (conservative tie-grouping without target bias: C2)
    candidates.sort_by(|a, b| {
        a.best_pep
            .total_cmp(&b.best_pep)
            .then_with(|| b.score.total_cmp(&a.score))
            .then_with(|| {
                b.razor_and_unique_peptide_count
                    .cmp(&a.razor_and_unique_peptide_count)
            })
            .then_with(|| b.is_decoy.cmp(&a.is_decoy))
    });

    let same_pg_key = |a: &ProteinGroupRecord, b: &ProteinGroupRecord| -> bool {
        (a.best_pep - b.best_pep).abs() <= 1e-15
            && (a.score - b.score).abs() <= 1e-12
            && a.razor_and_unique_peptide_count == b.razor_and_unique_peptide_count
    };

    let m = candidates.len();
    let mut raw_fdr = vec![1.0_f64; m];
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < m {
        let mut g_end = g_start + 1;
        while g_end < m && same_pg_key(&candidates[g_start], &candidates[g_end]) {
            g_end += 1;
        }
        for g in &candidates[g_start..g_end] {
            if g.is_decoy {
                decoys += 1;
            } else {
                targets += 1;
            }
        }
        let gfdr = ((decoys as f64) / (targets.max(1) as f64)).min(1.0);
        for slot in &mut raw_fdr[g_start..g_end] {
            *slot = gfdr;
        }
        g_start = g_end;
    }

    let mut min_q = 1.0_f64;
    for r in (0..m).rev() {
        min_q = min_q.min(raw_fdr[r]);
        candidates[r].q_value = min_q;
    }

    let mut out = Vec::new();
    for mut g in candidates {
        if g.q_value <= protein_fdr {
            g.id = out.len() as u32;
            out.push(g);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pep::PsmCandidate;
    use mq_andromeda::RawPsmHit;
    use mq_core::{DigestAndModParams, ScanNumber};

    #[test]
    fn razor_parsimony_merges_subset_isoform_and_assigns_shared_razor_peptide_to_larger_group() {
        // PROT_A has 3 peptides: PEPALPHAK, PEPTWOK, COMMONPEPK
        // PROT_A_SUB has only 1 peptide: PEPALPHAK (pure subset of PROT_A -> merged into PROT_A group!)
        // PROT_B has 2 peptides: PEPFIVEK, COMMONPEPK -> COMMONPEPK becomes Razor for PROT_A (3 > 2)!
        let fasta = ">sp|P10001|PROTA_HUMAN Main GN=GA\nMPEPALPHAKPEPTWOKCOMMONPEPKA\n\
                     >sp|P10002|PROTASUB_HUMAN Isoform GN=GA\nMPEPALPHAKA\n\
                     >sp|P20001|PROTB_HUMAN Secondary GN=GB\nMPEPFIVEKCOMMONPEPKA\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 6,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let mut psms = Vec::new();
        for (idx, seq_target) in [
            b"PEPALPHAK".as_slice(),
            b"PEPTWOK".as_slice(),
            b"COMMONPEPK".as_slice(),
            b"PEPFIVEK".as_slice(),
        ]
        .into_iter()
        .enumerate()
        {
            let entry_pos = db
                .entries
                .iter()
                .position(|e| db.peptide_sequence(&arena, e.peptide_id) == seq_target)
                .expect("entry");
            let entry = &db.entries[entry_pos];
            psms.push(ValidatedPsm {
                psm_id: idx as u32,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 15.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(idx as u32 + 1),
                        mod_peptide_idx: entry_pos as u32,
                        peptide_id: entry.peptide_id,
                        score: 120.0,
                        delta_score: 40.0,
                        matched_peaks: 10,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 500.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: false,
                    mass_error_ppm: 0.2,
                    peptide_len: seq_target.len() as u16,
                    missed_cleavages: 0,
                    pep: 1e-4,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            });
        }

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(
            groups.len(),
            2,
            "subset isoform must merge, leaving 2 razor groups"
        );
        assert_eq!(groups[0].razor_and_unique_peptide_count, 3);
        assert_eq!(groups[0].protein_ids.len(), 2);
        assert_eq!(groups[1].razor_and_unique_peptide_count, 1);
    }
}
