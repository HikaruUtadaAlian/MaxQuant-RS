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
    assemble_razor_protein_groups_with_site_rescue(
        psms,
        db,
        arena,
        protein_fdr,
        &rustc_hash::FxHashSet::default(),
    )
}

/// Stock MaxQuant `[2062] ApplyFdrs` (`FilterSites` -> `FilterProteins [2036..2039]`):
/// sweeps the per-peptide PEP multiplier `factor` (`prod_j (pep_j * factor)`) to maximize 1%-FDR
/// validated `ProteinGroupRecord`s and rescues any unvalidated group containing a `rescued_site_proteins`
/// protein (`SavedBySite = true` / `"Only identified by site"`).
pub fn assemble_razor_protein_groups_with_site_rescue(
    psms: &[ValidatedPsm],
    db: &DatabaseIndex,
    arena: &ProteinArena,
    protein_fdr: f64,
    rescued_site_proteins: &rustc_hash::FxHashSet<ProteinId>,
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
            // Stock `MsLib [2028] ProtAssembly::Init`: `-Length` ascending followed by
            // `ArrayUtils.Revert` orders equal-peptide-count proteins by shorter sequence length
            // first (`len_a.cmp(&len_b)`), breaking equal-length ties descending by accession.
            proteins.sort_by(|a, b| {
                let ma = arena.protein(*a);
                let mb = arena.protein(*b);
                let len_a = ma.map_or(u32::MAX, |m| m.len);
                let len_b = mb.map_or(u32::MAX, |m| m.len);
                let acc_a = ma.map_or("", |m| m.accession.as_str());
                let acc_b = mb.map_or("", |m| m.accession.as_str());
                len_a
                    .cmp(&len_b)
                    .then_with(|| acc_b.cmp(acc_a))
                    .then_with(|| b.0.cmp(&a.0))
            });
            RawGroup {
                peptides,
                proteins,
                merged_into_superset: false,
            }
        })
        .collect();

    // Sort descending by peptide count, tie-break descending by leading protein accession
    raw_groups.sort_by(|a, b| {
        let acc_a = arena
            .protein(a.proteins[0])
            .map_or("", |m| m.accession.as_str());
        let acc_b = arena
            .protein(b.proteins[0])
            .map_or("", |m| m.accession.as_str());
        b.peptides
            .len()
            .cmp(&a.peptides.len())
            .then_with(|| acc_b.cmp(acc_a))
            .then_with(|| b.proteins[0].0.cmp(&a.proteins[0].0))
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

    // 5. Assign each peptide to its unique group or Razor group matching Stock MaxQuant CIL
    // `MsLib [2044] ProtAssembly::CorrectRazors` + `[2012] ProtAssembly::GetScore`:
    // Maximize total mapped peptide count first, then break equal-count ties by highest
    // pre-Razor group score (`sum_{p in all_peps} -10 * log10(best_pep(p))`).
    let pre_razor_scores: Vec<f64> = surviving
        .iter()
        .map(|(peps, _)| {
            peps.iter()
                .map(|p| {
                    let pep = pep_best_pep
                        .get(p)
                        .copied()
                        .unwrap_or(1.0)
                        .clamp(1e-15, 1.0);
                    -10.0 * pep.log10()
                })
                .sum()
        })
        .collect();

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
            let winner = owners
                .iter()
                .copied()
                .max_by(|&ga, &gb| {
                    surviving[ga]
                        .0
                        .len()
                        .cmp(&surviving[gb].0.len())
                        .then_with(|| pre_razor_scores[ga].total_cmp(&pre_razor_scores[gb]))
                        .then_with(|| gb.cmp(&ga))
                })
                .unwrap_or(owners[0]);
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

        // Sort member proteins descending by their individual mapped peptide count, then
        // shorter sequence length first, then descending accession (`MsLib [2028] ProtAssembly::Init`).
        prots.sort_by(|a, b| {
            let ca = prot_peptides.get(a).map_or(0, Vec::len);
            let cb = prot_peptides.get(b).map_or(0, Vec::len);
            let ma = arena.protein(*a);
            let mb = arena.protein(*b);
            let len_a = ma.map_or(u32::MAX, |m| m.len);
            let len_b = mb.map_or(u32::MAX, |m| m.len);
            let acc_a = ma.map_or("", |m| m.accession.as_str());
            let acc_b = mb.map_or("", |m| m.accession.as_str());
            cb.cmp(&ca)
                .then_with(|| len_a.cmp(&len_b))
                .then_with(|| acc_b.cmp(acc_a))
                .then_with(|| b.0.cmp(&a.0))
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

    // 7. Stock MaxQuant CIL `[2036..2039] ProtAssembly::FilterProteins / GetValids`:
    // Sweep per-peptide penalty multiplier `factor` in `[0.0001, 10000.0)` (`pg_score = prod_j (pep_j * factor)`,
    // i.e., `log10(pg_score) = log10_pep_sum + k * log10(factor)`) to maximize the count of validated
    // protein groups at `decoys / targets <= protein_fdr`, then retain any unvalidated target group
    // owning a surviving 1%-Site-FDR site (`rescued_site_proteins`, `[2036] SavedBySite = true`).
    let m = candidates.len();
    if m == 0 {
        return Vec::new();
    }

    let base_log10: Vec<f64> = candidates.iter().map(|g| -0.1 * g.score).collect();

    let eval_factor_count = |log10_f: f64, order: &mut [usize]| -> usize {
        order.sort_by(|&a, &b| {
            let sa =
                base_log10[a] + (candidates[a].razor_and_unique_peptide_count as f64) * log10_f;
            let sb =
                base_log10[b] + (candidates[b].razor_and_unique_peptide_count as f64) * log10_f;
            sa.total_cmp(&sb)
                .then_with(|| candidates[b].score.total_cmp(&candidates[a].score))
                .then_with(|| {
                    candidates[b]
                        .razor_and_unique_peptide_count
                        .cmp(&candidates[a].razor_and_unique_peptide_count)
                })
                .then_with(|| candidates[b].is_decoy.cmp(&candidates[a].is_decoy))
        });
        let mut tgt = 0_usize;
        let mut dec = 0_usize;
        let mut best_prefix = 0_usize;
        let mut gs = 0_usize;
        while gs < m {
            let mut ge = gs + 1;
            let s0 = base_log10[order[gs]]
                + (candidates[order[gs]].razor_and_unique_peptide_count as f64) * log10_f;
            while ge < m {
                let s1 = base_log10[order[ge]]
                    + (candidates[order[ge]].razor_and_unique_peptide_count as f64) * log10_f;
                if (s0 - s1).abs() <= 1e-12
                    && candidates[order[gs]].razor_and_unique_peptide_count
                        == candidates[order[ge]].razor_and_unique_peptide_count
                {
                    ge += 1;
                } else {
                    break;
                }
            }
            for &idx in &order[gs..ge] {
                if candidates[idx].is_decoy {
                    dec += 1;
                } else {
                    tgt += 1;
                }
            }
            if tgt > 0 && ((dec as f64) / (tgt as f64)) <= protein_fdr {
                best_prefix = ge;
            }
            gs = ge;
        }
        best_prefix
    };

    let mut work_order: Vec<usize> = (0..m).collect();
    let mut best_log10_f = 0.0_f64;
    let mut best_count = eval_factor_count(0.0, &mut work_order);

    if protein_fdr < 1.0 && m >= 2 {
        let mut factor = 0.0001_f64;
        while factor < 10_000.0 {
            let lf = factor.log10();
            let cnt = eval_factor_count(lf, &mut work_order);
            if cnt > best_count || (cnt == best_count && lf.abs() < best_log10_f.abs()) {
                best_count = cnt;
                best_log10_f = lf;
            }
            factor *= 1.02;
        }
    }

    let _ = eval_factor_count(best_log10_f, &mut work_order);
    let ordered_candidates: Vec<ProteinGroupRecord> = work_order
        .into_iter()
        .map(|idx| candidates[idx].clone())
        .collect();
    candidates = ordered_candidates;

    let eff_log10 = |g: &ProteinGroupRecord| -> f64 {
        (-0.1 * g.score) + (g.razor_and_unique_peptide_count as f64) * best_log10_f
    };

    let mut raw_fdr = vec![1.0_f64; m];
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < m {
        let mut g_end = g_start + 1;
        let s0 = eff_log10(&candidates[g_start]);
        while g_end < m
            && (s0 - eff_log10(&candidates[g_end])).abs() <= 1e-12
            && candidates[g_start].razor_and_unique_peptide_count
                == candidates[g_end].razor_and_unique_peptide_count
        {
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
        let rescued_by_site = !g.is_decoy
            && !rescued_site_proteins.is_empty()
            && g.protein_ids
                .iter()
                .any(|pid| rescued_site_proteins.contains(pid));
        if g.q_value <= protein_fdr || rescued_by_site {
            g.best_pep = 10.0_f64
                .powf(eff_log10(&g).clamp(-300.0, 0.0))
                .clamp(1e-300, 1.0);
            g.id = out.len() as u32;
            out.push(g);
        }
    }
    out
}

/// Filters `ValidatedPsm`s down to those mapping to at least one protein in a surviving
/// `1%`-FDR `ProteinGroupRecord` (matching Stock MaxQuant's `ProteinGroup -> Evidence/MSMS`
/// cascade) and re-assigns dense `0..N` `psm_id`s.
pub fn filter_psms_by_protein_groups(
    psms: Vec<ValidatedPsm>,
    protein_groups: &[ProteinGroupRecord],
    db: &DatabaseIndex,
    arena: &ProteinArena,
) -> Vec<ValidatedPsm> {
    if protein_groups.is_empty() || psms.is_empty() {
        return psms;
    }
    let mut valid_prots: rustc_hash::FxHashSet<ProteinId> = rustc_hash::FxHashSet::default();
    for pg in protein_groups {
        for &pid in &pg.protein_ids {
            valid_prots.insert(pid);
        }
    }
    let mut out = Vec::with_capacity(psms.len());
    for mut v in psms {
        let keep = db.peptide(v.candidate.hit.peptide_id).is_some_and(|upep| {
            upep.protein_occurrences.iter().any(|&(pid, _)| {
                valid_prots.contains(&pid)
                    && arena
                        .protein(pid)
                        .is_some_and(|m| m.is_decoy == v.candidate.is_decoy)
            })
        });
        if keep {
            v.psm_id = out.len() as u32;
            out.push(v);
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
                    n_mods: 0,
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

    #[test]
    fn apply_fdrs_rescues_only_identified_by_site_groups_and_optimizes_razor_pep_factor() {
        // Verifies TWO Stock MaxQuant CIL `[2036..2039, 2062]` `FilterProteins` invariants:
        // 1. Factor optimization (`[2038]`: `score = prod_j (pep_j * factor)`, `factor` in `0.0001..10000`):
        //    Suppose 1-peptide Decoy PG has `pep = [0.005]` (`prod = 0.005` at `factor = 1.0`),
        //    while 2-peptide Target PG_MULTI has `pep = [0.030, 0.030]` (`prod = 0.0009` at `factor = 1.0`,
        //    Wait: if 1-peptide Decoy PG has `pep = [0.0008]` and 2-peptide Target PG_MULTI has `pep = [0.025, 0.025]`:
        //    at hardcoded `factor = 1.0`, `0.025 * 0.025 = 0.000625 < 0.0008`, wait — what if 2-peptide Target
        //    has `pep = [0.035, 0.035]`: at `factor = 1.0`, `0.001225 > 0.0008` (Decoy beats Target!),
        //    WHEREAS at `factor = 0.1`, Target `0.0035 * 0.0035 = 1.225e-5 < Decoy 8.0e-5` (Target beats Decoy!!)!
        // 2. Site rescue (`[2036] SavedBySite = true`):
        //    1-peptide Target PG_SITE (`pep = [0.028]`) sits behind the Decoy PG (`D/T = 50% > 1%`),
        //    so it fails 1% Protein FDR, EXCEPT its protein owns a validated 1%-Site-FDR site in
        //    `rescued_site_proteins` -> MUST be retained! Meanwhile 1-peptide Target PG_NOSITE (`pep = [0.029]`)
        //    has NO rescued site -> MUST be discarded!
        let fasta = "\
>sp|P10001|MULTI_HUMAN Two-peptide target\n\
MPEPALPHAKAVEPTWOKR\n\
>sp|P20001|SITE_HUMAN Single-peptide only-identified-by-site target\n\
MASTGGKVPRR\n\
>sp|P30001|NOSITE_HUMAN Single-peptide unvalidated orphan without site\n\
MAQLATKVGRR\n\
>sp|P40001|DECSEED_HUMAN Decoy seed\n\
MAGLGKVGAKRR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 6,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let find_tgt = |seq: &[u8]| -> usize {
            db.entries
                .iter()
                .position(|e| {
                    !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                        && db.peptide_sequence(&arena, e.peptide_id) == seq
                })
                .expect("tgt entry")
        };
        let dec_idx = db
            .entries
            .iter()
            .position(|e| db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .expect("dec entry");

        let mk = |id: u32, e_idx: usize, pep: f64, is_decoy: bool| -> ValidatedPsm {
            let entry = &db.entries[e_idx];
            ValidatedPsm {
                psm_id: id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 10.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(100 + id),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score: 90.0,
                        delta_score: 20.0,
                        matched_peaks: 9,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 500.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy,
                    is_contaminant: false,
                    is_modified: false,
                    mass_error_ppm: 0.1,
                    peptide_len: 9,
                    missed_cleavages: 0,
                    n_mods: 0,
                    pep,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            }
        };

        let psms = vec![
            mk(0, find_tgt(b"PEPALPHAK"), 0.035, false),
            mk(1, find_tgt(b"AVEPTWOK"), 0.035, false),
            mk(2, dec_idx, 0.0008, true),
            mk(3, find_tgt(b"ASTGGKVPR"), 0.028, false),
            mk(4, find_tgt(b"AQLATKVGR"), 0.029, false),
        ];

        let site_prot_id = db
            .peptide(db.entries[find_tgt(b"ASTGGKVPR")].peptide_id)
            .unwrap()
            .protein_occurrences[0]
            .0;
        let nosite_prot_id = db
            .peptide(db.entries[find_tgt(b"AQLATKVGR")].peptide_id)
            .unwrap()
            .protein_occurrences[0]
            .0;
        let multi_prot_id = db
            .peptide(db.entries[find_tgt(b"PEPALPHAK")].peptide_id)
            .unwrap()
            .protein_occurrences[0]
            .0;

        let mut rescued = rustc_hash::FxHashSet::default();
        rescued.insert(site_prot_id);

        let groups =
            assemble_razor_protein_groups_with_site_rescue(&psms, &db, &arena, 0.01, &rescued);
        let kept_prots: rustc_hash::FxHashSet<ProteinId> = groups
            .iter()
            .flat_map(|g| g.protein_ids.iter().copied())
            .collect();

        assert!(
            kept_prots.contains(&multi_prot_id),
            "Stock [2038] factor < 1 optimization must rank 2-peptide MULTI_HUMAN (0.035^2 * f^2) ahead of 1-peptide decoy (0.0008 * f)"
        );
        assert!(
            kept_prots.contains(&site_prot_id),
            "Stock [2036] SavedBySite must rescue SITE_HUMAN owning a 1%-FDR site"
        );
        assert!(
            !kept_prots.contains(&nosite_prot_id),
            "unvalidated NOSITE_HUMAN without a 1%-FDR site must still be filtered out"
        );
    }

    #[test]
    fn equal_peptide_count_protein_group_tie_breaks_descending_by_accession_stock_2028() {
        // Reproduces Stock MaxQuant CIL `MsLib [2028] ProtAssembly::Init` (`IL_0370..03c0`):
        // `ArrayUtils.Order(peptideCountsAll)` + `ArrayUtils.Revert(order)` orders equal-peptide-count
        // proteins in DESCENDING alphabetical accession order (e.g. `Q99880;P62807;O60814` on PXD051809),
        // while proteins with strictly fewer peptides (subset `P57053`) still come after!
        let fasta = "\
>sp|O60814|H2B1K_HUMAN Histone H2B type 1-K\n\
MPEPAKSAPAPKKGSKKAVTKAQKK\n\
>sp|P62807|H2B1C_HUMAN Histone H2B type 1-C\n\
MPEPAKSAPAPKKGSKKAVTKAQKK\n\
>sp|Q99880|H2B1L_HUMAN Histone H2B type 1-L\n\
MPEPAKSAPAPKKGSKKAVTKAQKK\n\
>sp|P57053|H2BFS_HUMAN Histone H2B subset\n\
MSAPAPKK\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 6,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let mut psms = Vec::new();
        for (idx, seq) in [b"SAPAPKK".as_slice(), b"AVTKAQK".as_slice()]
            .into_iter()
            .enumerate()
        {
            let e_idx = db
                .entries
                .iter()
                .position(|e| {
                    !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                        && db.peptide_sequence(&arena, e.peptide_id) == seq
                })
                .expect("peptide entry");
            let entry = &db.entries[e_idx];
            psms.push(ValidatedPsm {
                psm_id: idx as u32,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 12.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(idx as u32 + 1),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score: 120.0,
                        delta_score: 30.0,
                        matched_peaks: 10,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 450.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: false,
                    mass_error_ppm: 0.1,
                    peptide_len: seq.len() as u16,
                    missed_cleavages: 1,
                    n_mods: 0,
                    pep: 1e-5,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            });
        }

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(groups.len(), 1);
        let accs: Vec<&str> = groups[0]
            .protein_ids
            .iter()
            .map(|&pid| arena.protein(pid).unwrap().accession.as_str())
            .collect();
        assert_eq!(
            accs,
            vec!["Q99880", "P62807", "O60814", "P57053"],
            "Stock [2028] Order+Revert must sort equal-count proteins descending by accession ahead of lower-count subsets"
        );
    }

    #[test]
    fn razor_assignment_breaks_equal_peptide_count_tie_by_highest_group_score_stock_2044() {
        // Reproduces Stock MaxQuant CIL `MsLib [2044] ProtAssembly::CorrectRazors` (`IL_0098..00d7`):
        // When two distinct protein groups share a peptide (`VTIAQGGVLPK`) and have equal total mapped
        // peptide counts (2 each), Stock assigns the shared peptide as Razor to the group with the
        // strictly HIGHER pre-Razor `ProtAssembly::GetScore` (`Q6FI13` over `Q99878` on PXD029508),
        // NOT by descending accession!
        let fasta = "\
>sp|A00001|HIGHSCORE_HUMAN High-scoring equal-count group\n\
MRVTIAQGGVLPKAGLQFPVGR\n\
>sp|Z99999|LOWSCORE_HUMAN Low-scoring equal-count group with higher accession\n\
MRVTIAQGGVLPKNDELNELLGR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let make_psm = |psm_id: u32, seq: &[u8], pep: f64, score: f64| -> ValidatedPsm {
            let e_idx = db
                .entries
                .iter()
                .position(|e| {
                    !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                        && db.peptide_sequence(&arena, e.peptide_id) == seq
                })
                .expect("peptide entry");
            let entry = &db.entries[e_idx];
            ValidatedPsm {
                psm_id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 20.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(psm_id + 1),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score,
                        delta_score: 40.0,
                        matched_peaks: 12,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 500.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: false,
                    mass_error_ppm: 0.1,
                    peptide_len: seq.len() as u16,
                    missed_cleavages: 0,
                    n_mods: 0,
                    pep,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            }
        };

        let shared_pep_id = db
            .entries
            .iter()
            .find(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"VTIAQGGVLPK"
            })
            .expect("shared")
            .peptide_id;

        let psms = vec![
            make_psm(0, b"VTIAQGGVLPK", 1e-8, 120.0),
            make_psm(1, b"AGLQFPVGR", 1e-12, 180.0), // A00001 gets much higher pre-Razor score
            make_psm(2, b"NDELNELLGR", 1e-2, 50.0),  // Z99999 gets lower pre-Razor score
        ];
        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(groups.len(), 2);

        let g_high = groups
            .iter()
            .find(|g| arena.protein(g.protein_ids[0]).unwrap().accession == "A00001")
            .expect("A00001 group");
        let g_low = groups
            .iter()
            .find(|g| arena.protein(g.protein_ids[0]).unwrap().accession == "Z99999")
            .expect("Z99999 group");

        assert!(
            g_high.peptide_ids.contains(&shared_pep_id),
            "Stock [2044] CorrectRazors must assign shared peptide to A00001 (higher pre-Razor score), not Z99999"
        );
        assert!(
            !g_low.peptide_ids.contains(&shared_pep_id),
            "Z99999 (lower pre-Razor score) must not own the shared Razor peptide"
        );
    }

    #[test]
    fn equal_peptide_count_protein_group_tiebreaks_shorter_sequence_first_stock_2028() {
        // Exact Stock MaxQuant `MsLib [2028] ProtAssembly::Init`:
        // Equal-peptide-count proteins in a group sort by `-Length` ascending followed by
        // `ArrayUtils.Revert`, placing the SHORTER protein first (`P61326` len 146 before `Q96A72`
        // len 148 in PXD036307), and breaking equal-length ties descending by accession.
        let fasta = "\
>sp|P61326|MAGOH_HUMAN Shorter protein (len 21)\n\
MVTIAQGGVLPKAAAAAAAAA\n\
>sp|Q96A72|MAGOHB_HUMAN Longer protein with higher accession (len 32)\n\
MVTIAQGGVLPKBBBBBBBBBBBBBBBBBBBB\n\
>sp|A11111|EQ_LOW Equal-length lower accession (len 21)\n\
MVTIAQGGVLPKCCCCCCCCC\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let e_idx = db
            .entries
            .iter()
            .position(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"VTIAQGGVLPK"
            })
            .expect("shared peptide");
        let entry = &db.entries[e_idx];
        let psm = ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(1),
                    mod_peptide_idx: e_idx as u32,
                    peptide_id: entry.peptide_id,
                    score: 140.0,
                    delta_score: 50.0,
                    matched_peaks: 14,
                    theo_neutral_mass: entry.neutral_mass,
                    obs_mz: 500.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.1,
                peptide_len: 11,
                missed_cleavages: 0,
                n_mods: 0,
                pep: 1e-8,
                q_value: 0.0,
                localizations: Vec::new(),
            },
        };

        let groups = assemble_razor_protein_groups(&[psm], &db, &arena, 0.01);
        assert_eq!(groups.len(), 1);
        let ordered_accs: Vec<&str> = groups[0]
            .protein_ids
            .iter()
            .map(|&pid| arena.protein(pid).unwrap().accession.as_str())
            .collect();
        assert_eq!(
            ordered_accs,
            vec!["P61326", "A11111", "Q96A72"],
            "Stock [2028] must order equal-peptide-count proteins by seq_len ASC, then accession DESC"
        );
    }
}
