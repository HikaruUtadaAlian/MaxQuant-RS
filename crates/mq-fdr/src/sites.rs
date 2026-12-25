use mq_core::{DatabaseIndex, ModId, ModificationDef, ProteinArena, ProteinId, ScanNumber};
use rustc_hash::FxHashMap;

use crate::fdr::ValidatedPsm;
use crate::protein_groups::ProteinGroupRecord;

#[derive(Clone, Debug)]
pub struct ModificationSiteRow {
    pub site_id: u32,
    pub mod_id: ModId,
    pub mod_name: String,
    pub leading_protein: ProteinId,
    pub leading_position_1based: u32,
    pub proteins: Vec<ProteinId>,
    pub positions_1based: Vec<u32>,
    pub amino_acid: char,
    pub sequence_windows_31: Vec<String>,
    pub best_probabilities_seq: String,
    pub localization_prob: f64,
    pub score_diff: f64,
    pub best_localization_score: f64,
    pub pep: f64,
    pub score: f64,
    pub delta_score: f64,
    pub best_mass_error_ppm: f64,
    pub best_charge: u8,
    pub best_psm_scan: ScanNumber,
    pub best_psm_raw_idx: usize,
    pub best_psm_idx: usize,
    pub supporting_psm_indices: Vec<usize>,
    pub multiplicity_psm_indices: [Vec<usize>; 3],
    pub q_value: f64,
    pub is_decoy: bool,
    pub is_contaminant: bool,
}

impl ModificationSiteRow {
    #[inline]
    pub fn is_class_i(&self) -> bool {
        self.localization_prob >= 0.75
    }
}

/// Clusters localized PTM PSMs onto leading/paralog protein coordinates, generates
/// 31-mer `Sequence window` strings, and filters at `site_fdr` (default `0.01`).
pub fn build_modification_site_table(
    psms: &[ValidatedPsm],
    protein_groups: &[ProteinGroupRecord],
    db: &DatabaseIndex,
    arena: &ProteinArena,
    mod_def: &ModificationDef,
    site_fdr: f64,
) -> Vec<ModificationSiteRow> {
    if psms.is_empty() || mod_def.is_nterm_mod() || mod_def.is_cterm_mod() {
        return Vec::new();
    }

    // Rank proteins by their ProteinGroup rank so site attribution matches Razor ProteinGroups
    let mut prot_priority: FxHashMap<ProteinId, (usize, usize)> = FxHashMap::default();
    for (g_rank, pg) in protein_groups.iter().enumerate() {
        for (m_rank, &pid) in pg.protein_ids.iter().enumerate() {
            prot_priority.entry(pid).or_insert((g_rank, m_rank));
        }
    }

    let mut site_map: FxHashMap<(ProteinId, u32), usize> = FxHashMap::default();
    let mut rows: Vec<ModificationSiteRow> = Vec::new();

    for (psm_idx, vpsm) in psms.iter().enumerate() {
        let cand = &vpsm.candidate;
        let Some(entry) = db.entries.get(cand.hit.mod_peptide_idx as usize) else {
            continue;
        };
        let k_copies = db
            .entry_mods(entry)
            .iter()
            .filter(|m| m.mod_id == mod_def.id && m.pos < 254)
            .count();
        if k_copies == 0 {
            continue;
        }

        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        let seq = upep.sequence(arena);
        if seq.is_empty() {
            continue;
        }

        // Determine winning localized residue offset(s) for the `k_copies` of `mod_def`
        let mut winning_sites: Vec<(usize, f64, f64, String, f64)> = Vec::with_capacity(k_copies);
        if let Some(loc) = cand.localizations.iter().find(|l| l.mod_id == mod_def.id) {
            let mut ranked = loc.site_probs.clone();
            ranked.sort_by(|a, b| {
                b.prob
                    .total_cmp(&a.prob)
                    .then_with(|| b.score_diff.total_cmp(&a.score_diff))
                    .then_with(|| a.residue_offset.cmp(&b.residue_offset))
            });
            for sp in ranked.into_iter().take(k_copies) {
                if sp.prob > 0.0 && sp.residue_offset < seq.len() {
                    winning_sites.push((
                        sp.residue_offset,
                        sp.prob,
                        sp.score_diff,
                        loc.probabilities_seq.clone(),
                        loc.best_localization_score,
                    ));
                }
            }
        } else {
            // Fallback when localization wasn't precomputed: use placed residue offset(s)
            for m in db.entry_mods(entry) {
                if m.mod_id == mod_def.id && (m.pos as usize) < seq.len() {
                    winning_sites.push((
                        m.pos as usize,
                        1.0,
                        cand.hit.score,
                        String::from_utf8_lossy(seq).into_owned(),
                        cand.hit.score,
                    ));
                }
            }
        }

        if winning_sites.is_empty() {
            continue;
        }

        // Filter protein occurrences matching target vs decoy status of this PSM
        let mut occs: Vec<(ProteinId, u32)> = upep
            .protein_occurrences
            .iter()
            .copied()
            .filter(|&(pid, _)| {
                arena
                    .protein(pid)
                    .map(|meta| meta.is_decoy == cand.is_decoy)
                    .unwrap_or(false)
            })
            .collect();
        if occs.is_empty() {
            continue;
        }

        occs.sort_by(|a, b| {
            let pa = prot_priority
                .get(&a.0)
                .copied()
                .unwrap_or((usize::MAX, a.0 .0 as usize));
            let pb = prot_priority
                .get(&b.0)
                .copied()
                .unwrap_or((usize::MAX, b.0 .0 as usize));
            pa.cmp(&pb).then_with(|| a.1.cmp(&b.1))
        });

        let (lead_prot, lead_pep_start) = occs[0];
        let mult_bucket = k_copies.clamp(1, 3) - 1;

        for (res_offset, prob, score_diff, prob_seq, loc_score) in winning_sites {
            let aa_char = seq[res_offset] as char;
            let lead_pos_1based = lead_pep_start + (res_offset as u32) + 1;
            let key = (lead_prot, lead_pos_1based);

            if let Some(&row_idx) = site_map.get(&key) {
                let row = &mut rows[row_idx];
                if !row.supporting_psm_indices.contains(&psm_idx) {
                    row.supporting_psm_indices.push(psm_idx);
                }
                if !row.multiplicity_psm_indices[mult_bucket].contains(&psm_idx) {
                    row.multiplicity_psm_indices[mult_bucket].push(psm_idx);
                }
                // Merge any newly observed paralog coordinates
                for &(pid, pep_start) in &occs {
                    let pos_1based = pep_start + (res_offset as u32) + 1;
                    let already = row
                        .proteins
                        .iter()
                        .zip(row.positions_1based.iter())
                        .any(|(&ep, &epos)| ep == pid && epos == pos_1based);
                    if !already {
                        let win_bytes = arena.sequence_window_31(pid, (pos_1based - 1) as usize);
                        row.proteins.push(pid);
                        row.positions_1based.push(pos_1based);
                        row.sequence_windows_31
                            .push(String::from_utf8_lossy(&win_bytes).into_owned());
                    }
                }
                if prob > row.localization_prob
                    || (prob == row.localization_prob && cand.hit.score > row.score)
                {
                    row.localization_prob = prob;
                    row.score_diff = score_diff;
                    row.best_probabilities_seq = prob_seq;
                    row.best_localization_score = loc_score;
                    row.best_psm_scan = cand.hit.scan_number;
                    row.best_psm_raw_idx = cand.raw_file_idx;
                    row.best_psm_idx = psm_idx;
                }
                if cand.pep < row.pep {
                    row.pep = cand.pep;
                }
                if cand.hit.score > row.score {
                    row.score = cand.hit.score;
                    row.delta_score = cand.hit.delta_score;
                    row.best_mass_error_ppm = cand.mass_error_ppm;
                    row.best_charge = cand.hit.charge;
                }
            } else {
                let mut proteins = Vec::with_capacity(occs.len());
                let mut positions_1based = Vec::with_capacity(occs.len());
                let mut sequence_windows_31 = Vec::with_capacity(occs.len());

                for &(pid, pep_start) in &occs {
                    let pos_1based = pep_start + (res_offset as u32) + 1;
                    let already = proteins
                        .iter()
                        .zip(positions_1based.iter())
                        .any(|(&ep, &epos)| ep == pid && epos == pos_1based);
                    if !already {
                        let win_bytes = arena.sequence_window_31(pid, (pos_1based - 1) as usize);
                        proteins.push(pid);
                        positions_1based.push(pos_1based);
                        sequence_windows_31.push(String::from_utf8_lossy(&win_bytes).into_owned());
                    }
                }

                let is_decoy = arena
                    .protein(lead_prot)
                    .map(|m| m.is_decoy)
                    .unwrap_or(cand.is_decoy);
                let is_contaminant = !is_decoy
                    && proteins.iter().all(|&pid| {
                        arena
                            .protein(pid)
                            .map(|m| m.is_contaminant)
                            .unwrap_or(false)
                    });

                let mut mult = [Vec::new(), Vec::new(), Vec::new()];
                mult[mult_bucket].push(psm_idx);

                let row_idx = rows.len();
                site_map.insert(key, row_idx);
                rows.push(ModificationSiteRow {
                    site_id: 0,
                    mod_id: mod_def.id,
                    mod_name: mod_def.title.clone(),
                    leading_protein: lead_prot,
                    leading_position_1based: lead_pos_1based,
                    proteins,
                    positions_1based,
                    amino_acid: aa_char,
                    sequence_windows_31,
                    best_probabilities_seq: prob_seq,
                    localization_prob: prob,
                    score_diff,
                    best_localization_score: loc_score,
                    pep: cand.pep,
                    score: cand.hit.score,
                    delta_score: cand.hit.delta_score,
                    best_mass_error_ppm: cand.mass_error_ppm,
                    best_charge: cand.hit.charge,
                    best_psm_scan: cand.hit.scan_number,
                    best_psm_raw_idx: cand.raw_file_idx,
                    best_psm_idx: psm_idx,
                    supporting_psm_indices: vec![psm_idx],
                    multiplicity_psm_indices: mult,
                    q_value: 1.0,
                    is_decoy,
                    is_contaminant,
                });
            }
        }
    }

    if rows.is_empty() {
        return Vec::new();
    }

    // Rank sites descending by Andromeda score (tie-break ascending PEP, descending loc prob)
    rows.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| a.pep.total_cmp(&b.pep))
            .then_with(|| b.localization_prob.total_cmp(&a.localization_prob))
            .then_with(|| a.is_decoy.cmp(&b.is_decoy))
    });

    let m = rows.len();
    let mut raw_fdr = Vec::with_capacity(m);
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    for r in &rows {
        if r.is_decoy {
            decoys += 1;
        } else if !r.is_contaminant {
            targets += 1;
        }
        raw_fdr.push(((decoys as f64) / (targets.max(1) as f64)).min(1.0));
    }

    let mut min_q = 1.0_f64;
    for idx in (0..m).rev() {
        min_q = min_q.min(raw_fdr[idx]);
        rows[idx].q_value = min_q;
    }

    let mut out = Vec::new();
    for mut r in rows {
        if r.q_value <= site_fdr {
            r.site_id = out.len() as u32;
            out.push(r);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pep::PsmCandidate;
    use crate::protein_groups::assemble_razor_protein_groups;
    use mq_andromeda::{LocalizationResult, RawPsmHit, SiteLocalization};
    use mq_core::{DigestAndModParams, ModificationRegistry};

    #[test]
    fn site_table_propagates_paralog_coordinates_31mer_windows_and_class_i_flag() {
        let fasta = ">sp|P30001|H31_HUMAN Histone H3.1 GN=H3C1\nMARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHR\n\
                     >sp|P30002|H32_HUMAN Histone H3.2 GN=H3C2\nMARTKQTARKSTGGKAPRKQLATKAARKSAPSTGGVKKPHR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 6,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        // Shared peptide KSTGGKAPR (starts at 0-based index 9 in both H3.1 and H3.2 -> first K is 1-based pos 10, second K is pos 15)
        let entry_pos = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"KSTGGKAPR" && e.mod_len == 1
            })
            .expect("1-Kac KSTGGKAPR");
        let entry = &db.entries[entry_pos];

        let psms = vec![ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 18.0,
                precursor_intensity: 2.5e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(42),
                    mod_peptide_idx: entry_pos as u32,
                    peptide_id: entry.peptide_id,
                    score: 145.0,
                    delta_score: 52.0,
                    matched_peaks: 12,
                    theo_neutral_mass: entry.neutral_mass,
                    obs_mz: 486.78,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.3,
                peptide_len: 9,
                missed_cleavages: 1,
                pep: 1e-6,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "K(0.012)STGGK(0.988)APR".to_string(),
                    site_probs: vec![
                        SiteLocalization {
                            residue_offset: 0,
                            prob: 0.012,
                            score_diff: -19.2,
                        },
                        SiteLocalization {
                            residue_offset: 5,
                            prob: 0.988,
                            score_diff: 19.2,
                        },
                    ],
                    best_localization_score: 145.0,
                }],
            },
        }];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        let sites = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);

        // Must emit ONLY the localized K15 site (offset 5, 1-based position 15), NOT a phantom K10 site!
        assert_eq!(sites.len(), 1);
        let s = &sites[0];
        assert_eq!(s.leading_position_1based, 15);
        assert_eq!(s.amino_acid, 'K');
        assert!(s.is_class_i());
        assert_eq!(
            s.proteins.len(),
            2,
            "must propagate to both H3.1 and H3.2 paralogs"
        );
        assert_eq!(s.positions_1based, vec![15, 15]);
        assert_eq!(s.sequence_windows_31.len(), 2);
        assert_eq!(s.sequence_windows_31[0].len(), 31);
        assert_eq!(s.sequence_windows_31[0].as_bytes()[15], b'K');
        assert_eq!(s.multiplicity_psm_indices[0], vec![0]);
    }
}
