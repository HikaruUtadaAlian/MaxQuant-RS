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

        // Determine winning localized residue offset(s) for `k_copies` of `mod_def`,
        // plus any tied ambiguous residue reaching `prob >= 0.5` (e.g. adjacent KK 0.5 / 0.5 ties)
        let mut winning_sites: Vec<(usize, f64, f64, String, f64)> =
            Vec::with_capacity(k_copies + 1);
        if let Some(loc) = cand.localizations.iter().find(|l| l.mod_id == mod_def.id) {
            let mut ranked = loc.site_probs.clone();
            ranked.sort_by(|a, b| {
                b.prob
                    .total_cmp(&a.prob)
                    .then_with(|| b.score_diff.total_cmp(&a.score_diff))
                    .then_with(|| a.residue_offset.cmp(&b.residue_offset))
            });
            for (rank_i, sp) in ranked.into_iter().enumerate() {
                if (rank_i < k_copies || sp.prob >= 0.5 - 1e-6)
                    && sp.prob > 0.0
                    && sp.residue_offset < seq.len()
                {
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

        // Attribute each PSM to its single Razor-owner leading protein `occs[0]` (ordered by
        // validated ProteinGroup priority) and record all paralog coordinates & sequence windows
        // on that row, preventing multi-row paralog explosion on histone gene families.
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
                    && proteins.iter().any(|&pid| {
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

    // Rank sites ascending by best PEP (tie-break descending Andromeda score, descending loc prob),
    // grouping exact ties conservatively without target-favoring tie breaks or ad-hoc decoy exemptions (C1/C2).
    rows.sort_by(|a, b| {
        a.pep
            .total_cmp(&b.pep)
            .then_with(|| b.score.total_cmp(&a.score))
            .then_with(|| b.localization_prob.total_cmp(&a.localization_prob))
            .then_with(|| b.is_decoy.cmp(&a.is_decoy))
    });

    let same_site_key = |a: &ModificationSiteRow, b: &ModificationSiteRow| -> bool {
        (a.pep - b.pep).abs() <= 1e-15
            && (a.score - b.score).abs() <= 1e-12
            && (a.localization_prob - b.localization_prob).abs() <= 1e-12
    };

    let m = rows.len();
    let mut raw_fdr = vec![1.0_f64; m];
    let mut targets = 0_usize;
    let mut decoys = 0_usize;
    let mut g_start = 0_usize;
    while g_start < m {
        let mut g_end = g_start + 1;
        while g_end < m && same_site_key(&rows[g_start], &rows[g_end]) {
            g_end += 1;
        }
        for r in &rows[g_start..g_end] {
            if r.is_decoy {
                decoys += 1;
            } else {
                targets += 1;
            }
        }
        let td_fdr = ((decoys as f64) / (targets.max(1) as f64)).min(1.0);
        for slot in &mut raw_fdr[g_start..g_end] {
            *slot = td_fdr;
        }
        g_start = g_end;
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

    #[test]
    fn site_table_retains_small_cohort_under_single_decoy_emits_0_5_ties_and_splits_distinct_protein_groups(
    ) {
        let fasta = "\
>sp|Q6FI13|H2A2A_HUMAN Histone H2A type 2-A\n\
MSGRGKQGGKARAKAKSRSSRAGLQFPVGRVHRLLRKGNYAERVGAGAPVYLAAVLEYLTAEILELAGNAARDNKKTRIIPRHLQLAIRNDEELNKLLGKVTIAQGGVLPNIQAVLLPKKTESHHKAKGK\n\
>sp|Q93077|H2A2C_HUMAN Histone H2A type 2-C\n\
MSGRGKQGGKARAKAKSRSSRAGLQFPVGRVHRLLRKGNYAERVGAGAPVYMAAVLEYLTAEILELAGNAARDNKKTRIIPRHLQLAIRNDEELNKLLGKVTIAQGGVLPNIQAVLLPKKTEAAAKAKGK\n";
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

        // 1. Unique unmodified peptides separating Q6FI13 (VGAGAPVYLAAVLEYLTAEILELAGNAAR) and Q93077 (VGAGAPVYMAAVLEYLTAEILELAGNAAR) into 2 distinct ProteinGroups!
        let uniq_a_idx = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"VGAGAPVYLAAVLEYLTAEILELAGNAAR"
                    && e.mod_len == 0
            })
            .expect("uniq A");
        let uniq_b_idx = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"VGAGAPVYMAAVLEYLTAEILELAGNAAR"
                    && e.mod_len == 0
            })
            .expect("uniq B");

        // 2. Shared peptide VTIAQGGVLPNIQAVLLPKK (starts at 100, has adjacent KK at offsets 18 and 19 -> 1-based positions 119 and 120!)
        let shared_kk_idx = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"VTIAQGGVLPNIQAVLLPKK"
                    && e.mod_len == 1
            })
            .expect("shared KK 1-Kac");

        // 3. One reverse decoy 1-Kac peptide with higher raw score (72.0) than shared_kk (65.0), but worse PEP (0.04 vs 0.002)!
        let decoy_kac_idx = db
            .entries
            .iter()
            .position(|e| {
                e.mod_len == 1 && db.peptide(e.peptide_id).is_some_and(|p| p.is_decoy(&arena))
            })
            .expect("decoy 1-Kac");

        let make_vpsm = |id: u32,
                         entry_idx: usize,
                         score: f64,
                         pep: f64,
                         is_decoy: bool,
                         locs: Vec<LocalizationResult>|
         -> ValidatedPsm {
            let entry = &db.entries[entry_idx];
            ValidatedPsm {
                psm_id: id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 20.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(100 + id),
                        mod_peptide_idx: entry_idx as u32,
                        peptide_id: entry.peptide_id,
                        score,
                        delta_score: 25.0,
                        matched_peaks: 10,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 600.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy,
                    is_contaminant: false,
                    is_modified: entry.mod_len > 0,
                    mass_error_ppm: 0.4,
                    peptide_len: 15,
                    missed_cleavages: 1,
                    pep,
                    q_value: 0.0,
                    localizations: locs,
                },
            }
        };

        let psms = vec![
            make_vpsm(0, uniq_a_idx, 160.0, 1e-8, false, Vec::new()),
            make_vpsm(1, uniq_b_idx, 158.0, 1e-8, false, Vec::new()),
            // Ambiguous 0.5 / 0.5 tie on VTIAQGGVLPNIQAVLLPK(0.5)K(0.5), shared across BOTH distinct ProteinGroups!
            make_vpsm(
                2,
                shared_kk_idx,
                65.0,
                0.002,
                false,
                vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "VTIAQGGVLPNIQAVLLPK(0.5)K(0.5)".to_string(),
                    site_probs: vec![
                        SiteLocalization {
                            residue_offset: 18,
                            prob: 0.5,
                            score_diff: 0.0,
                        },
                        SiteLocalization {
                            residue_offset: 19,
                            prob: 0.5,
                            score_diff: 0.0,
                        },
                    ],
                    best_localization_score: 65.0,
                }],
            ),
            // Decoy site with higher raw score (72.0 > 65.0) so raw-score sorting would put decoy ABOVE target and chop everything to 0 sites!
            make_vpsm(3, decoy_kac_idx, 72.0, 0.04, true, Vec::new()),
        ];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(
            groups.iter().filter(|g| !g.is_decoy).count(),
            2,
            "Q6FI13 and Q93077 must form 2 distinct ProteinGroups"
        );

        let sites = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        let target_sites: Vec<&ModificationSiteRow> =
            sites.iter().filter(|r| !r.is_decoy).collect();
        // Razor single-owner attribution emits 2 non-duplicated biological site rows (K119 and K120),
        // each listing BOTH paralogs (Q6FI13 and Q93077) in `proteins`!
        assert_eq!(
            target_sites.len(),
            2,
            "expected 2 non-duplicated Razor target site rows (positions 119 and 120) without paralog row explosion, got {}",
            target_sites.len()
        );
        assert_eq!(target_sites[0].proteins.len(), 2);
        assert_eq!(target_sites[1].proteins.len(), 2);
    }

    #[test]
    fn zero_decoy_site_table_retains_all_validated_sites_without_false_pep_chop() {
        let fasta = ">sp|P62805|H4_HUMAN Histone H4\nMSGRGKGGKGLGKGGAKRHRKVLRDNIQGITKPAIR\n";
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
        let entry_idx = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"GLGKGGAKR" && e.mod_len == 2
            })
            .expect("2-Kac GLGKGGAKR");
        let entry = &db.entries[entry_idx];

        let psms = vec![ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(5449),
                    mod_peptide_idx: entry_idx as u32,
                    peptide_id: entry.peptide_id,
                    score: 97.0,
                    delta_score: 45.0,
                    matched_peaks: 11,
                    theo_neutral_mass: entry.neutral_mass,
                    obs_mz: 480.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.3,
                peptide_len: 9,
                missed_cleavages: 2,
                pep: 0.045, // Zero site-level decoys exist (td_fdr == 0.0 <= 0.01)!
                q_value: 0.004,
                localizations: Vec::new(),
            },
        }];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        let sites = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        assert_eq!(
            sites.len(),
            2,
            "zero-decoy site table (td_fdr = 0.0) must retain both K12ac and K16ac sites, got {}",
            sites.len()
        );
    }

    #[test]
    fn human_paralog_shared_with_con_contaminant_marks_row_as_potential_contaminant() {
        let fasta = "\
>sp|P02768|ALBU_HUMAN Serum albumin\n\
MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVK\n\
>CON__P02768-1 Serum albumin contaminant\n\
MKWVTFISLLFLFSSAYSRGVFRRDAHKSEVAHRFKDLGEENFKALVLIAFAQYLQQCPFEDHVK\n";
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
        let entry_idx = db
            .entries
            .iter()
            .position(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"FKDLGEENFK" && e.mod_len == 1
            })
            .expect("1-Kac FKDLGEENFK");
        let entry = &db.entries[entry_idx];

        let psms = vec![ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 12.0,
                precursor_intensity: 5e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(101),
                    mod_peptide_idx: entry_idx as u32,
                    peptide_id: entry.peptide_id,
                    score: 215.93,
                    delta_score: 120.0,
                    matched_peaks: 14,
                    theo_neutral_mass: entry.neutral_mass,
                    obs_mz: 635.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: true,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 10,
                missed_cleavages: 1,
                pep: 1e-14,
                q_value: 0.0,
                localizations: Vec::new(),
            },
        }];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert!(
            groups[0].is_contaminant,
            "ProteinGroup containing CON__P02768-1 alongside P02768 must be marked Potential contaminant"
        );
        let sites = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        assert_eq!(sites.len(), 1);
        assert!(
            sites[0].is_contaminant,
            "Site row mapping to P02768;CON__P02768-1 must be marked Potential contaminant like Stock MaxQuant"
        );
    }
}
