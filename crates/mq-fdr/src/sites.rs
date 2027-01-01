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

    // Stock MsLib `[2061] ProtAssembly::DetermineSites`:
    // Each `ProteinGroup` nominates ONLY its single leading protein (`GetFirstForwardProteinSequence`
    // for forward groups, or `protein_ids[0]` for decoy groups). Subset paralogs inside the same
    // `ProteinGroup` NEVER emit separate site rows or divergent 31-mer windows (`[1452]`).
    // Sites from DIFFERENT `ProteinGroup`s are merged ONLY when `SameAs [1398]` holds (identical
    // non-empty sorted `(mod_peptide_idx, pos_within_pep)` support, `[1396..1399]`).
    let enforce_pg = !protein_groups.is_empty();
    let mut pg_leading_map: FxHashMap<ProteinId, Vec<usize>> = FxHashMap::default();
    if enforce_pg {
        for (g_rank, pg) in protein_groups.iter().enumerate() {
            let lead_opt = pg
                .protein_ids
                .iter()
                .copied()
                .find(|&pid| {
                    arena
                        .protein(pid)
                        .is_some_and(|m| m.is_decoy == pg.is_decoy)
                })
                .or_else(|| pg.protein_ids.first().copied());
            if let Some(lead_pid) = lead_opt {
                pg_leading_map.entry(lead_pid).or_default().push(g_rank);
            }
        }
    }

    let mut site_map: FxHashMap<(ProteinId, u32), usize> = FxHashMap::default();
    let mut rows: Vec<ModificationSiteRow> = Vec::new();
    let mut row_pep_supports: Vec<Vec<(u32, u16)>> = Vec::new();
    let mut all_site_supports: FxHashMap<(ProteinId, u32), Vec<(u32, u16)>> = FxHashMap::default();
    let mut row_pg_rank: Vec<usize> = Vec::new();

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

        // Exact Stock MaxQuant `MsLib [2061] ProtAssembly::DetermineSites` (`IL_024c..026b`):
        // Site inclusion is gated strictly on `BestLocScoreDiff >= -1e-7` (NO `prob >= 0.5` cutoff;
        // e.g. 3-way tied `0.333/0.333/0.333` Phospho sites with `score_diff == 0.0` all emit).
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
            for sp in ranked {
                if sp.score_diff >= -1e-7 && sp.residue_offset < seq.len() {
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

        let mult_bucket = k_copies.clamp(1, 3) - 1;

        if enforce_pg {
            // Stock `[2061] DetermineSites`: emit a per-group site candidate ONLY for `ProteinGroup`
            // leading proteins (`pg_leading_map`) that contain this peptide sequence (`upep.protein_occurrences`).
            let mut lead_occs: Vec<(usize, ProteinId, u32)> = Vec::new();
            for &(pid, pep_start) in &upep.protein_occurrences {
                let td_ok = arena
                    .protein(pid)
                    .map(|meta| meta.is_decoy == cand.is_decoy)
                    .unwrap_or(false);
                if !td_ok {
                    continue;
                }
                if let Some(g_ranks) = pg_leading_map.get(&pid) {
                    if let Some(&g_rank) = g_ranks.first() {
                        if !lead_occs
                            .iter()
                            .any(|&(_, lp, lstart)| lp == pid && lstart == pep_start)
                        {
                            lead_occs.push((g_rank, pid, pep_start));
                        }
                    }
                }
            }
            if lead_occs.is_empty() {
                continue;
            }
            // Stock `MsLib [2061] DetermineSites` maps each peptide via `proteinSeq.IndexOf(pepSeq)`:
            // keep ONLY the FIRST (minimum `pep_start`) occurrence per `(protein_id, peptide_id)`.
            lead_occs.sort_by(|a, b| {
                a.0.cmp(&b.0)
                    .then_with(|| a.1 .0.cmp(&b.1 .0))
                    .then_with(|| a.2.cmp(&b.2))
            });
            lead_occs.dedup_by_key(|x| x.1);

            // Exact Stock `MsLib [2061] DetermineSites` (`IL_0126..0199`):
            // Attach `(peptide_id, pos_in_pep)` to EVERY target-AA occurrence of this modified
            // peptide on every matching leading protein (including unlocalized `prob < 0.5` sites)
            // BEFORE `SameAs [1398]` comparison!
            for (res_offset, &aa_byte) in seq.iter().enumerate() {
                if mod_def.sites.contains(&aa_byte) {
                    let sup_pair = (cand.hit.peptide_id.0, res_offset as u16);
                    for &(_, lead_prot, lead_pep_start) in &lead_occs {
                        let pos_1based = lead_pep_start + (res_offset as u32) + 1;
                        all_site_supports
                            .entry((lead_prot, pos_1based))
                            .or_default()
                            .push(sup_pair);
                    }
                }
            }

            if winning_sites.is_empty() {
                continue;
            }

            for (res_offset, prob, score_diff, prob_seq, loc_score) in winning_sites {
                let aa_char = seq[res_offset] as char;
                let support_pair = (cand.hit.peptide_id.0, res_offset as u16);

                for &(g_rank, lead_prot, lead_pep_start) in &lead_occs {
                    let lead_pos_1based = lead_pep_start + (res_offset as u32) + 1;
                    let key = (lead_prot, lead_pos_1based);

                    if let Some(&row_idx) = site_map.get(&key) {
                        let row = &mut rows[row_idx];
                        row_pep_supports[row_idx].push(support_pair);
                        if !row.supporting_psm_indices.contains(&psm_idx) {
                            row.supporting_psm_indices.push(psm_idx);
                        }
                        if !row.multiplicity_psm_indices[mult_bucket].contains(&psm_idx) {
                            row.multiplicity_psm_indices[mult_bucket].push(psm_idx);
                        }
                        if prob > row.localization_prob
                            || (prob == row.localization_prob && cand.hit.score > row.score)
                        {
                            row.localization_prob = prob;
                            row.score_diff = score_diff;
                            row.best_probabilities_seq = prob_seq.clone();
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
                        let win_bytes =
                            arena.sequence_window_31(lead_prot, (lead_pos_1based - 1) as usize);
                        let is_decoy = arena
                            .protein(lead_prot)
                            .map(|m| m.is_decoy)
                            .unwrap_or(cand.is_decoy);
                        let is_contaminant = !is_decoy
                            && protein_groups
                                .get(g_rank)
                                .is_some_and(|pg| pg.is_contaminant);
                        let mut mult = [Vec::new(), Vec::new(), Vec::new()];
                        mult[mult_bucket].push(psm_idx);

                        let row_idx = rows.len();
                        site_map.insert(key, row_idx);
                        row_pep_supports.push(vec![support_pair]);
                        row_pg_rank.push(g_rank);
                        rows.push(ModificationSiteRow {
                            site_id: 0,
                            mod_id: mod_def.id,
                            mod_name: mod_def.title.clone(),
                            leading_protein: lead_prot,
                            leading_position_1based: lead_pos_1based,
                            proteins: vec![lead_prot],
                            positions_1based: vec![lead_pos_1based],
                            amino_acid: aa_char,
                            sequence_windows_31: vec![
                                String::from_utf8_lossy(&win_bytes).into_owned()
                            ],
                            best_probabilities_seq: prob_seq.clone(),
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
            continue;
        }

        // Standalone `protein_groups.is_empty()` fallback:
        if winning_sites.is_empty() {
            continue;
        }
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
        occs.sort_by(|a, b| a.0 .0.cmp(&b.0 .0).then_with(|| a.1.cmp(&b.1)));
        occs.dedup_by_key(|x| x.0);
        let (lead_prot, lead_pep_start) = occs[0];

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

    // Stock MsLib `[2061] DetermineSites` + `[1396] Sort2` + `[1398] SameAs` + `[1399] Incorporate`:
    // Merge per-ProteinGroup sites ONLY when their sorted deduplicated `(peptide_id, pos_within_pep)`
    // support vectors (across ALL target-AA occurrences of identified modified peptides, `[2061]`)
    // are non-empty and identical (`SameAs`), ordered by ProteinGroup rank.
    if enforce_pg && rows.len() >= 2 {
        for (idx, sup) in row_pep_supports.iter_mut().enumerate() {
            let key = (rows[idx].leading_protein, rows[idx].leading_position_1based);
            if let Some(extra) = all_site_supports.get(&key) {
                sup.extend_from_slice(extra);
            }
            sup.sort_unstable();
            sup.dedup();
        }
        let mut order: Vec<usize> = (0..rows.len()).collect();
        order.sort_by(|&a, &b| {
            row_pg_rank[a]
                .cmp(&row_pg_rank[b])
                .then_with(|| rows[a].leading_protein.0.cmp(&rows[b].leading_protein.0))
                .then_with(|| {
                    rows[a]
                        .leading_position_1based
                        .cmp(&rows[b].leading_position_1based)
                })
        });
        let mut merged_rows: Vec<ModificationSiteRow> = Vec::with_capacity(rows.len());
        let mut support_to_merged: FxHashMap<(bool, Vec<(u32, u16)>), usize> = FxHashMap::default();
        let mut old_rows: Vec<Option<ModificationSiteRow>> = rows.into_iter().map(Some).collect();
        for idx in order {
            let Some(r) = old_rows[idx].take() else {
                continue;
            };
            let sup = std::mem::take(&mut row_pep_supports[idx]);
            if !sup.is_empty() {
                if let Some(&m_idx) = support_to_merged.get(&(r.is_decoy, sup.clone())) {
                    let dst = &mut merged_rows[m_idx];
                    for ((pid, pos), win) in r
                        .proteins
                        .into_iter()
                        .zip(r.positions_1based)
                        .zip(r.sequence_windows_31)
                    {
                        if !dst
                            .proteins
                            .iter()
                            .zip(dst.positions_1based.iter())
                            .any(|(&ep, &epos)| ep == pid && epos == pos)
                        {
                            dst.proteins.push(pid);
                            dst.positions_1based.push(pos);
                            dst.sequence_windows_31.push(win);
                        }
                    }
                    if r.is_contaminant {
                        dst.is_contaminant = true;
                    }
                    for p_idx in r.supporting_psm_indices {
                        if !dst.supporting_psm_indices.contains(&p_idx) {
                            dst.supporting_psm_indices.push(p_idx);
                        }
                    }
                    for (b, src_b) in r.multiplicity_psm_indices.into_iter().enumerate() {
                        for p_idx in src_b {
                            if !dst.multiplicity_psm_indices[b].contains(&p_idx) {
                                dst.multiplicity_psm_indices[b].push(p_idx);
                            }
                        }
                    }
                    if r.pep < dst.pep {
                        dst.pep = r.pep;
                    }
                    if r.localization_prob > dst.localization_prob
                        || (r.localization_prob == dst.localization_prob && r.score > dst.score)
                    {
                        dst.localization_prob = r.localization_prob;
                        dst.score_diff = r.score_diff;
                        dst.best_probabilities_seq = r.best_probabilities_seq;
                        dst.best_localization_score = r.best_localization_score;
                        dst.best_psm_scan = r.best_psm_scan;
                        dst.best_psm_raw_idx = r.best_psm_raw_idx;
                        dst.best_psm_idx = r.best_psm_idx;
                    }
                    if r.score > dst.score {
                        dst.score = r.score;
                        dst.delta_score = r.delta_score;
                        dst.best_mass_error_ppm = r.best_mass_error_ppm;
                        dst.best_charge = r.best_charge;
                    }
                    continue;
                }
                let m_idx = merged_rows.len();
                support_to_merged.insert((r.is_decoy, sup), m_idx);
            }
            merged_rows.push(r);
        }
        rows = merged_rows;
    }

    // Exact Stock `MQL [1679] SiteTable::Fill` (`IL_0423 ArrayUtils.UniqueValues<string>`):
    // Sort lexicographically and deduplicate `sequence_windows_31` on every site row.
    for r in &mut rows {
        if r.sequence_windows_31.len() > 1 {
            r.sequence_windows_31.sort();
            r.sequence_windows_31.dedup();
        }
    }

    if rows.is_empty() {
        return Vec::new();
    }

    // Exact Stock MaxQuant `MsLib [2046] ProtAssembly::FilterSites` -> `[2049] GetAa2Ind` ->
    // `[2050] GetValidSites` -> `[2051] GetValidsScores`:
    // Site FDR (`rev / fwd <= site_fdr` over ascending best site PEP) is evaluated INDEPENDENTLY
    // per modified amino acid (e.g. `K` vs `R` in `Methyl (KR)`, or `S` vs `T` vs `Y` in `Phospho (STY)`).
    let same_site_key = |a: &ModificationSiteRow, b: &ModificationSiteRow| -> bool {
        (a.pep - b.pep).abs() <= 1e-15
            && (a.score - b.score).abs() <= 1e-12
            && (a.localization_prob - b.localization_prob).abs() <= 1e-12
    };

    let mut by_aa: std::collections::BTreeMap<char, Vec<ModificationSiteRow>> =
        std::collections::BTreeMap::new();
    for r in rows {
        by_aa.entry(r.amino_acid).or_default().push(r);
    }

    let mut out = Vec::new();
    for mut aa_rows in by_aa.into_values() {
        // Rank sites ascending by best PEP (tie-break descending Andromeda score, descending loc prob),
        // grouping exact ties conservatively without target-favoring tie breaks or ad-hoc decoy exemptions (C1/C2).
        aa_rows.sort_by(|a, b| {
            a.pep
                .total_cmp(&b.pep)
                .then_with(|| b.score.total_cmp(&a.score))
                .then_with(|| b.localization_prob.total_cmp(&a.localization_prob))
                .then_with(|| b.is_decoy.cmp(&a.is_decoy))
        });

        let m = aa_rows.len();
        let mut raw_fdr = vec![1.0_f64; m];
        let mut targets = 0_usize;
        let mut decoys = 0_usize;
        let mut g_start = 0_usize;
        while g_start < m {
            let mut g_end = g_start + 1;
            while g_end < m && same_site_key(&aa_rows[g_start], &aa_rows[g_end]) {
                g_end += 1;
            }
            for r in &aa_rows[g_start..g_end] {
                if r.is_decoy {
                    decoys += 1;
                } else {
                    targets += 1;
                }
            }
            // Exact Stock MaxQuant CIL `[2051] ProtAssembly::GetValidsScores`:
            // cumulative `rev / fwd <= siteFdr` over ascending best site PEP.
            let block_fdr = if decoys == 0 {
                0.0
            } else if targets == 0 {
                1.0
            } else {
                ((decoys as f64) / (targets as f64)).min(1.0)
            };
            for slot in &mut raw_fdr[g_start..g_end] {
                *slot = block_fdr;
            }
            g_start = g_end;
        }

        let mut min_q = 1.0_f64;
        for idx in (0..m).rev() {
            min_q = min_q.min(raw_fdr[idx]);
            aa_rows[idx].q_value = min_q;
        }

        for r in aa_rows {
            if r.q_value <= site_fdr {
                out.push(r);
            }
        }
    }

    // Re-sort accepted sites across amino acids deterministically ascending by PEP and renumber site_id
    out.sort_by(|a, b| {
        a.pep
            .total_cmp(&b.pep)
            .then_with(|| b.score.total_cmp(&a.score))
            .then_with(|| b.localization_prob.total_cmp(&a.localization_prob))
            .then_with(|| b.is_decoy.cmp(&a.is_decoy))
            .then_with(|| a.leading_protein.0.cmp(&b.leading_protein.0))
            .then_with(|| a.leading_position_1based.cmp(&b.leading_position_1based))
    });
    for (idx, r) in out.iter_mut().enumerate() {
        r.site_id = idx as u32;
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
                n_mods: 1,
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
        let sites_single_pg =
            build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        assert_eq!(sites_single_pg.len(), 1);
        assert_eq!(
            sites_single_pg[0].proteins.len(),
            1,
            "Stock [2061] DetermineSites emits 1 leading protein & window per single ProteinGroup"
        );

        let sites = build_modification_site_table(&psms, &[], &db, &arena, &kac, 0.01);

        // Must emit ONLY the localized K15 site (offset 5, 1-based position 15), NOT a phantom K10 site!
        assert_eq!(sites.len(), 1);
        let s = &sites[0];
        assert_eq!(s.leading_position_1based, 15);
        assert_eq!(s.amino_acid, 'K');
        assert!(s.is_class_i());
        assert_eq!(
            s.proteins.len(),
            2,
            "standalone no-ProteinGroup mode propagates to both H3.1 and H3.2 paralogs"
        );
        assert_eq!(s.positions_1based, vec![15, 15]);
        // H3.1 and H3.2 have identical 31-mer windows around K15 (`A` vs `S` is at pos 32 = +17),
        // so Stock `[1679] ArrayUtils.UniqueValues` deduplicates `sequence_windows_31` to 1 entry.
        assert_eq!(s.sequence_windows_31.len(), 1);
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
                    n_mods: entry.mod_len,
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
                n_mods: 2,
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
                n_mods: 1,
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

    #[test]
    fn protein_group_cascade_prunes_orphan_psms_and_sites_not_in_validated_protein_groups() {
        use crate::protein_groups::filter_psms_by_protein_groups;

        let fasta = "\
>sp|P10001|GOOD1_HUMAN Strong protein 1\n\
MPEPALPHAKPEPTWOKRKSTGGKAPRR\n\
>sp|P10002|GOOD2_HUMAN Strong protein 2\n\
MPEPFIVEKPEPSIXKRKQLATKAARR\n\
>sp|P99999|ORPHAN_HUMAN Weak single-peptide orphan\n\
MGLGKGGAKRDDDDDDDR\n";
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

        let find_entry = |seq: &[u8], mod_len: u8| -> usize {
            db.entries
                .iter()
                .position(|e| {
                    db.peptide_sequence(&arena, e.peptide_id) == seq && e.mod_len == mod_len
                })
                .expect("entry")
        };
        let decoy_idx = db
            .entries
            .iter()
            .position(|e| {
                e.mod_len == 0 && db.peptide(e.peptide_id).is_some_and(|p| p.is_decoy(&arena))
            })
            .expect("decoy entry");

        let mk = |id: u32, e_idx: usize, score: f64, pep: f64, is_decoy: bool| -> ValidatedPsm {
            let entry = &db.entries[e_idx];
            ValidatedPsm {
                psm_id: id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 15.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(10 + id),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score,
                        delta_score: 25.0,
                        matched_peaks: 10,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 500.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy,
                    is_contaminant: false,
                    is_modified: entry.mod_len > 0,
                    mass_error_ppm: 0.3,
                    peptide_len: 9,
                    missed_cleavages: 1,
                    n_mods: entry.mod_len,
                    pep,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            }
        };

        // P10001 and P10002 have strong multi-peptide support (best_pep <= 1e-10);
        // Decoy protein has pep = 0.012 -> sets ProteinGroup D/T = 1/2 = 0.50 > 0.01;
        // Orphan P99999 has only 1 K(ac) peptide at pep = 0.035 -> rejected by 1% ProteinGroup FDR!
        let psms = vec![
            mk(0, find_entry(b"PEPALPHAK", 0), 140.0, 1e-6, false),
            mk(1, find_entry(b"KSTGGKAPR", 1), 130.0, 1e-5, false),
            mk(2, find_entry(b"PEPFIVEK", 0), 138.0, 1e-6, false),
            mk(3, find_entry(b"KQLATKAAR", 1), 128.0, 1e-5, false),
            mk(4, decoy_idx, 75.0, 0.012, true),
            mk(5, find_entry(b"GLGKGGAKR", 1), 62.0, 0.035, false),
        ];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(
            groups.len(),
            2,
            "only P10001 and P10002 pass 1% ProteinGroup FDR"
        );

        // 1. Site table must NEVER emit orphan sites whose proteins are missing from `protein_groups`
        let sites_unpruned = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        assert_eq!(
            sites_unpruned.len(),
            2,
            "orphan P99999 site must be excluded when P99999 failed 1% ProteinGroup FDR, got {}",
            sites_unpruned.len()
        );

        // 2. filter_psms_by_protein_groups must prune both decoy and P99999 PSMs and renumber dense 0..4 psm_ids
        let pruned_psms = filter_psms_by_protein_groups(psms, &groups, &db, &arena);
        assert_eq!(pruned_psms.len(), 4);
        let ids: Vec<u32> = pruned_psms.iter().map(|v| v.psm_id).collect();
        assert_eq!(ids, vec![0, 1, 2, 3]);
    }

    #[test]
    fn human_protein_group_with_minority_contaminant_subset_is_not_marked_contaminant() {
        // Real PXD036307 P69905 (HBA_HUMAN, 4 peptides) + CON__P01966 (HBA_BOVIN, sharing 1 peptide = 25% < 50%):
        // Stock MaxQuant does NOT include CON__P01966 in Majority protein IDs, so ProteinGroup.is_contaminant == false
        // and P69905:K41 / P69905:K100 have Potential contaminant == "" (clean!).
        let fasta = "\
>sp|P69905|HBA_HUMAN Hemoglobin subunit alpha\n\
MVLSPADKTNVKAAWGKVGAHAGEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGKKVADALTNAVAHVDDMPNALSALSDLHAHKLRVDPVNFK\n\
>CON__P01966|HBA_BOVIN Bovine hemoglobin contaminant sharing only TYFPHFDLSHGSAQVK\n\
MVLSAADKGNVKAAWGKVGGHAAEYGAEALERMFLSFPTTKTYFPHFDLSHGSAQVKGHGAKVAAALTKAVEHLDDLPGALSELSDLHAHKLRVDPVNFK\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 6,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let find_entry = |seq: &[u8], mod_len: u8| -> usize {
            db.entries
                .iter()
                .position(|e| {
                    db.peptide_sequence(&arena, e.peptide_id) == seq && e.mod_len == mod_len
                })
                .expect("entry")
        };
        let mk = |id: u32, e_idx: usize| -> ValidatedPsm {
            let entry = &db.entries[e_idx];
            ValidatedPsm {
                psm_id: id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 15.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(100 + id),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score: 150.0,
                        delta_score: 40.0,
                        matched_peaks: 12,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 600.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: entry.mod_len > 0,
                    mass_error_ppm: 0.2,
                    peptide_len: 12,
                    missed_cleavages: entry.mod_len,
                    n_mods: entry.mod_len,
                    pep: 1e-8,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            }
        };

        // 3 uniquely Human P69905 peptides + 1 shared K(ac) peptide MFLSFPTTK(ac)TYFPHFDLSHGSAQVK
        let psms = vec![
            mk(0, find_entry(b"VLSPADK", 0)),
            mk(1, find_entry(b"VGAHAGEYGAEALER", 0)),
            mk(2, find_entry(b"VADALTNAVAHVDDMPNALSALSDLHAHK", 0)),
            mk(3, find_entry(b"MFLSFPTTKTYFPHFDLSHGSAQVK", 1)),
        ];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(groups.len(), 1);
        assert!(
            !groups[0].is_contaminant,
            "P69905 (4 peptides) with minority CON__P01966 (1 shared peptide < 50%) must NOT be marked contaminant"
        );
        let sites = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        assert_eq!(sites.len(), 1);
        assert!(
            !sites[0].is_contaminant,
            "Site on P69905;CON__P01966 where CON__P01966 is a <50% minority subset must NOT be marked Potential contaminant like Stock MaxQuant"
        );
    }

    #[test]
    fn site_shared_with_validated_contaminant_keratin_protein_group_is_marked_contaminant() {
        // Real PXD036307 Scan 3573 P08670:402 (_K(la)LLEGEESR_): Vimentin P08670 (4 peptides -> non-contaminant PG #0)
        // shares conserved coil-2B motif KLLEGEESR with Keratin CON__P13645 (which ALSO has its own unique keratin
        // peptides -> validated contaminant PG #1 with is_contaminant == true!). Stock MaxQuant marks P08670:402
        // Potential contaminant = "+" because KLLEGEESR maps to a majority protein of a contaminant ProteinGroup!
        let fasta = "\
>sp|P08670|VIME_HUMAN Vimentin\n\
MSTRSVSSSSYRRMFGGPGTASRPSSSRSYVTTSTRTYSLGSALRPSTSRSLYASSPGGVYATRSSAVRLRSSVPGVRLLQDSVDFSLADAINTEFKNTRTNEKVELQELNDRFANYIDKVRFLEQQNKILLAELEQLKGQGKSRLGDLYEEEMRELRRQVDQLTNDKARVEVERDNLAEDIMRLREKLQEEMLQREEAENTLQSFRQDVDNASLARLDLERKVESLQEEIAFLKKLHEEEIQELQAQIQEQHVQIDVDVSKPDLTAALRDVRQQYESVAAKNLQEAEEWYKSKFADLSEAANRNNDALRQAKQESTEYRRQVQSLTCEVDALKGTNESLERQMREMEENFAVEAANYQDTIGRLQDEIQNMKEEMARHLREYQDLLNVKMALDIEIATYRKLLEGEESRISLPLPNFSSLNLRETNLDSLPLVDTHSKRTLLIKTVETRDGQVINETSQHHDDLE\n\
>CON__P13645|K1C10_HUMAN Keratin type I cytoskeletal 10 contaminant\n\
MSVRYSSSKHYSSSRSGGGGGGGGCGGGGGVSSLRISSSKGSLGGGFSSGGFSGGSFSRGSSGGGCFGGSSGGYGGLGGFGGGSFRGSYGSSSFGGSYGGSFGGGSFGGGSFGGGSFGGGGFGGGGFGGGFGGGFGGDGGLLSGNEKVTMQNLNDRLASYLDKVRALEESNYELEGKIKEWYEKHGNSHQGEPRDYSKYYKTIDDLKNQILNLTTDNANILLQIDNARLAADDFRLKYENEVALRQSVEADINGLRRVLDELTLTKADLEMQIESLTEELAYLKKNHEEEMKDLRNVSTGDVNVEMNAAPGVDLTQLLNNMRSQYEQLAEQNRKDAEAWFNEKSKELTTEIDNNIEQISSYKSEITELRRNVQALEIELQSQLALKQSLEASLAETEGRYCVQLSQIQAQISALEEQLQQIRAETECQNTEYQQLLDIKIRLENEIQTYRSLLEGEGSSGGGGRGGGSFGGGYGGGSSGGGSSGGGYGGGHGGSSGGGYGGGSSGGGSSGGGYGGGSSSGGHGGSSSGGYGGGSSGGGGGGYGGGSSGGGSSSGGGYGGGSSSGGHKSSSSGSVGESSSKGPRY\n";
        // Replace SLLEGEGSS in CON__P13645 with KLLEGEESR so they share exact KLLEGEESR like CON__Q6ISB0 in MaxQuant contaminants.fasta
        let fasta_fixed = fasta.replace("TYRSLLEGEGSSG", "TYRKLLEGEESRG");
        let arena =
            ProteinArena::from_fasta_str(&fasta_fixed, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 7,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let find_entry = |seq: &[u8], mod_len: u8| -> usize {
            db.entries
                .iter()
                .position(|e| {
                    db.peptide_sequence(&arena, e.peptide_id) == seq && e.mod_len == mod_len
                })
                .expect("entry")
        };
        let mk = |id: u32, e_idx: usize| -> ValidatedPsm {
            let entry = &db.entries[e_idx];
            ValidatedPsm {
                psm_id: id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 15.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(200 + id),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score: 145.0,
                        delta_score: 45.0,
                        matched_peaks: 12,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 566.8,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: entry.mod_len > 0,
                    mass_error_ppm: 0.2,
                    peptide_len: 9,
                    missed_cleavages: entry.mod_len,
                    n_mods: entry.mod_len,
                    pep: 1e-8,
                    q_value: 0.0,
                    localizations: Vec::new(),
                },
            }
        };

        // 3 unique Vimentin peptides + 2 unique Keratin peptides + 1 shared K(ac)LLEGEESR peptide
        let psms = vec![
            mk(0, find_entry(b"MFGGPGTASR", 0)),
            mk(1, find_entry(b"SYVTTSTR", 0)),
            mk(2, find_entry(b"TYSLGSALRPSTSR", 0)),
            mk(3, find_entry(b"VTMQNLNDR", 0)),
            mk(4, find_entry(b"LASYLDK", 0)),
            mk(5, find_entry(b"KLLEGEESR", 1)),
        ];

        let groups = assemble_razor_protein_groups(&psms, &db, &arena, 0.01);
        assert_eq!(
            groups.len(),
            2,
            "must form 1 Vimentin PG and 1 Contaminant Keratin PG"
        );
        let sites = build_modification_site_table(&psms, &groups, &db, &arena, &kac, 0.01);
        assert_eq!(sites.len(), 1);
        assert!(
            sites[0].is_contaminant,
            "Site shared between Vimentin PG and validated Contaminant Keratin PG must be marked Potential contaminant = '+' like Stock P08670:402"
        );
    }

    #[test]
    fn site_table_rejects_sub_0_5_three_way_ambiguous_prob_and_retains_bayesian_1pct_cohort_under_single_decoy(
    ) {
        let mut fasta = String::new();
        let aas = b"ADEFGHILNPQSTVWY";
        for i in 0..45_usize {
            let c1 = aas[i % 16] as char;
            let c2 = aas[(i / 16 + 3) % 16] as char;
            let c3 = aas[(i * 3 + 1) % 16] as char;
            fasta.push_str(&format!(
                ">sp|P50{i:03}|PROT_{i}\nM{c1}{c2}AV{c3}KPEPTIDR\n"
            ));
        }
        fasta.push_str(">sp|P59999|AMBIG_3K\nMATVTPSPVKGKGKR\n");
        let arena = ProteinArena::from_fasta_str(&fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let db = DatabaseIndex::build(
            &arena,
            &DigestAndModParams {
                max_missed_cleavages: 2,
                min_peptide_len: 7,
                variable_mods: vec![kac.clone()],
                ..DigestAndModParams::default()
            },
        );

        let mut psms = Vec::new();
        // 45 validated 1-Kac targets spanning PEP 0.0005 .. 0.024 (mean PEP ~ 0.0065 <= 0.01!)
        for i in 0..45_usize {
            let c1 = aas[i % 16];
            let c2 = aas[(i / 16 + 3) % 16];
            let c3 = aas[(i * 3 + 1) % 16];
            let want = [
                b'M', c1, c2, b'A', b'V', c3, b'K', b'P', b'E', b'P', b'T', b'I', b'D', b'R',
            ];
            let e_idx = db
                .entries
                .iter()
                .position(|e| {
                    e.mod_len == 1
                        && (db.peptide_sequence(&arena, e.peptide_id) == want.as_slice()
                            || db.peptide_sequence(&arena, e.peptide_id) == &want[1..])
                })
                .expect("target 1-Kac");
            let entry = &db.entries[e_idx];
            let cal_pep = if i < 30 {
                0.0005 + (i as f64) * 0.0002
            } else {
                0.012 + ((i - 30) as f64) * 0.0009
            };
            psms.push(ValidatedPsm {
                psm_id: i as u32,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 15.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(100 + i as u32),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: entry.peptide_id,
                        score: 120.0 - (i as f64),
                        delta_score: 30.0,
                        matched_peaks: 10,
                        theo_neutral_mass: entry.neutral_mass,
                        obs_mz: 600.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy: false,
                    is_contaminant: false,
                    is_modified: true,
                    mass_error_ppm: 0.2,
                    peptide_len: 13,
                    missed_cleavages: 1,
                    n_mods: 1,
                    pep: cal_pep,
                    q_value: 0.004,
                    localizations: Vec::new(),
                },
            });
        }
        // 1 decoy site sitting at PEP = 0.016 (ahead of the last 10 validated targets with PEP 0.0165..0.0246;
        // raw empirical D/T = 1/35 = 2.86% > 1.0% would chop those 10 validated sites even though mean PEP < 0.008!)
        let dec_idx = db
            .entries
            .iter()
            .position(|e| {
                e.mod_len == 1 && db.peptide(e.peptide_id).is_some_and(|p| p.is_decoy(&arena))
            })
            .expect("decoy 1-Kac");
        let dec_e = &db.entries[dec_idx];
        psms.push(ValidatedPsm {
            psm_id: 98,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(998),
                    mod_peptide_idx: dec_idx as u32,
                    peptide_id: dec_e.peptide_id,
                    score: 70.0,
                    delta_score: 15.0,
                    matched_peaks: 8,
                    theo_neutral_mass: dec_e.neutral_mass,
                    obs_mz: 600.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: true,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.5,
                peptide_len: 13,
                missed_cleavages: 1,
                n_mods: 1,
                pep: 0.016,
                q_value: 0.008,
                localizations: Vec::new(),
            },
        });
        // Plus 1 3-K target PSM whose 3 lysines all have Localization prob < 0.50 (0.42 / 0.33 / 0.25): MUST NOT emit!
        let amb_idx = db
            .entries
            .iter()
            .position(|e| {
                e.mod_len == 1
                    && (db.peptide_sequence(&arena, e.peptide_id) == b"MATVTPSPVKGKGK"
                        || db.peptide_sequence(&arena, e.peptide_id) == b"ATVTPSPVKGKGK")
            })
            .expect("ambig 3K");
        let amb_e = &db.entries[amb_idx];
        let amb_seq = db.peptide_sequence(&arena, amb_e.peptide_id);
        let k_offs: Vec<usize> = amb_seq
            .iter()
            .enumerate()
            .filter_map(|(idx, &b)| (b == b'K').then_some(idx))
            .collect();
        psms.push(ValidatedPsm {
            psm_id: 99,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 15.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(999),
                    mod_peptide_idx: amb_idx as u32,
                    peptide_id: amb_e.peptide_id,
                    score: 95.0,
                    delta_score: 25.0,
                    matched_peaks: 10,
                    theo_neutral_mass: amb_e.neutral_mass,
                    obs_mz: 500.0,
                    charge: 3,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.2,
                peptide_len: amb_seq.len() as u16,
                missed_cleavages: 2,
                n_mods: 1,
                pep: 0.001,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "ATVTPSPVK(0.42)GK(0.33)GK(0.25)R".to_string(),
                    site_probs: vec![
                        SiteLocalization {
                            residue_offset: k_offs[0],
                            prob: 0.42,
                            score_diff: -1.4,
                        },
                        SiteLocalization {
                            residue_offset: k_offs[1],
                            prob: 0.33,
                            score_diff: -2.4,
                        },
                        SiteLocalization {
                            residue_offset: k_offs[2],
                            prob: 0.25,
                            score_diff: -3.6,
                        },
                    ],
                    best_localization_score: 95.0,
                }],
            },
        });

        // Pass empty protein_groups so we isolate SiteFdr & prob>=0.5 directly:
        // Stock CIL `[2051] GetValidsScores` evaluates exact cumulative `rev / fwd <= site_fdr` (`0.01`)
        // without Poisson `dec - 1.25 * sqrt(dec)` exemptions: with 45 targets and 1 decoy at PEP = 0.016
        // (after 35 targets with PEP < 0.016), `1 / 45 = 2.22% > 1.0%`, so ONLY the 35 zero-decoy targets
        // (`0 / 35 = 0.0 <= 0.01`) survive (`0` decoys, matching Stock PXD029508 52 tgt / 0 rev and PXD051809 77 tgt / 0 rev!).
        let sites = build_modification_site_table(&psms, &[], &db, &arena, &kac, 0.01);
        let tgt_sites: Vec<&ModificationSiteRow> = sites.iter().filter(|s| !s.is_decoy).collect();
        let dec_sites: Vec<&ModificationSiteRow> = sites.iter().filter(|s| s.is_decoy).collect();
        assert!(
            tgt_sites.iter().all(|s| s.localization_prob >= 0.5 - 1e-6),
            "no site with Localization prob < 0.5 may ever enter Sites.txt"
        );
        assert_eq!(
            dec_sites.len(),
            0,
            "Stock [2051] GetValidsScores must never admit a decoy site when total targets < 100 (1/45 = 2.22% > 1%)"
        );
        assert_eq!(
            tgt_sites.len(),
            35,
            "Stock [2051] GetValidsScores must retain exactly the 35 zero-decoy targets ahead of the PEP=0.016 decoy, got {}",
            tgt_sites.len()
        );
    }

    #[test]
    fn build_modification_site_table_emits_only_leading_protein_window_per_protein_group_and_merges_identical_peptide_support_stock_2061(
    ) {
        use crate::protein_groups::ProteinGroupRecord;

        // Reproduces H2A/H2B/HSP90 paralog window inflation across PXD029508, PXD036307, and PXD051809:
        // - ProteinGroup 0 contains leading protein `P04908` (unique peptide `UNIQUELEADK` + shared modified
        //   peptide `AGLQFPVGK(ac)VHR`) AND secondary subset paralog `Q6FI13` (which shares `AGLQFPVGK(ac)VHR`
        //   but has a DIFFERENT flanking N-terminal 31-mer window!).
        // - ProteinGroup 1 (`P99999`, a separate surviving ProteinGroup with its own unique peptide) ALSO
        //   maps to the exact same modified peptide `AGLQFPVGK(ac)VHR` (identical `(PepIds, PosWithinPep)` -> `SameAs [1398]`)!
        // Stock MsLib `[2061] DetermineSites` + `[1398] SameAs` + `[1452] GetSequenceWindows` MUST:
        // 1) Use ONLY `pg.protein_ids[0]` (`GetFirstForwardProteinSequence`) per ProteinGroup — NEVER emitting
        //    secondary subset paralog `Q6FI13`'s divergent 31-mer window!
        // 2) Merge `P04908` (Group 0) and `P99999` (Group 1) via `SameAs` into ONE `ModificationSiteRow`
        //    with exactly 2 proteins (`[P04908, P99999]`) and 2 `sequence_windows_31`!
        let fasta = "\
>sp|P04908|H2A1B_HUMAN Leading
MLEADFLANKAGLQFPVGKVHRUNIQUELEADKR
>sp|Q6FI13|H2A2A_HUMAN SubsetParalogDivergentWindow
MSUBSETDIKAGLQFPVGKVHRR
>sp|P99999|H2AX_HUMAN SeparateGroupSameModSupport
MSEPGROUPRAGLQFPVGKVHROTHERUNIQUER
";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 2,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (mp_idx, mp_entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"AGLQFPVGKVHR" && e.mod_len == 1
            })
            .expect("AGLQFPVGK(ac)VHR");

        let psm = ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 25.0,
                precursor_intensity: 1e7,
                hit: RawPsmHit {
                    scan_number: ScanNumber(101),
                    mod_peptide_idx: mp_idx as u32,
                    peptide_id: mp_entry.peptide_id,
                    score: 110.0,
                    delta_score: 40.0,
                    matched_peaks: 14,
                    theo_neutral_mass: mp_entry.neutral_mass,
                    obs_mz: 675.88,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 12,
                missed_cleavages: 1,
                n_mods: 1,
                pep: 1e-5,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "AGLQFPVGK(1)VHR".to_string(),
                    site_probs: vec![SiteLocalization {
                        residue_offset: 8,
                        prob: 1.0,
                        score_diff: 45.0,
                    }],
                    best_localization_score: 110.0,
                }],
            },
        };

        let pgs = vec![
            ProteinGroupRecord {
                id: 0,
                protein_ids: vec![mq_core::ProteinId(0), mq_core::ProteinId(1)],
                majority_protein_ids: vec![mq_core::ProteinId(0)],
                peptide_ids: vec![mp_entry.peptide_id],
                unique_peptide_count: 1,
                razor_and_unique_peptide_count: 2,
                best_pep: 1e-8,
                score: 110.0,
                q_value: 0.0,
                is_decoy: false,
                is_contaminant: false,
            },
            ProteinGroupRecord {
                id: 1,
                protein_ids: vec![mq_core::ProteinId(2)],
                majority_protein_ids: vec![mq_core::ProteinId(2)],
                peptide_ids: vec![mp_entry.peptide_id],
                unique_peptide_count: 1,
                razor_and_unique_peptide_count: 2,
                best_pep: 1e-8,
                score: 110.0,
                q_value: 0.0,
                is_decoy: false,
                is_contaminant: false,
            },
        ];

        let rows = build_modification_site_table(&[psm], &pgs, &db, &arena, &kac, 0.01);
        assert_eq!(
            rows.len(),
            1,
            "SameAs [1398] must merge Group 0 and Group 1 into 1 site row"
        );
        assert_eq!(
            rows[0].proteins,
            vec![mq_core::ProteinId(0), mq_core::ProteinId(2)],
            "Stock [2061] DetermineSites must include ONLY each merged group's single leading protein (excluding subset paralog Q6FI13 = ProteinId(1)), got {:?}",
            rows[0].proteins
        );
        assert_eq!(rows[0].sequence_windows_31.len(), 2);
        assert!(
            rows[0]
                .sequence_windows_31
                .iter()
                .all(|w| !w.contains("SUBSETDIF")),
            "subset paralog Q6FI13 window must never be emitted, got {:?}",
            rows[0].sequence_windows_31
        );
    }

    #[test]
    fn build_modification_site_table_sorts_and_deduplicates_sequence_windows_stock_1679() {
        use crate::protein_groups::ProteinGroupRecord;

        // Exact Stock `MQL [1679] SiteTable::Fill` (`IL_0423 ArrayUtils.UniqueValues<string>`):
        // Merged multi-group site rows MUST sort `sequence_windows_31` lexicographically and
        // deduplicate identical 31-mer windows, even when `ProteinGroup 0` has a lexicographically
        // larger window (`MZZZZZZZ...`) than `ProteinGroup 1` (`MAAAAAAA...`) and `ProteinGroup 2`
        // shares the exact same 31-mer window as `ProteinGroup 1`!
        let fasta = "\
>sp|P10001|G0_HUMAN Group0LexLarger
MYYYYYYYYYYYYYRKAGLQFPVGRUNIQUEONEK
>sp|P10002|G1_HUMAN Group1LexSmaller
MAAAAAAAAAAAAARKAGLQFPVGRUNIQUETWOK
>sp|P10003|G2_HUMAN Group2DupWindow
MAAAAAAAAAAAAARKAGLQFPVGRUNIQUETHREEK
";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 2,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (mp_idx, mp_entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"KAGLQFPVGR" && e.mod_len == 1
            })
            .expect("K(ac)AGLQFPVGR");

        let psm = ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 20.0,
                precursor_intensity: 1e7,
                hit: RawPsmHit {
                    scan_number: ScanNumber(202),
                    mod_peptide_idx: mp_idx as u32,
                    peptide_id: mp_entry.peptide_id,
                    score: 120.0,
                    delta_score: 40.0,
                    matched_peaks: 12,
                    theo_neutral_mass: mp_entry.neutral_mass,
                    obs_mz: 542.31,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 10,
                missed_cleavages: 1,
                n_mods: 1,
                pep: 1e-6,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "K(1)AGLQFPVGR".to_string(),
                    site_probs: vec![SiteLocalization {
                        residue_offset: 0,
                        prob: 1.0,
                        score_diff: 45.0,
                    }],
                    best_localization_score: 120.0,
                }],
            },
        };

        let make_pg = |id: u32, pid: u32| ProteinGroupRecord {
            id,
            protein_ids: vec![mq_core::ProteinId(pid)],
            majority_protein_ids: vec![mq_core::ProteinId(pid)],
            peptide_ids: vec![mp_entry.peptide_id],
            unique_peptide_count: 1,
            razor_and_unique_peptide_count: 2,
            best_pep: 1e-8,
            score: 120.0,
            q_value: 0.0,
            is_decoy: false,
            is_contaminant: false,
        };
        let pgs = vec![make_pg(0, 0), make_pg(1, 1), make_pg(2, 2)];

        let rows = build_modification_site_table(&[psm], &pgs, &db, &arena, &kac, 0.01);
        assert_eq!(rows.len(), 1);
        let wins = &rows[0].sequence_windows_31;
        assert_eq!(
            wins.len(),
            2,
            "Stock [1679] UniqueValues must deduplicate identical 31-mer windows across merged groups, got {:?}",
            wins
        );
        assert!(
            wins[0] < wins[1] && wins[0].starts_with("MAAAA") && wins[1].starts_with("MYYYY"),
            "Stock [1679] UniqueValues must sort sequence_windows_31 lexicographically, got {:?}",
            wins
        );
    }

    #[test]
    fn determine_sites_includes_unlocalized_target_aa_support_in_same_as_stock_2061() {
        // Exact Stock MaxQuant `MsLib [2061] ProtAssembly::DetermineSites` (reproducing PXD029508 Q5QNW6:47 vs Q96A08:48):
        // - ProteinGroup 0 (`Q5QNW6`) and ProteinGroup 1 (`Q96A08`) both contain modified peptide
        //   `VLK(ac)QVHPDTGISSK` localized at K3 (`prob=1.0`, `score_diff=30.0`), giving both sites
        //   `BestLocScoreDiff >= -1e-7`.
        // - ProteinGroup 0 ALSO contains an identified overlapping modified peptide `EESYSVYVYK(ac)VLK`
        //   whose localized K is `K10` (`prob=1.0`), while `K13` (= the same protein K as K3 of `VLK...`!)
        //   has `prob=0.0, score_diff=-40.0` (unlocalized C-term/secondary K!).
        // - Stock `[2061]` attaches EVERY target-AA occurrence of every modified peptide carrying `mod`
        //   (`GetPositions(seq, 'K')` -> `(peptide_id, pos_in_pep)`) to `Site` BEFORE `SameAs`, so:
        //   1. `Q5QNW6` has support `{(VLK..., 2), (EESY..., 12)}` while `Q96A08` has `{(VLK..., 2)}`:
        //      they MUST remain 2 distinct site rows (NOT merged into 1!).
        //   2. `K14` of `VLKQVHPDTGISSK` only ever has `prob=0.0, score_diff=-30.0` -> MUST NOT be emitted!
        let fasta = "\
>sp|Q5QNW6|H2B2F_HUMAN Histone H2B type 2-F
MPEPAKSAPAPKKGSKKAVTKAQKKDGKKRKRSRKESYSVYVYKVLKQVHPDTGISSKAMGIMNSFVNDIFER
>sp|Q96A08|H2B1A_HUMAN Histone H2B type 1-A
MPEVSSKGATISKKGFKKAVVKTQKKEGKKRKRTRKESYSIYVYKVLKQVHPDTGISSKAMSIMNSFVTDIFER
";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 2,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (vlk_idx, vlk_entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"VLKQVHPDTGISSK" && e.mod_len == 1
            })
            .expect("VLK(ac)QVHPDTGISSK");
        let (esy_idx, esy_entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ESYSVYVYKVLK" && e.mod_len == 1
            })
            .expect("ESYSVYVYK(ac)VLK");

        let psm_vlk = ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 25.0,
                precursor_intensity: 1e7,
                hit: RawPsmHit {
                    scan_number: ScanNumber(8538),
                    mod_peptide_idx: vlk_idx as u32,
                    peptide_id: vlk_entry.peptide_id,
                    score: 166.4,
                    delta_score: 60.0,
                    matched_peaks: 18,
                    theo_neutral_mass: vlk_entry.neutral_mass,
                    obs_mz: 777.94,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 14,
                missed_cleavages: 1,
                n_mods: 1,
                pep: 1e-8,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "VLK(1)QVHPDTGISSK".to_string(),
                    site_probs: vec![SiteLocalization {
                        residue_offset: 2,
                        prob: 1.0,
                        score_diff: 30.0,
                    }],
                    best_localization_score: 166.4,
                }],
            },
        };

        let psm_esy = ValidatedPsm {
            psm_id: 1,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 30.0,
                precursor_intensity: 1e7,
                hit: RawPsmHit {
                    scan_number: ScanNumber(9001),
                    mod_peptide_idx: esy_idx as u32,
                    peptide_id: esy_entry.peptide_id,
                    score: 110.0,
                    delta_score: 40.0,
                    matched_peaks: 14,
                    theo_neutral_mass: esy_entry.neutral_mass,
                    obs_mz: 760.41,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 12,
                missed_cleavages: 1,
                n_mods: 1,
                pep: 1e-6,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "ESYSVYVYK(1)VLK".to_string(),
                    site_probs: vec![SiteLocalization {
                        residue_offset: 8,
                        prob: 1.0,
                        score_diff: 40.0,
                    }],
                    best_localization_score: 110.0,
                }],
            },
        };

        let pgs = vec![
            ProteinGroupRecord {
                id: 0,
                protein_ids: vec![mq_core::ProteinId(0)],
                majority_protein_ids: vec![mq_core::ProteinId(0)],
                peptide_ids: vec![vlk_entry.peptide_id, esy_entry.peptide_id],
                unique_peptide_count: 1,
                razor_and_unique_peptide_count: 2,
                best_pep: 1e-8,
                score: 200.0,
                q_value: 0.0,
                is_decoy: false,
                is_contaminant: false,
            },
            ProteinGroupRecord {
                id: 1,
                protein_ids: vec![mq_core::ProteinId(1)],
                majority_protein_ids: vec![mq_core::ProteinId(1)],
                peptide_ids: vec![vlk_entry.peptide_id],
                unique_peptide_count: 1,
                razor_and_unique_peptide_count: 1,
                best_pep: 1e-8,
                score: 166.4,
                q_value: 0.0,
                is_decoy: false,
                is_contaminant: false,
            },
        ];

        let rows =
            build_modification_site_table(&[psm_vlk, psm_esy], &pgs, &db, &arena, &kac, 0.01);
        // Must emit 3 rows: Q5QNW6:K44 (ESY..K9), Q5QNW6:K47 (VLK..K3 + unlocalized ESY..K12),
        // and Q96A08:K48 (VLK..K3 only — NOT merged with Q5QNW6:K47 because support sets differ!).
        let has_q5_k47 = rows
            .iter()
            .any(|r| r.leading_protein == mq_core::ProteinId(0) && r.leading_position_1based == 47);
        let has_q9_k48 = rows
            .iter()
            .any(|r| r.leading_protein == mq_core::ProteinId(1) && r.leading_position_1based == 48);
        assert!(
            has_q5_k47 && has_q9_k48,
            "Stock [2061] DetermineSites must keep Q5QNW6:47 and Q96A08:48 as separate rows when Q5QNW6:47 has extra unlocalized peptide support, got {:?}",
            rows.iter()
                .map(|r| (r.leading_protein.0, r.leading_position_1based, r.proteins.len()))
                .collect::<Vec<_>>()
        );
        assert_eq!(
            rows.len(),
            3,
            "must emit exactly 3 localized rows (Q5:44, Q5:47, Q9:48) and drop unlocalized K14 sites"
        );
    }

    #[test]
    fn sites_use_stock_indexof_first_occurrence_per_protein_for_repeat_peptides() {
        // Stock MsLib `[2061] ProtAssembly::DetermineSites` maps each peptide onto a protein using
        // `string.IndexOf(pepSeq)` — emitting ONLY the FIRST (minimum `pep_start`) occurrence per
        // protein even in internal-repeat proteins like Q09666 (AHNAK).
        let fasta = ">sp|Q09666|AHNK_HUMAN\nMAAARALPGKDEFGRTTTTRALPGKDEFGR\n";
        let arena = ProteinArena::from_fasta_str(fasta, Some(r">.*\|(.*)\|"), false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 7,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let (entry_idx, entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                let seq = db.peptide(e.peptide_id).unwrap().sequence(&arena);
                seq == b"ALPGKDEFGR" && db.entry_mods(e).iter().any(|m| m.mod_id == kac.id)
            })
            .expect("modified ALPGKDEFGR entry");
        let upep = db.peptide(entry.peptide_id).unwrap();
        assert_eq!(
            upep.protein_occurrences.len(),
            2,
            "sanity: ALPGKDEFGR occurs twice in repeat protein Q09666"
        );

        let psm = ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 25.0,
                precursor_intensity: 1e7,
                hit: RawPsmHit {
                    scan_number: ScanNumber(4001),
                    mod_peptide_idx: entry_idx as u32,
                    peptide_id: entry.peptide_id,
                    score: 120.0,
                    delta_score: 50.0,
                    matched_peaks: 12,
                    theo_neutral_mass: entry.neutral_mass,
                    obs_mz: 570.31,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.2,
                peptide_len: 10,
                missed_cleavages: 1,
                n_mods: 1,
                pep: 1e-6,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: kac.id,
                    probabilities_seq: "ALPGK(1)DEFGR".to_string(),
                    site_probs: vec![SiteLocalization {
                        residue_offset: 4,
                        prob: 1.0,
                        score_diff: 50.0,
                    }],
                    best_localization_score: 120.0,
                }],
            },
        };

        let pgs = vec![ProteinGroupRecord {
            id: 0,
            protein_ids: vec![mq_core::ProteinId(0)],
            majority_protein_ids: vec![mq_core::ProteinId(0)],
            peptide_ids: vec![entry.peptide_id],
            unique_peptide_count: 1,
            razor_and_unique_peptide_count: 1,
            best_pep: 1e-6,
            score: 120.0,
            q_value: 0.0,
            is_decoy: false,
            is_contaminant: false,
        }];

        // With ProteinGroups (`enforce_pg == true`): MUST emit ONLY first occurrence (K at 1-based pos 10, NOT pos 25)
        let rows_pg = build_modification_site_table(
            std::slice::from_ref(&psm),
            &pgs,
            &db,
            &arena,
            &kac,
            0.01,
        );
        assert_eq!(
            rows_pg.len(),
            1,
            "Stock IndexOf must emit only the first occurrence per protein, got positions {:?}",
            rows_pg
                .iter()
                .map(|r| r.leading_position_1based)
                .collect::<Vec<_>>()
        );
        assert_eq!(rows_pg[0].leading_position_1based, 10);
        assert_eq!(
            rows_pg[0].positions_1based,
            vec![10],
            "enforce_pg path must also deduplicate repeat occurrences to first position per protein"
        );

        // Standalone (`protein_groups == []`) fallback: MUST also keep only first occurrence per protein
        let rows_standalone = build_modification_site_table(&[psm], &[], &db, &arena, &kac, 0.01);
        assert_eq!(rows_standalone.len(), 1);
        assert_eq!(
            rows_standalone[0].positions_1based,
            vec![10],
            "standalone fallback must also deduplicate repeat occurrences to first position per protein"
        );
    }

    #[test]
    fn determine_sites_admits_sub_0_5_prob_sites_when_score_diff_ge_zero_stock_2061() {
        // Exact Stock MaxQuant `MsLib [2061] ProtAssembly::DetermineSites` (`IL_024c..026b`):
        // Site inclusion is gated strictly on `BestLocScoreDiff >= -1e-7` (NO `prob >= 0.5` cutoff!).
        // On a 3-way tied Phospho (STY) peptide (`SSSPR`, prob = 1/3 each, score_diff = 0.0) and a
        // 3-site peptide whose winning site has prob = 0.45, score_diff = +0.4 (losers score_diff < 0),
        // Stock emits ALL `score_diff >= -1e-7` sites and rejects ONLY `score_diff < -1e-7` sites.
        let fasta = ">sp|P50001|PHOS_HUMAN\nMAAAAASSSPRGGGGGSSTPR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let phos = reg.get_by_title("Phospho (STY)").unwrap().clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            variable_mods: vec![phos.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (e1_idx, e1) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"AAAAASSSPR" && e.mod_len == 1
            })
            .expect("AAAAASSSPR 1-Phospho");
        let (e2_idx, e2) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"GGGGGSSTPR" && e.mod_len == 1
            })
            .expect("GGGGGSSTPR 1-Phospho");

        let psm_tie = ValidatedPsm {
            psm_id: 0,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 10.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(101),
                    mod_peptide_idx: e1_idx as u32,
                    peptide_id: e1.peptide_id,
                    score: 90.0,
                    delta_score: 40.0,
                    matched_peaks: 10,
                    theo_neutral_mass: e1.neutral_mass,
                    obs_mz: 500.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 10,
                missed_cleavages: 0,
                n_mods: 1,
                pep: 1e-6,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: phos.id,
                    probabilities_seq: "AAAAAS(0.333)S(0.333)S(0.333)PR".to_string(),
                    site_probs: vec![
                        SiteLocalization {
                            residue_offset: 5,
                            prob: 1.0 / 3.0,
                            score_diff: 0.0,
                        },
                        SiteLocalization {
                            residue_offset: 6,
                            prob: 1.0 / 3.0,
                            score_diff: 0.0,
                        },
                        SiteLocalization {
                            residue_offset: 7,
                            prob: 1.0 / 3.0,
                            score_diff: 0.0,
                        },
                    ],
                    best_localization_score: 90.0,
                }],
            },
        };
        let psm_win45 = ValidatedPsm {
            psm_id: 1,
            candidate: PsmCandidate {
                raw_file_idx: 0,
                rt_min: 12.0,
                precursor_intensity: 1e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(102),
                    mod_peptide_idx: e2_idx as u32,
                    peptide_id: e2.peptide_id,
                    score: 88.0,
                    delta_score: 35.0,
                    matched_peaks: 10,
                    theo_neutral_mass: e2.neutral_mass,
                    obs_mz: 480.0,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: true,
                mass_error_ppm: 0.1,
                peptide_len: 10,
                missed_cleavages: 0,
                n_mods: 1,
                pep: 1e-6,
                q_value: 0.0,
                localizations: vec![LocalizationResult {
                    mod_id: phos.id,
                    probabilities_seq: "GGGGGS(0.45)S(0.30)T(0.25)PR".to_string(),
                    site_probs: vec![
                        SiteLocalization {
                            residue_offset: 5,
                            prob: 0.45,
                            score_diff: 1.76,
                        },
                        SiteLocalization {
                            residue_offset: 6,
                            prob: 0.30,
                            score_diff: -1.76,
                        },
                        SiteLocalization {
                            residue_offset: 7,
                            prob: 0.25,
                            score_diff: -2.55,
                        },
                    ],
                    best_localization_score: 88.0,
                }],
            },
        };
        let pgs = vec![ProteinGroupRecord {
            id: 0,
            protein_ids: vec![mq_core::ProteinId(0)],
            majority_protein_ids: vec![mq_core::ProteinId(0)],
            peptide_ids: vec![e1.peptide_id, e2.peptide_id],
            unique_peptide_count: 2,
            razor_and_unique_peptide_count: 2,
            best_pep: 1e-6,
            score: 178.0,
            q_value: 0.0,
            is_decoy: false,
            is_contaminant: false,
        }];

        let rows =
            build_modification_site_table(&[psm_tie, psm_win45], &pgs, &db, &arena, &phos, 0.01);
        let mut pos: Vec<u32> = rows.iter().map(|r| r.leading_position_1based).collect();
        pos.sort_unstable();
        // M(1) AAAAA(2..6) S(7) S(8) S(9) PR(10..11) GGGGG(12..16) S(17) S(18) T(19) PR(20..21)
        assert_eq!(
            pos,
            vec![7, 8, 9, 17],
            "Stock [2061] DetermineSites must emit 3-way tied 0.333 sites (7,8,9) AND 0.45 winner (17) while dropping negative score_diff (18,19), got {:?}",
            pos
        );
    }

    #[test]
    fn filter_sites_evaluates_site_fdr_independently_per_amino_acid_stock_2046_2050() {
        // Exact Stock MaxQuant `MsLib [2046] FilterSites` -> `[2049] GetAa2Ind` -> `[2050] GetValidSites` -> `[2051] GetValidsScores`:
        // Site FDR is evaluated INDEPENDENTLY for each modified amino acid (e.g. K vs R in Methyl (KR),
        // or S vs T vs Y in Phospho (STY)).
        // 260 clean Serine ('S') sites MUST NEVER subsidize 5 noisy Tyrosine ('Y') target sites ranked
        // behind 2 'Y' decoys (`2/5 = 40% > 1%`), even though pooled `2/265 = 0.75% <= 1%`!
        let alphabet = *b"ADEFGHILNQ";
        let make_tag = |idx: usize| -> String {
            let mut n = idx;
            let mut buf = [b'A'; 4];
            for slot in &mut buf {
                *slot = alphabet[n % 10];
                n /= 10;
            }
            String::from_utf8(buf.to_vec()).unwrap()
        };

        let mut fasta = String::new();
        let mut s_seqs: Vec<Vec<u8>> = Vec::new();
        for i in 0..260_usize {
            let tag = make_tag(i);
            let pep = format!("AA{tag}SPR");
            fasta.push_str(&format!(">sp|S{i:04}|SPROT_{i}\nM{pep}\n"));
            s_seqs.push(pep.into_bytes());
        }
        let mut y_seqs: Vec<Vec<u8>> = Vec::new();
        for i in 0..5_usize {
            let tag = make_tag(500 + i);
            let pep = format!("AA{tag}YPR");
            fasta.push_str(&format!(">sp|Y{i:04}|YPROT_{i}\nM{pep}\n"));
            y_seqs.push(pep.into_bytes());
        }
        // Build with decoy_special_aas=Some(b"KR") so REV__ proteins exist in the arena and database
        let arena = ProteinArena::from_fasta_str(&fasta, None, false, Some(b"KR")).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let phos = reg.get_by_title("Phospho (STY)").unwrap().clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            variable_mods: vec![phos.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let mut psms: Vec<ValidatedPsm> = Vec::new();
        let mut pgs: Vec<ProteinGroupRecord> = Vec::new();

        // Map peptide sequences -> (entry_idx, entry, protein_id, is_decoy)
        let mut fwd_s_entries = Vec::new();
        let mut fwd_y_entries = Vec::new();
        let mut rev_y_entries = Vec::new();
        for (e_idx, e) in db.entries.iter().enumerate() {
            if e.mod_len != 1 {
                continue;
            }
            let Some(upep) = db.peptide(e.peptide_id) else {
                continue;
            };
            let seq = upep.sequence(&arena);
            let Some(&(pid, _)) = upep.protein_occurrences.first() else {
                continue;
            };
            let is_dec = arena.protein(pid).is_some_and(|m| m.is_decoy);
            if !is_dec && seq.contains(&b'S') && seq.starts_with(b"AA") {
                fwd_s_entries.push((e_idx, e, pid, seq.iter().position(|&b| b == b'S').unwrap()));
            } else if !is_dec && seq.contains(&b'Y') && seq.starts_with(b"AA") {
                fwd_y_entries.push((e_idx, e, pid, seq.iter().position(|&b| b == b'Y').unwrap()));
            } else if is_dec && seq.contains(&b'Y') {
                rev_y_entries.push((e_idx, e, pid, seq.iter().position(|&b| b == b'Y').unwrap()));
            }
        }
        assert_eq!(fwd_s_entries.len(), 260);
        assert_eq!(fwd_y_entries.len(), 5);
        assert!(rev_y_entries.len() >= 2);

        let mut add_site_psm = |e_idx: usize,
                                e: &mq_core::ModPeptideEntry,
                                pid: mq_core::ProteinId,
                                res_off: usize,
                                is_decoy: bool,
                                pep: f64| {
            let psm_id = psms.len() as u32;
            let pg_id = pgs.len() as u32;
            psms.push(ValidatedPsm {
                psm_id,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 10.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(1 + psm_id),
                        mod_peptide_idx: e_idx as u32,
                        peptide_id: e.peptide_id,
                        score: 100.0 - pep * 1000.0,
                        delta_score: 40.0,
                        matched_peaks: 10,
                        theo_neutral_mass: e.neutral_mass,
                        obs_mz: 500.0,
                        charge: 2,
                        is_second_peptide: false,
                    },
                    is_decoy,
                    is_contaminant: false,
                    is_modified: true,
                    mass_error_ppm: 0.1,
                    peptide_len: 9,
                    missed_cleavages: 0,
                    n_mods: 1,
                    pep,
                    q_value: 0.0,
                    localizations: vec![LocalizationResult {
                        mod_id: phos.id,
                        probabilities_seq: "SEQ(1)".to_string(),
                        site_probs: vec![SiteLocalization {
                            residue_offset: res_off,
                            prob: 1.0,
                            score_diff: 50.0,
                        }],
                        best_localization_score: 100.0,
                    }],
                },
            });
            pgs.push(ProteinGroupRecord {
                id: pg_id,
                protein_ids: vec![pid],
                majority_protein_ids: vec![pid],
                peptide_ids: vec![e.peptide_id],
                unique_peptide_count: 1,
                razor_and_unique_peptide_count: 1,
                best_pep: pep,
                score: 100.0,
                q_value: 0.0,
                is_decoy,
                is_contaminant: false,
            });
        };

        // 250 clean S targets at PEP 0.0001..0.0040
        for (i, &(e_idx, e, pid, off)) in fwd_s_entries[..250].iter().enumerate() {
            add_site_psm(
                e_idx,
                e,
                pid,
                off,
                false,
                0.0001 + (i as f64) * (0.0039 / 249.0),
            );
        }
        // 2 Y decoys at PEP 0.0050, 0.0060
        for (i, &(e_idx, e, pid, off)) in rev_y_entries[..2].iter().enumerate() {
            add_site_psm(e_idx, e, pid, off, true, 0.0050 + (i as f64) * 0.0010);
        }
        // 5 noisy Y targets behind the 2 Y decoys at PEP 0.0070..0.0110 (Y-only FDR = 2/5 = 40% > 1%)
        for (i, &(e_idx, e, pid, off)) in fwd_y_entries.iter().enumerate() {
            add_site_psm(e_idx, e, pid, off, false, 0.0070 + (i as f64) * 0.0010);
        }
        // 10 more clean S targets at PEP 0.0120..0.0130 (pooled FDR = 2/265 = 0.75% <= 1%!)
        for (i, &(e_idx, e, pid, off)) in fwd_s_entries[250..260].iter().enumerate() {
            add_site_psm(e_idx, e, pid, off, false, 0.0120 + (i as f64) * 0.0001);
        }

        let rows = build_modification_site_table(&psms, &pgs, &db, &arena, &phos, 0.01);
        let s_targets = rows
            .iter()
            .filter(|r| !r.is_decoy && r.amino_acid == 'S')
            .count();
        let y_targets = rows
            .iter()
            .filter(|r| !r.is_decoy && r.amino_acid == 'Y')
            .count();
        let y_decoys = rows
            .iter()
            .filter(|r| r.is_decoy && r.amino_acid == 'Y')
            .count();

        assert_eq!(
            s_targets, 260,
            "All 260 clean S sites must pass S-only 1% FDR"
        );
        assert_eq!(
            y_targets, 0,
            "Per-AA Site FDR [2046/2050] must reject all 5 Y targets behind 2 Y decoys (2/5 = 40% > 1%), got {y_targets}"
        );
        assert_eq!(
            y_decoys, 0,
            "Per-AA Site FDR must reject both Y decoys, got {y_decoys}"
        );
    }
}
