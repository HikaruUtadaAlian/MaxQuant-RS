use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use mq_core::{
    DatabaseIndex, IsobaricLabelInfo, ModificationDef, ModificationRegistry, MqPar, PeptideId,
    ProteinArena, ProteinId,
};
use mq_fdr::{ModificationSiteRow, ProteinGroupRecord, ValidatedPsm};
use mq_quant::ReporterQuant;
use rustc_hash::{FxHashMap, FxHashSet};

pub struct TableWriteContext<'a> {
    pub mqpar: &'a MqPar,
    pub arena: &'a ProteinArena,
    pub reg: &'a ModificationRegistry,
    pub main_db: &'a DatabaseIndex,
    pub run_names: &'a [String],
    pub run_submitted_ms2: &'a [usize],
    pub experiments: &'a [String],
    pub isobaric_channels: &'a [IsobaricLabelInfo],
    pub validated_psms: &'a [ValidatedPsm],
    pub psm_ms1_intensities: &'a [f64],
    pub psm_ms1_feature_ids: &'a [Option<(usize, u32)>],
    pub psm_reporters: &'a [Option<ReporterQuant>],
    pub protein_groups: &'a [ProteinGroupRecord],
    pub protein_lfq_by_exp: &'a [Vec<f64>],
}

fn build_export_id_maps(
    validated_psms: &[ValidatedPsm],
) -> (FxHashMap<PeptideId, u32>, FxHashMap<u32, u32>) {
    let mut pep_keys: Vec<PeptideId> = validated_psms
        .iter()
        .map(|v| v.candidate.hit.peptide_id)
        .collect();
    pep_keys.sort_unstable_by_key(|k| k.0);
    pep_keys.dedup();
    let pep_map: FxHashMap<PeptideId, u32> = pep_keys
        .into_iter()
        .enumerate()
        .map(|(i, k)| (k, i as u32))
        .collect();

    let mut mpep_keys: Vec<u32> = validated_psms
        .iter()
        .map(|v| v.candidate.hit.mod_peptide_idx)
        .collect();
    mpep_keys.sort_unstable();
    mpep_keys.dedup();
    let mpep_map: FxHashMap<u32, u32> = mpep_keys
        .into_iter()
        .enumerate()
        .map(|(i, k)| (k, i as u32))
        .collect();

    (pep_map, mpep_map)
}

#[inline]
fn psm_feature_dedup_key(
    ctx: &TableWriteContext<'_>,
    p_idx: usize,
    vpsm: &ValidatedPsm,
) -> (usize, u32, bool) {
    if let Some(Some((r_idx, fid))) = ctx.psm_ms1_feature_ids.get(p_idx) {
        (*r_idx, *fid, true)
    } else {
        (
            vpsm.candidate.raw_file_idx,
            vpsm.candidate.hit.scan_number.0,
            false,
        )
    }
}

fn join_accessions(arena: &ProteinArena, pids: &[ProteinId]) -> String {
    let mut out = String::new();
    for (i, &pid) in pids.iter().enumerate() {
        if i > 0 {
            out.push(';');
        }
        if let Some(m) = arena.protein(pid) {
            out.push_str(&m.accession);
        }
    }
    out
}

fn join_genes(arena: &ProteinArena, pids: &[ProteinId]) -> String {
    let mut seen: Vec<&str> = Vec::new();
    for &pid in pids {
        if let Some(g) = arena.protein(pid).and_then(|m| m.gene_name.as_deref()) {
            if !g.is_empty() && !seen.contains(&g) {
                seen.push(g);
            }
        }
    }
    seen.join(";")
}

fn join_headers(arena: &ProteinArena, pids: &[ProteinId]) -> String {
    let mut out = String::new();
    for (i, &pid) in pids.iter().enumerate() {
        if i > 0 {
            out.push(';');
        }
        if let Some(m) = arena.protein(pid) {
            out.push_str(&m.header);
        }
    }
    out
}

fn format_modified_sequence(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    reg: &ModificationRegistry,
    mod_peptide_idx: u32,
) -> (String, String) {
    let Some(entry) = db.entries.get(mod_peptide_idx as usize) else {
        return ("Unmodified".to_string(), "__".to_string());
    };
    let seq = db.peptide_sequence(arena, entry.peptide_id);
    let placements = db.entry_mods(entry);
    if placements.is_empty() {
        let mut s = String::with_capacity(seq.len() + 2);
        s.push('_');
        s.push_str(&String::from_utf8_lossy(seq));
        s.push('_');
        return ("Unmodified".to_string(), s);
    }

    let mut mod_counts: FxHashMap<&str, usize> = FxHashMap::default();
    for p in placements {
        if let Some(def) = reg.get_by_id(p.mod_id) {
            *mod_counts.entry(def.title.as_str()).or_insert(0) += 1;
        }
    }
    let mut mod_names: Vec<(&str, usize)> = mod_counts.into_iter().collect();
    mod_names.sort_by_key(|x| x.0);
    let mods_label = mod_names
        .iter()
        .map(|&(name, cnt)| {
            if cnt > 1 {
                format!("{cnt} {name}")
            } else {
                name.to_string()
            }
        })
        .collect::<Vec<_>>()
        .join(",");

    let mut mod_seq = String::with_capacity(seq.len() + placements.len() * 14 + 2);
    mod_seq.push('_');
    for p in placements {
        if p.pos == 254 {
            if let Some(def) = reg.get_by_id(p.mod_id) {
                mod_seq.push('(');
                mod_seq.push_str(&def.title);
                mod_seq.push(')');
            }
        }
    }
    for (idx, &aa) in seq.iter().enumerate() {
        mod_seq.push(aa as char);
        for p in placements {
            if p.pos as usize == idx {
                if let Some(def) = reg.get_by_id(p.mod_id) {
                    mod_seq.push('(');
                    mod_seq.push_str(&def.title);
                    mod_seq.push(')');
                }
            }
        }
    }
    for p in placements {
        if p.pos == 255 {
            if let Some(def) = reg.get_by_id(p.mod_id) {
                mod_seq.push('(');
                mod_seq.push_str(&def.title);
                mod_seq.push(')');
            }
        }
    }
    mod_seq.push('_');

    (mods_label, mod_seq)
}

pub fn write_modification_sites_table(
    txt_dir: &Path,
    mod_def: &ModificationDef,
    rows: &[ModificationSiteRow],
    ctx: &TableWriteContext<'_>,
) -> Result<std::path::PathBuf> {
    fs::create_dir_all(txt_dir)?;
    let filename = format!("{}Sites.txt", mod_def.title);
    let out_path = txt_dir.join(filename);
    let mut w = BufWriter::with_capacity(256 * 1024, File::create(&out_path)?);

    let n_ch = ctx.isobaric_channels.len();
    write!(
        w,
        "Proteins\tPositions within proteins\tLeading proteins\tProtein\tPosition\tProtein names\tGene names\tFasta headers\tLocalization prob\tScore diff\tPEP\tScore\tDelta score\tScore for localization\tMass error [ppm]\tAmino acid\tSequence window\tModification window\tPeptide window coverage\t{} Probabilities\tCharge\tIntensity\tIntensity___1\tIntensity___2\tIntensity___3",
        mod_def.title
    )?;
    for exp in ctx.experiments {
        write!(
            w,
            "\tIntensity {exp}\tIntensity {exp}___1\tIntensity {exp}___2\tIntensity {exp}___3"
        )?;
    }
    for c in 1..=n_ch {
        write!(w, "\tReporter intensity corrected {c}")?;
    }
    for c in 1..=n_ch {
        write!(w, "\tReporter intensity {c}")?;
    }
    writeln!(
        w,
        "\tReverse\tPotential contaminant\tid\tPeptide IDs\tMod. peptide IDs\tMS/MS IDs\tBest localization MS/MS ID\tBest localization raw file\tBest localization scan number"
    )?;

    let (pep_export_map, mod_pep_export_map) = build_export_id_maps(ctx.validated_psms);

    for row in rows {
        let prots_str = join_accessions(ctx.arena, &row.proteins);
        let pos_str = row
            .positions_1based
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(";");
        let lead_acc = ctx
            .arena
            .protein(row.leading_protein)
            .map(|m| m.accession.as_str())
            .unwrap_or("");
        let prot_name = ctx
            .arena
            .protein(row.leading_protein)
            .map(|m| m.header.as_str())
            .unwrap_or("");
        let genes_str = join_genes(ctx.arena, &row.proteins);
        let headers_str = join_headers(ctx.arena, &row.proteins);
        let windows_str = row.sequence_windows_31.join(";");
        let first_win = row
            .sequence_windows_31
            .first()
            .map(String::as_str)
            .unwrap_or("");

        let mut total_int = 0.0_f64;
        let mut mult_int = [0.0_f64; 3];
        let mut exp_int = vec![0.0_f64; ctx.experiments.len()];
        let mut exp_mult_int = vec![[0.0_f64; 3]; ctx.experiments.len()];
        let mut rep_corr = vec![0.0_f64; n_ch];
        let mut rep_raw = vec![0.0_f64; n_ch];
        let mut pep_ids: Vec<u32> = Vec::new();
        let mut mod_pep_ids: Vec<u32> = Vec::new();
        let mut msms_ids: Vec<u32> = Vec::new();
        let mut seen_site_feats: FxHashSet<(usize, u32, bool)> = FxHashSet::default();

        for &p_idx in &row.supporting_psm_indices {
            let Some(vpsm) = ctx.validated_psms.get(p_idx) else {
                continue;
            };
            let int_v = ctx.psm_ms1_intensities.get(p_idx).copied().unwrap_or(0.0);
            let fkey = psm_feature_dedup_key(ctx, p_idx, vpsm);
            if seen_site_feats.insert(fkey) {
                total_int += int_v;
                let raw_idx = vpsm.candidate.raw_file_idx;
                if raw_idx < exp_int.len() {
                    exp_int[raw_idx] += int_v;
                }
            }
            if let Some(Some(rq)) = ctx.psm_reporters.get(p_idx) {
                for c in 0..n_ch.min(rq.corrected.len()) {
                    rep_corr[c] += rq.corrected[c];
                    rep_raw[c] += rq.raw[c];
                }
            }
            let pid_export = pep_export_map
                .get(&vpsm.candidate.hit.peptide_id)
                .copied()
                .unwrap_or(vpsm.candidate.hit.peptide_id.0);
            if !pep_ids.contains(&pid_export) {
                pep_ids.push(pid_export);
            }
            let mpid_export = mod_pep_export_map
                .get(&vpsm.candidate.hit.mod_peptide_idx)
                .copied()
                .unwrap_or(vpsm.candidate.hit.mod_peptide_idx);
            if !mod_pep_ids.contains(&mpid_export) {
                mod_pep_ids.push(mpid_export);
            }
            msms_ids.push(vpsm.psm_id);
        }

        for (b_idx, bucket) in row.multiplicity_psm_indices.iter().enumerate() {
            let mut seen_bucket_feats: FxHashSet<(usize, u32, bool)> = FxHashSet::default();
            for &p_idx in bucket {
                if let Some(vpsm) = ctx.validated_psms.get(p_idx) {
                    let fkey = psm_feature_dedup_key(ctx, p_idx, vpsm);
                    if seen_bucket_feats.insert(fkey) {
                        let int_v = ctx.psm_ms1_intensities.get(p_idx).copied().unwrap_or(0.0);
                        mult_int[b_idx] += int_v;
                        let raw_idx = vpsm.candidate.raw_file_idx;
                        if raw_idx < exp_mult_int.len() {
                            exp_mult_int[raw_idx][b_idx] += int_v;
                        }
                    }
                }
            }
        }

        let best_raw_name = ctx
            .run_names
            .get(row.best_psm_raw_idx)
            .map(String::as_str)
            .unwrap_or("");
        let best_msms_id = ctx
            .validated_psms
            .get(row.best_psm_idx)
            .map_or(0, |v| v.psm_id);

        write!(
            w,
            "{prots_str}\t{pos_str}\t{lead_acc}\t{lead_acc}\t{}\t{prot_name}\t{genes_str}\t{headers_str}\t{:.6}\t{:.4}\t{:.6e}\t{:.4}\t{:.4}\t{:.4}\t{:.4}\t{}\t{windows_str}\t{first_win}\t{first_win}\t{}\t{}\t{:.0}\t{:.0}\t{:.0}\t{:.0}",
            row.leading_position_1based,
            row.localization_prob,
            row.score_diff,
            row.pep,
            row.score,
            row.delta_score,
            row.best_localization_score,
            row.best_mass_error_ppm,
            row.amino_acid,
            row.best_probabilities_seq,
            row.best_charge,
            total_int,
            mult_int[0],
            mult_int[1],
            mult_int[2],
        )?;

        for e_idx in 0..ctx.experiments.len() {
            write!(
                w,
                "\t{:.0}\t{:.0}\t{:.0}\t{:.0}",
                exp_int[e_idx],
                exp_mult_int[e_idx][0],
                exp_mult_int[e_idx][1],
                exp_mult_int[e_idx][2]
            )?;
        }
        for &val in &rep_corr {
            write!(w, "\t{val:.2}")?;
        }
        for &val in &rep_raw {
            write!(w, "\t{val:.2}")?;
        }

        let rev_flag = if row.is_decoy { "+" } else { "" };
        let con_flag = if row.is_contaminant { "+" } else { "" };
        let pep_ids_str = pep_ids
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(";");
        let mod_pep_ids_str = mod_pep_ids
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(";");
        let msms_ids_str = msms_ids
            .iter()
            .map(u32::to_string)
            .collect::<Vec<_>>()
            .join(";");

        writeln!(
            w,
            "\t{rev_flag}\t{con_flag}\t{}\t{pep_ids_str}\t{mod_pep_ids_str}\t{msms_ids_str}\t{best_msms_id}\t{best_raw_name}\t{}",
            row.site_id,
            row.best_psm_scan.0
        )?;
    }

    w.flush()?;
    Ok(out_path)
}

pub fn write_standard_tables(txt_dir: &Path, ctx: &TableWriteContext<'_>) -> Result<()> {
    fs::create_dir_all(txt_dir)?;
    let n_ch = ctx.isobaric_channels.len();

    // 1. msms.txt & evidence.txt
    {
        let mut w_msms =
            BufWriter::with_capacity(256 * 1024, File::create(txt_dir.join("msms.txt"))?);
        let mut w_ev =
            BufWriter::with_capacity(256 * 1024, File::create(txt_dir.join("evidence.txt"))?);

        write!(
            w_msms,
            "Raw file\tScan number\tSequence\tLength\tMissed cleavages\tModifications\tModified sequence\tm/z\tMass\tCharge\tMass error [ppm]\tRetention time\tPEP\tScore\tDelta score\tMatches\tIntensity\tProteins\tGene names"
        )?;
        for c in 1..=n_ch {
            write!(w_msms, "\tReporter intensity corrected {c}")?;
        }
        writeln!(w_msms, "\tReverse\tPotential contaminant\tid")?;

        write!(
            w_ev,
            "Sequence\tLength\tModifications\tModified sequence\tMissed cleavages\tProteins\tGene names\tExperiment\tRaw file\tCharge\tm/z\tMass\tMass error [ppm]\tRetention time\tPEP\tMS/MS scan number\tScore\tDelta score\tIntensity"
        )?;
        for c in 1..=n_ch {
            write!(w_ev, "\tReporter intensity corrected {c}")?;
        }
        writeln!(w_ev, "\tReverse\tPotential contaminant\tid")?;

        for (idx, vpsm) in ctx.validated_psms.iter().enumerate() {
            let c = &vpsm.candidate;
            let raw_name = ctx
                .run_names
                .get(c.raw_file_idx)
                .map(String::as_str)
                .unwrap_or("");
            let exp_name = ctx
                .experiments
                .get(c.raw_file_idx)
                .map(String::as_str)
                .unwrap_or(raw_name);
            let seq_bytes = ctx.main_db.peptide_sequence(ctx.arena, c.hit.peptide_id);
            let seq_str = String::from_utf8_lossy(seq_bytes);
            let (mods_label, mod_seq) =
                format_modified_sequence(ctx.main_db, ctx.arena, ctx.reg, c.hit.mod_peptide_idx);
            let prots: Vec<ProteinId> = ctx
                .main_db
                .peptide(c.hit.peptide_id)
                .map(|up| {
                    up.protein_occurrences
                        .iter()
                        .map(|x| x.0)
                        .filter(|&pid| {
                            ctx.arena
                                .protein(pid)
                                .map(|m| m.is_decoy == c.is_decoy)
                                .unwrap_or(false)
                        })
                        .collect()
                })
                .unwrap_or_default();
            let prots_str = join_accessions(ctx.arena, &prots);
            let genes_str = join_genes(ctx.arena, &prots);
            let int_v = ctx.psm_ms1_intensities.get(idx).copied().unwrap_or(0.0);
            let rev_flag = if c.is_decoy { "+" } else { "" };
            let con_flag = if c.is_contaminant { "+" } else { "" };

            write!(
                w_msms,
                "{raw_name}\t{}\t{seq_str}\t{}\t{}\t{mods_label}\t{mod_seq}\t{:.5}\t{:.5}\t{}\t{:.4}\t{:.3}\t{:.6e}\t{:.4}\t{:.4}\t{}\t{:.0}\t{prots_str}\t{genes_str}",
                c.hit.scan_number.0,
                c.peptide_len,
                c.missed_cleavages,
                c.hit.obs_mz,
                c.hit.theo_neutral_mass,
                c.hit.charge,
                c.mass_error_ppm,
                c.rt_min,
                c.pep,
                c.hit.score,
                c.hit.delta_score,
                c.hit.matched_peaks,
                int_v
            )?;
            if let Some(Some(rq)) = ctx.psm_reporters.get(idx) {
                for ch in 0..n_ch {
                    let v = rq.corrected.get(ch).copied().unwrap_or(0.0);
                    write!(w_msms, "\t{v:.2}")?;
                }
            } else {
                for _ in 0..n_ch {
                    write!(w_msms, "\t0")?;
                }
            }
            writeln!(w_msms, "\t{rev_flag}\t{con_flag}\t{}", vpsm.psm_id)?;

            write!(
                w_ev,
                "{seq_str}\t{}\t{mods_label}\t{mod_seq}\t{}\t{prots_str}\t{genes_str}\t{exp_name}\t{raw_name}\t{}\t{:.5}\t{:.5}\t{:.4}\t{:.3}\t{:.6e}\t{}\t{:.4}\t{:.4}\t{:.0}",
                c.peptide_len,
                c.missed_cleavages,
                c.hit.charge,
                c.hit.obs_mz,
                c.hit.theo_neutral_mass,
                c.mass_error_ppm,
                c.rt_min,
                c.pep,
                c.hit.scan_number.0,
                c.hit.score,
                c.hit.delta_score,
                int_v
            )?;
            if let Some(Some(rq)) = ctx.psm_reporters.get(idx) {
                for ch in 0..n_ch {
                    let v = rq.corrected.get(ch).copied().unwrap_or(0.0);
                    write!(w_ev, "\t{v:.2}")?;
                }
            } else {
                for _ in 0..n_ch {
                    write!(w_ev, "\t0")?;
                }
            }
            writeln!(w_ev, "\t{rev_flag}\t{con_flag}\t{}", vpsm.psm_id)?;
        }
        w_msms.flush()?;
        w_ev.flush()?;
    }

    // 2. peptides.txt & modificationSpecificPeptides.txt (deduplicating MS1 features across repeated MS2 triggers: C6)
    {
        let mut by_pep: FxHashMap<PeptideId, (f64, f64, f64, usize, bool, bool)> =
            FxHashMap::default();
        let mut by_mod_pep: FxHashMap<u32, (f64, f64, f64, usize, bool, bool)> =
            FxHashMap::default();
        let mut seen_pep_feats: FxHashSet<(PeptideId, usize, u32, bool)> = FxHashSet::default();
        let mut seen_mpep_feats: FxHashSet<(u32, usize, u32, bool)> = FxHashSet::default();

        for (idx, vpsm) in ctx.validated_psms.iter().enumerate() {
            let c = &vpsm.candidate;
            let int_v = ctx.psm_ms1_intensities.get(idx).copied().unwrap_or(0.0);
            let fkey = psm_feature_dedup_key(ctx, idx, vpsm);
            let pep_int_add = if seen_pep_feats.insert((c.hit.peptide_id, fkey.0, fkey.1, fkey.2)) {
                int_v
            } else {
                0.0
            };
            let mpep_int_add =
                if seen_mpep_feats.insert((c.hit.mod_peptide_idx, fkey.0, fkey.1, fkey.2)) {
                    int_v
                } else {
                    0.0
                };
            by_pep
                .entry(c.hit.peptide_id)
                .and_modify(|e| {
                    e.0 = e.0.min(c.pep);
                    e.1 = e.1.max(c.hit.score);
                    e.2 += pep_int_add;
                    e.3 += 1;
                })
                .or_insert((
                    c.pep,
                    c.hit.score,
                    pep_int_add,
                    1,
                    c.is_decoy,
                    c.is_contaminant,
                ));

            by_mod_pep
                .entry(c.hit.mod_peptide_idx)
                .and_modify(|e| {
                    e.0 = e.0.min(c.pep);
                    e.1 = e.1.max(c.hit.score);
                    e.2 += mpep_int_add;
                    e.3 += 1;
                })
                .or_insert((
                    c.pep,
                    c.hit.score,
                    mpep_int_add,
                    1,
                    c.is_decoy,
                    c.is_contaminant,
                ));
        }

        let mut w_pep = BufWriter::new(File::create(txt_dir.join("peptides.txt"))?);
        writeln!(
            w_pep,
            "Sequence\tLength\tMissed cleavages\tProteins\tGene names\tPEP\tScore\tMS/MS Count\tIntensity\tReverse\tPotential contaminant\tid"
        )?;
        let mut pep_keys: Vec<PeptideId> = by_pep.keys().copied().collect();
        pep_keys.sort_unstable_by_key(|k| k.0);
        for (row_id, pid) in pep_keys.into_iter().enumerate() {
            let (pep, score, int_v, cnt, is_dec, is_con) = by_pep[&pid];
            let Some(up) = ctx.main_db.peptide(pid) else {
                continue;
            };
            let seq_str = String::from_utf8_lossy(up.sequence(ctx.arena));
            let prots: Vec<ProteinId> = up
                .protein_occurrences
                .iter()
                .map(|x| x.0)
                .filter(|&pr| {
                    ctx.arena
                        .protein(pr)
                        .map(|m| m.is_decoy == is_dec)
                        .unwrap_or(false)
                })
                .collect();
            writeln!(
                w_pep,
                "{seq_str}\t{}\t{}\t{}\t{}\t{pep:.6e}\t{score:.4}\t{cnt}\t{int_v:.0}\t{}\t{}\t{row_id}",
                up.len,
                up.missed_cleavages,
                join_accessions(ctx.arena, &prots),
                join_genes(ctx.arena, &prots),
                if is_dec { "+" } else { "" },
                if is_con { "+" } else { "" }
            )?;
        }
        w_pep.flush()?;

        let mut w_mpep = BufWriter::new(File::create(
            txt_dir.join("modificationSpecificPeptides.txt"),
        )?);
        writeln!(
            w_mpep,
            "Sequence\tModifications\tModified sequence\tMass\tPEP\tScore\tMS/MS Count\tIntensity\tReverse\tPotential contaminant\tid"
        )?;
        let mut mpep_keys: Vec<u32> = by_mod_pep.keys().copied().collect();
        mpep_keys.sort_unstable();
        for (row_id, mp_idx) in mpep_keys.into_iter().enumerate() {
            let (pep, score, int_v, cnt, is_dec, is_con) = by_mod_pep[&mp_idx];
            let Some(entry) = ctx.main_db.entries.get(mp_idx as usize) else {
                continue;
            };
            let seq_str =
                String::from_utf8_lossy(ctx.main_db.peptide_sequence(ctx.arena, entry.peptide_id));
            let (mods_label, mod_seq) =
                format_modified_sequence(ctx.main_db, ctx.arena, ctx.reg, mp_idx);
            writeln!(
                w_mpep,
                "{seq_str}\t{mods_label}\t{mod_seq}\t{:.5}\t{pep:.6e}\t{score:.4}\t{cnt}\t{int_v:.0}\t{}\t{}\t{row_id}",
                entry.neutral_mass,
                if is_dec { "+" } else { "" },
                if is_con { "+" } else { "" }
            )?;
        }
        w_mpep.flush()?;
    }

    // 3. proteinGroups.txt
    {
        let mut w_pg = BufWriter::new(File::create(txt_dir.join("proteinGroups.txt"))?);
        write!(
            w_pg,
            "Protein IDs\tMajority protein IDs\tGene names\tFasta headers\tPeptides\tRazor + unique peptides\tUnique peptides\tScore\tQ-value\tPEP"
        )?;
        for exp in ctx.experiments {
            write!(w_pg, "\tLFQ intensity {exp}")?;
        }
        writeln!(w_pg, "\tReverse\tPotential contaminant\tid")?;

        for (g_idx, pg) in ctx.protein_groups.iter().enumerate() {
            write!(
                w_pg,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.6}\t{:.6e}",
                join_accessions(ctx.arena, &pg.protein_ids),
                join_accessions(ctx.arena, &pg.majority_protein_ids),
                join_genes(ctx.arena, &pg.majority_protein_ids),
                join_headers(ctx.arena, &pg.majority_protein_ids),
                pg.protein_ids
                    .first()
                    .map_or(pg.razor_and_unique_peptide_count, |_| {
                        pg.razor_and_unique_peptide_count
                    }),
                pg.razor_and_unique_peptide_count,
                pg.unique_peptide_count,
                pg.score,
                pg.q_value,
                pg.best_pep,
            )?;
            if let Some(lfq_row) = ctx.protein_lfq_by_exp.get(g_idx) {
                for &v in lfq_row {
                    write!(w_pg, "\t{v:.0}")?;
                }
            } else {
                for _ in 0..ctx.experiments.len() {
                    write!(w_pg, "\t0")?;
                }
            }
            writeln!(
                w_pg,
                "\t{}\t{}\t{}",
                if pg.is_decoy { "+" } else { "" },
                if pg.is_contaminant { "+" } else { "" },
                pg.id
            )?;
        }
        w_pg.flush()?;
    }

    // 4. summary.txt & parameters.txt
    {
        let mut w_sum = BufWriter::new(File::create(txt_dir.join("summary.txt"))?);
        writeln!(
            w_sum,
            "Raw file\tExperiment\tMS/MS Submitted\tMS/MS Identified\tPeptide Sequences Identified"
        )?;
        for (r_idx, r_name) in ctx.run_names.iter().enumerate() {
            let exp_name = ctx
                .experiments
                .get(r_idx)
                .map(String::as_str)
                .unwrap_or(r_name);
            let run_psms: Vec<&ValidatedPsm> = ctx
                .validated_psms
                .iter()
                .filter(|v| v.candidate.raw_file_idx == r_idx && !v.candidate.is_decoy)
                .collect();
            let mut distinct_peps: Vec<u32> = run_psms
                .iter()
                .map(|v| v.candidate.hit.peptide_id.0)
                .collect();
            distinct_peps.sort_unstable();
            distinct_peps.dedup();
            let submitted_ms2 = ctx
                .run_submitted_ms2
                .get(r_idx)
                .copied()
                .unwrap_or(run_psms.len());
            writeln!(
                w_sum,
                "{r_name}\t{exp_name}\t{}\t{}\t{}",
                submitted_ms2,
                run_psms.len(),
                distinct_peps.len()
            )?;
        }
        w_sum.flush()?;

        let mut w_par = BufWriter::new(File::create(txt_dir.join("parameters.txt"))?);
        writeln!(w_par, "Parameter\tValue")?;
        writeln!(w_par, "Version\tmaxquant-rs {}", env!("CARGO_PKG_VERSION"))?;
        writeln!(w_par, "PSM FDR\t{}", ctx.mqpar.peptide_fdr)?;
        writeln!(w_par, "Protein FDR\t{}", ctx.mqpar.protein_fdr)?;
        writeln!(w_par, "Site FDR\t{}", ctx.mqpar.site_fdr)?;
        writeln!(
            w_par,
            "Min. score for modified peptides\t{}",
            ctx.mqpar.min_score_modified
        )?;
        writeln!(
            w_par,
            "Min. delta score for modified peptides\t{}",
            ctx.mqpar.min_delta_score_modified
        )?;
        writeln!(
            w_par,
            "Match between runs\t{}",
            ctx.mqpar.match_between_runs
        )?;
        writeln!(w_par, "Second peptides\t{}", ctx.mqpar.second_peptides)?;
        w_par.flush()?;
    }

    Ok(())
}

pub fn write_running_times_table(proc_dir: &Path, stages: &[(String, f64)]) -> Result<()> {
    fs::create_dir_all(proc_dir)
        .with_context(|| format!("failed to create proc directory {}", proc_dir.display()))?;
    let path = proc_dir.join("#runningTimes.txt");
    let mut w = BufWriter::new(File::create(&path)?);
    writeln!(w, "Job\tRunning time [min]\tRunning time [sec]")?;
    for (name, secs) in stages {
        writeln!(w, "{name}\t{:.4}\t{:.3}", secs / 60.0, secs)?;
    }
    w.flush()?;
    Ok(())
}
