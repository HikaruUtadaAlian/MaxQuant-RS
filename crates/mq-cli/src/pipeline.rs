use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result};
use mq_andromeda::{
    generate_theoretical_ions_with_diagnostics_into, localize_entry_ptm_sites,
    rescore_hit_annotated_top2_if_multi_diag, resolve_entry_mod_state_into,
    search_spectra_bruteforce_with_options_and_second,
    search_spectra_indexed_with_options_and_second, FragmentGenConfig, HitWithSecond, RawPsmHit,
    ResolvedModState, TheoreticalIons,
};
use mq_core::chem::neutral_mass_to_mz;
use mq_core::{
    DatabaseIndex, DigestAndModParams, LcmsRunType, ModificationDef, ModificationRegistry, MqPar,
    MsmsAnalyzerParams, MsmsParamsSet, ProteinArena, Tolerance,
};
use mq_fdr::{
    assemble_razor_protein_groups, assemble_razor_protein_groups_with_site_rescue,
    build_modification_site_table, compute_pep_and_qvalues_stratified,
    filter_psms_by_fdr_by_precursor_type, filter_psms_by_protein_groups, psm_discriminant_score,
    ModificationSiteRow, ProteinGroupRecord, PsmCandidate, ValidatedPsm,
};
use mq_io::{read_apl_path, read_run_auto, MassAnalyzer, MsLevel, MsScan};
use mq_ms1::{
    deisotope_ms2_to_peaklist, detect_ms1_features_3d_with_centroid_half_width,
    prepared_ms2_from_apl, AutocorrFitfuncPpm, CalPoint, MassRecalibrator, Ms1FeatureMap,
    PrecursorCandidateWithId, PreparedMs2Spectrum,
};
use mq_quant::{
    assign_psm_ms1_features, delayed_normalize_mbr_matrix, extract_and_correct_reporters,
    match_between_runs_matrix, solve_maxlfq_profile, ReporterQuant,
};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::tables::{
    write_modification_sites_table, write_running_times_table, write_standard_tables,
    TableWriteContext,
};

#[derive(Clone, Debug, Default)]
pub struct RunOptions {
    pub mqpar_path: PathBuf,
    pub threads_override: Option<usize>,
    pub modifications_xml: Option<PathBuf>,
    pub thermo_parser: Option<PathBuf>,
    pub output_dir_override: Option<PathBuf>,
    pub brute_force_verify: bool,
    pub diagnostics_dir: Option<PathBuf>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct DbInspectReport {
    pub total_proteins: usize,
    pub target_proteins: usize,
    pub decoy_proteins: usize,
    pub contaminant_proteins: usize,
    pub unique_peptides: usize,
    pub modified_peptide_entries: usize,
    pub min_neutral_mass: f64,
    pub max_neutral_mass: f64,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct PipelineSummary {
    pub combined_dir: PathBuf,
    pub total_ms2_spectra: usize,
    pub validated_psms: usize,
    pub target_psms: usize,
    pub protein_groups: usize,
    pub site_tables_written: Vec<(String, PathBuf, usize)>,
    pub wall_seconds: f64,
}

fn discover_conf_file(mqpar_path: &Path, filename: &str) -> Option<PathBuf> {
    // Search mqpar directory, its `conf/`, parent `../conf/`, CWD `conf/`, and executable `conf/`.
    if let Some(parent) = mqpar_path.parent() {
        for cand in [parent.join(filename), parent.join("conf").join(filename)] {
            if cand.is_file() {
                return Some(cand);
            }
        }
        if let Some(grandparent) = parent.parent() {
            let cand = grandparent.join("conf").join(filename);
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    if let Ok(cwd) = std::env::current_dir() {
        let cand = cwd.join("conf").join(filename);
        if cand.is_file() {
            return Some(cand);
        }
    }
    if let Ok(exe) = std::env::current_exe() {
        if let Some(exe_dir) = exe.parent() {
            for cand in [
                exe_dir.join(filename),
                exe_dir.join("conf").join(filename),
                exe_dir.join("..").join("conf").join(filename),
            ] {
                if cand.is_file() {
                    return Some(cand);
                }
            }
        }
    }
    None
}

fn load_registry(mods_xml: Option<&Path>, mqpar_path: &Path) -> Result<ModificationRegistry> {
    let mut reg = ModificationRegistry::builtin_defaults();
    if let Some(p) = mods_xml {
        let xml = std::fs::read_to_string(p)
            .with_context(|| format!("failed to read modifications.xml at {}", p.display()))?;
        reg.load_and_merge_xml(&xml)
            .with_context(|| format!("failed to parse modifications.xml at {}", p.display()))?;
    } else if let Some(discovered) = discover_conf_file(mqpar_path, "modifications.xml") {
        let xml = std::fs::read_to_string(&discovered).with_context(|| {
            format!(
                "failed to read discovered modifications.xml at {}",
                discovered.display()
            )
        })?;
        reg.load_and_merge_xml(&xml).with_context(|| {
            format!(
                "failed to parse discovered modifications.xml at {}",
                discovered.display()
            )
        })?;
    }
    Ok(reg)
}

fn resolve_relative_paths(mqpar: &mut MqPar, mqpar_path: &Path) {
    let Some(base) = mqpar_path.parent() else {
        return;
    };
    for f in &mut mqpar.fasta_files {
        if !f.path.exists() && f.path.is_relative() {
            let candidate = base.join(&f.path);
            if candidate.exists() {
                f.path = candidate;
            }
        }
    }
    for p in &mut mqpar.file_paths {
        if !p.exists() && p.is_relative() {
            let candidate = base.join(&p);
            if candidate.exists() {
                *p = candidate;
            }
        }
    }
}

fn determine_combined_dir(
    mqpar: &MqPar,
    mqpar_path: &Path,
    override_dir: Option<&Path>,
) -> PathBuf {
    if let Some(ov) = override_dir {
        if ov.file_name().is_some_and(|n| n == "combined") {
            return ov.to_path_buf();
        }
        return ov.join("combined");
    }
    if let Some(first_raw) = mqpar.file_paths.first() {
        if let Some(parent) = first_raw.parent() {
            if !parent.as_os_str().is_empty() {
                return parent.join("combined");
            }
        }
    }
    mqpar_path
        .parent()
        .unwrap_or_else(|| Path::new("."))
        .join("combined")
}

#[inline]
fn msms_params_for(analyzer: MassAnalyzer, set: &MsmsParamsSet) -> &MsmsAnalyzerParams {
    match analyzer {
        MassAnalyzer::Ftms => &set.ftms,
        MassAnalyzer::Itms => &set.itms,
        MassAnalyzer::Tof => &set.tof,
        MassAnalyzer::Unknown => &set.unknown,
    }
}

fn build_second_peptide_msms_params(set: &MsmsParamsSet) -> MsmsParamsSet {
    // Stock MaxQuant CIL `[5154] SecondPeptide::WriteSearchEngineParams`:
    // `apar.Topx = Math.Max(apar.Topx, 20)` across all analyzers for Second-Peptide search.
    let mut out = set.clone();
    out.ftms.topx = out.ftms.topx.max(20);
    out.itms.topx = out.itms.topx.max(20);
    out.tof.topx = out.tof.topx.max(20);
    out.unknown.topx = out.unknown.topx.max(20);
    out
}

#[allow(clippy::too_many_arguments)]
fn build_second_peptide_spectrum_for_charge(
    primary_spec: &PreparedMs2Spectrum,
    _raw_scan_opt: Option<&MsScan>,
    sp_mz: f64,
    eff_sp_z: u8,
    sp_int: f64,
    sec_ms2_p: &MsmsAnalyzerParams,
    primary_id: Option<(&[u8], &ResolvedModState)>,
    ions_buf: &mut TheoreticalIons,
) -> PreparedMs2Spectrum {
    // Stock MaxQuant CIL `MQL [5152] SecondPeptide::AssembleSecondPeptideMsms` (`IL_0461`) +
    // `MQL [5155] SecondPeptide::GetSpectrum` (`IL_00e3..01c6`):
    // ALWAYS reuse the already-prepared primary `MsmsSpectrum` (never re-deisotope raw scans,
    // which would resurrect weak raw noise peaks discarded by primary `topx=12`), and subtract
    // primary fragment ions using `dependent_losses = true` and the primary precursor charge.
    let base_z = primary_spec.with_precursor(sp_mz, eff_sp_z, sp_int);
    if let Some((seq, mod_state)) = primary_id {
        generate_theoretical_ions_with_diagnostics_into(
            seq,
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            &mod_state.diagnostic_mzs,
            FragmentGenConfig {
                frag_method: primary_spec.frag,
                precursor_charge: primary_spec.precursor_charge.max(1),
                water_loss: sec_ms2_p.water_loss,
                ammonia_loss: sec_ms2_p.ammonia_loss,
                dependent_losses: true,
                ms2_deisotoped_to_mh_plus: !sec_ms2_p.higher_charges,
                use_a2_instead_of_b1: true,
            },
            ions_buf,
        );
        base_z.without_matched_peaks(
            &ions_buf.mzs,
            sec_ms2_p.match_tolerance,
            sec_ms2_p.topx,
            sec_ms2_p.window_da,
        )
    } else {
        base_z
    }
}

/// Exact Stock MaxQuant CIL `[5115] ParseForRecalibration` (`QueryType == 0 || 1`, excluding
/// `QueryType == 2` `PEAK`) + `[6504] PeakListLayerData::GetRt` (`feature.rt_apex_min` for 3D
/// `IsotopeCluster`s, `NaN` for `PEAK`) + `[2165] ReadData` `(ppm, rt, theo_mz)` deduplication.
#[allow(clippy::too_many_arguments)]
fn collect_calibration_points(
    primary_spectra: &[PreparedMs2Spectrum],
    primary_feat_ids: &[Option<u32>],
    feature_map: &Ms1FeatureMap,
    hits: &[Option<RawPsmHit>],
    db_ref: &DatabaseIndex,
    arena: &ProteinArena,
    sil0_only: bool,
    min_score: f64,
) -> Vec<CalPoint> {
    let mut seen: rustc_hash::FxHashSet<(u64, u64, u64)> = rustc_hash::FxHashSet::default();
    let mut pts = Vec::new();
    for (spec_i, (spec, hit_opt)) in primary_spectra.iter().zip(hits.iter()).enumerate() {
        let fid_opt = primary_feat_ids.get(spec_i).copied().flatten();
        if sil0_only {
            let is_sil0 = fid_opt.is_some_and(|fid| {
                feature_map.features.get(fid as usize).is_some()
                    && feature_map.feature_n_scans(fid) >= 2
            });
            if !is_sil0 {
                continue;
            }
        }
        let Some(hit) = hit_opt else {
            continue;
        };
        let is_dec = db_ref
            .peptide(hit.peptide_id)
            .map(|p| p.is_decoy(arena))
            .unwrap_or(true);
        if !is_dec && hit.score >= min_score {
            let theo_mz = neutral_mass_to_mz(hit.theo_neutral_mass, hit.charge.max(1));
            if theo_mz > 0.0 && spec.precursor_mz > 0.0 {
                let ppm = ((spec.precursor_mz - theo_mz) / theo_mz) * 1e6;
                let cal_rt = fid_opt
                    .and_then(|fid| feature_map.features.get(fid as usize))
                    .map_or(spec.rt_min, |f| f.rt_apex_min);
                if ppm.is_finite()
                    && ppm.abs() <= 45.0
                    && cal_rt.is_finite()
                    && seen.insert((ppm.to_bits(), cal_rt.to_bits(), theo_mz.to_bits()))
                {
                    pts.push(CalPoint {
                        obs_mz: spec.precursor_mz,
                        theo_mz,
                        rt_min: cal_rt,
                        weight: 1.0,
                    });
                }
            }
        }
    }
    pts
}

/// Stock MaxQuant CIL `MQL [5824, 5898]`: zero artificial lower floor on individualized mass tolerance.
const STOCK_INDIV_TOL_LO_PPM: f64 = 0.0;

#[inline]
fn resolve_feature_individual_tol_ppm(
    errnorm_model: Option<&AutocorrFitfuncPpm>,
    feature_map: &Ms1FeatureMap,
    fid_opt: Option<u32>,
    lo_tol: f64,
    hi_tol: f64,
    default_tol: f64,
) -> f64 {
    match (errnorm_model, fid_opt) {
        (Some(fit), Some(fid)) if feature_map.feature_n_scans(fid) >= 2 => {
            let se_eff = feature_map.feature_se_ppm(fid).max(0.0);
            fit.individual_tol_ppm(se_eff, lo_tol, hi_tol)
        }
        _ => default_tol,
    }
}

/// Exact Stock MaxQuant CIL `MQL [4915, 4940, 4941] IdentificationsSp::Reduce`:
/// Retains ONLY the single highest-`score` Second-Peptide hit per `(run_idx, sp_fid)` Multiplet
/// BEFORE `PepCalcSp`, `CorrectNmodsNcleaveSp`, `GetLimitPepSp`, and `FdrThresholdingSp`!
fn reduce_second_peptide_hits_by_multiplet<T>(items: Vec<(Option<u32>, f64, T)>) -> Vec<T> {
    let mut best_by_fid: rustc_hash::FxHashMap<u32, (usize, f64)> =
        rustc_hash::FxHashMap::default();
    let mut out: Vec<Option<T>> = Vec::with_capacity(items.len());
    for (fid_opt, score, payload) in items {
        match fid_opt {
            Some(fid) => {
                if let Some((slot_idx, prev_score)) = best_by_fid.get_mut(&fid) {
                    if score > *prev_score {
                        *prev_score = score;
                        out[*slot_idx] = Some(payload);
                    }
                } else {
                    let slot_idx = out.len();
                    best_by_fid.insert(fid, (slot_idx, score));
                    out.push(Some(payload));
                }
            }
            None => out.push(Some(payload)),
        }
    }
    out.into_iter().flatten().collect()
}

fn build_first_and_main_params(
    mqpar: &MqPar,
    reg: &ModificationRegistry,
) -> Result<(DigestAndModParams, DigestAndModParams)> {
    let main_params = DigestAndModParams::from_mqpar_group(mqpar, 0, reg, false)?;
    let first_params = DigestAndModParams::from_mqpar_group(mqpar, 0, reg, true)?;
    Ok((first_params, main_params))
}

fn discover_contaminants_fasta(mods_xml: Option<&Path>, mqpar_path: &Path) -> Option<PathBuf> {
    if let Some(p) = mods_xml {
        if let Some(parent) = p.parent() {
            let cand = parent.join("contaminants.fasta");
            if cand.is_file() {
                return Some(cand);
            }
        }
    }
    discover_conf_file(mqpar_path, "contaminants.fasta")
}

pub fn inspect_database(mqpar_path: &Path, mods_xml: Option<&Path>) -> Result<DbInspectReport> {
    let reg = load_registry(mods_xml, mqpar_path)?;
    let mut mqpar = MqPar::from_xml_path(mqpar_path)?;
    resolve_relative_paths(&mut mqpar, mqpar_path);

    let decoy_aas = if mqpar.decoy_mode.eq_ignore_ascii_case("none") {
        None
    } else {
        Some(mqpar.special_aas.as_bytes())
    };
    let con_path = discover_contaminants_fasta(mods_xml, mqpar_path);
    let arena = ProteinArena::from_fasta_configs_with_contaminants_path(
        &mqpar.fasta_files,
        mqpar.include_contaminants,
        con_path.as_deref(),
        decoy_aas,
    )?;
    let (_, main_params) = build_first_and_main_params(&mqpar, &reg)?;
    let db = DatabaseIndex::build(&arena, &main_params);

    let total_proteins = arena.len();
    let decoy_proteins = arena.entries().iter().filter(|p| p.is_decoy).count();
    let contaminant_proteins = arena
        .entries()
        .iter()
        .filter(|p| !p.is_decoy && p.is_contaminant)
        .count();
    let target_proteins = total_proteins.saturating_sub(decoy_proteins + contaminant_proteins);

    let min_neutral_mass = db.entries.first().map_or(0.0, |e| e.neutral_mass);
    let max_neutral_mass = db.entries.last().map_or(0.0, |e| e.neutral_mass);

    Ok(DbInspectReport {
        total_proteins,
        target_proteins,
        decoy_proteins,
        contaminant_proteins,
        unique_peptides: db.peptides.len(),
        modified_peptide_entries: db.entries.len(),
        min_neutral_mass,
        max_neutral_mass,
    })
}

pub fn dryrun_mqpar(mqpar_path: &Path) -> Result<String> {
    let mut mqpar = MqPar::from_xml_path(mqpar_path)?;
    resolve_relative_paths(&mut mqpar, mqpar_path);
    let pg = mqpar.parameter_groups.first().cloned().unwrap_or_default();

    Ok(format!(
        "MaxQuant-RS Dry-Run Summary\n\
         - FASTA files: {}\n\
         - Raw runs: {}\n\
         - Threads: {}\n\
         - Fixed modifications: {}\n\
         - Variable modifications: {}\n\
         - Tolerances: First={} ppm, Main={} ppm\n\
         - FDR thresholds: PSM={}, Protein={}, Site={}\n\
         - Stages: [1] FASTA+DatabaseIndex -> [2] Raw Stream+3D MS1+Deisotoping -> [3] First Search+2D Recalibration -> [4] Lossless Main+Second-Peptide Search -> [5] PTM Localization+PAVA PEP+1% FDR+Quant -> [6] Official combined/txt/*.txt",
        mqpar.fasta_files.len(),
        mqpar.file_paths.len(),
        mqpar.num_threads,
        pg.fixed_modifications.join(", "),
        pg.variable_modifications.join(", "),
        pg.first_search_tol_ppm,
        pg.main_search_tol_ppm,
        mqpar.peptide_fdr,
        mqpar.protein_fdr,
        mqpar.site_fdr
    ))
}

type PerMs2Prepared = (
    Vec<(PreparedMs2Spectrum, Option<u32>, Option<usize>)>,
    Vec<PrecursorCandidateWithId>,
);

struct PreparedRunData {
    run_name: String,
    feature_map: Ms1FeatureMap,
    primary_spectra: Vec<PreparedMs2Spectrum>,
    primary_feat_ids: Vec<Option<u32>>,
    primary_peak_ids: Vec<Option<usize>>,
    primary_orig_scan_idx: Vec<usize>,
    second_peptide_candidates: Vec<Vec<PrecursorCandidateWithId>>,
    reporters_by_scan: FxHashMap<u32, ReporterQuant>,
}

#[allow(clippy::too_many_arguments)]
fn search_grouped_by_analyzer(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    msms_set: &MsmsParamsSet,
    verify_bruteforce: bool,
    include_zero_score: bool,
) -> Result<Vec<Option<RawPsmHit>>> {
    Ok(search_grouped_by_analyzer_with_second(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        per_spec_tol_ppm,
        msms_set,
        verify_bruteforce,
        include_zero_score,
    )?
    .into_iter()
    .map(|o| o.map(|(h, _)| h))
    .collect())
}

#[allow(clippy::too_many_arguments)]
fn search_grouped_by_analyzer_with_second(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    msms_set: &MsmsParamsSet,
    verify_bruteforce: bool,
    include_zero_score: bool,
) -> Result<Vec<Option<HitWithSecond>>> {
    let mut results = vec![None; spectra.len()];
    for analyzer in [
        MassAnalyzer::Ftms,
        MassAnalyzer::Itms,
        MassAnalyzer::Tof,
        MassAnalyzer::Unknown,
    ] {
        let indices: Vec<usize> = spectra
            .iter()
            .enumerate()
            .filter_map(|(i, s)| {
                if s.analyzer == analyzer {
                    Some(i)
                } else {
                    None
                }
            })
            .collect();
        if indices.is_empty() {
            continue;
        }
        let sub_specs: Vec<PreparedMs2Spectrum> =
            indices.iter().map(|&i| spectra[i].clone()).collect();
        let sub_tols_storage: Option<Vec<f64>> = per_spec_tol_ppm.map(|tols| {
            indices
                .iter()
                .map(|&i| tols.get(i).copied().unwrap_or(prec_tol_ppm))
                .collect()
        });
        let sub_tols = sub_tols_storage.as_deref();
        let ms2_p = msms_params_for(analyzer, msms_set);
        let is_deiso = ms2_p.deisotoping;
        let hits = search_spectra_indexed_with_options_and_second(
            db,
            arena,
            params,
            reg,
            &sub_specs,
            prec_tol_ppm,
            sub_tols,
            ms2_p,
            is_deiso,
            include_zero_score,
        );
        if verify_bruteforce {
            let bf = search_spectra_bruteforce_with_options_and_second(
                db,
                arena,
                params,
                reg,
                &sub_specs,
                prec_tol_ppm,
                sub_tols,
                ms2_p,
                is_deiso,
                include_zero_score,
            );
            for (k, (a, b)) in hits.iter().zip(bf.iter()).enumerate() {
                if a != b {
                    anyhow::bail!(
                        "0-ULP BruteForce verification failed at sub-spectrum {k}: indexed={a:?} vs bruteforce={b:?}"
                    );
                }
            }
        }
        for (idx, hit) in indices.into_iter().zip(hits) {
            results[idx] = hit;
        }
    }
    Ok(results)
}

pub fn execute_pipeline(opts: &RunOptions) -> Result<PipelineSummary> {
    let wall_t0 = Instant::now();
    let mut stage_times: Vec<(String, f64)> = Vec::new();

    let reg = load_registry(opts.modifications_xml.as_deref(), &opts.mqpar_path)?;
    let mut mqpar = MqPar::from_xml_path(&opts.mqpar_path)?;
    resolve_relative_paths(&mut mqpar, &opts.mqpar_path);

    let active_threads = opts.threads_override.unwrap_or(mqpar.num_threads).max(1);
    let _ = rayon::ThreadPoolBuilder::new()
        .num_threads(active_threads)
        .build_global();

    if mqpar.parameter_groups.len() > 1 || mqpar.param_group_indices.iter().any(|&idx| idx != 0) {
        anyhow::bail!(
            "multi-parameterGroup mqpar.xml ({} parameterGroups) is not supported in a single execution; split distinct parameter groups into separate mqpar.xml runs",
            mqpar.parameter_groups.len()
        );
    }
    let pg = mqpar.parameter_groups.first().cloned().unwrap_or_default();
    if pg.multiplicity > 1 {
        anyhow::bail!(
            "SILAC multiplicity={} in mqpar.xml is not supported in the main DDA search pipeline (use multiplicity=1 or mq_pasef_dia::silac library primitives)",
            pg.multiplicity
        );
    }
    let is_ms3_reporter_mode = pg.lcms_run_type == LcmsRunType::ReporterIonMs3;
    let is_reporter_mode = matches!(
        pg.lcms_run_type,
        LcmsRunType::ReporterIonMs2 | LcmsRunType::ReporterIonMs3
    ) && !pg.isobaric_labels.is_empty();

    let combined_dir = determine_combined_dir(
        &mqpar,
        &opts.mqpar_path,
        opts.output_dir_override.as_deref(),
    );

    // === Stage 1: FASTA + First/Main DatabaseIndex ===
    let t_s1 = Instant::now();
    let decoy_aas = if mqpar.decoy_mode.eq_ignore_ascii_case("none") {
        None
    } else {
        Some(mqpar.special_aas.as_bytes())
    };
    let con_path = discover_contaminants_fasta(opts.modifications_xml.as_deref(), &opts.mqpar_path);
    let arena = ProteinArena::from_fasta_configs_with_contaminants_path(
        &mqpar.fasta_files,
        mqpar.include_contaminants,
        con_path.as_deref(),
        decoy_aas,
    )
    .context("failed to build ProteinArena from FASTA configuration")?;

    let (first_params, main_params) = build_first_and_main_params(&mqpar, &reg)?;
    let first_db = DatabaseIndex::build(&arena, &first_params);
    let main_db = DatabaseIndex::build(&arena, &main_params);
    stage_times.push((
        "Preparing searches".to_string(),
        t_s1.elapsed().as_secs_f64(),
    ));

    // === Stage 2: Raw I/O + 3D MS1 Feature Detection + MS2 Deisotoping ===
    let t_s2 = Instant::now();
    let sec_msms_params = build_second_peptide_msms_params(&mqpar.msms_params);
    let mut prepared_runs: Vec<PreparedRunData> = mqpar
        .file_paths
        .par_iter()
        .map(|raw_path| -> Result<PreparedRunData> {
            let run_name = raw_path
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("run")
                .to_string();
            let ext_is_apl = raw_path
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| e.eq_ignore_ascii_case("apl"));

            if ext_is_apl {
                let apl_specs = read_apl_path(raw_path)?;
                let fname_lower = raw_path
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("")
                    .to_ascii_lowercase();
                let default_analyzer = if fname_lower.contains("itms") {
                    MassAnalyzer::Itms
                } else if fname_lower.contains("tof") {
                    MassAnalyzer::Tof
                } else {
                    MassAnalyzer::Ftms
                };
                let ms2_p = msms_params_for(default_analyzer, &mqpar.msms_params);
                let primary_spectra: Vec<PreparedMs2Spectrum> = apl_specs
                    .iter()
                    .map(|a| {
                        let hdr_up = a.header.to_ascii_uppercase();
                        let frag = if hdr_up.contains("ETD") {
                            mq_io::FragMethod::Etd
                        } else if hdr_up.contains("CID") {
                            mq_io::FragMethod::Cid
                        } else {
                            mq_io::FragMethod::Hcd
                        };
                        prepared_ms2_from_apl(
                            a,
                            default_analyzer,
                            frag,
                            ms2_p.topx,
                            ms2_p.window_da,
                        )
                    })
                    .collect();
                let n_sp = primary_spectra.len();
                return Ok(PreparedRunData {
                    run_name,
                    feature_map: Ms1FeatureMap::default(),
                    primary_spectra,
                    primary_feat_ids: vec![None; n_sp],
                    primary_peak_ids: vec![None; n_sp],
                    primary_orig_scan_idx: (0..n_sp).collect(),
                    second_peptide_candidates: vec![Vec::new(); n_sp],
                    reporters_by_scan: FxHashMap::default(),
                });
            }

            let raw_run = read_run_auto(raw_path, opts.thermo_parser.as_deref())
                .with_context(|| format!("failed to read MS run {}", raw_path.display()))?;
            let feature_map = detect_ms1_features_3d_with_centroid_half_width(
                &raw_run,
                pg.centroid_match_tol_ppm,
                pg.centroid_half_width_ppm,
                pg.isotope_match_tol_ppm,
                pg.isotope_time_correlation,
                pg.theor_isotope_correlation,
                pg.valley_factor,
                pg.isotope_valley_factor,
                pg.advanced_peak_splitting,
                pg.intensity_determination,
            );
            let msms_matches = feature_map.match_msms_to_peaks(&raw_run.scans);

            let mut reporters_by_scan = FxHashMap::default();
            if is_reporter_mode {
                let rep_tol = Tolerance::ppm(25.0);
                if is_ms3_reporter_mode {
                    let mut last_ms2_scan_no: Option<u32> = None;
                    let mut ms3_count = 0_usize;
                    for s in &raw_run.scans {
                        if s.ms_level == MsLevel::Ms2
                            && s.precursor_mz.or(s.isolation_target_mz).unwrap_or(0.0) > 0.0
                        {
                            last_ms2_scan_no = Some(s.scan_number.0);
                        } else if s.ms_level == MsLevel::Ms3 {
                            ms3_count += 1;
                            if let Some(parent_ms2) = last_ms2_scan_no {
                                let rq =
                                    extract_and_correct_reporters(s, &pg.isobaric_labels, rep_tol);
                                reporters_by_scan.insert(parent_ms2, rq);
                            }
                        }
                    }
                    if ms3_count == 0 {
                        anyhow::bail!(
                            "lcmsRunType is set to Reporter MS3, but run {} contains zero MS3 scans",
                            raw_path.display()
                        );
                    }
                } else {
                    for &(scan_idx, _) in &msms_matches {
                        let s = &raw_run.scans[scan_idx];
                        let rq = extract_and_correct_reporters(s, &pg.isobaric_labels, rep_tol);
                        reporters_by_scan.insert(s.scan_number.0, rq);
                    }
                }
            }

            let per_ms2: Vec<PerMs2Prepared> = msms_matches
                .into_par_iter()
                .map(|(scan_idx, peak_match)| {
                    let scan = &raw_run.scans[scan_idx];
                    let ms2_p = msms_params_for(scan.analyzer, &mqpar.msms_params);
                    let default_z = scan.precursor_charge.filter(|&z| z > 0).unwrap_or(2);
                    let default_mz = stock_ms2_parent_mz(scan).unwrap_or(0.0);
                    let prep_with = |p_cfg: &MsmsAnalyzerParams,
                                     prec_mz: f64,
                                     prec_z: u8,
                                     prec_int: f64|
                     -> PreparedMs2Spectrum {
                        let mut s = scan.clone();
                        s.precursor_mz = Some(prec_mz);
                        s.precursor_charge = Some(if prec_z > 0 { prec_z } else { default_z });
                        if prec_int > 0.0 {
                            s.precursor_intensity = prec_int;
                        }
                        // Stock `[4993] MsmsFileWriting::PrepareMsms` does NOT strip TMT/iTRAQ
                        // MS2 reporter peaks before deisotoping or TopX ranking.
                        deisotope_ms2_to_peaklist(&s, p_cfg, None)
                    };
                    let mut out_specs = Vec::with_capacity(2);
                    if let Some((ref_mz, ref_z, ref_int, feat_id)) = peak_match.primary_cluster {
                        let eff_z = if ref_z > 0 { ref_z } else { default_z };
                        let eff_int = if ref_int > 0.0 {
                            ref_int
                        } else {
                            scan.precursor_intensity
                        };
                        out_specs.push((prep_with(ms2_p, ref_mz, eff_z, eff_int), feat_id, None));
                    } else {
                        // Stock MaxQuant CIL `[4993/5027/5029]` (`MsmsFileWriting`):
                        // Emits BOTH `z = 2` and `z = 3`, reusing the `z = 2`-deisotoped MS2 peaklist
                        // for `z = 3` (matching Main Search `GetSpectrumFromScanNumber(scan)`).
                        for spec in
                            prepare_peak_fallback_spectra(scan, peak_match.peak_mz, default_mz, ms2_p)
                        {
                            out_specs.push((spec, None, peak_match.peak_idx));
                        }
                    }
                    let second_cands = peak_match.second_peptides;
                    (out_specs, second_cands)
                })
                .collect();

            let mut primary_spectra = Vec::with_capacity(per_ms2.len() * 2);
            let mut primary_feat_ids = Vec::with_capacity(per_ms2.len() * 2);
            let mut primary_peak_ids = Vec::with_capacity(per_ms2.len() * 2);
            let mut primary_orig_scan_idx = Vec::with_capacity(per_ms2.len() * 2);
            let mut second_peptide_candidates = Vec::with_capacity(per_ms2.len());
            for (orig_idx, (specs, sec)) in per_ms2.into_iter().enumerate() {
                for (p, fid, pid) in specs {
                    primary_spectra.push(p);
                    primary_feat_ids.push(fid);
                    primary_peak_ids.push(pid);
                    primary_orig_scan_idx.push(orig_idx);
                }
                second_peptide_candidates.push(sec);
            }

            Ok(PreparedRunData {
                run_name,
                feature_map,
                primary_spectra,
                primary_feat_ids,
                primary_peak_ids,
                primary_orig_scan_idx,
                second_peptide_candidates,
                reporters_by_scan,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    stage_times.push((
        "Feature detection and MS/MS preparation".to_string(),
        t_s2.elapsed().as_secs_f64(),
    ));

    // === Stage 3: First Search (20 ppm) & Per-Run 2D Nonlinear Mass Recalibration ===
    let t_s3 = Instant::now();
    let mut recalibrated_runs: Vec<Vec<PreparedMs2Spectrum>> =
        Vec::with_capacity(prepared_runs.len());
    let mut recalibrated_indiv_tols: Vec<Vec<f64>> = Vec::with_capacity(prepared_runs.len());
    let mut run_errnorm_models: Vec<Option<AutocorrFitfuncPpm>> =
        Vec::with_capacity(prepared_runs.len());
    let mut recalibrators: Vec<MassRecalibrator> = Vec::with_capacity(prepared_runs.len());
    let mut run_pair_counts: Vec<usize> = Vec::with_capacity(prepared_runs.len());
    let mut run_cal_pts_counts: Vec<usize> = Vec::with_capacity(prepared_runs.len());
    let mut pooled_charge_pair_triples: Vec<(f64, f64, f64)> = Vec::new();

    for run_data in &mut prepared_runs {
        let mut first_hits = search_grouped_by_analyzer(
            &first_db,
            &arena,
            &first_params,
            &reg,
            &run_data.primary_spectra,
            pg.first_search_tol_ppm,
            None,
            &mqpar.msms_params,
            false,
            false,
        )?;
        let mut active_db = &first_db;

        // Stock `[5115] ParseForRecalibration` + `[6504] GetRt` + `[2165] ReadData`:
        // Calibrates strictly on 3D `sil0` (`IsotopeCluster`) hits (`Score >= 70.0`) anchored at
        // `feature.rt_apex_min` (excluding `PEAK` scans and deduplicating repeated MS2 per feature).
        let mut cal_pts = collect_calibration_points(
            &run_data.primary_spectra,
            &run_data.primary_feat_ids,
            &run_data.feature_map,
            &first_hits,
            active_db,
            &arena,
            true,
            70.0,
        );
        if cal_pts.len() < 25 && main_db.entries.len() != first_db.entries.len() {
            first_hits = search_grouped_by_analyzer(
                &main_db,
                &arena,
                &main_params,
                &reg,
                &run_data.primary_spectra,
                pg.first_search_tol_ppm,
                None,
                &mqpar.msms_params,
                false,
                false,
            )?;
            active_db = &main_db;
            cal_pts = collect_calibration_points(
                &run_data.primary_spectra,
                &run_data.primary_feat_ids,
                &run_data.feature_map,
                &first_hits,
                active_db,
                &arena,
                true,
                75.0,
            );
        }
        if cal_pts.len() < 25 {
            cal_pts = collect_calibration_points(
                &run_data.primary_spectra,
                &run_data.primary_feat_ids,
                &run_data.feature_map,
                &first_hits,
                active_db,
                &arena,
                true,
                60.0,
            );
        }
        if cal_pts.len() < 20 {
            cal_pts = collect_calibration_points(
                &run_data.primary_spectra,
                &run_data.primary_feat_ids,
                &run_data.feature_map,
                &first_hits,
                active_db,
                &arena,
                false,
                60.0,
            );
        }

        let recal = MassRecalibrator::fit(&cal_pts);

        // Stock MaxQuant CIL `[6407..6408]` (`FindChargePairs` on UNCALIBRATED features,
        // `0.6 * 8.0 = 4.8 ppm`, `corr >= 0.55`, `break` on first match) MUST run BEFORE
        // `recalibrate_in_place`; then `[2604..2607]` pools CALIBRATED `(se1, se2, |dm_ppm|)`
        // across ALL runs in the parameter group (`< 250` pooled pairs -> `AutocorrFitfunc(10.0)`).
        let uncal_charge_pairs = if !is_reporter_mode {
            run_data.feature_map.find_stock_charge_pairs()
        } else {
            Vec::new()
        };

        // Stock MaxQuant CIL `[2173, 6498, 6347]` + `MqUtil [6220] Peak::CorrectMasses`:
        // Recalibrate every MS1 Peak3d centroid at its own MS1 scan RT, recomputing calibrated
        // 3D `Ms1Feature` masses AND post-recalibration pooled-isotope bootstrap `se_ppm`,
        // then remap `primary_feat_ids` and `second_peptide_candidates` to the updated feature IDs.
        let (old_to_new, old_to_new_peaks) = run_data
            .feature_map
            .recalibrate_in_place_with_peak_map(|mz, rt| recal.recalibrate_mz(mz, rt));
        let remapped_charge_pairs: Vec<(u32, u32)> = uncal_charge_pairs
            .into_iter()
            .filter_map(|(a, b)| {
                let na = *old_to_new.get(a as usize)?;
                let nb = *old_to_new.get(b as usize)?;
                Some((na, nb))
            })
            .collect();
        for fid_slot in &mut run_data.primary_feat_ids {
            if let Some(old_fid) = *fid_slot {
                if let Some(&new_fid) = old_to_new.get(old_fid as usize) {
                    *fid_slot = Some(new_fid);
                }
            }
        }
        for pid_slot in &mut run_data.primary_peak_ids {
            if let Some(old_pid) = *pid_slot {
                if let Some(&new_pid) = old_to_new_peaks.get(old_pid) {
                    *pid_slot = Some(new_pid);
                }
            }
        }
        for sec_list in &mut run_data.second_peptide_candidates {
            for cand in sec_list {
                if let Some(old_fid) = cand.3 {
                    if let Some(&new_fid) = old_to_new.get(old_fid as usize) {
                        cand.3 = Some(new_fid);
                        if let Some(f) = run_data.feature_map.features.get(new_fid as usize) {
                            cand.0 = f.monoisotopic_mz;
                        }
                    }
                }
            }
        }

        let has_ms1_map =
            !run_data.feature_map.features.is_empty() || !run_data.feature_map.peaks.is_empty();
        let recal_specs: Vec<PreparedMs2Spectrum> = run_data
            .primary_spectra
            .iter()
            .enumerate()
            .map(|(spec_i, s)| {
                let new_mz = match run_data.primary_feat_ids.get(spec_i).copied().flatten() {
                    Some(fid) => run_data.feature_map.features.get(fid as usize).map_or_else(
                        || recal.recalibrate_mz(s.precursor_mz, s.rt_min),
                        |f| f.monoisotopic_mz,
                    ),
                    None => match run_data.primary_peak_ids.get(spec_i).copied().flatten() {
                        // Stock MaxQuant CIL `MQL [5029] MsmsFileWriting::GetMz` (`IL_00af..00d4`):
                        // - Matched unclustered 3D `Peak3d` (`peakInd >= 0`): uses `Peak::CorrectMasses`-calibrated `center_mz`.
                        // - Unmatched raw `PEAK` (`peakInd == -1`) in a raw MS1+MS2 run: stays UNRECALIBRATED (`s.precursor_mz`).
                        // - Standalone `.apl`-only run (`!has_ms1_map`): recalibrates directly from spectrum m/z & RT.
                        Some(pid) => run_data
                            .feature_map
                            .peaks
                            .get(pid)
                            .map_or(s.precursor_mz, |p| p.center_mz),
                        None if has_ms1_map => s.precursor_mz,
                        None => recal.recalibrate_mz(s.precursor_mz, s.rt_min),
                    },
                };
                s.with_precursor(new_mz, s.precursor_charge, s.precursor_intensity)
            })
            .collect();

        let run_triples = if !is_reporter_mode {
            AutocorrFitfuncPpm::collect_remapped_charge_pair_triples(
                &run_data.feature_map,
                &remapped_charge_pairs,
            )
        } else {
            Vec::new()
        };
        run_pair_counts.push(run_triples.len());
        pooled_charge_pair_triples.extend(run_triples);
        run_cal_pts_counts.push(cal_pts.len());

        if let Some(diag_dir) = opts.diagnostics_dir.as_deref() {
            let _ = std::fs::create_dir_all(diag_dir);
            let cal_tsv = diag_dir.join(format!("recal_cal_pts_{}.tsv", run_data.run_name));
            if let Ok(mut f) = std::fs::File::create(&cal_tsv) {
                use std::io::Write;
                let _ = writeln!(f, "theo_mz\tobs_mz\trt_min\traw_ppm\tpred_ppm\tpost_ppm");
                for cp in &cal_pts {
                    let raw_ppm = cp.ppm_error();
                    let pred_ppm = recal.predict_ppm(cp.obs_mz, cp.rt_min);
                    let r_mz = recal.recalibrate_mz(cp.obs_mz, cp.rt_min);
                    let post_ppm = ((r_mz - cp.theo_mz) / cp.theo_mz) * 1e6;
                    let _ = writeln!(
                        f,
                        "{:.6}\t{:.6}\t{:.4}\t{:.4}\t{:.4}\t{:.4}",
                        cp.theo_mz, cp.obs_mz, cp.rt_min, raw_ppm, pred_ppm, post_ppm
                    );
                }
            }
            let knots_tsv = diag_dir.join(format!("recal_knots_{}.tsv", run_data.run_name));
            if let Ok(mut f) = std::fs::File::create(&knots_tsv) {
                use std::io::Write;
                let _ = writeln!(f, "axis\tx\ty\tmed_global");
                for &(x, y) in &recal.rt_knots {
                    let _ = writeln!(f, "rt\t{x:.6}\t{y:.6}\t{:.6}", recal.median_global);
                }
                for &(x, y) in &recal.mz_knots {
                    let _ = writeln!(f, "mz\t{x:.6}\t{y:.6}\t{:.6}", recal.median_global);
                }
            }
        }

        recalibrators.push(recal);
        recalibrated_runs.push(recal_specs);
    }

    // Stock MaxQuant CIL `[7724]` (`if (lcmsRunType.IsReporterQuant) doMassFiltering = false`) +
    // `[2604..2607]` (`CalcErrorCorrectionPpm` pooled across all runs in the parameter group;
    // empty/uncalibrated 0-feature runs receive `AutocorrFitfunc(10.0)` matching Stock `02.errnorm`) +
    // `[5824 / 5898]` (`Math.Abs(DeltaMass) <= 6.0 * GetMassError(errNorm, peptide.Mass)`):
    let (pooled_errnorm, pooled_n_pairs) = if !is_reporter_mode {
        let (fit, n_pairs) =
            AutocorrFitfuncPpm::fit_from_pooled_charge_pair_triples(&pooled_charge_pair_triples);
        (Some(fit), n_pairs)
    } else {
        (None, 0)
    };

    let hi_main_tol = pg.main_search_tol_ppm.max(0.5);
    let lo_indiv_tol = STOCK_INDIV_TOL_LO_PPM.min(hi_main_tol);
    for (run_idx, run_data) in prepared_runs.iter().enumerate() {
        let errnorm_model = if is_reporter_mode {
            None
        } else if run_data.feature_map.features.is_empty() {
            Some(AutocorrFitfuncPpm::constant(10.0))
        } else {
            pooled_errnorm.clone()
        };

        if opts.diagnostics_dir.is_some() {
            let recal = &recalibrators[run_idx];
            let errnorm_summary = match errnorm_model.as_ref() {
                Some(m) => {
                    let (kx, ky) = m.knots();
                    format!("knots_x={kx:.4?} knots_y={ky:.4?}")
                }
                None => "none(reporter)".to_string(),
            };
            eprintln!(
                "[Stage3 diag] run={} cal_pts={} rt_knots={} mz_knots={} med_ppm={:.3} n_feats={} run_pairs={} pooled_pairs={} errnorm=({})",
                run_data.run_name,
                run_cal_pts_counts[run_idx],
                recal.rt_knots.len(),
                recal.mz_knots.len(),
                recal.median_global,
                run_data.feature_map.features.len(),
                run_pair_counts[run_idx],
                pooled_n_pairs,
                errnorm_summary
            );
        }

        let indiv_tols: Vec<f64> = run_data
            .primary_feat_ids
            .iter()
            .map(|&fid_opt| {
                resolve_feature_individual_tol_ppm(
                    errnorm_model.as_ref(),
                    &run_data.feature_map,
                    fid_opt,
                    lo_indiv_tol,
                    hi_main_tol,
                    pg.main_search_tol_ppm,
                )
            })
            .collect();
        recalibrated_indiv_tols.push(indiv_tols);
        run_errnorm_models.push(errnorm_model);
    }
    stage_times.push((
        "MS/MS first search and mass recalibration".to_string(),
        t_s3.elapsed().as_secs_f64(),
    ));

    // === Stage 4: Two-Phase Main Search + Primary 1%-FDR-Gated Second-Peptide Residual Search ===
    let t_s4 = Instant::now();
    type RunBestPrimaries = (Vec<(usize, Option<RawPsmHit>)>, Vec<bool>);
    type RawPsmRecord = (
        usize,
        PreparedMs2Spectrum,
        RawPsmHit,
        Option<u32>,
        bool,
        f64,
    );
    let mut raw_psm_triples: Vec<RawPsmRecord> = Vec::new();
    let mut total_ms2_spectra = 0_usize;
    let mut best_primaries_by_run: Vec<RunBestPrimaries> = Vec::with_capacity(prepared_runs.len());
    let mut prelim_primary_cands: Vec<PsmCandidate> = Vec::new();
    let mut prelim_primary_is_peak: Vec<bool> = Vec::new();
    let mut prelim_primary_meta: Vec<(usize, usize, Option<u32>)> = Vec::new();

    for (run_idx, (run_data, recal_specs)) in prepared_runs
        .iter()
        .zip(recalibrated_runs.iter())
        .enumerate()
    {
        let n_orig_scans = run_data.second_peptide_candidates.len();
        total_ms2_spectra += n_orig_scans;
        let main_hits = search_grouped_by_analyzer_with_second(
            &main_db,
            &arena,
            &main_params,
            &reg,
            recal_specs,
            pg.main_search_tol_ppm,
            Some(&recalibrated_indiv_tols[run_idx]),
            &mqpar.msms_params,
            opts.brute_force_verify,
            true,
        )?;

        let mut best_primary_per_scan: Vec<(usize, Option<HitWithSecond>)> =
            vec![(0, None); n_orig_scans];
        let mut seen_orig = vec![false; n_orig_scans];
        for (spec_i, hit_opt) in main_hits.into_iter().enumerate() {
            let orig_i = run_data.primary_orig_scan_idx[spec_i];
            if !seen_orig[orig_i] {
                seen_orig[orig_i] = true;
                best_primary_per_scan[orig_i] = (spec_i, hit_opt);
            } else if let Some((new_hit, new_sec)) = hit_opt {
                let replace = match best_primary_per_scan[orig_i].1 {
                    None => true,
                    Some((prev_hit, _)) => new_hit.score > prev_hit.score,
                };
                if replace {
                    best_primary_per_scan[orig_i] = (spec_i, Some((new_hit, new_sec)));
                }
            }
        }

        for (orig_i, &(spec_i, hit_opt)) in best_primary_per_scan.iter().enumerate() {
            if !seen_orig[orig_i] {
                continue;
            }
            if let Some((hit, second_idx)) = hit_opt {
                let spec = &recal_specs[spec_i];
                let fid_opt = run_data.primary_feat_ids.get(spec_i).copied().flatten();
                let is_peak = fid_opt.is_none();
                if mqpar.second_peptides {
                    if let (Some(entry), Some(upep)) = (
                        main_db.entries.get(hit.mod_peptide_idx as usize),
                        main_db.peptide(hit.peptide_id),
                    ) {
                        let theo_mz = neutral_mass_to_mz(hit.theo_neutral_mass, hit.charge.max(1));
                        let mass_error_ppm = ((hit.obs_mz - theo_mz) / theo_mz) * 1e6;
                        prelim_primary_cands.push(PsmCandidate {
                            raw_file_idx: run_idx,
                            rt_min: spec.rt_min,
                            precursor_intensity: spec.precursor_intensity,
                            hit,
                            is_decoy: upep.is_decoy(&arena),
                            is_contaminant: false,
                            is_modified: entry.mod_len > 0,
                            mass_error_ppm,
                            peptide_len: upep.len,
                            missed_cleavages: upep.missed_cleavages,
                            n_mods: entry.mod_len,
                            pep: 1.0,
                            q_value: 1.0,
                            localizations: Vec::new(),
                        });
                        prelim_primary_is_peak.push(is_peak);
                        prelim_primary_meta.push((run_idx, orig_i, fid_opt));
                    }
                }
                let eff_tol = recalibrated_indiv_tols[run_idx]
                    .get(spec_i)
                    .copied()
                    .unwrap_or(pg.main_search_tol_ppm);
                raw_psm_triples.push((run_idx, spec.clone(), hit, second_idx, is_peak, eff_tol));
            }
        }
        let best_primary_hits_only: Vec<(usize, Option<RawPsmHit>)> = best_primary_per_scan
            .into_iter()
            .map(|(si, ho)| (si, ho.map(|(h, _)| h)))
            .collect();
        best_primaries_by_run.push((best_primary_hits_only, seen_orig));
    }

    let (identified_primary_scans_by_run, identified_primary_fids_by_run) =
        if mqpar.second_peptides && !prelim_primary_cands.is_empty() {
            collect_primary_identifications_for_second_peptide(
                &mut prelim_primary_cands,
                &prelim_primary_is_peak,
                &prelim_primary_meta,
                prepared_runs.len(),
                mqpar.peptide_fdr,
                Some((&main_db, &arena)),
            )
        } else {
            (
                vec![rustc_hash::FxHashSet::default(); prepared_runs.len()],
                vec![rustc_hash::FxHashSet::default(); prepared_runs.len()],
            )
        };

    if mqpar.second_peptides {
        for (run_idx, ((run_data, recal_specs), (best_primary_per_scan, seen_orig))) in
            prepared_runs
                .iter()
                .zip(recalibrated_runs.iter())
                .zip(best_primaries_by_run.iter())
                .enumerate()
        {
            let mut second_specs: Vec<PreparedMs2Spectrum> = Vec::new();
            let mut second_tols: Vec<f64> = Vec::new();
            let mut second_sp_fids: Vec<Option<u32>> = Vec::new();
            let mut second_orig_scan_idx: Vec<usize> = Vec::new();
            let mut mod_state_buf = ResolvedModState::default();
            let mut ions_buf = TheoreticalIons::default();
            let errnorm_model = run_errnorm_models[run_idx].as_ref();
            let hi_sec_tol = pg.main_search_tol_ppm.max(0.5);
            let lo_sec_tol = STOCK_INDIV_TOL_LO_PPM.min(hi_sec_tol);
            let tol_for_feat = |fid_opt: Option<u32>| -> f64 {
                resolve_feature_individual_tol_ppm(
                    errnorm_model,
                    &run_data.feature_map,
                    fid_opt,
                    lo_sec_tol,
                    hi_sec_tol,
                    pg.main_search_tol_ppm,
                )
            };
            let id_scans = &identified_primary_scans_by_run[run_idx];
            let id_fids = &identified_primary_fids_by_run[run_idx];
            let recal = &recalibrators[run_idx];

            for (orig_i, &(spec_i, hit_opt)) in best_primary_per_scan.iter().enumerate() {
                if !seen_orig[orig_i] {
                    continue;
                }
                let sec_cands = &run_data.second_peptide_candidates[orig_i];
                if sec_cands.is_empty() {
                    continue;
                }
                let spec = &recal_specs[spec_i];
                let valid_sec: Vec<PrecursorCandidateWithId> = sec_cands
                    .iter()
                    .copied()
                    .filter(|&(_, _, _, sp_fid)| {
                        sp_fid.is_some_and(|fid| {
                            !id_fids.contains(&fid)
                                && run_data.feature_map.feature_n_scans(fid) >= 2
                        })
                    })
                    .collect();
                if valid_sec.is_empty() {
                    continue;
                }
                let sec_ms2_p = msms_params_for(spec.analyzer, &sec_msms_params);
                let primary_entry_opt = if id_scans.contains(&orig_i) {
                    hit_opt.and_then(|h| main_db.entries.get(h.mod_peptide_idx as usize))
                } else {
                    None
                };
                if let Some(entry) = primary_entry_opt {
                    resolve_entry_mod_state_into(
                        &main_db,
                        &arena,
                        &main_params,
                        &reg,
                        entry,
                        &mut mod_state_buf,
                    );
                }

                let mut per_z_cache: Vec<(u8, PreparedMs2Spectrum)> = Vec::with_capacity(2);
                for (sp_mz, sp_z, sp_int, sp_fid) in valid_sec {
                    let eff_sp_z = sp_z.max(1);
                    let prep_idx =
                        if let Some(pos) = per_z_cache.iter().position(|(cz, _)| *cz == eff_sp_z) {
                            pos
                        } else {
                            let spec_for_z = build_second_peptide_spectrum_for_charge(
                                spec,
                                None,
                                sp_mz,
                                eff_sp_z,
                                sp_int,
                                sec_ms2_p,
                                primary_entry_opt.map(|entry| {
                                    (
                                        main_db.peptide_sequence(&arena, entry.peptide_id),
                                        &mod_state_buf,
                                    )
                                }),
                                &mut ions_buf,
                            );
                            per_z_cache.push((eff_sp_z, spec_for_z));
                            per_z_cache.len() - 1
                        };
                    // `sp_mz` for 3D features (`sp_fid.is_some()`) is already per-MS1-scan recalibrated in Stage 3.
                    let cal_sp_mz = if sp_fid.is_some() {
                        sp_mz
                    } else {
                        recal.recalibrate_mz(sp_mz, spec.rt_min)
                    };
                    second_specs.push(
                        per_z_cache[prep_idx]
                            .1
                            .with_precursor(cal_sp_mz, eff_sp_z, sp_int),
                    );
                    second_tols.push(tol_for_feat(sp_fid));
                    second_sp_fids.push(sp_fid);
                    second_orig_scan_idx.push(orig_i);
                }
            }

            if !second_specs.is_empty() {
                let sec_hits = search_grouped_by_analyzer_with_second(
                    &main_db,
                    &arena,
                    &main_params,
                    &reg,
                    &second_specs,
                    pg.main_search_tol_ppm,
                    Some(&second_tols),
                    &sec_msms_params,
                    false,
                    true,
                )?;
                let _ = second_orig_scan_idx;
                // Stock MaxQuant CIL `MQL [4915, 4940, 4941] IdentificationsSp::Reduce`:
                // Keep ONLY the single highest-`Score` Second-Peptide hit per `(run_idx, sp_fid)`
                // Multiplet BEFORE `PepCalcSp` and `FdrThresholdingSp` (preserving `Score == 0.0`
                // hits when a Multiplet has no positive hit).
                let unreduced: Vec<(Option<u32>, f64, RawPsmRecord)> = second_specs
                    .into_iter()
                    .zip(sec_hits)
                    .zip(second_tols)
                    .zip(second_sp_fids)
                    .filter_map(|(((sp_spec, sp_hit_opt), sp_tol), sp_fid)| {
                        let (mut sp_hit, sp_second_idx) = sp_hit_opt?;
                        sp_hit.is_second_peptide = true;
                        let score = sp_hit.score;
                        Some((
                            sp_fid,
                            score,
                            (run_idx, sp_spec, sp_hit, sp_second_idx, false, sp_tol),
                        ))
                    })
                    .collect();
                raw_psm_triples.extend(reduce_second_peptide_hits_by_multiplet(unreduced));
            }
        }
    }
    stage_times.push((
        "MS/MS main and second-peptide search".to_string(),
        t_s4.elapsed().as_secs_f64(),
    ));

    // === Stage 5: PTM Site Localization + PAVA PEP + 1% PSM/Protein/Site FDR + Quantification ===
    let t_s5 = Instant::now();
    let residue_var_mods: Vec<ModificationDef> = main_params
        .variable_mods
        .iter()
        .filter(|m| !m.is_nterm_mod() && !m.is_cterm_mod())
        .cloned()
        .collect();

    let built_candidates: Vec<(PsmCandidate, bool, f64, usize)> = raw_psm_triples
        .par_iter()
        .enumerate()
        .filter_map(|(triple_idx, (run_idx, spec, hit, _, is_peak, eff_tol))| {
            let entry = main_db.entries.get(hit.mod_peptide_idx as usize)?;
            let upep = main_db.peptide(hit.peptide_id)?;
            let is_decoy = upep.is_decoy(&arena);
            let is_contaminant = !is_decoy && upep.is_contaminant_only(&arena);
            let is_modified = entry.mod_len > 0;
            let theo_mz = neutral_mass_to_mz(hit.theo_neutral_mass, hit.charge.max(1));
            let mass_error_ppm = ((hit.obs_mz - theo_mz) / theo_mz) * 1e6;

            let ms2_p = msms_params_for(spec.analyzer, &mqpar.msms_params);
            let mut localizations = Vec::new();
            if is_modified && hit.score > 0.0 {
                for vmod in &residue_var_mods {
                    if main_db
                        .entry_mods(entry)
                        .iter()
                        .any(|m| m.mod_id == vmod.id)
                    {
                        if let Some(loc) = localize_entry_ptm_sites(
                            &main_db,
                            &arena,
                            &main_params,
                            &reg,
                            entry,
                            vmod,
                            spec,
                            ms2_p,
                            ms2_p.deisotoping,
                        ) {
                            localizations.push(loc);
                        }
                    }
                }
            }

            Some((
                PsmCandidate {
                    raw_file_idx: *run_idx,
                    rt_min: spec.rt_min,
                    precursor_intensity: spec.precursor_intensity,
                    hit: *hit,
                    is_decoy,
                    is_contaminant,
                    is_modified,
                    mass_error_ppm,
                    peptide_len: upep.len,
                    missed_cleavages: upep.missed_cleavages,
                    n_mods: entry.mod_len,
                    pep: 1.0,
                    q_value: 1.0,
                    localizations,
                },
                *is_peak,
                *eff_tol,
                triple_idx,
            ))
        })
        .collect();

    let mut psm_candidates = Vec::with_capacity(built_candidates.len());
    let mut psm_is_peak_apl = Vec::with_capacity(built_candidates.len());
    let mut psm_indiv_tols = Vec::with_capacity(built_candidates.len());
    let mut psm_triple_indices = Vec::with_capacity(built_candidates.len());
    for (cand, is_peak, eff_tol, triple_idx) in built_candidates {
        psm_candidates.push(cand);
        psm_is_peak_apl.push(is_peak);
        psm_indiv_tols.push(eff_tol);
        psm_triple_indices.push(triple_idx);
    }

    let n_runs = prepared_runs.len();

    compute_pep_and_qvalues_stratified(
        &mut psm_candidates,
        Some(&psm_is_peak_apl),
        Some((&main_db, &arena)),
    );

    // Exact Stock MaxQuant `MQL [4852/4853] Identifications::ProcessPeptides` -> `CalcAndromedaScore`:
    // After PEP calculation (deduplicated `MsLib [1301]`) and before `ValidMatch` (`Score >= 40, DeltaScore >= 6`),
    // re-score BOTH top-1 and runner-up (`loc1`) whenever either carries duplicate per-residue diagnostic ions.
    let has_fixed_diag = main_params
        .fixed_mods
        .iter()
        .any(|m| !m.diagnostic_ions.is_empty());
    let mut mod_state_dedup = ResolvedModState::default();
    let mut mod_state_annot = ResolvedModState::default();
    let mut ions_buf = TheoreticalIons::default();
    for (cand, &triple_idx) in psm_candidates.iter_mut().zip(psm_triple_indices.iter()) {
        let second_idx = raw_psm_triples[triple_idx].3;
        let second_n_mods = second_idx
            .and_then(|idx| main_db.entries.get(idx as usize))
            .map_or(0, |e| e.mod_len);
        if cand.hit.score > 0.0 && (cand.n_mods >= 2 || second_n_mods >= 2 || has_fixed_diag) {
            let spec = &raw_psm_triples[triple_idx].1;
            let ms2_p = if cand.hit.is_second_peptide {
                msms_params_for(spec.analyzer, &sec_msms_params)
            } else {
                msms_params_for(spec.analyzer, &mqpar.msms_params)
            };
            rescore_hit_annotated_top2_if_multi_diag(
                &mut cand.hit,
                second_idx,
                &main_db,
                &arena,
                &main_params,
                &reg,
                spec,
                ms2_p,
                &mut mod_state_dedup,
                &mut mod_state_annot,
                &mut ions_buf,
            );
        }
    }

    let raw_validated_psms = filter_psms_by_fdr_by_precursor_type(
        &psm_candidates,
        Some(&psm_is_peak_apl),
        mqpar.peptide_fdr,
        mqpar.min_score_modified,
        mqpar.min_delta_score_modified,
        mqpar.min_score_unmodified,
        mqpar.min_delta_score_unmodified,
    );

    let (protein_groups, validated_psms, prebuilt_site_tables) = apply_stock_fdr_cascade(
        raw_validated_psms,
        &main_db,
        &arena,
        &residue_var_mods,
        mqpar.protein_fdr,
        mqpar.site_fdr,
    );

    if let Some(ref diag_dir) = opts.diagnostics_dir {
        write_pipeline_diagnostics(
            diag_dir,
            &prepared_runs,
            &recalibrated_runs,
            &psm_candidates,
            &psm_is_peak_apl,
            &psm_indiv_tols,
            &validated_psms,
            pg.main_search_tol_ppm,
            &main_db,
            &arena,
            &reg,
        )?;
    }

    // `r.feature_map` was already recalibrated per-MS1-scan and sorted in Stage 3.
    let feature_maps: Vec<Ms1FeatureMap> = prepared_runs
        .iter()
        .map(|r| r.feature_map.clone_features_only())
        .collect();
    let psm_ms1_feat_pairs = assign_psm_ms1_features(&validated_psms, &feature_maps, 7.0, 0.3);
    let psm_ms1_intensities: Vec<f64> = psm_ms1_feat_pairs.iter().map(|&(v, _)| v).collect();
    let psm_ms1_feature_ids: Vec<Option<(usize, u32)>> =
        psm_ms1_feat_pairs.into_iter().map(|(_, fid)| fid).collect();

    let mut mbr_matrix = match_between_runs_matrix(
        &validated_psms,
        &psm_ms1_intensities,
        &feature_maps,
        n_runs,
        mqpar.match_between_runs,
        pg.main_search_tol_ppm,
        0.7,
    );
    let _norm_scales = delayed_normalize_mbr_matrix(&mut mbr_matrix, n_runs);

    // Compute MaxLFQ per protein group across runs
    let mut pep_keys_by_pep_id: FxHashMap<u32, Vec<(u32, u8)>> = FxHashMap::default();
    for &(mp_idx, z) in mbr_matrix.keys() {
        if let Some(entry) = main_db.entries.get(mp_idx as usize) {
            pep_keys_by_pep_id
                .entry(entry.peptide_id.0)
                .or_default()
                .push((mp_idx, z));
        }
    }
    let protein_lfq_by_exp: Vec<Vec<f64>> = protein_groups
        .iter()
        .map(|pg_rec| {
            let mut rows = Vec::new();
            for &pid in &pg_rec.peptide_ids {
                if let Some(keys) = pep_keys_by_pep_id.get(&pid.0) {
                    for k in keys {
                        if let Some(vec_r) = mbr_matrix.get(k) {
                            rows.push(vec_r.clone());
                        }
                    }
                }
            }
            if rows.is_empty() {
                vec![0.0; n_runs]
            } else {
                solve_maxlfq_profile(&rows, 2)
            }
        })
        .collect();

    let psm_reporters: Vec<Option<ReporterQuant>> = validated_psms
        .iter()
        .map(|v| {
            if !is_reporter_mode {
                return None;
            }
            prepared_runs
                .get(v.candidate.raw_file_idx)
                .and_then(|r| r.reporters_by_scan.get(&v.candidate.hit.scan_number.0))
                .cloned()
        })
        .collect();

    stage_times.push((
        "PTM localization, FDR, protein assembly, and quantification".to_string(),
        t_s5.elapsed().as_secs_f64(),
    ));

    // === Stage 6: Writing combined/txt/*.txt & combined/proc/#runningTimes.txt ===
    let t_s6 = Instant::now();
    let txt_dir = combined_dir.join("txt");
    let proc_dir = combined_dir.join("proc");

    let run_names: Vec<String> = prepared_runs.iter().map(|r| r.run_name.clone()).collect();
    let run_submitted_ms2: Vec<usize> = prepared_runs
        .iter()
        .map(|r| r.second_peptide_candidates.len())
        .collect();
    let experiments: Vec<String> = if mqpar.experiments.len() == n_runs
        && mqpar.experiments.iter().all(|s| !s.trim().is_empty())
    {
        mqpar.experiments.clone()
    } else {
        run_names.clone()
    };

    let write_ctx = TableWriteContext {
        mqpar: &mqpar,
        arena: &arena,
        reg: &reg,
        main_db: &main_db,
        run_names: &run_names,
        run_submitted_ms2: &run_submitted_ms2,
        experiments: &experiments,
        isobaric_channels: if is_reporter_mode {
            &pg.isobaric_labels
        } else {
            &[]
        },
        validated_psms: &validated_psms,
        psm_ms1_intensities: &psm_ms1_intensities,
        psm_ms1_feature_ids: &psm_ms1_feature_ids,
        psm_reporters: &psm_reporters,
        protein_groups: &protein_groups,
        protein_lfq_by_exp: &protein_lfq_by_exp,
    };

    write_standard_tables(&txt_dir, &write_ctx)?;

    let mut site_tables_written = Vec::new();
    for (vmod, site_rows) in residue_var_mods.iter().zip(prebuilt_site_tables.iter()) {
        let non_decoy_sites = site_rows
            .iter()
            .filter(|r| !r.is_decoy && !r.is_contaminant)
            .count();
        let path = write_modification_sites_table(&txt_dir, vmod, site_rows, &write_ctx)?;
        site_tables_written.push((vmod.title.clone(), path, non_decoy_sites));
    }

    stage_times.push(("Writing tables".to_string(), t_s6.elapsed().as_secs_f64()));
    write_running_times_table(&proc_dir, &stage_times)?;

    let target_psms = validated_psms
        .iter()
        .filter(|v| !v.candidate.is_decoy && !v.candidate.is_contaminant)
        .count();

    Ok(PipelineSummary {
        combined_dir,
        total_ms2_spectra,
        validated_psms: validated_psms.len(),
        target_psms,
        protein_groups: protein_groups
            .iter()
            .filter(|g| !g.is_decoy && !g.is_contaminant)
            .count(),
        site_tables_written,
        wall_seconds: wall_t0.elapsed().as_secs_f64(),
    })
}

#[allow(clippy::too_many_arguments)]
fn write_pipeline_diagnostics(
    diag_dir: &Path,
    prepared_runs: &[PreparedRunData],
    recalibrated_runs: &[Vec<PreparedMs2Spectrum>],
    all_candidates: &[PsmCandidate],
    all_is_peak_apl: &[bool],
    all_indiv_tols: &[f64],
    validated_psms: &[mq_fdr::ValidatedPsm],
    default_ppm_cut: f64,
    main_db: &DatabaseIndex,
    arena: &ProteinArena,
    reg: &ModificationRegistry,
) -> Result<()> {
    std::fs::create_dir_all(diag_dir)
        .with_context(|| format!("failed to create diagnostics dir {}", diag_dir.display()))?;

    // 1. Precursors boundary dump
    {
        let mut w = BufWriter::new(std::fs::File::create(diag_dir.join("precursors.tsv"))?);
        writeln!(
            w,
            "raw_file\tscan_number\trt_min\tprep_mz\tprep_charge\trecal_mz\tn_peaks\tn_sec_cands"
        )?;
        for (run, recal_specs) in prepared_runs.iter().zip(recalibrated_runs.iter()) {
            for ((prep, recal), &orig_i) in run
                .primary_spectra
                .iter()
                .zip(recal_specs.iter())
                .zip(run.primary_orig_scan_idx.iter())
            {
                let n_sec = run
                    .second_peptide_candidates
                    .get(orig_i)
                    .map_or(0, Vec::len);
                writeln!(
                    w,
                    "{}\t{}\t{:.4}\t{:.6}\t{}\t{:.6}\t{}\t{}",
                    run.run_name,
                    prep.scan_number.0,
                    prep.rt_min,
                    prep.precursor_mz,
                    prep.precursor_charge,
                    recal.precursor_mz,
                    prep.mzs.len(),
                    n_sec
                )?;
            }
        }
        w.flush()?;
    }

    // 2. All pre-FDR PSM candidates dump
    let mut passed_keys: rustc_hash::FxHashSet<(usize, u32, bool, u32, u8)> =
        rustc_hash::FxHashSet::default();
    for v in validated_psms {
        let c = &v.candidate;
        passed_keys.insert((
            c.raw_file_idx,
            c.hit.scan_number.0,
            c.hit.is_second_peptide,
            c.hit.mod_peptide_idx,
            c.hit.charge,
        ));
    }

    {
        let mut w = BufWriter::new(std::fs::File::create(diag_dir.join("all_candidates.tsv"))?);
        writeln!(
            w,
            "raw_file\tscan_number\tis_second_peptide\tis_peak\tsequence\tmods\tis_decoy\tis_contaminant\tis_modified\tcharge\tobs_mz\ttheo_mass\tmass_error_ppm\tppm_cutoff\tpassed_ppm_cut\tscore\tdelta_score\tmatched_peaks\tdiscriminant\tpep\tq_value\tpassed_fdr\tloc_summary"
        )?;
        for (c_idx, c) in all_candidates.iter().enumerate() {
            let is_peak = all_is_peak_apl.get(c_idx).copied().unwrap_or(false);
            let run_name = prepared_runs
                .get(c.raw_file_idx)
                .map_or("run", |r| r.run_name.as_str());
            let seq = String::from_utf8_lossy(main_db.peptide_sequence(arena, c.hit.peptide_id));
            let mods_str = main_db
                .entries
                .get(c.hit.mod_peptide_idx as usize)
                .map(|entry| {
                    let mut names: Vec<&str> = main_db
                        .entry_mods(entry)
                        .iter()
                        .filter_map(|m| reg.get_by_id(m.mod_id).map(|d| d.title.as_str()))
                        .collect();
                    if names.is_empty() {
                        "Unmodified".to_string()
                    } else {
                        names.sort_unstable();
                        names.join(",")
                    }
                })
                .unwrap_or_else(|| "Unmodified".to_string());
            let cut = all_indiv_tols
                .get(c_idx)
                .copied()
                .unwrap_or(default_ppm_cut);
            let key = (
                c.raw_file_idx,
                c.hit.scan_number.0,
                c.hit.is_second_peptide,
                c.hit.mod_peptide_idx,
                c.hit.charge,
            );
            let passed_fdr = passed_keys.contains(&key);
            let loc_sum: String = c
                .localizations
                .iter()
                .map(|l| l.probabilities_seq.as_str())
                .collect::<Vec<_>>()
                .join(";");
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.4}\t{:.4}\t{}\t{:.4}\t{:.4}\t{}\t{:.4}\t{:.6e}\t{:.6e}\t{}\t{}",
                run_name,
                c.hit.scan_number.0,
                c.hit.is_second_peptide,
                is_peak,
                seq,
                mods_str,
                c.is_decoy,
                c.is_contaminant,
                c.is_modified,
                c.hit.charge,
                c.hit.obs_mz,
                c.hit.theo_neutral_mass,
                c.mass_error_ppm,
                cut,
                c.mass_error_ppm.abs() <= cut + 1e-9,
                c.hit.score,
                c.hit.delta_score,
                c.hit.matched_peaks,
                psm_discriminant_score(c),
                c.pep,
                c.q_value,
                passed_fdr,
                loc_sum
            )?;
        }
        w.flush()?;
    }

    Ok(())
}

/// Stock MaxQuant CIL `MqUtil [3084, 3137] RawFileLayer::GetMs2ParentMz` + `MQL [5027]`:
/// Returns `Ms2Mz` (`MS:1000827` `isolation_target_mz`), falling back to `MS:1000744` `precursor_mz`
/// only when `isolation_target_mz` is unavailable (e.g. `.apl` or synthetic scans).
#[inline]
fn stock_ms2_parent_mz(scan: &mq_io::MsScan) -> Option<f64> {
    scan.isolation_target_mz
        .filter(|&m| m.is_finite() && m > 0.0)
        .or_else(|| scan.precursor_mz.filter(|&m| m.is_finite() && m > 0.0))
}

fn build_peak_fallback_precursors(
    scan_prec_mz: Option<f64>,
    _scan_prec_charge: Option<u8>,
    isolation_target_mz: Option<f64>,
    default_mz: f64,
) -> Vec<(f64, u8)> {
    // Stock MaxQuant CIL `[5029] GetMz` (`IL_00b7..00b9: charge = -1`) + `[5027] GetOrderImpl` (`IL_00ac..0171`):
    // Every `PEAK` scan (not matched to any 3D IsotopeCluster) searches BOTH `z = 2` and `z = 3`.
    let fallback_mz = scan_prec_mz
        .filter(|&m| m.is_finite() && m > 0.0)
        .or_else(|| isolation_target_mz.filter(|&m| m.is_finite() && m > 0.0))
        .unwrap_or(default_mz);
    vec![(fallback_mz, 2), (fallback_mz, 3)]
}

/// Stock MaxQuant CIL `MQL [4993] PrepareMsms` + `[5027] GetOrderImpl`:
/// For `PEAK` scans (`charge = -1`), First Search writes `z = 2` before `z = 3` into `MsmsData`, and
/// Main Search retrieves `MsmsData::GetSpectrumFromScanNumber(scan)` (the FIRST, `z = 2`-deisotoped peaklist!)
/// for BOTH `z = 2` and `z = 3`. Thus we deisotope once at `z = 2` and clone with precursor charge `z = 3`.
fn prepare_peak_fallback_spectra(
    scan: &MsScan,
    peak_mz: Option<f64>,
    default_mz: f64,
    ms2_p: &MsmsAnalyzerParams,
) -> Vec<PreparedMs2Spectrum> {
    let precs = build_peak_fallback_precursors(peak_mz, None, scan.isolation_target_mz, default_mz);
    let Some(&(fb_mz, first_z)) = precs.first() else {
        return Vec::new();
    };
    let mut s = scan.clone();
    s.precursor_mz = Some(fb_mz);
    s.precursor_charge = Some(first_z);
    let base_spec = deisotope_ms2_to_peaklist(&s, ms2_p, None);
    let mut out = Vec::with_capacity(precs.len());
    for &(mz, z) in &precs {
        if z == first_z && (mz - fb_mz).abs() <= 1e-12 {
            out.push(base_spec.clone());
        } else {
            out.push(base_spec.with_precursor(mz, z, scan.precursor_intensity));
        }
    }
    out
}

#[cfg(test)]
fn extract_ms2_scans_with_trigger_ms1_rts(scans: &[MsScan]) -> Vec<(&MsScan, f64)> {
    let mut last_ms1_rt: Option<f64> = None;
    let mut out = Vec::new();
    for s in scans {
        if s.ms_level == MsLevel::Ms1 && s.rt_min.is_finite() {
            last_ms1_rt = Some(s.rt_min);
        } else if s.ms_level == MsLevel::Ms2
            && s.precursor_mz.or(s.isolation_target_mz).unwrap_or(0.0) > 0.0
        {
            out.push((s, last_ms1_rt.unwrap_or(s.rt_min)));
        }
    }
    out
}

fn apply_stock_fdr_cascade(
    raw_validated_psms: Vec<ValidatedPsm>,
    main_db: &DatabaseIndex,
    arena: &ProteinArena,
    residue_var_mods: &[ModificationDef],
    protein_fdr: f64,
    site_fdr: f64,
) -> (
    Vec<ProteinGroupRecord>,
    Vec<ValidatedPsm>,
    Vec<Vec<ModificationSiteRow>>,
) {
    // Stock MaxQuant CIL `[2062] ApplyFdrs`:
    // 1. Run `FilterSites(site_fdr)` FIRST on `raw_validated_psms` (before `FilterProteins` removes
    //    single-peptide decoy protein groups), locking validated `(ProteinId, 1-based pos)` site keys
    //    and collecting non-decoy proteins rescued as `"Only identified by site"`.
    let prelim_pgs = assemble_razor_protein_groups(&raw_validated_psms, main_db, arena, 1.0);
    let mut valid_coords_per_mod: Vec<rustc_hash::FxHashSet<(mq_core::ProteinId, u32)>> =
        Vec::with_capacity(residue_var_mods.len());
    let mut pre_q_per_mod: Vec<FxHashMap<(mq_core::ProteinId, u32), f64>> =
        Vec::with_capacity(residue_var_mods.len());
    let mut rescued_site_proteins: rustc_hash::FxHashSet<mq_core::ProteinId> =
        rustc_hash::FxHashSet::default();

    for vmod in residue_var_mods {
        let pre_rows = build_modification_site_table(
            &raw_validated_psms,
            &prelim_pgs,
            main_db,
            arena,
            vmod,
            site_fdr,
        );
        let mut coords = rustc_hash::FxHashSet::default();
        let mut q_map = FxHashMap::default();
        for r in &pre_rows {
            coords.insert((r.leading_protein, r.leading_position_1based));
            q_map.insert((r.leading_protein, r.leading_position_1based), r.q_value);
            for (&pid, &pos) in r.proteins.iter().zip(r.positions_1based.iter()) {
                coords.insert((pid, pos));
                q_map.entry((pid, pos)).or_insert(r.q_value);
                if !r.is_decoy && arena.protein(pid).is_some_and(|pm| !pm.is_decoy) {
                    rescued_site_proteins.insert(pid);
                }
            }
        }
        valid_coords_per_mod.push(coords);
        pre_q_per_mod.push(q_map);
    }

    // 2. Run `FilterProteins(protein_fdr)` with `[2038]` factor optimization and `"Only identified by site"` rescue.
    let protein_groups = assemble_razor_protein_groups_with_site_rescue(
        &raw_validated_psms,
        main_db,
        arena,
        protein_fdr,
        &rescued_site_proteins,
    );
    let validated_psms =
        filter_psms_by_protein_groups(raw_validated_psms, &protein_groups, main_db, arena);

    // 3. Rebuild post-protein-group site rows (indexing into `validated_psms`) restricted strictly
    //    to Step 1's pre-FilterProteins 1%-Site-FDR validated coordinates.
    let site_tables = residue_var_mods
        .iter()
        .enumerate()
        .map(|(vmod_i, vmod)| {
            let valid_coords = &valid_coords_per_mod[vmod_i];
            let q_map = &pre_q_per_mod[vmod_i];
            let mut rows = build_modification_site_table(
                &validated_psms,
                &protein_groups,
                main_db,
                arena,
                vmod,
                1.0,
            );
            rows.retain(|r| {
                valid_coords.contains(&(r.leading_protein, r.leading_position_1based))
                    || r.proteins
                        .iter()
                        .zip(r.positions_1based.iter())
                        .any(|(&pid, &pos)| valid_coords.contains(&(pid, pos)))
            });
            for (new_id, r) in rows.iter_mut().enumerate() {
                r.site_id = new_id as u32;
                if let Some(&pre_q) = q_map.get(&(r.leading_protein, r.leading_position_1based)) {
                    r.q_value = pre_q;
                }
            }
            rows
        })
        .collect();

    (protein_groups, validated_psms, site_tables)
}

fn collect_primary_identifications_for_second_peptide(
    prelim_primary_cands: &mut [PsmCandidate],
    prelim_primary_is_peak: &[bool],
    prelim_primary_meta: &[(usize, usize, Option<u32>)],
    n_runs: usize,
    peptide_fdr: f64,
    db_ctx: Option<(&DatabaseIndex, &ProteinArena)>,
) -> (
    Vec<rustc_hash::FxHashSet<usize>>,
    Vec<rustc_hash::FxHashSet<u32>>,
) {
    // Stock MaxQuant CIL `MaxQuantLibS [8050] WorkflowModel::GetJobsDda` (`IL_0417..04b6`):
    // `IdentificationFilter -> PepCalculation -> FdrFilter ([4656, 4660] ApplyReverseHitThreshold @ peptideFdr)`
    // truncates `MultiIdentifications`, `IsotopeIdentifications`, and `PeakIdentifications` in place
    // BEFORE `SecPepMsmsGenerator ([5152])` calls `IsIdentified ([5830])` and `IsMultipletIdentified ([5831])`!
    compute_pep_and_qvalues_stratified(prelim_primary_cands, Some(prelim_primary_is_peak), db_ctx);
    let fdr_passed = filter_psms_by_fdr_by_precursor_type(
        prelim_primary_cands,
        Some(prelim_primary_is_peak),
        peptide_fdr,
        0.0,
        0.0,
        0.0,
        0.0,
    );
    let mut passed_forward_keys: rustc_hash::FxHashSet<(usize, u32, u32, u8)> =
        rustc_hash::FxHashSet::default();
    for v in &fdr_passed {
        let c = &v.candidate;
        if !c.is_decoy {
            passed_forward_keys.insert((
                c.raw_file_idx,
                c.hit.scan_number.0,
                c.hit.mod_peptide_idx,
                c.hit.charge,
            ));
        }
    }

    let mut id_scans = vec![rustc_hash::FxHashSet::default(); n_runs];
    let mut id_fids = vec![rustc_hash::FxHashSet::default(); n_runs];
    for (cand, &(r_idx, orig_i, fid_opt)) in
        prelim_primary_cands.iter().zip(prelim_primary_meta.iter())
    {
        let key = (
            cand.raw_file_idx,
            cand.hit.scan_number.0,
            cand.hit.mod_peptide_idx,
            cand.hit.charge,
        );
        if !cand.is_decoy && passed_forward_keys.contains(&key) && r_idx < n_runs {
            id_scans[r_idx].insert(orig_i);
            if let Some(fid) = fid_opt {
                id_fids[r_idx].insert(fid);
            }
        }
    }
    (id_scans, id_fids)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_andromeda::{LocalizationResult, SiteLocalization};
    use mq_core::{ParameterGroup, ScanNumber};

    #[test]
    fn peak_fallback_emits_z2_and_z3_and_stock_fdr_cascade_locks_pre_protein_site_fdr_while_rescuing_site_groups(
    ) {
        // 1. Stock `[5027] GetOrderImpl` + `[5029] GetMz` (`IL_00b7..00b9: charge = -1` for every PEAK scan):
        //    For any PEAK scan (no matched IsotopeCluster), Stock NEVER trusts vendor `precursor_charge`
        //    and ALWAYS emits BOTH `(mz, z=2)` and `(mz, z=3)`.
        assert_eq!(
            build_peak_fallback_precursors(Some(612.34), Some(3), Some(612.84), 612.34),
            vec![(612.34, 2), (612.34, 3)]
        );
        assert_eq!(
            build_peak_fallback_precursors(Some(612.34), None, Some(612.84), 612.34),
            vec![(612.34, 2), (612.34, 3)]
        );
        assert_eq!(
            build_peak_fallback_precursors(Some(612.34), Some(0), None, 612.34),
            vec![(612.34, 2), (612.34, 3)]
        );
        // Stock `MqUtil [3084] GetMs2ParentMz` + `MQL [5027] GetOrderImpl`:
        // When an unmatched PEAK scan has `peak_mz = None`, fallback MUST prefer `MS:1000827`
        // `isolation_target_mz` (`989.5522`) over Thermo `-1/z`-backstepped `precursor_mz` (`989.0512`).
        let sc_15946 = mq_io::MsScan {
            scan_number: ScanNumber(15946),
            ms_level: mq_io::MsLevel::Ms2,
            precursor_mz: Some(989.0512),
            isolation_target_mz: Some(989.5522),
            precursor_charge: Some(2),
            ..mq_io::MsScan::default()
        };
        assert_eq!(
            stock_ms2_parent_mz(&sc_15946),
            Some(989.5522),
            "Stock [3084] GetMs2ParentMz must prefer MS:1000827 isolation_target_mz over MS:1000744 precursor_mz"
        );

        // 2. Stock `[2062] ApplyFdrs`:
        //    - Multi-peptide hub protein P1 has 1 high-confidence K-site (score 120, PEP 1e-4) AND
        //      1 terrible high-PEP K-site (score 41, PEP 0.12) located below a 1-peptide decoy site (score 75, PEP 0.01)
        //      in a 10-target + 1-decoy cohort (`1 / 10 = 10% > 1%` at rank 11, while suppose 100 clean sites exist above the decoy!).
        //      Here let's construct 100 clean target sites above 2 decoy sites (so `1 / 100 = 1%` passes the top 100 sites,
        //      while the 2nd decoy at rank 103 makes `2 / 101 = 1.98% > 1%`, REJECTING P1's noisy site #101 at score 41!).
        //    - Meanwhile, 1-peptide target protein P_SITE has PEP 0.03 (too weak to pass 1% protein FDR on its own!),
        //      but its site (score 95) IS among the top 100 validated 1%-Site-FDR sites -> MUST be rescued as `only_identified_by_site`!
        //    - Crucially, after `FilterProteins(0.01)` deletes the 2 single-peptide decoy proteins, P1's rejected site (score 41)
        //      MUST STAY REJECTED (NOT sneak back in with `0 / 101 = 0%` post-protein decoy FDR)!
        let mut fasta = String::new();
        // Multi-peptide protein P00001 with 2 distinct modified K peptides + 2 unmodified peptides
        fasta.push_str(">sp|P00001|HUB_HUMAN Hub\nMGOODSITEKAVEPTWOKR\n");
        // 99 single-peptide clean multi-peptide-supported proteins P00002..P00100 (each with 2 low-PEP peptides so they pass protein FDR)
        for idx in 2..=100_u32 {
            fasta.push_str(&format!(
                ">sp|P{idx:05}|PROT{idx}_HUMAN Clean\nMCLEANSITE{idx:02}KAVEP{idx:02}TWOKR\n"
            ));
        }
        // Wait: digits aren't amino acids! Let's build valid 20-AA distinct peptides!
        fasta.clear();
        let alphabet = b"ADEFGHILMNQSTVWY";
        let encode_tag = |mut n: usize| -> String {
            let mut s = [b'A'; 4];
            for slot in &mut s {
                *slot = alphabet[n % alphabet.len()];
                n /= alphabet.len();
            }
            String::from_utf8(s.to_vec()).unwrap()
        };
        let hub_good = format!("AG{}SKALR", encode_tag(1));
        let hub_noisy = format!("AG{}TKALR", encode_tag(2));
        let hub_unmod = format!("AG{}VLR", encode_tag(3));
        fasta.push_str(&format!(
            ">sp|P00001|HUB_HUMAN Hub\nMR{hub_good}{hub_noisy}{hub_unmod}\n"
        ));
        let mut clean_mod_seqs = Vec::new();
        let mut clean_unmod_seqs = Vec::new();
        for idx in 2..=99_usize {
            let mseq = format!("DG{}SKALR", encode_tag(idx * 2));
            let useq = format!("EG{}VLR", encode_tag(idx * 2 + 1));
            fasta.push_str(&format!(
                ">sp|P{idx:05}|CLEAN{idx}_HUMAN Clean\nMR{mseq}{useq}\n"
            ));
            clean_mod_seqs.push(mseq);
            clean_unmod_seqs.push(useq);
        }
        // 1-peptide target protein P_SITE (PEP 0.025 -> fails 1% protein FDR due to unmodified decoy proteins at PEP 0.005,
        // but passes 1% site FDR ahead of the 2 modified decoy sites at PEP 0.040 & 0.042 -> rescued by site!)
        let rescue_seq = format!("FG{}SKALR", encode_tag(500));
        fasta.push_str(&format!(">sp|P00999|RESCUE_HUMAN Rescue\nMR{rescue_seq}\n"));
        // 1-peptide unmodified target protein P_NOSITE (PEP 0.025 -> fails 1% protein FDR and has NO site -> rejected!)
        let nosite_seq = format!("GG{}VLR", encode_tag(501));
        fasta.push_str(&format!(">sp|P00888|NOSITE_HUMAN NoSite\nMR{nosite_seq}\n"));
        // Two 1-peptide modified-decoy-generating proteins (PEP 0.040 & 0.042 -> reject hub_noisy PEP 0.090 in Site FDR, then dropped by Protein FDR!)
        let dec1_fwd = format!("HG{}SKALR", encode_tag(601));
        let dec2_fwd = format!("IG{}SKALR", encode_tag(602));
        fasta.push_str(&format!(">sp|P09001|DF1_HUMAN DF1\nMR{dec1_fwd}\n"));
        fasta.push_str(&format!(">sp|P09002|DF2_HUMAN DF2\nMR{dec2_fwd}\n"));
        // Two 1-peptide unmodified-decoy-generating proteins (PEP 0.005 & 0.006 -> enforce strict 1% Protein FDR cutoff on 1-peptide proteins!)
        let udec1_fwd = format!("LG{}VLR", encode_tag(603));
        let udec2_fwd = format!("MG{}VLR", encode_tag(604));
        fasta.push_str(&format!(">sp|P09003|UDF1_HUMAN UDF1\nMR{udec1_fwd}\n"));
        fasta.push_str(&format!(">sp|P09004|UDF2_HUMAN UDF2\nMR{udec2_fwd}\n"));

        let arena = ProteinArena::from_fasta_str(&fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let lac = reg.get_by_title("Lactyl (K)").expect("Lactyl (K)").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 7,
            variable_mods: vec![lac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let find_entry =
            |seq_str: &str, want_mod: bool, want_decoy: bool| -> (u32, mq_core::PeptideId, usize) {
                for (e_idx, e) in db.entries.iter().enumerate() {
                    let p = db.peptide(e.peptide_id).unwrap();
                    if p.is_decoy(&arena) == want_decoy
                        && (e.mod_len > 0) == want_mod
                        && p.sequence(&arena) == seq_str.as_bytes()
                    {
                        return (e_idx as u32, e.peptide_id, p.len as usize);
                    }
                }
                panic!("missing entry seq={seq_str} mod={want_mod} dec={want_decoy}");
            };
        let find_any_decoy_for_prot =
            |rev_acc_sub: &str, want_mod: bool| -> (u32, mq_core::PeptideId, usize) {
                for (e_idx, e) in db.entries.iter().enumerate() {
                    if (e.mod_len == 1) != want_mod
                        || (want_mod && e.mod_len != 1)
                        || (!want_mod && e.mod_len != 0)
                    {
                        continue;
                    }
                    let p = db.peptide(e.peptide_id).unwrap();
                    if !p.is_decoy(&arena) {
                        continue;
                    }
                    let belongs = p.protein_occurrences.iter().any(|&(pid, _)| {
                        arena
                            .protein(pid)
                            .is_some_and(|pm| pm.accession.contains(rev_acc_sub))
                    });
                    if belongs {
                        return (e_idx as u32, e.peptide_id, p.len as usize);
                    }
                }
                panic!("missing decoy entry for {rev_acc_sub} want_mod={want_mod}");
            };

        let mk_vpsm = |scan: u32,
                       (mp_idx, pep_id, plen): (u32, mq_core::PeptideId, usize),
                       is_mod: bool,
                       is_dec: bool,
                       score: f64,
                       pep: f64|
         -> ValidatedPsm {
            let loc = if is_mod {
                let entry = &db.entries[mp_idx as usize];
                let pos = db.entry_mods(entry)[0].pos as usize;
                vec![LocalizationResult {
                    mod_id: lac.id,
                    probabilities_seq: "SEQK(1)".to_string(),
                    site_probs: vec![SiteLocalization {
                        residue_offset: pos,
                        prob: 1.0,
                        score_diff: score,
                    }],
                    best_localization_score: score,
                }]
            } else {
                Vec::new()
            };
            ValidatedPsm {
                psm_id: scan,
                candidate: PsmCandidate {
                    raw_file_idx: 0,
                    rt_min: 10.0,
                    precursor_intensity: 1e6,
                    hit: RawPsmHit {
                        scan_number: ScanNumber(scan),
                        peptide_id: pep_id,
                        mod_peptide_idx: mp_idx,
                        obs_mz: 500.0,
                        theo_neutral_mass: 998.0,
                        charge: 2,
                        score,
                        delta_score: 25.0,
                        matched_peaks: 10,
                        is_second_peptide: false,
                    },
                    is_decoy: is_dec,
                    is_contaminant: false,
                    is_modified: is_mod,
                    mass_error_ppm: 0.2,
                    peptide_len: plen as u16,
                    missed_cleavages: 0,
                    n_mods: u8::from(is_mod),
                    pep,
                    q_value: 0.001,
                    localizations: loc,
                },
            }
        };

        let mut raw_psms = Vec::new();
        let mut sc = 1_u32;
        // Hub protein: 1 good site (score 130, pep 1e-5), 1 noisy site (score 41, pep 0.09), 1 unmod (score 110, pep 1e-5)
        raw_psms.push(mk_vpsm(
            sc,
            find_entry(&hub_good, true, false),
            true,
            false,
            130.0,
            1e-5,
        ));
        sc += 1;
        raw_psms.push(mk_vpsm(
            sc,
            find_entry(&hub_noisy, true, false),
            true,
            false,
            41.0,
            0.09,
        ));
        sc += 1;
        raw_psms.push(mk_vpsm(
            sc,
            find_entry(&hub_unmod, false, false),
            false,
            false,
            110.0,
            1e-5,
        ));
        sc += 1;

        for (mseq, useq) in clean_mod_seqs.iter().zip(clean_unmod_seqs.iter()) {
            raw_psms.push(mk_vpsm(
                sc,
                find_entry(mseq, true, false),
                true,
                false,
                115.0,
                1e-4,
            ));
            sc += 1;
            raw_psms.push(mk_vpsm(
                sc,
                find_entry(useq, false, false),
                false,
                false,
                105.0,
                1e-4,
            ));
            sc += 1;
        }
        // Rescue protein (100th clean target site at score 95, PEP 0.025 -> passes 1% Site FDR, rescued into ProteinGroups!)
        raw_psms.push(mk_vpsm(
            sc,
            find_entry(&rescue_seq, true, false),
            true,
            false,
            95.0,
            0.025,
        ));
        sc += 1;
        // Unrescued 1-peptide unmodified target protein (PEP 0.025 -> fails 1% Protein FDR and has NO site -> rejected!)
        raw_psms.push(mk_vpsm(
            sc,
            find_entry(&nosite_seq, false, false),
            false,
            false,
            85.0,
            0.025,
        ));
        sc += 1;
        // 2 single-peptide unmodified decoy proteins at PEP 0.005 & 0.006 (enforce 1% Protein FDR cutoff!)
        raw_psms.push(mk_vpsm(
            sc,
            find_any_decoy_for_prot("P09003", false),
            false,
            true,
            92.0,
            0.005,
        ));
        sc += 1;
        raw_psms.push(mk_vpsm(
            sc,
            find_any_decoy_for_prot("P09004", false),
            false,
            true,
            91.0,
            0.006,
        ));
        sc += 1;
        // 2 single-peptide modified decoy proteins with sites at score 70 & 65, PEP 0.040 & 0.042 (above hub_noisy PEP 0.090!)
        raw_psms.push(mk_vpsm(
            sc,
            find_any_decoy_for_prot("P09001", true),
            true,
            true,
            70.0,
            0.040,
        ));
        sc += 1;
        raw_psms.push(mk_vpsm(
            sc,
            find_any_decoy_for_prot("P09002", true),
            true,
            true,
            65.0,
            0.042,
        ));

        let (pgs, _vpsms, site_tables) = apply_stock_fdr_cascade(
            raw_psms,
            &db,
            &arena,
            std::slice::from_ref(&lac),
            0.01,
            0.01,
        );

        // 1) P00999 (RESCUE_HUMAN) MUST be rescued into `protein_groups`, while P00888 (NOSITE_HUMAN) MUST be rejected!
        let has_prot = |acc_sub: &str| -> bool {
            pgs.iter().any(|g| {
                g.protein_ids.iter().any(|&pid| {
                    arena
                        .protein(pid)
                        .is_some_and(|pm| pm.accession.contains(acc_sub))
                })
            })
        };
        assert!(
            has_prot("P00999"),
            "P00999 owning a 1%-Site-FDR validated site must be rescued into protein_groups"
        );
        assert!(
            !has_prot("P00888"),
            "P00888 lacking a validated site must still be rejected by 1% Protein FDR"
        );

        // 2) Hub's rejected low-score site (score 41, below 2 decoys at 70 & 65 -> 2/101 = 1.98% > 1%)
        //    MUST NOT sneak back into `Lactyl (K)Sites.txt` after `FilterProteins(0.01)` deletes the 2 decoy protein groups!
        let target_sites: Vec<&ModificationSiteRow> = site_tables[0]
            .iter()
            .filter(|r| !r.is_decoy && !r.is_contaminant)
            .collect();
        assert_eq!(
            target_sites.len(),
            100,
            "expected exactly 100 validated target sites (hub_good + 98 clean + rescue; hub_noisy score=41 rejected), got {}",
            target_sites.len()
        );
        assert!(
            target_sites.iter().all(|r| r.best_localization_score >= 90.0),
            "rejected pre-FilterProteins site (score 41) leaked back in after decoy protein removal!"
        );
    }

    #[test]
    fn first_search_keeps_main_var_mods_capped_at_2_and_4000_da_when_use_var_mods_first_search_is_false_stock_7214(
    ) {
        let reg = ModificationRegistry::builtin_defaults();
        let mut mqpar = MqPar {
            max_peptide_mass: 4600.0,
            ..MqPar::default()
        };
        mqpar.parameter_groups.push(ParameterGroup {
            max_n_mods: 5,
            fixed_modifications: vec!["Carbamidomethyl (C)".to_string()],
            variable_modifications: vec![
                "Oxidation (M)".to_string(),
                "Acetyl (Protein N-term)".to_string(),
                "Lactyl (K)".to_string(),
            ],
            use_var_mods_first_search: false,
            var_mods_first_search: Vec::new(),
            ..ParameterGroup::default()
        });

        // Stock MaxQuant CIL `[7214] GroupParams::GetSearchEngineParams` (`IL_0001..003f, 00a7, 0113`):
        // When `useVariableModificationsFirstSearch == false` and `enzymeMode == 0`, First Search
        // retains ALL main `variableModifications` with `maxNmods = min(2, pg.maxNmods)` and
        // `maxPeptideMass = min(4000.0, mqpar.maxPeptideMass)`.
        let (first_p, main_p) =
            build_first_and_main_params(&mqpar, &reg).expect("build_first_and_main_params");
        assert_eq!(main_p.variable_mods.len(), 3);
        assert_eq!(main_p.max_n_mods, 5);
        assert_eq!(
            first_p.variable_mods.len(),
            3,
            "Stock [7214] retains main variableModifications when useVarModsFirstSearch=False, got {:?}",
            first_p.variable_mods
        );
        assert_eq!(first_p.max_n_mods, 2);
        assert!((first_p.max_peptide_mass - 4000.0).abs() < 1e-9);
    }

    #[test]
    fn second_peptide_msms_params_enforces_stock_min_topx_20_floor() {
        let mut base = MsmsParamsSet::default();
        base.ftms.topx = 8; // TMT6plex FTMS HCD Top 8 (like PXD051809)
        base.itms.topx = 12;
        base.tof.topx = 24;
        let sec = build_second_peptide_msms_params(&base);
        assert_eq!(
            sec.ftms.topx, 20,
            "Stock SecondPeptide::WriteSearchEngineParams [5154] sets Topx = Math.Max(Topx, 20), got {}",
            sec.ftms.topx
        );
        assert_eq!(sec.itms.topx, 20);
        assert_eq!(sec.tof.topx, 24);
    }

    #[test]
    fn extract_ms2_scans_with_trigger_ms1_rts_maps_each_ms2_to_immediately_preceding_ms1_survey_scan_stock_2594(
    ) {
        let scans = vec![
            MsScan {
                scan_number: ScanNumber(10),
                ms_level: MsLevel::Ms1,
                rt_min: 12.00,
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(11),
                ms_level: MsLevel::Ms2,
                rt_min: 12.012,
                precursor_mz: Some(500.25),
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(12),
                ms_level: MsLevel::Ms2,
                rt_min: 12.025,
                precursor_mz: Some(612.31),
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(13),
                ms_level: MsLevel::Ms1,
                rt_min: 12.040,
                ..MsScan::default()
            },
            MsScan {
                scan_number: ScanNumber(14),
                ms_level: MsLevel::Ms2,
                rt_min: 12.055,
                isolation_target_mz: Some(710.35),
                ..MsScan::default()
            },
        ];
        let pairs = extract_ms2_scans_with_trigger_ms1_rts(&scans);
        assert_eq!(pairs.len(), 3);
        assert_eq!(pairs[0].0.scan_number, ScanNumber(11));
        assert!((pairs[0].1 - 12.00).abs() < 1e-12);
        assert_eq!(pairs[1].0.scan_number, ScanNumber(12));
        assert!((pairs[1].1 - 12.00).abs() < 1e-12);
        assert_eq!(pairs[2].0.scan_number, ScanNumber(14));
        assert!((pairs[2].1 - 12.040).abs() < 1e-12);
    }

    #[test]
    fn second_peptide_marks_only_1pct_psm_fdr_validated_forward_primary_hits_stock_8050_4660_5830_5831(
    ) {
        // Stock MaxQuant CIL `MaxQuantLibS [8050] GetJobsDda` (`IL_0424..04b6`) + `[4656, 4660]` + `[5830, 5831]`:
        // `PepCalculation -> FdrFilter (ApplyReverseHitThreshold @ 1% PSM FDR)` runs BEFORE `SecPepMsmsGenerator`!
        // Therefore `IsIdentified` (`id_scans`) and `IsMultipletIdentified` (`id_fids`) MUST contain ONLY
        // 1%-PSM-FDR-validated forward primary hits:
        // 1) High-confidence forward hits above the 1% FDR boundary (`Score 120..220`) mark `id_scans` & `id_fids`.
        // 2) Weak forward primary hits below the 1% FDR boundary (`Score = 22.0`, behind decoys at `Score = 55..60`)
        //    MUST NOT mark `id_scans` or `id_fids` (so genuine co-isolated Multiplets are NOT blocked and random
        //    garbage primary fragments are NOT subtracted from real second-peptide spectra!).
        // 3) Decoy hits NEVER mark `id_scans` or `id_fids`.
        let mk_cand = |idx: u32, score: f64, is_decoy: bool| PsmCandidate {
            raw_file_idx: 0,
            rt_min: 20.0,
            precursor_intensity: 1e6,
            hit: RawPsmHit {
                scan_number: ScanNumber(1000 + idx),
                peptide_id: mq_core::PeptideId(idx),
                mod_peptide_idx: idx,
                charge: 2,
                obs_mz: 600.3,
                theo_neutral_mass: 1198.58,
                score,
                delta_score: 25.0,
                matched_peaks: 12,
                is_second_peptide: false,
            },
            is_decoy,
            is_contaminant: false,
            is_modified: false,
            mass_error_ppm: 0.2,
            peptide_len: 10,
            missed_cleavages: 0,
            n_mods: 0,
            pep: 1.0,
            q_value: 1.0,
            localizations: Vec::new(),
        };

        let mut cands = Vec::new();
        let mut is_peak = Vec::new();
        let mut meta = Vec::new();
        // 105 clean target hits (Score 120..224 -> pass 1% PSM FDR)
        for i in 0..105_u32 {
            cands.push(mk_cand(i, 120.0 + f64::from(i), false));
            is_peak.push(false);
            meta.push((0_usize, i as usize, Some(1000 + i)));
        }
        // 3 decoys at Score 55..60 (3 / 105 = 2.86% > 1% -> cuts off everything below Score 60!)
        for d in 0..3_u32 {
            let idx = 200 + d;
            cands.push(mk_cand(idx, 55.0 + f64::from(d) * 2.0, true));
            is_peak.push(false);
            meta.push((0_usize, idx as usize, Some(2000 + d)));
        }
        // 1 weak forward hit at Score 22.0 (fails 1% PSM FDR -> MUST NOT be marked identified!)
        cands.push(mk_cand(300, 22.0, false));
        is_peak.push(false);
        meta.push((0_usize, 300_usize, Some(3000_u32)));

        let (id_scans, id_fids) = collect_primary_identifications_for_second_peptide(
            &mut cands, &is_peak, &meta, 1, 0.01, None,
        );
        assert!(
            id_scans[0].contains(&0) && id_fids[0].contains(&1000),
            "1%-PSM-FDR-validated forward primary hit must mark id_scans and id_fids"
        );
        assert!(
            !id_scans[0].contains(&200) && !id_fids[0].contains(&2000),
            "decoy primary hit must never mark scan or Multiplet as identified"
        );
        assert!(
            !id_scans[0].contains(&300) && !id_fids[0].contains(&3000),
            "Stock [8050/4660] FdrFilter removes non-1%-FDR forward hit Score=22.0 BEFORE SecondPeptide; must NOT mark id_scans or id_fids!"
        );
    }

    #[test]
    fn second_peptide_spectrum_reuses_prepared_primary_peaks_and_subtracts_dependent_losses_stock_5152_5155(
    ) {
        // Reproduces Stock MaxQuant CIL `MQL [5152] IL_0461` (`MsmsData::GetSpectrumFromScanNumber`)
        // + `MQL [5155] SecondPeptide::GetSpectrum` (`IL_00e3..01c6`):
        // 1) Stock starts from the ALREADY-deisotoped, ALREADY-TopX-filtered primary `MsmsSpectrum`
        //    (NEVER re-deisotoping raw scans at `topx = 20`, which resurrects low-intensity raw noise
        //    peaks that primary `topx = 12` already discarded!).
        // 2) When primary scan is identified, Stock subtracts theoretical ions computed with
        //    `ScoreArgs(higherCharges=true, water=true, ammonia=true, dependentLosses=true)`,
        //    so modification-dependent neutral losses (e.g. Ox(M) `-63.998285 Da` CH4OS) are also removed.
        use mq_core::chem::{aa_monoisotopic_mass, MASS_PROTON, MASS_WATER};
        use mq_io::FragMethod;

        let seq = b"AMSTVK";
        let ox_delta = 15.994_914_62_f64;
        let ox_loss = 63.998_285_47_f64;
        let mut mod_state = ResolvedModState::default();
        mod_state.clear(seq.len());
        mod_state.res_deltas[1] = ox_delta;
        mod_state.dep_losses.push((1, ox_loss));

        // Exact b3 (`A M(ox) S`) and its dependent loss `b3 - CH4OS`
        let b3_mz = aa_monoisotopic_mass(b'A').unwrap()
            + aa_monoisotopic_mass(b'M').unwrap()
            + ox_delta
            + aa_monoisotopic_mass(b'S').unwrap()
            + MASS_PROTON;
        let b3_dep_loss_mz = b3_mz - ox_loss;
        let sec_signal_mz = 412.2345_f64; // genuine second-peptide peak inside prepared primary spectrum
        let y1_mz = aa_monoisotopic_mass(b'K').unwrap() + MASS_WATER + MASS_PROTON;

        // Raw scan contains 15 peaks in 400..490 Da (12 stronger + 3 weak noise peaks dropped by primary topx=12)
        // plus primary b3, primary b3-CH4OS dependent loss, and y1.
        let mut raw_peaks: Vec<(f64, f32)> = vec![
            (y1_mz, 40_000.0),
            (b3_dep_loss_mz, 35_000.0),
            (b3_mz, 50_000.0),
            (sec_signal_mz, 30_000.0),
        ];
        // Add 11 strong background peaks and 3 weak raw noise peaks in [420..480] Da
        for i in 0..11_usize {
            raw_peaks.push((420.0 + (i as f64) * 3.0, 20_000.0 - (i as f32) * 500.0));
        }
        let dropped_raw_noise_mzs = [465.1111_f64, 470.2222_f64, 475.3333_f64];
        for &nmz in &dropped_raw_noise_mzs {
            raw_peaks.push((nmz, 500.0)); // rank 13..15 in 400..500 Da -> dropped by primary topx=12!
        }
        raw_peaks.sort_by(|a, b| a.0.total_cmp(&b.0));

        let raw_scan = MsScan {
            scan_number: ScanNumber(1287),
            ms_level: MsLevel::Ms2,
            rt_min: 15.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: Some(500.25),
            isolation_target_mz: Some(500.25),
            isolation_window: Some((499.5, 501.0)),
            precursor_charge: Some(2),
            precursor_intensity: 1e6,
            inv_k0: None,
            is_centroided: true,
            mzs: raw_peaks.iter().map(|p| p.0).collect(),
            intensities: raw_peaks.iter().map(|p| p.1).collect(),
        };

        let prim_ms2_p = MsmsAnalyzerParams::default_ftms(); // topx = 12
        let mut sec_ms2_p = prim_ms2_p.clone();
        sec_ms2_p.topx = 20;

        let primary_spec = deisotope_ms2_to_peaklist(&raw_scan, &prim_ms2_p, None);
        // Confirm the 3 weak raw noise peaks were indeed dropped during primary preparation
        for &nmz in &dropped_raw_noise_mzs {
            assert!(
                !primary_spec.mzs.iter().any(|&m| (m - nmz).abs() < 1e-3),
                "primary topx=12 must drop weak noise peak {nmz}"
            );
        }
        assert!(
            primary_spec
                .mzs
                .iter()
                .any(|&m| (m - b3_dep_loss_mz).abs() < 1e-3),
            "primary spectrum contains b3-CH4OS peak before subtraction"
        );

        let mut ions_buf = TheoreticalIons::default();
        let sec_spec = build_second_peptide_spectrum_for_charge(
            &primary_spec,
            Some(&raw_scan),
            500.75,
            2,
            5e5,
            &sec_ms2_p,
            Some((seq, &mod_state)),
            &mut ions_buf,
        );

        // 1) Stock [5152] IL_0461: must NOT resurrect dropped raw noise peaks from raw_scan!
        for &nmz in &dropped_raw_noise_mzs {
            assert!(
                !sec_spec.mzs.iter().any(|&m| (m - nmz).abs() < 1e-3),
                "Stock [5152/5155] must reuse already-prepared primary MsmsSpectrum, NOT resurrect raw noise peak {nmz}!"
            );
        }
        // 2) Stock [5155] IL_00ee..00f0: must subtract primary dependent neutral loss `b3 - CH4OS`!
        assert!(
            !sec_spec
                .mzs
                .iter()
                .any(|&m| (m - b3_dep_loss_mz).abs() < 1e-3),
            "Stock [5155] dependentLosses=true must subtract primary Ox(M) neutral-loss peak {b3_dep_loss_mz}"
        );
        // 3) Genuine non-primary second-peptide peak must survive!
        assert!(
            sec_spec
                .mzs
                .iter()
                .any(|&m| (m - sec_signal_mz).abs() < 1e-3),
            "genuine second-peptide peak {sec_signal_mz} must be preserved"
        );
    }

    #[test]
    fn collect_calibration_points_excludes_peak_scans_and_dedups_by_feature_rt_apex_stock_5115_2165_6504(
    ) {
        // Exact Stock MaxQuant CIL `MQL [5115] ParseForRecalibration` (`QueryType == 0 || 1`, NEVER
        // `QueryType == 2` `PEAK`) + `MQL [6504] PeakListLayerData::GetRt` (returns `feature.rt_apex_min`
        // for 3D IsotopeClusters and `NaN` for `PEAK` scans) + `MQL [2165] ReadData` deduplication:
        // 1. Multiple MS2 scans triggered on the SAME 3D feature at different MS2 RTs (`20.1`, `20.3`)
        //    must collapse to ONE calibration point anchored at `feature.rt_apex_min` (`20.20`).
        // 2. High-scoring `PEAK` scans (`fid == None`) must be EXCLUDED when `sil0_only == true`.
        use mq_core::chem::{mz_to_neutral_mass, MASS_PROTON};
        use mq_core::ScanNumber;
        use mq_io::FragMethod;
        use mq_ms1::Ms1Feature;

        let fasta = ">sp|P99999|CAL_HUMAN\nMKPEPTIDER\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (entry_idx, entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| !db.peptide(e.peptide_id).unwrap().is_decoy(&arena))
            .expect("target entry");
        let theo_mz = entry.neutral_mass / 2.0 + MASS_PROTON;
        let obs_mz = theo_mz * (1.0 + 3.0e-6);

        let fmap = Ms1FeatureMap {
            features: vec![Ms1Feature {
                id: 0,
                monoisotopic_mz: obs_mz,
                neutral_mass: entry.neutral_mass,
                charge: 2,
                rt_apex_min: 20.20,
                rt_start_min: 20.0,
                rt_end_min: 20.5,
                intensity_sum: 1e7,
                intensity_apex: 5e6,
                n_isotopes: 3,
            }],
            feature_se_ppm: vec![0.08],
            feature_n_scans: vec![8],
            peaks: Vec::new(),
        };

        let mk_spec = |scan: u32, rt: f64, mz: f64| PreparedMs2Spectrum {
            scan_number: ScanNumber(scan),
            rt_min: rt,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: mz,
            precursor_charge: 2,
            precursor_neutral_mass: mz_to_neutral_mass(mz, 2),
            precursor_intensity: 1e6,
            inv_k0: None,
            mzs: vec![200.0],
            intensities: vec![10_000.0],
            topx_ranks: vec![0],
        };
        let mk_hit = |scan: u32, mz: f64| {
            Some(RawPsmHit {
                scan_number: ScanNumber(scan),
                mod_peptide_idx: entry_idx as u32,
                peptide_id: entry.peptide_id,
                score: 120.0,
                delta_score: 40.0,
                matched_peaks: 10,
                theo_neutral_mass: entry.neutral_mass,
                obs_mz: mz,
                charge: 2,
                is_second_peptide: false,
            })
        };

        // Two MULTI MS2 scans on feature 0 (at RT 20.10 & 20.30) + one noisy PEAK scan (+9.0 ppm)
        let peak_mz = theo_mz * (1.0 + 9.0e-6);
        let specs = vec![
            mk_spec(100, 20.10, obs_mz),
            mk_spec(101, 20.30, obs_mz),
            mk_spec(102, 25.00, peak_mz),
        ];
        let feat_ids = vec![Some(0_u32), Some(0_u32), None];
        let hits = vec![
            mk_hit(100, obs_mz),
            mk_hit(101, obs_mz),
            mk_hit(102, peak_mz),
        ];

        let pts =
            collect_calibration_points(&specs, &feat_ids, &fmap, &hits, &db, &arena, true, 70.0);
        assert_eq!(
            pts.len(),
            1,
            "Stock [5115/2165/6504] must exclude PEAK scan and deduplicate repeated MS2 on same 3D feature into 1 anchor, got {pts:?}"
        );
        assert!(
            (pts[0].rt_min - 20.20).abs() < 1e-9,
            "Calibration anchor RT must be 3D feature rt_apex_min (20.20), got {}",
            pts[0].rt_min
        );
    }

    #[test]
    fn prepare_peak_fallback_spectra_reuses_z2_deisotoped_peaklist_for_z3_matching_stock_4993() {
        // Reproduces Stock MaxQuant CIL `MQL [4993] PrepareMsms` + `[5027] GetOrderImpl` (`051809 sc=6714`):
        // In Main Search, `MsmsData::GetSpectrumFromScanNumber(scan)` returns the FIRST (`z=2`-deisotoped)
        // MS2 spectrum for BOTH `z=2` and `z=3` `PEAK` queries!
        // Thus a `z=3` isotope cluster `(553.7082, 554.0433, 554.3762)` (0.334 Da spacing) is NOT
        // deisotoped away under `z=3`, keeping identical peaklist `mzs` and `topx_ranks` across `z=2` and `z=3`.
        let raw_scan = MsScan {
            scan_number: ScanNumber(6714),
            ms_level: MsLevel::Ms2,
            rt_min: 19.8,
            analyzer: MassAnalyzer::Ftms,
            frag: mq_io::FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(553.7082),
            isolation_target_mz: Some(553.7082),
            precursor_charge: Some(3),
            precursor_intensity: 2.0e6,
            isolation_window: Some((553.0, 554.4)),
            inv_k0: None,
            mzs: vec![553.7082, 554.0425, 554.3768, 729.5370, 757.5310],
            intensities: vec![100_000.0, 90_000.0, 40_000.0, 80_000.0, 75_000.0],
        };
        let ms2_p = MsmsAnalyzerParams::default_ftms();
        let specs = prepare_peak_fallback_spectra(&raw_scan, Some(553.7082), 553.7082, &ms2_p);
        assert_eq!(specs.len(), 2);
        assert_eq!(specs[0].precursor_charge, 2);
        assert_eq!(specs[1].precursor_charge, 3);
        assert_eq!(
            specs[1].mzs, specs[0].mzs,
            "Stock [4993] PEAK z=3 must reuse the exact z=2-deisotoped MS2 peaklist"
        );
        assert_eq!(specs[1].topx_ranks, specs[0].topx_ranks);
        assert!(
            specs[1].mzs.iter().any(|&m| (m - 554.0425).abs() < 1e-3),
            "z=3 isotope peak 554.0425 must stay intact under z=2-deisotoped PEAK peaklist"
        );
    }

    #[test]
    fn load_registry_and_discover_contaminants_auto_discover_parent_conf_directory() {
        let unique = format!(
            "mq_rs_conf_disc_{}_{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        );
        let root = std::env::temp_dir().join(unique);
        let conf_dir = root.join("conf");
        let bench_dir = root.join("bench_sub");
        std::fs::create_dir_all(&conf_dir).unwrap();
        std::fs::create_dir_all(&bench_dir).unwrap();

        let mods_xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
  <modification title="Lactyl (K)" description="Lactylation" composition="H(4) C(3) O(2)">
    <position>anywhere</position>
    <modification_site site="K">
      <neutralloss_collection />
      <diagnostic_collection />
    </modification_site>
    <type>Standard</type>
    <terminus_type>none</terminus_type>
  </modification>
</modifications>"#;
        std::fs::write(conf_dir.join("modifications.xml"), mods_xml).unwrap();
        std::fs::write(
            conf_dir.join("contaminants.fasta"),
            ">CON__TEST\nACDEFGHIK\n",
        )
        .unwrap();
        let mqpar_path = bench_dir.join("rs_mqpar.xml");
        std::fs::write(&mqpar_path, "<MaxQuantParams/>").unwrap();

        let reg = load_registry(None, &mqpar_path).expect("load_registry");
        let lactyl = reg.get_by_title("Lactyl (K)").expect("Lactyl (K)");
        let con_path = discover_contaminants_fasta(None, &mqpar_path);

        let _ = std::fs::remove_dir_all(&root);

        assert_eq!(
            lactyl.position,
            mq_core::ModPosition::Anywhere,
            "load_registry(None, mqpar) must auto-discover ../conf/modifications.xml overriding Lactyl (K) to Anywhere"
        );
        assert!(
            con_path
                .as_ref()
                .is_some_and(|p| p.ends_with("conf/contaminants.fasta")),
            "discover_contaminants_fasta must auto-discover ../conf/contaminants.fasta, got {con_path:?}"
        );
    }

    #[test]
    fn resolve_feature_individual_tol_ppm_clamps_zero_se_multi_scan_feature_to_lo_tol() {
        // Reproduces PXD029508 Extra `Q9UPU7:497` (`sn=9294` SP, `n_scans=2`, `se_ppm=0.0`, `err=-4.367 ppm`):
        // A multi-scan 3D feature (`n_scans >= 2`) with `se_ppm == 0.0` (identical scan centroids) MUST
        // use `lo_tol` (`0.25 ppm`) via `AutocorrFitfuncPpm`, NOT fall back to `4.5 ppm` (`main_search_tol_ppm`)!
        let fmap = Ms1FeatureMap {
            features: vec![mq_ms1::Ms1Feature {
                id: 0,
                monoisotopic_mz: 675.8331,
                neutral_mass: 1349.6516,
                charge: 2,
                rt_apex_min: 21.03,
                rt_start_min: 21.00,
                rt_end_min: 21.06,
                intensity_sum: 2e6,
                intensity_apex: 1e6,
                n_isotopes: 2,
            }],
            feature_se_ppm: vec![0.0],
            feature_n_scans: vec![2],
            peaks: Vec::new(),
        };
        let fit = AutocorrFitfuncPpm::constant(2.0);
        let tol = resolve_feature_individual_tol_ppm(Some(&fit), &fmap, Some(0), 0.25, 4.5, 4.5);
        assert!(
            (tol - 0.25).abs() < 1e-9,
            "2-scan feature with se_ppm == 0.0 must get lo_tol (0.25 ppm), NOT 4.5 ppm fallback, got {tol}"
        );
    }

    #[test]
    fn reduce_second_peptide_hits_by_multiplet_keeps_single_best_score_per_fid_stock_4941() {
        // Exact Stock MaxQuant CIL `MQL [4915, 4940, 4941] IdentificationsSp::Reduce`:
        // Groups Second-Peptide hits by `(run_idx, multiplet_id = sp_fid)` and retains ONLY the
        // single highest-`Score` hit per Multiplet BEFORE `PepCalcSp` and `FdrThresholdingSp`!
        let hits = vec![
            (Some(42_u32), 120.0_f64, "scan_13190_fid42"),
            (Some(42_u32), 85.0_f64, "scan_13224_fid42_dup"),
            (Some(42_u32), 140.0_f64, "scan_13250_fid42_best"),
            (Some(99_u32), 95.0_f64, "scan_13224_fid99"),
            (Some(99_u32), 95.0_f64, "scan_13260_fid99_tie"),
            (None, 50.0_f64, "unlinked_a"),
            (None, 60.0_f64, "unlinked_b"),
        ];
        let kept = reduce_second_peptide_hits_by_multiplet(hits);
        assert_eq!(
            kept,
            vec![
                "scan_13250_fid42_best",
                "scan_13224_fid99",
                "unlinked_a",
                "unlinked_b",
            ],
            "Stock [4941] IdentificationsSp::Reduce must keep exactly 1 highest-score hit per sp_fid"
        );
    }

    #[test]
    fn stock_individual_mass_tol_has_no_artificial_025_ppm_floor_stock_5824_5898() {
        // Exact Stock MaxQuant CIL `MQL [5824, 5898]`:
        // `Math.Abs(DeltaMass) <= 6.0 * errNorm.Interpolate(se_ppm) * se_ppm` (capped at main_search_tol_ppm)
        // with NO artificial 0.25 ppm lower floor (`STOCK_INDIV_TOL_LO_PPM == 0.0`).
        let fmap = Ms1FeatureMap {
            features: vec![mq_ms1::Ms1Feature {
                id: 0,
                monoisotopic_mz: 600.30,
                neutral_mass: 1198.58,
                charge: 2,
                rt_apex_min: 20.0,
                rt_start_min: 19.9,
                rt_end_min: 20.1,
                intensity_sum: 1e7,
                intensity_apex: 5e6,
                n_isotopes: 3,
            }],
            feature_se_ppm: vec![0.02],
            feature_n_scans: vec![6],
            peaks: Vec::new(),
        };
        let fit = AutocorrFitfuncPpm::constant(1.5);
        let tol = resolve_feature_individual_tol_ppm(
            Some(&fit),
            &fmap,
            Some(0),
            STOCK_INDIV_TOL_LO_PPM,
            4.5,
            4.5,
        );
        assert!(
            (tol - 0.18).abs() < 1e-9,
            "Stock [5824/5898] 6.0 * 1.5 * 0.02 = 0.18 ppm must NOT be clamped up to 0.25 ppm, got {tol}"
        );
    }
}
