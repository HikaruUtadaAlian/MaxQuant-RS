use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result};
use mq_andromeda::{
    generate_theoretical_ions_with_diagnostics_into, localize_entry_ptm_sites,
    resolve_entry_mod_state_into, search_spectra_bruteforce, search_spectra_indexed,
    FragmentGenConfig, RawPsmHit, ResolvedModState, TheoreticalIons,
};
use mq_core::chem::{mz_to_neutral_mass, neutral_mass_to_mz};
use mq_core::{
    DatabaseIndex, DigestAndModParams, LcmsRunType, ModificationDef, ModificationRegistry, MqPar,
    MsmsAnalyzerParams, MsmsParamsSet, ProteinArena, Tolerance,
};
use mq_fdr::{
    assemble_razor_protein_groups, build_modification_site_table, compute_pep_and_qvalues,
    filter_psms_by_fdr, PsmCandidate,
};
use mq_io::{read_apl_path, read_run_auto, MassAnalyzer, MsLevel, MsScan};
use mq_ms1::{
    adaptive_calibrated_ppm_cutoff, deisotope_ms2_to_peaklist, detect_ms1_features_3d,
    prepared_ms2_from_apl, CalPoint, MassRecalibrator, Ms1FeatureMap, PrecursorCandidate,
    PreparedMs2Spectrum,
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

fn load_registry(mods_xml: Option<&Path>, mqpar_path: &Path) -> Result<ModificationRegistry> {
    let mut reg = ModificationRegistry::builtin_defaults();
    if let Some(p) = mods_xml {
        let xml = std::fs::read_to_string(p)
            .with_context(|| format!("failed to read modifications.xml at {}", p.display()))?;
        reg.load_and_merge_xml(&xml)
            .with_context(|| format!("failed to parse modifications.xml at {}", p.display()))?;
    } else if let Some(parent) = mqpar_path.parent() {
        let sibling = parent.join("modifications.xml");
        if sibling.is_file() {
            let xml = std::fs::read_to_string(&sibling).with_context(|| {
                format!(
                    "failed to read sibling modifications.xml at {}",
                    sibling.display()
                )
            })?;
            reg.load_and_merge_xml(&xml).with_context(|| {
                format!(
                    "failed to parse sibling modifications.xml at {}",
                    sibling.display()
                )
            })?;
        }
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

fn build_first_and_main_params(
    mqpar: &MqPar,
    reg: &ModificationRegistry,
) -> Result<(DigestAndModParams, DigestAndModParams)> {
    let main_params = DigestAndModParams::from_mqpar_group(mqpar, 0, reg, false)?;
    let mut first_params = DigestAndModParams::from_mqpar_group(mqpar, 0, reg, true)?;
    if let Some(pg) = mqpar.parameter_groups.first() {
        if !pg.use_var_mods_first_search && !pg.var_mods_first_search.is_empty() {
            let mut fs_mods = Vec::new();
            for title in &pg.var_mods_first_search {
                if let Some(def) = reg.get_by_title(title) {
                    if !fs_mods.iter().any(|m: &ModificationDef| m.id == def.id) {
                        fs_mods.push(def.clone());
                    }
                }
            }
            first_params.variable_mods = fs_mods;
            first_params.max_n_mods = pg.max_n_mods.min(3);
        }
    }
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
    if let Some(parent) = mqpar_path.parent() {
        let cand = parent.join("contaminants.fasta");
        if cand.is_file() {
            return Some(cand);
        }
    }
    None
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

struct PreparedRunData {
    run_name: String,
    feature_map: Ms1FeatureMap,
    primary_spectra: Vec<PreparedMs2Spectrum>,
    primary_orig_scan_idx: Vec<usize>,
    second_peptide_candidates: Vec<Vec<PrecursorCandidate>>,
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
    msms_set: &MsmsParamsSet,
    verify_bruteforce: bool,
) -> Result<Vec<Option<RawPsmHit>>> {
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
        let ms2_p = msms_params_for(analyzer, msms_set);
        let is_deiso = ms2_p.deisotoping;
        let hits = search_spectra_indexed(
            db,
            arena,
            params,
            reg,
            &sub_specs,
            prec_tol_ppm,
            ms2_p,
            is_deiso,
        );
        if verify_bruteforce {
            let bf = search_spectra_bruteforce(
                db,
                arena,
                params,
                reg,
                &sub_specs,
                prec_tol_ppm,
                ms2_p,
                is_deiso,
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
    let prepared_runs: Vec<PreparedRunData> = mqpar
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
                    primary_orig_scan_idx: (0..n_sp).collect(),
                    second_peptide_candidates: vec![Vec::new(); n_sp],
                    reporters_by_scan: FxHashMap::default(),
                });
            }

            let raw_run = read_run_auto(raw_path, opts.thermo_parser.as_deref())
                .with_context(|| format!("failed to read MS run {}", raw_path.display()))?;
            let feature_map = detect_ms1_features_3d(&raw_run, 7.0);

            let ms2_scans: Vec<&MsScan> = raw_run
                .scans
                .iter()
                .filter(|s| s.ms_level == MsLevel::Ms2 && s.precursor_mz.unwrap_or(0.0) > 0.0)
                .collect();

            let mut reporters_by_scan = FxHashMap::default();
            if is_reporter_mode {
                let rep_tol = Tolerance::ppm(25.0);
                if is_ms3_reporter_mode {
                    let mut last_ms2_scan_no: Option<u32> = None;
                    let mut ms3_count = 0_usize;
                    for s in &raw_run.scans {
                        if s.ms_level == MsLevel::Ms2 && s.precursor_mz.unwrap_or(0.0) > 0.0 {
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
                    for s in &ms2_scans {
                        let rq = extract_and_correct_reporters(s, &pg.isobaric_labels, rep_tol);
                        reporters_by_scan.insert(s.scan_number.0, rq);
                    }
                }
            }

            let per_ms2: Vec<(PreparedMs2Spectrum, bool, Vec<PrecursorCandidate>)> = ms2_scans
                .par_iter()
                .map(|scan| {
                    let ms2_p = msms_params_for(scan.analyzer, &mqpar.msms_params);
                    let mut prep = deisotope_ms2_to_peaklist(scan, ms2_p, None);
                    let (refined, second_cands) =
                        feature_map.refine_and_find_second_peptides(scan, None);
                    let unknown_unrefined_charge =
                        scan.precursor_charge.filter(|&z| z > 0).is_none() && refined.is_none();
                    if let Some((ref_mz, ref_z, ref_int)) = refined {
                        prep = prep.with_precursor(
                            ref_mz,
                            if ref_z > 0 {
                                ref_z
                            } else {
                                prep.precursor_charge
                            },
                            if ref_int > 0.0 {
                                ref_int
                            } else {
                                prep.precursor_intensity
                            },
                        );
                    }
                    (prep, unknown_unrefined_charge, second_cands)
                })
                .collect();

            let mut primary_spectra = Vec::with_capacity(per_ms2.len());
            let mut primary_orig_scan_idx = Vec::with_capacity(per_ms2.len());
            let mut second_peptide_candidates = Vec::with_capacity(per_ms2.len());
            for (orig_idx, (p, also_try_z3, sec)) in per_ms2.into_iter().enumerate() {
                if also_try_z3 {
                    let p_z3 = p.with_precursor(p.precursor_mz, 3, p.precursor_intensity);
                    primary_spectra.push(p);
                    primary_orig_scan_idx.push(orig_idx);
                    primary_spectra.push(p_z3);
                    primary_orig_scan_idx.push(orig_idx);
                } else {
                    primary_spectra.push(p);
                    primary_orig_scan_idx.push(orig_idx);
                }
                second_peptide_candidates.push(sec);
            }

            Ok(PreparedRunData {
                run_name,
                feature_map,
                primary_spectra,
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
    let mut recalibrators: Vec<MassRecalibrator> = Vec::with_capacity(prepared_runs.len());

    for run_data in &prepared_runs {
        let mut first_hits = search_grouped_by_analyzer(
            &first_db,
            &arena,
            &first_params,
            &reg,
            &run_data.primary_spectra,
            pg.first_search_tol_ppm,
            &mqpar.msms_params,
            false,
        )?;
        let mut active_db = &first_db;

        let count_cal = |hits: &[Option<RawPsmHit>], db_ref: &DatabaseIndex| -> Vec<CalPoint> {
            let mut pts = Vec::new();
            for (spec, hit_opt) in run_data.primary_spectra.iter().zip(hits.iter()) {
                let Some(hit) = hit_opt else {
                    continue;
                };
                let is_dec = db_ref
                    .peptide(hit.peptide_id)
                    .map(|p| p.is_decoy(&arena))
                    .unwrap_or(true);
                if !is_dec && hit.score >= 60.0 && hit.delta_score >= 10.0 {
                    let theo_mz = neutral_mass_to_mz(hit.theo_neutral_mass, hit.charge.max(1));
                    pts.push(CalPoint {
                        obs_mz: spec.precursor_mz,
                        theo_mz,
                        rt_min: spec.rt_min,
                        weight: hit.score,
                    });
                }
            }
            pts
        };

        let mut cal_pts = count_cal(&first_hits, active_db);
        if cal_pts.len() < 15 && main_db.entries.len() != first_db.entries.len() {
            first_hits = search_grouped_by_analyzer(
                &main_db,
                &arena,
                &main_params,
                &reg,
                &run_data.primary_spectra,
                pg.first_search_tol_ppm,
                &mqpar.msms_params,
                false,
            )?;
            active_db = &main_db;
            cal_pts = count_cal(&first_hits, active_db);
        }

        let recal = MassRecalibrator::fit(&cal_pts);
        let recal_specs: Vec<PreparedMs2Spectrum> = run_data
            .primary_spectra
            .iter()
            .map(|s| {
                let new_mz = recal.recalibrate_mz(s.precursor_mz, s.rt_min);
                s.with_precursor(new_mz, s.precursor_charge, s.precursor_intensity)
            })
            .collect();
        recalibrators.push(recal);
        recalibrated_runs.push(recal_specs);
    }
    stage_times.push((
        "MS/MS first search and mass recalibration".to_string(),
        t_s3.elapsed().as_secs_f64(),
    ));

    // === Stage 4: Main Search (4.5 ppm) + Optional Second-Peptide Residual Search ===
    let t_s4 = Instant::now();
    let mut raw_psm_triples: Vec<(usize, PreparedMs2Spectrum, RawPsmHit)> = Vec::new();
    let mut total_ms2_spectra = 0_usize;

    for (run_idx, (run_data, recal_specs)) in prepared_runs
        .iter()
        .zip(recalibrated_runs.iter())
        .enumerate()
    {
        let n_orig_scans = run_data.second_peptide_candidates.len();
        total_ms2_spectra += n_orig_scans;
        let main_hits = search_grouped_by_analyzer(
            &main_db,
            &arena,
            &main_params,
            &reg,
            recal_specs,
            pg.main_search_tol_ppm,
            &mqpar.msms_params,
            opts.brute_force_verify,
        )?;

        // Collapse unknown-charge (z=2, z=3) pairs back to the single highest-scoring primary hit per original MS2 scan
        let mut best_primary_per_scan: Vec<(usize, Option<RawPsmHit>)> =
            vec![(0, None); n_orig_scans];
        let mut seen_orig = vec![false; n_orig_scans];
        for (spec_i, hit_opt) in main_hits.into_iter().enumerate() {
            let orig_i = run_data.primary_orig_scan_idx[spec_i];
            if !seen_orig[orig_i] {
                seen_orig[orig_i] = true;
                best_primary_per_scan[orig_i] = (spec_i, hit_opt);
            } else if let Some(new_hit) = hit_opt {
                let replace = match best_primary_per_scan[orig_i].1 {
                    None => true,
                    Some(prev_hit) => new_hit.score > prev_hit.score,
                };
                if replace {
                    best_primary_per_scan[orig_i] = (spec_i, Some(new_hit));
                }
            }
        }

        let mut second_specs: Vec<PreparedMs2Spectrum> = Vec::new();
        let mut second_orig_scan_idx: Vec<usize> = Vec::new();
        let mut mod_state_buf = ResolvedModState::default();
        let mut ions_buf = TheoreticalIons::default();

        for (orig_i, (spec_i, hit_opt)) in best_primary_per_scan.into_iter().enumerate() {
            if !seen_orig[orig_i] {
                continue;
            }
            let spec = &recal_specs[spec_i];
            let sec_cands = &run_data.second_peptide_candidates[orig_i];
            if let Some(hit) = hit_opt {
                if mqpar.second_peptides && !sec_cands.is_empty() {
                    if let Some(entry) = main_db.entries.get(hit.mod_peptide_idx as usize) {
                        let ms2_p = msms_params_for(spec.analyzer, &mqpar.msms_params);
                        resolve_entry_mod_state_into(
                            &main_db,
                            &arena,
                            &main_params,
                            &reg,
                            entry,
                            &mut mod_state_buf,
                        );
                        let seq = main_db.peptide_sequence(&arena, entry.peptide_id);
                        generate_theoretical_ions_with_diagnostics_into(
                            seq,
                            &mod_state_buf.res_deltas,
                            mod_state_buf.nterm_delta,
                            mod_state_buf.cterm_delta,
                            &mod_state_buf.dep_losses,
                            &mod_state_buf.diagnostic_mzs,
                            FragmentGenConfig {
                                frag_method: spec.frag,
                                precursor_charge: spec.precursor_charge,
                                water_loss: ms2_p.water_loss,
                                ammonia_loss: ms2_p.ammonia_loss,
                                dependent_losses: ms2_p.dependent_losses,
                                ms2_deisotoped_to_mh_plus: !ms2_p.higher_charges,
                                use_a2_instead_of_b1: true,
                            },
                            &mut ions_buf,
                        );
                        let residual = spec.without_matched_peaks(
                            &ions_buf.mzs,
                            ms2_p.match_tolerance,
                            ms2_p.topx,
                            ms2_p.window_da,
                        );
                        let recal = &recalibrators[run_idx];
                        for &(sp_mz, sp_z, sp_int) in sec_cands.iter().take(2) {
                            let cal_sp_mz = recal.recalibrate_mz(sp_mz, spec.rt_min);
                            second_specs.push(residual.with_precursor(cal_sp_mz, sp_z, sp_int));
                            second_orig_scan_idx.push(orig_i);
                        }
                    }
                }
                raw_psm_triples.push((run_idx, spec.clone(), hit));
            } else if mqpar.second_peptides && !sec_cands.is_empty() {
                // Primary precursor was unidentified (e.g. polymer / unsearched PTM / SILAC partner):
                // still search co-isolated 3D MS1 features against the unsubtracted MS2 peaklist!
                let recal = &recalibrators[run_idx];
                for &(sp_mz, sp_z, sp_int) in sec_cands.iter().take(2) {
                    let cal_sp_mz = recal.recalibrate_mz(sp_mz, spec.rt_min);
                    second_specs.push(spec.with_precursor(cal_sp_mz, sp_z, sp_int));
                    second_orig_scan_idx.push(orig_i);
                }
            }
        }

        if !second_specs.is_empty() {
            let sec_hits = search_grouped_by_analyzer(
                &main_db,
                &arena,
                &main_params,
                &reg,
                &second_specs,
                pg.main_search_tol_ppm,
                &mqpar.msms_params,
                false,
            )?;
            // Emit at most 1 winning Second-Peptide hit per original MS2 scan (matching MaxQuant MULTI-SECPEP)
            let mut best_sec_per_scan: FxHashMap<usize, (PreparedMs2Spectrum, RawPsmHit)> =
                FxHashMap::default();
            for ((sp_spec, sp_hit_opt), orig_i) in second_specs
                .into_iter()
                .zip(sec_hits)
                .zip(second_orig_scan_idx)
            {
                if let Some(mut sp_hit) = sp_hit_opt {
                    sp_hit.is_second_peptide = true;
                    let replace = best_sec_per_scan
                        .get(&orig_i)
                        .is_none_or(|(_, prev)| sp_hit.score > prev.score);
                    if replace {
                        best_sec_per_scan.insert(orig_i, (sp_spec, sp_hit));
                    }
                }
            }
            let mut sec_entries: Vec<(usize, (PreparedMs2Spectrum, RawPsmHit))> =
                best_sec_per_scan.into_iter().collect();
            sec_entries.sort_unstable_by_key(|e| e.0);
            for (_, (sp_spec, sp_hit)) in sec_entries {
                raw_psm_triples.push((run_idx, sp_spec, sp_hit));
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

    let mut psm_candidates: Vec<PsmCandidate> = raw_psm_triples
        .par_iter()
        .filter_map(|(run_idx, spec, hit)| {
            let entry = main_db.entries.get(hit.mod_peptide_idx as usize)?;
            let upep = main_db.peptide(hit.peptide_id)?;
            let is_decoy = upep.is_decoy(&arena);
            let is_contaminant = !is_decoy && upep.is_contaminant_only(&arena);
            let is_modified = entry.mod_len > 0;
            let theo_mz = neutral_mass_to_mz(hit.theo_neutral_mass, hit.charge.max(1));
            let mass_error_ppm = ((hit.obs_mz - theo_mz) / theo_mz) * 1e6;

            let ms2_p = msms_params_for(spec.analyzer, &mqpar.msms_params);
            let mut localizations = Vec::new();
            if is_modified {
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

            Some(PsmCandidate {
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
                pep: 1.0,
                q_value: 1.0,
                localizations,
            })
        })
        .collect();

    let n_runs = prepared_runs.len();
    let mut per_run_ppm_cut = vec![pg.main_search_tol_ppm; n_runs];
    for (r_idx, cut_slot) in per_run_ppm_cut.iter_mut().enumerate() {
        let anchor_abs_ppms: Vec<f64> = psm_candidates
            .iter()
            .filter(|c| {
                c.raw_file_idx == r_idx
                    && !c.is_decoy
                    && c.hit.score >= 85.0
                    && c.hit.delta_score >= 15.0
            })
            .map(|c| c.mass_error_ppm.abs())
            .collect();
        *cut_slot = adaptive_calibrated_ppm_cutoff(&anchor_abs_ppms, pg.main_search_tol_ppm);
    }
    if per_run_ppm_cut
        .iter()
        .any(|&cut| cut < pg.main_search_tol_ppm)
    {
        psm_candidates.retain(|c| {
            let cut = per_run_ppm_cut
                .get(c.raw_file_idx)
                .copied()
                .unwrap_or(pg.main_search_tol_ppm);
            c.mass_error_ppm.abs() <= cut
        });
    }

    compute_pep_and_qvalues(&mut psm_candidates);
    let validated_psms = filter_psms_by_fdr(
        &psm_candidates,
        mqpar.peptide_fdr,
        mqpar.min_score_modified,
        mqpar.min_delta_score_modified,
        mqpar.min_score_unmodified,
        mqpar.min_delta_score_unmodified,
    );

    let protein_groups =
        assemble_razor_protein_groups(&validated_psms, &main_db, &arena, mqpar.protein_fdr);

    // Recalibrate each run's 3D Ms1FeatureMap into the same calibrated m/z frame used by PSMs & MBR (M2)
    let feature_maps: Vec<Ms1FeatureMap> = prepared_runs
        .iter()
        .zip(recalibrators.iter())
        .map(|(r, recal)| {
            let mut fmap = r.feature_map.clone();
            for feat in &mut fmap.features {
                let cal_mz = recal.recalibrate_mz(feat.monoisotopic_mz, feat.rt_apex_min);
                feat.monoisotopic_mz = cal_mz;
                feat.neutral_mass = mz_to_neutral_mass(cal_mz, feat.charge);
            }
            fmap.features.sort_by(|a, b| {
                a.monoisotopic_mz
                    .total_cmp(&b.monoisotopic_mz)
                    .then_with(|| a.rt_apex_min.total_cmp(&b.rt_apex_min))
                    .then_with(|| a.charge.cmp(&b.charge))
            });
            fmap
        })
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
    for vmod in &residue_var_mods {
        let site_rows = build_modification_site_table(
            &validated_psms,
            &protein_groups,
            &main_db,
            &arena,
            vmod,
            mqpar.site_fdr,
        );
        let non_decoy_sites = site_rows
            .iter()
            .filter(|r| !r.is_decoy && !r.is_contaminant)
            .count();
        let path = write_modification_sites_table(&txt_dir, vmod, &site_rows, &write_ctx)?;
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
