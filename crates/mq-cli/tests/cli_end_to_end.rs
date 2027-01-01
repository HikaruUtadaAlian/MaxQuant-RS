use std::fs;
use std::path::PathBuf;

use mq_andromeda::{
    generate_theoretical_ions, resolve_entry_mod_state_into, FragmentGenConfig, ResolvedModState,
};
use mq_cli::compare::compare_sites_files;
use mq_cli::pipeline::{dryrun_mqpar, execute_pipeline, inspect_database, RunOptions};
use mq_core::chem::neutral_mass_to_mz;
use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};
use mq_io::{write_apl_path, AplSpectrum};

fn workspace_test_scratch(sub: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../target/test_scratch")
        .join(sub)
}

#[test]
fn end_to_end_maxquant_rs_pipeline_identifies_acetyl_k_sites_writes_official_tables_and_compares_sites(
) {
    let dir = workspace_test_scratch("mq_cli_e2e_kac_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    // Create 10 synthetic human proteins containing multiple Lysine acetylation motifs
    let fasta_content = "\
>sp|P68431|H31_HUMAN Histone H3.1 OS=Homo sapiens GN=H3C1\n\
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA\n\
>sp|P62805|H4_HUMAN Histone H4 OS=Homo sapiens GN=H4C1\n\
MSGRGKGGKGLGKGGAKRHRKVLRDNIQGITKPAIRRLARRGGVKRISGLIYEETRGVLKVFLENVIRDAVTYTEHAKRKTVTAMDVVYALKRQGRTLYGFGG\n\
>sp|P04406|G3P_HUMAN Glyceraldehyde-3-phosphate dehydrogenase OS=Homo sapiens GN=GAPDH\n\
MGKVKVGVNGFGRIGRLVTRAAFNSGKVDIVAINDPFIDLNYMVYMFQYDSTHGKFHGTVKAENGKLVINGNPITIFQERDPSKIKWGDAGAEYVVESTGVFTTMEKAGAHLQGGAKRVIISAPSADAPMFVMGVNHEKYDNSLKIISNASCTTNCLAPLAKVIHDNFGIVEGLMTTVHAITATQKTVDGPSGKLWRDGRGALQNIIPASTGAAKAVGKVIPELNGKLTGMAFRVPTANVSVVDLTCRLEKPAKYDDIKKVVKQASEGPLKGILGYTEHQVVSSDFNSDTHSSTFDAGAGIALNDHFVKLISWYDNEFGYSNRVVDLMAHMASKE\n";
    let fasta_path = dir.join("human_test.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    // Build real theoretical HCD fragment peaklists (with +3.5 ppm systematic precursor drift!)
    // for 35 distinct target peptides (including 15 Acetyl (K) peptides) so First Search,
    // Recalibration, Main Search, Localization, PAVA PEP, 1% FDR, ProteinGroups, and Acetyl (K)Sites.txt all execute!
    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let carb = reg
        .get_by_title("Carbamidomethyl (C)")
        .expect("carb")
        .clone();
    let ox = reg.get_by_title("Oxidation (M)").expect("ox").clone();

    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        fixed_mods: vec![carb],
        variable_mods: vec![kac.clone(), ox],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let mut apl_spectra = Vec::new();
    let mut mod_state = ResolvedModState::default();
    let mut scan_no = 1_u32;

    // Pick 25 unmodified target entries and 20 Acetyl (K) target entries
    let mut unmod_count = 0_usize;
    let mut kac_count = 0_usize;
    for entry in &db.entries {
        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        if upep.is_decoy(&arena) || upep.len < 8 {
            continue;
        }
        let has_kac = db.entry_mods(entry).iter().any(|m| m.mod_id == kac.id);
        if !has_kac && entry.mod_len == 0 && unmod_count < 25 {
            unmod_count += 1;
        } else if has_kac && entry.mod_len == 1 && kac_count < 20 {
            kac_count += 1;
        } else {
            continue;
        }

        let seq = upep.sequence(&arena);
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let ions = generate_theoretical_ions(
            seq,
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        );
        let mut peaks: Vec<(f64, f32)> = ions.mzs.iter().map(|&m| (m, 25_000.0_f32)).collect();
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
        peaks.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-5);

        // Inject +3.5 ppm systematic precursor calibration offset (beyond 4.5 ppm if combined with noise,
        // tested cleanly by First Search 20 ppm -> Recalibration -> Main Search 4.5 ppm!)
        let true_mz = neutral_mass_to_mz(entry.neutral_mass, 2);
        let drifted_mz = true_mz * (1.0 + 3.5e-6);

        apl_spectra.push(AplSpectrum {
            header: format!("RawFile: test_run1 Index: {scan_no} Precursor: 0 Fragmentation: HCD"),
            raw_file: Some("test_run1".to_string()),
            scan_number: scan_no,
            precursor_mz: drifted_mz,
            charge: 2,
            mzs: peaks.iter().map(|p| p.0).collect(),
            intensities: peaks.iter().map(|p| p.1).collect(),
        });
        scan_no += 1;
    }

    let raw_apl_path = dir.join("test_run1.apl");
    write_apl_path(&raw_apl_path, &apl_spectra).expect("write apl");

    let mqpar_xml = format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles>
      <FastaFileInfo>
         <fastaFilePath>{}</fastaFilePath>
         <identifierParseRule>&gt;([^\s]*)</identifierParseRule>
         <descriptionParseRule>&gt;(.*)</descriptionParseRule>
      </FastaFileInfo>
   </fastaFiles>
   <filePaths>
      <string>{}</string>
   </filePaths>
   <experiments>
      <string>Exp1</string>
   </experiments>
   <fractions>
      <short>32767</short>
   </fractions>
   <paramGroupIndices>
      <int>0</int>
   </paramGroupIndices>
   <minPepLen>7</minPepLen>
   <maxPeptideMass>4600</maxPeptideMass>
   <peptideFdr>0.01</peptideFdr>
   <proteinFdr>0.01</proteinFdr>
   <siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides>
   <minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>True</includeContaminants>
   <secondPeptides>False</secondPeptides>
   <matchBetweenRuns>False</matchBetweenRuns>
   <numThreads>4</numThreads>
   <parameterGroups>
      <parameterGroup>
         <enzymes>
            <string>Trypsin/P</string>
         </enzymes>
         <maxMissedCleavages>2</maxMissedCleavages>
         <maxNmods>3</maxNmods>
         <fixedModifications>
            <string>Carbamidomethyl (C)</string>
         </fixedModifications>
         <variableModifications>
            <string>Acetyl (K)</string>
            <string>Oxidation (M)</string>
         </variableModifications>
         <useVariableModificationsFirstSearch>False</useVariableModificationsFirstSearch>
         <variableModificationsFirstSearch>
            <string>Oxidation (M)</string>
         </variableModificationsFirstSearch>
         <firstSearchTol>20</firstSearchTol>
         <mainSearchTol>4.5</mainSearchTol>
         <lcmsRunType>Standard</lcmsRunType>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#,
        fasta_path.display(),
        raw_apl_path.display()
    );
    let mqpar_path = dir.join("mqpar.xml");
    fs::write(&mqpar_path, mqpar_xml).expect("write mqpar");

    // 1. Test dryrun & inspect-db
    let dry = dryrun_mqpar(&mqpar_path).expect("dryrun");
    assert!(dry.contains("Acetyl (K)"));
    let db_rep = inspect_database(&mqpar_path, None).expect("inspect-db");
    assert!(db_rep.modified_peptide_entries > 100);

    // 2. Execute full pipeline (with diagnostics_dir enabled for boundary tracing)
    let diag_dir = dir.join("diag");
    let summary = execute_pipeline(&RunOptions {
        mqpar_path: mqpar_path.clone(),
        threads_override: Some(2),
        brute_force_verify: true,
        diagnostics_dir: Some(diag_dir.clone()),
        ..RunOptions::default()
    })
    .expect("execute pipeline");

    assert!(
        diag_dir.join("precursors.tsv").is_file(),
        "diagnostics precursors.tsv must be written"
    );
    let all_cands_path = diag_dir.join("all_candidates.tsv");
    assert!(
        all_cands_path.is_file(),
        "diagnostics all_candidates.tsv must be written"
    );
    let all_cands_hdr = std::fs::read_to_string(&all_cands_path)
        .expect("read all_candidates.tsv")
        .lines()
        .next()
        .unwrap_or("")
        .to_string();
    assert!(
        all_cands_hdr.split('\t').any(|c| c == "is_peak"),
        "diagnostics all_candidates.tsv header must expose explicit is_peak column, got: {all_cands_hdr}"
    );

    let txt_dir = summary.combined_dir.join("txt");
    let kac_sites_path = txt_dir.join("Acetyl (K)Sites.txt");
    assert!(kac_sites_path.is_file(), "Acetyl (K)Sites.txt must exist");
    assert!(txt_dir.join("msms.txt").is_file());
    assert!(txt_dir.join("peptides.txt").is_file());
    assert!(txt_dir.join("modificationSpecificPeptides.txt").is_file());
    assert!(txt_dir.join("proteinGroups.txt").is_file());
    assert!(txt_dir.join("evidence.txt").is_file());
    assert!(txt_dir.join("summary.txt").is_file());
    assert!(txt_dir.join("parameters.txt").is_file());
    assert!(summary
        .combined_dir
        .join("proc")
        .join("#runningTimes.txt")
        .is_file());

    // 3. Self-comparison of Acetyl (K)Sites.txt via compare_sites_files must give 100% overlap & r=1.0
    let cmp = compare_sites_files(&kac_sites_path, &kac_sites_path).expect("compare sites");
    assert!(
        cmp.our_sites >= 10,
        "expected >= 10 Acetyl (K) sites, got {}",
        cmp.our_sites
    );
    assert!((cmp.window_15mer_overlap_pct - 100.0).abs() < 1e-6);
    assert!((cmp.protein_pos_overlap_pct - 100.0).abs() < 1e-6);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn end_to_end_tmt6plex_mzml_pipeline_extracts_corrected_reporter_channels_in_sites_table() {
    use base64::Engine;

    let dir = workspace_test_scratch("mq_cli_e2e_tmt6_mzml_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let fasta_content = "\
>sp|P68431|H31_HUMAN Histone H3.1 OS=Homo sapiens GN=H3C1\n\
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA\n";
    let fasta_path = dir.join("h3_tmt.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let tmt = 229.162_932_141_f64;
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        variable_mods: vec![kac.clone()],
        isobaric_internal_delta: Some(tmt),
        isobaric_terminal_delta: Some(tmt),
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    // Pick 12 Acetyl (K) target entries and encode them as a real 64-bit IEEE-754 mzML file with TMT6plex reporters
    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    let mut mod_state = ResolvedModState::default();
    let mut spectra_xml = String::new();
    let mut idx = 0_usize;
    for entry in &db.entries {
        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        if upep.is_decoy(&arena) || entry.mod_len != 1 || idx >= 12 {
            continue;
        }
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let ions = generate_theoretical_ions(
            upep.sequence(&arena),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        );
        // Prepend TMT6plex 126, 127, 128 reporter ions!
        let mut mzs = vec![126.127726, 127.124761, 128.134436];
        let mut ints = vec![10_000.0_f64, 20_000.0, 30_000.0];
        let mut frag_mzs = ions.mzs;
        frag_mzs.sort_by(f64::total_cmp);
        frag_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        for fm in frag_mzs {
            if fm > 140.0 {
                mzs.push(fm);
                ints.push(50_000.0);
            }
        }
        let prec_mz = neutral_mass_to_mz(entry.neutral_mass, 2);
        let scan_no = idx + 1;
        let rt_sec = 600.0 + (idx as f64) * 15.0;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="controllerType=0 controllerNumber=1 scan={scan_no}" defaultArrayLength="{}">
  <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
  <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
  <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 {prec_mz:.4}@hcd30.00"/>
  <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_sec}" unitName="second"/></scan></scanList>
  <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
    <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{prec_mz:.6}"/>
    <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/>
    <cvParam cvRef="MS" accession="MS:1000042" name="peak intensity" value="1500000"/>
  </selectedIon></selectedIonList><activation><cvParam cvRef="MS" accession="MS:1000422" name="beam-type collision-induced dissociation" value=""/></activation></precursor></precursorList>
  <binaryDataArrayList count="2">
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray>
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray>
  </binaryDataArrayList>
</spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    let mzml_path = dir.join("tmt_run.mzML");
    fs::write(
        &mzml_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="tmt_run"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#
        ),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_tmt.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath><identifierParseRule>&gt;([^\s]*)</identifierParseRule><descriptionParseRule>&gt;(.*)</descriptionParseRule></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>TMTExp</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <lcmsRunType>Reporter ion MS2</lcmsRunType>
      <isobaricLabels>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys126</internalLabel><terminalLabel>TMT6plex-Nter126</terminalLabel><correctionFactorM2>0</correctionFactorM2><correctionFactorM1>0</correctionFactorM1><correctionFactorP1>5</correctionFactorP1><correctionFactorP2>0</correctionFactorP2><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys127</internalLabel><terminalLabel>TMT6plex-Nter127</terminalLabel><correctionFactorM2>0</correctionFactorM2><correctionFactorM1>1</correctionFactorM1><correctionFactorP1>5</correctionFactorP1><correctionFactorP2>0</correctionFactorP2><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys128</internalLabel><terminalLabel>TMT6plex-Nter128</terminalLabel><correctionFactorM2>0</correctionFactorM2><correctionFactorM1>1</correctionFactorM1><correctionFactorP1>5</correctionFactorP1><correctionFactorP2>0</correctionFactorP2><tmtLike>True</tmtLike></IsobaricLabelInfo>
      </isobaricLabels>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write tmt mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("tmt pipeline");

    let sites_tsv =
        fs::read_to_string(summary.combined_dir.join("txt").join("Acetyl (K)Sites.txt"))
            .expect("read tmt sites");
    assert!(sites_tsv.contains("Reporter intensity corrected 1"));
    assert!(sites_tsv.contains("Reporter intensity corrected 3"));
    assert!(summary.site_tables_written[0].2 >= 5);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn end_to_end_pipeline_rescues_second_peptide_when_primary_unidentified_and_unknown_charge_z3() {
    use base64::Engine;
    use mq_core::chem::ISOTOPE_DIFF;

    let dir = workspace_test_scratch("mq_cli_e2e_secpep_z3_rescue");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let fasta_content = "\
>sp|P62805|H4_HUMAN Histone H4 OS=Homo sapiens GN=H4C1\n\
MSGRGKGGKGLGKGGAKRHRKVLRDNIQGITKPAIRRLARRGGVKRISGLIYEETRGVLKVFLENVIRDAVTYTEHAKRKTVTAMDVVYALKRQGRTLYGFGG\n\
>sp|P68431|H31_HUMAN Histone H3.1 OS=Homo sapiens GN=H3C1\n\
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA\n";
    let fasta_path = dir.join("rescue.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        variable_mods: vec![kac.clone()],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    // Target 1 (Second-Peptide rescue when primary is unidentified): GVLK(ac)VFLENVIR (z = 2)
    let gvlk_entry = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"GVLKVFLENVIR" && e.mod_len == 1)
        .expect("GVLK(ac)VFLENVIR");
    let gvlk_mz = neutral_mass_to_mz(gvlk_entry.neutral_mass, 2);
    // Unidentified non-peptide primary precursor 0.38 Th away inside ±0.7 Th isolation window!
    let unid_primary_mz = gvlk_mz - 0.38;

    // Target 2 (Unknown-charge z = 3 precursor with NO MS1 feature): KSTGGK(ac)APR (z = 3)
    let kst_entry = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"KSTGGKAPR" && e.mod_len == 1)
        .expect("KSTGGK(ac)APR");
    let kst_z3_mz = neutral_mass_to_mz(kst_entry.neutral_mass, 3);

    let mut mod_state = ResolvedModState::default();
    let mut spectra_xml = String::new();
    let mut spec_idx = 0_usize;

    // Emit 3 MS1 scans around RT 600..610s containing ONLY the 3D MS1 isotope envelope for GVLK(ac)VFLENVIR (z = 2)
    for k in 0..3_usize {
        let rt_sec = 600.0 + (k as f64) * 5.0;
        let step = ISOTOPE_DIFF / 2.0;
        let mzs = vec![gvlk_mz, gvlk_mz + step, gvlk_mz + 2.0 * step];
        let ints = vec![500_000.0, 380_000.0, 140_000.0];
        let scan_no = spec_idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{spec_idx}" id="scan={scan_no}" defaultArrayLength="3">
  <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
  <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
  <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + p NSI Full ms [300.00-1800.00]"/>
  <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_sec}" unitName="second"/></scan></scanList>
  <binaryDataArrayList count="2">
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray>
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray>
  </binaryDataArrayList>
</spectrum>"#,
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        spec_idx += 1;
    }

    // Add 15 normal unmodified z=2 MS2 scans so recalibration & FDR have a realistic forward population
    let mut added_unmod = 0_usize;
    for entry in &db.entries {
        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        if upep.is_decoy(&arena) || entry.mod_len != 0 || added_unmod >= 15 {
            continue;
        }
        added_unmod += 1;
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let ions = generate_theoretical_ions(
            upep.sequence(&arena),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs = ions.mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![60_000.0; mzs.len()];
        let pmz = neutral_mass_to_mz(entry.neutral_mass, 2);
        let scan_no = spec_idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{spec_idx}" id="scan={scan_no}" defaultArrayLength="{}">
  <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
  <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
  <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 {pmz:.4}@hcd30.00"/>
  <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="605.0" unitName="second"/></scan></scanList>
  <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
    <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pmz:.6}"/>
    <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/>
  </selectedIon></selectedIonList></precursor></precursorList>
  <binaryDataArrayList count="2">
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray>
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray>
  </binaryDataArrayList>
</spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        spec_idx += 1;
    }

    // Special MS2 #1: Primary precursor is unidentified (`unid_primary_mz`), co-isolated with 3D feature `gvlk_mz`!
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, gvlk_entry, &mut mod_state);
    let mut gvlk_mzs = generate_theoretical_ions(
        db.peptide_sequence(&arena, gvlk_entry.peptide_id),
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ..FragmentGenConfig::default()
        },
    )
    .mzs;
    gvlk_mzs.sort_by(f64::total_cmp);
    gvlk_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
    let gvlk_ints = vec![75_000.0; gvlk_mzs.len()];
    let scan_sp = spec_idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{spec_idx}" id="scan={scan_sp}" defaultArrayLength="{}">
  <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
  <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
  <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 {unid_primary_mz:.4}@hcd30.00"/>
  <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="605.0" unitName="second"/></scan></scanList>
  <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
    <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{unid_primary_mz:.6}"/>
    <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/>
  </selectedIon></selectedIonList></precursor></precursorList>
  <binaryDataArrayList count="2">
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray>
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray>
  </binaryDataArrayList>
</spectrum>"#,
        gvlk_mzs.len(),
        enc_f64(&gvlk_mzs),
        enc_f64(&gvlk_ints)
    ));
    spec_idx += 1;

    // Special MS2 #2: Unknown charge (NO MS:1000041 charge state!) and NO 3D MS1 feature, true charge is z = 3!
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, kst_entry, &mut mod_state);
    let mut kst_mzs = generate_theoretical_ions(
        db.peptide_sequence(&arena, kst_entry.peptide_id),
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ..FragmentGenConfig::default()
        },
    )
    .mzs;
    kst_mzs.sort_by(f64::total_cmp);
    kst_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
    let kst_ints = vec![75_000.0; kst_mzs.len()];
    let scan_z3 = spec_idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{spec_idx}" id="scan={scan_z3}" defaultArrayLength="{}">
  <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
  <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
  <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 {kst_z3_mz:.4}@hcd30.00"/>
  <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="900.0" unitName="second"/></scan></scanList>
  <precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>
    <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{kst_z3_mz:.6}"/>
  </selectedIon></selectedIonList></precursor></precursorList>
  <binaryDataArrayList count="2">
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray>
    <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray>
  </binaryDataArrayList>
</spectrum>"#,
        kst_mzs.len(),
        enc_f64(&kst_mzs),
        enc_f64(&kst_ints)
    ));
    spec_idx += 1;

    let mzml_path = dir.join("rescue.mzML");
    fs::write(
        &mzml_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="rescue"><spectrumList count="{spec_idx}">{spectra_xml}</spectrumList></run></mzML>"#
        ),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_rescue.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath><identifierParseRule>&gt;([^\s]*)</identifierParseRule><descriptionParseRule>&gt;(.*)</descriptionParseRule></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>RescueExp</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <secondPeptides>True</secondPeptides>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <lcmsRunType>Standard</lcmsRunType>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("rescue pipeline");

    let msms_tsv =
        fs::read_to_string(summary.combined_dir.join("txt").join("msms.txt")).expect("read msms");
    assert!(
        msms_tsv.contains("GVLKVFLENVIR"),
        "Second-Peptide search must rescue co-isolated GVLK(ac)VFLENVIR even when primary precursor was unidentified!"
    );
    assert!(
        msms_tsv.contains("KSTGGKAPR"),
        "Unknown-charge fallback must rescue z=3 KSTGGK(ac)APR when scan has no charge state and no 3D MS1 feature!"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn c4_c6_c7_pipeline_rejects_unsupported_modes_dedups_ms1_feature_intensity_and_aligns_table_foreign_keys(
) {
    use base64::Engine;
    use mq_core::chem::ISOTOPE_DIFF;

    let dir = workspace_test_scratch("mq_cli_c4_c6_c7_audit_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");
    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };
    let fasta_path = dir.join("fk.fasta");
    // Put 5 dummy proteins ahead of target so winning peptide has sparse internal PeptideId > 0 and mod_peptide_idx > 0!
    let fasta = ">sp|P00001|D1\nMDDDDDDDRDDDDDDDR\n\
                 >sp|P00002|D2\nMEEEEEEEREEEEEEER\n\
                 >sp|P00003|D3\nMFFFFFFFRFFFFFFFR\n\
                 >sp|P00004|TARGET_HUMAN Target GN=TGT1\nMGVLKVFLENVIRR\n";
    fs::write(&fasta_path, fasta).expect("write fasta");

    let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        max_n_mods: 2,
        variable_mods: vec![kac],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);
    let entry = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"GVLKVFLENVIR" && e.mod_len == 1)
        .expect("GVLK(ac)VFLENVIR");
    assert!(entry.peptide_id.0 > 0, "sparse internal PeptideId > 0");

    let mut mod_state = ResolvedModState::default();
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
    let ions = generate_theoretical_ions(
        b"GVLKVFLENVIR",
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            use_a2_instead_of_b1: true,
            ..FragmentGenConfig::default()
        },
    );
    let mut frag_mzs = ions.mzs;
    frag_mzs.sort_by(f64::total_cmp);
    frag_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
    let frag_ints = vec![60_000.0_f64; frag_mzs.len()];

    // Build ONE 3D MS1 feature across 2 MS1 scans (total feature intensity_sum = 1,000,000 + 500,000 + 1,000,000 + 500,000 = 3,000,000),
    // triggered TWICE by 2 consecutive MS2 scans (scan 2 and scan 3), plus 1 unidentifiable MS2 scan (scan 5 -> 3 MS2 submitted, 2 identified)!
    let m0 = neutral_mass_to_mz(entry.neutral_mass, 2);
    let step = ISOTOPE_DIFF / 2.0;
    let ms1_mzs = vec![m0, m0 + step];
    let ms1_ints = vec![1_000_000.0_f64, 500_000.0];

    let mut spectra_xml = String::new();
    // Scan 1: MS1 at 600s
    spectra_xml.push_str(&format!(
        r#"<spectrum index="0" id="scan=1" defaultArrayLength="2"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        enc_f64(&ms1_mzs), enc_f64(&ms1_ints)
    ));
    // Scan 2 & Scan 3: TWO repeated MS2 scans sampling the SAME 3D MS1 feature!
    for (idx, sc, rt) in [(1, 2, 601), (2, 3, 602)] {
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={sc}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt}" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{m0:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/><cvParam cvRef="MS" accession="MS:1000042" name="peak intensity" value="1000000"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            frag_mzs.len(), enc_f64(&frag_mzs), enc_f64(&frag_ints)
        ));
    }
    // Scan 4: MS1 at 605s closing the 2-scan 3D MS1 feature (sum = 3,000,000)
    spectra_xml.push_str(&format!(
        r#"<spectrum index="3" id="scan=4" defaultArrayLength="2"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="605" unitName="second"/></scan></scanList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        enc_f64(&ms1_mzs), enc_f64(&ms1_ints)
    ));
    // Scan 5: Unidentifiable polymer MS2 scan at m/z 999.99 -> Submitted = 3, Identified = 2!
    spectra_xml.push_str(&format!(
        r#"<spectrum index="4" id="scan=5" defaultArrayLength="1"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="610" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="999.990000"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        enc_f64(&[222.22]), enc_f64(&[1000.0])
    ));

    let mzml_path = dir.join("fk_run.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="fk_run"><spectrumList count="5">{spectra_xml}</spectrumList></run></mzML>"#),
    ).expect("write mzml");

    // 1. C4: Multi-parameterGroup and Reporter MS3 without MS3 scans and SILAC multiplicity=2 MUST fail explicitly!
    let bad_ms3_mqpar = dir.join("bad_ms3.xml");
    fs::write(
        &bad_ms3_mqpar,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?><MaxQuantParams><fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles><filePaths><string>{}</string></filePaths><parameterGroups><parameterGroup><lcmsRunType>Reporter MS3</lcmsRunType><isobaricLabels><IsobaricLabelInfo><internalLabel>TMT6plex-Lys126</internalLabel><terminalLabel>TMT6plex-Nter126</terminalLabel></IsobaricLabelInfo></isobaricLabels></parameterGroup></parameterGroups></MaxQuantParams>"#,
            fasta_path.display(), mzml_path.display()
        ),
    ).expect("write bad ms3");
    assert!(
        execute_pipeline(&RunOptions { mqpar_path: bad_ms3_mqpar, ..RunOptions::default() }).is_err(),
        "C4: Reporter MS3 on MS2-only run must fail explicitly instead of silently extracting MS2 peaks"
    );

    let bad_silac_mqpar = dir.join("bad_silac.xml");
    fs::write(
        &bad_silac_mqpar,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?><MaxQuantParams><fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles><filePaths><string>{}</string></filePaths><parameterGroups><parameterGroup><multiplicity>2</multiplicity><labelMods><string></string><string>Arg10;Lys8</string></labelMods></parameterGroup></parameterGroups></MaxQuantParams>"#,
            fasta_path.display(), mzml_path.display()
        ),
    ).expect("write bad silac");
    assert!(
        execute_pipeline(&RunOptions {
            mqpar_path: bad_silac_mqpar,
            ..RunOptions::default()
        })
        .is_err(),
        "C4: SILAC multiplicity>1 must fail explicitly instead of silently running multiplicity=1"
    );

    // 2. C6 & C7: Valid run checking MS1 feature deduplication, cross-table foreign keys, and summary.txt counts
    let ok_mqpar = dir.join("ok.xml");
    fs::write(
        &ok_mqpar,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?><MaxQuantParams><fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles><filePaths><string>{}</string></filePaths><experiments><string>FKExp</string></experiments><includeContaminants>False</includeContaminants><parameterGroups><parameterGroup><variableModifications><string>Acetyl (K)</string></variableModifications></parameterGroup></parameterGroups></MaxQuantParams>"#,
            fasta_path.display(), mzml_path.display()
        ),
    ).expect("write ok mqpar");
    let summary = execute_pipeline(&RunOptions {
        mqpar_path: ok_mqpar,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("ok pipeline");

    let txt_dir = summary.combined_dir.join("txt");
    let pep_tsv = fs::read_to_string(txt_dir.join("peptides.txt")).expect("peptides.txt");
    let pep_lines: Vec<&str> = pep_tsv.lines().collect();
    assert_eq!(pep_lines.len(), 2);
    let pep_cols: Vec<&str> = pep_lines[1].split('\t').collect();
    // C6: Intensity must be 3000000 (1x feature), NOT 6000000 (2x double-counted)!
    assert_eq!(
        pep_cols[8], "3000000",
        "C6: peptides.txt must not double-count MS1 feature across 2 PSMs: got {}",
        pep_cols[8]
    );
    assert_eq!(pep_cols[11], "0", "peptides.txt export id must be 0");

    let sites_tsv = fs::read_to_string(txt_dir.join("Acetyl (K)Sites.txt")).expect("sites.txt");
    let site_lines: Vec<&str> = sites_tsv.lines().collect();
    assert_eq!(site_lines.len(), 2);
    let hdr_cols: Vec<&str> = site_lines[0].split('\t').collect();
    let row_cols: Vec<&str> = site_lines[1].split('\t').collect();
    let idx_int = hdr_cols
        .iter()
        .position(|&h| h == "Intensity")
        .expect("Intensity col");
    let idx_pepid = hdr_cols
        .iter()
        .position(|&h| h == "Peptide IDs")
        .expect("Peptide IDs col");
    let idx_mpepid = hdr_cols
        .iter()
        .position(|&h| h == "Mod. peptide IDs")
        .expect("Mod. peptide IDs col");
    assert_eq!(
        row_cols[idx_int], "3000000",
        "C6: Sites.txt must not double-count MS1 feature across 2 PSMs"
    );
    assert_eq!(
        row_cols[idx_pepid], "0",
        "C7: Sites.txt Peptide IDs must match peptides.txt export id 0, got {}",
        row_cols[idx_pepid]
    );
    assert_eq!(row_cols[idx_mpepid], "0", "C7: Sites.txt Mod. peptide IDs must match modificationSpecificPeptides.txt export id 0, got {}", row_cols[idx_mpepid]);

    let sum_tsv = fs::read_to_string(txt_dir.join("summary.txt")).expect("summary.txt");
    let sum_cols: Vec<&str> = sum_tsv
        .lines()
        .nth(1)
        .expect("sum row")
        .split('\t')
        .collect();
    assert_eq!(
        sum_cols[2], "3",
        "C7: summary.txt MS/MS Submitted must be 3, got {}",
        sum_cols[2]
    );
    assert_eq!(
        sum_cols[3], "2",
        "C7: summary.txt MS/MS Identified must be 2, got {}",
        sum_cols[3]
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn tmt6plex_pipeline_strips_intense_reporters_retains_valid_4ppm_hits_and_writes_position_column() {
    use base64::Engine;
    use mq_core::chem::ISOTOPE_DIFF;

    let dir = workspace_test_scratch("mq_cli_tmt6_strip_4ppm_pos_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let fasta_content = "\
>sp|P68431|H31_HUMAN Histone H3.1 OS=Homo sapiens GN=H3C1\n\
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA\n";
    let fasta_path = dir.join("h3_tmt_strip.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let tmt = 229.162_932_141_f64;
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        variable_mods: vec![kac.clone()],
        isobaric_internal_delta: Some(tmt),
        isobaric_terminal_delta: Some(tmt),
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    // 20 tightly-calibrated unmodified anchor scans (0.05 ppm error -> old adaptive_calibrated_ppm_cutoff chops at 2.2 ppm!)
    let mut mod_state = ResolvedModState::default();
    let mut spectra_xml = String::new();
    let mut idx = 0_usize;
    for entry in &db.entries {
        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        if upep.is_decoy(&arena) || entry.mod_len != 0 || idx >= 20 {
            continue;
        }
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let mut frag_mzs = generate_theoretical_ions(
            upep.sequence(&arena),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        frag_mzs.sort_by(f64::total_cmp);
        frag_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![80_000.0; frag_mzs.len()];
        let prec_mz = neutral_mass_to_mz(entry.neutral_mass, 2) * (1.0 + 0.05e-6);
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 {prec_mz:.4}@hcd30.00"/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{prec_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            frag_mzs.len(),
            enc_f64(&frag_mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // Target Acetyl (K) peptide KSTGGK(ac)APR at +3.9 ppm (inside mainSearchTol=4.5 ppm!)
    // flooded with 12 intense TMT6plex reporter + C13 peaks in [100, 200) Da!
    let kac_entry = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"KSTGGKAPR" && e.mod_len == 1)
        .expect("KSTGGK(ac)APR");
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, kac_entry, &mut mod_state);
    let mut frag_mzs = generate_theoretical_ions(
        b"KSTGGKAPR",
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ..FragmentGenConfig::default()
        },
    )
    .mzs;
    frag_mzs.sort_by(f64::total_cmp);
    frag_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);

    let rep_targets = [
        126.127726, 127.124761, 128.134436, 129.131471, 130.141145, 131.138180,
    ];
    let mut pairs: Vec<(f64, f64)> = Vec::new();
    for &rmz in &rep_targets {
        pairs.push((rmz, 9_000_000.0));
        pairs.push((rmz + ISOTOPE_DIFF, 4_500_000.0));
    }
    // Retain full theoretical b/y fragments alongside the 6 intense TMT6plex reporter channels
    // (matching Stock MaxQuant TMT6plex .apl peaklists, which preserve reporter peaks).
    for fm in frag_mzs {
        pairs.push((fm, 45_000.0));
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
    let ints: Vec<f64> = pairs.iter().map(|p| p.1).collect();
    let kac_mz = neutral_mass_to_mz(kac_entry.neutral_mass, 2) * (1.0 + 3.9e-6);
    let scan_no = idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 {kac_mz:.4}@hcd30.00"/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="615" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{kac_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        mzs.len(),
        enc_f64(&mzs),
        enc_f64(&ints)
    ));
    idx += 1;

    let mzml_path = dir.join("tmt6_strip.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="tmt6_strip"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_tmt6_strip.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>TMT6Strip</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <firstSearchTol>20</firstSearchTol>
      <mainSearchTol>4.5</mainSearchTol>
      <lcmsRunType>Reporter ion MS2</lcmsRunType>
      <isobaricLabels>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys126</internalLabel><terminalLabel>TMT6plex-Nter126</terminalLabel></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys127</internalLabel><terminalLabel>TMT6plex-Nter127</terminalLabel></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys128</internalLabel><terminalLabel>TMT6plex-Nter128</terminalLabel></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys129</internalLabel><terminalLabel>TMT6plex-Nter129</terminalLabel></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys130</internalLabel><terminalLabel>TMT6plex-Nter130</terminalLabel></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys131</internalLabel><terminalLabel>TMT6plex-Nter131</terminalLabel></IsobaricLabelInfo>
      </isobaricLabels>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("tmt6_strip pipeline");

    assert!(
        summary.site_tables_written[0].2 >= 1,
        "TMT6plex +3.9 ppm KSTGGK(ac)APR must survive reporter stripping and mainSearchTol=4.5 ppm without adaptive ppm chop, got 0 sites"
    );
    let sites_tsv =
        fs::read_to_string(summary.combined_dir.join("txt").join("Acetyl (K)Sites.txt"))
            .expect("read Acetyl (K)Sites.txt");
    let hdr_cols: Vec<&str> = sites_tsv
        .lines()
        .next()
        .expect("header")
        .split('\t')
        .collect();
    assert!(
        hdr_cols.contains(&"Position"),
        "Acetyl (K)Sites.txt must contain canonical Stock MaxQuant 'Position' column, got {hdr_cols:?}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn pipeline_rescues_mis_charged_peak_apl_z3_when_vendor_header_guesses_z2_without_ms1_feature() {
    use base64::Engine;

    let dir = workspace_test_scratch("mq_cli_mischarged_peak_apl_z3_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let fasta_content = "\
>sp|P68431|H31_HUMAN Histone H3.1 OS=Homo sapiens GN=H3C1\n\
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA\n";
    let fasta_path = dir.join("h3_mischarged.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        variable_mods: vec![kac.clone()],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    let mut mod_state = ResolvedModState::default();
    let mut spectra_xml = String::new();
    let mut idx = 0_usize;

    // 12 unmodified z=2 anchor scans
    for entry in &db.entries {
        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        if upep.is_decoy(&arena) || entry.mod_len != 0 || idx >= 12 {
            continue;
        }
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let mut mzs = generate_theoretical_ions(
            upep.sequence(&arena),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![60_000.0; mzs.len()];
        let pmz = neutral_mass_to_mz(entry.neutral_mass, 2);
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pmz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // Target z=3 KSTGGK(ac)APR scan with NO 3D MS1 feature (`peak.apl`) where Xcalibur wrongly labeled `charge state = 2`!
    let kst_entry = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"KSTGGKAPR" && e.mod_len == 1)
        .expect("KSTGGK(ac)APR");
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, kst_entry, &mut mod_state);
    let mut kst_mzs = generate_theoretical_ions(
        b"KSTGGKAPR",
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ..FragmentGenConfig::default()
        },
    )
    .mzs;
    kst_mzs.sort_by(f64::total_cmp);
    kst_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
    let kst_ints = vec![75_000.0; kst_mzs.len()];
    let kst_z3_mz = neutral_mass_to_mz(kst_entry.neutral_mass, 3);
    let scan_no = idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="700" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{kst_z3_mz:.6}"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        kst_mzs.len(),
        enc_f64(&kst_mzs),
        enc_f64(&kst_ints)
    ));
    idx += 1;

    let mzml_path = dir.join("mischarged_z3.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="mischarged_z3"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_mischarged_z3.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>PeakAplZ3</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <lcmsRunType>Standard</lcmsRunType>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("mischarged_z3 pipeline");

    assert_eq!(
        summary.site_tables_written[0].2, 1,
        "Stock peak.apl (z=2, z=3) rule must rescue z=3 KSTGGK(ac)APR site even when vendor header mis-assigned z=2, got {} sites",
        summary.site_tables_written[0].2
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn pipeline_rescues_third_coisolated_second_peptide_candidate_beyond_top2_cap() {
    use base64::Engine;
    use mq_core::chem::ISOTOPE_DIFF;

    let dir = workspace_test_scratch("mq_cli_third_secpep_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let fasta_content = "\
>sp|P68431|H31_HUMAN Histone H3.1 OS=Homo sapiens GN=H3C1\n\
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA\n";
    let fasta_path = dir.join("h3_secpep3.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        variable_mods: vec![kac.clone()],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    let kac_entry = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"KSTGGKAPR" && e.mod_len == 1)
        .expect("KSTGGK(ac)APR");
    let kac_mz = neutral_mass_to_mz(kac_entry.neutral_mass, 2); // ~471.768

    // Primary unidentifiable polymer hill at kac_mz - 0.45 Th (highest intensity 9e5),
    // plus TWO stronger unidentifiable co-isolated hills (+0.20 Th at 7e5, +0.38 Th at 5e5),
    // and the TRUE KSTGGK(ac)APR hill as the 3RD co-isolated Second-Peptide candidate (intensity 2.5e5)!
    // Under the old `.take(2)` cap, KSTGGK(ac)APR (3rd candidate) was never searched!
    let prim_mz = kac_mz - 0.45;
    let decoy_hill1 = kac_mz - 0.22;
    let decoy_hill2 = kac_mz + 0.21;

    let mut spectra_xml = String::new();
    let mut idx = 0_usize;

    // 3 consecutive MS1 scans around RT = 10.0 min so all 4 hills are detected as 3D MS1 features
    for k in 0..3_usize {
        let rt_sec = 595 + k * 5;
        let mut pairs = Vec::new();
        for &(m0, amp) in &[
            (prim_mz, 900_000.0),
            (decoy_hill1, 700_000.0),
            (decoy_hill2, 500_000.0),
            (kac_mz, 250_000.0),
        ] {
            let step = ISOTOPE_DIFF / 2.0;
            pairs.push((m0, amp));
            pairs.push((m0 + step, amp * 0.52));
            pairs.push((m0 + 2.0 * step, amp * 0.15));
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let ints: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_sec}" unitName="second"/></scan></scanList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // 10 clean unmodified anchor MS2 scans
    let mut mod_state = ResolvedModState::default();
    let mut anchor_n = 0_usize;
    for entry in &db.entries {
        let Some(upep) = db.peptide(entry.peptide_id) else {
            continue;
        };
        if upep.is_decoy(&arena) || entry.mod_len != 0 || anchor_n >= 10 {
            continue;
        }
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let mut mzs = generate_theoretical_ions(
            upep.sequence(&arena),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![60_000.0; mzs.len()];
        let pmz = neutral_mass_to_mz(entry.neutral_mass, 2);
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="720" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{pmz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
        anchor_n += 1;
    }

    // Chimeric MS2 scan triggered on `prim_mz` (isolation window ±0.7 Th covers prim_mz, decoy_hill1, decoy_hill2, AND kac_mz!)
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, kac_entry, &mut mod_state);
    let mut kst_mzs = generate_theoretical_ions(
        b"KSTGGKAPR",
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ..FragmentGenConfig::default()
        },
    )
    .mzs;
    kst_mzs.sort_by(f64::total_cmp);
    kst_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
    let kst_ints = vec![75_000.0; kst_mzs.len()];
    let scan_no = idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{prim_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.8"/><cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.8"/></isolationWindow><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{prim_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        kst_mzs.len(),
        enc_f64(&kst_mzs),
        enc_f64(&kst_ints)
    ));
    idx += 1;

    let mzml_path = dir.join("secpep3.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="secpep3"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_secpep3.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>SecPep3</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <secondPeptides>True</secondPeptides>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <lcmsRunType>Standard</lcmsRunType>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("secpep3 pipeline");

    assert_eq!(
        summary.site_tables_written[0].2, 1,
        "3rd co-isolated Second-Peptide candidate KSTGGK(ac)APR must be rescued (not dropped by .take(2)), got {} sites",
        summary.site_tables_written[0].2
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn pipeline_reporter_ion_ms2_excludes_tmt6plex_peaks_before_topx_preserving_low_mass_kac_localization(
) {
    // Reproduces PXD051809 Scan 6714 (_K(Acetyl (K))KALTLQK_, TMT6plex ReporterIonMs2):
    // When 6 intense TMT6plex reporter ions (126..131 Da) + their 6 C13 isotopes (127..132 Da) = 12 peaks
    // at intensity 500_000..900_000 sit in the first 100-Da TopX=12 window [126, 226) Da, failing to call
    // `deisotope_ms2_excluding_reporters` wipes out `a_2(2+) / b_2(2+) / y_1` in [147, 226) Da (intensity 25_000),
    // destroying K1 vs K2 localization (`0.50 / 0.50` instead of `> 0.90` on K1)!
    use base64::Engine;
    use mq_core::chem::ISOTOPE_DIFF;
    use mq_core::IsobaricLabelInfo;

    let dir = workspace_test_scratch("mq_cli_tmt6_reporter_exclusion_test");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let fasta_content = "\
>sp|Q9BYG8|PARD3_HUMAN Partitioning defective 3 homolog\n\
MKVTGPVLGLRGKALTLQKRGASVPEPTIDEAAARGLVTEAPLNPKANRVSEQGLIEILKREIAQDFKTDLRKLPFQRLVR\n";
    let fasta_path = dir.join("tmt6_loc.fasta");
    fs::write(&fasta_path, fasta_content).expect("write fasta");

    let tmt_channels = [
        "TMT6plex-Lys126",
        "TMT6plex-Lys127N",
        "TMT6plex-Lys128C",
        "TMT6plex-Lys129N",
        "TMT6plex-Lys130C",
        "TMT6plex-Lys131N",
    ];
    let rep_mzs: Vec<f64> = tmt_channels
        .iter()
        .map(|name| {
            IsobaricLabelInfo {
                internal_label: (*name).to_string(),
                tmt_like: true,
                ..IsobaricLabelInfo::default()
            }
            .reporter_target_mz()
            .expect("tmt mz")
        })
        .collect();

    let arena =
        ProteinArena::from_fasta_str(fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let tmt_k = reg
        .get_by_title("TMT6plex-Lys126")
        .or_else(|| reg.get_by_title("TMT6plex (K)"))
        .expect("tmt_k")
        .clone();
    let tmt_nt = reg
        .get_by_title("TMT6plex-Nter126")
        .or_else(|| reg.get_by_title("TMT6plex (N-term)"))
        .expect("tmt_nt")
        .clone();
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        isobaric_internal_delta: Some(tmt_k.delta_mass),
        isobaric_terminal_delta: Some(tmt_nt.delta_mass),
        variable_mods: vec![kac.clone()],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    // Locate K1-acetylated `GK(ac)ALTLQKR` (pos 1 acetylated -> a_2(2+) = 215.15 Da < 226 Da distinguishes pos 1 vs pos 7!)
    let k1_entry = db
        .entries
        .iter()
        .find(|e| {
            db.peptide_sequence(&arena, e.peptide_id) == b"GKALTLQKR"
                && e.mod_len == 1
                && db.entry_mods(e)[0].pos == 1
        })
        .expect("GK(ac)ALTLQKR");
    let k1_mz = neutral_mass_to_mz(k1_entry.neutral_mass, 3);

    let mut spectra_xml = String::new();
    let mut idx = 0_usize;

    // 3 MS1 scans establishing the z=3 3D hill for K(ac)KALTLQK + unmodified anchors
    let mut anchor_entries = Vec::new();
    for e in &db.entries {
        let Some(up) = db.peptide(e.peptide_id) else {
            continue;
        };
        if !up.is_decoy(&arena) && e.mod_len == 0 {
            anchor_entries.push(e);
        }
    }

    for k in 0..3_usize {
        let rt_sec = 595 + k * 5;
        let mut pairs = Vec::new();
        for m in 0..3 {
            pairs.push((
                k1_mz + (m as f64) * ISOTOPE_DIFF / 3.0,
                400_000.0 / ((m + 1) as f64),
            ));
        }
        for ae in &anchor_entries {
            let amz = neutral_mass_to_mz(ae.neutral_mass, 2);
            for m in 0..3 {
                pairs.push((
                    amz + (m as f64) * ISOTOPE_DIFF / 2.0,
                    300_000.0 / ((m + 1) as f64),
                ));
            }
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let ints: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_sec}" unitName="second"/></scan></scanList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // Emit unmodified anchor MS2 scans
    let mut mod_state = ResolvedModState::default();
    for ae in &anchor_entries {
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, ae, &mut mod_state);
        let mut mzs = generate_theoretical_ions(
            db.peptide_sequence(&arena, ae.peptide_id),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![50_000.0; mzs.len()];
        let amz = neutral_mass_to_mz(ae.neutral_mass, 2);
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{amz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // Build Scan 6714: GK(ac)ALTLQKR z=3 where the ONLY K1-vs-K2 site-determining ion is `a_2(2+)` (~215.15 Da)
    // sitting inside `[126.12, 226.12)` alongside 12 intense TMT6plex reporter + C13 peaks!
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, k1_entry, &mut mod_state);
    let k1_ions = generate_theoretical_ions(
        b"GKALTLQKR",
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            precursor_charge: 3,
            ms2_deisotoped_to_mh_plus: false,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            use_a2_instead_of_b1: true,
            ..FragmentGenConfig::default()
        },
    );
    let k2_entry = db
        .entries
        .iter()
        .find(|e| {
            db.peptide_sequence(&arena, e.peptide_id) == b"GKALTLQKR"
                && e.mod_len == 1
                && db.entry_mods(e)[0].pos == 7
        })
        .expect("GKALTLQK(ac)R");
    let mut k2_state = ResolvedModState::default();
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, k2_entry, &mut k2_state);
    let k2_ions = generate_theoretical_ions(
        b"GKALTLQKR",
        &k2_state.res_deltas,
        k2_state.nterm_delta,
        k2_state.cterm_delta,
        &k2_state.dep_losses,
        FragmentGenConfig {
            precursor_charge: 3,
            ms2_deisotoped_to_mh_plus: false,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            use_a2_instead_of_b1: true,
            ..FragmentGenConfig::default()
        },
    );

    let mut pairs: Vec<(f64, f64)> = Vec::new();
    // 12 ultra-intense TMT6plex reporter + C13 peaks in [126.12, 132.15] (preserved in Stock [4993, 5030])
    // alongside HCD Acetyl (K) diagnostic ions acK* (126.09134) & acK (143.11789) ([3555]):
    for (c, &rmz) in rep_mzs.iter().enumerate() {
        pairs.push((rmz, 800_000.0 + (c as f64) * 10_000.0));
        pairs.push((rmz + ISOTOPE_DIFF + 0.004, 450_000.0 + (c as f64) * 5_000.0));
    }
    for &d_mz in &mod_state.diagnostic_mzs {
        pairs.push((d_mz, 920_000.0));
    }
    for &m in &k1_ions.mzs {
        let is_shared = k2_ions.mzs.iter().any(|&m2| (m - m2).abs() < 1e-4);
        let is_a2_or_b2_1plus = (m - 429.2967).abs() < 0.05 || (m - 457.2916).abs() < 0.05;
        if is_shared {
            let inten = if m < 226.0 { 25_000.0 } else { 90_000.0 };
            pairs.push((m, inten));
        } else if is_a2_or_b2_1plus {
            pairs.push((m, 25_000.0));
        }
    }
    // Non-isotopic co-eluting background peaks (spaced by 1.7 Da so they are not fake 1.00 Da C13 chains):
    // 2 low-intensity ladder peaks at 275.5 & 378.5 Da + 2 background peaks at 440.2, 441.9 + 10 at 490.2..505.5 Da (60_000).
    // When TMT6plex reporters (126..132 Da) are excluded first, y_1 (175.119) is rank 0 in [175.12, 275.12] and
    // [378.5, 478.5] holds only 2 background peaks + a_2(1+)/b_2(1+) (ranks 2 & 3 -> q=4, Class I prob > 0.96).
    pairs.push((275.5, 10_000.0));
    pairs.push((378.5, 10_000.0));
    for step in 0..2_usize {
        pairs.push((440.2 + (step as f64) * 1.7, 60_000.0));
    }
    for step in 0..10_usize {
        pairs.push((490.2 + (step as f64) * 1.7, 60_000.0));
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    pairs.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-5);
    let mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
    let ints: Vec<f64> = pairs.iter().map(|p| p.1).collect();
    let scan_no = idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{k1_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="3"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        mzs.len(),
        enc_f64(&mzs),
        enc_f64(&ints)
    ));
    idx += 1;

    let mzml_path = dir.join("tmt6_loc.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="tmt6_loc"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_tmt6_loc.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>Tmt6Loc</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <secondPeptides>False</secondPeptides>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <lcmsRunType>Reporter ion MS2</lcmsRunType>
      <isobaricLabels>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys126</internalLabel><terminalLabel>TMT6plex-Nter126</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys127N</internalLabel><terminalLabel>TMT6plex-Nter127N</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys128C</internalLabel><terminalLabel>TMT6plex-Nter128C</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys129N</internalLabel><terminalLabel>TMT6plex-Nter129N</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys130C</internalLabel><terminalLabel>TMT6plex-Nter130C</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys131N</internalLabel><terminalLabel>TMT6plex-Nter131N</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
      </isobaricLabels>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("tmt6 pipeline");

    let sites_tsv =
        fs::read_to_string(summary.combined_dir.join("txt/Acetyl (K)Sites.txt")).expect("sites");
    let data_lines: Vec<&str> = sites_tsv.lines().skip(1).collect();
    assert_eq!(
        data_lines.len(),
        1,
        "expected uniquely localized single K13 site (pos 13, Class I prob > 0.85), not 0.5/0.5 split across K13 & K14: {sites_tsv}"
    );
    assert!(
        data_lines[0].contains("\t13\t"),
        "expected position 13 (K1 of KKALTLQK), got: {}",
        data_lines[0]
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn tmt6plex_with_45_hills_and_second_peptides_disables_mass_filtering_and_rescues_3_9ppm_secpep() {
    // Reproduces PXD051809 crash + Stock CIL `[7724]` (`if (lcmsRunType.IsReporterQuant) doMassFiltering = false`):
    // 1. With >= 40 >=5-scan 3D MS1 hills + `<secondPeptides>True</secondPeptides>` on `Reporter ion MS2`,
    //    `execute_pipeline` previously panicked at `f64::clamp(3.80, 2.85)`!
    // 2. Furthermore, because Stock disables `doMassFiltering` on reporter-ion runs, a co-isolated
    //    Second Peptide with `+3.9 ppm` mass offset (`<= 4.5 ppm`, `> 2.85 ppm`) MUST be identified!
    use base64::Engine;
    use mq_core::chem::ISOTOPE_DIFF;

    let dir = workspace_test_scratch("mq_cli_tmt6_secpep_nomassfilter");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");

    let aas = b"AEFGHILNPQSTVWY";
    let mut fasta_content = String::from(
        ">sp|P68431|H31_HUMAN Histone H3.1\n\
         MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLR\n",
    );
    for i in 0..45_usize {
        let c1 = aas[i % 15] as char;
        let c2 = aas[(i / 3) % 15] as char;
        let c3 = aas[(i * 2 + 4) % 15] as char;
        fasta_content.push_str(&format!(">sp|A{i:04}|ANC_{i}\nM{c1}{c2}GLV{c3}TEAPLR\n"));
    }
    let fasta_path = dir.join("tmt6_sec.fasta");
    fs::write(&fasta_path, &fasta_content).expect("write fasta");

    let arena =
        ProteinArena::from_fasta_str(&fasta_content, None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
    let tmt_k = reg
        .get_by_title("TMT6plex-Lys126")
        .or_else(|| reg.get_by_title("TMT6plex (K)"))
        .expect("tmt_k")
        .clone();
    let tmt_nt = reg
        .get_by_title("TMT6plex-Nter126")
        .or_else(|| reg.get_by_title("TMT6plex (N-term)"))
        .expect("tmt_nt")
        .clone();
    let params = DigestAndModParams {
        max_missed_cleavages: 2,
        min_peptide_len: 7,
        isobaric_internal_delta: Some(tmt_k.delta_mass),
        isobaric_terminal_delta: Some(tmt_nt.delta_mass),
        variable_mods: vec![kac.clone()],
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let enc_f64 = |vals: &[f64]| -> String {
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(&bytes)
    };

    // Pick 1 modified Kac second-peptide target and 1 nearby unmodified primary peptide within ±0.6 Th (or fake trigger hill)
    let kac_entry = db
        .entries
        .iter()
        .find(|e| {
            db.peptide_sequence(&arena, e.peptide_id) == b"KSTGGKAPR"
                && e.mod_len == 1
                && db.entry_mods(e)[0].pos == 0
        })
        .expect("K(ac)STGGKAPR");
    let kac_true_mz = neutral_mass_to_mz(kac_entry.neutral_mass, 2);
    // Shift co-isolated 3D hill by +3.9 ppm (> old 2.85 ppm second-peptide cap, <= 4.5 ppm mainSearchTol!)
    let kac_shifted_mz = kac_true_mz * (1.0 + 3.9e-6);
    let prim_dummy_mz = kac_true_mz - 0.35;

    let mut anchors = Vec::new();
    for e in &db.entries {
        let Some(up) = db.peptide(e.peptide_id) else {
            continue;
        };
        if !up.is_decoy(&arena) && e.mod_len == 0 && up.len == 13 && anchors.len() < 44 {
            let amz = neutral_mass_to_mz(e.neutral_mass, 2);
            if (amz - kac_true_mz).abs() > 2.0 {
                anchors.push(e);
            }
        }
    }
    assert!(anchors.len() >= 42);

    let mut spectra_xml = String::new();
    let mut idx = 0_usize;
    // 5 MS1 scans so all 44 anchor hills have `feature_n_scans >= 5` -> triggers `hill_anchors.len() >= 40`!
    for k in 0..5_usize {
        let rt_sec = 590 + k * 5;
        let jitter = if k % 2 == 0 {
            1.0 + 0.12e-6
        } else {
            1.0 - 0.12e-6
        };
        let mut pairs = Vec::new();
        for m in 0..3 {
            pairs.push((
                prim_dummy_mz + (m as f64) * ISOTOPE_DIFF / 2.0,
                900_000.0 / ((m + 1) as f64),
            ));
            pairs.push((
                kac_shifted_mz + (m as f64) * ISOTOPE_DIFF / 2.0,
                450_000.0 / ((m + 1) as f64),
            ));
        }
        for ae in &anchors {
            let amz = neutral_mass_to_mz(ae.neutral_mass, 2) * jitter;
            for m in 0..3 {
                pairs.push((
                    amz + (m as f64) * ISOTOPE_DIFF / 2.0,
                    350_000.0 / ((m + 1) as f64),
                ));
            }
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let ints: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_sec}" unitName="second"/></scan></scanList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    let mut mod_state = ResolvedModState::default();
    for ae in &anchors {
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, ae, &mut mod_state);
        let mut mzs = generate_theoretical_ions(
            db.peptide_sequence(&arena, ae.peptide_id),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![60_000.0; mzs.len()];
        let amz = neutral_mass_to_mz(ae.neutral_mass, 2);
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{amz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // Also add a second unmodified peptide on H3.1 (`EIAQDFKTDLR` or `KLPFQRLVR`) so H3.1 is a multi-peptide protein
    if let Some(h3_unmod) = db
        .entries
        .iter()
        .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"EIAQDFKTDLR" && e.mod_len == 0)
    {
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, h3_unmod, &mut mod_state);
        let mut mzs = generate_theoretical_ions(
            b"EIAQDFKTDLR",
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![60_000.0; mzs.len()];
        let h3_mz = neutral_mass_to_mz(h3_unmod.neutral_mass, 2);
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{h3_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    // Chimeric MS2 scan triggered on `prim_dummy_mz` with co-isolated `kac_shifted_mz` (+3.9 ppm!)
    resolve_entry_mod_state_into(&db, &arena, &params, &reg, kac_entry, &mut mod_state);
    let mut kst_mzs = generate_theoretical_ions(
        b"KSTGGKAPR",
        &mod_state.res_deltas,
        mod_state.nterm_delta,
        mod_state.cterm_delta,
        &mod_state.dep_losses,
        FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            use_a2_instead_of_b1: true,
            ..FragmentGenConfig::default()
        },
    )
    .mzs;
    kst_mzs.sort_by(f64::total_cmp);
    kst_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
    let kst_ints = vec![70_000.0; kst_mzs.len()];
    let scan_no = idx + 1;
    spectra_xml.push_str(&format!(
        r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="600" unitName="second"/></scan></scanList><precursorList count="1"><precursor><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{prim_dummy_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.7"/><cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.7"/></isolationWindow><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{prim_dummy_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
        kst_mzs.len(),
        enc_f64(&kst_mzs),
        enc_f64(&kst_ints)
    ));
    idx += 1;

    let mzml_path = dir.join("tmt6_sec.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="tmt6_sec"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_tmt6_sec.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>Tmt6Sec</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <secondPeptides>True</secondPeptides>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides><minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>2</maxMissedCleavages><maxNmods>3</maxNmods>
      <variableModifications><string>Acetyl (K)</string></variableModifications>
      <lcmsRunType>Reporter ion MS2</lcmsRunType>
      <isobaricLabels>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys126</internalLabel><terminalLabel>TMT6plex-Nter126</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys127N</internalLabel><terminalLabel>TMT6plex-Nter127N</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys128C</internalLabel><terminalLabel>TMT6plex-Nter128C</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys129N</internalLabel><terminalLabel>TMT6plex-Nter129N</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys130C</internalLabel><terminalLabel>TMT6plex-Nter130C</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
         <IsobaricLabelInfo><internalLabel>TMT6plex-Lys131N</internalLabel><terminalLabel>TMT6plex-Nter131N</terminalLabel><tmtLike>True</tmtLike></IsobaricLabelInfo>
      </isobaricLabels>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        ..RunOptions::default()
    })
    .expect("tmt6 second-peptides pipeline must not panic on f64::clamp");

    assert_eq!(
        summary.site_tables_written[0].2, 1,
        "TMT6plex +3.9 ppm co-isolated Second Peptide K(ac)STGGKAPR must pass 4.5 ppm mainSearchTol without doMassFiltering clipping, got {} sites",
        summary.site_tables_written[0].2
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn stock_5029_recalibrates_matched_peak3d_scans_but_leaves_unmatched_raw_peak_scans_unrecalibrated()
{
    // Exact Stock MaxQuant CIL `MQL [5029] MsmsFileWriting::GetMz` (`IL_00af..00d4`, verified in
    // PXD008320 `010304:2404`, `058381:3381`, `010304:2670` and PXD051809 `sn=13197`):
    // - A `PEAK` scan matched to an unclustered 3D `Peak3d` (`peak_idx == Some(pid)`) receives the
    //   per-MS1-scan recalibrated `Peak3d.center_mz` (`Peak::CorrectMasses`).
    // - A `PEAK` scan matching NO 3D `Peak3d` at all (`peak_idx == None`, falling back to raw
    //   `GetMs2ParentMz`) is NEVER recalibrated by `recal.recalibrate_mz(...)`!
    use mq_andromeda::{
        generate_theoretical_ions, resolve_entry_mod_state_into, FragmentGenConfig,
        ResolvedModState,
    };
    use mq_core::chem::{neutral_mass_to_mz, ISOTOPE_DIFF};
    use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};

    let dir = workspace_test_scratch("stock_5029_peak_recal");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("mkdir");
    let diag_dir = dir.join("diag");
    let fasta_path = dir.join("db.fasta");
    fs::write(
        &fasta_path,
        "\
>sp|P10001|CAL1_HUMAN Cal1\n\
MRALVGDSTPEQK\n\
>sp|P10002|CAL2_HUMAN Cal2\n\
MRDGTFVNPLQER\n\
>sp|P10003|PKM_HUMAN MatchedPeak\n\
MRGLVSTEADPIK\n\
>sp|P10004|PKU_HUMAN UnmatchedPeak\n\
MRNVTQEALSPDR\n",
    )
    .expect("write fasta");

    let arena =
        ProteinArena::from_fasta_files(&[&fasta_path], None, false, Some(b"KR")).expect("arena");
    let reg = ModificationRegistry::builtin_defaults();
    let params = DigestAndModParams {
        max_missed_cleavages: 0,
        min_peptide_len: 7,
        ..DigestAndModParams::default()
    };
    let db = DatabaseIndex::build(&arena, &params);

    let find_unmod = |seq: &[u8]| {
        db.entries
            .iter()
            .find(|e| {
                e.mod_len == 0
                    && !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == seq
            })
            .expect("entry")
    };
    let cal1 = find_unmod(b"ALVGDSTPEQK");
    let cal2 = find_unmod(b"DGTFVNPLQER");
    let pkm = find_unmod(b"GLVSTEADPIK");
    let pku = find_unmod(b"NVTQEALSPDR");

    let drift = 1.0 + 6.0e-6; // +6.0 ppm systematic instrument shift across MS1 scans
    let cal1_mz = neutral_mass_to_mz(cal1.neutral_mass, 2) * drift;
    let cal2_mz = neutral_mass_to_mz(cal2.neutral_mass, 2) * drift;
    let pkm_mz = neutral_mass_to_mz(pkm.neutral_mass, 2) * drift; // unclustered 3D Peak3d (single M0 only, +6 ppm)
    let pku_raw_mz = neutral_mass_to_mz(pku.neutral_mass, 2); // NO MS1 peak anywhere near pku_raw_mz!

    let enc_f64 = |vals: &[f64]| -> String {
        use base64::Engine;
        let mut bytes = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        base64::engine::general_purpose::STANDARD.encode(bytes)
    };

    let mut spectra_xml = String::new();
    let mut idx = 0_usize;
    // 4 MS1 scans containing 3-isotope MULTI clusters for cal1 & cal2 + 1-isotope unclustered Peak3d for pkm
    for k in 0..4_usize {
        let rt_sec = 600 + k * 5;
        let mut pairs = Vec::new();
        for m in 0..3 {
            pairs.push((
                cal1_mz + (m as f64) * ISOTOPE_DIFF / 2.0,
                900_000.0 / ((m + 1) as f64),
            ));
            pairs.push((
                cal2_mz + (m as f64) * ISOTOPE_DIFF / 2.0,
                850_000.0 / ((m + 1) as f64),
            ));
        }
        // Single unclustered M0 peak for pkm (no M+1 -> stays unclustered 3D Peak3d!)
        pairs.push((pkm_mz, 500_000.0));
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mzs: Vec<f64> = pairs.iter().map(|p| p.0).collect();
        let ints: Vec<f64> = pairs.iter().map(|p| p.1).collect();
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_sec}" unitName="second"/></scan></scanList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
    }

    let mut mod_state = ResolvedModState::default();
    let mut emit_ms2 = |entry: &mq_core::ModPeptideEntry, prec_mz: f64| -> usize {
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let mut mzs = generate_theoretical_ions(
            db.peptide_sequence(&arena, entry.peptide_id),
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        )
        .mzs;
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let ints = vec![60_000.0; mzs.len()];
        let scan_no = idx + 1;
        spectra_xml.push_str(&format!(
            r#"<spectrum index="{idx}" id="scan={scan_no}" defaultArrayLength="{}"><cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/><cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/><scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="606" unitName="second"/></scan></scanList><precursorList count="1"><precursor><isolationWindow><cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="{prec_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.7"/><cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.7"/></isolationWindow><selectedIonList count="1"><selectedIon><cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{prec_mz:.6}"/><cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/></selectedIon></selectedIonList></precursor></precursorList><binaryDataArrayList count="2"><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>{}</binary></binaryDataArray><binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>{}</binary></binaryDataArray></binaryDataArrayList></spectrum>"#,
            mzs.len(),
            enc_f64(&mzs),
            enc_f64(&ints)
        ));
        idx += 1;
        scan_no
    };
    let _sc_cal1 = emit_ms2(cal1, cal1_mz);
    let _sc_cal2 = emit_ms2(cal2, cal2_mz);
    let sc_pkm = emit_ms2(pkm, pkm_mz);
    let sc_pku = emit_ms2(pku, pku_raw_mz);

    let mzml_path = dir.join("peak_recal.mzML");
    fs::write(
        &mzml_path,
        format!(r#"<?xml version="1.0" encoding="utf-8"?><mzML><run id="peak_recal"><spectrumList count="{idx}">{spectra_xml}</spectrumList></run></mzML>"#),
    )
    .expect("write mzml");

    let mqpar_path = dir.join("mqpar_peak_recal.xml");
    fs::write(
        &mqpar_path,
        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles><FastaFileInfo><fastaFilePath>{}</fastaFilePath></FastaFileInfo></fastaFiles>
   <filePaths><string>{}</string></filePaths>
   <experiments><string>PeakRecal</string></experiments>
   <paramGroupIndices><int>0</int></paramGroupIndices>
   <minPepLen>7</minPepLen>
   <secondPeptides>False</secondPeptides>
   <peptideFdr>0.01</peptideFdr><proteinFdr>0.01</proteinFdr><siteFdr>0.01</siteFdr>
   <includeContaminants>False</includeContaminants>
   <parameterGroups><parameterGroup>
      <enzymes><string>Trypsin/P</string></enzymes>
      <maxMissedCleavages>0</maxMissedCleavages><maxNmods>0</maxNmods>
   </parameterGroup></parameterGroups>
</MaxQuantParams>"#,
            fasta_path.display(),
            mzml_path.display()
        ),
    )
    .expect("write mqpar");

    let _summary = execute_pipeline(&RunOptions {
        mqpar_path,
        threads_override: Some(2),
        diagnostics_dir: Some(diag_dir.clone()),
        ..RunOptions::default()
    })
    .expect("pipeline run");

    let prec_txt = fs::read_to_string(diag_dir.join("precursors.tsv")).expect("precursors.tsv");
    let mut pkm_shift_ppm = None;
    let mut pku_shift_ppm = None;
    for line in prec_txt.lines().skip(1) {
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 6 {
            continue;
        }
        let sn: usize = cols[1].parse().unwrap_or(0);
        let prep_mz: f64 = cols[3].parse().unwrap_or(0.0);
        let recal_mz: f64 = cols[5].parse().unwrap_or(0.0);
        let shift_ppm = ((prep_mz - recal_mz) / recal_mz) * 1e6;
        if sn == sc_pkm {
            pkm_shift_ppm = Some(shift_ppm);
        } else if sn == sc_pku {
            pku_shift_ppm = Some(shift_ppm);
        }
    }
    let _ = fs::remove_dir_all(&dir);

    let s_pkm = pkm_shift_ppm.expect("matched Peak3d scan recorded in precursors.tsv");
    let s_pku = pku_shift_ppm.expect("unmatched raw PEAK scan recorded in precursors.tsv");
    assert!(
        (s_pkm - 6.0).abs() < 0.2,
        "Matched unclustered Peak3d scan must be recalibrated by +6.0 ppm via Peak::CorrectMasses, got {s_pkm:.3} ppm"
    );
    assert!(
        s_pku.abs() < 1e-4,
        "Stock MQL [5029] IL_00be: unmatched raw PEAK scan (no 3D Peak3d) must stay UNRECALIBRATED (0.0 ppm shift), got {s_pku:.3} ppm"
    );
}
