use std::fs;

use mq_andromeda::{
    generate_theoretical_ions, resolve_entry_mod_state_into, FragmentGenConfig, ResolvedModState,
};
use mq_cli::compare::compare_sites_files;
use mq_cli::pipeline::{dryrun_mqpar, execute_pipeline, inspect_database, RunOptions};
use mq_core::chem::neutral_mass_to_mz;
use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};
use mq_io::{write_apl_path, AplSpectrum};

#[test]
fn end_to_end_maxquant_rs_pipeline_identifies_acetyl_k_sites_writes_official_tables_and_compares_sites(
) {
    let dir = std::env::temp_dir().join("mq_cli_e2e_kac_test");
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

    // 2. Execute full pipeline
    let summary = execute_pipeline(&RunOptions {
        mqpar_path: mqpar_path.clone(),
        threads_override: Some(2),
        brute_force_verify: true,
        ..RunOptions::default()
    })
    .expect("execute pipeline");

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

    let dir = std::env::temp_dir().join("mq_cli_e2e_tmt6_mzml_test");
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

    let dir = std::env::temp_dir().join("mq_cli_e2e_secpep_z3_rescue");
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

    let dir = std::env::temp_dir().join("mq_cli_c4_c6_c7_audit_test");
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
