use std::fs;

use mq_core::{
    chem::{mz_to_neutral_mass, neutral_mass_to_mz, parse_mq_composition},
    digest::MOD_POS_NTERM,
    revert_protein_kr, DatabaseIndex, DigestAndModParams, LcmsRunType, ModificationRegistry, MqPar,
    ProteinArena,
};

#[test]
fn end_to_end_mqpar_fasta_tmt6plex_kptm_database_index_pipeline() {
    let tmp_dir = std::env::temp_dir().join(format!("mq_core_e2e_{}", std::process::id()));
    fs::create_dir_all(&tmp_dir).unwrap();

    let fasta_path = tmp_dir.join("proteome.fasta");
    let mods_path = tmp_dir.join("modifications.xml");
    let mqpar_path = tmp_dir.join("mqpar.xml");

    let fasta_content = "\
>sp|P68431|H31_HUMAN Histone H3.1 fragment OS=Homo sapiens GN=H3C1 PE=1 SV=2
MARTKQTARKSTGGKAPRKQLATKAARKSAPATGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEACEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA
>sp|P84243|H33_HUMAN Histone H3.3 paralog OS=Homo sapiens GN=H3-3A PE=1 SV=2
MARTKQTARKSTGGKAPRKQLATKAARKSAPSTGGVKKPHRYRPGTVALREIRRYQKSTELLIRKLPFQRLVREIAQDFKTDLRFQSSAVMALQEASEAYLVGLFEDTNLCAIHAKRVTIMPKDIQLARRIRGERA
";
    fs::write(&fasta_path, fasta_content).unwrap();

    let mods_xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="2-OHib (K)" description="Lysine 2-hydroxyisobutyrylation" composition="H(6) C(4) O(2)">
      <position>anywhere</position>
      <modification_site site="K" />
   </modification>
</modifications>"#;
    fs::write(&mods_path, mods_xml).unwrap();

    let mqpar_xml = format!(
        r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles>
      <FastaFileInfo>
         <fastaFilePath>{}</fastaFilePath>
         <identifierParseRule>&gt;.*\|(.*)\|</identifierParseRule>
         <descriptionParseRule>&gt;(.*)</descriptionParseRule>
      </FastaFileInfo>
   </fastaFiles>
   <minPepLen>7</minPepLen>
   <maxPeptideMass>4600</maxPeptideMass>
   <includeContaminants>true</includeContaminants>
   <decoyMode>revert</decoyMode>
   <specialAas>KR</specialAas>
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
            <string>Oxidation (M)</string>
            <string>Acetyl (Protein N-term)</string>
            <string>2-OHib (K)</string>
         </variableModifications>
         <lcmsRunType>Reporter ion MS2</lcmsRunType>
         <isobaricLabels>
            <IsobaricLabelInfo>
               <internalLabel>TMT6plex-Lys126</internalLabel>
               <terminalLabel>TMT6plex-Nter126</terminalLabel>
               <correctionFactorM2>0</correctionFactorM2>
               <correctionFactorM1>0</correctionFactorM1>
               <correctionFactorP1>6.0</correctionFactorP1>
               <correctionFactorP2>0.2</correctionFactorP2>
               <tmtLike>true</tmtLike>
            </IsobaricLabelInfo>
         </isobaricLabels>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#,
        fasta_path.display()
    );
    fs::write(&mqpar_path, mqpar_xml).unwrap();

    let reg = ModificationRegistry::from_xml_path(&mods_path).unwrap();
    let mqpar = MqPar::from_xml_path(&mqpar_path).unwrap();
    assert_eq!(
        mqpar.parameter_groups[0].lcms_run_type,
        LcmsRunType::ReporterIonMs2
    );

    let arena = ProteinArena::from_mqpar(&mqpar).unwrap();
    // 2 targets + 5 contaminants = 7 forward + 7 REV__ decoys = 14 proteins
    assert_eq!(arena.len(), 14);

    // Check shared H3.1 / H3.3 tryptic peptide "STELLIR" is deduplicated across both paralogs
    let digest_params = DigestAndModParams::from_mqpar_group(&mqpar, 0, &reg, false).unwrap();
    assert!((digest_params.isobaric_internal_delta.unwrap() - 229.1629321408).abs() < 1e-9);
    assert!((digest_params.isobaric_terminal_delta.unwrap() - 229.1629321408).abs() < 1e-9);

    let db = DatabaseIndex::build(&arena, &digest_params);
    assert!(!db.peptides.is_empty());
    assert!(!db.entries.is_empty());

    let stellir = db
        .peptides
        .iter()
        .find(|p| p.sequence(&arena) == b"STELLIR")
        .expect("missing STELLIR");
    assert_eq!(stellir.protein_occurrences.len(), 2);
    assert!(!stellir.is_decoy(&arena));

    // Check K-PTM peptide "KLPFQRLVR" (1 missed cleavage, K at index 0) with 2-OHib (K):
    // N-term has TMT6plex (+229.162932), K0 has 2-OHib (+86.036779 displacing Lys TMT!)
    let klp = db
        .peptides
        .iter()
        .find(|p| p.sequence(&arena) == b"KLPFQRLVR")
        .expect("missing KLPFQRLVR");
    let ohib_id = reg.get_by_title("2-OHib (K)").unwrap().id;
    let ohib_entry = db
        .entries
        .iter()
        .find(|e| {
            if e.peptide_id != klp.id {
                return false;
            }
            let mods = db.entry_mods(e);
            mods.len() == 1 && mods[0].mod_id == ohib_id && mods[0].pos == 0
        })
        .expect("missing K(2-OHib)LPFQRLVR entry");

    let mz_z2 = neutral_mass_to_mz(ohib_entry.neutral_mass, 2);
    let back_mass = mz_to_neutral_mass(mz_z2, 2);
    let hits = db.query_mass_range(back_mass - 0.005, back_mass + 0.005);
    assert!(hits.contains(ohib_entry));

    // Protein N-term Acetyl must only appear at MOD_POS_NTERM on protein N-terminal peptides
    let ac_nterm_id = reg.get_by_title("Acetyl (Protein N-term)").unwrap().id;
    for entry in &db.entries {
        for m in db.entry_mods(entry) {
            if m.mod_id == ac_nterm_id {
                assert_eq!(m.pos, MOD_POS_NTERM);
                assert!(db.peptide(entry.peptide_id).unwrap().can_be_protein_nterm);
            }
        }
    }

    // Sanity check revert helper & composition helper from public root
    assert_eq!(
        revert_protein_kr(b"MABCDKPEFGHRXYZ", b"KR"),
        b"ZYRXHGFEKPDCBAM"
    );
    assert!((parse_mq_composition("H(6) C(4) O(2)").unwrap() - 86.0367794368).abs() < 1e-9);

    let _ = fs::remove_dir_all(&tmp_dir);
}
