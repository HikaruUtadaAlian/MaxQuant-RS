use std::io::Write;
#[cfg(unix)]
use std::os::unix::fs::PermissionsExt;

use flate2::write::GzEncoder;
use flate2::Compression;
use mq_core::ScanNumber;
use mq_io::{read_run_auto, write_apl_path, AplSpectrum, IoError, MassAnalyzer, MsLevel};
use rusqlite::Connection;
use ruzstd::encoding::{compress_to_vec, CompressionLevel};

#[test]
fn read_run_auto_dispatches_mzml_gz_bruker_d_thermo_raw_and_apl() {
    let dir = std::env::temp_dir().join(format!("mq_io_auto_dispatch_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create temp dir");

    let mzml_body = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r1">
    <spectrumList count="1">
      <spectrum index="0" id="scan=11" defaultArrayLength="2">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
        <binaryDataArrayList count="2">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
            <binary>AAAAAAAAaUAAAAAAAEB/QA==</binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
            <binary>AAB6RAAAekU=</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

    // 1. Plain .mzML
    let mzml_path = dir.join("exp_plain.mzML");
    std::fs::write(&mzml_path, mzml_body.as_bytes()).expect("write mzML");
    let r_mzml = read_run_auto(&mzml_path, None).expect("auto .mzML");
    assert_eq!(r_mzml.name, "exp_plain");
    assert_eq!(r_mzml.scans.len(), 1);
    assert_eq!(r_mzml.scans[0].scan_number, ScanNumber(11));
    assert_eq!(r_mzml.scans[0].analyzer, MassAnalyzer::Ftms);

    // 2. Gzipped .mzML.gz
    let gz_path = dir.join("exp_comp.mzML.gz");
    {
        let f = std::fs::File::create(&gz_path).expect("create gz");
        let mut gz = GzEncoder::new(f, Compression::fast());
        gz.write_all(mzml_body.as_bytes()).expect("write gz");
        gz.finish().expect("finish gz");
    }
    let r_gz = read_run_auto(&gz_path, None).expect("auto .mzML.gz");
    assert_eq!(r_gz.name, "exp_comp");
    assert_eq!(r_gz.scans, r_mzml.scans);

    // 3. Bruker .d directory with real zstd analysis.tdf_bin
    let d_dir = dir.join("exp_bruker.d");
    std::fs::create_dir_all(&d_dir).expect("create .d");
    {
        let words: [u32; 3] = [1, 40_000, 5000];
        let mut raw = Vec::new();
        for w in words {
            raw.extend_from_slice(&w.to_le_bytes());
        }
        let zstd_bytes = compress_to_vec(raw.as_slice(), CompressionLevel::Fastest);
        let total = (8 + zstd_bytes.len()) as u32;
        let mut pkt = Vec::new();
        pkt.extend_from_slice(&total.to_le_bytes());
        pkt.extend_from_slice(&1_u32.to_le_bytes());
        pkt.extend_from_slice(&zstd_bytes);
        std::fs::write(d_dir.join("analysis.tdf_bin"), &pkt).expect("write tdf_bin");

        let conn = Connection::open(d_dir.join("analysis.tdf")).expect("open tdf");
        conn.execute_batch(
            "
            CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);
            INSERT INTO GlobalMetadata VALUES ('MzAcqRangeLower', '100.0');
            INSERT INTO GlobalMetadata VALUES ('MzAcqRangeUpper', '1700.0');
            INSERT INTO GlobalMetadata VALUES ('TofMaxIndex', '160000');
            CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL, MsMsType INTEGER, NumScans INTEGER, TimsId INTEGER);
            INSERT INTO Frames VALUES (1, 30.0, 0, 1, 0);
            ",
        )
        .expect("init tdf");
    }
    let r_d = read_run_auto(&d_dir, None).expect("auto .d");
    assert_eq!(r_d.name, "exp_bruker");
    assert_eq!(r_d.scans.len(), 1);
    assert_eq!(r_d.scans[0].ms_level, MsLevel::Ms1);
    assert!((r_d.scans[0].mzs[0] - 500.0).abs() < 1e-9);

    // 4. Andromeda .apl
    let apl_path = dir.join("exp_peaklist.apl");
    write_apl_path(
        &apl_path,
        &[AplSpectrum {
            header: "RawFile: exp_peaklist Index: 88 Precursor: 0".to_string(),
            raw_file: Some("exp_peaklist".to_string()),
            scan_number: 88,
            precursor_mz: 500.25,
            charge: 2,
            mzs: vec![175.119, 325.18],
            intensities: vec![1200.0, 3400.0],
        }],
    )
    .expect("write apl");
    let r_apl = read_run_auto(&apl_path, None).expect("auto .apl");
    assert_eq!(r_apl.name, "exp_peaklist");
    assert_eq!(r_apl.scans.len(), 1);
    assert_eq!(r_apl.scans[0].ms_level, MsLevel::Ms2);
    assert_eq!(r_apl.scans[0].scan_number, ScanNumber(88));

    // 5. Thermo .raw via mock parser script
    #[cfg(unix)]
    {
        let raw_path = dir.join("exp_thermo.raw");
        std::fs::write(&raw_path, b"RAW").expect("write raw");
        let mock_script = dir.join("mock_trfp.sh");
        std::fs::write(
            &mock_script,
            format!("#!/bin/sh\ncat << 'EOF'\n{mzml_body}\nEOF\n"),
        )
        .expect("write script");
        let mut perms = std::fs::metadata(&mock_script).expect("stat").permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(&mock_script, perms).expect("chmod");

        let r_raw = read_run_auto(&raw_path, Some(&mock_script)).expect("auto .raw");
        assert_eq!(r_raw.name, "exp_thermo");
        assert_eq!(r_raw.scans.len(), 1);
        assert_eq!(r_raw.scans[0].scan_number, ScanNumber(11));
    }

    // 6. Unsupported format returns IoError::UnsupportedFormat
    let unknown_path = dir.join("mystery.unsupported");
    std::fs::write(&unknown_path, b"???").expect("write unknown");
    assert!(matches!(
        read_run_auto(&unknown_path, None),
        Err(IoError::UnsupportedFormat(_))
    ));

    let _ = std::fs::remove_dir_all(&dir);
}
