use std::env;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::apl::{apl_spectra_to_raw_run, read_apl_path};
use crate::bruker_tdf::read_bruker_tdf_dir;
use crate::error::IoError;
use crate::mzml::{read_mzml_path, read_mzml_reader};
use crate::spectrum::RawRun;

static TEMP_STREAM_SEQ: AtomicU64 = AtomicU64::new(1);

#[derive(Clone, Debug)]
enum ResolvedParser {
    Native(PathBuf),
    ManagedExe { runtime: PathBuf, exe: PathBuf },
}

impl ResolvedParser {
    fn build_command(&self) -> Command {
        let mut cmd = match self {
            Self::Native(bin) => Command::new(bin),
            Self::ManagedExe { runtime, exe } => {
                let mut c = Command::new(runtime);
                c.arg(exe);
                c
            }
        };
        cmd.env_remove("DOTNET_SYSTEM_GLOBALIZATION_INVARIANT");
        cmd
    }
}

/// RAII guard guaranteeing temporary fallback `mzML` cleanup even on early error return.
struct TempFileGuard(PathBuf);

impl Drop for TempFileGuard {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

/// RAII guard guaranteeing temporary `-o <dir>` directory cleanup even on early error return.
struct TempDirGuard(PathBuf);

impl Drop for TempDirGuard {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Streams a Thermo `.raw` file into a centroided [`RawRun`] via `ThermoRawFileParser`
/// without leaving intermediate files on disk.
pub fn read_thermo_raw_streaming(
    raw_path: &Path,
    parser_hint: Option<&Path>,
) -> Result<RawRun, IoError> {
    if !raw_path.is_file() {
        return Err(IoError::io_path(
            raw_path,
            std::io::Error::new(
                std::io::ErrorKind::NotFound,
                format!("Thermo RAW file does not exist: {}", raw_path.display()),
            ),
        ));
    }

    let parser = resolve_thermo_parser(parser_hint)?;
    let run_name = raw_path
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("thermo_run")
        .to_string();

    // 1. Primary zero-disk-landing stdout stream: `ThermoRawFileParser -i <raw_path> -f 2 -o -`
    match try_stream_stdout(&parser, raw_path, &run_name, &["-f", "2", "-o", "-"]) {
        Ok(Some(run)) => return Ok(run),
        Ok(None) => {}
        Err(err) => return Err(err),
    }

    // 2. Secondary stdout flag (`-s` in ThermoRawFileParser v1.4+)
    match try_stream_stdout(&parser, raw_path, &run_name, &["-f", "2", "-s"]) {
        Ok(Some(run)) => return Ok(run),
        Ok(None) => {}
        Err(err) => return Err(err),
    }

    // 3. Fallback for legacy ThermoRawFileParser builds requiring `-b <tmp_mzml>`,
    //    wrapped in an unconditional Drop guard so zero files ever persist on disk.
    let seq = TEMP_STREAM_SEQ.fetch_add(1, Ordering::Relaxed);
    let tmp_mzml = env::temp_dir().join(format!(
        "maxquant_rs_trfp_{}_{seq}.mzML",
        std::process::id()
    ));
    let guard = TempFileGuard(tmp_mzml);

    let mut cmd = parser.build_command();
    cmd.arg("-i")
        .arg(raw_path)
        .args(["-f", "2", "-b"])
        .arg(&guard.0)
        .stdout(Stdio::null())
        .stderr(Stdio::piped());

    let output = cmd.output()?;
    if output.status.success() && guard.0.is_file() {
        let mut run = read_mzml_path(&guard.0)?;
        run.name = run_name;
        drop(guard);
        return Ok(run);
    }
    drop(guard);

    // 4. ThermoRawFileParser 2.0 fallback: `-i <raw_path> -o <tmp_dir> -f 2 -l 1 -e`
    //    (handles v2.0 `.mzML.gz` filename quirk when content is uncompressed plain XML).
    let tmp_dir =
        env::temp_dir().join(format!("maxquant_rs_trfp_dir_{}_{seq}", std::process::id()));
    std::fs::create_dir_all(&tmp_dir).map_err(|e| IoError::io_path(&tmp_dir, e))?;
    let dir_guard = TempDirGuard(tmp_dir);

    let mut cmd_v2 = parser.build_command();
    cmd_v2
        .arg("-i")
        .arg(raw_path)
        .arg("-o")
        .arg(&dir_guard.0)
        .args(["-f", "2", "-l", "1", "-e"])
        .stdout(Stdio::null())
        .stderr(Stdio::piped());

    let output_v2 = cmd_v2.output()?;
    let mut produced = dir_guard.0.join(format!("{run_name}.mzML"));
    let gz_cand = dir_guard.0.join(format!("{run_name}.mzML.gz"));
    if !produced.is_file() && gz_cand.is_file() {
        let mut head = [0_u8; 2];
        let is_real_gzip = std::fs::File::open(&gz_cand)
            .and_then(|mut f| {
                let n = f.read(&mut head)?;
                Ok(n == 2 && head == [0x1f, 0x8b])
            })
            .unwrap_or(false);
        if is_real_gzip {
            produced = gz_cand;
        } else {
            let _ = std::fs::rename(&gz_cand, &produced);
        }
    }

    if !output_v2.status.success() || !produced.is_file() {
        let err_msg = if !output_v2.stderr.is_empty() {
            String::from_utf8_lossy(&output_v2.stderr)
                .trim()
                .to_string()
        } else {
            String::from_utf8_lossy(&output.stderr).trim().to_string()
        };
        let code = output_v2.status.code().or_else(|| output.status.code());
        return Err(IoError::ThermoParserFailed {
            status: code,
            stderr: err_msg,
        });
    }

    let mut run = read_mzml_path(&produced)?;
    run.name = run_name;
    drop(dir_guard);
    Ok(run)
}

fn try_stream_stdout(
    parser: &ResolvedParser,
    raw_path: &Path,
    run_name: &str,
    extra_args: &[&str],
) -> Result<Option<RawRun>, IoError> {
    let mut cmd = parser.build_command();
    cmd.arg("-i")
        .arg(raw_path)
        .args(extra_args)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped());

    let mut child = cmd.spawn()?;
    let Some(stdout) = child.stdout.take() else {
        let status = child.wait()?;
        return Err(IoError::ThermoParserFailed {
            status: status.code(),
            stderr: "failed to capture ThermoRawFileParser stdout".to_string(),
        });
    };
    let mut stderr_pipe = child.stderr.take();

    let (parse_outcome, stderr_text) = std::thread::scope(|s| {
        let stderr_handle = s.spawn(move || {
            let mut err_buf = String::new();
            if let Some(ref mut pipe) = stderr_pipe {
                let _ = pipe.read_to_string(&mut err_buf);
            }
            err_buf
        });

        let mut buf_stdout = BufReader::new(stdout);
        let outcome = match peek_looks_like_xml(&mut buf_stdout) {
            Ok(true) => Some(read_mzml_reader(run_name, buf_stdout)),
            Ok(false) => {
                // Drain remaining non-XML stdout (e.g. CLI usage banner) so child exits cleanly
                let mut sink = Vec::new();
                let _ = buf_stdout.read_to_end(&mut sink);
                None
            }
            Err(io_err) => Some(Err(IoError::from(io_err))),
        };

        let stderr_str = stderr_handle.join().unwrap_or_default();
        (outcome, stderr_str)
    });

    let status = child.wait()?;

    match parse_outcome {
        Some(Ok(mut run)) if status.success() => {
            run.name = run_name.to_string();
            Ok(Some(run))
        }
        Some(Ok(_)) => Err(IoError::ThermoParserFailed {
            status: status.code(),
            stderr: stderr_text.trim().to_string(),
        }),
        Some(Err(err)) if status.success() => Err(err),
        // Non-zero exit without valid XML output -> caller may fall back to `-s` or `-b`
        Some(Err(_)) | None => Ok(None),
    }
}

fn peek_looks_like_xml<R: BufRead>(reader: &mut R) -> Result<bool, std::io::Error> {
    let buf = reader.fill_buf()?;
    if buf.is_empty() {
        return Ok(false);
    }
    let trimmed = if buf.starts_with(&[0xEF, 0xBB, 0xBF]) {
        &buf[3..]
    } else {
        buf
    };
    for &b in trimmed {
        if b.is_ascii_whitespace() {
            continue;
        }
        return Ok(b == b'<');
    }
    Ok(false)
}

fn resolve_thermo_parser(parser_hint: Option<&Path>) -> Result<ResolvedParser, IoError> {
    if let Some(hint) = parser_hint {
        if !hint.is_file() {
            return Err(IoError::ThermoParserNotFound(format!(
                "configured parser_hint does not exist: {}",
                hint.display()
            )));
        }
        return wrap_candidate_path(hint.to_path_buf());
    }

    if let Some(env_val) = env::var_os("THERMO_RAW_FILE_PARSER") {
        let env_path = PathBuf::from(env_val);
        if env_path.is_file() {
            return wrap_candidate_path(env_path);
        }
    }

    let candidate_names = [
        "ThermoRawFileParser",
        "ThermoRawFileParser.sh",
        "ThermoRawFileParser.exe",
    ];

    if let Some(found) = find_in_path(&candidate_names) {
        return wrap_candidate_path(found);
    }

    let mut common_paths = vec![
        PathBuf::from("/usr/local/bin/ThermoRawFileParser"),
        PathBuf::from("/opt/homebrew/bin/ThermoRawFileParser"),
        PathBuf::from("/opt/ThermoRawFileParser/ThermoRawFileParser"),
        PathBuf::from("/opt/ThermoRawFileParser/ThermoRawFileParser.exe"),
    ];
    if let Some(home) = env::var_os("HOME") {
        let home_dir = PathBuf::from(home);
        common_paths.push(home_dir.join("bin/ThermoRawFileParser"));
        common_paths.push(home_dir.join(".local/bin/ThermoRawFileParser"));
        common_paths.push(home_dir.join("ThermoRawFileParser/ThermoRawFileParser.exe"));
    }

    for candidate in common_paths {
        if candidate.is_file() {
            return wrap_candidate_path(candidate);
        }
    }

    Err(IoError::ThermoParserNotFound(
        "ThermoRawFileParser not found in parser_hint, THERMO_RAW_FILE_PARSER, or PATH".to_string(),
    ))
}

fn wrap_candidate_path(path: PathBuf) -> Result<ResolvedParser, IoError> {
    let is_exe = path
        .extension()
        .and_then(|s| s.to_str())
        .is_some_and(|ext| ext.eq_ignore_ascii_case("exe"));

    if is_exe && !cfg!(windows) {
        let runtime = find_in_path(&["mono", "dotnet"]).ok_or_else(|| {
            IoError::ThermoParserNotFound(format!(
                "found managed '{}' but neither 'mono' nor 'dotnet' is available on PATH",
                path.display()
            ))
        })?;
        Ok(ResolvedParser::ManagedExe { runtime, exe: path })
    } else {
        Ok(ResolvedParser::Native(path))
    }
}

fn find_in_path(names: &[&str]) -> Option<PathBuf> {
    let path_var = env::var_os("PATH")?;
    for dir in env::split_paths(&path_var) {
        for name in names {
            let full = dir.join(name);
            if full.is_file() {
                return Some(full);
            }
        }
    }
    None
}

/// Automatically dispatches an MS acquisition run path (`.d`, `.mzML`, `.mzML.gz`, `.raw`, `.apl`)
/// to its pure-Rust reader.
pub fn read_run_auto(path: &Path, thermo_parser_hint: Option<&Path>) -> Result<RawRun, IoError> {
    let file_name = path.file_name().and_then(|s| s.to_str()).unwrap_or("");
    let lower = file_name.to_ascii_lowercase();

    if lower.ends_with(".d") || (path.is_dir() && path.join("analysis.tdf").is_file()) {
        return read_bruker_tdf_dir(path);
    }
    if lower.ends_with(".mzml") || lower.ends_with(".mzml.gz") {
        return read_mzml_path(path);
    }
    if lower.ends_with(".raw") {
        return read_thermo_raw_streaming(path, thermo_parser_hint);
    }
    if lower.ends_with(".apl") {
        let stem = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("apl_run");
        let spectra = read_apl_path(path)?;
        return Ok(apl_spectra_to_raw_run(stem, &spectra));
    }

    Err(IoError::UnsupportedFormat(path.to_path_buf()))
}

#[cfg(test)]
mod tests {
    #[cfg(unix)]
    use std::os::unix::fs::PermissionsExt;

    use mq_core::ScanNumber;

    use super::*;
    use crate::spectrum::{FragMethod, MassAnalyzer, MsLevel};

    #[cfg(unix)]
    fn write_executable_script(path: &Path, content: &str) {
        std::fs::write(path, content).expect("write mock parser script");
        let mut perms = std::fs::metadata(path).expect("stat script").permissions();
        perms.set_mode(0o755);
        std::fs::set_permissions(path, perms).expect("chmod +x");
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_streams_stdout_mzml_and_sets_raw_stem_name() {
        let tmp_dir =
            std::env::temp_dir().join(format!("mq_io_thermo_stdout_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp_dir);
        std::fs::create_dir_all(&tmp_dir).expect("create temp dir");

        let raw_path = tmp_dir.join("HeLa_Khib_01.raw");
        std::fs::write(&raw_path, b"MOCK_THERMO_RAW_HEADER").expect("write mock raw");

        let mock_parser = tmp_dir.join("mock_thermo_parser_stdout.sh");
        let script = r#"#!/bin/sh
set -eu
RAW_IN=""
OUT_TARGET=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -i) RAW_IN="$2"; shift 2 ;;
    -f) shift 2 ;;
    -o) OUT_TARGET="$2"; shift 2 ;;
    -s) OUT_TARGET="-"; shift 1 ;;
    *) shift 1 ;;
  esac
done
if [ ! -f "$RAW_IN" ]; then
  echo "missing raw input" >&2
  exit 2
fi
if [ "$OUT_TARGET" != "-" ]; then
  echo "expected stdout mode -o -" >&2
  exit 3
fi
cat << 'EOF'
<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="internal_ignored_id">
    <spectrumList count="1">
      <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=42" defaultArrayLength="2">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="90.0" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/>
          </scan>
        </scanList>
        <precursorList count="1">
          <precursor>
            <selectedIonList count="1">
              <selectedIon>
                <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="580.6021"/>
                <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="3"/>
              </selectedIon>
            </selectedIonList>
            <activation>
              <cvParam cvRef="MS" accession="MS:1000422" name="beam-type collision-induced dissociation" value=""/>
            </activation>
          </precursor>
        </precursorList>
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
</mzML>
EOF
"#;
        write_executable_script(&mock_parser, script);

        let run = read_thermo_raw_streaming(&raw_path, Some(&mock_parser))
            .expect("stream thermo raw via mock parser");
        let _ = std::fs::remove_dir_all(&tmp_dir);

        assert_eq!(run.name, "HeLa_Khib_01");
        assert_eq!(run.scans.len(), 1);
        let s = &run.scans[0];
        assert_eq!(s.scan_number, ScanNumber(42));
        assert_eq!(s.ms_level, MsLevel::Ms2);
        assert_eq!(s.analyzer, MassAnalyzer::Ftms);
        assert_eq!(s.frag, FragMethod::Hcd);
        assert!((s.rt_min - 1.5).abs() < 1e-12);
        assert_eq!(s.mzs, vec![200.0, 500.0]);
        assert_eq!(s.intensities, vec![1000.0_f32, 4000.0]);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_fallback_b_flag_auto_cleans_temp_file() {
        let tmp_dir =
            std::env::temp_dir().join(format!("mq_io_thermo_fallback_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp_dir);
        std::fs::create_dir_all(&tmp_dir).expect("create temp dir");

        let raw_path = tmp_dir.join("Legacy_Orbitrap.RAW");
        std::fs::write(&raw_path, b"MOCK_RAW").expect("write raw");
        let recorded_b_path = tmp_dir.join("recorded_b_target.txt");

        // Script rejects -o - and -s, only succeeds when given -b <tmp_mzml>, and records <tmp_mzml>
        let mock_parser = tmp_dir.join("mock_thermo_parser_b_only.sh");
        let script = format!(
            r#"#!/bin/sh
set -eu
B_OUT=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -o) echo "stdout -o - unsupported in legacy build" >&2; exit 1 ;;
    -s) echo "stdout -s unsupported in legacy build" >&2; exit 1 ;;
    -b) B_OUT="$2"; shift 2 ;;
    *) shift 1 ;;
  esac
done
if [ -z "$B_OUT" ]; then
  exit 1
fi
printf "%s" "$B_OUT" > "{}"
cat > "$B_OUT" << 'EOF'
<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="legacy">
    <spectrumList count="1">
      <spectrum index="0" id="scan=7" defaultArrayLength="2">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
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
</mzML>
EOF
"#,
            recorded_b_path.display()
        );
        write_executable_script(&mock_parser, &script);

        let run = read_thermo_raw_streaming(&raw_path, Some(&mock_parser))
            .expect("fallback -b mode should succeed");
        let tmp_mzml_used =
            std::fs::read_to_string(&recorded_b_path).expect("recorded -b temp path");
        assert!(
            !Path::new(&tmp_mzml_used).exists(),
            "temporary -b mzML file must be deleted before returning: {tmp_mzml_used}"
        );
        let _ = std::fs::remove_dir_all(&tmp_dir);

        assert_eq!(run.name, "Legacy_Orbitrap");
        assert_eq!(run.scans.len(), 1);
        assert_eq!(run.scans[0].scan_number, ScanNumber(7));
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_reports_typed_errors_when_missing_or_failing() {
        let missing_raw = std::env::temp_dir().join("does_not_exist_12345.raw");
        assert!(matches!(
            read_thermo_raw_streaming(&missing_raw, None),
            Err(IoError::Io { .. })
        ));

        let tmp_dir = std::env::temp_dir().join(format!("mq_io_thermo_err_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp_dir);
        std::fs::create_dir_all(&tmp_dir).expect("create temp dir");
        let raw_path = tmp_dir.join("broken.raw");
        std::fs::write(&raw_path, b"CORRUPT").expect("write raw");

        let bad_hint = tmp_dir.join("nonexistent_parser");
        assert!(matches!(
            read_thermo_raw_streaming(&raw_path, Some(&bad_hint)),
            Err(IoError::ThermoParserNotFound(_))
        ));

        let fail_script = tmp_dir.join("failing_parser.sh");
        write_executable_script(
            &fail_script,
            "#!/bin/sh\necho 'corrupt raw file header' >&2\nexit 42\n",
        );
        match read_thermo_raw_streaming(&raw_path, Some(&fail_script)) {
            Err(IoError::ThermoParserFailed { status, stderr }) => {
                assert_eq!(status, Some(42));
                assert!(stderr.contains("corrupt raw file header"));
            }
            other => panic!("expected ThermoParserFailed, got {other:?}"),
        }
        let _ = std::fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_fallback_v2_outdir_handles_uncompressed_gz_suffix() {
        let tmp_dir = std::env::temp_dir().join(format!("mq_io_thermo_v2_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&tmp_dir);
        std::fs::create_dir_all(&tmp_dir).expect("create temp dir");

        let raw_path = tmp_dir.join("V2_Orbitrap.raw");
        std::fs::write(&raw_path, b"MOCK_RAW").expect("write raw");
        let recorded_dir_file = tmp_dir.join("recorded_o_dir.txt");

        // Simulates ThermoRawFileParser 2.0: rejects `-o -`, `-s`, and `-b`, only accepts `-o <dir>`,
        // and writes plain XML named `<stem>.mzML.gz`!
        let mock_v2 = tmp_dir.join("mock_trfp_v2.sh");
        let script = format!(
            r#"#!/bin/sh
set -eu
OUT_DIR=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -o)
      if [ "$2" = "-" ]; then exit 1; fi
      OUT_DIR="$2"; shift 2 ;;
    -s) exit 1 ;;
    -b) exit 1 ;;
    *) shift 1 ;;
  esac
done
if [ -z "$OUT_DIR" ]; then exit 1; fi
printf "%s" "$OUT_DIR" > "{}"
cat > "$OUT_DIR/V2_Orbitrap.mzML.gz" << 'EOF'
<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="v2"><spectrumList count="1">
    <spectrum index="0" id="scan=9" defaultArrayLength="2">
      <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
      <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
      <binaryDataArrayList count="2">
        <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>AAAAAAAAaUAAAAAAAEB/QA==</binary></binaryDataArray>
        <binaryDataArray><cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>AAB6RAAAekU=</binary></binaryDataArray>
      </binaryDataArrayList>
    </spectrum>
  </spectrumList></run>
</mzML>
EOF
"#,
            recorded_dir_file.display()
        );
        write_executable_script(&mock_v2, &script);

        let run =
            read_thermo_raw_streaming(&raw_path, Some(&mock_v2)).expect("trfp v2 -o dir fallback");
        let used_dir = std::fs::read_to_string(&recorded_dir_file).expect("recorded dir");
        assert!(
            !Path::new(&used_dir).exists(),
            "temporary -o directory must be auto-cleaned: {used_dir}"
        );
        assert_eq!(run.scans.len(), 1);
        assert_eq!(run.scans[0].scan_number, ScanNumber(9));
        let _ = std::fs::remove_dir_all(&tmp_dir);
    }
}
