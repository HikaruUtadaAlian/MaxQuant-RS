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

/// Resolves the scratch parent directory for temporary `ThermoRawFileParser` fallback files,
/// preferring `MAXQUANT_RS_SCRATCH_DIR` or the `.raw` file's own parent directory so system `/tmp`
/// is never touched unless `raw_path.parent()` is unwritable.
fn resolve_scratch_parent(raw_path: &Path) -> PathBuf {
    if let Some(dir) = env::var_os("MAXQUANT_RS_SCRATCH_DIR") {
        let p = PathBuf::from(dir);
        if p.is_dir() || std::fs::create_dir_all(&p).is_ok() {
            return p;
        }
    }
    if let Some(parent) = raw_path.parent() {
        if !parent.as_os_str().is_empty() && parent.is_dir() {
            return parent.to_path_buf();
        }
    }
    env::temp_dir()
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

    // 1. Primary zero-disk-landing stdout stream with `-x` (`--excludeExceptionData`) and `-p=1`
    //    (`--noPeakPicking=1`, keeping MS1 profile intact for Stock `MQU [6281]` `DetectPeaksSimple`
    //    + `MQU [6285]` `CalcCenterMass` while retaining vendor-centroided MS2; native centroid MS1
    //    raw files still emit `MS:1000127` centroid spectra untouched).
    //    Prefer `-f 1` (unindexed mzML) + `-s` (`--stdout`) first because ThermoRawFileParser
    //    v2.0+ rejects streaming indexed mzML (`-f 2`) to stdout, whereas our streaming XML
    //    reader never uses `<indexList>` and completes 5x faster without temp files.
    for extra_args in [
        &["-f", "1", "-x", "-p=1", "-s"][..],
        &["-f", "1", "-p=1", "-s"][..],
        &["-f", "1", "-x", "-s"][..],
        &["-f", "1", "-s"][..],
        &["-f", "2", "-x", "-p=1", "-s"][..],
        &["-f", "2", "-x", "-s"][..],
        &["-f", "2", "-x", "-o", "-"][..],
        &["-f", "2", "-s"][..],
        &["-f", "2", "-o", "-"][..],
    ] {
        match try_stream_stdout(&parser, raw_path, &run_name, extra_args) {
            Ok(Some(run)) => return Ok(run),
            Ok(None) => {}
            Err(err) => return Err(err),
        }
    }

    // 3. Fallback for legacy ThermoRawFileParser builds requiring `-b <tmp_mzml>`,
    //    wrapped in an unconditional Drop guard so zero files ever persist on disk.
    let seq = TEMP_STREAM_SEQ.fetch_add(1, Ordering::Relaxed);
    let preferred_scratch = resolve_scratch_parent(raw_path);
    let tmp_mzml_name = format!(".maxquant_rs_trfp_{}_{seq}.mzML", std::process::id());
    let preferred_mzml = preferred_scratch.join(&tmp_mzml_name);
    let tmp_mzml = if std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(true)
        .open(&preferred_mzml)
        .is_ok()
    {
        let _ = std::fs::remove_file(&preferred_mzml);
        preferred_mzml
    } else {
        env::temp_dir().join(&tmp_mzml_name)
    };
    let guard = TempFileGuard(tmp_mzml);

    let mut last_b_output = None;
    for b_args in [
        &["-f", "2", "-x", "-p=1", "-b"][..],
        &["-f", "2", "-x", "-b"][..],
        &["-f", "2", "-b"][..],
    ] {
        let mut cmd = parser.build_command();
        cmd.arg("-i")
            .arg(raw_path)
            .args(b_args)
            .arg(&guard.0)
            .stdout(Stdio::null())
            .stderr(Stdio::piped());

        let output = cmd.output()?;
        if guard.0.is_file() {
            match read_mzml_path(&guard.0) {
                Ok(mut run) => {
                    if !output.status.success() {
                        let msg = String::from_utf8_lossy(&output.stderr);
                        eprintln!(
                            "[mq-io] warning: ThermoRawFileParser (-b) exited with {:?} for '{}' but produced complete closed mzML ({} scans); recovering ({})",
                            output.status.code(),
                            raw_path.display(),
                            run.scans.len(),
                            msg.trim()
                        );
                    }
                    run.name = run_name;
                    drop(guard);
                    return Ok(run);
                }
                Err(err) if output.status.success() => {
                    drop(guard);
                    return Err(err);
                }
                Err(_) => {}
            }
        }
        last_b_output = Some(output);
    }
    let output = last_b_output.expect("at least one -b invocation");
    drop(guard);

    // 4. ThermoRawFileParser 2.0 fallback: `-i <raw_path> -o <tmp_dir> -f 2 -l 1 -e -x`
    //    (falling back without `-x` if unsupported; handles v2.0 `.mzML.gz` filename quirk).
    let tmp_dir_name = format!(".maxquant_rs_trfp_dir_{}_{seq}", std::process::id());
    let preferred_dir = preferred_scratch.join(&tmp_dir_name);
    let tmp_dir = if std::fs::create_dir_all(&preferred_dir).is_ok() {
        preferred_dir
    } else {
        let sys_dir = env::temp_dir().join(&tmp_dir_name);
        std::fs::create_dir_all(&sys_dir).map_err(|e| IoError::io_path(&sys_dir, e))?;
        sys_dir
    };
    let dir_guard = TempDirGuard(tmp_dir);

    let mut last_v2_output = None;
    for v2_args in [
        &["-f", "2", "-l", "1", "-e", "-x", "-p=1"][..],
        &["-f", "2", "-l", "1", "-e", "-x"][..],
        &["-f", "2", "-l", "1", "-e"][..],
    ] {
        let mut cmd_v2 = parser.build_command();
        cmd_v2
            .arg("-i")
            .arg(raw_path)
            .arg("-o")
            .arg(&dir_guard.0)
            .args(v2_args)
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
        if produced.is_file() {
            match read_mzml_path(&produced) {
                Ok(mut run) => {
                    if !output_v2.status.success() {
                        let msg = String::from_utf8_lossy(&output_v2.stderr);
                        eprintln!(
                            "[mq-io] warning: ThermoRawFileParser (-o) exited with {:?} for '{}' but produced complete closed mzML ({} scans); recovering ({})",
                            output_v2.status.code(),
                            raw_path.display(),
                            run.scans.len(),
                            msg.trim()
                        );
                    }
                    run.name = run_name;
                    drop(dir_guard);
                    return Ok(run);
                }
                Err(err) if output_v2.status.success() => {
                    drop(dir_guard);
                    return Err(err);
                }
                Err(_) => {}
            }
        }
        last_v2_output = Some(output_v2);
    }
    let output_v2 = last_v2_output.expect("at least one v2 -o invocation");

    let err_msg = if !output_v2.stderr.is_empty() {
        String::from_utf8_lossy(&output_v2.stderr)
            .trim()
            .to_string()
    } else {
        String::from_utf8_lossy(&output.stderr).trim().to_string()
    };
    let code = output_v2.status.code().or_else(|| output.status.code());
    Err(IoError::ThermoParserFailed {
        status: code,
        stderr: err_msg,
    })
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
        Some(Ok(mut run)) => {
            // ThermoRawFileParser may exit non-zero (e.g. exit 1 on 0-scan corrupted `.raw`,
            // or exit 12 after skipping corrupt scans) while still emitting a complete, closed
            // `<mzML>...</mzML>` document (verified by `seen_mzml_end` in `read_mzml_reader`).
            let msg = stderr_text.trim();
            eprintln!(
                "[mq-io] warning: ThermoRawFileParser exited with {:?} for '{}' but produced complete closed mzML ({} scans); recovering ({})",
                status.code(),
                raw_path.display(),
                run.scans.len(),
                if msg.is_empty() { "no stderr" } else { msg }
            );
            run.name = run_name.to_string();
            Ok(Some(run))
        }
        Some(Err(err)) if status.success() => Err(err),
        // Non-zero exit without valid closed XML output -> caller may fall back to `-s`, `-b`, or `-o`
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

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_fallback_prefers_raw_parent_dir_over_system_tmp() {
        let base_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("mq_io_no_tmp_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base_dir);
        std::fs::create_dir_all(&base_dir).expect("create target test dir");

        let raw_path = base_dir.join("NoTmp_Orbitrap.raw");
        std::fs::write(&raw_path, b"MOCK_RAW").expect("write raw");
        let recorded_dir_file = base_dir.join("recorded_o_dir.txt");

        let mock_v2 = base_dir.join("mock_trfp_v2_notmp.sh");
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
cat > "$OUT_DIR/NoTmp_Orbitrap.mzML" << 'EOF'
<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="v2"><spectrumList count="1">
    <spectrum index="0" id="scan=11" defaultArrayLength="2">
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

        let canonical_base = base_dir.canonicalize().expect("canonical base");
        let run = read_thermo_raw_streaming(&raw_path, Some(&mock_v2)).expect("stream fallback");
        let used_dir = PathBuf::from(
            std::fs::read_to_string(&recorded_dir_file).expect("read recorded scratch dir"),
        );
        let used_parent = used_dir
            .parent()
            .expect("scratch parent")
            .canonicalize()
            .expect("canonical scratch parent");
        assert_eq!(
            used_parent, canonical_base,
            "fallback scratch dir must live inside raw file's parent directory instead of /tmp, got {}",
            used_dir.display()
        );
        assert!(
            !used_dir.exists(),
            "fallback scratch dir must be cleaned up"
        );
        assert_eq!(run.scans[0].scan_number, ScanNumber(11));
        let _ = std::fs::remove_dir_all(&base_dir);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_passes_exclude_exception_data_flag_x_and_falls_back_if_unsupported() {
        let base_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("mq_io_x_flag_test_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base_dir);
        std::fs::create_dir_all(&base_dir).expect("create target test dir");

        let raw_path = base_dir.join("Orbitrap_ExcludeEx.raw");
        std::fs::write(&raw_path, b"MOCK_RAW").expect("write raw");

        let mzml_body = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r"><spectrumList count="1">
    <spectrum index="0" id="scan=15" defaultArrayLength="2">
      <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
      <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
      <binaryDataArrayList count="2">
        <binaryDataArray><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/><binary>AAAAAAAAaUAAAAAAAEB/QA==</binary></binaryDataArray>
        <binaryDataArray><cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/><cvParam cvRef="MS" accession="MS:1000576" name="no compression"/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/><binary>AAB6RAAAekU=</binary></binaryDataArray>
      </binaryDataArrayList>
    </spectrum>
  </spectrumList></run>
</mzML>"#;

        // Part A: Strict parser that REQUIRES `-x` (`--excludeExceptionData`) alongside `-s`
        // (matching ThermoRawFileParser v1.3+ / v1.4+ so FT ringing/exception peaks are excluded like Stock MaxQuant).
        let strict_x_parser = base_dir.join("mock_trfp_require_x.sh");
        let strict_script = format!(
            r#"#!/bin/sh
set -eu
HAS_X=0
HAS_S=0
while [ "$#" -gt 0 ]; do
  case "$1" in
    -x|--excludeExceptionData) HAS_X=1; shift 1 ;;
    -s) HAS_S=1; shift 1 ;;
    -o) if [ "$2" = "-" ]; then exit 1; fi; shift 2 ;;
    -i|-f|-b|-l) shift 2 ;;
    *) shift 1 ;;
  esac
done
if [ "$HAS_X" -ne 1 ] || [ "$HAS_S" -ne 1 ]; then
  echo "missing required -x excludeExceptionData flag" >&2
  exit 2
fi
cat << 'EOF'
{mzml_body}
EOF
"#
        );
        write_executable_script(&strict_x_parser, &strict_script);

        let run_x = read_thermo_raw_streaming(&raw_path, Some(&strict_x_parser))
            .expect("must pass -x (--excludeExceptionData) to ThermoRawFileParser");
        assert_eq!(run_x.scans.len(), 1);
        assert_eq!(run_x.scans[0].scan_number, ScanNumber(15));

        // Part B: Legacy parser that rejects `-x` -> must fall back cleanly without `-x`
        let legacy_no_x = base_dir.join("mock_trfp_legacy_no_x.sh");
        let legacy_script = format!(
            r#"#!/bin/sh
set -eu
HAS_S=0
while [ "$#" -gt 0 ]; do
  case "$1" in
    -x|--excludeExceptionData) echo "unknown option -x" >&2; exit 1 ;;
    -s) HAS_S=1; shift 1 ;;
    -o) if [ "$2" = "-" ]; then exit 1; fi; shift 2 ;;
    -i|-f|-b|-l) shift 2 ;;
    *) shift 1 ;;
  esac
done
if [ "$HAS_S" -ne 1 ]; then exit 1; fi
cat << 'EOF'
{mzml_body}
EOF
"#
        );
        write_executable_script(&legacy_no_x, &legacy_script);

        let run_legacy = read_thermo_raw_streaming(&raw_path, Some(&legacy_no_x))
            .expect("must gracefully fall back if legacy ThermoRawFileParser rejects -x");
        assert_eq!(run_legacy.scans.len(), 1);
        assert_eq!(run_legacy.scans[0].scan_number, ScanNumber(15));

        let _ = std::fs::remove_dir_all(&base_dir);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_prefers_dash_s_before_dash_o_dash_for_v14_speed() {
        let base_dir =
            std::env::temp_dir().join(format!("mq_io_thermo_prefer_s_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base_dir);
        std::fs::create_dir_all(&base_dir).expect("create temp dir");

        let raw_path = base_dir.join("Fast_v14_Stream.raw");
        std::fs::write(&raw_path, b"MOCK_THERMO_RAW").expect("write mock raw");
        let calls_log = base_dir.join("calls.log");

        let mzml_body = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="1">
      <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=7" defaultArrayLength="1">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
        <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.0" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/><binary>AAAAAAAAf0A=</binary></binaryDataArray>
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/><binary>AAAAAAAAWUA=</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

        let parser_path = base_dir.join("mock_trfp_v14.sh");
        let script = format!(
            r#"#!/bin/sh
set -eu
echo "$*" >> "{log}"
HAS_X=0
HAS_S=0
while [ "$#" -gt 0 ]; do
  case "$1" in
    -x) HAS_X=1; shift 1 ;;
    -s) HAS_S=1; shift 1 ;;
    -o) if [ "$2" = "-" ]; then echo "v1.4 rejects -o -" >&2; exit 1; fi; shift 2 ;;
    -i|-f|-b|-l) shift 2 ;;
    *) shift 1 ;;
  esac
done
if [ "$HAS_X" -ne 1 ] || [ "$HAS_S" -ne 1 ]; then
  exit 2
fi
cat << 'EOF'
{mzml_body}
EOF
"#,
            log = calls_log.display(),
            mzml_body = mzml_body
        );
        write_executable_script(&parser_path, &script);

        let run = read_thermo_raw_streaming(&raw_path, Some(&parser_path))
            .expect("v1.4 -x -s stream must succeed");
        assert_eq!(run.scans.len(), 1);
        let calls_txt = std::fs::read_to_string(&calls_log).expect("read calls.log");
        let n_calls = calls_txt.lines().count();
        assert_eq!(
            n_calls, 1,
            "ThermoRawFileParser v1.4+ must succeed on FIRST invocation using `-x -s` (not waste a full run failing `-o -` first); got {n_calls} calls:\n{calls_txt}"
        );

        let _ = std::fs::remove_dir_all(&base_dir);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_prefers_unindexed_mzml_f1_stdout_for_v2_speed() {
        let base_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("mq_io_thermo_v2_f1_s_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base_dir);
        std::fs::create_dir_all(&base_dir).expect("create target test dir");

        let raw_path = base_dir.join("Fast_v2_Unindexed_Stdout.raw");
        std::fs::write(&raw_path, b"MOCK_THERMO_RAW").expect("write mock raw");
        let calls_log = base_dir.join("calls.log");

        let mzml_body = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="1">
      <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=19" defaultArrayLength="1">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
        <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="2.5" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/><binary>AAAAAAAAf0A=</binary></binaryDataArray>
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/><binary>AAAAAAAAWUA=</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

        // Simulates real ThermoRawFileParser v2.0.0.0: rejects `-f 2` with `-s` or `-o -`
        // (indexed mzML cannot stream to stdout), accepts `-f 1 -x -s` (unindexed mzML stdout)
        // or slow disk fallback `-o <dir> -f 2`.
        let parser_path = base_dir.join("mock_trfp_v2_f1.sh");
        let script = format!(
            r#"#!/bin/sh
set -eu
echo "$*" >> "{log}"
FMT=""
HAS_X=0
HAS_S=0
OUT_DIR=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -f) FMT="$2"; shift 2 ;;
    -x) HAS_X=1; shift 1 ;;
    -s) HAS_S=1; shift 1 ;;
    -o)
      if [ "$2" = "-" ]; then echo "v2 rejects -o -" >&2; exit 1; fi
      OUT_DIR="$2"; shift 2 ;;
    -b) echo "v2 rejects -b" >&2; exit 1 ;;
    -i|-l) shift 2 ;;
    *) shift 1 ;;
  esac
done
if [ "$HAS_S" -eq 1 ]; then
  if [ "$FMT" = "1" ] && [ "$HAS_X" -eq 1 ]; then
    cat << 'EOF'
{mzml_body}
EOF
    exit 0
  fi
  echo "Indexed mzML (-f 2) cannot stream to stdout in v2.0" >&2
  exit 1
fi
if [ -n "$OUT_DIR" ]; then
  cat > "$OUT_DIR/Fast_v2_Unindexed_Stdout.mzML" << 'EOF'
{mzml_body}
EOF
  exit 0
fi
exit 1
"#,
            log = calls_log.display(),
            mzml_body = mzml_body
        );
        write_executable_script(&parser_path, &script);

        let run = read_thermo_raw_streaming(&raw_path, Some(&parser_path))
            .expect("v2.0 -f 1 -x -s stream must succeed");
        assert_eq!(run.scans.len(), 1);
        assert_eq!(run.scans[0].scan_number, ScanNumber(19));
        let calls_txt = std::fs::read_to_string(&calls_log).expect("read calls.log");
        let n_calls = calls_txt.lines().count();
        assert_eq!(
            n_calls, 1,
            "ThermoRawFileParser v2.0 must succeed on FIRST invocation using `-f 1 -x -s` (avoiding slow -f 2 failures and disk fallback); got {n_calls} calls:\n{calls_txt}"
        );

        let _ = std::fs::remove_dir_all(&base_dir);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_recovers_closed_mzml_on_nonzero_exit_and_rejects_truncated() {
        let base_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!(
                "mq_io_thermo_nonzero_closed_{}",
                std::process::id()
            ));
        let _ = std::fs::remove_dir_all(&base_dir);
        std::fs::create_dir_all(&base_dir).expect("create target test dir");

        let raw_path = base_dir.join("Partial_Corrupt_Tail.raw");
        std::fs::write(&raw_path, b"MOCK_THERMO_RAW").expect("write mock raw");

        let closed_1scan_mzml = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="1">
      <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=19" defaultArrayLength="1">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
        <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="2.5" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/><binary>AAAAAAAAf0A=</binary></binaryDataArray>
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/><binary>AAAAAAAAWUA=</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

        let closed_0scan_mzml = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="0"/>
  </run>
</mzML>"#;

        let truncated_mzml = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="1">
      <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=19" defaultArrayLength="0">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
      </spectrum>"#;

        // 1. Stdout stream writes complete closed mzML with 1 scan and exits 12 (like PXD008320 058381.raw)
        let p_stdout_12 = base_dir.join("mock_stdout_exit12.sh");
        write_executable_script(
            &p_stdout_12,
            &format!(
                "#!/bin/sh\necho 'Skipping corrupt scan 2883' >&2\ncat << 'EOF'\n{closed_1scan_mzml}\nEOF\nexit 12\n"
            ),
        );
        let run1 = read_thermo_raw_streaming(&raw_path, Some(&p_stdout_12))
            .expect("complete closed mzML on exit 12 must be recovered");
        assert_eq!(run1.scans.len(), 1);
        assert_eq!(run1.scans[0].scan_number, ScanNumber(19));

        // 2. Stdout stream writes complete closed 0-scan mzML and exits 1 (like PXD008320 02.raw)
        let p_stdout_empty = base_dir.join("mock_stdout_empty_exit1.sh");
        write_executable_script(
            &p_stdout_empty,
            &format!(
                "#!/bin/sh\necho '0 valid spectra in file' >&2\ncat << 'EOF'\n{closed_0scan_mzml}\nEOF\nexit 1\n"
            ),
        );
        let run0 = read_thermo_raw_streaming(&raw_path, Some(&p_stdout_empty))
            .expect("complete closed 0-scan mzML on exit 1 must be recovered");
        assert!(run0.scans.is_empty());

        // 3. Disk fallback (-o <dir>) writes complete closed mzML and exits 12
        let p_disk_12 = base_dir.join("mock_disk_exit12.sh");
        write_executable_script(
            &p_disk_12,
            &format!(
                r#"#!/bin/sh
OUT_DIR=""
while [ "$#" -gt 0 ]; do
  case "$1" in
    -s|-b) echo "unsupported" >&2; exit 2 ;;
    -o)
      if [ "$2" = "-" ]; then echo "unsupported" >&2; exit 2; fi
      OUT_DIR="$2"; shift 2 ;;
    -i|-f|-l) shift 2 ;;
    *) shift 1 ;;
  esac
done
if [ -n "$OUT_DIR" ]; then
  cat > "$OUT_DIR/Partial_Corrupt_Tail.mzML" << 'EOF'
{closed_1scan_mzml}
EOF
  echo "partial corrupt scan skipped" >&2
  exit 12
fi
exit 2
"#
            ),
        );
        let run_disk = read_thermo_raw_streaming(&raw_path, Some(&p_disk_12))
            .expect("complete closed mzML from -o fallback on exit 12 must be recovered");
        assert_eq!(run_disk.scans.len(), 1);
        assert_eq!(run_disk.scans[0].scan_number, ScanNumber(19));

        // 4. Truncated unclosed mzML on exit 1 MUST still fail (never silently accept partial XML)
        let p_trunc = base_dir.join("mock_truncated_exit1.sh");
        write_executable_script(
            &p_trunc,
            &format!(
                "#!/bin/sh\necho 'fatal crash mid-stream' >&2\ncat << 'EOF'\n{truncated_mzml}\nEOF\nexit 1\n"
            ),
        );
        let err_trunc = read_thermo_raw_streaming(&raw_path, Some(&p_trunc));
        assert!(
            matches!(err_trunc, Err(IoError::ThermoParserFailed { .. })),
            "truncated unclosed mzML with non-zero exit must still return ThermoParserFailed, got {err_trunc:?}"
        );

        let _ = std::fs::remove_dir_all(&base_dir);
    }

    #[test]
    #[cfg(unix)]
    fn thermo_raw_streaming_passes_no_peak_picking_ms1_flag_p1_and_falls_back_if_unsupported() {
        let base_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("mq_io_thermo_p1_ms1_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base_dir);
        std::fs::create_dir_all(&base_dir).expect("create target test dir");

        let raw_path = base_dir.join("Profile_MS1.raw");
        std::fs::write(&raw_path, b"MOCK_THERMO_RAW").expect("write mock raw");
        let calls_log = base_dir.join("calls.log");

        let mzml_body = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="1">
      <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=5" defaultArrayLength="1">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
        <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.0" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/><binary>AAAAAAAAf0A=</binary></binaryDataArray>
          <binaryDataArray encodedLength="12"><cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/><cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/><cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/><binary>AAAAAAAAWUA=</binary></binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;

        // 1. Modern parser requiring `-p=1` alongside `-f 1 -x -s` (keeps MS1 profile for Stock DetectPeaksSimple)
        let modern_p1 = base_dir.join("mock_trfp_require_p1.sh");
        write_executable_script(
            &modern_p1,
            &format!(
                r#"#!/bin/sh
set -eu
echo "$*" >> "{log}"
HAS_P1=0
HAS_X=0
HAS_S=0
for arg in "$@"; do
  case "$arg" in
    -p=1|--noPeakPicking=1) HAS_P1=1 ;;
    -x) HAS_X=1 ;;
    -s) HAS_S=1 ;;
  esac
done
if [ "$HAS_P1" -ne 1 ] || [ "$HAS_X" -ne 1 ] || [ "$HAS_S" -ne 1 ]; then
  exit 1
fi
cat << 'EOF'
{mzml_body}
EOF
"#,
                log = calls_log.display(),
                mzml_body = mzml_body
            ),
        );
        let run_p1 = read_thermo_raw_streaming(&raw_path, Some(&modern_p1))
            .expect("modern ThermoRawFileParser 2.0 must receive `-p=1` on first attempt");
        assert_eq!(run_p1.scans.len(), 1);
        let calls = std::fs::read_to_string(&calls_log).expect("read calls.log");
        assert_eq!(
            calls.lines().count(),
            1,
            "must succeed on first attempt with `-p=1`; got:\n{calls}"
        );

        // 2. Legacy parser rejecting `-p=1` must gracefully fall back to `-f 1 -x -s`
        let legacy_no_p1 = base_dir.join("mock_trfp_reject_p1.sh");
        write_executable_script(
            &legacy_no_p1,
            &format!(
                r#"#!/bin/sh
set -eu
HAS_S=0
for arg in "$@"; do
  case "$arg" in
    -p=1|--noPeakPicking=1) echo "unknown -p=1" >&2; exit 1 ;;
    -s) HAS_S=1 ;;
  esac
done
if [ "$HAS_S" -ne 1 ]; then exit 1; fi
cat << 'EOF'
{mzml_body}
EOF
"#,
                mzml_body = mzml_body
            ),
        );
        let run_legacy = read_thermo_raw_streaming(&raw_path, Some(&legacy_no_p1))
            .expect("legacy parser rejecting -p=1 must fall back cleanly");
        assert_eq!(run_legacy.scans.len(), 1);

        let _ = std::fs::remove_dir_all(&base_dir);
    }
}
