use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use mq_core::ScanNumber;

use crate::error::IoError;
use crate::spectrum::{FragMethod, MassAnalyzer, MsLevel, MsScan, RawRun};

/// Single MS/MS peaklist entry in MaxQuant Andromeda `.apl` format.
#[derive(Clone, Debug, PartialEq)]
pub struct AplSpectrum {
    pub header: String,
    pub raw_file: Option<String>,
    pub scan_number: u32,
    pub precursor_mz: f64,
    pub charge: u8,
    pub mzs: Vec<f64>,
    pub intensities: Vec<f32>,
}

#[derive(Default)]
struct AplBlockBuilder {
    start_line: usize,
    header: String,
    raw_file: Option<String>,
    scan_number: u32,
    precursor_mz: Option<f64>,
    charge: u8,
    mzs: Vec<f64>,
    intensities: Vec<f32>,
}

impl AplBlockBuilder {
    fn new(start_line: usize) -> Self {
        Self {
            start_line,
            ..Self::default()
        }
    }

    fn finish(mut self, end_line: usize) -> Result<AplSpectrum, IoError> {
        let precursor_mz = self.precursor_mz.ok_or_else(|| IoError::InvalidApl {
            line: end_line,
            message: format!(
                "missing 'mz=' line in peaklist starting at line {}",
                self.start_line
            ),
        })?;

        if !self.mzs.windows(2).all(|w| w[0] <= w[1]) {
            let mut pairs: Vec<(f64, f32)> = self.mzs.into_iter().zip(self.intensities).collect();
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            self.mzs = Vec::with_capacity(pairs.len());
            self.intensities = Vec::with_capacity(pairs.len());
            for (m, y) in pairs {
                self.mzs.push(m);
                self.intensities.push(y);
            }
        }

        Ok(AplSpectrum {
            header: self.header,
            raw_file: self.raw_file,
            scan_number: self.scan_number,
            precursor_mz,
            charge: self.charge,
            mzs: self.mzs,
            intensities: self.intensities,
        })
    }
}

/// Parses Andromeda `.apl` peaklists from any buffered reader.
pub fn read_apl_reader<R: BufRead>(mut reader: R) -> Result<Vec<AplSpectrum>, IoError> {
    let mut spectra = Vec::new();
    let mut current: Option<AplBlockBuilder> = None;
    let mut line_buf = String::new();
    let mut line_no = 0_usize;

    loop {
        line_buf.clear();
        let n = reader.read_line(&mut line_buf)?;
        if n == 0 {
            break;
        }
        line_no += 1;

        let trimmed = line_buf.trim_start_matches('\u{FEFF}').trim();
        if trimmed.is_empty() {
            continue;
        }

        if trimmed.eq_ignore_ascii_case("peaklist start") {
            if current.is_some() {
                return Err(IoError::InvalidApl {
                    line: line_no,
                    message: "nested 'peaklist start' before 'peaklist end'".to_string(),
                });
            }
            current = Some(AplBlockBuilder::new(line_no));
            continue;
        }

        if trimmed.eq_ignore_ascii_case("peaklist end") {
            let block = current.take().ok_or_else(|| IoError::InvalidApl {
                line: line_no,
                message: "unexpected 'peaklist end' without matching 'peaklist start'".to_string(),
            })?;
            spectra.push(block.finish(line_no)?);
            continue;
        }

        let Some(block) = current.as_mut() else {
            return Err(IoError::InvalidApl {
                line: line_no,
                message: format!("unexpected content outside peaklist block: '{trimmed}'"),
            });
        };

        if let Some((raw_key, raw_val)) = trimmed.split_once('=') {
            let key = raw_key.trim();
            let val = raw_val.trim();
            if key.eq_ignore_ascii_case("mz") {
                let mz: f64 = val.parse().map_err(|_| IoError::InvalidApl {
                    line: line_no,
                    message: format!("invalid precursor mz '{val}'"),
                })?;
                if !mz.is_finite() {
                    return Err(IoError::InvalidApl {
                        line: line_no,
                        message: format!("non-finite precursor mz '{val}'"),
                    });
                }
                block.precursor_mz = Some(mz);
            } else if key.eq_ignore_ascii_case("charge") {
                block.charge = parse_apl_charge(val);
            } else if key.eq_ignore_ascii_case("header") {
                block.header = val.to_string();
                let (raw_file, scan_num) = parse_apl_header(val);
                block.raw_file = raw_file;
                block.scan_number = scan_num;
            }
            // Ignore fragmentation= and any auxiliary key=value lines cleanly
            continue;
        }

        // Peak line: `<mz>\t<intensity>` or whitespace-separated `<mz> <intensity>`
        let mut parts = trimmed.split_whitespace();
        let mz_tok = parts.next().ok_or_else(|| IoError::InvalidApl {
            line: line_no,
            message: "missing peak m/z".to_string(),
        })?;
        let int_tok = parts.next().ok_or_else(|| IoError::InvalidApl {
            line: line_no,
            message: format!("missing peak intensity on line '{trimmed}'"),
        })?;

        let mz: f64 = mz_tok.parse().map_err(|_| IoError::InvalidApl {
            line: line_no,
            message: format!("invalid peak m/z '{mz_tok}'"),
        })?;
        let intensity: f32 = int_tok.parse().map_err(|_| IoError::InvalidApl {
            line: line_no,
            message: format!("invalid peak intensity '{int_tok}'"),
        })?;

        if !mz.is_finite() || !intensity.is_finite() {
            return Err(IoError::InvalidApl {
                line: line_no,
                message: format!("non-finite peak ({mz_tok}, {int_tok})"),
            });
        }

        if intensity >= 0.0 {
            block.mzs.push(mz);
            block.intensities.push(intensity);
        }
    }

    if let Some(unclosed) = current {
        return Err(IoError::InvalidApl {
            line: line_no,
            message: format!(
                "unclosed 'peaklist start' from line {}",
                unclosed.start_line
            ),
        });
    }

    Ok(spectra)
}

/// Parses Andromeda `.apl` peaklists from a file path.
pub fn read_apl_path(path: &Path) -> Result<Vec<AplSpectrum>, IoError> {
    let file = File::open(path).map_err(|e| IoError::io_path(path, e))?;
    read_apl_reader(BufReader::new(file))
}

/// Writes Andromeda `.apl` peaklists to any writer.
pub fn write_apl_writer<W: Write>(writer: W, spectra: &[AplSpectrum]) -> Result<(), IoError> {
    let mut out = BufWriter::new(writer);

    for (idx, spec) in spectra.iter().enumerate() {
        if spec.mzs.len() != spec.intensities.len() {
            return Err(IoError::InvalidApl {
                line: idx + 1,
                message: format!(
                    "mzs length ({}) != intensities length ({})",
                    spec.mzs.len(),
                    spec.intensities.len()
                ),
            });
        }

        writeln!(out, "peaklist start")?;
        writeln!(out, "mz={}", spec.precursor_mz)?;
        writeln!(out, "fragmentation=HCD")?;
        if spec.charge > 0 {
            writeln!(out, "charge={}+", spec.charge)?;
        } else {
            writeln!(out, "charge=0")?;
        }
        if spec.header.is_empty() {
            let rf = spec.raw_file.as_deref().unwrap_or("unknown");
            writeln!(
                out,
                "header=RawFile: {rf} Index: {} Precursor: 0",
                spec.scan_number
            )?;
        } else {
            writeln!(out, "header={}", spec.header)?;
        }

        for (&mz, &inten) in spec.mzs.iter().zip(spec.intensities.iter()) {
            writeln!(out, "{mz}\t{inten}")?;
        }
        writeln!(out, "peaklist end")?;
    }

    out.flush()?;
    Ok(())
}

/// Writes Andromeda `.apl` peaklists to a file path.
pub fn write_apl_path(path: &Path, spectra: &[AplSpectrum]) -> Result<(), IoError> {
    let file = File::create(path).map_err(|e| IoError::io_path(path, e))?;
    write_apl_writer(file, spectra).map_err(|err| match err {
        IoError::Io { path: None, source } => IoError::io_path(path, source),
        other => other,
    })
}

/// Converts parsed `.apl` MS/MS spectra into an in-memory [`RawRun`].
pub fn apl_spectra_to_raw_run(name: &str, spectra: &[AplSpectrum]) -> RawRun {
    let mut scans = Vec::with_capacity(spectra.len());
    for (idx, spec) in spectra.iter().enumerate() {
        let fallback_scan = u32::try_from(idx).unwrap_or(u32::MAX - 1).saturating_add(1);
        let scan_num = if spec.scan_number > 0 {
            spec.scan_number
        } else {
            fallback_scan
        };
        scans.push(MsScan {
            scan_number: ScanNumber(scan_num),
            ms_level: MsLevel::Ms2,
            rt_min: 0.0,
            analyzer: MassAnalyzer::Unknown,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(spec.precursor_mz),
            isolation_target_mz: None,
            precursor_charge: (spec.charge > 0).then_some(spec.charge),
            precursor_intensity: 0.0,
            isolation_window: None,
            inv_k0: None,
            mzs: spec.mzs.clone(),
            intensities: spec.intensities.clone(),
        });
    }
    RawRun {
        name: name.to_string(),
        scans,
        ms1_peak_bounds: Vec::new(),
    }
}

/// Matches Stock MaxQuant `AplParser` charge parsing:
/// accepts `"2"`, `"3+"`, `"+2"`, and maps negative/malformed strings like `"-2-"` to `0`.
fn parse_apl_charge(raw: &str) -> u8 {
    let s = raw.trim();
    if s.is_empty() || s.starts_with('-') {
        return 0;
    }
    let cleaned = s.trim_start_matches('+').trim_end_matches('+').trim();
    cleaned.parse::<u8>().unwrap_or_default()
}

/// Extracts `(raw_file, scan_number)` from MaxQuant `.apl` headers such as
/// `"RawFile: sample_01 Index: 1234 Precursor: 0"`.
fn parse_apl_header(header: &str) -> (Option<String>, u32) {
    let mut raw_file = None;
    let mut scan_number = 0_u32;

    if let Some(rf_pos) = header.find("RawFile:") {
        let after_rf = &header[rf_pos + "RawFile:".len()..];
        let rf_slice = if let Some(idx_pos) = after_rf.find("Index:") {
            &after_rf[..idx_pos]
        } else {
            after_rf
        };
        let rf_trimmed = rf_slice.trim();
        if !rf_trimmed.is_empty() {
            raw_file = Some(rf_trimmed.to_string());
        }
    }

    if let Some(idx_pos) = header.find("Index:") {
        let after_idx = &header[idx_pos + "Index:".len()..];
        if let Some(tok) = after_idx.split_whitespace().next() {
            if let Ok(num) = tok.parse::<u32>() {
                scan_number = num;
            }
        }
    }

    (raw_file, scan_number)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;

    #[test]
    fn apl_reader_handles_utf8_bom_charge_variants_malformed_negative_charge_and_headers() {
        let apl_text = concat!(
            "\u{FEFF}peaklist start\r\n",
            "mz=580.60213\r\n",
            "fragmentation=HCD\r\n",
            "charge=3+\r\n",
            "header=RawFile: sample_01 Index: 1234 Precursor: 0\r\n",
            "453.2104\t12450.5\r\n",
            "175.1190\t8900.25\r\n",
            "peaklist end\r\n",
            "\r\n",
            "peaklist start\n",
            "mz=412.2219\n",
            "charge=2\n",
            "header=RawFile: My Raw Run Index: 5678 SilInd: 0\n",
            "215.125 1500.0\n",
            "612.375 3200.5\n",
            "peaklist end\n",
            "peaklist start\n",
            "mz=710.3501\n",
            "charge=-2-\n",
            "header=RawFile: neg_sample Index: 99 Precursor: 0\n",
            "350.2\t900.0\n",
            "peaklist end\n",
        );

        let specs = read_apl_reader(Cursor::new(apl_text.as_bytes())).expect("parse apl");
        assert_eq!(specs.len(), 3);

        assert_eq!(
            specs[0].header,
            "RawFile: sample_01 Index: 1234 Precursor: 0"
        );
        assert_eq!(specs[0].raw_file.as_deref(), Some("sample_01"));
        assert_eq!(specs[0].scan_number, 1234);
        assert!((specs[0].precursor_mz - 580.60213).abs() < 1e-12);
        assert_eq!(specs[0].charge, 3);
        // Sorted ascending by m/z
        assert_eq!(specs[0].mzs, vec![175.1190, 453.2104]);
        assert_eq!(specs[0].intensities, vec![8900.25_f32, 12450.5]);

        assert_eq!(specs[1].raw_file.as_deref(), Some("My Raw Run"));
        assert_eq!(specs[1].scan_number, 5678);
        assert_eq!(specs[1].charge, 2);
        assert_eq!(specs[1].mzs, vec![215.125, 612.375]);

        // Malformed negative charge "-2-" -> 0
        assert_eq!(specs[2].raw_file.as_deref(), Some("neg_sample"));
        assert_eq!(specs[2].scan_number, 99);
        assert_eq!(specs[2].charge, 0);
    }

    #[test]
    fn apl_writer_and_reader_roundtrip_exact_spectra_on_disk() {
        let original = vec![
            AplSpectrum {
                header: "RawFile: sampleA Index: 101 Precursor: 0".to_string(),
                raw_file: Some("sampleA".to_string()),
                scan_number: 101,
                precursor_mz: 580.602134,
                charge: 3,
                mzs: vec![126.127726, 245.1132, 512.2891],
                intensities: vec![45120.5, 8120.25, 19340.0],
            },
            AplSpectrum {
                header: "RawFile: sampleA Index: 105 Precursor: 0".to_string(),
                raw_file: Some("sampleA".to_string()),
                scan_number: 105,
                precursor_mz: 622.3109,
                charge: 0,
                mzs: vec![175.1190, 388.2074],
                intensities: vec![3100.0, 7425.75],
            },
        ];

        let tmp_path =
            std::env::temp_dir().join(format!("mq_io_roundtrip_{}.apl", std::process::id()));
        write_apl_path(&tmp_path, &original).expect("write apl");
        let recovered = read_apl_path(&tmp_path).expect("read apl");
        let _ = std::fs::remove_file(&tmp_path);

        assert_eq!(recovered, original);
    }

    #[test]
    fn apl_reader_reports_line_accurate_errors_on_malformed_inputs() {
        assert!(matches!(
            read_apl_reader(Cursor::new(b"peaklist start\nmz=500.0\n")),
            Err(IoError::InvalidApl { line: 2, .. })
        ));
        assert!(matches!(
            read_apl_reader(Cursor::new(b"peaklist end\n")),
            Err(IoError::InvalidApl { line: 1, .. })
        ));
        assert!(matches!(
            read_apl_reader(Cursor::new(
                b"peaklist start\ncharge=2+\n100.0 50.0\npeaklist end\n"
            )),
            Err(IoError::InvalidApl { line: 4, .. })
        ));
        assert!(matches!(
            read_apl_reader(Cursor::new(
                b"peaklist start\nmz=500.0\n100.0 not_a_float\npeaklist end\n"
            )),
            Err(IoError::InvalidApl { line: 3, .. })
        ));
    }
}
