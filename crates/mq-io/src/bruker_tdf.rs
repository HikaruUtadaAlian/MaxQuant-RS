use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;

use mq_core::ScanNumber;
use rusqlite::{Connection, OpenFlags};
use ruzstd::decoding::StreamingDecoder;

use crate::error::IoError;
use crate::spectrum::{FragMethod, MassAnalyzer, MsLevel, MsScan, RawRun};

#[derive(Clone, Debug)]
enum TofCalibrator {
    Linear {
        mz_lower: f64,
        mz_upper: f64,
        tof_max_index: f64,
    },
    Polynomial {
        timebase: f64,
        delay: f64,
        t0: f64,
        c0: f64,
        c1: f64,
        c2: f64,
    },
}

impl TofCalibrator {
    fn from_sqlite(conn: &Connection, meta: &HashMap<String, String>) -> Result<Self, IoError> {
        // 1. Explicit GlobalMetadata polynomial parameters (C0, C1, optional T0/C2/DigitizerTimebase/DigitizerDelay)
        if let (Some(c0), Some(c1)) = (parse_meta_f64(meta, "C0"), parse_meta_f64(meta, "C1")) {
            let timebase = parse_meta_f64(meta, "DigitizerTimebase").unwrap_or(1.0);
            let delay = parse_meta_f64(meta, "DigitizerDelay").unwrap_or(0.0);
            let t0 = parse_meta_f64(meta, "T0").unwrap_or(0.0);
            let c2 = parse_meta_f64(meta, "C2").unwrap_or(0.0);
            return Ok(Self::Polynomial {
                timebase,
                delay,
                t0,
                c0,
                c1,
                c2,
            });
        }

        // 2. Vendor MzCalibration table if present
        if table_exists(conn, "MzCalibration")? {
            let cols = table_columns(conn, "MzCalibration")?;
            if cols.contains("digitizertimebase")
                && cols.contains("digitizerdelay")
                && cols.contains("t0")
                && cols.contains("c0")
                && cols.contains("c1")
            {
                let mut stmt = conn.prepare(
                    "SELECT DigitizerTimebase, DigitizerDelay, T0, C0, C1 FROM MzCalibration ORDER BY Id ASC LIMIT 1",
                )?;
                let mut rows = stmt.query([])?;
                if let Some(row) = rows.next()? {
                    let timebase: f64 = row.get(0)?;
                    let delay: f64 = row.get(1)?;
                    let t0: f64 = row.get(2)?;
                    let c0: f64 = row.get(3)?;
                    let c1: f64 = row.get(4)?;
                    return Ok(Self::Polynomial {
                        timebase,
                        delay,
                        t0,
                        c0,
                        c1,
                        c2: 0.0,
                    });
                }
            }
        }

        // 3. Linear TOF range calibration from GlobalMetadata
        let mz_lower = parse_meta_f64(meta, "MzAcqRangeLower").unwrap_or(100.0);
        let mz_upper = parse_meta_f64(meta, "MzAcqRangeUpper").unwrap_or(1700.0);
        let tof_max_index = parse_meta_f64(meta, "TofMaxIndex")
            .filter(|&v| v > 0.0)
            .unwrap_or(400_000.0);

        Ok(Self::Linear {
            mz_lower,
            mz_upper,
            tof_max_index,
        })
    }

    #[inline]
    fn tof_to_mz(&self, tof_index: u32) -> f64 {
        match *self {
            Self::Linear {
                mz_lower,
                mz_upper,
                tof_max_index,
            } => mz_lower + (f64::from(tof_index) / tof_max_index) * (mz_upper - mz_lower),
            Self::Polynomial {
                timebase,
                delay,
                t0,
                c0,
                c1,
                c2,
            } => {
                let t = timebase * f64::from(tof_index) + delay - t0;
                let sqrt_mz = if c1.abs() > 10.0 {
                    // Bruker MzCalibration ModelType 1 (C1 in ns / sqrt(Da))
                    c0 + t / c1
                } else {
                    c0 + c1 * t + c2 * t * t
                };
                sqrt_mz * sqrt_mz
            }
        }
    }
}

#[derive(Copy, Clone, Debug)]
struct MobilityCalibrator {
    k0_lower: f64,
    k0_upper: f64,
}

impl MobilityCalibrator {
    fn from_meta(meta: &HashMap<String, String>) -> Option<Self> {
        let lo = parse_meta_f64(meta, "OneOverK0AcqRangeLower")?;
        let hi = parse_meta_f64(meta, "OneOverK0AcqRangeUpper")?;
        Some(Self {
            k0_lower: lo,
            k0_upper: hi,
        })
    }

    #[inline]
    fn scan_to_inv_k0(&self, scan_pos: f64, num_scans: u32) -> f64 {
        if num_scans == 0 {
            return 0.5 * (self.k0_lower + self.k0_upper);
        }
        let frac = (scan_pos / f64::from(num_scans)).clamp(0.0, 1.0);
        // TIMS elutes high-mobility-cross-section (high 1/K0) ions first at scan 0
        self.k0_upper - frac * (self.k0_upper - self.k0_lower)
    }
}

#[derive(Clone, Debug)]
struct FrameRow {
    id: i64,
    time_sec: f64,
    msms_type: i64,
    num_scans: u32,
    tims_id: i64,
}

#[derive(Clone, Debug)]
struct PrecursorInfo {
    mz: Option<f64>,
    charge: Option<u8>,
    intensity: f64,
    scan_number_apex: Option<f64>,
    explicit_inv_k0: Option<f64>,
}

#[derive(Clone, Debug)]
struct PasefSubFrame {
    scan_begin: u32,
    scan_end: u32,
    isolation_window: Option<(f64, f64)>,
    precursor_id: i64,
}

/// Per-mobility-scan decoded peaks `(mz, intensity)` inside a single Bruker TDF frame.
type FrameScans = Vec<Vec<(f64, f32)>>;

/// Reads a Bruker `timsTOF` `.d` directory (`analysis.tdf` SQLite + `analysis.tdf_bin` zstd frames
/// or pre-extracted `PeakList` table) into a centroided [`RawRun`].
pub fn read_bruker_tdf_dir(d_dir: &Path) -> Result<RawRun, IoError> {
    let tdf_path = d_dir.join("analysis.tdf");
    if !tdf_path.is_file() {
        return Err(IoError::InvalidBrukerTdf(format!(
            "missing analysis.tdf inside '{}'",
            d_dir.display()
        )));
    }

    let conn = Connection::open_with_flags(
        &tdf_path,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NO_MUTEX,
    )
    .map_err(|e| IoError::sqlite_path(&tdf_path, e))?;

    let meta = load_global_metadata(&conn)?;
    let tof_cal = TofCalibrator::from_sqlite(&conn, &meta)?;
    let mob_cal = MobilityCalibrator::from_meta(&meta);

    let frames = load_frames(&conn)?;
    let precursors = load_precursors(&conn)?;
    let pasef_by_frame = load_pasef_info(&conn)?;

    let tdf_bin_path = d_dir.join("analysis.tdf_bin");
    let mut tdf_bin_file = if tdf_bin_path.is_file() {
        Some(File::open(&tdf_bin_path).map_err(|e| IoError::io_path(&tdf_bin_path, e))?)
    } else {
        None
    };

    let sql_peaks_by_frame = if tdf_bin_file.is_none() && table_exists(&conn, "PeakList")? {
        load_sqlite_peaklist(&conn, &tof_cal)?
    } else {
        HashMap::new()
    };

    if tdf_bin_file.is_none() && sql_peaks_by_frame.is_empty() && !frames.is_empty() {
        return Err(IoError::InvalidBrukerTdf(format!(
            "neither analysis.tdf_bin nor PeakList table found in '{}'",
            d_dir.display()
        )));
    }

    let mut scans_out = Vec::new();
    let mut next_scan_num = 1_u32;
    let mut compressed_buf = Vec::new();
    let mut decompressed_buf = Vec::new();

    for frame in &frames {
        let rt_min = frame.time_sec / 60.0;
        let frame_scans: FrameScans = if let Some(bin_file) = tdf_bin_file.as_mut() {
            decode_tdf_bin_frame(
                bin_file,
                frame,
                &tof_cal,
                &mut compressed_buf,
                &mut decompressed_buf,
            )?
        } else {
            sql_peaks_by_frame
                .get(&frame.id)
                .cloned()
                .unwrap_or_else(|| vec![Vec::new(); frame.num_scans.max(1) as usize])
        };

        match frame.msms_type {
            0 => {
                // MS1 frame: collate across all mobility scans [0..num_scans)
                let (mzs, intensities) = collate_scan_range(&frame_scans, 0, frame_scans.len());
                scans_out.push(MsScan {
                    scan_number: ScanNumber(next_scan_num),
                    ms_level: MsLevel::Ms1,
                    rt_min,
                    analyzer: MassAnalyzer::Tof,
                    frag: FragMethod::Unknown,
                    is_centroided: true,
                    precursor_mz: None,
                    isolation_target_mz: None,
                    precursor_charge: None,
                    precursor_intensity: 0.0,
                    isolation_window: None,
                    inv_k0: None,
                    mzs,
                    intensities,
                });
                next_scan_num = next_scan_num.saturating_add(1);
            }
            8 => {
                // DDA-PASEF MS2 frame: slice each [ScanNumBegin, ScanNumEnd) sub-frame
                if let Some(sub_frames) = pasef_by_frame.get(&frame.id) {
                    for sub in sub_frames {
                        let begin = (sub.scan_begin as usize).min(frame_scans.len());
                        let end = if sub.scan_end == sub.scan_begin {
                            (begin + 1).min(frame_scans.len())
                        } else {
                            (sub.scan_end as usize).min(frame_scans.len())
                        };
                        let (mzs, intensities) = collate_scan_range(&frame_scans, begin, end);

                        let prec = precursors.get(&sub.precursor_id);
                        let precursor_mz = prec
                            .and_then(|p| p.mz)
                            .or_else(|| sub.isolation_window.map(|(lo, hi)| 0.5 * (lo + hi)));
                        let precursor_charge = prec.and_then(|p| p.charge);
                        let precursor_intensity = prec.map_or(0.0, |p| p.intensity);

                        let inv_k0 = prec.and_then(|p| p.explicit_inv_k0).or_else(|| {
                            mob_cal.map(|cal| {
                                let apex =
                                    prec.and_then(|p| p.scan_number_apex).unwrap_or_else(|| {
                                        0.5 * f64::from(sub.scan_begin + sub.scan_end)
                                    });
                                cal.scan_to_inv_k0(apex, frame.num_scans)
                            })
                        });

                        scans_out.push(MsScan {
                            scan_number: ScanNumber(next_scan_num),
                            ms_level: MsLevel::Ms2,
                            rt_min,
                            analyzer: MassAnalyzer::Tof,
                            frag: FragMethod::Cid,
                            is_centroided: true,
                            precursor_mz,
                            isolation_target_mz: None,
                            precursor_charge,
                            precursor_intensity,
                            isolation_window: sub.isolation_window,
                            inv_k0,
                            mzs,
                            intensities,
                        });
                        next_scan_num = next_scan_num.saturating_add(1);
                    }
                }
            }
            2 | 9 => {
                // Standard MS/MS or DIA-PASEF MS2 frame
                let (mzs, intensities) = collate_scan_range(&frame_scans, 0, frame_scans.len());
                scans_out.push(MsScan {
                    scan_number: ScanNumber(next_scan_num),
                    ms_level: MsLevel::Ms2,
                    rt_min,
                    analyzer: MassAnalyzer::Tof,
                    frag: FragMethod::Cid,
                    is_centroided: true,
                    precursor_mz: None,
                    isolation_target_mz: None,
                    precursor_charge: None,
                    precursor_intensity: 0.0,
                    isolation_window: None,
                    inv_k0: None,
                    mzs,
                    intensities,
                });
                next_scan_num = next_scan_num.saturating_add(1);
            }
            _ => {}
        }
    }

    let run_name = d_dir
        .file_stem()
        .and_then(|s| s.to_str())
        .unwrap_or("bruker_run")
        .to_string();

    Ok(RawRun {
        name: run_name,
        scans: scans_out,
        ms1_peak_bounds: Vec::new(),
    })
}

fn decode_tdf_bin_frame(
    file: &mut File,
    frame: &FrameRow,
    tof_cal: &TofCalibrator,
    compressed_buf: &mut Vec<u8>,
    decompressed_buf: &mut Vec<u8>,
) -> Result<FrameScans, IoError> {
    let offset = u64::try_from(frame.tims_id).map_err(|_| {
        IoError::InvalidBrukerTdf(format!(
            "negative TimsId {} in frame {}",
            frame.tims_id, frame.id
        ))
    })?;
    file.seek(SeekFrom::Start(offset))?;

    let mut header = [0_u8; 8];
    file.read_exact(&mut header)?;
    let total_bytes = u32::from_le_bytes([header[0], header[1], header[2], header[3]]) as usize;
    let pkt_num_scans = u32::from_le_bytes([header[4], header[5], header[6], header[7]]) as usize;

    if total_bytes < 8 {
        return Err(IoError::InvalidBrukerTdf(format!(
            "frame {} packet length {total_bytes} < 8",
            frame.id
        )));
    }
    let payload_len = total_bytes - 8;
    if payload_len == 0 {
        return Ok(vec![
            Vec::new();
            pkt_num_scans.max(frame.num_scans as usize)
        ]);
    }

    compressed_buf.resize(payload_len, 0);
    file.read_exact(compressed_buf)?;

    decompressed_buf.clear();
    let mut decoder = StreamingDecoder::new(compressed_buf.as_slice())
        .map_err(|e| IoError::Zstd(e.to_string()))?;
    decoder
        .read_to_end(decompressed_buf)
        .map_err(|e| IoError::Zstd(e.to_string()))?;

    if !decompressed_buf.len().is_multiple_of(4) {
        return Err(IoError::InvalidBrukerTdf(format!(
            "frame {} decompressed byte length {} not divisible by 4",
            frame.id,
            decompressed_buf.len()
        )));
    }

    let num_words = decompressed_buf.len() / 4;
    let n_scans = if pkt_num_scans > 0 {
        pkt_num_scans
    } else {
        frame.num_scans as usize
    };
    if num_words < n_scans || !(num_words - n_scans).is_multiple_of(2) {
        return Err(IoError::InvalidBrukerTdf(format!(
            "frame {} invalid word count {num_words} for {n_scans} scans",
            frame.id
        )));
    }
    let total_peaks = (num_words - n_scans) / 2;

    let (words, scan_counts) = decode_words_and_scan_counts(decompressed_buf, n_scans, total_peaks)
        .ok_or_else(|| {
            IoError::InvalidBrukerTdf(format!(
                "frame {} scan peak counts do not match total peaks {total_peaks}",
                frame.id
            ))
        })?;

    let deltas = &words[n_scans..n_scans + total_peaks];
    let intensities = &words[n_scans + total_peaks..n_scans + 2 * total_peaks];

    let mut scans = Vec::with_capacity(n_scans);
    let mut peak_cursor = 0_usize;
    for &count in &scan_counts {
        let mut scan_peaks = Vec::with_capacity(count);
        let mut tof_acc = 0_u32;
        for j in 0..count {
            tof_acc = tof_acc.wrapping_add(deltas[peak_cursor + j]);
            let inten_u32 = intensities[peak_cursor + j];
            if inten_u32 > 0 {
                scan_peaks.push((tof_cal.tof_to_mz(tof_acc), inten_u32 as f32));
            }
        }
        peak_cursor += count;
        scans.push(scan_peaks);
    }

    Ok(scans)
}

fn decode_words_and_scan_counts(
    decompressed: &[u8],
    n_scans: usize,
    total_peaks: usize,
) -> Option<(Vec<u32>, Vec<usize>)> {
    let m = decompressed.len() / 4;

    // Candidate 1: direct little-endian u32 words
    let mut direct = Vec::with_capacity(m);
    for chunk in decompressed.chunks_exact(4) {
        direct.push(u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
    }
    if let Some(counts) = try_extract_scan_counts(&direct[..n_scans], total_peaks) {
        return Some((direct, counts));
    }

    // Candidate 2: Bruker firmware CompressionType 2 byte-transposed u32 words
    let mut unshuffled = Vec::with_capacity(m);
    for i in 0..m {
        unshuffled.push(u32::from_le_bytes([
            decompressed[i],
            decompressed[m + i],
            decompressed[2 * m + i],
            decompressed[3 * m + i],
        ]));
    }
    let counts = try_extract_scan_counts(&unshuffled[..n_scans], total_peaks)?;
    Some((unshuffled, counts))
}

fn try_extract_scan_counts(header_words: &[u32], total_peaks: usize) -> Option<Vec<usize>> {
    let n = header_words.len();
    if n == 0 {
        return (total_peaks == 0).then(Vec::new);
    }

    // Direct counts: sum(header_words[0..n]) == total_peaks
    let direct_sum: usize = header_words.iter().map(|&w| w as usize).sum();
    if direct_sum == total_peaks {
        return Some(header_words.iter().map(|&w| w as usize).collect());
    }

    // Bruker firmware convention: header_words[1..n] = 2 * count[1..n], count[0] = remainder
    if header_words[1..].iter().all(|&w| w.is_multiple_of(2)) {
        let tail_sum: usize = header_words[1..].iter().map(|&w| (w as usize) / 2).sum();
        if tail_sum <= total_peaks
            && (header_words[0] as usize == total_peaks
                || header_words[0] as usize == total_peaks * 2)
        {
            let mut counts = Vec::with_capacity(n);
            counts.push(total_peaks - tail_sum);
            counts.extend(header_words[1..].iter().map(|&w| (w as usize) / 2));
            return Some(counts);
        }
    }

    None
}

fn collate_scan_range(
    frame_scans: &[Vec<(f64, f32)>],
    begin: usize,
    end: usize,
) -> (Vec<f64>, Vec<f32>) {
    if begin >= end || begin >= frame_scans.len() {
        return (Vec::new(), Vec::new());
    }
    let clamped_end = end.min(frame_scans.len());
    let total_cap: usize = frame_scans[begin..clamped_end].iter().map(Vec::len).sum();
    if total_cap == 0 {
        return (Vec::new(), Vec::new());
    }

    let mut all_peaks = Vec::with_capacity(total_cap);
    for scan in &frame_scans[begin..clamped_end] {
        for &(mz, inten) in scan {
            if inten > 0.0 && mz.is_finite() && inten.is_finite() {
                all_peaks.push((mz, inten));
            }
        }
    }
    if all_peaks.is_empty() {
        return (Vec::new(), Vec::new());
    }

    all_peaks.sort_by(|a, b| a.0.total_cmp(&b.0));

    // Merge identical m/z values (same TOF index across adjacent mobility scans)
    let mut mzs: Vec<f64> = Vec::with_capacity(all_peaks.len());
    let mut ints: Vec<f32> = Vec::with_capacity(all_peaks.len());
    for (mz, inten) in all_peaks {
        if let Some(&last_mz) = mzs.last() {
            if (mz - last_mz).abs() <= 1e-12 {
                if let Some(last_int) = ints.last_mut() {
                    *last_int += inten;
                }
                continue;
            }
        }
        mzs.push(mz);
        ints.push(inten);
    }

    (mzs, ints)
}

fn table_exists(conn: &Connection, table_name: &str) -> Result<bool, IoError> {
    let mut stmt =
        conn.prepare("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?1 LIMIT 1")?;
    let mut rows = stmt.query([table_name])?;
    Ok(rows.next()?.is_some())
}

fn table_columns(conn: &Connection, table_name: &str) -> Result<HashSet<String>, IoError> {
    let pragma = format!("PRAGMA table_info({table_name})");
    let mut stmt = conn.prepare(&pragma)?;
    let mut rows = stmt.query([])?;
    let mut cols = HashSet::new();
    while let Some(row) = rows.next()? {
        let name: String = row.get(1)?;
        cols.insert(name.to_ascii_lowercase());
    }
    Ok(cols)
}

fn load_global_metadata(conn: &Connection) -> Result<HashMap<String, String>, IoError> {
    let mut map = HashMap::new();
    if !table_exists(conn, "GlobalMetadata")? {
        return Ok(map);
    }
    let mut stmt = conn.prepare("SELECT Key, Value FROM GlobalMetadata")?;
    let mut rows = stmt.query([])?;
    while let Some(row) = rows.next()? {
        let key: Option<String> = row.get(0)?;
        let val: Option<String> = row.get(1)?;
        if let (Some(k), Some(v)) = (key, val) {
            map.insert(k, v);
        }
    }
    Ok(map)
}

fn parse_meta_f64(meta: &HashMap<String, String>, key: &str) -> Option<f64> {
    meta.get(key)?.trim().parse::<f64>().ok()
}

fn load_frames(conn: &Connection) -> Result<Vec<FrameRow>, IoError> {
    if !table_exists(conn, "Frames")? {
        return Err(IoError::InvalidBrukerTdf(
            "missing required 'Frames' table in analysis.tdf".to_string(),
        ));
    }
    let cols = table_columns(conn, "Frames")?;
    let tims_col = if cols.contains("timsid") {
        "COALESCE(TimsId, 0)"
    } else {
        "0"
    };
    let num_scans_col = if cols.contains("numscans") {
        "COALESCE(NumScans, 1)"
    } else {
        "1"
    };
    let sql = format!(
        "SELECT Id, Time, COALESCE(MsMsType, 0), {num_scans_col}, {tims_col} FROM Frames ORDER BY Id ASC"
    );
    let mut stmt = conn.prepare(&sql)?;
    let mut rows = stmt.query([])?;
    let mut out = Vec::new();
    while let Some(row) = rows.next()? {
        let id: i64 = row.get(0)?;
        let time_sec: f64 = row.get(1)?;
        let msms_type: i64 = row.get(2)?;
        let num_scans_i64: i64 = row.get(3)?;
        let tims_id: i64 = row.get(4)?;
        out.push(FrameRow {
            id,
            time_sec,
            msms_type,
            num_scans: u32::try_from(num_scans_i64.max(0)).unwrap_or(0),
            tims_id,
        });
    }
    Ok(out)
}

fn load_precursors(conn: &Connection) -> Result<HashMap<i64, PrecursorInfo>, IoError> {
    let mut map = HashMap::new();
    if !table_exists(conn, "Precursors")? {
        return Ok(map);
    }
    let cols = table_columns(conn, "Precursors")?;
    let mono_expr = if cols.contains("monoisotopicmz") {
        "MonoisotopicMz"
    } else {
        "NULL"
    };
    let largest_expr = if cols.contains("largestpeakmz") {
        "LargestPeakMz"
    } else {
        "NULL"
    };
    let avg_expr = if cols.contains("averagemz") {
        "AverageMz"
    } else {
        "NULL"
    };
    let charge_expr = if cols.contains("charge") {
        "Charge"
    } else {
        "NULL"
    };
    let inten_expr = if cols.contains("intensity") {
        "COALESCE(Intensity, 0.0)"
    } else {
        "0.0"
    };
    let scannum_expr = if cols.contains("scannumber") {
        "ScanNumber"
    } else {
        "NULL"
    };
    let k0_expr = if cols.contains("oneoverk0") {
        "OneOverK0"
    } else {
        "NULL"
    };

    let sql = format!(
        "SELECT Id, {mono_expr}, {largest_expr}, {avg_expr}, {charge_expr}, {inten_expr}, {scannum_expr}, {k0_expr} FROM Precursors"
    );
    let mut stmt = conn.prepare(&sql)?;
    let mut rows = stmt.query([])?;
    while let Some(row) = rows.next()? {
        let id: i64 = row.get(0)?;
        let mono_mz: Option<f64> = row.get(1)?;
        let largest_mz: Option<f64> = row.get(2)?;
        let avg_mz: Option<f64> = row.get(3)?;
        let charge_i64: Option<i64> = row.get(4)?;
        let intensity: f64 = row.get(5)?;
        let scan_number_apex: Option<f64> = row.get(6)?;
        let explicit_inv_k0: Option<f64> = row.get(7)?;

        let mz = mono_mz
            .filter(|&m| m > 0.0 && m.is_finite())
            .or_else(|| largest_mz.filter(|&m| m > 0.0 && m.is_finite()))
            .or_else(|| avg_mz.filter(|&m| m > 0.0 && m.is_finite()));
        let charge = charge_i64
            .and_then(|z| u8::try_from(z).ok())
            .filter(|&z| z > 0);

        map.insert(
            id,
            PrecursorInfo {
                mz,
                charge,
                intensity: if intensity.is_finite() && intensity >= 0.0 {
                    intensity
                } else {
                    0.0
                },
                scan_number_apex,
                explicit_inv_k0,
            },
        );
    }
    Ok(map)
}

fn load_pasef_info(conn: &Connection) -> Result<HashMap<i64, Vec<PasefSubFrame>>, IoError> {
    let mut map: HashMap<i64, Vec<PasefSubFrame>> = HashMap::new();
    if !table_exists(conn, "PasefFrameMsMsInfo")? {
        return Ok(map);
    }
    let cols = table_columns(conn, "PasefFrameMsMsInfo")?;
    let iso_mz_expr = if cols.contains("isolationmz") {
        "IsolationMz"
    } else {
        "NULL"
    };
    let iso_w_expr = if cols.contains("isolationwidth") {
        "IsolationWidth"
    } else {
        "NULL"
    };

    let sql = format!(
        "SELECT Frame, ScanNumBegin, ScanNumEnd, {iso_mz_expr}, {iso_w_expr}, Precursor \
         FROM PasefFrameMsMsInfo ORDER BY Frame ASC, ScanNumBegin ASC"
    );
    let mut stmt = conn.prepare(&sql)?;
    let mut rows = stmt.query([])?;
    while let Some(row) = rows.next()? {
        let frame_id: i64 = row.get(0)?;
        let begin_i64: i64 = row.get(1)?;
        let end_i64: i64 = row.get(2)?;
        let iso_mz: Option<f64> = row.get(3)?;
        let iso_width: Option<f64> = row.get(4)?;
        let precursor_id: i64 = row.get(5)?;

        let isolation_window = match (iso_mz, iso_width) {
            (Some(c), Some(w)) if c > 0.0 && w > 0.0 => Some((c - 0.5 * w, c + 0.5 * w)),
            _ => None,
        };

        map.entry(frame_id).or_default().push(PasefSubFrame {
            scan_begin: u32::try_from(begin_i64.max(0)).unwrap_or(0),
            scan_end: u32::try_from(end_i64.max(0)).unwrap_or(0),
            isolation_window,
            precursor_id,
        });
    }
    Ok(map)
}

fn load_sqlite_peaklist(
    conn: &Connection,
    tof_cal: &TofCalibrator,
) -> Result<HashMap<i64, FrameScans>, IoError> {
    let cols = table_columns(conn, "PeakList")?;
    let scan_expr = if cols.contains("scan") {
        "COALESCE(Scan, 0)"
    } else if cols.contains("scannum") {
        "COALESCE(ScanNum, 0)"
    } else {
        "0"
    };
    let has_mz = cols.contains("mz");
    let has_tof = cols.contains("tofindex");
    if !has_mz && !has_tof {
        return Err(IoError::InvalidBrukerTdf(
            "PeakList table requires either 'Mz' or 'TofIndex' column".to_string(),
        ));
    }

    let mut by_frame: HashMap<i64, FrameScans> = HashMap::new();
    if has_mz {
        let sql =
            format!("SELECT Frame, {scan_expr}, Mz, Intensity FROM PeakList ORDER BY Frame ASC");
        let mut stmt = conn.prepare(&sql)?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let frame_id: i64 = row.get(0)?;
            let scan_idx = usize::try_from(row.get::<_, i64>(1)?.max(0)).unwrap_or(0);
            let mz: f64 = row.get(2)?;
            let intensity: f64 = row.get(3)?;
            let scans = by_frame.entry(frame_id).or_default();
            if scans.len() <= scan_idx {
                scans.resize_with(scan_idx + 1, Vec::new);
            }
            scans[scan_idx].push((mz, intensity as f32));
        }
    } else {
        let sql = format!(
            "SELECT Frame, {scan_expr}, TofIndex, Intensity FROM PeakList ORDER BY Frame ASC"
        );
        let mut stmt = conn.prepare(&sql)?;
        let mut rows = stmt.query([])?;
        while let Some(row) = rows.next()? {
            let frame_id: i64 = row.get(0)?;
            let scan_idx = usize::try_from(row.get::<_, i64>(1)?.max(0)).unwrap_or(0);
            let tof_idx = u32::try_from(row.get::<_, i64>(2)?.max(0)).unwrap_or(0);
            let intensity: f64 = row.get(3)?;
            let scans = by_frame.entry(frame_id).or_default();
            if scans.len() <= scan_idx {
                scans.resize_with(scan_idx + 1, Vec::new);
            }
            scans[scan_idx].push((tof_cal.tof_to_mz(tof_idx), intensity as f32));
        }
    }

    Ok(by_frame)
}

#[cfg(test)]
mod tests {
    use rusqlite::Connection;
    use ruzstd::encoding::{compress_to_vec, CompressionLevel};

    use super::*;
    use crate::spectrum::{FragMethod, MassAnalyzer, MsLevel};

    /// Encodes a Bruker TDF frame packet `[total_bytes: u32, num_scans: u32, zstd_frame...]`
    /// from per-scan `(tof_index, intensity)` lists.
    fn encode_tdf_bin_frame(scans: &[Vec<(u32, u32)>], byte_shuffle_type2: bool) -> Vec<u8> {
        let num_scans = scans.len();
        let total_peaks: usize = scans.iter().map(Vec::len).sum();
        let mut words = Vec::with_capacity(num_scans + 2 * total_peaks);

        if byte_shuffle_type2 {
            // Bruker firmware CompressionType 2 convention:
            // words[0] = total_peaks as u32, words[1..N] = 2 * scan_peak_count
            words.push(total_peaks as u32);
            for s in scans.iter().skip(1) {
                words.push((s.len() * 2) as u32);
            }
        } else {
            for s in scans {
                words.push(s.len() as u32);
            }
        }

        // Cumulative TOF index deltas within each scan
        for s in scans {
            let mut prev = 0_u32;
            for &(tof_idx, _) in s {
                words.push(tof_idx - prev);
                prev = tof_idx;
            }
        }

        // De-interleaved u32 intensities
        for s in scans {
            for &(_, inten) in s {
                words.push(inten);
            }
        }

        let raw_bytes: Vec<u8> = if byte_shuffle_type2 {
            let m = words.len();
            let mut shuffled = vec![0_u8; m * 4];
            for (i, &w) in words.iter().enumerate() {
                let le = w.to_le_bytes();
                shuffled[i] = le[0];
                shuffled[m + i] = le[1];
                shuffled[2 * m + i] = le[2];
                shuffled[3 * m + i] = le[3];
            }
            shuffled
        } else {
            let mut out = Vec::with_capacity(words.len() * 4);
            for w in words {
                out.extend_from_slice(&w.to_le_bytes());
            }
            out
        };

        // Genuine Zstandard compression via ruzstd::encoding!
        let zstd_payload = compress_to_vec(raw_bytes.as_slice(), CompressionLevel::Fastest);
        let total_len = (8 + zstd_payload.len()) as u32;

        let mut packet = Vec::with_capacity(total_len as usize);
        packet.extend_from_slice(&total_len.to_le_bytes());
        packet.extend_from_slice(&(num_scans as u32).to_le_bytes());
        packet.extend_from_slice(&zstd_payload);
        packet
    }

    #[test]
    fn bruker_tdf_reader_decodes_sqlite_and_zstd_tdf_bin_ms1_and_dda_pasef_ms2() {
        let d_dir = std::env::temp_dir().join(format!("mq_io_timstof_{}.d", std::process::id()));
        let _ = std::fs::remove_dir_all(&d_dir);
        std::fs::create_dir_all(&d_dir).expect("create .d dir");

        // Build analysis.tdf_bin with 2 zstd-compressed frames:
        // Frame 1 (MS1, 3 mobility scans, linear TOF [100.0 .. 1700.0] over TofMaxIndex = 160_000 -> 0.01 Da/idx)
        // tof_idx 40_000 -> 500.0 Da (present in scan 0 and scan 1, intensities summed: 1000 + 2500 = 3500)
        // tof_idx 65_000 -> 750.0 Da (scan 2, intensity 1200)
        let f1_packet = encode_tdf_bin_frame(
            &[
                vec![(40_000, 1000)],
                vec![(40_000, 2500)],
                vec![(65_000, 1200)],
            ],
            false,
        );

        // Frame 2 (DDA-PASEF MS2, 4 mobility scans, byte-shuffled Bruker Type 2 zstd packet!):
        // PASEF sub-frame 1: scans [0, 2) -> precursor 1 (tof 7_512 -> 175.12 Da, tof 35_321 -> 453.21 Da)
        // PASEF sub-frame 2: scans [2, 4) -> precursor 2 (tof 11_513 -> 215.13 Da, tof 51_238 -> 612.38 Da)
        let f2_offset = f1_packet.len() as i64;
        let f2_packet = encode_tdf_bin_frame(
            &[
                vec![(7_512, 4000)],
                vec![(7_512, 1000), (35_321, 9200)],
                vec![(11_513, 3100)],
                vec![(51_238, 6400)],
            ],
            true,
        );

        let mut bin_bytes = Vec::new();
        bin_bytes.extend_from_slice(&f1_packet);
        bin_bytes.extend_from_slice(&f2_packet);
        std::fs::write(d_dir.join("analysis.tdf_bin"), &bin_bytes).expect("write tdf_bin");

        // Create analysis.tdf SQLite database
        {
            let conn = Connection::open(d_dir.join("analysis.tdf")).expect("open sqlite");
            conn.execute_batch(
                "
                CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);
                INSERT INTO GlobalMetadata VALUES ('MzAcqRangeLower', '100.0');
                INSERT INTO GlobalMetadata VALUES ('MzAcqRangeUpper', '1700.0');
                INSERT INTO GlobalMetadata VALUES ('TofMaxIndex', '160000');
                INSERT INTO GlobalMetadata VALUES ('OneOverK0AcqRangeLower', '0.60');
                INSERT INTO GlobalMetadata VALUES ('OneOverK0AcqRangeUpper', '1.60');
                INSERT INTO GlobalMetadata VALUES ('TimsCompressionType', '2');

                CREATE TABLE Frames (
                    Id INTEGER PRIMARY KEY,
                    Time REAL,
                    MsMsType INTEGER,
                    NumScans INTEGER,
                    TimsId INTEGER
                );

                CREATE TABLE Precursors (
                    Id INTEGER PRIMARY KEY,
                    LargestPeakMz REAL,
                    AverageMz REAL,
                    MonoisotopicMz REAL,
                    Charge INTEGER,
                    ScanNumber REAL,
                    Intensity REAL,
                    Parent INTEGER
                );
                INSERT INTO Precursors VALUES (1, 580.93, 581.10, 580.6021, 3, 1.0, 85000.0, 1);
                INSERT INTO Precursors VALUES (2, 412.2219, 412.50, NULL, 2, 3.0, 42000.0, 1);

                CREATE TABLE PasefFrameMsMsInfo (
                    Frame INTEGER,
                    ScanNumBegin INTEGER,
                    ScanNumEnd INTEGER,
                    IsolationMz REAL,
                    IsolationWidth REAL,
                    CollisionEnergy REAL,
                    Precursor INTEGER
                );
                ",
            )
            .expect("create schema");
            conn.execute("INSERT INTO Frames VALUES (1, 120.0, 0, 3, 0)", [])
                .expect("insert f1");
            conn.execute(
                "INSERT INTO Frames VALUES (2, 120.6, 8, 4, ?1)",
                [f2_offset],
            )
            .expect("insert f2");
            conn.execute(
                "INSERT INTO PasefFrameMsMsInfo VALUES (2, 0, 2, 580.6, 2.0, 42.0, 1)",
                [],
            )
            .expect("insert pasef 1");
            conn.execute(
                "INSERT INTO PasefFrameMsMsInfo VALUES (2, 2, 4, 412.22, 2.0, 35.0, 2)",
                [],
            )
            .expect("insert pasef 2");
        }

        let run = read_bruker_tdf_dir(&d_dir).expect("read bruker .d");
        let _ = std::fs::remove_dir_all(&d_dir);

        assert_eq!(run.name, format!("mq_io_timstof_{}", std::process::id()));
        assert_eq!(run.scans.len(), 3);

        // Scan 0: MS1 collated across 3 mobility scans
        let ms1 = &run.scans[0];
        assert_eq!(ms1.ms_level, MsLevel::Ms1);
        assert_eq!(ms1.analyzer, MassAnalyzer::Tof);
        assert!((ms1.rt_min - 2.0).abs() < 1e-12);
        assert_eq!(ms1.mzs.len(), 2);
        assert!((ms1.mzs[0] - 500.0).abs() < 1e-9);
        assert!((ms1.mzs[1] - 750.0).abs() < 1e-9);
        assert_eq!(ms1.intensities, vec![3500.0_f32, 1200.0]);

        // Scan 1: PASEF MS2 sub-frame [0, 2) -> Precursor 1 (MonoisotopicMz = 580.6021, z = 3)
        let ms2_a = &run.scans[1];
        assert_eq!(ms2_a.ms_level, MsLevel::Ms2);
        assert_eq!(ms2_a.analyzer, MassAnalyzer::Tof);
        assert_eq!(ms2_a.frag, FragMethod::Cid);
        assert!((ms2_a.rt_min - 2.01).abs() < 1e-12);
        assert_eq!(ms2_a.precursor_mz, Some(580.6021));
        assert_eq!(ms2_a.precursor_charge, Some(3));
        assert!((ms2_a.precursor_intensity - 85000.0).abs() < 1e-6);
        assert_eq!(ms2_a.isolation_window, Some((579.6, 581.6)));
        let k0_a = ms2_a.inv_k0.expect("1/K0 present");
        assert!((0.60..=1.60).contains(&k0_a));
        assert_eq!(ms2_a.mzs.len(), 2);
        assert!((ms2_a.mzs[0] - 175.12).abs() < 1e-6);
        assert!((ms2_a.mzs[1] - 453.21).abs() < 1e-6);
        assert_eq!(ms2_a.intensities, vec![5000.0_f32, 9200.0]);

        // Scan 2: PASEF MS2 sub-frame [2, 4) -> Precursor 2 (NULL MonoisotopicMz -> LargestPeakMz 412.2219, z = 2)
        let ms2_b = &run.scans[2];
        assert_eq!(ms2_b.ms_level, MsLevel::Ms2);
        assert_eq!(ms2_b.precursor_mz, Some(412.2219));
        assert_eq!(ms2_b.precursor_charge, Some(2));
        assert_ne!(ms2_a.scan_number, ms2_b.scan_number);
        assert!((ms2_b.mzs[0] - 215.13).abs() < 1e-6);
        assert!((ms2_b.mzs[1] - 612.38).abs() < 1e-6);
        assert_eq!(ms2_b.intensities, vec![3100.0_f32, 6400.0]);
    }

    #[test]
    fn bruker_tdf_reader_supports_polynomial_calibration_and_sqlite_peaklist_fixture() {
        let d_dir =
            std::env::temp_dir().join(format!("mq_io_timstof_poly_{}.d", std::process::id()));
        let _ = std::fs::remove_dir_all(&d_dir);
        std::fs::create_dir_all(&d_dir).expect("create .d dir");

        {
            let conn = Connection::open(d_dir.join("analysis.tdf")).expect("open sqlite");
            conn.execute_batch(
                "
                CREATE TABLE GlobalMetadata (Key TEXT PRIMARY KEY, Value TEXT);
                INSERT INTO GlobalMetadata VALUES ('DigitizerTimebase', '1.0');
                INSERT INTO GlobalMetadata VALUES ('DigitizerDelay', '0.0');
                INSERT INTO GlobalMetadata VALUES ('C0', '10.0');
                INSERT INTO GlobalMetadata VALUES ('C1', '0.001');
                INSERT INTO GlobalMetadata VALUES ('T0', '0.0');
                INSERT INTO GlobalMetadata VALUES ('OneOverK0AcqRangeLower', '0.70');
                INSERT INTO GlobalMetadata VALUES ('OneOverK0AcqRangeUpper', '1.30');

                CREATE TABLE Frames (
                    Id INTEGER PRIMARY KEY,
                    Time REAL,
                    MsMsType INTEGER,
                    NumScans INTEGER,
                    TimsId INTEGER
                );
                INSERT INTO Frames VALUES (1, 60.0, 0, 10, 0);

                CREATE TABLE PeakList (
                    Frame INTEGER,
                    Scan INTEGER,
                    TofIndex INTEGER,
                    Intensity REAL
                );
                INSERT INTO PeakList VALUES (1, 2, 10000, 1500.0);
                INSERT INTO PeakList VALUES (1, 5, 20000, 2750.0);
                ",
            )
            .expect("populate peaklist fixture");
        }

        let run = read_bruker_tdf_dir(&d_dir).expect("read peaklist .d");
        let _ = std::fs::remove_dir_all(&d_dir);

        assert_eq!(run.scans.len(), 1);
        assert!((run.scans[0].rt_min - 1.0).abs() < 1e-12);
        assert!((run.scans[0].mzs[0] - 400.0).abs() < 1e-9);
        assert!((run.scans[0].mzs[1] - 900.0).abs() < 1e-9);
        assert_eq!(run.scans[0].intensities, vec![1500.0_f32, 2750.0]);
    }

    #[test]
    fn bruker_tdf_reader_supports_vendor_mz_calibration_table_and_rejects_missing_tdf() {
        let missing = std::env::temp_dir().join("nonexistent_bruker_dir_xyz.d");
        assert!(matches!(
            read_bruker_tdf_dir(&missing),
            Err(IoError::InvalidBrukerTdf(_))
        ));

        let d_dir =
            std::env::temp_dir().join(format!("mq_io_timstof_mzcal_{}.d", std::process::id()));
        let _ = std::fs::remove_dir_all(&d_dir);
        std::fs::create_dir_all(&d_dir).expect("create .d");
        {
            let conn = Connection::open(d_dir.join("analysis.tdf")).expect("open sqlite");
            // Bruker MzCalibration ModelType 1: sqrt(mz) = C0 + (timebase * idx + delay - T0) / C1
            // With timebase = 0.2, delay = 1000.0, T0 = 1000.0, C0 = 0.0, C1 = 200.0:
            // idx = 20_000 -> t = 4000.0 -> sqrt(mz) = 20.0 -> mz = 400.0 Da
            conn.execute_batch(
                "
                CREATE TABLE MzCalibration (
                    Id INTEGER PRIMARY KEY,
                    ModelType INTEGER,
                    DigitizerTimebase REAL,
                    DigitizerDelay REAL,
                    T0 REAL,
                    C0 REAL,
                    C1 REAL
                );
                INSERT INTO MzCalibration VALUES (1, 1, 0.2, 1000.0, 1000.0, 0.0, 200.0);
                CREATE TABLE Frames (Id INTEGER PRIMARY KEY, Time REAL, MsMsType INTEGER, NumScans INTEGER, TimsId INTEGER);
                INSERT INTO Frames VALUES (1, 30.0, 0, 1, 0);
                CREATE TABLE PeakList (Frame INTEGER, TofIndex INTEGER, Intensity REAL);
                INSERT INTO PeakList VALUES (1, 20000, 999.5);
                ",
            )
            .expect("setup mzcal");
        }
        let run = read_bruker_tdf_dir(&d_dir).expect("read mzcal .d");
        let _ = std::fs::remove_dir_all(&d_dir);
        assert_eq!(run.scans.len(), 1);
        assert!((run.scans[0].mzs[0] - 400.0).abs() < 1e-9);
    }
}
