use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use base64::engine::general_purpose::STANDARD as BASE64;
use base64::Engine;
use flate2::read::{GzDecoder, ZlibDecoder};
use mq_core::ScanNumber;
use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;

use crate::error::IoError;
use crate::spectrum::{
    centroid_profile_peaks, detect_peaks_simple_mq, FragMethod, MassAnalyzer, MsLevel, MsScan,
    RawRun,
};

#[derive(Clone, Debug)]
struct CvParamRecord {
    accession: String,
    name: String,
    value: String,
    unit_accession: String,
    unit_name: String,
}

#[derive(Copy, Clone, Debug, PartialEq, Eq)]
enum FloatWidth {
    F32,
    F64,
}

#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
enum BinaryCompression {
    #[default]
    None,
    Zlib,
}

#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
enum BinaryArrayKind {
    #[default]
    Other,
    Mz,
    Intensity,
}

#[derive(Default)]
struct BinaryArrayBuilder {
    float_width: Option<FloatWidth>,
    compression: BinaryCompression,
    kind: BinaryArrayKind,
}

type ScanWithBounds = (MsScan, (Vec<f64>, Vec<f64>));

struct SpectrumBuilder {
    scan_number: ScanNumber,
    ms_level: MsLevel,
    rt_min: f64,
    analyzer: MassAnalyzer,
    filter_analyzer_fallback: MassAnalyzer,
    filter_frag_fallback: FragMethod,
    frag: FragMethod,
    is_profile: bool,
    precursor_mz: Option<f64>,
    precursor_charge: Option<u8>,
    precursor_intensity: f64,
    iso_target: Option<f64>,
    iso_lower_offset: Option<f64>,
    iso_upper_offset: Option<f64>,
    iso_abs_lower: Option<f64>,
    iso_abs_upper: Option<f64>,
    inv_k0: Option<f64>,
    raw_mzs: Option<Vec<f64>>,
    raw_intensities: Option<Vec<f32>>,
}

impl SpectrumBuilder {
    fn new(scan_number: ScanNumber, default_analyzer: MassAnalyzer) -> Self {
        Self {
            scan_number,
            ms_level: MsLevel::Ms1,
            rt_min: 0.0,
            analyzer: default_analyzer,
            filter_analyzer_fallback: MassAnalyzer::Unknown,
            filter_frag_fallback: FragMethod::Unknown,
            frag: FragMethod::Unknown,
            is_profile: false,
            precursor_mz: None,
            precursor_charge: None,
            precursor_intensity: 0.0,
            iso_target: None,
            iso_lower_offset: None,
            iso_upper_offset: None,
            iso_abs_lower: None,
            iso_abs_upper: None,
            inv_k0: None,
            raw_mzs: None,
            raw_intensities: None,
        }
    }

    fn finish(self) -> Result<ScanWithBounds, IoError> {
        let raw_mzs = self.raw_mzs.unwrap_or_default();
        let raw_intensities = self.raw_intensities.unwrap_or_default();
        if raw_mzs.len() != raw_intensities.len() {
            return Err(IoError::InvalidMzMl(format!(
                "scan {} m/z length ({}) != intensity length ({})",
                self.scan_number.0,
                raw_mzs.len(),
                raw_intensities.len()
            )));
        }

        let (mzs, intensities, peak_bounds) = if self.is_profile {
            if self.ms_level == MsLevel::Ms1 {
                let det = detect_peaks_simple_mq(&raw_mzs, &raw_intensities, 0.0);
                (det.mzs, det.intensities, (det.mz_mins, det.mz_maxs))
            } else {
                let (cm, ci) = centroid_profile_peaks(&raw_mzs, &raw_intensities);
                (cm, ci, (Vec::new(), Vec::new()))
            }
        } else {
            let (cm, ci) = filter_and_sort_centroids(raw_mzs, raw_intensities);
            (cm, ci, (Vec::new(), Vec::new()))
        };

        let analyzer = if self.analyzer != MassAnalyzer::Unknown {
            self.analyzer
        } else {
            self.filter_analyzer_fallback
        };
        let frag = if self.frag != FragMethod::Unknown {
            self.frag
        } else if self.ms_level != MsLevel::Ms1 {
            self.filter_frag_fallback
        } else {
            FragMethod::Unknown
        };

        let isolation_window =
            if let (Some(lo), Some(hi)) = (self.iso_abs_lower, self.iso_abs_upper) {
                Some((lo, hi))
            } else if let Some(center) = self.iso_target.or(self.precursor_mz) {
                if self.iso_lower_offset.is_some() || self.iso_upper_offset.is_some() {
                    let lo = self.iso_lower_offset.unwrap_or(0.0).abs();
                    let hi = self.iso_upper_offset.unwrap_or(0.0).abs();
                    Some((center - lo, center + hi))
                } else {
                    None
                }
            } else {
                None
            };

        Ok((
            MsScan {
                scan_number: self.scan_number,
                ms_level: self.ms_level,
                rt_min: self.rt_min,
                analyzer,
                frag,
                is_centroided: true,
                precursor_mz: self.precursor_mz,
                isolation_target_mz: self.iso_target,
                precursor_charge: self.precursor_charge,
                precursor_intensity: self.precursor_intensity,
                isolation_window,
                inv_k0: self.inv_k0,
                mzs,
                intensities,
            },
            peak_bounds,
        ))
    }
}

fn filter_and_sort_centroids(raw_mzs: Vec<f64>, raw_ints: Vec<f32>) -> (Vec<f64>, Vec<f32>) {
    let mut mzs = Vec::with_capacity(raw_mzs.len());
    let mut ints = Vec::with_capacity(raw_ints.len());
    let mut sorted = true;
    let mut prev_mz = f64::NEG_INFINITY;

    for (mz, inten) in raw_mzs.into_iter().zip(raw_ints) {
        if inten > 0.0 && inten.is_finite() && mz.is_finite() {
            if mz < prev_mz {
                sorted = false;
            }
            prev_mz = mz;
            mzs.push(mz);
            ints.push(inten);
        }
    }

    if !sorted {
        let mut pairs: Vec<(f64, f32)> = mzs.into_iter().zip(ints).collect();
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut sm = Vec::with_capacity(pairs.len());
        let mut si = Vec::with_capacity(pairs.len());
        for (m, y) in pairs {
            sm.push(m);
            si.push(y);
        }
        return (sm, si);
    }

    (mzs, ints)
}

/// Streams an `mzML` document from any buffered reader into a centroided [`RawRun`].
pub fn read_mzml_reader<R: BufRead>(name: &str, reader: R) -> Result<RawRun, IoError> {
    let mut xml = Reader::from_reader(reader);
    xml.config_mut().trim_text(false);

    let mut event_buf = Vec::with_capacity(4096);
    let mut binary_b64_buf = Vec::with_capacity(16384);
    let mut stripped_b64_scratch = Vec::new();
    let mut raw_bytes_scratch = Vec::new();
    let mut zlib_scratch = Vec::new();

    let mut param_groups: HashMap<String, Vec<CvParamRecord>> = HashMap::new();
    let mut current_param_group: Option<(String, Vec<CvParamRecord>)> = None;

    let mut instrument_configs: HashMap<String, MassAnalyzer> = HashMap::new();
    let mut current_ic: Option<(String, MassAnalyzer)> = None;
    let mut default_run_analyzer = MassAnalyzer::Unknown;

    let mut current_spec: Option<SpectrumBuilder> = None;
    let mut in_isolation_window = false;
    let mut in_selected_ion = false;
    let mut in_activation = false;
    let mut current_b64_array: Option<BinaryArrayBuilder> = None;
    let mut in_binary = false;

    let mut scans = Vec::new();
    let mut ms1_peak_bounds: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut has_any_bounds = false;
    let mut seen_mzml_root = false;
    let mut seen_mzml_end = false;

    loop {
        event_buf.clear();
        match xml.read_event_into(&mut event_buf)? {
            Event::Eof => break,
            Event::Start(ref e) => {
                let qname = e.name();
                let tag = local_tag_name(qname.as_ref());
                match tag {
                    b"mzML" | b"indexedmzML" => {
                        seen_mzml_root = true;
                    }
                    b"referenceableParamGroup" => {
                        if let Some(id) = get_attr_str(e, b"id")? {
                            current_param_group = Some((id, Vec::new()));
                        }
                    }
                    b"instrumentConfiguration" => {
                        if let Some(id) = get_attr_str(e, b"id")? {
                            current_ic = Some((id, MassAnalyzer::Unknown));
                        }
                    }
                    b"run" => {
                        if let Some(ic_ref) = get_attr_str(e, b"defaultInstrumentConfigurationRef")?
                        {
                            if let Some(&an) = instrument_configs.get(&ic_ref) {
                                default_run_analyzer = an;
                            }
                        }
                    }
                    b"spectrum" => {
                        let id_attr = get_attr_str(e, b"id")?;
                        let idx_attr =
                            get_attr_str(e, b"index")?.and_then(|s| s.parse::<u32>().ok());
                        let fallback_1based = u32::try_from(scans.len())
                            .unwrap_or(u32::MAX - 1)
                            .saturating_add(1);
                        let scan_num =
                            extract_scan_number(id_attr.as_deref(), idx_attr, fallback_1based);
                        let mut spec_analyzer = default_run_analyzer;
                        if let Some(ic_ref) = get_attr_str(e, b"instrumentConfigurationRef")? {
                            if let Some(&an) = instrument_configs.get(&ic_ref) {
                                if an != MassAnalyzer::Unknown {
                                    spec_analyzer = an;
                                }
                            }
                        }
                        current_spec = Some(SpectrumBuilder::new(scan_num, spec_analyzer));
                        in_isolation_window = false;
                        in_selected_ion = false;
                        in_activation = false;
                        current_b64_array = None;
                        in_binary = false;
                    }
                    b"scan" => {
                        if let Some(spec) = current_spec.as_mut() {
                            if let Some(ic_ref) = get_attr_str(e, b"instrumentConfigurationRef")? {
                                if let Some(&an) = instrument_configs.get(&ic_ref) {
                                    if an != MassAnalyzer::Unknown {
                                        spec.analyzer = an;
                                    }
                                }
                            }
                        }
                    }
                    b"isolationWindow" if current_spec.is_some() => {
                        in_isolation_window = true;
                    }
                    b"selectedIon" if current_spec.is_some() => {
                        in_selected_ion = true;
                    }
                    b"activation" if current_spec.is_some() => {
                        in_activation = true;
                    }
                    b"binaryDataArray" if current_spec.is_some() => {
                        current_b64_array = Some(BinaryArrayBuilder::default());
                    }
                    b"binary" if current_spec.is_some() && current_b64_array.is_some() => {
                        binary_b64_buf.clear();
                        in_binary = true;
                    }
                    b"cvParam" => {
                        let cv = parse_cv_param(e)?;
                        dispatch_cv_param(
                            &cv,
                            &mut current_param_group,
                            &mut current_ic,
                            &mut current_spec,
                            in_isolation_window,
                            in_selected_ion,
                            in_activation,
                            &mut current_b64_array,
                        )?;
                    }
                    b"referenceableParamGroupRef" => {
                        if let Some(ref_id) = get_attr_str(e, b"ref")? {
                            if let Some(group) = param_groups.get(&ref_id) {
                                for cv in group {
                                    dispatch_cv_param(
                                        cv,
                                        &mut current_param_group,
                                        &mut current_ic,
                                        &mut current_spec,
                                        in_isolation_window,
                                        in_selected_ion,
                                        in_activation,
                                        &mut current_b64_array,
                                    )?;
                                }
                            }
                        }
                    }
                    _ => {}
                }
            }
            Event::Empty(ref e) => {
                let qname = e.name();
                let tag = local_tag_name(qname.as_ref());
                match tag {
                    b"mzML" | b"indexedmzML" => {
                        seen_mzml_root = true;
                        seen_mzml_end = true;
                    }
                    b"cvParam" => {
                        let cv = parse_cv_param(e)?;
                        dispatch_cv_param(
                            &cv,
                            &mut current_param_group,
                            &mut current_ic,
                            &mut current_spec,
                            in_isolation_window,
                            in_selected_ion,
                            in_activation,
                            &mut current_b64_array,
                        )?;
                    }
                    b"referenceableParamGroupRef" => {
                        if let Some(ref_id) = get_attr_str(e, b"ref")? {
                            if let Some(group) = param_groups.get(&ref_id) {
                                for cv in group {
                                    dispatch_cv_param(
                                        cv,
                                        &mut current_param_group,
                                        &mut current_ic,
                                        &mut current_spec,
                                        in_isolation_window,
                                        in_selected_ion,
                                        in_activation,
                                        &mut current_b64_array,
                                    )?;
                                }
                            }
                        }
                    }
                    b"scan" => {
                        if let Some(spec) = current_spec.as_mut() {
                            if let Some(ic_ref) = get_attr_str(e, b"instrumentConfigurationRef")? {
                                if let Some(&an) = instrument_configs.get(&ic_ref) {
                                    if an != MassAnalyzer::Unknown {
                                        spec.analyzer = an;
                                    }
                                }
                            }
                        }
                    }
                    b"binary" => {
                        if let (Some(spec), Some(arr)) =
                            (current_spec.as_mut(), current_b64_array.as_ref())
                        {
                            match arr.kind {
                                BinaryArrayKind::Mz => {
                                    spec.raw_mzs.get_or_insert_with(Vec::new);
                                }
                                BinaryArrayKind::Intensity => {
                                    spec.raw_intensities.get_or_insert_with(Vec::new);
                                }
                                BinaryArrayKind::Other => {}
                            }
                        }
                    }
                    _ => {}
                }
            }
            Event::Text(ref e) if in_binary => {
                binary_b64_buf.extend_from_slice(e.as_ref());
            }
            Event::CData(ref e) if in_binary => {
                binary_b64_buf.extend_from_slice(e.as_ref());
            }
            Event::End(ref e) => {
                let qname = e.name();
                let tag = local_tag_name(qname.as_ref());
                match tag {
                    b"referenceableParamGroup" => {
                        if let Some((id, params)) = current_param_group.take() {
                            param_groups.insert(id, params);
                        }
                    }
                    b"instrumentConfiguration" => {
                        if let Some((id, analyzer)) = current_ic.take() {
                            instrument_configs.insert(id, analyzer);
                        }
                    }
                    b"isolationWindow" => {
                        in_isolation_window = false;
                    }
                    b"selectedIon" => {
                        in_selected_ion = false;
                    }
                    b"activation" => {
                        in_activation = false;
                    }
                    b"binary" if in_binary => {
                        in_binary = false;
                        if let (Some(spec), Some(arr)) =
                            (current_spec.as_mut(), current_b64_array.as_ref())
                        {
                            if arr.kind != BinaryArrayKind::Other {
                                decode_binary_array_into_spec(
                                    &binary_b64_buf,
                                    arr,
                                    spec,
                                    &mut stripped_b64_scratch,
                                    &mut raw_bytes_scratch,
                                    &mut zlib_scratch,
                                )?;
                            }
                        }
                        binary_b64_buf.clear();
                    }
                    b"binaryDataArray" => {
                        current_b64_array = None;
                        in_binary = false;
                    }
                    b"spectrum" => {
                        if let Some(builder) = current_spec.take() {
                            let (scan, bounds) = builder.finish()?;
                            if !bounds.0.is_empty() {
                                has_any_bounds = true;
                            }
                            scans.push(scan);
                            ms1_peak_bounds.push(bounds);
                        }
                    }
                    b"mzML" | b"indexedmzML" => {
                        seen_mzml_end = true;
                    }
                    _ => {}
                }
            }
            _ => {}
        }
    }

    if !seen_mzml_root {
        return Err(IoError::InvalidMzMl(
            "missing <mzML> or <indexedmzML> root element".to_string(),
        ));
    }
    if !seen_mzml_end {
        return Err(IoError::InvalidMzMl(
            "truncated mzML stream: missing closing </mzML> or </indexedmzML> element".to_string(),
        ));
    }

    Ok(RawRun {
        name: name.to_string(),
        scans,
        ms1_peak_bounds: if has_any_bounds {
            ms1_peak_bounds
        } else {
            Vec::new()
        },
    })
}

/// Reads an `.mzML` or `.mzML.gz` file from disk into a centroided [`RawRun`].
pub fn read_mzml_path(path: &Path) -> Result<RawRun, IoError> {
    let file = File::open(path).map_err(|e| IoError::io_path(path, e))?;
    let mut buf_reader = BufReader::new(file);
    let head = buf_reader
        .fill_buf()
        .map_err(|e| IoError::io_path(path, e))?;
    let is_gzip = head.len() >= 2 && head[0] == 0x1F && head[1] == 0x8B;
    let run_name = mzml_run_name_from_path(path);

    if is_gzip {
        let gz_reader = BufReader::new(GzDecoder::new(buf_reader));
        read_mzml_reader(&run_name, gz_reader)
    } else {
        read_mzml_reader(&run_name, buf_reader)
    }
}

pub(crate) fn mzml_run_name_from_path(path: &Path) -> String {
    let raw_name = path
        .file_name()
        .and_then(|s| s.to_str())
        .unwrap_or("unknown");
    let without_gz = strip_suffix_ignore_ascii_case(raw_name, ".gz").unwrap_or(raw_name);
    strip_suffix_ignore_ascii_case(without_gz, ".mzml")
        .unwrap_or(without_gz)
        .to_string()
}

fn strip_suffix_ignore_ascii_case<'a>(s: &'a str, suffix: &str) -> Option<&'a str> {
    if s.len() >= suffix.len() {
        let split_at = s.len() - suffix.len();
        if s.is_char_boundary(split_at) && s[split_at..].eq_ignore_ascii_case(suffix) {
            return Some(&s[..split_at]);
        }
    }
    None
}

fn local_tag_name(raw: &[u8]) -> &[u8] {
    match raw.iter().rposition(|&b| b == b':') {
        Some(pos) => &raw[pos + 1..],
        None => raw,
    }
}

fn get_attr_str(e: &BytesStart<'_>, key: &[u8]) -> Result<Option<String>, IoError> {
    for attr_res in e.attributes() {
        let attr = attr_res?;
        if attr.key.as_ref() == key {
            return Ok(Some(attr.unescape_value()?.into_owned()));
        }
    }
    Ok(None)
}

fn parse_cv_param(e: &BytesStart<'_>) -> Result<CvParamRecord, IoError> {
    let mut accession = String::new();
    let mut name = String::new();
    let mut value = String::new();
    let mut unit_accession = String::new();
    let mut unit_name = String::new();

    for attr_res in e.attributes() {
        let attr = attr_res?;
        match attr.key.as_ref() {
            b"accession" => accession = attr.unescape_value()?.into_owned(),
            b"name" => name = attr.unescape_value()?.into_owned(),
            b"value" => value = attr.unescape_value()?.into_owned(),
            b"unitAccession" => unit_accession = attr.unescape_value()?.into_owned(),
            b"unitName" => unit_name = attr.unescape_value()?.into_owned(),
            _ => {}
        }
    }

    Ok(CvParamRecord {
        accession,
        name,
        value,
        unit_accession,
        unit_name,
    })
}

#[allow(clippy::too_many_arguments)]
fn dispatch_cv_param(
    cv: &CvParamRecord,
    current_param_group: &mut Option<(String, Vec<CvParamRecord>)>,
    current_ic: &mut Option<(String, MassAnalyzer)>,
    current_spec: &mut Option<SpectrumBuilder>,
    in_isolation_window: bool,
    in_selected_ion: bool,
    in_activation: bool,
    current_b64_array: &mut Option<BinaryArrayBuilder>,
) -> Result<(), IoError> {
    if let Some((_, ref mut list)) = current_param_group {
        list.push(cv.clone());
        return Ok(());
    }

    if let Some((_, ref mut ic_analyzer)) = current_ic {
        if let Some(an) = classify_analyzer(&cv.accession, &cv.name) {
            *ic_analyzer = an;
        }
        return Ok(());
    }

    let Some(spec) = current_spec.as_mut() else {
        return Ok(());
    };

    if let Some(arr) = current_b64_array.as_mut() {
        match cv.accession.as_str() {
            "MS:1000523" => arr.float_width = Some(FloatWidth::F64),
            "MS:1000521" => arr.float_width = Some(FloatWidth::F32),
            "MS:1000574" => arr.compression = BinaryCompression::Zlib,
            "MS:1000576" => arr.compression = BinaryCompression::None,
            "MS:1000514" => arr.kind = BinaryArrayKind::Mz,
            "MS:1000515" => arr.kind = BinaryArrayKind::Intensity,
            _ => {}
        }
        return Ok(());
    }

    if in_isolation_window {
        match cv.accession.as_str() {
            "MS:1000827" => {
                if let Ok(v) = cv.value.trim().parse::<f64>() {
                    if spec.iso_target.is_none() {
                        spec.iso_target = Some(v);
                    }
                }
            }
            "MS:1000828" => {
                if let Ok(v) = cv.value.trim().parse::<f64>() {
                    if spec.iso_lower_offset.is_none() {
                        spec.iso_lower_offset = Some(v);
                    }
                }
            }
            "MS:1000829" => {
                if let Ok(v) = cv.value.trim().parse::<f64>() {
                    if spec.iso_upper_offset.is_none() {
                        spec.iso_upper_offset = Some(v);
                    }
                }
            }
            "MS:1000794" => {
                if let Ok(v) = cv.value.trim().parse::<f64>() {
                    spec.iso_abs_lower = Some(v);
                }
            }
            "MS:1000793" => {
                if let Ok(v) = cv.value.trim().parse::<f64>() {
                    spec.iso_abs_upper = Some(v);
                }
            }
            _ => {}
        }
        return Ok(());
    }

    if in_selected_ion {
        match cv.accession.as_str() {
            "MS:1000744" => {
                if spec.precursor_mz.is_none() {
                    let v = cv.value.trim().parse::<f64>().map_err(|_| {
                        IoError::InvalidMzMl(format!(
                            "invalid selected ion m/z '{}' in scan {}",
                            cv.value, spec.scan_number.0
                        ))
                    })?;
                    spec.precursor_mz = Some(v);
                }
            }
            "MS:1000041" => {
                if spec.precursor_charge.is_none() {
                    if let Ok(z) = cv.value.trim().parse::<i32>() {
                        if let Ok(z_u8) = u8::try_from(z) {
                            if z_u8 > 0 {
                                spec.precursor_charge = Some(z_u8);
                            }
                        }
                    }
                }
            }
            "MS:1000042" => {
                if spec.precursor_intensity == 0.0 {
                    if let Ok(v) = cv.value.trim().parse::<f64>() {
                        if v.is_finite() && v >= 0.0 {
                            spec.precursor_intensity = v;
                        }
                    }
                }
            }
            "MS:1002815" => {
                if let Ok(v) = cv.value.trim().parse::<f64>() {
                    if v.is_finite() {
                        spec.inv_k0 = Some(v);
                    }
                }
            }
            _ => {}
        }
        return Ok(());
    }

    if in_activation {
        match cv.accession.as_str() {
            "MS:1000422" => spec.frag = FragMethod::Hcd,
            "MS:1000133" | "MS:1001880" | "MS:1002472" => {
                if spec.frag == FragMethod::Unknown {
                    spec.frag = FragMethod::Cid;
                }
            }
            "MS:1000598" => spec.frag = FragMethod::Etd,
            _ => {
                let lower = cv.name.to_ascii_lowercase();
                if lower.contains("beam-type collision") || lower == "hcd" {
                    spec.frag = FragMethod::Hcd;
                } else if lower.contains("electron transfer dissociation") || lower == "etd" {
                    spec.frag = FragMethod::Etd;
                } else if lower.contains("collision-induced dissociation")
                    && spec.frag == FragMethod::Unknown
                {
                    spec.frag = FragMethod::Cid;
                }
            }
        }
        return Ok(());
    }

    // Spectrum-level or Scan-level cvParam
    match cv.accession.as_str() {
        "MS:1000511" => {
            let level: u8 = cv.value.trim().parse().map_err(|_| {
                IoError::InvalidMzMl(format!(
                    "invalid ms level '{}' in scan {}",
                    cv.value, spec.scan_number.0
                ))
            })?;
            spec.ms_level = match level {
                1 => MsLevel::Ms1,
                2 => MsLevel::Ms2,
                3 => MsLevel::Ms3,
                other => {
                    return Err(IoError::InvalidMzMl(format!(
                        "unsupported ms level {other} in scan {}",
                        spec.scan_number.0
                    )))
                }
            };
        }
        "MS:1000127" => {
            spec.is_profile = false;
        }
        "MS:1000128" => {
            spec.is_profile = true;
        }
        "MS:1000016" => {
            let raw_rt: f64 = cv.value.trim().parse().map_err(|_| {
                IoError::InvalidMzMl(format!(
                    "invalid scan start time '{}' in scan {}",
                    cv.value, spec.scan_number.0
                ))
            })?;
            spec.rt_min = if cv.unit_accession == "UO:0000010"
                || cv.unit_name.eq_ignore_ascii_case("second")
            {
                raw_rt / 60.0
            } else if cv.unit_accession == "UO:0000028"
                || cv.unit_name.eq_ignore_ascii_case("millisecond")
            {
                raw_rt / 60_000.0
            } else {
                // UO:0000031 (minute) or unitless default
                raw_rt
            };
        }
        "MS:1002815" => {
            if let Ok(v) = cv.value.trim().parse::<f64>() {
                if v.is_finite() {
                    spec.inv_k0 = Some(v);
                }
            }
        }
        "MS:1000512" => {
            // Thermo filter string fallback (e.g. "FTMS + c NSI d Full ms2 580.60@hcd28.00 ...")
            let upper = cv.value.trim_start().to_ascii_uppercase();
            if upper.starts_with("FTMS") {
                spec.filter_analyzer_fallback = MassAnalyzer::Ftms;
            } else if upper.starts_with("ITMS") {
                spec.filter_analyzer_fallback = MassAnalyzer::Itms;
            } else if upper.starts_with("TOFMS") {
                spec.filter_analyzer_fallback = MassAnalyzer::Tof;
            }
            if upper.contains("@HCD") {
                spec.filter_frag_fallback = FragMethod::Hcd;
            } else if upper.contains("@ETD") {
                spec.filter_frag_fallback = FragMethod::Etd;
            } else if upper.contains("@CID") {
                spec.filter_frag_fallback = FragMethod::Cid;
            }
        }
        _ => {
            if let Some(an) = classify_analyzer(&cv.accession, &cv.name) {
                spec.analyzer = an;
            }
        }
    }

    Ok(())
}

fn classify_analyzer(accession: &str, name: &str) -> Option<MassAnalyzer> {
    match accession {
        "MS:1000484" | "MS:1000079" => Some(MassAnalyzer::Ftms),
        "MS:1000264" | "MS:1000083" | "MS:1000483" | "MS:1000291" | "MS:1000082" => {
            Some(MassAnalyzer::Itms)
        }
        "MS:1000084" => Some(MassAnalyzer::Tof),
        _ => {
            let lower = name.to_ascii_lowercase();
            if lower.contains("orbitrap") || lower.contains("fourier transform") {
                Some(MassAnalyzer::Ftms)
            } else if lower.contains("ion trap") {
                Some(MassAnalyzer::Itms)
            } else if lower == "time-of-flight" || lower.contains("time-of-flight") {
                Some(MassAnalyzer::Tof)
            } else {
                None
            }
        }
    }
}

fn extract_scan_number(id: Option<&str>, index: Option<u32>, fallback_1based: u32) -> ScanNumber {
    if let Some(id_str) = id {
        for key in ["scan=", "frame=", "spectrum="] {
            for tok in id_str.split([' ', '\t', ',', ';']) {
                if let Some(rest) = tok.strip_prefix(key) {
                    if let Ok(num) = rest.parse::<u32>() {
                        return ScanNumber(num);
                    }
                }
            }
        }
    }
    if let Some(idx) = index {
        return ScanNumber(idx.saturating_add(1));
    }
    ScanNumber(fallback_1based)
}

fn decode_binary_array_into_spec(
    b64_raw: &[u8],
    arr: &BinaryArrayBuilder,
    spec: &mut SpectrumBuilder,
    stripped_b64: &mut Vec<u8>,
    raw_bytes: &mut Vec<u8>,
    zlib_out: &mut Vec<u8>,
) -> Result<(), IoError> {
    let width = arr.float_width.ok_or_else(|| {
        IoError::InvalidMzMl(format!(
            "missing float precision cvParam (MS:1000521 / MS:1000523) in scan {}",
            spec.scan_number.0
        ))
    })?;

    let b64_slice: &[u8] = if b64_raw.iter().any(u8::is_ascii_whitespace) {
        stripped_b64.clear();
        stripped_b64.extend(b64_raw.iter().copied().filter(|b| !b.is_ascii_whitespace()));
        stripped_b64.as_slice()
    } else {
        b64_raw
    };

    if b64_slice.is_empty() {
        match arr.kind {
            BinaryArrayKind::Mz => spec.raw_mzs = Some(Vec::new()),
            BinaryArrayKind::Intensity => spec.raw_intensities = Some(Vec::new()),
            BinaryArrayKind::Other => {}
        }
        return Ok(());
    }

    raw_bytes.clear();
    BASE64.decode_vec(b64_slice, raw_bytes)?;

    let decoded_bytes: &[u8] = match arr.compression {
        BinaryCompression::None => raw_bytes.as_slice(),
        BinaryCompression::Zlib => {
            zlib_out.clear();
            let mut decoder = ZlibDecoder::new(raw_bytes.as_slice());
            decoder
                .read_to_end(zlib_out)
                .map_err(|e| IoError::Zlib(e.to_string()))?;
            zlib_out.as_slice()
        }
    };

    match (arr.kind, width) {
        (BinaryArrayKind::Mz, FloatWidth::F64) => {
            if !decoded_bytes.len().is_multiple_of(8) {
                return Err(IoError::InvalidMzMl(format!(
                    "64-bit m/z byte length {} not divisible by 8 in scan {}",
                    decoded_bytes.len(),
                    spec.scan_number.0
                )));
            }
            let mut out = Vec::with_capacity(decoded_bytes.len() / 8);
            for chunk in decoded_bytes.chunks_exact(8) {
                let bytes = [
                    chunk[0], chunk[1], chunk[2], chunk[3], chunk[4], chunk[5], chunk[6], chunk[7],
                ];
                out.push(f64::from_le_bytes(bytes));
            }
            spec.raw_mzs = Some(out);
        }
        (BinaryArrayKind::Mz, FloatWidth::F32) => {
            if !decoded_bytes.len().is_multiple_of(4) {
                return Err(IoError::InvalidMzMl(format!(
                    "32-bit m/z byte length {} not divisible by 4 in scan {}",
                    decoded_bytes.len(),
                    spec.scan_number.0
                )));
            }
            let mut out = Vec::with_capacity(decoded_bytes.len() / 4);
            for chunk in decoded_bytes.chunks_exact(4) {
                let bytes = [chunk[0], chunk[1], chunk[2], chunk[3]];
                out.push(f64::from(f32::from_le_bytes(bytes)));
            }
            spec.raw_mzs = Some(out);
        }
        (BinaryArrayKind::Intensity, FloatWidth::F32) => {
            if !decoded_bytes.len().is_multiple_of(4) {
                return Err(IoError::InvalidMzMl(format!(
                    "32-bit intensity byte length {} not divisible by 4 in scan {}",
                    decoded_bytes.len(),
                    spec.scan_number.0
                )));
            }
            let mut out = Vec::with_capacity(decoded_bytes.len() / 4);
            for chunk in decoded_bytes.chunks_exact(4) {
                let bytes = [chunk[0], chunk[1], chunk[2], chunk[3]];
                out.push(f32::from_le_bytes(bytes));
            }
            spec.raw_intensities = Some(out);
        }
        (BinaryArrayKind::Intensity, FloatWidth::F64) => {
            if !decoded_bytes.len().is_multiple_of(8) {
                return Err(IoError::InvalidMzMl(format!(
                    "64-bit intensity byte length {} not divisible by 8 in scan {}",
                    decoded_bytes.len(),
                    spec.scan_number.0
                )));
            }
            let mut out = Vec::with_capacity(decoded_bytes.len() / 8);
            for chunk in decoded_bytes.chunks_exact(8) {
                let bytes = [
                    chunk[0], chunk[1], chunk[2], chunk[3], chunk[4], chunk[5], chunk[6], chunk[7],
                ];
                out.push(f64::from_le_bytes(bytes) as f32);
            }
            spec.raw_intensities = Some(out);
        }
        (BinaryArrayKind::Other, _) => {}
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use std::io::{Cursor, Write};

    use base64::engine::general_purpose::STANDARD as BASE64;
    use base64::Engine;
    use flate2::write::{GzEncoder, ZlibEncoder};
    use flate2::Compression;
    use mq_core::ScanNumber;

    use super::*;
    use crate::spectrum::{FragMethod, MassAnalyzer, MsLevel};

    fn encode_f64_b64(vals: &[f64], zlib: bool) -> String {
        let mut raw = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        let payload = if zlib {
            let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
            enc.write_all(&raw).expect("zlib write");
            enc.finish().expect("zlib finish")
        } else {
            raw
        };
        BASE64.encode(payload)
    }

    fn encode_f32_b64(vals: &[f32], zlib: bool) -> String {
        let mut raw = Vec::with_capacity(vals.len() * 4);
        for &v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        let payload = if zlib {
            let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
            enc.write_all(&raw).expect("zlib write");
            enc.finish().expect("zlib finish")
        } else {
            raw
        };
        BASE64.encode(payload)
    }

    fn build_comprehensive_mzml() -> String {
        // Spectrum 1: MS1 profile spectrum (64-bit zlib m/z + 32-bit zlib intensity), Orbitrap, RT in seconds
        let mu = 500.2536_f64;
        let sigma = 0.015_f64;
        let mut ms1_mzs = Vec::new();
        let mut ms1_ints = Vec::new();
        for k in -4..=4_i32 {
            let mz = 500.25 + f64::from(k) * 0.01;
            let y = if k.abs() == 4 {
                0.0_f32
            } else {
                let z = (mz - mu) / sigma;
                (50_000.0 * (-0.5 * z * z).exp()) as f32
            };
            ms1_mzs.push(mz);
            ms1_ints.push(y);
        }
        let s1_mz_b64 = encode_f64_b64(&ms1_mzs, true);
        let s1_int_b64 = encode_f32_b64(&ms1_ints, true);

        // Spectrum 2: MS2 centroid spectrum (64-bit uncompressed m/z + 64-bit uncompressed intensity, unsorted + 0-peak),
        // FTMS HCD, RT in minutes, precursor m/z, charge, intensity, isolation window, 1/K0
        let s2_mz_b64 = encode_f64_b64(&[453.2104, 175.1190, 300.0, 126.127726], false);
        let s2_int_b64 = encode_f64_b64(&[12450.5, 8900.25, 0.0, 42000.0], false);

        // Spectrum 3: MS2 centroid spectrum (32-bit zlib m/z + 32-bit uncompressed intensity), ITMS CID, frame= id
        let s3_mz_b64 = encode_f32_b64(&[215.125, 612.375], true);
        let s3_int_b64 = encode_f32_b64(&[1500.0, 3200.5], false);

        // Spectrum 4: MS3 centroid spectrum, TOF ETD, fallback to index + 1 -> ScanNumber(4)
        let s4_mz_b64 = encode_f64_b64(&[126.127726, 131.138180], true);
        let s4_int_b64 = encode_f32_b64(&[9100.0, 8700.0], true);

        format!(
            r#"<?xml version="1.0" encoding="utf-8"?>
<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">
  <mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
    <referenceableParamGroupList count="1">
      <referenceableParamGroup id="CommonOrbitrap">
        <cvParam cvRef="MS" accession="MS:1000484" name="orbitrap" value=""/>
      </referenceableParamGroup>
    </referenceableParamGroupList>
    <instrumentConfigurationList count="2">
      <instrumentConfiguration id="IC1">
        <referenceableParamGroupRef ref="CommonOrbitrap"/>
      </instrumentConfiguration>
      <instrumentConfiguration id="IC2">
        <componentList count="1">
          <analyzer order="1">
            <cvParam cvRef="MS" accession="MS:1000264" name="ion trap" value=""/>
          </analyzer>
        </componentList>
      </instrumentConfiguration>
    </instrumentConfigurationList>
    <run id="test_run" defaultInstrumentConfigurationRef="IC1">
      <spectrumList count="4">
        <spectrum index="0" id="controllerType=0 controllerNumber=1 scan=101" defaultArrayLength="{ms1_len}">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
          <cvParam cvRef="MS" accession="MS:1000128" name="profile spectrum" value=""/>
          <scanList count="1">
            <scan>
              <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="150.0" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/>
            </scan>
          </scanList>
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
              <binary>{s1_mz_b64}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
              <binary>{s1_int_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>

        <spectrum index="1" id="controllerType=0 controllerNumber=1 scan=102" defaultArrayLength="4">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
          <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
          <cvParam cvRef="MS" accession="MS:1000079" name="fourier transform ion cyclotron resonance mass spectrometer" value=""/>
          <scanList count="1">
            <scan>
              <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="2.75" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>
            </scan>
          </scanList>
          <precursorList count="1">
            <precursor spectrumRef="controllerType=0 controllerNumber=1 scan=101">
              <isolationWindow>
                <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="580.6"/>
                <cvParam cvRef="MS" accession="MS:1000828" name="isolation window lower offset" value="0.7"/>
                <cvParam cvRef="MS" accession="MS:1000829" name="isolation window upper offset" value="0.8"/>
              </isolationWindow>
              <selectedIonList count="1">
                <selectedIon>
                  <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="580.60213"/>
                  <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="3"/>
                  <cvParam cvRef="MS" accession="MS:1000042" name="peak intensity" value="987654.5"/>
                  <cvParam cvRef="MS" accession="MS:1002815" name="inverse reduced ion mobility" value="0.9845"/>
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
              <binary>
                {s2_mz_b64}
              </binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
              <binary>{s2_int_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>

        <spectrum index="2" id="merged=1 frame=205 scanStart=10" defaultArrayLength="2">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
          <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
          <scanList count="1">
            <scan instrumentConfigurationRef="IC2">
              <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="180.0" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/>
            </scan>
          </scanList>
          <precursorList count="1">
            <precursor>
              <selectedIonList count="1">
                <selectedIon>
                  <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="412.22"/>
                  <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="2"/>
                </selectedIon>
              </selectedIonList>
              <activation>
                <cvParam cvRef="MS" accession="MS:1000133" name="collision-induced dissociation" value=""/>
              </activation>
            </precursor>
          </precursorList>
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
              <binary>{s3_mz_b64}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
              <binary>{s3_int_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>

        <spectrum index="3" id="custom_id_no_scan" defaultArrayLength="2">
          <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="3"/>
          <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
          <cvParam cvRef="MS" accession="MS:1000084" name="time-of-flight" value=""/>
          <scanList count="1">
            <scan>
              <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="210.0" unitCvRef="UO" unitAccession="UO:0000010" unitName="second"/>
            </scan>
          </scanList>
          <precursorList count="1">
            <precursor>
              <selectedIonList count="1">
                <selectedIon>
                  <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="580.60213"/>
                  <cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="3"/>
                </selectedIon>
              </selectedIonList>
              <activation>
                <cvParam cvRef="MS" accession="MS:1000598" name="electron transfer dissociation" value=""/>
              </activation>
            </precursor>
          </precursorList>
          <binaryDataArrayList count="2">
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
              <binary>{s4_mz_b64}</binary>
            </binaryDataArray>
            <binaryDataArray>
              <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
              <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression" value=""/>
              <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
              <binary>{s4_int_b64}</binary>
            </binaryDataArray>
          </binaryDataArrayList>
        </spectrum>
      </spectrumList>
    </run>
  </mzML>
</indexedmzML>"#,
            ms1_len = ms1_mzs.len()
        )
    }

    #[test]
    fn mzml_reader_parses_32_64bit_zlib_uncompressed_ms1_ms2_ms3_and_profile_centroiding() {
        let xml = build_comprehensive_mzml();
        let run = read_mzml_reader("synth_sample", Cursor::new(xml.as_bytes()))
            .expect("valid mzML should parse");

        assert_eq!(run.name, "synth_sample");
        assert_eq!(run.scans.len(), 4);

        // Scan 1: MS1 profile -> auto-centroided, Orbitrap via defaultInstrumentConfigurationRef + referenceableParamGroup
        let s1 = &run.scans[0];
        assert_eq!(s1.scan_number, ScanNumber(101));
        assert_eq!(s1.ms_level, MsLevel::Ms1);
        assert!((s1.rt_min - 2.5).abs() < 1e-12);
        assert_eq!(s1.analyzer, MassAnalyzer::Ftms);
        assert_eq!(s1.frag, FragMethod::Unknown);
        assert!(s1.is_centroided);
        assert_eq!(s1.mzs.len(), 1);
        assert!((s1.mzs[0] - 500.2536).abs() < 4e-4);

        // Scan 2: MS2 centroid, zero-filtered & sorted ascending, precursor + isolation window + 1/K0
        let s2 = &run.scans[1];
        assert_eq!(s2.scan_number, ScanNumber(102));
        assert_eq!(s2.ms_level, MsLevel::Ms2);
        assert!((s2.rt_min - 2.75).abs() < 1e-12);
        assert_eq!(s2.analyzer, MassAnalyzer::Ftms);
        assert_eq!(s2.frag, FragMethod::Hcd);
        assert!(s2.is_centroided);
        assert_eq!(s2.precursor_mz, Some(580.60213));
        assert_eq!(s2.isolation_target_mz, Some(580.6));
        assert_eq!(s2.precursor_charge, Some(3));
        assert!((s2.precursor_intensity - 987654.5).abs() < 1e-6);
        let (iso_lo, iso_hi) = s2.isolation_window.expect("isolation window");
        assert!((iso_lo - 579.9).abs() < 1e-9);
        assert!((iso_hi - 581.4).abs() < 1e-9);
        assert_eq!(s2.inv_k0, Some(0.9845));
        assert_eq!(s2.mzs, vec![126.127726, 175.1190, 453.2104]);
        assert_eq!(s2.intensities, vec![42000.0_f32, 8900.25, 12450.5]);

        // Scan 3: MS2 ITMS CID, frame=205
        let s3 = &run.scans[2];
        assert_eq!(s3.scan_number, ScanNumber(205));
        assert_eq!(s3.ms_level, MsLevel::Ms2);
        assert!((s3.rt_min - 3.0).abs() < 1e-12);
        assert_eq!(s3.analyzer, MassAnalyzer::Itms);
        assert_eq!(s3.frag, FragMethod::Cid);
        assert_eq!(s3.precursor_mz, Some(412.22));
        assert_eq!(s3.precursor_charge, Some(2));
        assert_eq!(s3.mzs.len(), 2);
        assert!((s3.mzs[0] - 215.125).abs() < 1e-5);
        assert!((s3.mzs[1] - 612.375).abs() < 1e-5);

        // Scan 4: MS3 TOF ETD, index + 1 fallback -> ScanNumber(4)
        let s4 = &run.scans[3];
        assert_eq!(s4.scan_number, ScanNumber(4));
        assert_eq!(s4.ms_level, MsLevel::Ms3);
        assert!((s4.rt_min - 3.5).abs() < 1e-12);
        assert_eq!(s4.analyzer, MassAnalyzer::Tof);
        assert_eq!(s4.frag, FragMethod::Etd);
        assert_eq!(s4.mzs, vec![126.127726, 131.138180]);
    }

    #[test]
    fn mzml_path_reads_both_plain_and_gzipped_mzml_files() {
        let xml = build_comprehensive_mzml();
        let tmp_dir = std::env::temp_dir().join(format!("mq_io_mzml_test_{}", std::process::id()));
        std::fs::create_dir_all(&tmp_dir).expect("create temp dir");

        let plain_path = tmp_dir.join("run_alpha.mzML");
        std::fs::write(&plain_path, xml.as_bytes()).expect("write plain mzML");

        let gz_path = tmp_dir.join("run_beta.mzML.gz");
        {
            let f = std::fs::File::create(&gz_path).expect("create gz");
            let mut gz = GzEncoder::new(f, Compression::fast());
            gz.write_all(xml.as_bytes()).expect("write gz");
            gz.finish().expect("finish gz");
        }

        let plain_run = read_mzml_path(&plain_path).expect("read plain mzML");
        let gz_run = read_mzml_path(&gz_path).expect("read .mzML.gz");
        let _ = std::fs::remove_dir_all(&tmp_dir);

        assert_eq!(plain_run.name, "run_alpha");
        assert_eq!(gz_run.name, "run_beta");
        assert_eq!(plain_run.scans, gz_run.scans);
    }

    #[test]
    fn mzml_reader_handles_empty_scans_extra_arrays_filter_fallback_and_malformed_arrays() {
        // Empty self-closing <binary/> + extra 3rd integer array + Thermo filter string fallback
        let xml_ok = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="1">
      <spectrum index="0" id="scan=1" defaultArrayLength="0">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
        <scanList count="1">
          <scan>
            <cvParam cvRef="MS" accession="MS:1000512" name="filter string" value="FTMS + c NSI d Full ms2 500.25@hcd28.00"/>
          </scan>
        </scanList>
        <binaryDataArrayList count="3">
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array" value=""/>
            <binary/>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float" value=""/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" value=""/>
            <binary></binary>
          </binaryDataArray>
          <binaryDataArray>
            <cvParam cvRef="MS" accession="MS:1000519" name="32-bit integer" value=""/>
            <cvParam cvRef="MS" accession="MS:1000786" name="non-standard data array" value="charge"/>
            <binary>AAAA</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#;
        let run = read_mzml_reader("empty_scan_test", Cursor::new(xml_ok.as_bytes()))
            .expect("empty scan with extra charge array should parse");
        assert_eq!(run.scans.len(), 1);
        assert_eq!(run.scans[0].analyzer, MassAnalyzer::Ftms);
        assert_eq!(run.scans[0].frag, FragMethod::Hcd);
        assert!(run.scans[0].mzs.is_empty());

        // Mismatched m/z (2) vs intensity (1) counts -> Err(InvalidMzMl)
        let mz2 = encode_f64_b64(&[100.0, 200.0], false);
        let int1 = encode_f32_b64(&[500.0], false);
        let xml_mismatch = format!(
            r#"<mzML><run><spectrumList count="1"><spectrum index="0" id="scan=1">
              <cvParam accession="MS:1000511" name="ms level" value="1"/>
              <binaryDataArrayList count="2">
                <binaryDataArray><cvParam accession="MS:1000523"/><cvParam accession="MS:1000514"/><binary>{mz2}</binary></binaryDataArray>
                <binaryDataArray><cvParam accession="MS:1000521"/><cvParam accession="MS:1000515"/><binary>{int1}</binary></binaryDataArray>
              </binaryDataArrayList>
            </spectrum></spectrumList></run></mzML>"#
        );
        assert!(matches!(
            read_mzml_reader("bad", Cursor::new(xml_mismatch.as_bytes())),
            Err(IoError::InvalidMzMl(_))
        ));
    }

    #[test]
    fn read_mzml_reader_rejects_truncated_unclosed_mzml() {
        let truncated_xml = r#"<?xml version="1.0" encoding="utf-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0">
  <run id="r">
    <spectrumList count="2">
      <spectrum index="0" id="scan=1" defaultArrayLength="0">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum" value=""/>
      </spectrum>"#;
        let res = read_mzml_reader("truncated_run", Cursor::new(truncated_xml.as_bytes()));
        assert!(
            matches!(res, Err(IoError::InvalidMzMl(_))),
            "truncated mzML without closing </mzML> must be rejected as InvalidMzMl, got {res:?}"
        );
    }

    #[test]
    fn mzml_reader_uses_stock_detect_peaks_simple_and_preserves_ms1_peak_bounds() {
        let xml = build_comprehensive_mzml();
        let run = read_mzml_reader("profile_ms1_bounds", Cursor::new(xml.as_bytes()))
            .expect("valid mzML should parse");

        let s1 = &run.scans[0];
        assert_eq!(s1.mzs.len(), 1);
        // Stock 5-pt log-quadratic fit on exact Gaussian recovers mu = 500.2536 to < 1e-6 Da
        assert!(
            (s1.mzs[0] - 500.2536).abs() < 1e-6,
            "expected Stock log-quadratic centroid ~500.2536, got {}",
            s1.mzs[0]
        );
        // Stock sums trimmed interior profile points (>> single 50k apex)
        assert!(
            s1.intensities[0] > 100_000.0,
            "expected Stock summed profile intensity > 100000, got {}",
            s1.intensities[0]
        );
        // Real profile base bounds preserved on RawRun for Scan 0 (profile MS1), empty on Scan 1 (centroid MS2)
        let (mins, maxs) = run
            .scan_peak_bounds(0)
            .expect("profile MS1 scan must preserve Stock [mz_min, mz_max] peak bounds");
        assert_eq!(mins.len(), 1);
        assert_eq!(maxs.len(), 1);
        assert!(mins[0] < s1.mzs[0] && maxs[0] > s1.mzs[0]);
        assert!(run.scan_peak_bounds(1).is_none());
    }
}
