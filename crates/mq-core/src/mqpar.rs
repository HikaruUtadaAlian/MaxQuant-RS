use std::fs;
use std::path::{Path, PathBuf};

use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;
use serde::{Deserialize, Serialize};

use crate::chem::{C13_C12_DIFF, MASS_C, MASS_H, MASS_N, MASS_NX, MASS_PROTON};
use crate::error::CoreError;
use crate::types::Tolerance;

const DEFAULT_ID_PARSE_RULE: &str = r">([^\s]*)";
const DEFAULT_DESC_PARSE_RULE: &str = r">(.*)";

/// FASTA file descriptor and header regex rules from `mqpar.xml`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct FastaFileConfig {
    pub path: PathBuf,
    pub identifier_parse_rule: String,
    pub description_parse_rule: String,
}

impl Default for FastaFileConfig {
    fn default() -> Self {
        Self {
            path: PathBuf::new(),
            identifier_parse_rule: DEFAULT_ID_PARSE_RULE.to_string(),
            description_parse_rule: DEFAULT_DESC_PARSE_RULE.to_string(),
        }
    }
}

/// LC-MS quantification mode (`lcmsRunType` in `mqpar.xml`).
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum LcmsRunType {
    #[default]
    Standard,
    ReporterIonMs2,
    ReporterIonMs3,
}

impl LcmsRunType {
    pub fn from_mq_str(raw: &str) -> Self {
        let s = raw.trim();
        if s.eq_ignore_ascii_case("Reporter MS2")
            || s.eq_ignore_ascii_case("Reporter ion MS2")
            || s.eq_ignore_ascii_case("MS2")
            || s.eq_ignore_ascii_case("R2")
            || s == "1"
        {
            Self::ReporterIonMs2
        } else if s.eq_ignore_ascii_case("Reporter MS3")
            || s.eq_ignore_ascii_case("Reporter ion MS3")
            || s.eq_ignore_ascii_case("MS3")
            || s.eq_ignore_ascii_case("R3")
            || s == "2"
        {
            Self::ReporterIonMs3
        } else {
            // Covers "Standard", "ST", "0", etc.
            Self::Standard
        }
    }
}

/// Single isobaric reporter channel descriptor (`IsobaricLabelInfo` in `mqpar.xml`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct IsobaricLabelInfo {
    pub internal_label: String,
    pub terminal_label: String,
    pub cm2: f64,
    pub cm1: f64,
    pub cp1: f64,
    pub cp2: f64,
    pub tmt_like: bool,
}

impl IsobaricLabelInfo {
    /// Returns the exact monoisotopic reporter-ion target `m/z` for this channel
    /// (supporting TMT6plex, TMT10plex, TMT11plex, TMTpro 16/18plex, iTRAQ4plex, iTRAQ8plex).
    pub fn reporter_target_mz(&self) -> Option<f64> {
        if !self.internal_label.is_empty() {
            if let Some(mz) = lookup_reporter_ion_mz(&self.internal_label) {
                return Some(mz);
            }
        }
        if !self.terminal_label.is_empty() {
            return lookup_reporter_ion_mz(&self.terminal_label);
        }
        None
    }
}

/// Looks up the exact monoisotopic reporter-ion `m/z` from a MaxQuant isobaric label title
/// (e.g. `"TMT6plex-Lys126"`, `"TMT10plex-Nter127C"`, `"TMTpro-Lys135N"`, `"iTRAQ4plex-Lys114"`).
pub fn lookup_reporter_ion_mz(label_name: &str) -> Option<f64> {
    let trimmed = label_name.trim();
    let lower = trimmed.to_ascii_lowercase();
    let dn = MASS_NX - MASS_N;
    let dc = C13_C12_DIFF;

    if lower.contains("itraq") {
        // iTRAQ reporter core: C6 H13 N2+ (neutral C6 H12 N2 + H+) = 113.107325 Da
        let base_113 = 6.0 * MASS_C + 12.0 * MASS_H + 2.0 * MASS_N + MASS_PROTON;
        let tag = extract_channel_suffix(trimmed)?;
        return match tag {
            "113" => Some(base_113),
            "114" => Some(base_113 + dc),
            "115" => Some(base_113 + dc + dn),
            "116" => Some(base_113 + 2.0 * dc + dn),
            "117" => Some(base_113 + 3.0 * dc + dn),
            "118" => Some(base_113 + 3.0 * dc + 2.0 * dn),
            "119" => Some(base_113 + 4.0 * dc + 2.0 * dn),
            "121" => Some(base_113 + 6.0 * dc + 2.0 * dn),
            _ => None,
        };
    }

    if lower.contains("tmt") {
        // TMT & TMTpro reporter core: C8 H16 N+ (neutral C8 H15 N + H+) = 126.127726 Da
        let base_126 = 8.0 * MASS_C + 15.0 * MASS_H + MASS_N + MASS_PROTON;
        let tag = extract_channel_suffix(trimmed)?;
        return match tag {
            "126" => Some(base_126),
            // In TMT6plex, 127 = 127N, 128 = 128C, 129 = 129N, 130 = 130C, 131 = 131N
            "127" | "127N" => Some(base_126 + dn),
            "127C" => Some(base_126 + dc),
            "128N" => Some(base_126 + dc + dn),
            "128" | "128C" => Some(base_126 + 2.0 * dc),
            "129" | "129N" => Some(base_126 + 2.0 * dc + dn),
            "129C" => Some(base_126 + 3.0 * dc),
            "130N" => Some(base_126 + 3.0 * dc + dn),
            "130" | "130C" => Some(base_126 + 4.0 * dc),
            "131" | "131N" => Some(base_126 + 4.0 * dc + dn),
            "131C" => Some(base_126 + 5.0 * dc),
            "132N" => Some(base_126 + 5.0 * dc + dn),
            "132C" => Some(base_126 + 6.0 * dc),
            "133N" => Some(base_126 + 6.0 * dc + dn),
            "133C" => Some(base_126 + 7.0 * dc),
            "134N" => Some(base_126 + 7.0 * dc + dn),
            "134C" => Some(base_126 + 8.0 * dc),
            "135N" | "135" => Some(base_126 + 8.0 * dc + dn),
            _ => None,
        };
    }

    None
}

fn extract_channel_suffix(label: &str) -> Option<&str> {
    let idx = label.find(|c: char| c.is_ascii_digit())?;
    let after_prefix = if let Some(hyphen) = label.rfind('-') {
        &label[hyphen + 1..]
    } else {
        &label[idx..]
    };
    let digit_start = after_prefix.find(|c: char| c.is_ascii_digit())?;
    Some(&after_prefix[digit_start..])
}

/// Parameter group configuring digestion, modifications, tolerances, and labeling.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ParameterGroup {
    pub enzymes: Vec<String>,
    pub enzyme_mode: u8,
    pub max_missed_cleavages: u8,
    pub max_n_mods: u8,
    pub fixed_modifications: Vec<String>,
    pub variable_modifications: Vec<String>,
    pub use_var_mods_first_search: bool,
    pub var_mods_first_search: Vec<String>,
    pub first_search_tol_ppm: f64,
    pub main_search_tol_ppm: f64,
    pub centroid_match_tol_ppm: f64,
    pub centroid_half_width_ppm: f64,
    pub isotope_match_tol_ppm: f64,
    pub isotope_time_correlation: f64,
    pub theor_isotope_correlation: f64,
    pub min_peak_len: usize,
    pub valley_factor: f64,
    pub isotope_valley_factor: f64,
    pub advanced_peak_splitting: bool,
    pub intensity_determination: u8,
    pub lcms_run_type: LcmsRunType,
    pub multiplicity: usize,
    pub silac_labels: Vec<Vec<String>>,
    pub isobaric_labels: Vec<IsobaricLabelInfo>,
}

impl Default for ParameterGroup {
    fn default() -> Self {
        Self {
            enzymes: vec!["Trypsin/P".to_string()],
            enzyme_mode: 0,
            max_missed_cleavages: 2,
            max_n_mods: 5,
            fixed_modifications: Vec::new(),
            variable_modifications: Vec::new(),
            use_var_mods_first_search: false,
            var_mods_first_search: Vec::new(),
            first_search_tol_ppm: 20.0,
            main_search_tol_ppm: 4.5,
            centroid_match_tol_ppm: 8.0,
            centroid_half_width_ppm: 35.0,
            isotope_match_tol_ppm: 2.0,
            isotope_time_correlation: 0.6,
            theor_isotope_correlation: 0.6,
            min_peak_len: 2,
            valley_factor: 1.4,
            isotope_valley_factor: 1.2,
            advanced_peak_splitting: false,
            intensity_determination: 0,
            lcms_run_type: LcmsRunType::Standard,
            multiplicity: 1,
            silac_labels: Vec::new(),
            isobaric_labels: Vec::new(),
        }
    }
}

/// MS/MS analyzer peak-filtering and fragment-matching parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MsmsAnalyzerParams {
    pub match_tolerance: Tolerance,
    pub topx: usize,
    pub window_da: f64,
    pub deisotoping: bool,
    pub deisotoping_tol: Tolerance,
    pub higher_charges: bool,
    pub water_loss: bool,
    pub ammonia_loss: bool,
    pub dependent_losses: bool,
}

impl MsmsAnalyzerParams {
    pub const fn default_ftms() -> Self {
        Self {
            match_tolerance: Tolerance::ppm(20.0),
            topx: 12,
            window_da: 100.0,
            deisotoping: true,
            deisotoping_tol: Tolerance::ppm(7.0),
            higher_charges: true,
            water_loss: true,
            ammonia_loss: true,
            dependent_losses: true,
        }
    }

    pub const fn default_itms() -> Self {
        Self {
            match_tolerance: Tolerance::daltons(0.5),
            topx: 8,
            window_da: 100.0,
            deisotoping: false,
            deisotoping_tol: Tolerance::daltons(0.15),
            higher_charges: true,
            water_loss: true,
            ammonia_loss: true,
            dependent_losses: true,
        }
    }

    pub const fn default_tof() -> Self {
        Self {
            match_tolerance: Tolerance::ppm(40.0),
            topx: 10,
            window_da: 100.0,
            deisotoping: true,
            deisotoping_tol: Tolerance::ppm(10.0),
            higher_charges: true,
            water_loss: true,
            ammonia_loss: true,
            dependent_losses: true,
        }
    }

    pub const fn default_unknown() -> Self {
        Self::default_ftms()
    }
}

/// Analyzer-specific MS/MS parameter bundle (`FTMS`, `ITMS`, `TOF`, `Unknown`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MsmsParamsSet {
    pub ftms: MsmsAnalyzerParams,
    pub itms: MsmsAnalyzerParams,
    pub tof: MsmsAnalyzerParams,
    pub unknown: MsmsAnalyzerParams,
}

impl Default for MsmsParamsSet {
    fn default() -> Self {
        Self {
            ftms: MsmsAnalyzerParams::default_ftms(),
            itms: MsmsAnalyzerParams::default_itms(),
            tof: MsmsAnalyzerParams::default_tof(),
            unknown: MsmsAnalyzerParams::default_unknown(),
        }
    }
}

/// Complete parsed MaxQuant parameter file (`mqpar.xml`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MqPar {
    pub fasta_files: Vec<FastaFileConfig>,
    pub file_paths: Vec<PathBuf>,
    pub experiments: Vec<String>,
    pub fractions: Vec<i32>,
    pub param_group_indices: Vec<usize>,
    pub min_peptide_len: usize,
    pub max_peptide_mass: f64,
    pub peptide_fdr: f64,
    pub protein_fdr: f64,
    pub site_fdr: f64,
    pub min_score_modified: f64,
    pub min_delta_score_modified: f64,
    pub min_score_unmodified: f64,
    pub min_delta_score_unmodified: f64,
    pub include_contaminants: bool,
    pub decoy_mode: String,
    pub special_aas: String,
    pub second_peptides: bool,
    pub match_between_runs: bool,
    pub num_threads: usize,
    pub parameter_groups: Vec<ParameterGroup>,
    pub msms_params: MsmsParamsSet,
}

impl Default for MqPar {
    fn default() -> Self {
        Self {
            fasta_files: Vec::new(),
            file_paths: Vec::new(),
            experiments: Vec::new(),
            fractions: Vec::new(),
            param_group_indices: Vec::new(),
            min_peptide_len: 7,
            max_peptide_mass: 4600.0,
            peptide_fdr: 0.01,
            protein_fdr: 0.01,
            site_fdr: 0.01,
            min_score_modified: 40.0,
            min_delta_score_modified: 6.0,
            min_score_unmodified: 0.0,
            min_delta_score_unmodified: 0.0,
            include_contaminants: true,
            decoy_mode: "revert".to_string(),
            special_aas: "KR".to_string(),
            second_peptides: true,
            match_between_runs: false,
            num_threads: 1,
            parameter_groups: Vec::new(),
            msms_params: MsmsParamsSet::default(),
        }
    }
}

#[derive(Default)]
struct PendingMsmsParams {
    name: String,
    match_tol: Option<f64>,
    match_in_ppm: Option<bool>,
    deiso_tol: Option<f64>,
    deiso_in_ppm: Option<bool>,
    deisotope: Option<bool>,
    topx: Option<usize>,
    window_da: Option<f64>,
    higher_charges: Option<bool>,
    water_loss: Option<bool>,
    ammonia_loss: Option<bool>,
    dependent_losses: Option<bool>,
}

impl PendingMsmsParams {
    fn from_attrs(e: &BytesStart<'_>) -> Result<Self, CoreError> {
        let mut p = Self::default();
        for attr_res in e.attributes() {
            let attr = attr_res?;
            let local = attr.key.local_name();
            let key = std::str::from_utf8(local.as_ref())?;
            let val = attr.unescape_value()?;
            p.apply_kv(key, val.trim());
        }
        Ok(p)
    }

    fn apply_kv(&mut self, key: &str, val: &str) {
        if key.eq_ignore_ascii_case("Name") {
            self.name = val.to_string();
        } else if key.eq_ignore_ascii_case("MatchTolerance") {
            self.match_tol = val.parse().ok();
        } else if key.eq_ignore_ascii_case("MatchToleranceInPpm") {
            self.match_in_ppm = parse_bool(val);
        } else if key.eq_ignore_ascii_case("DeisotopeTolerance") {
            self.deiso_tol = val.parse().ok();
        } else if key.eq_ignore_ascii_case("DeisotopeToleranceInPpm") {
            self.deiso_in_ppm = parse_bool(val);
        } else if key.eq_ignore_ascii_case("Deisotope") {
            self.deisotope = parse_bool(val);
        } else if key.eq_ignore_ascii_case("Topx") {
            self.topx = val.parse().ok();
        } else if key.eq_ignore_ascii_case("TopxInterval") {
            self.window_da = val.parse().ok();
        } else if key.eq_ignore_ascii_case("HigherCharges") {
            self.higher_charges = parse_bool(val);
        } else if key.eq_ignore_ascii_case("IncludeWater") {
            self.water_loss = parse_bool(val);
        } else if key.eq_ignore_ascii_case("IncludeAmmonia") {
            self.ammonia_loss = parse_bool(val);
        } else if key.eq_ignore_ascii_case("DependentLosses") {
            self.dependent_losses = parse_bool(val);
        }
    }

    fn apply_into(self, set: &mut MsmsParamsSet) {
        let target = if self.name.eq_ignore_ascii_case("FTMS") {
            &mut set.ftms
        } else if self.name.eq_ignore_ascii_case("ITMS") {
            &mut set.itms
        } else if self.name.eq_ignore_ascii_case("TOF") {
            &mut set.tof
        } else if self.name.eq_ignore_ascii_case("Unknown") {
            &mut set.unknown
        } else {
            return;
        };

        if let Some(v) = self.match_tol {
            target.match_tolerance.value = v;
        }
        if let Some(in_ppm) = self.match_in_ppm {
            target.match_tolerance.in_ppm = in_ppm;
        }
        if let Some(v) = self.deiso_tol {
            target.deisotoping_tol.value = v;
        }
        if let Some(in_ppm) = self.deiso_in_ppm {
            target.deisotoping_tol.in_ppm = in_ppm;
        }
        if let Some(b) = self.deisotope {
            target.deisotoping = b;
        }
        if let Some(t) = self.topx {
            target.topx = t;
        }
        if let Some(w) = self.window_da {
            target.window_da = w;
        }
        if let Some(b) = self.higher_charges {
            target.higher_charges = b;
        }
        if let Some(b) = self.water_loss {
            target.water_loss = b;
        }
        if let Some(b) = self.ammonia_loss {
            target.ammonia_loss = b;
        }
        if let Some(b) = self.dependent_losses {
            target.dependent_losses = b;
        }
    }
}

fn parse_bool(s: &str) -> Option<bool> {
    if s.eq_ignore_ascii_case("true") || s == "1" {
        Some(true)
    } else if s.eq_ignore_ascii_case("false") || s == "0" {
        Some(false)
    } else {
        None
    }
}

fn parse_enzyme_mode(s: &str) -> Option<u8> {
    if let Ok(n) = s.parse::<u8>() {
        return Some(n);
    }
    if s.eq_ignore_ascii_case("Specific") {
        Some(0)
    } else if s.eq_ignore_ascii_case("SemiSpecific") || s.eq_ignore_ascii_case("Semi-specific") {
        Some(3)
    } else if s.eq_ignore_ascii_case("Unspecific") {
        Some(4)
    } else {
        None
    }
}

fn split_silac_mods(raw: &str) -> Vec<String> {
    raw.split([';', ','])
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(ToOwned::to_owned)
        .collect()
}

impl MqPar {
    pub fn from_xml_path(path: &Path) -> Result<Self, CoreError> {
        let xml = fs::read_to_string(path).map_err(|source| CoreError::Io {
            path: Some(path.to_path_buf()),
            source,
        })?;
        Self::from_xml_str(&xml)
    }

    pub fn from_xml_str(xml_str: &str) -> Result<Self, CoreError> {
        let xml_clean = xml_str.trim_start_matches('\u{feff}');
        let mut reader = Reader::from_str(xml_clean);

        let mut mq = Self::default();
        let mut saw_root = false;
        let mut legacy_id_rule: Option<String> = None;
        let mut legacy_desc_rule: Option<String> = None;
        let mut legacy_fixed_mods: Vec<String> = Vec::new();
        let mut legacy_fasta_paths: Vec<PathBuf> = Vec::new();

        let mut stack: Vec<String> = Vec::new();
        let mut text_buf = String::new();

        let mut cur_fasta: Option<FastaFileConfig> = None;
        let mut cur_pg: Option<ParameterGroup> = None;
        let mut cur_pg_enzymes_pushed = false;
        let mut cur_iso: Option<IsobaricLabelInfo> = None;
        let mut cur_msms: Option<PendingMsmsParams> = None;

        loop {
            match reader.read_event()? {
                Event::Start(ref e) => {
                    let tag = std::str::from_utf8(e.local_name().as_ref())?.to_string();
                    if tag == "MaxQuantParams" {
                        saw_root = true;
                    } else if tag == "FastaFileInfo" {
                        cur_fasta = Some(FastaFileConfig::default());
                    } else if tag == "parameterGroup" {
                        let mut pg = ParameterGroup::default();
                        pg.enzymes.clear();
                        cur_pg_enzymes_pushed = false;
                        cur_pg = Some(pg);
                    } else if tag == "IsobaricLabelInfo" {
                        cur_iso = Some(IsobaricLabelInfo::default());
                    } else if tag == "msmsParams" {
                        cur_msms = Some(PendingMsmsParams::from_attrs(e)?);
                    }
                    text_buf.clear();
                    stack.push(tag);
                }
                Event::Empty(ref e) => {
                    let local = e.local_name();
                    let tag = std::str::from_utf8(local.as_ref())?;
                    if tag == "MaxQuantParams" {
                        saw_root = true;
                    } else if tag == "string" {
                        let parent = stack.last().map(String::as_str).unwrap_or("");
                        if parent == "labelMods" {
                            if let Some(ref mut pg) = cur_pg {
                                pg.silac_labels.push(Vec::new());
                            }
                        } else if parent == "experiments" {
                            mq.experiments.push(String::new());
                        }
                    } else if tag == "msmsParams" {
                        let p = PendingMsmsParams::from_attrs(e)?;
                        p.apply_into(&mut mq.msms_params);
                    }
                }
                Event::Text(e) => {
                    text_buf.push_str(&e.unescape()?);
                }
                Event::CData(e) => {
                    text_buf.push_str(std::str::from_utf8(e.as_ref())?);
                }
                Event::End(ref e) => {
                    let local = e.local_name();
                    let tag = std::str::from_utf8(local.as_ref())?;
                    let _popped = stack.pop();
                    let parent = stack.last().map(String::as_str).unwrap_or("");
                    let val = text_buf.trim();

                    if let Some(ref mut iso) = cur_iso {
                        if tag == "IsobaricLabelInfo" {
                            if let (Some(iso_done), Some(ref mut pg)) =
                                (cur_iso.take(), &mut cur_pg)
                            {
                                pg.isobaric_labels.push(iso_done);
                            }
                        } else if tag == "internalLabel" {
                            iso.internal_label = val.to_string();
                        } else if tag == "terminalLabel" {
                            iso.terminal_label = val.to_string();
                        } else if tag == "correctionFactorM2" || tag == "cm2" {
                            iso.cm2 = val.parse().unwrap_or(0.0);
                        } else if tag == "correctionFactorM1" || tag == "cm1" {
                            iso.cm1 = val.parse().unwrap_or(0.0);
                        } else if tag == "correctionFactorP1" || tag == "cp1" {
                            iso.cp1 = val.parse().unwrap_or(0.0);
                        } else if tag == "correctionFactorP2" || tag == "cp2" {
                            iso.cp2 = val.parse().unwrap_or(0.0);
                        } else if tag == "tmtLike" {
                            iso.tmt_like = parse_bool(val).unwrap_or(false);
                        }
                    } else if let Some(ref mut msms) = cur_msms {
                        if tag == "msmsParams" {
                            if let Some(done) = cur_msms.take() {
                                done.apply_into(&mut mq.msms_params);
                            }
                        } else {
                            msms.apply_kv(tag, val);
                        }
                    } else if let Some(ref mut ff) = cur_fasta {
                        if tag == "FastaFileInfo" {
                            if let Some(done) = cur_fasta.take() {
                                if !done.path.as_os_str().is_empty() {
                                    mq.fasta_files.push(done);
                                }
                            }
                        } else if tag == "fastaFilePath" {
                            ff.path = PathBuf::from(val);
                        } else if tag == "identifierParseRule" && !val.is_empty() {
                            ff.identifier_parse_rule = val.to_string();
                        } else if tag == "descriptionParseRule" && !val.is_empty() {
                            ff.description_parse_rule = val.to_string();
                        } else if tag == "specialAas" && !val.is_empty() {
                            mq.special_aas = val.to_string();
                        }
                    } else if let Some(ref mut pg) = cur_pg {
                        if tag == "parameterGroup" {
                            if let Some(mut done) = cur_pg.take() {
                                if !cur_pg_enzymes_pushed && done.enzyme_mode != 4 {
                                    done.enzymes.push("Trypsin/P".to_string());
                                }
                                mq.parameter_groups.push(done);
                            }
                        } else if tag == "string" {
                            match parent {
                                "enzymes" => {
                                    cur_pg_enzymes_pushed = true;
                                    if !val.is_empty() {
                                        pg.enzymes.push(val.to_string());
                                    }
                                }
                                "fixedModifications" => {
                                    if !val.is_empty() {
                                        pg.fixed_modifications.push(val.to_string());
                                    }
                                }
                                "variableModifications" => {
                                    if !val.is_empty() {
                                        pg.variable_modifications.push(val.to_string());
                                    }
                                }
                                "variableModificationsFirstSearch" => {
                                    if !val.is_empty() {
                                        pg.var_mods_first_search.push(val.to_string());
                                    }
                                }
                                "labelMods" => {
                                    pg.silac_labels.push(split_silac_mods(val));
                                }
                                _ => {}
                            }
                        } else if tag == "enzymeMode" {
                            if let Some(mode) = parse_enzyme_mode(val) {
                                pg.enzyme_mode = mode;
                            }
                        } else if tag == "maxMissedCleavages" {
                            if let Ok(mc) = val.parse() {
                                pg.max_missed_cleavages = mc;
                            }
                        } else if tag == "maxNmods" {
                            if let Ok(mn) = val.parse() {
                                pg.max_n_mods = mn;
                            }
                        } else if tag == "useVarModsFirstSearch"
                            || tag == "firstSearchUseVarMods"
                            || tag == "useVariableModificationsFirstSearch"
                        {
                            if let Some(b) = parse_bool(val) {
                                pg.use_var_mods_first_search = b;
                            }
                        } else if tag == "firstSearchTol" {
                            if let Ok(t) = val.parse() {
                                pg.first_search_tol_ppm = t;
                            }
                        } else if tag == "mainSearchTol" {
                            if let Ok(t) = val.parse() {
                                pg.main_search_tol_ppm = t;
                            }
                        } else if tag == "centroidMatchTol" {
                            if let Ok(t) = val.parse::<f64>() {
                                if t.is_finite() && t > 0.0 {
                                    pg.centroid_match_tol_ppm = t;
                                }
                            }
                        } else if tag == "centroidHalfWidth" {
                            if let Ok(t) = val.parse::<f64>() {
                                if t.is_finite() && t > 0.0 {
                                    pg.centroid_half_width_ppm = t;
                                }
                            }
                        } else if tag == "isotopeMatchTol" {
                            if let Ok(t) = val.parse::<f64>() {
                                if t.is_finite() && t > 0.0 {
                                    pg.isotope_match_tol_ppm = t;
                                }
                            }
                        } else if tag == "isotopeTimeCorrelation" {
                            if let Ok(c) = val.parse::<f64>() {
                                if c.is_finite() {
                                    pg.isotope_time_correlation = c.clamp(0.0, 1.0);
                                }
                            }
                        } else if tag == "theorIsotopeCorrelation" {
                            if let Ok(c) = val.parse::<f64>() {
                                if c.is_finite() {
                                    pg.theor_isotope_correlation = c.clamp(0.0, 1.0);
                                }
                            }
                        } else if tag == "minPeakLen" {
                            if let Ok(n) = val.parse::<usize>() {
                                pg.min_peak_len = n.max(1);
                            }
                        } else if tag == "valleyFactor" {
                            if let Ok(v) = val.parse::<f64>() {
                                if v.is_finite() && v > 1.0 {
                                    pg.valley_factor = v;
                                }
                            }
                        } else if tag == "isotopeValleyFactor" {
                            if let Ok(v) = val.parse::<f64>() {
                                if v.is_finite() && v > 1.0 {
                                    pg.isotope_valley_factor = v;
                                }
                            }
                        } else if tag == "advancedPeakSplitting" {
                            if let Some(b) = parse_bool(val) {
                                pg.advanced_peak_splitting = b;
                            }
                        } else if tag == "intensityDetermination" {
                            if let Ok(mode) = val.parse::<u8>() {
                                if mode <= 3 {
                                    pg.intensity_determination = mode;
                                }
                            }
                        } else if tag == "lcmsRunType" {
                            pg.lcms_run_type = LcmsRunType::from_mq_str(val);
                        } else if tag == "multiplicity" {
                            if let Ok(m) = val.parse() {
                                pg.multiplicity = m;
                            }
                        } else if tag == "specialAas" && !val.is_empty() {
                            mq.special_aas = val.to_string();
                        }
                    } else {
                        // Top-level MaxQuantParams fields
                        match tag {
                            "string" => match parent {
                                "fastaFiles" if !val.is_empty() => {
                                    legacy_fasta_paths.push(PathBuf::from(val));
                                }
                                "filePaths" if !val.is_empty() => {
                                    mq.file_paths.push(PathBuf::from(val));
                                }
                                "experiments" => {
                                    mq.experiments.push(val.to_string());
                                }
                                "fixedModifications" if !val.is_empty() => {
                                    legacy_fixed_mods.push(val.to_string());
                                }
                                _ => {}
                            },
                            "short" | "int" => match parent {
                                "fractions" => {
                                    if let Ok(f) = val.parse() {
                                        mq.fractions.push(f);
                                    }
                                }
                                "paramGroupIndices" => {
                                    if let Ok(idx) = val.parse() {
                                        mq.param_group_indices.push(idx);
                                    }
                                }
                                _ => {}
                            },
                            "identifierParseRule" if !val.is_empty() => {
                                legacy_id_rule = Some(val.to_string());
                            }
                            "descriptionParseRule" if !val.is_empty() => {
                                legacy_desc_rule = Some(val.to_string());
                            }
                            "minPepLen" | "minPeptideLength" => {
                                if let Ok(v) = val.parse() {
                                    mq.min_peptide_len = v;
                                }
                            }
                            "maxPeptideMass" => {
                                if let Ok(v) = val.parse() {
                                    mq.max_peptide_mass = v;
                                }
                            }
                            "peptideFdr" | "psmFdr" => {
                                if let Ok(v) = val.parse() {
                                    mq.peptide_fdr = v;
                                }
                            }
                            "proteinFdr" => {
                                if let Ok(v) = val.parse() {
                                    mq.protein_fdr = v;
                                }
                            }
                            "siteFdr" => {
                                if let Ok(v) = val.parse() {
                                    mq.site_fdr = v;
                                }
                            }
                            "minScoreModifiedPeptides" => {
                                if let Ok(v) = val.parse() {
                                    mq.min_score_modified = v;
                                }
                            }
                            "minDeltaScoreModifiedPeptides" => {
                                if let Ok(v) = val.parse() {
                                    mq.min_delta_score_modified = v;
                                }
                            }
                            "minScoreUnmodifiedPeptides" => {
                                if let Ok(v) = val.parse() {
                                    mq.min_score_unmodified = v;
                                }
                            }
                            "minDeltaScoreUnmodifiedPeptides" => {
                                if let Ok(v) = val.parse() {
                                    mq.min_delta_score_unmodified = v;
                                }
                            }
                            "includeContaminants" => {
                                if let Some(b) = parse_bool(val) {
                                    mq.include_contaminants = b;
                                }
                            }
                            "decoyMode" if !val.is_empty() => {
                                mq.decoy_mode = val.to_string();
                            }
                            "specialAas" => {
                                mq.special_aas = val.to_string();
                            }
                            "secondPeptides" | "secondPeptide" => {
                                if let Some(b) = parse_bool(val) {
                                    mq.second_peptides = b;
                                }
                            }
                            "matchBetweenRuns" => {
                                if let Some(b) = parse_bool(val) {
                                    mq.match_between_runs = b;
                                }
                            }
                            "numThreads" => {
                                if let Ok(n) = val.parse::<usize>() {
                                    mq.num_threads = n.max(1);
                                }
                            }
                            _ => {}
                        }
                    }
                    text_buf.clear();
                }
                Event::Eof => break,
                _ => {}
            }
        }

        if !saw_root {
            return Err(CoreError::InvalidMqPar(
                "missing <MaxQuantParams> root element".to_string(),
            ));
        }

        if !legacy_fasta_paths.is_empty() {
            let id_rule = legacy_id_rule.unwrap_or_else(|| DEFAULT_ID_PARSE_RULE.to_string());
            let desc_rule = legacy_desc_rule.unwrap_or_else(|| DEFAULT_DESC_PARSE_RULE.to_string());
            for path in legacy_fasta_paths {
                mq.fasta_files.push(FastaFileConfig {
                    path,
                    identifier_parse_rule: id_rule.clone(),
                    description_parse_rule: desc_rule.clone(),
                });
            }
        }

        if !legacy_fixed_mods.is_empty() {
            for pg in &mut mq.parameter_groups {
                if pg.fixed_modifications.is_empty() {
                    pg.fixed_modifications.clone_from(&legacy_fixed_mods);
                }
            }
        }

        if mq.parameter_groups.is_empty() {
            let mut pg = ParameterGroup::default();
            if !legacy_fixed_mods.is_empty() {
                pg.fixed_modifications = legacy_fixed_mods;
            }
            mq.parameter_groups.push(pg);
        }

        Ok(mq)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_label_free_st_mqpar_with_ftms_itms_tolerances_and_fdr_cutoffs() {
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles>
      <FastaFileInfo>
         <fastaFilePath>/data/uniprot_human.fasta</fastaFilePath>
         <identifierParseRule>&gt;.*\|(.*)\|</identifierParseRule>
         <descriptionParseRule>&gt;(.*)</descriptionParseRule>
      </FastaFileInfo>
   </fastaFiles>
   <filePaths>
      <string>/data/raw1.mzML</string>
      <string>/data/raw2.mzML</string>
   </filePaths>
   <experiments>
      <string>Exp1</string>
      <string>Exp2</string>
   </experiments>
   <fractions>
      <short>1</short>
      <short>2</short>
   </fractions>
   <paramGroupIndices>
      <int>0</int>
      <int>0</int>
   </paramGroupIndices>
   <minPepLen>7</minPepLen>
   <maxPeptideMass>4600</maxPeptideMass>
   <peptideFdr>0.01</peptideFdr>
   <proteinFdr>0.01</proteinFdr>
   <siteFdr>0.01</siteFdr>
   <minScoreModifiedPeptides>40</minScoreModifiedPeptides>
   <minDeltaScoreModifiedPeptides>6</minDeltaScoreModifiedPeptides>
   <minScoreUnmodifiedPeptides>0</minScoreUnmodifiedPeptides>
   <minDeltaScoreUnmodifiedPeptides>0</minDeltaScoreUnmodifiedPeptides>
   <includeContaminants>true</includeContaminants>
   <decoyMode>revert</decoyMode>
   <specialAas>KR</specialAas>
   <secondPeptides>true</secondPeptides>
   <matchBetweenRuns>true</matchBetweenRuns>
   <numThreads>16</numThreads>
   <parameterGroups>
      <parameterGroup>
         <enzymes>
            <string>Trypsin/P</string>
         </enzymes>
         <enzymeMode>0</enzymeMode>
         <maxMissedCleavages>2</maxMissedCleavages>
         <maxNmods>5</maxNmods>
         <fixedModifications>
            <string>Carbamidomethyl (C)</string>
         </fixedModifications>
         <variableModifications>
            <string>Oxidation (M)</string>
            <string>Acetyl (Protein N-term)</string>
            <string>Lactyl (K)</string>
         </variableModifications>
         <useVarModsFirstSearch>true</useVarModsFirstSearch>
         <variableModificationsFirstSearch>
            <string>Oxidation (M)</string>
         </variableModificationsFirstSearch>
         <firstSearchTol>20</firstSearchTol>
         <mainSearchTol>4.5</mainSearchTol>
         <lcmsRunType>ST</lcmsRunType>
         <multiplicity>1</multiplicity>
      </parameterGroup>
   </parameterGroups>
   <msmsParamsArray>
      <msmsParams>
         <Name>FTMS</Name>
         <MatchTolerance>20</MatchTolerance>
         <MatchToleranceInPpm>true</MatchToleranceInPpm>
         <DeisotopeTolerance>7</DeisotopeTolerance>
         <DeisotopeToleranceInPpm>true</DeisotopeToleranceInPpm>
         <Deisotope>true</Deisotope>
         <Topx>12</Topx>
         <TopxInterval>100</TopxInterval>
         <HigherCharges>true</HigherCharges>
         <IncludeWater>true</IncludeWater>
         <IncludeAmmonia>true</IncludeAmmonia>
         <DependentLosses>true</DependentLosses>
      </msmsParams>
      <msmsParams>
         <Name>ITMS</Name>
         <MatchTolerance>0.5</MatchTolerance>
         <MatchToleranceInPpm>false</MatchToleranceInPpm>
         <DeisotopeTolerance>0.15</DeisotopeTolerance>
         <DeisotopeToleranceInPpm>false</DeisotopeToleranceInPpm>
         <Deisotope>false</Deisotope>
         <Topx>8</Topx>
         <TopxInterval>100</TopxInterval>
         <HigherCharges>false</HigherCharges>
         <IncludeWater>true</IncludeWater>
         <IncludeAmmonia>false</IncludeAmmonia>
         <DependentLosses>true</DependentLosses>
      </msmsParams>
   </msmsParamsArray>
</MaxQuantParams>"#;

        let mq = MqPar::from_xml_str(xml).unwrap();
        assert_eq!(mq.fasta_files.len(), 1);
        assert_eq!(
            mq.fasta_files[0].path,
            PathBuf::from("/data/uniprot_human.fasta")
        );
        assert_eq!(mq.fasta_files[0].identifier_parse_rule, ">.*\\|(.*)\\|");
        assert_eq!(mq.file_paths.len(), 2);
        assert_eq!(mq.experiments, vec!["Exp1", "Exp2"]);
        assert_eq!(mq.fractions, vec![1, 2]);
        assert_eq!(mq.param_group_indices, vec![0, 0]);
        assert_eq!(mq.min_peptide_len, 7);
        assert_eq!(mq.max_peptide_mass, 4600.0);
        assert_eq!(mq.peptide_fdr, 0.01);
        assert_eq!(mq.protein_fdr, 0.01);
        assert_eq!(mq.site_fdr, 0.01);
        assert_eq!(mq.min_score_modified, 40.0);
        assert_eq!(mq.min_delta_score_modified, 6.0);
        assert!(mq.include_contaminants);
        assert_eq!(mq.decoy_mode, "revert");
        assert_eq!(mq.special_aas, "KR");
        assert!(mq.second_peptides);
        assert!(mq.match_between_runs);
        assert_eq!(mq.num_threads, 16);

        let pg = &mq.parameter_groups[0];
        assert_eq!(pg.enzymes, vec!["Trypsin/P"]);
        assert_eq!(pg.enzyme_mode, 0);
        assert_eq!(pg.max_missed_cleavages, 2);
        assert_eq!(pg.max_n_mods, 5);
        assert_eq!(pg.fixed_modifications, vec!["Carbamidomethyl (C)"]);
        assert_eq!(
            pg.variable_modifications,
            vec!["Oxidation (M)", "Acetyl (Protein N-term)", "Lactyl (K)"]
        );
        assert!(pg.use_var_mods_first_search);
        assert_eq!(pg.var_mods_first_search, vec!["Oxidation (M)"]);
        assert_eq!(pg.first_search_tol_ppm, 20.0);
        assert_eq!(pg.main_search_tol_ppm, 4.5);
        assert_eq!(pg.lcms_run_type, LcmsRunType::Standard);
        assert_eq!(pg.multiplicity, 1);

        assert_eq!(mq.msms_params.ftms.match_tolerance, Tolerance::ppm(20.0));
        assert_eq!(mq.msms_params.ftms.deisotoping_tol, Tolerance::ppm(7.0));
        assert!(mq.msms_params.ftms.deisotoping);
        assert_eq!(mq.msms_params.ftms.topx, 12);
        assert_eq!(mq.msms_params.ftms.window_da, 100.0);

        assert_eq!(mq.msms_params.itms.match_tolerance, Tolerance::daltons(0.5));
        assert_eq!(
            mq.msms_params.itms.deisotoping_tol,
            Tolerance::daltons(0.15)
        );
        assert!(!mq.msms_params.itms.deisotoping);
        assert_eq!(mq.msms_params.itms.topx, 8);
        assert!(!mq.msms_params.itms.higher_charges);
        assert!(!mq.msms_params.itms.ammonia_loss);
    }

    #[test]
    fn parses_tmt6plex_reporter_ion_ms2_and_silac_multiplicity() {
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <fastaFiles>
      <string>/legacy/ecoli.fasta</string>
   </fastaFiles>
   <identifierParseRule>&gt;([^\s]*)</identifierParseRule>
   <fixedModifications>
      <string>Carbamidomethyl (C)</string>
   </fixedModifications>
   <parameterGroups>
      <parameterGroup>
         <lcmsRunType>Reporter ion MS2</lcmsRunType>
         <variableModifications>
            <string>Acetyl (K)</string>
         </variableModifications>
         <isobaricLabels>
            <IsobaricLabelInfo>
               <internalLabel>TMT6plex-Lys126</internalLabel>
               <terminalLabel>TMT6plex-Nter126</terminalLabel>
               <correctionFactorM2>0</correctionFactorM2>
               <correctionFactorM1>0</correctionFactorM1>
               <correctionFactorP1>6.1</correctionFactorP1>
               <correctionFactorP2>0.2</correctionFactorP2>
               <tmtLike>true</tmtLike>
            </IsobaricLabelInfo>
            <IsobaricLabelInfo>
               <internalLabel>TMT6plex-Lys131</internalLabel>
               <terminalLabel>TMT6plex-Nter131</terminalLabel>
               <correctionFactorM2>0.1</correctionFactorM2>
               <correctionFactorM1>3.2</correctionFactorM1>
               <correctionFactorP1>0</correctionFactorP1>
               <correctionFactorP2>0</correctionFactorP2>
               <tmtLike>true</tmtLike>
            </IsobaricLabelInfo>
         </isobaricLabels>
      </parameterGroup>
      <parameterGroup>
         <lcmsRunType>Standard</lcmsRunType>
         <multiplicity>3</multiplicity>
         <labelMods>
            <string />
            <string>Arg6;Lys4</string>
            <string>Arg10;Lys8</string>
         </labelMods>
      </parameterGroup>
   </parameterGroups>
   <msmsParamsArray>
      <msmsParams Name="FTMS" MatchToleranceInPpm="true" DeisotopeToleranceInPpm="true" Deisotope="true" Topx="10" TopxInterval="100" HigherCharges="true" IncludeWater="true" IncludeAmmonia="true" DependentLosses="true">
         <MatchTolerance>15</MatchTolerance>
         <DeisotopeTolerance>5</DeisotopeTolerance>
      </msmsParams>
   </msmsParamsArray>
</MaxQuantParams>"#;

        let mq = MqPar::from_xml_str(xml).unwrap();
        assert_eq!(mq.fasta_files.len(), 1);
        assert_eq!(mq.fasta_files[0].path, PathBuf::from("/legacy/ecoli.fasta"));
        assert_eq!(mq.fasta_files[0].identifier_parse_rule, ">([^\\s]*)");

        let tmt_pg = &mq.parameter_groups[0];
        assert_eq!(tmt_pg.lcms_run_type, LcmsRunType::ReporterIonMs2);
        assert_eq!(tmt_pg.fixed_modifications, vec!["Carbamidomethyl (C)"]);
        assert_eq!(tmt_pg.isobaric_labels.len(), 2);
        assert_eq!(tmt_pg.isobaric_labels[0].internal_label, "TMT6plex-Lys126");
        assert_eq!(tmt_pg.isobaric_labels[0].cp1, 6.1);
        assert_eq!(tmt_pg.isobaric_labels[0].cp2, 0.2);
        assert!(tmt_pg.isobaric_labels[0].tmt_like);
        assert!(
            (tmt_pg.isobaric_labels[0].reporter_target_mz().unwrap() - 126.127726).abs() < 1e-5
        );
        assert!(
            (tmt_pg.isobaric_labels[1].reporter_target_mz().unwrap() - 131.138180).abs() < 1e-5
        );

        let silac_pg = &mq.parameter_groups[1];
        assert_eq!(silac_pg.multiplicity, 3);
        assert_eq!(
            silac_pg.silac_labels,
            vec![
                Vec::<String>::new(),
                vec!["Arg6".to_string(), "Lys4".to_string()],
                vec!["Arg10".to_string(), "Lys8".to_string()],
            ]
        );

        assert_eq!(mq.msms_params.ftms.match_tolerance, Tolerance::ppm(15.0));
        assert_eq!(mq.msms_params.ftms.topx, 10);

        assert!((lookup_reporter_ion_mz("TMT10plex-Lys127C").unwrap() - 127.131081).abs() < 1e-5);
        assert!((lookup_reporter_ion_mz("TMTpro-Lys135N").unwrap() - 135.151600).abs() < 1e-5);
        assert!((lookup_reporter_ion_mz("iTRAQ4plex-Lys114").unwrap() - 114.110680).abs() < 1e-5);
        assert!((lookup_reporter_ion_mz("iTRAQ8plex-Nter121").unwrap() - 121.121524).abs() < 1e-5);
    }

    #[test]
    fn parses_v275_reporter_ms2_and_xml_tag_aliases() {
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <minPeptideLength>8</minPeptideLength>
   <secondPeptide>False</secondPeptide>
   <parameterGroups>
      <parameterGroup>
         <lcmsRunType>Reporter MS2</lcmsRunType>
         <useVariableModificationsFirstSearch>True</useVariableModificationsFirstSearch>
         <isobaricLabels>
            <IsobaricLabelInfo>
               <internalLabel>TMT6plex-Lys126</internalLabel>
               <terminalLabel>TMT6plex-Nter126</terminalLabel>
               <tmtLike>True</tmtLike>
            </IsobaricLabelInfo>
         </isobaricLabels>
      </parameterGroup>
      <parameterGroup>
         <lcmsRunType>Reporter MS3</lcmsRunType>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#;
        let mq = MqPar::from_xml_str(xml).unwrap();
        assert_eq!(mq.min_peptide_len, 8);
        assert!(!mq.second_peptides);
        assert_eq!(
            mq.parameter_groups[0].lcms_run_type,
            LcmsRunType::ReporterIonMs2
        );
        assert!(mq.parameter_groups[0].use_var_mods_first_search);
        assert_eq!(
            mq.parameter_groups[1].lcms_run_type,
            LcmsRunType::ReporterIonMs3
        );
    }

    #[test]
    fn parses_ms1_3d_feature_detection_parameters_and_uses_stock_8ppm_centroid_default() {
        let default_pg = ParameterGroup::default();
        assert_eq!(
            default_pg.centroid_match_tol_ppm, 8.0,
            "Stock MaxQuant ParameterGroup default centroidMatchTol is 8.0 ppm"
        );
        assert_eq!(default_pg.isotope_match_tol_ppm, 2.0);
        assert_eq!(default_pg.isotope_time_correlation, 0.6);
        assert_eq!(default_pg.theor_isotope_correlation, 0.6);
        assert_eq!(default_pg.min_peak_len, 2);

        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <parameterGroups>
      <parameterGroup>
         <centroidMatchTol>9.5</centroidMatchTol>
         <isotopeMatchTol>2.5</isotopeMatchTol>
         <isotopeTimeCorrelation>0.65</isotopeTimeCorrelation>
         <theorIsotopeCorrelation>0.7</theorIsotopeCorrelation>
         <minPeakLen>3</minPeakLen>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#;
        let mq = MqPar::from_xml_str(xml).unwrap();
        let pg = &mq.parameter_groups[0];
        assert!((pg.centroid_match_tol_ppm - 9.5).abs() < 1e-12);
        assert!((pg.isotope_match_tol_ppm - 2.5).abs() < 1e-12);
        assert!((pg.isotope_time_correlation - 0.65).abs() < 1e-12);
        assert!((pg.theor_isotope_correlation - 0.7).abs() < 1e-12);
        assert_eq!(pg.min_peak_len, 3);
    }

    #[test]
    fn parses_stock_valley_factor_isotope_valley_factor_and_advanced_peak_splitting() {
        let default_pg = ParameterGroup::default();
        assert!((default_pg.valley_factor - 1.4).abs() < 1e-12);
        assert!(
            (default_pg.isotope_valley_factor - 1.2).abs() < 1e-12,
            "Stock MaxQuant default isotopeValleyFactor is 1.2"
        );
        assert!(
            !default_pg.advanced_peak_splitting,
            "Stock MaxQuant default advancedPeakSplitting is False"
        );

        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <parameterGroups>
      <parameterGroup>
         <valleyFactor>1.5</valleyFactor>
         <isotopeValleyFactor>1.25</isotopeValleyFactor>
         <advancedPeakSplitting>True</advancedPeakSplitting>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#;
        let mq = MqPar::from_xml_str(xml).unwrap();
        let pg = &mq.parameter_groups[0];
        assert!((pg.valley_factor - 1.5).abs() < 1e-12);
        assert!((pg.isotope_valley_factor - 1.25).abs() < 1e-12);
        assert!(pg.advanced_peak_splitting);
    }

    #[test]
    fn parses_stock_intensity_determination_and_defaults_to_zero_max_apex() {
        let default_pg = ParameterGroup::default();
        assert_eq!(
            default_pg.intensity_determination, 0,
            "Stock MaxQuant ParameterGroup default intensityDetermination is 0 (Max / apex)"
        );

        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <parameterGroups>
      <parameterGroup>
         <intensityDetermination>2</intensityDetermination>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#;
        let mq = MqPar::from_xml_str(xml).unwrap();
        assert_eq!(mq.parameter_groups[0].intensity_determination, 2);
    }

    #[test]
    fn parses_stock_centroid_half_width_and_defaults_to_35_ppm() {
        let default_pg = ParameterGroup::default();
        assert!(
            (default_pg.centroid_half_width_ppm - 35.0).abs() < 1e-12,
            "Stock MaxQuant ParameterGroup default centroidHalfWidth is 35.0 ppm"
        );

        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<MaxQuantParams>
   <parameterGroups>
      <parameterGroup>
         <centroidHalfWidth>42.5</centroidHalfWidth>
      </parameterGroup>
   </parameterGroups>
</MaxQuantParams>"#;
        let mq = MqPar::from_xml_str(xml).unwrap();
        assert!(
            (mq.parameter_groups[0].centroid_half_width_ppm - 42.5).abs() < 1e-12,
            "Expected parsed centroidHalfWidth=42.5, got {}",
            mq.parameter_groups[0].centroid_half_width_ppm
        );
    }
}
