use std::fs;
use std::path::Path;

use quick_xml::events::{BytesStart, Event};
use quick_xml::Reader;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::chem::parse_mq_composition;
use crate::error::CoreError;
use crate::types::ModId;

/// Positional specificity of a post-translational modification or chemical label.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ModPosition {
    Anywhere,
    ProteinNterm,
    ProteinCterm,
    AnyNterm,
    AnyCterm,
    NotCterm,
    NotNterm,
}

impl ModPosition {
    pub fn from_mq_str(raw: &str) -> Result<Self, CoreError> {
        let mut norm = String::with_capacity(raw.len());
        for ch in raw.chars() {
            if !ch.is_whitespace() && ch != '-' && ch != '_' {
                norm.push(ch.to_ascii_lowercase());
            }
        }
        match norm.as_str() {
            "anywhere" => Ok(Self::Anywhere),
            "proteinnterm" => Ok(Self::ProteinNterm),
            "proteincterm" => Ok(Self::ProteinCterm),
            "anynterm" | "nterm" => Ok(Self::AnyNterm),
            "anycterm" | "cterm" => Ok(Self::AnyCterm),
            "notcterm" => Ok(Self::NotCterm),
            "notnterm" => Ok(Self::NotNterm),
            _ => Err(CoreError::Xml(format!(
                "unknown modification position '{raw}'"
            ))),
        }
    }
}

/// Complete definition of a chemical modification or isobaric/SILAC label.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModificationDef {
    pub id: ModId,
    pub title: String,
    pub composition: String,
    pub delta_mass: f64,
    pub position: ModPosition,
    pub sites: Vec<u8>,
    pub neutral_losses: Vec<f64>,
    pub diagnostic_ions: Vec<f64>,
    #[serde(default)]
    pub site_neutral_losses: Vec<(u8, Vec<f64>)>,
    #[serde(default)]
    pub site_diagnostic_ions: Vec<(u8, Vec<f64>)>,
}

impl ModificationDef {
    /// Returns the modification-specific neutral loss masses (`Da`) applicable to residue `aa`
    /// (matching Stock `MqUtil.Mol.Modification::GetSite(aa).neutralloss_collection`).
    #[inline]
    pub fn neutral_losses_for_site(&self, aa: u8) -> &[f64] {
        if let Some((_, losses)) = self.site_neutral_losses.iter().find(|(s, _)| *s == aa) {
            losses.as_slice()
        } else if self.site_neutral_losses.is_empty() {
            self.neutral_losses.as_slice()
        } else {
            &[]
        }
    }

    /// Returns the neutral diagnostic ion masses (`Da`, before `+ MASS_PROTON`) applicable to
    /// residue `aa` (matching Stock `MqUtil [3555] Modification::GetSite(aa).diagnostic_collection`).
    #[inline]
    pub fn diagnostic_ions_for_site(&self, aa: u8) -> &[f64] {
        if let Some((_, diags)) = self.site_diagnostic_ions.iter().find(|(s, _)| *s == aa) {
            diags.as_slice()
        } else if self.site_diagnostic_ions.is_empty() {
            self.diagnostic_ions.as_slice()
        } else {
            &[]
        }
    }

    #[inline]
    pub fn is_nterm_mod(&self) -> bool {
        matches!(
            self.position,
            ModPosition::ProteinNterm | ModPosition::AnyNterm
        )
    }

    #[inline]
    pub fn is_cterm_mod(&self) -> bool {
        matches!(
            self.position,
            ModPosition::ProteinCterm | ModPosition::AnyCterm
        )
    }

    #[inline]
    pub fn matches_nterm(&self, is_protein_nterm: bool, first_aa: u8) -> bool {
        let pos_ok = match self.position {
            ModPosition::AnyNterm => true,
            ModPosition::ProteinNterm => is_protein_nterm,
            _ => false,
        };
        if !pos_ok {
            return false;
        }
        self.sites.is_empty() || self.sites.contains(&b'-') || self.sites.contains(&first_aa)
    }

    #[inline]
    pub fn matches_cterm(&self, is_protein_cterm: bool, last_aa: u8) -> bool {
        let pos_ok = match self.position {
            ModPosition::AnyCterm => true,
            ModPosition::ProteinCterm => is_protein_cterm,
            _ => false,
        };
        if !pos_ok {
            return false;
        }
        self.sites.is_empty() || self.sites.contains(&b'-') || self.sites.contains(&last_aa)
    }

    #[inline]
    pub fn matches_residue(&self, aa: u8, idx_in_pep: usize, pep_len: usize) -> bool {
        let pos_ok = match self.position {
            ModPosition::Anywhere => true,
            ModPosition::NotCterm => idx_in_pep + 1 < pep_len,
            ModPosition::NotNterm => idx_in_pep > 0,
            ModPosition::ProteinNterm
            | ModPosition::ProteinCterm
            | ModPosition::AnyNterm
            | ModPosition::AnyCterm => false,
        };
        pos_ok && self.sites.contains(&aa)
    }
}

/// Registry of standard MaxQuant modifications, custom K-PTMs, isobaric tags, and SILAC labels.
#[derive(Clone, Debug, Default)]
pub struct ModificationRegistry {
    defs: Vec<ModificationDef>,
    by_title: FxHashMap<String, ModId>,
}

impl ModificationRegistry {
    pub fn empty() -> Self {
        Self::default()
    }

    pub fn builtin_defaults() -> Self {
        let mut reg = Self::empty();

        // Standard MaxQuant modifications
        reg.insert_builtin(
            "Carbamidomethyl (C)",
            "H(3) C(2) N O",
            ModPosition::Anywhere,
            b"C",
            &[],
            &[],
        );
        reg.insert_builtin("Oxidation (M)", "O", ModPosition::Anywhere, b"M", &[], &[]);
        reg.insert_builtin(
            "Acetyl (Protein N-term)",
            "H(2) C(2) O",
            ModPosition::ProteinNterm,
            b"-",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Acetyl (N-term)",
            "H(2) C(2) O",
            ModPosition::AnyNterm,
            b"-",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Acetyl (K)",
            "H(2) C(2) O",
            ModPosition::NotCterm,
            b"K",
            &[],
            &["C(7) H(11) O N", "C(7) H(14) O N(2)"],
        );
        reg.insert_builtin(
            "Deamidation (NQ)",
            "H(-1) N(-1) O",
            ModPosition::Anywhere,
            b"NQ",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Deamidation (N)",
            "H(-1) N(-1) O",
            ModPosition::Anywhere,
            b"N",
            &[],
            &[],
        );
        reg.insert_builtin_per_site(
            "Phospho (STY)",
            "H O(3) P",
            ModPosition::Anywhere,
            &[
                (b'S', &["H(3) O(4) P"], &[]),
                (b'T', &["H(3) O(4) P"], &[]),
                (b'Y', &["H(3) O(4) P"], &["C(8) H(10) O(4) N P"]),
            ],
        );
        reg.insert_builtin(
            "Gln->pyro-Glu",
            "H(-3) N(-1)",
            ModPosition::AnyNterm,
            b"Q",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Glu->pyro-Glu",
            "H(-2) O(-1)",
            ModPosition::AnyNterm,
            b"E",
            &[],
            &[],
        );
        for title in [
            "GlyGly (K)",
            "Ubiquitination (K)",
            "Ubiquitination / GlyGly (K)",
        ] {
            reg.insert_builtin(
                title,
                "H(6) C(4) N(2) O(2)",
                ModPosition::Anywhere,
                b"K",
                &[],
                &[],
            );
        }
        reg.insert_builtin(
            "Methyl (KR)",
            "H(2) C",
            ModPosition::Anywhere,
            b"KR",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Dimethyl (KR)",
            "H(4) C(2)",
            ModPosition::Anywhere,
            b"KR",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Trimethyl (K)",
            "H(6) C(3)",
            ModPosition::Anywhere,
            b"K",
            &[],
            &[],
        );

        // Comprehensive Lysine Acylation / K-PTM repertoire
        // Matches Stock MaxQuant `bin/conf/modifications.xml` (`position="notCterm"` for all K-acylations
        // since lysine acylation blocks tryptic cleavage at C-terminal K).
        for title in ["Lactyl (K)", "La (K)"] {
            reg.insert_builtin(
                title,
                "H(4) C(3) O(2)",
                ModPosition::NotCterm,
                b"K",
                &[],
                &[],
            );
        }
        for title in ["2-OHib (K)", "Khib (K)", "2-hydroxyisobutyryl (K)"] {
            reg.insert_builtin(
                title,
                "H(6) C(4) O(2)",
                ModPosition::NotCterm,
                b"K",
                &[],
                &[],
            );
        }
        for title in [
            "Kbhb (K)",
            "beta-hydroxybutyryl (K)",
            "β-hydroxybutyryl (K)",
        ] {
            reg.insert_builtin(
                title,
                "H(6) C(4) O(2)",
                ModPosition::NotCterm,
                b"K",
                &[],
                &[],
            );
        }
        for title in ["Crotonyl (K)", "Crotony(K)", "Kcr (K)"] {
            reg.insert_builtin(title, "H(4) C(4) O", ModPosition::NotCterm, b"K", &[], &[]);
        }
        for title in ["Succinyl (K)", "Succ(K)", "Succinyl(K)"] {
            reg.insert_builtin(
                title,
                "H(4) C(4) O(3)",
                ModPosition::NotCterm,
                b"K",
                &[],
                &[],
            );
        }
        reg.insert_builtin(
            "Malonyl (K)",
            "H(2) C(3) O(3)",
            ModPosition::NotCterm,
            b"K",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Glutaryl (K)",
            "H(6) C(5) O(3)",
            ModPosition::NotCterm,
            b"K",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Propionyl (K)",
            "H(4) C(3) O",
            ModPosition::NotCterm,
            b"K",
            &[],
            &[],
        );
        reg.insert_builtin(
            "Butyryl (K)",
            "H(6) C(4) O",
            ModPosition::NotCterm,
            b"K",
            &[],
            &[],
        );
        reg.insert_builtin("Formyl (K)", "C O", ModPosition::Anywhere, b"K", &[], &[]);
        reg.insert_builtin(
            "Benzoyl (K)",
            "H(4) C(7) O",
            ModPosition::Anywhere,
            b"K",
            &[],
            &[],
        );

        // TMT6plex
        let tmt6_comp = "H(20) C(8) Cx(4) N O(2) Nx";
        for ch in ["126", "127", "128", "129", "130", "131"] {
            reg.insert_builtin(
                &format!("TMT6plex-Lys{ch}"),
                tmt6_comp,
                ModPosition::Anywhere,
                b"K",
                &[],
                &[],
            );
            reg.insert_builtin(
                &format!("TMT6plex-Nter{ch}"),
                tmt6_comp,
                ModPosition::AnyNterm,
                b"-",
                &[],
                &[],
            );
        }

        // TMT10plex & TMT11plex
        for ch in [
            "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131", "131N",
            "131C",
        ] {
            for prefix in ["TMT10plex", "TMT11plex"] {
                reg.insert_builtin(
                    &format!("{prefix}-Lys{ch}"),
                    tmt6_comp,
                    ModPosition::Anywhere,
                    b"K",
                    &[],
                    &[],
                );
                reg.insert_builtin(
                    &format!("{prefix}-Nter{ch}"),
                    tmt6_comp,
                    ModPosition::AnyNterm,
                    b"-",
                    &[],
                    &[],
                );
            }
        }

        // TMTpro (16plex / 18plex)
        let tmtpro_comp = "H(25) C(8) Cx(7) N Nx(2) O(3)";
        for ch in [
            "126", "127N", "127C", "128N", "128C", "129N", "129C", "130N", "130C", "131N", "131C",
            "132N", "132C", "133N", "133C", "134N", "134C", "135N",
        ] {
            for prefix in ["TMTpro", "TMTpro16plex", "TMTpro18plex"] {
                reg.insert_builtin(
                    &format!("{prefix}-Lys{ch}"),
                    tmtpro_comp,
                    ModPosition::Anywhere,
                    b"K",
                    &[],
                    &[],
                );
                reg.insert_builtin(
                    &format!("{prefix}-Nter{ch}"),
                    tmtpro_comp,
                    ModPosition::AnyNterm,
                    b"-",
                    &[],
                    &[],
                );
            }
        }

        // iTRAQ4plex & iTRAQ8plex
        let itraq4_comp = "H(12) C(4) Cx(3) N Nx O";
        for ch in ["114", "115", "116", "117"] {
            reg.insert_builtin(
                &format!("iTRAQ4plex-Lys{ch}"),
                itraq4_comp,
                ModPosition::Anywhere,
                b"K",
                &[],
                &[],
            );
            reg.insert_builtin(
                &format!("iTRAQ4plex-Nter{ch}"),
                itraq4_comp,
                ModPosition::AnyNterm,
                b"-",
                &[],
                &[],
            );
        }
        let itraq8_comp = "H(24) C(7) Cx(7) N(3) Nx O(3)";
        for ch in ["113", "114", "115", "116", "117", "118", "119", "121"] {
            reg.insert_builtin(
                &format!("iTRAQ8plex-Lys{ch}"),
                itraq8_comp,
                ModPosition::Anywhere,
                b"K",
                &[],
                &[],
            );
            reg.insert_builtin(
                &format!("iTRAQ8plex-Nter{ch}"),
                itraq8_comp,
                ModPosition::AnyNterm,
                b"-",
                &[],
                &[],
            );
        }

        // SILAC heavy isotope amino-acid labels
        reg.insert_builtin("Arg6", "C(-6) Cx(6)", ModPosition::Anywhere, b"R", &[], &[]);
        reg.insert_builtin(
            "Arg10",
            "C(-6) Cx(6) N(-4) Nx(4)",
            ModPosition::Anywhere,
            b"R",
            &[],
            &[],
        );
        reg.insert_builtin("Lys4", "H(-4) Hx(4)", ModPosition::Anywhere, b"K", &[], &[]);
        reg.insert_builtin("Lys6", "C(-6) Cx(6)", ModPosition::Anywhere, b"K", &[], &[]);
        reg.insert_builtin(
            "Lys8",
            "C(-6) Cx(6) N(-2) Nx(2)",
            ModPosition::Anywhere,
            b"K",
            &[],
            &[],
        );

        reg
    }

    pub fn builtin_with_custom_kptms() -> Self {
        Self::builtin_defaults()
    }

    pub fn from_xml_str(xml_str: &str) -> Result<Self, CoreError> {
        let mut reg = Self::builtin_defaults();
        reg.load_and_merge_xml(xml_str)?;
        Ok(reg)
    }

    pub fn from_xml_path(path: &Path) -> Result<Self, CoreError> {
        let xml = fs::read_to_string(path).map_err(|source| CoreError::Io {
            path: Some(path.to_path_buf()),
            source,
        })?;
        Self::from_xml_str(&xml)
    }

    fn insert_builtin(
        &mut self,
        title: &str,
        composition: &str,
        position: ModPosition,
        sites: &[u8],
        loss_comps: &[&str],
        diag_comps: &[&str],
    ) {
        let delta_mass = parse_mq_composition(composition).unwrap_or(0.0);
        let neutral_losses: Vec<f64> = loss_comps
            .iter()
            .filter_map(|c| parse_mq_composition(c).ok())
            .collect();
        let diagnostic_ions: Vec<f64> = diag_comps
            .iter()
            .filter_map(|c| parse_mq_composition(c).ok())
            .collect();
        let site_neutral_losses = sites
            .iter()
            .map(|&aa| (aa, neutral_losses.clone()))
            .collect();
        let site_diagnostic_ions = sites
            .iter()
            .map(|&aa| (aa, diagnostic_ions.clone()))
            .collect();
        self.upsert_modification(ModificationDef {
            id: ModId(0),
            title: title.to_string(),
            composition: composition.to_string(),
            delta_mass,
            position,
            sites: sites.to_vec(),
            neutral_losses,
            diagnostic_ions,
            site_neutral_losses,
            site_diagnostic_ions,
        });
    }

    fn insert_builtin_per_site(
        &mut self,
        title: &str,
        composition: &str,
        position: ModPosition,
        site_specs: &[(u8, &[&str], &[&str])],
    ) {
        let delta_mass = parse_mq_composition(composition).unwrap_or(0.0);
        let mut sites = Vec::with_capacity(site_specs.len());
        let mut neutral_losses = Vec::new();
        let mut diagnostic_ions = Vec::new();
        let mut site_neutral_losses = Vec::with_capacity(site_specs.len());
        let mut site_diagnostic_ions = Vec::with_capacity(site_specs.len());
        for &(aa, loss_comps, diag_comps) in site_specs {
            sites.push(aa);
            let mut s_nl = Vec::new();
            for &c in loss_comps {
                if let Ok(m) = parse_mq_composition(c) {
                    push_unique_mass(&mut s_nl, m);
                    push_unique_mass(&mut neutral_losses, m);
                }
            }
            let mut s_dg = Vec::new();
            for &c in diag_comps {
                if let Ok(m) = parse_mq_composition(c) {
                    push_unique_mass(&mut s_dg, m);
                    push_unique_mass(&mut diagnostic_ions, m);
                }
            }
            site_neutral_losses.push((aa, s_nl));
            site_diagnostic_ions.push((aa, s_dg));
        }
        self.upsert_modification(ModificationDef {
            id: ModId(0),
            title: title.to_string(),
            composition: composition.to_string(),
            delta_mass,
            position,
            sites,
            neutral_losses,
            diagnostic_ions,
            site_neutral_losses,
            site_diagnostic_ions,
        });
    }

    fn upsert_modification(&mut self, mut def: ModificationDef) -> ModId {
        if let Some(&existing_id) = self.by_title.get(&def.title) {
            def.id = existing_id;
            if let Some(slot) = self.defs.get_mut(existing_id.0 as usize) {
                *slot = def;
            }
            existing_id
        } else {
            let id = ModId(self.defs.len() as u16);
            def.id = id;
            self.by_title.insert(def.title.clone(), id);
            self.defs.push(def);
            id
        }
    }

    /// Parses an official MaxQuant `modifications.xml` payload atomically and merges/overrides
    /// all `<modification>` entries into this registry, rolling back completely on any XML/formula error.
    pub fn load_and_merge_xml(&mut self, xml_str: &str) -> Result<usize, CoreError> {
        let mut staged = self.clone();
        let count = staged.load_and_merge_xml_in_place(xml_str)?;
        *self = staged;
        Ok(count)
    }

    fn load_and_merge_xml_in_place(&mut self, xml_str: &str) -> Result<usize, CoreError> {
        let xml_clean = xml_str.trim_start_matches('\u{feff}');
        let mut reader = Reader::from_str(xml_clean);

        let mut count = 0_usize;
        let mut cur_mod: Option<PendingMod> = None;
        let mut in_position = false;
        let mut text_buf = String::new();

        loop {
            match reader.read_event()? {
                Event::Start(ref e) => match e.local_name().as_ref() {
                    b"modification" => {
                        cur_mod = Some(PendingMod::from_attrs(e)?);
                    }
                    b"position" if cur_mod.is_some() => {
                        in_position = true;
                        text_buf.clear();
                    }
                    b"modification_site" => {
                        if let Some(ref mut m) = cur_mod {
                            m.enter_site_from_attrs(e)?;
                        }
                    }
                    b"neutralloss" => {
                        if let Some(ref mut m) = cur_mod {
                            if let Some(loss) = parse_comp_or_mass_attr(e)? {
                                m.push_neutral_loss(loss);
                            }
                        }
                    }
                    b"diagnostic" => {
                        if let Some(ref mut m) = cur_mod {
                            if let Some(diag) = parse_comp_or_mass_attr(e)? {
                                m.push_diagnostic_ion(diag);
                            }
                        }
                    }
                    _ => {}
                },
                Event::Empty(ref e) => match e.local_name().as_ref() {
                    b"modification" => {
                        let m = PendingMod::from_attrs(e)?;
                        m.commit_into(self)?;
                        count += 1;
                    }
                    b"modification_site" => {
                        if let Some(ref mut m) = cur_mod {
                            m.enter_site_from_attrs(e)?;
                            m.cur_sites.clear();
                        }
                    }
                    b"neutralloss" => {
                        if let Some(ref mut m) = cur_mod {
                            if let Some(loss) = parse_comp_or_mass_attr(e)? {
                                m.push_neutral_loss(loss);
                            }
                        }
                    }
                    b"diagnostic" => {
                        if let Some(ref mut m) = cur_mod {
                            if let Some(diag) = parse_comp_or_mass_attr(e)? {
                                m.push_diagnostic_ion(diag);
                            }
                        }
                    }
                    _ => {}
                },
                Event::Text(e) if in_position => {
                    text_buf.push_str(&e.unescape()?);
                }
                Event::CData(e) if in_position => {
                    text_buf.push_str(std::str::from_utf8(e.as_ref())?);
                }
                Event::End(ref e) => match e.local_name().as_ref() {
                    b"position" if in_position => {
                        in_position = false;
                        if let Some(ref mut m) = cur_mod {
                            let trimmed = text_buf.trim();
                            if !trimmed.is_empty() {
                                m.position = ModPosition::from_mq_str(trimmed)?;
                            }
                        }
                    }
                    b"modification_site" => {
                        if let Some(ref mut m) = cur_mod {
                            m.cur_sites.clear();
                        }
                    }
                    b"modification" => {
                        if let Some(m) = cur_mod.take() {
                            m.commit_into(self)?;
                            count += 1;
                        }
                    }
                    _ => {}
                },
                Event::Eof => break,
                _ => {}
            }
        }

        Ok(count)
    }

    pub fn get_by_title(&self, title: &str) -> Option<&ModificationDef> {
        let id = *self.by_title.get(title)?;
        self.defs.get(id.0 as usize)
    }

    pub fn get_by_id(&self, id: ModId) -> Option<&ModificationDef> {
        self.defs.get(id.0 as usize)
    }

    pub fn len(&self) -> usize {
        self.defs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.defs.is_empty()
    }

    pub fn iter(&self) -> std::slice::Iter<'_, ModificationDef> {
        self.defs.iter()
    }
}

fn push_unique_mass(vec: &mut Vec<f64>, val: f64) {
    if val != 0.0 && !vec.iter().any(|&x| (x - val).abs() < 1e-9) {
        vec.push(val);
    }
}

fn parse_comp_or_mass_attr(e: &BytesStart<'_>) -> Result<Option<f64>, CoreError> {
    let mut comp_opt: Option<String> = None;
    let mut mass_opt: Option<f64> = None;
    for attr_res in e.attributes() {
        let attr = attr_res?;
        match attr.key.local_name().as_ref() {
            b"composition" => {
                let val = attr.unescape_value()?.trim().to_string();
                if !val.is_empty() {
                    comp_opt = Some(val);
                }
            }
            b"mass" => {
                let val_str = attr.unescape_value()?;
                if let Ok(m) = val_str.trim().parse::<f64>() {
                    mass_opt = Some(m);
                }
            }
            _ => {}
        }
    }
    if let Some(comp) = comp_opt {
        Ok(Some(parse_mq_composition(&comp)?))
    } else {
        Ok(mass_opt)
    }
}

struct PendingMod {
    title: String,
    composition: String,
    explicit_mass: Option<f64>,
    position: ModPosition,
    sites: Vec<u8>,
    cur_sites: Vec<u8>,
    neutral_losses: Vec<f64>,
    diagnostic_ions: Vec<f64>,
    site_neutral_losses: Vec<(u8, Vec<f64>)>,
    site_diagnostic_ions: Vec<(u8, Vec<f64>)>,
}

impl PendingMod {
    fn from_attrs(e: &BytesStart<'_>) -> Result<Self, CoreError> {
        let mut title = String::new();
        let mut composition = String::new();
        let mut explicit_mass = None;
        let mut position = ModPosition::Anywhere;

        for attr_res in e.attributes() {
            let attr = attr_res?;
            match attr.key.local_name().as_ref() {
                b"title" => title = attr.unescape_value()?.trim().to_string(),
                b"composition" => composition = attr.unescape_value()?.trim().to_string(),
                b"mass" | b"delta_mass" => {
                    if let Ok(m) = attr.unescape_value()?.trim().parse::<f64>() {
                        explicit_mass = Some(m);
                    }
                }
                b"position" => {
                    position = ModPosition::from_mq_str(attr.unescape_value()?.trim())?;
                }
                _ => {}
            }
        }

        if title.is_empty() {
            return Err(CoreError::Xml(
                "<modification> element missing 'title' attribute".to_string(),
            ));
        }

        Ok(Self {
            title,
            composition,
            explicit_mass,
            position,
            sites: Vec::new(),
            cur_sites: Vec::new(),
            neutral_losses: Vec::new(),
            diagnostic_ions: Vec::new(),
            site_neutral_losses: Vec::new(),
            site_diagnostic_ions: Vec::new(),
        })
    }

    fn enter_site_from_attrs(&mut self, e: &BytesStart<'_>) -> Result<(), CoreError> {
        self.cur_sites.clear();
        for attr_res in e.attributes() {
            let attr = attr_res?;
            if attr.key.local_name().as_ref() == b"site" {
                let val = attr.unescape_value()?;
                for b in val.trim().bytes() {
                    if !self.sites.contains(&b) {
                        self.sites.push(b);
                    }
                    if !self.cur_sites.contains(&b) {
                        self.cur_sites.push(b);
                    }
                    if !self.site_neutral_losses.iter().any(|(s, _)| *s == b) {
                        self.site_neutral_losses.push((b, Vec::new()));
                    }
                    if !self.site_diagnostic_ions.iter().any(|(s, _)| *s == b) {
                        self.site_diagnostic_ions.push((b, Vec::new()));
                    }
                }
            }
        }
        Ok(())
    }

    fn push_neutral_loss(&mut self, loss: f64) {
        push_unique_mass(&mut self.neutral_losses, loss);
        for &b in &self.cur_sites {
            if let Some((_, vec)) = self.site_neutral_losses.iter_mut().find(|(s, _)| *s == b) {
                push_unique_mass(vec, loss);
            }
        }
    }

    fn push_diagnostic_ion(&mut self, diag: f64) {
        push_unique_mass(&mut self.diagnostic_ions, diag);
        for &b in &self.cur_sites {
            if let Some((_, vec)) = self.site_diagnostic_ions.iter_mut().find(|(s, _)| *s == b) {
                push_unique_mass(vec, diag);
            }
        }
    }

    fn commit_into(mut self, reg: &mut ModificationRegistry) -> Result<(), CoreError> {
        let delta_mass = if !self.composition.is_empty() {
            parse_mq_composition(&self.composition)?
        } else {
            self.explicit_mass.unwrap_or(0.0)
        };
        if self.sites.is_empty() {
            self.sites.push(b'-');
        }
        reg.upsert_modification(ModificationDef {
            id: ModId(0),
            title: self.title,
            composition: self.composition,
            delta_mass,
            position: self.position,
            sites: self.sites,
            neutral_losses: self.neutral_losses,
            diagnostic_ions: self.diagnostic_ions,
            site_neutral_losses: self.site_neutral_losses,
            site_diagnostic_ions: self.site_diagnostic_ions,
        });
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builtin_acetyl_k_defaults_to_not_cterm_matching_stock_modifications_xml() {
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("Acetyl (K)");
        assert_eq!(kac.position, ModPosition::NotCterm);
        let ox = reg.get_by_title("Oxidation (M)").expect("Oxidation (M)");
        assert!(
            ox.neutral_losses.is_empty(),
            "Stock modifications.xml Oxidation (M) has empty <neutralloss_collection />, got {:?}",
            ox.neutral_losses
        );
    }

    #[test]
    fn builtin_defaults_contain_standard_mods_kptms_tmt_itraq_and_silac() {
        let reg = ModificationRegistry::builtin_defaults();

        let required: &[(&str, f64, ModPosition, &[u8])] = &[
            (
                "Carbamidomethyl (C)",
                57.0214637,
                ModPosition::Anywhere,
                b"C",
            ),
            ("Oxidation (M)", 15.9949146, ModPosition::Anywhere, b"M"),
            (
                "Acetyl (Protein N-term)",
                42.0105647,
                ModPosition::ProteinNterm,
                b"-",
            ),
            ("Acetyl (K)", 42.0105647, ModPosition::NotCterm, b"K"),
            ("Deamidation (NQ)", 0.9840156, ModPosition::Anywhere, b"NQ"),
            ("Phospho (STY)", 79.9663309, ModPosition::Anywhere, b"STY"),
            ("Gln->pyro-Glu", -17.0265491, ModPosition::AnyNterm, b"Q"),
            ("Glu->pyro-Glu", -18.0105647, ModPosition::AnyNterm, b"E"),
            ("GlyGly (K)", 114.0429274, ModPosition::Anywhere, b"K"),
            ("Lactyl (K)", 72.0211294, ModPosition::NotCterm, b"K"),
            ("La (K)", 72.0211294, ModPosition::NotCterm, b"K"),
            ("2-OHib (K)", 86.0367794, ModPosition::NotCterm, b"K"),
            ("Khib (K)", 86.0367794, ModPosition::NotCterm, b"K"),
            (
                "2-hydroxyisobutyryl (K)",
                86.0367794,
                ModPosition::NotCterm,
                b"K",
            ),
            ("Kbhb (K)", 86.0367794, ModPosition::NotCterm, b"K"),
            (
                "beta-hydroxybutyryl (K)",
                86.0367794,
                ModPosition::NotCterm,
                b"K",
            ),
            (
                "β-hydroxybutyryl (K)",
                86.0367794,
                ModPosition::NotCterm,
                b"K",
            ),
            ("Crotonyl (K)", 68.0262148, ModPosition::NotCterm, b"K"),
            ("Crotony(K)", 68.0262148, ModPosition::NotCterm, b"K"),
            ("Kcr (K)", 68.0262148, ModPosition::NotCterm, b"K"),
            ("Succinyl (K)", 100.0160440, ModPosition::NotCterm, b"K"),
            ("Succ(K)", 100.0160440, ModPosition::NotCterm, b"K"),
            ("Malonyl (K)", 86.0003939, ModPosition::NotCterm, b"K"),
            ("Glutaryl (K)", 114.0316941, ModPosition::NotCterm, b"K"),
            ("Propionyl (K)", 56.0262148, ModPosition::NotCterm, b"K"),
            ("Butyryl (K)", 70.0418648, ModPosition::NotCterm, b"K"),
            ("Formyl (K)", 27.9949146, ModPosition::Anywhere, b"K"),
            ("Benzoyl (K)", 104.0262148, ModPosition::Anywhere, b"K"),
            ("TMT6plex-Lys126", 229.1629321, ModPosition::Anywhere, b"K"),
            ("TMT6plex-Nter131", 229.1629321, ModPosition::AnyNterm, b"-"),
            (
                "TMT10plex-Lys127N",
                229.1629321,
                ModPosition::Anywhere,
                b"K",
            ),
            (
                "TMT10plex-Nter130C",
                229.1629321,
                ModPosition::AnyNterm,
                b"-",
            ),
            ("TMTpro-Lys126", 304.2071453, ModPosition::Anywhere, b"K"),
            ("TMTpro-Nter135N", 304.2071453, ModPosition::AnyNterm, b"-"),
            (
                "iTRAQ4plex-Lys114",
                144.1020624,
                ModPosition::Anywhere,
                b"K",
            ),
            (
                "iTRAQ4plex-Nter117",
                144.1020624,
                ModPosition::AnyNterm,
                b"-",
            ),
            ("Arg6", 6.0201290, ModPosition::Anywhere, b"R"),
            ("Arg10", 10.0082686, ModPosition::Anywhere, b"R"),
            ("Lys4", 4.0251070, ModPosition::Anywhere, b"K"),
            ("Lys6", 6.0201290, ModPosition::Anywhere, b"K"),
            ("Lys8", 8.0141988, ModPosition::Anywhere, b"K"),
        ];

        for &(title, expected_mass, expected_pos, expected_sites) in required {
            let def = reg
                .get_by_title(title)
                .unwrap_or_else(|| panic!("missing builtin modification '{title}'"));
            assert!(
                (def.delta_mass - expected_mass).abs() < 1e-6,
                "mass mismatch for {title}: got {}, expected {expected_mass}",
                def.delta_mass
            );
            assert_eq!(def.position, expected_pos, "position mismatch for {title}");
            assert_eq!(def.sites, expected_sites, "sites mismatch for {title}");
            assert_eq!(reg.get_by_id(def.id).unwrap().title, title);
        }
    }

    #[test]
    fn load_and_merge_xml_parses_official_modifications_xml_with_losses_and_overrides() {
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="Custom PTM (K)" description="Custom" composition="H(8) C(5) O(2)">
      <position>notCterm</position>
      <modification_site site="K">
         <neutralloss_collection>
            <neutralloss name="H2O" composition="H(2) O" />
         </neutralloss_collection>
         <diagnostic_collection>
            <diagnostic name="Diag126" composition="H(10) C(6) N O" />
         </diagnostic_collection>
      </modification_site>
   </modification>
   <modification title="Acetyl (K)" description="Overridden with diagnostic" composition="H(2) C(2) O">
      <position>anywhere</position>
      <modification_site site="K">
         <diagnostic_collection>
            <diagnostic name="ImmoniumKac" composition="H(13) C(7) N O" />
         </diagnostic_collection>
      </modification_site>
   </modification>
</modifications>"#;

        let mut reg = ModificationRegistry::builtin_defaults();
        let acetyl_orig_id = reg.get_by_title("Acetyl (K)").unwrap().id;
        let before_len = reg.len();

        let merged = reg.load_and_merge_xml(xml).unwrap();
        assert_eq!(merged, 2);
        assert_eq!(reg.len(), before_len + 1);

        let custom = reg.get_by_title("Custom PTM (K)").unwrap();
        assert_eq!(custom.position, ModPosition::NotCterm);
        assert_eq!(custom.sites, b"K");
        assert!((custom.delta_mass - 100.0524295).abs() < 1e-6);
        assert_eq!(custom.neutral_losses.len(), 1);
        assert!((custom.neutral_losses[0] - 18.0105647).abs() < 1e-6);
        assert_eq!(custom.diagnostic_ions.len(), 1);

        let acetyl = reg.get_by_title("Acetyl (K)").unwrap();
        assert_eq!(acetyl.id, acetyl_orig_id);
        assert_eq!(acetyl.diagnostic_ions.len(), 1);
        assert!((acetyl.diagnostic_ions[0] - 127.099714).abs() < 1e-5);
    }

    #[test]
    fn m6_load_and_merge_xml_is_atomic_on_malformed_xml() {
        let bad_xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="AtomicFirst (K)" composition="H(2) C(2) O">
      <position>anywhere</position>
      <modification_site site="K" />
   </modification>
   <modification title="BrokenSecond (K)" composition="INVALID_ELEMENT_XYZ(99)">
      <position>anywhere</position>
      <modification_site site="K" />
   </modification>
</modifications>"#;
        let mut reg = ModificationRegistry::builtin_defaults();
        let orig_len = reg.len();
        assert!(reg.load_and_merge_xml(bad_xml).is_err());
        assert_eq!(
            reg.len(),
            orig_len,
            "failed XML merge must roll back completely"
        );
        assert!(reg.get_by_title("AtomicFirst (K)").is_none());
    }

    #[test]
    fn phospho_sty_emits_site_specific_py_diagnostic_only_on_tyrosine_and_xml_preserves_per_site_ions(
    ) {
        let reg = ModificationRegistry::builtin_defaults();
        let phos = reg.get_by_title("Phospho (STY)").expect("Phospho (STY)");
        // Stock `conf/modifications.xml`: H(3) O(4) P neutral loss (97.9768956 Da) on S, T, AND Y;
        // diagnostic `pY` = C(8) H(10) O(4) N P (215.034770 Da neutral -> 216.042046 Da MH+) ONLY on Y!
        for aa in *b"STY" {
            let nls = phos.neutral_losses_for_site(aa);
            assert_eq!(
                nls.len(),
                1,
                "expected 1 neutral loss for Phospho on {}",
                aa as char
            );
            assert!((nls[0] - 97.9768956).abs() < 1e-4);
        }
        assert!(
            phos.diagnostic_ions_for_site(b'S').is_empty(),
            "Phospho (S) must NOT emit pY diagnostic ion"
        );
        assert!(
            phos.diagnostic_ions_for_site(b'T').is_empty(),
            "Phospho (T) must NOT emit pY diagnostic ion"
        );
        let py_diags = phos.diagnostic_ions_for_site(b'Y');
        assert_eq!(py_diags.len(), 1, "Phospho (Y) must emit pY diagnostic ion");
        assert!(
            (py_diags[0] - 215.0347696).abs() < 1e-4,
            "expected pY neutral mass 215.03477 Da, got {}",
            py_diags[0]
        );

        // Also verify XML parsing preserves per-site <diagnostic_collection> & <neutralloss_collection>
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="Phospho (STY)" composition="H O(3) P">
      <position>anywhere</position>
      <modification_site site="S">
         <neutralloss_collection>
            <neutralloss name="H3O4P" composition="H(3) O(4) P" />
         </neutralloss_collection>
         <diagnostic_collection />
      </modification_site>
      <modification_site site="T">
         <neutralloss_collection>
            <neutralloss name="H3O4P" composition="H(3) O(4) P" />
         </neutralloss_collection>
         <diagnostic_collection />
      </modification_site>
      <modification_site site="Y">
         <neutralloss_collection>
            <neutralloss name="H3O4P" composition="H(3) O(4) P" />
         </neutralloss_collection>
         <diagnostic_collection>
            <diagnostic name="C(8) H(10) O(4) N P" shortname="pY" composition="C(8) H(10) O(4) N P" />
         </diagnostic_collection>
      </modification_site>
   </modification>
</modifications>"#;
        let xml_reg = ModificationRegistry::from_xml_str(xml).expect("parse phospho xml");
        let xp = xml_reg.get_by_title("Phospho (STY)").expect("Phospho");
        assert!(xp.diagnostic_ions_for_site(b'S').is_empty());
        assert!(xp.diagnostic_ions_for_site(b'T').is_empty());
        assert_eq!(xp.diagnostic_ions_for_site(b'Y').len(), 1);
        assert!((xp.diagnostic_ions_for_site(b'Y')[0] - 215.0347696).abs() < 1e-4);
    }
}
