use rayon::prelude::*;
use rustc_hash::FxHashMap;
use serde::{Deserialize, Serialize};

use crate::chem::peptide_unmodified_monoisotopic_mass;
use crate::error::CoreError;
use crate::fasta::ProteinArena;
use crate::modifications::{ModificationDef, ModificationRegistry};
use crate::mqpar::{LcmsRunType, MqPar};
use crate::types::{ModId, PeptideId, ProteinId};

pub const SPAN_FLAG_PROTEIN_NTERM: u8 = 0b0000_0001;
pub const SPAN_FLAG_PROTEIN_CTERM: u8 = 0b0000_0010;
pub const SPAN_FLAG_MET_CLIPPED: u8 = 0b0000_0100;

pub const MOD_POS_NTERM: u8 = 254;
pub const MOD_POS_CTERM: u8 = 255;

/// Proteolytic cleavage specificity rules supported by MaxQuant.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Enzyme {
    TrypsinP,
    Trypsin,
    LysCP,
    LysC,
    ArgC,
    GluC,
    AspN,
    ChymotrypsinPlus,
    Unspecific,
}

impl Enzyme {
    pub fn from_mq_name(name: &str) -> Result<Self, CoreError> {
        let trimmed = name.trim();
        let mut norm = String::with_capacity(trimmed.len());
        for ch in trimmed.chars() {
            if !ch.is_whitespace() && ch != '-' && ch != '_' {
                norm.push(ch.to_ascii_lowercase());
            }
        }
        match norm.as_str() {
            "trypsin/p" => Ok(Self::TrypsinP),
            "trypsin" => Ok(Self::Trypsin),
            "lysc/p" => Ok(Self::LysCP),
            "lysc" => Ok(Self::LysC),
            "argc" | "argc/p" => Ok(Self::ArgC),
            "gluc" | "v8de" => Ok(Self::GluC),
            "aspn" => Ok(Self::AspN),
            "chymotrypsin+" | "chymotrypsin" => Ok(Self::ChymotrypsinPlus),
            "unspecific" | "none" => Ok(Self::Unspecific),
            _ => Err(CoreError::UnknownEnzyme(name.to_string())),
        }
    }

    /// Returns `true` if this enzyme cleaves the peptide bond between `seq[cut - 1]` and `seq[cut]`.
    #[inline]
    pub fn cleaves_between(self, prev_aa: u8, next_aa: u8) -> bool {
        match self {
            Self::TrypsinP => prev_aa == b'K' || prev_aa == b'R',
            Self::Trypsin => (prev_aa == b'K' || prev_aa == b'R') && next_aa != b'P',
            Self::LysCP => prev_aa == b'K',
            Self::LysC => prev_aa == b'K' && next_aa != b'P',
            Self::ArgC => prev_aa == b'R' && next_aa != b'P',
            Self::GluC => prev_aa == b'E' || prev_aa == b'D',
            Self::AspN => next_aa == b'D',
            Self::ChymotrypsinPlus => {
                matches!(prev_aa, b'F' | b'Y' | b'W' | b'L' | b'M') && next_aa != b'P'
            }
            Self::Unspecific => true,
        }
    }
}

/// Zero-allocation 12-byte slice descriptor referencing a cleaved peptide inside `ProteinArena`.
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct PeptideSpan {
    pub protein_id: ProteinId,
    pub start: u32,
    pub len: u16,
    pub missed_cleavages: u8,
    pub flags: u8,
}

impl PeptideSpan {
    #[inline]
    pub const fn is_protein_nterm(self) -> bool {
        (self.flags & SPAN_FLAG_PROTEIN_NTERM) != 0
    }

    #[inline]
    pub const fn is_protein_cterm(self) -> bool {
        (self.flags & SPAN_FLAG_PROTEIN_CTERM) != 0
    }

    #[inline]
    pub const fn is_met_clipped(self) -> bool {
        (self.flags & SPAN_FLAG_MET_CLIPPED) != 0
    }

    #[inline]
    pub fn as_bytes(self, arena: &ProteinArena) -> &[u8] {
        let prot_seq = arena.sequence(self.protein_id);
        let s = self.start as usize;
        let e = s.saturating_add(self.len as usize);
        prot_seq.get(s..e).unwrap_or(&[])
    }
}

/// Deduplicated unique peptide sequence with posting list of all source `(ProteinId, start)` occurrences.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct UniquePeptide {
    pub id: PeptideId,
    pub seq_offset: u32,
    pub len: u16,
    pub missed_cleavages: u8,
    pub can_be_protein_nterm: bool,
    pub can_be_protein_cterm: bool,
    pub protein_occurrences: Vec<(ProteinId, u32)>,
}

impl UniquePeptide {
    #[inline]
    pub fn sequence<'a>(&self, arena: &'a ProteinArena) -> &'a [u8] {
        let s = self.seq_offset as usize;
        let e = s.saturating_add(self.len as usize);
        arena.seq_bytes.get(s..e).unwrap_or(&[])
    }

    #[inline]
    pub fn is_decoy(&self, arena: &ProteinArena) -> bool {
        !self.protein_occurrences.is_empty()
            && self
                .protein_occurrences
                .iter()
                .all(|&(pid, _)| arena.protein(pid).map(|p| p.is_decoy).unwrap_or(false))
    }

    #[inline]
    pub fn is_contaminant_only(&self, arena: &ProteinArena) -> bool {
        !self.protein_occurrences.is_empty()
            && self.protein_occurrences.iter().all(|&(pid, _)| {
                arena
                    .protein(pid)
                    .map(|p| p.is_contaminant)
                    .unwrap_or(false)
            })
    }
}

/// Compact 4-byte placement of a single variable modification at residue `pos` (`0..len`),
/// peptide N-terminus (`254`), or peptide C-terminus (`255`).
#[derive(Copy, Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct ModPlacement {
    pub pos: u8,
    pub mod_id: ModId,
}

/// Single mass-sorted candidate modified peptide state referencing `UniquePeptide` and `mod_pool`.
#[derive(Copy, Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModPeptideEntry {
    pub peptide_id: PeptideId,
    pub neutral_mass: f64,
    pub mod_start: u32,
    pub mod_len: u8,
}

/// Configuration for enzymatic digestion, fixed/variable modifications, and TMT/iTRAQ base labels.
#[derive(Clone, Debug)]
pub struct DigestAndModParams {
    pub enzymes: Vec<Enzyme>,
    pub enzyme_mode: u8,
    pub max_missed_cleavages: u8,
    pub min_peptide_len: usize,
    pub max_unspecific_len: usize,
    pub max_peptide_mass: f64,
    pub max_n_mods: u8,
    pub fixed_mods: Vec<ModificationDef>,
    pub variable_mods: Vec<ModificationDef>,
    pub isobaric_internal_delta: Option<f64>,
    pub isobaric_terminal_delta: Option<f64>,
}

impl Default for DigestAndModParams {
    fn default() -> Self {
        Self {
            enzymes: vec![Enzyme::TrypsinP],
            enzyme_mode: 0,
            max_missed_cleavages: 2,
            min_peptide_len: 7,
            max_unspecific_len: 25,
            max_peptide_mass: 4600.0,
            max_n_mods: 5,
            fixed_mods: Vec::new(),
            variable_mods: Vec::new(),
            isobaric_internal_delta: None,
            isobaric_terminal_delta: None,
        }
    }
}

impl DigestAndModParams {
    /// Builds digestion & modification expansion parameters from a parsed `MqPar` parameter group.
    pub fn from_mqpar_group(
        mqpar: &MqPar,
        group_idx: usize,
        registry: &ModificationRegistry,
        first_search: bool,
    ) -> Result<Self, CoreError> {
        let pg = mqpar.parameter_groups.get(group_idx).ok_or_else(|| {
            CoreError::InvalidMqPar(format!(
                "parameter group index {group_idx} out of bounds ({} groups)",
                mqpar.parameter_groups.len()
            ))
        })?;

        let mut enzymes = Vec::with_capacity(pg.enzymes.len().max(1));
        if pg.enzyme_mode == 4 {
            enzymes.push(Enzyme::Unspecific);
        } else if pg.enzymes.is_empty() {
            enzymes.push(Enzyme::TrypsinP);
        } else {
            for name in &pg.enzymes {
                enzymes.push(Enzyme::from_mq_name(name)?);
            }
        }

        let mut fixed_mods = Vec::with_capacity(pg.fixed_modifications.len());
        for title in &pg.fixed_modifications {
            let def = registry
                .get_by_title(title)
                .ok_or_else(|| CoreError::UnknownModification(title.clone()))?;
            fixed_mods.push(def.clone());
        }

        let active_var_names = if first_search && pg.use_var_mods_first_search {
            &pg.var_mods_first_search
        } else {
            &pg.variable_modifications
        };
        let mut variable_mods = Vec::with_capacity(active_var_names.len());
        for title in active_var_names {
            let def = registry
                .get_by_title(title)
                .ok_or_else(|| CoreError::UnknownModification(title.clone()))?;
            if !variable_mods
                .iter()
                .any(|existing: &ModificationDef| existing.id == def.id)
            {
                variable_mods.push(def.clone());
            }
        }

        let (isobaric_internal_delta, isobaric_terminal_delta) = if matches!(
            pg.lcms_run_type,
            LcmsRunType::ReporterIonMs2 | LcmsRunType::ReporterIonMs3
        ) {
            let internal = pg
                .isobaric_labels
                .iter()
                .find(|l| !l.internal_label.is_empty())
                .map(|l| {
                    registry
                        .get_by_title(&l.internal_label)
                        .map(|d| d.delta_mass)
                        .ok_or_else(|| CoreError::UnknownModification(l.internal_label.clone()))
                })
                .transpose()?;

            let terminal = pg
                .isobaric_labels
                .iter()
                .find(|l| !l.terminal_label.is_empty())
                .map(|l| {
                    registry
                        .get_by_title(&l.terminal_label)
                        .map(|d| d.delta_mass)
                        .ok_or_else(|| CoreError::UnknownModification(l.terminal_label.clone()))
                })
                .transpose()?;

            (internal, terminal)
        } else {
            (None, None)
        };

        Ok(Self {
            enzymes,
            enzyme_mode: pg.enzyme_mode,
            max_missed_cleavages: pg.max_missed_cleavages,
            min_peptide_len: mqpar.min_peptide_len,
            max_unspecific_len: 25,
            max_peptide_mass: mqpar.max_peptide_mass,
            max_n_mods: pg.max_n_mods,
            fixed_mods,
            variable_mods,
            isobaric_internal_delta,
            isobaric_terminal_delta,
        })
    }
}

/// Cleaves a single protein sequence into zero-allocation `PeptideSpan`s according to
/// the active enzyme(s), specificity mode, missed-cleavage limit, and N-terminal Met excision rule.
pub fn digest_protein(
    protein_id: ProteinId,
    seq: &[u8],
    enzymes: &[Enzyme],
    enzyme_mode: u8,
    max_missed_cleavages: u8,
    min_peptide_len: usize,
    max_unspecific_len: usize,
) -> Vec<PeptideSpan> {
    let n = seq.len();
    if n < min_peptide_len || min_peptide_len == 0 {
        return Vec::new();
    }

    let starts_with_met = seq.first() == Some(&b'M');
    let is_unspecific = enzyme_mode == 4 || enzymes.contains(&Enzyme::Unspecific);

    if is_unspecific {
        let upper_len = max_unspecific_len.max(min_peptide_len).min(n).min(253);
        let mut out = Vec::new();
        for start in 0..=n - min_peptide_len {
            let max_end = (start + upper_len).min(n);
            for end in (start + min_peptide_len)..=max_end {
                push_span_if_canonical(&mut out, protein_id, seq, start, end, 0, starts_with_met);
            }
        }
        return out;
    }

    let active_enzymes = if enzymes.is_empty() {
        &[Enzyme::TrypsinP][..]
    } else {
        enzymes
    };

    // Build sorted cleavage boundary indices: 0, internal cuts, n
    let mut cuts = Vec::with_capacity(n / 6 + 3);
    cuts.push(0_usize);
    for c in 1..n {
        let prev_aa = seq[c - 1];
        let next_aa = seq[c];
        if active_enzymes
            .iter()
            .any(|enz| enz.cleaves_between(prev_aa, next_aa))
        {
            cuts.push(c);
        }
    }
    cuts.push(n);

    let first_cut_is_1 = cuts.get(1) == Some(&1);
    let mut out = Vec::with_capacity(cuts.len() * (max_missed_cleavages as usize + 1));

    if enzyme_mode == 3 {
        // Semi-specific (free N- or C-terminus): at least one boundary is an enzymatic cut
        let mut is_cut = vec![false; n + 1];
        for &c in &cuts {
            is_cut[c] = true;
        }
        let upper_len = max_unspecific_len.max(min_peptide_len).min(253);

        // N-terminally specific (cut at start, any end)
        for &start in &cuts[..cuts.len() - 1] {
            let max_end = (start + upper_len).min(n);
            let mut internal_cuts = 0_u8;
            for end in (start + 1)..=max_end {
                if end > start + 1 && is_cut[end - 1] {
                    internal_cuts = internal_cuts.saturating_add(1);
                    if internal_cuts > max_missed_cleavages {
                        break;
                    }
                }
                if end - start >= min_peptide_len {
                    push_span_if_canonical(
                        &mut out,
                        protein_id,
                        seq,
                        start,
                        end,
                        internal_cuts,
                        starts_with_met,
                    );
                }
                if start == 0 && starts_with_met && !first_cut_is_1 && end > min_peptide_len {
                    push_span_if_canonical(
                        &mut out,
                        protein_id,
                        seq,
                        1,
                        end,
                        internal_cuts,
                        starts_with_met,
                    );
                }
            }
        }

        // C-terminally specific (non-cut start, cut at end)
        for &end in &cuts[1..] {
            let min_start = end.saturating_sub(upper_len);
            for start in (min_start..=end.saturating_sub(min_peptide_len)).rev() {
                if is_cut[start] || (start == 1 && starts_with_met) {
                    continue;
                }
                let internal_cuts = cuts
                    .iter()
                    .filter(|&&c| c > start && c < end)
                    .count()
                    .min(255) as u8;
                if internal_cuts <= max_missed_cleavages {
                    push_span_if_canonical(
                        &mut out,
                        protein_id,
                        seq,
                        start,
                        end,
                        internal_cuts,
                        starts_with_met,
                    );
                }
            }
        }
        return out;
    }

    // Standard full enzymatic specificity (enzyme_mode == 0)
    for a in 0..(cuts.len() - 1) {
        let start = cuts[a];
        for mc in 0..=max_missed_cleavages {
            let b = a + 1 + (mc as usize);
            if b >= cuts.len() {
                break;
            }
            let end = cuts[b];
            let len = end - start;
            if len >= min_peptide_len && len <= 253 {
                push_span_if_canonical(&mut out, protein_id, seq, start, end, mc, starts_with_met);
            }

            // N-terminal Methionine excision: also emit M-clipped [1..end] as protein N-term
            if start == 0 && starts_with_met && !first_cut_is_1 && end > 1 {
                let clipped_len = end - 1;
                if clipped_len >= min_peptide_len && clipped_len <= 253 {
                    push_span_if_canonical(&mut out, protein_id, seq, 1, end, mc, starts_with_met);
                }
            }
        }
    }

    out
}

#[inline]
fn push_span_if_canonical(
    out: &mut Vec<PeptideSpan>,
    protein_id: ProteinId,
    prot_seq: &[u8],
    start: usize,
    end: usize,
    missed_cleavages: u8,
    starts_with_met: bool,
) {
    let slice = &prot_seq[start..end];
    // Skip peptides containing ambiguous letters (X, B, Z, J) that have no monoisotopic mass
    if peptide_unmodified_monoisotopic_mass(slice).is_none() {
        return;
    }

    let mut flags = 0_u8;
    if start == 0 {
        flags |= SPAN_FLAG_PROTEIN_NTERM;
    } else if start == 1 && starts_with_met {
        flags |= SPAN_FLAG_PROTEIN_NTERM | SPAN_FLAG_MET_CLIPPED;
    }
    if end == prot_seq.len() {
        flags |= SPAN_FLAG_PROTEIN_CTERM;
    }

    out.push(PeptideSpan {
        protein_id,
        start: start as u32,
        len: (end - start) as u16,
        missed_cleavages,
        flags,
    });
}

/// Parallel multi-protein digestion and deduplication into `UniquePeptide` posting lists.
pub fn digest_arena_unique(
    arena: &ProteinArena,
    params: &DigestAndModParams,
) -> Vec<UniquePeptide> {
    let per_protein_spans: Vec<Vec<PeptideSpan>> = arena
        .entries()
        .par_iter()
        .map(|meta| {
            let seq = arena.sequence(meta.id);
            digest_protein(
                meta.id,
                seq,
                &params.enzymes,
                params.enzyme_mode,
                params.max_missed_cleavages,
                params.min_peptide_len,
                params.max_unspecific_len,
            )
        })
        .collect();

    let total_spans: usize = per_protein_spans.iter().map(Vec::len).sum();
    let mut unique: Vec<UniquePeptide> = Vec::with_capacity(total_spans / 2 + 1);
    let mut by_seq: FxHashMap<&[u8], PeptideId> =
        FxHashMap::with_capacity_and_hasher(total_spans / 2 + 1, Default::default());

    for spans in &per_protein_spans {
        for &span in spans {
            let Some(meta) = arena.protein(span.protein_id) else {
                continue;
            };
            let abs_start = meta.offset.saturating_add(span.start);
            let s = abs_start as usize;
            let e = s.saturating_add(span.len as usize);
            let Some(seq_bytes) = arena.seq_bytes.get(s..e) else {
                continue;
            };

            if let Some(&pep_id) = by_seq.get(seq_bytes) {
                if let Some(u) = unique.get_mut(pep_id.0 as usize) {
                    if span.missed_cleavages < u.missed_cleavages {
                        u.missed_cleavages = span.missed_cleavages;
                    }
                    u.can_be_protein_nterm |= span.is_protein_nterm();
                    u.can_be_protein_cterm |= span.is_protein_cterm();
                    let occ = (span.protein_id, span.start);
                    if u.protein_occurrences.last() != Some(&occ) {
                        u.protein_occurrences.push(occ);
                    }
                }
            } else {
                let pep_id = PeptideId(unique.len() as u32);
                by_seq.insert(seq_bytes, pep_id);
                unique.push(UniquePeptide {
                    id: pep_id,
                    seq_offset: abs_start,
                    len: span.len,
                    missed_cleavages: span.missed_cleavages,
                    can_be_protein_nterm: span.is_protein_nterm(),
                    can_be_protein_cterm: span.is_protein_cterm(),
                    protein_occurrences: vec![(span.protein_id, span.start)],
                });
            }
        }
    }

    unique
}

struct ModCandidateSlot {
    pos: u8,
    default_delta: f64,
    options: Vec<(ModId, f64)>,
}

/// Mass-sorted in-memory theoretical modified peptide database index.
#[derive(Clone, Debug, Default)]
pub struct DatabaseIndex {
    pub peptides: Vec<UniquePeptide>,
    pub entries: Vec<ModPeptideEntry>,
    pub mod_pool: Vec<ModPlacement>,
}

impl DatabaseIndex {
    /// Builds the full unique-peptide table and expands all combinatorial variable-PTM
    /// and TMT/iTRAQ base-label displacement states in parallel across all CPU cores.
    pub fn build(arena: &ProteinArena, params: &DigestAndModParams) -> Self {
        let peptides = digest_arena_unique(arena, params);

        let per_pep_expanded: Vec<(Vec<ModPeptideEntry>, Vec<ModPlacement>)> = peptides
            .par_iter()
            .map(|pep| expand_peptide_mod_states(arena, pep, params))
            .collect();

        let total_entries: usize = per_pep_expanded.iter().map(|(e, _)| e.len()).sum();
        let total_mods: usize = per_pep_expanded.iter().map(|(_, m)| m.len()).sum();

        let mut entries = Vec::with_capacity(total_entries);
        let mut mod_pool = Vec::with_capacity(total_mods);

        for (mut loc_entries, loc_mods) in per_pep_expanded {
            let base_offset = mod_pool.len() as u32;
            mod_pool.extend_from_slice(&loc_mods);
            for entry in &mut loc_entries {
                entry.mod_start = entry.mod_start.saturating_add(base_offset);
            }
            entries.extend_from_slice(&loc_entries);
        }

        entries.par_sort_unstable_by(|a, b| {
            a.neutral_mass
                .total_cmp(&b.neutral_mass)
                .then_with(|| a.peptide_id.0.cmp(&b.peptide_id.0))
                .then_with(|| a.mod_start.cmp(&b.mod_start))
        });

        Self {
            peptides,
            entries,
            mod_pool,
        }
    }

    /// Binary-searches `entries` in `O(log N)` time for all candidate modified peptides
    /// with `min_mass <= neutral_mass <= max_mass`.
    pub fn query_mass_range(&self, min_mass: f64, max_mass: f64) -> &[ModPeptideEntry] {
        if min_mass.is_nan() || max_mass.is_nan() || min_mass > max_mass {
            return &[];
        }
        let lo = self
            .entries
            .partition_point(|e| e.neutral_mass.total_cmp(&min_mass).is_lt());
        let hi = self
            .entries
            .partition_point(|e| e.neutral_mass.total_cmp(&max_mass).is_le());
        self.entries.get(lo..hi).unwrap_or(&[])
    }

    #[inline]
    pub fn peptide(&self, id: PeptideId) -> Option<&UniquePeptide> {
        self.peptides.get(id.0 as usize)
    }

    #[inline]
    pub fn peptide_sequence<'a>(&self, arena: &'a ProteinArena, id: PeptideId) -> &'a [u8] {
        self.peptide(id).map(|p| p.sequence(arena)).unwrap_or(&[])
    }

    #[inline]
    pub fn entry_mods(&self, entry: &ModPeptideEntry) -> &[ModPlacement] {
        let s = entry.mod_start as usize;
        let e = s.saturating_add(entry.mod_len as usize);
        self.mod_pool.get(s..e).unwrap_or(&[])
    }
}

fn expand_peptide_mod_states(
    arena: &ProteinArena,
    pep: &UniquePeptide,
    params: &DigestAndModParams,
) -> (Vec<ModPeptideEntry>, Vec<ModPlacement>) {
    let seq = pep.sequence(arena);
    let len = seq.len();
    if len == 0 || len >= MOD_POS_NTERM as usize {
        return (Vec::new(), Vec::new());
    }
    let Some(unmod_mass) = peptide_unmodified_monoisotopic_mass(seq) else {
        return (Vec::new(), Vec::new());
    };

    let first_aa = seq[0];
    let last_aa = seq[len - 1];

    // 1. Apply fixed modifications unconditionally
    let mut core_mass = unmod_mass;
    let mut nterm_fixed = false;
    let mut cterm_fixed = false;
    let mut res_fixed = [false; 254];

    for fmod in &params.fixed_mods {
        if fmod.is_nterm_mod() {
            if fmod.matches_nterm(pep.can_be_protein_nterm, first_aa) {
                core_mass += fmod.delta_mass;
                nterm_fixed = true;
            }
        } else if fmod.is_cterm_mod() {
            if fmod.matches_cterm(pep.can_be_protein_cterm, last_aa) {
                core_mass += fmod.delta_mass;
                cterm_fixed = true;
            }
        } else {
            for (i, &aa) in seq.iter().enumerate() {
                if fmod.matches_residue(aa, i, len) {
                    core_mass += fmod.delta_mass;
                    res_fixed[i] = true;
                }
            }
        }
    }

    // 2. Build variable-modification candidate slots (incorporating TMT/iTRAQ base label defaults)
    let mut slots: Vec<ModCandidateSlot> = Vec::new();

    if !nterm_fixed {
        let default_delta = params.isobaric_terminal_delta.unwrap_or(0.0);
        let mut options = Vec::new();
        for vmod in &params.variable_mods {
            if vmod.is_nterm_mod() && vmod.matches_nterm(pep.can_be_protein_nterm, first_aa) {
                options.push((vmod.id, vmod.delta_mass));
            }
        }
        if options.is_empty() {
            core_mass += default_delta;
        } else {
            slots.push(ModCandidateSlot {
                pos: MOD_POS_NTERM,
                default_delta,
                options,
            });
        }
    }

    for (i, &aa) in seq.iter().enumerate() {
        if res_fixed[i] {
            continue;
        }
        let default_delta = if aa == b'K' {
            params.isobaric_internal_delta.unwrap_or(0.0)
        } else {
            0.0
        };
        let mut options = Vec::new();
        for vmod in &params.variable_mods {
            if !vmod.is_nterm_mod() && !vmod.is_cterm_mod() && vmod.matches_residue(aa, i, len) {
                options.push((vmod.id, vmod.delta_mass));
            }
        }
        if options.is_empty() {
            core_mass += default_delta;
        } else {
            slots.push(ModCandidateSlot {
                pos: i as u8,
                default_delta,
                options,
            });
        }
    }

    if !cterm_fixed {
        let mut options = Vec::new();
        for vmod in &params.variable_mods {
            if vmod.is_cterm_mod() && vmod.matches_cterm(pep.can_be_protein_cterm, last_aa) {
                options.push((vmod.id, vmod.delta_mass));
            }
        }
        if !options.is_empty() {
            slots.push(ModCandidateSlot {
                pos: MOD_POS_CTERM,
                default_delta: 0.0,
                options,
            });
        }
    }

    // Precompute suffix minimum possible mass contribution for branch-and-bound mass pruning
    let mut suffix_min = vec![0.0_f64; slots.len() + 1];
    for i in (0..slots.len()).rev() {
        let slot_min = slots[i]
            .options
            .iter()
            .fold(slots[i].default_delta, |acc, &(_, d)| acc.min(d));
        suffix_min[i] = suffix_min[i + 1] + slot_min;
    }

    if core_mass + suffix_min[0] > params.max_peptide_mass {
        return (Vec::new(), Vec::new());
    }

    let mut out_entries = Vec::new();
    let mut out_mods = Vec::new();
    let mut active_mods = Vec::with_capacity(params.max_n_mods as usize);

    let ctx = ExpansionCtx {
        peptide_id: pep.id,
        max_n_mods: params.max_n_mods as usize,
        max_mass: params.max_peptide_mass,
        slots: &slots,
        suffix_min: &suffix_min,
    };

    dfs_expand_slots(
        &ctx,
        0,
        core_mass,
        &mut active_mods,
        &mut out_entries,
        &mut out_mods,
    );

    (out_entries, out_mods)
}

struct ExpansionCtx<'a> {
    peptide_id: PeptideId,
    max_n_mods: usize,
    max_mass: f64,
    slots: &'a [ModCandidateSlot],
    suffix_min: &'a [f64],
}

fn dfs_expand_slots(
    ctx: &ExpansionCtx<'_>,
    idx: usize,
    running_mass: f64,
    active_mods: &mut Vec<ModPlacement>,
    out_entries: &mut Vec<ModPeptideEntry>,
    out_mods: &mut Vec<ModPlacement>,
) {
    if running_mass + ctx.suffix_min[idx] > ctx.max_mass + 1e-9 {
        return;
    }

    if idx == ctx.slots.len() {
        if running_mass <= ctx.max_mass {
            let mod_start = out_mods.len() as u32;
            let mod_len = active_mods.len() as u8;
            out_mods.extend_from_slice(active_mods);
            out_entries.push(ModPeptideEntry {
                peptide_id: ctx.peptide_id,
                neutral_mass: running_mass,
                mod_start,
                mod_len,
            });
        }
        return;
    }

    let slot = &ctx.slots[idx];

    // Branch 0: slot unmodified by variable PTM (retains TMT/iTRAQ default label if K or N-term)
    dfs_expand_slots(
        ctx,
        idx + 1,
        running_mass + slot.default_delta,
        active_mods,
        out_entries,
        out_mods,
    );

    // Branch 1..=k: variable PTM placed at slot (displacing any TMT/iTRAQ base label on this slot)
    if active_mods.len() < ctx.max_n_mods {
        for &(mod_id, mod_delta) in &slot.options {
            active_mods.push(ModPlacement {
                pos: slot.pos,
                mod_id,
            });
            dfs_expand_slots(
                ctx,
                idx + 1,
                running_mass + mod_delta,
                active_mods,
                out_entries,
                out_mods,
            );
            active_mods.pop();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trypsin_p_vs_trypsin_proline_rule_and_nterm_met_clipping() {
        let canonical = b"MACDKPEFGRWVYIAGHN";

        // Trypsin/P cleaves after K even before P, and after R:
        // cuts at 5 (after K), 10 (after R), 18 (end)
        let spans_tp = digest_protein(ProteinId(0), canonical, &[Enzyme::TrypsinP], 0, 1, 4, 25);
        let seqs_tp: Vec<&[u8]> = spans_tp
            .iter()
            .map(|s| &canonical[s.start as usize..(s.start as usize + s.len as usize)])
            .collect();
        assert!(seqs_tp.contains(&b"MACDK".as_slice()));
        assert!(seqs_tp.contains(&b"ACDK".as_slice()));
        assert!(seqs_tp.contains(&b"PEFGR".as_slice()));
        assert!(seqs_tp.contains(&b"MACDKPEFGR".as_slice()));
        assert!(seqs_tp.contains(&b"ACDKPEFGR".as_slice()));

        let clipped = spans_tp
            .iter()
            .find(|s| &canonical[s.start as usize..(s.start as usize + s.len as usize)] == b"ACDK")
            .expect("missing M-clipped ACDK");
        assert!(clipped.is_protein_nterm());
        assert!(clipped.is_met_clipped());

        // Strict Trypsin does NOT cleave K before P:
        let spans_t = digest_protein(ProteinId(0), canonical, &[Enzyme::Trypsin], 0, 0, 4, 25);
        let seqs_t: Vec<&[u8]> = spans_t
            .iter()
            .map(|s| &canonical[s.start as usize..(s.start as usize + s.len as usize)])
            .collect();
        assert!(!seqs_t.contains(&b"MACDK".as_slice()));
        assert!(!seqs_t.contains(&b"PEFGR".as_slice()));
        assert!(seqs_t.contains(&b"MACDKPEFGR".as_slice()));
        assert!(seqs_t.contains(&b"ACDKPEFGR".as_slice()));
        assert!(seqs_t.contains(&b"WVYIAGHN".as_slice()));
    }

    #[test]
    fn multi_enzyme_modes_aspn_gluc_lysc_chymotrypsin_and_unspecific() {
        assert_eq!(Enzyme::from_mq_name("Trypsin/P").unwrap(), Enzyme::TrypsinP);
        assert_eq!(Enzyme::from_mq_name("Asp-N").unwrap(), Enzyme::AspN);
        assert_eq!(Enzyme::from_mq_name("Glu-C").unwrap(), Enzyme::GluC);
        assert_eq!(Enzyme::from_mq_name("Lys-C/P").unwrap(), Enzyme::LysCP);
        assert_eq!(
            Enzyme::from_mq_name("Chymotrypsin+").unwrap(),
            Enzyme::ChymotrypsinPlus
        );

        let aspn_seq = b"MAAAAADGGGGGDTTTTT";
        let spans_aspn = digest_protein(ProteinId(0), aspn_seq, &[Enzyme::AspN], 0, 0, 5, 25);
        let seqs_aspn: Vec<&[u8]> = spans_aspn
            .iter()
            .map(|s| &aspn_seq[s.start as usize..(s.start as usize + s.len as usize)])
            .collect();
        assert!(seqs_aspn.contains(&b"MAAAAA".as_slice()));
        assert!(seqs_aspn.contains(&b"AAAAA".as_slice()));
        assert!(seqs_aspn.contains(&b"DGGGGG".as_slice()));
        assert!(seqs_aspn.contains(&b"DTTTTT".as_slice()));

        let unspec_seq = b"ACDEFGHIK";
        let spans_unspec =
            digest_protein(ProteinId(0), unspec_seq, &[Enzyme::Unspecific], 4, 0, 7, 8);
        assert_eq!(spans_unspec.len(), 5);
    }

    #[test]
    fn unique_peptide_deduplication_merges_paralog_occurrences_and_nterm_flags() {
        let fasta = "\
>sp|P00001|PARA1_HUMAN Paralog 1
MACDEFGHKWWWWWWWR
>sp|P00002|PARA2_HUMAN Paralog 2
MYYYYYYRACDEFGHKWWWWWWWR
";
        let arena = ProteinArena::from_fasta_str(fasta, Some(r">.*\|(.*)\|"), false, None).unwrap();
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let unique = digest_arena_unique(&arena, &params);
        let shared = unique
            .iter()
            .find(|u| u.sequence(&arena) == b"ACDEFGHK")
            .expect("missing deduplicated ACDEFGHK");

        assert_eq!(
            unique
                .iter()
                .filter(|u| u.sequence(&arena) == b"ACDEFGHK")
                .count(),
            1
        );
        assert_eq!(shared.protein_occurrences.len(), 2);
        assert!(shared.can_be_protein_nterm);
        assert!(!shared.can_be_protein_cterm);
    }

    #[test]
    fn combinatorial_tmt6plex_and_acetyl_displacement_never_stacks_on_same_lysine_or_nterm() {
        let fasta = "\
>sp|P10000|TEST_HUMAN TMT displacement test
MACDEFKGHIKR
";
        let arena = ProteinArena::from_fasta_str(fasta, Some(r">.*\|(.*)\|"), false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();

        let carb_c = reg.get_by_title("Carbamidomethyl (C)").unwrap().clone();
        let ac_k = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let ac_nterm = reg.get_by_title("Acetyl (Protein N-term)").unwrap().clone();
        let tmt_delta = reg.get_by_title("TMT6plex-Lys126").unwrap().delta_mass;

        let params = DigestAndModParams {
            enzymes: vec![Enzyme::TrypsinP],
            enzyme_mode: 0,
            max_missed_cleavages: 1,
            min_peptide_len: 7,
            max_unspecific_len: 25,
            max_peptide_mass: 4600.0,
            max_n_mods: 3,
            fixed_mods: vec![carb_c.clone()],
            variable_mods: vec![ac_k.clone(), ac_nterm.clone()],
            isobaric_internal_delta: Some(tmt_delta),
            isobaric_terminal_delta: Some(tmt_delta),
        };

        let db = DatabaseIndex::build(&arena, &params);

        for pair in db.entries.windows(2) {
            assert!(
                pair[0].neutral_mass <= pair[1].neutral_mass,
                "entries not sorted: {} > {}",
                pair[0].neutral_mass,
                pair[1].neutral_mass
            );
        }

        let pep = db
            .peptides
            .iter()
            .find(|p| p.sequence(&arena) == b"ACDEFKGHIK")
            .expect("missing ACDEFKGHIK");
        let unmod = peptide_unmodified_monoisotopic_mass(b"ACDEFKGHIK").unwrap();

        let pep_entries: Vec<&ModPeptideEntry> = db
            .entries
            .iter()
            .filter(|e| e.peptide_id == pep.id)
            .collect();

        assert_eq!(pep_entries.len(), 8);

        let expected_0_var = unmod + carb_c.delta_mass + 3.0 * tmt_delta;
        let e0 = pep_entries
            .iter()
            .find(|e| e.mod_len == 0)
            .expect("missing 0-var-mod state");
        assert!((e0.neutral_mass - expected_0_var).abs() < 1e-9);

        let expected_1_ack = unmod + carb_c.delta_mass + 2.0 * tmt_delta + ac_k.delta_mass;
        let ack_1_states: Vec<&&ModPeptideEntry> = pep_entries
            .iter()
            .filter(|e| {
                let mods = db.entry_mods(e);
                mods.len() == 1 && mods[0].mod_id == ac_k.id
            })
            .collect();
        assert_eq!(ack_1_states.len(), 2);
        for st in &ack_1_states {
            assert!((st.neutral_mass - expected_1_ack).abs() < 1e-9);
        }

        let expected_all_displaced =
            unmod + carb_c.delta_mass + ac_nterm.delta_mass + 2.0 * ac_k.delta_mass;
        let e3 = pep_entries
            .iter()
            .find(|e| e.mod_len == 3)
            .expect("missing 3-var-mod fully displaced state");
        assert!((e3.neutral_mass - expected_all_displaced).abs() < 1e-9);

        let hit_slice = db.query_mass_range(expected_1_ack - 0.001, expected_1_ack + 0.001);
        assert!(hit_slice
            .iter()
            .any(|e| e.peptide_id == pep.id && e.mod_len == 1));
        for e in &db.entries {
            let in_window = e.neutral_mass >= expected_1_ack - 0.001
                && e.neutral_mass <= expected_1_ack + 0.001;
            assert_eq!(in_window, hit_slice.contains(e));
        }

        // Edge-case mass queries: inverted bounds and NaN must return empty slice safely
        assert!(db.query_mass_range(1500.0, 1400.0).is_empty());
        assert!(db.query_mass_range(f64::NAN, 1500.0).is_empty());
        assert!(db.query_mass_range(1000.0, f64::NAN).is_empty());
    }

    #[test]
    fn semi_specific_cleavage_and_not_cterm_modification_specificity() {
        let seq = b"ACDEFGHKRSTVWYN";
        // SemiSpecific (enzyme_mode == 3) produces non-tryptic internal ends anchored at one cut
        let semi = digest_protein(ProteinId(0), seq, &[Enzyme::TrypsinP], 3, 0, 7, 12);
        let semi_seqs: Vec<&[u8]> = semi
            .iter()
            .map(|s| &seq[s.start as usize..(s.start as usize + s.len as usize)])
            .collect();
        // N-terminally specific "ACDEFGH" (len 7, ends before K) and C-terminally specific "CDEFGHK" (len 7, ends at K)
        assert!(semi_seqs.contains(&b"ACDEFGH".as_slice()));
        assert!(semi_seqs.contains(&b"CDEFGHK".as_slice()));

        // NotCterm modification on K must modify internal K (idx 5 of "ACDEFKGHIK") but NOT C-terminal K (idx 9)
        let fasta = ">sp|P20000|NOTCTERM_HUMAN\nACDEFKGHIK\n";
        let arena = ProteinArena::from_fasta_str(fasta, Some(r">.*\|(.*)\|"), false, None).unwrap();
        let mut reg = ModificationRegistry::empty();
        reg.load_and_merge_xml(
            r#"<modifications>
                <modification title="GlyGly-NotCterm (K)" composition="H(6) C(4) N(2) O(2)">
                    <position>notCterm</position>
                    <modification_site site="K" />
                </modification>
            </modifications>"#,
        )
        .unwrap();
        let gg = reg.get_by_title("GlyGly-NotCterm (K)").unwrap().clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 7,
            variable_mods: vec![gg.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let mod_entries: Vec<&ModPeptideEntry> =
            db.entries.iter().filter(|e| e.mod_len > 0).collect();
        // Only K at pos 5 can be modified on "ACDEFKGHIK", never C-terminal K at pos 9
        assert_eq!(mod_entries.len(), 1);
        assert_eq!(db.entry_mods(mod_entries[0])[0].pos, 5);
    }
}
