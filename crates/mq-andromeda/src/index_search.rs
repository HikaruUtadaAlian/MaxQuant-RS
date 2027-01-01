use mq_core::{
    DatabaseIndex, DigestAndModParams, ModPeptideEntry, ModificationRegistry, MsmsAnalyzerParams,
    PeptideId, ProteinArena, ScanNumber, Tolerance,
};
use mq_io::FragMethod;
use mq_ms1::PreparedMs2Spectrum;
use rayon::prelude::*;

use crate::binomial::score_ions_against_spectrum;
use crate::fragments::{
    generate_theoretical_ions_with_diagnostics_into, resolve_entry_mod_state_annotated_into,
    resolve_entry_mod_state_into, FragmentGenConfig, ResolvedModState, TheoreticalIons,
};

const MAX_SLAB_ENTRIES: usize = 128_000;
const MAX_SLAB_GAP_ENTRIES: usize = 16_384;
const INV_BIN_WIDTH: f64 = 50.0; // 0.02 Da quantized fragment m/z bins
const MAX_BIN_INDEX: usize = 300_000; // Covers 0 .. 6000 m/z with overflow clamped safely

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct RawPsmHit {
    pub scan_number: ScanNumber,
    pub mod_peptide_idx: u32,
    pub peptide_id: PeptideId,
    pub score: f64,
    pub delta_score: f64,
    pub matched_peaks: u16,
    pub theo_neutral_mass: f64,
    pub obs_mz: f64,
    pub charge: u8,
    pub is_second_peptide: bool,
}

/// Top-1 PSM hit paired with the optional `loc1` runner-up `mod_peptide_idx`.
pub type HitWithSecond = (RawPsmHit, Option<u32>);

const MAX_SEARCH_CANDIDATES: usize = 10; // Stock `MsLib [422] IL_013b`: `NumberOfCandidates = 10`
const MAX_CALC_HITS: usize = 3; // Stock `MQL [4853] CalcAndromedaScore`: `Math.Min(3, len)`
const MAX_COPIES_PER_MOD_TYPE: u8 = 7; // Stock `MqUtil [2752] ValidModifications`

#[derive(Copy, Clone, Debug)]
struct ScoredCandidate {
    score: f64,
    mod_pep_idx: u32,
    pep_id: PeptideId,
    matched: u16,
    mod_comp_key: u64,
}

#[inline]
fn entry_mod_composition_key(db: &DatabaseIndex, entry: &ModPeptideEntry) -> u64 {
    if entry.mod_len == 0 {
        return 0;
    }
    // Order-independent fingerprint of variable `ModId` counts so positional isomers of the
    // exact same `(peptide_id, modification_counts)` share one slot in Stock's `GetBestN(10)`,
    // while distinct modification types (e.g., `Acetyl (Protein N-term)` vs `Acetyl (K)`) stay distinct.
    let mut key: u64 = 0;
    for mp in db.entry_mods(entry) {
        let h = (mp.mod_id.0 as u64)
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .rotate_left(17)
            | 1;
        key = key.wrapping_add(h);
    }
    key
}

#[inline]
fn valid_modifications(db: &DatabaseIndex, entry: &ModPeptideEntry) -> bool {
    if entry.mod_len <= MAX_COPIES_PER_MOD_TYPE {
        return true;
    }
    let mods = db.entry_mods(entry);
    for (i, mp) in mods.iter().enumerate() {
        let mut cnt: u8 = 1;
        for other in &mods[(i + 1)..] {
            if other.mod_id == mp.mod_id {
                cnt += 1;
                if cnt > MAX_COPIES_PER_MOD_TYPE {
                    return false;
                }
            }
        }
    }
    true
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn candidate_better(
    a_score: f64,
    a_abs_dm: f64,
    a_seq: &[u8],
    a_mod_len: u8,
    a_idx: u32,
    b_score: f64,
    b_abs_dm: f64,
    b_seq: &[u8],
    b_mod_len: u8,
    b_idx: u32,
) -> bool {
    if a_score > b_score + 1e-12 {
        true
    } else if (a_score - b_score).abs() <= 1e-12 {
        // Exact Stock MaxQuant CIL `MsLib [484] AndromedaScore::GetBestN` (`IL_0415..0452`):
        // sorts ascending by `(score, -|theo_mass - prec_mass|, sequence)` then `Array.Reverse` ->
        // highest `score`, then smallest `|theo_mass - prec_mass|`, then lexicographically largest
        // `sequence`, then fewer modifications (`mod_len` ascending, e.g. `1 Dimethyl` over `2 Methyl`).
        if a_abs_dm + 1e-12 < b_abs_dm {
            true
        } else if (a_abs_dm - b_abs_dm).abs() <= 1e-12 {
            match a_seq.cmp(b_seq) {
                std::cmp::Ordering::Greater => true,
                std::cmp::Ordering::Less => false,
                std::cmp::Ordering::Equal => match a_mod_len.cmp(&b_mod_len) {
                    std::cmp::Ordering::Less => true,
                    std::cmp::Ordering::Greater => false,
                    std::cmp::Ordering::Equal => a_idx > b_idx,
                },
            }
        } else {
            false
        }
    } else {
        false
    }
}

struct TopKTracker {
    items: [ScoredCandidate; MAX_SEARCH_CANDIDATES],
    len: usize,
}

impl Default for TopKTracker {
    fn default() -> Self {
        Self {
            items: [ScoredCandidate {
                score: 0.0,
                mod_pep_idx: 0,
                pep_id: PeptideId(0),
                matched: 0,
                mod_comp_key: 0,
            }; MAX_SEARCH_CANDIDATES],
            len: 0,
        }
    }
}

impl TopKTracker {
    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn observe(
        &mut self,
        score: f64,
        mod_pep_idx: u32,
        pep_id: PeptideId,
        matched: usize,
        prec_mass: f64,
        db: &DatabaseIndex,
        arena: &ProteinArena,
    ) {
        if score <= 0.0 {
            return;
        }
        // Fast reject when full and strictly worse than worst kept candidate
        if self.len == MAX_SEARCH_CANDIDATES
            && score + 1e-12 < self.items[MAX_SEARCH_CANDIDATES - 1].score
        {
            return;
        }
        let matched_u16 = matched.min(u16::MAX as usize) as u16;
        let entry = &db.entries[mod_pep_idx as usize];
        let cand_abs_dm = (entry.neutral_mass - prec_mass).abs();
        let cand_mod_len = entry.mod_len;
        let mod_comp_key = entry_mod_composition_key(db, entry);
        let cand_seq = db.peptide_sequence(arena, pep_id);

        // Collapse positional isomers sharing the exact same `(pep_id, mod_comp_key)` to their
        // single best-scoring placement (matching Stock's `AndromedaMonoPeptide` indexing).
        if let Some(existing_pos) = (0..self.len)
            .find(|&i| self.items[i].pep_id == pep_id && self.items[i].mod_comp_key == mod_comp_key)
        {
            let ex = self.items[existing_pos];
            let ex_entry = &db.entries[ex.mod_pep_idx as usize];
            let ex_seq = db.peptide_sequence(arena, ex.pep_id);
            if !candidate_better(
                score,
                cand_abs_dm,
                cand_seq,
                cand_mod_len,
                mod_pep_idx,
                ex.score,
                (ex_entry.neutral_mass - prec_mass).abs(),
                ex_seq,
                ex_entry.mod_len,
                ex.mod_pep_idx,
            ) {
                return;
            }
            for i in existing_pos..(self.len - 1) {
                self.items[i] = self.items[i + 1];
            }
            self.len -= 1;
        } else if self.len == MAX_SEARCH_CANDIDATES {
            let last = self.items[MAX_SEARCH_CANDIDATES - 1];
            let last_entry = &db.entries[last.mod_pep_idx as usize];
            let last_seq = db.peptide_sequence(arena, last.pep_id);
            if !candidate_better(
                score,
                cand_abs_dm,
                cand_seq,
                cand_mod_len,
                mod_pep_idx,
                last.score,
                (last_entry.neutral_mass - prec_mass).abs(),
                last_seq,
                last_entry.mod_len,
                last.mod_pep_idx,
            ) {
                return;
            }
            self.len -= 1;
        }

        let mut ins = self.len;
        while ins > 0 {
            let prev = self.items[ins - 1];
            let prev_entry = &db.entries[prev.mod_pep_idx as usize];
            let prev_seq = db.peptide_sequence(arena, prev.pep_id);
            if candidate_better(
                score,
                cand_abs_dm,
                cand_seq,
                cand_mod_len,
                mod_pep_idx,
                prev.score,
                (prev_entry.neutral_mass - prec_mass).abs(),
                prev_seq,
                prev_entry.mod_len,
                prev.mod_pep_idx,
            ) {
                self.items[ins] = prev;
                ins -= 1;
            } else {
                break;
            }
        }
        self.items[ins] = ScoredCandidate {
            score,
            mod_pep_idx,
            pep_id,
            matched: matched_u16,
            mod_comp_key,
        };
        self.len += 1;
    }

    /// Applies Stock `MQL [5802 / 5800] FilterMultiIdentifications` (`|dm| <= indiv_tol_ppm` &
    /// `ValidModifications`), truncates surviving candidates to Top-3 (`MQL [4853]`), and computes
    /// `Delta score` using exact string equality (`MQL [4838, 4851, 4853, 4925] System.String::Equals`),
    /// also returning the `loc1` runner-up `mod_peptide_idx` when present.
    #[inline]
    fn into_hit_with_second(
        self,
        db: &DatabaseIndex,
        arena: &ProteinArena,
        spec: &PreparedMs2Spectrum,
        indiv_tol_ppm: f64,
    ) -> Option<(RawPsmHit, Option<u32>)> {
        if self.len == 0 {
            return None;
        }
        let max_dm = spec.precursor_neutral_mass * indiv_tol_ppm.max(0.0) * 1e-6;
        let mut surviving = [self.items[0]; MAX_CALC_HITS];
        let mut n_surv = 0_usize;
        for cand in self.items[..self.len].iter().copied() {
            let Some(entry) = db.entries.get(cand.mod_pep_idx as usize) else {
                continue;
            };
            if (entry.neutral_mass - spec.precursor_neutral_mass).abs() > max_dm {
                continue;
            }
            if !valid_modifications(db, entry) {
                continue;
            }
            surviving[n_surv] = cand;
            n_surv += 1;
            if n_surv == MAX_CALC_HITS {
                break;
            }
        }
        if n_surv == 0 || surviving[0].score <= 0.0 {
            return None;
        }
        let best = surviving[0];
        let best_entry = db.entries.get(best.mod_pep_idx as usize)?;
        let best_seq = db.peptide_sequence(arena, best.pep_id);
        let mut second_score = 0.0_f64;
        let mut second_mod_pep_idx: Option<u32> = None;
        for cand in &surviving[1..n_surv] {
            if db.peptide_sequence(arena, cand.pep_id) != best_seq {
                second_score = cand.score;
                second_mod_pep_idx = Some(cand.mod_pep_idx);
                break;
            }
        }
        Some((
            RawPsmHit {
                scan_number: spec.scan_number,
                mod_peptide_idx: best.mod_pep_idx,
                peptide_id: best.pep_id,
                score: best.score,
                delta_score: (best.score - second_score).max(0.0),
                matched_peaks: best.matched,
                theo_neutral_mass: best_entry.neutral_mass,
                obs_mz: spec.precursor_mz,
                charge: spec.precursor_charge,
                is_second_peptide: false,
            },
            second_mod_pep_idx,
        ))
    }
}

#[inline]
fn precursor_entry_range(
    entries: &[ModPeptideEntry],
    prec_mass: f64,
    prec_tol_ppm: f64,
) -> (usize, usize) {
    if prec_mass <= 0.0 || prec_tol_ppm < 0.0 || prec_mass.is_nan() || prec_tol_ppm.is_nan() {
        return (0, 0);
    }
    let dm = prec_mass * prec_tol_ppm * 1e-6;
    let min_m = prec_mass - dm;
    let max_m = prec_mass + dm;
    let lo = entries.partition_point(|e| e.neutral_mass.total_cmp(&min_m).is_lt());
    let hi = entries.partition_point(|e| e.neutral_mass.total_cmp(&max_m).is_le());
    (lo, hi)
}

#[inline]
fn quantize_mz_bin(mz: f64) -> usize {
    if mz <= 0.0 || mz.is_nan() {
        0
    } else {
        let raw = (mz * INV_BIN_WIDTH).floor();
        if raw >= MAX_BIN_INDEX as f64 {
            MAX_BIN_INDEX
        } else {
            raw as usize
        }
    }
}

#[inline]
fn probe_bin_bounds(peak_mz: f64, tol: Tolerance) -> (usize, usize) {
    let (min_ion_mz, max_ion_mz) = if tol.in_ppm {
        let eps = (tol.value * 1e-6).clamp(0.0, 0.5);
        (
            (peak_mz / (1.0 + eps) - 1e-6).max(0.0),
            peak_mz / (1.0 - eps) + 1e-6,
        )
    } else {
        (
            (peak_mz - tol.value - 1e-6).max(0.0),
            peak_mz + tol.value + 1e-6,
        )
    };
    (quantize_mz_bin(min_ion_mz), quantize_mz_bin(max_ion_mz))
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_bruteforce(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
) -> Vec<Option<RawPsmHit>> {
    search_spectra_bruteforce_with_tols(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        None,
        ms2_params,
        is_deisotoped_mh,
    )
}

#[inline]
fn select_zero_score_hit(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    lo: usize,
    hi: usize,
    spec: &PreparedMs2Spectrum,
) -> Option<RawPsmHit> {
    if lo >= hi || hi > db.entries.len() {
        return None;
    }
    let prec_mass = spec.precursor_neutral_mass;
    let mut best_idx = lo;
    let mut best_entry = &db.entries[lo];
    let mut best_abs_dm = (best_entry.neutral_mass - prec_mass).abs();
    let mut best_seq = db.peptide_sequence(arena, best_entry.peptide_id);
    for idx in (lo + 1)..hi {
        let e = &db.entries[idx];
        let abs_dm = (e.neutral_mass - prec_mass).abs();
        let seq = db.peptide_sequence(arena, e.peptide_id);
        if candidate_better(
            0.0,
            abs_dm,
            seq,
            e.mod_len,
            idx as u32,
            0.0,
            best_abs_dm,
            best_seq,
            best_entry.mod_len,
            best_idx as u32,
        ) {
            best_seq = seq;
            best_idx = idx;
            best_entry = e;
            best_abs_dm = abs_dm;
        }
    }
    let entry = best_entry;
    Some(RawPsmHit {
        scan_number: spec.scan_number,
        mod_peptide_idx: best_idx as u32,
        peptide_id: entry.peptide_id,
        score: 0.0,
        delta_score: 0.0,
        matched_peaks: 0,
        theo_neutral_mass: entry.neutral_mass,
        obs_mz: spec.precursor_mz,
        charge: spec.precursor_charge,
        is_second_peptide: false,
    })
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_bruteforce_with_tols(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
) -> Vec<Option<RawPsmHit>> {
    search_spectra_bruteforce_with_options(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        per_spec_tol_ppm,
        ms2_params,
        is_deisotoped_mh,
        false,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_bruteforce_with_options(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
    include_zero_score: bool,
) -> Vec<Option<RawPsmHit>> {
    search_spectra_bruteforce_with_options_and_second(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        per_spec_tol_ppm,
        ms2_params,
        is_deisotoped_mh,
        include_zero_score,
    )
    .into_iter()
    .map(|o| o.map(|(h, _)| h))
    .collect()
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_bruteforce_with_options_and_second(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
    include_zero_score: bool,
) -> Vec<Option<(RawPsmHit, Option<u32>)>> {
    let _ = is_deisotoped_mh;
    spectra
        .par_iter()
        .enumerate()
        .map_init(
            || (ResolvedModState::default(), TheoreticalIons::default()),
            |(mod_state, ions), (spec_idx, spec)| {
                if spec.precursor_neutral_mass <= 0.0 {
                    return None;
                }
                let eff_tol = per_spec_tol_ppm
                    .and_then(|s| s.get(spec_idx).copied())
                    .unwrap_or(prec_tol_ppm);
                let search_tol = prec_tol_ppm.max(eff_tol);
                let (lo, hi) =
                    precursor_entry_range(&db.entries, spec.precursor_neutral_mass, search_tol);
                if lo >= hi {
                    return None;
                }
                if spec.mzs.is_empty() {
                    return if include_zero_score {
                        let (i_lo, i_hi) = precursor_entry_range(
                            &db.entries,
                            spec.precursor_neutral_mass,
                            eff_tol,
                        );
                        select_zero_score_hit(db, arena, i_lo, i_hi, spec).map(|h| (h, None))
                    } else {
                        None
                    };
                }
                let cfg = FragmentGenConfig {
                    frag_method: spec.frag,
                    precursor_charge: spec.precursor_charge,
                    water_loss: ms2_params.water_loss,
                    ammonia_loss: ms2_params.ammonia_loss,
                    dependent_losses: ms2_params.dependent_losses,
                    ms2_deisotoped_to_mh_plus: !ms2_params.higher_charges,
                    use_a2_instead_of_b1: true,
                };

                let mut tracker = TopKTracker::default();
                for (offset, entry) in db.entries[lo..hi].iter().enumerate() {
                    let global_idx = (lo + offset) as u32;
                    let seq = db.peptide_sequence(arena, entry.peptide_id);
                    resolve_entry_mod_state_into(db, arena, params, reg, entry, mod_state);
                    // Stock MaxQuant MsLib `[1300..1301] GetCidQueryMasses` + MqUtil `[3555] AddDiagnosticMassesNoAnnot`
                    // includes internal residue `<diagnostic_collection>` ions in Andromeda scoring.
                    generate_theoretical_ions_with_diagnostics_into(
                        seq,
                        &mod_state.res_deltas,
                        mod_state.nterm_delta,
                        mod_state.cterm_delta,
                        &mod_state.dep_losses,
                        &mod_state.diagnostic_mzs,
                        cfg,
                        ions,
                    );
                    let (score, matched) = score_ions_against_spectrum(
                        &ions.mzs,
                        &ions.dependent_parent,
                        &spec.mzs,
                        &spec.topx_ranks,
                        ms2_params.match_tolerance,
                        ms2_params.topx as i32,
                        ms2_params.window_da,
                        spec.precursor_neutral_mass,
                    );
                    tracker.observe(
                        score,
                        global_idx,
                        entry.peptide_id,
                        matched,
                        spec.precursor_neutral_mass,
                        db,
                        arena,
                    );
                }
                tracker
                    .into_hit_with_second(db, arena, spec, eff_tol)
                    .or_else(|| {
                        if include_zero_score {
                            let (i_lo, i_hi) = precursor_entry_range(
                                &db.entries,
                                spec.precursor_neutral_mass,
                                eff_tol,
                            );
                            select_zero_score_hit(db, arena, i_lo, i_hi, spec).map(|h| (h, None))
                        } else {
                            None
                        }
                    })
            },
        )
        .collect()
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct SlabGroupKey {
    is_etd: bool,
    emit_2plus: bool,
}

/// Partitions `(key, spec_idx, entry_lo, entry_hi, eff_tol)` (sorted by `(key, entry_lo, entry_hi, spec_idx)`)
/// into contiguous slabs where every multi-spectrum slab stays within `max_slab_entries` total entries
/// and never bridges an unqueried entry gap exceeding `max_slab_gap`.
fn partition_keyed_specs_into_bounded_slabs(
    keyed_specs: &[(SlabGroupKey, usize, usize, usize, f64)],
    max_slab_entries: usize,
    max_slab_gap: usize,
) -> Vec<(usize, usize)> {
    if keyed_specs.is_empty() {
        return Vec::new();
    }
    let mut slab_ranges = Vec::new();
    let mut seg_start = 0_usize;
    let mut cur_key = keyed_specs[0].0;
    let mut cur_lo = keyed_specs[0].2;
    let mut cur_hi = keyed_specs[0].3;

    for (i, &(key, _, lo, hi, _)) in keyed_specs.iter().enumerate().skip(1) {
        let merged_hi = cur_hi.max(hi);
        let span = merged_hi.saturating_sub(cur_lo);
        let gap = lo.saturating_sub(cur_hi);
        if key == cur_key && span <= max_slab_entries && gap <= max_slab_gap {
            cur_hi = merged_hi;
        } else {
            slab_ranges.push((seg_start, i));
            seg_start = i;
            cur_key = key;
            cur_lo = lo;
            cur_hi = hi;
        }
    }
    slab_ranges.push((seg_start, keyed_specs.len()));
    slab_ranges
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_indexed(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
) -> Vec<Option<RawPsmHit>> {
    search_spectra_indexed_with_tols(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        None,
        ms2_params,
        is_deisotoped_mh,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_indexed_with_tols(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
) -> Vec<Option<RawPsmHit>> {
    search_spectra_indexed_with_options(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        per_spec_tol_ppm,
        ms2_params,
        is_deisotoped_mh,
        false,
    )
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_indexed_with_options(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
    include_zero_score: bool,
) -> Vec<Option<RawPsmHit>> {
    search_spectra_indexed_with_options_and_second(
        db,
        arena,
        params,
        reg,
        spectra,
        prec_tol_ppm,
        per_spec_tol_ppm,
        ms2_params,
        is_deisotoped_mh,
        include_zero_score,
    )
    .into_iter()
    .map(|o| o.map(|(h, _)| h))
    .collect()
}

#[allow(clippy::too_many_arguments)]
pub fn search_spectra_indexed_with_options_and_second(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spectra: &[PreparedMs2Spectrum],
    prec_tol_ppm: f64,
    per_spec_tol_ppm: Option<&[f64]>,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
    include_zero_score: bool,
) -> Vec<Option<(RawPsmHit, Option<u32>)>> {
    if spectra.is_empty() || db.entries.is_empty() {
        return vec![None; spectra.len()];
    }

    let mut out: Vec<Option<(RawPsmHit, Option<u32>)>> = vec![None; spectra.len()];

    // Group non-empty spectra by `(is_etd, emit_2plus, precursor_mass_slab)`
    let mut keyed_specs: Vec<(SlabGroupKey, usize, usize, usize, f64)> =
        Vec::with_capacity(spectra.len());
    for (spec_idx, spec) in spectra.iter().enumerate() {
        if spec.precursor_neutral_mass <= 0.0 {
            continue;
        }
        let eff_tol = per_spec_tol_ppm
            .and_then(|s| s.get(spec_idx).copied())
            .unwrap_or(prec_tol_ppm);
        let search_tol = prec_tol_ppm.max(eff_tol);
        let (lo, hi) = precursor_entry_range(&db.entries, spec.precursor_neutral_mass, search_tol);
        if lo >= hi {
            continue;
        }
        if spec.mzs.is_empty() {
            if include_zero_score {
                let (i_lo, i_hi) =
                    precursor_entry_range(&db.entries, spec.precursor_neutral_mass, eff_tol);
                out[spec_idx] =
                    select_zero_score_hit(db, arena, i_lo, i_hi, spec).map(|h| (h, None));
            }
            continue;
        }
        let _ = is_deisotoped_mh;
        let is_etd = matches!(spec.frag, FragMethod::Etd);
        let emit_2plus = ms2_params.higher_charges && spec.precursor_charge >= 3;
        keyed_specs.push((
            SlabGroupKey { is_etd, emit_2plus },
            spec_idx,
            lo,
            hi,
            eff_tol,
        ));
    }

    if keyed_specs.is_empty() {
        return out;
    }

    keyed_specs.sort_unstable_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.3.cmp(&b.3))
            .then_with(|| a.1.cmp(&b.1))
    });

    let slab_ranges = partition_keyed_specs_into_bounded_slabs(
        &keyed_specs,
        MAX_SLAB_ENTRIES,
        MAX_SLAB_GAP_ENTRIES,
    );

    let max_q_i32 = (ms2_params.topx.clamp(1, 64)) as i32;

    let slab_results: Vec<Vec<(usize, Option<HitWithSecond>)>> = slab_ranges
        .par_iter()
        .map(|&(g_lo, g_hi)| {
            let group = &keyed_specs[g_lo..g_hi];
            let key = group[0].0;
            let mut entry_lo = usize::MAX;
            let mut entry_hi = 0_usize;
            for &(_, _, lo, hi, _) in group {
                if lo < entry_lo {
                    entry_lo = lo;
                }
                if hi > entry_hi {
                    entry_hi = hi;
                }
            }

            let n_cands = entry_hi - entry_lo;
            let cfg = FragmentGenConfig {
                frag_method: if key.is_etd {
                    FragMethod::Etd
                } else {
                    FragMethod::Hcd
                },
                precursor_charge: if key.emit_2plus { 3 } else { 2 },
                water_loss: ms2_params.water_loss,
                ammonia_loss: ms2_params.ammonia_loss,
                dependent_losses: ms2_params.dependent_losses,
                ms2_deisotoped_to_mh_plus: !key.emit_2plus,
                use_a2_instead_of_b1: true,
            };

            // Build flat candidate theoretical-ion pool + CSR inverted index over primary ions
            let mut ion_mzs_pool: Vec<f64> = Vec::with_capacity(n_cands * 28);
            let mut dep_pool: Vec<i16> = Vec::with_capacity(n_cands * 28);
            let mut cand_ion_slices: Vec<(usize, usize)> = Vec::with_capacity(n_cands);
            let mut bin_pairs: Vec<(u32, u32)> = Vec::with_capacity(n_cands * 16);
            let mut max_bin = 0_usize;

            let mut mod_state = ResolvedModState::default();
            let mut ions = TheoreticalIons::default();
            let mut cand_bins: Vec<u32> = Vec::with_capacity(64);

            for (local_idx, entry) in db.entries[entry_lo..entry_hi].iter().enumerate() {
                let seq = db.peptide_sequence(arena, entry.peptide_id);
                resolve_entry_mod_state_into(db, arena, params, reg, entry, &mut mod_state);
                generate_theoretical_ions_with_diagnostics_into(
                    seq,
                    &mod_state.res_deltas,
                    mod_state.nterm_delta,
                    mod_state.cterm_delta,
                    &mod_state.dep_losses,
                    &mod_state.diagnostic_mzs,
                    cfg,
                    &mut ions,
                );
                let start = ion_mzs_pool.len();
                let count = ions.mzs.len();
                ion_mzs_pool.extend_from_slice(&ions.mzs);
                dep_pool.extend_from_slice(&ions.dependent_parent);
                cand_ion_slices.push((start, count));

                cand_bins.clear();
                for (&mz, &dep) in ions.mzs.iter().zip(ions.dependent_parent.iter()) {
                    if dep < 0 {
                        let b_usize = quantize_mz_bin(mz);
                        if b_usize > max_bin {
                            max_bin = b_usize;
                        }
                        cand_bins.push(b_usize as u32);
                    }
                }
                cand_bins.sort_unstable();
                cand_bins.dedup();
                for &b_u32 in &cand_bins {
                    bin_pairs.push((b_u32, local_idx as u32));
                }
            }

            // Build tight slab-bounded CSR posting array (`bin_offsets[0 .. max_bin + 2]`, `postings`)
            let num_bins = max_bin + 1;
            let mut bin_offsets = vec![0_u32; num_bins + 1];
            for &(b, _) in &bin_pairs {
                bin_offsets[(b as usize) + 1] += 1;
            }
            for b in 0..num_bins {
                bin_offsets[b + 1] += bin_offsets[b];
            }
            let mut write_heads = bin_offsets.clone();
            let mut postings = vec![0_u32; bin_pairs.len()];
            for &(b, cand_local) in &bin_pairs {
                let pos = write_heads[b as usize] as usize;
                postings[pos] = cand_local;
                write_heads[b as usize] += 1;
            }
            drop(bin_pairs);
            drop(write_heads);

            // Probe each spectrum in the slab and score exact flagged candidates
            let mut seen_epoch = vec![0_u32; n_cands];
            let mut cur_epoch = 0_u32;
            let mut flagged: Vec<u32> = Vec::with_capacity(256);
            let mut local_out = Vec::with_capacity(group.len());

            for &(_, spec_idx, lo, hi, eff_tol) in group {
                cur_epoch = cur_epoch.wrapping_add(1);
                if cur_epoch == 0 {
                    seen_epoch.fill(0);
                    cur_epoch = 1;
                }
                flagged.clear();

                let spec = &spectra[spec_idx];
                let local_lo = (lo - entry_lo) as u32;
                let local_hi = (hi - entry_lo) as u32;

                for (&peak_mz, &rank) in spec.mzs.iter().zip(spec.topx_ranks.iter()) {
                    if rank < 0 || rank >= max_q_i32 {
                        continue;
                    }
                    let (b_lo, b_hi) = probe_bin_bounds(peak_mz, ms2_params.match_tolerance);
                    if b_lo > max_bin {
                        continue;
                    }
                    let b_hi_clamped = b_hi.min(max_bin);
                    let p_start = bin_offsets[b_lo] as usize;
                    let p_end = bin_offsets[b_hi_clamped + 1] as usize;
                    for &cand_local in &postings[p_start..p_end] {
                        if cand_local >= local_lo
                            && cand_local < local_hi
                            && seen_epoch[cand_local as usize] != cur_epoch
                        {
                            seen_epoch[cand_local as usize] = cur_epoch;
                            flagged.push(cand_local);
                        }
                    }
                }

                flagged.sort_unstable();
                let mut tracker = TopKTracker::default();
                for &cand_local in &flagged {
                    let c_idx = cand_local as usize;
                    let (s, ion_len) = cand_ion_slices[c_idx];
                    let e = s + ion_len;
                    let (score, matched) = score_ions_against_spectrum(
                        &ion_mzs_pool[s..e],
                        &dep_pool[s..e],
                        &spec.mzs,
                        &spec.topx_ranks,
                        ms2_params.match_tolerance,
                        ms2_params.topx as i32,
                        ms2_params.window_da,
                        spec.precursor_neutral_mass,
                    );
                    let global_idx = (entry_lo + c_idx) as u32;
                    let pep_id = db.entries[entry_lo + c_idx].peptide_id;
                    tracker.observe(
                        score,
                        global_idx,
                        pep_id,
                        matched,
                        spec.precursor_neutral_mass,
                        db,
                        arena,
                    );
                }

                let hit = tracker
                    .into_hit_with_second(db, arena, spec, eff_tol)
                    .or_else(|| {
                        if include_zero_score {
                            let (i_lo, i_hi) = precursor_entry_range(
                                &db.entries,
                                spec.precursor_neutral_mass,
                                eff_tol,
                            );
                            select_zero_score_hit(db, arena, i_lo, i_hi, spec).map(|h| (h, None))
                        } else {
                            None
                        }
                    });
                local_out.push((spec_idx, hit));
            }

            local_out
        })
        .collect();

    for chunk in slab_results {
        for (spec_idx, hit) in chunk {
            out[spec_idx] = hit;
        }
    }
    out
}

/// Stock MaxQuant `MQL [4853] Identifications::CalcAndromedaScore` + `MsLib [565/528/1300]`:
/// During `ProcessPeptides` (after PEP/FDR thresholding, before `ValidMatch` `Score >= 40, DeltaScore >= 6`),
/// top-1 (`index = 0`) and runner-up (`index = loc1`) are BOTH re-scored via `MsLib [1300]` where
/// per-residue diagnostic ions are emitted once per modified residue (not deduplicated across `>= 2` copies).
/// Returns `true` and updates `hit.score`, `hit.delta_score`, and `hit.matched_peaks` when either `#1` or `#2`
/// carries duplicate per-residue diagnostic ions; otherwise leaves `hit` 0-ULP unchanged and returns `false`.
#[allow(clippy::too_many_arguments)]
pub fn rescore_hit_annotated_top2_if_multi_diag(
    hit: &mut RawPsmHit,
    second_mod_peptide_idx: Option<u32>,
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spec: &PreparedMs2Spectrum,
    ms2_params: &MsmsAnalyzerParams,
    mod_state_dedup: &mut ResolvedModState,
    mod_state_annot: &mut ResolvedModState,
    ions: &mut TheoreticalIons,
) -> bool {
    if hit.score <= 0.0 || spec.mzs.is_empty() {
        return false;
    }
    let cfg = FragmentGenConfig {
        frag_method: spec.frag,
        precursor_charge: spec.precursor_charge,
        water_loss: ms2_params.water_loss,
        ammonia_loss: ms2_params.ammonia_loss,
        dependent_losses: ms2_params.dependent_losses,
        ms2_deisotoped_to_mh_plus: !ms2_params.higher_charges,
        use_a2_instead_of_b1: true,
    };

    let mut rescore_entry = |entry_idx: u32| -> Option<(f64, usize)> {
        let entry = db.entries.get(entry_idx as usize)?;
        resolve_entry_mod_state_into(db, arena, params, reg, entry, mod_state_dedup);
        resolve_entry_mod_state_annotated_into(db, arena, params, reg, entry, mod_state_annot);
        if mod_state_annot.diagnostic_mzs.len() <= mod_state_dedup.diagnostic_mzs.len() {
            return None;
        }
        let seq = db.peptide_sequence(arena, entry.peptide_id);
        generate_theoretical_ions_with_diagnostics_into(
            seq,
            &mod_state_annot.res_deltas,
            mod_state_annot.nterm_delta,
            mod_state_annot.cterm_delta,
            &mod_state_annot.dep_losses,
            &mod_state_annot.diagnostic_mzs,
            cfg,
            ions,
        );
        Some(score_ions_against_spectrum(
            &ions.mzs,
            &ions.dependent_parent,
            &spec.mzs,
            &spec.topx_ranks,
            ms2_params.match_tolerance,
            ms2_params.topx as i32,
            ms2_params.window_da,
            spec.precursor_neutral_mass,
        ))
    };

    let mut changed = false;
    let (new_s1, new_matched1) = if let Some((s1, m1)) = rescore_entry(hit.mod_peptide_idx) {
        changed = true;
        (s1, m1.min(u16::MAX as usize) as u16)
    } else {
        (hit.score, hit.matched_peaks)
    };

    let orig_s2 = (hit.score - hit.delta_score).max(0.0);
    let new_s2 = if orig_s2 > 0.0 {
        if let Some(s2_idx) = second_mod_peptide_idx {
            if let Some((s2, _)) = rescore_entry(s2_idx) {
                changed = true;
                s2
            } else {
                orig_s2
            }
        } else {
            orig_s2
        }
    } else {
        orig_s2
    };

    if !changed {
        return false;
    }
    hit.score = new_s1;
    hit.delta_score = (new_s1 - new_s2).max(0.0);
    hit.matched_peaks = new_matched1;
    true
}

/// Convenience wrapper re-scoring only `#1` (when runner-up `mod_peptide_idx` is unavailable).
#[allow(clippy::too_many_arguments)]
pub fn rescore_hit_annotated_if_multi_diag(
    hit: &mut RawPsmHit,
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    spec: &PreparedMs2Spectrum,
    ms2_params: &MsmsAnalyzerParams,
    mod_state_dedup: &mut ResolvedModState,
    mod_state_annot: &mut ResolvedModState,
    ions: &mut TheoreticalIons,
) -> bool {
    rescore_hit_annotated_top2_if_multi_diag(
        hit,
        None,
        db,
        arena,
        params,
        reg,
        spec,
        ms2_params,
        mod_state_dedup,
        mod_state_annot,
        ions,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragments::{
        generate_theoretical_ions, resolve_entry_mod_state_into, FragmentGenConfig,
        ResolvedModState,
    };
    use mq_core::chem::neutral_mass_to_mz;
    use mq_core::Tolerance;
    use mq_io::{FragMethod, MassAnalyzer};

    #[test]
    fn lossless_fragment_index_matches_bruteforce_0_ulp_across_200_randomized_spectra() {
        let fasta = ">sp|P00001|PROT1_HUMAN Test1 GN=TP1\nMPEPTIDEKACDEFGHIKLMNPQRSTVWYKAAAKGGGKCCCKR\n\
                     >sp|P00002|PROT2_HUMAN Test2 GN=TP2\nMAAAEVNQEYGLDPKIASAIMKAAHHYGAQCDKTNKR\n\
                     >sp|P00003|PROT3_HUMAN Test3 GN=TP3\nMRVVNALAKPIDGRGEVRAVLVDKDQNPKWNETIEELKKHQSSSDAR\n";
        let arena =
            ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("load arena");

        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            max_n_mods: 3,
            fixed_mods: vec![reg
                .get_by_title("Carbamidomethyl (C)")
                .expect("carb")
                .clone()],
            variable_mods: vec![
                reg.get_by_title("Acetyl (K)").expect("kac").clone(),
                reg.get_by_title("Oxidation (M)").expect("ox").clone(),
            ],
            isobaric_internal_delta: Some(229.162_932_141),
            isobaric_terminal_delta: Some(229.162_932_141),
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        assert!(db.entries.len() > 40, "expected nontrivial mod peptide db");

        // Synthesize 200 deterministic pseudo-random noisy MS2 spectra from database entries
        let mut rng_state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next_u64 = || -> u64 {
            rng_state ^= rng_state << 13;
            rng_state ^= rng_state >> 7;
            rng_state ^= rng_state << 17;
            rng_state
        };

        let mut mod_state = ResolvedModState::default();
        let mut spectra = Vec::with_capacity(200);
        for s_idx in 0..200_u32 {
            let entry_idx = (next_u64() as usize) % db.entries.len();
            let entry = &db.entries[entry_idx];
            let seq = db.peptide_sequence(&arena, entry.peptide_id);
            resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
            let z = 2 + (s_idx % 2) as u8;
            let frag_method = if s_idx % 5 == 0 {
                FragMethod::Etd
            } else {
                FragMethod::Hcd
            };
            let is_deiso = s_idx % 3 != 0;
            let ions = generate_theoretical_ions(
                seq,
                &mod_state.res_deltas,
                mod_state.nterm_delta,
                mod_state.cterm_delta,
                &mod_state.dep_losses,
                FragmentGenConfig {
                    frag_method,
                    precursor_charge: z,
                    ms2_deisotoped_to_mh_plus: is_deiso,
                    use_a2_instead_of_b1: true,
                    ..FragmentGenConfig::default()
                },
            );
            let mut mzs: Vec<f64> = ions
                .mzs
                .iter()
                .step_by(2)
                .map(|&m| m + ((next_u64() % 100) as f64 - 50.0) * 1e-4)
                .collect();
            for _ in 0..12 {
                mzs.push(150.0 + (next_u64() % 14000) as f64 * 0.1);
            }
            mzs.sort_by(|a, b| a.total_cmp(b));
            mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
            let n_peaks = mzs.len();
            let intensities = vec![10_000.0_f32; n_peaks];
            let topx_ranks: Vec<i32> = (0..n_peaks).map(|i| (i % 12) as i32).collect();

            let ppm_jitter = ((next_u64() % 60) as f64 - 30.0) * 0.1; // ±3 ppm
            let obs_mz = neutral_mass_to_mz(entry.neutral_mass, z) * (1.0 + ppm_jitter * 1e-6);

            spectra.push(PreparedMs2Spectrum {
                scan_number: ScanNumber(s_idx + 1),
                rt_min: 15.0 + f64::from(s_idx) * 0.05,
                analyzer: MassAnalyzer::Ftms,
                frag: frag_method,
                precursor_mz: obs_mz,
                precursor_charge: z,
                precursor_neutral_mass: entry.neutral_mass * (1.0 + ppm_jitter * 1e-6),
                precursor_intensity: 1e6,
                inv_k0: None,
                mzs,
                intensities,
                topx_ranks,
            });
        }

        // Test BOTH Dalton tolerance (0.02 Da) and PPM tolerance (20 ppm), AND both
        // deisotoped-MH+ mode (`true`) and multi-charge 1+/2+ fragment mode (`false`)!
        for (tol, is_deisotoped_mh) in [
            (
                Tolerance {
                    value: 0.02,
                    in_ppm: false,
                },
                true,
            ),
            (
                Tolerance {
                    value: 20.0,
                    in_ppm: true,
                },
                false,
            ),
        ] {
            let mut ms2 = MsmsAnalyzerParams::default_ftms();
            ms2.match_tolerance = tol;
            let bf = search_spectra_bruteforce(
                &db,
                &arena,
                &params,
                &reg,
                &spectra,
                10.0,
                &ms2,
                is_deisotoped_mh,
            );
            let ix = search_spectra_indexed(
                &db,
                &arena,
                &params,
                &reg,
                &spectra,
                10.0,
                &ms2,
                is_deisotoped_mh,
            );
            assert_eq!(bf.len(), 200);
            assert_eq!(ix.len(), 200);
            let matched_count = ix.iter().filter(|h| h.is_some()).count();
            assert!(
                matched_count > 100,
                "expected >100 spectra with positive hits"
            );

            for (i, (a, b)) in bf.iter().zip(ix.iter()).enumerate() {
                match (a, b) {
                    (None, None) => {}
                    (Some(ha), Some(hb)) => {
                        assert_eq!(
                            ha.score.to_bits(),
                            hb.score.to_bits(),
                            "spec {i} score ULP mismatch"
                        );
                        assert_eq!(
                            ha.delta_score.to_bits(),
                            hb.delta_score.to_bits(),
                            "spec {i} delta_score ULP mismatch"
                        );
                        assert_eq!(
                            ha.mod_peptide_idx, hb.mod_peptide_idx,
                            "spec {i} winner mismatch"
                        );
                    }
                    _ => panic!("spec {i} presence mismatch: bf={a:?} vs ix={b:?}"),
                }
            }
        }
    }

    #[test]
    fn deisotoped_mh_mode_does_not_penalize_z3_precursors_with_duplicate_2plus_ions() {
        let fasta = ">sp|P00001|PROT1_HUMAN Test1\nMAAQFLTFKR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            isobaric_internal_delta: Some(229.162_932_141),
            isobaric_terminal_delta: Some(229.162_932_141),
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let entry = &db.entries[0];
        let mut mod_state = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let seq = db.peptide_sequence(&arena, entry.peptide_id);
        let ions_1plus = generate_theoretical_ions(
            seq,
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                frag_method: FragMethod::Hcd,
                precursor_charge: 3,
                ms2_deisotoped_to_mh_plus: true,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs = ions_1plus.mzs.clone();
        mzs.sort_by(|a, b| a.total_cmp(b));
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let n_p = mzs.len();
        let spec_z3 = PreparedMs2Spectrum {
            scan_number: ScanNumber(17922),
            rt_min: 20.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 3),
            precursor_charge: 3,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 1e7,
            inv_k0: None,
            mzs: mzs.clone(),
            intensities: vec![50_000.0; n_p],
            topx_ranks: vec![0; n_p],
        };
        let spec_z2 = PreparedMs2Spectrum {
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 2),
            precursor_charge: 2,
            ..spec_z3.clone()
        };
        let ms2 = MsmsAnalyzerParams::default_ftms(); // deisotoping=true, higher_charges=true
        let hit_z3_deiso = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec_z3),
            5.0,
            &ms2,
            true,
        )[0]
        .expect("z3 deiso hit");
        let hit_z2_deiso =
            search_spectra_indexed(&db, &arena, &params, &reg, &[spec_z2], 5.0, &ms2, true)[0]
                .expect("z2 deiso hit");

        // Also build a spectrum where all 2+ theoretical ions ARE present alongside 1+ ions
        let ions_1p_2p = generate_theoretical_ions(
            seq,
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                frag_method: FragMethod::Hcd,
                precursor_charge: 3,
                ms2_deisotoped_to_mh_plus: false,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs_12 = ions_1p_2p.mzs.clone();
        mzs_12.sort_by(|a, b| a.total_cmp(b));
        mzs_12.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let n_p12 = mzs_12.len();
        let spec_z3_with_2p = PreparedMs2Spectrum {
            mzs: mzs_12,
            intensities: vec![50_000.0; n_p12],
            topx_ranks: vec![0; n_p12],
            ..spec_z3
        };
        let hit_z3_with_2p = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            &[spec_z3_with_2p],
            5.0,
            &ms2,
            false,
        )[0]
        .expect("z3 1+/2+ hit");

        // Stock MqUtil `[3545/3548]` + MsLib `[1302/515]` emit ONLY `b_6..b_8(2+)` and `y_6..y_8(2+)`
        // (6 2+ ions, zero 2+ losses) on `AAQFLTFKR` (`L = 9, z = 3`), keeping `hit_z3_deiso.score > 110.0`
        // without diluting `n` with `b_2..b_5/y_1..y_5(2+)` or `2+` neutral losses, while a z = 3 spectrum
        // carrying 2+ fragment peaks gains full 1+/2+ score!
        assert!(
            hit_z3_deiso.score > 110.0 && hit_z3_deiso.score < hit_z2_deiso.score,
            "expected z3 deiso score in (110, z2_score={}), got {}",
            hit_z2_deiso.score,
            hit_z3_deiso.score
        );
        assert!(hit_z3_with_2p.score > hit_z3_deiso.score + 15.0);
    }

    #[test]
    fn search_does_not_zero_delta_score_on_isoleucine_leucine_isobaric_paralogs() {
        // Real Scan 19620 / histone pattern: P00001 has DALLLIFANK, paralog P00002 has DALILIFANK (I vs L = 0.0 Da)
        let fasta = ">sp|P00001|TRIM23_HUMAN Paralog1\nMDALLLIFANKR\n\
                     >sp|P00002|TRIM23B_HUMAN Paralog2\nMDALILIFANKR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams::default();
        let db = DatabaseIndex::build(&arena, &params);
        assert!(db.peptides.len() >= 2);

        let entry = &db.entries[0];
        let mut mod_state = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let seq = db.peptide_sequence(&arena, entry.peptide_id);
        let ions = generate_theoretical_ions(
            seq,
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                frag_method: FragMethod::Hcd,
                precursor_charge: 2,
                ms2_deisotoped_to_mh_plus: true,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs = ions.mzs.clone();
        mzs.sort_by(|a, b| a.total_cmp(b));
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let n_p = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(19620),
            rt_min: 51.9,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 1e8,
            inv_k0: None,
            mzs,
            intensities: vec![50_000.0; n_p],
            topx_ranks: vec![0; n_p],
        };
        let ms2 = MsmsAnalyzerParams::default_ftms();
        let hit_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            5.0,
            &ms2,
            true,
        )[0]
        .expect("ix hit");
        let hit_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            5.0,
            &ms2,
            true,
        )[0]
        .expect("bf hit");
        assert_eq!(hit_ix, hit_bf);
        // Stock `MQL [4838, 4851, 4853, 4925]` uses exact `System.String::Equals` (no I/L collapse):
        // two distinct paralog sequences `DALLLIFANK` vs `DALILIFANK` with equal score yield `delta_score == 0.0`.
        assert!(
            hit_ix.delta_score.abs() < 1e-9,
            "Stock [4838/4853] exact string equality yields delta_score == 0.0 on I/L paralogs: got {}",
            hit_ix.delta_score
        );
    }

    #[test]
    fn per_spectrum_individualized_precursor_tolerance_rejects_noisy_ppm_outlier_and_matches_bruteforce_0_ulp(
    ) {
        // Real PXD036307 Scan 2031 / 5918 / 12898 `doMassFiltering` invariant:
        // When a high-precision 3D hill has individualized tolerance = 0.85 ppm while a peak.apl
        // spectrum keeps 4.5 ppm, a +1.70 ppm off-mass precursor is rejected for the 0.85 ppm
        // spectrum and accepted for the 4.5 ppm spectrum, matching brute-force to 0 ULP!
        let fasta = ">sp|P00010|TEST_HUMAN Individualized mass filter\nMAEPEPTIDEKAAAR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let entry = db
            .entries
            .iter()
            .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"AEPEPTIDEK")
            .expect("AEPEPTIDEK");
        let mut mod_state = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry, &mut mod_state);
        let ions = generate_theoretical_ions(
            b"AEPEPTIDEK",
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                frag_method: FragMethod::Hcd,
                precursor_charge: 2,
                ms2_deisotoped_to_mh_plus: true,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs: Vec<f64> = ions
            .mzs
            .iter()
            .zip(ions.dependent_parent.iter())
            .filter_map(|(&m, &p)| (p == -1).then_some(m))
            .collect();
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let shifted_mass = entry.neutral_mass * (1.0 + 1.70e-6); // +1.70 ppm error
        let spec_tight = PreparedMs2Spectrum {
            scan_number: ScanNumber(2031),
            rt_min: 12.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(shifted_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: shifted_mass,
            precursor_intensity: 1e7,
            inv_k0: None,
            mzs: mzs.clone(),
            intensities: vec![50_000.0; mzs.len()],
            topx_ranks: vec![0; mzs.len()],
        };
        let mut spec_wide = spec_tight.clone();
        spec_wide.scan_number = ScanNumber(2032);
        let specs = [spec_tight, spec_wide];
        let tols = [0.85_f64, 4.5_f64];
        let ms2 = MsmsAnalyzerParams::default_ftms();

        let ix = search_spectra_indexed_with_tols(
            &db,
            &arena,
            &params,
            &reg,
            &specs,
            4.5,
            Some(&tols),
            &ms2,
            true,
        );
        let bf = search_spectra_bruteforce_with_tols(
            &db,
            &arena,
            &params,
            &reg,
            &specs,
            4.5,
            Some(&tols),
            &ms2,
            true,
        );
        assert_eq!(ix, bf);
        assert!(
            ix[0].is_none(),
            "+1.70 ppm outlier must be rejected under 0.85 ppm sil0 hill tolerance"
        );
        assert!(
            ix[1].is_some(),
            "+1.70 ppm hit must pass under 4.5 ppm peak.apl tolerance"
        );
    }

    #[test]
    fn diagnostic_immonium_noise_does_not_let_internal_kac_steal_nterm_acetyl_peptide_and_tie_prefers_nterm(
    ) {
        // Real PXD029508 Scan 12997 (SDKPDLSEVEKFDR) & Scan 6236 (SQKQEEENPAEETGEEK) root cause:
        // Stock MaxQuant uses `FragmentSeriesCid::GetCidQueryMassesNoDiagnostic` during database search.
        // When an MS2 spectrum of Met-clipped `(ac)SQKQEEENPAEETGEEK` lacks distinguishing `a2/b2/y15/y16`
        // AND contains background/co-isolated `126.09134` (`acK*`) + `143.11789` (`acK`) peaks,
        // internal `SQK(ac)QEEENPAEETGEEK` must NOT receive fake diagnostic score bonus, and exact
        // same-sequence score ties MUST prefer `Acetyl (Protein N-term)` (`MOD_POS_NTERM`)!
        use mq_core::chem::MASS_PROTON;
        use mq_core::digest::MOD_POS_NTERM;

        let fasta = ">sp|P06236|NTERM_HUMAN Met-clipped N-term test\nMSQKQEEENPAEETGEEK\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="Acetyl (Protein N-term)" composition="H(2) C(2) O">
      <position>proteinNterm</position>
      <modification_site site="-" />
   </modification>
   <modification title="Acetyl (K)" composition="H(2) C(2) O">
      <position>notCterm</position>
      <modification_site site="K">
         <diagnostic_collection>
            <diagnostic name="acK*" composition="C(7) H(11) O N" />
            <diagnostic name="acK" composition="C(7) H(14) O N(2)" />
         </diagnostic_collection>
      </modification_site>
   </modification>
</modifications>"#;
        let reg = ModificationRegistry::from_xml_str(xml).expect("reg");
        let nterm_ac = reg
            .get_by_title("Acetyl (Protein N-term)")
            .expect("nterm")
            .clone();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 7,
            variable_mods: vec![nterm_ac.clone(), kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let nterm_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"SQKQEEENPAEETGEEK"
                    && e.mod_len == 1
                    && db.entry_mods(e).iter().any(|m| m.pos == MOD_POS_NTERM)
            })
            .expect("(ac)SQKQEEENPAEETGEEK");

        // Shared C-terminal y_1..y_10 ions (identical between (ac)SQK... and SQK(ac)...)
        // PLUS background 126.09134 (acK*) and 143.11789 (acK) immonium noise!
        let mut mod_state = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, nterm_entry, &mut mod_state);
        let ions = generate_theoretical_ions(
            b"SQKQEEENPAEETGEEK",
            &mod_state.res_deltas,
            mod_state.nterm_delta,
            mod_state.cterm_delta,
            &mod_state.dep_losses,
            FragmentGenConfig {
                frag_method: FragMethod::Hcd,
                precursor_charge: 2,
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ms2_deisotoped_to_mh_plus: true,
                use_a2_instead_of_b1: true,
            },
        );
        // Keep only shared y_1..y_10 (indices 16..26 of 16 b + 16 y primary ions -> b_3..b_16 also identical!)
        // Wait: b_3..b_16 and y_1..y_14 are ALL identical between (ac)SQK... and SQK(ac)...!
        // Only a_2/b_2 and y_15/y_16 differ! Drop indices 0, 1 (a_2, b_2) and 30, 31 (y_15, y_16):
        let mut shared_mzs: Vec<f64> = ions
            .mzs
            .iter()
            .enumerate()
            .filter_map(|(idx, &m)| (!matches!(idx, 0 | 1 | 30 | 31)).then_some(m))
            .collect();
        let diag0 = kac.diagnostic_ions[0] + MASS_PROTON;
        let diag1 = kac.diagnostic_ions[1] + MASS_PROTON;
        shared_mzs.push(diag0);
        shared_mzs.push(diag1);
        shared_mzs.sort_by(f64::total_cmp);
        shared_mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-6);

        // Case A: 126.091 / 143.118 are low-intensity background noise (`topx_rank = 11`, outside Top 8):
        // `(ac)SQK...` (`0` diagnostic ions -> smaller `n`) naturally beats `SQK(ac)...` (`+2` unmatched diagnostic ions)!
        let noisy_ranks: Vec<i32> = shared_mzs
            .iter()
            .map(|&m| {
                if (m - diag0).abs() < 1e-4 || (m - diag1).abs() < 1e-4 {
                    11
                } else {
                    0
                }
            })
            .collect();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(6236),
            rt_min: 18.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(nterm_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: nterm_entry.neutral_mass,
            precursor_intensity: 5e6,
            inv_k0: None,
            mzs: shared_mzs.clone(),
            intensities: vec![40_000.0; shared_mzs.len()],
            topx_ranks: noisy_ranks,
        };
        let ms2 = MsmsAnalyzerParams::default_ftms();
        let hit_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("ix hit");
        let hit_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("bf hit");
        assert_eq!(hit_ix, hit_bf);
        let winning_entry = &db.entries[hit_ix.mod_peptide_idx as usize];
        assert!(
            db.entry_mods(winning_entry)
                .iter()
                .any(|m| m.pos == MOD_POS_NTERM),
            "expected Acetyl (Protein N-term) to win naturally when 126.091/143.118 are outside TopX, got mods {:?}",
            db.entry_mods(winning_entry)
        );

        // Case B: 126.091 (acK*) and 143.118 (acK) ARE intense rank-0 TopX peaks (like PXD029508 SC=5329/7962
        // and PXD051809 SC=16052/19067): Stock `[1301]` + `[3555]` scores both diagnostic ions, so internal
        // `SQK(ac)...` MUST win over `(ac)SQK...` with 0-ULP indexed == bruteforce parity!
        let mut intense_diag_spec = spec.clone();
        intense_diag_spec.topx_ranks = vec![0; shared_mzs.len()];
        let hit_diag_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&intense_diag_spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("diag ix hit");
        let hit_diag_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&intense_diag_spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("diag bf hit");
        assert_eq!(hit_diag_ix, hit_diag_bf);
        let diag_winner = &db.entries[hit_diag_ix.mod_peptide_idx as usize];
        assert!(
            db.entry_mods(diag_winner)
                .iter()
                .any(|m| m.mod_id == kac.id && m.pos == 2),
            "expected internal K3 Acetyl (K) to win when acK*/acK diagnostic peaks are rank-0 TopX matches (Stock [1301/3555]), got {:?}",
            db.entry_mods(diag_winner)
        );
    }

    #[test]
    fn exact_score_tie_between_target_and_decoy_selects_decoy_with_zero_delta_stock_484() {
        // Reproduces Stock MaxQuant CIL `MsLib [484] AndromedaScore::GetBestN` (`IL_08e6..08ef`):
        // `ArrayUtils.Order(scores)` + `ArrayUtils.Revert(order)` places later-indexed candidates
        // (decoys come after targets in DB) ahead on EXACT score ties (`score == best_score`),
        // matching PXD036307 sc=7608 (`ELKELIQK` vs decoy `LEKELLQK`) and PXD051809 sc=17250
        // (`IYLYLTK` vs decoy `YIIYLTK`).
        //
        // Construct target `AVDEFGK` -> reverse-keeping-C-term decoy is `GFEDVAK`.
        // Feed ONLY the exact b_3 (`AVD` == `DVA`? Use `AVDEFGK` vs `VADEFGK`? Even cleaner:
        // for `ALELIQK`, reverse-keeping-K decoy is `QILELAK`. Better: target `ELKELIQK` ->
        // reverse-keeping-K decoy is `QILEKLEK`... wait: use exact palindrome of interior residues
        // except swapped N-term dipeptide `EL` vs `LE` -> `ELKEDLEK`: reverse-keeping-K is `ELDEKLEK`!
        // Look at `ELKAAKLEK`: reverse-keeping-K is `ELKAAKLEK` (identical — filtered out!).
        // Look at `ELKEELK`: reverse-keeping-K is `LEEKLEK`!
        // Look at `ELKLLEK`: reverse-keeping-K is `ELLKLEK` (I/L-differs from `ELKLLEK`: pos2 `K` vs `L`, pos3 `L` vs `K`!):
        //   Target `ELKLLEK`: b2(EL)=243.1339, y1(K)=147.1128, y2(EK)=276.1554, y3(LEK)=389.2395, b5(ELKLL)=611.3763, b6(ELKLLE)=740.4189
        //   Decoy  `ELLKLEK`: b2(EL)=243.1339, y1(K)=147.1128, y2(EK)=276.1554, y3(LEK)=389.2395, b5(ELLKL)=611.3763, b6(ELLKLE)=740.4189
        //   AND exact same precursor mass, exact same length 7, exact same AA composition -> exact same theoretical ion count `n`
        //   and IDENTICAL matched ions -> 100% BIT-EXACT tied Andromeda score with NON-I/L-equal sequences!
        let fasta = ">sp|P90001|TIE_HUMAN Exact score tie test\nMKELKLLEKA\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 7,
            variable_mods: Vec::new(),
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let tgt_entry = db
            .entries
            .iter()
            .find(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"ELKLLEK"
            })
            .expect("target ELKLLEK");
        let dec_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"ELLKLEK"
            })
            .expect("decoy ELLKLEK");
        assert_ne!(
            db.peptide_sequence(&arena, tgt_entry.peptide_id),
            db.peptide_sequence(&arena, dec_entry.peptide_id)
        );

        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        let mut st_t = ResolvedModState::default();
        let mut st_d = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, tgt_entry, &mut st_t);
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, dec_entry, &mut st_d);
        let ions_t = generate_theoretical_ions(
            b"ELKLLEK",
            &st_t.res_deltas,
            st_t.nterm_delta,
            st_t.cterm_delta,
            &st_t.dep_losses,
            cfg,
        );
        let ions_d = generate_theoretical_ions(
            b"ELLKLEK",
            &st_d.res_deltas,
            st_d.nterm_delta,
            st_d.cterm_delta,
            &st_d.dep_losses,
            cfg,
        );
        // Intersect theoretical ions shared by BOTH target and decoy (b2, b5, b6, y1, y2, y3, y5, y6...)
        let mut shared: Vec<f64> = ions_t
            .mzs
            .iter()
            .copied()
            .filter(|&mt| ions_d.mzs.iter().any(|&md| (mt - md).abs() < 1e-6))
            .collect();
        shared.sort_by(f64::total_cmp);
        shared.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        assert!(
            shared.len() >= 6,
            "expected >= 6 exact shared ions, got {}",
            shared.len()
        );

        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(7608),
            rt_min: 25.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(tgt_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: tgt_entry.neutral_mass,
            precursor_intensity: 2e6,
            inv_k0: None,
            topx_ranks: vec![0; shared.len()],
            intensities: vec![50_000.0; shared.len()],
            mzs: shared,
        };
        let mut ms2 = MsmsAnalyzerParams::default_ftms();
        ms2.water_loss = false;
        ms2.ammonia_loss = false;
        ms2.dependent_losses = false;

        let hit_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("indexed hit");
        let hit_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("bruteforce hit");
        assert_eq!(hit_ix, hit_bf);
        assert!(
            db.peptide(hit_ix.peptide_id).unwrap().is_decoy(&arena),
            "Stock [484] Order+Revert must pick decoy on exact target-decoy score tie, got seq {:?}",
            std::str::from_utf8(db.peptide_sequence(&arena, hit_ix.peptide_id))
        );
        assert!(
            hit_ix.delta_score.abs() < 1e-9,
            "exact target-decoy tie must have delta_score == 0.0, got {}",
            hit_ix.delta_score
        );
    }

    #[test]
    fn il_equivalent_decoy_never_overwrites_target_on_exact_tie() {
        // Reproduces PXD051809 Scan 14008 (`LFVGGLK` target vs `IFVGGLK` decoy):
        // Because `I` and `L` have identical monoisotopic masses and identical MS2 fragment ions,
        // an I/L-equivalent decoy must NEVER steal an exact-score tie from a target peptide.
        // Target protein produces `LFVGGLK`; `DecoyStrategyRevert("KR")` on `MKALGGVFIR`
        // reverses to `RIFVGGLAKM` and swaps `K` left -> `RIFVGGLKAM`, producing decoy `IFVGGLK`.
        let fasta = "\
>sp|P11111|TGT_HUMAN Target LFVGGLK\n\
MRLFVGGLKR\n\
>sp|P22222|SRC_HUMAN Source producing decoy IFVGGLK\n\
MKALGGVFIR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let tgt_entry = db
            .entries
            .iter()
            .find(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"LFVGGLK"
            })
            .expect("target LFVGGLK");
        let dec_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"IFVGGLK"
            })
            .expect("decoy IFVGGLK");
        assert_ne!(tgt_entry.peptide_id, dec_entry.peptide_id);

        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        let mut st_t = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, tgt_entry, &mut st_t);
        let ions_t = generate_theoretical_ions(
            b"LFVGGLK",
            &st_t.res_deltas,
            st_t.nterm_delta,
            st_t.cterm_delta,
            &st_t.dep_losses,
            cfg,
        );
        let mut mzs = ions_t.mzs.clone();
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-6);

        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(14008),
            rt_min: 38.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(tgt_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: tgt_entry.neutral_mass,
            precursor_intensity: 2e6,
            inv_k0: None,
            topx_ranks: vec![0; mzs.len()],
            intensities: vec![50_000.0; mzs.len()],
            mzs,
        };
        let mut ms2 = MsmsAnalyzerParams::default_ftms();
        ms2.water_loss = false;
        ms2.ammonia_loss = false;
        ms2.dependent_losses = false;

        let hit_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("indexed hit");
        let hit_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("bruteforce hit");
        assert_eq!(hit_ix, hit_bf);
        assert!(
            !db.peptide(hit_ix.peptide_id).unwrap().is_decoy(&arena),
            "I/L-equivalent decoy IFVGGLK must never overwrite target LFVGGLK, got {:?}",
            std::str::from_utf8(db.peptide_sequence(&arena, hit_ix.peptide_id))
        );
        assert_eq!(db.peptide_sequence(&arena, hit_ix.peptide_id), b"LFVGGLK");
    }

    #[test]
    fn il_equivalent_tie_break_prefers_lexicographically_larger_l_over_i_even_when_decoy() {
        // Reproduces Stock MaxQuant v2.7.5.0 PXD036307 Scan 7608 (`LEKELLQK` decoy vs `IEKELLQK` target):
        // Because Stock Andromeda sorts peptides lexicographically and `ArrayUtils.Order + Revert`
        // keeps the last tied candidate, `'L' > 'I'` wins on an exact I/L-equivalent tie regardless
        // of target/decoy status (and `LFVGGLK` target still beats `IFVGGLK` decoy!).
        // Target protein produces `IEKELLQK`; decoy source `MKAQLLKEELR` reverses to `RLEEKLLQAKM`
        // and swaps `K` left -> `RLEKELLQKAM`, producing decoy `LEKELLQK`.
        let fasta = "\
>sp|P33333|TGT_HUMAN Target IEKELLQK\n\
MRIEKELLQKR\n\
>sp|P44444|SRC_HUMAN Source producing decoy LEKELLQK\n\
MKAQLLKEELR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let tgt_entry = db
            .entries
            .iter()
            .find(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"IEKELLQK"
            })
            .expect("target IEKELLQK");
        let dec_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"LEKELLQK"
            })
            .expect("decoy LEKELLQK");
        assert_ne!(tgt_entry.peptide_id, dec_entry.peptide_id);

        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        let mut st_t = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, tgt_entry, &mut st_t);
        let ions_t = generate_theoretical_ions(
            b"IEKELLQK",
            &st_t.res_deltas,
            st_t.nterm_delta,
            st_t.cterm_delta,
            &st_t.dep_losses,
            cfg,
        );
        let mut mzs = ions_t.mzs.clone();
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-6);

        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(7608),
            rt_min: 22.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(tgt_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: tgt_entry.neutral_mass,
            precursor_intensity: 2e6,
            inv_k0: None,
            topx_ranks: vec![0; mzs.len()],
            intensities: vec![50_000.0; mzs.len()],
            mzs,
        };
        let mut ms2 = MsmsAnalyzerParams::default_ftms();
        ms2.water_loss = false;
        ms2.ammonia_loss = false;
        ms2.dependent_losses = false;

        let hit_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("indexed hit");
        let hit_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("bruteforce hit");
        assert_eq!(hit_ix, hit_bf);
        assert_eq!(
            db.peptide_sequence(&arena, hit_ix.peptide_id),
            b"LEKELLQK",
            "Stock I/L lexicographic tie-break ('L' > 'I') must select LEKELLQK over IEKELLQK"
        );
        assert!(db.peptide(hit_ix.peptide_id).unwrap().is_decoy(&arena));
    }

    #[test]
    fn non_il_exact_score_tie_selects_lexicographically_larger_sequence_stock_484() {
        // Reproduces Stock MaxQuant v2.7.5.0 PXD051809 Scan 11044 (`LKLEAEMELK` target vs
        // `IEAEKMLELK` decoy at exact Score = 70.1700, Delta score = 0.0):
        // Because Stock Andromeda stores target and decoy peptides sorted lexicographically by
        // sequence and `ArrayUtils.Order + Revert` keeps the last tied candidate, `'L' > 'I'`
        // selects target `LKLEAEMELK` over decoy `IEAEKMLELK` (never artificially elevating decoys).
        // Target protein produces `LLKLLEK`; decoy source `MKKELIKAR` reverses to `RAKLIEKKM` and
        // swaps `K` left -> `RAKILEKKM`? Let's construct exact non-I/L-equivalent pair:
        // Target = `LEKLLEK`, Decoy = `IEKLLKE`? Even simpler: use `LKLEAEMELK` vs `IEAEKMLELK`!
        // `DecoyStrategyRevert("KR")` on `MKKLEMKEAEIR` -> reverse `RIEAEKMLEKKM` -> swap K left ->
        // wait: `R` followed by `IEAEKMLELK` -> source before revert: `MKLELMKEAEIR` -> reverse
        // `RIEAEKMLELKM` -> swap K left (`LK` -> `KL` at pos? Let's place `R` after `K`: `MRKLELMKEAEIR` ->
        // reverse `RIEAEKMLELKRM` -> swap `K` with preceding `L` -> `IEAEKMLEKL`!).
        // To generate exact decoy `IEAEKMLELK` (ends in `K`, internal `K` at index 4):
        // Under `DecoyStrategyRevert("KR")`, reversing `X` puts `K` at index 4 and `K` at index 9;
        // swapping each K/R left with predecessor means before-swap reversed string had `M` at 4, `K` at 5
        // and `L` at 9, `K` at 10 -> pre-swap reversed = `R I E A E M K L E L ? K` -> no, internal K moves left:
        // Check with simple 7-mer pair sharing exact mass and >= 6 ions:
        // Target = `LKLLEEK` (starts with 'L'), Decoy = `IEKLLKE`? Better: Target = `LKKLEEK`, Decoy = `IKLEELK`:
        // Source for decoy `IKLEELK` (K at 1 and 6): pre-swap reversed = `R I L K E E ? K` -> wait:
        // `R` at 0 (no swap with M), internal `K` swapped left from pos 2 to 1 (`L K` -> `K L`), terminal `K`
        // swapped left from pos 7 to 6 (`A K` -> `K A`): pre-swap reversed = `M R I L K E E L K A` ->
        // original protein = `A K L E E K L I R M` -> starts with `M`: `M R A K L E E K L I R`!
        // Reverse `MRAKL E E K L I R`: `RILKEELKARM` -> swap K/R left:
        // R@0 stays, K@3 swaps with L@2 -> `RIKL EELKARM`, K@7 swaps with L@6 -> `RIKL EEKLARM`, R@9 swaps with A@8 -> `RIKLEEKLRAM`!
        // Wait: `IKLEEKL` has K@1,5, L@2,6 -> let's just use `ELLKLEK` (decoy in existing test) inverted:
        // Target = `LLEKLEK` (starts with 'L'), Decoy = `ILEKLEK`? No, must be NON-I/L-equivalent!
        // Target = `LLEKLEK` vs Decoy = `EKLLELK` (`'L' > 'E'`, same composition `2E,2K,3L`, NOT I/L-equivalent!):
        // Pre-swap reversed for `R E K L L E L K`: swap K@2<-3 (`R E L K L E L K` -> wait K moves left: `L K` -> `K L`),
        // and K@7<-8 (`A K` -> `K A`): pre-swap reversed = `R E L K L E L A K` -> original = `M K A L E L K L E R`!
        // Let's trace `DecoyStrategyRevert("KR")` on `MKALELKLER`:
        // reverse = `RELKLELAKM`:
        // i=0: 'R' (i==0, no swap)
        // i=3: 'K' swaps with i=2 'L' -> `REKLLELAKM`
        // i=8: 'K' swaps with i=7 'A' -> `REKLLELKAM` -> tryptic peptide after R: `EKLLELK`!
        let fasta = "\
>sp|P77777|TGT_HUMAN Target LLEKLEK\n\
MRLLEKLEKR\n\
>sp|P88888|SRC_HUMAN Source producing decoy EKLLELK\n\
MKALELKLER\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let tgt_entry = db
            .entries
            .iter()
            .find(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"LLEKLEK"
            })
            .expect("target LLEKLEK");
        let dec_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"EKLLELK"
            })
            .expect("decoy EKLLELK");
        assert!((tgt_entry.neutral_mass - dec_entry.neutral_mass).abs() < 1e-9);
        assert_ne!(b"LLEKLEK", b"EKLLELK");

        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        let mut st_t = ResolvedModState::default();
        let mut st_d = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, tgt_entry, &mut st_t);
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, dec_entry, &mut st_d);
        let ions_t = generate_theoretical_ions(
            b"LLEKLEK",
            &st_t.res_deltas,
            st_t.nterm_delta,
            st_t.cterm_delta,
            &st_t.dep_losses,
            cfg,
        );
        let ions_d = generate_theoretical_ions(
            b"EKLLELK",
            &st_d.res_deltas,
            st_d.nterm_delta,
            st_d.cterm_delta,
            &st_d.dep_losses,
            cfg,
        );
        // Feed identical subset of ions (4 unique to target + 4 unique to decoy) so both achieve
        // the exact same non-zero Andromeda score with identical matched count!
        let mut t_only: Vec<f64> = ions_t
            .mzs
            .iter()
            .copied()
            .filter(|&mt| ions_d.mzs.iter().all(|&md| (mt - md).abs() > 0.05))
            .collect();
        let mut d_only: Vec<f64> = ions_d
            .mzs
            .iter()
            .copied()
            .filter(|&md| ions_t.mzs.iter().all(|&mt| (md - mt).abs() > 0.05))
            .collect();
        t_only.sort_by(f64::total_cmp);
        t_only.dedup_by(|a, b| (*a - *b).abs() < 0.05);
        d_only.sort_by(f64::total_cmp);
        d_only.dedup_by(|a, b| (*a - *b).abs() < 0.05);
        let k = t_only.len().min(d_only.len()).min(4);
        assert!(k >= 3, "need >= 3 distinct ions per peptide, got {k}");
        let mut mzs = Vec::with_capacity(2 * k);
        mzs.extend_from_slice(&t_only[..k]);
        mzs.extend_from_slice(&d_only[..k]);
        mzs.sort_by(f64::total_cmp);

        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(11044),
            rt_min: 30.7,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(tgt_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: tgt_entry.neutral_mass,
            precursor_intensity: 2e6,
            inv_k0: None,
            topx_ranks: vec![0; mzs.len()],
            intensities: vec![50_000.0; mzs.len()],
            mzs,
        };
        let mut ms2 = MsmsAnalyzerParams::default_ftms();
        ms2.water_loss = false;
        ms2.ammonia_loss = false;
        ms2.dependent_losses = false;

        let hit_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("indexed hit");
        let hit_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        )[0]
        .expect("bruteforce hit");
        assert_eq!(hit_ix, hit_bf);
        assert_eq!(
            db.peptide_sequence(&arena, hit_ix.peptide_id),
            b"LLEKLEK",
            "Stock [484] lexicographic tie-break ('L' > 'E') must select target LLEKLEK over decoy EKLLELK"
        );
        assert!(!db.peptide(hit_ix.peptide_id).unwrap().is_decoy(&arena));
        assert!(
            hit_ix.delta_score.abs() < 1e-9,
            "exact non-I/L tie must still have delta_score == 0.0, got {}",
            hit_ix.delta_score
        );
    }

    #[test]
    fn zero_score_spectrum_with_in_tolerance_candidates_emits_stock_zero_score_hit_when_enabled() {
        // Exact Stock MaxQuant `Andromeda` / `DataCollector`:
        // Every MS2 scan with >= 1 database peptide in precursor mass tolerance emits a top-1 hit
        // even when zero fragment peaks match (`score == 0.0, delta_score == 0.0, matched_peaks == 0`),
        // picking the lexicographically largest candidate sequence (same `MsLib [484]` tie-break).
        let fasta = "\
>sp|P77777|TGT_HUMAN Target LLEKLEK\n\
MRLLEKLEKR\n\
>sp|P88888|SRC_HUMAN Source producing decoy EKLLELK\n\
MKALELKLER\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 7,
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let tgt_entry = db
            .entries
            .iter()
            .find(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"LLEKLEK"
            })
            .expect("target LLEKLEK");

        // Spectrum whose precursor matches LLEKLEK & EKLLELK, but MS2 peaks match ZERO theoretical ions
        let spec_zero = PreparedMs2Spectrum {
            scan_number: ScanNumber(9001),
            rt_min: 12.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(tgt_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: tgt_entry.neutral_mass,
            precursor_intensity: 1e6,
            inv_k0: None,
            mzs: vec![111.1111, 123.4567],
            intensities: vec![10_000.0, 8_000.0],
            topx_ranks: vec![0, 1],
        };
        // Spectrum with NO DB peptide inside precursor mass window
        let spec_empty_db = PreparedMs2Spectrum {
            scan_number: ScanNumber(9002),
            precursor_mz: neutral_mass_to_mz(3333.3333, 2),
            precursor_neutral_mass: 3333.3333,
            ..spec_zero.clone()
        };
        let ms2 = MsmsAnalyzerParams::default_ftms();
        let specs = [spec_zero, spec_empty_db];

        // Default (`include_zero_score = false`) preserves backward compatibility -> None
        let off_ix = search_spectra_indexed(&db, &arena, &params, &reg, &specs, 4.5, &ms2, true);
        assert!(off_ix[0].is_none() && off_ix[1].is_none());

        // Stock mode (`include_zero_score = true`) emits exact `Score == 0.0` hit when `lo < hi`,
        // `None` when `lo == hi`, with 0-ULP indexed vs brute-force parity.
        let on_ix = search_spectra_indexed_with_options(
            &db, &arena, &params, &reg, &specs, 4.5, None, &ms2, true, true,
        );
        let on_bf = search_spectra_bruteforce_with_options(
            &db, &arena, &params, &reg, &specs, 4.5, None, &ms2, true, true,
        );
        assert_eq!(on_ix, on_bf);
        assert!(on_ix[1].is_none(), "no DB candidates -> must stay None");
        let h0 = on_ix[0].expect("in-tolerance zero-score spectrum must emit Score==0 hit");
        assert_eq!(h0.score, 0.0);
        assert_eq!(h0.delta_score, 0.0);
        assert_eq!(h0.matched_peaks, 0);
        assert_eq!(
            db.peptide_sequence(&arena, h0.peptide_id),
            b"LLEKLEK",
            "zero-score tie-break must pick lexicographically largest sequence in [lo, hi)"
        );
    }

    #[test]
    fn rescore_hit_annotated_lowers_dual_kac_score_and_delta_score_preserving_single_kac_stock_4853(
    ) {
        // Exact Stock MaxQuant `MQL [4853] CalcAndromedaScore` + `MsLib [565/528/1300]`:
        // On a `2 Acetyl (K)` top-1 hit (e.g. PXD051809 sc=6640 & sc=20182), `ProcessPeptides`
        // re-scores top-1 with `annotate = true` (`4` diagnostic ions instead of `2`), increasing `n`
        // by `+2` without increasing `k` (only the first copy matches `used[peak]`), lowering both
        // `hit.score` and `hit.delta_score` before `ValidMatch (DeltaScore >= 6.0)`, while leaving
        // any `1 Acetyl (K)` hit 0-ULP unchanged.
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="Acetyl (K)" composition="H(2) C(2) O">
      <position>notCterm</position>
      <modification_site site="K">
         <diagnostic_collection>
            <diagnostic name="acK*" composition="C(7) H(11) O N" />
            <diagnostic name="acK" composition="C(7) H(14) O N(2)" />
         </diagnostic_collection>
      </modification_site>
   </modification>
</modifications>"#;
        let reg = ModificationRegistry::from_xml_str(xml).unwrap();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let arena = ProteinArena::from_fasta_str(
            ">sp|P1|DUAL_HUMAN\nMAKAKEFGR\n",
            None,
            false,
            Some(b"KR"),
        )
        .unwrap();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 2,
            max_n_mods: 3,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (dual_idx, dual_entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"AKAKEFGR"
                    && e.mod_len == 2
            })
            .expect("2x Acetyl (K) AKAKEFGR");
        let (single_idx, single_entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"AKAKEFGR"
                    && e.mod_len == 1
            })
            .expect("1x Acetyl (K) AKAKEFGR");

        let ms2 = MsmsAnalyzerParams::default_ftms();
        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: ms2.water_loss,
            ammonia_loss: ms2.ammonia_loss,
            dependent_losses: ms2.dependent_losses,
            ms2_deisotoped_to_mh_plus: !ms2.higher_charges,
            use_a2_instead_of_b1: true,
        };

        // Synthesize realistic MS2 matching 7 primary ions + acK* (126.0913)
        let mut st_dedup = ResolvedModState::default();
        let mut st_annot = ResolvedModState::default();
        let mut ions = TheoreticalIons::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, dual_entry, &mut st_dedup);
        generate_theoretical_ions_with_diagnostics_into(
            b"AKAKEFGR",
            &st_dedup.res_deltas,
            st_dedup.nterm_delta,
            st_dedup.cterm_delta,
            &st_dedup.dep_losses,
            &st_dedup.diagnostic_mzs,
            cfg,
            &mut ions,
        );
        let mut mzs: Vec<f64> = ions
            .mzs
            .iter()
            .zip(ions.dependent_parent.iter())
            .filter(|(_, &p)| p < 0)
            .take(8)
            .map(|(&m, _)| m)
            .collect();
        mzs.push(st_dedup.diagnostic_mzs[0]);
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let n_pk = mzs.len();
        let spec_dual = PreparedMs2Spectrum {
            scan_number: ScanNumber(6640),
            rt_min: 30.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(dual_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: dual_entry.neutral_mass,
            precursor_intensity: 1e6,
            inv_k0: None,
            mzs,
            intensities: vec![50_000.0; n_pk],
            topx_ranks: (0..n_pk).map(|i| (i % 6) as i32).collect(),
        };

        let (main_score, main_matched) = score_ions_against_spectrum(
            &ions.mzs,
            &ions.dependent_parent,
            &spec_dual.mzs,
            &spec_dual.topx_ranks,
            ms2.match_tolerance,
            ms2.topx as i32,
            ms2.window_da,
            spec_dual.precursor_neutral_mass,
        );
        assert!(
            main_score > 40.0,
            "expected strong dual-Kac score, got {main_score}"
        );

        let mut dual_hit = RawPsmHit {
            scan_number: spec_dual.scan_number,
            mod_peptide_idx: dual_idx as u32,
            peptide_id: dual_entry.peptide_id,
            score: main_score,
            delta_score: 7.0, // passes >= 6.0 before ProcessPeptides!
            matched_peaks: main_matched as u16,
            theo_neutral_mass: dual_entry.neutral_mass,
            obs_mz: spec_dual.precursor_mz,
            charge: 2,
            is_second_peptide: false,
        };
        let second_score = dual_hit.score - dual_hit.delta_score;
        let changed = rescore_hit_annotated_if_multi_diag(
            &mut dual_hit,
            &db,
            &arena,
            &params,
            &reg,
            &spec_dual,
            &ms2,
            &mut st_dedup,
            &mut st_annot,
            &mut ions,
        );
        assert!(
            changed,
            "2x Acetyl (K) hit must trigger ProcessPeptides re-scoring"
        );
        assert!(
            dual_hit.score < main_score - 1.0,
            "duplicate diagnostic ions (+2 to n, +0 to k) must lower 2x Acetyl (K) score (main={main_score:.3}, rescored={:.3})",
            dual_hit.score
        );
        let expected_delta = (dual_hit.score - second_score).max(0.0);
        assert!(
            (dual_hit.delta_score - expected_delta).abs() < 1e-9,
            "delta_score must equal max(0, rescored_top1 - main_top2): expected {expected_delta:.4}, got {:.4}",
            dual_hit.delta_score
        );

        // Single Acetyl (K) hit must NOT change (returns false, 0-ULP unchanged)
        let mut single_hit = RawPsmHit {
            scan_number: ScanNumber(6641),
            mod_peptide_idx: single_idx as u32,
            peptide_id: single_entry.peptide_id,
            score: 88.5,
            delta_score: 12.3,
            matched_peaks: 9,
            theo_neutral_mass: single_entry.neutral_mass,
            obs_mz: neutral_mass_to_mz(single_entry.neutral_mass, 2),
            charge: 2,
            is_second_peptide: false,
        };
        let before = single_hit;
        let single_changed = rescore_hit_annotated_if_multi_diag(
            &mut single_hit,
            &db,
            &arena,
            &params,
            &reg,
            &spec_dual,
            &ms2,
            &mut st_dedup,
            &mut st_annot,
            &mut ions,
        );
        assert!(!single_changed, "1x Acetyl (K) must NOT trigger re-scoring");
        assert_eq!(single_hit, before);
    }

    #[test]
    fn delta_score_uses_exact_string_equality_matching_stock_4838_4853_4925() {
        // Stock `MQL [4838] Identifications::GetDeltaScore`, `[4851] CalcDeltaScore`,
        // `[4853] CalcAndromedaScore`, and `[4925] IdentificationsSp::GetDeltaScore` ALL use
        // `System.String::Equals` (EXACT string equality, NEVER I/L collapse).
        // Reproduces PXD051809 `sc=19620/19631` (`DALLLIFANK` vs `DAIILIFANK`: Stock `Delta score = 0`).
        let fasta = ">sp|P00001|PAR1_HUMAN Par1\nMDALLLIFANKR\n\
                     >sp|P00002|PAR2_HUMAN Par2\nMDAIILIFANKR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 0,
            max_n_mods: 0,
            fixed_mods: Vec::new(),
            variable_mods: Vec::new(),
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let target_idx = db
            .entries
            .iter()
            .position(|e| db.peptide_sequence(&arena, e.peptide_id) == b"DALLLIFANK")
            .expect("DALLLIFANK");
        let entry = db.entries[target_idx];
        let mut ms = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, &entry, &mut ms);
        let ions = generate_theoretical_ions(
            b"DALLLIFANK",
            &ms.res_deltas,
            ms.nterm_delta,
            ms.cterm_delta,
            &ms.dep_losses,
            FragmentGenConfig {
                precursor_charge: 2,
                ms2_deisotoped_to_mh_plus: false,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs: Vec<f64> = ions
            .mzs
            .iter()
            .zip(ions.dependent_parent.iter())
            .filter(|(_, &dep)| dep < 0)
            .map(|(&mz, _)| mz)
            .collect();
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let n_p = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(19620),
            rt_min: 30.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 1e7,
            inv_k0: None,
            mzs,
            intensities: vec![100_000.0; n_p],
            topx_ranks: vec![0; n_p],
        };
        let ms2 = MsmsAnalyzerParams::default_ftms();
        let h_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            false,
        )[0]
        .expect("bf hit");
        let h_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            false,
        )[0]
        .expect("ix hit");
        assert!(
            h_bf.delta_score.abs() < 1e-9 && h_ix.delta_score.abs() < 1e-9,
            "Stock [4838/4853] exact string equality must give delta_score == 0.0 on I/L paralogs DALLLIFANK vs DAIILIFANK, got bf={} ix={}",
            h_bf.delta_score,
            h_ix.delta_score
        );
    }

    #[test]
    fn main_search_top10_then_filter_by_indiv_tol_matches_stock_484_5802_4853() {
        // Stock `MsLib [422, 484] GetBestN(N=10)` searches at `mainSearchTol (4.5 ppm)` FIRST,
        // keeping only Top-10 candidates, and THEN `MQL [5802] FilterMultiIdentifications` drops
        // out-of-tolerance (`|dm| > indiv_tol`) candidates from those Top-10.
        // Reproduces PXD029508 `sc=9994` & PXD036307 `sc=7518` (`ST_ds == ST_score`):
        // - True peptide `AAADEFGHIK` at 0.0 ppm (high score > 80)
        // - 10 distinct peptides differing by +3.2 ppm? Actually same exact mass peptides won't differ by 3.2 ppm
        //   unless their AA compositions differ slightly (~0.003 Da on ~1100 Da = ~2.7 ppm!).
        // Use a real composition pair differing by +0.0029 Da (~2.5 ppm on 1160 Da):
        //   Q (128.058578) vs K (128.094963) is 0.036 Da (too big);
        //   `GA` (128.058578) == `Q` (0 Da);
        //   `AG` + `S` vs ... Let's use `F` (147.068414) vs `M(Ox)` (147.035400) = 0.033 Da;
        //   Even cleaner: `N` (114.042927) + `R` (156.101111) = 270.144038 vs `Q` (128.058578) + `K` (128.094963) = 256.153541;
        //   Classic ~2.8 ppm near-isobaric pair in proteomics (0.00337 Da on ~1150 Da = 2.9 ppm!):
        //   `G`+`N` (171.064391) vs `V`+`S`? No: `C(Cam)`+`G` vs `K`+`A`? No:
        //   `E` (129.042593) + `S` (87.032028) = 216.074621 vs `T` (101.047678) + `D` (115.026943) = 216.074621 (0 Da)
        //   `H` (137.058912) + `V` (99.068414) = 236.127326 vs `R` (156.101111) + `P` (97.052764)?
        //   Exact +0.00337 Da pair: `V` (99.068414) + `W` (186.079313) = 285.147727 vs `R` (156.101111) + `E` (129.042593) = 285.143704 -> diff = +0.004023 Da!
        //   On a ~1400 Da peptide, 0.004023 Da = +2.87 ppm (inside 4.5 ppm, outside 0.8 ppm!).
        // Build 1 true peptide `AREMNPQSTVWAK` (using `RE`, neutral mass ~1488 Da),
        // 10 distinct off-mass permutations containing `VW` instead of `RE` (+0.004023 Da = +2.70 ppm) that share the C-term `MNPQSTVWAK` suffix (so they score ~45, filling ranks 2..11 -> top-10!),
        // and 1 weak on-mass (`RE`) decoy/peptide `STPQNMREAWVK` at 0.0 ppm that shares only 2 ions (scores ~8, rank #12 within 4.5 ppm!).
        let fasta = concat!(
            ">sp|P00001|TRUE True\nMAREMNPQSTVVAAK\n",
            ">sp|P00002|WEAK WeakOnMass\nMAVVTASQPNMREAK\n",
            ">sp|P00003|OFF1 Off1\nMAVWMNPQSTVVAAK\n",
            ">sp|P00004|OFF2 Off2\nMVAWMNPQSTVVAAK\n",
            ">sp|P00005|OFF3 Off3\nMWVAMNPQSTVVAAK\n",
            ">sp|P00006|OFF4 Off4\nMVWAMNPQSTVVAAK\n",
            ">sp|P00007|OFF5 Off5\nMWAVMNPQSTVVAAK\n",
            ">sp|P00008|OFF6 Off6\nMAWVMNPQSTVVAAK\n",
            ">sp|P00009|OFF7 Off7\nMAVMWNPQSTVVAAK\n",
            ">sp|P00010|OFF8 Off8\nMAWMVNPQSTVVAAK\n",
            ">sp|P00011|OFF9 Off9\nMVAMWNPQSTVVAAK\n",
            ">sp|P00012|OFF10 Off10\nMWAMVNPQSTVVAAK\n",
        );
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            max_n_mods: 0,
            fixed_mods: Vec::new(),
            variable_mods: Vec::new(),
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let true_idx = db
            .entries
            .iter()
            .position(|e| db.peptide_sequence(&arena, e.peptide_id) == b"AREMNPQSTVVAAK")
            .expect("AREMNPQSTVVAAK");
        let weak_idx = db
            .entries
            .iter()
            .position(|e| db.peptide_sequence(&arena, e.peptide_id) == b"AVVTASQPNMREAK")
            .expect("weak on-mass peptide");
        let true_entry = db.entries[true_idx];
        let weak_entry = db.entries[weak_idx];
        assert!(
            ((weak_entry.neutral_mass - true_entry.neutral_mass).abs() / true_entry.neutral_mass)
                * 1e6
                < 0.01,
            "weak peptide must have identical mass to true peptide"
        );
        // Generate fragment spectrum from true peptide + 1 weak-only b-ion so weak scores > 0 but far below the 10 OFF peptides
        let mut ms = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, &true_entry, &mut ms);
        let cfg = FragmentGenConfig {
            precursor_charge: 2,
            ms2_deisotoped_to_mh_plus: false,
            use_a2_instead_of_b1: true,
            ..FragmentGenConfig::default()
        };
        let true_ions = generate_theoretical_ions(
            b"AREMNPQSTVVAAK",
            &ms.res_deltas,
            ms.nterm_delta,
            ms.cterm_delta,
            &ms.dep_losses,
            cfg,
        );
        let weak_seq = db.peptide_sequence(&arena, weak_entry.peptide_id);
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, &weak_entry, &mut ms);
        let weak_ions = generate_theoretical_ions(
            weak_seq,
            &ms.res_deltas,
            ms.nterm_delta,
            ms.cterm_delta,
            &ms.dep_losses,
            cfg,
        );
        let mut mzs: Vec<f64> = true_ions
            .mzs
            .iter()
            .zip(true_ions.dependent_parent.iter())
            .filter(|(_, &dep)| dep < 0)
            .map(|(&mz, _)| mz)
            .collect();
        // Add 2 weak-only primary ions so weak peptide scores > 0 if searched alone inside 0.8 ppm
        for (&mz, &dep) in weak_ions.mzs.iter().zip(weak_ions.dependent_parent.iter()) {
            if dep < 0 && !mzs.iter().any(|&x| (x - mz).abs() < 0.05) {
                mzs.push(mz);
                if mzs.len() >= 30 {
                    break;
                }
            }
        }
        mzs.sort_by(f64::total_cmp);
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-5);
        let n_p = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(9994),
            rt_min: 22.5,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(true_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: true_entry.neutral_mass,
            precursor_intensity: 1e8,
            inv_k0: None,
            mzs,
            intensities: vec![100_000.0; n_p],
            topx_ranks: vec![0; n_p],
        };
        let ms2 = MsmsAnalyzerParams::default_ftms();
        let indiv_tols = [0.8_f64];
        let h_bf = search_spectra_bruteforce_with_tols(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            Some(&indiv_tols),
            &ms2,
            false,
        )[0]
        .expect("bf hit");
        let h_ix = search_spectra_indexed_with_tols(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            Some(&indiv_tols),
            &ms2,
            false,
        )[0]
        .expect("ix hit");
        assert_eq!(
            db.peptide_sequence(&arena, h_ix.peptide_id),
            b"AREMNPQSTVVAAK"
        );
        assert!(
            (h_bf.delta_score - h_bf.score).abs() < 1e-9
                && (h_ix.delta_score - h_ix.score).abs() < 1e-9,
            "Stock [484/5802/4853]: Top-10 at 4.5 ppm contains 1 true + 9 off-mass (+2.7 ppm) peptides; filtering to 0.8 ppm drops all 9 off-mass runner-ups leaving delta_score == score (bf: ds={} vs s={}, ix: ds={} vs s={})",
            h_bf.delta_score,
            h_bf.score,
            h_ix.delta_score,
            h_ix.score
        );
    }

    #[test]
    fn bounded_slab_partition_caps_entry_span_and_splits_empty_gaps() {
        // Reproduces PXD040466 (maxNmods=5, GlyGly K) where one 250 Da window holds >1.5M entries,
        // causing 12 concurrent Rayon slabs to exceed 22 GB RSS.
        // Bounded partitioning must cap each multi-spectrum slab at `max_slab_entries` and avoid
        // bridging unqueried gaps > `max_slab_gap`, while covering every spectrum's `[lo, hi)`.
        let key_a = SlabGroupKey {
            is_etd: false,
            emit_2plus: false,
        };
        let key_b = SlabGroupKey {
            is_etd: false,
            emit_2plus: true,
        };
        let keyed: Vec<(SlabGroupKey, usize, usize, usize, f64)> = vec![
            (key_a, 0, 0, 40_000, 4.5),
            (key_a, 1, 35_000, 90_000, 4.5),
            (key_a, 2, 85_000, 140_000, 4.5), // merging with 0 would span 140_000 > 100_000 -> new slab!
            (key_a, 3, 200_000, 205_000, 4.5), // gap 60_000 > 16_000 -> new slab!
            (key_b, 4, 200_000, 205_000, 4.5), // different fragment key -> new slab!
        ];

        let slabs = partition_keyed_specs_into_bounded_slabs(&keyed, 100_000, 16_000);
        assert_eq!(slabs, vec![(0, 2), (2, 3), (3, 4), (4, 5)]);
        for (g_lo, g_hi) in slabs {
            let group = &keyed[g_lo..g_hi];
            let k0 = group[0].0;
            let entry_lo = group.iter().map(|x| x.2).min().unwrap();
            let entry_hi = group.iter().map(|x| x.3).max().unwrap();
            assert!(group.iter().all(|x| x.0 == k0));
            if group.len() > 1 {
                assert!(entry_hi - entry_lo <= 100_000);
            }
        }
    }

    #[test]
    fn rescore_hit_annotated_top2_if_multi_diag_rescores_both_top1_and_top2_preserving_delta_score()
    {
        // Reproduces Stock MaxQuant CIL `MQL [4853] Identifications::CalcAndromedaScore` (`IL_0015..01ad`):
        // PXD051809 sc=3829 (`_K(Ac)K(Ac)INAGINR_` vs `#2 _LGK(Ac)NQK(Ac)GLR_`, BOTH `2 Acetyl (K)`):
        // Both peptides share exact neutral mass (`I+N+A == L+G+Q == C13H22N4O4`) and BOTH carry 2 copies
        // of `Acetyl (K)` (`2 * 2 = 4` diagnostic ions in `MsLib [1300]` vs `2` deduplicated in `[1301]`).
        // Re-scoring BOTH `#1` and `#2` via `rescore_hit_annotated_top2_if_multi_diag` drops `#1` AND `#2`
        // together, preserving `Delta score` instead of artificially collapsing it!
        let fasta = "\
>sp|P03829|TOP1_HUMAN Top1\n\
MRKKINAGINRR\n\
>sp|P03830|TOP2_HUMAN Top2\n\
MRLGKNQKGLRR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="Acetyl (K)" composition="H(2) C(2) O">
      <position>notCterm</position>
      <modification_site site="K">
         <diagnostic_collection>
            <diagnostic name="acK*" composition="C(7) H(11) O N" />
            <diagnostic name="acK" composition="C(7) H(14) O N(2)" />
         </diagnostic_collection>
      </modification_site>
   </modification>
</modifications>"#;
        let reg = ModificationRegistry::from_xml_str(xml).expect("reg");
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 7,
            max_n_mods: 2,
            variable_mods: vec![kac],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        let e1_idx = db
            .entries
            .iter()
            .position(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"KKINAGINR"
                    && e.mod_len == 2
            })
            .expect("2x Acetyl KKINAGINR");
        let e2_idx = db
            .entries
            .iter()
            .position(|e| {
                !db.peptide(e.peptide_id).unwrap().is_decoy(&arena)
                    && db.peptide_sequence(&arena, e.peptide_id) == b"LGKNQKGLR"
                    && e.mod_len == 2
            })
            .expect("2x Acetyl LGKNQKGLR");
        let e1 = db.entries[e1_idx];
        let e2 = db.entries[e2_idx];
        assert!(
            (e1.neutral_mass - e2.neutral_mass).abs() < 1e-6,
            "KKINAGINR and LGKNQKGLR must be exact isobars"
        );

        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: false,
            use_a2_instead_of_b1: true,
        };
        let mut st1 = ResolvedModState::default();
        let mut st2 = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, &e1, &mut st1);
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, &e2, &mut st2);
        let ions1 = generate_theoretical_ions(
            b"KKINAGINR",
            &st1.res_deltas,
            st1.nterm_delta,
            st1.cterm_delta,
            &st1.dep_losses,
            cfg,
        );
        let ions2 = generate_theoretical_ions(
            b"LGKNQKGLR",
            &st2.res_deltas,
            st2.nterm_delta,
            st2.cterm_delta,
            &st2.dep_losses,
            cfg,
        );
        let mut u1: Vec<f64> = ions1
            .mzs
            .iter()
            .copied()
            .filter(|&m1| ions2.mzs.iter().all(|&m2| (m1 - m2).abs() > 0.1))
            .collect();
        let mut u2: Vec<f64> = ions2
            .mzs
            .iter()
            .copied()
            .filter(|&m2| ions1.mzs.iter().all(|&m1| (m2 - m1).abs() > 0.1))
            .collect();
        u1.sort_by(f64::total_cmp);
        u1.dedup_by(|a, b| (*a - *b).abs() < 0.1);
        u2.sort_by(f64::total_cmp);
        u2.dedup_by(|a, b| (*a - *b).abs() < 0.1);
        assert!(u1.len() >= 8 && u2.len() >= 7);

        let mut mzs = Vec::new();
        mzs.extend_from_slice(&u1[..8]);
        mzs.extend_from_slice(&u2[..7]);
        mzs.sort_by(f64::total_cmp);
        let n_p = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(3829),
            rt_min: 14.2,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(e1.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: e1.neutral_mass,
            precursor_intensity: 5e6,
            inv_k0: None,
            mzs,
            intensities: vec![50_000.0; n_p],
            topx_ranks: vec![0; n_p],
        };
        let mut ms2 = MsmsAnalyzerParams::default_ftms();
        ms2.water_loss = false;
        ms2.ammonia_loss = false;
        ms2.dependent_losses = false;

        let ix = search_spectra_indexed_with_options_and_second(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            None,
            &ms2,
            true,
            false,
        );
        let bf = search_spectra_bruteforce_with_options_and_second(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            None,
            &ms2,
            true,
            false,
        );
        assert_eq!(ix, bf);
        let (mut hit_top2, second_idx) = ix[0].expect("hit with second");
        assert_eq!(hit_top2.mod_peptide_idx, e1_idx as u32);
        assert_eq!(second_idx, Some(e2_idx as u32));

        let mut hit_top1_only = hit_top2;
        let orig_score = hit_top2.score;
        let orig_delta = hit_top2.delta_score;

        let mut st_d = ResolvedModState::default();
        let mut st_a = ResolvedModState::default();
        let mut ions_buf = TheoreticalIons::default();

        assert!(rescore_hit_annotated_if_multi_diag(
            &mut hit_top1_only,
            &db,
            &arena,
            &params,
            &reg,
            &spec,
            &ms2,
            &mut st_d,
            &mut st_a,
            &mut ions_buf,
        ));
        assert!(rescore_hit_annotated_top2_if_multi_diag(
            &mut hit_top2,
            second_idx,
            &db,
            &arena,
            &params,
            &reg,
            &spec,
            &ms2,
            &mut st_d,
            &mut st_a,
            &mut ions_buf,
        ));

        assert!(hit_top2.score < orig_score - 1.0);
        assert!((hit_top2.score - hit_top1_only.score).abs() < 1e-12);
        // Re-scoring #2 alongside #1 restores the lost Delta score (~3-4 pts higher than top-1-only!)
        assert!(
            hit_top2.delta_score > hit_top1_only.delta_score + 1.0,
            "rescoring #2 must preserve Delta score: top2_ds={} vs top1_only_ds={} (orig_ds={})",
            hit_top2.delta_score,
            hit_top1_only.delta_score,
            orig_delta
        );
    }

    #[test]
    fn indexed_and_bruteforce_search_match_0_ulp_on_phospho_star_only_spectrum() {
        use mq_core::chem::{aa_monoisotopic_mass, neutral_mass_to_mz, MASS_PROTON, MASS_WATER};
        use mq_io::MassAnalyzer;

        let fasta = ">sp|P1|PHOS_HUMAN\nMAASPVLGAR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let phos = reg.get_by_title("Phospho (STY)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 0,
            max_n_mods: 1,
            variable_mods: vec![phos.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let (entry_idx, entry) = db
            .entries
            .iter()
            .enumerate()
            .find(|(_, e)| {
                db.peptide_sequence(&arena, e.peptide_id) == b"AASPVLGAR" && e.mod_len == 1
            })
            .expect("AAS(ph)PVLGAR");

        // Build spectrum containing ONLY y_7*, y_8* (-97.976895 Da) and b_3*..b_8* (ZERO intact b/y peaks!)
        let seq = b"AASPVLGAR";
        let h3po4 = phos.neutral_losses_for_site(b'S')[0];
        let mut mzs = Vec::new();
        let mut pref = 0.0;
        for (i, &aa) in seq[..seq.len() - 1].iter().enumerate() {
            pref += aa_monoisotopic_mass(aa).unwrap() + if i == 2 { phos.delta_mass } else { 0.0 };
            if i >= 2 {
                mzs.push(pref + MASS_PROTON - h3po4);
            }
        }
        let mut suff = 0.0;
        for (ord, &aa) in seq[1..].iter().rev().enumerate() {
            let pos = seq.len() - 1 - ord;
            suff +=
                aa_monoisotopic_mass(aa).unwrap() + if pos == 2 { phos.delta_mass } else { 0.0 };
            if pos <= 2 {
                mzs.push(suff + MASS_WATER + MASS_PROTON - h3po4);
            }
        }
        mzs.sort_by(f64::total_cmp);
        let n_p = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(9001),
            rt_min: 10.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 1e6,
            inv_k0: None,
            mzs,
            intensities: vec![50_000.0; n_p],
            topx_ranks: vec![0; n_p],
        };
        let ms2 = MsmsAnalyzerParams::default_ftms();
        let ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        );
        let bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec),
            4.5,
            &ms2,
            true,
        );
        assert_eq!(
            ix, bf,
            "indexed and bruteforce must match 0-ULP on y*/b* spectrum"
        );
        let hit = ix[0].expect("must identify phosphopeptide from y*/b* ions alone");
        assert_eq!(hit.mod_peptide_idx, entry_idx as u32);
        assert!(
            hit.score > 40.0,
            "expected strong Phospho NL score > 40, got {}",
            hit.score
        );
    }

    #[test]
    fn exact_score_tie_prefers_smaller_mass_error_then_fewer_modifications_stock_484() {
        use mq_core::chem::{aa_monoisotopic_mass, MASS_PROTON, MASS_WATER};
        // Reproduces Stock MaxQuant CIL `MsLib [484] AndromedaScore::GetBestN` (`IL_0415..0452`)
        // observed on PXD008320 `058381:2136` and `010304:2670`:
        // 1) On an exact Andromeda score tie between two candidates of slightly different mass
        //    (`|mass_err|`), Stock sorts by `(score, -|theo_mass - prec_mass|, sequence)` + Revert,
        //    so smaller `|theo_mass - prec_mass|` beats lexicographically larger sequence.
        // 2) On an exact `(score, mass, sequence)` tie between `1 Dimethyl (K)` (+28.031300 Da) and
        //    `2 Methyl (KR)` (+2 * 14.015650 = +28.031300 Da) on `SESKKEK` (`010304:2670`),
        //    `1 Dimethyl (K)` (fewer modifications) must win over `2 Methyl (KR)`.
        let fasta = "\
>sp|P10001|TIE_MASS_A\nMRAAQGGGK\n\
>sp|P10002|TIE_MASS_B\nMRZAAKGGK\n\
>sp|P10003|SES_TEST\nMRSESKKEKR\n";
        // Wait: use real AA pair with tiny mass difference < 4.5 ppm:
        // `K` (128.094963) vs `Q` (128.058578) is too big (36 mDa);
        // `AAQ...` vs `...`: `Oxidation (M) + Acetyl` vs `2 Oxidation (M)` has ~0.002 Da?
        // Exact real pair from 008320: `LMMKDMIR` (2 Ox(M) + DiMe(K)) vs `MAKMFDLR` (Ac(N-term) + DiMe(K) + Ox(M)):
        //   Wait: `O` = 15.994915, `C2H2O` (Acetyl) = 42.010565; let's use exact `M+Ox` (147.035400) vs `F` (147.068414) -> 33 mDa;
        //   Even cleaner: `GG` (114.042927) vs `N` (114.042927) = 0 Da; `C3H6O` vs `...`:
        //   `K` + `G` = 185.116427 vs `Q` + `G` = 185.080041;
        //   Exact sub-4-ppm real pair: `LMMKDMIR` (+2 Ox + 1 DiMe) vs `MAKMFDLR` (+Ac + 1 Ox + 1 DiMe)?
        //   Let's check: L+M+M+K+D+M+I+R + 2*O + C2H4 vs M+A+K+M+F+D+L+R + C2H2O + O + C2H4:
        //   Difference = (M + O + I) - (A + F + C2H2O) = (131.040485 + 15.994915 + 113.084064) - (71.037114 + 147.068414 + 42.010565)
        //              = 260.119464 - 260.116093 = +0.003371 Da = +3.07 ppm on a 1096 Da peptide!!
        //   EXACT SAME PAIR AS PXD008320 `058381:2136`!!
        let _ = fasta;
        let fasta_real = "\
>sp|P20001|LM_TEST\nMRLMMKDMIRR\n\
>sp|P20002|MA_TEST\nMAKMFDLRK\n\
>sp|P20003|SES_TEST\nMRSESKKEKR\n";
        let arena = ProteinArena::from_fasta_str(fasta_real, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let ox = reg.get_by_title("Oxidation (M)").unwrap().clone();
        let nt_ac = reg.get_by_title("Acetyl (Protein N-term)").unwrap().clone();
        let me = reg.get_by_title("Methyl (KR)").unwrap().clone();
        let dime = reg.get_by_title("Dimethyl (KR)").unwrap().clone();

        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 3,
            max_n_mods: 3,
            variable_mods: vec![ox.clone(), nt_ac.clone(), me.clone(), dime.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        // --- Part 1: Smaller |mass_err| beats lexicographically larger sequence ('MA...' > 'LM...') ---
        let lm_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"LMMKDMIR"
                    && e.mod_len == 3
                    && db
                        .entry_mods(e)
                        .iter()
                        .filter(|m| m.mod_id == ox.id)
                        .count()
                        == 2
                    && db
                        .entry_mods(e)
                        .iter()
                        .filter(|m| m.mod_id == dime.id)
                        .count()
                        == 1
            })
            .expect("LMMKDMIR + 2 Ox + DiMe");
        let ma_entry = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"MAKMFDLR"
                    && e.mod_len == 3
                    && db
                        .entry_mods(e)
                        .iter()
                        .filter(|m| m.mod_id == nt_ac.id)
                        .count()
                        == 1
                    && db
                        .entry_mods(e)
                        .iter()
                        .filter(|m| m.mod_id == ox.id)
                        .count()
                        == 1
                    && db
                        .entry_mods(e)
                        .iter()
                        .filter(|m| m.mod_id == dime.id)
                        .count()
                        == 1
            })
            .expect("MAKMFDLR + Ac + Ox + DiMe");
        let dm_ppm =
            ((lm_entry.neutral_mass - ma_entry.neutral_mass).abs() / lm_entry.neutral_mass) * 1e6;
        assert!(
            dm_ppm > 1.0 && dm_ppm < 4.5,
            "expected ~3.07 ppm mass separation between LMMKDMIR and MAKMFDLR, got {dm_ppm:.3} ppm"
        );

        // Feed ONLY y1 (R = 175.1190 Da) so BOTH LMMKDMIR and MAKMFDLR get the EXACT same score (same length=8, same n_ions, 1 matched ion)
        let y1_r = aa_monoisotopic_mass(b'R').unwrap() + MASS_WATER + MASS_PROTON;
        let spec_mass = PreparedMs2Spectrum {
            scan_number: ScanNumber(2136),
            rt_min: 15.0,
            analyzer: MassAnalyzer::Itms,
            frag: FragMethod::Cid,
            // Place precursor mass EXACTLY at LMMKDMIR (0.0 ppm error vs ~3.07 ppm error for MAKMFDLR)
            precursor_mz: neutral_mass_to_mz(lm_entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: lm_entry.neutral_mass,
            precursor_intensity: 1e6,
            inv_k0: None,
            mzs: vec![y1_r],
            intensities: vec![50_000.0],
            topx_ranks: vec![0],
        };
        let mut ms2_itms = MsmsAnalyzerParams::default_itms();
        ms2_itms.water_loss = false;
        ms2_itms.ammonia_loss = false;
        ms2_itms.dependent_losses = false;
        let hit_m_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec_mass),
            4.5,
            &ms2_itms,
            false,
        )[0]
        .expect("indexed mass-tie hit");
        let hit_m_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec_mass),
            4.5,
            &ms2_itms,
            false,
        )[0]
        .expect("bruteforce mass-tie hit");
        assert_eq!(hit_m_ix, hit_m_bf);
        assert_eq!(
            db.peptide_sequence(&arena, hit_m_ix.peptide_id),
            b"LMMKDMIR",
            "Stock MsLib [484] must break exact score tie by smaller |mass_err| before sequence (0.0 ppm LMMKDMIR over 3.1 ppm MAKMFDLR)"
        );

        // --- Part 2: Exact (score, mass, seq) tie prefers fewer modifications (1 Dimethyl (K) over 2 Methyl (KR)) ---
        let ses_dime = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"SESKKEK"
                    && e.mod_len == 1
                    && db.entry_mods(e)[0].mod_id == dime.id
                    && db.entry_mods(e)[0].pos == 3
            })
            .expect("SESK(DiMe)KEK");
        // Feed ONLY ions outside the K3-K4 gap (b2, b3, y1, y2, b5, b6) so SESK(DiMe)KEK and SESK(Me)K(Me)EK score bit-identically!
        let mut st = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, ses_dime, &mut st);
        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Cid,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: false,
            use_a2_instead_of_b1: true,
        };
        let ions_dime = generate_theoretical_ions(
            b"SESKKEK",
            &st.res_deltas,
            st.nterm_delta,
            st.cterm_delta,
            &st.dep_losses,
            cfg,
        );
        let ses_2me = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"SESKKEK"
                    && e.mod_len == 2
                    && db.entry_mods(e).iter().all(|m| m.mod_id == me.id)
                    && db.entry_mods(e)[0].pos == 3
                    && db.entry_mods(e)[1].pos == 4
            })
            .expect("SESK(Me)K(Me)EK");
        let mut st2 = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, ses_2me, &mut st2);
        let ions_2me = generate_theoretical_ions(
            b"SESKKEK",
            &st2.res_deltas,
            st2.nterm_delta,
            st2.cterm_delta,
            &st2.dep_losses,
            cfg,
        );
        let mut shared_ses: Vec<f64> = ions_dime
            .mzs
            .iter()
            .copied()
            .filter(|&m1| ions_2me.mzs.iter().any(|&m2| (m1 - m2).abs() < 1e-4))
            .collect();
        shared_ses.sort_by(f64::total_cmp);
        shared_ses.dedup_by(|a, b| (*a - *b).abs() < 1e-4);

        let spec_ses = PreparedMs2Spectrum {
            scan_number: ScanNumber(2670),
            rt_min: 18.0,
            analyzer: MassAnalyzer::Itms,
            frag: FragMethod::Cid,
            precursor_mz: neutral_mass_to_mz(ses_dime.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: ses_dime.neutral_mass,
            precursor_intensity: 1e6,
            inv_k0: None,
            topx_ranks: vec![0; shared_ses.len()],
            intensities: vec![50_000.0; shared_ses.len()],
            mzs: shared_ses,
        };
        let hit_s_ix = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec_ses),
            4.5,
            &ms2_itms,
            false,
        )[0]
        .expect("indexed ses hit");
        let hit_s_bf = search_spectra_bruteforce(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec_ses),
            4.5,
            &ms2_itms,
            false,
        )[0]
        .expect("bruteforce ses hit");
        assert_eq!(hit_s_ix, hit_s_bf);
        let win_entry = &db.entries[hit_s_ix.mod_peptide_idx as usize];
        assert_eq!(
            win_entry.mod_len, 1,
            "On exact (score, mass, seq) tie on SESKKEK (010304:2670), 1 Dimethyl (K) must beat 2 Methyl (KR), got mod_len={}",
            win_entry.mod_len
        );
    }
}
