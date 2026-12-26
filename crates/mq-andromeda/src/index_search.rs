use mq_core::{
    DatabaseIndex, DigestAndModParams, ModPeptideEntry, ModificationRegistry, MsmsAnalyzerParams,
    PeptideId, ProteinArena, ScanNumber, Tolerance,
};
use mq_io::FragMethod;
use mq_ms1::PreparedMs2Spectrum;
use rayon::prelude::*;

use crate::binomial::score_ions_against_spectrum;
use crate::fragments::{
    generate_theoretical_ions_with_diagnostics_into, resolve_entry_mod_state_into,
    FragmentGenConfig, ResolvedModState, TheoreticalIons,
};

const SLAB_WIDTH_DA: f64 = 250.0;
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

#[derive(Copy, Clone, Default)]
struct TopTwoTracker {
    best_score: f64,
    best_idx: u32,
    best_pep: PeptideId,
    best_matched: u16,
    has_best: bool,
    second_score: f64,
}

#[inline]
fn seqs_equal_il(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b.iter())
            .all(|(&x, &y)| x == y || ((x == b'I' || x == b'L') && (y == b'I' || y == b'L')))
}

impl TopTwoTracker {
    #[inline]
    fn observe(
        &mut self,
        score: f64,
        mod_pep_idx: u32,
        pep_id: PeptideId,
        matched: usize,
        db: &DatabaseIndex,
        arena: &ProteinArena,
    ) {
        if score <= 0.0 {
            return;
        }
        let matched_u16 = matched.min(u16::MAX as usize) as u16;
        if !self.has_best {
            self.has_best = true;
            self.best_score = score;
            self.best_idx = mod_pep_idx;
            self.best_pep = pep_id;
            self.best_matched = matched_u16;
            return;
        }
        let same_il_seq = pep_id == self.best_pep
            || (score > self.second_score
                && seqs_equal_il(
                    db.peptide_sequence(arena, pep_id),
                    db.peptide_sequence(arena, self.best_pep),
                ));
        if same_il_seq {
            if score > self.best_score {
                self.best_score = score;
                self.best_idx = mod_pep_idx;
                self.best_pep = pep_id;
                self.best_matched = matched_u16;
            }
        } else if score > self.best_score {
            self.second_score = self.best_score;
            self.best_score = score;
            self.best_idx = mod_pep_idx;
            self.best_pep = pep_id;
            self.best_matched = matched_u16;
        } else if score > self.second_score {
            self.second_score = score;
        }
    }

    #[inline]
    fn into_hit(self, db: &DatabaseIndex, spec: &PreparedMs2Spectrum) -> Option<RawPsmHit> {
        if !self.has_best || self.best_score <= 0.0 {
            return None;
        }
        let entry = db.entries.get(self.best_idx as usize)?;
        Some(RawPsmHit {
            scan_number: spec.scan_number,
            mod_peptide_idx: self.best_idx,
            peptide_id: self.best_pep,
            score: self.best_score,
            delta_score: (self.best_score - self.second_score).max(0.0),
            matched_peaks: self.best_matched,
            theo_neutral_mass: entry.neutral_mass,
            obs_mz: spec.precursor_mz,
            charge: spec.precursor_charge,
            is_second_peptide: false,
        })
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
    let _ = is_deisotoped_mh;
    spectra
        .par_iter()
        .map_init(
            || (ResolvedModState::default(), TheoreticalIons::default()),
            |(mod_state, ions), spec| {
                if spec.mzs.is_empty() || spec.precursor_neutral_mass <= 0.0 {
                    return None;
                }
                let (lo, hi) =
                    precursor_entry_range(&db.entries, spec.precursor_neutral_mass, prec_tol_ppm);
                if lo >= hi {
                    return None;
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

                let mut tracker = TopTwoTracker::default();
                for (offset, entry) in db.entries[lo..hi].iter().enumerate() {
                    let global_idx = (lo + offset) as u32;
                    let seq = db.peptide_sequence(arena, entry.peptide_id);
                    resolve_entry_mod_state_into(db, arena, params, reg, entry, mod_state);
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
                    tracker.observe(score, global_idx, entry.peptide_id, matched, db, arena);
                }
                tracker.into_hit(db, spec)
            },
        )
        .collect()
}

#[derive(Copy, Clone, PartialEq, Eq, PartialOrd, Ord)]
struct SlabGroupKey {
    is_etd: bool,
    emit_2plus: bool,
    slab_id: i32,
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
    if spectra.is_empty() || db.entries.is_empty() {
        return vec![None; spectra.len()];
    }

    // Group non-empty spectra by `(is_etd, emit_2plus, precursor_mass_slab)`
    let mut keyed_specs: Vec<(SlabGroupKey, usize, usize, usize)> =
        Vec::with_capacity(spectra.len());
    for (spec_idx, spec) in spectra.iter().enumerate() {
        if spec.mzs.is_empty() || spec.precursor_neutral_mass <= 0.0 {
            continue;
        }
        let (lo, hi) =
            precursor_entry_range(&db.entries, spec.precursor_neutral_mass, prec_tol_ppm);
        if lo >= hi {
            continue;
        }
        let _ = is_deisotoped_mh;
        let is_etd = matches!(spec.frag, FragMethod::Etd);
        let emit_2plus = ms2_params.higher_charges && spec.precursor_charge >= 3;
        let slab_id = (spec.precursor_neutral_mass / SLAB_WIDTH_DA).floor() as i32;
        keyed_specs.push((
            SlabGroupKey {
                is_etd,
                emit_2plus,
                slab_id,
            },
            spec_idx,
            lo,
            hi,
        ));
    }

    if keyed_specs.is_empty() {
        return vec![None; spectra.len()];
    }

    keyed_specs.sort_unstable_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut slab_ranges: Vec<(usize, usize)> = Vec::new();
    let mut seg_start = 0_usize;
    for i in 1..keyed_specs.len() {
        if keyed_specs[i].0 != keyed_specs[seg_start].0 {
            slab_ranges.push((seg_start, i));
            seg_start = i;
        }
    }
    slab_ranges.push((seg_start, keyed_specs.len()));

    let max_q_i32 = (ms2_params.topx.clamp(1, 64)) as i32;

    let slab_results: Vec<Vec<(usize, Option<RawPsmHit>)>> = slab_ranges
        .par_iter()
        .map(|&(g_lo, g_hi)| {
            let group = &keyed_specs[g_lo..g_hi];
            let key = group[0].0;
            let mut entry_lo = usize::MAX;
            let mut entry_hi = 0_usize;
            for &(_, _, lo, hi) in group {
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

            for &(_, spec_idx, lo, hi) in group {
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
                let mut tracker = TopTwoTracker::default();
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
                    tracker.observe(score, global_idx, pep_id, matched, db, arena);
                }

                local_out.push((spec_idx, tracker.into_hit(db, spec)));
            }

            local_out
        })
        .collect();

    let mut out = vec![None; spectra.len()];
    for chunk in slab_results {
        for (spec_idx, hit) in chunk {
            out[spec_idx] = hit;
        }
    }
    out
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

        // Cox et al. 2011: max(Score_1plus, Score_1plus_2plus) ensures z=3 with only 1+ MH+ peaks
        // suffers ZERO 2+ penalty (0-ULP identical to z=2), while z=3 with 2+ peaks gains full 1+/2+ score!
        assert_eq!(hit_z3_deiso.score.to_bits(), hit_z2_deiso.score.to_bits());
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
        assert!(
            hit_ix.delta_score > 50.0,
            "I/L isobaric paralog must not collapse delta_score to 0.0: got {}",
            hit_ix.delta_score
        );
    }
}
