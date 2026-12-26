use mq_core::chem::MASS_PROTON;
use mq_core::digest::{MOD_POS_CTERM, MOD_POS_NTERM};
use mq_core::{
    DatabaseIndex, DigestAndModParams, ModId, ModPeptideEntry, ModificationDef,
    ModificationRegistry, MsmsAnalyzerParams, ProteinArena,
};
use mq_ms1::PreparedMs2Spectrum;

use crate::binomial::score_ions_against_spectrum;
use crate::fragments::{
    generate_theoretical_ions_with_diagnostics_into, FragmentGenConfig, TheoreticalIons,
};

const MAX_EXACT_COMBINATIONS: usize = 256;

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct SiteLocalization {
    pub residue_offset: usize,
    pub prob: f64,
    pub score_diff: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct LocalizationResult {
    pub mod_id: ModId,
    pub probabilities_seq: String,
    pub site_probs: Vec<SiteLocalization>,
    pub best_localization_score: f64,
}

#[inline]
fn binom_capped(n: usize, k: usize, cap: usize) -> usize {
    if k > n {
        return 0;
    }
    let k_eff = k.min(n - k);
    let mut acc = 1_usize;
    for i in 0..k_eff {
        acc = acc.saturating_mul(n - i) / (i + 1);
        if acc > cap {
            return cap + 1;
        }
    }
    acc
}

fn format_probabilities_seq(seq: &[u8], site_probs: &[SiteLocalization]) -> String {
    let mut out = String::with_capacity(seq.len() + site_probs.len() * 7);
    for (idx, &aa) in seq.iter().enumerate() {
        out.push(aa as char);
        if let Some(sp) = site_probs.iter().find(|s| s.residue_offset == idx) {
            if sp.prob >= 0.9995 {
                out.push_str("(1)");
            } else if sp.prob >= 0.0005 {
                let raw = format!("{:.3}", sp.prob);
                let trimmed = raw.trim_end_matches('0').trim_end_matches('.');
                out.push('(');
                out.push_str(trimmed);
                out.push(')');
            }
        }
    }
    out
}

#[allow(clippy::too_many_arguments)]
pub fn localize_entry_ptm_sites(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    entry: &ModPeptideEntry,
    target_mod: &ModificationDef,
    spec: &PreparedMs2Spectrum,
    ms2_params: &MsmsAnalyzerParams,
    is_deisotoped_mh: bool,
) -> Option<LocalizationResult> {
    if target_mod.is_nterm_mod() || target_mod.is_cterm_mod() {
        return None;
    }
    let pep = db.peptide(entry.peptide_id)?;
    let seq = pep.sequence(arena);
    let len = seq.len();
    if len == 0 {
        return None;
    }

    let entry_mods = db.entry_mods(entry);
    let mut initial_target_positions: Vec<usize> = Vec::new();
    let mut other_var_occupied = vec![false; len];
    let mut nterm_delta = 0.0_f64;
    let mut cterm_delta = 0.0_f64;
    let mut nterm_fixed = false;
    let mut cterm_fixed = false;
    let mut res_fixed = vec![false; len];
    let mut base_res_deltas = vec![0.0_f64; len];
    let mut base_dep_losses: Vec<(usize, f64)> = Vec::new();
    let mut diag_mzs: Vec<f64> = Vec::new();
    let mut push_diag = |d_neutral: f64| {
        if d_neutral > 0.0 {
            let mz = d_neutral + MASS_PROTON;
            if !diag_mzs.iter().any(|&x| (x - mz).abs() < 1e-6) {
                diag_mzs.push(mz);
            }
        }
    };

    // 1. Fixed modifications
    let first_aa = seq[0];
    let last_aa = seq[len - 1];
    for fmod in &params.fixed_mods {
        if fmod.is_nterm_mod() {
            if fmod.matches_nterm(pep.can_be_protein_nterm, first_aa) {
                nterm_delta += fmod.delta_mass;
                nterm_fixed = true;
                for &d in &fmod.diagnostic_ions {
                    push_diag(d);
                }
            }
        } else if fmod.is_cterm_mod() {
            if fmod.matches_cterm(pep.can_be_protein_cterm, last_aa) {
                cterm_delta += fmod.delta_mass;
                cterm_fixed = true;
                for &d in &fmod.diagnostic_ions {
                    push_diag(d);
                }
            }
        } else {
            let mut any_hit = false;
            for (i, &aa) in seq.iter().enumerate() {
                if fmod.matches_residue(aa, i, len) {
                    any_hit = true;
                    base_res_deltas[i] += fmod.delta_mass;
                    res_fixed[i] = true;
                    for &nl in &fmod.neutral_losses {
                        if nl > 0.0 {
                            base_dep_losses.push((i, nl));
                        }
                    }
                }
            }
            if any_hit {
                for &d in &fmod.diagnostic_ions {
                    push_diag(d);
                }
            }
        }
    }

    // 2. Default TMT/iTRAQ base labels on unfixed N-terminus and Lysine residues
    if !nterm_fixed {
        if let Some(term_label) = params.isobaric_terminal_delta {
            nterm_delta = term_label;
        }
    }
    if let Some(lys_label) = params.isobaric_internal_delta {
        for (i, &aa) in seq.iter().enumerate() {
            if !res_fixed[i] && aa == b'K' {
                base_res_deltas[i] = lys_label;
            }
        }
    }

    // 3. Separate `target_mod` placements from other variable modifications
    for placement in entry_mods {
        if placement.mod_id == target_mod.id && (placement.pos as usize) < len {
            initial_target_positions.push(placement.pos as usize);
            continue;
        }
        let Some(vmod) = reg.get_by_id(placement.mod_id).or_else(|| {
            params
                .variable_mods
                .iter()
                .find(|m| m.id == placement.mod_id)
        }) else {
            continue;
        };
        if placement.pos == MOD_POS_NTERM {
            if !nterm_fixed {
                nterm_delta = vmod.delta_mass;
                for &d in &vmod.diagnostic_ions {
                    push_diag(d);
                }
            }
        } else if placement.pos == MOD_POS_CTERM {
            if !cterm_fixed {
                cterm_delta = vmod.delta_mass;
                for &d in &vmod.diagnostic_ions {
                    push_diag(d);
                }
            }
        } else {
            let idx = placement.pos as usize;
            if idx < len && !res_fixed[idx] {
                other_var_occupied[idx] = true;
                base_res_deltas[idx] = vmod.delta_mass;
                for &nl in &vmod.neutral_losses {
                    if nl > 0.0 {
                        base_dep_losses.push((idx, nl));
                    }
                }
                for &d in &vmod.diagnostic_ions {
                    push_diag(d);
                }
            }
        }
    }

    let k_mods = initial_target_positions.len();
    if k_mods == 0 {
        return None;
    }
    for &d in &target_mod.diagnostic_ions {
        push_diag(d);
    }

    // 4. All eligible candidate residue positions for `target_mod`
    let mut cand_positions: Vec<usize> = Vec::new();
    for (i, &aa) in seq.iter().enumerate() {
        if !res_fixed[i] && !other_var_occupied[i] && target_mod.matches_residue(aa, i, len) {
            cand_positions.push(i);
        }
    }
    let m_cand = cand_positions.len();
    if m_cand < k_mods {
        return None;
    }

    let _ = is_deisotoped_mh;
    let cfg = FragmentGenConfig {
        frag_method: spec.frag,
        precursor_charge: spec.precursor_charge,
        water_loss: ms2_params.water_loss,
        ammonia_loss: ms2_params.ammonia_loss,
        dependent_losses: ms2_params.dependent_losses,
        ms2_deisotoped_to_mh_plus: !ms2_params.higher_charges,
        use_a2_instead_of_b1: true,
    };

    let mut work_deltas = base_res_deltas.clone();
    let mut work_losses = base_dep_losses.clone();
    let mut ions = TheoreticalIons::default();

    let mut score_subset = |chosen_cand_indices: &[usize]| -> f64 {
        work_deltas.copy_from_slice(&base_res_deltas);
        work_losses.clear();
        work_losses.extend_from_slice(&base_dep_losses);
        for &c_idx in chosen_cand_indices {
            let res_pos = cand_positions[c_idx];
            work_deltas[res_pos] = target_mod.delta_mass;
            for &nl in &target_mod.neutral_losses {
                if nl > 0.0 {
                    work_losses.push((res_pos, nl));
                }
            }
        }
        generate_theoretical_ions_with_diagnostics_into(
            seq,
            &work_deltas,
            nterm_delta,
            cterm_delta,
            &work_losses,
            &diag_mzs,
            cfg,
            &mut ions,
        );
        let (s, _) = score_ions_against_spectrum(
            &ions.mzs,
            &ions.dependent_parent,
            &spec.mzs,
            &spec.topx_ranks,
            ms2_params.match_tolerance,
            ms2_params.topx as i32,
            ms2_params.window_da,
            spec.precursor_neutral_mass,
        );
        s
    };

    // Case A: Unambiguous (every eligible residue carries `target_mod`)
    if m_cand == k_mods {
        let all_indices: Vec<usize> = (0..m_cand).collect();
        let best_score = score_subset(&all_indices);
        let site_probs: Vec<SiteLocalization> = cand_positions
            .iter()
            .map(|&pos| SiteLocalization {
                residue_offset: pos,
                prob: 1.0,
                score_diff: best_score,
            })
            .collect();
        let probabilities_seq = format_probabilities_seq(seq, &site_probs);
        return Some(LocalizationResult {
            mod_id: target_mod.id,
            probabilities_seq,
            site_probs,
            best_localization_score: best_score,
        });
    }

    // Case B: Ambiguous positional isomers (`m_cand > k_mods`)
    let mut subsets: Vec<Vec<usize>> = Vec::new();
    if binom_capped(m_cand, k_mods, MAX_EXACT_COMBINATIONS) <= MAX_EXACT_COMBINATIONS {
        // Exact combinatorial enumeration of all `C(m_cand, k_mods)` subsets
        let mut comb: Vec<usize> = (0..k_mods).collect();
        loop {
            subsets.push(comb.clone());
            let mut pivot = None;
            for i in (0..k_mods).rev() {
                if comb[i] < i + m_cand - k_mods {
                    pivot = Some(i);
                    break;
                }
            }
            let Some(p) = pivot else {
                break;
            };
            comb[p] += 1;
            for j in (p + 1)..k_mods {
                comb[j] = comb[j - 1] + 1;
            }
        }
    } else {
        // Bounded 1-swap neighborhood around `initial_target_positions` for ultra-lysine-rich peptides
        let mut base_set: Vec<usize> = initial_target_positions
            .iter()
            .filter_map(|pos| cand_positions.iter().position(|p| p == pos))
            .collect();
        base_set.sort_unstable();
        if base_set.len() == k_mods {
            subsets.push(base_set.clone());
            for (slot_idx, &occupied_c) in base_set.iter().enumerate() {
                for alt_c in 0..m_cand {
                    if !base_set.contains(&alt_c) && subsets.len() < MAX_EXACT_COMBINATIONS {
                        let mut swapped = base_set.clone();
                        let _ = occupied_c;
                        swapped[slot_idx] = alt_c;
                        swapped.sort_unstable();
                        subsets.push(swapped);
                    }
                }
            }
        }
    }

    if subsets.is_empty() {
        return None;
    }

    let mut scores = Vec::with_capacity(subsets.len());
    let mut max_score = f64::NEG_INFINITY;
    for sub in &subsets {
        let s = score_subset(sub);
        if s > max_score {
            max_score = s;
        }
        scores.push(s);
    }

    let weights: Vec<f64> = scores
        .iter()
        .map(|&s| 10.0_f64.powf((s - max_score) / 10.0))
        .collect();
    let total_weight: f64 = weights.iter().sum();

    let mut site_probs = Vec::with_capacity(m_cand);
    for (c_idx, &res_pos) in cand_positions.iter().enumerate() {
        let mut w_with = 0.0_f64;
        let mut best_with = f64::NEG_INFINITY;
        let mut best_without = f64::NEG_INFINITY;

        for (sub, (&s, &w)) in subsets.iter().zip(scores.iter().zip(weights.iter())) {
            if sub.binary_search(&c_idx).is_ok() {
                w_with += w;
                if s > best_with {
                    best_with = s;
                }
            } else if s > best_without {
                best_without = s;
            }
        }

        let prob = if total_weight > 0.0 {
            (w_with / total_weight).clamp(0.0, 1.0)
        } else {
            (k_mods as f64) / (m_cand as f64)
        };
        let score_diff = if best_with.is_finite() && best_without.is_finite() {
            best_with - best_without
        } else if best_with.is_finite() {
            best_with
        } else {
            0.0
        };

        site_probs.push(SiteLocalization {
            residue_offset: res_pos,
            prob,
            score_diff,
        });
    }

    let probabilities_seq = format_probabilities_seq(seq, &site_probs);
    Some(LocalizationResult {
        mod_id: target_mod.id,
        probabilities_seq,
        site_probs,
        best_localization_score: max_score.max(0.0),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fragments::{generate_theoretical_ions, FragmentGenConfig};
    use mq_core::ScanNumber;
    use mq_io::{FragMethod, MassAnalyzer};

    #[test]
    fn localize_entry_ptm_sites_resolves_multi_lysine_isomer_above_0_95_prob() {
        let fasta = ">sp|P99999|TEST_HUMAN Histone test GN=H3\nMAKAEAKPR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");

        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 6,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        // Find entry for AKAEAKPR carrying exactly 1 Acetyl (K)
        let entry = db
            .entries
            .iter()
            .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"AKAEAKPR" && e.mod_len == 1)
            .expect("1-Kac AKAEAKPR entry");

        // Build clean MS2 spectrum corresponding specifically to Acetylation on the FIRST K (index 1: A K(ac) A E A K P R)
        let seq = b"AKAEAKPR";
        let ions_k1 = generate_theoretical_ions(
            seq,
            &[0.0, kac.delta_mass, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
            0.0,
            0.0,
            &[],
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs = ions_k1.mzs.clone();
        mzs.sort_by(|a, b| a.total_cmp(b));
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        let n = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(10),
            rt_min: 12.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: (entry.neutral_mass + 2.0 * 1.0072764666) / 2.0,
            precursor_charge: 2,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 5e6,
            inv_k0: None,
            mzs,
            intensities: vec![20_000.0; n],
            topx_ranks: vec![0; n],
        };

        let ms2_params = MsmsAnalyzerParams::default_ftms();
        let loc = localize_entry_ptm_sites(
            &db,
            &arena,
            &params,
            &reg,
            entry,
            &kac,
            &spec,
            &ms2_params,
            true,
        )
        .expect("localization result");

        assert_eq!(loc.site_probs.len(), 2);
        let p_k1 = loc
            .site_probs
            .iter()
            .find(|s| s.residue_offset == 1)
            .expect("K1");
        let p_k5 = loc
            .site_probs
            .iter()
            .find(|s| s.residue_offset == 5)
            .expect("K5");
        assert!(
            p_k1.prob > 0.99 && p_k5.prob < 0.01,
            "expected unambiguous K1 localization, got K1={}, K5={}, seq={}",
            p_k1.prob,
            p_k5.prob,
            loc.probabilities_seq
        );
        assert!(p_k1.score_diff > 20.0);
    }

    #[test]
    fn localize_tmt6plex_kac_swaps_isobaric_lysine_tag_across_isomers() {
        let fasta = ">sp|P88888|TMT_HUMAN TMT Histone GN=H4\nMAKAEAKPR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, Some(b"KR")).expect("arena");
        let reg = ModificationRegistry::builtin_defaults();
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let tmt = 229.162_932_141_f64;
        let params = DigestAndModParams {
            max_missed_cleavages: 2,
            min_peptide_len: 6,
            variable_mods: vec![kac.clone()],
            isobaric_internal_delta: Some(tmt),
            isobaric_terminal_delta: Some(tmt),
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let entry = db
            .entries
            .iter()
            .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"AKAEAKPR" && e.mod_len == 1)
            .expect("1-Kac TMT AKAEAKPR entry");

        // Acetylated on SECOND K (index 5), so FIRST K (index 1) carries TMT6plex!
        let ions_k5 = generate_theoretical_ions(
            b"AKAEAKPR",
            &[0.0, tmt, 0.0, 0.0, 0.0, kac.delta_mass, 0.0, 0.0],
            tmt,
            0.0,
            &[],
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ..FragmentGenConfig::default()
            },
        );
        let mut mzs = ions_k5.mzs;
        mzs.sort_by(|a, b| a.total_cmp(b));
        mzs.dedup_by(|a, b| (*a - *b).abs() < 1e-6);
        let n = mzs.len();
        let spec = PreparedMs2Spectrum {
            scan_number: ScanNumber(11),
            rt_min: 14.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: (entry.neutral_mass + 2.0 * 1.0072764666) / 2.0,
            precursor_charge: 2,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 5e6,
            inv_k0: None,
            mzs,
            intensities: vec![20_000.0; n],
            topx_ranks: vec![0; n],
        };

        let ms2_params = MsmsAnalyzerParams::default_ftms();
        let loc = localize_entry_ptm_sites(
            &db,
            &arena,
            &params,
            &reg,
            entry,
            &kac,
            &spec,
            &ms2_params,
            true,
        )
        .expect("tmt localization");

        let p_k1 = loc
            .site_probs
            .iter()
            .find(|s| s.residue_offset == 1)
            .expect("K1");
        let p_k5 = loc
            .site_probs
            .iter()
            .find(|s| s.residue_offset == 5)
            .expect("K5");
        assert!(p_k5.prob > 0.99 && p_k1.prob < 0.01);
        assert_eq!(loc.probabilities_seq, "AKAEAK(1)PR");
    }
}
