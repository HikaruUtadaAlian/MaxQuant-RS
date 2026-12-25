use mq_core::chem::{
    aa_monoisotopic_mass, C_ION_OFFSET, MASS_AMMONIA, MASS_PROTON, MASS_WATER, NORMAL_C_TERMINUS,
    NORMAL_N_TERMINUS, Z_DOT_ION_OFFSET,
};
use mq_core::digest::{MOD_POS_CTERM, MOD_POS_NTERM};
use mq_core::{
    DatabaseIndex, DigestAndModParams, ModPeptideEntry, ModificationRegistry, ProteinArena,
};
use mq_io::FragMethod;

#[derive(Clone, Debug, Default)]
pub struct TheoreticalIons {
    pub mzs: Vec<f64>,
    pub dependent_parent: Vec<i16>,
}

impl TheoreticalIons {
    pub fn clear(&mut self) {
        self.mzs.clear();
        self.dependent_parent.clear();
    }

    #[inline]
    fn push_primary(&mut self, mz: f64) -> i16 {
        let idx = self.mzs.len() as i16;
        self.mzs.push(mz);
        self.dependent_parent.push(-1);
        idx
    }

    #[inline]
    fn push_dependent(&mut self, mz: f64, parent_idx: i16) {
        if mz > 0.0 {
            self.mzs.push(mz);
            self.dependent_parent.push(parent_idx);
        }
    }
}

/// Reusable buffer holding effective per-residue and terminal mass shifts plus
/// modification-dependent neutral losses for a `ModPeptideEntry`.
#[derive(Clone, Debug, Default)]
pub struct ResolvedModState {
    pub res_deltas: Vec<f64>,
    pub nterm_delta: f64,
    pub cterm_delta: f64,
    pub dep_losses: Vec<(usize, f64)>,
}

impl ResolvedModState {
    pub fn clear(&mut self, seq_len: usize) {
        self.res_deltas.clear();
        self.res_deltas.resize(seq_len, 0.0);
        self.nterm_delta = 0.0;
        self.cterm_delta = 0.0;
        self.dep_losses.clear();
    }
}

pub fn resolve_entry_mod_state_into(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    entry: &ModPeptideEntry,
    out: &mut ResolvedModState,
) {
    let Some(pep) = db.peptide(entry.peptide_id) else {
        out.clear(0);
        return;
    };
    let seq = pep.sequence(arena);
    let len = seq.len();
    out.clear(len);
    if len == 0 {
        return;
    }

    let first_aa = seq[0];
    let last_aa = seq[len - 1];
    let mut nterm_fixed = false;
    let mut cterm_fixed = false;
    let mut res_fixed = [false; 256];

    // 1. Fixed modifications
    for fmod in &params.fixed_mods {
        if fmod.is_nterm_mod() {
            if fmod.matches_nterm(pep.can_be_protein_nterm, first_aa) {
                out.nterm_delta += fmod.delta_mass;
                nterm_fixed = true;
            }
        } else if fmod.is_cterm_mod() {
            if fmod.matches_cterm(pep.can_be_protein_cterm, last_aa) {
                out.cterm_delta += fmod.delta_mass;
                cterm_fixed = true;
            }
        } else {
            for (i, &aa) in seq.iter().enumerate() {
                if fmod.matches_residue(aa, i, len) {
                    out.res_deltas[i] += fmod.delta_mass;
                    if i < res_fixed.len() {
                        res_fixed[i] = true;
                    }
                    for &nl in &fmod.neutral_losses {
                        if nl > 0.0 {
                            out.dep_losses.push((i, nl));
                        }
                    }
                }
            }
        }
    }

    // 2. Default TMT/iTRAQ base labels on unfixed N-terminus and Lysine residues
    if !nterm_fixed {
        if let Some(term_label) = params.isobaric_terminal_delta {
            out.nterm_delta = term_label;
        }
    }
    if let Some(lys_label) = params.isobaric_internal_delta {
        for (i, &aa) in seq.iter().enumerate() {
            if i < res_fixed.len() && !res_fixed[i] && aa == b'K' {
                out.res_deltas[i] = lys_label;
            }
        }
    }

    // 3. Variable modifications (displacing default TMT/iTRAQ base label on the same site)
    for placement in db.entry_mods(entry) {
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
                out.nterm_delta = vmod.delta_mass;
            }
        } else if placement.pos == MOD_POS_CTERM {
            if !cterm_fixed {
                out.cterm_delta = vmod.delta_mass;
            }
        } else {
            let idx = placement.pos as usize;
            if idx < len && (idx >= res_fixed.len() || !res_fixed[idx]) {
                out.res_deltas[idx] = vmod.delta_mass;
                for &nl in &vmod.neutral_losses {
                    if nl > 0.0 {
                        out.dep_losses.push((idx, nl));
                    }
                }
            }
        }
    }
}

#[derive(Copy, Clone, Debug)]
pub struct FragmentGenConfig {
    pub frag_method: FragMethod,
    pub precursor_charge: u8,
    pub water_loss: bool,
    pub ammonia_loss: bool,
    pub dependent_losses: bool,
    pub ms2_deisotoped_to_mh_plus: bool,
}

impl Default for FragmentGenConfig {
    fn default() -> Self {
        Self {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: true,
            ammonia_loss: true,
            dependent_losses: true,
            ms2_deisotoped_to_mh_plus: true,
        }
    }
}

#[inline]
const fn has_water_loss_aa(aa: u8) -> bool {
    matches!(aa, b'S' | b'T' | b'E' | b'D')
}

#[inline]
const fn has_ammonia_loss_aa(aa: u8) -> bool {
    matches!(aa, b'R' | b'K' | b'Q' | b'N')
}

pub fn generate_theoretical_ions_into(
    seq: &[u8],
    res_deltas: &[f64],
    nterm_delta: f64,
    cterm_delta: f64,
    dep_losses: &[(usize, f64)],
    cfg: FragmentGenConfig,
    out: &mut TheoreticalIons,
) {
    out.clear();
    let len = seq.len();
    if len < 2 || res_deltas.len() != len {
        return;
    }

    let emit_2plus = !cfg.ms2_deisotoped_to_mh_plus && cfg.precursor_charge >= 3;

    match cfg.frag_method {
        FragMethod::Etd => {
            let mut prefix_sum = 0.0_f64;
            for i in 0..(len - 1) {
                let Some(aa_m) = aa_monoisotopic_mass(seq[i]) else {
                    out.clear();
                    return;
                };
                prefix_sum += aa_m + res_deltas[i];
                let c_1plus =
                    prefix_sum + nterm_delta + NORMAL_N_TERMINUS + C_ION_OFFSET + MASS_PROTON;
                out.push_primary(c_1plus);
                if emit_2plus {
                    out.push_primary((c_1plus + MASS_PROTON) * 0.5);
                }
            }

            let mut suffix_sum = 0.0_f64;
            for j in (1..len).rev() {
                let Some(aa_m) = aa_monoisotopic_mass(seq[j]) else {
                    out.clear();
                    return;
                };
                suffix_sum += aa_m + res_deltas[j];
                let zdot_1plus =
                    suffix_sum + cterm_delta + NORMAL_C_TERMINUS + Z_DOT_ION_OFFSET + MASS_PROTON;
                out.push_primary(zdot_1plus);
                if emit_2plus {
                    out.push_primary((zdot_1plus + MASS_PROTON) * 0.5);
                }
            }
        }
        FragMethod::Hcd | FragMethod::Cid | FragMethod::Unknown => {
            let n_cuts = len - 1;
            let mut stack_b_idx = [0_i16; 256];
            let mut stack_y_idx = [0_i16; 256];
            let mut stack_b_mz = [0.0_f64; 256];
            let mut stack_y_mz = [0.0_f64; 256];
            if n_cuts > stack_b_idx.len() {
                return;
            }

            // 1. Primary b_1 .. b_{L-1}
            let mut prefix_sum = 0.0_f64;
            for i in 0..n_cuts {
                let Some(aa_m) = aa_monoisotopic_mass(seq[i]) else {
                    out.clear();
                    return;
                };
                prefix_sum += aa_m + res_deltas[i];
                let b_1plus = prefix_sum + nterm_delta + MASS_PROTON;
                let p_idx = out.push_primary(b_1plus);
                stack_b_idx[i] = p_idx;
                stack_b_mz[i] = b_1plus;
            }

            // 2. Primary y_1 .. y_{L-1} (stored in order y_1, y_2, ..., y_{L-1})
            let mut suffix_sum = 0.0_f64;
            for (y_ord, j) in (1..len).rev().enumerate() {
                let Some(aa_m) = aa_monoisotopic_mass(seq[j]) else {
                    out.clear();
                    return;
                };
                suffix_sum += aa_m + res_deltas[j];
                let y_1plus = suffix_sum + cterm_delta + MASS_WATER + MASS_PROTON;
                let p_idx = out.push_primary(y_1plus);
                stack_y_idx[y_ord] = p_idx;
                stack_y_mz[y_ord] = y_1plus;
            }

            // 3. Optional 2+ primary ions (when MS2 was not deisotoped to MH+ and precursor z >= 3)
            if emit_2plus {
                for &b_mz in &stack_b_mz[..n_cuts] {
                    out.push_primary((b_mz + MASS_PROTON) * 0.5);
                }
                for &y_mz in &stack_y_mz[..n_cuts] {
                    out.push_primary((y_mz + MASS_PROTON) * 0.5);
                }
            }

            // 4. Water, ammonia, and modification-dependent neutral losses gated on parent backbone match
            if cfg.water_loss || cfg.ammonia_loss {
                let mut b_has_h2o = false;
                let mut b_has_nh3 = false;
                for i in 0..n_cuts {
                    b_has_h2o |= has_water_loss_aa(seq[i]);
                    b_has_nh3 |= has_ammonia_loss_aa(seq[i]);
                    if cfg.water_loss && b_has_h2o {
                        out.push_dependent(stack_b_mz[i] - MASS_WATER, stack_b_idx[i]);
                    }
                    if cfg.ammonia_loss && b_has_nh3 {
                        out.push_dependent(stack_b_mz[i] - MASS_AMMONIA, stack_b_idx[i]);
                    }
                }

                let mut y_has_h2o = false;
                let mut y_has_nh3 = false;
                for (y_ord, j) in (1..len).rev().enumerate() {
                    y_has_h2o |= has_water_loss_aa(seq[j]);
                    y_has_nh3 |= has_ammonia_loss_aa(seq[j]);
                    if cfg.water_loss && y_has_h2o {
                        out.push_dependent(stack_y_mz[y_ord] - MASS_WATER, stack_y_idx[y_ord]);
                    }
                    if cfg.ammonia_loss && y_has_nh3 {
                        out.push_dependent(stack_y_mz[y_ord] - MASS_AMMONIA, stack_y_idx[y_ord]);
                    }
                }
            }

            if cfg.dependent_losses && !dep_losses.is_empty() {
                for &(res_pos, loss_da) in dep_losses {
                    if loss_da <= 0.0 || res_pos >= len {
                        continue;
                    }
                    // Every b_{i+1} with i >= res_pos includes residue `res_pos`
                    for i in res_pos..n_cuts {
                        out.push_dependent(stack_b_mz[i] - loss_da, stack_b_idx[i]);
                    }
                    // Every y_{L - j} with j <= res_pos (j in 1..=res_pos) includes residue `res_pos`
                    for j in (1..=res_pos.min(n_cuts)).rev() {
                        let y_ord = (len - 1) - j;
                        out.push_dependent(stack_y_mz[y_ord] - loss_da, stack_y_idx[y_ord]);
                    }
                }
            }
        }
    }
}

pub fn generate_theoretical_ions(
    seq: &[u8],
    res_deltas: &[f64],
    nterm_delta: f64,
    cterm_delta: f64,
    dep_losses: &[(usize, f64)],
    cfg: FragmentGenConfig,
) -> TheoreticalIons {
    let mut out = TheoreticalIons::default();
    generate_theoretical_ions_into(
        seq,
        res_deltas,
        nterm_delta,
        cterm_delta,
        dep_losses,
        cfg,
        &mut out,
    );
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::chem::{peptide_unmodified_monoisotopic_mass, MASS_PROTON};

    #[test]
    fn complementary_b_and_y_ions_sum_to_neutral_mass_plus_two_protons_for_lfq_and_tmt_ptm() {
        // Sequence: A K(ac) P E P K(tmt) R
        let seq = b"AKPEPKR";
        let tmt = 229.162_932_141_f64;
        let kac = 42.010_564_686_3_f64;
        let res_deltas = [0.0, kac, 0.0, 0.0, 0.0, tmt, 0.0];
        let nterm_delta = tmt;
        let unmod = peptide_unmodified_monoisotopic_mass(seq).expect("valid seq");
        let neutral_mass = unmod + nterm_delta + res_deltas.iter().sum::<f64>();

        let cfg = FragmentGenConfig {
            water_loss: false,
            ammonia_loss: false,
            dependent_losses: false,
            ..FragmentGenConfig::default()
        };
        let ions = generate_theoretical_ions(seq, &res_deltas, nterm_delta, 0.0, &[], cfg);
        // 6 cleavage sites -> 6 b ions + 6 y ions = 12 primary ions
        assert_eq!(ions.mzs.len(), 12);
        for i in 0..6 {
            let b_i = ions.mzs[i];
            let y_comp = ions.mzs[6 + (5 - i)];
            let err = ((b_i + y_comp) - (neutral_mass + 2.0 * MASS_PROTON)).abs();
            assert!(
                err < 1e-9,
                "cut {}: b+y={} vs M+2H={}, err={err}",
                i + 1,
                b_i + y_comp,
                neutral_mass + 2.0 * MASS_PROTON
            );
        }
    }

    #[test]
    fn neutral_losses_higher_charges_and_etd_c_zdot_generate_expected_series() {
        let seq = b"STMRK";
        let ox_delta = 15.994_914_62_f64;
        let res_deltas = [0.0, 0.0, ox_delta, 0.0, 0.0];
        let dep_losses = [(2_usize, 63.998_285_47_f64)]; // CH4OS loss on M(ox) at index 2

        let hcd_ions = generate_theoretical_ions(
            seq,
            &res_deltas,
            0.0,
            0.0,
            &dep_losses,
            FragmentGenConfig {
                frag_method: FragMethod::Hcd,
                precursor_charge: 3,
                water_loss: true,
                ammonia_loss: true,
                dependent_losses: true,
                ms2_deisotoped_to_mh_plus: false,
            },
        );
        // Should contain primary ions (dependent_parent == -1) AND dependent losses (dependent_parent >= 0)
        assert!(hcd_ions.dependent_parent.iter().any(|&p| p >= 0));
        assert!(hcd_ions.mzs.len() > 16);

        let etd_ions = generate_theoretical_ions(
            seq,
            &res_deltas,
            0.0,
            0.0,
            &[],
            FragmentGenConfig {
                frag_method: FragMethod::Etd,
                precursor_charge: 3,
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: false,
                ms2_deisotoped_to_mh_plus: true,
            },
        );
        // 4 cleavage sites -> 4 c ions + 4 z_dot ions = 8 primary ions
        assert_eq!(etd_ions.mzs.len(), 8);
    }
}
