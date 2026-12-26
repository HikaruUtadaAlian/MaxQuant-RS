use mq_core::chem::{
    aa_monoisotopic_mass, C_ION_OFFSET, MASS_AMMONIA, MASS_C, MASS_O, MASS_PROTON, MASS_WATER,
    NORMAL_C_TERMINUS, NORMAL_N_TERMINUS, Z_DOT_ION_OFFSET,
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
    fn push_primary_2plus(&mut self, mz: f64) {
        if mz > 0.0 {
            self.mzs.push(mz);
            self.dependent_parent.push(-2);
        }
    }

    #[inline]
    fn push_dependent(&mut self, mz: f64, parent_idx: i16) {
        if mz > 0.0 {
            let dup = self
                .mzs
                .iter()
                .zip(self.dependent_parent.iter())
                .any(|(&em, &ep)| ep == parent_idx && (em - mz).abs() < 1e-9);
            if !dup {
                self.mzs.push(mz);
                self.dependent_parent.push(parent_idx);
            }
        }
    }
}

/// Reusable buffer holding effective per-residue and terminal mass shifts plus
/// modification-dependent neutral losses and protonated diagnostic ion `m/z`s for a `ModPeptideEntry`.
#[derive(Clone, Debug, Default)]
pub struct ResolvedModState {
    pub res_deltas: Vec<f64>,
    pub nterm_delta: f64,
    pub cterm_delta: f64,
    pub dep_losses: Vec<(usize, f64)>,
    pub diagnostic_mzs: Vec<f64>,
}

impl ResolvedModState {
    pub fn clear(&mut self, seq_len: usize) {
        self.res_deltas.clear();
        self.res_deltas.resize(seq_len, 0.0);
        self.nterm_delta = 0.0;
        self.cterm_delta = 0.0;
        self.dep_losses.clear();
        self.diagnostic_mzs.clear();
    }
}

#[inline]
fn push_unique_diag_mz(out: &mut Vec<f64>, diag_neutral: f64) {
    if diag_neutral > 0.0 {
        let mz = diag_neutral + MASS_PROTON;
        if !out.iter().any(|&x| (x - mz).abs() < 1e-6) {
            out.push(mz);
        }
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
                for &d in &fmod.diagnostic_ions {
                    push_unique_diag_mz(&mut out.diagnostic_mzs, d);
                }
            }
        } else if fmod.is_cterm_mod() {
            if fmod.matches_cterm(pep.can_be_protein_cterm, last_aa) {
                out.cterm_delta += fmod.delta_mass;
                cterm_fixed = true;
                for &d in &fmod.diagnostic_ions {
                    push_unique_diag_mz(&mut out.diagnostic_mzs, d);
                }
            }
        } else {
            let mut any_hit = false;
            for (i, &aa) in seq.iter().enumerate() {
                if fmod.matches_residue(aa, i, len) {
                    any_hit = true;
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
            if any_hit {
                for &d in &fmod.diagnostic_ions {
                    push_unique_diag_mz(&mut out.diagnostic_mzs, d);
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
                for &d in &vmod.diagnostic_ions {
                    push_unique_diag_mz(&mut out.diagnostic_mzs, d);
                }
            }
        } else if placement.pos == MOD_POS_CTERM {
            if !cterm_fixed {
                out.cterm_delta = vmod.delta_mass;
                for &d in &vmod.diagnostic_ions {
                    push_unique_diag_mz(&mut out.diagnostic_mzs, d);
                }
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
                for &d in &vmod.diagnostic_ions {
                    push_unique_diag_mz(&mut out.diagnostic_mzs, d);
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
    pub use_a2_instead_of_b1: bool,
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
            use_a2_instead_of_b1: false,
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
    generate_theoretical_ions_with_diagnostics_into(
        seq,
        res_deltas,
        nterm_delta,
        cterm_delta,
        dep_losses,
        &[],
        cfg,
        out,
    );
}

#[allow(clippy::too_many_arguments)]
pub fn generate_theoretical_ions_with_diagnostics_into(
    seq: &[u8],
    res_deltas: &[f64],
    nterm_delta: f64,
    cterm_delta: f64,
    dep_losses: &[(usize, f64)],
    diagnostic_mzs: &[f64],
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
                    out.push_primary_2plus((c_1plus + MASS_PROTON) * 0.5);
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
                    out.push_primary_2plus((zdot_1plus + MASS_PROTON) * 0.5);
                }
            }
        }
        FragMethod::Hcd | FragMethod::Cid | FragMethod::Unknown => {
            let n_cuts = len - 1;
            let mut stack_b_idx = [-1_i16; 256];
            let mut stack_y_idx = [0_i16; 256];
            let mut stack_b_mz = [0.0_f64; 256];
            let mut stack_y_mz = [0.0_f64; 256];
            if n_cuts > stack_b_idx.len() {
                return;
            }
            let use_a2 = cfg.use_a2_instead_of_b1 && n_cuts >= 2;
            let start_b = usize::from(use_a2);

            // 1. Primary b series (either a_2 + b_2..b_{L-1} in Andromeda HCD mode, or b_1..b_{L-1})
            let mut prefix_sum = 0.0_f64;
            for i in 0..n_cuts {
                let Some(aa_m) = aa_monoisotopic_mass(seq[i]) else {
                    out.clear();
                    return;
                };
                prefix_sum += aa_m + res_deltas[i];
                if use_a2 && i == 0 {
                    continue;
                }
                let b_1plus = prefix_sum + nterm_delta + MASS_PROTON;
                if use_a2 && i == 1 {
                    let a2_1plus = b_1plus - (MASS_C + MASS_O);
                    if a2_1plus > 0.0 {
                        out.push_primary(a2_1plus);
                    }
                }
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

            // 3. Optional 2+ primary ions (`b_2..b_{L-1}(2+)` and `y_2..y_{L-1}(2+)` when HigherCharges = true)
            if emit_2plus {
                let start_2p = if n_cuts >= 2 { 1 } else { 0 };
                for &b_mz in &stack_b_mz[start_2p.max(start_b)..n_cuts] {
                    out.push_primary_2plus((b_mz + MASS_PROTON) * 0.5);
                }
                for &y_mz in &stack_y_mz[start_2p..n_cuts] {
                    out.push_primary_2plus((y_mz + MASS_PROTON) * 0.5);
                }
            }

            // 4. Modification diagnostic ions (primary ions, e.g. acK* 126.09134, acK 143.11789)
            for &diag_mz in diagnostic_mzs {
                if diag_mz > 0.0 {
                    out.push_primary(diag_mz);
                }
            }

            // 5. Water, ammonia, and modification-dependent neutral losses gated on parent backbone match
            if cfg.water_loss || cfg.ammonia_loss {
                let mut b_has_h2o = false;
                let mut b_has_nh3 = false;
                for i in 0..n_cuts {
                    b_has_h2o |= has_water_loss_aa(seq[i]);
                    b_has_nh3 |= has_ammonia_loss_aa(seq[i]);
                    if i >= start_b {
                        if cfg.water_loss && b_has_h2o {
                            out.push_dependent(stack_b_mz[i] - MASS_WATER, stack_b_idx[i]);
                        }
                        if cfg.ammonia_loss && b_has_nh3 {
                            out.push_dependent(stack_b_mz[i] - MASS_AMMONIA, stack_b_idx[i]);
                        }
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
                    // Every emitted b_{i+1} with i >= res_pos.max(start_b) includes residue `res_pos`
                    for i in res_pos.max(start_b)..n_cuts {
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
                use_a2_instead_of_b1: false,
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
                use_a2_instead_of_b1: false,
            },
        );
        // 4 cleavage sites -> 4 c ions + 4 z_dot ions = 8 primary ions
        assert_eq!(etd_ions.mzs.len(), 8);
    }

    #[test]
    fn andromeda_search_uses_a2_instead_of_b1_and_matches_protonated_kac_diagnostic_ions() {
        use crate::index_search::{search_spectra_bruteforce, search_spectra_indexed};
        use mq_core::chem::{aa_monoisotopic_mass, neutral_mass_to_mz, MASS_C, MASS_O};
        use mq_core::{MsmsAnalyzerParams, ScanNumber};
        use mq_io::MassAnalyzer;
        use mq_ms1::PreparedMs2Spectrum;

        let fasta = ">sp|P12997|TEST_HUMAN Diagnostic a2 vs b1\nMSDKPDLR\n";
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
        let reg = ModificationRegistry::from_xml_str(xml).expect("xml reg");
        let kac = reg.get_by_title("Acetyl (K)").expect("kac").clone();
        let params = DigestAndModParams {
            max_missed_cleavages: 1,
            min_peptide_len: 6,
            variable_mods: vec![kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let entry = db
            .entries
            .iter()
            .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"SDKPDLR" && e.mod_len == 1)
            .expect("SDK(ac)PDLR");

        // Compute exact b_1(S), b_2(SD), a_2(SD) = b_2 - CO, and protonated acK* / acK diagnostic ions
        let s_mass = aa_monoisotopic_mass(b'S').expect("S");
        let d_mass = aa_monoisotopic_mass(b'D').expect("D");
        let b1_mz = s_mass + MASS_PROTON;
        let b2_mz = s_mass + d_mass + MASS_PROTON;
        let a2_mz = b2_mz - (MASS_C + MASS_O);
        let ack_star_mz = kac.diagnostic_ions[0] + MASS_PROTON; // 126.091340
        let ack_immonium_mz = kac.diagnostic_ions[1] + MASS_PROTON; // 143.117890
                                                                    // y_1 (R):
        let r_mass = aa_monoisotopic_mass(b'R').expect("R");
        let y1_mz = r_mass + MASS_WATER + MASS_PROTON;

        let mut mzs_a2_diag = vec![ack_star_mz, ack_immonium_mz, a2_mz, y1_mz];
        mzs_a2_diag.sort_by(f64::total_cmp);
        let spec_a2_diag = PreparedMs2Spectrum {
            scan_number: ScanNumber(1),
            rt_min: 10.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 2),
            precursor_charge: 2,
            precursor_neutral_mass: entry.neutral_mass,
            precursor_intensity: 1e6,
            inv_k0: None,
            mzs: mzs_a2_diag,
            intensities: vec![50_000.0; 4],
            topx_ranks: vec![0, 1, 2, 0],
        };

        let mut mzs_bogus_b1 = vec![b1_mz, y1_mz];
        mzs_bogus_b1.sort_by(f64::total_cmp);
        let spec_bogus_b1 = PreparedMs2Spectrum {
            mzs: mzs_bogus_b1,
            intensities: vec![50_000.0; 2],
            topx_ranks: vec![0, 0],
            ..spec_a2_diag.clone()
        };

        // Also verify that when HigherCharges = True, a singlet y_6(2+) peak (D K(ac) P D L R, 2+)
        // on a z = 3 precursor IS matched even when is_deisotoped_mh = true (matching Stock Andromeda)!
        let y6_1plus = entry.neutral_mass - s_mass + MASS_PROTON;
        let y6_2plus = (y6_1plus + MASS_PROTON) * 0.5;
        let mut mzs_with_y6_2p = vec![ack_star_mz, ack_immonium_mz, a2_mz, y1_mz, y6_2plus];
        mzs_with_y6_2p.sort_by(f64::total_cmp);
        let spec_with_2plus = PreparedMs2Spectrum {
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 3),
            precursor_charge: 3,
            mzs: mzs_with_y6_2p,
            intensities: vec![50_000.0; 5],
            topx_ranks: vec![0, 1, 2, 0, 0],
            ..spec_a2_diag.clone()
        };

        let ms2_params = MsmsAnalyzerParams::default_ftms();
        let specs = [spec_a2_diag, spec_bogus_b1, spec_with_2plus];
        let hits_ix =
            search_spectra_indexed(&db, &arena, &params, &reg, &specs, 5.0, &ms2_params, true);
        let hits_bf =
            search_spectra_bruteforce(&db, &arena, &params, &reg, &specs, 5.0, &ms2_params, true);
        assert_eq!(hits_ix, hits_bf);
        let hit_a2 = hits_ix[0].expect("hit on a2+diag spectrum");
        let hit_b1 = hits_ix[1].expect("hit on y1+b1 spectrum");
        let hit_2p = hits_ix[2].expect("hit on 2+ spectrum");
        assert_eq!(
            hit_a2.matched_peaks, 4,
            "Andromeda search must match a_2 + acK* + acK + y_1 (4 peaks), got {}",
            hit_a2.matched_peaks
        );
        assert_eq!(
            hit_b1.matched_peaks, 1,
            "Andromeda search must skip unstable b_1 and match only y_1 (1 peak), got {}",
            hit_b1.matched_peaks
        );
        assert_eq!(
            hit_2p.matched_peaks, 5,
            "Andromeda search with HigherCharges=true must also match singlet y_6(2+) on z=2 precursor (5 peaks), got {}",
            hit_2p.matched_peaks
        );
    }

    #[test]
    fn m3_multi_phospho_same_neutral_loss_is_not_emitted_twice_per_parent_ion() {
        // AS(Phospho)S(Phospho)PR: b_3 covers BOTH phosphorylated serines (pos 1 and pos 2),
        // both carrying identical 97.976895 Da H3PO4 dependent loss. b_3 - 97.976895 must appear ONCE!
        let seq = b"ASSPR";
        let phos = 79.966_331_f64;
        let h3po4 = 97.976_895_f64;
        let ions = generate_theoretical_ions(
            seq,
            &[0.0, phos, phos, 0.0, 0.0],
            0.0,
            0.0,
            &[(1, h3po4), (2, h3po4)],
            FragmentGenConfig {
                water_loss: false,
                ammonia_loss: false,
                dependent_losses: true,
                use_a2_instead_of_b1: false,
                ..FragmentGenConfig::default()
            },
        );
        // Check that no two dependent ions share the exact same (dependent_parent, mz)
        for i in 0..ions.mzs.len() {
            if ions.dependent_parent[i] < 0 {
                continue;
            }
            for j in (i + 1)..ions.mzs.len() {
                assert!(
                    !(ions.dependent_parent[i] == ions.dependent_parent[j]
                        && (ions.mzs[i] - ions.mzs[j]).abs() < 1e-9),
                    "duplicate dependent neutral-loss ion emitted for same parent {}: mz={}",
                    ions.dependent_parent[i],
                    ions.mzs[i]
                );
            }
        }
    }
}
