use mq_core::chem::{
    aa_monoisotopic_mass, C_ION_OFFSET, MASS_AMMONIA, MASS_C, MASS_O, MASS_PROTON, MASS_WATER,
    NORMAL_C_TERMINUS, NORMAL_N_TERMINUS, Z_DOT_ION_OFFSET,
};
use mq_core::digest::{MOD_POS_CTERM, MOD_POS_NTERM};
use mq_core::{
    DatabaseIndex, DigestAndModParams, ModPeptideEntry, ModificationRegistry, ProteinArena,
};
use mq_io::FragMethod;

pub const PRIMARY_NL1_TAG: i16 = -3;
pub const PRIMARY_NL2_TAG: i16 = -4;
pub const MOD_DEP_LOSS_BIT: i16 = 0x4000;
const DEP_PARENT_MASK: i16 = 0x3FFF;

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
    fn push_primary_2plus(&mut self, mz: f64) -> i16 {
        if mz > 0.0 {
            let idx = self.mzs.len() as i16;
            self.mzs.push(mz);
            self.dependent_parent.push(-2);
            idx
        } else {
            -1
        }
    }

    #[inline]
    fn push_primary_nl1(&mut self, mz: f64) -> i16 {
        if mz > 0.0 {
            let idx = self.mzs.len() as i16;
            self.mzs.push(mz);
            self.dependent_parent.push(PRIMARY_NL1_TAG);
            idx
        } else {
            -1
        }
    }

    #[inline]
    fn push_primary_nl2(&mut self, mz: f64) -> i16 {
        if mz > 0.0 {
            let idx = self.mzs.len() as i16;
            self.mzs.push(mz);
            self.dependent_parent.push(PRIMARY_NL2_TAG);
            idx
        } else {
            -1
        }
    }

    #[inline]
    fn push_dependent_tagged(&mut self, mz: f64, parent_idx: i16, mod_flag: i16) {
        if mz > 0.0 && parent_idx >= 0 {
            let raw_parent = parent_idx & DEP_PARENT_MASK;
            let dup = self
                .mzs
                .iter()
                .zip(self.dependent_parent.iter())
                .any(|(&em, &ep)| {
                    ep >= 0 && (ep & DEP_PARENT_MASK) == raw_parent && (em - mz).abs() < 1e-9
                });
            if !dup {
                self.mzs.push(mz);
                self.dependent_parent.push(raw_parent | mod_flag);
            }
        }
    }

    #[inline]
    fn push_dependent(&mut self, mz: f64, parent_idx: i16) {
        self.push_dependent_tagged(mz, parent_idx, 0);
    }

    #[inline]
    fn push_mod_dependent(&mut self, mz: f64, parent_idx: i16) {
        self.push_dependent_tagged(mz, parent_idx, MOD_DEP_LOSS_BIT);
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
    resolve_entry_mod_state_with_diag_mode(db, arena, params, reg, entry, true, out);
}

/// Stock MaxQuant `MsLib [1300] GetCidQueryMasses` / `FragmentSeries::GetDiagnosticMasses`
/// (used during `Identifications::ProcessPeptides` / `[528] CalcAndromedaScore` on top-1 hits):
/// emits residue diagnostic ions once per modified residue (not deduplicated across `>= 2` copies).
pub fn resolve_entry_mod_state_annotated_into(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    entry: &ModPeptideEntry,
    out: &mut ResolvedModState,
) {
    resolve_entry_mod_state_with_diag_mode(db, arena, params, reg, entry, false, out);
}

fn resolve_entry_mod_state_with_diag_mode(
    db: &DatabaseIndex,
    arena: &ProteinArena,
    params: &DigestAndModParams,
    reg: &ModificationRegistry,
    entry: &ModPeptideEntry,
    dedup_diagnostics: bool,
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
    // Stock MqUtil `[3555] AddDiagnosticMassesNoAnnot`: diagnostic ions are emitted ONLY from
    // internal residue modifications (`0..len`, excluding N-term/C-term) and deduplicated per residue `aa`.
    let mut seen_diag_aa = [false; 256];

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
                    for &nl in fmod.neutral_losses_for_site(aa) {
                        if nl > 0.0 {
                            out.dep_losses.push((i, nl));
                        }
                    }
                    let site_diags = fmod.diagnostic_ions_for_site(aa);
                    if !site_diags.is_empty() {
                        if !dedup_diagnostics {
                            for &d in site_diags {
                                if d > 0.0 {
                                    out.diagnostic_mzs.push(d + MASS_PROTON);
                                }
                            }
                        } else if !seen_diag_aa[aa as usize] {
                            seen_diag_aa[aa as usize] = true;
                            for &d in site_diags {
                                push_unique_diag_mz(&mut out.diagnostic_mzs, d);
                            }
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
                let aa = seq[idx];
                for &nl in vmod.neutral_losses_for_site(aa) {
                    if nl > 0.0 {
                        out.dep_losses.push((idx, nl));
                    }
                }
                let site_diags = vmod.diagnostic_ions_for_site(aa);
                if !site_diags.is_empty() {
                    if !dedup_diagnostics {
                        for &d in site_diags {
                            if d > 0.0 {
                                out.diagnostic_mzs.push(d + MASS_PROTON);
                            }
                        }
                    } else if !seen_diag_aa[aa as usize] {
                        seen_diag_aa[aa as usize] = true;
                        for &d in site_diags {
                            push_unique_diag_mz(&mut out.diagnostic_mzs, d);
                        }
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
const fn has_ammonia_loss_residue(aa: u8, _delta_mass: f64) -> bool {
    // Verified against Stock MaxQuant v2.7.5.0 `FragmentSeriesCid` (`Matches = b2-NH3;b3-NH3`
    // on `_GK(Acetyl (K))GK(Acetyl (K))AGR_` and `_GK(Acetyl (K))GGK(Acetyl (K))GLGK_`).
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
                    let _ = out.push_primary_2plus((c_1plus + MASS_PROTON) * 0.5);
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
                    let _ = out.push_primary_2plus((zdot_1plus + MASS_PROTON) * 0.5);
                }
            }
        }
        FragMethod::Hcd | FragMethod::Cid | FragMethod::Unknown => {
            let n_cuts = len - 1;
            let mut stack_b_idx = [-1_i16; 256];
            let mut stack_y_idx = [-1_i16; 256];
            let mut stack_b_mz = [0.0_f64; 256];
            let mut stack_y_mz = [0.0_f64; 256];
            if n_cuts > stack_b_idx.len() {
                return;
            }
            let use_a2 = cfg.use_a2_instead_of_b1 && n_cuts >= 2;
            // Stock MqUtil `[3545] GetNtermMasses` (`IL_00d0..00f1`) + MsLib `[1301] GetCidQueryMassesNoAnnot` (`IL_0533..0543`):
            // When `use_a2_instead_of_b1` is enabled and `n_cuts >= 2`, `*a2Ind = 1 != -1`, so `IL_0533 bne.un.s IL_0541`
            // jumps unconditionally to `start_b = 1` (`a_2 + b_2..b_{L-1}`, NEVER `b_1` even for `K/R/H`-initial peptides).
            // The `K/R/H` `b_1` branch (`IL_0538`) is only reached when `a2Ind == -1` (`n_cuts == 1` dipeptides).
            let include_b1 = if !cfg.use_a2_instead_of_b1 {
                true
            } else if n_cuts >= 2 {
                false
            } else {
                matches!(seq[0], b'K' | b'R' | b'H')
            };
            let start_b = usize::from(!include_b1);

            // 1. Primary b series (`a_2 + b_2..b_{L-1}`, plus `b_1` when `include_b1`)
            let mut prefix_sum = 0.0_f64;
            for i in 0..n_cuts {
                let Some(aa_m) = aa_monoisotopic_mass(seq[i]) else {
                    out.clear();
                    return;
                };
                prefix_sum += aa_m + res_deltas[i];
                if i < start_b {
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

            // 3. Stock MqUtil `[3545] GetNtermMasses` (`ntermCharge2Ind = 5`), `[3548] GetCtermMasses`
            //    (`ctermCharge2Ind = 5`), and MsLib `[1302] GetCidQueryMassesNoDiagnostic`:
            //    Emit 2+ primary backbone ions ONLY for `b_6..b_{L-1}` (`i >= 5`) and `y_6..y_{L-1}` (`y_ord >= 5`),
            //    never `a_2(2+)` or `b_1..b_5 / y_1..y_5(2+)`, and zero 2+ neutral losses.
            if emit_2plus {
                for &b_mz in &stack_b_mz[5.max(start_b).min(n_cuts)..n_cuts] {
                    let _ = out.push_primary_2plus((b_mz + MASS_PROTON) * 0.5);
                }
                for &y_mz in &stack_y_mz[5.min(n_cuts)..n_cuts] {
                    let _ = out.push_primary_2plus((y_mz + MASS_PROTON) * 0.5);
                }
            }

            // 4. Modification diagnostic ions (primary ions, e.g. acK* 126.09134, acK 143.11789)
            for &diag_mz in diagnostic_mzs {
                if diag_mz > 0.0 {
                    out.push_primary(diag_mz);
                }
            }

            // 5. Standard -H2O / -NH3 neutral losses (always included when 1+ parent matches, `[1302 / 478]`)
            let mut b_has_h2o_arr = [false; 256];
            let mut b_has_nh3_arr = [false; 256];
            let mut y_has_h2o_arr = [false; 256];
            let mut y_has_nh3_arr = [false; 256];
            if cfg.water_loss || cfg.ammonia_loss {
                let mut b_has_h2o = false;
                let mut b_has_nh3 = false;
                for i in 0..n_cuts {
                    b_has_h2o |= has_water_loss_aa(seq[i]);
                    b_has_nh3 |= has_ammonia_loss_residue(seq[i], res_deltas[i]);
                    b_has_h2o_arr[i] = b_has_h2o;
                    b_has_nh3_arr[i] = b_has_nh3;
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
                    y_has_nh3 |= has_ammonia_loss_residue(seq[j], res_deltas[j]);
                    y_has_h2o_arr[y_ord] = y_has_h2o;
                    y_has_nh3_arr[y_ord] = y_has_nh3;
                    if cfg.water_loss && y_has_h2o {
                        out.push_dependent(stack_y_mz[y_ord] - MASS_WATER, stack_y_idx[y_ord]);
                    }
                    if cfg.ammonia_loss && y_has_nh3 {
                        out.push_dependent(stack_y_mz[y_ord] - MASS_AMMONIA, stack_y_idx[y_ord]);
                    }
                }
            }

            // 6. Stock MqUtil `[3590] AddNeutralLossCtermSeriesNoAnnot` & `[3592] AddNeutralLossNtermSeriesNoAnnot`
            //    + MsLib `[478/557/1301]`:
            //    - `b*` / `y*` (1st NL mod along N->C / C->N) are emitted as PRIMARY (`PRIMARY_NL1_TAG = -3`)!
            //    - `b*-H2O`, `b*-NH3`, `y*-H2O`, `y*-NH3` are dependent on `b*` / `y*` (`MOD_DEP_LOSS_BIT | star_idx`)
            //      when `cfg.dependent_losses` is true (or `PRIMARY_NL1_TAG` if false).
            //    - `b**` / `y**` (2nd distinct NL mod along N->C / C->N) are emitted as PRIMARY (`PRIMARY_NL2_TAG = -4`),
            //      with NO `-H2O`/`-NH3` secondary losses.
            if !dep_losses.is_empty() {
                // Find 1st and 2nd distinct residue positions from N-terminus (`0..n_cuts`) for `b*` / `b**`
                let mut b_first: Option<(usize, f64)> = None;
                let mut b_second: Option<(usize, f64)> = None;
                for &(pos, loss_da) in dep_losses {
                    if loss_da <= 0.0 || pos >= n_cuts {
                        continue;
                    }
                    match b_first {
                        None => b_first = Some((pos, loss_da)),
                        Some((p1, _)) if pos < p1 => {
                            b_second = b_first;
                            b_first = Some((pos, loss_da));
                        }
                        Some((p1, _)) if pos > p1 && b_second.is_none_or(|(p2, _)| pos < p2) => {
                            b_second = Some((pos, loss_da));
                        }
                        _ => {}
                    }
                }
                if let Some((b_pos1, b_loss1)) = b_first {
                    for i in b_pos1.max(start_b)..n_cuts {
                        let mz_star = stack_b_mz[i] - b_loss1;
                        if mz_star <= 0.0 {
                            continue;
                        }
                        let star_idx = out.push_primary_nl1(mz_star);
                        if cfg.water_loss && b_has_h2o_arr[i] {
                            let mz_w = mz_star - MASS_WATER;
                            if mz_w > 0.0 {
                                if cfg.dependent_losses {
                                    out.push_mod_dependent(mz_w, star_idx);
                                } else {
                                    let _ = out.push_primary_nl1(mz_w);
                                }
                            }
                        }
                        if cfg.ammonia_loss && b_has_nh3_arr[i] {
                            let mz_n = mz_star - MASS_AMMONIA;
                            if mz_n > 0.0 {
                                if cfg.dependent_losses {
                                    out.push_mod_dependent(mz_n, star_idx);
                                } else {
                                    let _ = out.push_primary_nl1(mz_n);
                                }
                            }
                        }
                    }
                    if let Some((b_pos2, b_loss2_da)) = b_second {
                        let b_loss2 = b_loss1 + b_loss2_da;
                        for &b_mz in &stack_b_mz[b_pos2.max(start_b)..n_cuts] {
                            let mz_dbl = b_mz - b_loss2;
                            if mz_dbl > 0.0 {
                                let _ = out.push_primary_nl2(mz_dbl);
                            }
                        }
                    }
                }

                // Find 1st and 2nd distinct residue positions from C-terminus (`len-1` down to `1`) for `y*` / `y**`
                let mut y_first: Option<(usize, f64)> = None;
                let mut y_second: Option<(usize, f64)> = None;
                for &(pos, loss_da) in dep_losses {
                    if loss_da <= 0.0 || pos == 0 || pos >= len {
                        continue;
                    }
                    match y_first {
                        None => y_first = Some((pos, loss_da)),
                        Some((p1, _)) if pos > p1 => {
                            y_second = y_first;
                            y_first = Some((pos, loss_da));
                        }
                        Some((p1, _)) if pos < p1 && y_second.is_none_or(|(p2, _)| pos > p2) => {
                            y_second = Some((pos, loss_da));
                        }
                        _ => {}
                    }
                }
                if let Some((y_pos1, y_loss1)) = y_first {
                    let y_idx1 = (len - 1) - y_pos1;
                    for y_ord in y_idx1..n_cuts {
                        let mz_star = stack_y_mz[y_ord] - y_loss1;
                        if mz_star <= 0.0 {
                            continue;
                        }
                        let star_idx = out.push_primary_nl1(mz_star);
                        if cfg.water_loss && y_has_h2o_arr[y_ord] {
                            let mz_w = mz_star - MASS_WATER;
                            if mz_w > 0.0 {
                                if cfg.dependent_losses {
                                    out.push_mod_dependent(mz_w, star_idx);
                                } else {
                                    let _ = out.push_primary_nl1(mz_w);
                                }
                            }
                        }
                        if cfg.ammonia_loss && y_has_nh3_arr[y_ord] {
                            let mz_n = mz_star - MASS_AMMONIA;
                            if mz_n > 0.0 {
                                if cfg.dependent_losses {
                                    out.push_mod_dependent(mz_n, star_idx);
                                } else {
                                    let _ = out.push_primary_nl1(mz_n);
                                }
                            }
                        }
                    }
                    if let Some((y_pos2, y_loss2_da)) = y_second {
                        let y_idx2 = (len - 1) - y_pos2;
                        let y_loss2 = y_loss1 + y_loss2_da;
                        for &y_mz in &stack_y_mz[y_idx2..n_cuts] {
                            let mz_dbl = y_mz - y_loss2;
                            if mz_dbl > 0.0 {
                                let _ = out.push_primary_nl2(mz_dbl);
                            }
                        }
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

        // Also verify Stock `[3548] GetCtermMasses` `ctermCharge2Ind = 5`:
        // On SDK(ac)PDLR (L = 7, n_cuts = 6) at z = 3 with HigherCharges = True,
        // y_6(2+) (y_ord = 5 >= 5) IS emitted and matched, whereas y_5(2+) (y_ord = 4 < 5)
        // is NOT emitted (`[1302] GetCidQueryMassesNoDiagnostic`).
        let d_mass = aa_monoisotopic_mass(b'D').expect("D");
        let y6_1plus = entry.neutral_mass - s_mass + MASS_PROTON;
        let y6_2plus = (y6_1plus + MASS_PROTON) * 0.5;
        let y5_1plus = y6_1plus - d_mass;
        let y5_2plus = (y5_1plus + MASS_PROTON) * 0.5;
        let mut mzs_with_y6_2p = vec![
            ack_star_mz,
            ack_immonium_mz,
            a2_mz,
            y1_mz,
            y5_2plus,
            y6_2plus,
        ];
        mzs_with_y6_2p.sort_by(f64::total_cmp);
        let spec_with_2plus = PreparedMs2Spectrum {
            precursor_mz: neutral_mass_to_mz(entry.neutral_mass, 3),
            precursor_charge: 3,
            mzs: mzs_with_y6_2p,
            intensities: vec![50_000.0; 6],
            topx_ranks: vec![0, 1, 2, 0, 0, 1],
            ..spec_a2_diag.clone()
        };

        let ms2_params = MsmsAnalyzerParams::default_ftms();
        let specs = [spec_a2_diag, spec_bogus_b1, spec_with_2plus.clone()];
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
            "Stock MsLib [1300..1301] GetCidQueryMasses + MqUtil [3555] includes internal acK*/acK alongside a_2 + y_1 (4 peaks), got {}",
            hit_a2.matched_peaks
        );
        assert_eq!(
            hit_b1.matched_peaks, 1,
            "Andromeda search must skip unstable b_1 and match only y_1 (1 peak), got {}",
            hit_b1.matched_peaks
        );
        let mut ms2_no_hc = ms2_params.clone();
        ms2_no_hc.higher_charges = false;
        let hit_2p_no_hc = search_spectra_indexed(
            &db,
            &arena,
            &params,
            &reg,
            std::slice::from_ref(&spec_with_2plus),
            5.0,
            &ms2_no_hc,
            true,
        )[0]
        .expect("hit on 2+ spectrum without higher_charges");
        assert_eq!(hit_2p_no_hc.matched_peaks, 4);
        assert_eq!(
            hit_2p.matched_peaks, 5,
            "Andromeda search with HigherCharges=true on L=7 z=3 matches a_2 + y_1 + y_6(2+) + acK*/acK (5 peaks; y_5(2+) has y_ord=4 < ctermCharge2Ind=5), got {}",
            hit_2p.matched_peaks
        );
        assert!(hit_2p.score > hit_2p_no_hc.score);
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

    #[test]
    fn stock_fragment_series_cid_emits_nh3_loss_on_any_krqn_residue_and_z3_emits_full_2plus_series()
    {
        // 1. Verified directly from Stock MaxQuant v2.7.5.0 msms.txt `Matches` on PXD029508 Scan 5405
        //    (_GK(Acetyl (K))GK(Acetyl (K))AGR_) and Scan 4961 (_GK(Acetyl (K))GGK(Acetyl (K))GLGK_):
        //    Stock matched `b2-NH3;b3-NH3` even though b_2 = G + K(ac) has zero unmodified K/R/Q/N!
        //    Stock `FragmentSeriesCid` gates `-NH3` purely on residue identity (`K | R | Q | N`).
        let kac = 42.010_564_683_7_f64;
        let kla = 72.021_129_372_6_f64;
        let cfg_nh3 = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: false,
            ammonia_loss: true,
            dependent_losses: false,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        let ions_5405 = generate_theoretical_ions(
            b"GKGKAGR",
            &[0.0, kac, 0.0, kac, 0.0, 0.0, 0.0],
            0.0,
            0.0,
            &[],
            cfg_nh3,
        );
        // Primary 1+ ions with use_a2_instead_of_b1: index 0 is a_2 (200.1394), index 1 is b_2 = G + K(ac) + H+ = 228.134268 Da
        let b2_kac = ions_5405.mzs[1];
        let b2_minus_nh3 = b2_kac - MASS_AMMONIA;
        assert!(
            ions_5405
                .mzs
                .iter()
                .any(|&m| (m - b2_minus_nh3).abs() < 1e-4),
            "Stock Scan 5405 (_GK(ac)GK(ac)AGR_) emits b2-NH3 ({b2_minus_nh3:.4}), got {:?}",
            ions_5405.mzs
        );

        // 2. Stock MqUtil `[3545] GetNtermMasses` (`ntermCharge2Ind = 5`), `[3548] GetCtermMasses`
        //    (`ctermCharge2Ind = 5`), and MsLib `[1302] GetCidQueryMassesNoDiagnostic`:
        //    On FNVPVSLESK(la)KAAR (L = 14, n_cuts = 13, z = 3, HigherCharges = true):
        //    - 26 1+ primary ions (a_2, b_2..b_13, y_1..y_13)
        //    - 16 2+ primary ions ONLY from index >= 5 (b_6..b_13(2+) = 8, y_6..y_13(2+) = 8; NO a_2(2+) or b_2..b_5/y_1..y_5(2+))
        //    - ZERO 2+ dependent neutral-loss ions (`n_dep_on_2p == 0`)!
        let ions_9162 = generate_theoretical_ions(
            b"FNVPVSLESKKAAR",
            &[
                0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, kla, 0.0, 0.0, 0.0, 0.0,
            ],
            0.0,
            0.0,
            &[(6, 63.998_285_47)],
            FragmentGenConfig {
                precursor_charge: 3,
                ms2_deisotoped_to_mh_plus: false,
                water_loss: true,
                ammonia_loss: true,
                dependent_losses: true,
                use_a2_instead_of_b1: true,
                ..FragmentGenConfig::default()
            },
        );
        let n_prim_1p = ions_9162
            .dependent_parent
            .iter()
            .filter(|&&p| p == -1)
            .count();
        let n_prim_2p = ions_9162
            .dependent_parent
            .iter()
            .filter(|&&p| p == -2)
            .count();
        let n_dep_on_2p = ions_9162
            .dependent_parent
            .iter()
            .filter(|&&p| p >= 0 && ions_9162.dependent_parent[(p & 0x3FFF) as usize] == -2)
            .count();
        let n_mod_dep = ions_9162
            .dependent_parent
            .iter()
            .filter(|&&p| p >= 0x4000)
            .count();
        assert_eq!(n_prim_1p, 26, "expected 26 1+ primary ions on L=14 peptide");
        assert_eq!(
            n_prim_2p, 16,
            "expected 16 2+ primary ions (b_6..b_13 + y_6..y_13) on L=14 z=3 peptide matching Stock [3545/3548/1302], got {n_prim_2p}"
        );
        assert_eq!(
            n_dep_on_2p, 0,
            "Stock [1302] emits zero 2+ dependent neutral losses, got {n_dep_on_2p}"
        );
        assert!(
            n_mod_dep > 0,
            "modification-specific dependent losses must be tagged with 0x4000 parent flag"
        );
    }

    #[test]
    fn cid_hcd_omits_b1_whenever_a2_is_used_even_for_krh_initial_peptides_and_only_emits_krh_b1_for_dipeptides_stock_1301_3545_3555(
    ) {
        use mq_core::{DatabaseIndex, DigestAndModParams, ModificationRegistry, ProteinArena};

        // 1. Stock MqUtil `[3545] GetNtermMasses` (`IL_00d0..00f1`) + MsLib `[1301] GetCidQueryMassesNoAnnot` (`IL_0533..0543`):
        //    Whenever `use_a2_instead_of_b1` is true and `seq.len() >= 3` (`n_cuts >= 2`), `*a2Ind = 1 != -1`,
        //    so `IL_0533 bne.un.s IL_0541` branches unconditionally to `start_b = 1` (`a_2 + b_2..b_{L-1}`, NEVER `b_1` or `b_1-NH3`/`b_1-H2O`),
        //    even when `seq[0]` is `K`, `R`, or `H` (e.g. `KKALTLQK`, `FRHMEIDKK`, `HYEGSTVPEK`)!
        //    The `K/R/H` `b_1` branch (`IL_0538`) is ONLY reached when `a2Ind == -1` (`n_cuts == 1`, 2-residue dipeptides).
        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: true,
            ammonia_loss: true,
            dependent_losses: true,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        for &(seq, first_aa) in &[
            (&b"KKALTLQK"[..], b'K'),
            (&b"RVGATPGK"[..], b'R'),
            (&b"HYEGSTVPEK"[..], b'H'),
            (&b"AGATPGK"[..], b'A'),
        ] {
            let deltas = vec![0.0_f64; seq.len()];
            let ions = generate_theoretical_ions(seq, &deltas, 0.0, 0.0, &[], cfg);
            let b1 = aa_monoisotopic_mass(first_aa).unwrap() + MASS_PROTON;
            let b1_nh3 = b1 - MASS_AMMONIA;
            let b2 = aa_monoisotopic_mass(seq[0]).unwrap()
                + aa_monoisotopic_mass(seq[1]).unwrap()
                + MASS_PROTON;
            let a2 = b2 - (MASS_C + MASS_O);
            assert!(
                ions.mzs.iter().any(|&m| (m - a2).abs() < 1e-6),
                ">=3-residue peptide {:?} must emit a_2 ({a2:.4}) in Stock [3545/1301]",
                std::str::from_utf8(seq).unwrap()
            );
            assert!(
                !ions.mzs.iter().any(|&m| (m - b1).abs() < 1e-6),
                ">=3-residue peptide {:?} must NEVER emit b_1 ({b1:.4}) when a_2 is active in Stock [1301]",
                std::str::from_utf8(seq).unwrap()
            );
            assert!(
                !ions.mzs.iter().any(|&m| (m - b1_nh3).abs() < 1e-6),
                ">=3-residue peptide {:?} must NEVER emit b_1-NH3 ({b1_nh3:.4}) when a_2 is active in Stock [1301]",
                std::str::from_utf8(seq).unwrap()
            );
        }

        // For 2-residue dipeptides (`n_cuts == 1`, `a2Ind == -1`), `K/R/H`-initial emits `b_1`, while `A`-initial does not:
        let ions_kg = generate_theoretical_ions(b"KG", &[0.0; 2], 0.0, 0.0, &[], cfg);
        let ions_ag = generate_theoretical_ions(b"AG", &[0.0; 2], 0.0, 0.0, &[], cfg);
        let b1_k = aa_monoisotopic_mass(b'K').unwrap() + MASS_PROTON;
        let b1_a = aa_monoisotopic_mass(b'A').unwrap() + MASS_PROTON;
        assert!(
            ions_kg.mzs.iter().any(|&m| (m - b1_k).abs() < 1e-6),
            "2-residue KG (a2Ind == -1) must emit b_1 ({b1_k:.4}) in Stock [1301]"
        );
        assert!(
            !ions_ag.mzs.iter().any(|&m| (m - b1_a).abs() < 1e-6),
            "2-residue AG (a2Ind == -1) must NOT emit b_1 ({b1_a:.4}) in Stock [1301]"
        );

        // 2. Stock MqUtil `[3555] AddDiagnosticMassesNoAnnot`:
        //    Only internal residue modifications (`0..len`, NOT N-term/C-term) emit diagnostic ions,
        //    and two modified K residues on the same peptide emit `acK*` and `acK` only ONCE (`seenAas`).
        let arena = ProteinArena::from_fasta_str(">sp|P1|T1_HUMAN\nMAKAKPEPR\n", None, false, None)
            .unwrap();
        let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<modifications>
   <modification title="NtermDiagTest" composition="H(2) C(2) O">
      <position>proteinNterm</position>
      <modification_site site="-">
         <diagnostic_collection>
            <diagnostic name="ntD" composition="C(5) H(8) N O" />
         </diagnostic_collection>
      </modification_site>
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
        let reg = ModificationRegistry::from_xml_str(xml).unwrap();
        let nt = reg.get_by_title("NtermDiagTest").unwrap().clone();
        let kac = reg.get_by_title("Acetyl (K)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 2,
            variable_mods: vec![nt.clone(), kac.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);
        let entry_all3 = db
            .entries
            .iter()
            .find(|e| db.peptide_sequence(&arena, e.peptide_id) == b"AKAKPEPR" && e.mod_len == 3)
            .expect("(nt)AK(ac)AK(ac)PEPR");
        let mut st = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, entry_all3, &mut st);
        assert_eq!(
            st.diagnostic_mzs.len(),
            2,
            "Stock [3555] emits only the 2 internal K diagnostic ions (excluding N-term mod diagnostics and deduplicating dual K), got {:?}",
            st.diagnostic_mzs
        );

        // 3. Stock `MsLib [1300] GetCidQueryMasses` / `ProcessPeptides [4853]` (`annotate = true`):
        //    Emits diagnostic ions per modified residue (4 ions for 2x Acetyl (K), 2 ions for 1x Acetyl (K)).
        resolve_entry_mod_state_annotated_into(&db, &arena, &params, &reg, entry_all3, &mut st);
        assert_eq!(
            st.diagnostic_mzs.len(),
            4,
            "Stock [1300] ProcessPeptides must emit 4 diagnostic ions (2 per Acetyl (K) site) for dual-Kac peptide, got {:?}",
            st.diagnostic_mzs
        );
        let entry_single_kac = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"AKAKPEPR"
                    && e.mod_len == 1
                    && db.entry_mods(e).iter().all(|m| m.mod_id == kac.id)
            })
            .expect("single-Kac AKAKPEPR");
        resolve_entry_mod_state_annotated_into(
            &db,
            &arena,
            &params,
            &reg,
            entry_single_kac,
            &mut st,
        );
        assert_eq!(
            st.diagnostic_mzs.len(),
            2,
            "Single Acetyl (K) must emit exactly 2 diagnostic ions in ProcessPeptides mode, got {:?}",
            st.diagnostic_mzs
        );
    }

    #[test]
    fn phospho_sty_emits_primary_star_double_star_nl_series_and_py_diag_only_on_y() {
        let fasta = ">sp|P1|PHOS_HUMAN\nMASGTYVAR\n";
        let arena = ProteinArena::from_fasta_str(fasta, None, false, None).unwrap();
        let reg = ModificationRegistry::builtin_defaults();
        let phos = reg.get_by_title("Phospho (STY)").unwrap().clone();
        let params = DigestAndModParams {
            min_peptide_len: 7,
            max_missed_cleavages: 0,
            max_n_mods: 2,
            variable_mods: vec![phos.clone()],
            ..DigestAndModParams::default()
        };
        let db = DatabaseIndex::build(&arena, &params);

        // 1. Single Phospho on S (index 1 of ASGTYVAR) -> NO pY diagnostic ion!
        let e_s = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ASGTYVAR"
                    && db.entry_mods(e).len() == 1
                    && db.entry_mods(e)[0].pos == 1
            })
            .expect("AS(ph)GTYVAR");
        // 2. Single Phospho on Y (index 4 of ASGTYVAR) -> emits pY diagnostic (~216.042 Da)!
        let e_y = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ASGTYVAR"
                    && db.entry_mods(e).len() == 1
                    && db.entry_mods(e)[0].pos == 4
            })
            .expect("ASGTY(ph)VAR");
        // 3. Dual Phospho on S1 & T3 of ASGTYVAR
        let e_st = db
            .entries
            .iter()
            .find(|e| {
                db.peptide_sequence(&arena, e.peptide_id) == b"ASGTYVAR"
                    && db.entry_mods(e).len() == 2
                    && db.entry_mods(e)[0].pos == 1
                    && db.entry_mods(e)[1].pos == 3
            })
            .expect("AS(ph)GT(ph)YVAR");

        let mut st = ResolvedModState::default();
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, e_s, &mut st);
        assert!(
            st.diagnostic_mzs.is_empty(),
            "Phospho on S must NOT emit pY diagnostic ion, got {:?}",
            st.diagnostic_mzs
        );
        assert_eq!(st.dep_losses.len(), 1);

        resolve_entry_mod_state_into(&db, &arena, &params, &reg, e_y, &mut st);
        assert_eq!(
            st.diagnostic_mzs.len(),
            1,
            "Phospho on Y must emit pY diagnostic ion (~216.042 Da), got {:?}",
            st.diagnostic_mzs
        );
        assert!((st.diagnostic_mzs[0] - 216.042_05).abs() < 0.002);

        // Dual-Phospho AS(ph)GT(ph)YVAR: verify y*/b* are PRIMARY (dep < 0), y*-H2O depends on y*, and y**/b** are PRIMARY!
        resolve_entry_mod_state_into(&db, &arena, &params, &reg, e_st, &mut st);
        let h3po4 = st.dep_losses[0].1;
        let cfg = FragmentGenConfig {
            frag_method: FragMethod::Hcd,
            precursor_charge: 2,
            water_loss: true,
            ammonia_loss: false,
            dependent_losses: true,
            ms2_deisotoped_to_mh_plus: true,
            use_a2_instead_of_b1: true,
        };
        let mut ions = TheoreticalIons::default();
        generate_theoretical_ions_with_diagnostics_into(
            b"ASGTYVAR",
            &st.res_deltas,
            st.nterm_delta,
            st.cterm_delta,
            &st.dep_losses,
            &st.diagnostic_mzs,
            cfg,
            &mut ions,
        );
        // Intact y_5 (T(ph)YVAR) and y_7 (S(ph)GT(ph)YVAR)
        let y5_mz = aa_monoisotopic_mass(b'R').unwrap()
            + aa_monoisotopic_mass(b'A').unwrap()
            + aa_monoisotopic_mass(b'V').unwrap()
            + aa_monoisotopic_mass(b'Y').unwrap()
            + aa_monoisotopic_mass(b'T').unwrap()
            + phos.delta_mass
            + MASS_WATER
            + MASS_PROTON;
        let y5_star = y5_mz - h3po4;
        let y5_star_h2o = y5_star - MASS_WATER;
        let y7_mz = y5_mz
            + aa_monoisotopic_mass(b'G').unwrap()
            + aa_monoisotopic_mass(b'S').unwrap()
            + phos.delta_mass;
        let y7_double_star = y7_mz - 2.0 * h3po4;

        let y5_star_idx = ions
            .mzs
            .iter()
            .position(|&m| (m - y5_star).abs() < 1e-5)
            .expect("y_5* must be emitted");
        assert!(
            ions.dependent_parent[y5_star_idx] < 0,
            "Stock MQU [3590] emits y* as PRIMARY (< 0), got dep={}",
            ions.dependent_parent[y5_star_idx]
        );
        let y5_star_h2o_idx = ions
            .mzs
            .iter()
            .position(|&m| (m - y5_star_h2o).abs() < 1e-5)
            .expect("y_5*-H2O must be emitted");
        assert_eq!(
            ions.dependent_parent[y5_star_h2o_idx],
            (y5_star_idx as i16) | MOD_DEP_LOSS_BIT,
            "Stock MQU [3590] must gate y_5*-H2O on y_5* parent index {y5_star_idx}"
        );
        let y7_dbl_idx = ions
            .mzs
            .iter()
            .position(|&m| (m - y7_double_star).abs() < 1e-5)
            .expect("y_7** must be emitted for 2x Phospho");
        assert!(
            ions.dependent_parent[y7_dbl_idx] < 0,
            "Stock MQU [3590] emits y** as PRIMARY (< 0), got dep={}",
            ions.dependent_parent[y7_dbl_idx]
        );
        assert!(
            !ions
                .mzs
                .iter()
                .any(|&m| (m - (y7_double_star - MASS_WATER)).abs() < 1e-5),
            "Stock MQU [3590] never emits y**-H2O"
        );
    }
}
