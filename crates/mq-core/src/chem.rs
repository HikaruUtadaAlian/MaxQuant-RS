use crate::error::CoreError;

// Exact 64-bit IEEE-754 physical, atomic, and ion-offset constants characterized
// from Stock MaxQuant v2.7.5.0 (`MqUtil.Mol.Molecule` & `MqUtil.Mol.AminoAcids`).

pub const MASS_PROTON: f64 = f64::from_bits(0x3FF0_1DCD_EDA1_3D2E);
pub const MASS_ELECTRON: f64 = f64::from_bits(0x3F41_F9D2_6297_5F1C);
pub const MASS_H: f64 = f64::from_bits(0x3FF0_200D_240F_5ABA);
pub const MASS_D: f64 = f64::from_bits(0x4000_1CE1_649A_9A87);
pub const MASS_HX: f64 = MASS_D;
pub const MASS_C: f64 = f64::from_bits(0x4028_0000_0000_0000);
pub const C13_C12_DIFF: f64 = f64::from_bits(0x3FF0_0DBD_CD6A_2670);
pub const MASS_CX: f64 = MASS_C + C13_C12_DIFF;
pub const MASS_N: f64 = f64::from_bits(0x402C_0192_EA7F_9A7D);
pub const MASS_NX: f64 = 15.0001088982;
pub const MASS_O: f64 = f64::from_bits(0x402F_FD65_7308_76A1);
pub const MASS_OX: f64 = 17.9991610;
pub const MASS_P: f64 = f64::from_bits(0x403E_F948_6F2F_8DB7);
pub const MASS_S: f64 = f64::from_bits(0x403F_F8D9_9FEE_F33D);
pub const MASS_WATER: f64 = f64::from_bits(0x4032_02B4_5E06_26A8);
pub const MASS_AMMONIA: f64 = f64::from_bits(0x4031_06CB_EC02_AE41);
pub const S34_S32_DIFF: f64 = f64::from_bits(0x3FFF_EEC7_EEEC_8750);
pub const SULPHUR_SHIFT: f64 = f64::from_bits(0x3F86_59D5_F3E2_C800);
pub const ISOTOPE_DIFF: f64 = f64::from_bits(0x3FF0_0BD6_4545_F000);
pub const NORMAL_C_TERMINUS: f64 = f64::from_bits(0x4031_00B3_8BC5_30FC);
pub const NORMAL_N_TERMINUS: f64 = f64::from_bits(0x3FF0_200D_240F_5ABA);
pub const A_ION_OFFSET: f64 = f64::from_bits(0xC03D_00B3_8BC5_30FC);
pub const B_ION_OFFSET: f64 = f64::from_bits(0xBFF0_200D_240F_5ABA);
pub const C_ION_OFFSET: f64 = f64::from_bits(0x4030_04CB_19C1_B896);
pub const X_ION_OFFSET: f64 = f64::from_bits(0x403A_FCB1_E743_45A4);
pub const Y_ION_OFFSET: f64 = f64::from_bits(0x3FF0_200D_240F_5ABA);
pub const Z_ION_OFFSET: f64 = f64::from_bits(0xC030_04CB_19C1_B896);
pub const Z_DOT_ION_OFFSET: f64 = f64::from_bits(0xC02E_0594_8F01_85D4);
pub const Z_PRIME_ION_OFFSET: f64 = f64::from_bits(0xC02C_0192_EA7F_9A7D);

/// All 22 canonical and rare genetically encoded uppercase amino-acid single-letter codes.
pub const ALL_22_AMINO_ACIDS: [u8; 22] = *b"ARNDCQEGHILKMFPSTWYVUO";

/// Returns the exact 64-bit IEEE-754 monoisotopic residue mass for the 22 amino acids,
/// or `None` for non-canonical bytes.
#[inline]
pub const fn aa_monoisotopic_mass(aa: u8) -> Option<f64> {
    match aa {
        b'A' => Some(f64::from_bits(0x4051_C260_1282_353A)),
        b'R' => Some(f64::from_bits(0x4063_833C_4D31_DE8B)),
        b'N' => Some(f64::from_bits(0x405C_82BF_52C3_74C9)),
        b'D' => Some(f64::from_bits(0x405C_C1B9_6F44_52E2)),
        b'C' => Some(f64::from_bits(0x4059_C096_7A7D_F209)),
        b'Q' => Some(f64::from_bits(0x4060_01DF_DDF1_F7CF)),
        b'E' => Some(f64::from_bits(0x4060_215C_EC32_66DC)),
        b'G' => Some(f64::from_bits(0x404C_82BF_52C3_74C9)),
        b'H' => Some(f64::from_bits(0x4061_21E2_9B21_4B58)),
        b'I' | b'L' => Some(f64::from_bits(0x405C_4561_4DE3_A5BC)),
        b'K' => Some(f64::from_bits(0x4060_0309_EFE1_EB3B)),
        b'M' => Some(f64::from_bits(0x4060_614B_A65F_73DB)),
        b'F' => Some(f64::from_bits(0x4062_6230_7261_9573)),
        b'P' => Some(f64::from_bits(0x4058_4360_7BA2_B010)),
        b'S' => Some(f64::from_bits(0x4055_C20C_C0E3_440E)),
        b'T' => Some(f64::from_bits(0x4059_430D_2A03_BEE4)),
        b'W' => Some(f64::from_bits(0x4067_4289_BB51_ADD0)),
        b'Y' => Some(f64::from_bits(0x4064_6206_C992_1CDD)),
        b'V' => Some(f64::from_bits(0x4058_C460_E4C3_2AE6)),
        b'U' => Some(f64::from_bits(0x4062_DE84_2EC7_BCE3)),
        b'O' => Some(f64::from_bits(0x406D_A4BA_2DB3_4344)),
        _ => None,
    }
}

/// Computes the unmodified neutral monoisotopic peptide mass (`H2O + sum(residues)`),
/// returning `None` if any byte is not one of the 22 supported amino acids.
#[inline]
pub fn peptide_unmodified_monoisotopic_mass(seq: &[u8]) -> Option<f64> {
    let mut mass = MASS_WATER;
    for &b in seq {
        mass += aa_monoisotopic_mass(b)?;
    }
    Some(mass)
}

/// Converts precursor or ion `m/z` at positive integer charge `charge` to neutral mass (Da).
#[inline]
pub fn mz_to_neutral_mass(mz: f64, charge: u8) -> f64 {
    (mz - MASS_PROTON) * f64::from(charge)
}

/// Converts neutral mass (Da) to positive ion `m/z` at integer charge `charge`.
#[inline]
pub fn neutral_mass_to_mz(mass: f64, charge: u8) -> f64 {
    mass / f64::from(charge) + MASS_PROTON
}

/// Looks up the monoisotopic atomic mass of a MaxQuant `modifications.xml` element symbol.
#[inline]
pub fn element_monoisotopic_mass(symbol: &str) -> Option<f64> {
    match symbol {
        "H" => Some(MASS_H),
        "Hx" | "2H" | "D" => Some(MASS_D),
        "C" => Some(MASS_C),
        "Cx" | "13C" => Some(MASS_CX),
        "N" => Some(MASS_N),
        "Nx" | "15N" => Some(MASS_NX),
        "O" => Some(MASS_O),
        "Ox" | "18O" => Some(MASS_OX),
        "P" => Some(MASS_P),
        "S" => Some(MASS_S),
        "Sx" | "34S" => Some(MASS_S + S34_S32_DIFF),
        "Na" => Some(22.989_769_282),
        "K" => Some(38.963_706_486),
        "Fe" => Some(55.934_937_5),
        "Zn" => Some(63.929_142_2),
        "Mg" => Some(23.985_041_699),
        "Ca" => Some(39.962_590_866),
        "Cu" => Some(62.929_597_5),
        "Cl" => Some(34.968_852_68),
        "Br" => Some(78.918_337_1),
        "F" => Some(18.998_403_163),
        "I" => Some(126.904_473),
        "Se" => Some(79.916_521_8),
        "B" => Some(11.009_305_5),
        "Si" => Some(27.976_926_532_5),
        "Li" => Some(7.016_004_55),
        "Al" => Some(26.981_538_53),
        "Mn" => Some(54.938_045_1),
        "Co" => Some(58.933_195_0),
        "Ni" => Some(57.935_342_9),
        "As" => Some(74.921_596_5),
        "Mo" => Some(97.905_408_2),
        "Ag" => Some(106.905_097),
        "Cd" => Some(113.903_358_5),
        "Sn" => Some(119.902_194_7),
        "Pt" => Some(194.964_791),
        "Au" => Some(196.966_568_7),
        "Hg" => Some(201.970_643),
        _ => None,
    }
}

/// Parses a MaxQuant empirical formula string such as `"H(20) C(8) Cx(4) N O(2) Nx"`
/// or `"H(-1) N(-1) O"` into its exact monoisotopic mass delta (Da).
pub fn parse_mq_composition(composition: &str) -> Result<f64, CoreError> {
    let mut total = 0.0_f64;
    for token in composition.split_whitespace() {
        let (symbol, count) = if let Some(open_idx) = token.find('(') {
            if !token.ends_with(')') || open_idx == 0 {
                return Err(CoreError::InvalidComposition {
                    composition: composition.to_string(),
                    reason: format!("malformed token '{token}'"),
                });
            }
            let sym = &token[..open_idx];
            let count_str = &token[open_idx + 1..token.len() - 1];
            let parsed_count: i32 =
                count_str
                    .parse()
                    .map_err(|_| CoreError::InvalidComposition {
                        composition: composition.to_string(),
                        reason: format!("invalid atom count '{count_str}' in '{token}'"),
                    })?;
            (sym, parsed_count)
        } else {
            if token.contains(')') {
                return Err(CoreError::InvalidComposition {
                    composition: composition.to_string(),
                    reason: format!("unmatched ')' in token '{token}'"),
                });
            }
            (token, 1_i32)
        };

        let elem_mass = element_monoisotopic_mass(symbol)
            .ok_or_else(|| CoreError::UnknownElement(symbol.to_string()))?;
        total += elem_mass * f64::from(count);
    }
    Ok(total)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_and_ion_constants_match_stock_maxquant_0_ulp() {
        assert_eq!(MASS_PROTON.to_bits(), 0x3FF0_1DCD_EDA1_3D2E);
        assert_eq!(MASS_ELECTRON.to_bits(), 0x3F41_F9D2_6297_5F1C);
        assert_eq!(MASS_H.to_bits(), 0x3FF0_200D_240F_5ABA);
        assert_eq!(MASS_D.to_bits(), 0x4000_1CE1_649A_9A87);
        assert_eq!(MASS_HX.to_bits(), 0x4000_1CE1_649A_9A87);
        assert_eq!(MASS_C.to_bits(), 0x4028_0000_0000_0000);
        assert_eq!(C13_C12_DIFF.to_bits(), 0x3FF0_0DBD_CD6A_2670);
        assert_eq!(MASS_CX.to_bits(), (MASS_C + C13_C12_DIFF).to_bits());
        assert_eq!(MASS_N.to_bits(), 0x402C_0192_EA7F_9A7D);
        assert_eq!(MASS_NX, 15.0001088982);
        assert_eq!(MASS_O.to_bits(), 0x402F_FD65_7308_76A1);
        assert_eq!(MASS_OX, 17.9991610);
        assert_eq!(MASS_P.to_bits(), 0x403E_F948_6F2F_8DB7);
        assert_eq!(MASS_S.to_bits(), 0x403F_F8D9_9FEE_F33D);
        assert_eq!(MASS_WATER.to_bits(), 0x4032_02B4_5E06_26A8);
        assert_eq!(MASS_AMMONIA.to_bits(), 0x4031_06CB_EC02_AE41);
        assert_eq!(S34_S32_DIFF.to_bits(), 0x3FFF_EEC7_EEEC_8750);
        assert_eq!(SULPHUR_SHIFT.to_bits(), 0x3F86_59D5_F3E2_C800);
        assert_eq!(ISOTOPE_DIFF.to_bits(), 0x3FF0_0BD6_4545_F000);
        assert_eq!(NORMAL_C_TERMINUS.to_bits(), 0x4031_00B3_8BC5_30FC);
        assert_eq!(NORMAL_N_TERMINUS.to_bits(), 0x3FF0_200D_240F_5ABA);
        assert_eq!(A_ION_OFFSET.to_bits(), 0xC03D_00B3_8BC5_30FC);
        assert_eq!(B_ION_OFFSET.to_bits(), 0xBFF0_200D_240F_5ABA);
        assert_eq!(C_ION_OFFSET.to_bits(), 0x4030_04CB_19C1_B896);
        assert_eq!(X_ION_OFFSET.to_bits(), 0x403A_FCB1_E743_45A4);
        assert_eq!(Y_ION_OFFSET.to_bits(), 0x3FF0_200D_240F_5ABA);
        assert_eq!(Z_ION_OFFSET.to_bits(), 0xC030_04CB_19C1_B896);
        assert_eq!(Z_DOT_ION_OFFSET.to_bits(), 0xC02E_0594_8F01_85D4);
        assert_eq!(Z_PRIME_ION_OFFSET.to_bits(), 0xC02C_0192_EA7F_9A7D);
    }

    #[test]
    fn all_22_amino_acid_masses_match_stock_maxquant_0_ulp() {
        let expected: &[(u8, u64)] = &[
            (b'A', 0x4051_C260_1282_353A),
            (b'R', 0x4063_833C_4D31_DE8B),
            (b'N', 0x405C_82BF_52C3_74C9),
            (b'D', 0x405C_C1B9_6F44_52E2),
            (b'C', 0x4059_C096_7A7D_F209),
            (b'Q', 0x4060_01DF_DDF1_F7CF),
            (b'E', 0x4060_215C_EC32_66DC),
            (b'G', 0x404C_82BF_52C3_74C9),
            (b'H', 0x4061_21E2_9B21_4B58),
            (b'I', 0x405C_4561_4DE3_A5BC),
            (b'L', 0x405C_4561_4DE3_A5BC),
            (b'K', 0x4060_0309_EFE1_EB3B),
            (b'M', 0x4060_614B_A65F_73DB),
            (b'F', 0x4062_6230_7261_9573),
            (b'P', 0x4058_4360_7BA2_B010),
            (b'S', 0x4055_C20C_C0E3_440E),
            (b'T', 0x4059_430D_2A03_BEE4),
            (b'W', 0x4067_4289_BB51_ADD0),
            (b'Y', 0x4064_6206_C992_1CDD),
            (b'V', 0x4058_C460_E4C3_2AE6),
            (b'U', 0x4062_DE84_2EC7_BCE3),
            (b'O', 0x406D_A4BA_2DB3_4344),
        ];

        assert_eq!(expected.len(), 22);
        for &(aa, bits) in expected {
            let mass = aa_monoisotopic_mass(aa)
                .unwrap_or_else(|| panic!("expected mass for amino acid {}", aa as char));
            assert_eq!(
                mass.to_bits(),
                bits,
                "0-ULP mismatch for amino acid {}",
                aa as char
            );
        }

        for invalid in [b'X', b'B', b'Z', b'J', b'*', b'_', b'a', 0] {
            assert_eq!(aa_monoisotopic_mass(invalid), None);
        }
    }

    #[test]
    fn mz_and_neutral_mass_conversions_round_trip() {
        let mass = 1456.7284;
        for z in 1..=6_u8 {
            let mz = neutral_mass_to_mz(mass, z);
            let recovered = mz_to_neutral_mass(mz, z);
            assert!((recovered - mass).abs() < 1e-11);
        }
    }

    #[test]
    fn parse_mq_composition_handles_isotopes_kptms_negatives_and_metals() {
        let tmt6 = parse_mq_composition("H(20) C(8) Cx(4) N O(2) Nx").unwrap();
        assert!((tmt6 - 229.1629321408).abs() < 1e-10);

        let tmtpro = parse_mq_composition("H(25) C(8) Cx(7) N Nx(2) O(3)").unwrap();
        assert!((tmtpro - 304.2071453).abs() < 1e-7);

        let lactyl = parse_mq_composition("H(4) C(3) O(2)").unwrap();
        assert!((lactyl - 72.0211293726).abs() < 1e-10);

        let ohib = parse_mq_composition("H(6) C(4) O(2)").unwrap();
        assert!((ohib - 86.0367794368).abs() < 1e-10);

        let crotonyl = parse_mq_composition("H(4) C(4) O").unwrap();
        assert!((crotonyl - 68.0262147505).abs() < 1e-10);

        let succinyl = parse_mq_composition("H(4) C(4) O(3)").unwrap();
        assert!((succinyl - 100.0160439947).abs() < 1e-10);

        let deamid = parse_mq_composition("H(-1) N(-1) O").unwrap();
        assert!((deamid - 0.9840155848).abs() < 1e-10);

        let pyro_q = parse_mq_composition("H(-3) N(-1)").unwrap();
        assert!((pyro_q + MASS_AMMONIA).abs() < 1e-12);

        let lys4 = parse_mq_composition("H(-4) Hx(4)").unwrap();
        assert!((lys4 - 4.0251069836).abs() < 1e-9);
        let o18 = parse_mq_composition("O(-1) Ox").unwrap();
        assert!((o18 - (17.9991610 - MASS_O)).abs() < 1e-12);
        assert!(parse_mq_composition("Na H(-1)").unwrap() > 21.9);
        assert!(parse_mq_composition("Fe(1) Zn Mg Ca Cu Cl Br F I Se B Si K").is_ok());

        assert_eq!(parse_mq_composition("   ").unwrap(), 0.0);

        assert!(parse_mq_composition("H(20").is_err());
        assert!(parse_mq_composition("H()").is_err());
        assert!(parse_mq_composition("H(abc)").is_err());
        assert!(parse_mq_composition("Unobtanium(2)").is_err());
        assert!(parse_mq_composition("(3)").is_err());
    }
}
