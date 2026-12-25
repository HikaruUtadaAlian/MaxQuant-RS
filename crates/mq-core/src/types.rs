use std::num::NonZeroU8;

use serde::{Deserialize, Serialize};

/// Monoisotopic neutral mass in Daltons (Da).
#[derive(Copy, Clone, Debug, Default, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct NeutralMassDa(f64);

impl NeutralMassDa {
    #[inline]
    pub const fn new(val: f64) -> Self {
        Self(val)
    }

    #[inline]
    pub const fn value(self) -> f64 {
        self.0
    }
}

/// Mass-to-charge ratio (m/z).
#[derive(Copy, Clone, Debug, Default, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Mz(f64);

impl Mz {
    #[inline]
    pub const fn new(val: f64) -> Self {
        Self(val)
    }

    #[inline]
    pub const fn value(self) -> f64 {
        self.0
    }
}

/// Relative mass error or tolerance in parts-per-million (ppm).
#[derive(Copy, Clone, Debug, Default, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Ppm(f64);

impl Ppm {
    #[inline]
    pub const fn new(val: f64) -> Self {
        Self(val)
    }

    #[inline]
    pub const fn value(self) -> f64 {
        self.0
    }
}

/// Positive ion charge state (z >= 1).
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct Charge(NonZeroU8);

impl Charge {
    #[inline]
    pub const fn new(z: u8) -> Option<Self> {
        match NonZeroU8::new(z) {
            Some(nz) => Some(Self(nz)),
            None => None,
        }
    }

    #[inline]
    pub const fn get(self) -> u8 {
        self.0.get()
    }
}

/// 1-based MS scan identifier.
#[derive(
    Copy, Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct ScanNumber(pub u32);

/// 0-based index into `ProteinArena`.
#[derive(
    Copy, Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct ProteinId(pub u32);

/// 0-based index into unique peptide table.
#[derive(
    Copy, Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct PeptideId(pub u32);

/// 0-based index into `ModificationRegistry`.
#[derive(
    Copy, Clone, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize,
)]
pub struct ModId(pub u16);

/// Mass matching tolerance expressed either in ppm or absolute Daltons.
#[derive(Copy, Clone, Debug, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Tolerance {
    pub value: f64,
    pub in_ppm: bool,
}

impl Tolerance {
    #[inline]
    pub const fn ppm(value: f64) -> Self {
        Self {
            value,
            in_ppm: true,
        }
    }

    #[inline]
    pub const fn daltons(value: f64) -> Self {
        Self {
            value,
            in_ppm: false,
        }
    }

    #[inline]
    pub fn abs_da(&self, ref_mass: f64) -> f64 {
        if self.in_ppm {
            ref_mass * self.value * 1e-6
        } else {
            self.value
        }
    }

    #[inline]
    pub fn matches(&self, observed: f64, theoretical: f64) -> bool {
        (observed - theoretical).abs() <= self.abs_da(theoretical)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn newtypes_roundtrip_exact_values() {
        assert_eq!(
            NeutralMassDa::new(1234.5678).value().to_bits(),
            1234.5678_f64.to_bits()
        );
        assert_eq!(Mz::new(618.2912).value().to_bits(), 618.2912_f64.to_bits());
        assert_eq!(Ppm::new(4.5).value().to_bits(), 4.5_f64.to_bits());
    }

    #[test]
    fn charge_rejects_zero_and_accepts_positive() {
        assert_eq!(Charge::new(0), None);
        let z2 = Charge::new(2).expect("z=2 valid");
        assert_eq!(z2.get(), 2);
    }

    #[test]
    fn tolerance_computes_ppm_and_dalton_windows() {
        let ppm_tol = Tolerance::ppm(20.0);
        assert!((ppm_tol.abs_da(1000.0) - 0.02).abs() < 1e-15);
        assert!(ppm_tol.matches(1000.019, 1000.0));
        assert!(!ppm_tol.matches(1000.021, 1000.0));

        let da_tol = Tolerance::daltons(0.5);
        assert_eq!(da_tol.abs_da(2000.0), 0.5);
        assert!(da_tol.matches(1999.5, 2000.0));
        assert!(!da_tol.matches(1999.49, 2000.0));
    }
}
