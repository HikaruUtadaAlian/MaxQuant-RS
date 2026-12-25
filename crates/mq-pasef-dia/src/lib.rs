#![forbid(unsafe_code)]

//! Extended LC-MS acquisition engines for `MaxQuant-RS`:
//! 4D-PASEF `1/K0` ion-mobility matching & alignment, SILAC heavy/light pair
//! ratio quantification, and library-based `MaxDIA` XIC extraction & cosine scoring.

pub mod dia;
pub mod error;
pub mod pasef;
pub mod silac;

pub use dia::{score_dia_library_entry, DiaIdentification, DiaLibraryEntry};
pub use error::PasefDiaError;
pub use pasef::{match_4d_feature_im, LinearImCalibrator};
pub use silac::{compute_silac_heavy_shift, pair_silac_features, SilacPairRatio};
