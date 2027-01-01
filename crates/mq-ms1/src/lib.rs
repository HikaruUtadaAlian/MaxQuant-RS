#![forbid(unsafe_code)]

//! Intra-file `rayon` parallel 3D MS1 feature detection, MS2 `SpectrumDeIsotoping`
//! (`float32` sulfur-shift parity + `TopX / 100 Da` peaklists), and 2D nonlinear
//! `(m/z, RT)` precursor mass recalibration for `MaxQuant-RS`.

pub mod deisotope;
pub mod error;
pub mod features3d;
mod hill_first;
pub mod recal;

pub use deisotope::{
    collect_fitting_masses, deisotope_ms2_excluding_reporters, deisotope_ms2_to_peaklist,
    find_first_fitting_mass, prepare_ms2_spectra_parallel, prepared_ms2_from_apl,
    sulphur_shift_tolerance, try_deisotope_ms2_to_peaklist, PreparedMs2Spectrum,
};
pub use error::Ms1Error;
pub use features3d::{
    detect_ms1_features_3d, detect_ms1_features_3d_with_centroid_half_width,
    detect_ms1_features_3d_with_full_params, detect_ms1_features_3d_with_intensity_mode,
    detect_ms1_features_3d_with_params, try_detect_ms1_features_3d, AutocorrFitfuncPpm, Ms1Feature,
    Ms1FeatureMap, MsmsPeakMatch, Peak3d, PrecursorCandidate, PrecursorCandidateWithId,
};
pub use recal::{adaptive_calibrated_ppm_cutoff, CalPoint, MassRecalibrator};
