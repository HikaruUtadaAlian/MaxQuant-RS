#![forbid(unsafe_code)]

//! Pure-Rust mass spectrometry I/O subsystem (`mzML`, `.mzML.gz`, Andromeda `.apl`,
//! Bruker `timsTOF .d`, and zero-disk-landing Thermo `.raw` streaming) for `MaxQuant-RS`.

pub mod apl;
pub mod bruker_tdf;
pub mod error;
pub mod mzml;
pub mod spectrum;
pub mod thermo_raw;

pub use apl::{
    apl_spectra_to_raw_run, read_apl_path, read_apl_reader, write_apl_path, write_apl_writer,
    AplSpectrum,
};
pub use bruker_tdf::read_bruker_tdf_dir;
pub use error::IoError;
pub use mzml::{read_mzml_path, read_mzml_reader};
pub use spectrum::{
    centroid_profile_peaks, detect_peaks_simple_mq, FragMethod, MassAnalyzer, MsLevel, MsScan,
    ProfilePeakDetection, RawRun,
};
pub use thermo_raw::{read_run_auto, read_thermo_raw_streaming};
