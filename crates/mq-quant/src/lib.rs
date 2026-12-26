#![forbid(unsafe_code)]

//! Isobaric reporter-ion quantification (`TMT6/10/11/16/18plex`, `iTRAQ4/8plex`) with
//! isotopic-impurity linear matrix correction, Label-Free 3D MS1 precursor mapping,
//! cross-run RT alignment (`Match-Between-Runs`), and `MaxLFQ` solver for `MaxQuant-RS`.

pub mod error;
pub mod lfq_mbr;
pub mod reporter;

pub use error::QuantError;
pub use lfq_mbr::{
    assign_psm_ms1_features, assign_psm_ms1_intensities, delayed_normalize_mbr_matrix,
    match_between_runs_matrix, solve_maxlfq_profile,
};
pub use reporter::{
    extract_and_correct_reporters, extract_raw_reporters, solve_isotopic_impurity_correction,
    ReporterQuant,
};
