#![forbid(unsafe_code)]

//! Pure-Rust Andromeda binomial scoring engine, theoretical fragment generator,
//! precursor-slabbed lossless fragment inverted index, and PTM site-localization
//! probability solver for `MaxQuant-RS`.

pub mod binomial;
pub mod error;
pub mod fragments;
pub mod index_search;
pub mod localize;

pub use binomial::{
    andromeda_score_func, cached_andromeda_score, closest_index_m, gammln, get_min_topx, ln_prob,
    score_ions_against_spectrum,
};
pub use error::AndromedaError;
pub use fragments::{
    generate_theoretical_ions, generate_theoretical_ions_into,
    generate_theoretical_ions_with_diagnostics_into, resolve_entry_mod_state_into,
    FragmentGenConfig, ResolvedModState, TheoreticalIons,
};
pub use index_search::{search_spectra_bruteforce, search_spectra_indexed, RawPsmHit};
pub use localize::{localize_entry_ptm_sites, LocalizationResult, SiteLocalization};
