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
    generate_theoretical_ions_with_diagnostics_into, resolve_entry_mod_state_annotated_into,
    resolve_entry_mod_state_into, FragmentGenConfig, ResolvedModState, TheoreticalIons,
};
pub use index_search::{
    rescore_hit_annotated_if_multi_diag, rescore_hit_annotated_top2_if_multi_diag,
    search_spectra_bruteforce, search_spectra_bruteforce_with_options,
    search_spectra_bruteforce_with_options_and_second, search_spectra_bruteforce_with_tols,
    search_spectra_indexed, search_spectra_indexed_with_options,
    search_spectra_indexed_with_options_and_second, search_spectra_indexed_with_tols,
    HitWithSecond, RawPsmHit,
};
pub use localize::{localize_entry_ptm_sites, LocalizationResult, SiteLocalization};
