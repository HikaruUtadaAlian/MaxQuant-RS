#![forbid(unsafe_code)]

//! Target-decoy Posterior Error Probability (PAVA isotonic PEP), 1% PSM & Peptide FDR,
//! greedy Occam's-razor ProteinGroup assembly, and canonical `<Modification>Sites.txt`
//! site clustering & 1% Site FDR engine for `MaxQuant-RS`.

pub mod error;
pub mod fdr;
pub mod pep;
pub mod protein_groups;
pub mod sites;

pub use error::FdrError;
pub use fdr::{filter_psms_by_fdr, ValidatedPsm};
pub use pep::{compute_pep_and_qvalues, psm_discriminant_score, PsmCandidate};
pub use protein_groups::{assemble_razor_protein_groups, ProteinGroupRecord};
pub use sites::{build_modification_site_table, ModificationSiteRow};
