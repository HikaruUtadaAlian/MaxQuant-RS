#![forbid(unsafe_code)]

//! Core physical constants, domain types, XML configuration parsers, FASTA arena,
//! and combinatorial PTM/TMT digestion index for `MaxQuant-RS`.

pub mod chem;
pub mod digest;
pub mod error;
pub mod fasta;
pub mod modifications;
pub mod mqpar;
pub mod types;

pub use digest::{
    DatabaseIndex, DigestAndModParams, Enzyme, ModPeptideEntry, ModPlacement, PeptideSpan,
    UniquePeptide,
};
pub use error::CoreError;
pub use fasta::{revert_protein_kr, ProteinArena, ProteinMeta};
pub use modifications::{ModPosition, ModificationDef, ModificationRegistry};
pub use mqpar::{
    FastaFileConfig, IsobaricLabelInfo, LcmsRunType, MqPar, MsmsAnalyzerParams, MsmsParamsSet,
    ParameterGroup,
};
pub use types::{
    Charge, ModId, Mz, NeutralMassDa, PeptideId, Ppm, ProteinId, ScanNumber, Tolerance,
};
