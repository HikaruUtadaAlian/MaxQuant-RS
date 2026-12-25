use thiserror::Error;

#[derive(Debug, Error)]
pub enum AndromedaError {
    #[error("invalid precursor tolerance: {0}")]
    InvalidTolerance(f64),
    #[error("peptide sequence is empty")]
    EmptySequence,
    #[error("residue delta slice length {got} does not match sequence length {expected}")]
    DeltaLengthMismatch { expected: usize, got: usize },
}
