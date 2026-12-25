use thiserror::Error;

#[derive(Debug, Error)]
pub enum FdrError {
    #[error("invalid FDR threshold {0}: expected value in [0.0, 1.0]")]
    InvalidThreshold(f64),
}
