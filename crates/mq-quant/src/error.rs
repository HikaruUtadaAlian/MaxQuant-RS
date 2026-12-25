use thiserror::Error;

#[derive(Debug, Error)]
pub enum QuantError {
    #[error("singular isotopic impurity matrix at channel {0}")]
    SingularImpurityMatrix(usize),
}
