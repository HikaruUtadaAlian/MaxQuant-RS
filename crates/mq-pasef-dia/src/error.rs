use thiserror::Error;

#[derive(Debug, Error)]
pub enum PasefDiaError {
    #[error("empty DIA fragment library entry")]
    EmptyLibraryEntry,
}
