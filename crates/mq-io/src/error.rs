use std::path::PathBuf;

/// Typed error enum for all `mq-io` readers, writers, and stream dispatchers.
#[derive(Debug, thiserror::Error)]
pub enum IoError {
    #[error("I/O error{}: {source}", path.as_ref().map(|p| format!(" ({})", p.display())).unwrap_or_default())]
    Io {
        path: Option<PathBuf>,
        #[source]
        source: std::io::Error,
    },

    #[error("XML parse error: {0}")]
    Xml(String),

    #[error("UTF-8 decode error: {0}")]
    Utf8(#[from] std::str::Utf8Error),

    #[error("base64 decode error: {0}")]
    Base64(#[from] base64::DecodeError),

    #[error("zlib decompression error: {0}")]
    Zlib(String),

    #[error("zstd decompression error: {0}")]
    Zstd(String),

    #[error("SQLite error{}: {source}", path.as_ref().map(|p| format!(" ({})", p.display())).unwrap_or_default())]
    Sqlite {
        path: Option<PathBuf>,
        #[source]
        source: rusqlite::Error,
    },

    #[error("invalid mzML: {0}")]
    InvalidMzMl(String),

    #[error("invalid Andromeda peaklist (.apl) at line {line}: {message}")]
    InvalidApl { line: usize, message: String },

    #[error("invalid Bruker TDF (.d): {0}")]
    InvalidBrukerTdf(String),

    #[error("ThermoRawFileParser not found: {0}")]
    ThermoParserNotFound(String),

    #[error("ThermoRawFileParser failed (exit {status:?}): {stderr}")]
    ThermoParserFailed { status: Option<i32>, stderr: String },

    #[error("unsupported MS run format: {}", .0.display())]
    UnsupportedFormat(PathBuf),
}

impl IoError {
    pub fn io_path(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        Self::Io {
            path: Some(path.into()),
            source,
        }
    }

    pub fn sqlite_path(path: impl Into<PathBuf>, source: rusqlite::Error) -> Self {
        Self::Sqlite {
            path: Some(path.into()),
            source,
        }
    }
}

impl From<std::io::Error> for IoError {
    fn from(source: std::io::Error) -> Self {
        Self::Io { path: None, source }
    }
}

impl From<quick_xml::Error> for IoError {
    fn from(err: quick_xml::Error) -> Self {
        Self::Xml(err.to_string())
    }
}

impl From<quick_xml::events::attributes::AttrError> for IoError {
    fn from(err: quick_xml::events::attributes::AttrError) -> Self {
        Self::Xml(err.to_string())
    }
}

impl From<rusqlite::Error> for IoError {
    fn from(source: rusqlite::Error) -> Self {
        Self::Sqlite { path: None, source }
    }
}
