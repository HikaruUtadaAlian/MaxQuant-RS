use std::path::PathBuf;

/// Typed error enum for all `mq-core` operations.
#[derive(Debug, thiserror::Error)]
pub enum CoreError {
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

    #[error("invalid chemical composition '{composition}': {reason}")]
    InvalidComposition { composition: String, reason: String },

    #[error("unknown chemical element '{0}'")]
    UnknownElement(String),

    #[error("invalid mqpar.xml: {0}")]
    InvalidMqPar(String),

    #[error("invalid FASTA input: {0}")]
    InvalidFasta(String),

    #[error("unknown modification '{0}'")]
    UnknownModification(String),

    #[error("unknown enzyme '{0}'")]
    UnknownEnzyme(String),

    #[error("invalid regular expression: {0}")]
    Regex(#[from] regex::Error),
}

impl From<std::io::Error> for CoreError {
    fn from(source: std::io::Error) -> Self {
        Self::Io { path: None, source }
    }
}

impl From<quick_xml::Error> for CoreError {
    fn from(err: quick_xml::Error) -> Self {
        Self::Xml(err.to_string())
    }
}

impl From<quick_xml::events::attributes::AttrError> for CoreError {
    fn from(err: quick_xml::events::attributes::AttrError) -> Self {
        Self::Xml(err.to_string())
    }
}
