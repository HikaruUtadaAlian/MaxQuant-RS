use mq_core::ScanNumber;

/// Typed error enum for `mq-ms1` deisotoping, 3D feature detection, and mass recalibration.
#[derive(Clone, Debug, PartialEq, thiserror::Error)]
pub enum Ms1Error {
    #[error(
        "mismatched peak array lengths in scan {scan:?}: {mzs_len} m/z values vs {intensities_len} intensities"
    )]
    PeakLengthMismatch {
        scan: ScanNumber,
        mzs_len: usize,
        intensities_len: usize,
    },

    #[error("invalid charge state {0} (must be >= 1)")]
    InvalidCharge(u8),

    #[error("invalid TopX window width {0} Da (must be finite and > 0.0)")]
    InvalidWindowWidth(f64),

    #[error("invalid tolerance parameter {0} (must be finite and > 0.0)")]
    InvalidTolerance(f64),

    #[error("missing or non-positive precursor m/z in MS2 scan {0:?}")]
    MissingPrecursorMz(ScanNumber),

    #[error("invalid calibration dataset: {0}")]
    InvalidCalibration(String),
}
