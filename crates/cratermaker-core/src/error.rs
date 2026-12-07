//! Domain error types for `cratermaker-core`.

use thiserror::Error;

/// Unified domain error returned by fallible operations in `cratermaker-core`.
#[derive(Clone, Debug, PartialEq, Eq, Error)]
pub enum CratermakerError {
    /// Invalid parameter value, domain violation, or malformed input argument.
    #[error("{0}")]
    InvalidInput(String),

    /// Slice, mesh, or array dimension mismatch.
    #[error("{0}")]
    DimensionMismatch(String),

    /// Out-of-bounds mesh face, node, edge, or table index.
    #[error("{0}")]
    IndexOutOfBounds(String),

    /// Requested key, variable, interval, or catalogue entry does not exist.
    #[error("{0}")]
    NotFound(String),

    /// Numerical solver failed to converge within iteration limits.
    #[error("{0}")]
    ConvergenceFailure(String),

    /// Filesystem, Zarr, Arrow, Parquet, ZIP, or JSON serialization/storage failure.
    #[error("{0}")]
    Storage(String),

    /// Internal invariant or corrupted data error.
    #[error("{0}")]
    DataCorruption(String),

    /// Operation was cooperatively cancelled by the caller.
    #[error("{0}")]
    Cancelled(String),
}

impl CratermakerError {
    /// Return `true` if this error represents cooperative cancellation.
    #[inline]
    pub fn is_cancelled(&self) -> bool {
        matches!(self, Self::Cancelled(_))
    }
}

/// Check an optional cooperative cancellation flag, returning [`CratermakerError::Cancelled`] when set.
#[inline]
pub fn check_cancelled(cancel: Option<&std::sync::atomic::AtomicBool>) -> Result<()> {
    if let Some(flag) = cancel
        && flag.load(std::sync::atomic::Ordering::Relaxed)
    {
        return Err(CratermakerError::Cancelled("Operation cancelled".into()));
    }
    Ok(())
}

/// Convenience result alias using [`CratermakerError`].
pub type Result<T> = std::result::Result<T, CratermakerError>;

impl From<std::io::Error> for CratermakerError {
    fn from(err: std::io::Error) -> Self {
        Self::Storage(err.to_string())
    }
}

impl From<serde_json::Error> for CratermakerError {
    fn from(err: serde_json::Error) -> Self {
        Self::Storage(err.to_string())
    }
}

impl From<zip::result::ZipError> for CratermakerError {
    fn from(err: zip::result::ZipError) -> Self {
        Self::Storage(err.to_string())
    }
}

impl From<base64::DecodeError> for CratermakerError {
    fn from(err: base64::DecodeError) -> Self {
        Self::DataCorruption(err.to_string())
    }
}

#[cfg(feature = "gdal")]
impl From<gdal::errors::GdalError> for CratermakerError {
    fn from(err: gdal::errors::GdalError) -> Self {
        Self::Storage(err.to_string())
    }
}
