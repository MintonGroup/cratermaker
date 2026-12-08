//! Core front-end-agnostic Rust implementations of Cratermaker's surface, morphology,
//! subsurface, scaling, counting, GIS, simulation, and storage components.

pub mod counting;
pub mod crater;
pub mod error;
pub mod fft;
#[cfg(feature = "gdal")]
pub mod gis;
pub mod impact;
pub mod math;
pub mod montecarlo;
pub mod morphology;
pub mod production;
pub mod quasimc;
pub mod rng;
pub mod rootfind;
pub mod scaling;
#[cfg(feature = "gdal")]
pub mod simulation;
pub mod spline;
pub(crate) mod storage_common;
pub mod subsurface;
pub mod surface;
pub mod target;

pub use error::{CratermakerError, Result, check_cancelled};
pub use storage_common::{DEFAULT_SHARD_SIZE, DEFAULT_ZSTD_LEVEL};

/// Result type for 1D float64 array computations.
pub type ArrayResult = Result<ndarray::Array1<f64>>;

/// Result type for 2D float64 array computations.
pub type ArrayResult2D = Result<ndarray::Array2<f64>>;

/// Small positive dimensionless tolerance (`10 * f64::EPSILON`) used across numerical kernels
/// to guard division-by-zero and near-degenerate geometric comparisons.
const VSMALL: f64 = 10.0 * f64::EPSILON;
