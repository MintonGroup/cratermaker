//! Core Python-agnostic Rust implementations of Cratermaker's surface, morphology,
//! subsurface, scaling, counting, and storage components.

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
pub(crate) mod storage_common;
pub mod subsurface;
pub mod surface;
pub mod target;

pub use error::{CratermakerError, Result};

/// Result type for 1D float64 array computations.
pub type ArrayResult = Result<ndarray::Array1<f64>>;

/// Result type for 2D float64 array computations.
pub type ArrayResult2D = Result<ndarray::Array2<f64>>;

const VSMALL: f64 = 10.0 * f64::EPSILON;
