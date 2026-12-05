//! Core Python-agnostic Rust implementations of Cratermaker's surface, morphology,
//! subsurface, scaling, counting, and storage components.

pub mod counting;
pub mod crater;
pub mod fft;
pub mod impact;
pub mod montecarlo;
pub mod morphology;
pub mod production;
pub mod rng;
pub mod rootfind;
pub mod scaling;
pub mod subsurface;
pub mod surface;

/// Result type for 1D float64 array computations.
pub type ArrayResult = Result<ndarray::Array1<f64>, String>;

/// Result type for 2D float64 array computations.
pub type ArrayResult2D = Result<ndarray::Array2<f64>, String>;

const VSMALL: f64 = 10.0 * f64::EPSILON;
