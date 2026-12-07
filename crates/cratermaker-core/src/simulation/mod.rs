//! Pure-Rust Cratermaker `Simulation` engine, YAML configuration state machine,
//! and spherical Cap/Polygon region tools.

pub mod config;
pub mod engine;
pub mod polygon;

pub use config::*;
pub use engine::*;
pub use polygon::*;
