//! PyO3 bindings for projectile impact velocity and density catalogues.

use crate::rng::PyRng;
use cratermaker_core::impact::{
    ASTEROID_VELOCITIES, COMET_VELOCITIES, impact_angle, impact_direction, impact_velocity,
    random_location,
};
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Built-in asteroidal mean impact velocities (m/s) keyed by target body name.
#[pyfunction]
pub fn asteroid_velocities<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (name, vel) in ASTEROID_VELOCITIES {
        d.set_item(name, vel)?;
    }
    Ok(d)
}

/// Built-in cometary and Kuiper Belt mean impact velocities (m/s) keyed by target body name.
#[pyfunction]
pub fn comet_velocities<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (name, vel) in COMET_VELOCITIES {
        d.set_item(name, vel)?;
    }
    Ok(d)
}

/// Sample missing `(velocity, angle, direction, (lon, lat))` kinematics for one projectile in a single FFI call,
/// preserving the exact draw sequence of `Projectile.new_projectile`.
#[pyfunction]
#[pyo3(signature = (rng, mean_velocity, escape_velocity, velocity=None, angle=None, direction=None, location=None))]
pub fn sample_projectile_kinematics(
    mut rng: PyRefMut<'_, PyRng>,
    mean_velocity: f64,
    escape_velocity: f64,
    velocity: Option<f64>,
    angle: Option<f64>,
    direction: Option<f64>,
    location: Option<(f64, f64)>,
) -> (f64, f64, f64, (f64, f64)) {
    let r = &mut rng.inner;
    let v = velocity.unwrap_or_else(|| impact_velocity(r, mean_velocity, escape_velocity));
    let a = angle.unwrap_or_else(|| impact_angle(r));
    let d = direction.unwrap_or_else(|| impact_direction(r));
    let loc = location.unwrap_or_else(|| random_location(r));
    (v, a, d, loc)
}
