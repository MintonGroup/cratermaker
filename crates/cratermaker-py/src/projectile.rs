//! PyO3 bindings for projectile impact velocity and density catalogues.

use cratermaker_components::impact::{ASTEROID_VELOCITIES, COMET_VELOCITIES};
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
