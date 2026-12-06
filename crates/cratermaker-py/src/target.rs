//! PyO3 bindings for the solar system target body catalogue, derived metrics, and default routing.

use cratermaker_core::target::{
    TARGET_CATALOGUE, circumference as rust_circumference,
    default_production_model as rust_default_production_model,
    default_projectile_model as rust_default_projectile_model,
    escape_velocity as rust_escape_velocity,
    infer_body_name_from_radius as rust_infer_body_name_from_radius,
    infer_transition_scale_type as rust_infer_transition_scale_type,
    sphere_volume as rust_sphere_volume, surface_area as rust_surface_area,
    surface_gravity as rust_surface_gravity,
};
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Return the built-in solar system target body catalogue mapped by canonical body name.
#[pyfunction]
pub fn target_catalogue<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for entry in TARGET_CATALOGUE {
        let row = PyDict::new(py);
        row.set_item("radius", entry.radius)?;
        row.set_item("mass", entry.mass)?;
        row.set_item("material", entry.material)?;
        row.set_item(
            "transition_scale_type",
            entry.transition_scale_type.as_str(),
        )?;
        d.set_item(entry.name, row)?;
    }
    Ok(d)
}

/// Surface gravitational acceleration `G M / R²` (m/s²).
#[pyfunction]
pub fn surface_gravity(mass: f64, radius: f64) -> f64 {
    rust_surface_gravity(mass, radius)
}

/// Surface escape speed `sqrt(2 G M / R)` (m/s).
#[pyfunction]
pub fn escape_velocity(mass: f64, radius: f64) -> f64 {
    rust_escape_velocity(mass, radius)
}

/// Sphere surface area `4 π R²` (m²).
#[pyfunction]
pub fn surface_area(radius: f64) -> f64 {
    rust_surface_area(radius)
}

/// Sphere volume `(4/3) π R³` (m³).
#[pyfunction]
pub fn sphere_volume(radius: f64) -> f64 {
    rust_sphere_volume(radius)
}

/// Sphere great-circle circumference `2 π R` (m).
#[pyfunction]
pub fn circumference(radius: f64) -> f64 {
    rust_circumference(radius)
}

/// Infer default simple-to-complex transition scaling regime (`"silicate"` or `"ice"`) from material name.
#[pyfunction]
pub fn infer_transition_scale_type(material: &str) -> Option<&'static str> {
    rust_infer_transition_scale_type(material).map(|t| t.as_str())
}

/// Infer the closest solar system body name in [`TARGET_CATALOGUE`] from `radius_m` within relative tolerance `rel_tol`.
#[pyfunction]
pub fn infer_body_name_from_radius(radius_m: f64, rel_tol: f64) -> Option<&'static str> {
    rust_infer_body_name_from_radius(radius_m, rel_tol)
}

/// Default projectile population model (`"asteroids"` or `"comets"`) for a catalogued target body.
#[pyfunction]
pub fn default_projectile_model(target_name: &str) -> Option<&'static str> {
    rust_default_projectile_model(target_name)
}

/// Default `(production_model, version)` pair for a target body, or `None` for custom targets.
#[pyfunction]
#[pyo3(signature = (target_name, explicit_neukum=false, version=None))]
pub fn default_production_model(
    target_name: &str,
    explicit_neukum: bool,
    version: Option<&str>,
) -> Option<(&'static str, &'static str)> {
    rust_default_production_model(target_name, explicit_neukum, version)
}
