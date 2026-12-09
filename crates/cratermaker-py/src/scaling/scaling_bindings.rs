//! PyO3 bindings for Holsapple transient-crater scaling, final-crater enlargement, and impact sampling.

use crate::convert::to_py_err;
use cratermaker_core::scaling::{MATERIAL_CATALOGUE, TransientScaling};
use pyo3::prelude::*;

/// Computes the transient crater diameter made by a projectile, using the Holsapple (1993) scaling law.
///
/// # Arguments
///
/// * `projectile_diameter` - The projectile diameter (m).
/// * `k1`, `mu`, `ybar` - The material scaling coefficient, exponent, and strength (Pa).
/// * `target_density`, `projectile_density` - Densities (kg/m³).
/// * `gravity` - Target surface gravity (m/s²).
/// * `vertical_velocity` - Vertical component of the impact velocity (m/s).
///
/// # Returns
///
/// * The transient crater diameter (m).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn projectile_to_transient(
    projectile_diameter: f64,
    k1: f64,
    mu: f64,
    ybar: f64,
    target_density: f64,
    projectile_density: f64,
    gravity: f64,
    vertical_velocity: f64,
) -> f64 {
    let s = TransientScaling {
        k1,
        mu,
        ybar,
        target_density,
        projectile_density,
        gravity,
        vertical_velocity,
    };
    cratermaker_core::scaling::projectile_to_transient(projectile_diameter, &s)
}

/// Computes the diameter of the projectile that makes a transient crater of the given diameter.
///
/// # Arguments
///
/// * `transient_diameter` - The transient crater diameter (m).
/// * `k1`, `mu`, `ybar` - The material scaling coefficient, exponent, and strength (Pa).
/// * `target_density`, `projectile_density` - Densities (kg/m³).
/// * `gravity` - Target surface gravity (m/s²).
/// * `vertical_velocity` - Vertical component of the impact velocity (m/s).
///
/// # Returns
///
/// * The projectile diameter (m).
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn transient_to_projectile(
    transient_diameter: f64,
    k1: f64,
    mu: f64,
    ybar: f64,
    target_density: f64,
    projectile_density: f64,
    gravity: f64,
    vertical_velocity: f64,
) -> PyResult<f64> {
    let s = TransientScaling {
        k1,
        mu,
        ybar,
        target_density,
        projectile_density,
        gravity,
        vertical_velocity,
    };
    cratermaker_core::scaling::transient_to_projectile(transient_diameter, &s).map_err(to_py_err)
}

/// Nominal simple-to-complex transition diameter (m) from target gravity (m/s²) and crustal regime (`"silicate"` or `"ice"`).
#[pyfunction]
pub fn transition_diameter_from_gravity(
    gravity: f64,
    transition_scale_type: &str,
) -> PyResult<f64> {
    let regime = cratermaker_core::target::TransitionScaleType::parse(transition_scale_type)
        .map_err(to_py_err)?;
    cratermaker_core::scaling::transition_diameter_from_gravity(gravity, regime).map_err(to_py_err)
}

/// Canonical material scaling catalogue `name -> (k1, mu, ybar, density)`.
#[pyfunction]
pub fn material_catalogue<'py>(py: Python<'py>) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let d = pyo3::types::PyDict::new(py);
    for (name, k1, mu, ybar, density) in MATERIAL_CATALOGUE {
        let entry = pyo3::types::PyDict::new(py);
        entry.set_item("K1", k1)?;
        entry.set_item("mu", mu)?;
        entry.set_item("Ybar", ybar)?;
        entry.set_item("density", density)?;
        d.set_item(name, entry)?;
    }
    Ok(d)
}

use crate::rng::PyRng;
use cratermaker_core::impact::{
    DEFAULT_NOMINAL_ANGLE, DEFAULT_NOMINAL_DIRECTION, Given, Impact, ImpactModel, SizeKind,
};
use cratermaker_core::scaling::{FinalScaling, MorphologyType, ScalingFactors};
use numpy::{IntoPyArray, PyReadonlyArray1};
use pyo3::types::PyDict;

/// Scaling factors as (transition_diameter, simple_enlargement_factor, complex_enlargement_factor, final_exp).
type Factors = (f64, f64, f64, f64);

fn to_factors(f: Factors) -> ScalingFactors {
    ScalingFactors {
        transition_diameter: f.0,
        simple_enlargement_factor: f.1,
        complex_enlargement_factor: f.2,
        final_exp: f.3,
    }
}

fn from_factors(f: &ScalingFactors) -> Factors {
    (
        f.transition_diameter,
        f.simple_enlargement_factor,
        f.complex_enlargement_factor,
        f.final_exp,
    )
}

fn morphology_type(name: &str) -> PyResult<MorphologyType> {
    MorphologyType::parse(name).map_err(to_py_err)
}

/// The relationship between transient and final craters and its scatter (see `cratermaker_core::scaling::FinalScaling`).
/// Scaling factors are passed as tuples (transition_diameter, simple_enlargement_factor, complex_enlargement_factor, final_exp).
#[pyclass(
    name = "FinalScaling",
    module = "cratermaker.bindings.scaling_bindings",
    frozen
)]
pub struct PyFinalScaling {
    pub inner: FinalScaling,
}

#[pymethods]
impl PyFinalScaling {
    #[new]
    #[pyo3(signature = (
        transition_nominal, simple_enlargement, complex_enlargement, final_exp, transition_log10_sigma=0.0,
        simple_enlargement_sigma=0.0, final_exp_sigma=0.0, multiring_transition=None
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        transition_nominal: f64,
        simple_enlargement: f64,
        complex_enlargement: f64,
        final_exp: f64,
        transition_log10_sigma: f64,
        simple_enlargement_sigma: f64,
        final_exp_sigma: f64,
        multiring_transition: Option<f64>,
    ) -> Self {
        Self {
            inner: FinalScaling {
                transition_nominal,
                transition_log10_sigma,
                simple_enlargement,
                simple_enlargement_sigma,
                complex_enlargement,
                final_exp,
                final_exp_sigma,
                multiring_transition,
            },
        }
    }

    /// The nominal scaling factors.
    fn nominal(&self) -> Factors {
        from_factors(&self.inner.nominal())
    }

    /// Scaling factors drawn from their distributions.
    fn draw(&self, mut rng: PyRefMut<'_, PyRng>) -> PyResult<Factors> {
        Ok(from_factors(
            &self.inner.draw(&mut rng.inner).map_err(to_py_err)?,
        ))
    }

    /// The morphology type of a crater of the given final diameter (m).
    fn morphology_type(
        &self,
        mut rng: PyRefMut<'_, PyRng>,
        diameter: f64,
        monte_carlo: bool,
    ) -> &'static str {
        self.inner
            .morphology_type(diameter, &mut rng.inner, monte_carlo)
            .as_str()
    }

    /// The final diameter (m) and morphology type of a crater of the given transient diameter (m).
    fn transient_to_final(
        &self,
        mut rng: PyRefMut<'_, PyRng>,
        factors: Factors,
        transient_diameter: f64,
        monte_carlo: bool,
    ) -> (f64, &'static str) {
        let (d, t) = self.inner.transient_to_final(
            &to_factors(factors),
            transient_diameter,
            &mut rng.inner,
            monte_carlo,
        );
        (d, t.as_str())
    }

    /// The transient diameter (m) of a crater of the given final diameter (m) and morphology type.
    #[staticmethod]
    fn final_to_transient(
        factors: Factors,
        diameter: f64,
        morphology_type_name: &str,
    ) -> PyResult<f64> {
        Ok(
            to_factors(factors)
                .final_to_transient(diameter, morphology_type(morphology_type_name)?),
        )
    }

    /// Construct the Cratermaker Monte Carlo final-crater scaling model from target gravity and crustal regime.
    #[staticmethod]
    #[pyo3(signature = (gravity, transition_scale_type, multiring_transition=None))]
    fn montecarlo(
        gravity: f64,
        transition_scale_type: &str,
        multiring_transition: Option<f64>,
    ) -> PyResult<Self> {
        let regime = cratermaker_core::target::TransitionScaleType::parse(transition_scale_type)
            .map_err(to_py_err)?;
        let inner =
            FinalScaling::montecarlo(gravity, regime, multiring_transition).map_err(to_py_err)?;
        Ok(Self { inner })
    }

    /// Construct the deterministic CTEM final-crater scaling model from target gravity and crustal regime.
    #[staticmethod]
    #[pyo3(signature = (gravity, transition_scale_type, multiring_transition=None))]
    fn ctem(
        gravity: f64,
        transition_scale_type: &str,
        multiring_transition: Option<f64>,
    ) -> PyResult<Self> {
        let regime = cratermaker_core::target::TransitionScaleType::parse(transition_scale_type)
            .map_err(to_py_err)?;
        let inner = FinalScaling::ctem(gravity, regime, multiring_transition).map_err(to_py_err)?;
        Ok(Self { inner })
    }

    /// Vectorized conversion from final crater diameters (m) to nominal projectile diameters (m).
    #[allow(clippy::too_many_arguments)]
    fn nominal_final_to_projectile<'py>(
        &self,
        py: Python<'py>,
        final_diameters: PyReadonlyArray1<'py, f64>,
        k1: f64,
        mu: f64,
        ybar: f64,
        target_density: f64,
        projectile_density: f64,
        gravity: f64,
        vertical_velocity: f64,
    ) -> PyResult<Bound<'py, numpy::PyArray1<f64>>> {
        let slice = final_diameters.as_slice()?;
        let ts = TransientScaling {
            k1,
            mu,
            ybar,
            target_density,
            projectile_density,
            gravity,
            vertical_velocity,
        };
        let inner = &self.inner;
        let out = py
            .detach(|| inner.nominal_final_to_projectile(slice, &ts))
            .map_err(to_py_err)?;
        Ok(out.into_pyarray(py))
    }

    /// Pure-math extreme crater or projectile diameter bound (`monte_carlo = false`).
    #[pyo3(signature = (
        limit_smallest, crater_diameter=None, projectile_diameter=None, min_crater_d=0.0, max_crater_d=f64::INFINITY,
        *, k1, mu, ybar, target_density, projectile_density, gravity, mean_velocity
    ))]
    #[allow(clippy::too_many_arguments)]
    fn diameter_limit(
        &self,
        limit_smallest: bool,
        crater_diameter: Option<f64>,
        projectile_diameter: Option<f64>,
        min_crater_d: f64,
        max_crater_d: f64,
        k1: f64,
        mu: f64,
        ybar: f64,
        target_density: f64,
        projectile_density: f64,
        gravity: f64,
        mean_velocity: f64,
    ) -> PyResult<f64> {
        self.inner
            .diameter_limit(
                limit_smallest,
                crater_diameter,
                projectile_diameter,
                min_crater_d,
                max_crater_d,
                k1,
                mu,
                ybar,
                target_density,
                projectile_density,
                gravity,
                mean_velocity,
            )
            .map_err(to_py_err)
    }
}

/// The projectiles, target and scaling relationships of a crater population (see `cratermaker_core::impact`).
#[pyclass(
    name = "ImpactModel",
    module = "cratermaker.bindings.scaling_bindings",
    frozen
)]
pub struct PyImpactModel {
    pub inner: ImpactModel,
}

fn impact_dict<'py>(py: Python<'py>, i: &Impact) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("diameter", i.diameter)?;
    d.set_item("transient_diameter", i.transient_diameter)?;
    d.set_item("projectile_diameter", i.projectile_diameter)?;
    d.set_item("projectile_mass", i.projectile_mass)?;
    d.set_item("projectile_velocity", i.velocity)?;
    d.set_item("projectile_angle", i.angle)?;
    d.set_item("projectile_direction", i.direction)?;
    d.set_item("morphology_type", i.morphology_type.as_str())?;
    d.set_item("factors", from_factors(&i.factors))?;
    Ok(d)
}

/// A dict of the columns of many impacts: arrays of their sizes, mass, velocity, angle and direction, and a list of their
/// morphology types.
pub fn impact_columns<'py>(py: Python<'py>, impacts: &[Impact]) -> PyResult<Bound<'py, PyDict>> {
    let column =
        |f: fn(&Impact) -> f64| impacts.iter().map(f).collect::<Vec<f64>>().into_pyarray(py);
    let d = PyDict::new(py);
    d.set_item("diameter", column(|i| i.diameter))?;
    d.set_item("transient_diameter", column(|i| i.transient_diameter))?;
    d.set_item("projectile_diameter", column(|i| i.projectile_diameter))?;
    d.set_item("projectile_mass", column(|i| i.projectile_mass))?;
    d.set_item("projectile_velocity", column(|i| i.velocity))?;
    d.set_item("projectile_angle", column(|i| i.angle))?;
    d.set_item("projectile_direction", column(|i| i.direction))?;
    d.set_item(
        "morphology_type",
        impacts
            .iter()
            .map(|i| i.morphology_type.as_str())
            .collect::<Vec<_>>(),
    )?;
    Ok(d)
}

#[pymethods]
impl PyImpactModel {
    /// Construct an [`ImpactModel`] coupling projectile properties, target strength/gravity, and final scaling.
    #[new]
    #[pyo3(signature = (
        final_scaling, k1, mu, ybar, target_density, gravity, escape_velocity, projectile_density, mean_velocity, monte_carlo,
        nominal_angle=DEFAULT_NOMINAL_ANGLE, nominal_direction=DEFAULT_NOMINAL_DIRECTION
    ))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        final_scaling: &PyFinalScaling,
        k1: f64,
        mu: f64,
        ybar: f64,
        target_density: f64,
        gravity: f64,
        escape_velocity: f64,
        projectile_density: f64,
        mean_velocity: f64,
        monte_carlo: bool,
        nominal_angle: f64,
        nominal_direction: f64,
    ) -> Self {
        Self {
            inner: ImpactModel {
                k1,
                mu,
                ybar,
                target_density,
                gravity,
                escape_velocity,
                projectile_density,
                mean_velocity,
                final_scaling: final_scaling.inner,
                monte_carlo,
                nominal_angle,
                nominal_direction,
            },
        }
    }

    /// Impacts of the given sizes (m), where `kind` is "diameter", "transient_diameter" or "projectile_diameter". Returns a
    /// dict of arrays (diameter, transient_diameter, projectile_diameter, projectile_mass, projectile_velocity,
    /// projectile_angle, projectile_direction) and a list of the morphology types (morphology_type).
    fn sample<'py>(
        &self,
        py: Python<'py>,
        mut rng: PyRefMut<'py, PyRng>,
        kind: &str,
        sizes: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let kind = SizeKind::parse(kind).map_err(to_py_err)?;
        let size_slice = sizes.as_slice()?;
        let inner = &self.inner;
        let rng_inner = &mut rng.inner;
        let impacts = py
            .detach(|| inner.sample_many(rng_inner, kind, size_slice))
            .map_err(to_py_err)?;
        impact_columns(py, &impacts)
    }

    /// One impact of the given size (m) and kind, with any of its velocity, angle, direction and morphology type given.
    /// Returns a dict of its values (as `sample`, plus its scaling factors).
    #[pyo3(signature = (rng, kind, size, velocity=None, angle=None, direction=None, morphology_type=None))]
    #[allow(clippy::too_many_arguments)]
    fn sample_one<'py>(
        &self,
        py: Python<'py>,
        mut rng: PyRefMut<'py, PyRng>,
        kind: &str,
        size: f64,
        velocity: Option<f64>,
        angle: Option<f64>,
        direction: Option<f64>,
        morphology_type: Option<&str>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let kind = SizeKind::parse(kind).map_err(to_py_err)?;
        let given = Given {
            velocity,
            angle,
            direction,
            morphology_type: morphology_type
                .map(MorphologyType::parse)
                .transpose()
                .map_err(to_py_err)?,
        };
        let impact = self
            .inner
            .sample(&mut rng.inner, kind, size, &given)
            .map_err(to_py_err)?;
        impact_dict(py, &impact)
    }

    /// Pure-math extreme crater or projectile diameter bound (`monte_carlo = false`) without RNG draws or state mutation.
    #[pyo3(signature = (limit_smallest, crater_diameter=None, projectile_diameter=None, min_crater_d=0.0, max_crater_d=f64::INFINITY))]
    fn diameter_limit(
        &self,
        limit_smallest: bool,
        crater_diameter: Option<f64>,
        projectile_diameter: Option<f64>,
        min_crater_d: f64,
        max_crater_d: f64,
    ) -> PyResult<f64> {
        self.inner
            .diameter_limit(
                limit_smallest,
                crater_diameter,
                projectile_diameter,
                min_crater_d,
                max_crater_d,
            )
            .map_err(to_py_err)
    }
}
