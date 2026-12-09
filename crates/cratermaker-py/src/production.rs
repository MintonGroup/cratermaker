//! Python bindings for the production functions (`cratermaker_core::production`).

use crate::convert::to_py_err;
use crate::rng::PyRng;
use cratermaker_core::CratermakerError;
use cratermaker_core::production::{self as prod, ProductionModel, ZahnleCase};
use cratermaker_core::quasimc::{
    ProtectedZone, QuasiMcRecord, RawQuasiMcAnchor, protected_zone_mask as protected_zone_mask_rs,
    quasimc_merge_order as quasimc_merge_order_rs,
    solve_quasimc_times_model as solve_quasimc_times_model_rs, solve_quasimc_times_with,
};
use cratermaker_core::rootfind::{
    BRENTQ_MAXITER, BRENTQ_RTOL, BRENTQ_XTOL, BrentqResult, brentq as brentq_rs,
};
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Diameter and time arrays.
type Population<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

/// A crater or projectile production function computed in Rust.
///
/// Make one with a model constructor (`neukum`, `robbins`, `power_law`, `zahnle`, `kuiper_belt`). Diameters are in m,
/// times in My before present, and numbers per m².
#[pyclass(
    name = "ProductionModel",
    module = "cratermaker.bindings.production_bindings",
    frozen
)]
pub struct PyProductionModel {
    pub inner: ProductionModel,
}

#[pymethods]
impl PyProductionModel {
    /// The Neukum production function: version "Moon", "Mars" or "Projectile", optionally scaled by `flux_multiplier`.
    #[staticmethod]
    #[pyo3(signature = (version, flux_multiplier=1.0))]
    fn neukum(version: &str, flux_multiplier: f64) -> PyResult<Self> {
        Ok(Self {
            inner: ProductionModel::neukum_with_flux(version, flux_multiplier)
                .map_err(to_py_err)?,
        })
    }

    /// The Robbins (2014) lunar chronology with the lunar Neukum size distribution: fit "quadratic" or "linear".
    #[staticmethod]
    fn robbins(fit: &str) -> PyResult<Self> {
        Ok(Self {
            inner: ProductionModel::robbins(fit).map_err(to_py_err)?,
        })
    }

    /// A power law N(>D) = n1_coef * D**slope per m² per My, with a constant impact rate.
    #[staticmethod]
    #[pyo3(signature = (n1_coef, slope, projectile=false))]
    fn power_law(n1_coef: f64, slope: f64, projectile: bool) -> PyResult<Self> {
        Ok(Self {
            inner: ProductionModel::power_law(n1_coef, slope, projectile).map_err(to_py_err)?,
        })
    }

    /// The Zahnle et al. (2003) ecliptic comets on an outer Solar System body of radius `target_radius` (m).
    #[staticmethod]
    fn zahnle(
        version: &str,
        case: &str,
        decay: bool,
        nj_15: f64,
        target_radius: f64,
    ) -> PyResult<Self> {
        let case = ZahnleCase::parse(case).map_err(to_py_err)?;
        Ok(Self {
            inner: ProductionModel::zahnle(version, case, decay, nj_15, target_radius)
                .map_err(to_py_err)?,
        })
    }

    /// The Kuiper Belt projectiles on "Pluto", "Charon" or "Arrokoth".
    #[staticmethod]
    fn kuiper_belt(version: &str, decay: bool) -> PyResult<Self> {
        Ok(Self {
            inner: ProductionModel::kuiper_belt(version, decay).map_err(to_py_err)?,
        })
    }

    /// "crater" or "projectile".
    #[getter]
    fn generator_type(&self) -> &'static str {
        self.inner.generator_type()
    }

    /// The (lower, upper) ages (My) over which the chronology is valid, or None.
    #[getter]
    fn valid_time(&self) -> (Option<f64>, Option<f64>) {
        self.inner.valid_time()
    }

    /// The model's parameters in SI units, as a dict.
    #[getter]
    fn parameters<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let p = self.inner.parameters_si();
        let d = PyDict::new(py);
        d.set_item("model", p.model)?;
        if let Some(v) = p.sfd_coef {
            d.set_item("sfd_coef", v)?;
        }
        if let Some(v) = p.sfd_range_m {
            d.set_item("sfd_range", v)?;
        }
        if let Some(v) = p.cexp {
            d.set_item("Cexp", v)?;
        }
        if let Some(v) = p.clin {
            d.set_item("Clin", v)?;
        }
        if let Some(v) = p.cquad {
            d.set_item("Cquad", v)?;
        }
        if let Some(v) = p.tau {
            d.set_item("tau", v)?;
        }
        if let Some(v) = p.flux_multiplier {
            d.set_item("flux_multiplier", v)?;
        }
        if let Some(v) = p.projectile {
            d.set_item("projectile", v)?;
        }
        if let Some(v) = p.n1_coef {
            d.set_item("N1_coef", v)?;
        }
        if let Some(v) = p.slope {
            d.set_item("slope", v)?;
        }
        if let Some(v) = p.decay {
            d.set_item("decay", v)?;
        }
        if let Some(v) = p.nj_15 {
            d.set_item("nj_15", v)?;
        }
        if let Some(v) = p.p_ec {
            d.set_item("p_ec", v)?;
        }
        if let Some(v) = p.target_radius_m {
            d.set_item("target_radius", v)?;
        }
        if let Some(v) = p.elbow_flux {
            d.set_item("elbow_flux", v)?;
        }
        Ok(d)
    }

    /// Scalar fast-path for [`Self::csfd`] avoiding NumPy array marshaling.
    fn csfd_scalar(&self, diameter: f64) -> f64 {
        self.inner.csfd(diameter)
    }

    /// Scalar fast-path for [`Self::chronology`] avoiding NumPy array marshaling.
    fn chronology_scalar(&self, time_start: f64, time_end: f64) -> f64 {
        self.inner.chronology(time_start, time_end)
    }

    /// Scalar fast-path for `csfd(diameter) * chronology(time_start, time_end)`.
    fn function_scalar(&self, diameter: f64, time_start: f64, time_end: f64) -> f64 {
        self.inner.function(diameter, time_start, time_end)
    }

    /// Scalar differential density `-dN(>D)/d(ln D)` (`m^-2`) over 1 My.
    fn csfd_dn_dln_d_scalar(&self, diameter: f64) -> f64 {
        self.inner.csfd_dn_dln_d(diameter)
    }

    /// Vector differential density `-dN(>D)/d(ln D)` (`m^-2`) over 1 My.
    fn csfd_dn_dln_d<'py>(
        &self,
        py: Python<'py>,
        diameter: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let d = diameter.as_slice()?;
        let inner = &self.inner;
        let out = py.detach(|| inner.csfd_dn_dln_d_slice(d));
        Ok(out.into_pyarray(py))
    }

    /// Scalar differential density `-dN(>D)/d(ln D)` (`m^-2`) between `time_start` and `time_end` (My).
    fn dn_dln_d_scalar(&self, diameter: f64, time_start: f64, time_end: f64) -> f64 {
        self.inner.dn_dln_d(diameter, time_start, time_end)
    }

    /// Scalar fast-path for [`Self::age_from_d_n`].
    fn age_from_d_n_scalar(&self, diameter: f64, cumulative_number_density: f64) -> PyResult<f64> {
        self.inner
            .age_from_d_n(diameter, cumulative_number_density)
            .map_err(to_py_err)
    }

    /// Scalar fast-path for [`Self::d_from_n_age`].
    fn d_from_n_age_scalar(
        &self,
        cumulative_number_density: f64,
        time_start: f64,
        time_end: f64,
    ) -> PyResult<f64> {
        self.inner
            .d_from_n_age(cumulative_number_density, time_start, time_end)
            .map_err(to_py_err)
    }

    /// The cumulative number larger than each diameter (m) per m² formed in the last 1 My.
    fn csfd<'py>(
        &self,
        py: Python<'py>,
        diameter: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let d = diameter.as_slice()?;
        let inner = &self.inner;
        let out = py.detach(|| inner.csfd_slice(d));
        Ok(out.into_pyarray(py))
    }

    /// The number formed between each pair of times (My), relative to the number formed in the last 1 My.
    fn chronology<'py>(
        &self,
        py: Python<'py>,
        time_start: PyReadonlyArray1<'py, f64>,
        time_end: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let (t0, t1) = (time_start.as_slice()?, time_end.as_slice()?);
        let inner = &self.inner;
        let out = py
            .detach(|| inner.chronology_slice(t0, t1))
            .map_err(to_py_err)?;
        Ok(out.into_pyarray(py))
    }

    /// The ages (My) at which surfaces have the given cumulative number densities (per m²) larger than the diameters (m).
    fn age_from_d_n<'py>(
        &self,
        py: Python<'py>,
        diameter: PyReadonlyArray1<'py, f64>,
        cumulative_number_density: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let (d, n) = (diameter.as_slice()?, cumulative_number_density.as_slice()?);
        let inner = &self.inner;
        let ages = py
            .detach(|| inner.age_from_d_n_slice(d, n))
            .map_err(to_py_err)?;
        Ok(ages.into_pyarray(py))
    }

    /// The diameters (m) larger than which the given cumulative number densities (per m²) form between the two times (My).
    fn d_from_n_age<'py>(
        &self,
        py: Python<'py>,
        cumulative_number_density: PyReadonlyArray1<'py, f64>,
        time_start: &Bound<'py, PyAny>,
        time_end: &Bound<'py, PyAny>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let n = cumulative_number_density.as_slice()?;
        let ts = extract_scalar_or_vec(time_start, n.len(), "time_start")?;
        let te = extract_scalar_or_vec(time_end, n.len(), "time_end")?;
        let inner = &self.inner;
        let d = py
            .detach(|| inner.d_from_n_age_slice(n, &ts, &te))
            .map_err(to_py_err)?;
        Ok(d.into_pyarray(py))
    }

    /// Formation times between `time_end` and `time_start` (My) of craters of the given diameters (m), in their order.
    fn sample_times<'py>(
        &self,
        py: Python<'py>,
        mut rng: PyRefMut<'py, PyRng>,
        time_start: f64,
        time_end: f64,
        diameters: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let diams = diameters.as_slice()?;
        let inner = &self.inner;
        let rng_inner = &mut rng.inner;
        let t = py
            .detach(|| inner.sample_times(rng_inner, time_start, time_end, diams))
            .map_err(to_py_err)?;
        Ok(t.into_pyarray(py))
    }

    /// A random population formed on `area` m² between the two times (My) with diameters (m) in `diameter_range`.
    /// Returns (diameters, times), from oldest to youngest.
    fn sample<'py>(
        &self,
        py: Python<'py>,
        mut rng: PyRefMut<'py, PyRng>,
        time_start: f64,
        time_end: f64,
        diameter_range: (f64, f64),
        area: f64,
    ) -> PyResult<Population<'py>> {
        let inner = &self.inner;
        let rng_inner = &mut rng.inner;
        let (d, t) = py
            .detach(|| inner.sample(rng_inner, time_start, time_end, diameter_range, area))
            .map_err(to_py_err)?;
        Ok((d.into_pyarray(py), t.into_pyarray(py)))
    }

    fn __repr__(&self) -> String {
        format!("{:?}", self.inner)
    }
}

fn extract_scalar_or_vec(obj: &Bound<'_, PyAny>, n: usize, name: &str) -> PyResult<Vec<f64>> {
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, f64>>() {
        let s = arr.as_slice()?;
        if s.len() == n {
            return Ok(s.to_vec());
        } else if s.len() == 1 {
            return Ok(vec![s[0]; n]);
        }
        return Err(PyValueError::new_err(format!(
            "{name} length {} does not match {n}",
            s.len()
        )));
    }
    let val: f64 = obj.extract()?;
    Ok(vec![val; n])
}

/// The Neukum production polynomial coefficients by version.
#[pyfunction]
pub fn neukum_sfd_tables<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("Moon", prod::NEUKUM_MOON.to_vec())?;
    d.set_item("Mars", prod::NEUKUM_MARS.to_vec())?;
    d.set_item("Projectile", prod::NEUKUM_PROJECTILE.to_vec())?;
    Ok(d)
}

/// The (alpha, beta, gamma, delta) coefficients of the Robbins (2014) chronology fits.
#[pyfunction]
pub fn robbins_fits<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (k, v) in prod::ROBBINS_FITS {
        d.set_item(k, (v[0], v[1], v[2], v[3]))?;
    }
    Ok(d)
}

/// The ecliptic-comet impact probabilities relative to Jupiter (Zahnle et al., 2003, Table 1), by body.
#[pyfunction]
pub fn zahnle_pec<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (k, v) in prod::ZAHNLE_PEC {
        d.set_item(k, v)?;
    }
    Ok(d)
}

/// The cumulative flux of Kuiper Belt projectiles of 2 km and larger per m² per My, by body.
#[pyfunction]
pub fn kuiper_belt_elbow_fluxes<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (k, v) in prod::kuiper_belt_elbow_fluxes() {
        d.set_item(k, v)?;
    }
    Ok(d)
}

/// Projectile impact flux ratios relative to the Moon for inner Solar System bodies (Le Feuvre & Wieczorek, 2011;
/// Marchi et al., 2012; O'Brien et al., 2014; Marchi et al., 2016).
#[pyfunction]
pub fn neukum_projectile_flux_ratios<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (k, v) in prod::NEUKUM_PROJECTILE_FLUX_RATIO {
        d.set_item(k, v)?;
    }
    Ok(d)
}

#[derive(FromPyObject)]
#[pyo3(from_item_all)]
pub struct PyProtectedZone {
    location: (f64, f64),
    radius: f64,
    #[pyo3(default)]
    max_diameter: f64,
    #[pyo3(default)]
    standoff_radii: f64,
    #[pyo3(default)]
    time_start: Option<f64>,
    #[pyo3(default)]
    time_end: Option<f64>,
}

impl From<PyProtectedZone> for ProtectedZone {
    fn from(z: PyProtectedZone) -> Self {
        Self {
            lon_deg: z.location.0,
            lat_deg: z.location.1,
            radius: z.radius,
            max_diameter: z.max_diameter,
            standoff_radii: z.standoff_radii,
            time_start: z.time_start,
            time_end: z.time_end,
        }
    }
}

/// Evaluate the spherical Haversine exclusion mask across all `protected_zones` in Rust.
#[pyfunction]
#[pyo3(signature = (diameters, lons_deg, lats_deg, times, protected_zones, body_radius))]
pub fn protected_zone_mask<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    lons_deg: PyReadonlyArray1<'py, f64>,
    lats_deg: PyReadonlyArray1<'py, f64>,
    times: Option<PyReadonlyArray1<'py, f64>>,
    protected_zones: Vec<PyProtectedZone>,
    body_radius: f64,
) -> PyResult<Bound<'py, PyArray1<bool>>> {
    let zones: Vec<ProtectedZone> = protected_zones.into_iter().map(Into::into).collect();
    let (d, lons, lats) = (
        diameters.as_slice()?,
        lons_deg.as_slice()?,
        lats_deg.as_slice()?,
    );
    let t_slice = times.as_ref().map(|a| a.as_slice()).transpose()?;
    let mask = py
        .detach(|| protected_zone_mask_rs(d, lons, lats, t_slice, &zones, body_radius))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_vec(py, mask))
}

/// Compute 1-for-1 diameter merge and age-descending sort indices `(is_qmc, index)` in Rust.
#[pyfunction]
pub fn quasimc_merge_order<'py>(
    py: Python<'py>,
    rng_diameters: PyReadonlyArray1<'py, f64>,
    rng_times: PyReadonlyArray1<'py, f64>,
    qmc_diameters: PyReadonlyArray1<'py, f64>,
    qmc_times: PyReadonlyArray1<'py, f64>,
    qmc_in_zone: PyReadonlyArray1<'py, bool>,
) -> PyResult<Vec<(bool, usize)>> {
    let (rd, rt, qd, qt, qz) = (
        rng_diameters.as_slice()?,
        rng_times.as_slice()?,
        qmc_diameters.as_slice()?,
        qmc_times.as_slice()?,
        qmc_in_zone.as_slice()?,
    );
    py.detach(|| quasimc_merge_order_rs(rd, rt, qd, qt, qz))
        .map_err(to_py_err)
}

/// QuasiMC anchor discriminant for an unanchored crater.
pub const QMC_ANCHOR_UNANCHORED: u8 = 0;
/// QuasiMC anchor discriminant for an `N(D)` cumulative-density anchor.
pub const QMC_ANCHOR_ND: u8 = 1;
/// QuasiMC anchor discriminant for an `N(1)` cumulative-density anchor.
pub const QMC_ANCHOR_N1: u8 = 2;
/// QuasiMC anchor discriminant for a direct emplacement-age (My) anchor.
pub const QMC_ANCHOR_TIME: u8 = 3;

fn parse_qmc_records(
    sequences: &[Option<i64>],
    anchor_kinds: &[u8],
    a0: &[f64],
    a1: &[f64],
    a2: &[f64],
) -> PyResult<Vec<QuasiMcRecord>> {
    let n = sequences.len();
    if [anchor_kinds.len(), a0.len(), a1.len(), a2.len()]
        .iter()
        .any(|&l| l != n)
    {
        return Err(PyValueError::new_err(
            "QuasiMC record arrays must all have the same length",
        ));
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let anchor = match anchor_kinds[i] {
            QMC_ANCHOR_UNANCHORED => RawQuasiMcAnchor::Unanchored,
            QMC_ANCHOR_ND => RawQuasiMcAnchor::Nd {
                prod_diam_m: a0[i],
                nmean_si: a1[i],
                nsig_si: a2[i],
            },
            QMC_ANCHOR_N1 => RawQuasiMcAnchor::N1 {
                n1_mean: a0[i],
                n1_sig: a1[i],
            },
            QMC_ANCHOR_TIME => RawQuasiMcAnchor::Time {
                tmean: a0[i],
                tsig: a1[i],
            },
            other => {
                return Err(PyValueError::new_err(format!(
                    "Invalid QuasiMC anchor kind {other}"
                )));
            }
        };
        out.push(QuasiMcRecord {
            sequence: sequences[i],
            anchor,
        });
    }
    Ok(out)
}

fn qmc_err_to_py(err: CratermakerError) -> PyErr {
    match err {
        CratermakerError::ConvergenceFailure(msg) => PyRuntimeError::new_err(msg),
        other => to_py_err(other),
    }
}

/// Solve Quasi-Monte Carlo crater emplacement ages (My) directly against a Rust `ProductionModel`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn solve_quasimc_times_model<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    model: &PyProductionModel,
    sequences: Vec<Option<i64>>,
    anchor_kinds: PyReadonlyArray1<'py, u8>,
    a0: PyReadonlyArray1<'py, f64>,
    a1: PyReadonlyArray1<'py, f64>,
    a2: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let records = parse_qmc_records(
        &sequences,
        anchor_kinds.as_slice()?,
        a0.as_slice()?,
        a1.as_slice()?,
        a2.as_slice()?,
    )?;
    let rng_inner = &mut rng.inner;
    let model_inner = &model.inner;
    let times = py
        .detach(|| solve_quasimc_times_model_rs(rng_inner, model_inner, &records))
        .map_err(qmc_err_to_py)?;
    Ok(PyArray1::from_vec(py, times))
}

/// Solve Quasi-Monte Carlo crater emplacement ages (My) using custom Python `n1_from_age` and `age_from_n1` callbacks.
#[pyfunction]
#[pyo3(signature = (rng, sequences, anchor_kinds, a0, a1, a2, valid_time_max, n1_from_age, age_from_n1))]
#[allow(clippy::too_many_arguments)]
pub fn solve_quasimc_times_custom<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    sequences: Vec<Option<i64>>,
    anchor_kinds: PyReadonlyArray1<'py, u8>,
    a0: PyReadonlyArray1<'py, f64>,
    a1: PyReadonlyArray1<'py, f64>,
    a2: PyReadonlyArray1<'py, f64>,
    valid_time_max: Option<f64>,
    n1_from_age: &Bound<'py, PyAny>,
    age_from_n1: &Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let records = parse_qmc_records(
        &sequences,
        anchor_kinds.as_slice()?,
        a0.as_slice()?,
        a1.as_slice()?,
        a2.as_slice()?,
    )?;
    let mut py_err_n1: Option<PyErr> = None;
    let mut py_err_age: Option<PyErr> = None;
    let mut n1_cb = |t: f64| -> cratermaker_core::Result<f64> {
        match n1_from_age.call1((t,)).and_then(|v| v.extract::<f64>()) {
            Ok(val) => Ok(val),
            Err(e) => {
                py_err_n1 = Some(e);
                Err(CratermakerError::InvalidInput(
                    "Python n1_from_age callback failed".into(),
                ))
            }
        }
    };
    let mut age_cb = |n: f64| -> cratermaker_core::Result<f64> {
        match age_from_n1.call1((n,)).and_then(|v| v.extract::<f64>()) {
            Ok(val) => Ok(val),
            Err(e) => {
                py_err_age = Some(e);
                Err(CratermakerError::InvalidInput(
                    "Python age_from_n1 callback failed".into(),
                ))
            }
        }
    };
    let res = solve_quasimc_times_with(
        &mut rng.inner,
        &records,
        valid_time_max,
        &mut n1_cb,
        &mut age_cb,
    );
    if let Some(e) = py_err_n1.or(py_err_age) {
        return Err(e);
    }
    let times = res.map_err(qmc_err_to_py)?;
    Ok(PyArray1::from_vec(py, times))
}

/// Find a scalar root of `f` on `[xa, xb]` using Brent's (1973) bracketed method in Rust.
#[pyfunction]
#[pyo3(signature = (f, xa, xb, xtol=BRENTQ_XTOL, rtol=BRENTQ_RTOL, maxiter=BRENTQ_MAXITER))]
pub fn brentq(
    f: &Bound<'_, PyAny>,
    xa: f64,
    xb: f64,
    xtol: f64,
    rtol: f64,
    maxiter: usize,
) -> PyResult<f64> {
    let mut py_err: Option<PyErr> = None;
    let res = brentq_rs(
        |x| match f.call1((x,)).and_then(|v| v.extract::<f64>()) {
            Ok(val) => Ok(val),
            Err(e) => {
                py_err = Some(e);
                Err(CratermakerError::InvalidInput(
                    "Python brentq callback failed".into(),
                ))
            }
        },
        xa,
        xb,
        xtol,
        rtol,
        maxiter,
    );
    if let Some(e) = py_err {
        return Err(e);
    }
    match res.map_err(to_py_err)? {
        BrentqResult::Converged(root) => Ok(root),
        BrentqResult::SignError => Err(PyValueError::new_err(
            "f(xa) and f(xb) must have different signs",
        )),
        BrentqResult::NotConverged(best) => Err(PyValueError::new_err(format!(
            "brentq failed to converge within {maxiter} iterations (last iterate: {best})"
        ))),
    }
}
