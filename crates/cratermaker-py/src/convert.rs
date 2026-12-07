//! Shared PyO3 extraction wrappers and JSON conversion helpers for `cratermaker-py`.
//!
//! Keeps `cratermaker-core` completely Python-agnostic by defining all `FromPyObject`
//! conversions here in `cratermaker-py`.

use cratermaker_core::CratermakerError;
use cratermaker_core::crater::Crater;
use cratermaker_core::morphology::basicmoon::BasicMoonCrater;
use numpy::PyReadonlyArray1;
use pyo3::exceptions::{
    PyAttributeError, PyIOError, PyIndexError, PyKeyError, PyKeyboardInterrupt, PyValueError,
};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString};
use std::collections::BTreeMap;

/// Extract an optional attribute from a Python object, returning `Ok(None)` when the attribute is `None` or missing.
pub fn getattr_optional<'py, T>(obj: &Bound<'py, PyAny>, name: &str) -> PyResult<Option<T>>
where
    T: for<'a> pyo3::FromPyObject<'a, 'py>,
    for<'a> <T as pyo3::FromPyObject<'a, 'py>>::Error: Into<pyo3::PyErr>,
{
    let py = obj.py();
    match obj.getattr(name) {
        Ok(val) => {
            if val.is_none() {
                Ok(None)
            } else {
                Ok(Some(val.extract::<T>().map_err(Into::into)?))
            }
        }
        Err(err) => {
            if err.is_instance_of::<PyAttributeError>(py) {
                Ok(None)
            } else {
                Err(err)
            }
        }
    }
}

/// Convert a [`CratermakerError`] into the corresponding Python exception.
pub fn to_py_err(err: CratermakerError) -> PyErr {
    match err {
        CratermakerError::InvalidInput(msg)
        | CratermakerError::DimensionMismatch(msg)
        | CratermakerError::DataCorruption(msg)
        | CratermakerError::ConvergenceFailure(msg) => PyValueError::new_err(msg),
        CratermakerError::IndexOutOfBounds(msg) => PyIndexError::new_err(msg),
        CratermakerError::NotFound(msg) => PyKeyError::new_err(msg),
        CratermakerError::Storage(msg) => PyIOError::new_err(msg),
        CratermakerError::Cancelled(msg) => PyKeyboardInterrupt::new_err(msg),
    }
}

/// PyO3 extraction wrapper for [`Crater`].
#[derive(FromPyObject, Clone, Debug)]
pub struct PyCrater {
    pub id: u64,
    pub diameter: f64,
    pub radius: f64,
    pub semimajor_axis: f64,
    pub semiminor_axis: f64,
    pub orientation: f64,
    pub transient_diameter: f64,
    pub projectile_diameter: f64,
    pub projectile_velocity: f64,
    pub projectile_angle: f64,
    pub projectile_density: f64,
    pub location: (f64, f64),
    pub morphology_type: String,
    pub measured_semimajor_axis: f64,
    pub measured_semiminor_axis: f64,
    pub measured_orientation: f64,
    pub measured_diameter: f64,
    pub measured_radius: f64,
    pub measured_location: (f64, f64),
    pub time: Option<f64>,
}

impl From<PyCrater> for Crater {
    fn from(c: PyCrater) -> Self {
        Self {
            id: c.id,
            diameter: c.diameter,
            radius: c.radius,
            semimajor_axis: c.semimajor_axis,
            semiminor_axis: c.semiminor_axis,
            orientation: c.orientation,
            transient_diameter: c.transient_diameter,
            projectile_diameter: c.projectile_diameter,
            projectile_velocity: c.projectile_velocity,
            projectile_angle: c.projectile_angle,
            projectile_density: c.projectile_density,
            location: c.location,
            morphology_type: c.morphology_type,
            measured_semimajor_axis: c.measured_semimajor_axis,
            measured_semiminor_axis: c.measured_semiminor_axis,
            measured_orientation: c.measured_orientation,
            measured_diameter: c.measured_diameter,
            measured_radius: c.measured_radius,
            measured_location: c.measured_location,
            time: c.time,
        }
    }
}

/// PyO3 extraction wrapper for [`BasicMoonCrater`].
#[derive(FromPyObject, Clone, Copy, Debug)]
pub struct PyBasicMoonCrater {
    pub diameter: f64,
    pub radius: f64,
    pub transient_radius: Option<f64>,
    pub floor_elevation: f64,
    pub floor_radius: f64,
    pub wall_curvature: f64,
    pub floor_blend: f64,
    pub rim_width: f64,
    pub rim_height: f64,
    pub frac_ejrim: f64,
    pub ejprofile: f64,
    pub peak_height: f64,
    pub peak_width: f64,
    pub peak_ring_radius: f64,
    pub peak_center_distance: f64,
    pub peak_center_bearing: f64,
    pub peak_elongation: f64,
    pub peak_elongation_bearing: f64,
    pub peak_seed: u64,
    pub floor_tilt: f64,
    pub floor_tilt_bearing: f64,
    pub level_floor: bool,
    pub scarp_radius: f64,
    pub scarp_height: f64,
    pub scarp_width: f64,
}

impl From<PyBasicMoonCrater> for BasicMoonCrater {
    fn from(c: PyBasicMoonCrater) -> Self {
        Self {
            diameter: c.diameter,
            radius: c.radius,
            transient_radius: c.transient_radius,
            floor_elevation: c.floor_elevation,
            floor_radius: c.floor_radius,
            wall_curvature: c.wall_curvature,
            floor_blend: c.floor_blend,
            rim_width: c.rim_width,
            rim_height: c.rim_height,
            frac_ejrim: c.frac_ejrim,
            ejprofile: c.ejprofile,
            peak_height: c.peak_height,
            peak_width: c.peak_width,
            peak_ring_radius: c.peak_ring_radius,
            peak_center_distance: c.peak_center_distance,
            peak_center_bearing: c.peak_center_bearing,
            peak_elongation: c.peak_elongation,
            peak_elongation_bearing: c.peak_elongation_bearing,
            peak_seed: c.peak_seed,
            floor_tilt: c.floor_tilt,
            floor_tilt_bearing: c.floor_tilt_bearing,
            level_floor: c.level_floor,
            scarp_radius: c.scarp_radius,
            scarp_height: c.scarp_height,
            scarp_width: c.scarp_width,
        }
    }
}

/// Convert an arbitrary Python object to a [`serde_json::Value`].
pub fn py_to_json(obj: &Bound<'_, PyAny>) -> serde_json::Value {
    if obj.is_none() {
        serde_json::Value::Null
    } else if let Ok(b) = obj.cast::<PyBool>() {
        serde_json::Value::Bool(b.is_true())
    } else if let Ok(i) = obj.extract::<i64>() {
        serde_json::json!(i)
    } else if let Ok(f) = obj.extract::<f64>() {
        serde_json::json!(f)
    } else if let Ok(s) = obj.extract::<String>() {
        serde_json::Value::String(s)
    } else if let Ok(list) = obj.cast::<PyList>() {
        serde_json::Value::Array(list.iter().map(|item| py_to_json(&item)).collect())
    } else if let Ok(dict) = obj.cast::<PyDict>() {
        let mut m = serde_json::Map::new();
        for (k, v) in dict.iter() {
            if let Ok(ks) = k.extract::<String>() {
                m.insert(ks, py_to_json(&v));
            }
        }
        serde_json::Value::Object(m)
    } else {
        serde_json::Value::String(obj.str().map(|s| s.to_string()).unwrap_or_default())
    }
}

/// Convert a [`serde_json::Value`] into a native Python object.
pub fn json_to_py<'py>(py: Python<'py>, val: &serde_json::Value) -> PyResult<Bound<'py, PyAny>> {
    match val {
        serde_json::Value::Null => Ok(py.None().into_bound(py)),
        serde_json::Value::Bool(b) => Ok(PyBool::new(py, *b).to_owned().into_any()),
        serde_json::Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                Ok(PyInt::new(py, i).into_any())
            } else if let Some(u) = n.as_u64() {
                Ok(PyInt::new(py, u).into_any())
            } else if let Some(f) = n.as_f64() {
                Ok(PyFloat::new(py, f).into_any())
            } else {
                Ok(py.None().into_bound(py))
            }
        }
        serde_json::Value::String(s) => Ok(PyString::new(py, s).into_any()),
        serde_json::Value::Array(arr) => {
            let list = PyList::empty(py);
            for item in arr {
                list.append(json_to_py(py, item)?)?;
            }
            Ok(list.into_any())
        }
        serde_json::Value::Object(map) => {
            let dict = PyDict::new(py);
            for (k, v) in map {
                dict.set_item(k, json_to_py(py, v)?)?;
            }
            Ok(dict.into_any())
        }
    }
}

/// Validate and convert a slice of `i64` values into non-negative `usize` indices.
pub fn extract_usize_slice(slice: &[i64]) -> PyResult<Vec<usize>> {
    slice
        .iter()
        .map(|&i| {
            usize::try_from(i)
                .map_err(|_| PyValueError::new_err(format!("negative index {i} is not allowed")))
        })
        .collect()
}

/// Validate and convert a 1D `i64` NumPy array into non-negative `usize` indices.
pub fn extract_usize_indices(arr: &PyReadonlyArray1<'_, i64>) -> PyResult<Vec<usize>> {
    extract_usize_slice(arr.as_slice()?)
}

/// Validate and convert an optional 1D `i64` NumPy array into non-negative `usize` indices.
pub fn extract_opt_usize_indices(
    arr: &Option<PyReadonlyArray1<'_, i64>>,
) -> PyResult<Option<Vec<usize>>> {
    arr.as_ref().map(extract_usize_indices).transpose()
}

/// Convert an optional Python `dict` of JSON-compatible attributes into a [`serde_json::Map`].
pub fn attrs_from_py(
    attrs: Option<&Bound<'_, PyDict>>,
) -> serde_json::Map<String, serde_json::Value> {
    let mut m = serde_json::Map::new();
    if let Some(d) = attrs {
        for (k, v) in d.iter() {
            if let Ok(ks) = k.extract::<String>() {
                m.insert(ks, py_to_json(&v));
            }
        }
    }
    m
}

/// Convert a [`serde_json::Map`] of attributes into a Python `dict`.
pub fn attrs_to_py<'py>(
    py: Python<'py>,
    attrs: &serde_json::Map<String, serde_json::Value>,
) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (k, v) in attrs {
        d.set_item(k, json_to_py(py, v)?)?;
    }
    Ok(d)
}

/// Extract scalar `f64` time variables from an optional Python `dict`.
pub fn extract_time_variables(tv: Option<&Bound<'_, PyDict>>) -> PyResult<BTreeMap<String, f64>> {
    let mut tv_map = BTreeMap::new();
    if let Some(tvd) = tv {
        for (k, v) in tvd.iter() {
            let ks: String = k.extract()?;
            if let Ok(fv) = v.extract::<f64>() {
                tv_map.insert(ks, fv);
            }
        }
    }
    Ok(tv_map)
}

/// Convert an `interval -> {name -> value}` time-variables map into nested Python dicts.
pub fn time_variables_to_py<'py>(
    py: Python<'py>,
    tv: BTreeMap<i64, BTreeMap<String, f64>>,
) -> PyResult<Bound<'py, PyDict>> {
    let outer = PyDict::new(py);
    for (iv, map) in tv {
        let inner = PyDict::new(py);
        for (k, v) in map {
            inner.set_item(k, v)?;
        }
        outer.set_item(iv, inner)?;
    }
    Ok(outer)
}
