//! Shared PyO3 extraction wrappers and JSON conversion helpers for `cratermaker-py`.
//!
//! Keeps `cratermaker-components` completely Python-agnostic by defining all `FromPyObject`
//! conversions here in `cratermaker-py`.

use cratermaker_components::crater::Crater;
use cratermaker_components::morphology::basicmoon::BasicMoonCrater;
use cratermaker_components::subsurface::{CraterEventInfo, hash_crater_name};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString};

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

/// Build per-crater [`CraterEventInfo`] records for subsurface material/melt/age transport.
#[allow(clippy::too_many_arguments)]
pub fn build_crater_event_infos(
    craters: &[BasicMoonCrater],
    crater_ages: Option<&[Option<f64>]>,
    crater_melt_fractions: Option<&[f64]>,
    crater_projectile_diameters: Option<&[f64]>,
    crater_impact_velocities: Option<&[f64]>,
    gravity: Option<f64>,
    crater_distances_from_local: Option<&[Option<f64>]>,
    crater_names: Option<&[Option<String>]>,
) -> Vec<CraterEventInfo> {
    let g_val = gravity.unwrap_or(1.62);
    craters
        .iter()
        .enumerate()
        .map(|(k, c)| CraterEventInfo {
            radius: c.radius,
            transient_radius: c.transient_radius.unwrap_or(0.0),
            age_ma: crater_ages.and_then(|v| v.get(k).copied().flatten()),
            melt_fraction: crater_melt_fractions
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            projectile_diameter: crater_projectile_diameters
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            impact_velocity: crater_impact_velocities
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            gravity: g_val,
            distance_from_local: crater_distances_from_local
                .and_then(|v| v.get(k).copied().flatten()),
            crater_name_hash: crater_names
                .and_then(|v| v.get(k))
                .and_then(|opt| opt.as_deref())
                .filter(|s| !s.trim().is_empty())
                .map(hash_crater_name),
        })
        .collect()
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
