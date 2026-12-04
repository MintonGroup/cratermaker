//! Python-facing plumbing shared by the morphology models' `form_craters` bindings.
//!
//! Extracts Python `LocalSurface` views and global NumPy buffers, then delegates the entire
//! overlap validation, gather/scatter, and Rayon-parallel crater formation batch to
//! [`cratermaker_components::morphology::form_crater::form_craters_batch`] with the GIL released.

use crate::subsurface::PyCompositionStack;
use cratermaker_components::morphology::basicmoon::{DegradationParams, RayParams};
use cratermaker_components::morphology::form_crater::{
    CraterProfile, CraterRegionView, form_craters_batch, parse_regolith_sources,
};
use cratermaker_components::subsurface::composition::CraterEventInfo;
use numpy::{PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashMap;

/// The geometry of a Python `LocalSurface` that crater formation needs.
pub struct PyCraterRegion<'py> {
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_distance: PyReadonlyArray1<'py, f64>,
    face_bearing: PyReadonlyArray1<'py, f64>,
    face_proj_x: PyReadonlyArray1<'py, f64>,
    face_proj_y: PyReadonlyArray1<'py, f64>,
    node_distance: PyReadonlyArray1<'py, f64>,
    node_bearing: PyReadonlyArray1<'py, f64>,
    node_proj_x: PyReadonlyArray1<'py, f64>,
    node_proj_y: PyReadonlyArray1<'py, f64>,
    edge_length: PyReadonlyArray1<'py, f64>,
    edge_face_distance: PyReadonlyArray1<'py, f64>,
    face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_face_connectivity: PyReadonlyArray2<'py, i64>,
}

impl<'py> PyCraterRegion<'py> {
    /// Reads the attributes of a Python `LocalSurface`. Accessing them computes any lazily evaluated values (distances, bearings,
    /// projected coordinates, and local connectivity) that have not been computed yet.
    pub fn from_py(obj: &Bound<'py, PyAny>) -> PyResult<Self> {
        let get1 = |name: &str| -> PyResult<PyReadonlyArray1<'py, f64>> {
            Ok(obj.getattr(name)?.extract()?)
        };
        let get2 = |name: &str| -> PyResult<PyReadonlyArray2<'py, i64>> {
            Ok(obj.getattr(name)?.extract()?)
        };
        Ok(Self {
            face_area: get1("face_area")?,
            face_lon: get1("face_lon")?,
            face_lat: get1("face_lat")?,
            face_distance: get1("face_distance")?,
            face_bearing: get1("face_bearing")?,
            face_proj_x: get1("face_proj_x")?,
            face_proj_y: get1("face_proj_y")?,
            node_distance: get1("node_distance")?,
            node_bearing: get1("node_bearing")?,
            node_proj_x: get1("node_proj_x")?,
            node_proj_y: get1("node_proj_y")?,
            edge_length: get1("edge_length")?,
            edge_face_distance: get1("edge_face_distance")?,
            face_edge_connectivity: get2("face_edge_connectivity")?,
            face_node_connectivity: get2("face_node_connectivity")?,
            face_face_connectivity: get2("face_face_connectivity")?,
            node_face_connectivity: get2("node_face_connectivity")?,
            edge_face_connectivity: get2("edge_face_connectivity")?,
        })
    }

    /// Borrow all region arrays as a Python-agnostic [`CraterRegionView`].
    pub fn as_view(&self) -> CraterRegionView<'_> {
        CraterRegionView {
            face_area: self.face_area.as_array(),
            face_lon: self.face_lon.as_array(),
            face_lat: self.face_lat.as_array(),
            face_distance: self.face_distance.as_array(),
            face_bearing: self.face_bearing.as_array(),
            face_proj_x: self.face_proj_x.as_array(),
            face_proj_y: self.face_proj_y.as_array(),
            node_distance: self.node_distance.as_array(),
            node_bearing: self.node_bearing.as_array(),
            node_proj_x: self.node_proj_x.as_array(),
            node_proj_y: self.node_proj_y.as_array(),
            edge_length: self.edge_length.as_array(),
            edge_face_distance: self.edge_face_distance.as_array(),
            face_edge_connectivity: self.face_edge_connectivity.as_array(),
            face_node_connectivity: self.face_node_connectivity.as_array(),
            face_face_connectivity: self.face_face_connectivity.as_array(),
            node_face_connectivity: self.node_face_connectivity.as_array(),
            edge_face_connectivity: self.edge_face_connectivity.as_array(),
        }
    }
}

pub fn parse_degradation_params(
    fe: Option<f64>,
    params: Option<&HashMap<String, f64>>,
) -> PyResult<DegradationParams> {
    let mut out = DegradationParams::default();
    if let Some(map) = params {
        for (key, &val) in map {
            match key.as_str() {
                "fe" => out.fe = val,
                "rb" | "deg_rb" => out.rb = val,
                "psi_1" | "deg_psi_1" => out.psi_1 = val,
                "psi_2" | "deg_psi_2" => out.psi_2 = val,
                "delta" | "deg_delta" => out.delta = val,
                "kv1" | "deg_kv1" => out.kv1 = val,
                "neq1" | "deg_neq1" => out.neq1 = val,
                "eta" | "deg_eta" => out.eta = val,
                "gamma" | "deg_gamma" => out.gamma = val,
                "beta" | "deg_beta" => out.beta = val,
                "kd1" | "deg_kd1" => out.kd1 = Some(val),
                other => {
                    return Err(PyValueError::new_err(format!(
                        "Unknown degradation parameter '{other}'"
                    )));
                }
            }
        }
    }
    if let Some(fe_val) = fe {
        out.fe = fe_val;
    }
    out.validate().map_err(PyValueError::new_err)?;
    Ok(out)
}

pub fn parse_ray_params(params: Option<&HashMap<String, f64>>) -> PyResult<RayParams> {
    let mut out = RayParams::default();
    if let Some(map) = params {
        for (key, &val) in map {
            match key.as_str() {
                "nmax" | "ray_nmax" => {
                    if !(val.is_finite() && val >= 1.0) {
                        return Err(PyValueError::new_err("ray_nmax must be >= 1"));
                    }
                    out.nmax = val.round() as usize;
                }
                "npatt" | "ray_npatt" => {
                    if !(val.is_finite() && val >= 1.0) {
                        return Err(PyValueError::new_err("ray_npatt must be >= 1"));
                    }
                    out.npatt = val.round() as usize;
                }
                "reduction" | "ray_reduction" => out.reduction = val,
                "p" | "ray_p" => out.p = val,
                "q" | "ray_q" => {
                    if !(val.is_finite() && val >= 1.0) {
                        return Err(PyValueError::new_err("ray_q must be >= 1"));
                    }
                    out.q = val.round() as i32;
                }
                other => {
                    return Err(PyValueError::new_err(format!(
                        "Unknown ray parameter '{other}'"
                    )));
                }
            }
        }
    }
    out.validate().map_err(PyValueError::new_err)?;
    Ok(out)
}

/// Forms a batch of craters with non-overlapping regions, updating the global surface arrays in place.
///
/// The craters are formed in parallel with the GIL released via
/// [`cratermaker_components::morphology::form_crater::form_craters_batch`].
#[allow(clippy::too_many_arguments)]
pub fn run_form_craters<'py, P: CraterProfile>(
    py: Python<'py>,
    models: &[P],
    regions: &[Bound<'py, PyAny>],
    face_indices: &[PyReadonlyArray1<'py, i64>],
    node_indices: &[PyReadonlyArray1<'py, i64>],
    ray_seeds: &[Option<u64>],
    ray_rotations: Option<&[f64]>,
    face_elevation: &Bound<'py, PyArray1<f64>>,
    node_elevation: &Bound<'py, PyArray1<f64>>,
    regolith_thickness: &Bound<'py, PyArray1<f64>>,
    conserve_volume: bool,
    critical_slope: Option<f64>,
    regolith_sources: Option<HashMap<String, bool>>,
    mut composition: Option<PyRefMut<'py, PyCompositionStack>>,
    crater_events: Option<&[CraterEventInfo]>,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
    ray_params: Option<HashMap<String, f64>>,
    ejecta_soften_factor: Option<f64>,
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let deg = parse_degradation_params(fe, degradation_params.as_ref())?;
    let ray = parse_ray_params(ray_params.as_ref())?;
    let regolith_sources =
        parse_regolith_sources(regolith_sources.as_ref()).map_err(PyValueError::new_err)?;
    let regions_py: Vec<PyCraterRegion> = regions
        .iter()
        .map(PyCraterRegion::from_py)
        .collect::<PyResult<_>>()?;
    let views: Vec<CraterRegionView> = regions_py.iter().map(|r| r.as_view()).collect();
    let fi_views: Vec<_> = face_indices.iter().map(|a| a.as_array()).collect();
    let ni_views: Vec<_> = node_indices.iter().map(|a| a.as_array()).collect();

    let mut face_elevation = face_elevation.readwrite();
    let mut node_elevation = node_elevation.readwrite();
    let mut regolith_thickness = regolith_thickness.readwrite();
    let face_global = face_elevation.as_slice_mut()?;
    let node_global = node_elevation.as_slice_mut()?;
    let regolith_global = regolith_thickness.as_slice_mut()?;
    let comp_ref = composition.as_deref_mut().map(|c| &mut c.inner);

    py.detach(|| {
        form_craters_batch(
            models,
            &views,
            &fi_views,
            &ni_views,
            ray_seeds,
            ray_rotations,
            face_global,
            node_global,
            regolith_global,
            conserve_volume,
            critical_slope,
            regolith_sources,
            comp_ref,
            crater_events,
            Some(deg),
            Some(ray),
            ejecta_soften_factor,
        )
    })
    .map_err(PyValueError::new_err)
}
