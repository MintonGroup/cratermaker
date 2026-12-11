//! Python-facing plumbing shared by the morphology models' `form_craters` bindings.
//!
//! Extracts Python `LocalSurface` views and global NumPy buffers, then delegates the entire
//! overlap validation, gather/scatter, and Rayon-parallel crater formation batch to
//! [`cratermaker_core::morphology::form_crater::form_craters_batch`] with the GIL released.

use crate::convert::{detach_cancellable, to_py_err};
use crate::subsurface::PyCompositionStack;
use cratermaker_core::morphology::basicmoon::{DegradationParams, RayParams};
use cratermaker_core::morphology::form_crater::{
    CraterProfile, CraterRegionView, form_craters_batch_cancellable, parse_regolith_sources,
};
use cratermaker_core::subsurface::composition::CraterEventInfo;
use cratermaker_core::surface::DiffusionModel;
use numpy::{PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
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

/// Parse optional Python degradation parameter overrides into [`DegradationParams`].
pub fn parse_degradation_params(
    fe: Option<f64>,
    params: Option<&HashMap<String, f64>>,
) -> PyResult<DegradationParams> {
    DegradationParams::from_map(fe, params).map_err(to_py_err)
}

/// Parse optional Python `ray_model` and ray-pattern parameter overrides into [`RayParams`].
pub fn parse_ray_params(
    ray_model: Option<&str>,
    params: Option<&HashMap<String, f64>>,
) -> PyResult<RayParams> {
    RayParams::from_model_and_map(ray_model, params).map_err(to_py_err)
}

/// Parse an optional Python `diffusion_model` name (`"transport_length"` or `"linear"`, the default model if None) and
/// critical slope angle (degrees) into a [`DiffusionModel`].
pub fn parse_diffusion_model(
    name: Option<&str>,
    critical_slope_angle: Option<f64>,
) -> PyResult<DiffusionModel> {
    DiffusionModel::from_name(
        name.unwrap_or(DiffusionModel::default().as_str()),
        critical_slope_angle,
    )
    .map_err(to_py_err)
}

/// Forms a batch of craters with non-overlapping regions, updating the global surface arrays in place.
///
/// The craters are formed in parallel with the GIL released via
/// [`cratermaker_core::morphology::form_crater::form_craters_batch`].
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
    ray_model: Option<&str>,
    scaling_mu: Option<f64>,
    diffusion_model: DiffusionModel,
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let deg = parse_degradation_params(fe, degradation_params.as_ref())?;
    let ray = parse_ray_params(ray_model, ray_params.as_ref())?;
    let regolith_sources = parse_regolith_sources(regolith_sources.as_ref()).map_err(to_py_err)?;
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

    detach_cancellable(py, |cancel| {
        form_craters_batch_cancellable(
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
            Some(diffusion_model),
            scaling_mu,
            Some(cancel),
        )
    })
}
