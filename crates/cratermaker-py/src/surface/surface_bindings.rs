//! PyO3 bindings for surface diffusion, slope collapse, spherical geodesy, noise, and local region extraction.

use crate::convert::{getattr_optional, to_py_err};
use crate::morphology::form_crater_bindings::parse_diffusion_model;
use crate::surface::grid_bindings::PySurfaceGridHandle;
use cratermaker_core::surface::diffusion::{DiffusionTopology, apply_diffusion_step_with_topology};
use cratermaker_core::surface::region::{
    ExtractedRegionIndices, extract_region_indices_batch, prepare_regions_with_metrics_batch,
};
use cratermaker_core::surface::slope::{
    compute_slope_with_topology, slope_collapse_field_with_topology,
    slope_collapse_step_with_topology,
};
use numpy::ndarray::Array1;
use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PySlice;
use std::sync::Arc;

type FloatTriple<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
);
type IndexTriple<'py> = (
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
);
type PyLocalConnectivity<'py> = (
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
);
type ProjectedCoords<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
);
type PreparedRegion<'py> = (
    PyLocalConnectivity<'py>,
    ProjectedCoords<'py>,
    ProjectedCoords<'py>,
);
type RegionMetrics<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
);
type PreparedRegionWithMetrics<'py> = (
    PyLocalConnectivity<'py>,
    ProjectedCoords<'py>,
    ProjectedCoords<'py>,
    RegionMetrics<'py>,
);

/// Cached [`DiffusionTopology`] handle reusable across repeated diffusion and slope-collapse calls on a fixed region.
#[pyclass(
    name = "DiffusionTopology",
    module = "cratermaker.bindings.surface_bindings"
)]
pub struct PyDiffusionTopology {
    pub inner: Arc<DiffusionTopology>,
}

/// Prebuild and cache a [`PyDiffusionTopology`] (incidence CSR, `unit_dt_max`, and lazy gradient stencils) for `region`.
#[pyfunction]
pub fn build_diffusion_topology<'py>(
    py: Python<'py>,
    region: Bound<'py, PyAny>,
) -> PyResult<PyDiffusionTopology> {
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let topo = py.detach(|| DiffusionTopology::new(&region_v));
    Ok(PyDiffusionTopology {
        inner: Arc::new(topo),
    })
}

fn local_connectivity_to_py<'py>(
    py: Python<'py>,
    local: cratermaker_core::surface::LocalConnectivity,
) -> PyLocalConnectivity<'py> {
    (
        PyArray2::from_owned_array(py, local.face_edge),
        PyArray2::from_owned_array(py, local.face_node),
        PyArray2::from_owned_array(py, local.face_face),
        PyArray2::from_owned_array(py, local.node_face),
        PyArray2::from_owned_array(py, local.edge_face),
        PyArray2::from_owned_array(py, local.edge_node),
    )
}

/// Lightweight zero-copy read-only extractor for Python `LocalSurface` objects, fetching only
/// the arrays required by surface diffusion, gradient, and slope-collapse kernels.
pub struct PyReadonlyLocalSurface<'py> {
    pub n_face: usize,
    pub face_area: PyReadonlyArray1<'py, f64>,
    pub face_elevation: PyReadonlyArray1<'py, f64>,
    pub face_indices: Option<PyReadonlyArray1<'py, i64>>,
    pub face_lon: PyReadonlyArray1<'py, f64>,
    pub face_lat: PyReadonlyArray1<'py, f64>,
    pub n_node: usize,
    pub edge_length: PyReadonlyArray1<'py, f64>,
    pub face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    pub node_face_connectivity: PyReadonlyArray2<'py, i64>,
    pub edge_face_connectivity: PyReadonlyArray2<'py, i64>,
    pub edge_face_distance: PyReadonlyArray1<'py, f64>,
    pub face_bearing: Option<PyReadonlyArray1<'py, f64>>,
    pub location: Option<(f64, f64)>,
}

fn extract_optional_index_array<'py>(
    py: Python<'py>,
    indices_obj: &Bound<'py, PyAny>,
    length: usize,
) -> PyResult<Option<PyReadonlyArray1<'py, i64>>> {
    if indices_obj.is_none() {
        return Ok(None);
    }
    if indices_obj.is_instance_of::<PySlice>() {
        let slice: &Bound<'py, PySlice> = indices_obj.cast()?;
        let indices = slice.indices(length as isize)?;
        if indices.start == 0 && indices.stop == length as isize && indices.step == 1 {
            // Identity slice `slice(None)` over the full global surface: zero allocation!
            return Ok(None);
        }
        let mut vals = Vec::with_capacity(indices.slicelength);
        let mut i = indices.start;
        if indices.step > 0 {
            while i < indices.stop {
                vals.push(i as i64);
                i += indices.step;
            }
        } else if indices.step < 0 {
            while i > indices.stop {
                vals.push(i as i64);
                i += indices.step;
            }
        } else {
            return Err(PyErr::new::<PyValueError, _>(
                "LocalSurface indices slice is invalid (step cannot be zero)",
            ));
        }
        let arr = PyArray1::from_vec(py, vals);
        Ok(Some(arr.readonly()))
    } else {
        indices_obj
            .extract::<PyReadonlyArray1<'py, i64>>()
            .map(Some)
            .map_err(|e| {
                PyErr::new::<PyValueError, _>(format!("Failed to extract index array: {e}"))
            })
    }
}

impl<'py> PyReadonlyLocalSurface<'py> {
    /// Build from a Python `LocalSurface` object without copying arrays or materializing full-surface identity slices.
    pub fn from_py(obj: &Bound<'py, PyAny>) -> PyResult<Self> {
        let py = obj.py();
        let n_face: usize = obj.getattr("n_face")?.extract()?;
        let n_node: usize = obj.getattr("n_node")?.extract()?;
        let face_indices_obj = obj.getattr("face_indices")?;

        Ok(Self {
            n_face,
            n_node,
            face_indices: extract_optional_index_array(py, &face_indices_obj, n_face)?,
            face_area: obj.getattr("face_area")?.extract()?,
            face_elevation: obj.getattr("face_elevation")?.extract()?,
            face_lon: obj.getattr("face_lon")?.extract()?,
            face_lat: obj.getattr("face_lat")?.extract()?,
            edge_length: obj.getattr("edge_length")?.extract()?,
            face_edge_connectivity: obj.getattr("face_edge_connectivity")?.extract()?,
            node_face_connectivity: obj.getattr("node_face_connectivity")?.extract()?,
            edge_face_connectivity: obj.getattr("edge_face_connectivity")?.extract()?,
            edge_face_distance: obj.getattr("edge_face_distance")?.extract()?,
            face_bearing: getattr_optional(obj, "face_bearing")?,
            location: getattr_optional(obj, "location")?,
        })
    }

    /// Borrow array views as a `cratermaker_core::surface::LocalSurfaceView`.
    pub fn as_views(&self) -> cratermaker_core::surface::LocalSurfaceView<'_> {
        cratermaker_core::surface::LocalSurfaceView {
            n_face: self.n_face,
            face_area: self.face_area.as_array(),
            face_elevation: self.face_elevation.as_array(),
            face_indices: self.face_indices.as_ref().map(|a| a.as_array()),
            face_lon: self.face_lon.as_array(),
            face_lat: self.face_lat.as_array(),
            n_node: self.n_node,
            edge_length: self.edge_length.as_array(),
            face_edge_connectivity: self.face_edge_connectivity.as_array(),
            node_face_connectivity: self.node_face_connectivity.as_array(),
            edge_face_connectivity: self.edge_face_connectivity.as_array(),
            edge_face_distance: self.edge_face_distance.as_array(),
            face_bearing: self.face_bearing.as_ref().map(|a| a.as_array()),
            location: self.location,
        }
    }
}

/// Applies one explicit diffusion update step over a surface mesh with variable diffusivity.
///
/// With the linear model, this computes the change in elevation for each face on the mesh using a
/// face-centered finite-volume formulation of the operator:
///     ∂h/∂t = ∇ · (κ ∇h)
/// where κ varies per face. For each face, the flux with its neighbors is computed
/// using the expression (κ_f + κ_n)/2 * (h_n - h_f), summing over all neighbors n.
/// With the transport-length model, part of the material entering each face passes through it
/// downslope (see `cratermaker_core::surface::transport_length`).
///
/// # Arguments
///
/// * `py` - Python interpreter token.
/// * `face_kappa` - 1D array of per-face diffusivity values (`m^2`).
/// * `face_variable` - 1D array of per-face field values (e.g. elevation in meters) to diffuse.
/// * `region` - A Python `LocalSurface` object representing the local mesh region.
/// * `composition` - Optional [`crate::subsurface::PyCompositionStack`] for coupled lateral material transport.
/// * `diffusion_model` - `"transport_length"` (the default) or `"linear"`.
/// * `diffusion_critical_slope_angle` - Critical slope angle (degrees) of the transport-length model.
///
/// # Returns
///
/// A NumPy array of shape `(n_face,)` giving the change in `face_variable` per face of the local mesh for this update step.
#[pyfunction]
#[pyo3(signature = (face_kappa, face_variable, region, composition=None, grid_handle=None, radius=None, topology=None, diffusion_model=None, diffusion_critical_slope_angle=None))]
#[allow(clippy::too_many_arguments)]
pub fn apply_diffusion<'py>(
    py: Python<'py>,
    face_kappa: PyReadonlyArray1<'py, f64>,
    face_variable: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
    composition: Option<&Bound<'py, crate::subsurface::PyCompositionStack>>,
    grid_handle: Option<&PySurfaceGridHandle>,
    radius: Option<f64>,
    topology: Option<&PyDiffusionTopology>,
    diffusion_model: Option<&str>,
    diffusion_critical_slope_angle: Option<f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let model = parse_diffusion_model(diffusion_model, diffusion_critical_slope_angle)?;
    let face_kappa_v = face_kappa.as_array();
    let face_variable_v = face_variable.as_array();
    let mut comp_guard = composition.map(|c| c.try_borrow_mut()).transpose()?;
    let comp_ref = comp_guard.as_deref_mut().map(|c| &mut c.inner);

    if let (Some(handle), Some(r)) = (grid_handle, radius) {
        let result = py
            .detach(|| {
                let metrics = handle.metrics_for_radius(r);
                let topo = metrics.topology(&handle.grid);
                let view = metrics.as_global_view(&handle.grid, face_variable_v);
                apply_diffusion_step_with_topology(
                    face_kappa_v,
                    face_variable_v,
                    &view,
                    model,
                    topo,
                    comp_ref,
                )
            })
            .map_err(to_py_err)?;
        return Ok(PyArray1::from_owned_array(py, result));
    }

    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = if let Some(topo) = topology {
        let topo_ref = &topo.inner;
        py.detach(|| {
            apply_diffusion_step_with_topology(
                face_kappa_v,
                face_variable_v,
                &region_v,
                model,
                topo_ref,
                comp_ref,
            )
        })
        .map_err(to_py_err)?
    } else {
        py.detach(|| {
            cratermaker_core::surface::apply_diffusion_step(
                face_kappa_v,
                face_variable_v,
                &region_v,
                model,
                comp_ref,
            )
        })
        .map_err(to_py_err)?
    };

    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the gradient component in the outward radial direction from the region origin at each face.
#[pyfunction]
pub fn compute_radial_gradient<'py>(
    py: Python<'py>,
    variable: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let variable_v = variable.as_array();
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = py
        .detach(|| cratermaker_core::surface::compute_radial_gradient(variable_v, &region_v))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the gradient component in the azimuthal direction around the region origin at each face.
#[pyfunction]
pub fn compute_azimuthal_gradient<'py>(
    py: Python<'py>,
    variable: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let variable_v = variable.as_array();
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = py
        .detach(|| cratermaker_core::surface::compute_azimuthal_gradient(variable_v, &region_v))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the square root of the maximum squared slope at each face in a surface mesh.
#[pyfunction]
#[pyo3(signature = (region, grid_handle=None, radius=None, topology=None))]
pub fn compute_slope<'py>(
    py: Python<'py>,
    region: Bound<'py, PyAny>,
    grid_handle: Option<&PySurfaceGridHandle>,
    radius: Option<f64>,
    topology: Option<&PyDiffusionTopology>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    if let (Some(handle), Some(r)) = (grid_handle, radius) {
        let face_elev: PyReadonlyArray1<'py, f64> = region.getattr("face_elevation")?.extract()?;
        let elev_v = face_elev.as_array();
        let result = py
            .detach(|| {
                let metrics = handle.metrics_for_radius(r);
                let topo = metrics.topology(&handle.grid);
                let view = metrics.as_global_view(&handle.grid, elev_v);
                compute_slope_with_topology(&view, Some(topo))
            })
            .map_err(to_py_err)?;
        return Ok(PyArray1::from_owned_array(py, result));
    }

    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let topo_opt = topology.map(|t| &*t.inner);
    let result = py
        .detach(|| compute_slope_with_topology(&region_v, topo_opt))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Collapses slopes steeper than `critical_slope` over a local region, optionally transporting subsurface materials.
#[pyfunction]
#[pyo3(signature = (critical_slope, region, composition=None, grid_handle=None, radius=None, topology=None))]
pub fn slope_collapse<'py>(
    py: Python<'py>,
    critical_slope: f64,
    region: Bound<'py, PyAny>,
    composition: Option<&Bound<'py, crate::subsurface::PyCompositionStack>>,
    grid_handle: Option<&PySurfaceGridHandle>,
    radius: Option<f64>,
    topology: Option<&PyDiffusionTopology>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let mut comp_guard = composition.map(|c| c.try_borrow_mut()).transpose()?;
    let comp_ref = comp_guard.as_deref_mut().map(|c| &mut c.inner);

    if let (Some(handle), Some(r)) = (grid_handle, radius) {
        let face_elev: PyReadonlyArray1<'py, f64> = region.getattr("face_elevation")?.extract()?;
        let elev_v = face_elev.as_array();
        let result = py
            .detach(|| {
                let metrics = handle.metrics_for_radius(r);
                let topo = metrics.topology(&handle.grid);
                let view = metrics.as_global_view(&handle.grid, elev_v);
                slope_collapse_step_with_topology(critical_slope, &view, topo, comp_ref)
            })
            .map_err(to_py_err)?;
        return Ok(PyArray1::from_owned_array(py, result));
    }

    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = if let Some(topo) = topology {
        let topo_ref = &topo.inner;
        py.detach(|| {
            slope_collapse_step_with_topology(critical_slope, &region_v, topo_ref, comp_ref)
        })
        .map_err(to_py_err)?
    } else {
        py.detach(|| {
            cratermaker_core::surface::slope_collapse_step(critical_slope, &region_v, comp_ref)
        })
        .map_err(to_py_err)?
    };
    Ok(PyArray1::from_owned_array(py, result))
}

/// Collapses slopes steeper than a per-face critical slope array, returning the change in face elevation.
#[pyfunction]
#[pyo3(signature = (critical_slope, region, grid_handle=None, radius=None, topology=None))]
pub fn slope_collapse_field<'py>(
    py: Python<'py>,
    critical_slope: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
    grid_handle: Option<&PySurfaceGridHandle>,
    radius: Option<f64>,
    topology: Option<&PyDiffusionTopology>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let crit_v = critical_slope.as_array();
    if let (Some(handle), Some(r)) = (grid_handle, radius) {
        let face_elev: PyReadonlyArray1<'py, f64> = region.getattr("face_elevation")?.extract()?;
        let elev_v = face_elev.as_array();
        let result = py
            .detach(|| {
                let metrics = handle.metrics_for_radius(r);
                let topo = metrics.topology(&handle.grid);
                let view = metrics.as_global_view(&handle.grid, elev_v);
                slope_collapse_field_with_topology(crit_v, &view, topo)
            })
            .map_err(to_py_err)?;
        return Ok(PyArray1::from_owned_array(py, result));
    }

    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = if let Some(topo) = topology {
        let topo_ref = &topo.inner;
        py.detach(|| slope_collapse_field_with_topology(crit_v, &region_v, topo_ref))
            .map_err(to_py_err)?
    } else {
        py.detach(|| cratermaker_core::surface::slope_collapse_field(crit_v, &region_v))
            .map_err(to_py_err)?
    };
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes node elevations as area-weighted averages of adjacent face elevations.
#[pyfunction]
pub fn interpolate_node_elevation_from_faces<'py>(
    py: Python<'py>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let n_node: usize = region.getattr("n_node")?.extract()?;
    let nfc: PyReadonlyArray2<'py, i64> = region.getattr("node_face_connectivity")?.extract()?;
    let face_elev: PyReadonlyArray1<'py, f64> = region.getattr("face_elevation")?.extract()?;
    let face_area: PyReadonlyArray1<'py, f64> = region.getattr("face_area")?.extract()?;
    let nfc_v = nfc.as_array();
    let elev_v = face_elev.as_array();
    let area_v = face_area.as_array();
    let result = py
        .detach(|| {
            cratermaker_core::surface::interpolate_node_elevation(n_node, nfc_v, elev_v, area_v)
        })
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes 3D turbulence noise using multi-octave rotated simplex noise, optionally conserving
/// zero area-weighted net volume when `face_area` is provided.
#[pyfunction]
#[pyo3(signature = (x, y, z, noise_height, noise_width, freq, pers, anchor, seed, face_area=None))]
#[allow(clippy::too_many_arguments)]
pub fn turbulence_noise<'py>(
    py: Python<'py>,
    x: PyReadonlyArray1<'py, f64>,
    y: PyReadonlyArray1<'py, f64>,
    z: PyReadonlyArray1<'py, f64>,
    noise_height: f64,
    noise_width: f64,
    freq: f64,
    pers: f64,
    anchor: PyReadonlyArray2<'py, f64>,
    seed: u32,
    face_area: Option<PyReadonlyArray1<'py, f64>>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let x_v = x.as_array();
    let y_v = y.as_array();
    let z_v = z.as_array();
    let anchor_v = anchor.as_array();
    let area_v = face_area.as_ref().map(|a| a.as_array());
    let result = py
        .detach(|| {
            cratermaker_core::surface::turbulence_noise_conserved(
                x_v,
                y_v,
                z_v,
                noise_height,
                noise_width,
                freq,
                pers,
                anchor_v,
                seed,
                area_v,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the haversine distance across each edge between its two connected elements.
#[pyfunction]
pub fn compute_edge_distances<'py>(
    py: Python<'py>,
    edge_connectivity: PyReadonlyArray2<'py, i64>,
    lon: PyReadonlyArray1<'py, f64>,
    lat: PyReadonlyArray1<'py, f64>,
    radius: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let edge_connectivity_v = edge_connectivity.as_array();
    let lon_v = lon.as_array();
    let lat_v = lat.as_array();
    let result = py
        .detach(|| {
            cratermaker_core::surface::compute_edge_distances(
                edge_connectivity_v,
                lon_v,
                lat_v,
                radius,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the Haversine distance between a single point and an array of points on a sphere.
#[pyfunction]
pub fn compute_distances<'py>(
    py: Python<'py>,
    lon1: f64,
    lat1: f64,
    lon2: PyReadonlyArray1<'py, f64>,
    lat2: PyReadonlyArray1<'py, f64>,
    radius: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let lon2_v = lon2.as_array();
    let lat2_v = lat2.as_array();
    let result = py
        .detach(|| cratermaker_core::surface::compute_distances(lon1, lat1, lon2_v, lat2_v, radius))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the initial bearing (forward azimuth in `[0, 2π)` radians) from a fixed point to destination points.
#[pyfunction]
pub fn compute_bearings<'py>(
    py: Python<'py>,
    lon1: f64,
    lat1: f64,
    lon2: PyReadonlyArray1<'py, f64>,
    lat2: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let lon2_v = lon2.as_array();
    let lat2_v = lat2.as_array();
    let result = py
        .detach(|| cratermaker_core::surface::compute_bearings(lon1, lat1, lon2_v, lat2_v))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes destination coordinates `(lon, lat)` in radians given a starting point, distances, and bearings.
#[pyfunction]
pub fn compute_location_from_distance_bearing<'py>(
    py: Python<'py>,
    lon1: f64,
    lat1: f64,
    distances: PyReadonlyArray1<'py, f64>,
    bearings: PyReadonlyArray1<'py, f64>,
    radius: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let distances_v = distances.as_array();
    let bearings_v = bearings.as_array();
    let lonlat2_v = py
        .detach(|| {
            cratermaker_core::surface::compute_location_from_distance_bearing(
                lon1,
                lat1,
                distances_v,
                bearings_v,
                radius,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyArray2::from_owned_array(py, lonlat2_v))
}

/// Resets the radial norm of `(x, y, z)` coordinates to `r`.
#[pyfunction]
pub fn reset_radial_distances<'py>(
    py: Python<'py>,
    x: PyReadonlyArray1<'py, f64>,
    y: PyReadonlyArray1<'py, f64>,
    z: PyReadonlyArray1<'py, f64>,
    r: PyReadonlyArray1<'py, f64>,
) -> PyResult<FloatTriple<'py>> {
    let x_v = x.as_array();
    let y_v = y.as_array();
    let z_v = z.as_array();
    let r_v = r.as_array();
    let (x_out, y_out, z_out) = py
        .detach(|| cratermaker_core::surface::reset_radial_distances(x_v, y_v, z_v, r_v))
        .map_err(to_py_err)?;
    Ok((
        PyArray1::from_owned_array(py, x_out),
        PyArray1::from_owned_array(py, y_out),
        PyArray1::from_owned_array(py, z_out),
    ))
}

/// Extracts rows of a global connectivity array and remaps their values from global to local indices.
#[pyfunction]
pub fn remap_connectivity_to_local<'py>(
    py: Python<'py>,
    connectivity: PyReadonlyArray2<'py, i64>,
    row_indices: PyReadonlyArray1<'py, i64>,
    value_indices: PyReadonlyArray1<'py, i64>,
    total_value_size: usize,
    fill_value: i64,
) -> PyResult<Bound<'py, PyArray2<i64>>> {
    let conn_v = connectivity.as_array();
    let row_v = row_indices.as_array();
    let val_v = value_indices.as_array();
    let result = py
        .detach(|| {
            cratermaker_core::surface::remap_connectivity_to_local(
                conn_v,
                row_v,
                val_v,
                total_value_size,
                fill_value,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyArray2::from_owned_array(py, result))
}

/// Bundles the six global connectivity arrays passed from Python into the cratermaker-core struct.
#[allow(clippy::too_many_arguments)]
fn global_connectivity<'a>(
    face_edge_connectivity: &'a PyReadonlyArray2<'_, i64>,
    face_node_connectivity: &'a PyReadonlyArray2<'_, i64>,
    face_face_connectivity: &'a PyReadonlyArray2<'_, i64>,
    node_face_connectivity: &'a PyReadonlyArray2<'_, i64>,
    edge_face_connectivity: &'a PyReadonlyArray2<'_, i64>,
    edge_node_connectivity: &'a PyReadonlyArray2<'_, i64>,
    n_face: usize,
    n_node: usize,
    n_edge: usize,
    fill_value: i64,
) -> cratermaker_core::surface::GlobalConnectivity<'a> {
    cratermaker_core::surface::GlobalConnectivity {
        face_edge: face_edge_connectivity.as_array(),
        face_node: face_node_connectivity.as_array(),
        face_face: face_face_connectivity.as_array(),
        node_face: node_face_connectivity.as_array(),
        edge_face: edge_face_connectivity.as_array(),
        edge_node: edge_node_connectivity.as_array(),
        n_face,
        n_node,
        n_edge,
        fill_value,
    }
}

/// Determines the global face, node, and edge indices of a local region from its seed faces.
///
/// The edges are those of the seed faces, the faces are the seed faces plus a buffer of every face that shares a face, node, or
/// edge with them, and the nodes are those of all of the faces (including the buffer). Each returned array is sorted and unique,
/// with fill values removed.
///
/// # Returns
///
/// * `(face_indices, node_indices, edge_indices)` as int64 arrays.
#[pyfunction]
#[pyo3(signature = (
    seed_faces, face_edge_connectivity, face_node_connectivity, face_face_connectivity, node_face_connectivity,
    edge_face_connectivity, edge_node_connectivity, n_face, n_node, n_edge, fill_value
))]
#[allow(clippy::too_many_arguments)]
pub fn build_region_indices<'py>(
    py: Python<'py>,
    seed_faces: PyReadonlyArray1<'py, i64>,
    face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_node_connectivity: PyReadonlyArray2<'py, i64>,
    n_face: usize,
    n_node: usize,
    n_edge: usize,
    fill_value: i64,
) -> PyResult<IndexTriple<'py>> {
    let global = global_connectivity(
        &face_edge_connectivity,
        &face_node_connectivity,
        &face_face_connectivity,
        &node_face_connectivity,
        &edge_face_connectivity,
        &edge_node_connectivity,
        n_face,
        n_node,
        n_edge,
        fill_value,
    );
    let seed_v = seed_faces.as_array();
    let (faces, nodes, edges) = py
        .detach(|| cratermaker_core::surface::build_region_indices(seed_v, &global))
        .map_err(to_py_err)?;
    Ok((
        PyArray1::from_vec(py, faces),
        PyArray1::from_vec(py, nodes),
        PyArray1::from_vec(py, edges),
    ))
}

/// Builds all six local connectivity arrays of a region in one call.
///
/// Each output is identical to `remap_connectivity_to_local` applied to the corresponding global connectivity array, with the
/// region's face, node, or edge indices as the rows and the matching index domain as the values.
///
/// # Returns
///
/// * `(face_edge, face_node, face_face, node_face, edge_face, edge_node)` local connectivity arrays.
#[pyfunction]
#[pyo3(signature = (
    face_indices, node_indices, edge_indices, face_edge_connectivity, face_node_connectivity, face_face_connectivity,
    node_face_connectivity, edge_face_connectivity, edge_node_connectivity, n_face, n_node, n_edge, fill_value
))]
#[allow(clippy::too_many_arguments)]
pub fn build_local_connectivity<'py>(
    py: Python<'py>,
    face_indices: PyReadonlyArray1<'py, i64>,
    node_indices: PyReadonlyArray1<'py, i64>,
    edge_indices: PyReadonlyArray1<'py, i64>,
    face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_node_connectivity: PyReadonlyArray2<'py, i64>,
    n_face: usize,
    n_node: usize,
    n_edge: usize,
    fill_value: i64,
) -> PyResult<PyLocalConnectivity<'py>> {
    let global = global_connectivity(
        &face_edge_connectivity,
        &face_node_connectivity,
        &face_face_connectivity,
        &node_face_connectivity,
        &edge_face_connectivity,
        &edge_node_connectivity,
        n_face,
        n_node,
        n_edge,
        fill_value,
    );
    let fi_v = face_indices.as_array();
    let ni_v = node_indices.as_array();
    let ei_v = edge_indices.as_array();
    let local = py
        .detach(|| cratermaker_core::surface::build_local_connectivity(fi_v, ni_v, ei_v, &global))
        .map_err(to_py_err)?;
    Ok(local_connectivity_to_py(py, local))
}

/// Computes great-circle distances and/or initial bearings from origin points to a subset of points given in degrees.
///
/// The points are `(lon[i], lat[i])` for each `i` in `indices` (or all points if `indices` is None). Distances are measured from
/// `distance_origin` and bearings from `bearing_origin`; pass None for either origin to skip that output. The results are
/// identical to converting the points to radians with NumPy and calling `compute_distances` and `compute_bearings`, with the
/// bearings converted back to degrees. If `with_projection` is true (which requires both origins), the projected coordinates
/// `x = distance * sin(bearing)` and `y = distance * cos(bearing)` are also returned.
///
/// # Returns
///
/// * `(distances in m, bearings in degrees in [0, 360), projected x in m, projected y in m)`, each None if not requested.
#[pyfunction]
#[pyo3(signature = (lon, lat, radius, indices=None, distance_origin=None, bearing_origin=None, with_projection=false))]
#[allow(clippy::type_complexity, clippy::too_many_arguments)]
pub fn compute_distances_and_bearings<'py>(
    py: Python<'py>,
    lon: PyReadonlyArray1<'py, f64>,
    lat: PyReadonlyArray1<'py, f64>,
    radius: f64,
    indices: Option<PyReadonlyArray1<'py, i64>>,
    distance_origin: Option<(f64, f64)>,
    bearing_origin: Option<(f64, f64)>,
    with_projection: bool,
) -> PyResult<(
    Option<Bound<'py, PyArray1<f64>>>,
    Option<Bound<'py, PyArray1<f64>>>,
    Option<Bound<'py, PyArray1<f64>>>,
    Option<Bound<'py, PyArray1<f64>>>,
)> {
    let lon_v = lon.as_array();
    let lat_v = lat.as_array();
    let idx_v = indices.as_ref().map(|i| i.as_array());
    let (distances, bearings, proj_x, proj_y) = py
        .detach(|| {
            cratermaker_core::surface::compute_distances_and_bearings(
                lon_v,
                lat_v,
                idx_v,
                distance_origin,
                bearing_origin,
                radius,
                with_projection,
            )
        })
        .map_err(to_py_err)?;
    let to_py = |a: Option<Array1<f64>>| a.map(|a| PyArray1::from_owned_array(py, a));
    Ok((
        to_py(distances),
        to_py(bearings),
        to_py(proj_x),
        to_py(proj_y),
    ))
}

/// Computes the elevation of a mean reference plane fitted to the points within a reference radius of a region's center.
///
/// Points within `reference_radius` are replaced by the elevation of the least-squares plane through them; points outside
/// keep their original elevation. If fewer than 5 points lie within the radius, the original elevations are returned.
///
/// # Arguments
///
/// * `py` - Python interpreter token.
/// * `x` - 1D array of projected x coordinates (meters).
/// * `y` - 1D array of projected y coordinates (meters).
/// * `elevation` - 1D array of elevations (meters).
/// * `distance` - 1D array of radial distances from the region center (meters).
/// * `reference_radius` - Radius of the region used to fit the reference plane (meters).
///
/// # Returns
///
/// A NumPy array of reference elevations, one per input point.
#[pyfunction]
pub fn reference_surface<'py>(
    py: Python<'py>,
    x: PyReadonlyArray1<'py, f64>,
    y: PyReadonlyArray1<'py, f64>,
    elevation: PyReadonlyArray1<'py, f64>,
    distance: PyReadonlyArray1<'py, f64>,
    reference_radius: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let x_v = x.as_array();
    let y_v = y.as_array();
    let el_v = elevation.as_array();
    let dist_v = distance.as_array();
    let result = py
        .detach(|| {
            cratermaker_core::surface::reference_surface(x_v, y_v, el_v, dist_v, reference_radius)
        })
        .map_err(to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Builds region `(face_indices, node_indices, edge_indices)` for a batch of seed-face lists in parallel via Rayon.
#[pyfunction]
#[pyo3(signature = (
    seed_faces_list, face_edge_connectivity, face_node_connectivity, face_face_connectivity, node_face_connectivity,
    edge_face_connectivity, edge_node_connectivity, n_face, n_node, n_edge, fill_value
))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub fn build_region_indices_batch<'py>(
    py: Python<'py>,
    seed_faces_list: Vec<PyReadonlyArray1<'py, i64>>,
    face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_node_connectivity: PyReadonlyArray2<'py, i64>,
    n_face: usize,
    n_node: usize,
    n_edge: usize,
    fill_value: i64,
) -> PyResult<
    Vec<(
        Bound<'py, PyArray1<i64>>,
        Bound<'py, PyArray1<i64>>,
        Bound<'py, PyArray1<i64>>,
    )>,
> {
    let global = global_connectivity(
        &face_edge_connectivity,
        &face_node_connectivity,
        &face_face_connectivity,
        &node_face_connectivity,
        &edge_face_connectivity,
        &edge_node_connectivity,
        n_face,
        n_node,
        n_edge,
        fill_value,
    );
    let seed_views: Vec<_> = seed_faces_list.iter().map(|a| a.as_array()).collect();
    let results = py
        .detach(|| cratermaker_core::surface::build_region_indices_batch(&seed_views, &global))
        .map_err(to_py_err)?;

    Ok(results
        .into_iter()
        .map(|(f, n, e)| {
            (
                PyArray1::from_vec(py, f),
                PyArray1::from_vec(py, n),
                PyArray1::from_vec(py, e),
            )
        })
        .collect())
}

/// Builds local connectivity and face/node distances, bearings, and projections for a batch of regions in parallel via Rayon.
#[pyfunction]
#[pyo3(signature = (
    face_indices_list, node_indices_list, edge_indices_list, origins,
    face_lon, face_lat, node_lon, node_lat, radius,
    face_edge_connectivity, face_node_connectivity, face_face_connectivity, node_face_connectivity,
    edge_face_connectivity, edge_node_connectivity, n_face, n_node, n_edge, fill_value
))]
#[allow(clippy::too_many_arguments)]
pub fn prepare_regions_batch<'py>(
    py: Python<'py>,
    face_indices_list: Vec<PyReadonlyArray1<'py, i64>>,
    node_indices_list: Vec<PyReadonlyArray1<'py, i64>>,
    edge_indices_list: Vec<PyReadonlyArray1<'py, i64>>,
    origins: Vec<(f64, f64)>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    node_lon: PyReadonlyArray1<'py, f64>,
    node_lat: PyReadonlyArray1<'py, f64>,
    radius: f64,
    face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_face_connectivity: PyReadonlyArray2<'py, i64>,
    edge_node_connectivity: PyReadonlyArray2<'py, i64>,
    n_face: usize,
    n_node: usize,
    n_edge: usize,
    fill_value: i64,
) -> PyResult<Vec<PreparedRegion<'py>>> {
    let global = global_connectivity(
        &face_edge_connectivity,
        &face_node_connectivity,
        &face_face_connectivity,
        &node_face_connectivity,
        &edge_face_connectivity,
        &edge_node_connectivity,
        n_face,
        n_node,
        n_edge,
        fill_value,
    );
    let flon = face_lon.as_array();
    let flat = face_lat.as_array();
    let nlon = node_lon.as_array();
    let nlat = node_lat.as_array();
    let fi_views: Vec<_> = face_indices_list.iter().map(|a| a.as_array()).collect();
    let ni_views: Vec<_> = node_indices_list.iter().map(|a| a.as_array()).collect();
    let ei_views: Vec<_> = edge_indices_list.iter().map(|a| a.as_array()).collect();

    let results = py
        .detach(|| {
            cratermaker_core::surface::prepare_regions_batch(
                &fi_views, &ni_views, &ei_views, &origins, flon, flat, nlon, nlat, radius, &global,
            )
        })
        .map_err(to_py_err)?;

    Ok(results
        .into_iter()
        .map(|r| {
            (
                local_connectivity_to_py(py, r.connectivity),
                (
                    PyArray1::from_owned_array(py, r.face_distance),
                    PyArray1::from_owned_array(py, r.face_bearing),
                    PyArray1::from_owned_array(py, r.face_proj_x),
                    PyArray1::from_owned_array(py, r.face_proj_y),
                ),
                (
                    PyArray1::from_owned_array(py, r.node_distance),
                    PyArray1::from_owned_array(py, r.node_bearing),
                    PyArray1::from_owned_array(py, r.node_proj_x),
                    PyArray1::from_owned_array(py, r.node_proj_y),
                ),
            )
        })
        .collect())
}

/// Shoot `n` vertices `(poly_lon_deg, poly_lat_deg)` of a geodesic crater-rim ellipse in Rust.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn geodesic_ellipse_lonlat<'py>(
    py: Python<'py>,
    lon_deg: f64,
    lat_deg: f64,
    semimajor_m: f64,
    semiminor_m: f64,
    orientation_deg: f64,
    radius_m: f64,
    n: usize,
) -> (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>) {
    let (lons, lats) = py.detach(|| {
        cratermaker_core::surface::geodesic_ellipse_lonlat(
            lon_deg,
            lat_deg,
            semimajor_m,
            semiminor_m,
            orientation_deg,
            radius_m,
            n,
        )
    });
    (PyArray1::from_vec(py, lons), PyArray1::from_vec(py, lats))
}

/// Normalize `(lon_deg, lat_deg)` so longitude lies in `[-180, 180)` and latitude lies in `[-90, 90]`.
#[pyfunction]
pub fn normalize_coords(lon_deg: f64, lat_deg: f64) -> (f64, f64) {
    cratermaker_core::surface::normalize_coords_deg_one(lon_deg, lat_deg)
}

/// Convert arrays of `(lon_deg, lat_deg)` (degrees) and `elevation` (m) on a sphere of `surface_radius` (m)
/// into an `(n, 3)` Cartesian coordinate array `[x, y, z]` (m).
#[pyfunction]
#[pyo3(signature = (lon_deg, lat_deg, elevation, surface_radius, extra_offset=None, offset_scale=0.0))]
pub fn lonlat_elev_to_xyz<'py>(
    py: Python<'py>,
    lon_deg: PyReadonlyArray1<'py, f64>,
    lat_deg: PyReadonlyArray1<'py, f64>,
    elevation: PyReadonlyArray1<'py, f64>,
    surface_radius: f64,
    extra_offset: Option<PyReadonlyArray1<'py, f64>>,
    offset_scale: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let lon_s = lon_deg.as_slice()?;
    let lat_s = lat_deg.as_slice()?;
    let elev_s = elevation.as_slice()?;
    let off_s = match &extra_offset {
        Some(a) => Some((a.as_slice()?, offset_scale)),
        None => None,
    };
    let pts = py
        .detach(|| {
            cratermaker_core::surface::lonlat_elev_to_xyz(
                lon_s,
                lat_s,
                elev_s,
                surface_radius,
                off_s,
            )
        })
        .map_err(to_py_err)?;
    let n = pts.len();
    let mut flat = Vec::with_capacity(n * 3);
    for p in pts {
        flat.extend_from_slice(&p);
    }
    let arr = numpy::ndarray::Array2::from_shape_vec((n, 3), flat)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(PyArray2::from_owned_array(py, arr))
}

/// Compute `(lon_min, lon_max, lat_min, lat_max)` in degrees bounding a circular region of `region_radius_m` on `body_radius_m`.
#[pyfunction]
pub fn location_extents_deg(
    lon_deg: f64,
    lat_deg: f64,
    region_radius_m: f64,
    body_radius_m: f64,
) -> (f64, f64, f64, f64) {
    cratermaker_core::surface::location_extents_deg(
        lon_deg,
        lat_deg,
        region_radius_m,
        body_radius_m,
    )
}

/// URL of the cylindrical LOLA or SLDEM2015 file at `pds_file_resolution` pixels per degree containing `location` (`dem_src` is `"sldem"` or `"ldem"`).
#[pyfunction]
#[pyo3(signature = (pds_file_resolution, location, boundary_offset = (0, 0), dem_src = "sldem"))]
pub fn lola_cylindrical_url(
    pds_file_resolution: u32,
    location: (f64, f64),
    boundary_offset: (i32, i32),
    dem_src: &str,
) -> PyResult<String> {
    use cratermaker_core::surface::lola::LolaDemSource;
    let src = match dem_src {
        "sldem" => LolaDemSource::Sldem,
        "ldem" => LolaDemSource::Ldem,
        _ => {
            return Err(PyErr::new::<PyValueError, _>(
                "invalid dem_src. Must be 'sldem' or 'ldem'",
            ));
        }
    };
    cratermaker_core::surface::lola::lola_cylindrical_url(
        pds_file_resolution,
        location,
        boundary_offset,
        src,
    )
    .map_err(to_py_err)
}

/// Cylindrical LOLA/SLDEM2015 files covering a region at the resolution closest to `resolution` pixels per degree: `(urls, pix_m)`.
#[pyfunction]
pub fn lola_cylindrical_files(
    resolution: f64,
    lat_range: (f64, f64),
    lon_range: (f64, f64),
) -> PyResult<(Vec<String>, f64)> {
    cratermaker_core::surface::lola::lola_cylindrical_files(resolution, lat_range, lon_range)
        .map_err(to_py_err)
}

/// The polar LOLA file covering `lat_range` at the resolution closest to `resolution` m per pixel: `(urls, pix_m)`.
#[pyfunction]
pub fn lola_polar_files(resolution: f64, lat_range: (f64, f64)) -> PyResult<(Vec<String>, f64)> {
    cratermaker_core::surface::lola::lola_polar_files(resolution, lat_range).map_err(to_py_err)
}

/// LOLA/SLDEM2015 files covering a region at about `pix` m per pixel: `(urls, pix_m)`.
#[pyfunction]
pub fn lola_dem_file_list(
    pix: f64,
    lat_range: (f64, f64),
    lon_range: (f64, f64),
) -> PyResult<(Vec<String>, f64)> {
    cratermaker_core::surface::lola::lola_dem_file_list(pix, lat_range, lon_range)
        .map_err(to_py_err)
}

/// The global LOLA DEM used for the superdomain of a DataSurface when none is given.
#[pyfunction]
pub fn default_superdomain_dem_url(
    superdomain_scale_factor: f64,
    pix: f64,
    target_radius: f64,
) -> PyResult<String> {
    cratermaker_core::surface::lola::default_superdomain_dem_url(
        superdomain_scale_factor,
        pix,
        target_radius,
    )
    .map_err(to_py_err)
}

/// Partition mesh faces into dyadic area bins in a single O(N) pass, returning `(bin_indices, bin_area, bin_argmin, bin_argmax)`.
#[pyfunction]
#[allow(clippy::type_complexity)]
pub fn compute_face_bins<'py>(
    py: Python<'py>,
    face_area: PyReadonlyArray1<'py, f64>,
) -> PyResult<(
    Vec<Bound<'py, PyArray1<i64>>>,
    Vec<f64>,
    Vec<usize>,
    Vec<usize>,
)> {
    let slice = face_area.as_slice()?;
    let (indices, areas, argmin, argmax) =
        py.detach(|| cratermaker_core::surface::compute_face_bins(slice));
    let py_indices = indices
        .into_iter()
        .map(|v| PyArray1::from_vec(py, v))
        .collect();
    Ok((py_indices, areas, argmin, argmax))
}

/// Extracts a 1D cross-section slice along `bearing_deg` from projected local face coordinates,
/// returning `(distance, local_face_indices, global_face_indices)`.
#[pyfunction]
#[pyo3(signature = (face_proj_x, face_proj_y, bearing_deg=90.0, half_width=1.0, max_distance=None, face_indices=None))]
#[allow(clippy::type_complexity)]
pub fn extract_slice<'py>(
    py: Python<'py>,
    face_proj_x: PyReadonlyArray1<'py, f64>,
    face_proj_y: PyReadonlyArray1<'py, f64>,
    bearing_deg: f64,
    half_width: f64,
    max_distance: Option<f64>,
    face_indices: Option<PyReadonlyArray1<'py, i64>>,
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray1<i64>>,
)> {
    let px = face_proj_x.as_slice()?;
    let py_arr = face_proj_y.as_slice()?;
    let fi_slice = face_indices.as_ref().map(|a| a.as_slice()).transpose()?;
    let selection = py
        .detach(|| {
            cratermaker_core::surface::extract_slice(
                px,
                py_arr,
                fi_slice,
                bearing_deg,
                half_width,
                max_distance,
            )
        })
        .map_err(to_py_err)?;
    Ok((
        PyArray1::from_vec(py, selection.distance),
        PyArray1::from_vec(py, selection.local_indices),
        PyArray1::from_vec(py, selection.global_indices),
    ))
}

/// Expand seed faces into `(face_indices, node_indices, edge_indices)` directly from a [`PySurfaceGridHandle`].
#[pyfunction]
pub fn build_region_indices_from_handle<'py>(
    py: Python<'py>,
    handle: &PySurfaceGridHandle,
    seed_faces: PyReadonlyArray1<'py, i64>,
) -> PyResult<IndexTriple<'py>> {
    let seed_v = seed_faces.as_array();
    let (faces, nodes, edges) = py
        .detach(|| {
            let global = handle.grid.global_connectivity();
            cratermaker_core::surface::build_region_indices(seed_v, &global)
        })
        .map_err(to_py_err)?;
    Ok((
        PyArray1::from_vec(py, faces),
        PyArray1::from_vec(py, nodes),
        PyArray1::from_vec(py, edges),
    ))
}

/// Build all 6 local connectivity arrays directly from a [`PySurfaceGridHandle`].
#[pyfunction]
pub fn build_local_connectivity_from_handle<'py>(
    py: Python<'py>,
    handle: &PySurfaceGridHandle,
    face_indices: PyReadonlyArray1<'py, i64>,
    node_indices: PyReadonlyArray1<'py, i64>,
    edge_indices: PyReadonlyArray1<'py, i64>,
) -> PyResult<PyLocalConnectivity<'py>> {
    let fi_v = face_indices.as_array();
    let ni_v = node_indices.as_array();
    let ei_v = edge_indices.as_array();
    let local = py
        .detach(|| {
            let global = handle.grid.global_connectivity();
            cratermaker_core::surface::build_local_connectivity(fi_v, ni_v, ei_v, &global)
        })
        .map_err(to_py_err)?;
    Ok(local_connectivity_to_py(py, local))
}

/// Validate/normalize `locations`, query spherical-cap seed faces on `handle`, and expand buffered
/// `(face, node, edge)` indices in a single parallel Rust FFI call.
///
/// Each element in the returned list is `((norm_lon, norm_lat), kind, indices)` where `kind` is:
/// - `0`: empty region (`None`)
/// - `1`: full sphere (`indices` is `None`; caller uses global indices)
/// - `2`: local subset (`indices` is `Some((face_indices, node_indices, edge_indices))`)
#[pyfunction]
#[pyo3(signature = (handle, locations, region_radii, radius, at_least_one_face=false))]
#[allow(clippy::type_complexity)]
pub fn extract_region_indices_from_handle<'py>(
    py: Python<'py>,
    handle: &PySurfaceGridHandle,
    locations: Vec<(f64, f64)>,
    region_radii: Vec<f64>,
    radius: f64,
    at_least_one_face: bool,
) -> PyResult<Vec<((f64, f64), u8, Option<IndexTriple<'py>>)>> {
    let results = py
        .detach(|| {
            let kdtree = handle.face_kdtree();
            extract_region_indices_batch(
                &handle.grid,
                kdtree,
                &locations,
                &region_radii,
                radius,
                at_least_one_face,
            )
        })
        .map_err(to_py_err)?;

    Ok(results
        .into_iter()
        .map(|(loc, res)| match res {
            ExtractedRegionIndices::Empty => (loc, 0u8, None),
            ExtractedRegionIndices::Full => (loc, 1u8, None),
            ExtractedRegionIndices::Local((f, n, e)) => (
                loc,
                2u8,
                Some((
                    PyArray1::from_vec(py, f),
                    PyArray1::from_vec(py, n),
                    PyArray1::from_vec(py, e),
                )),
            ),
        })
        .collect())
}

/// Prepare local connectivity, projected distances/bearings, AND sliced geometric metrics
/// (`face_area`, `face_lon`, `face_lat`, `edge_length`, `edge_face_distance`) for a batch of
/// regions directly from a [`PySurfaceGridHandle`].
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn prepare_regions_from_handle<'py>(
    py: Python<'py>,
    handle: &PySurfaceGridHandle,
    face_indices_list: Vec<PyReadonlyArray1<'py, i64>>,
    node_indices_list: Vec<PyReadonlyArray1<'py, i64>>,
    edge_indices_list: Vec<PyReadonlyArray1<'py, i64>>,
    origins: Vec<(f64, f64)>,
    radius: f64,
) -> PyResult<Vec<PreparedRegionWithMetrics<'py>>> {
    let fi_views: Vec<_> = face_indices_list.iter().map(|a| a.as_array()).collect();
    let ni_views: Vec<_> = node_indices_list.iter().map(|a| a.as_array()).collect();
    let ei_views: Vec<_> = edge_indices_list.iter().map(|a| a.as_array()).collect();

    let results = py
        .detach(|| {
            let metrics = handle.metrics_for_radius(radius);
            prepare_regions_with_metrics_batch(
                &handle.grid,
                &fi_views,
                &ni_views,
                &ei_views,
                &origins,
                radius,
                metrics.face_area_m2.view(),
                metrics.edge_length_m.view(),
                metrics.edge_face_distance_m.view(),
            )
        })
        .map_err(to_py_err)?;

    Ok(results
        .into_iter()
        .map(|pm| {
            let r = pm.region;
            (
                local_connectivity_to_py(py, r.connectivity),
                (
                    PyArray1::from_owned_array(py, r.face_distance),
                    PyArray1::from_owned_array(py, r.face_bearing),
                    PyArray1::from_owned_array(py, r.face_proj_x),
                    PyArray1::from_owned_array(py, r.face_proj_y),
                ),
                (
                    PyArray1::from_owned_array(py, r.node_distance),
                    PyArray1::from_owned_array(py, r.node_bearing),
                    PyArray1::from_owned_array(py, r.node_proj_x),
                    PyArray1::from_owned_array(py, r.node_proj_y),
                ),
                (
                    PyArray1::from_owned_array(py, pm.face_area),
                    PyArray1::from_owned_array(py, pm.face_lon),
                    PyArray1::from_owned_array(py, pm.face_lat),
                    PyArray1::from_owned_array(py, pm.edge_length),
                    PyArray1::from_owned_array(py, pm.edge_face_distance),
                ),
            )
        })
        .collect())
}
