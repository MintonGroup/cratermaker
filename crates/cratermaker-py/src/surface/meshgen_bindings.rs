use crate::convert::to_py_err;
use crate::morphology::form_crater_bindings::parse_degradation_params;
use crate::scaling::scaling_bindings::PyFinalScaling;
use cratermaker_components::surface::hull::build_spherical_voronoi as build_voronoi_rs;
use cratermaker_components::surface::kdtree::SphericalKDTree;
use cratermaker_components::surface::meshgen::{
    build_hireslocal_face_distribution as build_hireslocal_rs,
    build_icosphere_voronoi as build_ico_rs,
    build_spherical_voronoi_from_hull as build_voronoi_hull_rs,
    build_superdomain_rings as build_rings_rs,
    distribute_points_deserno as distribute_rs,
    fit_superdomain_parameters as fit_superdomain_rs,
    merge_coincident_nodes as merge_nodes_rs,
    rotate_point_cloud_from_north_pole as rotate_pts_rs,
    superdomain_pix as superdomain_pix_rs,
};
use numpy::ndarray::Array2;
use numpy::{PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashMap;

type VoronoiMesh<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray2<i64>>,
);

/// Build the spherical Voronoi dual mesh from unit-sphere points `(n_face, 3)` and
/// `ConvexHull` simplices `(n_tri, 3)`, optionally merging coincident Voronoi vertices
/// within `merge_tolerance` (unit-sphere chord distance).
///
/// Returns `(node_lon_deg, node_lat_deg, face_node_connectivity)` with shapes
/// `(n_node,)`, `(n_node,)`, and `(n_face, n_max_corners)` padded with `fill_value`.
#[pyfunction]
pub fn build_spherical_voronoi_from_hull<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    simplices: PyReadonlyArray2<'py, i32>,
    merge_tolerance: f64,
    fill_value: i64,
) -> PyResult<VoronoiMesh<'py>> {
    let pts_arr = points.as_array();
    let simp_arr = simplices.as_array();
    if pts_arr.ncols() != 3 {
        return Err(PyValueError::new_err("points must have shape (n_face, 3)"));
    }
    if simp_arr.ncols() != 3 {
        return Err(PyValueError::new_err("simplices must have shape (n_tri, 3)"));
    }
    let pts_cow = pts_arr.as_standard_layout();
    let pts_slice = pts_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("points must be contiguous"))?;
    let simp_cow = simp_arr.as_standard_layout();
    let simp_slice = simp_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("simplices must be contiguous"))?;

    let pts_vec: Vec<[f64; 3]> = pts_slice.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
    let simp_vec: Vec<[i32; 3]> = simp_slice.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();

    let mesh = py.detach(|| build_voronoi_hull_rs(&pts_vec, &simp_vec, merge_tolerance, fill_value));
    let conn = Array2::from_shape_vec((mesh.n_face, mesh.n_max_corners), mesh.face_node_connectivity)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((
        PyArray1::from_vec(py, mesh.node_lon),
        PyArray1::from_vec(py, mesh.node_lat),
        PyArray2::from_owned_array(py, conn),
    ))
}

/// Build an exact analytical spherical Voronoi dual mesh for an icosphere at `gridlevel`.
///
/// Returns `(node_lon_deg, node_lat_deg, face_node_connectivity)` with shape
/// `(n_node,)`, `(n_node,)`, and `(n_face, 6)` padded with `fill_value`.
#[pyfunction]
pub fn build_icosphere_voronoi<'py>(
    py: Python<'py>,
    gridlevel: usize,
    fill_value: i64,
) -> PyResult<VoronoiMesh<'py>> {
    let mesh = py.detach(|| build_ico_rs(gridlevel, fill_value));
    let conn = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((
        PyArray1::from_vec(py, mesh.node_lon),
        PyArray1::from_vec(py, mesh.node_lat),
        PyArray2::from_owned_array(py, conn),
    ))
}

/// Distribute equidistributed points on a sphere using Deserno (2004), returning a `(3, n)` array.
#[pyfunction]
#[pyo3(signature = (distance, radius=1.0, lon_range=(-180.0, 180.0), lat_range=(-90.0, 90.0)))]
pub fn distribute_points_deserno<'py>(
    py: Python<'py>,
    distance: f64,
    radius: f64,
    lon_range: (f64, f64),
    lat_range: (f64, f64),
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let (xs, ys, zs) = py.detach(|| distribute_rs(distance, radius, lon_range, lat_range));
    let n = xs.len();
    let mut flat = Vec::with_capacity(3 * n);
    flat.extend_from_slice(&xs);
    flat.extend_from_slice(&ys);
    flat.extend_from_slice(&zs);
    let arr = Array2::from_shape_vec((3, n), flat)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(PyArray2::from_owned_array(py, arr))
}

/// Merge coincident nodes within `tolerance` (unit-sphere chord distance).
///
/// Returns `None` if no nodes need merging, otherwise `(node_lon, node_lat, face_node_connectivity)`.
#[pyfunction]
pub fn merge_coincident_nodes<'py>(
    py: Python<'py>,
    node_lon: PyReadonlyArray1<'py, f64>,
    node_lat: PyReadonlyArray1<'py, f64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    tolerance: f64,
    fill_value: i64,
) -> PyResult<Option<VoronoiMesh<'py>>> {
    let lon_s = node_lon.as_slice()?;
    let lat_s = node_lat.as_slice()?;
    let conn_arr = face_node_connectivity.as_array();
    let (n_face, n_cols) = (conn_arr.nrows(), conn_arr.ncols());
    let conn_cow = conn_arr.as_standard_layout();
    let conn_s = conn_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("face_node_connectivity must be contiguous"))?;

    let merged =
        py.detach(|| merge_nodes_rs(lon_s, lat_s, conn_s, n_face, n_cols, tolerance, fill_value));
    match merged {
        None => Ok(None),
        Some((kept_lon, kept_lat, compact, max_corners)) => {
            let arr = Array2::from_shape_vec((n_face, max_corners), compact)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
            Ok(Some((
                PyArray1::from_vec(py, kept_lon),
                PyArray1::from_vec(py, kept_lat),
                PyArray2::from_owned_array(py, arr),
            )))
        }
    }
}

/// Fast Rust 3D unit-sphere KD-tree for nearest-neighbor and spherical-cap radius queries.
#[pyclass(name = "SphericalKDTree", module = "cratermaker.bindings.surface_bindings")]
pub struct PySphericalKDTree {
    inner: SphericalKDTree,
}

#[pymethods]
impl PySphericalKDTree {
    #[new]
    #[pyo3(signature = (x, y, z, radius=1.0))]
    pub fn new(
        py: Python<'_>,
        x: PyReadonlyArray1<'_, f64>,
        y: PyReadonlyArray1<'_, f64>,
        z: PyReadonlyArray1<'_, f64>,
        radius: f64,
    ) -> PyResult<Self> {
        let xs = x.as_slice()?;
        let ys = y.as_slice()?;
        let zs = z.as_slice()?;
        if xs.len() != ys.len() || xs.len() != zs.len() {
            return Err(PyValueError::new_err("x, y, z must have equal length"));
        }
        let inner = py.detach(|| SphericalKDTree::from_xyz(xs, ys, zs, radius));
        Ok(Self { inner })
    }

    pub fn query_nearest(&self, lon_deg: f64, lat_deg: f64) -> i64 {
        self.inner.query_nearest(lon_deg, lat_deg)
    }

    pub fn query_radius<'py>(
        &self,
        py: Python<'py>,
        lon_deg: f64,
        lat_deg: f64,
        angle_rad: f64,
    ) -> Bound<'py, PyArray1<i64>> {
        let out = self.inner.query_radius(lon_deg, lat_deg, angle_rad);
        PyArray1::from_vec(py, out)
    }

    pub fn query_nearest_many<'py>(
        &self,
        py: Python<'py>,
        lons_deg: PyReadonlyArray1<'py, f64>,
        lats_deg: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<i64>>> {
        let lo = lons_deg.as_slice()?;
        let la = lats_deg.as_slice()?;
        if lo.len() != la.len() {
            return Err(PyValueError::new_err("lons and lats must have equal length"));
        }
        let out = py.detach(|| self.inner.query_nearest_many(lo, la));
        Ok(PyArray1::from_vec(py, out))
    }
}

/// Build the spherical Voronoi dual mesh directly from unit-sphere points `(n_face, 3)` in pure Rust.
#[pyfunction]
pub fn build_spherical_voronoi<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    merge_tolerance: f64,
    fill_value: i64,
) -> PyResult<VoronoiMesh<'py>> {
    let pts_arr = points.as_array();
    if pts_arr.ncols() != 3 {
        return Err(PyValueError::new_err("points must have shape (n_face, 3)"));
    }
    let pts_cow = pts_arr.as_standard_layout();
    let pts_slice = pts_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("points must be contiguous"))?;
    let pts_vec: Vec<[f64; 3]> = pts_slice.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();

    let mesh = py
        .detach(|| build_voronoi_rs(&pts_vec, merge_tolerance, fill_value))
        .map_err(to_py_err)?;
    let conn = Array2::from_shape_vec((mesh.n_face, mesh.n_max_corners), mesh.face_node_connectivity)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((
        PyArray1::from_vec(py, mesh.node_lon),
        PyArray1::from_vec(py, mesh.node_lat),
        PyArray2::from_owned_array(py, conn),
    ))
}

/// Evaluate the `HiResLocalSurface` superdomain effective cell size at distance `r` (m).
#[pyfunction]
pub fn superdomain_pix(r: f64, pix: f64, local_radius: f64, slope: f64, exponent: f64) -> f64 {
    superdomain_pix_rs(r, pix, local_radius, slope, exponent)
}

/// Fit `(slope, exponent)` for `HiResLocalSurface` superdomain sizing in Rust.
#[pyfunction]
#[pyo3(signature = (target_radius, pix, transition_nominal, scaling=None, fe=None, degradation_params=None))]
pub fn fit_superdomain_parameters(
    py: Python<'_>,
    target_radius: f64,
    pix: f64,
    transition_nominal: f64,
    scaling: Option<&PyFinalScaling>,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
) -> PyResult<(f64, f64)> {
    let fe_val = fe.unwrap_or(cratermaker_components::morphology::basicmoon::DEFAULT_DEGRADATION_FE);
    let deg = parse_degradation_params(Some(fe_val), degradation_params.as_ref())?;
    let sc_ref = scaling.map(|s| &s.inner);
    Ok(py.detach(|| fit_superdomain_rs(target_radius, pix, transition_nominal, sc_ref, fe_val, &deg)))
}

/// Rotate an `(N, 3)` point cloud from `[0, 0, 1]` to `(lon_deg, lat_deg)` in Rust.
#[pyfunction]
pub fn rotate_point_cloud<'py>(
    py: Python<'py>,
    points: PyReadonlyArray2<'py, f64>,
    lon_deg: f64,
    lat_deg: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let arr = points.as_array();
    if arr.ncols() != 3 {
        return Err(PyValueError::new_err("points must have shape (N, 3)"));
    }
    let cow = arr.as_standard_layout();
    let sl = cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("points must be contiguous"))?;
    let pts: Vec<[f64; 3]> = sl.chunks_exact(3).map(|c| [c[0], c[1], c[2]]).collect();
    let rot = py.detach(|| rotate_pts_rs(&pts, lon_deg, lat_deg));
    let mut flat = Vec::with_capacity(rot.len() * 3);
    for p in rot {
        flat.extend_from_slice(&p);
    }
    let out = Array2::from_shape_vec((pts.len(), 3), flat)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(PyArray2::from_owned_array(py, out))
}

/// Generate `(n_interior, n_exterior, points_3xN)` for `HiResLocalSurface` in Rust.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn build_hireslocal_face_distribution<'py>(
    py: Python<'py>,
    pix: f64,
    local_radius: f64,
    target_radius: f64,
    local_lon_deg: f64,
    local_lat_deg: f64,
    slope: f64,
    exponent: f64,
) -> PyResult<(usize, usize, Bound<'py, PyArray2<f64>>)> {
    let (n_int, n_ext, rotated) = py
        .detach(|| {
            build_hireslocal_rs(
                pix,
                local_radius,
                target_radius,
                local_lon_deg,
                local_lat_deg,
                slope,
                exponent,
            )
        })
        .map_err(to_py_err)?;
    let n = rotated.len();
    let mut flat = vec![0.0_f64; 3 * n];
    for (i, p) in rotated.into_iter().enumerate() {
        flat[i] = p[0];
        flat[n + i] = p[1];
        flat[2 * n + i] = p[2];
    }
    let arr = Array2::from_shape_vec((3, n), flat)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok((n_int, n_ext, PyArray2::from_owned_array(py, arr)))
}

/// Generate staggered concentric superdomain rings `(N, 3)` on the unit sphere from `theta_start` to `pi`.
#[pyfunction]
pub fn build_superdomain_rings<'py>(
    py: Python<'py>,
    theta_start: f64,
    pix: f64,
    local_radius: f64,
    target_radius: f64,
    slope: f64,
    exponent: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let rings = py.detach(|| {
        build_rings_rs(
            theta_start,
            pix,
            local_radius,
            target_radius,
            slope,
            exponent,
        )
    });
    let n = rings.len();
    let mut flat = Vec::with_capacity(n * 3);
    for p in rings {
        flat.extend_from_slice(&p);
    }
    let arr = Array2::from_shape_vec((n, 3), flat)
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
    Ok(PyArray2::from_owned_array(py, arr))
}
