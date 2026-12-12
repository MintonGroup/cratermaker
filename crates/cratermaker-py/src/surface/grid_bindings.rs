//! Python bindings for the Rust surface grid (`SurfaceGrid`) and its `grid.zarr` store.

use crate::convert::{attrs_from_py, attrs_to_py, detach_cancellable, to_py_err};
use cratermaker_core::simulation::FaceBinPartition;
use cratermaker_core::surface::LocalSurfaceView;
use cratermaker_core::surface::diffusion::DiffusionTopology;
use cratermaker_core::surface::grid::{
    GridRegion, SurfaceGrid, read_grid_attrs as read_attrs_rs, read_grid_region as read_region_rs,
    read_grid_region_sizes as read_region_sizes_rs, read_grid_store as read_store_rs,
    write_grid_region as write_region_rs, write_grid_store as write_store_rs,
};
use cratermaker_core::surface::kdtree::SphericalKDTree;
use numpy::ndarray::{Array1, Array2};
use numpy::{
    Element, IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2,
    PyUntypedArrayMethods, npyffi,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::PathBuf;
use std::sync::{Arc, OnceLock, RwLock};

/// Cached physical metrics and global [`DiffusionTopology`] keyed by planetary `radius_m`.
pub struct RadiusMetrics {
    pub radius_bits: u64,
    pub radius_m: f64,
    pub face_area_m2: Array1<f64>,
    pub edge_length_m: Array1<f64>,
    pub edge_face_distance_m: Array1<f64>,
    topology: OnceLock<Arc<DiffusionTopology>>,
    face_bins: OnceLock<Arc<FaceBinPartition>>,
}

impl RadiusMetrics {
    pub fn build(grid: &SurfaceGrid, radius_m: f64) -> Self {
        Self {
            radius_bits: radius_m.to_bits(),
            radius_m,
            face_area_m2: grid.compute_face_area_m2(radius_m),
            edge_length_m: grid.compute_edge_length_m(radius_m),
            edge_face_distance_m: grid.compute_edge_face_distance_m(radius_m),
            topology: OnceLock::new(),
            face_bins: OnceLock::new(),
        }
    }

    /// Borrow a [`LocalSurfaceView`] over the entire mesh using `face_elevation`.
    #[inline]
    pub fn as_global_view<'a>(
        &'a self,
        grid: &'a SurfaceGrid,
        face_elevation: numpy::ndarray::ArrayView1<'a, f64>,
    ) -> LocalSurfaceView<'a> {
        LocalSurfaceView {
            n_face: grid.n_face,
            face_area: self.face_area_m2.view(),
            face_elevation,
            face_indices: None,
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            n_node: grid.n_node,
            edge_length: self.edge_length_m.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
            edge_face_distance: self.edge_face_distance_m.view(),
            face_bearing: None,
            location: None,
        }
    }

    /// Return (building once if needed) the global [`DiffusionTopology`] for this radius.
    pub fn topology(&self, grid: &SurfaceGrid) -> &Arc<DiffusionTopology> {
        self.topology.get_or_init(|| {
            let dummy_elev = Array1::<f64>::zeros(0);
            let view = self.as_global_view(grid, dummy_elev.view());
            Arc::new(DiffusionTopology::new(&view))
        })
    }

    /// Return (building once if needed) the cached [`FaceBinPartition`] for this radius.
    pub fn face_bins(&self) -> &Arc<FaceBinPartition> {
        self.face_bins.get_or_init(|| {
            Arc::new(FaceBinPartition::from_face_area(
                self.face_area_m2.as_slice().unwrap_or(&[]),
            ))
        })
    }
}

/// Python-heap owner keeping an `Arc<RadiusMetrics>` alive for zero-copy NumPy array borrows.
#[pyclass]
struct PyRadiusMetricsOwner {
    metrics: Arc<RadiusMetrics>,
}

/// Borrow an immutable 1D `ndarray::Array1<T>` as a read-only zero-copy `PyArray1<T>` tied to `container`.
#[inline]
fn borrow_ro_1d<'py, T: Element>(
    arr: &Array1<T>,
    container: &Bound<'py, PyAny>,
) -> Bound<'py, PyArray1<T>> {
    // SAFETY: `arr` lives inside an immutable `Arc` owned by `container` on the Python heap,
    // and clearing `NPY_ARRAY_WRITEABLE` prevents Python from mutating the shared buffer.
    unsafe {
        let py_arr = PyArray1::borrow_from_array(arr, container.clone());
        (*py_arr.as_array_ptr()).flags &= !npyffi::NPY_ARRAY_WRITEABLE;
        py_arr
    }
}

/// Borrow an immutable 2D `ndarray::Array2<T>` as a read-only zero-copy `PyArray2<T>` tied to `container`.
#[inline]
fn borrow_ro_2d<'py, T: Element>(
    arr: &Array2<T>,
    container: &Bound<'py, PyAny>,
) -> Bound<'py, PyArray2<T>> {
    // SAFETY: `arr` lives inside an immutable `Arc` owned by `container` on the Python heap,
    // and clearing `NPY_ARRAY_WRITEABLE` prevents Python from mutating the shared buffer.
    unsafe {
        let py_arr = PyArray2::borrow_from_array(arr, container.clone());
        (*py_arr.as_array_ptr()).flags &= !npyffi::NPY_ARRAY_WRITEABLE;
        py_arr
    }
}

/// Persistent Rust handle owning `Arc<SurfaceGrid>`, lazy face/node KD-trees, and radius-keyed metrics/topology.
#[pyclass(
    name = "SurfaceGridHandle",
    module = "cratermaker.bindings.surface_bindings"
)]
pub struct PySurfaceGridHandle {
    pub grid: Arc<SurfaceGrid>,
    face_kdtree: OnceLock<SphericalKDTree>,
    node_kdtree: OnceLock<SphericalKDTree>,
    metrics: RwLock<Option<Arc<RadiusMetrics>>>,
}

impl PySurfaceGridHandle {
    pub fn from_arc(grid: Arc<SurfaceGrid>) -> Self {
        Self {
            grid,
            face_kdtree: OnceLock::new(),
            node_kdtree: OnceLock::new(),
            metrics: RwLock::new(None),
        }
    }

    #[inline]
    pub fn face_kdtree(&self) -> &SphericalKDTree {
        self.face_kdtree
            .get_or_init(|| self.grid.build_face_kdtree())
    }

    #[inline]
    pub fn node_kdtree(&self) -> &SphericalKDTree {
        self.node_kdtree
            .get_or_init(|| self.grid.build_node_kdtree())
    }

    pub fn metrics_for_radius(&self, radius_m: f64) -> Arc<RadiusMetrics> {
        let bits = radius_m.to_bits();
        if let Ok(guard) = self.metrics.read()
            && let Some(ref m) = *guard
            && m.radius_bits == bits
        {
            return Arc::clone(m);
        }
        let built = Arc::new(RadiusMetrics::build(&self.grid, radius_m));
        if let Ok(mut guard) = self.metrics.write() {
            *guard = Some(Arc::clone(&built));
        }
        built
    }
}

#[pymethods]
impl PySurfaceGridHandle {
    /// Construct a [`PySurfaceGridHandle`] directly from mesh topology arrays.
    #[new]
    pub fn new<'py>(
        py: Python<'py>,
        node_lon: PyReadonlyArray1<'py, f64>,
        node_lat: PyReadonlyArray1<'py, f64>,
        face_node_connectivity: PyReadonlyArray2<'py, i64>,
    ) -> PyResult<Self> {
        let (lon, lat, fnc) = (
            node_lon.as_array().to_owned(),
            node_lat.as_array().to_owned(),
            face_node_connectivity.as_array().to_owned(),
        );
        let grid = detach_cancellable(py, |cancel| {
            SurfaceGrid::from_topology_cancellable(lon, lat, fnc, Some(cancel))
        })?;
        Ok(Self::from_arc(Arc::new(grid)))
    }

    #[getter]
    pub fn n_node(&self) -> usize {
        self.grid.n_node
    }

    #[getter]
    pub fn n_face(&self) -> usize {
        self.grid.n_face
    }

    #[getter]
    pub fn n_edge(&self) -> usize {
        self.grid.n_edge
    }

    /// Physical face areas (`m^2`) for `radius`, cached on the handle (zero-copy read-only view).
    pub fn face_area<'py>(
        &self,
        py: Python<'py>,
        radius: f64,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let m = py.detach(|| self.metrics_for_radius(radius));
        let owner = Bound::new(py, PyRadiusMetricsOwner { metrics: m })?;
        Ok(borrow_ro_1d(
            &owner.borrow().metrics.face_area_m2,
            owner.as_any(),
        ))
    }

    /// Physical edge lengths (`m`) for `radius`, cached on the handle (zero-copy read-only view).
    pub fn edge_length<'py>(
        &self,
        py: Python<'py>,
        radius: f64,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let m = py.detach(|| self.metrics_for_radius(radius));
        let owner = Bound::new(py, PyRadiusMetricsOwner { metrics: m })?;
        Ok(borrow_ro_1d(
            &owner.borrow().metrics.edge_length_m,
            owner.as_any(),
        ))
    }

    /// Physical face-center distances across each edge (`m`) for `radius`, cached on the handle (zero-copy read-only view).
    pub fn edge_face_distance<'py>(
        &self,
        py: Python<'py>,
        radius: f64,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let m = py.detach(|| self.metrics_for_radius(radius));
        let owner = Bound::new(py, PyRadiusMetricsOwner { metrics: m })?;
        Ok(borrow_ro_1d(
            &owner.borrow().metrics.edge_face_distance_m,
            owner.as_any(),
        ))
    }

    /// Return the nearest face index to `(lon_deg, lat_deg)`.
    pub fn query_nearest_face(&self, py: Python<'_>, lon_deg: f64, lat_deg: f64) -> i64 {
        if self.face_kdtree.get().is_some() {
            self.face_kdtree().query_nearest(lon_deg, lat_deg)
        } else {
            py.detach(|| self.face_kdtree().query_nearest(lon_deg, lat_deg))
        }
    }

    /// Return nearest face indices for arrays `(lons_deg, lats_deg)`.
    pub fn query_nearest_faces<'py>(
        &self,
        py: Python<'py>,
        lons_deg: PyReadonlyArray1<'py, f64>,
        lats_deg: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<i64>>> {
        let lo = lons_deg.as_slice()?;
        let la = lats_deg.as_slice()?;
        if lo.len() != la.len() {
            return Err(PyValueError::new_err(
                "lons_deg and lats_deg must have equal length",
            ));
        }
        let out = py.detach(|| self.face_kdtree().query_nearest_many(lo, la));
        Ok(PyArray1::from_vec(py, out))
    }

    /// Return the nearest node index to `(lon_deg, lat_deg)`.
    pub fn query_nearest_node(&self, py: Python<'_>, lon_deg: f64, lat_deg: f64) -> i64 {
        if self.node_kdtree.get().is_some() {
            self.node_kdtree().query_nearest(lon_deg, lat_deg)
        } else {
            py.detach(|| self.node_kdtree().query_nearest(lon_deg, lat_deg))
        }
    }

    /// Return nearest node indices for arrays `(lons_deg, lats_deg)`.
    pub fn query_nearest_nodes<'py>(
        &self,
        py: Python<'py>,
        lons_deg: PyReadonlyArray1<'py, f64>,
        lats_deg: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<Bound<'py, PyArray1<i64>>> {
        let lo = lons_deg.as_slice()?;
        let la = lats_deg.as_slice()?;
        if lo.len() != la.len() {
            return Err(PyValueError::new_err(
                "lons_deg and lats_deg must have equal length",
            ));
        }
        let out = py.detach(|| self.node_kdtree().query_nearest_many(lo, la));
        Ok(PyArray1::from_vec(py, out))
    }

    /// Return all face indices within geodesic angle `angle_rad` of `(lon_deg, lat_deg)`.
    pub fn query_face_radius<'py>(
        &self,
        py: Python<'py>,
        lon_deg: f64,
        lat_deg: f64,
        angle_rad: f64,
    ) -> Bound<'py, PyArray1<i64>> {
        let out = if self.face_kdtree.get().is_some() {
            self.face_kdtree().query_radius(lon_deg, lat_deg, angle_rad)
        } else {
            py.detach(|| self.face_kdtree().query_radius(lon_deg, lat_deg, angle_rad))
        };
        PyArray1::from_vec(py, out)
    }

    /// Batched spherical-cap face queries for `(lon_deg, lat_deg, angle_rad)` tuples.
    pub fn query_radii_batch<'py>(
        &self,
        py: Python<'py>,
        queries: Vec<(f64, f64, f64)>,
    ) -> Vec<Bound<'py, PyArray1<i64>>> {
        let res = py.detach(|| self.face_kdtree().query_radii_batch(&queries));
        res.into_iter().map(|v| PyArray1::from_vec(py, v)).collect()
    }

    /// Return `True` if `(face_indices, node_indices, edge_indices)` is sorted, in-bounds, and
    /// topologically closed on this grid (every corner node of every region face is included).
    pub fn is_region_valid<'py>(
        &self,
        py: Python<'py>,
        face_indices: PyReadonlyArray1<'py, i64>,
        node_indices: PyReadonlyArray1<'py, i64>,
        edge_indices: PyReadonlyArray1<'py, i64>,
    ) -> PyResult<bool> {
        let fi = face_indices.as_slice()?;
        let ni = node_indices.as_slice()?;
        let ei = edge_indices.as_slice()?;
        Ok(py.detach(|| self.grid.is_region_valid(fi, ni, ei)))
    }
}

/// Borrow every array of `handle.grid` as a zero-copy read-only NumPy view keyed by UXarray names.
fn grid_handle_to_dict<'py>(
    py: Python<'py>,
    handle: &Bound<'py, PySurfaceGridHandle>,
) -> PyResult<Bound<'py, PyDict>> {
    let g = &handle.borrow().grid;
    let base = handle.as_any();
    let d = PyDict::new(py);
    d.set_item("n_node", g.n_node)?;
    d.set_item("n_face", g.n_face)?;
    d.set_item("n_edge", g.n_edge)?;
    d.set_item("node_lon", borrow_ro_1d(&g.node_lon, base))?;
    d.set_item("node_lat", borrow_ro_1d(&g.node_lat, base))?;
    d.set_item("node_x", borrow_ro_1d(&g.node_x, base))?;
    d.set_item("node_y", borrow_ro_1d(&g.node_y, base))?;
    d.set_item("node_z", borrow_ro_1d(&g.node_z, base))?;
    d.set_item("face_lon", borrow_ro_1d(&g.face_lon, base))?;
    d.set_item("face_lat", borrow_ro_1d(&g.face_lat, base))?;
    d.set_item("face_x", borrow_ro_1d(&g.face_x, base))?;
    d.set_item("face_y", borrow_ro_1d(&g.face_y, base))?;
    d.set_item("face_z", borrow_ro_1d(&g.face_z, base))?;
    d.set_item("face_areas", borrow_ro_1d(&g.face_area, base))?;
    d.set_item("n_nodes_per_face", borrow_ro_1d(&g.n_nodes_per_face, base))?;
    d.set_item(
        "face_node_connectivity",
        borrow_ro_2d(&g.face_node_connectivity, base),
    )?;
    d.set_item(
        "edge_node_connectivity",
        borrow_ro_2d(&g.edge_node_connectivity, base),
    )?;
    d.set_item(
        "face_edge_connectivity",
        borrow_ro_2d(&g.face_edge_connectivity, base),
    )?;
    d.set_item(
        "edge_face_connectivity",
        borrow_ro_2d(&g.edge_face_connectivity, base),
    )?;
    d.set_item(
        "face_face_connectivity",
        borrow_ro_2d(&g.face_face_connectivity, base),
    )?;
    d.set_item(
        "node_face_connectivity",
        borrow_ro_2d(&g.node_face_connectivity, base),
    )?;
    Ok(d)
}

/// Move every array of a `SurfaceGrid` into a dict of NumPy arrays (no copies), keyed by the UGRID/UXarray names.
fn grid_to_dict<'py>(py: Python<'py>, g: SurfaceGrid) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("n_node", g.n_node)?;
    d.set_item("n_face", g.n_face)?;
    d.set_item("n_edge", g.n_edge)?;
    d.set_item("node_lon", g.node_lon.into_pyarray(py))?;
    d.set_item("node_lat", g.node_lat.into_pyarray(py))?;
    d.set_item("node_x", g.node_x.into_pyarray(py))?;
    d.set_item("node_y", g.node_y.into_pyarray(py))?;
    d.set_item("node_z", g.node_z.into_pyarray(py))?;
    d.set_item("face_lon", g.face_lon.into_pyarray(py))?;
    d.set_item("face_lat", g.face_lat.into_pyarray(py))?;
    d.set_item("face_x", g.face_x.into_pyarray(py))?;
    d.set_item("face_y", g.face_y.into_pyarray(py))?;
    d.set_item("face_z", g.face_z.into_pyarray(py))?;
    d.set_item("face_areas", g.face_area.into_pyarray(py))?;
    d.set_item("n_nodes_per_face", g.n_nodes_per_face.into_pyarray(py))?;
    d.set_item(
        "face_node_connectivity",
        g.face_node_connectivity.into_pyarray(py),
    )?;
    d.set_item(
        "edge_node_connectivity",
        g.edge_node_connectivity.into_pyarray(py),
    )?;
    d.set_item(
        "face_edge_connectivity",
        g.face_edge_connectivity.into_pyarray(py),
    )?;
    d.set_item(
        "edge_face_connectivity",
        g.edge_face_connectivity.into_pyarray(py),
    )?;
    d.set_item(
        "face_face_connectivity",
        g.face_face_connectivity.into_pyarray(py),
    )?;
    d.set_item(
        "node_face_connectivity",
        g.node_face_connectivity.into_pyarray(py),
    )?;
    Ok(d)
}

/// Build a spherical grid from its topology and derive all geometry and connectivity in Rust.
///
/// `face_node_connectivity` is padded with `INT_FILL_VALUE` (the minimum int64). Returns a dict of NumPy arrays keyed
/// by the UXarray names (`node_x`, `face_lon`, `face_areas` on the unit sphere, `edge_node_connectivity`, ...) plus
/// the scalar counts `n_node`, `n_face`, and `n_edge`.
#[pyfunction]
pub fn build_surface_grid<'py>(
    py: Python<'py>,
    node_lon: PyReadonlyArray1<'py, f64>,
    node_lat: PyReadonlyArray1<'py, f64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
) -> PyResult<Bound<'py, PyDict>> {
    let (lon, lat, fnc) = (
        node_lon.as_array().to_owned(),
        node_lat.as_array().to_owned(),
        face_node_connectivity.as_array().to_owned(),
    );
    let grid = detach_cancellable(py, |cancel| {
        SurfaceGrid::from_topology_cancellable(lon, lat, fnc, Some(cancel))
    })?;
    grid_to_dict(py, grid)
}

/// Load `grid.zarr` and derive all geometry and connectivity in Rust.
///
/// Returns `(grid, attrs)`: the dict described in `build_surface_grid` and the store's root attributes.
#[pyfunction]
pub fn load_surface_grid<'py>(
    py: Python<'py>,
    path: PathBuf,
) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PyDict>)> {
    let (grid, attrs) = py
        .detach(|| {
            let topo = read_store_rs(&path)?;
            let attrs = topo.attrs.clone();
            SurfaceGrid::from_store_topology(topo).map(|g| (g, attrs))
        })
        .map_err(to_py_err)?;
    Ok((grid_to_dict(py, grid)?, attrs_to_py(py, &attrs)?))
}

/// Build a spherical grid from its topology and return `(grid_dict, SurfaceGridHandle)`.
#[pyfunction]
pub fn build_surface_grid_with_handle<'py>(
    py: Python<'py>,
    node_lon: PyReadonlyArray1<'py, f64>,
    node_lat: PyReadonlyArray1<'py, f64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PySurfaceGridHandle>)> {
    let (lon, lat, fnc) = (
        node_lon.as_array().to_owned(),
        node_lat.as_array().to_owned(),
        face_node_connectivity.as_array().to_owned(),
    );
    let grid = detach_cancellable(py, |cancel| {
        SurfaceGrid::from_topology_cancellable(lon, lat, fnc, Some(cancel))
    })?;
    let handle = Bound::new(py, PySurfaceGridHandle::from_arc(Arc::new(grid)))?;
    let dict = grid_handle_to_dict(py, &handle)?;
    Ok((dict, handle))
}

/// Load `grid.zarr`, derive all geometry and connectivity in Rust, and return `(grid_dict, attrs_dict, SurfaceGridHandle)`.
#[pyfunction]
pub fn load_surface_grid_with_handle<'py>(
    py: Python<'py>,
    path: PathBuf,
) -> PyResult<(
    Bound<'py, PyDict>,
    Bound<'py, PyDict>,
    Bound<'py, PySurfaceGridHandle>,
)> {
    let (grid, attrs) = py
        .detach(|| {
            let topo = read_store_rs(&path)?;
            let attrs = topo.attrs.clone();
            SurfaceGrid::from_store_topology(topo).map(|g| (g, attrs))
        })
        .map_err(to_py_err)?;
    let handle = Bound::new(py, PySurfaceGridHandle::from_arc(Arc::new(grid)))?;
    let dict = grid_handle_to_dict(py, &handle)?;
    let attrs_dict = attrs_to_py(py, &attrs)?;
    Ok((dict, attrs_dict, handle))
}

/// Write `grid.zarr` at `path` from a grid topology and root attributes, replacing any existing store.
#[pyfunction]
#[pyo3(signature = (path, node_lon, node_lat, face_node_connectivity, attrs=None))]
pub fn save_grid_store<'py>(
    py: Python<'py>,
    path: PathBuf,
    node_lon: PyReadonlyArray1<'py, f64>,
    node_lat: PyReadonlyArray1<'py, f64>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    attrs: Option<&Bound<'py, PyDict>>,
) -> PyResult<()> {
    let attrs = attrs_from_py(attrs);
    let (lon, lat, fnc) = (
        node_lon.as_array(),
        node_lat.as_array(),
        face_node_connectivity.as_array(),
    );
    py.detach(|| write_store_rs(&path, lon, lat, fnc, &attrs))
        .map_err(to_py_err)
}

/// Read the root attributes of `grid.zarr` without loading its arrays.
#[pyfunction]
pub fn read_grid_attrs<'py>(py: Python<'py>, path: PathBuf) -> PyResult<Bound<'py, PyDict>> {
    let attrs = py.detach(|| read_attrs_rs(&path)).map_err(to_py_err)?;
    attrs_to_py(py, &attrs)
}

/// Write (or replace) a named region (face, node, and edge index sets plus attributes) in an existing `grid.zarr`.
#[pyfunction]
#[pyo3(signature = (path, name, face_indices, node_indices, edge_indices, attrs=None))]
pub fn save_grid_region<'py>(
    py: Python<'py>,
    path: PathBuf,
    name: &str,
    face_indices: PyReadonlyArray1<'py, i64>,
    node_indices: PyReadonlyArray1<'py, i64>,
    edge_indices: PyReadonlyArray1<'py, i64>,
    attrs: Option<&Bound<'py, PyDict>>,
) -> PyResult<()> {
    let region = GridRegion {
        face_indices: face_indices.as_array().to_owned(),
        node_indices: node_indices.as_array().to_owned(),
        edge_indices: edge_indices.as_array().to_owned(),
        attrs: attrs_from_py(attrs),
    };
    py.detach(|| write_region_rs(&path, name, &region))
        .map_err(to_py_err)
}

/// Read the sizes of a named region of `grid.zarr` as a dict (`n_face`, `n_node`, `n_edge`) from its array metadata,
/// without reading its index arrays, or None if the store has no such region.
#[pyfunction]
pub fn read_grid_region_sizes<'py>(
    py: Python<'py>,
    path: PathBuf,
    name: &str,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let Some([n_face, n_node, n_edge]) = py
        .detach(|| read_region_sizes_rs(&path, name))
        .map_err(to_py_err)?
    else {
        return Ok(None);
    };
    let d = PyDict::new(py);
    d.set_item("n_face", n_face)?;
    d.set_item("n_node", n_node)?;
    d.set_item("n_edge", n_edge)?;
    Ok(Some(d))
}

/// Read a named region of `grid.zarr` as a dict (`face_indices`, `node_indices`, `edge_indices`, `attrs`), or None.
#[pyfunction]
pub fn load_grid_region<'py>(
    py: Python<'py>,
    path: PathBuf,
    name: &str,
) -> PyResult<Option<Bound<'py, PyDict>>> {
    let Some(region) = py
        .detach(|| read_region_rs(&path, name))
        .map_err(to_py_err)?
    else {
        return Ok(None);
    };
    let d = PyDict::new(py);
    d.set_item("face_indices", region.face_indices.into_pyarray(py))?;
    d.set_item("node_indices", region.node_indices.into_pyarray(py))?;
    d.set_item("edge_indices", region.edge_indices.into_pyarray(py))?;
    d.set_item("attrs", attrs_to_py(py, &region.attrs)?)?;
    Ok(Some(d))
}
