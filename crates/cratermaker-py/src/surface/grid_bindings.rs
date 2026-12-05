//! Python bindings for the Rust surface grid (`SurfaceGrid`) and its `grid.zarr` store.

use crate::convert::{json_to_py, py_to_json};
use cratermaker_components::surface::grid::{
    GridRegion, SurfaceGrid, read_grid_attrs as read_attrs_rs, read_grid_region as read_region_rs,
    read_grid_store as read_store_rs, write_grid_region as write_region_rs, write_grid_store as write_store_rs,
};
use numpy::{IntoPyArray, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;
use std::path::PathBuf;

fn attrs_from_py(attrs: Option<&Bound<'_, PyDict>>) -> serde_json::Map<String, serde_json::Value> {
    match attrs.map(|d| py_to_json(d.as_any())) {
        Some(serde_json::Value::Object(m)) => m,
        _ => serde_json::Map::new(),
    }
}

fn attrs_to_py<'py>(py: Python<'py>, attrs: &serde_json::Map<String, serde_json::Value>) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    for (k, v) in attrs {
        d.set_item(k, json_to_py(py, v)?)?;
    }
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
    d.set_item("face_node_connectivity", g.face_node_connectivity.into_pyarray(py))?;
    d.set_item("edge_node_connectivity", g.edge_node_connectivity.into_pyarray(py))?;
    d.set_item("face_edge_connectivity", g.face_edge_connectivity.into_pyarray(py))?;
    d.set_item("edge_face_connectivity", g.edge_face_connectivity.into_pyarray(py))?;
    d.set_item("face_face_connectivity", g.face_face_connectivity.into_pyarray(py))?;
    d.set_item("node_face_connectivity", g.node_face_connectivity.into_pyarray(py))?;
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
    let grid = py
        .detach(|| SurfaceGrid::from_topology(lon, lat, fnc))
        .map_err(PyValueError::new_err)?;
    grid_to_dict(py, grid)
}

/// Load `grid.zarr` and derive all geometry and connectivity in Rust.
///
/// Returns `(grid, attrs)`: the dict described in `build_surface_grid` and the store's root attributes.
#[pyfunction]
pub fn load_surface_grid<'py>(py: Python<'py>, path: PathBuf) -> PyResult<(Bound<'py, PyDict>, Bound<'py, PyDict>)> {
    let (grid, attrs) = py
        .detach(|| {
            let topo = read_store_rs(&path)?;
            let attrs = topo.attrs.clone();
            SurfaceGrid::from_store_topology(topo).map(|g| (g, attrs))
        })
        .map_err(PyIOError::new_err)?;
    Ok((grid_to_dict(py, grid)?, attrs_to_py(py, &attrs)?))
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
    let (lon, lat, fnc) = (node_lon.as_array(), node_lat.as_array(), face_node_connectivity.as_array());
    py.detach(|| write_store_rs(&path, lon, lat, fnc, &attrs)).map_err(PyIOError::new_err)
}

/// Read the root attributes of `grid.zarr` without loading its arrays.
#[pyfunction]
pub fn read_grid_attrs<'py>(py: Python<'py>, path: PathBuf) -> PyResult<Bound<'py, PyDict>> {
    let attrs = py.detach(|| read_attrs_rs(&path)).map_err(PyIOError::new_err)?;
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
    py.detach(|| write_region_rs(&path, name, &region)).map_err(PyIOError::new_err)
}

/// Read a named region of `grid.zarr` as a dict (`face_indices`, `node_indices`, `edge_indices`, `attrs`), or None.
#[pyfunction]
pub fn load_grid_region<'py>(py: Python<'py>, path: PathBuf, name: &str) -> PyResult<Option<Bound<'py, PyDict>>> {
    let Some(region) = py.detach(|| read_region_rs(&path, name)).map_err(PyIOError::new_err)? else {
        return Ok(None);
    };
    let d = PyDict::new(py);
    d.set_item("face_indices", region.face_indices.into_pyarray(py))?;
    d.set_item("node_indices", region.node_indices.into_pyarray(py))?;
    d.set_item("edge_indices", region.edge_indices.into_pyarray(py))?;
    d.set_item("attrs", attrs_to_py(py, &region.attrs)?)?;
    Ok(Some(d))
}
