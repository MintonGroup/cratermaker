//! Python bindings for the Monte Carlo sampling of crater populations (`cratermaker_components::montecarlo`).

use crate::rng::PyRng;
use cratermaker_components::montecarlo as mc;
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Longitude and latitude arrays, in degrees.
type LonLat<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

/// Diameters drawn from a cumulative size-frequency distribution tabulated at `diameters` (log-log inverse sampling).
#[pyfunction]
pub fn sample_diameters<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    diameters: PyReadonlyArray1<'py, f64>,
    cumulative: PyReadonlyArray1<'py, f64>,
    n: usize,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let out = mc::sample_diameters(&mut rng.inner, diameters.as_slice()?, cumulative.as_slice()?, n)
        .map_err(PyValueError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Formation times drawn from a chronology: `cumulative[i]` is the production between `times[0]` and `times[i]`.
#[pyfunction]
pub fn sample_times<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    times: PyReadonlyArray1<'py, f64>,
    cumulative: PyReadonlyArray1<'py, f64>,
    n: usize,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let out = mc::sample_times(&mut rng.inner, times.as_slice()?, cumulative.as_slice()?, n).map_err(PyValueError::new_err)?;
    Ok(out.into_pyarray(py))
}

/// Random locations, uniform in area, within the given faces. Returns (lon, lat) arrays in degrees.
#[pyfunction]
pub fn random_locations_on_faces<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    node_x: PyReadonlyArray1<'py, f64>,
    node_y: PyReadonlyArray1<'py, f64>,
    node_z: PyReadonlyArray1<'py, f64>,
    faces: PyReadonlyArray1<'py, i64>,
) -> PyResult<LonLat<'py>> {
    let faces: Vec<usize> = faces
        .as_array()
        .iter()
        .map(|&f| usize::try_from(f).map_err(|_| PyValueError::new_err(format!("face index {f} is negative"))))
        .collect::<PyResult<_>>()?;
    let (lon, lat) = mc::random_locations_on_faces(
        &mut rng.inner,
        face_node_connectivity.as_array(),
        node_x.as_slice()?,
        node_y.as_slice()?,
        node_z.as_slice()?,
        &faces,
    )
    .map_err(PyValueError::new_err)?;
    Ok((lon.into_pyarray(py), lat.into_pyarray(py)))
}
