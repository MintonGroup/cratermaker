//! Python bindings for the Monte Carlo sampling of crater populations (`cratermaker_components::montecarlo`).

use crate::convert::to_py_err;
use crate::rng::PyRng;
use cratermaker_components::impact;
use cratermaker_components::montecarlo as mc;
use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

/// Longitude and latitude arrays, in degrees.
type LonLat<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);
/// A pair of arrays: diameters and times.
type Population<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

/// Diameters drawn from a cumulative size-frequency distribution tabulated at `diameters` (log-log inverse sampling).
#[pyfunction]
pub fn sample_diameters<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    diameters: PyReadonlyArray1<'py, f64>,
    cumulative: PyReadonlyArray1<'py, f64>,
    n: usize,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let d_slice = diameters.as_slice()?;
    let c_slice = cumulative.as_slice()?;
    let rng_inner = &mut rng.inner;
    let out = py
        .detach(|| mc::sample_diameters(rng_inner, d_slice, c_slice, n))
        .map_err(to_py_err)?;
    Ok(out.into_pyarray(py))
}

/// The time and diameter grids on which a production function is tabulated to sample a population formed between
/// `time_start` and `time_end` (My) with diameters between `dmin` and `dmax` (m). Returns (times, diameters), increasing.
#[pyfunction]
pub fn population_grids<'py>(
    py: Python<'py>,
    time_start: f64,
    time_end: f64,
    dmin: f64,
    dmax: f64,
) -> PyResult<Population<'py>> {
    let (t, d) = mc::population_grids(time_start, time_end, dmin, dmax).map_err(to_py_err)?;
    Ok((t.into_pyarray(py), d.into_pyarray(py)))
}

/// A diameter range that spans the given diameters with a margin of 2%, for drawing their formation times.
#[pyfunction]
pub fn spanning_diameter_range(diameters: PyReadonlyArray1<'_, f64>) -> PyResult<(f64, f64)> {
    mc::spanning_diameter_range(diameters.as_slice()?).map_err(to_py_err)
}

fn table(
    times: PyReadonlyArray1<'_, f64>,
    diameters: PyReadonlyArray1<'_, f64>,
    cumulative: PyReadonlyArray2<'_, f64>,
) -> PyResult<mc::ProductionTable> {
    mc::ProductionTable::new(
        times.as_slice()?.to_vec(),
        diameters.as_slice()?,
        cumulative.as_array().to_owned(),
    )
    .map_err(to_py_err)
}

/// A random population formed on `area` from a production function tabulated on a time grid (`n + 1` increasing times)
/// and a diameter grid (`m` increasing diameters): `cumulative[k, j]` is the number per unit area larger than
/// `diameters[j]` formed between `times[k]` and `times[k + 1]`. Returns (diameters, times), from oldest to youngest.
#[pyfunction]
pub fn sample_population<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    times: PyReadonlyArray1<'py, f64>,
    diameters: PyReadonlyArray1<'py, f64>,
    cumulative: PyReadonlyArray2<'py, f64>,
    area: f64,
) -> PyResult<Population<'py>> {
    let tbl = table(times, diameters, cumulative)?;
    let rng_inner = &mut rng.inner;
    let (d, t) = py
        .detach(|| tbl.sample(rng_inner, area))
        .map_err(to_py_err)?;
    Ok((d.into_pyarray(py), t.into_pyarray(py)))
}

/// Formation times of craters of the given diameters (`query`) from a tabulated production function (see
/// `sample_population`), in the order of the diameters.
#[pyfunction]
pub fn sample_population_times<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    times: PyReadonlyArray1<'py, f64>,
    diameters: PyReadonlyArray1<'py, f64>,
    cumulative: PyReadonlyArray2<'py, f64>,
    query: PyReadonlyArray1<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let tbl = table(times, diameters, cumulative)?;
    let q_slice = query.as_slice()?;
    let rng_inner = &mut rng.inner;
    let t = py
        .detach(|| tbl.sample_times(rng_inner, q_slice))
        .map_err(to_py_err)?;
    Ok(t.into_pyarray(py))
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
        .map(|&f| {
            usize::try_from(f)
                .map_err(|_| PyValueError::new_err(format!("face index {f} is negative")))
        })
        .collect::<PyResult<_>>()?;
    let fnc = face_node_connectivity.as_array();
    let nx = node_x.as_slice()?;
    let ny = node_y.as_slice()?;
    let nz = node_z.as_slice()?;
    let rng_inner = &mut rng.inner;
    let (lon, lat) = py
        .detach(|| mc::random_locations_on_faces(rng_inner, fnc, nx, ny, nz, &faces))
        .map_err(to_py_err)?;
    Ok((lon.into_pyarray(py), lat.into_pyarray(py)))
}

/// `n` impact velocities (m/s) for projectiles of mean velocity `mean` on a body of escape velocity `escape` (see
/// `cratermaker_components::impact::impact_velocity`). Without `escape`, the speeds are Maxwellian.
#[pyfunction]
#[pyo3(signature = (rng, mean, n, escape=None))]
pub fn impact_velocities<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    mean: f64,
    n: usize,
    escape: Option<f64>,
) -> Bound<'py, PyArray1<f64>> {
    let r = &mut rng.inner;
    let out = py.detach(|| impact::impact_velocities(r, mean, n, escape));
    out.into_pyarray(py)
}

/// `n` impact angles from the horizontal (degrees), from the distribution of Shoemaker (1962).
#[pyfunction]
pub fn impact_angles<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    n: usize,
) -> Bound<'py, PyArray1<f64>> {
    let r = &mut rng.inner;
    let out = py.detach(|| impact::impact_angles(r, n));
    out.into_pyarray(py)
}

/// `n` impact directions (degrees clockwise from north), uniform in [0, 360).
#[pyfunction]
pub fn impact_directions<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    n: usize,
) -> Bound<'py, PyArray1<f64>> {
    let r = &mut rng.inner;
    let out = py.detach(|| impact::impact_directions(r, n));
    out.into_pyarray(py)
}

/// `n` locations uniform on the sphere. Returns (lon, lat) arrays in degrees, with longitude in [-180, 180).
#[pyfunction]
pub fn random_locations<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    n: usize,
) -> LonLat<'py> {
    let r = &mut rng.inner;
    let (lon, lat) = py.detach(|| impact::random_locations(r, n));
    (lon.into_pyarray(py), lat.into_pyarray(py))
}

/// `n` deviates of the normal distribution of mean `loc` and standard deviation `scale` truncated to [lower, upper].
#[pyfunction]
pub fn truncated_normal<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    loc: f64,
    scale: f64,
    lower: f64,
    upper: f64,
    n: usize,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let rng_inner = &mut rng.inner;
    let out = py
        .detach(|| {
            (0..n)
                .map(|_| {
                    cratermaker_components::rng::truncated_normal(
                        rng_inner, loc, scale, lower, upper,
                    )
                })
                .collect::<cratermaker_components::Result<Vec<f64>>>()
        })
        .map_err(to_py_err)?;
    Ok(out.into_pyarray(py))
}
