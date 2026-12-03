use numpy::ndarray::Array1;
use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyAttributeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PySlice;

// Mirrors the LocalSurface struct in cratermaker-components and provides read-only access to its fields from Python.
pub struct PyReadonlyLocalSurface<'py> {
    pub n_face: usize,
    pub pix: f64,
    pub face_area: PyReadonlyArray1<'py, f64>,
    pub face_elevation: PyReadonlyArray1<'py, f64>,
    pub face_indices: PyReadonlyArray1<'py, i64>,
    pub face_lon: PyReadonlyArray1<'py, f64>,
    pub face_lat: PyReadonlyArray1<'py, f64>,
    pub face_x: PyReadonlyArray1<'py, f64>,
    pub face_y: PyReadonlyArray1<'py, f64>,
    pub face_z: PyReadonlyArray1<'py, f64>,

    pub n_node: usize,
    pub node_elevation: PyReadonlyArray1<'py, f64>,
    pub node_indices: PyReadonlyArray1<'py, i64>,
    pub node_lon: PyReadonlyArray1<'py, f64>,
    pub node_lat: PyReadonlyArray1<'py, f64>,
    pub node_x: PyReadonlyArray1<'py, f64>,
    pub node_y: PyReadonlyArray1<'py, f64>,
    pub node_z: PyReadonlyArray1<'py, f64>,

    pub n_edge: usize,
    pub edge_indices: PyReadonlyArray1<'py, i64>,
    pub edge_length: PyReadonlyArray1<'py, f64>,

    pub face_edge_connectivity: PyReadonlyArray2<'py, i64>,
    pub face_node_connectivity: PyReadonlyArray2<'py, i64>,
    pub face_face_connectivity: PyReadonlyArray2<'py, i64>,
    pub node_face_connectivity: PyReadonlyArray2<'py, i64>,
    pub edge_face_connectivity: PyReadonlyArray2<'py, i64>,
    pub edge_node_connectivity: PyReadonlyArray2<'py, i64>,
    pub edge_face_distance: PyReadonlyArray1<'py, f64>,

    // The following are optional, as they will not be present if the LocalSurfaceView represents a global Surface object
    pub face_proj_x: Option<PyReadonlyArray1<'py, f64>>,
    pub face_proj_y: Option<PyReadonlyArray1<'py, f64>>,
    pub node_proj_x: Option<PyReadonlyArray1<'py, f64>>,
    pub node_proj_y: Option<PyReadonlyArray1<'py, f64>>,
    pub face_distance: Option<PyReadonlyArray1<'py, f64>>,
    pub face_bearing: Option<PyReadonlyArray1<'py, f64>>,
    pub region_radius: Option<f64>,
    pub location: Option<(f64, f64)>,
    pub crater_id: Option<PyReadonlyArray2<'py, u64>>,
    pub desloped_face_elevation: Option<PyReadonlyArray1<'py, f64>>,
}

fn ensure_index_array<'py>(
    py: Python<'py>,
    indices_obj: &Bound<'py, PyAny>,
    length: usize,
) -> PyResult<PyReadonlyArray1<'py, i64>> {
    if indices_obj.is_none() {
        return Err(PyErr::new::<PyValueError, _>(
            "LocalSurface indices field is None (expected slice or ndarray)",
        ));
    }
    if indices_obj.is_instance_of::<PySlice>() {
        let slice: &Bound<'py, PySlice> = indices_obj.cast()?;
        let indices = slice.indices(length as isize)?;
        let start = indices.start;
        let stop = indices.stop;
        let step = indices.step;

        let mut vals = Vec::new();
        let mut i = start;
        if step > 0 {
            while i < stop {
                vals.push(i as i64);
                i += step;
            }
        } else if step < 0 {
            while i > stop {
                vals.push(i as i64);
                i += step;
            }
        } else {
            return Err(PyErr::new::<PyValueError, _>(
                "LocalSurface indices slice is invalid (step cannot be zero)",
            ));
        }

        let arr = PyArray1::from_vec(py, vals);
        Ok(arr.readonly())
    } else {
        indices_obj
            .extract::<PyReadonlyArray1<'py, i64>>()
            .map_err(|e| {
                PyErr::new::<PyValueError, _>(format!("Failed to extract index array: {}", e))
            })
    }
}

fn getattr_optional<'py, T>(obj: &Bound<'py, PyAny>, name: &str) -> PyResult<Option<T>>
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
            // If the attribute simply doesn't exist on the Python object, treat it as optional.
            if err.is_instance_of::<PyAttributeError>(py) {
                Ok(None)
            } else {
                Err(err)
            }
        }
    }
}

impl<'py> PyReadonlyLocalSurface<'py> {
    /// Build from a Python PyReadonlyLocalSurface object
    pub fn from_py(obj: &Bound<'py, PyAny>) -> PyResult<Self> {
        let py = obj.py();

        let n_face: usize = obj.getattr("n_face")?.extract()?;
        let n_node: usize = obj.getattr("n_node")?.extract()?;
        let n_edge: usize = obj.getattr("n_edge")?.extract()?;

        let face_indices_obj = obj.getattr("face_indices")?;
        let node_indices_obj = obj.getattr("node_indices")?;
        let edge_indices_obj = obj.getattr("edge_indices")?;

        Ok(Self {
            n_face,
            n_node,
            n_edge,
            face_indices: ensure_index_array(py, &face_indices_obj, n_face)?,
            node_indices: ensure_index_array(py, &node_indices_obj, n_node)?,
            edge_indices: ensure_index_array(py, &edge_indices_obj, n_edge)?,
            pix: obj.getattr("pix")?.extract()?,
            face_area: obj.getattr("face_area")?.extract()?,
            face_elevation: obj.getattr("face_elevation")?.extract()?,
            face_lon: obj.getattr("face_lon")?.extract()?,
            face_lat: obj.getattr("face_lat")?.extract()?,
            face_x: obj.getattr("face_x")?.extract()?,
            face_y: obj.getattr("face_y")?.extract()?,
            face_z: obj.getattr("face_z")?.extract()?,

            node_elevation: obj.getattr("node_elevation")?.extract()?,
            node_lon: obj.getattr("node_lon")?.extract()?,
            node_lat: obj.getattr("node_lat")?.extract()?,
            node_x: obj.getattr("node_x")?.extract()?,
            node_y: obj.getattr("node_y")?.extract()?,
            node_z: obj.getattr("node_z")?.extract()?,

            edge_length: obj.getattr("edge_length")?.extract()?,

            face_edge_connectivity: obj.getattr("face_edge_connectivity")?.extract()?,
            face_node_connectivity: obj.getattr("face_node_connectivity")?.extract()?,
            face_face_connectivity: obj.getattr("face_face_connectivity")?.extract()?,
            node_face_connectivity: obj.getattr("node_face_connectivity")?.extract()?,
            edge_face_connectivity: obj.getattr("edge_face_connectivity")?.extract()?,
            edge_node_connectivity: obj.getattr("edge_node_connectivity")?.extract()?,
            edge_face_distance: obj.getattr("edge_face_distance")?.extract()?,
            face_proj_x: getattr_optional(obj, "face_proj_x")?,
            face_proj_y: getattr_optional(obj, "face_proj_y")?,
            node_proj_x: getattr_optional(obj, "node_proj_x")?,
            node_proj_y: getattr_optional(obj, "node_proj_y")?,
            face_distance: getattr_optional(obj, "face_distance")?,
            face_bearing: getattr_optional(obj, "face_bearing")?,
            region_radius: getattr_optional(obj, "region_radius")?,
            location: getattr_optional(obj, "location")?,
            crater_id: getattr_optional(obj, "crater_id")?,
            desloped_face_elevation: getattr_optional(obj, "desloped_face_elevation")?,
        })
    }
    /// Convert to cratermaker-components PyReadonlyLocalSurface with array views
    pub fn as_views(&self) -> cratermaker_components::surface::LocalSurfaceView<'_> {
        cratermaker_components::surface::LocalSurfaceView {
            n_face: self.n_face,
            pix: self.pix,
            face_area: self.face_area.as_array(),
            face_elevation: self.face_elevation.as_array(),
            face_indices: self.face_indices.as_array(),
            face_lon: self.face_lon.as_array(),
            face_lat: self.face_lat.as_array(),
            face_x: self.face_x.as_array(),
            face_y: self.face_y.as_array(),
            face_z: self.face_z.as_array(),

            n_node: self.n_node,
            node_elevation: self.node_elevation.as_array(),
            node_indices: self.node_indices.as_array(),
            node_lon: self.node_lon.as_array(),
            node_lat: self.node_lat.as_array(),
            node_x: self.node_x.as_array(),
            node_y: self.node_y.as_array(),
            node_z: self.node_z.as_array(),

            n_edge: self.n_edge,
            edge_indices: self.edge_indices.as_array(),
            edge_length: self.edge_length.as_array(),

            face_edge_connectivity: self.face_edge_connectivity.as_array(),
            face_node_connectivity: self.face_node_connectivity.as_array(),
            face_face_connectivity: self.face_face_connectivity.as_array(),
            node_face_connectivity: self.node_face_connectivity.as_array(),
            edge_face_connectivity: self.edge_face_connectivity.as_array(),
            edge_node_connectivity: self.edge_node_connectivity.as_array(),
            edge_face_distance: self.edge_face_distance.as_array(),

            // Optional fields that only exist when a LocalSurface represents a global Surface
            face_proj_x: self.face_proj_x.as_ref().map(|a| a.as_array()),
            face_proj_y: self.face_proj_y.as_ref().map(|a| a.as_array()),
            node_proj_x: self.node_proj_x.as_ref().map(|a| a.as_array()),
            node_proj_y: self.node_proj_y.as_ref().map(|a| a.as_array()),
            face_distance: self.face_distance.as_ref().map(|a| a.as_array()),
            face_bearing: self.face_bearing.as_ref().map(|a| a.as_array()),
            region_radius: self.region_radius,
            location: self.location,
            crater_id: self.crater_id.as_ref().map(|a| a.as_array()),
            desloped_face_elevation: self.desloped_face_elevation.as_ref().map(|a| a.as_array()),
        }
    }
}

/// Applies one explicit diffusion update step over a surface mesh with variable diffusivity.
///
/// This function computes the change in elevation for each face on the mesh using a
/// face-centered finite-volume formulation of the operator:
///     ∂h/∂t = ∇ · (κ ∇h)
/// where κ varies per face. For each face, the flux with its neighbors is computed
/// using the expression (κ_f + κ_n)/2 * (h_n - h_f), summing over all neighbors n.
///
/// # Arguments
///
/// * `py` - Python interpreter token.
/// * `region` - A PyReadonlyLocalSurface object representing the local mesh region.
///
/// # Returns
///
/// A NumPy array of shape (n_face,) giving the elevation change per face of the local mesh for this update step.
#[pyfunction]
#[pyo3(signature = (face_kappa, face_variable, region, composition=None))]
pub fn apply_diffusion<'py>(
    py: Python<'py>,
    face_kappa: PyReadonlyArray1<'py, f64>,
    face_variable: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
    composition: Option<&Bound<'py, crate::subsurface::PyCompositionStack>>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let face_kappa_v = face_kappa.as_array();
    let face_variable_v = face_variable.as_array();

    let result = if let Some(comp) = composition {
        let (delta, transfers) = cratermaker_components::surface::apply_diffusion_with_transfers(
            face_kappa_v,
            face_variable_v,
            &region_v,
        )
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg.to_string()))?;
        let mut comp_mut = comp.borrow_mut();
        if comp_mut.inner.n_materials() > 0 && !transfers.is_empty() {
            let indices: Vec<usize> = region_py
                .face_indices
                .as_slice()?
                .iter()
                .map(|&i| i as usize)
                .collect();
            comp_mut
                .inner
                .apply_lateral_transport_subset(Some(&indices), region_v.face_area, &transfers);
        }
        delta
    } else {
        cratermaker_components::surface::apply_diffusion(face_kappa_v, face_variable_v, &region_v)
            .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?
    };

    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the gradient vector in a radial direction defined by the face bearing at a face using the Green-Gauss method.
///
///
/// This function is designed to be parallel and returns a NumPy array of slopes
/// corresponding to the provided face indices.
///
/// # Arguments
/// * `py` - Python interpreter token.
/// * `variable` - The variable to compute the gradient for at each face (1D array).
/// * `region` - A PyReadonlyLocalSurface object representing the local mesh region.
///
/// # Returns
/// An arrays of radial gradient values same length as `face_indices`.
#[pyfunction]
pub fn compute_radial_gradient<'py>(
    py: Python<'py>,
    variable: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let variable_v = variable.as_array();
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = cratermaker_components::surface::compute_radial_gradient(variable_v, &region_v)
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the square root of the maximum squared slope at each face in a surface mesh.
///
/// For each face in the given `face_indices` subset, this function calculates the steepest
/// slope using pairs of neighboring faces, where slope is defined as the change in elevation
/// divided by the great-circle (haversine) distance. The result is the maximum root-sum-square
/// slope magnitude from adjacent neighbor pairs.
///
/// This function is designed to be parallel and returns a NumPy array of slopes
/// corresponding to the provided face indices.
///
/// # Arguments
/// * `py` - Python interpreter token.
/// * `region` - A PyReadonlyLocalSurface object representing the local mesh region.
///
/// # Returns
/// A NumPy array of slope values (1D array), same length as `face_indices`.
#[pyfunction]
pub fn compute_slope<'py>(
    py: Python<'py>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = cratermaker_components::surface::compute_slope(&region_v)
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the spatially varying diffusivity (`face_kappa`) for a slope collapse step.
///
/// Sets `kappa = diffmax` if any neighbor violates the critical slope threshold,
/// otherwise sets `kappa = 0.0`. `diffmax` is computed assuming a stable timestep of 1.0.
///
/// # Arguments
///
/// * `py` - Python interpreter token.
/// * `critical_slope` - Maximum allowable slope (e.g., 0.7 for ~35 degrees).
/// * `region` - A PyReadonlyLocalSurface object representing the local mesh region.
///
/// # Returns
///
/// A NumPy array of `face_kappa` values.
#[pyfunction]
#[pyo3(signature = (critical_slope, region, composition=None))]
pub fn slope_collapse<'py>(
    py: Python<'py>,
    critical_slope: f64,
    region: Bound<'py, PyAny>,
    composition: Option<&Bound<'py, crate::subsurface::PyCompositionStack>>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = if let Some(comp) = composition {
        let (delta, transfers) = cratermaker_components::surface::slope_collapse_with_transfers(
            critical_slope,
            &region_v,
        )
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg.to_string()))?;
        let mut comp_mut = comp.borrow_mut();
        if comp_mut.inner.n_materials() > 0 && !transfers.is_empty() {
            let indices: Vec<usize> = region_py
                .face_indices
                .as_slice()?
                .iter()
                .map(|&i| i as usize)
                .collect();
            comp_mut
                .inner
                .apply_lateral_transport_subset(Some(&indices), region_v.face_area, &transfers);
        }
        delta
    } else {
        cratermaker_components::surface::slope_collapse(critical_slope, &region_v)
            .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?
    };
    Ok(PyArray1::from_owned_array(py, result))
}

/// Collapses slopes steeper than a critical slope (rise over run) given for each face of the region, and returns the change in
/// face elevation.
#[pyfunction]
pub fn slope_collapse_field<'py>(
    py: Python<'py>,
    critical_slope: PyReadonlyArray1<'py, f64>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = cratermaker_components::surface::slope_collapse_field(critical_slope.as_array(), &region_v)
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes node elevations as area-weighted averages of adjacent face elevations.
///
/// # Arguments
///
/// * `py` - Python interpreter token.
/// * `region` - A PyReadonlyLocalSurface object representing the local mesh region.
///
/// # Returns
///
/// A NumPy array of node elevations (1D array).
#[pyfunction]
pub fn interpolate_node_elevation_from_faces<'py>(
    py: Python<'py>,
    region: Bound<'py, PyAny>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let region_py = PyReadonlyLocalSurface::from_py(&region)?;
    let region_v = region_py.as_views();
    let result = cratermaker_components::surface::interpolate_node_elevation_from_faces(&region_v)
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes 3D turbulence noise using multi-octave rotated simplex noise.
///
/// This function generates noise values over 3D positions defined by the arrays `x`, `y`, and `z`,
/// using a fractal sum of multiple noise octaves. Each octave is scaled by `freq^i` and `pers^i`,
/// and spatially rotated using the axis-angle values provided in `anchor`.
///
/// The result is normalized and scaled by `noise_height`.
///
/// # Arguments
/// * `py` - Python interpreter token.
/// * `x`, `y`, `z` - 1D arrays of the same length giving 3D positions.
/// * `noise_height` - Final amplitude scaling factor.
/// * `noise_width` - Base spatial scale (inverse frequency) of noise.
/// * `freq` - Frequency multiplier per octave (e.g., 2.0).
/// * `pers` - Amplitude multiplier per octave (e.g., 0.5).
/// * `anchor` - 2D array (num_octaves x 3) with rotation axis (x, y, z) per octave.
/// * `seed` - Seed for the noise generator.
///
/// # Returns
/// A 1D NumPy array of noise values, one per input coordinate triplet.
#[pyfunction]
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
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let x_v = x.as_array();
    let y_v = y.as_array();
    let z_v = z.as_array();
    let anchor_v = anchor.as_array();
    let result = cratermaker_components::surface::turbulence_noise(
        x_v,
        y_v,
        z_v,
        noise_height,
        noise_width,
        freq,
        pers,
        anchor_v,
        seed,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Constructs the edge-other distances for a surface mesh
///
/// This will compute the haversine distance between the coordinates of the two components (faces, nodes, etc) that are associated with each edge.
///
/// # Arguments
/// * `py` - Python interpreter token.
/// * `edge_connectivity` - Indices of the elements associated each edge. (2D array of shape n_edge x 2).
/// * `lon1`, `lat1` - Coordinates of the reference point in radians.
///
/// # Returns
/// A 1D NumPy array of edge-other distances in meters, one for each edge.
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
    let result = cratermaker_components::surface::compute_edge_distances(
        edge_connectivity_v,
        lon_v,
        lat_v,
        radius,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the Haversine distance between a single point and an array of points on a sphere given their longitude and latitude in radians.
///
/// # Arguments
/// * `lon1`, `lat1` - Coordinates of the first point in radians.
/// * `lon2`, `lat2` - Array of coordinates of the second point in radians.
/// * `radius` - Radius of the sphere in meters.
///
/// # Returns
/// Distance in meters between the pairs of points along the surface of the sphere.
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
    let result =
        cratermaker_components::surface::compute_distances(lon1, lat1, lon2_v, lat2_v, radius)
            .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the initial bearing (forward azimuth) from a fixed point to each of a set of destination points.
///
/// The bearing is calculated on a spherical surface using great-circle paths and returned in radians,
/// normalized to the range [0, 2π).
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `lon1` - Longitude of the reference point, in radians.
/// * `lat1` - Latitude of the reference point, in radians.
/// * `lon2` - Longitudes of destination points, in radians.
/// * `lat2` - Latitudes of destination points, in radians.
///
/// # Returns
///
/// * A NumPy array of initial bearing angles (radians), one for each (lon2, lat2) pair.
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
    let result = cratermaker_components::surface::compute_bearings(lon1, lat1, lon2_v, lat2_v)
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

#[pyfunction]
///
///
/// Computes the destination coordinates given a starting point, distance, and bearing on a spherical surface.
///
///
/// # Arguments
//// * `py` - Python GIL token.
/// * `lon1` - Longitude of the starting point, in radians.
/// * `lat1` - Latitude of the starting point, in radians.
/// * `distances` - Array of distances to travel from the starting point, in meters.
/// * `bearings` - Array of bearing angles (radians) corresponding to each distance, where 0 is north and angles increase clockwise.
/// * `radius` - Radius of the sphere in meters.
///
/// # Returns
//// A NumPy array of shape (n, 2) where each row contains the longitude and latitude (in radians) of the destination point corresponding to each distance and bearing pair.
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
    let lonlat2_v = cratermaker_components::surface::compute_location_from_distance_bearing(
        lon1,
        lat1,
        distances_v,
        bearings_v,
        radius,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray2::from_owned_array(py, lonlat2_v))
}

#[pyfunction]
pub fn reset_radial_distances<'py>(
    py: Python<'py>,
    x: PyReadonlyArray1<'py, f64>,
    y: PyReadonlyArray1<'py, f64>,
    z: PyReadonlyArray1<'py, f64>,
    r: PyReadonlyArray1<'py, f64>,
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
)> {
    let x_v = x.as_array();
    let y_v = y.as_array();
    let z_v = z.as_array();
    let r_v = r.as_array();
    let (x_out, y_out, z_out) =
        cratermaker_components::surface::reset_radial_distances(x_v, y_v, z_v, r_v)
            .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok((
        PyArray1::from_owned_array(py, x_out),
        PyArray1::from_owned_array(py, y_out),
        PyArray1::from_owned_array(py, z_out),
    ))
}

/// Extracts rows of a global connectivity array and remaps their values from global to local indices.
///
/// # Arguments
/// * `py` - Python interpreter token.
/// * `connectivity` - The global 2D connectivity array of shape (N, K).
/// * `row_indices` - Global indices of the rows to retain.
/// * `value_indices` - Global indices of the value domain, whose positions become the local indices.
/// * `total_value_size` - Total number of items in the global value domain.
/// * `fill_value` - Fill value marking invalid entries.
///
/// # Returns
/// A 2D NumPy array of shape (len(row_indices), K) of local indices, with `fill_value` where not applicable.
#[pyfunction]
pub fn remap_connectivity_to_local<'py>(
    py: Python<'py>,
    connectivity: PyReadonlyArray2<'py, i64>,
    row_indices: PyReadonlyArray1<'py, i64>,
    value_indices: PyReadonlyArray1<'py, i64>,
    total_value_size: usize,
    fill_value: i64,
) -> PyResult<Bound<'py, PyArray2<i64>>> {
    let result = cratermaker_components::surface::remap_connectivity_to_local(
        connectivity.as_array(),
        row_indices.as_array(),
        value_indices.as_array(),
        total_value_size,
        fill_value,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray2::from_owned_array(py, result))
}

/// Bundles the six global connectivity arrays passed from Python into the cratermaker-components struct.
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
) -> cratermaker_components::surface::GlobalConnectivity<'a> {
    cratermaker_components::surface::GlobalConnectivity {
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
) -> PyResult<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>)> {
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
    let (faces, nodes, edges) = cratermaker_components::surface::build_region_indices(
        seed_faces.as_array(),
        &global,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok((PyArray1::from_vec(py, faces), PyArray1::from_vec(py, nodes), PyArray1::from_vec(py, edges)))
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
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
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
) -> PyResult<(
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
    Bound<'py, PyArray2<i64>>,
)> {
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
    let local = cratermaker_components::surface::build_local_connectivity(
        face_indices.as_array(),
        node_indices.as_array(),
        edge_indices.as_array(),
        &global,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok((
        PyArray2::from_owned_array(py, local.face_edge),
        PyArray2::from_owned_array(py, local.face_node),
        PyArray2::from_owned_array(py, local.face_face),
        PyArray2::from_owned_array(py, local.node_face),
        PyArray2::from_owned_array(py, local.edge_face),
        PyArray2::from_owned_array(py, local.edge_node),
    ))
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
    let (distances, bearings, proj_x, proj_y) = cratermaker_components::surface::compute_distances_and_bearings(
        lon.as_array(),
        lat.as_array(),
        indices.as_ref().map(|i| i.as_array()),
        distance_origin,
        bearing_origin,
        radius,
        with_projection,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    let to_py = |a: Option<Array1<f64>>| a.map(|a| PyArray1::from_owned_array(py, a));
    Ok((to_py(distances), to_py(bearings), to_py(proj_x), to_py(proj_y)))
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
    let result = cratermaker_components::surface::reference_surface(
        x.as_array(),
        y.as_array(),
        elevation.as_array(),
        distance.as_array(),
        reference_radius,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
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
) -> PyResult<Vec<(Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>, Bound<'py, PyArray1<i64>>)>> {
    use rayon::prelude::*;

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
    let results: Vec<(Vec<i64>, Vec<i64>, Vec<i64>)> = py
        .detach(|| {
            seed_views
                .par_iter()
                .map(|sf| cratermaker_components::surface::build_region_indices(*sf, &global))
                .collect::<Result<Vec<_>, String>>()
        })
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;

    Ok(results
        .into_iter()
        .map(|(f, n, e)| (PyArray1::from_vec(py, f), PyArray1::from_vec(py, n), PyArray1::from_vec(py, e)))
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
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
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
) -> PyResult<
    Vec<(
        (
            Bound<'py, PyArray2<i64>>,
            Bound<'py, PyArray2<i64>>,
            Bound<'py, PyArray2<i64>>,
            Bound<'py, PyArray2<i64>>,
            Bound<'py, PyArray2<i64>>,
            Bound<'py, PyArray2<i64>>,
        ),
        (
            Bound<'py, PyArray1<f64>>,
            Bound<'py, PyArray1<f64>>,
            Bound<'py, PyArray1<f64>>,
            Bound<'py, PyArray1<f64>>,
        ),
        (
            Bound<'py, PyArray1<f64>>,
            Bound<'py, PyArray1<f64>>,
            Bound<'py, PyArray1<f64>>,
            Bound<'py, PyArray1<f64>>,
        ),
    )>,
> {
    use rayon::prelude::*;

    let n = face_indices_list.len();
    if node_indices_list.len() != n || edge_indices_list.len() != n || origins.len() != n {
        return Err(PyValueError::new_err("prepare_regions_batch input list length mismatch"));
    }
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
            (0..n)
                .into_par_iter()
                .map(|k| {
                    let local = cratermaker_components::surface::build_local_connectivity(
                        fi_views[k],
                        ni_views[k],
                        ei_views[k],
                        &global,
                    )?;
                    let orig = origins[k];
                    let (fd, fb, fx, fy) = cratermaker_components::surface::compute_distances_and_bearings(
                        flon,
                        flat,
                        Some(fi_views[k]),
                        Some(orig),
                        Some(orig),
                        radius,
                        true,
                    )?;
                    let (nd, nb, nx, ny) = cratermaker_components::surface::compute_distances_and_bearings(
                        nlon,
                        nlat,
                        Some(ni_views[k]),
                        Some(orig),
                        Some(orig),
                        radius,
                        true,
                    )?;
                    Ok((
                        local,
                        (fd.unwrap(), fb.unwrap(), fx.unwrap(), fy.unwrap()),
                        (nd.unwrap(), nb.unwrap(), nx.unwrap(), ny.unwrap()),
                    ))
                })
                .collect::<Result<Vec<_>, String>>()
        })
        .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;

    Ok(results
        .into_iter()
        .map(|(local, (fd, fb, fx, fy), (nd, nb, nx, ny))| {
            (
                (
                    PyArray2::from_owned_array(py, local.face_edge),
                    PyArray2::from_owned_array(py, local.face_node),
                    PyArray2::from_owned_array(py, local.face_face),
                    PyArray2::from_owned_array(py, local.node_face),
                    PyArray2::from_owned_array(py, local.edge_face),
                    PyArray2::from_owned_array(py, local.edge_node),
                ),
                (
                    PyArray1::from_owned_array(py, fd),
                    PyArray1::from_owned_array(py, fb),
                    PyArray1::from_owned_array(py, fx),
                    PyArray1::from_owned_array(py, fy),
                ),
                (
                    PyArray1::from_owned_array(py, nd),
                    PyArray1::from_owned_array(py, nb),
                    PyArray1::from_owned_array(py, nx),
                    PyArray1::from_owned_array(py, ny),
                ),
            )
        })
        .collect())
}
