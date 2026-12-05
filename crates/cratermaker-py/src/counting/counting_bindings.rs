use crate::convert::PyCrater;
use cratermaker_components::counting::rim::RimMeasurement;
use cratermaker_components::counting::{
    CountingRegionView, TallyCraterInput, measure_crater_region, remove_crater_ids, tally_craters as tally_craters_rs,
};
use cratermaker_components::crater::Crater;
use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyAttributeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Two arrays of floats, one value per crater.
type ArrayPair<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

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
            if err.is_instance_of::<PyAttributeError>(py) {
                Ok(None)
            } else {
                Err(err)
            }
        }
    }
}

struct PyCountingRegion<'py> {
    pix: f64,
    face_area: PyReadonlyArray1<'py, f64>,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_distance: PyReadonlyArray1<'py, f64>,
    face_bearing: PyReadonlyArray1<'py, f64>,
    face_proj_x: Option<PyReadonlyArray1<'py, f64>>,
    face_proj_y: Option<PyReadonlyArray1<'py, f64>>,
    crater_id: Option<PyReadonlyArray2<'py, u64>>,
    desloped_face_elevation: Option<PyReadonlyArray1<'py, f64>>,
}

impl<'py> PyCountingRegion<'py> {
    fn from_py(obj: &Bound<'py, PyAny>) -> PyResult<Self> {
        Ok(Self {
            pix: obj.getattr("pix")?.extract()?,
            face_area: obj.getattr("face_area")?.extract()?,
            face_elevation: obj.getattr("face_elevation")?.extract()?,
            face_distance: obj.getattr("face_distance")?.extract()?,
            face_bearing: obj.getattr("face_bearing")?.extract()?,
            face_proj_x: getattr_optional(obj, "face_proj_x")?,
            face_proj_y: getattr_optional(obj, "face_proj_y")?,
            crater_id: getattr_optional(obj, "crater_id")?,
            desloped_face_elevation: getattr_optional(obj, "desloped_face_elevation")?,
        })
    }

    fn as_view(&self) -> CountingRegionView<'_> {
        CountingRegionView {
            pix: self.pix,
            face_area: self.face_area.as_array(),
            face_elevation: self.face_elevation.as_array(),
            face_distance: self.face_distance.as_array(),
            face_bearing: self.face_bearing.as_array(),
            face_proj_x: self.face_proj_x.as_ref().map(|a| a.as_array()),
            face_proj_y: self.face_proj_y.as_ref().map(|a| a.as_array()),
            crater_id: self.crater_id.as_ref().map(|a| a.as_array()),
            desloped_face_elevation: self.desloped_face_elevation.as_ref().map(|a| a.as_array()),
        }
    }
}

/// The rim crest and floor of a crater measured on a region (see `cratermaker_components::counting::rim::measure_rim`), from the
/// faces tagged with it. Returns (radius, rim_height, floor_elevation), NaN if the crater could not be measured.
#[pyfunction]
pub fn measure_crater(region: &Bound<'_, PyAny>, crater: PyCrater) -> PyResult<(f64, f64, f64)> {
    let crater: Crater = crater.into();
    let region_py = PyCountingRegion::from_py(region)?;
    Ok(rim_tuple(measure_crater_region(&region_py.as_view(), &crater).ok()))
}

fn rim_tuple(rim: Option<RimMeasurement>) -> (f64, f64, f64) {
    rim.map_or((f64::NAN, f64::NAN, f64::NAN), |m| (m.radius, m.rim_height, m.floor_elevation))
}

#[pyfunction]
#[pyo3(signature = (crater_id, remove_ids, face_indices=None))]
pub fn clear_crater_ids<'py>(
    py: Python<'py>,
    crater_id: &Bound<'py, PyArray2<u64>>,
    remove_ids: PyReadonlyArray1<'py, u64>,
    face_indices: Option<PyReadonlyArray1<'py, i64>>,
) -> PyResult<()> {
    let mut cid_rw = crater_id.readwrite();
    let mut cid_view = cid_rw.as_array_mut();
    let rem_v = remove_ids.as_array();
    let rem_cow = rem_v.as_standard_layout();
    let rem_slice = rem_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("remove_ids must be contiguous"))?;
    let idx_v = face_indices.as_ref().map(|a| a.as_array());

    py.detach(|| remove_crater_ids(&mut cid_view, rem_slice, idx_v))
        .map_err(PyValueError::new_err)
}

/// Measure the observed craters (see `cratermaker_components::counting::tally_craters`) from the global surface arrays and the
/// ragged `crater_id` tags of the faces in CSR form.
///
/// `radii` are the radii of the craters when they formed and `multiring` flags the multiring basins. Returns a dict of arrays,
/// one value per crater: "radius", "rim_height" and "floor_elevation" (NaN where the crater could not be measured),
/// "evaluated" and "has_tags", and "orphan_ids", the ids in the tags that are not among the craters.
#[pyfunction]
#[pyo3(signature = (
    ids,
    lons,
    lats,
    radii,
    multiring,
    face_elevation,
    face_area,
    face_lon,
    face_lat,
    face_face_connectivity,
    crater_id_offsets,
    crater_id_values,
    surface_radius,
    active_faces=None,
    tags_complete_in_active=false,
))]
#[allow(clippy::too_many_arguments)]
pub fn tally_craters<'py>(
    py: Python<'py>,
    ids: PyReadonlyArray1<'py, u64>,
    lons: PyReadonlyArray1<'py, f64>,
    lats: PyReadonlyArray1<'py, f64>,
    radii: PyReadonlyArray1<'py, f64>,
    multiring: PyReadonlyArray1<'py, bool>,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    crater_id_offsets: PyReadonlyArray1<'py, u64>,
    crater_id_values: PyReadonlyArray1<'py, u64>,
    surface_radius: f64,
    active_faces: Option<PyReadonlyArray1<'py, i64>>,
    tags_complete_in_active: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let (ids, lons, lats, radii, multiring) =
        (ids.as_slice()?, lons.as_slice()?, lats.as_slice()?, radii.as_slice()?, multiring.as_slice()?);
    let n = ids.len();
    if [lons.len(), lats.len(), radii.len(), multiring.len()].iter().any(|&l| l != n) {
        return Err(PyValueError::new_err("ids, lons, lats, radii and multiring must all have the same length"));
    }
    let craters: Vec<TallyCraterInput> = (0..n)
        .map(|k| TallyCraterInput { id: ids[k], lon_deg: lons[k], lat_deg: lats[k], radius: radii[k], multiring: multiring[k] })
        .collect();
    let (offsets, values) = (crater_id_offsets.as_slice()?, crater_id_values.as_slice()?);
    let (elevation, area, lon, lat) =
        (face_elevation.as_array(), face_area.as_array(), face_lon.as_array(), face_lat.as_array());
    let face_face = face_face_connectivity.as_array();
    let active = active_faces.as_ref().map(|a| a.as_array());
    let (measurements, orphans) = py
        .detach(|| {
            tally_craters_rs(
                &craters,
                elevation,
                area,
                lon,
                lat,
                face_face,
                offsets,
                values,
                surface_radius,
                active,
                tags_complete_in_active,
            )
        })
        .map_err(PyValueError::new_err)?;

    let rims: Vec<(f64, f64, f64)> = measurements.iter().map(|m| rim_tuple(m.rim)).collect();
    let d = PyDict::new(py);
    d.set_item("radius", PyArray1::from_iter(py, rims.iter().map(|r| r.0)))?;
    d.set_item("rim_height", PyArray1::from_iter(py, rims.iter().map(|r| r.1)))?;
    d.set_item("floor_elevation", PyArray1::from_iter(py, rims.iter().map(|r| r.2)))?;
    d.set_item("evaluated", PyArray1::from_iter(py, measurements.iter().map(|m| m.evaluated)))?;
    d.set_item("has_tags", PyArray1::from_iter(py, measurements.iter().map(|m| m.has_tags)))?;
    d.set_item("orphan_ids", PyArray1::from_vec(py, orphans))?;
    Ok(d)
}

/// The depth-to-diameter counting model (see `cratermaker_components::counting::depthcount`).
#[pyclass(name = "DepthCountModel", module = "cratermaker.bindings.counting_bindings", frozen)]
pub struct PyDepthCountModel {
    inner: cratermaker_components::counting::depthcount::DepthCountModel,
}

#[pymethods]
impl PyDepthCountModel {
    #[new]
    #[pyo3(signature = (d_over_d_cutoff, gamma, kv1=None))]
    fn new(d_over_d_cutoff: f64, gamma: f64, kv1: Option<f64>) -> Self {
        Self { inner: cratermaker_components::counting::depthcount::DepthCountModel { d_over_d_cutoff, kv1, gamma } }
    }

    /// The degradation states (m²) of craters and the degradation states at which they are no longer recognized.
    ///
    /// `measured_d_over_d` and `initial_d_over_d` are NaN where not known; `morphology` is 0 for simple craters, 1 for other
    /// types and 2 where the type is not known. Returns (degradation_state, visibility) arrays.
    fn degradation_and_visibility<'py>(
        &self,
        py: Python<'py>,
        diameters: PyReadonlyArray1<'py, f64>,
        measured_d_over_d: PyReadonlyArray1<'py, f64>,
        initial_d_over_d: PyReadonlyArray1<'py, f64>,
        morphology: PyReadonlyArray1<'py, i8>,
    ) -> PyResult<ArrayPair<'py>> {
        use cratermaker_components::counting::depthcount::{CountedCrater, CountedType};
        let (d, m, i, t) = (
            diameters.as_slice()?,
            measured_d_over_d.as_slice()?,
            initial_d_over_d.as_slice()?,
            morphology.as_slice()?,
        );
        let n = d.len();
        if [m.len(), i.len(), t.len()].iter().any(|&l| l != n) {
            return Err(PyValueError::new_err("all arrays must have the same length"));
        }
        let known = |v: f64| (!v.is_nan()).then_some(v);
        let (kd, kv): (Vec<f64>, Vec<f64>) = (0..n)
            .map(|k| {
                let c = CountedCrater {
                    diameter: d[k],
                    measured_d_over_d: known(m[k]),
                    initial_d_over_d: known(i[k]),
                    morphology: match t[k] {
                        0 => CountedType::Simple,
                        1 => CountedType::NonSimple,
                        _ => CountedType::Unknown,
                    },
                };
                (self.inner.degradation_state(&c), self.inner.visibility(&c))
            })
            .unzip();
        Ok((PyArray1::from_vec(py, kd), PyArray1::from_vec(py, kv)))
    }
}
