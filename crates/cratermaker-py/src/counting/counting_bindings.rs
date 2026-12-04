use crate::convert::PyCrater;
use cratermaker_components::counting::{
    CountingRegionView, TallyCraterInput, measure_rim_and_floor_region, remove_crater_ids,
    tally_craters_ragged as tally_measure_craters_ragged, tally_measure_craters,
};
use cratermaker_components::crater::Crater;
use numpy::{PyArray1, PyArray2, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyAttributeError, PyValueError};
use pyo3::prelude::*;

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

#[pyfunction]
pub fn measure_rim_height<'py>(
    _py: Python<'py>,
    region: &Bound<'py, PyAny>,
    crater: PyCrater,
) -> PyResult<f64> {
    let crater: Crater = crater.into();
    let region_py = PyCountingRegion::from_py(region)?;
    let region_v = region_py.as_view();
    Ok(measure_rim_and_floor_region(&region_v, &crater)
        .0
        .unwrap_or(-f64::MAX))
}

#[pyfunction]
pub fn measure_floor_elevation<'py>(
    _py: Python<'py>,
    region: &Bound<'py, PyAny>,
    crater: PyCrater,
) -> PyResult<f64> {
    let crater: Crater = crater.into();
    let region_py = PyCountingRegion::from_py(region)?;
    let region_v = region_py.as_view();
    Ok(measure_rim_and_floor_region(&region_v, &crater)
        .1
        .unwrap_or(f64::MAX))
}

#[pyfunction]
pub fn measure_rim_and_floor<'py>(
    _py: Python<'py>,
    region: &Bound<'py, PyAny>,
    crater: PyCrater,
) -> PyResult<(f64, f64)> {
    let crater: Crater = crater.into();
    let region_py = PyCountingRegion::from_py(region)?;
    let region_v = region_py.as_view();
    let (rim, floor) = measure_rim_and_floor_region(&region_v, &crater);
    Ok((rim.unwrap_or(-f64::MAX), floor.unwrap_or(f64::MAX)))
}

#[pyfunction]
#[pyo3(signature = (
    ids,
    lons,
    lats,
    measured_radii,
    is_simple,
    face_elevation,
    face_area,
    face_lon,
    face_lat,
    face_face_connectivity,
    crater_id,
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
    measured_radii: PyReadonlyArray1<'py, f64>,
    is_simple: PyReadonlyArray1<'py, bool>,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    crater_id: PyReadonlyArray2<'py, u64>,
    surface_radius: f64,
    active_faces: Option<PyReadonlyArray1<'py, i64>>,
    tags_complete_in_active: bool,
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<bool>>,
    Bound<'py, PyArray1<bool>>,
    Bound<'py, PyArray1<u64>>,
)> {
    let ids_a = ids.as_array();
    let lons_a = lons.as_array();
    let lats_a = lats.as_array();
    let radii_a = measured_radii.as_array();
    let simple_a = is_simple.as_array();
    let n = ids_a.len();
    if lons_a.len() != n || lats_a.len() != n || radii_a.len() != n || simple_a.len() != n {
        return Err(PyValueError::new_err(
            "ids, lons, lats, measured_radii, and is_simple must all have the same length",
        ));
    }

    let craters: Vec<TallyCraterInput> = (0..n)
        .map(|k| TallyCraterInput {
            id: ids_a[k],
            lon_deg: lons_a[k],
            lat_deg: lats_a[k],
            measured_radius: radii_a[k],
            is_simple: simple_a[k],
        })
        .collect();

    let elev_v = face_elevation.as_array();
    let area_v = face_area.as_array();
    let lon_v = face_lon.as_array();
    let lat_v = face_lat.as_array();
    let ff_v = face_face_connectivity.as_array();
    let cid_v = crater_id.as_array();
    let active_v = active_faces.as_ref().map(|a| a.as_array());

    let (measurements, orphans) = py
        .detach(|| {
            tally_measure_craters(
                &craters,
                elev_v,
                area_v,
                lon_v,
                lat_v,
                ff_v,
                cid_v,
                active_v,
                tags_complete_in_active,
                surface_radius,
            )
        })
        .map_err(PyValueError::new_err)?;

    let rim_heights = PyArray1::from_iter(py, measurements.iter().map(|m| m.rim_height));
    let floor_elevs = PyArray1::from_iter(py, measurements.iter().map(|m| m.floor_elevation));
    let evaluated = PyArray1::from_iter(py, measurements.iter().map(|m| m.evaluated));
    let has_tags = PyArray1::from_iter(py, measurements.iter().map(|m| m.has_tags));
    let orphan_arr = PyArray1::from_vec(py, orphans);
    Ok((rim_heights, floor_elevs, evaluated, has_tags, orphan_arr))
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

#[pyfunction]
#[pyo3(signature = (
    ids,
    lons,
    lats,
    measured_radii,
    is_simple,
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
pub fn tally_craters_ragged<'py>(
    py: Python<'py>,
    ids: PyReadonlyArray1<'py, u64>,
    lons: PyReadonlyArray1<'py, f64>,
    lats: PyReadonlyArray1<'py, f64>,
    measured_radii: PyReadonlyArray1<'py, f64>,
    is_simple: PyReadonlyArray1<'py, bool>,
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
) -> PyResult<(
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<bool>>,
    Bound<'py, PyArray1<bool>>,
    Bound<'py, PyArray1<u64>>,
)> {
    let ids_a = ids.as_array();
    let lons_a = lons.as_array();
    let lats_a = lats.as_array();
    let radii_a = measured_radii.as_array();
    let simple_a = is_simple.as_array();
    let n = ids_a.len();
    if lons_a.len() != n || lats_a.len() != n || radii_a.len() != n || simple_a.len() != n {
        return Err(PyValueError::new_err(
            "ids, lons, lats, measured_radii, and is_simple must all have the same length",
        ));
    }
    let craters: Vec<TallyCraterInput> = (0..n)
        .map(|k| TallyCraterInput {
            id: ids_a[k],
            lon_deg: lons_a[k],
            lat_deg: lats_a[k],
            measured_radius: radii_a[k],
            is_simple: simple_a[k],
        })
        .collect();

    let elev_v = face_elevation.as_array();
    let area_v = face_area.as_array();
    let lon_v = face_lon.as_array();
    let lat_v = face_lat.as_array();
    let ff_v = face_face_connectivity.as_array();
    let off_arr = crater_id_offsets.as_array();
    let val_arr = crater_id_values.as_array();
    let off_cow = off_arr.as_standard_layout();
    let val_cow = val_arr.as_standard_layout();
    let off_s = off_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("crater_id_offsets must be contiguous"))?;
    let val_s = val_cow
        .as_slice()
        .ok_or_else(|| PyValueError::new_err("crater_id_values must be contiguous"))?;
    let active_v = active_faces.as_ref().map(|a| a.as_array());

    let (measurements, orphans) = py
        .detach(|| {
            tally_measure_craters_ragged(
                &craters,
                elev_v,
                area_v,
                lon_v,
                lat_v,
                ff_v,
                off_s,
                val_s,
                surface_radius,
                active_v,
                tags_complete_in_active,
            )
        })
        .map_err(PyValueError::new_err)?;

    let rim_heights = PyArray1::from_iter(py, measurements.iter().map(|m| m.rim_height));
    let floor_elevs = PyArray1::from_iter(py, measurements.iter().map(|m| m.floor_elevation));
    let evaluated = PyArray1::from_iter(py, measurements.iter().map(|m| m.evaluated));
    let has_tags = PyArray1::from_iter(py, measurements.iter().map(|m| m.has_tags));
    let orphan_arr = PyArray1::from_vec(py, orphans);
    Ok((rim_heights, floor_elevs, evaluated, has_tags, orphan_arr))
}
