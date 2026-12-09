//! PyO3 bindings for crater rim/floor measurement, recognition thresholds, and SFD statistics.

use crate::convert::{
    PyBasicMoonCrater, extract_opt_usize_indices, extract_usize_indices, getattr_optional,
    to_py_err,
};
use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_core::counting::depthcount::{CountedCrater, CountedType};
use cratermaker_core::counting::morphometry::{
    MeasuredMorphometry, MorphometryCraterInput, MorphometryMeasureOptions, infer_morphology_type,
    measure_crater_morphometry_region as measure_crater_morphometry_region_rs,
    measure_craters_morphometry_global as measure_craters_morphometry_global_rs,
    measure_craters_morphometry_ragged as measure_craters_morphometry_ragged_rs,
    measure_single_crater_morphometry_bfs_filtered as measure_single_crater_morphometry_bfs_rs,
};
use cratermaker_core::counting::rim::RimMeasurement;
use cratermaker_core::counting::sfd::{
    DEFAULT_SASH_BINS_PER_DECADE, DEFAULT_SASH_GROWTH_RATE, DEFAULT_SASH_MIN_COUNT,
    DEFAULT_SASH_N_ITERATIONS, DEFAULT_SASH_N_POINTS, DEFAULT_SASH_N_SHIFTS,
    DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION, KdeBandwidth, Presentation, SashConfig, SfdData,
    clean_diameters as clean_diameters_rs, completeness_diameter as completeness_diameter_rs,
    compute_count_errors as compute_count_errors_rs, compute_cumulative as compute_cumulative_rs,
    compute_differential as compute_differential_rs, compute_hartmann as compute_hartmann_rs,
    compute_relative as compute_relative_rs, cumulative_stencil_grid as cumulative_stencil_grid_rs,
    cumulative_stencil_to_presentation as cumulative_stencil_to_presentation_rs,
    equilibrium_models as equilibrium_models_rs, equilibrium_sfd_curve as equilibrium_sfd_curve_rs,
    geometric_saturation_sfd as geometric_saturation_sfd_rs,
    make_diameter_bins as make_diameter_bins_rs, r_to_csfd_integrate as r_to_csfd_integrate_rs,
    r_to_csfd_quadrature_nodes as r_to_csfd_quadrature_nodes_rs,
    resolve_diameters_from_columns as resolve_diameters_from_columns_rs,
};
use cratermaker_core::counting::{
    BatchCraterTagInput, CountingRegionView, FaceOneRingTopology, TallyCraterInput,
    TallyExecutionCrater, apply_selected_batch_cookie_cutting,
    coalesce_crater_export_columns as coalesce_crater_export_columns_rs,
    collect_interior_existing_ids, execute_tally_ragged,
    filter_diameters_in_cap as filter_diameters_in_cap_rs,
    select_batch_crater_tag_and_interior_faces, select_crater_tag_and_interior_faces_1ring,
    tally_craters as tally_craters_rs,
};
use numpy::{PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PySequence, PySlice};
use std::borrow::Cow;

/// Two arrays of floats, one value per crater.
type ArrayPair<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

/// Pending custom-subclass tally measurements `(measured_indices, measured_relief, pending_remove_ids)`.
type CustomTallyPending<'py> = (Vec<usize>, Bound<'py, PyArray1<f64>>, Vec<u64>);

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

fn rim_tuple(rim: Option<RimMeasurement>) -> (f64, f64, f64) {
    rim.map_or((f64::NAN, f64::NAN, f64::NAN), |m| {
        (m.radius, m.rim_height, m.floor_elevation)
    })
}

/// Measure the observed craters (see `cratermaker_core::counting::tally_craters`) from the global surface arrays and the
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
    let (ids, lons, lats, radii, multiring) = (
        ids.as_slice()?,
        lons.as_slice()?,
        lats.as_slice()?,
        radii.as_slice()?,
        multiring.as_slice()?,
    );
    let n = ids.len();
    if [lons.len(), lats.len(), radii.len(), multiring.len()]
        .iter()
        .any(|&l| l != n)
    {
        return Err(PyValueError::new_err(
            "ids, lons, lats, radii and multiring must all have the same length",
        ));
    }
    let craters: Vec<TallyCraterInput> = (0..n)
        .map(|k| TallyCraterInput {
            id: ids[k],
            lon_deg: lons[k],
            lat_deg: lats[k],
            radius: radii[k],
            multiring: multiring[k],
        })
        .collect();
    let (offsets, values) = (crater_id_offsets.as_slice()?, crater_id_values.as_slice()?);
    let (elevation, area, lon, lat) = (
        face_elevation.as_array(),
        face_area.as_array(),
        face_lon.as_array(),
        face_lat.as_array(),
    );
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
        .map_err(to_py_err)?;

    let rims: Vec<(f64, f64, f64)> = measurements.iter().map(|m| rim_tuple(m.rim)).collect();
    let d = PyDict::new(py);
    d.set_item("radius", PyArray1::from_iter(py, rims.iter().map(|r| r.0)))?;
    d.set_item(
        "rim_height",
        PyArray1::from_iter(py, rims.iter().map(|r| r.1)),
    )?;
    d.set_item(
        "floor_elevation",
        PyArray1::from_iter(py, rims.iter().map(|r| r.2)),
    )?;
    d.set_item(
        "evaluated",
        PyArray1::from_iter(py, measurements.iter().map(|m| m.evaluated)),
    )?;
    d.set_item(
        "has_tags",
        PyArray1::from_iter(py, measurements.iter().map(|m| m.has_tags)),
    )?;
    d.set_item("orphan_ids", PyArray1::from_vec(py, orphans))?;
    Ok(d)
}

/// Discriminant code for [`cratermaker_core::counting::depthcount::CountedType::Simple`].
pub const COUNTED_SIMPLE: i8 = 0;
/// Discriminant code for [`cratermaker_core::counting::depthcount::CountedType::NonSimple`].
pub const COUNTED_NON_SIMPLE: i8 = 1;
/// Discriminant code for [`cratermaker_core::counting::depthcount::CountedType::Unknown`].
pub const COUNTED_UNKNOWN: i8 = 2;

/// The depth-to-diameter counting model (see `cratermaker_core::counting::depthcount`).
#[pyclass(
    name = "DepthCountModel",
    module = "cratermaker.bindings.counting_bindings",
    frozen
)]
pub struct PyDepthCountModel {
    pub(crate) inner: cratermaker_core::counting::depthcount::DepthCountModel,
}

#[pymethods]
impl PyDepthCountModel {
    #[new]
    #[pyo3(signature = (d_over_d_cutoff, gamma, kv1=None, transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER))]
    fn new(d_over_d_cutoff: f64, gamma: f64, kv1: Option<f64>, transition_diameter: f64) -> Self {
        Self {
            inner: cratermaker_core::counting::depthcount::DepthCountModel {
                d_over_d_cutoff,
                kv1,
                gamma,
                transition_diameter,
            },
        }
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
        use cratermaker_core::counting::depthcount::{CountedCrater, CountedType};
        let (d, m, i, t) = (
            diameters.as_slice()?,
            measured_d_over_d.as_slice()?,
            initial_d_over_d.as_slice()?,
            morphology.as_slice()?,
        );
        let n = d.len();
        if [m.len(), i.len(), t.len()].iter().any(|&l| l != n) {
            return Err(PyValueError::new_err(
                "all arrays must have the same length",
            ));
        }
        let model = self.inner;
        let (kd, kv) = py.detach(|| {
            let known = |v: f64| (!v.is_nan()).then_some(v);
            let craters: Vec<CountedCrater> = (0..n)
                .map(|k| CountedCrater {
                    diameter: d[k],
                    measured_d_over_d: known(m[k]),
                    initial_d_over_d: known(i[k]),
                    morphology: match t[k] {
                        COUNTED_SIMPLE => CountedType::Simple,
                        COUNTED_NON_SIMPLE => CountedType::NonSimple,
                        _ => CountedType::Unknown,
                    },
                })
                .collect();
            model.degradation_and_visibility_batch(&craters)
        });
        Ok((PyArray1::from_vec(py, kd), PyArray1::from_vec(py, kv)))
    }

    /// Evaluate `(degradation_state, visibility)` for a single Python `Crater` object.
    fn evaluate_one(&self, crater: &Bound<'_, PyAny>) -> PyResult<(f64, f64)> {
        let py = crater.py();
        let fixed_opt = crater.getattr(intern!(py, "_fixed")).ok();
        let diameter: f64 = match &fixed_opt {
            Some(f) => match f.getattr(intern!(py, "diameter")) {
                Ok(v) if !v.is_none() => v.extract()?,
                _ => crater.getattr(intern!(py, "diameter"))?.extract()?,
            },
            None => crater.getattr(intern!(py, "diameter"))?.extract()?,
        };
        let measured_d_over_d: Option<f64> =
            getattr_optional(crater, "measured_depth_to_diameter")?;
        let initial_d_over_d: Option<f64> = match &fixed_opt {
            Some(f) => match getattr_optional::<f64>(f, "depth_to_diameter")? {
                Some(v) => Some(v),
                None => getattr_optional(crater, "depth_to_diameter")?,
            },
            None => getattr_optional(crater, "depth_to_diameter")?,
        };
        let mtype: Option<String> = match &fixed_opt {
            Some(f) => match f.getattr(intern!(py, "morphology_type")) {
                Ok(v) if !v.is_none() => Some(v.extract()?),
                Ok(_) => None,
                Err(_) => getattr_optional(crater, "morphology_type")?,
            },
            None => getattr_optional(crater, "morphology_type")?,
        };
        let morphology = classify_counted_type(mtype.as_deref());
        let cc = CountedCrater {
            diameter,
            measured_d_over_d: measured_d_over_d.filter(|v| !v.is_nan()),
            initial_d_over_d: initial_d_over_d.filter(|v| !v.is_nan()),
            morphology,
        };
        Ok((
            self.inner.degradation_state(&cc),
            self.inner.visibility(&cc),
        ))
    }
}

fn classify_counted_type(mtype: Option<&str>) -> CountedType {
    match mtype {
        None => CountedType::Unknown,
        Some(s) if s.eq_ignore_ascii_case("UNKNOWN") => CountedType::Unknown,
        Some("simple") => CountedType::Simple,
        Some(_) => CountedType::NonSimple,
    }
}

fn extract_slice_or_i64_array<'py>(obj: &Bound<'py, PyAny>, length: usize) -> PyResult<Vec<i64>> {
    if obj.is_instance_of::<PySlice>() {
        let slice: &Bound<'py, PySlice> = obj.cast()?;
        let idx = slice.indices(length as isize)?;
        if idx.step == 0 {
            return Err(PyValueError::new_err("slice step cannot be zero"));
        }
        let mut out = Vec::with_capacity(idx.slicelength);
        let mut i = idx.start;
        if idx.step > 0 {
            while i < idx.stop {
                out.push(i as i64);
                i += idx.step;
            }
        } else {
            while i > idx.stop {
                out.push(i as i64);
                i += idx.step;
            }
        }
        Ok(out)
    } else if let Ok(arr) = obj.extract::<PyReadonlyArray1<'py, i64>>() {
        Ok(arr.as_slice()?.to_vec())
    } else {
        let any_arr = obj.extract::<Vec<i64>>()?;
        Ok(any_arr)
    }
}

fn extract_opt_face_array<'py>(
    py: Python<'py>,
    obj: Option<&Bound<'py, PyAny>>,
    n_face: usize,
) -> PyResult<Option<PyReadonlyArray1<'py, i64>>> {
    let Some(o) = obj else {
        return Ok(None);
    };
    if o.is_none() {
        return Ok(None);
    }
    if o.is_instance_of::<PySlice>() {
        let slice: &Bound<'py, PySlice> = o.cast()?;
        let idx = slice.indices(n_face as isize)?;
        if idx.start == 0 && idx.stop == n_face as isize && idx.step == 1 {
            return Ok(None);
        }
        let vals = extract_slice_or_i64_array(o, n_face)?;
        Ok(Some(PyArray1::from_vec(py, vals).readonly()))
    } else {
        Ok(Some(o.extract::<PyReadonlyArray1<'py, i64>>()?))
    }
}

fn extract_crater_id_radius_diameter(crater: &Bound<'_, PyAny>) -> PyResult<(u64, f64, f64)> {
    let py = crater.py();
    if let Ok(fix_obj) = crater.getattr(intern!(py, "_fixed"))
        && let (Ok(id_obj), Ok(r_obj)) = (
            fix_obj.getattr(intern!(py, "id")),
            fix_obj.getattr(intern!(py, "radius")),
        )
        && !id_obj.is_none()
        && !r_obj.is_none()
    {
        let id: u64 = id_obj.extract()?;
        let radius: f64 = r_obj.extract()?;
        let diameter: f64 = match fix_obj.getattr(intern!(py, "diameter")) {
            Ok(d_obj) if !d_obj.is_none() => d_obj.extract()?,
            _ => 2.0 * radius,
        };
        return Ok((id, radius, diameter));
    }
    let id: u64 = crater.getattr(intern!(py, "id"))?.extract()?;
    let radius: f64 = crater.getattr(intern!(py, "radius"))?.extract()?;
    let diameter: f64 = getattr_optional(crater, "diameter")?.unwrap_or(2.0 * radius);
    Ok((id, radius, diameter))
}

fn extract_crater_diameter(crater: &Bound<'_, PyAny>) -> PyResult<f64> {
    let py = crater.py();
    if let Ok(fix_obj) = crater.getattr(intern!(py, "_fixed"))
        && let Ok(d_obj) = fix_obj.getattr(intern!(py, "diameter"))
        && !d_obj.is_none()
    {
        return d_obj.extract();
    }
    crater.getattr(intern!(py, "diameter"))?.extract()
}

pub(crate) fn extract_tally_execution_crater(
    obj: &Bound<'_, PyAny>,
) -> PyResult<TallyExecutionCrater> {
    let py = obj.py();
    let fix_opt = obj.getattr(intern!(py, "_fixed")).ok();
    let (id, radius, diameter) = extract_crater_id_radius_diameter(obj)?;
    let mut loc: Option<(f64, f64)> = None;
    if let Ok(var_obj) = obj.getattr(intern!(py, "_var"))
        && let Ok(mloc) = var_obj.getattr(intern!(py, "_measured_location"))
        && !mloc.is_none()
    {
        loc = Some(mloc.extract()?);
    }
    if loc.is_none()
        && let Some(ref fix_obj) = fix_opt
        && let Ok(floc) = fix_obj.getattr(intern!(py, "location"))
        && !floc.is_none()
    {
        loc = Some(floc.extract()?);
    }
    if loc.is_none() {
        loc = getattr_optional(obj, "measured_location")?.or(getattr_optional(obj, "location")?);
    }
    let (lon_deg, lat_deg) = loc.ok_or_else(|| {
        PyValueError::new_err("observed crater must define a (lon, lat) location")
    })?;
    let mtype: Option<String> = match &fix_opt {
        Some(fix_obj) => match fix_obj.getattr(intern!(py, "morphology_type")) {
            Ok(v) if !v.is_none() => Some(v.extract()?),
            Ok(_) => None,
            Err(_) => getattr_optional(obj, "morphology_type")?,
        },
        None => getattr_optional(obj, "morphology_type")?,
    };
    let multiring = mtype.as_deref() == Some("multiring");
    let morphology = classify_counted_type(mtype.as_deref());
    let initial_d_over_d: Option<f64> = match &fix_opt {
        Some(fix_obj) => {
            if let (Ok(rh), Ok(fe)) = (
                fix_obj.getattr(intern!(py, "rim_height")),
                fix_obj.getattr(intern!(py, "floor_elevation")),
            ) && !rh.is_none()
                && !fe.is_none()
                && diameter > 0.0
            {
                let rh_f: f64 = rh.extract()?;
                let fe_f: f64 = fe.extract()?;
                Some((rh_f - fe_f) / diameter)
            } else {
                getattr_optional(obj, "depth_to_diameter")?
            }
        }
        None => getattr_optional(obj, "depth_to_diameter")?,
    };

    Ok(TallyExecutionCrater {
        id,
        lon_deg,
        lat_deg,
        radius,
        diameter,
        multiring,
        initial_d_over_d,
        morphology,
        measured_d_scale: 1.0,
    })
}

/// Consolidated single-call `Counting.tally` execution on `RaggedFaceData`.
///
/// Measures all `craters` in parallel directly on `crater_tags` (no `.to_csr()` copy), updates
/// `Crater._var` measurements in-place, evaluates `depth_model` when provided, removes unrecognized/orphan
/// IDs from `crater_tags` (`O(local_faces)` when `<= 32` IDs have cached `tagged_faces`), and pops removed
/// IDs from `observed_dict` and `tagged_faces_dict`.
///
/// When `depth_model` is `None` (custom subclass overriding `measure_degradation_state` or `visibility_function`),
/// returns `(measured_indices, measured_relief, pending_remove_ids)` so the custom hook can run before tag removal.
#[pyfunction]
#[pyo3(signature = (
    craters,
    face_elevation,
    face_area,
    face_lon,
    face_lat,
    face_face_connectivity,
    crater_tags,
    surface_radius,
    *,
    active_faces=None,
    tags_complete_in_active=false,
    is_full_tally=true,
    prune_faces=None,
    depth_model=None,
    observed_dict=None,
    tagged_faces_dict=None,
))]
#[allow(clippy::too_many_arguments)]
pub fn run_tally<'py>(
    py: Python<'py>,
    craters: &Bound<'py, PySequence>,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    crater_tags: &Bound<'py, PyRaggedFaceData>,
    surface_radius: f64,
    active_faces: Option<&Bound<'py, PyAny>>,
    tags_complete_in_active: bool,
    is_full_tally: bool,
    prune_faces: Option<&Bound<'py, PyAny>>,
    depth_model: Option<&PyDepthCountModel>,
    observed_dict: Option<&Bound<'py, PyDict>>,
    tagged_faces_dict: Option<&Bound<'py, PyDict>>,
) -> PyResult<Option<CustomTallyPending<'py>>> {
    let n_obs = craters.len()?;
    let mut crater_objs = Vec::with_capacity(n_obs);
    let mut inputs = Vec::with_capacity(n_obs);
    for k in 0..n_obs {
        let item = craters.get_item(k)?;
        inputs.push(extract_tally_execution_crater(&item)?);
        crater_objs.push(item);
    }

    let n_face = face_elevation.len()?;
    let active_ro = extract_opt_face_array(py, active_faces, n_face)?;
    let prune_ro = extract_opt_face_array(py, prune_faces, n_face)?;
    let prune_usize = extract_opt_usize_indices(&prune_ro)?;

    let (elev, area, lon, lat) = (
        face_elevation.as_array(),
        face_area.as_array(),
        face_lon.as_array(),
        face_lat.as_array(),
    );
    let ff = face_face_connectivity.as_array();
    let active_view = active_ro.as_ref().map(|a| a.as_array());
    let model_opt = depth_model.map(|m| m.inner);

    let mut tags_borrow = crater_tags.try_borrow_mut()?;
    let tags_inner = &mut tags_borrow.inner;

    // Defer tag pruning slightly when `tagged_faces_dict` is available so <= 32 removals use localized face lists!
    let res = py
        .detach(|| {
            let mut r = execute_tally_ragged(
                &inputs,
                elev,
                area,
                lon,
                lat,
                ff,
                tags_inner,
                surface_radius,
                active_view,
                tags_complete_in_active,
                is_full_tally,
                None,
                None,
            )?;
            if let Some(model) = model_opt {
                if r.measured_indices.is_empty() {
                    r.degradation_state = Some(Vec::new());
                } else {
                    let counted: Vec<CountedCrater> = r
                        .measured_indices
                        .iter()
                        .enumerate()
                        .map(|(j, &k)| {
                            let c = &inputs[k];
                            let meas_diam = 2.0 * r.measured_radius[j] * c.measured_d_scale;
                            let md = if meas_diam.is_finite() && meas_diam > 0.0 {
                                let v = r.measured_relief[j] / meas_diam;
                                (!v.is_nan()).then_some(v)
                            } else {
                                None
                            };
                            CountedCrater {
                                diameter: c.diameter,
                                measured_d_over_d: md,
                                initial_d_over_d: c.initial_d_over_d.filter(|v| !v.is_nan()),
                                morphology: c.morphology,
                            }
                        })
                        .collect();
                    let (kd, kv) = model.degradation_and_visibility_batch(&counted);
                    for (j, &k) in r.measured_indices.iter().enumerate() {
                        if kd[j] >= kv[j] {
                            r.removed_ids.push(inputs[k].id);
                        }
                    }
                    r.degradation_state = Some(kd);
                }
            }
            Ok::<_, cratermaker_core::CratermakerError>(r)
        })
        .map_err(to_py_err)?;

    for (j, &k) in res.measured_indices.iter().enumerate() {
        let c_obj = &crater_objs[k];
        if let Ok(var_obj) = c_obj.getattr("_var") {
            var_obj.setattr("measured_radius", res.measured_radius[j])?;
            var_obj.setattr("_measured_rim_height", res.measured_rim_height[j])?;
            var_obj.setattr("_measured_floor_elevation", res.measured_floor_elevation[j])?;
            if let Some(ref kd) = res.degradation_state {
                var_obj.setattr("_degradation_state", kd[j])?;
            }
        } else {
            c_obj.setattr("measured_radius", res.measured_radius[j])?;
            c_obj.setattr("measured_rim_height", res.measured_rim_height[j])?;
            c_obj.setattr("measured_floor_elevation", res.measured_floor_elevation[j])?;
            if let Some(ref kd) = res.degradation_state {
                c_obj.setattr("degradation_state", kd[j])?;
            }
        }
    }

    if model_opt.is_some() {
        if !res.removed_ids.is_empty() {
            prune_removed_ids_in_place(
                tags_inner,
                &res.removed_ids,
                prune_usize.as_deref(),
                observed_dict,
                tagged_faces_dict,
            )?;
        }
        Ok(None)
    } else {
        Ok(Some((
            res.measured_indices,
            PyArray1::from_vec(py, res.measured_relief),
            res.removed_ids,
        )))
    }
}

fn prune_removed_ids_in_place(
    tags_inner: &mut cratermaker_core::surface::ragged::RaggedFaceData,
    removed_ids: &[u64],
    prune_faces: Option<&[usize]>,
    observed_dict: Option<&Bound<'_, PyDict>>,
    tagged_faces_dict: Option<&Bound<'_, PyDict>>,
) -> PyResult<()> {
    if removed_ids.is_empty() {
        return Ok(());
    }
    let mut used_fast_lists = false;
    if removed_ids.len() <= 32
        && let Some(tf_dict) = tagged_faces_dict
    {
        let mut lists: Vec<Vec<usize>> = Vec::with_capacity(removed_ids.len());
        let mut all_found = true;
        for &uid in removed_ids {
            if let Some(tf_obj) = tf_dict.get_item(uid)?
                && let Ok(tf_arr) = tf_obj.extract::<PyReadonlyArray1<'_, i64>>()
            {
                lists.push(extract_usize_indices(&tf_arr)?);
            } else {
                all_found = false;
                break;
            }
        }
        if all_found {
            let refs: Vec<&[usize]> = lists.iter().map(Vec::as_slice).collect();
            tags_inner
                .remove_u64_face_lists(removed_ids, &refs)
                .map_err(to_py_err)?;
            used_fast_lists = true;
        }
    }
    if !used_fast_lists {
        tags_inner
            .remove_u64(removed_ids, prune_faces)
            .map_err(to_py_err)?;
    }
    for &uid in removed_ids {
        if let Some(obs) = observed_dict {
            let _ = obs.del_item(uid);
        }
        if let Some(tf) = tagged_faces_dict {
            let _ = tf.del_item(uid);
        }
    }
    Ok(())
}

/// Remove a batch of `crater_ids` from `crater_tags`, `observed_dict`, and `tagged_faces_dict` in one Rust call.
#[pyfunction]
#[pyo3(signature = (crater_ids, crater_tags=None, prune_faces=None, observed_dict=None, tagged_faces_dict=None, n_face=0))]
pub fn remove_crater_ids<'py>(
    py: Python<'py>,
    crater_ids: PyReadonlyArray1<'py, u64>,
    crater_tags: Option<&Bound<'py, PyRaggedFaceData>>,
    prune_faces: Option<&Bound<'py, PyAny>>,
    observed_dict: Option<&Bound<'py, PyDict>>,
    tagged_faces_dict: Option<&Bound<'py, PyDict>>,
    n_face: usize,
) -> PyResult<()> {
    let ids = crater_ids.as_slice()?;
    if ids.is_empty() {
        return Ok(());
    }
    if let Some(tags) = crater_tags {
        let mut borrow = tags.try_borrow_mut()?;
        let nf = if n_face > 0 {
            n_face
        } else {
            borrow.inner.n_face()
        };
        let prune_ro = extract_opt_face_array(py, prune_faces, nf)?;
        let prune_usize = extract_opt_usize_indices(&prune_ro)?;
        prune_removed_ids_in_place(
            &mut borrow.inner,
            ids,
            prune_usize.as_deref(),
            observed_dict,
            tagged_faces_dict,
        )?;
    } else {
        for &uid in ids {
            if let Some(obs) = observed_dict {
                let _ = obs.del_item(uid);
            }
            if let Some(tf) = tagged_faces_dict {
                let _ = tf.del_item(uid);
            }
        }
    }
    Ok(())
}

fn resolve_or_create_crater_tags<'py>(
    py: Python<'py>,
    surface: &Bound<'py, PyAny>,
    tally_long_name: &str,
    crater_tags: Option<&Bound<'py, PyRaggedFaceData>>,
) -> PyResult<Bound<'py, PyRaggedFaceData>> {
    if let Some(tags) = crater_tags {
        return Ok(tags.clone());
    }
    let ragged_map = surface.getattr(intern!(py, "ragged"))?;
    if !ragged_map.contains("crater_id")? {
        let kwargs = PyDict::new(py);
        kwargs.set_item("name", "crater_id")?;
        kwargs.set_item("long_name", tally_long_name)?;
        kwargs.set_item("tag", py.None())?;
        surface.call_method("add_tag", (), Some(&kwargs))?;
    }
    let cid_any = ragged_map.get_item("crater_id")?;
    Ok(cid_any.cast()?.clone())
}

/// Select `tag_faces` and `interior_faces`, push `crater.id` onto `crater_tags`, and cookie-cut smaller
/// overlapped craters in `observed_dict` / `tagged_faces_dict` in a single Rust call.
#[pyfunction]
#[pyo3(signature = (
    crater,
    base_face_indices,
    face_distance,
    region_radius,
    min_faces,
    face_node_connectivity,
    node_face_connectivity,
    n_face,
    n_node,
    fill_value,
    surface,
    tally_long_name,
    observed_dict,
    tagged_faces_dict,
    is_local_face=None,
    crater_tags=None,
    *,
    face_edge_connectivity=None,
    face_face_connectivity=None,
    edge_face_connectivity=None,
    edge_node_connectivity=None,
    n_edge=0,
))]
#[allow(clippy::too_many_arguments, unused_variables)]
pub fn tag_and_cookie_cut_crater<'py>(
    py: Python<'py>,
    crater: &Bound<'py, PyAny>,
    base_face_indices: &Bound<'py, PyAny>,
    face_distance: PyReadonlyArray1<'py, f64>,
    region_radius: f64,
    min_faces: usize,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    n_face: usize,
    n_node: usize,
    fill_value: i64,
    surface: &Bound<'py, PyAny>,
    tally_long_name: &str,
    observed_dict: &Bound<'py, PyDict>,
    tagged_faces_dict: &Bound<'py, PyDict>,
    is_local_face: Option<PyReadonlyArray1<'py, bool>>,
    crater_tags: Option<&Bound<'py, PyRaggedFaceData>>,
    face_edge_connectivity: Option<PyReadonlyArray2<'py, i64>>,
    face_face_connectivity: Option<PyReadonlyArray2<'py, i64>>,
    edge_face_connectivity: Option<PyReadonlyArray2<'py, i64>>,
    edge_node_connectivity: Option<PyReadonlyArray2<'py, i64>>,
    n_edge: usize,
) -> PyResult<bool> {
    let (crater_id, crater_radius, crater_diameter) = extract_crater_id_radius_diameter(crater)?;

    let base_ro: Option<PyReadonlyArray1<'py, i64>> =
        if base_face_indices.is_instance_of::<PySlice>() {
            None
        } else {
            base_face_indices
                .extract::<PyReadonlyArray1<'py, i64>>()
                .ok()
        };
    let base_cow: Cow<'_, [i64]> = match &base_ro {
        Some(arr) => Cow::Borrowed(arr.as_slice()?),
        None => Cow::Owned(extract_slice_or_i64_array(base_face_indices, n_face)?),
    };
    let fd_slice = face_distance.as_slice()?;
    let local_slice = match &is_local_face {
        Some(a) => Some(a.as_slice()?),
        None => None,
    };

    let topology = FaceOneRingTopology {
        face_node: face_node_connectivity.as_array(),
        node_face: node_face_connectivity.as_array(),
        n_face,
        n_node,
        fill_value,
    };

    let selected = py
        .detach(|| {
            select_crater_tag_and_interior_faces_1ring(
                &base_cow,
                fd_slice,
                region_radius,
                crater_radius,
                min_faces,
                &topology,
                local_slice,
            )
        })
        .map_err(to_py_err)?;

    let Some((tag_faces, interior_faces)) = selected else {
        return Ok(false);
    };

    let cid_rdata = resolve_or_create_crater_tags(py, surface, tally_long_name, crater_tags)?;
    let mut tags_borrow = cid_rdata.try_borrow_mut()?;

    let tag_usize: Vec<usize> = tag_faces.iter().map(|&f| f as usize).collect();
    tags_borrow
        .inner
        .push_u64(&tag_usize, crater_id)
        .map_err(to_py_err)?;

    let tag_arr = PyArray1::from_vec(py, tag_faces);
    tagged_faces_dict.set_item(crater_id, &tag_arr)?;
    observed_dict.set_item(crater_id, crater)?;

    if !interior_faces.is_empty() {
        let int_usize: Vec<usize> = interior_faces.iter().map(|&f| f as usize).collect();
        let unique_ids = tags_borrow
            .inner
            .unique_u64(Some(&int_usize))
            .map_err(to_py_err)?;
        if !unique_ids.is_empty() {
            let mut removes: Vec<u64> = Vec::new();
            for uid in unique_ids {
                if uid == crater_id {
                    continue;
                }
                if let Some(obs) = observed_dict.get_item(uid)? {
                    let obs_d = extract_crater_diameter(&obs)?;
                    if obs_d < crater_diameter {
                        removes.push(uid);
                    }
                }
            }
            if !removes.is_empty() {
                tags_borrow
                    .inner
                    .remove_u64(&removes, Some(&int_usize))
                    .map_err(to_py_err)?;
                for rem_id in removes {
                    let tf_opt = tagged_faces_dict.get_item(rem_id)?;
                    let tf_usize = match tf_opt {
                        Some(tf_obj) => {
                            let tf_arr: PyReadonlyArray1<'_, i64> = tf_obj.extract()?;
                            Some(extract_usize_indices(&tf_arr)?)
                        }
                        None => None,
                    };
                    let still_present = tags_borrow
                        .inner
                        .contains_u64(rem_id, tf_usize.as_deref())
                        .map_err(to_py_err)?;
                    if !still_present {
                        let _ = observed_dict.del_item(rem_id);
                        let _ = tagged_faces_dict.del_item(rem_id);
                    }
                }
            }
        }
    }

    Ok(true)
}

/// Batched emplacement tagging and sequential size-gated cookie-cutting in a single FFI call.
///
/// Computes 1-ring `tag_faces` and `interior_faces` across the batch inside `py.detach` (parallelized
/// via Rayon when `>= 4` craters), queries `observed_dict` / `tagged_faces_dict` ONLY for the few
/// pre-existing crater IDs actually present on `interior_faces`, runs sequential cookie-cutting in Rust
/// without holding the GIL, and synchronizes `observed_dict` and `tagged_faces_dict`.
///
/// Returns the number of craters in `craters` that qualified for tagging (`>= min_faces`).
#[pyfunction]
#[pyo3(signature = (
    craters,
    base_face_indices_list,
    face_distance_list,
    region_radii,
    min_faces,
    face_node_connectivity,
    node_face_connectivity,
    n_face,
    n_node,
    fill_value,
    surface,
    tally_long_name,
    observed_dict,
    tagged_faces_dict,
    is_local_face=None,
    crater_tags=None,
))]
#[allow(clippy::too_many_arguments)]
pub fn tag_and_cookie_cut_craters_batch<'py>(
    py: Python<'py>,
    craters: &Bound<'py, PySequence>,
    base_face_indices_list: &Bound<'py, PySequence>,
    face_distance_list: &Bound<'py, PySequence>,
    region_radii: Vec<f64>,
    min_faces: usize,
    face_node_connectivity: PyReadonlyArray2<'py, i64>,
    node_face_connectivity: PyReadonlyArray2<'py, i64>,
    n_face: usize,
    n_node: usize,
    fill_value: i64,
    surface: &Bound<'py, PyAny>,
    tally_long_name: &str,
    observed_dict: &Bound<'py, PyDict>,
    tagged_faces_dict: &Bound<'py, PyDict>,
    is_local_face: Option<PyReadonlyArray1<'py, bool>>,
    crater_tags: Option<&Bound<'py, PyRaggedFaceData>>,
) -> PyResult<usize> {
    let m = craters.len()?;
    if m == 0 {
        return Ok(0);
    }
    if base_face_indices_list.len()? != m
        || face_distance_list.len()? != m
        || region_radii.len() != m
    {
        return Err(PyValueError::new_err(
            "craters, base_face_indices_list, face_distance_list, and region_radii must have equal length",
        ));
    }

    let mut crater_objs: Vec<Bound<'py, PyAny>> = Vec::with_capacity(m);
    let mut ids_rads_diams: Vec<(u64, f64, f64)> = Vec::with_capacity(m);
    let mut base_ro_list: Vec<Option<PyReadonlyArray1<'py, i64>>> = Vec::with_capacity(m);
    let mut base_owned_list: Vec<Vec<i64>> = Vec::with_capacity(m);
    let mut fd_ro_list: Vec<PyReadonlyArray1<'py, f64>> = Vec::with_capacity(m);

    for k in 0..m {
        let c_obj = craters.get_item(k)?;
        ids_rads_diams.push(extract_crater_id_radius_diameter(&c_obj)?);
        crater_objs.push(c_obj);

        let bf_obj = base_face_indices_list.get_item(k)?;
        if !bf_obj.is_instance_of::<PySlice>()
            && let Ok(ro) = bf_obj.extract::<PyReadonlyArray1<'py, i64>>()
        {
            base_ro_list.push(Some(ro));
            base_owned_list.push(Vec::new());
        } else {
            base_owned_list.push(extract_slice_or_i64_array(&bf_obj, n_face)?);
            base_ro_list.push(None);
        }

        let fd_obj = face_distance_list.get_item(k)?;
        fd_ro_list.push(fd_obj.extract::<PyReadonlyArray1<'py, f64>>()?);
    }

    let mut inputs: Vec<BatchCraterTagInput<'_>> = Vec::with_capacity(m);
    for k in 0..m {
        let (crater_id, crater_radius, crater_diameter) = ids_rads_diams[k];
        let base_faces: &[i64] = match &base_ro_list[k] {
            Some(ro) => ro.as_slice()?,
            None => base_owned_list[k].as_slice(),
        };
        let face_distance = fd_ro_list[k].as_slice()?;
        inputs.push(BatchCraterTagInput {
            crater_id,
            crater_radius,
            crater_diameter,
            base_faces,
            face_distance,
            region_radius: region_radii[k],
        });
    }

    let local_slice = match &is_local_face {
        Some(a) => Some(a.as_slice()?),
        None => None,
    };
    let topology = FaceOneRingTopology {
        face_node: face_node_connectivity.as_array(),
        node_face: node_face_connectivity.as_array(),
        n_face,
        n_node,
        fill_value,
    };

    let selected = py
        .detach(|| {
            select_batch_crater_tag_and_interior_faces(&inputs, min_faces, &topology, local_slice)
        })
        .map_err(to_py_err)?;

    let n_tagged = selected.iter().filter(|s| s.is_some()).count();
    if n_tagged == 0 {
        return Ok(0);
    }

    let cid_rdata = resolve_or_create_crater_tags(py, surface, tally_long_name, crater_tags)?;
    let mut tags_borrow = cid_rdata.try_borrow_mut()?;

    let preexisting_ids =
        collect_interior_existing_ids(&tags_borrow.inner, &selected).map_err(to_py_err)?;

    let mut obs_diameters: Vec<(u64, f64)> = Vec::with_capacity(preexisting_ids.len());
    let mut known_tag_faces: Vec<(u64, Vec<usize>)> = Vec::new();

    if !preexisting_ids.is_empty() {
        let max_batch_diam = inputs
            .iter()
            .zip(selected.iter())
            .filter_map(|(inp, sel)| sel.as_ref().map(|_| inp.crater_diameter))
            .fold(0.0_f64, f64::max);
        for uid in preexisting_ids {
            if let Some(obs) = observed_dict.get_item(uid)? {
                let obs_d = extract_crater_diameter(&obs)?;
                obs_diameters.push((uid, obs_d));
                if obs_d < max_batch_diam
                    && let Some(tf_obj) = tagged_faces_dict.get_item(uid)?
                {
                    let tf_arr: PyReadonlyArray1<'_, i64> = tf_obj.extract()?;
                    known_tag_faces.push((uid, extract_usize_indices(&tf_arr)?));
                }
            }
        }
    }

    let tags_inner = &mut tags_borrow.inner;
    let mut outcome = py
        .detach(|| {
            apply_selected_batch_cookie_cutting(
                &inputs,
                selected,
                tags_inner,
                &obs_diameters,
                known_tag_faces,
            )
        })
        .map_err(to_py_err)?;
    drop(tags_borrow);

    for &rem_id in &outcome.completely_removed_ids {
        let _ = observed_dict.del_item(rem_id);
        let _ = tagged_faces_dict.del_item(rem_id);
    }
    for k in 0..m {
        if outcome.survived_in_batch[k]
            && let Some(tag_faces) = outcome.tag_faces_per_crater[k].take()
        {
            let cid = inputs[k].crater_id;
            let tag_arr = PyArray1::from_vec(py, tag_faces);
            tagged_faces_dict.set_item(cid, &tag_arr)?;
            observed_dict.set_item(cid, &crater_objs[k])?;
        }
    }

    Ok(n_tagged)
}

fn sfd_data_to_dict<'py>(py: Python<'py>, data: SfdData) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("presentation", data.presentation)?;
    d.set_item("method", data.method)?;
    d.set_item("x", PyArray1::from_vec(py, data.x))?;
    d.set_item("y", PyArray1::from_vec(py, data.y))?;
    match data.y_lo {
        Some(v) => d.set_item("y_lo", PyArray1::from_vec(py, v))?,
        None => d.set_item("y_lo", py.None())?,
    }
    match data.y_hi {
        Some(v) => d.set_item("y_hi", PyArray1::from_vec(py, v))?,
        None => d.set_item("y_hi", py.None())?,
    }
    match data.edges {
        Some(v) => d.set_item("edges", PyArray1::from_vec(py, v))?,
        None => d.set_item("edges", py.None())?,
    }
    match data.counts {
        Some(v) => d.set_item("counts", PyArray1::from_vec(py, v))?,
        None => d.set_item("counts", py.None())?,
    }
    d.set_item("n_craters", data.n_craters)?;
    Ok(d)
}

fn parse_kde_bandwidth(obj: Option<&Bound<'_, PyAny>>) -> PyResult<KdeBandwidth> {
    let Some(val) = obj else {
        return Ok(KdeBandwidth::Silverman);
    };
    if let Ok(s) = val.extract::<&str>() {
        return KdeBandwidth::from_str_rule(s).map_err(to_py_err);
    }
    if let Ok(f) = val.extract::<f64>() {
        return Ok(KdeBandwidth::Scalar(f));
    }
    Err(PyValueError::new_err(
        "kde_bandwidth must be 'silverman', 'scott', or a positive float",
    ))
}

/// Mesh-tagging completeness diameter (m) from the minimum face area (m²).
#[pyfunction]
pub fn completeness_diameter(min_face_area: f64) -> f64 {
    completeness_diameter_rs(min_face_area)
}

/// Built-in crater equilibrium models `(name, f_geometric, label)`.
#[pyfunction]
pub fn equilibrium_models() -> Vec<(&'static str, f64, &'static str)> {
    equilibrium_models_rs().to_vec()
}

/// Normalize an SFD presentation name or alias to its canonical string.
#[pyfunction]
pub fn normalize_presentation(presentation: &str) -> PyResult<&'static str> {
    Presentation::parse(presentation)
        .map(Presentation::as_str)
        .map_err(to_py_err)
}

/// Validate or resolve `"auto"` for `(presentation, method)`.
#[pyfunction]
pub fn validate_sfd_method(presentation: &str, method: &str) -> PyResult<&'static str> {
    let pres = Presentation::parse(presentation).map_err(to_py_err)?;
    pres.validate_method(method).map_err(to_py_err)
}

/// Compute 1-sigma Poisson/Gamma count bounds `(lo, hi)`.
#[pyfunction]
#[pyo3(signature = (counts, method="gamma_log"))]
pub fn compute_count_errors<'py>(
    py: Python<'py>,
    counts: PyReadonlyArray1<'py, f64>,
    method: &str,
) -> PyResult<ArrayPair<'py>> {
    let slice = counts.as_slice()?;
    let (lo, hi) = py
        .detach(|| compute_count_errors_rs(slice, method))
        .map_err(to_py_err)?;
    Ok((PyArray1::from_vec(py, lo), PyArray1::from_vec(py, hi)))
}

/// Generate standard logarithmic crater diameter bin edges covering `[d_min, d_max]`.
#[pyfunction]
#[pyo3(signature = (d_min, d_max, binning="root-2"))]
pub fn make_diameter_bins<'py>(
    py: Python<'py>,
    d_min: f64,
    d_max: f64,
    binning: &str,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let bins = py
        .detach(|| make_diameter_bins_rs(d_min, d_max, binning))
        .map_err(to_py_err)?;
    Ok(PyArray1::from_vec(py, bins))
}

/// Compute a cumulative crater size-frequency distribution `N(>D)`.
#[pyfunction]
#[pyo3(signature = (diameters, area, method="step", binning="pseudo-log", error_method=Some("gamma_log"), d_min=None, d_max=None, step_midpoints=false))]
#[allow(clippy::too_many_arguments)]
pub fn compute_cumulative<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    area: f64,
    method: &str,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
    step_midpoints: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let slice = diameters.as_slice()?;
    let data = py
        .detach(|| {
            compute_cumulative_rs(
                slice,
                area,
                method,
                binning,
                error_method,
                d_min,
                d_max,
                step_midpoints,
            )
        })
        .map_err(to_py_err)?;
    sfd_data_to_dict(py, data)
}

/// Compute a differential crater size-frequency distribution `-dN/dD`.
#[pyfunction]
#[pyo3(signature = (
    diameters,
    area,
    method="sash",
    binning="root-2",
    error_method=Some("gamma_log"),
    d_min=None,
    d_max=None,
    bin_bias_correction=true,
    kde_bandwidth=None,
    n_points=DEFAULT_SASH_N_POINTS,
    bins_per_decade=DEFAULT_SASH_BINS_PER_DECADE,
    growth_rate=DEFAULT_SASH_GROWTH_RATE,
    min_count=DEFAULT_SASH_MIN_COUNT,
    n_shifts=DEFAULT_SASH_N_SHIFTS,
    n_iterations=DEFAULT_SASH_N_ITERATIONS,
    smallest_bin_min_fraction=DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION
))]
#[allow(clippy::too_many_arguments)]
pub fn compute_differential<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    area: f64,
    method: &str,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
    bin_bias_correction: bool,
    kde_bandwidth: Option<&Bound<'py, PyAny>>,
    n_points: usize,
    bins_per_decade: f64,
    growth_rate: f64,
    min_count: usize,
    n_shifts: usize,
    n_iterations: usize,
    smallest_bin_min_fraction: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let bw = parse_kde_bandwidth(kde_bandwidth)?;
    let cfg = SashConfig {
        bins_per_decade,
        growth_rate,
        min_count,
        n_shifts,
        n_iterations,
        n_points,
        smallest_bin_min_fraction,
    };
    let slice = diameters.as_slice()?;
    let data = py
        .detach(|| {
            compute_differential_rs(
                slice,
                area,
                method,
                binning,
                error_method,
                d_min,
                d_max,
                bin_bias_correction,
                bw,
                &cfg,
            )
        })
        .map_err(to_py_err)?;
    sfd_data_to_dict(py, data)
}

/// Compute a relative crater size-frequency distribution (`R-plot`).
#[pyfunction]
#[pyo3(signature = (
    diameters,
    area,
    method="sash",
    binning="root-2",
    error_method=Some("gamma_log"),
    d_min=None,
    d_max=None,
    kde_bandwidth=None,
    n_points=DEFAULT_SASH_N_POINTS,
    bins_per_decade=DEFAULT_SASH_BINS_PER_DECADE,
    growth_rate=DEFAULT_SASH_GROWTH_RATE,
    min_count=DEFAULT_SASH_MIN_COUNT,
    n_shifts=DEFAULT_SASH_N_SHIFTS,
    n_iterations=DEFAULT_SASH_N_ITERATIONS,
    smallest_bin_min_fraction=DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION
))]
#[allow(clippy::too_many_arguments)]
pub fn compute_relative<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    area: f64,
    method: &str,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
    kde_bandwidth: Option<&Bound<'py, PyAny>>,
    n_points: usize,
    bins_per_decade: f64,
    growth_rate: f64,
    min_count: usize,
    n_shifts: usize,
    n_iterations: usize,
    smallest_bin_min_fraction: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let bw = parse_kde_bandwidth(kde_bandwidth)?;
    let cfg = SashConfig {
        bins_per_decade,
        growth_rate,
        min_count,
        n_shifts,
        n_iterations,
        n_points,
        smallest_bin_min_fraction,
    };
    let slice = diameters.as_slice()?;
    let data = py
        .detach(|| {
            compute_relative_rs(
                slice,
                area,
                method,
                binning,
                error_method,
                d_min,
                d_max,
                bw,
                &cfg,
            )
        })
        .map_err(to_py_err)?;
    sfd_data_to_dict(py, data)
}

/// Compute a Hartmann incremental crater size-frequency distribution.
#[pyfunction]
#[pyo3(signature = (diameters, area, binning="root-2", error_method=Some("gamma_log"), d_min=None, d_max=None))]
pub fn compute_hartmann<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    area: f64,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
) -> PyResult<Bound<'py, PyDict>> {
    let slice = diameters.as_slice()?;
    let data = py
        .detach(|| compute_hartmann_rs(slice, area, binning, error_method, d_min, d_max))
        .map_err(to_py_err)?;
    sfd_data_to_dict(py, data)
}

/// Evaluate Melosh (1989) geometric crater saturation in `presentation`.
#[pyfunction]
#[pyo3(signature = (diameters, presentation="cumulative"))]
pub fn geometric_saturation_sfd<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    presentation: &str,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let pres = Presentation::parse(presentation).map_err(to_py_err)?;
    let slice = diameters.as_slice()?;
    let out = py.detach(|| geometric_saturation_sfd_rs(slice, pres));
    Ok(PyArray1::from_vec(py, out))
}

/// Transform cumulative stencil evaluations `(n_cum, n_lo, n_hi)` into `presentation`.
#[pyfunction]
pub fn cumulative_stencil_to_presentation<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    n_cum: PyReadonlyArray1<'py, f64>,
    n_lo: PyReadonlyArray1<'py, f64>,
    n_hi: PyReadonlyArray1<'py, f64>,
    eps: f64,
    presentation: &str,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let pres = Presentation::parse(presentation).map_err(to_py_err)?;
    let (d, nc, nl, nh) = (
        diameters.as_slice()?,
        n_cum.as_slice()?,
        n_lo.as_slice()?,
        n_hi.as_slice()?,
    );
    if [nc.len(), nl.len(), nh.len()].iter().any(|&l| l != d.len()) {
        return Err(PyValueError::new_err(
            "diameters, n_cum, n_lo, and n_hi must have the same length",
        ));
    }
    let out = py.detach(|| cumulative_stencil_to_presentation_rs(d, nc, nl, nh, eps, pres));
    Ok(PyArray1::from_vec(py, out))
}

/// Return `(midpoints, bin_widths)` for `sqrt(2)`-spaced R-to-CSFD integration from `d_start` to `d_lim`.
#[pyfunction]
pub fn r_to_csfd_quadrature_nodes<'py>(
    py: Python<'py>,
    d_start: f64,
    d_lim: f64,
) -> ArrayPair<'py> {
    let (mids, widths) = py.detach(|| r_to_csfd_quadrature_nodes_rs(d_start, d_lim));
    (PyArray1::from_vec(py, mids), PyArray1::from_vec(py, widths))
}

/// Integrate `R(D) / D^3` over `(mids, widths)` in Rust.
#[pyfunction]
pub fn r_to_csfd_integrate<'py>(
    py: Python<'py>,
    mids: PyReadonlyArray1<'py, f64>,
    widths: PyReadonlyArray1<'py, f64>,
    r_vals: PyReadonlyArray1<'py, f64>,
) -> PyResult<f64> {
    let (m, w, r) = (mids.as_slice()?, widths.as_slice()?, r_vals.as_slice()?);
    py.detach(|| r_to_csfd_integrate_rs(m, w, r))
        .map_err(to_py_err)
}

/// Return shifted stencil diameters `(d * exp(-eps), d * exp(eps))` for [`cumulative_stencil_to_presentation`].
#[pyfunction]
#[pyo3(signature = (diameters, eps=1e-4))]
pub fn cumulative_stencil_grid<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    eps: f64,
) -> PyResult<ArrayPair<'py>> {
    let slice = diameters.as_slice()?;
    let (lo, hi) = py.detach(|| cumulative_stencil_grid_rs(slice, eps));
    Ok((PyArray1::from_vec(py, lo), PyArray1::from_vec(py, hi)))
}

/// Evaluate an equilibrium SFD curve `(values, label)` in `presentation` from a named preset or float `f_geometric`.
#[pyfunction]
#[pyo3(signature = (diameters, presentation="cumulative", model=None))]
pub fn equilibrium_sfd<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    presentation: &str,
    model: Option<&Bound<'py, PyAny>>,
) -> PyResult<(Bound<'py, PyArray1<f64>>, String)> {
    let pres = Presentation::parse(presentation).map_err(to_py_err)?;
    let (f_geom, label) = match model {
        None => {
            let (_, fg, lbl) = equilibrium_models_rs()[0];
            (fg, lbl.to_string())
        }
        Some(m) => {
            if let Ok(name) = m.extract::<&str>() {
                let key = name.trim().to_ascii_lowercase();
                let models = equilibrium_models_rs();
                if let Some(&(_, fg, lbl)) = models.iter().find(|&&(n, _, _)| n == key) {
                    (fg, lbl.to_string())
                } else {
                    let valid = models
                        .iter()
                        .map(|&(n, _, _)| n)
                        .collect::<Vec<_>>()
                        .join(", ");
                    return Err(PyValueError::new_err(format!(
                        "Unknown equilibrium model '{name}'. Valid presets: {valid}, or pass a float f_geometric."
                    )));
                }
            } else {
                let fg: f64 = m.extract()?;
                let pct = 100.0 * fg;
                let pct_str = format_two_sig_figs(pct);
                (fg, format!("Equilibrium ({pct_str}% geom. sat.)"))
            }
        }
    };
    let slice = diameters.as_slice()?;
    let vals = py.detach(|| equilibrium_sfd_curve_rs(slice, pres, f_geom));
    Ok((PyArray1::from_vec(py, vals), label))
}

fn format_two_sig_figs(v: f64) -> String {
    if !v.is_finite() || v == 0.0 {
        return format!("{v}");
    }
    let exp = v.abs().log10().floor() as i32;
    let decimals = (1 - exp).max(0) as usize;
    let s = format!("{v:.decimals$}");
    if s.contains('.') {
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        s
    }
}

/// Filter finite positive crater diameters within optional `[d_min, d_max]` bounds in Rust.
#[pyfunction]
#[pyo3(signature = (diameters, d_min=None, d_max=None))]
pub fn clean_diameters<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    d_min: Option<f64>,
    d_max: Option<f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let slice = diameters.as_slice()?;
    let out = py.detach(|| clean_diameters_rs(slice, d_min, d_max));
    Ok(PyArray1::from_vec(py, out))
}

/// Extract and optionally bound-filter crater diameters (`m`) from columnar arrays in Rust.
#[pyfunction]
#[pyo3(signature = (
    *,
    radius=None,
    diameter=None,
    semimajor_axis=None,
    measured_radius=None,
    measured_diameter=None,
    measured_semimajor_axis=None,
    use_measured_properties=true,
    filter_bounds=false,
    d_min=None,
    d_max=None,
))]
#[allow(clippy::too_many_arguments)]
pub fn resolve_diameters_from_columns<'py>(
    py: Python<'py>,
    radius: Option<PyReadonlyArray1<'py, f64>>,
    diameter: Option<PyReadonlyArray1<'py, f64>>,
    semimajor_axis: Option<PyReadonlyArray1<'py, f64>>,
    measured_radius: Option<PyReadonlyArray1<'py, f64>>,
    measured_diameter: Option<PyReadonlyArray1<'py, f64>>,
    measured_semimajor_axis: Option<PyReadonlyArray1<'py, f64>>,
    use_measured_properties: bool,
    filter_bounds: bool,
    d_min: Option<f64>,
    d_max: Option<f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let r = radius.as_ref().map(|a| a.as_slice()).transpose()?;
    let d = diameter.as_ref().map(|a| a.as_slice()).transpose()?;
    let a = semimajor_axis.as_ref().map(|x| x.as_slice()).transpose()?;
    let mr = measured_radius.as_ref().map(|x| x.as_slice()).transpose()?;
    let md = measured_diameter
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let ma = measured_semimajor_axis
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let out = py
        .detach(|| {
            resolve_diameters_from_columns_rs(
                r,
                d,
                a,
                mr,
                md,
                ma,
                use_measured_properties,
                filter_bounds,
                d_min,
                d_max,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyArray1::from_vec(py, out))
}

/// Filter `diameters` to craters whose `(lons_deg, lats_deg)` lie within `max_radius_m` of `(center_lon_deg, center_lat_deg)`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn filter_diameters_in_cap<'py>(
    py: Python<'py>,
    diameters: PyReadonlyArray1<'py, f64>,
    lons_deg: PyReadonlyArray1<'py, f64>,
    lats_deg: PyReadonlyArray1<'py, f64>,
    center_lon_deg: f64,
    center_lat_deg: f64,
    max_radius_m: f64,
    surface_radius_m: f64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let (d, lon, lat) = (
        diameters.as_slice()?,
        lons_deg.as_slice()?,
        lats_deg.as_slice()?,
    );
    let out = py
        .detach(|| {
            filter_diameters_in_cap_rs(
                d,
                lon,
                lat,
                center_lon_deg,
                center_lat_deg,
                max_radius_m,
                surface_radius_m,
            )
        })
        .map_err(to_py_err)?;
    Ok(PyArray1::from_vec(py, out))
}

/// Coalesce initial and measured crater columns for GIS vector and Craterstats SCC exports in Rust.
#[pyfunction]
#[pyo3(signature = (
    longitude,
    latitude,
    *,
    radius=None,
    diameter=None,
    semimajor_axis=None,
    semiminor_axis=None,
    orientation=None,
    measured_longitude=None,
    measured_latitude=None,
    measured_radius=None,
    measured_diameter=None,
    measured_semimajor_axis=None,
    measured_semiminor_axis=None,
    measured_orientation=None,
    use_measured_properties=true,
    filter_finite=false,
))]
#[allow(clippy::too_many_arguments)]
pub fn coalesce_crater_export_columns<'py>(
    py: Python<'py>,
    longitude: PyReadonlyArray1<'py, f64>,
    latitude: PyReadonlyArray1<'py, f64>,
    radius: Option<PyReadonlyArray1<'py, f64>>,
    diameter: Option<PyReadonlyArray1<'py, f64>>,
    semimajor_axis: Option<PyReadonlyArray1<'py, f64>>,
    semiminor_axis: Option<PyReadonlyArray1<'py, f64>>,
    orientation: Option<PyReadonlyArray1<'py, f64>>,
    measured_longitude: Option<PyReadonlyArray1<'py, f64>>,
    measured_latitude: Option<PyReadonlyArray1<'py, f64>>,
    measured_radius: Option<PyReadonlyArray1<'py, f64>>,
    measured_diameter: Option<PyReadonlyArray1<'py, f64>>,
    measured_semimajor_axis: Option<PyReadonlyArray1<'py, f64>>,
    measured_semiminor_axis: Option<PyReadonlyArray1<'py, f64>>,
    measured_orientation: Option<PyReadonlyArray1<'py, f64>>,
    use_measured_properties: bool,
    filter_finite: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let lon = longitude.as_slice()?;
    let lat = latitude.as_slice()?;
    let r = radius.as_ref().map(|x| x.as_slice()).transpose()?;
    let d = diameter.as_ref().map(|x| x.as_slice()).transpose()?;
    let a = semimajor_axis.as_ref().map(|x| x.as_slice()).transpose()?;
    let b = semiminor_axis.as_ref().map(|x| x.as_slice()).transpose()?;
    let o = orientation.as_ref().map(|x| x.as_slice()).transpose()?;
    let mlon = measured_longitude
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let mlat = measured_latitude
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let mr = measured_radius.as_ref().map(|x| x.as_slice()).transpose()?;
    let md = measured_diameter
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let ma = measured_semimajor_axis
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let mb = measured_semiminor_axis
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;
    let mo = measured_orientation
        .as_ref()
        .map(|x| x.as_slice())
        .transpose()?;

    let cols = py
        .detach(|| {
            coalesce_crater_export_columns_rs(
                lon,
                lat,
                r,
                d,
                a,
                b,
                o,
                mlon,
                mlat,
                mr,
                md,
                ma,
                mb,
                mo,
                use_measured_properties,
                filter_finite,
            )
        })
        .map_err(to_py_err)?;

    let out = PyDict::new(py);
    out.set_item("lons", PyArray1::from_vec(py, cols.lons))?;
    out.set_item("lats", PyArray1::from_vec(py, cols.lats))?;
    out.set_item("radii", PyArray1::from_vec(py, cols.radii))?;
    out.set_item("semimajor", PyArray1::from_vec(py, cols.semimajor))?;
    out.set_item("semiminor", PyArray1::from_vec(py, cols.semiminor))?;
    out.set_item("orientation", PyArray1::from_vec(py, cols.orientation))?;
    out.set_item("initial_lons", PyArray1::from_vec(py, cols.initial_lons))?;
    out.set_item("initial_lats", PyArray1::from_vec(py, cols.initial_lats))?;
    Ok(out)
}

fn extract_morphometry_crater_input(
    obj: &Bound<'_, PyAny>,
    seed_face: Option<usize>,
    transition_diameter: f64,
) -> PyResult<MorphometryCraterInput> {
    let mut location: Option<(f64, f64)> = None;
    if let Ok(var_obj) = obj.getattr("_var") {
        location = getattr_optional(&var_obj, "_measured_location")?;
    }
    if location.is_none() {
        location = getattr_optional(obj, "location")?;
    }
    let (lon_deg, lat_deg) = location.ok_or_else(|| {
        PyValueError::new_err("crater must have a non-None (lon, lat) location to be measured")
    })?;
    let id: Option<u64> = getattr_optional(obj, "id")?;
    let morph_opt: Option<String> = getattr_optional(obj, "morphology_type")?;
    let face_hint: Option<usize> = match seed_face {
        Some(f) => Some(f),
        None => getattr_optional::<i64>(obj, "_face_index")?
            .or(getattr_optional::<i64>(obj, "face_index")?)
            .and_then(|f| usize::try_from(f).ok()),
    };

    if let Ok(py_bmc) = obj.extract::<PyBasicMoonCrater>() {
        let bmc: cratermaker_core::morphology::basicmoon::BasicMoonCrater = py_bmc.into();
        let mtype = match morph_opt.as_deref() {
            Some(s) if !s.is_empty() && s != "unknown" => s.to_string(),
            _ => infer_morphology_type(bmc.diameter, transition_diameter).to_string(),
        };
        return Ok(MorphometryCraterInput {
            id,
            lon_deg,
            lat_deg,
            seed_face: face_hint,
            morphology_type: mtype,
            initial: bmc,
        });
    }

    let diameter = getattr_optional::<f64>(obj, "diameter")?
        .or_else(|| {
            getattr_optional::<f64>(obj, "radius")
                .ok()
                .flatten()
                .map(|r| 2.0 * r)
        })
        .ok_or_else(|| PyValueError::new_err("crater must define diameter or radius"))?;
    let mut input = MorphometryCraterInput::from_nominal(
        id,
        lon_deg,
        lat_deg,
        diameter,
        morph_opt.as_deref(),
        transition_diameter,
    );
    input.seed_face = face_hint;
    if let Some(v) = getattr_optional::<f64>(obj, "rim_height")? {
        input.initial.rim_height = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "rim_width")? {
        input.initial.rim_width = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "floor_elevation")? {
        input.initial.floor_elevation = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "floor_radius")? {
        input.initial.floor_radius = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "wall_curvature")? {
        input.initial.wall_curvature = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "floor_blend")? {
        input.initial.floor_blend = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "frac_ejrim")? {
        input.initial.frac_ejrim = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "ejprofile")? {
        input.initial.ejprofile = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "peak_height")? {
        input.initial.peak_height = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "peak_width")? {
        input.initial.peak_width = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "peak_ring_radius")? {
        input.initial.peak_ring_radius = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "floor_tilt")? {
        input.initial.floor_tilt = v;
    }
    if let Some(v) = getattr_optional::<f64>(obj, "floor_tilt_bearing")? {
        input.initial.floor_tilt_bearing = v;
    }
    Ok(input)
}

#[allow(clippy::too_many_arguments)]
fn build_morphometry_options(
    fit_range: (f64, f64),
    plane_annulus: (f64, f64),
    n_radial_bins: usize,
    warp_to_rim: bool,
    tare_ejecta_in_plane: bool,
    use_tags: bool,
    require_tags: bool,
    fit_rim: bool,
    fit_vars: Option<Vec<String>>,
    fast: bool,
) -> MorphometryMeasureOptions {
    MorphometryMeasureOptions {
        fit_range,
        plane_annulus,
        n_radial_bins,
        warp_to_rim,
        tare_ejecta_in_plane,
        use_tags,
        require_tags,
        fit_rim,
        fit_vars,
        fast,
    }
}

fn apply_measured_to_crater_var(
    crater: &Bound<'_, PyAny>,
    m: &MeasuredMorphometry,
) -> PyResult<()> {
    if let Ok(var_obj) = crater.getattr("_var") {
        if m.radius.is_finite() && m.radius > 0.0 {
            var_obj.setattr("measured_radius", m.radius)?;
        }
        var_obj.setattr("_measured_rim_height", m.rim_height)?;
        var_obj.setattr("_measured_floor_elevation", m.floor_elevation)?;
    } else {
        if m.radius.is_finite() && m.radius > 0.0 {
            crater.setattr("measured_radius", m.radius)?;
        }
        crater.setattr("measured_rim_height", m.rim_height)?;
        crater.setattr("measured_floor_elevation", m.floor_elevation)?;
    }
    Ok(())
}

fn measured_morphometry_to_dict<'py>(
    py: Python<'py>,
    m: MeasuredMorphometry,
) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    match m.crater_id {
        Some(id) => d.set_item("crater_id", id)?,
        None => d.set_item("crater_id", py.None())?,
    }
    d.set_item("location", (m.lon_deg, m.lat_deg))?;
    d.set_item("morphology_type", m.morphology_type)?;
    d.set_item("diameter", m.diameter)?;
    d.set_item("diameter_std", m.diameter_std)?;
    d.set_item("radius", m.radius)?;
    d.set_item("radius_std", m.radius_std)?;
    d.set_item("rim_height", m.rim_height)?;
    d.set_item("rim_height_std", m.rim_height_std)?;
    d.set_item("rim_width", m.rim_width)?;
    d.set_item("rim_width_std", m.rim_width_std)?;
    d.set_item("floor_elevation", m.floor_elevation)?;
    d.set_item("floor_elevation_std", m.floor_elevation_std)?;
    d.set_item("floor_radius", m.floor_radius)?;
    d.set_item("floor_radius_std", m.floor_radius_std)?;
    d.set_item("wall_curvature", m.wall_curvature)?;
    d.set_item("wall_curvature_std", m.wall_curvature_std)?;
    d.set_item("floor_blend", m.floor_blend)?;
    d.set_item("floor_blend_std", m.floor_blend_std)?;
    d.set_item("frac_ejrim", m.frac_ejrim)?;
    d.set_item("frac_ejrim_std", m.frac_ejrim_std)?;
    d.set_item("ejprofile", m.ejprofile)?;
    d.set_item("ejprofile_std", m.ejprofile_std)?;
    d.set_item("depth", m.depth)?;
    d.set_item("depth_std", m.depth_std)?;
    d.set_item("depth_to_diameter", m.depth_to_diameter)?;
    d.set_item("depth_to_diameter_std", m.depth_to_diameter_std)?;
    d.set_item("peak_height", m.peak_height)?;
    d.set_item("peak_height_std", m.peak_height_std)?;
    d.set_item("peak_width", m.peak_width)?;
    d.set_item("peak_width_std", m.peak_width_std)?;
    d.set_item("peak_ring_radius", m.peak_ring_radius)?;
    d.set_item("peak_ring_radius_std", m.peak_ring_radius_std)?;
    d.set_item("floor_tilt", m.floor_tilt)?;
    d.set_item("floor_tilt_std", m.floor_tilt_std)?;
    d.set_item("floor_tilt_bearing", m.floor_tilt_bearing)?;
    d.set_item("floor_tilt_bearing_std", m.floor_tilt_bearing_std)?;
    d.set_item("scarp_radius", m.scarp_radius)?;
    d.set_item("scarp_radius_std", m.scarp_radius_std)?;
    d.set_item("scarp_height", m.scarp_height)?;
    d.set_item("scarp_height_std", m.scarp_height_std)?;
    d.set_item("scarp_width", m.scarp_width)?;
    d.set_item("scarp_width_std", m.scarp_width_std)?;
    d.set_item("rms_misfit", m.rms_misfit)?;
    d.set_item("rms_misfit_rel", m.rms_misfit_rel)?;
    d.set_item("reference_plane", m.reference_plane)?;
    d.set_item("plane_rms", m.plane_rms)?;
    d.set_item("n_faces", m.n_faces)?;
    d.set_item("n_tagged_faces", m.n_tagged_faces)?;
    d.set_item("converged", m.converged)?;
    d.set_item("radial_bins", PyArray1::from_owned_array(py, m.radial_bins))?;
    d.set_item(
        "binned_elevation",
        PyArray1::from_owned_array(py, m.binned_elevation),
    )?;
    d.set_item("binned_std", PyArray1::from_owned_array(py, m.binned_std))?;
    d.set_item(
        "fitted_profile",
        PyArray1::from_owned_array(py, m.fitted_profile),
    )?;
    Ok(d)
}

/// Measure morphometric parameters of a single crater on an extracted region view (`fast=true` for rim/floor only).
#[pyfunction]
#[pyo3(signature = (
    region,
    crater,
    *,
    fast=false,
    fit_range=(0.0, 2.5),
    plane_annulus=(2.4, 3.0),
    n_radial_bins=200,
    warp_to_rim=true,
    tare_ejecta_in_plane=true,
    use_tags=true,
    require_tags=false,
    fit_rim=true,
    fit_vars=None,
    update_crater=false,
    transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER,
))]
#[allow(clippy::too_many_arguments)]
pub fn measure_morphometry_region<'py>(
    py: Python<'py>,
    region: &Bound<'py, PyAny>,
    crater: &Bound<'py, PyAny>,
    fast: bool,
    fit_range: (f64, f64),
    plane_annulus: (f64, f64),
    n_radial_bins: usize,
    warp_to_rim: bool,
    tare_ejecta_in_plane: bool,
    use_tags: bool,
    require_tags: bool,
    fit_rim: bool,
    fit_vars: Option<Vec<String>>,
    update_crater: bool,
    transition_diameter: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let region_py = PyCountingRegion::from_py(region)?;
    let view = region_py.as_view();
    let input = extract_morphometry_crater_input(crater, None, transition_diameter)?;
    let opts = build_morphometry_options(
        fit_range,
        plane_annulus,
        n_radial_bins,
        warp_to_rim,
        tare_ejecta_in_plane,
        use_tags,
        require_tags,
        fit_rim,
        fit_vars,
        fast,
    );
    let measured = py
        .detach(|| measure_crater_morphometry_region_rs(&view, &input, &opts))
        .map_err(to_py_err)?;
    if update_crater {
        apply_measured_to_crater_var(crater, &measured)?;
    }
    measured_morphometry_to_dict(py, measured)
}

/// Measure morphometric parameters of a single crater via localized BFS around `seed_face` (`O(local_faces)`).
#[pyfunction]
#[pyo3(signature = (
    crater,
    seed_face,
    face_elevation,
    face_area,
    face_lon,
    face_lat,
    face_face_connectivity,
    surface_radius,
    *,
    crater_tags=None,
    allowed_faces=None,
    fast=false,
    fit_range=(0.0, 2.5),
    plane_annulus=(2.4, 3.0),
    n_radial_bins=200,
    warp_to_rim=true,
    tare_ejecta_in_plane=true,
    use_tags=true,
    require_tags=false,
    fit_rim=true,
    fit_vars=None,
    update_crater=false,
    transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER,
))]
#[allow(clippy::too_many_arguments)]
pub fn measure_morphometry_single<'py>(
    py: Python<'py>,
    crater: &Bound<'py, PyAny>,
    seed_face: usize,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    surface_radius: f64,
    crater_tags: Option<&PyRaggedFaceData>,
    allowed_faces: Option<&Bound<'py, PyAny>>,
    fast: bool,
    fit_range: (f64, f64),
    plane_annulus: (f64, f64),
    n_radial_bins: usize,
    warp_to_rim: bool,
    tare_ejecta_in_plane: bool,
    use_tags: bool,
    require_tags: bool,
    fit_rim: bool,
    fit_vars: Option<Vec<String>>,
    update_crater: bool,
    transition_diameter: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let input = extract_morphometry_crater_input(crater, Some(seed_face), transition_diameter)?;
    let n_face = face_elevation.len()?;
    let allowed_ro = extract_opt_face_array(py, allowed_faces, n_face)?;
    let (elev, area, lon, lat) = (
        face_elevation.as_array(),
        face_area.as_array(),
        face_lon.as_array(),
        face_lat.as_array(),
    );
    let ff = face_face_connectivity.as_array();
    let allowed_view = allowed_ro.as_ref().map(|a| a.as_array());
    let tags_ref = crater_tags.map(|t| &t.inner);
    let opts = build_morphometry_options(
        fit_range,
        plane_annulus,
        n_radial_bins,
        warp_to_rim,
        tare_ejecta_in_plane,
        use_tags,
        require_tags,
        fit_rim,
        fit_vars,
        fast,
    );
    let measured = py
        .detach(|| {
            measure_single_crater_morphometry_bfs_rs(
                &input,
                &opts,
                seed_face,
                elev,
                area,
                lon,
                lat,
                ff,
                tags_ref,
                allowed_view,
                surface_radius,
            )
        })
        .map_err(to_py_err)?;
    if update_crater {
        apply_measured_to_crater_var(crater, &measured)?;
    }
    measured_morphometry_to_dict(py, measured)
}

/// Measure morphometric parameters of a batch of craters in parallel directly from global surface arrays.
#[pyfunction]
#[pyo3(signature = (
    craters,
    face_elevation,
    face_area,
    face_lon,
    face_lat,
    face_face_connectivity,
    surface_radius,
    *,
    crater_tags=None,
    crater_id_offsets=None,
    crater_id_values=None,
    allowed_faces=None,
    seed_faces=None,
    fast=false,
    fit_range=(0.0, 2.5),
    plane_annulus=(2.4, 3.0),
    n_radial_bins=200,
    warp_to_rim=true,
    tare_ejecta_in_plane=true,
    use_tags=true,
    require_tags=false,
    fit_rim=true,
    fit_vars=None,
    update_crater=false,
    transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER,
))]
#[allow(clippy::too_many_arguments)]
pub fn measure_morphometry_batch<'py>(
    py: Python<'py>,
    craters: &Bound<'py, PySequence>,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    surface_radius: f64,
    crater_tags: Option<&PyRaggedFaceData>,
    crater_id_offsets: Option<PyReadonlyArray1<'py, u64>>,
    crater_id_values: Option<PyReadonlyArray1<'py, u64>>,
    allowed_faces: Option<&Bound<'py, PyAny>>,
    seed_faces: Option<PyReadonlyArray1<'py, i64>>,
    fast: bool,
    fit_range: (f64, f64),
    plane_annulus: (f64, f64),
    n_radial_bins: usize,
    warp_to_rim: bool,
    tare_ejecta_in_plane: bool,
    use_tags: bool,
    require_tags: bool,
    fit_rim: bool,
    fit_vars: Option<Vec<String>>,
    update_crater: bool,
    transition_diameter: f64,
) -> PyResult<Vec<Option<Bound<'py, PyDict>>>> {
    let n = craters.len()?;
    let seeds_slice = match &seed_faces {
        Some(arr) => {
            let s = arr.as_slice()?;
            if s.len() != n {
                return Err(PyValueError::new_err(
                    "seed_faces length must match craters length",
                ));
            }
            Some(s)
        }
        None => None,
    };

    let mut crater_objs = Vec::with_capacity(n);
    let mut inputs = Vec::with_capacity(n);
    for k in 0..n {
        let item = craters.get_item(k)?;
        let sf = seeds_slice.and_then(|s| (s[k] >= 0).then_some(s[k] as usize));
        inputs.push(extract_morphometry_crater_input(
            &item,
            sf,
            transition_diameter,
        )?);
        crater_objs.push(item);
    }

    let n_face = face_elevation.len()?;
    let allowed_ro = extract_opt_face_array(py, allowed_faces, n_face)?;
    let (elev, area, lon, lat) = (
        face_elevation.as_array(),
        face_area.as_array(),
        face_lon.as_array(),
        face_lat.as_array(),
    );
    let ff = face_face_connectivity.as_array();
    let allowed = allowed_ro.as_ref().map(|a| a.as_array());
    let opts = build_morphometry_options(
        fit_range,
        plane_annulus,
        n_radial_bins,
        warp_to_rim,
        tare_ejecta_in_plane,
        use_tags,
        require_tags,
        fit_rim,
        fit_vars,
        fast,
    );

    let batch = if let Some(tags) = crater_tags {
        let tags_ref = &tags.inner;
        py.detach(|| {
            measure_craters_morphometry_ragged_rs(
                &inputs,
                &opts,
                elev,
                area,
                lon,
                lat,
                ff,
                Some(tags_ref),
                allowed,
                surface_radius,
            )
        })
        .map_err(to_py_err)?
    } else {
        let csr_slices: Option<(&[u64], &[u64])> = match (&crater_id_offsets, &crater_id_values) {
            (Some(off), Some(val)) => Some((off.as_slice()?, val.as_slice()?)),
            (None, None) => None,
            _ => {
                return Err(PyValueError::new_err(
                    "crater_id_offsets and crater_id_values must be provided together",
                ));
            }
        };
        py.detach(|| {
            measure_craters_morphometry_global_rs(
                &inputs,
                &opts,
                elev,
                area,
                lon,
                lat,
                ff,
                csr_slices,
                allowed,
                surface_radius,
            )
        })
        .map_err(to_py_err)?
    };

    let mut out = Vec::with_capacity(n);
    for (k, opt_m) in batch.into_iter().enumerate() {
        match opt_m {
            Some(m) => {
                if update_crater {
                    apply_measured_to_crater_var(&crater_objs[k], &m)?;
                }
                out.push(Some(measured_morphometry_to_dict(py, m)?));
            }
            None => out.push(None),
        }
    }
    Ok(out)
}
