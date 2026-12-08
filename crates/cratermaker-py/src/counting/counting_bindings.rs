//! PyO3 bindings for crater rim/floor measurement, recognition thresholds, and SFD statistics.

use crate::convert::{PyBasicMoonCrater, PyCrater, getattr_optional, to_py_err};
use cratermaker_core::counting::morphometry::{
    MeasuredMorphometry, MorphometryCraterInput, MorphometryMeasureOptions, infer_morphology_type,
    measure_crater_morphometry_region as measure_crater_morphometry_region_rs,
    measure_craters_morphometry_global as measure_craters_morphometry_global_rs,
};
use cratermaker_core::counting::rim::RimMeasurement;
use cratermaker_core::counting::sfd::{
    DEFAULT_SASH_BINS_PER_DECADE, DEFAULT_SASH_GROWTH_RATE, DEFAULT_SASH_MIN_COUNT,
    DEFAULT_SASH_N_ITERATIONS, DEFAULT_SASH_N_POINTS, DEFAULT_SASH_N_SHIFTS,
    DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION, KdeBandwidth, Presentation, SashConfig, SfdData,
    completeness_diameter as completeness_diameter_rs,
    compute_count_errors as compute_count_errors_rs, compute_cumulative as compute_cumulative_rs,
    compute_differential as compute_differential_rs, compute_hartmann as compute_hartmann_rs,
    compute_relative as compute_relative_rs,
    cumulative_stencil_to_presentation as cumulative_stencil_to_presentation_rs,
    equilibrium_models as equilibrium_models_rs,
    geometric_saturation_sfd as geometric_saturation_sfd_rs,
    make_diameter_bins as make_diameter_bins_rs,
    r_to_csfd_quadrature_nodes as r_to_csfd_quadrature_nodes_rs,
};
use cratermaker_core::counting::{
    CountingRegionView, TallyCraterInput, measure_crater_region, tally_craters as tally_craters_rs,
};
use cratermaker_core::crater::Crater;
use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// Two arrays of floats, one value per crater.
type ArrayPair<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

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

/// The rim crest and floor of a crater measured on a region (see `cratermaker_core::counting::rim::measure_rim`), from the
/// faces tagged with it. Returns (radius, rim_height, floor_elevation), NaN if the crater could not be measured.
#[pyfunction]
pub fn measure_crater(
    py: Python<'_>,
    region: &Bound<'_, PyAny>,
    crater: PyCrater,
) -> PyResult<(f64, f64, f64)> {
    let crater: Crater = crater.into();
    let region_py = PyCountingRegion::from_py(region)?;
    let view = region_py.as_view();
    let res = py.detach(|| measure_crater_region(&view, &crater).ok());
    Ok(rim_tuple(res))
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
    inner: cratermaker_core::counting::depthcount::DepthCountModel,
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

fn extract_morphometry_crater_input(
    obj: &Bound<'_, PyAny>,
    seed_face: Option<usize>,
    transition_diameter: f64,
) -> PyResult<MorphometryCraterInput> {
    let location: Option<(f64, f64)> = getattr_optional(obj, "location")?;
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
    }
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

/// Measure all morphometric parameters of a single crater on an extracted region view.
#[pyfunction]
#[pyo3(signature = (
    region,
    crater,
    *,
    fit_range=(0.0, 2.5),
    plane_annulus=(2.4, 3.0),
    n_radial_bins=200,
    warp_to_rim=true,
    tare_ejecta_in_plane=true,
    use_tags=true,
    require_tags=false,
    fit_rim=true,
    fit_vars=None,
    transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER,
))]
#[allow(clippy::too_many_arguments)]
pub fn measure_morphometry_region<'py>(
    py: Python<'py>,
    region: &Bound<'py, PyAny>,
    crater: &Bound<'py, PyAny>,
    fit_range: (f64, f64),
    plane_annulus: (f64, f64),
    n_radial_bins: usize,
    warp_to_rim: bool,
    tare_ejecta_in_plane: bool,
    use_tags: bool,
    require_tags: bool,
    fit_rim: bool,
    fit_vars: Option<Vec<String>>,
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
    );
    let measured = py
        .detach(|| measure_crater_morphometry_region_rs(&view, &input, &opts))
        .map_err(to_py_err)?;
    measured_morphometry_to_dict(py, measured)
}

/// Measure all morphometric parameters of a batch of craters in parallel directly from global surface arrays.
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
    crater_id_offsets=None,
    crater_id_values=None,
    allowed_faces=None,
    seed_faces=None,
    fit_range=(0.0, 2.5),
    plane_annulus=(2.4, 3.0),
    n_radial_bins=200,
    warp_to_rim=true,
    tare_ejecta_in_plane=true,
    use_tags=true,
    require_tags=false,
    fit_rim=true,
    fit_vars=None,
    transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER,
))]
#[allow(clippy::too_many_arguments)]
pub fn measure_morphometry_batch<'py>(
    py: Python<'py>,
    craters: &Bound<'py, pyo3::types::PySequence>,
    face_elevation: PyReadonlyArray1<'py, f64>,
    face_area: PyReadonlyArray1<'py, f64>,
    face_lon: PyReadonlyArray1<'py, f64>,
    face_lat: PyReadonlyArray1<'py, f64>,
    face_face_connectivity: PyReadonlyArray2<'py, i64>,
    surface_radius: f64,
    crater_id_offsets: Option<PyReadonlyArray1<'py, u64>>,
    crater_id_values: Option<PyReadonlyArray1<'py, u64>>,
    allowed_faces: Option<PyReadonlyArray1<'py, i64>>,
    seed_faces: Option<PyReadonlyArray1<'py, i64>>,
    fit_range: (f64, f64),
    plane_annulus: (f64, f64),
    n_radial_bins: usize,
    warp_to_rim: bool,
    tare_ejecta_in_plane: bool,
    use_tags: bool,
    require_tags: bool,
    fit_rim: bool,
    fit_vars: Option<Vec<String>>,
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

    let mut inputs = Vec::with_capacity(n);
    for k in 0..n {
        let item = craters.get_item(k)?;
        let sf = seeds_slice.and_then(|s| (s[k] >= 0).then_some(s[k] as usize));
        inputs.push(extract_morphometry_crater_input(
            &item,
            sf,
            transition_diameter,
        )?);
    }

    let csr_slices: Option<(&[u64], &[u64])> = match (&crater_id_offsets, &crater_id_values) {
        (Some(off), Some(val)) => Some((off.as_slice()?, val.as_slice()?)),
        (None, None) => None,
        _ => {
            return Err(PyValueError::new_err(
                "crater_id_offsets and crater_id_values must be provided together",
            ));
        }
    };

    let (elev, area, lon, lat) = (
        face_elevation.as_array(),
        face_area.as_array(),
        face_lon.as_array(),
        face_lat.as_array(),
    );
    let ff = face_face_connectivity.as_array();
    let allowed = allowed_faces.as_ref().map(|a| a.as_array());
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
    );

    let batch = py
        .detach(|| {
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
        .map_err(to_py_err)?;

    batch
        .into_iter()
        .map(|opt_m| {
            opt_m
                .map(|m| measured_morphometry_to_dict(py, m))
                .transpose()
        })
        .collect()
}
