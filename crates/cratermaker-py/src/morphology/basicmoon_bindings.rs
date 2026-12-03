use crate::morphology::form_crater_bindings::run_form_craters;
use crate::subsurface::PyCompositionStack;
use cratermaker_components::morphology::basicmoon::BasicMoonCrater;
use cratermaker_components::morphology::form_crater::BasicMoonModel;
use numpy::ndarray::{Array1, Array2};
use numpy::{PyArray1, PyArray2, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashMap;

/// Computes a crater profile elevation array from input radial distances and reference elevations.
///
/// This function applies `profile_function` to each radial distance in the input array.
/// The coefficients c0, c1, c2, and c3 are calulated based on the crater dimensions and are based
/// on the polynomial crater profile model described in Fassett and Thomson (2014).
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `radial_distances` - 1D array of radial distances from crater center (in meters).
/// * `bearings` - 1D array of bearing angles (radians, clockwise north). This is not used for this model, but is included for compatability
/// * `reference_elevations` - 1D array of reference elevations corresponding to each radius.
/// * `crater` - A BasicMoonCrater struct containing the crater's properties.
/// * `include_crater` - Boolean indicating whether to include the crater profile.
/// * `include_ejecta` - Boolean indicating whether to include the ejecta profile.
///
/// # Returns
///
/// * A NumPy array of modified elevations based on the crater model.
///
/// # Errors
///
/// Returns a `PyValueError` if the input arrays have mismatched lengths.
#[pyfunction]
pub fn basicmoon_profile<'py>(
    py: Python<'py>,
    radial_distances: PyReadonlyArray1<'py, f64>,
    bearings: PyReadonlyArray1<'py, f64>,
    reference_elevations: PyReadonlyArray1<'py, f64>,
    crater: BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let radial_distances_v = radial_distances.as_array();
    let reference_elevations_v = reference_elevations.as_array();
    let _bearings_v = bearings.as_array(); // Suppresses the unused argument warning.
    let result = cratermaker_components::morphology::basicmoon::basicmoon_profile(
        radial_distances_v,
        reference_elevations_v,
        &crater,
        include_crater,
        include_ejecta,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes a ray-modulated ejecta intensity field.
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `radial_distances` - 1D array of radial distances from crater center.
/// * `earings` - 1D array of bearing angles (radians, clockwise north).
/// * `crater_diameter` - Crater diameter (meters).
///
/// # Returns
///
/// * A NumPy array of ray-modulated intensity values.
#[pyfunction]
pub fn ray_intensity<'py>(
    py: Python<'py>,
    radial_distances: PyReadonlyArray1<'py, f64>,
    bearings: PyReadonlyArray1<'py, f64>,
    crater_diameter: f64,
    seed: u64,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let radial_distances_v = radial_distances.as_array();
    let bearings_v = bearings.as_array();
    let result = cratermaker_components::morphology::basicmoon::ray_intensity(
        radial_distances_v,
        bearings_v,
        crater_diameter,
        seed,
    )
    .map_err(|msg| PyErr::new::<PyValueError, _>(msg))?;
    Ok(PyArray1::from_owned_array(py, result))
}

#[pyfunction]
pub fn crater_profile_function<'py>(
    _py: Python<'py>,
    crater: BasicMoonCrater,
    r: f64,
) -> PyResult<f64> {
    let result = cratermaker_components::morphology::basicmoon::crater_profile_function(
        r,
        crater.radius,
        crater.floor_elevation,
        crater.floor_radius,
        crater.wall_curvature,
        crater.floor_blend,
        crater.rim_width,
        crater.rim_height,
        crater.frac_ejrim,
        crater.ejprofile,
        crater.peak_height,
        crater.peak_width,
        crater.peak_ring_radius,
    );
    Ok(result)
}

#[pyfunction]
pub fn ejecta_profile_function<'py>(
    _py: Python<'py>,
    crater: BasicMoonCrater,
    r: f64,
) -> PyResult<f64> {
    let result = cratermaker_components::morphology::basicmoon::ejecta_profile_function(
        r,
        crater.radius,
        crater.frac_ejrim,
        crater.rim_height,
        crater.ejprofile,
        crater.rim_width,
    );
    Ok(result)
}

/// Computes the volume integrand r * h(r) of a crater profile at an array of radial distances.
///
/// This is the vectorized equivalent of evaluating `r * (crater_profile_function - ejecta_profile_function)` (crater only),
/// `r * ejecta_profile_function` (ejecta only), or `r * crater_profile_function` (both) point by point, and is used to
/// estimate crater volumes by quadrature.
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `radial_distances` - 1D array of radial distances from the crater center (in meters).
/// * `crater` - A BasicMoonCrater struct containing the crater's properties.
/// * `include_crater` - Include the crater part of the profile.
/// * `include_ejecta` - Include the ejecta part of the profile.
///
/// # Returns
///
/// * A NumPy array of the integrand evaluated at each radial distance.
#[pyfunction]
pub fn volume_integrand<'py>(
    py: Python<'py>,
    radial_distances: PyReadonlyArray1<'py, f64>,
    crater: BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let result = cratermaker_components::morphology::basicmoon::volume_integrand(
        radial_distances.as_array(),
        &crater,
        include_crater,
        include_ejecta,
    );
    Ok(PyArray1::from_owned_array(py, result))
}

/// Computes the integrand of the profile volume (see `volume_integrand`) for each of several values of the rim thickness
/// fraction `frac_ejrim` of a crater, in one call (the volume conservation of `BasicMoonCrater.maker` tries a grid of them).
///
/// # Arguments
///
/// * `radial_distances` - 1D array of radial distances from the crater center (in meters).
/// * `crater` - The crater; its `frac_ejrim` is replaced by each of `fracs`.
/// * `fracs` - The values of `frac_ejrim`.
/// * `include_crater`, `include_ejecta` - The parts of the profile included.
///
/// # Returns
///
/// * A 2D NumPy array (one row per value of `frac_ejrim`) of the integrand at each radial distance.
#[pyfunction]
pub fn volume_integrand_fracs<'py>(
    py: Python<'py>,
    radial_distances: PyReadonlyArray1<'py, f64>,
    crater: BasicMoonCrater,
    fracs: PyReadonlyArray1<'py, f64>,
    include_crater: bool,
    include_ejecta: bool,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let r = radial_distances.as_array();
    let fracs: Vec<f64> = fracs.as_array().to_vec();
    // The rows are evaluated in turn: each takes some microseconds, and handing them to the thread pool cost more (in waking
    // threads) than it saved
    let rows: Vec<Array1<f64>> = py.detach(|| {
        fracs
            .iter()
            .map(|&frac| {
                let trial = BasicMoonCrater { frac_ejrim: frac, ..crater };
                cratermaker_components::morphology::basicmoon::volume_integrand(r, &trial, include_crater, include_ejecta)
            })
            .collect()
    });
    let mut out = Array2::<f64>::zeros((fracs.len(), r.len()));
    for (mut row, values) in out.rows_mut().into_iter().zip(rows) {
        row.assign(&values);
    }
    Ok(PyArray2::from_owned_array(py, out))
}

/// Computes the degradation function for a single crater diameter.
///
/// # Arguments
///
/// * `diameter` - Final crater diameter (meters).
/// * `fe` - Degradation function size factor.
///
/// # Returns
///
/// * The degradation state contributed by the crater.
#[pyfunction]
pub fn degradation_function(diameter: f64, fe: f64) -> f64 {
    cratermaker_components::morphology::basicmoon::degradation_function(diameter, fe)
}

/// Computes the degradation function for an array of crater diameters.
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `diameter` - 1D array of final crater diameters (meters).
/// * `fe` - Degradation function size factor.
///
/// # Returns
///
/// * A NumPy array of degradation states, one per diameter.
#[pyfunction]
pub fn degradation_function_array<'py>(
    py: Python<'py>,
    diameter: PyReadonlyArray1<'py, f64>,
    fe: f64,
) -> Bound<'py, PyArray1<f64>> {
    let result = cratermaker_components::morphology::basicmoon::degradation_function_array(
        diameter.as_array(),
        fe,
    );
    PyArray1::from_owned_array(py, result)
}

/// Builds the composite 8-point Gauss-Legendre quadrature abscissas and combined degradation kernel weights
/// for subpixel degradation over `[dc_min, dc_max]` in `ln(D)`.
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `dc_min` - Minimum crater diameter (meters).
/// * `dc_max` - Maximum subpixel crater diameter for the bin (meters).
/// * `fe` - Degradation function size factor.
///
/// # Returns
///
/// * Tuple `(diameters, weights_times_kernel)` of 1D float64 NumPy arrays.
#[pyfunction]
pub fn subpixel_degradation_quadrature<'py>(
    py: Python<'py>,
    dc_min: f64,
    dc_max: f64,
    fe: f64,
) -> (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>) {
    let (diameters, wt_kernel) =
        cratermaker_components::morphology::basicmoon::subpixel_degradation_quadrature(
            dc_min, dc_max, fe,
        );
    (
        PyArray1::from_owned_array(py, diameters),
        PyArray1::from_owned_array(py, wt_kernel),
    )
}

/// Expands per-bin accumulated `Kdiff` values onto a per-face array of length `n_face`.
///
/// # Arguments
///
/// * `py` - Python GIL token.
/// * `n_face` - Total number of faces on the surface mesh.
/// * `bin_indices` - Sequence of 1D int64 face-index arrays, one per face-size bin.
/// * `bin_values` - 1D float64 array of accumulated `Kdiff` scalars, one per bin.
///
/// # Returns
///
/// * A length-`n_face` float64 NumPy array of per-face `Kdiff` values.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn sample_basicmoon_morphometry(
    diameter: f64,
    morphology_type: &str,
    valid_d_min: f64,
    valid_d_max: f64,
    compute_nominal: bool,
    conserve_volume: bool,
    peak_in_profile: bool,
    ejecta_truncation: f64,
    seed: u64,
) -> [f64; 16] {
    let m = cratermaker_components::morphology::basicmoon::sample_basicmoon_morphometry(
        diameter,
        morphology_type,
        valid_d_min,
        valid_d_max,
        compute_nominal,
        conserve_volume,
        peak_in_profile,
        ejecta_truncation,
        seed,
    );
    [
        m.rim_height,
        m.rim_width,
        m.floor_elevation,
        m.floor_radius,
        m.wall_curvature,
        m.floor_blend,
        m.frac_ejrim,
        m.ejprofile,
        m.peak_height,
        m.peak_width,
        m.peak_ring_radius,
        m.floor_tilt,
        m.floor_tilt_bearing,
        m.scarp_radius,
        m.scarp_height,
        m.scarp_width,
    ]
}

#[pyfunction]
pub fn expand_bin_kdiff<'py>(
    py: Python<'py>,
    n_face: usize,
    bin_indices: Vec<PyReadonlyArray1<'py, i64>>,
    bin_values: PyReadonlyArray1<'py, f64>,
) -> Bound<'py, PyArray1<f64>> {
    let views: Vec<_> = bin_indices.iter().map(|a| a.as_array()).collect();
    let vals_arr = bin_values.as_array();
    let vals_owned: Vec<f64> = vals_arr.iter().copied().collect();
    let result = cratermaker_components::morphology::basicmoon::expand_bin_kdiff(
        n_face,
        &views,
        &vals_owned,
    );
    PyArray1::from_owned_array(py, result)
}

/// Forms a batch of basic lunar craters with non-overlapping regions, updating the global surface arrays in place.
///
/// Each crater goes through the whole formation sequence (crater shape, excavated volume, ejecta with volume conservation,
/// burial and degradation diffusion, and optional slope collapse); see `cratermaker_components::morphology::form_crater`. The
/// craters are formed in parallel with the GIL released, which gives the same result as forming them one after another because
/// their regions do not overlap.
///
/// # Arguments
///
/// * `craters` - The BasicMoonCraters to form.
/// * `regions` - The Python `LocalSurface` each crater is formed on.
/// * `face_indices`, `node_indices` - Global indices of each region's faces and nodes.
/// * `ray_seeds` - The ray pattern seed of each crater, or None for ejecta without rays.
/// * `face_elevation`, `node_elevation`, `regolith_thickness` - The global surface arrays, updated in place.
/// * `conserve_volume` - Scale each crater's ejecta so that its volume matches the excavated volume.
/// * `critical_slope` - Critical slope (rise over run) for slope collapse, or None to skip slope collapse.
///
/// # Returns
///
/// * A list of `(excavated_volume, conservation_factor)` for each crater, where `conservation_factor` is None if the crater was
///   not formed because its excavated volume was not negative.
#[pyfunction]
#[pyo3(signature = (craters, regions, face_indices, node_indices, ray_seeds, face_elevation, node_elevation, regolith_thickness, conserve_volume, critical_slope=None, regolith_sources=None, composition=None, crater_ages=None, crater_melt_fractions=None, crater_distances_from_local=None, crater_projectile_diameters=None, crater_impact_velocities=None, gravity=None, crater_names=None, ray_rotations=None))]
#[allow(clippy::too_many_arguments)]
pub fn form_craters<'py>(
    py: Python<'py>,
    craters: Vec<BasicMoonCrater>,
    regions: Vec<Bound<'py, PyAny>>,
    face_indices: Vec<PyReadonlyArray1<'py, i64>>,
    node_indices: Vec<PyReadonlyArray1<'py, i64>>,
    ray_seeds: Vec<Option<u64>>,
    face_elevation: Bound<'py, PyArray1<f64>>,
    node_elevation: Bound<'py, PyArray1<f64>>,
    regolith_thickness: Bound<'py, PyArray1<f64>>,
    conserve_volume: bool,
    critical_slope: Option<f64>,
    regolith_sources: Option<HashMap<String, bool>>,
    composition: Option<PyRefMut<'py, PyCompositionStack>>,
    crater_ages: Option<Vec<Option<f64>>>,
    crater_melt_fractions: Option<Vec<f64>>,
    crater_distances_from_local: Option<Vec<Option<f64>>>,
    crater_projectile_diameters: Option<Vec<f64>>,
    crater_impact_velocities: Option<Vec<f64>>,
    gravity: Option<f64>,
    crater_names: Option<Vec<Option<String>>>,
    ray_rotations: Option<Vec<f64>>,
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let models: Vec<BasicMoonModel> = craters
        .iter()
        .map(|crater| BasicMoonModel { crater })
        .collect();
    let g_val = gravity.unwrap_or(1.62);
    let events: Vec<cratermaker_components::subsurface::CraterEventInfo> = craters
        .iter()
        .enumerate()
        .map(|(k, c)| cratermaker_components::subsurface::CraterEventInfo {
            radius: c.radius,
            transient_radius: c.transient_radius.unwrap_or(0.0),
            age_ma: crater_ages.as_ref().and_then(|v| v.get(k).copied().flatten()),
            melt_fraction: crater_melt_fractions
                .as_ref()
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            projectile_diameter: crater_projectile_diameters
                .as_ref()
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            impact_velocity: crater_impact_velocities
                .as_ref()
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            gravity: g_val,
            distance_from_local: crater_distances_from_local
                .as_ref()
                .and_then(|v| v.get(k).copied().flatten()),
            crater_name_hash: crater_names
                .as_ref()
                .and_then(|v| v.get(k))
                .and_then(|opt| opt.as_deref())
                .filter(|s| !s.trim().is_empty())
                .map(cratermaker_components::subsurface::hash_crater_name),
        })
        .collect();
    run_form_craters(
        py,
        &models,
        &regions,
        &face_indices,
        &node_indices,
        &ray_seeds,
        ray_rotations.as_deref(),
        &face_elevation,
        &node_elevation,
        &regolith_thickness,
        conserve_volume,
        critical_slope,
        regolith_sources,
        composition,
        Some(&events),
    )
}

/// Computes the maximum extent of a crater or its ejecta blanket: the radius where the rim or ejecta profile falls to
/// `minimum_thickness`, searched for in `[lower_limit, upper_limit]`.
///
/// # Arguments
///
/// * `crater` - The crater.
/// * `minimum_thickness` - The threshold height (m).
/// * `feature` - Either "crater" (the rim profile) or "ejecta" (the ejecta profile).
/// * `lower_limit`, `upper_limit` - The search range (m).
///
/// # Returns
///
/// * The maximum extent (m).
#[pyfunction]
pub fn rmax(
    crater: BasicMoonCrater,
    minimum_thickness: f64,
    feature: &str,
    lower_limit: f64,
    upper_limit: f64,
) -> PyResult<f64> {
    let ejecta = match feature {
        "ejecta" => true,
        "crater" => false,
        _ => {
            return Err(PyValueError::new_err(
                "Unknown feature type. Choose either 'crater' or 'ejecta'",
            ));
        }
    };
    cratermaker_components::morphology::basicmoon::rmax(
        &crater,
        minimum_thickness,
        ejecta,
        lower_limit,
        upper_limit,
    )
    .map_err(PyValueError::new_err)
}

/// Solves for the volume-conserving `(frac_ejrim, ejprofile)` pair in one Rust call.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn solve_ejecta_volume_balance(
    radius: f64,
    floor_elevation: f64,
    floor_radius: f64,
    wall_curvature: f64,
    floor_blend: f64,
    rim_width: f64,
    rim_height: f64,
    frac_ejrim: f64,
    ejprofile: f64,
    peak_height: f64,
    peak_width: f64,
    peak_ring_radius: f64,
    scarp_radius: f64,
    scarp_height: f64,
    scarp_width: f64,
    ejecta_truncation: f64,
    rebound: f64,
) -> (f64, f64) {
    let crater = BasicMoonCrater {
        diameter: 2.0 * radius,
        radius,
        transient_radius: None,
        floor_elevation,
        floor_radius,
        wall_curvature,
        floor_blend,
        rim_width,
        rim_height,
        frac_ejrim,
        ejprofile,
        peak_height,
        peak_width,
        peak_ring_radius,
        peak_center_distance: 0.0,
        peak_center_bearing: 0.0,
        peak_elongation: 1.0,
        peak_elongation_bearing: 0.0,
        peak_seed: 0,
        floor_tilt: 0.0,
        floor_tilt_bearing: 0.0,
        level_floor: false,
        scarp_radius,
        scarp_height,
        scarp_width,
    };
    cratermaker_components::morphology::basicmoon::solve_ejecta_volume_balance(
        &crater,
        ejecta_truncation,
        rebound,
    )
}
