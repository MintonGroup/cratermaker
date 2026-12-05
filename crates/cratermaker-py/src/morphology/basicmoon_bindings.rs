use crate::convert::PyBasicMoonCrater;
use crate::morphology::form_crater_bindings::run_form_craters;
use crate::rng::PyRng;
use crate::scaling::scaling_bindings::{PyImpactModel, impact_columns};
use crate::subsurface::PyCompositionStack;
use cratermaker_components::impact::SizeKind;
use cratermaker_components::morphology::basicmoon::{
    self, BasicMoonCrater, MorphometryOverrides, MorphometrySettings, SampledBasicMoonMorphometry,
};
use cratermaker_components::morphology::form_crater::{BasicMoonModel, build_crater_event_infos};
use numpy::ndarray::{Array1, Array2};
use numpy::{PyArray1, PyArray2, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;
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
    crater: PyBasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let crater: BasicMoonCrater = crater.into();
    let radial_distances_v = radial_distances.as_array();
    let reference_elevations_v = reference_elevations.as_array();
    let _bearings_v = bearings.as_array(); // Suppresses the unused argument warning.
    let result = py
        .detach(|| {
            cratermaker_components::morphology::basicmoon::basicmoon_profile(
                radial_distances_v,
                reference_elevations_v,
                &crater,
                include_crater,
                include_ejecta,
            )
        })
        .map_err(crate::convert::to_py_err)?;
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
#[pyo3(signature = (radial_distances, bearings, crater_diameter, seed, fe=None, ray_params=None))]
pub fn ray_intensity<'py>(
    py: Python<'py>,
    radial_distances: PyReadonlyArray1<'py, f64>,
    bearings: PyReadonlyArray1<'py, f64>,
    crater_diameter: f64,
    seed: u64,
    fe: Option<f64>,
    ray_params: Option<HashMap<String, f64>>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let radial_distances_v = radial_distances.as_array();
    let bearings_v = bearings.as_array();
    let fe_val =
        fe.unwrap_or(cratermaker_components::morphology::basicmoon::DEFAULT_DEGRADATION_FE);
    let ray = super::form_crater_bindings::parse_ray_params(ray_params.as_ref())?;
    let result = py
        .detach(|| {
            cratermaker_components::morphology::basicmoon::ray_intensity_with_params(
                radial_distances_v,
                bearings_v,
                crater_diameter,
                seed,
                fe_val,
                &ray,
            )
        })
        .map_err(crate::convert::to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Resolve the clockwise ray-pattern rotation in `[0, 2π)` (radians) aligning the peak ray with `target_bearing_rad`.
#[pyfunction]
#[pyo3(signature = (r_target, target_bearing_rad, crater_diameter, seed, fe=None, ray_params=None))]
pub fn resolve_ray_rotation_rad(
    py: Python<'_>,
    r_target: f64,
    target_bearing_rad: f64,
    crater_diameter: f64,
    seed: u64,
    fe: Option<f64>,
    ray_params: Option<HashMap<String, f64>>,
) -> PyResult<f64> {
    let fe_val =
        fe.unwrap_or(cratermaker_components::morphology::basicmoon::DEFAULT_DEGRADATION_FE);
    let ray = super::form_crater_bindings::parse_ray_params(ray_params.as_ref())?;
    py.detach(|| {
        cratermaker_components::morphology::basicmoon::resolve_ray_rotation_rad(
            r_target,
            target_bearing_rad,
            crater_diameter,
            seed,
            fe_val,
            &ray,
        )
    })
    .map_err(crate::convert::to_py_err)
}

/// The nominal rim-to-floor relief (m) of a fresh crater of the given diameter (m): that of a simple crater if `simple`,
/// otherwise the post-relaxation relief of a non-simple crater or basin.
#[pyfunction]
pub fn nominal_relief(diameter: f64, simple: bool) -> f64 {
    if simple {
        basicmoon::nominal_simple_relief(diameter)
    } else {
        basicmoon::nominal_nonsimple_relief(diameter)
    }
}

/// Evaluates the crater profile height at a single radial distance `r`.
#[pyfunction]
pub fn crater_profile_function<'py>(
    _py: Python<'py>,
    crater: PyBasicMoonCrater,
    r: f64,
) -> PyResult<f64> {
    let crater: BasicMoonCrater = crater.into();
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

/// Evaluates the ejecta blanket thickness at a single radial distance `r`.
#[pyfunction]
pub fn ejecta_profile_function<'py>(
    _py: Python<'py>,
    crater: PyBasicMoonCrater,
    r: f64,
) -> PyResult<f64> {
    let crater: BasicMoonCrater = crater.into();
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
    crater: PyBasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let crater: BasicMoonCrater = crater.into();
    let r_view = radial_distances.as_array();
    let result = py.detach(|| {
        cratermaker_components::morphology::basicmoon::volume_integrand(
            r_view,
            &crater,
            include_crater,
            include_ejecta,
        )
    });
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
    crater: PyBasicMoonCrater,
    fracs: PyReadonlyArray1<'py, f64>,
    include_crater: bool,
    include_ejecta: bool,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let crater: BasicMoonCrater = crater.into();
    let r = radial_distances.as_array();
    let fracs: Vec<f64> = fracs.as_array().to_vec();
    // The rows are evaluated in turn: each takes some microseconds, and handing them to the thread pool cost more (in waking
    // threads) than it saved
    let rows: Vec<Array1<f64>> = py.detach(|| {
        fracs
            .iter()
            .map(|&frac| {
                let trial = BasicMoonCrater {
                    frac_ejrim: frac,
                    ..crater
                };
                cratermaker_components::morphology::basicmoon::volume_integrand(
                    r,
                    &trial,
                    include_crater,
                    include_ejecta,
                )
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
#[pyo3(signature = (diameter, fe=None, degradation_params=None))]
pub fn degradation_function(
    diameter: f64,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
) -> PyResult<f64> {
    let params =
        super::form_crater_bindings::parse_degradation_params(fe, degradation_params.as_ref())?;
    Ok(
        cratermaker_components::morphology::basicmoon::degradation_function_with_params(
            diameter, &params,
        ),
    )
}

#[pyfunction]
#[pyo3(signature = (diameter, fe=None, degradation_params=None))]
pub fn degradation_function_array<'py>(
    py: Python<'py>,
    diameter: PyReadonlyArray1<'py, f64>,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let params =
        super::form_crater_bindings::parse_degradation_params(fe, degradation_params.as_ref())?;
    let d_view = diameter.as_array();
    let result = py.detach(|| {
        cratermaker_components::morphology::basicmoon::degradation_function_array_with_params(
            d_view, &params,
        )
    });
    Ok(PyArray1::from_owned_array(py, result))
}

/// Compute the effective small-crater degradation coefficient `K_{d,1}` (Minton et al. 2019 Eq. 32, or explicit override).
#[pyfunction]
#[pyo3(signature = (fe=None, degradation_params=None))]
pub fn deg_kd1(fe: Option<f64>, degradation_params: Option<HashMap<String, f64>>) -> PyResult<f64> {
    let params =
        super::form_crater_bindings::parse_degradation_params(fe, degradation_params.as_ref())?;
    Ok(params.effective_kd1())
}

type ArrayPair<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);

#[pyfunction]
#[pyo3(signature = (dc_min, dc_max, fe=None, degradation_params=None))]
pub fn subpixel_degradation_quadrature<'py>(
    py: Python<'py>,
    dc_min: f64,
    dc_max: f64,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
) -> PyResult<ArrayPair<'py>> {
    let params =
        super::form_crater_bindings::parse_degradation_params(fe, degradation_params.as_ref())?;
    let (diameters, wt_kernel) =
        cratermaker_components::morphology::basicmoon::subpixel_degradation_quadrature_with_params(
            dc_min, dc_max, &params,
        );
    Ok((
        PyArray1::from_owned_array(py, diameters),
        PyArray1::from_owned_array(py, wt_kernel),
    ))
}

fn morphometry_array(m: &SampledBasicMoonMorphometry) -> [f64; 16] {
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

/// The names of the morphometric parameters, in the order `sample_basicmoon_morphometry` returns them.
#[pyfunction]
pub fn morphometry_parameter_names() -> Vec<&'static str> {
    vec![
        "rim_height",
        "rim_width",
        "floor_elevation",
        "floor_radius",
        "wall_curvature",
        "floor_blend",
        "frac_ejrim",
        "ejprofile",
        "peak_height",
        "peak_width",
        "peak_ring_radius",
        "floor_tilt",
        "floor_tilt_bearing",
        "scarp_radius",
        "scarp_height",
        "scarp_width",
    ]
}

/// Samples the morphometric parameters of a `BasicMoonCrater` that are not given as keywords (and solves the volume balance
/// of its ejecta when `conserve_volume`), in the order of `morphometry_parameter_names`. See
/// `cratermaker_components::morphology::morphometry::sample_basicmoon_morphometry`.
#[pyfunction]
#[pyo3(signature = (
    diameter, morphology_type, valid_d_min, valid_d_max, compute_nominal, conserve_volume, peak_in_profile, ejecta_truncation,
    seed, *, transition_diameter=cratermaker_components::scaling::LUNAR_TRANSITION_DIAMETER,
    rim_height=None, rim_width=None, floor_elevation=None, floor_radius=None, wall_curvature=None, floor_blend=None,
    frac_ejrim=None, ejprofile=None, peak_height=None, peak_width=None, peak_ring_radius=None, floor_tilt=None,
    floor_tilt_bearing=None, scarp_radius=None, scarp_height=None, scarp_width=None
))]
#[allow(clippy::too_many_arguments)]
pub fn sample_basicmoon_morphometry(
    py: Python<'_>,
    diameter: f64,
    morphology_type: &str,
    valid_d_min: f64,
    valid_d_max: f64,
    compute_nominal: bool,
    conserve_volume: bool,
    peak_in_profile: bool,
    ejecta_truncation: f64,
    seed: u64,
    transition_diameter: f64,
    rim_height: Option<f64>,
    rim_width: Option<f64>,
    floor_elevation: Option<f64>,
    floor_radius: Option<f64>,
    wall_curvature: Option<f64>,
    floor_blend: Option<f64>,
    frac_ejrim: Option<f64>,
    ejprofile: Option<f64>,
    peak_height: Option<f64>,
    peak_width: Option<f64>,
    peak_ring_radius: Option<f64>,
    floor_tilt: Option<f64>,
    floor_tilt_bearing: Option<f64>,
    scarp_radius: Option<f64>,
    scarp_height: Option<f64>,
    scarp_width: Option<f64>,
) -> [f64; 16] {
    let settings = MorphometrySettings {
        valid_d_min,
        valid_d_max,
        compute_nominal,
        conserve_volume,
        peak_in_profile,
        ejecta_truncation,
        transition_diameter,
    };
    let given = MorphometryOverrides {
        rim_height,
        rim_width,
        floor_elevation,
        floor_radius,
        wall_curvature,
        floor_blend,
        frac_ejrim,
        ejprofile,
        peak_height,
        peak_width,
        peak_ring_radius,
        floor_tilt,
        floor_tilt_bearing,
        scarp_radius,
        scarp_height,
        scarp_width,
    };
    py.detach(|| {
        morphometry_array(&basicmoon::sample_basicmoon_morphometry(
            diameter,
            morphology_type,
            &settings,
            &given,
            seed,
        ))
    })
}

/// New craters of the given sizes (m) and kind ("diameter", "transient_diameter" or "projectile_diameter"), drawn one after
/// the other from `rng` as if each were made alone (see `cratermaker_components::morphology::morphometry::sample_new_craters`).
///
/// Returns a dict of arrays: those of `ImpactModel.sample`, "morphometry" (an (n, 16) array with the columns of
/// `morphometry_parameter_names`) and, with `realmoon`, those of `realmoon_bindings.sample_realmoon_peak`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn sample_new_craters<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    impact_model: PyRef<'py, PyImpactModel>,
    kind: &str,
    sizes: PyReadonlyArray1<'py, f64>,
    valid_d_min: f64,
    valid_d_max: f64,
    conserve_volume: bool,
    peak_in_profile: bool,
    ejecta_truncation: f64,
    realmoon: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let kind = SizeKind::parse(kind).map_err(crate::convert::to_py_err)?;
    let model = impact_model.inner;
    let settings = MorphometrySettings {
        valid_d_min,
        valid_d_max,
        compute_nominal: false,
        conserve_volume,
        peak_in_profile,
        ejecta_truncation,
        transition_diameter: model.final_scaling.transition_nominal,
    };
    let sizes = sizes.as_slice()?;
    let rng = &mut rng.inner;
    let craters = py
        .detach(|| basicmoon::sample_new_craters(rng, &model, kind, sizes, &settings, realmoon))
        .map_err(crate::convert::to_py_err)?;
    let impacts: Vec<_> = craters.iter().map(|c| c.impact).collect();
    let d = impact_columns(py, &impacts)?;
    let mut morphometry = Array2::<f64>::zeros((craters.len(), 16));
    for (mut row, c) in morphometry.rows_mut().into_iter().zip(&craters) {
        row.assign(&Array1::from(morphometry_array(&c.morphometry).to_vec()));
    }
    d.set_item("morphometry", PyArray2::from_owned_array(py, morphometry))?;
    if realmoon {
        let peaks: Vec<_> = craters.iter().filter_map(|c| c.peak).collect();
        crate::morphology::realmoon_bindings::set_peak_columns(py, &d, &peaks)?;
    }
    Ok(d)
}

/// The volume change (m³) made by a crater: the integral of its profile out to `ejecta_truncation` radii, of the crater part,
/// the ejecta or both (see `cratermaker_components::morphology::morphometry::estimate_volume`).
#[pyfunction]
pub fn estimate_volume(
    crater: PyBasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
    ejecta_truncation: f64,
) -> f64 {
    let crater: BasicMoonCrater = crater.into();
    basicmoon::estimate_volume(&crater, include_crater, include_ejecta, ejecta_truncation)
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
pub fn expand_bin_kdiff<'py>(
    py: Python<'py>,
    n_face: usize,
    bin_indices: Vec<PyReadonlyArray1<'py, i64>>,
    bin_values: PyReadonlyArray1<'py, f64>,
) -> Bound<'py, PyArray1<f64>> {
    let views: Vec<_> = bin_indices.iter().map(|a| a.as_array()).collect();
    let vals_owned: Vec<f64> = bin_values.as_array().iter().copied().collect();
    let result = py.detach(|| {
        cratermaker_components::morphology::basicmoon::expand_bin_kdiff(n_face, &views, &vals_owned)
    });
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
#[pyo3(signature = (craters, regions, face_indices, node_indices, ray_seeds, face_elevation, node_elevation, regolith_thickness, conserve_volume, critical_slope=None, regolith_sources=None, composition=None, crater_ages=None, crater_melt_fractions=None, crater_distances_from_local=None, crater_projectile_diameters=None, crater_impact_velocities=None, gravity=None, crater_names=None, ray_rotations=None, fe=None, degradation_params=None, ray_params=None, ejecta_soften_factor=None))]
#[allow(clippy::too_many_arguments)]
pub fn form_craters<'py>(
    py: Python<'py>,
    craters: Vec<PyBasicMoonCrater>,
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
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
    ray_params: Option<HashMap<String, f64>>,
    ejecta_soften_factor: Option<f64>,
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let craters: Vec<BasicMoonCrater> = craters.into_iter().map(Into::into).collect();
    let models: Vec<BasicMoonModel> = craters
        .iter()
        .map(|crater| BasicMoonModel { crater })
        .collect();
    let events = build_crater_event_infos(
        &craters,
        crater_ages.as_deref(),
        crater_melt_fractions.as_deref(),
        crater_projectile_diameters.as_deref(),
        crater_impact_velocities.as_deref(),
        gravity,
        crater_distances_from_local.as_deref(),
        crater_names.as_deref(),
    );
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
        fe,
        degradation_params,
        ray_params,
        ejecta_soften_factor,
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
#[pyo3(signature = (crater, minimum_thickness, feature, lower_limit, upper_limit, min_face_area=None, fe=None, degradation_params=None))]
#[allow(clippy::too_many_arguments)]
pub fn rmax(
    py: Python<'_>,
    crater: PyBasicMoonCrater,
    minimum_thickness: f64,
    feature: &str,
    lower_limit: f64,
    upper_limit: f64,
    min_face_area: Option<f64>,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
) -> PyResult<f64> {
    let crater: BasicMoonCrater = crater.into();
    let ejecta = match feature {
        "ejecta" => true,
        "crater" => false,
        _ => {
            return Err(PyValueError::new_err(
                "Unknown feature type. Choose either 'crater' or 'ejecta'",
            ));
        }
    };
    let deg =
        super::form_crater_bindings::parse_degradation_params(fe, degradation_params.as_ref())?;
    py.detach(|| {
        cratermaker_components::morphology::basicmoon::rmax_with_degradation(
            &crater,
            minimum_thickness,
            ejecta,
            lower_limit,
            upper_limit,
            min_face_area,
            &deg,
        )
    })
    .map_err(crate::convert::to_py_err)
}

/// Solves for the volume-conserving `(frac_ejrim, ejprofile)` pair in one Rust call.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
pub fn solve_ejecta_volume_balance(
    py: Python<'_>,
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
    py.detach(|| {
        cratermaker_components::morphology::basicmoon::solve_ejecta_volume_balance(
            &crater,
            ejecta_truncation,
            rebound,
        )
    })
}

/// Generation-stamped O(1)-reset node/face overlap tracker for `CraterQueueManager`.
#[pyclass(
    name = "OverlapReservationTracker",
    module = "cratermaker.bindings.basicmoon_bindings"
)]
#[derive(Default)]
pub struct PyOverlapReservationTracker {
    inner: cratermaker_components::morphology::OverlapReservationTracker,
}

#[pymethods]
impl PyOverlapReservationTracker {
    #[new]
    pub fn new() -> Self {
        Self {
            inner: cratermaker_components::morphology::OverlapReservationTracker::new(),
        }
    }

    /// Begin a new non-overlapping batch pass in O(1) time.
    pub fn begin_batch(&mut self) {
        self.inner.begin_batch();
    }

    /// Return `True` and reserve `(nodes, faces)` if none overlap the current batch, else `False`.
    pub fn try_reserve(
        &mut self,
        nodes: PyReadonlyArray1<'_, i64>,
        faces: PyReadonlyArray1<'_, i64>,
    ) -> PyResult<bool> {
        Ok(self.inner.try_reserve(nodes.as_slice()?, faces.as_slice()?))
    }
}
