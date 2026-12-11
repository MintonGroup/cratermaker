//! PyO3 bindings for realistic spectral lunar crater profiles, EOF H-field synthesis, and 3-D central peaks.

use crate::convert::{
    PyBasicMoonCrater, detach_cancellable, extract_usize_indices, extract_usize_slice, to_py_err,
};
use crate::morphology::form_crater_bindings::{
    PyCraterRegion, parse_degradation_params, parse_diffusion_model, parse_ray_params,
    run_form_craters,
};
use crate::rng::PyRng;
use crate::subsurface::PyCompositionStack;
use cratermaker_core::morphology::basicmoon::{
    BasicMoonCrater, RealMoonPeak, RealMoonPeakGiven, sample_realmoon_peak_from_scalars,
};
use cratermaker_core::morphology::central_peak::{CentralPeak, PeakModel};
use cratermaker_core::morphology::form_crater::{
    CraterRegionView, RealMoonModel, build_crater_event_infos, form_craters_batch_cancellable,
    parse_regolith_sources,
};
use cratermaker_core::morphology::realmoon::{DrawnWallLevels, RealMoonField, WallLevels};
use cratermaker_core::morphology::realmoon_texture::{
    HfieldDrawJob, HfieldModel, PreparedHfieldJob, TextureFinishJob, TextureParams, TextureSpec,
    finish_texture as finish_texture_impl, finish_textures_batch as finish_textures_batch_impl,
};
use numpy::ndarray::{Array1, ArrayView1};
use numpy::{
    PyArray1, PyArray2, PyArray3, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2,
    PyReadonlyArray3, PyReadonlyArray4,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashMap;

/// Computes the profile of a realistic lunar crater: the basic profile warped by the rim outline, plus the field of variation.
///
/// # Arguments
///
/// * `radial_distances` - Distances from the crater center (m).
/// * `bearings` - Bearings from the crater center (radians, clockwise from north).
/// * `reference_elevations` - The surface the profile is drawn relative to (m).
/// * `crater` - The basic crater.
/// * `rim` - R_rim(theta) / R at the bearings of the field.
/// * `field` - The field of variation (m), n_theta x n_rho, on bearings (i + 1/2) 360 / n_theta degrees and warped radii from 0
///   to `rho_max`.
/// * `rho_max` - The largest warped radius of the field.
/// * `include_crater`, `include_ejecta` - Which parts of the profile to include.
/// * `scarp_radius`, `scarp_height` - The variation of a multiring basin's ring scarp around the basin, as factors of its radius
///   and height (see `RealMoonMorphology.scarp_outline_data`); None or empty for a uniform scarp.
/// * `wall_nominal`, `wall_levels`, `wall_params` - The stacked levels of the wall of a complex crater (see `WallLevels`): the
///   nominal radii of the levels, their radius, scarp strength and elevation offset (3 x n_levels x n_theta), and the wall
///   turbulence (its standard deviation in m, its wavelength in rim radii and its seed); None or empty for none.
#[pyfunction]
#[pyo3(signature = (radial_distances, bearings, reference_elevations, crater, rim, field, rho_max, include_crater, include_ejecta, scarp_radius=None, scarp_height=None, wall_nominal=None, wall_levels=None, wall_params=None))]
#[allow(clippy::too_many_arguments)]
pub fn realmoon_profile<'py>(
    py: Python<'py>,
    radial_distances: PyReadonlyArray1<'py, f64>,
    bearings: PyReadonlyArray1<'py, f64>,
    reference_elevations: PyReadonlyArray1<'py, f64>,
    crater: PyBasicMoonCrater,
    rim: PyReadonlyArray1<'py, f64>,
    field: PyReadonlyArray2<'py, f64>,
    rho_max: f64,
    include_crater: bool,
    include_ejecta: bool,
    scarp_radius: Option<PyReadonlyArray1<'py, f64>>,
    scarp_height: Option<PyReadonlyArray1<'py, f64>>,
    wall_nominal: Option<PyReadonlyArray1<'py, f64>>,
    wall_levels: Option<PyReadonlyArray3<'py, f64>>,
    wall_params: Option<PyReadonlyArray1<'py, f64>>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let crater: BasicMoonCrater = crater.into();
    let empty: [f64; 0] = [];
    let data = RealMoonField {
        rim: rim.as_array(),
        field: field.as_array(),
        rho_max,
        scarp_radius: scarp_radius
            .as_ref()
            .map_or(ArrayView1::from(&empty[..]), |a| a.as_array()),
        scarp_height: scarp_height
            .as_ref()
            .map_or(ArrayView1::from(&empty[..]), |a| a.as_array()),
        wall: wall_view(
            wall_nominal.as_ref(),
            wall_levels.as_ref(),
            wall_params.as_ref(),
        )?,
        min_wavelength_rho: 0.0,
    };
    let rd = radial_distances.as_array();
    let br = bearings.as_array();
    let re = reference_elevations.as_array();
    let result = py
        .detach(|| {
            cratermaker_core::morphology::realmoon::realmoon_profile(
                rd,
                br,
                re,
                &crater,
                &data,
                include_crater,
                include_ejecta,
            )
        })
        .map_err(crate::convert::to_py_err)?;
    Ok(PyArray1::from_owned_array(py, result))
}

/// Forms a batch of realistic lunar craters whose regions do not overlap, in parallel (see `basicmoon_bindings.form_craters`).
///
/// # Arguments
///
/// * `craters` - The basic craters.
/// * `rims`, `fields`, `rho_max` - The rim outline, field and largest warped radius of the field of each crater (see
///   `realmoon_profile`).
/// * `wall_nominals`, `wall_levels`, `wall_params` - The wall levels of each crater (see `realmoon_profile`; empty for none).
/// * The other arguments are those of `basicmoon_bindings.form_craters`.
#[pyfunction]
#[pyo3(signature = (craters, rims, fields, scarp_radii, scarp_heights, wall_nominals, wall_levels, wall_params, rho_max, regions, face_indices, node_indices, ray_seeds, face_elevation, node_elevation, regolith_thickness, conserve_volume, critical_slope=None, regolith_sources=None, composition=None, crater_ages=None, crater_melt_fractions=None, crater_distances_from_local=None, crater_projectile_diameters=None, crater_impact_velocities=None, gravity=None, crater_names=None, ray_rotations=None, fe=None, degradation_params=None, ray_params=None, ejecta_soften_factor=None, ray_model=None, scaling_mu=None, diffusion_model=None, diffusion_critical_slope_angle=None))]
#[allow(clippy::too_many_arguments)]
pub fn form_craters<'py>(
    py: Python<'py>,
    craters: Vec<PyBasicMoonCrater>,
    rims: Vec<PyReadonlyArray1<'py, f64>>,
    fields: Vec<PyReadonlyArray2<'py, f64>>,
    scarp_radii: Vec<PyReadonlyArray1<'py, f64>>,
    scarp_heights: Vec<PyReadonlyArray1<'py, f64>>,
    wall_nominals: Vec<PyReadonlyArray1<'py, f64>>,
    wall_levels: Vec<PyReadonlyArray3<'py, f64>>,
    wall_params: Vec<PyReadonlyArray1<'py, f64>>,
    rho_max: Vec<f64>,
    regions: Vec<Bound<'py, PyAny>>,
    face_indices: Vec<PyReadonlyArray1<'py, i64>>,
    node_indices: Vec<PyReadonlyArray1<'py, i64>>,
    ray_seeds: Vec<Option<u64>>,
    face_elevation: Bound<'py, numpy::PyArray1<f64>>,
    node_elevation: Bound<'py, numpy::PyArray1<f64>>,
    regolith_thickness: Bound<'py, numpy::PyArray1<f64>>,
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
    ray_model: Option<&str>,
    scaling_mu: Option<f64>,
    diffusion_model: Option<&str>,
    diffusion_critical_slope_angle: Option<f64>,
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let diffusion_model = parse_diffusion_model(diffusion_model, diffusion_critical_slope_angle)?;
    let craters: Vec<BasicMoonCrater> = craters.into_iter().map(Into::into).collect();
    let n = craters.len();
    if rims.len() != n
        || fields.len() != n
        || scarp_radii.len() != n
        || scarp_heights.len() != n
        || wall_nominals.len() != n
        || wall_levels.len() != n
        || wall_params.len() != n
        || rho_max.len() != n
    {
        return Err(PyValueError::new_err(
            "craters, rims, fields, field extents, scarp outlines and wall levels must have the same length",
        ));
    }
    let models: Vec<RealMoonModel> = (0..n)
        .map(|i| {
            Ok(RealMoonModel {
                crater: &craters[i],
                field: RealMoonField {
                    rim: rims[i].as_array(),
                    field: fields[i].as_array(),
                    rho_max: rho_max[i],
                    scarp_radius: scarp_radii[i].as_array(),
                    scarp_height: scarp_heights[i].as_array(),
                    wall: wall_view(
                        Some(&wall_nominals[i]),
                        Some(&wall_levels[i]),
                        Some(&wall_params[i]),
                    )?,
                    min_wavelength_rho: 0.0,
                },
            })
        })
        .collect::<PyResult<_>>()?;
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
        ray_model,
        scaling_mu,
        diffusion_model,
    )
}

type PyPrecomputedRealMoon<'py> = (
    PyReadonlyArray1<'py, f64>, // rim
    PyReadonlyArray2<'py, f64>, // field
    f64,                        // rho_max
    PyReadonlyArray1<'py, f64>, // scarp_radius
    PyReadonlyArray1<'py, f64>, // scarp_height
    PyReadonlyArray1<'py, f64>, // wall_nominal
    PyReadonlyArray3<'py, f64>, // wall_levels
    PyReadonlyArray1<'py, f64>, // wall_params
);

/// Fused Rayon H-field synthesis + parallel crater formation for a non-overlapping batch of RealMoon craters.
///
/// Each crater supplies either its Rust-resident [`PyPreparedHfieldJob`] (synthesized and dropped inside Rust
/// without ever allocating Python `PyArray2`s) or a pre-existing Python `(rim, field, rho_max, scarp, wall)` tuple
/// when user code accessed `crater.hfield` beforehand.
#[pyfunction]
#[pyo3(signature = (hfield_model, craters, prepared_jobs, regions, face_indices, node_indices, ray_seeds, face_elevation, node_elevation, regolith_thickness, conserve_volume, precomputed=None, critical_slope=None, regolith_sources=None, composition=None, crater_ages=None, crater_melt_fractions=None, crater_distances_from_local=None, crater_projectile_diameters=None, crater_impact_velocities=None, gravity=None, crater_names=None, ray_rotations=None, fe=None, degradation_params=None, ray_params=None, ejecta_soften_factor=None, ray_model=None, scaling_mu=None, diffusion_model=None, diffusion_critical_slope_angle=None))]
#[allow(clippy::too_many_arguments)]
pub fn form_craters_prepared<'py>(
    py: Python<'py>,
    hfield_model: PyRef<'py, PyHfieldModel>,
    craters: Vec<PyBasicMoonCrater>,
    prepared_jobs: Vec<Option<PyRef<'py, PyPreparedHfieldJob>>>,
    regions: Vec<Bound<'py, PyAny>>,
    face_indices: Vec<PyReadonlyArray1<'py, i64>>,
    node_indices: Vec<PyReadonlyArray1<'py, i64>>,
    ray_seeds: Vec<Option<u64>>,
    face_elevation: Bound<'py, PyArray1<f64>>,
    node_elevation: Bound<'py, PyArray1<f64>>,
    regolith_thickness: Bound<'py, PyArray1<f64>>,
    conserve_volume: bool,
    precomputed: Option<Vec<Option<PyPrecomputedRealMoon<'py>>>>,
    critical_slope: Option<f64>,
    regolith_sources: Option<HashMap<String, bool>>,
    mut composition: Option<PyRefMut<'py, PyCompositionStack>>,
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
    ray_model: Option<&str>,
    scaling_mu: Option<f64>,
    diffusion_model: Option<&str>,
    diffusion_critical_slope_angle: Option<f64>,
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let diffusion_model = parse_diffusion_model(diffusion_model, diffusion_critical_slope_angle)?;
    let craters: Vec<BasicMoonCrater> = craters.into_iter().map(Into::into).collect();
    let n = craters.len();
    if prepared_jobs.len() != n {
        return Err(PyValueError::new_err(
            "craters and prepared_jobs must have the same length",
        ));
    }
    if let Some(ref pre) = precomputed
        && pre.len() != n
    {
        return Err(PyValueError::new_err(
            "precomputed must have the same length as craters",
        ));
    }

    let mut pre_fields: Vec<Option<RealMoonField<'_>>> = Vec::with_capacity(n);
    for i in 0..n {
        if prepared_jobs[i].is_none() {
            let Some(Some(p)) = precomputed.as_ref().map(|v| &v[i]) else {
                return Err(PyValueError::new_err(format!(
                    "crater {i} has neither a prepared_job nor precomputed H-field arrays"
                )));
            };
            pre_fields.push(Some(RealMoonField {
                rim: p.0.as_array(),
                field: p.1.as_array(),
                rho_max: p.2,
                scarp_radius: p.3.as_array(),
                scarp_height: p.4.as_array(),
                wall: wall_view(Some(&p.5), Some(&p.6), Some(&p.7))?,
                min_wavelength_rho: 0.0,
            }));
        } else {
            pre_fields.push(None);
        }
    }

    let deg = parse_degradation_params(fe, degradation_params.as_ref())?;
    let ray = parse_ray_params(ray_model, ray_params.as_ref())?;
    let regolith_sources = parse_regolith_sources(regolith_sources.as_ref()).map_err(to_py_err)?;
    let regions_py: Vec<PyCraterRegion> = regions
        .iter()
        .map(PyCraterRegion::from_py)
        .collect::<PyResult<_>>()?;
    let views: Vec<CraterRegionView> = regions_py.iter().map(|r| r.as_view()).collect();
    let fi_views: Vec<_> = face_indices.iter().map(|a| a.as_array()).collect();
    let ni_views: Vec<_> = node_indices.iter().map(|a| a.as_array()).collect();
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

    let mut face_elevation = face_elevation.readwrite();
    let mut node_elevation = node_elevation.readwrite();
    let mut regolith_thickness = regolith_thickness.readwrite();
    let face_global = face_elevation.as_slice_mut()?;
    let node_global = node_elevation.as_slice_mut()?;
    let regolith_global = regolith_thickness.as_slice_mut()?;
    let comp_ref = composition.as_deref_mut().map(|c| &mut c.inner);

    let job_refs: Vec<Option<&PyPreparedHfieldJob>> =
        prepared_jobs.iter().map(|j| j.as_deref()).collect();
    let core_job_refs: Vec<Option<&PreparedHfieldJob>> =
        job_refs.iter().map(|j| j.map(|pj| &pj.inner)).collect();
    let hfield_inner = &hfield_model.inner;

    detach_cancellable(py, |cancel| {
        let synthesized = hfield_inner.execute_prepared_optional_batch(&core_job_refs)?;

        let empty: [f64; 0] = [];
        let empty_view = ArrayView1::from(&empty[..]);
        let mut models = Vec::with_capacity(n);
        for i in 0..n {
            if let Some(job) = job_refs[i] {
                let (ref rim, ref field, rho_max) = *synthesized[i]
                    .as_ref()
                    .expect("synthesized present for prepared_job");
                let wall = match &job.inner {
                    PreparedHfieldJob::Finish {
                        wall: Some(drawn), ..
                    } => Some(WallLevels {
                        nominal: drawn.nominal.view(),
                        levels: drawn.levels.view(),
                        turbulence: drawn.turbulence,
                        wavelength: drawn.wavelength,
                        seed: drawn.seed,
                    }),
                    _ => None,
                };
                models.push(RealMoonModel {
                    crater: &craters[i],
                    field: RealMoonField {
                        rim: rim.view(),
                        field: field.view(),
                        rho_max,
                        scarp_radius: job.scarp_radius.as_ref().map_or(empty_view, |a| a.view()),
                        scarp_height: job.scarp_height.as_ref().map_or(empty_view, |a| a.view()),
                        wall,
                        min_wavelength_rho: 0.0,
                    },
                });
            } else {
                let pre = pre_fields[i].as_ref().expect("validated precomputed entry");
                models.push(RealMoonModel {
                    crater: &craters[i],
                    field: RealMoonField {
                        rim: pre.rim.reborrow(),
                        field: pre.field.reborrow(),
                        rho_max: pre.rho_max,
                        scarp_radius: pre.scarp_radius.reborrow(),
                        scarp_height: pre.scarp_height.reborrow(),
                        wall: pre.wall.as_ref().map(|w| WallLevels {
                            nominal: w.nominal.reborrow(),
                            levels: w.levels.reborrow(),
                            turbulence: w.turbulence,
                            wavelength: w.wavelength,
                            seed: w.seed,
                        }),
                        min_wavelength_rho: pre.min_wavelength_rho,
                    },
                });
            }
        }

        form_craters_batch_cancellable(
            &models,
            &views,
            &fi_views,
            &ni_views,
            &ray_seeds,
            ray_rotations.as_deref(),
            face_global,
            node_global,
            regolith_global,
            conserve_volume,
            critical_slope,
            regolith_sources,
            comp_ref,
            Some(&events),
            Some(deg),
            Some(ray),
            ejecta_soften_factor,
            Some(diffusion_model),
            scaling_mu,
            Some(cancel),
        )
    })
}

/// Builds the central peak or peak ring of a realistic lunar crater on a region (see `central_peak.rs`): the peak, less
/// the layer of the same volume removed from the floor.
///
/// # Arguments
///
/// * `region` - The Python `LocalSurface` the peak is built on, centered on the crater.
/// * `height` - The height of the highest point of the peak (m).
/// * `width` - The standard deviation of the peak's Gaussian envelope (m).
/// * `ring_radius` - The radius of the envelope's ring (m); 0 for a central peak.
/// * `floor_radius` - The radius of the floor the peak's volume is removed from (m); 0 to leave the floor unchanged.
/// * `seed` - The seed of the peak's noise fields.
/// * `center_distance`, `center_bearing` - The offset of the peak's center from the crater center (m, and degrees clockwise
///   from north); if either is None, the offset is drawn from the seed.
/// * `elongation`, `elongation_bearing` - The elongation of the peak (long to short axis ratio) and the bearing of its long axis
///   (degrees clockwise from north); if either is None, they are drawn from the seed.
/// * The remaining arguments override the parameters of the peak model (`central_peak.rs`, `PeakModel`), for its calibration;
///   by default they are Cratermaker's.
///
/// # Returns
///
/// * The change of the elevation of each face of the region (m).
#[pyfunction]
#[pyo3(signature = (region, height, width, ring_radius, floor_radius, seed, center_distance=None, center_bearing=None, elongation=None, elongation_bearing=None, threshold=None, noise_wavelength=None, octaves=None,
    persistence=None, ramp_exponent=None, critical_angle=None, angle_spread=None, angle_noise_wavelength=None, support=None, offset_sigma=None,
    elongation_sigma=None, max_elongation=None, chain=None, chain_wavelength=None, bend=None))]
#[allow(clippy::too_many_arguments)]
pub fn central_peak<'py>(
    py: Python<'py>,
    region: Bound<'py, PyAny>,
    height: f64,
    width: f64,
    ring_radius: f64,
    floor_radius: f64,
    seed: u64,
    center_distance: Option<f64>,
    center_bearing: Option<f64>,
    elongation: Option<f64>,
    elongation_bearing: Option<f64>,
    threshold: Option<f64>,
    noise_wavelength: Option<f64>,
    octaves: Option<usize>,
    persistence: Option<f64>,
    ramp_exponent: Option<f64>,
    critical_angle: Option<f64>,
    angle_spread: Option<f64>,
    angle_noise_wavelength: Option<f64>,
    support: Option<f64>,
    offset_sigma: Option<f64>,
    elongation_sigma: Option<f64>,
    max_elongation: Option<f64>,
    chain: Option<f64>,
    chain_wavelength: Option<f64>,
    bend: Option<f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    let d = PeakModel::default();
    let model = PeakModel {
        threshold: threshold.unwrap_or(d.threshold),
        noise_wavelength: noise_wavelength.unwrap_or(d.noise_wavelength),
        octaves: octaves.unwrap_or(d.octaves),
        persistence: persistence.unwrap_or(d.persistence),
        ramp_exponent: ramp_exponent.unwrap_or(d.ramp_exponent),
        critical_angle: critical_angle.unwrap_or(d.critical_angle),
        angle_spread: angle_spread.unwrap_or(d.angle_spread),
        angle_noise_wavelength: angle_noise_wavelength.unwrap_or(d.angle_noise_wavelength),
        support: support.unwrap_or(d.support),
        offset_sigma: offset_sigma.unwrap_or(d.offset_sigma),
        elongation_sigma: elongation_sigma.unwrap_or(d.elongation_sigma),
        max_elongation: max_elongation.unwrap_or(d.max_elongation),
        chain: chain.unwrap_or(d.chain),
        chain_wavelength: chain_wavelength.unwrap_or(d.chain_wavelength),
        bend: bend.unwrap_or(d.bend),
    };
    let region = PyCraterRegion::from_py(&region)?;
    let peak = CentralPeak {
        height,
        width,
        ring_radius,
        floor_radius,
        center: center_distance.zip(center_bearing),
        elongation: elongation.zip(elongation_bearing),
        seed,
    };
    let view = region.as_view();
    let change = py
        .detach(|| cratermaker_core::morphology::central_peak::central_peak(&view, &peak, &model))
        .map_err(crate::convert::to_py_err)?;
    Ok(PyArray1::from_owned_array(py, change))
}

/// The wall levels from their arrays, or None if they are absent or empty.
fn wall_view<'a>(
    nominal: Option<&'a PyReadonlyArray1<'_, f64>>,
    levels: Option<&'a PyReadonlyArray3<'_, f64>>,
    params: Option<&'a PyReadonlyArray1<'_, f64>>,
) -> PyResult<Option<WallLevels<'a>>> {
    let (Some(nominal), Some(levels), Some(params)) = (nominal, levels, params) else {
        return Ok(None);
    };
    let nominal = nominal.as_array();
    if nominal.is_empty() {
        return Ok(None);
    }
    let params = params.as_array();
    if params.len() != 3 {
        return Err(PyValueError::new_err(
            "wall_params must hold the turbulence amplitude, wavelength and seed",
        ));
    }
    Ok(Some(WallLevels {
        nominal,
        levels: levels.as_array(),
        turbulence: params[0],
        wavelength: params[1],
        seed: params[2] as u32,
    }))
}

/// Finishes the texture of a realmoon crater's drawn field (see `realmoon_texture.rs` and `RealMoonMorphology.hfield_data`).
///
/// # Arguments
///
/// * `field` - The drawn field (units of the relief), n_theta x n_rho, on bearings (i + 1/2) 360 / n_theta degrees clockwise
///   from north and the warped radii `rho` (rim radii, evenly spaced from 0).
/// * `seed` - The seed of the random draws.
/// * The remaining arguments are the parameters of `TextureSpec`; `floor_blend` is None for craters without wall levels.
///
/// # Returns
///
/// * The finished field, n_theta x n_rho.
#[pyfunction]
#[pyo3(signature = (field, rho, seed, kmin, texture_kmin, texture_slope, floor_blend, floor_slope, ejecta_blend, ejecta_rms,
    ejecta_kappa_min, ejecta_slope, envelope_sigma, envelope_wavelength, floor_rho, floor_amplitude, island_kappa_min,
    island_slope, island_threshold, island_edge, noise_kappa_min, noise_slope, noise_fade))]
#[allow(clippy::too_many_arguments)]
pub fn finish_texture<'py>(
    py: Python<'py>,
    field: PyReadonlyArray2<'py, f64>,
    rho: PyReadonlyArray1<'py, f64>,
    seed: u64,
    kmin: usize,
    texture_kmin: usize,
    texture_slope: f64,
    floor_blend: Option<PyReadonlyArray1<'py, f64>>,
    floor_slope: f64,
    ejecta_blend: PyReadonlyArray1<'py, f64>,
    ejecta_rms: PyReadonlyArray1<'py, f64>,
    ejecta_kappa_min: f64,
    ejecta_slope: f64,
    envelope_sigma: PyReadonlyArray1<'py, f64>,
    envelope_wavelength: f64,
    floor_rho: f64,
    floor_amplitude: f64,
    island_kappa_min: f64,
    island_slope: f64,
    island_threshold: f64,
    island_edge: f64,
    noise_kappa_min: f64,
    noise_slope: f64,
    noise_fade: f64,
) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let x = field.as_array();
    let rho = rho.as_array();
    let n_rho = x.ncols();
    let floor_blend = floor_blend.as_ref().map(|a| a.as_array());
    let (ejecta_blend, ejecta_rms, envelope_sigma) = (
        ejecta_blend.as_array(),
        ejecta_rms.as_array(),
        envelope_sigma.as_array(),
    );
    for (name, len) in [
        ("rho", rho.len()),
        ("ejecta_blend", ejecta_blend.len()),
        ("ejecta_rms", ejecta_rms.len()),
        ("envelope_sigma", envelope_sigma.len()),
        ("floor_blend", floor_blend.map_or(n_rho, |a| a.len())),
    ] {
        if len != n_rho {
            return Err(PyValueError::new_err(format!(
                "{name} has {len} values, but the field has {n_rho} radii"
            )));
        }
    }
    let spec = TextureSpec {
        params: TextureParams {
            kmin,
            texture_kmin,
            texture_slope,
            floor_slope,
            ejecta_kappa_min,
            ejecta_slope,
            envelope_wavelength,
            floor_rho,
            floor_amplitude,
            island_kappa_min,
            island_slope,
            island_threshold,
            island_edge,
            noise_kappa_min,
            noise_slope,
            noise_fade,
        },
        floor_blend,
        ejecta_blend,
        ejecta_rms,
        envelope_sigma,
    };
    let out = py.detach(|| finish_texture_impl(x, rho, &spec, seed));
    Ok(PyArray2::from_owned_array(py, out))
}

/// Scalar texture parameters extracted from a Python dictionary.
#[derive(FromPyObject, Clone, Copy, Debug)]
#[pyo3(from_item_all)]
struct PyTextureParams {
    kmin: usize,
    texture_kmin: usize,
    texture_slope: f64,
    floor_slope: f64,
    ejecta_kappa_min: f64,
    ejecta_slope: f64,
    envelope_wavelength: f64,
    floor_rho: f64,
    floor_amplitude: f64,
    island_kappa_min: f64,
    island_slope: f64,
    island_threshold: f64,
    island_edge: f64,
    noise_kappa_min: f64,
    noise_slope: f64,
    noise_fade: f64,
}

impl From<PyTextureParams> for TextureParams {
    fn from(p: PyTextureParams) -> Self {
        Self {
            kmin: p.kmin,
            texture_kmin: p.texture_kmin,
            texture_slope: p.texture_slope,
            floor_slope: p.floor_slope,
            ejecta_kappa_min: p.ejecta_kappa_min,
            ejecta_slope: p.ejecta_slope,
            envelope_wavelength: p.envelope_wavelength,
            floor_rho: p.floor_rho,
            floor_amplitude: p.floor_amplitude,
            island_kappa_min: p.island_kappa_min,
            island_slope: p.island_slope,
            island_threshold: p.island_threshold,
            island_edge: p.island_edge,
            noise_kappa_min: p.noise_kappa_min,
            noise_slope: p.noise_slope,
            noise_fade: p.noise_fade,
        }
    }
}

/// Named job specification extracted from a Python dictionary for [`finish_textures_batch`].
#[derive(FromPyObject)]
#[pyo3(from_item_all)]
pub struct PyTextureFinishJob<'py> {
    field: PyReadonlyArray2<'py, f64>,
    rho: PyReadonlyArray1<'py, f64>,
    seed: u64,
    params: PyTextureParams,
    #[pyo3(default)]
    floor_blend: Option<PyReadonlyArray1<'py, f64>>,
    ejecta_blend: PyReadonlyArray1<'py, f64>,
    ejecta_rms: PyReadonlyArray1<'py, f64>,
    envelope_sigma: PyReadonlyArray1<'py, f64>,
    relief: f64,
}

/// Named job specification extracted from a Python dictionary for [`PyHfieldModel::draw_and_finish_batch`].
#[derive(FromPyObject)]
#[pyo3(from_item_all)]
pub struct PyHfieldDrawJob<'py> {
    morphology_type: String,
    diameter: f64,
    kmax: usize,
    n_theta: usize,
    elements: PyReadonlyArray1<'py, i64>,
    draw_seed: u64,
    rho: PyReadonlyArray1<'py, f64>,
    tex_seed: u64,
    params: PyTextureParams,
    ejecta_blend: PyReadonlyArray1<'py, f64>,
    ejecta_rms: PyReadonlyArray1<'py, f64>,
    envelope_sigma: PyReadonlyArray1<'py, f64>,
    relief: f64,
}

/// Finish the textures of a batch of craters in parallel using Rayon, scaling each finished field by `relief`.
#[pyfunction]
pub fn finish_textures_batch<'py>(
    py: Python<'py>,
    jobs: Vec<PyTextureFinishJob<'py>>,
) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    let owned: Vec<TextureFinishJob> = jobs
        .into_iter()
        .map(|j| TextureFinishJob {
            x: j.field.as_array().to_owned(),
            rho: j.rho.as_array().to_owned(),
            seed: j.seed,
            params: j.params.into(),
            floor_blend: j.floor_blend.as_ref().map(|a| a.as_array().to_owned()),
            ejecta_blend: j.ejecta_blend.as_array().to_owned(),
            ejecta_rms: j.ejecta_rms.as_array().to_owned(),
            envelope_sigma: j.envelope_sigma.as_array().to_owned(),
            relief: j.relief,
        })
        .collect();

    let results = py
        .detach(|| finish_textures_batch_impl(&owned))
        .map_err(crate::convert::to_py_err)?;
    Ok(results
        .into_iter()
        .map(|arr| PyArray2::from_owned_array(py, arr))
        .collect())
}

type HfieldDrawResult<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<f64>>);
type PyDrawnWall<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray3<f64>>,
    Bound<'py, PyArray1<f64>>,
);
type WallHfieldResult<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray2<f64>>,
    Option<PyDrawnWall<'py>>,
    Option<Bound<'py, PyArray1<f64>>>,
    f64,
);

type ScarpOutlinePair<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);
type HfieldFinishedTuple<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<f64>>, f64);

fn drawn_wall_to_py<'py>(py: Python<'py>, w: DrawnWallLevels) -> PyDrawnWall<'py> {
    (
        PyArray1::from_owned_array(py, w.nominal),
        PyArray3::from_owned_array(py, w.levels),
        PyArray1::from_vec(py, vec![w.turbulence, w.wavelength, w.seed as f64]),
    )
}

/// Opaque prepared H-field + wall + scarp + texture job held in Rust memory until Rayon batch execution.
#[pyclass(
    name = "PreparedHfieldJob",
    module = "cratermaker.bindings.realmoon_bindings"
)]
pub struct PyPreparedHfieldJob {
    inner: PreparedHfieldJob,
    scarp_radius: Option<Array1<f64>>,
    scarp_height: Option<Array1<f64>>,
}

/// Preloaded H-field EOF model stored in Rust for parallel batch drawing + texture finishing.
#[pyclass(
    name = "HfieldModel",
    module = "cratermaker.bindings.realmoon_bindings"
)]
pub struct PyHfieldModel {
    pub(crate) inner: HfieldModel,
}

#[pymethods]
impl PyHfieldModel {
    /// Create a new `HfieldModel` from precomputed EOF eigenvectors, wavenumber scales, and node lookup tables.
    #[new]
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        eigenvector: PyReadonlyArray4<'_, f32>,
        scale: PyReadonlyArray3<'_, f64>,
        nearest: PyReadonlyArray1<'_, i64>,
        nodes_by_type: HashMap<String, (Vec<i64>, Vec<f64>)>,
        kmax_rim: usize,
        basin_scale_max_diameter: f64,
        rim_lobe_sigma_ln: f64,
    ) -> PyResult<Self> {
        let nearest_usize = extract_usize_indices(&nearest)?;
        let mut nbt = HashMap::with_capacity(nodes_by_type.len());
        for (k, (idxs, log_d)) in nodes_by_type {
            let u_idxs = extract_usize_slice(&idxs)?;
            nbt.insert(k, (u_idxs, log_d));
        }
        let inner = HfieldModel {
            eigenvector: eigenvector.as_array().to_owned(),
            scale: scale.as_array().to_owned(),
            nearest: nearest_usize,
            nodes_by_type: nbt,
            kmax_rim,
            basin_scale_max_diameter,
            rim_lobe_sigma_ln,
        };
        inner.validate().map_err(crate::convert::to_py_err)?;
        Ok(Self { inner })
    }

    /// Construct an `HfieldModel` directly from raw arrays loaded from `hfield_model.nc`.
    #[staticmethod]
    pub fn from_dataset(
        py: Python<'_>,
        morphology_types: Vec<String>,
        diameters_m: PyReadonlyArray1<'_, f64>,
        k_nodes: PyReadonlyArray1<'_, i64>,
        eigenvalue: PyReadonlyArray3<'_, f64>,
        eigenvector: PyReadonlyArray4<'_, f32>,
        variance: PyReadonlyArray2<'_, f64>,
    ) -> PyResult<Self> {
        let dm = diameters_m.as_array();
        let kn = k_nodes.as_array();
        let ev = eigenvalue.as_array();
        let evec = eigenvector.as_array().to_owned();
        let var = variance.as_array();
        let inner = py
            .detach(|| HfieldModel::from_dataset(&morphology_types, dm, kn, ev, evec, var))
            .map_err(crate::convert::to_py_err)?;
        Ok(Self { inner })
    }

    /// Prepare a single crater's H-field/wall/texture job in Rust, returning `(wall_or_none, prepared_job)`.
    #[pyo3(signature = (crater, morphology_type, diameter, lunar_diameter_scale, pix, hfield_seed, fallback_rng))]
    #[allow(clippy::too_many_arguments)]
    pub fn prepare_crater_job<'py>(
        &self,
        py: Python<'py>,
        crater: PyBasicMoonCrater,
        morphology_type: &str,
        diameter: f64,
        lunar_diameter_scale: f64,
        pix: f64,
        hfield_seed: Option<u64>,
        mut fallback_rng: PyRefMut<'py, PyRng>,
    ) -> PyResult<(Option<PyDrawnWall<'py>>, PyPreparedHfieldJob)> {
        let crater: BasicMoonCrater = crater.into();
        let fallback_inner = &mut fallback_rng.inner;
        let mut prepared = py
            .detach(|| {
                self.inner.prepare_crater_job_seeded(
                    &crater,
                    morphology_type,
                    diameter,
                    lunar_diameter_scale,
                    pix,
                    hfield_seed,
                    fallback_inner,
                )
            })
            .map_err(crate::convert::to_py_err)?;

        let py_wall = match &mut prepared {
            PreparedHfieldJob::Finish { wall, .. } => wall.take().map(|w| drawn_wall_to_py(py, *w)),
            PreparedHfieldJob::Draw { .. } => None,
        };
        Ok((
            py_wall,
            PyPreparedHfieldJob {
                inner: prepared,
                scarp_radius: None,
                scarp_height: None,
            },
        ))
    }

    /// Prepare a crater's complete H-field, stacked wall levels, and multiring scarp outline natively in Rust
    /// for fused [`form_craters_prepared`] execution without allocating any Python NumPy arrays.
    #[pyo3(signature = (crater, morphology_type, diameter, lunar_diameter_scale, pix, hfield_seed, fallback_rng, existing_scarp_radius=None, existing_scarp_height=None))]
    #[allow(clippy::too_many_arguments)]
    pub fn prepare_crater_emplace_job<'py>(
        &self,
        py: Python<'py>,
        crater: PyBasicMoonCrater,
        morphology_type: &str,
        diameter: f64,
        lunar_diameter_scale: f64,
        pix: f64,
        hfield_seed: Option<u64>,
        mut fallback_rng: PyRefMut<'py, PyRng>,
        existing_scarp_radius: Option<PyReadonlyArray1<'py, f64>>,
        existing_scarp_height: Option<PyReadonlyArray1<'py, f64>>,
    ) -> PyResult<PyPreparedHfieldJob> {
        let crater: BasicMoonCrater = crater.into();
        let existing_scarp = existing_scarp_radius
            .zip(existing_scarp_height)
            .map(|(sr, sh)| (sr.as_array().to_owned(), sh.as_array().to_owned()));
        let fallback_inner = &mut fallback_rng.inner;
        let (prepared, scarp_r, scarp_h) = py
            .detach(|| -> cratermaker_core::Result<_> {
                let job = self.inner.prepare_crater_job_seeded(
                    &crater,
                    morphology_type,
                    diameter,
                    lunar_diameter_scale,
                    pix,
                    hfield_seed,
                    fallback_inner,
                )?;
                let (sr, sh) = match existing_scarp {
                    Some(pair) => pair,
                    None => self.inner.draw_scarp_outline_seeded(
                        &crater,
                        crater.has_scarp(),
                        lunar_diameter_scale,
                        hfield_seed,
                        fallback_inner,
                    )?,
                };
                Ok((job, sr, sh))
            })
            .map_err(to_py_err)?;
        Ok(PyPreparedHfieldJob {
            inner: prepared,
            scarp_radius: Some(scarp_r),
            scarp_height: Some(scarp_h),
        })
    }

    /// Execute a batch of prepared crater jobs in parallel across CPU cores via Rayon.
    pub fn execute_prepared_batch<'py>(
        &self,
        py: Python<'py>,
        jobs: Vec<PyRef<'py, PyPreparedHfieldJob>>,
    ) -> PyResult<Vec<HfieldFinishedTuple<'py>>> {
        let refs: Vec<&PreparedHfieldJob> = jobs.iter().map(|j| &j.inner).collect();
        let results = py
            .detach(|| self.inner.execute_prepared_batch(&refs))
            .map_err(crate::convert::to_py_err)?;
        Ok(results
            .into_iter()
            .map(|(rim, field, rho_max)| {
                (
                    PyArray1::from_owned_array(py, rim),
                    PyArray2::from_owned_array(py, field),
                    rho_max,
                )
            })
            .collect())
    }

    /// Draw a multiring basin's `(radius_factor, height_factor)` ring-scarp outline in Rust.
    #[pyo3(signature = (crater, has_scarp, lunar_diameter_scale, hfield_seed, fallback_rng))]
    pub fn draw_scarp_outline<'py>(
        &self,
        py: Python<'py>,
        crater: PyBasicMoonCrater,
        has_scarp: bool,
        lunar_diameter_scale: f64,
        hfield_seed: Option<u64>,
        mut fallback_rng: PyRefMut<'py, PyRng>,
    ) -> PyResult<ScarpOutlinePair<'py>> {
        let crater: BasicMoonCrater = crater.into();
        let fallback_inner = &mut fallback_rng.inner;
        let (rim, height) = py
            .detach(|| {
                self.inner.draw_scarp_outline_seeded(
                    &crater,
                    has_scarp,
                    lunar_diameter_scale,
                    hfield_seed,
                    fallback_inner,
                )
            })
            .map_err(crate::convert::to_py_err)?;
        Ok((
            PyArray1::from_owned_array(py, rim),
            PyArray1::from_owned_array(py, height),
        ))
    }

    /// Draw a single crater's `(rim, X_field)` in Rust with the GIL released.
    #[allow(clippy::too_many_arguments)]
    pub fn draw_hfield<'py>(
        &self,
        py: Python<'py>,
        morphology_type: &str,
        diameter: f64,
        kmax: usize,
        n_theta: usize,
        elements: PyReadonlyArray1<'py, i64>,
        seed: u64,
    ) -> PyResult<HfieldDrawResult<'py>> {
        let elems = extract_usize_indices(&elements)?;
        let (rim, x_field) = py
            .detach(|| {
                self.inner
                    .draw_hfield(morphology_type, diameter, kmax, n_theta, &elems, seed)
            })
            .map_err(crate::convert::to_py_err)?;
        Ok((
            PyArray1::from_owned_array(py, rim),
            PyArray2::from_owned_array(py, x_field),
        ))
    }

    /// Draw a complex/basin crater's `(rim, x_field, wall, floor_blend, lowest_rho)` in Rust with the GIL released.
    #[allow(clippy::too_many_arguments)]
    pub fn draw_wall_hfield<'py>(
        &self,
        py: Python<'py>,
        mut rng: PyRefMut<'py, PyRng>,
        morphology_type: &str,
        lunar_diameter_eq: f64,
        crater: PyBasicMoonCrater,
        kmax: usize,
        n_theta: usize,
        elements: PyReadonlyArray1<'py, i64>,
        draw_seed: u64,
        rho: PyReadonlyArray1<'py, f64>,
    ) -> PyResult<WallHfieldResult<'py>> {
        let crater: BasicMoonCrater = crater.into();
        let elems = extract_usize_indices(&elements)?;
        let rho_view = rho.as_array();
        let rng_inner = &mut rng.inner;
        let (rim, x_field, wall, floor_blend, lowest) = py
            .detach(|| {
                self.inner.draw_wall_hfield(
                    rng_inner,
                    morphology_type,
                    lunar_diameter_eq,
                    &crater,
                    kmax,
                    n_theta,
                    &elems,
                    draw_seed,
                    rho_view,
                )
            })
            .map_err(crate::convert::to_py_err)?;
        let py_wall = wall.map(|w| drawn_wall_to_py(py, w));
        let py_fb = floor_blend.map(|fb| PyArray1::from_owned_array(py, fb));
        Ok((
            PyArray1::from_owned_array(py, rim),
            PyArray2::from_owned_array(py, x_field),
            py_wall,
            py_fb,
            lowest,
        ))
    }

    /// Draw and finish a batch of non-wall craters' `(rim, finished_field)` in parallel across CPU cores.
    pub fn draw_and_finish_batch<'py>(
        &self,
        py: Python<'py>,
        jobs: Vec<PyHfieldDrawJob<'py>>,
    ) -> PyResult<Vec<HfieldDrawResult<'py>>> {
        let mut owned = Vec::with_capacity(jobs.len());
        for j in jobs {
            let elements = extract_usize_indices(&j.elements)?;
            owned.push(HfieldDrawJob {
                morphology_type: j.morphology_type,
                diameter: j.diameter,
                kmax: j.kmax,
                n_theta: j.n_theta,
                elements,
                draw_seed: j.draw_seed,
                rho: j.rho.as_array().to_owned(),
                tex_seed: j.tex_seed,
                params: j.params.into(),
                ejecta_blend: j.ejecta_blend.as_array().to_owned(),
                ejecta_rms: j.ejecta_rms.as_array().to_owned(),
                envelope_sigma: j.envelope_sigma.as_array().to_owned(),
                relief: j.relief,
            });
        }

        let results = py
            .detach(|| self.inner.draw_and_finish_batch(&owned))
            .map_err(crate::convert::to_py_err)?;
        Ok(results
            .into_iter()
            .map(|(rim, field)| {
                (
                    PyArray1::from_owned_array(py, rim),
                    PyArray2::from_owned_array(py, field),
                )
            })
            .collect())
    }
}

fn peak_dict<'py>(py: Python<'py>, p: &RealMoonPeak) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let d = pyo3::types::PyDict::new(py);
    d.set_item("peak_height", p.peak_height)?;
    d.set_item("peak_width", p.peak_width)?;
    d.set_item("peak_ring_radius", p.peak_ring_radius)?;
    d.set_item("peak_center_distance", p.peak_center_distance)?;
    d.set_item("peak_center_bearing", p.peak_center_bearing)?;
    d.set_item("peak_elongation", p.peak_elongation)?;
    d.set_item("peak_elongation_bearing", p.peak_elongation_bearing)?;
    d.set_item("peak_seed", p.peak_seed)?;
    d.set_item("hfield_seed", p.hfield_seed)?;
    Ok(d)
}

/// The central peak or peak ring and the seeds of a new realmoon crater from its basic morphometry, with any of them given
/// (see `cratermaker_core::morphology::morphometry::sample_realmoon_peak_from_scalars`). Returns a dict of the values.
#[pyfunction]
#[pyo3(signature = (
    rng, diameter, morphology_type, rim_height, floor_elevation, peak_width, peak_ring_radius, monte_carlo, *,
    transition_diameter=cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER,
    peak_height=None, peak_center_distance=None, peak_center_bearing=None, peak_elongation=None, peak_elongation_bearing=None,
    peak_seed=None, hfield_seed=None
))]
#[allow(clippy::too_many_arguments)]
pub fn sample_realmoon_peak<'py>(
    py: Python<'py>,
    mut rng: PyRefMut<'py, PyRng>,
    diameter: f64,
    morphology_type: &str,
    rim_height: f64,
    floor_elevation: f64,
    peak_width: f64,
    peak_ring_radius: f64,
    monte_carlo: bool,
    transition_diameter: f64,
    peak_height: Option<f64>,
    peak_center_distance: Option<f64>,
    peak_center_bearing: Option<f64>,
    peak_elongation: Option<f64>,
    peak_elongation_bearing: Option<f64>,
    peak_seed: Option<u64>,
    hfield_seed: Option<u64>,
) -> PyResult<Bound<'py, pyo3::types::PyDict>> {
    let given = RealMoonPeakGiven {
        peak_height,
        peak_center_distance,
        peak_center_bearing,
        peak_elongation,
        peak_elongation_bearing,
        peak_seed,
        hfield_seed,
    };
    let p = sample_realmoon_peak_from_scalars(
        &mut rng.inner,
        diameter,
        transition_diameter,
        morphology_type,
        rim_height,
        floor_elevation,
        peak_width,
        peak_ring_radius,
        monte_carlo,
        &given,
    )
    .map_err(crate::convert::to_py_err)?;
    peak_dict(py, &p)
}

/// Set the columns of the peaks of many new craters in `d` (with the keys of `sample_realmoon_peak`).
pub fn set_peak_columns<'py>(
    py: Python<'py>,
    d: &Bound<'py, pyo3::types::PyDict>,
    peaks: &[RealMoonPeak],
) -> PyResult<()> {
    let column =
        |f: fn(&RealMoonPeak) -> f64| PyArray1::from_vec(py, peaks.iter().map(f).collect());
    d.set_item("peak_height", column(|p| p.peak_height))?;
    d.set_item("peak_width", column(|p| p.peak_width))?;
    d.set_item("peak_ring_radius", column(|p| p.peak_ring_radius))?;
    d.set_item("peak_center_distance", column(|p| p.peak_center_distance))?;
    d.set_item("peak_center_bearing", column(|p| p.peak_center_bearing))?;
    d.set_item("peak_elongation", column(|p| p.peak_elongation))?;
    d.set_item(
        "peak_elongation_bearing",
        column(|p| p.peak_elongation_bearing),
    )?;
    d.set_item(
        "peak_seed",
        PyArray1::from_vec(py, peaks.iter().map(|p| p.peak_seed).collect()),
    )?;
    d.set_item(
        "hfield_seed",
        PyArray1::from_vec(py, peaks.iter().map(|p| p.hfield_seed).collect()),
    )?;
    Ok(())
}
