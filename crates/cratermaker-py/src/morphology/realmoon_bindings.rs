use crate::morphology::form_crater_bindings::{PyCraterRegion, run_form_craters};
use crate::subsurface::PyCompositionStack;
use cratermaker_components::morphology::central_peak::{CentralPeak, PeakModel};
use cratermaker_components::morphology::basicmoon::BasicMoonCrater;
use cratermaker_components::morphology::form_crater::RealMoonModel;
use cratermaker_components::morphology::realmoon::{RealMoonField, WallLevels};
use cratermaker_components::morphology::realmoon_texture::{
    HfieldModel, TextureSpec, finish_texture as finish_texture_impl,
};
use numpy::{PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2, PyReadonlyArray3, PyReadonlyArray4};
use numpy::ndarray::ArrayView1;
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
    crater: BasicMoonCrater,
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
    let empty: [f64; 0] = [];
    let data = RealMoonField {
        rim: rim.as_array(),
        field: field.as_array(),
        rho_max,
        scarp_radius: scarp_radius.as_ref().map_or(ArrayView1::from(&empty[..]), |a| a.as_array()),
        scarp_height: scarp_height.as_ref().map_or(ArrayView1::from(&empty[..]), |a| a.as_array()),
        wall: wall_view(wall_nominal.as_ref(), wall_levels.as_ref(), wall_params.as_ref())?,
    };
    let result = cratermaker_components::morphology::realmoon::realmoon_profile(
        radial_distances.as_array(),
        bearings.as_array(),
        reference_elevations.as_array(),
        &crater,
        &data,
        include_crater,
        include_ejecta,
    )
    .map_err(PyValueError::new_err)?;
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
#[pyo3(signature = (craters, rims, fields, scarp_radii, scarp_heights, wall_nominals, wall_levels, wall_params, rho_max, regions, face_indices, node_indices, ray_seeds, face_elevation, node_elevation, regolith_thickness, conserve_volume, critical_slope=None, regolith_sources=None, composition=None, crater_ages=None, crater_melt_fractions=None, crater_distances_from_local=None, crater_projectile_diameters=None, crater_impact_velocities=None, gravity=None, crater_names=None, ray_rotations=None))]
#[allow(clippy::too_many_arguments)]
pub fn form_craters<'py>(
    py: Python<'py>,
    craters: Vec<BasicMoonCrater>,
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
) -> PyResult<Vec<(f64, Option<f64>)>> {
    let n = craters.len();
    if rims.len() != n || fields.len() != n || scarp_radii.len() != n || scarp_heights.len() != n || wall_nominals.len() != n
        || wall_levels.len() != n || wall_params.len() != n || rho_max.len() != n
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
                    wall: wall_view(Some(&wall_nominals[i]), Some(&wall_levels[i]), Some(&wall_params[i]))?,
                },
            })
        })
        .collect::<PyResult<_>>()?;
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
        .detach(|| cratermaker_components::morphology::central_peak::central_peak(&view, &peak, &model))
        .map_err(PyValueError::new_err)?;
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
        return Err(PyValueError::new_err("wall_params must hold the turbulence amplitude, wavelength and seed"));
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
    let (ejecta_blend, ejecta_rms, envelope_sigma) = (ejecta_blend.as_array(), ejecta_rms.as_array(), envelope_sigma.as_array());
    for (name, len) in [
        ("rho", rho.len()),
        ("ejecta_blend", ejecta_blend.len()),
        ("ejecta_rms", ejecta_rms.len()),
        ("envelope_sigma", envelope_sigma.len()),
        ("floor_blend", floor_blend.map_or(n_rho, |a| a.len())),
    ] {
        if len != n_rho {
            return Err(PyValueError::new_err(format!("{name} has {len} values, but the field has {n_rho} radii")));
        }
    }
    let spec = TextureSpec {
        kmin,
        texture_kmin,
        texture_slope,
        floor_blend,
        floor_slope,
        ejecta_blend,
        ejecta_rms,
        ejecta_kappa_min,
        ejecta_slope,
        envelope_sigma,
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
    };
    let out = py.detach(|| finish_texture_impl(x, rho, &spec, seed));
    Ok(PyArray2::from_owned_array(py, out))
}

/// Finish the textures of a batch of craters in parallel using Rayon, scaling each finished field by `relief`.
#[pyfunction]
pub fn finish_textures_batch<'py>(
    py: Python<'py>,
    jobs: Vec<Bound<'py, pyo3::types::PyTuple>>,
) -> PyResult<Vec<Bound<'py, PyArray2<f64>>>> {
    use rayon::prelude::*;

    struct OwnedJob {
        x: numpy::ndarray::Array2<f64>,
        rho: numpy::ndarray::Array1<f64>,
        seed: u64,
        kmin: usize,
        texture_kmin: usize,
        texture_slope: f64,
        floor_blend: Option<numpy::ndarray::Array1<f64>>,
        floor_slope: f64,
        ejecta_blend: numpy::ndarray::Array1<f64>,
        ejecta_rms: numpy::ndarray::Array1<f64>,
        ejecta_kappa_min: f64,
        ejecta_slope: f64,
        envelope_sigma: numpy::ndarray::Array1<f64>,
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
        relief: f64,
    }

    let mut owned = Vec::with_capacity(jobs.len());
    for j in jobs {
        if j.len() != 24 {
            return Err(PyValueError::new_err(format!("Expected 24-tuple job, got {}", j.len())));
        }
        let x: PyReadonlyArray2<'py, f64> = j.get_item(0)?.extract()?;
        let rho: PyReadonlyArray1<'py, f64> = j.get_item(1)?.extract()?;
        let floor_blend_opt: Option<PyReadonlyArray1<'py, f64>> = j.get_item(6)?.extract()?;
        let ejecta_blend_ro: PyReadonlyArray1<'py, f64> = j.get_item(8)?.extract()?;
        let ejecta_rms_ro: PyReadonlyArray1<'py, f64> = j.get_item(9)?.extract()?;
        let envelope_sigma_ro: PyReadonlyArray1<'py, f64> = j.get_item(12)?.extract()?;

        let x = x.as_array().to_owned();
        let rho = rho.as_array().to_owned();
        let n_rho = x.ncols();
        let floor_blend = floor_blend_opt.as_ref().map(|a| a.as_array().to_owned());
        let ejecta_blend = ejecta_blend_ro.as_array().to_owned();
        let ejecta_rms = ejecta_rms_ro.as_array().to_owned();
        let envelope_sigma = envelope_sigma_ro.as_array().to_owned();
        if rho.len() != n_rho
            || ejecta_blend.len() != n_rho
            || ejecta_rms.len() != n_rho
            || envelope_sigma.len() != n_rho
            || floor_blend.as_ref().is_some_and(|fb| fb.len() != n_rho)
        {
            return Err(PyValueError::new_err("finish_textures_batch array length mismatch"));
        }
        owned.push(OwnedJob {
            x,
            rho,
            seed: j.get_item(2)?.extract()?,
            kmin: j.get_item(3)?.extract()?,
            texture_kmin: j.get_item(4)?.extract()?,
            texture_slope: j.get_item(5)?.extract()?,
            floor_blend,
            floor_slope: j.get_item(7)?.extract()?,
            ejecta_blend,
            ejecta_rms,
            ejecta_kappa_min: j.get_item(10)?.extract()?,
            ejecta_slope: j.get_item(11)?.extract()?,
            envelope_sigma,
            envelope_wavelength: j.get_item(13)?.extract()?,
            floor_rho: j.get_item(14)?.extract()?,
            floor_amplitude: j.get_item(15)?.extract()?,
            island_kappa_min: j.get_item(16)?.extract()?,
            island_slope: j.get_item(17)?.extract()?,
            island_threshold: j.get_item(18)?.extract()?,
            island_edge: j.get_item(19)?.extract()?,
            noise_kappa_min: j.get_item(20)?.extract()?,
            noise_slope: j.get_item(21)?.extract()?,
            noise_fade: j.get_item(22)?.extract()?,
            relief: j.get_item(23)?.extract()?,
        });
    }

    let results: Vec<numpy::ndarray::Array2<f64>> = py.detach(|| {
        owned
            .par_iter()
            .map(|job| {
                let spec = TextureSpec {
                    kmin: job.kmin,
                    texture_kmin: job.texture_kmin,
                    texture_slope: job.texture_slope,
                    floor_blend: job.floor_blend.as_ref().map(|a| a.view()),
                    floor_slope: job.floor_slope,
                    ejecta_blend: job.ejecta_blend.view(),
                    ejecta_rms: job.ejecta_rms.view(),
                    ejecta_kappa_min: job.ejecta_kappa_min,
                    ejecta_slope: job.ejecta_slope,
                    envelope_sigma: job.envelope_sigma.view(),
                    envelope_wavelength: job.envelope_wavelength,
                    floor_rho: job.floor_rho,
                    floor_amplitude: job.floor_amplitude,
                    island_kappa_min: job.island_kappa_min,
                    island_slope: job.island_slope,
                    island_threshold: job.island_threshold,
                    island_edge: job.island_edge,
                    noise_kappa_min: job.noise_kappa_min,
                    noise_slope: job.noise_slope,
                    noise_fade: job.noise_fade,
                };
                let mut out = finish_texture_impl(job.x.view(), job.rho.view(), &spec, job.seed);
                if job.relief != 1.0 {
                    out.mapv_inplace(|v| v * job.relief);
                }
                out
            })
            .collect()
    });

    Ok(results
        .into_iter()
        .map(|arr| PyArray2::from_owned_array(py, arr))
        .collect())
}

/// Preloaded H-field EOF model stored in Rust for parallel batch drawing + texture finishing.
#[pyclass(name = "HfieldModel")]
pub struct PyHfieldModel {
    inner: HfieldModel,
}

#[pymethods]
impl PyHfieldModel {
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
        let nearest_usize: Vec<usize> = nearest
            .as_slice()?
            .iter()
            .map(|&v| usize::try_from(v).map_err(|_| PyValueError::new_err("nearest must be non-negative")))
            .collect::<PyResult<_>>()?;
        let mut nbt = HashMap::with_capacity(nodes_by_type.len());
        for (k, (idxs, log_d)) in nodes_by_type {
            let u_idxs: Vec<usize> = idxs
                .into_iter()
                .map(|v| usize::try_from(v).map_err(|_| PyValueError::new_err("node index must be non-negative")))
                .collect::<PyResult<_>>()?;
            nbt.insert(k, (u_idxs, log_d));
        }
        Ok(Self {
            inner: HfieldModel {
                eigenvector: eigenvector.as_array().to_owned(),
                scale: scale.as_array().to_owned(),
                nearest: nearest_usize,
                nodes_by_type: nbt,
                kmax_rim,
                basin_scale_max_diameter,
                rim_lobe_sigma_ln,
            },
        })
    }

    /// Draw a single crater's `(rim, X_field)` in Rust.
    pub fn draw_hfield<'py>(
        &self,
        py: Python<'py>,
        morphology_type: &str,
        diameter: f64,
        kmax: usize,
        n_theta: usize,
        elements: PyReadonlyArray1<'py, i64>,
        seed: u64,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<f64>>)> {
        let elems: Vec<usize> = elements
            .as_slice()?
            .iter()
            .map(|&v| usize::try_from(v).map_err(|_| PyValueError::new_err("element index must be non-negative")))
            .collect::<PyResult<_>>()?;
        let (rim, x_field) = self
            .inner
            .draw_hfield(morphology_type, diameter, kmax, n_theta, &elems, seed);
        Ok((
            PyArray1::from_owned_array(py, rim),
            PyArray2::from_owned_array(py, x_field),
        ))
    }

    /// Draw and finish a batch of non-wall craters' `(rim, finished_field)` in parallel across CPU cores.
    pub fn draw_and_finish_batch<'py>(
        &self,
        py: Python<'py>,
        jobs: Vec<Bound<'py, pyo3::types::PyTuple>>,
    ) -> PyResult<Vec<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray2<f64>>)>> {
        use rayon::prelude::*;

        struct OwnedDrawJob {
            morphology_type: String,
            diameter: f64,
            kmax: usize,
            n_theta: usize,
            elements: Vec<usize>,
            draw_seed: u64,
            rho: numpy::ndarray::Array1<f64>,
            tex_seed: u64,
            kmin: usize,
            texture_kmin: usize,
            texture_slope: f64,
            floor_slope: f64,
            ejecta_blend: numpy::ndarray::Array1<f64>,
            ejecta_rms: numpy::ndarray::Array1<f64>,
            ejecta_kappa_min: f64,
            ejecta_slope: f64,
            envelope_sigma: numpy::ndarray::Array1<f64>,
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
            relief: f64,
        }

        let mut owned = Vec::with_capacity(jobs.len());
        for j in &jobs {
            if j.len() != 28 {
                return Err(PyValueError::new_err(format!("Expected 28-tuple draw job, got {}", j.len())));
            }
            let elems_ro: PyReadonlyArray1<'py, i64> = j.get_item(4)?.extract()?;
            let elements: Vec<usize> = elems_ro
                .as_slice()?
                .iter()
                .map(|&v| usize::try_from(v).map_err(|_| PyValueError::new_err("element index must be non-negative")))
                .collect::<PyResult<_>>()?;
            let rho_ro: PyReadonlyArray1<'py, f64> = j.get_item(6)?.extract()?;
            let ej_blend_ro: PyReadonlyArray1<'py, f64> = j.get_item(12)?.extract()?;
            let ej_rms_ro: PyReadonlyArray1<'py, f64> = j.get_item(13)?.extract()?;
            let env_sig_ro: PyReadonlyArray1<'py, f64> = j.get_item(16)?.extract()?;

            owned.push(OwnedDrawJob {
                morphology_type: j.get_item(0)?.extract()?,
                diameter: j.get_item(1)?.extract()?,
                kmax: j.get_item(2)?.extract()?,
                n_theta: j.get_item(3)?.extract()?,
                elements,
                draw_seed: j.get_item(5)?.extract()?,
                rho: rho_ro.as_array().to_owned(),
                tex_seed: j.get_item(7)?.extract()?,
                kmin: j.get_item(8)?.extract()?,
                texture_kmin: j.get_item(9)?.extract()?,
                texture_slope: j.get_item(10)?.extract()?,
                floor_slope: j.get_item(11)?.extract()?,
                ejecta_blend: ej_blend_ro.as_array().to_owned(),
                ejecta_rms: ej_rms_ro.as_array().to_owned(),
                ejecta_kappa_min: j.get_item(14)?.extract()?,
                ejecta_slope: j.get_item(15)?.extract()?,
                envelope_sigma: env_sig_ro.as_array().to_owned(),
                envelope_wavelength: j.get_item(17)?.extract()?,
                floor_rho: j.get_item(18)?.extract()?,
                floor_amplitude: j.get_item(19)?.extract()?,
                island_kappa_min: j.get_item(20)?.extract()?,
                island_slope: j.get_item(21)?.extract()?,
                island_threshold: j.get_item(22)?.extract()?,
                island_edge: j.get_item(23)?.extract()?,
                noise_kappa_min: j.get_item(24)?.extract()?,
                noise_slope: j.get_item(25)?.extract()?,
                noise_fade: j.get_item(26)?.extract()?,
                relief: j.get_item(27)?.extract()?,
            });
        }

        let model = &self.inner;
        let results: Vec<(numpy::ndarray::Array1<f64>, numpy::ndarray::Array2<f64>)> = py.detach(|| {
            owned
                .par_iter()
                .map(|job| {
                    let spec = TextureSpec {
                        kmin: job.kmin,
                        texture_kmin: job.texture_kmin,
                        texture_slope: job.texture_slope,
                        floor_blend: None,
                        floor_slope: job.floor_slope,
                        ejecta_blend: job.ejecta_blend.view(),
                        ejecta_rms: job.ejecta_rms.view(),
                        ejecta_kappa_min: job.ejecta_kappa_min,
                        ejecta_slope: job.ejecta_slope,
                        envelope_sigma: job.envelope_sigma.view(),
                        envelope_wavelength: job.envelope_wavelength,
                        floor_rho: job.floor_rho,
                        floor_amplitude: job.floor_amplitude,
                        island_kappa_min: job.island_kappa_min,
                        island_slope: job.island_slope,
                        island_threshold: job.island_threshold,
                        island_edge: job.island_edge,
                        noise_kappa_min: job.noise_kappa_min,
                        noise_slope: job.noise_slope,
                        noise_fade: job.noise_fade,
                    };
                    model.draw_and_finish_one(
                        &job.morphology_type,
                        job.diameter,
                        job.kmax,
                        job.n_theta,
                        &job.elements,
                        job.draw_seed,
                        job.rho.view(),
                        &spec,
                        job.tex_seed,
                        job.relief,
                    )
                })
                .collect()
        });

        Ok(results
            .into_iter()
            .map(|(rim, field)| (PyArray1::from_owned_array(py, rim), PyArray2::from_owned_array(py, field)))
            .collect())
    }
}
