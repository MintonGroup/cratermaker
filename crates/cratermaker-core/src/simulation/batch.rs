//! Unified pure-Rust batch population sampler, lookahead non-overlapping emplacement queue,
//! interleaved per-bin subpixel degradation + Poisson overturning, 1-ring cookie-cutting,
//! and periodic `DepthCountModel` tallying shared by both `Simulation` (`engine.rs`) and Python bindings.

use crate::counting::depthcount::{CountedCrater, CountedType, DepthCountModel};
use crate::counting::sfd::MIN_FACE_FOR_COUNTING;
use crate::counting::storage::{ColData, CraterTable};
use crate::counting::{
    BatchCraterTagInput, FaceOneRingTopology, TallyExecutionCrater,
    apply_selected_batch_cookie_cutting, execute_tally_ragged,
    select_batch_crater_tag_and_interior_faces,
};
use crate::crater::crater_id;
use crate::impact::{DEFAULT_NOMINAL_ANGLE, Given, Impact, ImpactModel, SizeKind};
use crate::montecarlo::random_locations_on_faces;
use crate::morphology::OverlapReservationTracker;
use crate::morphology::basicmoon::{
    BasicMoonCrater, DegradationParams, MorphometryOverrides, MorphometrySettings, RayParams,
    RealMoonPeakGiven, SUBPIXEL_DC_MIN_M, expand_bin_kdiff, resolve_ray_rotation_rad,
    rmax_pair_batch, sample_basicmoon_morphometry, sample_new_craters, sample_realmoon_peak_scaled,
    subpixel_degradation_log_diff_quadrature_with_params,
};
use crate::morphology::form_crater::{
    BasicMoonModel, CraterRegionView, RealMoonModel, RegolithSources, build_crater_event_infos,
    form_craters_batch_cancellable,
};
use crate::morphology::realmoon::{RealMoonField, WallLevels, compute_min_wavelength_rho};
use crate::morphology::realmoon_texture::{HfieldModel, PreparedHfieldJob};
use crate::production::{GeneratorType, ProductionModel};
use crate::quasimc::{ProtectedZone, protected_zone_mask, quasimc_merge_order};
use crate::rng::{SimRng, choice_indices_with_replace, integer as rng_integer};
use crate::scaling::{LUNAR_TRANSITION_DIAMETER, MorphologyType, TransientScaling};
#[cfg(feature = "gdal")]
use crate::simulation::engine::SimCraterRecord;
use crate::subsurface::composition::{
    CompositionStack, CraterEventInfo, DEFAULT_MELT_ENERGY_J_KG, DEFAULT_REGOLITH_THRESHOLD,
    LazyPoissonTracker, PoissonMixingPlan, abramov_melt_fraction,
};
use crate::surface::geodesy::{compute_face_bins, compute_one_bearing};
use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
use crate::surface::kdtree::SphericalKDTree;
use crate::surface::ragged::RaggedFaceData;
use crate::surface::region::{
    ExtractedRegionIndices, extract_region_indices_batch, prepare_regions_with_metrics_batch,
    validate_and_normalize_location_deg,
};
use crate::surface::{
    DiffusionModel, DiffusionTopology, LocalSurfaceView,
    compute_diffusion_step_with_topology_cancellable, compute_one_distance,
    interpolate_node_elevation_from_faces,
};
use crate::{CratermakerError, Result, VSMALL, check_cancelled};
use ndarray::{Array1, ArrayView1};
pub use rustc_hash::FxHashMap;
use std::collections::BTreeMap;
use std::f64::consts::{PI, TAU};
use std::sync::atomic::{AtomicBool, Ordering};

/// Mesh smallest-length multiplier matching Python `_SMALLFAC = 1.0e-5`.
pub const MESH_SMALL_LENGTH_FACTOR: f64 = 1.0e-5;
/// Lookahead window size for batched `rmax_pair_batch` evaluations.
const RMAX_LOOKAHEAD_WINDOW: usize = 256;
/// Lookahead window size for parallel `extract_region_indices_batch` queries.
const REGION_LOOKAHEAD_WINDOW: usize = 32;
/// Minimum crater diameter in face linear widths (`8 * sqrt(face_area)`) eligible for volume-balance retries.
const MIN_VOLUME_RETRY_FACES: f64 = 8.0;
/// Minimum crater diameter in face linear widths (`50 * sqrt(face_area)`) for emitting unformed-crater warnings.
const SKIP_WARNING_FACES: f64 = 50.0;
/// Maximum redraw retries for well-resolved craters that excavate no net volume on rough local terrain.
const MAX_VOLUME_RETRIES: usize = 5;
/// Cadence (in formed batch craters) between intermediate `execute_tally_ragged` sweeps.
pub const DEFAULT_TALLY_CADENCE: usize = 2_000;

/// Precomputed power-of-two face-area bins for spatially adaptive population sampling and subpixel diffusion.
#[derive(Clone, Debug)]
pub struct FaceBinPartition {
    pub bin_indices: Vec<Vec<i64>>,
    pub bin_indices_usize: Vec<Vec<usize>>,
    pub bin_areas: Vec<f64>,
    pub bin_min_areas: Vec<f64>,
    pub bin_max_areas: Vec<f64>,
    pub bin_min_sizes: Vec<f64>,
    pub bin_max_sizes: Vec<f64>,
    pub min_face_area_m2: f64,
    pub smallest_length_m: f64,
}

impl FaceBinPartition {
    /// Partition `face_area_m2` into factor-of-two area bins matching `Surface._compute_face_bins`.
    pub fn from_face_area(face_area_m2: &[f64]) -> Self {
        let (bin_indices, bin_areas, argmin, argmax) = compute_face_bins(face_area_m2);
        let bin_indices_usize: Vec<Vec<usize>> = bin_indices
            .iter()
            .map(|b| b.iter().map(|&idx| idx as usize).collect())
            .collect();
        let bin_min_areas: Vec<f64> = argmin.iter().map(|&idx| face_area_m2[idx]).collect();
        let bin_max_areas: Vec<f64> = argmax.iter().map(|&idx| face_area_m2[idx]).collect();
        let bin_min_sizes: Vec<f64> = bin_min_areas.iter().map(|&a| a.max(0.0).sqrt()).collect();
        let bin_max_sizes: Vec<f64> = bin_max_areas.iter().map(|&a| a.max(0.0).sqrt()).collect();
        let min_face_area_m2 = face_area_m2
            .iter()
            .copied()
            .filter(|a| a.is_finite() && *a > 0.0)
            .fold(f64::INFINITY, f64::min);
        let min_face_area_m2 = if min_face_area_m2.is_finite() {
            min_face_area_m2
        } else {
            f64::MIN_POSITIVE
        };
        let smallest_length_m = min_face_area_m2.sqrt() * MESH_SMALL_LENGTH_FACTOR;
        Self {
            bin_indices,
            bin_indices_usize,
            bin_areas,
            bin_min_areas,
            bin_max_areas,
            bin_min_sizes,
            bin_max_sizes,
            min_face_area_m2,
            smallest_length_m,
        }
    }
}

/// Nominal [`TransientScaling`] matching `MonteCarloScaling.nominal_final_to_projectile`.
#[inline]
pub fn nominal_transient_scaling(impact_model: &ImpactModel) -> TransientScaling {
    let angle_deg = if impact_model.monte_carlo {
        DEFAULT_NOMINAL_ANGLE
    } else {
        impact_model.nominal_angle
    };
    TransientScaling {
        k1: impact_model.k1,
        mu: impact_model.mu,
        ybar: impact_model.ybar,
        target_density: impact_model.target_density,
        projectile_density: impact_model.projectile_density,
        gravity: impact_model.gravity,
        vertical_velocity: impact_model.mean_velocity * angle_deg.to_radians().sin(),
    }
}

/// Deterministic 64-bit `crater_id` from normalized `(lon_deg, lat_deg)`, `time_ma`, and `impact`.
#[inline]
pub fn compute_sampled_crater_id(
    time_ma: Option<f64>,
    lon_deg: f64,
    lat_deg: f64,
    impact: &Impact,
) -> u64 {
    let semi = 0.5 * impact.diameter;
    crater_id(&[
        time_ma,
        Some(semi),
        Some(impact.angle),
        Some(lon_deg),
        Some(lat_deg),
        Some(impact.direction),
        Some(impact.transient_diameter),
        Some(impact.projectile_diameter),
        Some(impact.velocity),
        Some(impact.projectile_mass),
        Some(semi),
    ])
}

/// Complete specification of a crater queued for emplacement in [`execute_crater_queue_batch`].
#[derive(Clone, Debug)]
pub struct QueuedCraterSpec {
    pub id: u64,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub time_ma: Option<f64>,
    pub impact: Impact,
    pub crater: BasicMoonCrater,
    pub hfield_seed: Option<u64>,
    pub ray_seed: Option<u64>,
    pub ray_rotation_deg: Option<f64>,
    pub ray_target_lonlat: Option<(f64, f64)>,
    pub name: Option<String>,
    pub production_time: Option<(f64, Option<f64>)>,
    pub production_nd: Option<(f64, f64, Option<f64>)>,
    pub production_sequence: Option<i64>,
}

impl QueuedCraterSpec {
    /// Construct a [`QueuedCraterSpec`] from a sampled `(lon_deg, lat_deg)`, `time_ma`, and [`crate::morphology::basicmoon::NewCrater`].
    pub fn from_sampled(
        lon_deg: f64,
        lat_deg: f64,
        time_ma: Option<f64>,
        nc: &crate::morphology::basicmoon::NewCrater,
    ) -> Result<Self> {
        let (lon_norm, lat_norm) = validate_and_normalize_location_deg(lon_deg, lat_deg)?;
        let mtype_str = nc.impact.morphology_type.as_str();
        let mut bm = nc.morphometry.crater(nc.impact.diameter, mtype_str);
        bm.transient_radius = Some(0.5 * nc.impact.transient_diameter);
        let hfield_seed = if let Some(ref pk) = nc.peak {
            bm.peak_height = pk.peak_height;
            bm.peak_center_distance = pk.peak_center_distance;
            bm.peak_center_bearing = pk.peak_center_bearing;
            bm.peak_elongation = pk.peak_elongation;
            bm.peak_elongation_bearing = pk.peak_elongation_bearing;
            bm.peak_seed = pk.peak_seed;
            Some(pk.hfield_seed)
        } else {
            None
        };
        let id = compute_sampled_crater_id(time_ma, lon_norm, lat_norm, &nc.impact);
        Ok(Self {
            id,
            lon_deg: lon_norm,
            lat_deg: lat_norm,
            time_ma,
            impact: nc.impact,
            crater: bm,
            hfield_seed,
            ray_seed: None,
            ray_rotation_deg: None,
            ray_target_lonlat: None,
            name: None,
            production_time: None,
            production_nd: None,
            production_sequence: None,
        })
    }
}

/// Compact native record of a crater successfully formed on the mesh during [`execute_crater_queue_batch`].
#[derive(Clone, Debug)]
pub struct BatchEmplacedCrater {
    pub spec: QueuedCraterSpec,
    pub center_face: usize,
    pub ejecta_rmax: f64,
    pub excavated_volume: f64,
    pub conservation_factor: f64,
    pub measured_radius: Option<f64>,
    pub measured_rim_height: Option<f64>,
    pub measured_floor_elevation: Option<f64>,
    pub degradation_state: Option<f64>,
}

#[cfg(feature = "gdal")]
impl BatchEmplacedCrater {
    /// Convert into a [`SimCraterRecord`] for the pure-Rust `Simulation` engine.
    pub fn to_sim_crater_record(&self) -> SimCraterRecord {
        let s = &self.spec;
        let semi = 0.5 * s.impact.diameter;
        let initial_depth = (s.crater.rim_height - s.crater.floor_elevation).max(0.0);
        SimCraterRecord {
            id: s.id,
            longitude: s.lon_deg,
            latitude: s.lat_deg,
            diameter: s.impact.diameter,
            semimajor_axis: semi,
            semiminor_axis: semi,
            orientation: s.impact.direction,
            measured_longitude: Some(s.lon_deg),
            measured_latitude: Some(s.lat_deg),
            measured_diameter: Some(s.impact.diameter),
            measured_semimajor_axis: Some(semi),
            measured_semiminor_axis: Some(semi),
            measured_orientation: Some(s.impact.direction.rem_euclid(360.0)),
            depth: Some(initial_depth),
            morphology_type: s.impact.morphology_type.as_str().to_string(),
            degradation_state: Some(0.0),
            time: s.time_ma,
            initial_morphometry: Some(s.crater),
        }
    }
}

/// Convert a slice of [`BatchEmplacedCrater`]s directly into a sorted [`CraterTable`] matching
/// `CountingStore::save_craters_interval` with zero Python object allocations.
pub fn emplaced_to_crater_table(emplaced: &[BatchEmplacedCrater]) -> CraterTable {
    let n = emplaced.len();
    if n == 0 {
        return CraterTable::default();
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| emplaced[i].spec.id);

    let mut ids = Vec::with_capacity(n);
    let mut semimajor = Vec::with_capacity(n);
    let mut semiminor = Vec::with_capacity(n);
    let mut orientation = Vec::with_capacity(n);
    let mut trans_diam = Vec::with_capacity(n);
    let mut proj_diam = Vec::with_capacity(n);
    let mut proj_vel = Vec::with_capacity(n);
    let mut proj_angle = Vec::with_capacity(n);
    let mut proj_mass = Vec::with_capacity(n);
    let mut lon = Vec::with_capacity(n);
    let mut lat = Vec::with_capacity(n);
    let mut morph_type = Vec::with_capacity(n);
    let mut time = Vec::with_capacity(n);
    let mut radius = Vec::with_capacity(n);
    let mut diameter = Vec::with_capacity(n);
    let mut trans_rad = Vec::with_capacity(n);
    let mut proj_rad = Vec::with_capacity(n);
    let mut proj_dens = Vec::with_capacity(n);
    let mut proj_vvel = Vec::with_capacity(n);
    let mut proj_dir = Vec::with_capacity(n);

    let mut rim_height = Vec::with_capacity(n);
    let mut floor_elev = Vec::with_capacity(n);
    let mut floor_rad = Vec::with_capacity(n);
    let mut wall_curv = Vec::with_capacity(n);
    let mut floor_blend = Vec::with_capacity(n);
    let mut rim_width = Vec::with_capacity(n);
    let mut ejprofile = Vec::with_capacity(n);
    let mut peak_height = Vec::with_capacity(n);
    let mut peak_width = Vec::with_capacity(n);
    let mut peak_ring_rad = Vec::with_capacity(n);
    let mut peak_cdist = Vec::with_capacity(n);
    let mut peak_cbear = Vec::with_capacity(n);
    let mut peak_elong = Vec::with_capacity(n);
    let mut peak_ebear = Vec::with_capacity(n);
    let mut peak_seed: Vec<Option<i64>> = Vec::with_capacity(n);
    let mut peak_seed_u64: Option<Vec<Option<u64>>> = None;
    let mut floor_tilt = Vec::with_capacity(n);
    let mut floor_tbear = Vec::with_capacity(n);
    let mut scarp_rad = Vec::with_capacity(n);
    let mut scarp_height = Vec::with_capacity(n);
    let mut scarp_width = Vec::with_capacity(n);
    let mut frac_ejrim = Vec::with_capacity(n);

    let mut m_orient = Vec::with_capacity(n);
    let mut m_lon = Vec::with_capacity(n);
    let mut m_lat = Vec::with_capacity(n);
    let mut m_diam = Vec::with_capacity(n);

    let mut any_m_rim = false;
    let mut any_m_floor = false;
    let mut any_deg_state = false;
    let mut any_time = false;
    let mut any_ray_rot = false;
    let mut any_hfield_seed = false;
    let mut any_ray_seed = false;
    let mut any_name = false;
    let mut any_prod_time = false;
    let mut any_prod_t_sd = false;
    let mut any_prod_d = false;
    let mut any_prod_n = false;
    let mut any_prod_n_sd = false;
    let mut any_prod_seq = false;

    for &idx in &order {
        let e = &emplaced[idx];
        let s = &e.spec;
        let imp = &s.impact;
        let bm = &s.crater;
        let r = 0.5 * imp.diameter;
        let pr = 0.5 * imp.projectile_diameter;
        let pdens = if pr > 0.0 {
            Some((3.0 * imp.projectile_mass) / (4.0 * PI * pr * pr * pr))
        } else {
            None
        };
        let pvvel = imp.velocity * imp.angle.to_radians().sin();

        ids.push(s.id);
        semimajor.push(Some(r));
        semiminor.push(Some(r));
        orientation.push(Some(imp.direction));
        trans_diam.push(Some(imp.transient_diameter));
        proj_diam.push(Some(imp.projectile_diameter));
        proj_vel.push(Some(imp.velocity));
        proj_angle.push(Some(imp.angle));
        proj_mass.push(Some(imp.projectile_mass));
        lon.push(Some(s.lon_deg));
        lat.push(Some(s.lat_deg));
        morph_type.push(Some(imp.morphology_type.as_str().to_string()));
        if s.time_ma.is_some() {
            any_time = true;
        }
        time.push(s.time_ma);
        radius.push(Some(r));
        diameter.push(Some(imp.diameter));
        trans_rad.push(Some(0.5 * imp.transient_diameter));
        proj_rad.push(Some(pr));
        proj_dens.push(pdens);
        proj_vvel.push(Some(pvvel));
        proj_dir.push(Some(imp.direction));

        rim_height.push(Some(bm.rim_height));
        floor_elev.push(Some(bm.floor_elevation));
        floor_rad.push(Some(bm.floor_radius));
        wall_curv.push(Some(bm.wall_curvature));
        floor_blend.push(Some(bm.floor_blend));
        rim_width.push(Some(bm.rim_width));
        ejprofile.push(Some(bm.ejprofile));
        peak_height.push(Some(bm.peak_height));
        peak_width.push(Some(bm.peak_width));
        peak_ring_rad.push(Some(bm.peak_ring_radius));
        peak_cdist.push(Some(bm.peak_center_distance));
        peak_cbear.push(Some(bm.peak_center_bearing));
        peak_elong.push(Some(bm.peak_elongation));
        peak_ebear.push(Some(bm.peak_elongation_bearing));
        if let Some(ref mut uvec) = peak_seed_u64 {
            uvec.push(Some(bm.peak_seed));
        } else if let Ok(iv) = i64::try_from(bm.peak_seed) {
            peak_seed.push(Some(iv));
        } else {
            let mut uvec: Vec<Option<u64>> =
                peak_seed.iter().map(|x| x.map(|k| k as u64)).collect();
            uvec.push(Some(bm.peak_seed));
            peak_seed_u64 = Some(uvec);
        }
        floor_tilt.push(Some(bm.floor_tilt));
        floor_tbear.push(Some(bm.floor_tilt_bearing));
        scarp_rad.push(Some(bm.scarp_radius));
        scarp_height.push(Some(bm.scarp_height));
        scarp_width.push(Some(bm.scarp_width));
        frac_ejrim.push(Some(bm.frac_ejrim));

        m_orient.push(Some(imp.direction.rem_euclid(360.0)));
        m_lon.push(Some(s.lon_deg));
        m_lat.push(Some(s.lat_deg));
        m_diam.push(Some(e.measured_radius.map_or(imp.diameter, |mr| 2.0 * mr)));
        any_m_rim |= e.measured_rim_height.is_some();
        any_m_floor |= e.measured_floor_elevation.is_some();
        any_deg_state |= e.degradation_state.is_some();

        any_ray_rot |= s.ray_rotation_deg.is_some();
        any_hfield_seed |= s.hfield_seed.is_some();
        any_ray_seed |= s.ray_seed.is_some();
        any_name |= s.name.as_ref().is_some_and(|nm| !nm.is_empty());
        if let Some((_, tsd)) = s.production_time {
            any_prod_time = true;
            any_prod_t_sd |= tsd.is_some();
        }
        if let Some((_, _, nsd)) = s.production_nd {
            any_prod_d = true;
            any_prod_n = true;
            any_prod_n_sd |= nsd.is_some();
        }
        any_prod_seq |= s.production_sequence.is_some();
    }

    let mut columns = BTreeMap::new();
    columns.insert("semimajor_axis".into(), ColData::F64(semimajor));
    columns.insert("semiminor_axis".into(), ColData::F64(semiminor));
    columns.insert("orientation".into(), ColData::F64(orientation));
    columns.insert("transient_diameter".into(), ColData::F64(trans_diam));
    columns.insert("projectile_diameter".into(), ColData::F64(proj_diam));
    columns.insert("projectile_velocity".into(), ColData::F64(proj_vel));
    columns.insert("projectile_angle".into(), ColData::F64(proj_angle));
    columns.insert("projectile_mass".into(), ColData::F64(proj_mass));
    columns.insert("longitude".into(), ColData::F64(lon));
    columns.insert("latitude".into(), ColData::F64(lat));
    columns.insert("morphology_type".into(), ColData::Str(morph_type));
    if any_time {
        columns.insert("time".into(), ColData::F64(time));
    }
    if any_ray_rot {
        columns.insert(
            "ray_rotation".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.ray_rotation_deg)
                    .collect(),
            ),
        );
    }
    columns.insert("radius".into(), ColData::F64(radius));
    columns.insert("diameter".into(), ColData::F64(diameter));
    columns.insert("transient_radius".into(), ColData::F64(trans_rad));
    columns.insert("projectile_radius".into(), ColData::F64(proj_rad));
    if proj_dens.iter().any(Option::is_some) {
        columns.insert("projectile_density".into(), ColData::F64(proj_dens));
    }
    columns.insert(
        "projectile_vertical_velocity".into(),
        ColData::F64(proj_vvel),
    );
    columns.insert("projectile_direction".into(), ColData::F64(proj_dir));

    columns.insert("rim_height".into(), ColData::F64(rim_height));
    columns.insert("floor_elevation".into(), ColData::F64(floor_elev));
    columns.insert("floor_radius".into(), ColData::F64(floor_rad));
    columns.insert("wall_curvature".into(), ColData::F64(wall_curv));
    columns.insert("floor_blend".into(), ColData::F64(floor_blend));
    columns.insert("rim_width".into(), ColData::F64(rim_width));
    columns.insert("ejprofile".into(), ColData::F64(ejprofile));
    columns.insert("peak_height".into(), ColData::F64(peak_height));
    columns.insert("peak_width".into(), ColData::F64(peak_width));
    columns.insert("peak_ring_radius".into(), ColData::F64(peak_ring_rad));
    columns.insert("peak_center_distance".into(), ColData::F64(peak_cdist));
    columns.insert("peak_center_bearing".into(), ColData::F64(peak_cbear));
    columns.insert("peak_elongation".into(), ColData::F64(peak_elong));
    columns.insert("peak_elongation_bearing".into(), ColData::F64(peak_ebear));
    if let Some(uvec) = peak_seed_u64 {
        columns.insert("peak_seed".into(), ColData::U64(uvec));
    } else {
        columns.insert("peak_seed".into(), ColData::I64(peak_seed));
    }
    columns.insert("floor_tilt".into(), ColData::F64(floor_tilt));
    columns.insert("floor_tilt_bearing".into(), ColData::F64(floor_tbear));
    if any_hfield_seed {
        let mut i64_ok = true;
        for &i in &order {
            if let Some(hs) = emplaced[i].spec.hfield_seed
                && i64::try_from(hs).is_err()
            {
                i64_ok = false;
                break;
            }
        }
        if i64_ok {
            columns.insert(
                "hfield_seed".into(),
                ColData::I64(
                    order
                        .iter()
                        .map(|&i| emplaced[i].spec.hfield_seed.map(|v| v as i64))
                        .collect(),
                ),
            );
        } else {
            columns.insert(
                "hfield_seed".into(),
                ColData::U64(
                    order
                        .iter()
                        .map(|&i| emplaced[i].spec.hfield_seed)
                        .collect(),
                ),
            );
        }
    }
    if any_ray_seed {
        columns.insert(
            "ray_seed".into(),
            ColData::I64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.ray_seed.map(|v| v as i64))
                    .collect(),
            ),
        );
    }
    columns.insert("scarp_radius".into(), ColData::F64(scarp_rad));
    columns.insert("scarp_height".into(), ColData::F64(scarp_height));
    columns.insert("scarp_width".into(), ColData::F64(scarp_width));

    columns.insert("measured_orientation".into(), ColData::F64(m_orient));
    columns.insert("measured_longitude".into(), ColData::F64(m_lon));
    columns.insert("measured_latitude".into(), ColData::F64(m_lat));
    if any_m_rim {
        columns.insert(
            "measured_rim_height".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].measured_rim_height)
                    .collect(),
            ),
        );
    }
    if any_m_floor {
        columns.insert(
            "measured_floor_elevation".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].measured_floor_elevation)
                    .collect(),
            ),
        );
    }
    if any_deg_state {
        columns.insert(
            "degradation_state".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].degradation_state)
                    .collect(),
            ),
        );
    }
    columns.insert("measured_diameter".into(), ColData::F64(m_diam));
    if any_prod_time {
        columns.insert(
            "production_time".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.production_time.map(|p| p.0))
                    .collect(),
            ),
        );
    }
    if any_prod_t_sd {
        columns.insert(
            "production_time_stdev".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.production_time.and_then(|p| p.1))
                    .collect(),
            ),
        );
    }
    if any_prod_d {
        columns.insert(
            "production_D".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.production_nd.map(|p| p.0))
                    .collect(),
            ),
        );
    }
    if any_prod_n {
        columns.insert(
            "production_N".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.production_nd.map(|p| p.1))
                    .collect(),
            ),
        );
    }
    if any_prod_n_sd {
        columns.insert(
            "production_N_stdev".into(),
            ColData::F64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.production_nd.and_then(|p| p.2))
                    .collect(),
            ),
        );
    }
    if any_name {
        columns.insert(
            "name".into(),
            ColData::Str(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.name.clone().filter(|s| !s.is_empty()))
                    .collect(),
            ),
        );
    }
    if any_prod_seq {
        columns.insert(
            "production_sequence".into(),
            ColData::I64(
                order
                    .iter()
                    .map(|&i| emplaced[i].spec.production_sequence)
                    .collect(),
            ),
        );
    }
    columns.insert("frac_ejrim".into(), ColData::F64(frac_ejrim));

    CraterTable { ids, columns }
}

/// Sample stochastic + QuasiMC crater population across mesh face-area bins for `[time_start_ma, time_end_ma]`.
#[allow(clippy::too_many_arguments)]
pub fn sample_interval_population_binned(
    rng: &mut SimRng,
    grid: &SurfaceGrid,
    bins: &FaceBinPartition,
    face_area_m2: &[f64],
    body_radius_m: f64,
    prod_model: &ProductionModel,
    impact_model: &ImpactModel,
    morph_settings: &MorphometrySettings,
    realmoon: bool,
    time_start_ma: f64,
    time_end_ma: f64,
    smallest_crater_m: f64,
    largest_crater_m: f64,
    smallest_projectile_m: Option<f64>,
    largest_projectile_m: Option<f64>,
    min_crater_d: f64,
    max_crater_d: f64,
    protected_zones: &[ProtectedZone],
    quasimc_craters: &[QueuedCraterSpec],
    has_quasimc: bool,
    max_craters: Option<usize>,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<QueuedCraterSpec>> {
    let from_projectile = prod_model.generator_kind() == GeneratorType::Projectile;
    let size_kind = if from_projectile {
        SizeKind::Projectile
    } else {
        SizeKind::Final
    };

    let (diam_min, diam_max) = if from_projectile {
        let p_min = match smallest_projectile_m {
            Some(v) => v,
            None => impact_model.diameter_limit(
                true,
                Some(smallest_crater_m),
                None,
                min_crater_d,
                max_crater_d,
            )?,
        };
        let p_max = match largest_projectile_m {
            Some(v) => v,
            None => impact_model.diameter_limit(
                false,
                Some(largest_crater_m),
                None,
                min_crater_d,
                max_crater_d,
            )?,
        };
        (p_min, p_max)
    } else {
        (smallest_crater_m, largest_crater_m)
    };

    let node_x = grid.node_x.as_slice().unwrap_or(&[]);
    let node_y = grid.node_y.as_slice().unwrap_or(&[]);
    let node_z = grid.node_z.as_slice().unwrap_or(&[]);

    let mut impact_diameters: Vec<f64> = Vec::new();
    let mut impact_times: Vec<f64> = Vec::new();
    let mut impact_lons: Vec<f64> = Vec::new();
    let mut impact_lats: Vec<f64> = Vec::new();

    for (b_idx, bin_faces) in bins.bin_indices_usize.iter().enumerate() {
        check_cancelled(cancel)?;
        let total_bin_area = bins.bin_areas[b_idx];
        if total_bin_area <= 0.0 || bin_faces.is_empty() {
            continue;
        }
        let bin_smallest_crater = bins.bin_min_sizes[b_idx];
        let bin_diam_min = if from_projectile {
            impact_model
                .diameter_limit(
                    true,
                    Some(bin_smallest_crater),
                    None,
                    min_crater_d,
                    max_crater_d,
                )?
                .max(diam_min)
        } else {
            bin_smallest_crater.max(diam_min)
        };
        if bin_diam_min >= diam_max {
            continue;
        }

        let (d_vec, t_vec) = prod_model.sample(
            rng,
            time_start_ma,
            time_end_ma,
            (bin_diam_min, diam_max),
            total_bin_area,
        )?;
        if d_vec.is_empty() {
            continue;
        }

        let inv_area = 1.0 / total_bin_area;
        let p: Vec<f64> = bin_faces
            .iter()
            .map(|&f| face_area_m2[f] * inv_area)
            .collect();
        let chosen_rel =
            choice_indices_with_replace(rng, bin_faces.len(), d_vec.len(), true, Some(&p))?;
        let sampled_faces: Vec<usize> = chosen_rel
            .into_iter()
            .map(|rel| bin_faces[rel as usize])
            .collect();
        let (lons, lats) = random_locations_on_faces(
            rng,
            grid.face_node_connectivity.view(),
            node_x,
            node_y,
            node_z,
            &sampled_faces,
        )?;

        impact_diameters.extend_from_slice(&d_vec);
        impact_times.extend_from_slice(&t_vec);
        impact_lons.extend_from_slice(&lons);
        impact_lats.extend_from_slice(&lats);
    }

    if let Some(cap) = max_craters
        && impact_diameters.len() > cap
    {
        impact_diameters.truncate(cap);
        impact_times.truncate(cap);
        impact_lons.truncate(cap);
        impact_lats.truncate(cap);
    }

    let mut rng_craters: Vec<QueuedCraterSpec> = Vec::new();
    if !impact_diameters.is_empty() {
        if !protected_zones.is_empty() && !from_projectile {
            let blocked = protected_zone_mask(
                &impact_diameters,
                &impact_lons,
                &impact_lats,
                Some(&impact_times),
                protected_zones,
                body_radius_m,
            )?;
            let mut w = 0usize;
            for r in 0..impact_diameters.len() {
                if !blocked[r] {
                    impact_diameters[w] = impact_diameters[r];
                    impact_times[w] = impact_times[r];
                    impact_lons[w] = impact_lons[r];
                    impact_lats[w] = impact_lats[r];
                    w += 1;
                }
            }
            impact_diameters.truncate(w);
            impact_times.truncate(w);
            impact_lons.truncate(w);
            impact_lats.truncate(w);
        }

        if !impact_diameters.is_empty() {
            rng_craters.reserve(impact_diameters.len());
            const SAMPLE_CHUNK: usize = 4096;
            for (chunk_idx, d_chunk) in impact_diameters.chunks(SAMPLE_CHUNK).enumerate() {
                check_cancelled(cancel)?;
                let base = chunk_idx * SAMPLE_CHUNK;
                let sampled = sample_new_craters(
                    rng,
                    impact_model,
                    size_kind,
                    d_chunk,
                    morph_settings,
                    realmoon,
                )?;
                for (i, nc) in sampled.iter().enumerate() {
                    let k = base + i;
                    rng_craters.push(QueuedCraterSpec::from_sampled(
                        impact_lons[k],
                        impact_lats[k],
                        Some(impact_times[k]),
                        nc,
                    )?);
                }
            }

            if !protected_zones.is_empty() && from_projectile && !rng_craters.is_empty() {
                let diams: Vec<f64> = rng_craters.iter().map(|c| c.impact.diameter).collect();
                let lons: Vec<f64> = rng_craters.iter().map(|c| c.lon_deg).collect();
                let lats: Vec<f64> = rng_craters.iter().map(|c| c.lat_deg).collect();
                let times: Vec<f64> = rng_craters
                    .iter()
                    .map(|c| c.time_ma.unwrap_or(0.0))
                    .collect();
                let blocked = protected_zone_mask(
                    &diams,
                    &lons,
                    &lats,
                    Some(&times),
                    protected_zones,
                    body_radius_m,
                )?;
                let mut idx = 0usize;
                rng_craters.retain(|_| {
                    let keep = !blocked[idx];
                    idx += 1;
                    keep
                });
            }
        }
    }

    check_cancelled(cancel)?;
    rng_craters.sort_by(|a, b| {
        b.time_ma
            .unwrap_or(0.0)
            .total_cmp(&a.time_ma.unwrap_or(0.0))
    });

    if !has_quasimc {
        return Ok(rng_craters);
    }

    let qmc_active: Vec<&QueuedCraterSpec> = quasimc_craters
        .iter()
        .filter(|c| {
            c.time_ma
                .is_some_and(|t| t <= time_start_ma && t > time_end_ma)
        })
        .collect();
    if rng_craters.is_empty() && qmc_active.is_empty() {
        return Ok(Vec::new());
    }

    let in_zone = if !protected_zones.is_empty() && !qmc_active.is_empty() {
        let qd: Vec<f64> = qmc_active.iter().map(|c| c.impact.diameter).collect();
        let qlon: Vec<f64> = qmc_active.iter().map(|c| c.lon_deg).collect();
        let qlat: Vec<f64> = qmc_active.iter().map(|c| c.lat_deg).collect();
        let qt: Vec<f64> = qmc_active
            .iter()
            .map(|c| c.time_ma.unwrap_or(0.0))
            .collect();
        protected_zone_mask(&qd, &qlon, &qlat, Some(&qt), protected_zones, body_radius_m)?
    } else {
        vec![false; qmc_active.len()]
    };

    let rng_d: Vec<f64> = rng_craters.iter().map(|c| c.impact.diameter).collect();
    let rng_t: Vec<f64> = rng_craters
        .iter()
        .map(|c| c.time_ma.unwrap_or(0.0))
        .collect();
    let qmc_d: Vec<f64> = qmc_active.iter().map(|c| c.impact.diameter).collect();
    let qmc_t: Vec<f64> = qmc_active
        .iter()
        .map(|c| c.time_ma.unwrap_or(0.0))
        .collect();

    let order = quasimc_merge_order(&rng_d, &rng_t, &qmc_d, &qmc_t, &in_zone)?;
    let mut merged = Vec::with_capacity(order.len());
    for (is_qmc, idx) in order {
        if is_qmc {
            merged.push(qmc_active[idx].clone());
        } else {
            merged.push(rng_craters[idx].clone());
        }
    }
    Ok(merged)
}

/// Precomputed per-bin subpixel degradation rates and optional lazy Poisson overturning state.
pub struct SubpixelDegradationRunner<'a> {
    pub base_rates: Vec<f64>,
    pub kdiff_bins: Vec<f64>,
    pub lazy_poisson: Option<LazyPoissonTracker<'a>>,
    pub applied_any: bool,
    /// The model of the subpixel degradation diffusion.
    pub diffusion_model: DiffusionModel,
}

impl<'a> SubpixelDegradationRunner<'a> {
    /// Precompute Minton et al. (2019) Eq. 34 central log-difference per-bin 1-My degradation rates
    /// and 1-My lazy Poisson overturning rate vectors.
    pub fn new(
        bins: &FaceBinPartition,
        prod_model: &ProductionModel,
        impact_model: &ImpactModel,
        deg_params: &DegradationParams,
        poisson_plan: Option<&'a PoissonMixingPlan>,
        initial_kdiff_bins: Option<Vec<f64>>,
        diffusion_model: DiffusionModel,
    ) -> Result<Self> {
        let n_bins = bins.bin_indices.len();
        let from_projectile = prod_model.generator_kind() == GeneratorType::Projectile;
        let nom_ts = nominal_transient_scaling(impact_model);

        let mut base_rates = vec![0.0_f64; n_bins];
        for (b, &dc_max) in bins.bin_max_sizes.iter().enumerate() {
            let (d_lo, d_hi, wt_diff) = subpixel_degradation_log_diff_quadrature_with_params(
                SUBPIXEL_DC_MIN_M,
                dc_max,
                deg_params,
            );
            if d_lo.is_empty() {
                continue;
            }
            let (eval_lo, eval_hi) = if from_projectile {
                (
                    impact_model
                        .final_scaling
                        .nominal_final_to_projectile(d_lo.as_slice().unwrap_or(&[]), &nom_ts)?,
                    impact_model
                        .final_scaling
                        .nominal_final_to_projectile(d_hi.as_slice().unwrap_or(&[]), &nom_ts)?,
                )
            } else {
                (d_lo.to_vec(), d_hi.to_vec())
            };
            let mut rate = 0.0_f64;
            for i in 0..wt_diff.len() {
                let dn = (prod_model.csfd(eval_lo[i]) - prod_model.csfd(eval_hi[i])).max(0.0);
                if dn.is_finite() {
                    rate += wt_diff[i] * dn;
                }
            }
            base_rates[b] = rate;
        }

        let lazy_poisson = if let Some(plan) = poisson_plan {
            let edges_slice = plan.crater_edges.as_slice().unwrap_or(&[]);
            let eval_edges = if from_projectile && !edges_slice.is_empty() {
                impact_model
                    .final_scaling
                    .nominal_final_to_projectile(edges_slice, &nom_ts)?
            } else {
                edges_slice.to_vec()
            };
            let unit_n_formed: Vec<f64> = eval_edges
                .iter()
                .map(|&d| {
                    let v = prod_model.csfd(d);
                    if v.is_finite() { v.max(0.0) } else { 0.0 }
                })
                .collect();
            Some(LazyPoissonTracker::new(plan, &unit_n_formed)?)
        } else {
            None
        };

        let kdiff_bins = match initial_kdiff_bins {
            Some(v) if v.len() == n_bins => v,
            _ => vec![0.0_f64; n_bins],
        };

        Ok(Self {
            base_rates,
            kdiff_bins,
            lazy_poisson,
            applied_any: false,
            diffusion_model,
        })
    }

    /// Synchronize deferred subpixel Poisson vertical overturning onto `face_slices` right before
    /// emplacing a batch of resolved craters on those faces.
    pub fn sync_poisson_faces(
        &mut self,
        face_slices: &[&[i64]],
        regolith_thickness: &mut [f64],
        composition: Option<&mut CompositionStack>,
    ) -> usize {
        if let (Some(comp), Some(tracker)) = (composition, self.lazy_poisson.as_mut()) {
            comp.sync_lazy_poisson_faces(tracker, face_slices, regolith_thickness)
        } else {
            0
        }
    }

    /// Flush deferred subpixel Poisson vertical overturning across all mesh faces.
    pub fn flush_poisson_all(
        &mut self,
        regolith_thickness: &mut [f64],
        composition: Option<&mut CompositionStack>,
        update_regolith: bool,
    ) -> usize {
        if let (Some(comp), Some(tracker)) = (composition, self.lazy_poisson.as_mut()) {
            comp.flush_lazy_poisson_all(tracker, regolith_thickness, update_regolith)
        } else {
            0
        }
    }

    /// Accumulate subpixel `kdiff_bins` + lazy Poisson chronology across `[time_start, time_end]`,
    /// flushing global diffusion (and returning `Ok(true)`) whenever any bin exceeds `bin_min_areas`.
    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        rng: &mut SimRng,
        prod_model: &ProductionModel,
        time_start: f64,
        time_end: f64,
        bins: &FaceBinPartition,
        grid: &SurfaceGrid,
        face_area_m2: &Array1<f64>,
        edge_length_m: &Array1<f64>,
        edge_face_distance_m: &Array1<f64>,
        global_topology: &DiffusionTopology,
        face_elevation: &mut [f64],
        node_elevation: &mut [f64],
        regolith_thickness: &mut [f64],
        track_regolith_diffusion: bool,
        composition: Option<&mut CompositionStack>,
        cancel: Option<&AtomicBool>,
    ) -> Result<bool> {
        if time_end >= time_start {
            return Ok(false);
        }
        let chron = prod_model.chronology(time_start, time_end);
        if chron > 0.0 && chron.is_finite() {
            for (kd, &rate) in self.kdiff_bins.iter_mut().zip(self.base_rates.iter()) {
                *kd += rate * chron;
            }
            if let (Some(comp), Some(tracker)) =
                (composition.as_deref(), self.lazy_poisson.as_mut())
                && comp.n_materials() > 0
                && tracker.has_any_rate
            {
                if tracker.seed_base.is_none() {
                    tracker.seed_base = Some(rng_integer(rng, 0, (1i128 << 63) - 1)? as u64);
                }
                tracker.chron_cursor += chron;
            }
        }

        let should_flush = self
            .kdiff_bins
            .iter()
            .zip(bins.bin_min_areas.iter())
            .any(|(&kd, &min_a)| kd > min_a);
        if should_flush {
            return self.flush(
                bins,
                grid,
                face_area_m2,
                edge_length_m,
                edge_face_distance_m,
                global_topology,
                face_elevation,
                node_elevation,
                regolith_thickness,
                track_regolith_diffusion,
                composition,
                cancel,
            );
        }
        Ok(false)
    }

    /// Flush any pending lazy Poisson overturning and positive accumulated `kdiff_bins` onto the
    /// global surface via `DiffusionTopology`.
    #[allow(clippy::too_many_arguments)]
    pub fn flush(
        &mut self,
        bins: &FaceBinPartition,
        grid: &SurfaceGrid,
        face_area_m2: &Array1<f64>,
        edge_length_m: &Array1<f64>,
        edge_face_distance_m: &Array1<f64>,
        global_topology: &DiffusionTopology,
        face_elevation: &mut [f64],
        node_elevation: &mut [f64],
        regolith_thickness: &mut [f64],
        track_regolith_diffusion: bool,
        mut composition: Option<&mut CompositionStack>,
        cancel: Option<&AtomicBool>,
    ) -> Result<bool> {
        let max_kd = self.kdiff_bins.iter().copied().fold(0.0_f64, f64::max);
        if max_kd < VSMALL {
            check_cancelled(cancel)?;
            self.flush_poisson_all(regolith_thickness, composition, true);
            self.kdiff_bins.fill(0.0);
            return Ok(false);
        }
        let bin_views: Vec<ArrayView1<'_, i64>> = bins
            .bin_indices
            .iter()
            .map(|v| ArrayView1::from(v.as_slice()))
            .collect();
        let kdiff = expand_bin_kdiff(grid.n_face, &bin_views, &self.kdiff_bins);
        let track_transfers = composition.as_ref().is_some_and(|c| c.n_materials() > 0);
        let (delta, transfers) = {
            let view = LocalSurfaceView {
                n_face: grid.n_face,
                face_area: face_area_m2.view(),
                face_elevation: ArrayView1::from(&*face_elevation),
                face_indices: None,
                face_lon: grid.face_lon.view(),
                face_lat: grid.face_lat.view(),
                n_node: grid.n_node,
                edge_length: edge_length_m.view(),
                face_edge_connectivity: grid.face_edge_connectivity.view(),
                node_face_connectivity: grid.node_face_connectivity.view(),
                edge_face_connectivity: grid.edge_face_connectivity.view(),
                edge_face_distance: edge_face_distance_m.view(),
                face_bearing: None,
                location: None,
            };
            compute_diffusion_step_with_topology_cancellable(
                kdiff.view(),
                ArrayView1::from(&*face_elevation),
                &view,
                self.diffusion_model,
                global_topology,
                track_transfers,
                cancel,
            )?
        };

        // Synchronize all faces' vertical Poisson overturning up to the diffusion step before
        // transporting the overturned columns laterally across edges.
        self.flush_poisson_all(regolith_thickness, composition.as_deref_mut(), false);
        if let Some(comp) = composition.as_deref_mut()
            && comp.n_materials() > 0
            && !transfers.is_empty()
        {
            comp.apply_lateral_transport_subset(None, face_area_m2.view(), &transfers);
        }

        for (fe, &d) in face_elevation.iter_mut().zip(delta.iter()) {
            *fe += d;
        }
        let new_nodes = {
            let view = LocalSurfaceView {
                n_face: grid.n_face,
                face_area: face_area_m2.view(),
                face_elevation: ArrayView1::from(&*face_elevation),
                face_indices: None,
                face_lon: grid.face_lon.view(),
                face_lat: grid.face_lat.view(),
                n_node: grid.n_node,
                edge_length: edge_length_m.view(),
                face_edge_connectivity: grid.face_edge_connectivity.view(),
                node_face_connectivity: grid.node_face_connectivity.view(),
                edge_face_connectivity: grid.edge_face_connectivity.view(),
                edge_face_distance: edge_face_distance_m.view(),
                face_bearing: None,
                location: None,
            };
            interpolate_node_elevation_from_faces(&view)?
        };
        node_elevation.copy_from_slice(new_nodes.as_slice().unwrap_or(&[]));

        if let Some(comp) = composition
            && comp.n_materials() > 0
        {
            let updated_reg = comp.regolith_thickness(DEFAULT_REGOLITH_THRESHOLD, None)?;
            regolith_thickness.copy_from_slice(updated_reg.as_slice().unwrap_or(&[]));
        } else if track_regolith_diffusion {
            for (rt, &d) in regolith_thickness.iter_mut().zip(delta.iter()) {
                *rt = (*rt + d).max(0.0);
            }
        }

        self.kdiff_bins.fill(0.0);
        self.applied_any = true;
        Ok(true)
    }
}

/// Origin of an observed crater tracked in [`BatchCountingState`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BatchObservedOrigin {
    /// Crater was already present in `observed` prior to this batch execution (index in `initial_observed`).
    PreExisting(usize),
    /// Crater was emplaced during this batch execution (index in `BatchQueueOutcome::emplaced`).
    NewlyEmplaced(usize),
}

/// Tracked state of a surviving observed crater in [`BatchCountingState`].
#[derive(Clone, Debug)]
pub struct BatchObservedEntry {
    pub tally_spec: TallyExecutionCrater,
    pub origin: BatchObservedOrigin,
    pub measured_radius: Option<f64>,
    pub measured_rim_height: Option<f64>,
    pub measured_floor_elevation: Option<f64>,
    pub degradation_state: Option<f64>,
}

/// Mutable crater-counting state threaded through [`execute_crater_queue_batch`].
pub struct BatchCountingState<'a> {
    pub save_observed: bool,
    pub save_emplaced: bool,
    pub count_superdomain: bool,
    pub has_superdomain_tags: bool,
    pub is_local_face: Option<&'a [bool]>,
    pub local_face_indices: Option<ArrayView1<'a, i64>>,
    pub prune_faces: Option<&'a [usize]>,
    pub depth_model: Option<&'a DepthCountModel>,
    pub observed: FxHashMap<u64, BatchObservedEntry>,
    pub tagged_faces: FxHashMap<u64, Vec<usize>>,
    pub tally_cadence: usize,
}

impl BatchCountingState<'_> {
    /// Run a full `execute_tally_ragged` sweep across `self.observed`, updating measured fields and pruning erased IDs.
    pub fn run_tally_pass(
        &mut self,
        grid: &SurfaceGrid,
        face_elevation: &[f64],
        face_area_m2: &Array1<f64>,
        crater_tags: &mut RaggedFaceData,
        body_radius_m: f64,
        mut emplaced: Option<&mut [BatchEmplacedCrater]>,
    ) -> Result<()> {
        let Some(depth_model) = self.depth_model else {
            return Ok(());
        };
        let use_super = self.count_superdomain || self.has_superdomain_tags;
        let (active_faces, tags_complete) = if !use_super && let Some(lf) = self.local_face_indices
        {
            (Some(lf), true)
        } else {
            (None, false)
        };
        let prune = if use_super { None } else { self.prune_faces };

        let mut ids_ordered: Vec<u64> = self.observed.keys().copied().collect();
        ids_ordered.sort_unstable();
        let specs: Vec<TallyExecutionCrater> = ids_ordered
            .iter()
            .filter_map(|id| self.observed.get(id).map(|e| e.tally_spec))
            .collect();

        let mut res = execute_tally_ragged(
            &specs,
            ArrayView1::from(face_elevation),
            face_area_m2.view(),
            grid.face_lon.view(),
            grid.face_lat.view(),
            grid.face_face_connectivity.view(),
            crater_tags,
            body_radius_m,
            active_faces,
            tags_complete,
            true,
            None,
            None,
        )?;

        if res.measured_indices.is_empty() {
            res.degradation_state = Some(Vec::new());
        } else {
            let counted: Vec<CountedCrater> = res
                .measured_indices
                .iter()
                .enumerate()
                .map(|(j, &k)| {
                    let c = &specs[k];
                    let meas_diam = 2.0 * res.measured_radius[j] * c.measured_d_scale;
                    let md = if meas_diam.is_finite() && meas_diam > 0.0 {
                        let v = res.measured_relief[j] / meas_diam;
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
            let (kd, kv) = depth_model.degradation_and_visibility_batch(&counted);
            for (j, &k) in res.measured_indices.iter().enumerate() {
                if kd[j] >= kv[j] {
                    res.removed_ids.push(specs[k].id);
                }
            }
            res.degradation_state = Some(kd);
        }

        if !res.removed_ids.is_empty() {
            let mut used_fast_lists = false;
            if res.removed_ids.len() <= 32 {
                let mut refs: Vec<&[usize]> = Vec::with_capacity(res.removed_ids.len());
                let mut all_found = true;
                for &uid in &res.removed_ids {
                    if let Some(tf) = self.tagged_faces.get(&uid) {
                        refs.push(tf.as_slice());
                    } else {
                        all_found = false;
                        break;
                    }
                }
                if all_found {
                    crater_tags.remove_u64_face_lists(&res.removed_ids, &refs)?;
                    used_fast_lists = true;
                }
            }
            if !used_fast_lists {
                crater_tags.remove_u64(&res.removed_ids, prune)?;
            }
        }

        let kd_slice = res.degradation_state.as_deref();
        for (pos, &spec_idx) in res.measured_indices.iter().enumerate() {
            let cid = specs[spec_idx].id;
            if let Some(entry) = self.observed.get_mut(&cid) {
                let mr = Some(res.measured_radius[pos]);
                let mrh = Some(res.measured_rim_height[pos]);
                let mfe = Some(res.measured_floor_elevation[pos]);
                let mkd = kd_slice.map(|kds| kds[pos]);
                entry.measured_radius = mr;
                entry.measured_rim_height = mrh;
                entry.measured_floor_elevation = mfe;
                if let Some(kd_v) = mkd {
                    entry.degradation_state = Some(kd_v);
                }
                if let (BatchObservedOrigin::NewlyEmplaced(emp_idx), Some(emp_slice)) =
                    (entry.origin, emplaced.as_deref_mut())
                    && let Some(emp) = emp_slice.get_mut(emp_idx)
                {
                    emp.measured_radius = mr;
                    emp.measured_rim_height = mrh;
                    emp.measured_floor_elevation = mfe;
                    if let Some(kd_v) = mkd {
                        emp.degradation_state = Some(kd_v);
                    }
                }
            }
        }
        for rem_id in &res.removed_ids {
            self.observed.remove(rem_id);
            self.tagged_faces.remove(rem_id);
        }
        Ok(())
    }
}

/// Configuration parameters for [`execute_crater_queue_batch`].
pub struct BatchQueueConfig<'a> {
    pub body_radius_m: f64,
    pub local_location_deg: Option<(f64, f64)>,
    pub ejecta_truncation: Option<f64>,
    pub do_rays: bool,
    pub conserve_volume: bool,
    pub critical_slope: Option<f64>,
    pub regolith_sources: RegolithSources,
    pub degradation_params: DegradationParams,
    pub ray_params: RayParams,
    pub ejecta_soften_factor: f64,
    pub diffusion_model: DiffusionModel,
    pub hfield_model: Option<&'a HfieldModel>,
    pub hfield_pix: Option<f64>,
    pub impact_model: &'a ImpactModel,
    pub morph_settings: MorphometrySettings,
    pub prod_model: Option<&'a ProductionModel>,
    pub subpixel_time_start: Option<f64>,
    pub subpixel_time_end: Option<f64>,
    pub max_batch_size: Option<usize>,
}

/// Outcome returned by [`execute_crater_queue_batch`].
pub struct BatchQueueOutcome {
    pub emplaced: Vec<BatchEmplacedCrater>,
    pub formed_queue_map: Vec<Option<usize>>,
    pub next_queue_idx: usize,
    pub cursor_time_ma: Option<f64>,
    pub subpixel_applied: bool,
    pub cancelled: bool,
    pub skipped_warnings: Vec<String>,
}

#[derive(Clone)]
enum CachedRegion {
    NotExtracted,
    Unemplaceable,
    Ready {
        region_radius: f64,
        ejecta_rmax: f64,
        faces: Vec<i64>,
        nodes: Vec<i64>,
        edges: Vec<i64>,
    },
}

#[inline]
fn resolve_spec_ray_rotation_rad(
    spec: &QueuedCraterSpec,
    ray_seed: Option<u64>,
    body_radius_m: f64,
    fe: f64,
    ray_params: &RayParams,
) -> Result<f64> {
    if let Some(rot_deg) = spec.ray_rotation_deg {
        return Ok(rot_deg.to_radians().rem_euclid(TAU));
    }
    let (Some(target_raw), Some(seed)) = (spec.ray_target_lonlat, ray_seed) else {
        return Ok(0.0);
    };
    let target = validate_and_normalize_location_deg(target_raw.0, target_raw.1)?;
    let r_target = compute_one_distance(
        spec.lon_deg.to_radians(),
        spec.lat_deg.to_radians(),
        target.0.to_radians(),
        target.1.to_radians(),
        body_radius_m,
    );
    let b_rad = compute_one_bearing(
        spec.lon_deg.to_radians(),
        spec.lat_deg.to_radians(),
        target.0.to_radians(),
        target.1.to_radians(),
    )
    .rem_euclid(TAU);
    resolve_ray_rotation_rad(r_target, b_rad, spec.impact.diameter, seed, fe, ray_params)
}

#[allow(clippy::too_many_arguments)]
fn build_batch_crater_events(
    specs: &[QueuedCraterSpec],
    craters: &[BasicMoonCrater],
    cfg: &BatchQueueConfig<'_>,
    composition: Option<&CompositionStack>,
) -> Option<Vec<CraterEventInfo>> {
    let comp = composition?;
    if comp.n_materials() == 0 {
        return None;
    }
    let ages: Vec<Option<f64>> = specs.iter().map(|s| s.time_ma).collect();
    let names: Vec<Option<String>> = specs.iter().map(|s| s.name.clone()).collect();
    let g = cfg.impact_model.gravity;
    if !comp.glass_productions.is_empty() {
        let melt_e = comp
            .glass_productions
            .first()
            .map_or(DEFAULT_MELT_ENERGY_J_KG, |gp| gp.melt_energy);
        let p_diams: Vec<f64> = specs.iter().map(|s| s.impact.projectile_diameter).collect();
        let vels: Vec<f64> = specs.iter().map(|s| s.impact.velocity).collect();
        let melt_fracs: Vec<f64> = p_diams
            .iter()
            .zip(vels.iter())
            .map(|(&pd, &v)| abramov_melt_fraction(pd, g, v, melt_e))
            .collect();
        let dists: Option<Vec<Option<f64>>> = cfg.local_location_deg.map(|(llon, llat)| {
            let llon_r = llon.to_radians();
            let llat_r = llat.to_radians();
            specs
                .iter()
                .map(|s| {
                    Some(compute_one_distance(
                        llon_r,
                        llat_r,
                        s.lon_deg.to_radians(),
                        s.lat_deg.to_radians(),
                        cfg.body_radius_m,
                    ))
                })
                .collect()
        });
        Some(build_crater_event_infos(
            craters,
            Some(&ages),
            Some(&melt_fracs),
            Some(&p_diams),
            Some(&vels),
            Some(g),
            dists.as_deref(),
            Some(&names),
        ))
    } else {
        Some(build_crater_event_infos(
            craters,
            Some(&ages),
            None,
            None,
            None,
            Some(g),
            None,
            Some(&names),
        ))
    }
}

#[allow(clippy::too_many_arguments)]
fn record_counting_batch(
    counting: &mut BatchCountingState<'_>,
    grid: &SurfaceGrid,
    crater_tags: &mut RaggedFaceData,
    emplaced_all: &mut Vec<BatchEmplacedCrater>,
    batch_items: Vec<(BatchEmplacedCrater, Vec<i64>, Vec<f64>, f64)>,
) -> Result<()> {
    if batch_items.is_empty() {
        return Ok(());
    }
    let start_emp_idx = emplaced_all.len();
    let mut tag_inputs_meta: Vec<(usize, u64, f64, f64)> = Vec::new();
    let mut keep_item_indices: Vec<usize> = Vec::new();

    for (k, (emp, base_faces, _, _)) in batch_items.iter().enumerate() {
        let emp_idx = start_emp_idx + k;
        emplaced_all.push(emp.clone());
        if counting.save_observed && base_faces.len() >= MIN_FACE_FOR_COUNTING {
            keep_item_indices.push(k);
            tag_inputs_meta.push((
                emp_idx,
                emp.spec.id,
                emp.spec.crater.radius,
                emp.spec.impact.diameter,
            ));
        }
    }

    if tag_inputs_meta.is_empty() {
        return Ok(());
    }

    let topo = FaceOneRingTopology {
        face_node: grid.face_node_connectivity.view(),
        node_face: grid.node_face_connectivity.view(),
        n_face: grid.n_face,
        n_node: grid.n_node,
        fill_value: INT_FILL_VALUE,
    };
    let inputs: Vec<BatchCraterTagInput<'_>> = keep_item_indices
        .iter()
        .zip(tag_inputs_meta.iter())
        .map(|(&k, &(_, cid, rad, diam))| {
            let (_, ref bf, ref fd, reg_rad) = batch_items[k];
            BatchCraterTagInput {
                crater_id: cid,
                crater_radius: rad,
                crater_diameter: diam,
                base_faces: bf.as_slice(),
                face_distance: fd.as_slice(),
                region_radius: reg_rad,
            }
        })
        .collect();

    let is_local = if counting.count_superdomain {
        None
    } else {
        counting.is_local_face
    };
    let selected = select_batch_crater_tag_and_interior_faces(
        &inputs,
        MIN_FACE_FOR_COUNTING,
        &topo,
        is_local,
    )?;

    let existing_ids = crate::counting::collect_interior_existing_ids(crater_tags, &selected)?;
    let mut obs_diams = Vec::with_capacity(existing_ids.len());
    let mut known_tf = Vec::with_capacity(existing_ids.len());
    for uid in existing_ids {
        if let Some(entry) = counting.observed.get(&uid) {
            obs_diams.push((uid, entry.tally_spec.diameter));
            if let Some(tf) = counting.tagged_faces.get(&uid) {
                known_tf.push((uid, tf.clone()));
            }
        }
    }

    let cc_res =
        apply_selected_batch_cookie_cutting(&inputs, selected, crater_tags, &obs_diams, known_tf)?;

    for rem_id in &cc_res.completely_removed_ids {
        counting.observed.remove(rem_id);
        counting.tagged_faces.remove(rem_id);
    }

    let mut any_tagged = false;
    for (pos, &(emp_idx, cid, rad, diam)) in tag_inputs_meta.iter().enumerate() {
        if let Some(ref tf_i64) = cc_res.tag_faces_per_crater[pos] {
            any_tagged = true;
            if cc_res.survived_in_batch[pos] {
                let emp = &emplaced_all[emp_idx];
                let bm = &emp.spec.crater;
                let init_d_over_d = if diam > 0.0 {
                    Some((bm.rim_height - bm.floor_elevation) / diam)
                } else {
                    None
                };
                let ctype = if emp.spec.impact.morphology_type == MorphologyType::Simple {
                    CountedType::Simple
                } else {
                    CountedType::NonSimple
                };
                let tspec = TallyExecutionCrater {
                    id: cid,
                    lon_deg: emp.spec.lon_deg,
                    lat_deg: emp.spec.lat_deg,
                    radius: rad,
                    diameter: diam,
                    multiring: emp.spec.impact.morphology_type == MorphologyType::Multiring,
                    initial_d_over_d: init_d_over_d,
                    morphology: ctype,
                    measured_d_scale: 1.0,
                };
                counting.observed.insert(
                    cid,
                    BatchObservedEntry {
                        tally_spec: tspec,
                        origin: BatchObservedOrigin::NewlyEmplaced(emp_idx),
                        measured_radius: None,
                        measured_rim_height: None,
                        measured_floor_elevation: None,
                        degradation_state: None,
                    },
                );
                counting
                    .tagged_faces
                    .insert(cid, tf_i64.iter().map(|&f| f as usize).collect());
            }
        }
    }
    if any_tagged && counting.count_superdomain {
        counting.has_superdomain_tags = true;
    }
    Ok(())
}

/// Borrowed region index slices and `(region_radius, ejecta_rmax)` for a prepared batch crater.
type PreparedRegionTuple<'a> = (&'a [i64], &'a [i64], &'a [i64], f64, f64);

/// Formed batch crater item `(emplaced_record, base_faces, face_distance, region_radius)`.
type FormedBatchItem = (BatchEmplacedCrater, Vec<i64>, Vec<f64>, f64);

/// Per-crater outcome `(local_batch_idx, formed_item_opt, excavated_volume)` from [`execute_prepared_form_batch`].
type FormBatchEntry = (usize, Option<FormedBatchItem>, f64);

/// Pending counting queue entry `(queue_idx, emplaced_record, base_faces, face_distance, region_radius)`.
type PendingCountingItem = (usize, BatchEmplacedCrater, Vec<i64>, Vec<f64>, f64);

/// Optional intra-interval batch progress callback `(done, total, last_diameter_m, face_elevation, node_elevation)`.
pub type BatchProgressCallback<'a> = &'a mut dyn FnMut(usize, usize, f64, &[f64], &[f64]);

/// Form a single prepared batch of non-overlapping craters on the global arrays.
#[allow(clippy::too_many_arguments)]
fn execute_prepared_form_batch(
    rng: &mut SimRng,
    grid: &SurfaceGrid,
    face_kdtree: &SphericalKDTree,
    face_area_m2: &Array1<f64>,
    edge_length_m: &Array1<f64>,
    edge_face_distance_m: &Array1<f64>,
    smallest_length_m: f64,
    specs: &mut [QueuedCraterSpec],
    regions: &[PreparedRegionTuple<'_>],
    cfg: &BatchQueueConfig<'_>,
    face_elevation: &mut [f64],
    node_elevation: &mut [f64],
    regolith_thickness: &mut [f64],
    composition: Option<&mut CompositionStack>,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<FormBatchEntry>> {
    check_cancelled(cancel)?;
    let fa_slice = face_area_m2.as_slice().unwrap_or(&[]);

    let mut active_indices: Vec<usize> = Vec::with_capacity(specs.len());
    let mut center_faces: Vec<usize> = Vec::with_capacity(specs.len());
    for (k, spec) in specs.iter_mut().enumerate() {
        let (_, _, _, reg_rad, _) = regions[k];
        if spec.crater.frac_ejrim * spec.crater.rim_height < smallest_length_m {
            spec.crater.frac_ejrim = 0.0;
        }
        let c_face = face_kdtree.query_nearest(spec.lon_deg, spec.lat_deg).max(0) as usize;
        let crater_area = PI * reg_rad * reg_rad;
        if crater_area <= fa_slice[c_face] {
            continue;
        }
        active_indices.push(k);
        center_faces.push(c_face);
    }

    if active_indices.is_empty() {
        return Ok(Vec::new());
    }

    let m = active_indices.len();
    let mut fi_views: Vec<ArrayView1<'_, i64>> = Vec::with_capacity(m);
    let mut ni_views: Vec<ArrayView1<'_, i64>> = Vec::with_capacity(m);
    let mut ei_views: Vec<ArrayView1<'_, i64>> = Vec::with_capacity(m);
    let mut origins: Vec<(f64, f64)> = Vec::with_capacity(m);
    for &k in &active_indices {
        let (fi, ni, ei, _, _) = regions[k];
        fi_views.push(ArrayView1::from(fi));
        ni_views.push(ArrayView1::from(ni));
        ei_views.push(ArrayView1::from(ei));
        origins.push((specs[k].lon_deg, specs[k].lat_deg));
    }

    let prepared_regions = prepare_regions_with_metrics_batch(
        grid,
        &fi_views,
        &ni_views,
        &ei_views,
        &origins,
        cfg.body_radius_m,
        face_area_m2.view(),
        edge_length_m.view(),
        edge_face_distance_m.view(),
    )?;
    check_cancelled(cancel)?;

    let realmoon_model = cfg.hfield_model;
    let lunar_scale =
        LUNAR_TRANSITION_DIAMETER / cfg.impact_model.final_scaling.transition_nominal.max(1.0);

    let mut hfield_jobs: Vec<PreparedHfieldJob> = Vec::new();
    let mut scarp_outlines: Vec<(Array1<f64>, Array1<f64>)> = Vec::new();
    if realmoon_model.is_some() {
        hfield_jobs.reserve(m);
        scarp_outlines.reserve(m);
    }

    let mut ray_seeds: Vec<Option<u64>> = Vec::with_capacity(m);
    let mut ray_rotations: Vec<f64> = Vec::with_capacity(m);

    for (pos, &k) in active_indices.iter().enumerate() {
        let spec = &mut specs[k];
        if let Some(hmodel) = realmoon_model {
            let pix = match cfg.hfield_pix {
                Some(p) => p,
                None => prepared_regions[pos]
                    .face_area
                    .iter()
                    .copied()
                    .fold(f64::INFINITY, f64::min)
                    .max(0.0)
                    .sqrt(),
            };
            let mtype_str = spec.impact.morphology_type.as_str();
            let job = hmodel.prepare_crater_job_seeded(
                &spec.crater,
                mtype_str,
                spec.impact.diameter,
                lunar_scale,
                pix,
                spec.hfield_seed,
                rng,
            )?;
            let scarp = hmodel.draw_scarp_outline_seeded(
                &spec.crater,
                spec.crater.has_scarp(),
                lunar_scale,
                spec.hfield_seed,
                rng,
            )?;
            hfield_jobs.push(job);
            scarp_outlines.push(scarp);
        }

        let rseed = if !cfg.do_rays {
            None
        } else if let Some(s) = spec.ray_seed {
            Some(s)
        } else {
            Some(rng_integer(rng, 0, (1i128 << 32) - 1)? as u64)
        };
        let rrot = resolve_spec_ray_rotation_rad(
            spec,
            rseed,
            cfg.body_radius_m,
            cfg.degradation_params.fe,
            &cfg.ray_params,
        )?;
        ray_seeds.push(rseed);
        ray_rotations.push(rrot);
    }

    let views: Vec<CraterRegionView<'_>> = prepared_regions
        .iter()
        .map(|pr| CraterRegionView {
            face_area: pr.face_area.view(),
            face_lon: pr.face_lon.view(),
            face_lat: pr.face_lat.view(),
            face_distance: pr.region.face_distance.view(),
            face_bearing: pr.region.face_bearing.view(),
            face_proj_x: pr.region.face_proj_x.view(),
            face_proj_y: pr.region.face_proj_y.view(),
            node_distance: pr.region.node_distance.view(),
            node_bearing: pr.region.node_bearing.view(),
            node_proj_x: pr.region.node_proj_x.view(),
            node_proj_y: pr.region.node_proj_y.view(),
            edge_length: pr.edge_length.view(),
            edge_face_distance: pr.edge_face_distance.view(),
            face_edge_connectivity: pr.region.connectivity.face_edge.view(),
            face_node_connectivity: pr.region.connectivity.face_node.view(),
            face_face_connectivity: pr.region.connectivity.face_face.view(),
            node_face_connectivity: pr.region.connectivity.node_face.view(),
            edge_face_connectivity: pr.region.connectivity.edge_face.view(),
        })
        .collect();

    let active_specs: Vec<QueuedCraterSpec> =
        active_indices.iter().map(|&k| specs[k].clone()).collect();
    let active_craters: Vec<BasicMoonCrater> = active_specs.iter().map(|s| s.crater).collect();
    let crater_events =
        build_batch_crater_events(&active_specs, &active_craters, cfg, composition.as_deref());

    let results = if let Some(hmodel) = realmoon_model {
        let job_refs: Vec<&PreparedHfieldJob> = hfield_jobs.iter().collect();
        let synthesized = hmodel.execute_prepared_batch(&job_refs)?;
        check_cancelled(cancel)?;

        let models: Vec<RealMoonModel<'_>> = (0..m)
            .map(|pos| {
                let (ref rim, ref field, rho_max) = synthesized[pos];
                let (ref scarp_r, ref scarp_h) = scarp_outlines[pos];
                let wall_opt = match &hfield_jobs[pos] {
                    PreparedHfieldJob::Finish { wall: Some(w), .. } => Some(WallLevels {
                        nominal: w.nominal.view(),
                        levels: w.levels.view(),
                        turbulence: w.turbulence,
                        wavelength: w.wavelength,
                        seed: w.seed,
                    }),
                    _ => None,
                };
                let min_wl = compute_min_wavelength_rho(
                    prepared_regions[pos].face_area.view(),
                    active_craters[pos].radius,
                );
                RealMoonModel {
                    crater: &active_craters[pos],
                    field: RealMoonField {
                        rim: rim.view(),
                        field: field.view(),
                        rho_max,
                        scarp_radius: scarp_r.view(),
                        scarp_height: scarp_h.view(),
                        wall: wall_opt,
                        min_wavelength_rho: min_wl,
                    },
                }
            })
            .collect();

        form_craters_batch_cancellable(
            &models,
            &views,
            &fi_views,
            &ni_views,
            &ray_seeds,
            Some(&ray_rotations),
            face_elevation,
            node_elevation,
            regolith_thickness,
            cfg.conserve_volume,
            cfg.critical_slope,
            cfg.regolith_sources,
            composition,
            crater_events.as_deref(),
            Some(cfg.degradation_params),
            Some(cfg.ray_params),
            Some(cfg.ejecta_soften_factor),
            Some(cfg.diffusion_model),
            Some(cfg.impact_model.mu),
            cancel,
        )?
    } else {
        let models: Vec<BasicMoonModel<'_>> = active_craters
            .iter()
            .map(|c| BasicMoonModel { crater: c })
            .collect();
        form_craters_batch_cancellable(
            &models,
            &views,
            &fi_views,
            &ni_views,
            &ray_seeds,
            Some(&ray_rotations),
            face_elevation,
            node_elevation,
            regolith_thickness,
            cfg.conserve_volume,
            cfg.critical_slope,
            cfg.regolith_sources,
            composition,
            crater_events.as_deref(),
            Some(cfg.degradation_params),
            Some(cfg.ray_params),
            Some(cfg.ejecta_soften_factor),
            Some(cfg.diffusion_model),
            Some(cfg.impact_model.mu),
            cancel,
        )?
    };

    let mut out = Vec::with_capacity(m);
    for (pos, &k) in active_indices.iter().enumerate() {
        let (exc_vol, cf_opt) = results[pos];
        if let Some(cf) = cf_opt {
            specs[k].crater.frac_ejrim = (specs[k].crater.frac_ejrim * cf).min(1.0);
            let (fi, _, _, reg_rad, ej_rmax) = regions[k];
            let emp = BatchEmplacedCrater {
                spec: specs[k].clone(),
                center_face: center_faces[pos],
                ejecta_rmax: ej_rmax,
                excavated_volume: exc_vol,
                conservation_factor: cf,
                measured_radius: None,
                measured_rim_height: None,
                measured_floor_elevation: None,
                degradation_state: None,
            };
            let fd_vec = prepared_regions[pos].region.face_distance.to_vec();
            out.push((k, Some((emp, fi.to_vec(), fd_vec, reg_rad)), exc_vol));
        } else {
            out.push((k, None, exc_vol));
        }
    }
    Ok(out)
}

/// Redraw a fresh crater at the same `(diameter, location, time, morphology_type, name, velocity, angle)`
/// when a well-resolved crater fails volume excavation on rough terrain.
fn redraw_retry_crater(
    rng: &mut SimRng,
    prev: &QueuedCraterSpec,
    cfg: &BatchQueueConfig<'_>,
) -> Result<QueuedCraterSpec> {
    let given = Given {
        velocity: Some(prev.impact.velocity),
        angle: Some(prev.impact.angle),
        direction: None,
        morphology_type: Some(prev.impact.morphology_type),
    };
    let impact = cfg
        .impact_model
        .sample(rng, SizeKind::Final, prev.impact.diameter, &given)?;
    let seed = if cfg.impact_model.monte_carlo {
        rng_integer(rng, 0, 1i128 << 63)? as u64
    } else {
        0
    };
    let mtype_str = impact.morphology_type.as_str();
    let dtr = cfg.impact_model.final_scaling.transition_nominal;
    let morph = sample_basicmoon_morphometry(
        impact.diameter,
        mtype_str,
        &cfg.morph_settings,
        &MorphometryOverrides::default(),
        seed,
    );
    let peak = if cfg.hfield_model.is_some() {
        Some(sample_realmoon_peak_scaled(
            rng,
            impact.diameter,
            dtr,
            mtype_str,
            &morph,
            cfg.impact_model.monte_carlo,
            &RealMoonPeakGiven::default(),
        )?)
    } else {
        None
    };
    let nc = crate::morphology::basicmoon::NewCrater {
        impact,
        morphometry: morph,
        peak,
    };
    let mut redrawn =
        QueuedCraterSpec::from_sampled(prev.lon_deg, prev.lat_deg, prev.time_ma, &nc)?;
    redrawn.name = prev.name.clone();
    redrawn.production_time = prev.production_time;
    redrawn.production_nd = prev.production_nd;
    redrawn.production_sequence = prev.production_sequence;
    Ok(redrawn)
}

/// Execute the full lookahead non-overlapping batch emplacement queue, interleaved subpixel
/// degradation + Poisson overturning, cookie-cutting, and `DepthCountModel` tallying in pure Rust.
#[allow(clippy::too_many_arguments)]
pub fn execute_crater_queue_batch(
    rng: &mut SimRng,
    grid: &SurfaceGrid,
    face_kdtree: &SphericalKDTree,
    bins: &FaceBinPartition,
    face_area_m2: &Array1<f64>,
    edge_length_m: &Array1<f64>,
    edge_face_distance_m: &Array1<f64>,
    global_topology: &DiffusionTopology,
    queue: &mut [QueuedCraterSpec],
    start_idx: usize,
    initial_cursor_time: Option<f64>,
    cfg: &BatchQueueConfig<'_>,
    mut subpixel: Option<&mut SubpixelDegradationRunner<'_>>,
    face_elevation: &mut [f64],
    node_elevation: &mut [f64],
    regolith_thickness: &mut [f64],
    mut composition: Option<&mut CompositionStack>,
    mut counting: Option<&mut BatchCountingState<'_>>,
    mut crater_tags: Option<&mut RaggedFaceData>,
    cancel: Option<&AtomicBool>,
    mut on_batch_progress: Option<BatchProgressCallback<'_>>,
) -> Result<BatchQueueOutcome> {
    let total = queue.len();
    let antipode = PI * cfg.body_radius_m;
    let fa_slice = face_area_m2.as_slice().unwrap_or(&[]);
    let full_faces: Vec<i64> = (0..grid.n_face as i64).collect();
    let full_nodes: Vec<i64> = (0..grid.n_node as i64).collect();
    let full_edges: Vec<i64> = (0..grid.n_edge as i64).collect();

    let mut rmax_cache: Vec<Option<(f64, f64)>> = vec![None; total];
    let mut region_cache: Vec<CachedRegion> = vec![CachedRegion::NotExtracted; total];
    let mut tracker = OverlapReservationTracker::new();

    let mut emplaced: Vec<BatchEmplacedCrater> = Vec::new();
    let mut formed_queue_map: Vec<Option<usize>> = vec![None; total];
    let mut skipped_warnings: Vec<String> = Vec::new();
    let mut cursor_time = initial_cursor_time.or(cfg.subpixel_time_start);
    let mut n_accumulated_for_tally = 0usize;
    let tally_cadence = counting
        .as_ref()
        .map_or(DEFAULT_TALLY_CADENCE, |c| c.tally_cadence.max(1));

    let mut q_head = start_idx.min(total);
    let mut cancelled = false;

    while q_head < total {
        if cancel.is_some_and(|f| f.load(Ordering::Relaxed)) {
            cancelled = true;
            break;
        }

        // 1. Lookahead `rmax_pair_batch` over up to 256 craters whenever the active 32-crater window needs `rmax`.
        let front_end_32 = (q_head + REGION_LOOKAHEAD_WINDOW).min(total);
        let needs_rmax = (q_head..front_end_32).any(|i| rmax_cache[i].is_none());
        if needs_rmax {
            let look_end = (q_head + RMAX_LOOKAHEAD_WINDOW).min(total);
            let mut idx_need = Vec::with_capacity(look_end - q_head);
            let mut bm_need = Vec::with_capacity(look_end - q_head);
            for (i, slot) in rmax_cache.iter().enumerate().take(look_end).skip(q_head) {
                if slot.is_none() {
                    idx_need.push(i);
                    bm_need.push(queue[i].crater);
                }
            }
            if !bm_need.is_empty() {
                let (cr_vec, er_vec) = rmax_pair_batch(
                    &bm_need,
                    bins.smallest_length_m,
                    cfg.ejecta_truncation,
                    antipode,
                    Some(bins.min_face_area_m2),
                    &cfg.degradation_params,
                )?;
                for (pos, &qi) in idx_need.iter().enumerate() {
                    rmax_cache[qi] = Some((cr_vec[pos], er_vec[pos]));
                }
            }
        }

        // 2. Parallel `extract_region_indices_batch` over the active 32-crater lookahead window.
        let mut to_extract = Vec::with_capacity(front_end_32 - q_head);
        let mut locs = Vec::with_capacity(front_end_32 - q_head);
        let mut radii = Vec::with_capacity(front_end_32 - q_head);
        for (i, reg_slot) in region_cache
            .iter()
            .enumerate()
            .take(front_end_32)
            .skip(q_head)
        {
            if matches!(reg_slot, CachedRegion::NotExtracted) {
                let (cr, er) = rmax_cache[i].expect("rmax computed for front window");
                let rad = cr.max(er);
                to_extract.push((i, er, rad));
                locs.push((queue[i].lon_deg, queue[i].lat_deg));
                radii.push(rad);
            }
        }
        if !to_extract.is_empty() {
            let extracted = extract_region_indices_batch(
                grid,
                face_kdtree,
                &locs,
                &radii,
                cfg.body_radius_m,
                false,
            )?;
            for ((qi, er, rad), (loc_norm, kind)) in to_extract.into_iter().zip(extracted) {
                queue[qi].lon_deg = loc_norm.0;
                queue[qi].lat_deg = loc_norm.1;
                region_cache[qi] = match kind {
                    ExtractedRegionIndices::Empty => CachedRegion::Unemplaceable,
                    ExtractedRegionIndices::Full => CachedRegion::Ready {
                        region_radius: rad,
                        ejecta_rmax: er.max(rad),
                        faces: full_faces.clone(),
                        nodes: full_nodes.clone(),
                        edges: full_edges.clone(),
                    },
                    ExtractedRegionIndices::Local((faces, nodes, edges)) => {
                        if faces.is_empty() || nodes.is_empty() {
                            CachedRegion::Unemplaceable
                        } else {
                            CachedRegion::Ready {
                                region_radius: rad,
                                ejecta_rmax: er.max(rad),
                                faces,
                                nodes,
                                edges,
                            }
                        }
                    }
                };
            }
        }

        // Drop leading unemplaceable craters
        while q_head < total && matches!(region_cache[q_head], CachedRegion::Unemplaceable) {
            q_head += 1;
        }
        if q_head >= total {
            break;
        }

        // 3. Assemble next non-overlapping FIFO batch
        tracker.begin_batch();
        let mut batch_q_indices: Vec<usize> = Vec::new();
        let mut consumed = 0usize;
        for i in q_head..total {
            if (i - q_head) & 0x1F == 0 && cancel.is_some_and(|f| f.load(Ordering::Relaxed)) {
                cancelled = true;
                break;
            }
            if matches!(region_cache[i], CachedRegion::NotExtracted) {
                let (cr, er) = match rmax_cache[i] {
                    Some(pair) => pair,
                    None => {
                        let (cv, ev) = rmax_pair_batch(
                            std::slice::from_ref(&queue[i].crater),
                            bins.smallest_length_m,
                            cfg.ejecta_truncation,
                            antipode,
                            Some(bins.min_face_area_m2),
                            &cfg.degradation_params,
                        )?;
                        let pair = (cv[0], ev[0]);
                        rmax_cache[i] = Some(pair);
                        pair
                    }
                };
                let rad = cr.max(er);
                let mut res = extract_region_indices_batch(
                    grid,
                    face_kdtree,
                    &[(queue[i].lon_deg, queue[i].lat_deg)],
                    &[rad],
                    cfg.body_radius_m,
                    false,
                )?;
                let (loc_norm, kind) = res.pop().expect("single extraction");
                queue[i].lon_deg = loc_norm.0;
                queue[i].lat_deg = loc_norm.1;
                region_cache[i] = match kind {
                    ExtractedRegionIndices::Empty => CachedRegion::Unemplaceable,
                    ExtractedRegionIndices::Full => CachedRegion::Ready {
                        region_radius: rad,
                        ejecta_rmax: er.max(rad),
                        faces: full_faces.clone(),
                        nodes: full_nodes.clone(),
                        edges: full_edges.clone(),
                    },
                    ExtractedRegionIndices::Local((faces, nodes, edges)) => {
                        if faces.is_empty() || nodes.is_empty() {
                            CachedRegion::Unemplaceable
                        } else {
                            CachedRegion::Ready {
                                region_radius: rad,
                                ejecta_rmax: er.max(rad),
                                faces,
                                nodes,
                                edges,
                            }
                        }
                    }
                };
            }

            match &region_cache[i] {
                CachedRegion::Unemplaceable => {
                    consumed += 1;
                    continue;
                }
                CachedRegion::Ready { faces, nodes, .. } => {
                    if cfg
                        .max_batch_size
                        .is_some_and(|cap| batch_q_indices.len() >= cap)
                    {
                        break;
                    }
                    if !tracker.try_reserve(nodes, faces) {
                        break;
                    }
                    batch_q_indices.push(i);
                    consumed += 1;
                }
                CachedRegion::NotExtracted => unreachable!(),
            }
        }

        if cancelled {
            break;
        }
        if batch_q_indices.is_empty() {
            q_head += consumed.max(1);
            continue;
        }

        let rng_before_step = rng.clone();
        let cursor_before_step = cursor_time;
        let kdiff_before_step = subpixel.as_ref().map(|s| s.kdiff_bins.clone());
        let poisson_before_step = subpixel.as_ref().and_then(|s| {
            s.lazy_poisson
                .as_ref()
                .map(|lp| (lp.chron_cursor, lp.seed_base))
        });

        let mut max_time = f64::NEG_INFINITY;
        let mut min_time = f64::INFINITY;
        let mut has_times = false;
        for &qi in &batch_q_indices {
            if let Some(t) = queue[qi].time_ma {
                has_times = true;
                max_time = max_time.max(t);
                min_time = min_time.min(t);
            }
        }

        // 4a. Pre-batch subpixel degradation (`cursor_time -> max_time`)
        if let (Some(sub), Some(pm)) = (subpixel.as_deref_mut(), cfg.prod_model)
            && has_times
        {
            match cursor_time {
                None => cursor_time = Some(max_time),
                Some(ct) if ct > max_time => {
                    let flushed = match sub.step(
                        rng,
                        pm,
                        ct,
                        max_time,
                        bins,
                        grid,
                        face_area_m2,
                        edge_length_m,
                        edge_face_distance_m,
                        global_topology,
                        face_elevation,
                        node_elevation,
                        regolith_thickness,
                        cfg.regolith_sources.diffusion,
                        composition.as_deref_mut(),
                        cancel,
                    ) {
                        Ok(fl) => fl,
                        Err(CratermakerError::Cancelled(_)) => {
                            *rng = rng_before_step;
                            cursor_time = cursor_before_step;
                            if let Some(kb) = kdiff_before_step {
                                sub.kdiff_bins = kb;
                            }
                            if let (Some(lp), Some((cc, sb))) =
                                (sub.lazy_poisson.as_mut(), poisson_before_step)
                            {
                                lp.chron_cursor = cc;
                                lp.seed_base = sb;
                            }
                            cancelled = true;
                            break;
                        }
                        Err(e) => return Err(e),
                    };
                    cursor_time = Some(max_time);
                    if flushed
                        && let (Some(cnt), Some(tags)) =
                            (counting.as_deref_mut(), crater_tags.as_deref_mut())
                        && cnt.save_observed
                    {
                        cnt.run_tally_pass(
                            grid,
                            face_elevation,
                            face_area_m2,
                            tags,
                            cfg.body_radius_m,
                            Some(&mut emplaced),
                        )?;
                    }
                }
                _ => {}
            }
        }

        // 4b. Form the non-overlapping crater batch
        let rng_before_form = rng.clone();
        let mut batch_specs: Vec<QueuedCraterSpec> = batch_q_indices
            .iter()
            .map(|&qi| queue[qi].clone())
            .collect();
        let batch_reg_refs: Vec<PreparedRegionTuple<'_>> = batch_q_indices
            .iter()
            .map(|&qi| match &region_cache[qi] {
                CachedRegion::Ready {
                    region_radius,
                    ejecta_rmax,
                    faces,
                    nodes,
                    edges,
                } => (
                    faces.as_slice(),
                    nodes.as_slice(),
                    edges.as_slice(),
                    *region_radius,
                    *ejecta_rmax,
                ),
                _ => unreachable!(),
            })
            .collect();

        if let Some(sub) = subpixel.as_deref_mut() {
            let batch_face_slices: Vec<&[i64]> = batch_reg_refs.iter().map(|r| r.0).collect();
            sub.sync_poisson_faces(
                &batch_face_slices,
                regolith_thickness,
                composition.as_deref_mut(),
            );
        }

        let form_outcomes = match execute_prepared_form_batch(
            rng,
            grid,
            face_kdtree,
            face_area_m2,
            edge_length_m,
            edge_face_distance_m,
            bins.smallest_length_m,
            &mut batch_specs,
            &batch_reg_refs,
            cfg,
            face_elevation,
            node_elevation,
            regolith_thickness,
            composition.as_deref_mut(),
            cancel,
        ) {
            Ok(res) => res,
            Err(CratermakerError::Cancelled(_)) => {
                *rng = rng_before_form;
                cancelled = true;
                break;
            }
            Err(e) => return Err(e),
        };

        // Handle outcomes in strict emplacement order (including volume-balance retries for well-resolved craters)
        let mut pending_counting: Vec<PendingCountingItem> =
            Vec::with_capacity(form_outcomes.len());
        let mut last_formed_diam = 0.0_f64;

        let flush_pending = |pending: &mut Vec<PendingCountingItem>,
                             emplaced_dst: &mut Vec<BatchEmplacedCrater>,
                             qmap: &mut [Option<usize>],
                             cnt_opt: Option<&mut BatchCountingState<'_>>,
                             tags_opt: Option<&mut RaggedFaceData>|
         -> Result<()> {
            if pending.is_empty() {
                return Ok(());
            }
            let start_idx = emplaced_dst.len();
            let mut stripped = Vec::with_capacity(pending.len());
            for (pos, (qi, emp, bf, fd, rr)) in pending.drain(..).enumerate() {
                qmap[qi] = Some(start_idx + pos);
                stripped.push((emp, bf, fd, rr));
            }
            if let (Some(cnt), Some(tags)) = (cnt_opt, tags_opt) {
                record_counting_batch(cnt, grid, tags, emplaced_dst, stripped)?;
            } else {
                for (emp, _, _, _) in stripped {
                    emplaced_dst.push(emp);
                }
            }
            Ok(())
        };

        for (local_k, opt_formed, mut last_exc_vol) in form_outcomes {
            let qi = batch_q_indices[local_k];
            if let Some((emp, bf, fd, rr)) = opt_formed {
                last_formed_diam = emp.spec.impact.diameter;
                queue[qi] = emp.spec.clone();
                pending_counting.push((qi, emp, bf, fd, rr));
                continue;
            }

            let spec_orig = &batch_specs[local_k];
            let c_face = face_kdtree
                .query_nearest(spec_orig.lon_deg, spec_orig.lat_deg)
                .max(0) as usize;
            let face_width = fa_slice[c_face].sqrt();
            if spec_orig.impact.diameter < MIN_VOLUME_RETRY_FACES * face_width {
                continue;
            }

            // Flush preceding formed craters to counting before running sequential retries
            flush_pending(
                &mut pending_counting,
                &mut emplaced,
                &mut formed_queue_map,
                counting.as_deref_mut(),
                crater_tags.as_deref_mut(),
            )?;

            let mut succeeded = false;
            for _retry in 0..MAX_VOLUME_RETRIES {
                let mut redrawn = redraw_retry_crater(rng, spec_orig, cfg)?;
                let (cr_v, er_v) = rmax_pair_batch(
                    std::slice::from_ref(&redrawn.crater),
                    bins.smallest_length_m,
                    cfg.ejecta_truncation,
                    antipode,
                    Some(bins.min_face_area_m2),
                    &cfg.degradation_params,
                )?;
                let r_rad = cr_v[0].max(er_v[0]);
                let mut ext = extract_region_indices_batch(
                    grid,
                    face_kdtree,
                    &[(redrawn.lon_deg, redrawn.lat_deg)],
                    &[r_rad],
                    cfg.body_radius_m,
                    false,
                )?;
                let (loc_n, r_kind) = ext.pop().expect("single retry region");
                redrawn.lon_deg = loc_n.0;
                redrawn.lat_deg = loc_n.1;
                let (r_faces, r_nodes, r_edges) = match r_kind {
                    ExtractedRegionIndices::Empty => break,
                    ExtractedRegionIndices::Full => {
                        (full_faces.clone(), full_nodes.clone(), full_edges.clone())
                    }
                    ExtractedRegionIndices::Local((f, n, e)) => {
                        if f.is_empty() || n.is_empty() {
                            break;
                        }
                        (f, n, e)
                    }
                };
                let reg_tuple = [(
                    r_faces.as_slice(),
                    r_nodes.as_slice(),
                    r_edges.as_slice(),
                    r_rad,
                    er_v[0].max(r_rad),
                )];
                if let Some(sub) = subpixel.as_deref_mut() {
                    sub.sync_poisson_faces(
                        &[r_faces.as_slice()],
                        regolith_thickness,
                        composition.as_deref_mut(),
                    );
                }
                let retry_res = execute_prepared_form_batch(
                    rng,
                    grid,
                    face_kdtree,
                    face_area_m2,
                    edge_length_m,
                    edge_face_distance_m,
                    bins.smallest_length_m,
                    std::slice::from_mut(&mut redrawn),
                    &reg_tuple,
                    cfg,
                    face_elevation,
                    node_elevation,
                    regolith_thickness,
                    composition.as_deref_mut(),
                    None,
                )?;
                if let Some((_, opt_item, exc_v)) = retry_res.into_iter().next() {
                    last_exc_vol = exc_v;
                    if let Some((emp, bf, fd, rr)) = opt_item {
                        last_formed_diam = emp.spec.impact.diameter;
                        queue[qi] = emp.spec.clone();
                        pending_counting.push((qi, emp, bf, fd, rr));
                        succeeded = true;
                        break;
                    }
                }
            }

            if !succeeded && spec_orig.impact.diameter >= SKIP_WARNING_FACES * face_width {
                skipped_warnings.push(format!(
                    "A crater {:.3} km across at ({}, {}) was not formed after {} retries: its shape relative to its reference plane removes no net volume ({:.3e} m3), so its ejecta could not balance it",
                    spec_orig.impact.diameter * 1e-3,
                    spec_orig.lon_deg,
                    spec_orig.lat_deg,
                    MAX_VOLUME_RETRIES,
                    last_exc_vol
                ));
            }
        }

        flush_pending(
            &mut pending_counting,
            &mut emplaced,
            &mut formed_queue_map,
            counting.as_deref_mut(),
            crater_tags.as_deref_mut(),
        )?;

        // Release region index vectors for processed items immediately to keep memory minimal
        for slot in region_cache.iter_mut().take(q_head + consumed).skip(q_head) {
            *slot = CachedRegion::Unemplaceable;
        }
        q_head += consumed;

        // 4c. Post-batch subpixel degradation (`cursor_time -> min_time`)
        if let (Some(sub), Some(pm)) = (subpixel.as_deref_mut(), cfg.prod_model)
            && has_times
            && let Some(ct) = cursor_time
            && ct > min_time
        {
            let flushed = sub.step(
                rng,
                pm,
                ct,
                min_time,
                bins,
                grid,
                face_area_m2,
                edge_length_m,
                edge_face_distance_m,
                global_topology,
                face_elevation,
                node_elevation,
                regolith_thickness,
                cfg.regolith_sources.diffusion,
                composition.as_deref_mut(),
                None,
            )?;
            cursor_time = Some(min_time);
            if flushed
                && let (Some(cnt), Some(tags)) =
                    (counting.as_deref_mut(), crater_tags.as_deref_mut())
                && cnt.save_observed
            {
                cnt.run_tally_pass(
                    grid,
                    face_elevation,
                    face_area_m2,
                    tags,
                    cfg.body_radius_m,
                    Some(&mut emplaced),
                )?;
            }
        }

        // 4d. Periodic intermediate tally every `tally_cadence` batch craters
        n_accumulated_for_tally += batch_q_indices.len();
        if n_accumulated_for_tally >= tally_cadence {
            if let (Some(cnt), Some(tags)) = (counting.as_deref_mut(), crater_tags.as_deref_mut())
                && cnt.save_observed
            {
                cnt.run_tally_pass(
                    grid,
                    face_elevation,
                    face_area_m2,
                    tags,
                    cfg.body_radius_m,
                    Some(&mut emplaced),
                )?;
            }
            n_accumulated_for_tally = 0;
        }

        if let Some(cb) = on_batch_progress.as_deref_mut() {
            cb(
                q_head,
                total,
                last_formed_diam,
                face_elevation,
                node_elevation,
            );
        }
    }

    if !cancelled {
        if let Some(sub) = subpixel.as_deref_mut() {
            if let (Some(pm), Some(t_end), Some(ct)) =
                (cfg.prod_model, cfg.subpixel_time_end, cursor_time)
                && ct > t_end
            {
                let _ = sub.step(
                    rng,
                    pm,
                    ct,
                    t_end,
                    bins,
                    grid,
                    face_area_m2,
                    edge_length_m,
                    edge_face_distance_m,
                    global_topology,
                    face_elevation,
                    node_elevation,
                    regolith_thickness,
                    cfg.regolith_sources.diffusion,
                    composition.as_deref_mut(),
                    None,
                )?;
                cursor_time = Some(t_end);
            }
            let _ = sub.flush(
                bins,
                grid,
                face_area_m2,
                edge_length_m,
                edge_face_distance_m,
                global_topology,
                face_elevation,
                node_elevation,
                regolith_thickness,
                cfg.regolith_sources.diffusion,
                composition,
                None,
            )?;
        }

        if let (Some(cnt), Some(tags)) = (counting, crater_tags)
            && cnt.save_observed
        {
            cnt.run_tally_pass(
                grid,
                face_elevation,
                face_area_m2,
                tags,
                cfg.body_radius_m,
                Some(&mut emplaced),
            )?;
        }
    } else if let Some(sub) = subpixel.as_deref_mut() {
        sub.flush_poisson_all(regolith_thickness, composition, true);
    }

    let subpixel_applied = subpixel.is_some_and(|s| s.applied_any);
    Ok(BatchQueueOutcome {
        emplaced,
        formed_queue_map,
        next_queue_idx: q_head,
        cursor_time_ma: cursor_time,
        subpixel_applied,
        cancelled,
        skipped_warnings,
    })
}
