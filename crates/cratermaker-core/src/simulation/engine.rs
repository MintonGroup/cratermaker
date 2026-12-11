//! Pure-Rust Cratermaker `Simulation` engine (`create`, `create_showcase_demo`, `open`,
//! `populate_interval`, `emplace_crater`, `step_single_sampled_crater`, `apply_subsurface_deposit`,
//! `load_interval`, `reset_keep_grid`, `truncate_after`, and `branch_to_dir`).

use crate::counting::depthcount::{CountedCrater, CountedType, DepthCountModel};
use crate::counting::storage::{ColData, CountingStore, CraterTable};
use crate::counting::{
    MeasuredMorphometry, MorphometryCraterInput, MorphometryMeasureOptions, TAG_EXTENT,
    TallyCraterInput, TallyExecutionCrater, measure_single_crater_morphometry_bfs,
    tally_craters_ragged_cancellable,
};
use crate::crater::crater_id;
use crate::gis::{ExportCraterRecord, RasterQuantity, extract_local_dem_patch, sample_raster};
use crate::impact::{Given, ImpactModel, SizeKind};
use crate::montecarlo::random_locations_on_faces;
use crate::morphology::basicmoon::{
    BasicMoonCrater, MorphometryOverrides, MorphometrySettings, NewCrater, RealMoonPeakGiven,
    VALID_DIAMETER_MAX, VALID_DIAMETER_MIN, rmax_with_degradation, sample_basicmoon_morphometry,
    sample_realmoon_peak_scaled,
};
use crate::morphology::form_crater::{
    BasicMoonModel, CraterProfile, CraterRegionView, CraterSurfaceState, FormCraterOptions,
    RealMoonModel, build_crater_event_infos, form_crater_cancellable,
};
use crate::morphology::realmoon::{RealMoonField, WallLevels, compute_min_wavelength_rho};
use crate::morphology::realmoon_texture::HfieldModel;
use crate::production::GeneratorType;
use crate::quasimc::{DSTD_M, ProtectedZone, solve_quasimc_times_model};
use crate::rng::{SimRng, from_state, get_state, integer as rng_integer, new_rng};
use crate::scaling::{FinalScaling, LUNAR_TRANSITION_DIAMETER, MorphologyType};
use crate::simulation::batch::{
    BatchCountingState, BatchObservedEntry, BatchObservedOrigin, BatchQueueConfig,
    DEFAULT_TALLY_CADENCE, FaceBinPartition, QueuedCraterSpec, SubpixelDegradationRunner,
    execute_crater_queue_batch, sample_interval_population_binned,
};
use crate::simulation::config::{
    DEFAULT_MATERIAL_ALBEDO, DEFAULT_MATERIAL_CONDUCTIVITY, DEFAULT_MATERIAL_DENSITY,
    MAX_SAFE_GRID_FACES, ManualCraterSpec, MorphologyModelKind, QuasiMcEntry, RasterApplySpec,
    RasterTarget, RunScheduleSpec, SHOWCASE_DEMO_FOCUS_LONLAT, ScalingModelKind, SimulationConfig,
    SubsurfaceDepositSpec, SurfaceModelKind,
};
use crate::simulation::polygon::{RegionShape, select_faces_and_area};
use crate::subsurface::composition::{
    CompositionStack, CraterTransportConfig, FaceColumn, MaterialSpec, PoissonMixingPlan,
};
use crate::surface::geodesy::location_extents_deg;
use crate::surface::grid::{
    GRID_BUILDER_VERSION, GridRegion, INT_FILL_VALUE, SurfaceGrid, read_grid_region,
    read_grid_store, write_grid_region, write_grid_store,
};
use crate::surface::hull::build_spherical_voronoi_cancellable;
use crate::surface::kdtree::{SphericalKDTree, lonlat_deg_to_unit_xyz};
use crate::surface::lola::{default_superdomain_dem_url, lola_dem_file_list};
use crate::surface::meshgen::{
    build_hireslocal_face_distribution_cancellable, build_icosphere_voronoi_cancellable,
    build_superdomain_rings_cancellable, distribute_points_deserno_cancellable,
    fit_superdomain_parameters, rotate_point_cloud_from_north_pole, superdomain_pix,
};
use crate::surface::ragged::{RaggedDtype, RaggedFaceData};
use crate::surface::storage::{
    RaggedInput, SurfaceStore, VarData, VarDataRef, VarPayload, VarPayloadRef,
};
use crate::surface::{
    DiffusionTopology, GlobalConnectivity, LocalSurfaceView, build_local_connectivity,
    build_region_indices, compute_distances_and_bearings, compute_edge_distances,
    compute_one_distance, interpolate_node_elevation_from_faces,
};
use crate::{CratermakerError, Result, check_cancelled};
use ndarray::{Array1, Array2, ArrayView1};
use rand::distr::Distribution;
use rand_distr::weighted::WeightedIndex;
use rustc_hash::FxHashMap;
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, OnceLock};

/// Canonical Zarr ragged dataset key used by Cratermaker for subsurface stratigraphy (`surface.ragged["subsurface_composition"]`).
pub const SUBSURFACE_COMPOSITION_KEY: &str = "subsurface_composition";

/// Surface variables the engine keeps in dedicated fields; every other one is a data layer.
const CORE_SURFACE_VARS: [&str; 3] = ["face_elevation", "node_elevation", "regolith_thickness"];

/// Names a data layer cannot take: the core variables and the static masks.
const RESERVED_LAYER_NAMES: [&str; 5] = [
    "face_elevation",
    "node_elevation",
    "regolith_thickness",
    "is_local_face",
    "is_local_node",
];

/// Legacy ragged dataset key recognized as a read fallback for older stores.
const LEGACY_COMPOSITION_KEY: &str = "composition";

/// Full in-memory record of an emplaced or observed crater, preserving both initial and
/// dynamically measured properties for inspection, CSFD analysis, and GIS export.
#[derive(Clone, Debug, PartialEq)]
pub struct SimCraterRecord {
    pub id: u64,
    pub longitude: f64,
    pub latitude: f64,
    pub diameter: f64,
    pub semimajor_axis: f64,
    pub semiminor_axis: f64,
    pub orientation: f64,
    pub measured_longitude: Option<f64>,
    pub measured_latitude: Option<f64>,
    pub measured_diameter: Option<f64>,
    pub measured_semimajor_axis: Option<f64>,
    pub measured_semiminor_axis: Option<f64>,
    pub measured_orientation: Option<f64>,
    pub depth: Option<f64>,
    pub morphology_type: String,
    pub degradation_state: Option<f64>,
    pub time: Option<f64>,
    /// Exact original morphometric parameters at formation (when recorded at emplacement or stored in `catalog_*.parquet`).
    pub initial_morphometry: Option<BasicMoonCrater>,
}

impl SimCraterRecord {
    /// Return `(initial_crater, is_exact_stored)`, falling back to nominal scaling relations for
    /// legacy catalog records that did not persist full morphometric columns.
    pub fn initial_or_nominal_morphometry(
        &self,
        transition_diameter: f64,
    ) -> (BasicMoonCrater, bool) {
        if let Some(bm) = self.initial_morphometry {
            return (bm, true);
        }
        let dtr = if transition_diameter > 0.0 && transition_diameter.is_finite() {
            transition_diameter
        } else {
            LUNAR_TRANSITION_DIAMETER
        };
        let settings = MorphometrySettings {
            valid_d_min: 0.0,
            valid_d_max: f64::INFINITY,
            compute_nominal: true,
            conserve_volume: false,
            peak_in_profile: true,
            ejecta_truncation: 20.0,
            transition_diameter: dtr,
        };
        let mtype = self.morphology_type.as_str();
        let mut bm = sample_basicmoon_morphometry(
            self.diameter.max(1.0),
            mtype,
            &settings,
            &MorphometryOverrides::default(),
            0,
        )
        .crater(self.diameter.max(1.0), mtype);
        bm.level_floor = mtype != "simple";
        (bm, false)
    }

    /// Effective center `(lon_deg, lat_deg)` (measured rim center if available, else initial impact location).
    pub fn effective_lonlat(&self) -> (f64, f64) {
        (
            self.measured_longitude.unwrap_or(self.longitude),
            self.measured_latitude.unwrap_or(self.latitude),
        )
    }

    /// Effective diameter (`m`) (measured rim diameter if available, else initial final diameter).
    pub fn effective_diameter_m(&self) -> f64 {
        self.measured_diameter.unwrap_or(self.diameter)
    }

    /// Convert to [`ExportCraterRecord`] for OGR vector (`GeoJSON`/`GPKG`/`Shapefile`), `.scc`, or `.csv` export.
    pub fn to_export_record(&self, use_measured: bool) -> ExportCraterRecord {
        let (lon_deg, lat_deg, diameter_m, semimajor_m, semiminor_m, orientation_deg) =
            if use_measured {
                let d = self.measured_diameter.unwrap_or(self.diameter);
                (
                    self.measured_longitude.unwrap_or(self.longitude),
                    self.measured_latitude.unwrap_or(self.latitude),
                    d,
                    self.measured_semimajor_axis.unwrap_or(0.5 * d),
                    self.measured_semiminor_axis.unwrap_or(0.5 * d),
                    self.measured_orientation.unwrap_or(self.orientation),
                )
            } else {
                (
                    self.longitude,
                    self.latitude,
                    self.diameter,
                    self.semimajor_axis,
                    self.semiminor_axis,
                    self.orientation,
                )
            };
        ExportCraterRecord {
            id: self.id,
            lon_deg,
            lat_deg,
            diameter_m,
            semimajor_m,
            semiminor_m,
            orientation_deg,
            depth_m: self.depth.unwrap_or(f64::NAN),
            degradation_state: self.degradation_state.unwrap_or(0.0),
            time_ma: self.time.unwrap_or(f64::NAN),
            morphology_type: self.morphology_type.clone(),
        }
    }
}

/// Progress telemetry emitted during interval execution.
#[derive(Clone, Debug)]
pub struct SimulationProgress {
    pub interval: i64,
    pub crater_index: usize,
    pub total_craters: usize,
    pub time_ma: f64,
    pub last_diameter_m: f64,
}

/// Callback invoked after each formed crater during [`Simulation::populate_interval`], receiving
/// `(progress, face_elevation_slice, node_elevation_slice)`.
pub type ProgressCallback<'a> = &'a mut dyn FnMut(&SimulationProgress, &[f64], &[f64]);

/// Callback invoked during [`Simulation::create_with_options`] with `(stage_message, fraction_0_to_1)`.
pub type BuildStageCallback<'a> = &'a mut dyn FnMut(&str, f32);

/// Summary of a completed simulation interval.
#[derive(Clone, Debug)]
pub struct IntervalSummary {
    pub interval: i64,
    pub time_start_ma: f64,
    pub time_end_ma: f64,
    pub emplaced_count: usize,
    pub observed_count: usize,
    pub subpixel_applied: bool,
    pub cancelled: bool,
}

/// Mid-interval execution checkpoint stored in memory when the user pauses a running simulation.
#[derive(Clone, Debug)]
pub struct PausedIntervalState {
    pub next_interval: i64,
    pub time_start_ma: f64,
    pub time_end_ma: f64,
    pub subpixel_applied: bool,
    pub track_chronology: bool,
    pub queue: Vec<QueuedCraterSpec>,
    pub next_step_idx: usize,
    pub cursor_time_ma: Option<f64>,
    pub kdiff_bins: Vec<f64>,
    pub emplaced_so_far: Vec<SimCraterRecord>,
}

/// Full paused run checkpoint (active partial interval + any subsequent scheduled intervals).
#[derive(Clone, Debug, Default)]
pub struct PausedRunState {
    pub active_interval: Option<PausedIntervalState>,
    pub remaining_intervals: Vec<(f64, f64)>,
    pub track_chronology: bool,
}

/// Pure-Rust Cratermaker `Simulation` instance owning mesh topology, elevation/subsurface state,
/// Zarr v3 surface persistence, and Apache Parquet crater catalogs.
pub struct Simulation {
    pub config: SimulationConfig,
    pub rng: SimRng,
    pub grid: SurfaceGrid,
    pub local_region: Option<GridRegion>,
    pub face_area_m2: Array1<f64>,
    pub min_face_area_m2: f64,
    pub face_bins: FaceBinPartition,
    face_area_sampler: WeightedIndex<f64>,
    pub edge_length_m: Array1<f64>,
    pub edge_face_distance_m: Array1<f64>,
    pub face_kdtree: SphericalKDTree,
    diffusion_topology: OnceLock<DiffusionTopology>,
    local_face_mask: Option<Vec<bool>>,
    local_face_indices_usize: Option<Vec<usize>>,
    solved_quasimc: Option<(Vec<QuasiMcEntry>, Vec<f64>)>,
    pub face_elevation: Array1<f64>,
    pub node_elevation: Array1<f64>,
    pub regolith_thickness: Array1<f64>,
    pub crater_tags: RaggedFaceData,
    pub composition: Option<CompositionStack>,
    pub surface_store: SurfaceStore,
    pub counting_store: CountingStore,
    pub hfield_model: Option<Arc<HfieldModel>>,
    /// Persistent catalog of every emplaced crater seen so far (`id -> record`).
    pub catalog_craters: BTreeMap<u64, SimCraterRecord>,
    /// Observable craters at the currently loaded interval.
    pub observed_craters: Vec<SimCraterRecord>,
    /// Newly emplaced craters at the currently loaded interval.
    pub emplaced_craters: Vec<SimCraterRecord>,
    /// Optional in-memory checkpoint when a simulation or population draw is paused mid-run.
    pub paused_run: Option<PausedRunState>,
    /// Per-face or per-node variables other than elevation and regolith thickness (data painted
    /// from rasters, or written by the Python package), carried into every saved interval.
    pub data_layers: BTreeMap<String, VarPayload>,
}

struct DerivedGridMetrics {
    face_area_m2: Array1<f64>,
    min_face_area_m2: f64,
    face_bins: FaceBinPartition,
    face_area_sampler: WeightedIndex<f64>,
    edge_length_m: Array1<f64>,
    edge_face_distance_m: Array1<f64>,
    face_kdtree: SphericalKDTree,
}

fn build_local_face_caches(
    local_region: Option<&GridRegion>,
    n_face: usize,
) -> (Option<Vec<bool>>, Option<Vec<usize>>) {
    let Some(reg) = local_region else {
        return (None, None);
    };
    let mut mask = vec![false; n_face];
    let mut indices = Vec::with_capacity(reg.face_indices.len());
    for &fi in reg.face_indices.iter() {
        if fi >= 0 && (fi as usize) < n_face {
            let u = fi as usize;
            mask[u] = true;
            indices.push(u);
        }
    }
    (Some(mask), Some(indices))
}

fn compute_grid_metrics_cancellable(
    grid: &SurfaceGrid,
    body_radius_m: f64,
    cancel: Option<&AtomicBool>,
) -> Result<DerivedGridMetrics> {
    check_cancelled(cancel)?;
    let face_area_m2 = grid.face_area.mapv(|sr| sr * body_radius_m * body_radius_m);
    let fa_slice = face_area_m2.as_slice().unwrap_or(&[]);
    let face_bins = FaceBinPartition::from_face_area(fa_slice);
    let min_face_area_m2 = face_bins.min_face_area_m2;
    let face_area_sampler = WeightedIndex::new(fa_slice)
        .map_err(|e| CratermakerError::InvalidInput(format!("Invalid mesh face areas: {e}")))?;
    check_cancelled(cancel)?;

    let face_lon_rad = grid.face_lon.mapv(f64::to_radians);
    let face_lat_rad = grid.face_lat.mapv(f64::to_radians);
    let node_lon_rad = grid.node_lon.mapv(f64::to_radians);
    let node_lat_rad = grid.node_lat.mapv(f64::to_radians);
    let edge_length_m = compute_edge_distances(
        grid.edge_node_connectivity.view(),
        node_lon_rad.view(),
        node_lat_rad.view(),
        body_radius_m,
    )?;
    check_cancelled(cancel)?;
    let edge_face_distance_m = compute_edge_distances(
        grid.edge_face_connectivity.view(),
        face_lon_rad.view(),
        face_lat_rad.view(),
        body_radius_m,
    )?;
    check_cancelled(cancel)?;
    let face_kdtree = SphericalKDTree::from_xyz(
        grid.face_x.as_slice().unwrap_or(&[]),
        grid.face_y.as_slice().unwrap_or(&[]),
        grid.face_z.as_slice().unwrap_or(&[]),
        body_radius_m,
    );
    check_cancelled(cancel)?;

    Ok(DerivedGridMetrics {
        face_area_m2,
        min_face_area_m2,
        face_bins,
        face_area_sampler,
        edge_length_m,
        edge_face_distance_m,
        face_kdtree,
    })
}

impl Simulation {
    /// Build a self-contained multi-interval lunar showcase `Simulation` in `sim_dir` with a
    /// regional mare basalt flow, protected zone, two populated intervals, and a complex basin.
    pub fn create_showcase_demo(sim_dir: PathBuf) -> Result<Self> {
        const SHOWCASE_MARE_THICKNESS_M: f64 = 450.0;
        const SHOWCASE_MARE_AGE_MA: f64 = 3600.0;
        const SHOWCASE_MARE_RADIUS_M: f64 = 420_000.0;
        const SHOWCASE_IV1_START_MA: f64 = 3950.0;
        const SHOWCASE_IV1_END_MA: f64 = 3800.0;
        const SHOWCASE_IV1_MAX_CRATERS: usize = 18;
        const SHOWCASE_IV2_START_MA: f64 = 3800.0;
        const SHOWCASE_IV2_END_MA: f64 = 3200.0;
        const SHOWCASE_IV2_MAX_CRATERS: usize = 12;
        const SHOWCASE_BASIN_DIAM_M: f64 = 340_000.0;

        if sim_dir.exists() {
            let _ = fs::remove_dir_all(&sim_dir);
        }
        let cfg = SimulationConfig::showcase_demo(sim_dir);
        let mut sim = Self::create(cfg)?;

        let mare_dep = SubsurfaceDepositSpec {
            label: "Mare Imbrium Flow".to_string(),
            material_name: "mare_basalt".to_string(),
            thickness_m: SHOWCASE_MARE_THICKNESS_M,
            fragmented: 0.0,
            age_ma: Some(SHOWCASE_MARE_AGE_MA),
            add_to_surface_elevation: false,
            shape: RegionShape::SphericalCap {
                lon_deg: SHOWCASE_DEMO_FOCUS_LONLAT.0,
                lat_deg: SHOWCASE_DEMO_FOCUS_LONLAT.1,
                radius_m: SHOWCASE_MARE_RADIUS_M,
            },
        };
        sim.config.subsurface.deposits.push(mare_dep.clone());
        let _ = sim.apply_subsurface_deposit(&mare_dep, false)?;

        let _ = sim.populate_interval(
            SHOWCASE_IV1_START_MA,
            SHOWCASE_IV1_END_MA,
            Some(SHOWCASE_IV1_MAX_CRATERS),
            None,
            None,
        )?;
        let _ = sim.populate_interval(
            SHOWCASE_IV2_START_MA,
            SHOWCASE_IV2_END_MA,
            Some(SHOWCASE_IV2_MAX_CRATERS),
            None,
            None,
        )?;
        let _ = sim.emplace_crater(
            &ManualCraterSpec {
                lon_deg: SHOWCASE_DEMO_FOCUS_LONLAT.0,
                lat_deg: SHOWCASE_DEMO_FOCUS_LONLAT.1,
                diameter_m: Some(SHOWCASE_BASIN_DIAM_M),
                ..ManualCraterSpec::default()
            },
            true,
        )?;
        Ok(sim)
    }

    /// Contiguous slice of per-face elevations (`m`).
    #[inline]
    pub fn face_elevation_slice(&self) -> &[f64] {
        self.face_elevation.as_slice().unwrap_or(&[])
    }

    /// Contiguous slice of per-node elevations (`m`).
    #[inline]
    pub fn node_elevation_slice(&self) -> &[f64] {
        self.node_elevation.as_slice().unwrap_or(&[])
    }

    /// Contiguous slice of per-face regolith thicknesses (`m`).
    #[inline]
    pub fn regolith_thickness_slice(&self) -> &[f64] {
        self.regolith_thickness.as_slice().unwrap_or(&[])
    }

    /// Contiguous slice of per-face areas (`m^2`).
    #[inline]
    pub fn face_area_m2_slice(&self) -> &[f64] {
        self.face_area_m2.as_slice().unwrap_or(&[])
    }

    /// Build a fresh `Simulation` in `config.sim_dir` (creating `grid.zarr`, `surface.zarr`,
    /// `craters.parquet`, initial subsurface stratigraphy, Interval 0, and `cratermaker.yaml`).
    pub fn create(config: SimulationConfig) -> Result<Self> {
        Self::create_with_options(config, None, None)
    }

    /// Cancellable variant of [`Self::create`] with stage progress reporting and staging protection
    /// so cancelling a grid build leaves any pre-existing `config.sim_dir` completely intact.
    pub fn create_with_options(
        mut config: SimulationConfig,
        cancel: Option<&AtomicBool>,
        mut on_stage: Option<BuildStageCallback<'_>>,
    ) -> Result<Self> {
        check_cancelled(cancel)?;
        if config.surface.model == SurfaceModelKind::DataSurface {
            select_datasurface_dem_files(&mut config)?;
        }
        let est = config.estimate_grid_resources();
        if est.pix_below_precision_limit {
            return Err(CratermakerError::InvalidInput(
                est.warning_message()
                    .unwrap_or_else(|| "pix is below floating-point precision limit".to_string()),
            ));
        }
        if est.total_faces > MAX_SAFE_GRID_FACES {
            return Err(CratermakerError::InvalidInput(
                est.warning_message()
                    .unwrap_or_else(|| "Requested grid exceeds safety limit".to_string()),
            ));
        }

        if let Some(cb) = on_stage.as_deref_mut() {
            cb("Initializing target & scaling...", 0.02);
        }
        let rng = match config.rng_state {
            Some(ref st) => from_state(st),
            None => new_rng(config.seed, 0),
        };
        let final_scaling = build_final_scaling(&config)?;
        if config.surface.model == SurfaceModelKind::DataSurface {
            select_datasurface_superdomain_dem(&mut config, &final_scaling)?;
        }
        let (grid, local_region, initial_face_elev) = if let Some(cb) = on_stage.as_deref_mut() {
            let mut stage_fn = |msg: &str, frac: f32| cb(msg, frac);
            build_surface_mesh_cancellable(&config, &final_scaling, cancel, Some(&mut stage_fn))?
        } else {
            build_surface_mesh_cancellable(&config, &final_scaling, cancel, None)?
        };

        if let Some(cb) = on_stage.as_deref_mut() {
            cb("Computing geodesic edge metrics & KD-tree...", 0.78);
        }
        let DerivedGridMetrics {
            face_area_m2,
            min_face_area_m2,
            face_bins,
            face_area_sampler,
            edge_length_m,
            edge_face_distance_m,
            face_kdtree,
        } = compute_grid_metrics_cancellable(&grid, config.target.radius_m, cancel)?;
        let (local_face_mask, local_face_indices_usize) =
            build_local_face_caches(local_region.as_ref(), grid.n_face);

        check_cancelled(cancel)?;
        let face_elevation = initial_face_elev.unwrap_or_else(|| Array1::zeros(grid.n_face));
        let node_elevation = if face_elevation.iter().any(|&z| z != 0.0) {
            let kview = make_global_kernel_view(
                &grid,
                &face_area_m2,
                &face_elevation,
                &edge_length_m,
                &edge_face_distance_m,
            );
            interpolate_node_elevation_from_faces(&kview)?
        } else {
            Array1::zeros(grid.n_node)
        };
        let mut regolith_thickness = Array1::zeros(grid.n_face);
        let crater_tags =
            RaggedFaceData::new_scalar(grid.n_face, RaggedDtype::U64, serde_json::Map::new());

        if let Some(cb) = on_stage.as_deref_mut() {
            cb("Initializing subsurface stratigraphy...", 0.85);
        }
        let local_faces = local_region
            .as_ref()
            .and_then(|r| r.face_indices.as_slice());
        let composition = build_initial_composition(
            &config,
            &grid,
            &face_area_m2,
            local_faces,
            &mut regolith_thickness,
        )?;
        check_cancelled(cancel)?;

        if let Some(cb) = on_stage.as_deref_mut() {
            cb("Writing grid.zarr & Interval 0...", 0.90);
        }
        let sim_dir = config.sim_dir.clone();
        fs::create_dir_all(&sim_dir).map_err(|e| {
            CratermakerError::Storage(format!("Failed to create {}: {e}", sim_dir.display()))
        })?;

        struct TempDirGuard(Option<PathBuf>);
        impl Drop for TempDirGuard {
            fn drop(&mut self) {
                if let Some(ref p) = self.0 {
                    let _ = fs::remove_dir_all(p);
                }
            }
        }
        static STAGING_SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let seq = STAGING_SEQ.fetch_add(1, Ordering::Relaxed);
        let staging_dir = sim_dir.join(format!(".data.staging-{}-{seq}", std::process::id()));
        if staging_dir.exists() {
            let _ = fs::remove_dir_all(&staging_dir);
        }
        fs::create_dir_all(&staging_dir).map_err(|e| {
            CratermakerError::Storage(format!("Failed to create {}: {e}", staging_dir.display()))
        })?;
        let mut staging_guard = TempDirGuard(Some(staging_dir.clone()));

        let staging_grid_zarr = staging_dir.join("grid.zarr");
        let mut gattrs = serde_json::Map::new();
        gattrs.insert(
            "surface_type".into(),
            serde_json::Value::String(config.surface.model.as_str().to_string()),
        );
        gattrs.insert(
            "target_radius".into(),
            serde_json::Value::from(config.target.radius_m),
        );
        gattrs.insert(
            "grid_builder_version".into(),
            serde_json::Value::String(GRID_BUILDER_VERSION.to_string()),
        );
        write_grid_store(
            &staging_grid_zarr,
            grid.node_lon.view(),
            grid.node_lat.view(),
            grid.face_node_connectivity.view(),
            &gattrs,
        )?;
        if let Some(ref reg) = local_region {
            write_grid_region(&staging_grid_zarr, "local", reg)?;
        }
        check_cancelled(cancel)?;

        let data_dir = sim_dir.join("data");
        let backup_dir = sim_dir.join(format!(".data.backup-{}-{seq}", std::process::id()));
        if backup_dir.exists() {
            let _ = fs::remove_dir_all(&backup_dir);
        }
        let had_existing_data = data_dir.exists();
        if had_existing_data {
            fs::rename(&data_dir, &backup_dir).map_err(|e| {
                CratermakerError::Storage(format!("Failed to stage {}: {e}", data_dir.display()))
            })?;
        }
        if let Err(e) = fs::rename(&staging_dir, &data_dir) {
            if had_existing_data {
                let _ = fs::rename(&backup_dir, &data_dir);
            }
            return Err(CratermakerError::Storage(format!(
                "Failed to finalize {}: {e}",
                data_dir.display()
            )));
        }
        staging_guard.0 = None;
        if had_existing_data {
            let _ = fs::remove_dir_all(&backup_dir);
        }

        let surface_store = SurfaceStore::open_or_create(
            data_dir.join("surface.zarr"),
            Some(config.counting.shard_size.max(1)),
            None,
        )?;
        let counting_store = CountingStore::open_or_create(
            data_dir.join("craters.parquet"),
            Some(config.counting.shard_size.max(1)),
        )?;

        let hfield_model = if config.morphology.model == MorphologyModelKind::RealMoon {
            HfieldModel::load_default().ok().map(Arc::new)
        } else {
            None
        };

        config.interval = 0;
        config.elapsed_time_ma = 0.0;
        config.elapsed_n1 = 0.0;
        config.rng_state = Some(get_state(&rng));

        let mut sim = Self {
            config,
            rng,
            grid,
            local_region,
            face_area_m2,
            min_face_area_m2,
            face_bins,
            face_area_sampler,
            edge_length_m,
            edge_face_distance_m,
            face_kdtree,
            diffusion_topology: OnceLock::new(),
            local_face_mask,
            local_face_indices_usize,
            solved_quasimc: None,
            face_elevation,
            node_elevation,
            regolith_thickness,
            crater_tags,
            composition,
            surface_store,
            counting_store,
            hfield_model,
            catalog_craters: BTreeMap::new(),
            observed_craters: Vec::new(),
            emplaced_craters: Vec::new(),
            paused_run: None,
            data_layers: BTreeMap::new(),
        };

        sim.save_static_masks()?;
        sim.persist_current_interval(0)?;
        if let Some(cb) = on_stage {
            cb("Grid ready", 1.0);
        }
        Ok(sim)
    }

    /// Open an existing Cratermaker `sim_dir` from disk.
    pub fn open(sim_dir: &Path) -> Result<Self> {
        Self::open_with_cancel(sim_dir, None)
    }

    /// Cancellable variant of [`Self::open`].
    pub fn open_with_cancel(sim_dir: &Path, cancel: Option<&AtomicBool>) -> Result<Self> {
        check_cancelled(cancel)?;
        let mut config = if sim_dir.join("cratermaker.yaml").is_file() {
            SimulationConfig::from_yaml_file(sim_dir)?
        } else {
            SimulationConfig {
                sim_dir: sim_dir.to_path_buf(),
                ..SimulationConfig::default()
            }
        };
        config.sim_dir = sim_dir.to_path_buf();

        let (grid_path, surf_path, count_path) = resolve_store_paths(sim_dir)?;
        let topo = read_grid_store(&grid_path)?;
        let grid = SurfaceGrid::from_topology_cancellable(
            topo.node_lon,
            topo.node_lat,
            topo.face_node_connectivity,
            cancel,
        )?;
        let local_region = match read_grid_region(&grid_path, "local")? {
            Some(reg) if reg.is_valid_for(&grid) => Some(reg),
            Some(_) => {
                let rebuilt = build_local_cap_region(
                    &grid,
                    config.surface.local_location.0,
                    config.surface.local_location.1,
                    config
                        .surface
                        .local_radius
                        .max(2.0 * config.surface.pix.max(1.0)),
                    config.target.radius_m,
                    config.surface.pix.max(1.0),
                )?;
                let _ = write_grid_region(&grid_path, "local", &rebuilt);
                Some(rebuilt)
            }
            None => None,
        };

        let DerivedGridMetrics {
            face_area_m2,
            min_face_area_m2,
            face_bins,
            face_area_sampler,
            edge_length_m,
            edge_face_distance_m,
            face_kdtree,
        } = compute_grid_metrics_cancellable(&grid, config.target.radius_m, cancel)?;
        let (local_face_mask, local_face_indices_usize) =
            build_local_face_caches(local_region.as_ref(), grid.n_face);

        let surface_store = SurfaceStore::open_or_create(
            &surf_path,
            Some(config.counting.shard_size.max(1)),
            None,
        )?;
        let counting_store =
            CountingStore::open_or_create(&count_path, Some(config.counting.shard_size.max(1)))?;

        let rng = match config.rng_state {
            Some(ref st) => from_state(st),
            None => new_rng(config.seed, 0),
        };
        let hfield_model = HfieldModel::load_default().ok().map(Arc::new);

        let saved_ivs = surface_store.get_saved_interval_numbers();
        let latest_iv = saved_ivs.last().copied().unwrap_or(config.interval);
        let nf = grid.n_face;
        let nn = grid.n_node;

        let mut sim = Self {
            config,
            rng,
            grid,
            local_region,
            face_area_m2,
            min_face_area_m2,
            face_bins,
            face_area_sampler,
            edge_length_m,
            edge_face_distance_m,
            face_kdtree,
            diffusion_topology: OnceLock::new(),
            local_face_mask,
            local_face_indices_usize,
            solved_quasimc: None,
            face_elevation: Array1::zeros(nf),
            node_elevation: Array1::zeros(nn),
            regolith_thickness: Array1::zeros(nf),
            crater_tags: RaggedFaceData::new_scalar(nf, RaggedDtype::U64, serde_json::Map::new()),
            composition: None,
            surface_store,
            counting_store,
            hfield_model,
            catalog_craters: BTreeMap::new(),
            observed_craters: Vec::new(),
            emplaced_craters: Vec::new(),
            paused_run: None,
            data_layers: BTreeMap::new(),
        };

        check_cancelled(cancel)?;
        sim.rebuild_catalog_from_store()?;
        if !saved_ivs.is_empty() {
            check_cancelled(cancel)?;
            sim.load_interval(latest_iv)?;
        }
        Ok(sim)
    }

    /// Return all saved interval numbers in `SurfaceStore`.
    pub fn saved_intervals(&self) -> Vec<i64> {
        let ivs = self.surface_store.get_saved_interval_numbers();
        if ivs.is_empty() { vec![0] } else { ivs }
    }

    /// Maximum saved interval number (`0` if only initial state exists).
    pub fn max_saved_interval(&self) -> i64 {
        self.surface_store
            .get_saved_interval_numbers()
            .last()
            .copied()
            .unwrap_or(0)
    }

    /// Scrub/load all surface, subsurface, and counting state for `interval`.
    pub fn load_interval(&mut self, interval: i64) -> Result<()> {
        self.paused_run = None;
        let vars = self.surface_store.load_interval(interval, None, false)?;
        if let Some(p) = vars.get("face_elevation")
            && let Some(vals) = var_to_f64(&p.data)
            && vals.len() == self.grid.n_face
        {
            self.face_elevation = Array1::from_vec(vals);
        }
        if let Some(p) = vars.get("node_elevation")
            && let Some(vals) = var_to_f64(&p.data)
            && vals.len() == self.grid.n_node
        {
            self.node_elevation = Array1::from_vec(vals);
        } else {
            let kview = self.global_kernel_view();
            self.node_elevation = interpolate_node_elevation_from_faces(&kview)?;
        }
        if let Some(p) = vars.get("regolith_thickness")
            && let Some(vals) = var_to_f64(&p.data)
            && vals.len() == self.grid.n_face
        {
            self.regolith_thickness = Array1::from_vec(vals);
        } else {
            self.regolith_thickness = Array1::zeros(self.grid.n_face);
        }
        let (n_face, n_node) = (self.grid.n_face, self.grid.n_node);
        self.data_layers = vars
            .into_iter()
            .filter(|(name, p)| {
                !CORE_SURFACE_VARS.contains(&name.as_str())
                    && (p.shape == [n_face] || p.shape == [n_node])
            })
            .collect();

        let ragged = self.surface_store.load_ragged_interval(interval, None)?;
        if let Some(cid) = ragged.get("crater_id") {
            self.crater_tags = cid.clone();
        } else {
            self.crater_tags = RaggedFaceData::new_scalar(
                self.grid.n_face,
                RaggedDtype::U64,
                serde_json::Map::new(),
            );
        }
        if let Some(comp_rdata) = ragged
            .get(SUBSURFACE_COMPOSITION_KEY)
            .or_else(|| ragged.get(LEGACY_COMPOSITION_KEY))
        {
            let stack = CompositionStack::from_ragged_face_data(comp_rdata)?;
            self.config.subsurface.enabled = true;
            self.composition = Some(stack);
        }

        if let Some(tv) = self
            .surface_store
            .get_time_variables(Some(interval))
            .get(&interval)
        {
            if let Some(&t) = tv.get("time") {
                self.config.time_ma = t;
            }
            if let Some(&et) = tv.get("elapsed_time") {
                self.config.elapsed_time_ma = et;
            }
            if let Some(&en1) = tv.get("elapsed_n1") {
                self.config.elapsed_n1 = en1;
            }
        }
        self.config.interval = interval;

        let obs_tbl = self
            .counting_store
            .load_observed(interval)
            .unwrap_or_default();
        self.observed_craters = crater_table_to_records(&obs_tbl, &self.catalog_craters);
        let emp_tbl = self
            .counting_store
            .load_emplaced(interval)
            .unwrap_or_default();
        self.emplaced_craters = crater_table_to_records(&emp_tbl, &self.catalog_craters);
        Ok(())
    }

    fn ensure_hfield_model(&mut self) -> Result<()> {
        if self.config.morphology.model == MorphologyModelKind::RealMoon
            && self.hfield_model.is_none()
        {
            self.hfield_model = Some(Arc::new(HfieldModel::load_default()?));
        }
        Ok(())
    }

    /// Apply a uniform, spherical-cap, or spherical-polygon stratigraphic deposit onto `CompositionStack`.
    /// Returns the number of mesh faces updated.
    pub fn apply_subsurface_deposit(
        &mut self,
        deposit: &SubsurfaceDepositSpec,
        save_interval: bool,
    ) -> Result<usize> {
        self.apply_subsurface_deposit_with_cancel(deposit, save_interval, None)
    }

    /// Cancellable variant of [`Self::apply_subsurface_deposit`].
    pub fn apply_subsurface_deposit_with_cancel(
        &mut self,
        deposit: &SubsurfaceDepositSpec,
        save_interval: bool,
        cancel: Option<&AtomicBool>,
    ) -> Result<usize> {
        check_cancelled(cancel)?;
        let local_faces = self
            .local_region
            .as_ref()
            .and_then(|r| r.face_indices.as_slice());
        let (faces, _) = select_faces_and_area(
            &deposit.shape,
            self.grid.face_lon.as_slice().unwrap_or(&[]),
            self.grid.face_lat.as_slice().unwrap_or(&[]),
            self.face_area_m2.as_slice().unwrap_or(&[]),
            local_faces,
            self.config.target.radius_m,
        );
        check_cancelled(cancel)?;
        if faces.is_empty() || deposit.thickness_m <= 0.0 {
            return Ok(0);
        }

        if self.composition.is_none() {
            self.config.subsurface.enabled = true;
            let mut reg_dummy = self.regolith_thickness.clone();
            let stack = build_initial_composition(
                &self.config,
                &self.grid,
                &self.face_area_m2,
                local_faces,
                &mut reg_dummy,
            )?
            .unwrap_or_else(|| CompositionStack::new(self.grid.n_face));
            check_cancelled(cancel)?;
            self.composition = Some(stack);
        }

        if let Some(ref mut stack) = self.composition {
            push_deposit_onto_stack(stack, deposit, &faces)?;
            self.regolith_thickness = stack.regolith_thickness(0.5, None)?;
        }

        if deposit.add_to_surface_elevation {
            for &f in &faces {
                self.face_elevation[f] += deposit.thickness_m;
            }
            let kview = self.global_kernel_view();
            self.node_elevation = interpolate_node_elevation_from_faces(&kview)?;
        }

        if save_interval {
            let next_iv = self.max_saved_interval() + 1;
            self.config.interval = next_iv;
            self.emplaced_craters.clear();
            self.retally_observed()?;
            self.persist_current_interval(next_iv)?;
        }
        Ok(faces.len())
    }

    /// Sample the rasters of `spec` onto the faces (and, for elevation, the nodes) in its region and
    /// write them to elevation or a data layer, optionally saving the result as a new interval.
    /// Returns the number of mesh points that received data; when none did, nothing changes and
    /// no interval is saved.
    pub fn apply_raster(&mut self, spec: &RasterApplySpec, save_interval: bool) -> Result<usize> {
        self.apply_raster_with_cancel(spec, save_interval, None)
    }

    /// Cancellable variant of [`Self::apply_raster`]: nothing changes unless every raster is read.
    pub fn apply_raster_with_cancel(
        &mut self,
        spec: &RasterApplySpec,
        save_interval: bool,
        cancel: Option<&AtomicBool>,
    ) -> Result<usize> {
        check_cancelled(cancel)?;
        let sources: Vec<&str> = spec
            .sources
            .iter()
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .collect();
        if sources.is_empty() {
            return Err(CratermakerError::InvalidInput(
                "No raster file or URL was given.".into(),
            ));
        }
        if let RasterTarget::DataLayer { name, .. } = &spec.target {
            validate_layer_name(name)?;
        }
        let local_faces = self
            .local_region
            .as_ref()
            .and_then(|r| r.face_indices.as_slice());
        let (faces, _) = select_faces_and_area(
            &spec.region,
            self.grid.face_lon.as_slice().unwrap_or(&[]),
            self.grid.face_lat.as_slice().unwrap_or(&[]),
            self.face_area_m2.as_slice().unwrap_or(&[]),
            local_faces,
            self.config.target.radius_m,
        );
        if faces.is_empty() {
            return Ok(0);
        }

        let sample = |lons: &[f64], lats: &[f64], quantity: RasterQuantity| -> Result<Vec<f64>> {
            let mut out = vec![f64::NAN; lons.len()];
            for src in &sources {
                let vals = sample_raster(
                    src,
                    lons,
                    lats,
                    &self.config.target.name,
                    self.config.target.radius_m,
                    quantity,
                    spec.resampling_order,
                    cancel,
                )?;
                for (o, v) in out.iter_mut().zip(vals) {
                    if v.is_finite() {
                        *o = v;
                    }
                }
            }
            Ok(out)
        };
        let coords = |ids: &[usize], lon: &Array1<f64>, lat: &Array1<f64>| {
            let lons: Vec<f64> = ids.iter().map(|&i| lon[i]).collect();
            let lats: Vec<f64> = ids.iter().map(|&i| lat[i]).collect();
            (lons, lats)
        };

        let mut n_updated = 0;
        match &spec.target {
            RasterTarget::Elevation => {
                let nodes = nodes_of_faces(&self.grid, &faces);
                let (lons, lats) = coords(&faces, &self.grid.face_lon, &self.grid.face_lat);
                let face_vals = sample(&lons, &lats, RasterQuantity::Elevation)?;
                let (lons, lats) = coords(&nodes, &self.grid.node_lon, &self.grid.node_lat);
                let node_vals = sample(&lons, &lats, RasterQuantity::Elevation)?;
                if !face_vals.iter().chain(&node_vals).any(|v| v.is_finite()) {
                    return Ok(0);
                }
                n_updated +=
                    merge_values(&mut self.face_elevation, &faces, &face_vals, spec.overwrite);
                n_updated +=
                    merge_values(&mut self.node_elevation, &nodes, &node_vals, spec.overwrite);
            }
            RasterTarget::DataLayer {
                name,
                long_name,
                units,
            } => {
                let on_nodes = self.data_layers.get(name).is_some_and(|l| {
                    l.shape == [self.grid.n_node] && self.grid.n_node != self.grid.n_face
                });
                let (ids, lons, lats) = if on_nodes {
                    let nodes = nodes_of_faces(&self.grid, &faces);
                    let (lons, lats) = coords(&nodes, &self.grid.node_lon, &self.grid.node_lat);
                    (nodes, lons, lats)
                } else {
                    let (lons, lats) = coords(&faces, &self.grid.face_lon, &self.grid.face_lat);
                    (faces.clone(), lons, lats)
                };
                let vals = sample(&lons, &lats, RasterQuantity::Data)?;
                if !vals.iter().any(|v| v.is_finite()) {
                    return Ok(0);
                }
                let layer = self.data_layers.entry(name.clone()).or_insert_with(|| {
                    let mut attrs = serde_json::Map::new();
                    if let Some(ln) = long_name.as_deref().filter(|s| !s.trim().is_empty()) {
                        attrs.insert("long_name".into(), ln.trim().into());
                    }
                    if let Some(u) = units.as_deref().filter(|s| !s.trim().is_empty()) {
                        attrs.insert("units".into(), u.trim().into());
                    }
                    VarPayload {
                        dims: vec!["n_face".to_string()],
                        shape: vec![self.grid.n_face],
                        attrs,
                        data: VarData::F64(vec![0.0; self.grid.n_face]),
                    }
                });
                let mut current = Array1::from_vec(var_to_f64(&layer.data).unwrap_or_default());
                n_updated += merge_values(&mut current, &ids, &vals, spec.overwrite);
                layer.data = VarData::F64(current.to_vec());
            }
        }

        if save_interval {
            let next_iv = self.max_saved_interval() + 1;
            self.config.interval = next_iv;
            self.emplaced_craters.clear();
            self.retally_observed()?;
            self.persist_current_interval(next_iv)?;
        }
        Ok(n_updated)
    }

    /// Manually emplace a single crater on the mesh, update subsurface & crater counting,
    /// and optionally save as a new interval.
    pub fn emplace_crater(
        &mut self,
        spec: &ManualCraterSpec,
        save_as_new_interval: bool,
    ) -> Result<Option<SimCraterRecord>> {
        self.emplace_crater_with_cancel(spec, save_as_new_interval, None)
    }

    /// Cancellable variant of [`Self::emplace_crater`]: if cancelled mid-formation, leaves surface
    /// elevations, subsurface stratigraphy, crater tags, and RNG state completely untouched.
    pub fn emplace_crater_with_cancel(
        &mut self,
        spec: &ManualCraterSpec,
        save_as_new_interval: bool,
        cancel: Option<&AtomicBool>,
    ) -> Result<Option<SimCraterRecord>> {
        check_cancelled(cancel)?;
        self.ensure_hfield_model()?;
        let rng_before = self.rng.clone();
        let impact_model = build_impact_model(&self.config)?;
        let given = Given {
            velocity: spec.velocity_m_s,
            angle: spec.angle_deg,
            direction: spec.direction_deg,
            morphology_type: spec
                .morphology_override
                .as_deref()
                .and_then(|s| MorphologyType::parse(s).ok()),
        };
        let (kind, size) = if let Some(pd) = spec.projectile_diameter_m {
            (SizeKind::Projectile, pd)
        } else {
            (SizeKind::Final, spec.diameter_m.unwrap_or(20_000.0))
        };
        let impact = impact_model.sample(&mut self.rng, kind, size, &given)?;
        let realmoon = self.config.morphology.model == MorphologyModelKind::RealMoon
            && self.hfield_model.is_some();
        let dtr = impact_model.final_scaling.transition_nominal;
        let settings = MorphometrySettings {
            valid_d_min: VALID_DIAMETER_MIN,
            valid_d_max: VALID_DIAMETER_MAX,
            compute_nominal: !impact_model.monte_carlo,
            conserve_volume: self.config.morphology.conserve_volume,
            peak_in_profile: !realmoon,
            ejecta_truncation: 20.0,
            transition_diameter: dtr,
        };
        let morph_seed = if impact_model.monte_carlo {
            rng_integer(&mut self.rng, 0, 1i128 << 63)? as u64
        } else {
            0
        };
        let mtype_str = impact.morphology_type.as_str();
        let morph = sample_basicmoon_morphometry(
            impact.diameter,
            mtype_str,
            &settings,
            &MorphometryOverrides::default(),
            morph_seed,
        );
        let peak = if realmoon {
            Some(sample_realmoon_peak_scaled(
                &mut self.rng,
                impact.diameter,
                dtr,
                mtype_str,
                &morph,
                impact_model.monte_carlo,
                &RealMoonPeakGiven::default(),
            )?)
        } else {
            None
        };

        let age = spec.age_ma.or(Some(self.config.time_ma));
        let formed = match self.form_single_sampled_crater(
            (spec.lon_deg, spec.lat_deg),
            &impact,
            &morph,
            peak.as_ref(),
            age,
            spec.name.as_deref(),
            cancel,
        ) {
            Ok(f) => f,
            Err(e) => {
                self.rng = rng_before;
                return Err(e);
            }
        };

        if let Some(ref rec) = formed {
            self.catalog_craters.insert(rec.id, rec.clone());
            self.retally_observed()?;
            if save_as_new_interval {
                let next_iv = self.max_saved_interval() + 1;
                self.config.interval = next_iv;
                self.emplaced_craters = vec![rec.clone()];
                self.persist_current_interval(next_iv)?;
            } else {
                self.emplaced_craters.push(rec.clone());
            }
        }
        Ok(formed)
    }

    /// Populate and form craters across a single interval `[time_start_ma, time_end_ma]`,
    /// supporting cancellation (pausing with state preserved in memory) and live intra-interval callbacks.
    pub fn populate_interval(
        &mut self,
        time_start_ma: f64,
        time_end_ma: f64,
        max_craters: Option<usize>,
        cancel: Option<&AtomicBool>,
        on_progress: Option<ProgressCallback<'_>>,
    ) -> Result<IntervalSummary> {
        self.populate_interval_with_options(
            time_start_ma,
            time_end_ma,
            max_craters,
            true,
            cancel,
            on_progress,
        )
    }

    /// Populate and form craters across `[time_start_ma, time_end_ma]` with explicit `track_chronology`
    /// (`true` for `Run`, `false` for `Populate` draws that advance `interval` without overwriting `time_ma`).
    /// When `cancel` triggers mid-interval, all formed craters are retained in memory and the remaining
    /// craters are saved into [`Self::paused_run`] so execution can resume cleanly.
    pub fn populate_interval_with_options(
        &mut self,
        time_start_ma: f64,
        time_end_ma: f64,
        max_craters: Option<usize>,
        track_chronology: bool,
        cancel: Option<&AtomicBool>,
        on_progress: Option<ProgressCallback<'_>>,
    ) -> Result<IntervalSummary> {
        self.paused_run = None;
        if self.config.interval < self.max_saved_interval() {
            self.truncate_after(self.config.interval)?;
        }
        if cancel.is_some_and(|f| f.load(Ordering::Relaxed)) {
            return Ok(IntervalSummary {
                interval: self.config.interval,
                time_start_ma,
                time_end_ma,
                emplaced_count: 0,
                observed_count: self.observed_craters.len(),
                subpixel_applied: false,
                cancelled: true,
            });
        }
        self.ensure_hfield_model()?;

        let prod_model = self
            .config
            .production
            .build_model(&self.config.target.name, self.config.target.radius_m)?;
        let impact_model = build_impact_model(&self.config)?;

        let min_pix = self.min_face_area_m2.sqrt().max(1.0);
        let body_r = self.config.target.radius_m;

        let d_min_crater = self
            .config
            .smallest_crater
            .unwrap_or(2.0 * min_pix)
            .max(1.0);
        let d_max_crater = self
            .config
            .largest_crater
            .unwrap_or(2.0 * body_r)
            .max(d_min_crater * 1.05);

        let realmoon = self.config.morphology.model == MorphologyModelKind::RealMoon
            && self.hfield_model.is_some();
        let dtr = impact_model.final_scaling.transition_nominal;
        let morph_settings = MorphometrySettings {
            valid_d_min: VALID_DIAMETER_MIN,
            valid_d_max: VALID_DIAMETER_MAX,
            compute_nominal: !impact_model.monte_carlo,
            conserve_volume: self.config.morphology.conserve_volume,
            peak_in_profile: !realmoon,
            ejecta_truncation: 20.0,
            transition_diameter: dtr,
        };

        let zones: Vec<ProtectedZone> = self
            .config
            .production
            .protected_zones
            .iter()
            .copied()
            .map(ProtectedZone::from)
            .collect();

        // Resolve any Quasi-Monte Carlo craters falling within `[time_end_ma, time_start_ma]`
        let has_quasimc = !self.config.production.quasimc_craters.is_empty();
        let mut qmc_specs: Vec<QueuedCraterSpec> = Vec::new();
        if has_quasimc {
            let needs_solve = self
                .solved_quasimc
                .as_ref()
                .is_none_or(|(entries, _)| entries != &self.config.production.quasimc_craters);
            if needs_solve {
                let records: Vec<_> = self
                    .config
                    .production
                    .quasimc_craters
                    .iter()
                    .map(|e| e.to_record())
                    .collect();
                let ages = solve_quasimc_times_model(&mut self.rng, &prod_model, &records)?;
                self.solved_quasimc = Some((self.config.production.quasimc_craters.clone(), ages));
            }
            let active_qmc: Vec<(QuasiMcEntry, f64)> = self
                .solved_quasimc
                .as_ref()
                .map(|(entries, ages)| {
                    entries
                        .iter()
                        .zip(ages.iter())
                        .filter(|&(_, &age)| age <= time_start_ma && age > time_end_ma)
                        .map(|(entry, &age)| (entry.clone(), age))
                        .collect()
                })
                .unwrap_or_default();

            let given = Given::default();
            for (entry, age) in active_qmc {
                let impact = impact_model.sample(
                    &mut self.rng,
                    SizeKind::Final,
                    entry.diameter_m,
                    &given,
                )?;
                let mseed = if impact_model.monte_carlo {
                    rng_integer(&mut self.rng, 0, 1i128 << 63)? as u64
                } else {
                    0
                };
                let mtype_str = impact.morphology_type.as_str();
                let morph = sample_basicmoon_morphometry(
                    impact.diameter,
                    mtype_str,
                    &morph_settings,
                    &MorphometryOverrides::default(),
                    mseed,
                );
                let peak = if realmoon {
                    Some(sample_realmoon_peak_scaled(
                        &mut self.rng,
                        impact.diameter,
                        dtr,
                        mtype_str,
                        &morph,
                        impact_model.monte_carlo,
                        &RealMoonPeakGiven::default(),
                    )?)
                } else {
                    None
                };
                let nc = NewCrater {
                    impact,
                    morphometry: morph,
                    peak,
                };
                let mut spec =
                    QueuedCraterSpec::from_sampled(entry.lon_deg, entry.lat_deg, Some(age), &nc)?;
                spec.name = Some(entry.name);
                spec.production_sequence = entry.sequence;
                spec.production_time = entry.time_ma.map(|t| (t, entry.time_stdev_ma));
                spec.production_nd = entry
                    .prod_d_m
                    .zip(entry.prod_n_si)
                    .map(|(d, n)| (d, n, entry.prod_n_stdev_si));
                qmc_specs.push(spec);
            }
        }

        let queue = sample_interval_population_binned(
            &mut self.rng,
            &self.grid,
            &self.face_bins,
            self.face_area_m2.as_slice().unwrap_or(&[]),
            body_r,
            &prod_model,
            &impact_model,
            &morph_settings,
            realmoon,
            time_start_ma,
            time_end_ma,
            d_min_crater,
            d_max_crater,
            None,
            None,
            d_min_crater,
            d_max_crater,
            &zones,
            &qmc_specs,
            has_quasimc,
            max_craters,
            cancel,
        )?;

        let next_interval = self.config.interval + 1;
        let state = PausedIntervalState {
            next_interval,
            time_start_ma,
            time_end_ma,
            subpixel_applied: false,
            track_chronology,
            queue,
            next_step_idx: 0,
            cursor_time_ma: Some(time_start_ma),
            kdiff_bins: vec![0.0_f64; self.face_bins.bin_indices.len()],
            emplaced_so_far: Vec::new(),
        };
        self.execute_interval_state(state, cancel, on_progress)
    }

    /// Return `true` if there is an active paused simulation/population checkpoint in memory.
    pub fn has_paused_run(&self) -> bool {
        self.paused_run
            .as_ref()
            .is_some_and(|p| p.active_interval.is_some() || !p.remaining_intervals.is_empty())
    }

    /// Return `(craters_done_in_active_iv, total_craters_in_active_iv, remaining_intervals)` if paused.
    pub fn paused_status_counts(&self) -> Option<(usize, usize, usize)> {
        let p = self.paused_run.as_ref()?;
        if !self.has_paused_run() {
            return None;
        }
        if let Some(ref iv) = p.active_interval {
            Some((
                iv.next_step_idx,
                iv.queue.len(),
                p.remaining_intervals.len() + 1,
            ))
        } else {
            Some((0, 0, p.remaining_intervals.len()))
        }
    }

    /// Discard any paused mid-interval craters and restore the last cleanly saved interval from disk.
    pub fn discard_paused_run(&mut self) -> Result<()> {
        if self.paused_run.take().is_some() {
            let saved_iv = self.config.interval.min(self.max_saved_interval());
            self.rebuild_catalog_from_store()?;
            self.load_interval(saved_iv)?;
        }
        Ok(())
    }

    /// Resume the currently paused partial interval (if any), leaving `remaining_intervals` intact
    /// until all craters in the active interval complete.
    pub fn resume_active_paused_interval(
        &mut self,
        cancel: Option<&AtomicBool>,
        on_progress: Option<ProgressCallback<'_>>,
    ) -> Result<Option<IntervalSummary>> {
        let Some(mut paused) = self.paused_run.take() else {
            return Ok(None);
        };
        let Some(active_state) = paused.active_interval.take() else {
            if !paused.remaining_intervals.is_empty() {
                self.paused_run = Some(paused);
            }
            return Ok(None);
        };
        let remaining_intervals = paused.remaining_intervals;
        let track_chronology = paused.track_chronology;
        let summary = self.execute_interval_state(active_state, cancel, on_progress)?;
        if summary.cancelled {
            if let Some(ref mut p) = self.paused_run {
                p.remaining_intervals = remaining_intervals;
                p.track_chronology = track_chronology;
            }
        } else if !remaining_intervals.is_empty() {
            self.paused_run = Some(PausedRunState {
                active_interval: None,
                remaining_intervals,
                track_chronology,
            });
        }
        Ok(Some(summary))
    }

    fn execute_interval_state(
        &mut self,
        mut state: PausedIntervalState,
        cancel: Option<&AtomicBool>,
        on_progress: Option<ProgressCallback<'_>>,
    ) -> Result<IntervalSummary> {
        self.ensure_hfield_model()?;
        let body_r = self.config.target.radius_m;
        let prod_model = self
            .config
            .production
            .build_model(&self.config.target.name, body_r)?;
        let impact_model = build_impact_model(&self.config)?;
        let realmoon = self.config.morphology.model == MorphologyModelKind::RealMoon
            && self.hfield_model.is_some();
        let dtr = impact_model.final_scaling.transition_nominal;
        let morph_settings = MorphometrySettings {
            valid_d_min: VALID_DIAMETER_MIN,
            valid_d_max: VALID_DIAMETER_MAX,
            compute_nominal: !impact_model.monte_carlo,
            conserve_volume: self.config.morphology.conserve_volume,
            peak_in_profile: !realmoon,
            ejecta_truncation: 20.0,
            transition_diameter: dtr,
        };

        let _ = self.diffusion_topology.get_or_init(|| {
            DiffusionTopology::new(&make_global_kernel_view(
                &self.grid,
                &self.face_area_m2,
                &self.face_elevation,
                &self.edge_length_m,
                &self.edge_face_distance_m,
            ))
        });
        let global_topo = self
            .diffusion_topology
            .get()
            .expect("diffusion topology initialized");

        let deg_params = self.config.morphology.degradation_params();
        let poisson_plan_opt = if self.config.morphology.do_subpixel_degradation
            && let Some(ref comp) = self.composition
            && comp.n_materials() > 0
        {
            Some(PoissonMixingPlan::build(
                self.face_bins.bin_indices_usize.clone(),
                &self.face_bins.bin_max_sizes,
                self.face_bins.smallest_length_m,
                body_r,
                0.1,
                comp.secondary_mixing_factor > 0.0,
                comp.secondary_mixing_factor,
                &comp.secondary_mixing_params,
                &deg_params,
                None,
                None,
            ))
        } else {
            None
        };

        let mut subpixel_runner = if self.config.morphology.do_subpixel_degradation {
            Some(SubpixelDegradationRunner::new(
                &self.face_bins,
                &prod_model,
                &impact_model,
                &deg_params,
                poisson_plan_opt.as_ref(),
                Some(state.kdiff_bins.clone()),
                self.config.morphology.diffusion_model,
            )?)
        } else {
            None
        };

        let depth_model = DepthCountModel {
            d_over_d_cutoff: self.config.counting.d_over_d_cutoff,
            kv1: None,
            gamma: self.config.morphology.deg_gamma,
            transition_diameter: dtr,
        };

        let prev_observed = self.observed_craters.clone();
        let mut counting_state_opt = if self.config.counting.enabled {
            let mut obs_map =
                FxHashMap::with_capacity_and_hasher(prev_observed.len(), Default::default());
            for (idx, rec) in prev_observed.iter().enumerate() {
                let init_d_over_d = rec
                    .initial_morphometry
                    .map(|bm| (bm.rim_height - bm.floor_elevation).max(0.0) / rec.diameter)
                    .or_else(|| rec.depth.filter(|&d| d > 0.0).map(|d| d / rec.diameter));
                let ctype = if rec.morphology_type == "simple" {
                    CountedType::Simple
                } else {
                    CountedType::NonSimple
                };
                obs_map.insert(
                    rec.id,
                    BatchObservedEntry {
                        tally_spec: TallyExecutionCrater {
                            id: rec.id,
                            lon_deg: rec.longitude,
                            lat_deg: rec.latitude,
                            radius: 0.5 * rec.diameter,
                            diameter: rec.diameter,
                            multiring: rec.morphology_type == "multiring",
                            initial_d_over_d: init_d_over_d,
                            morphology: ctype,
                            measured_d_scale: 1.0,
                        },
                        origin: BatchObservedOrigin::PreExisting(idx),
                        measured_radius: rec.measured_diameter.map(|d| 0.5 * d),
                        measured_rim_height: None,
                        measured_floor_elevation: None,
                        degradation_state: rec.degradation_state,
                    },
                );
            }
            Some(BatchCountingState {
                save_observed: self.config.counting.save_observed,
                save_emplaced: self.config.counting.save_emplaced,
                count_superdomain: self.config.counting.count_superdomain,
                has_superdomain_tags: self.config.counting.count_superdomain,
                is_local_face: self.local_face_mask.as_deref(),
                local_face_indices: self.local_region.as_ref().map(|r| r.face_indices.view()),
                prune_faces: self.local_face_indices_usize.as_deref(),
                depth_model: Some(&depth_model),
                observed: obs_map,
                tagged_faces: FxHashMap::default(),
                tally_cadence: DEFAULT_TALLY_CADENCE,
            })
        } else {
            None
        };

        let local_loc = matches!(
            self.config.surface.model,
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface
        )
        .then_some(self.config.surface.local_location);
        let critical_slope = self.config.morphology.do_slope_collapse.then(|| {
            self.config
                .morphology
                .critical_slope_angle_deg
                .to_radians()
                .tan()
        });
        let total = state.queue.len();
        let max_batch_size = if on_progress.is_some() {
            if total <= 32 { Some(2) } else { Some(64) }
        } else {
            None
        };

        let batch_cfg = BatchQueueConfig {
            body_radius_m: body_r,
            local_location_deg: local_loc,
            ejecta_truncation: None,
            do_rays: self.config.morphology.do_rays,
            conserve_volume: self.config.morphology.conserve_volume,
            critical_slope,
            regolith_sources: self.config.morphology.regolith_sources(),
            degradation_params: deg_params,
            ray_params: self.config.morphology.ray_params(),
            ejecta_soften_factor: self.config.morphology.ejecta_soften_factor,
            diffusion_model: self.config.morphology.diffusion_model,
            hfield_model: realmoon.then_some(self.hfield_model.as_deref()).flatten(),
            hfield_pix: None,
            impact_model: &impact_model,
            morph_settings,
            prod_model: Some(&prod_model),
            subpixel_time_start: Some(state.time_start_ma),
            subpixel_time_end: Some(state.time_end_ma),
            max_batch_size,
        };

        let next_iv = state.next_interval;
        let t_end = state.time_end_ma;
        let face_elev_slice = self.face_elevation.as_slice_mut().ok_or_else(|| {
            CratermakerError::DimensionMismatch("face_elevation must be contiguous".into())
        })?;
        let node_elev_slice = self.node_elevation.as_slice_mut().ok_or_else(|| {
            CratermakerError::DimensionMismatch("node_elevation must be contiguous".into())
        })?;
        let reg_slice = self.regolith_thickness.as_slice_mut().ok_or_else(|| {
            CratermakerError::DimensionMismatch("regolith_thickness must be contiguous".into())
        })?;

        let outcome = if let Some(cb) = on_progress {
            let mut batch_cb = |done: usize, tot: usize, last_d: f64, fe: &[f64], ne: &[f64]| {
                let prog = SimulationProgress {
                    interval: next_iv,
                    crater_index: done,
                    total_craters: tot,
                    time_ma: t_end,
                    last_diameter_m: last_d,
                };
                cb(&prog, fe, ne);
            };
            execute_crater_queue_batch(
                &mut self.rng,
                &self.grid,
                &self.face_kdtree,
                &self.face_bins,
                &self.face_area_m2,
                &self.edge_length_m,
                &self.edge_face_distance_m,
                global_topo,
                &mut state.queue,
                state.next_step_idx,
                state.cursor_time_ma,
                &batch_cfg,
                subpixel_runner.as_mut(),
                face_elev_slice,
                node_elev_slice,
                reg_slice,
                self.composition.as_mut(),
                counting_state_opt.as_mut(),
                self.config
                    .counting
                    .enabled
                    .then_some(&mut self.crater_tags),
                cancel,
                Some(&mut batch_cb),
            )?
        } else {
            execute_crater_queue_batch(
                &mut self.rng,
                &self.grid,
                &self.face_kdtree,
                &self.face_bins,
                &self.face_area_m2,
                &self.edge_length_m,
                &self.edge_face_distance_m,
                global_topo,
                &mut state.queue,
                state.next_step_idx,
                state.cursor_time_ma,
                &batch_cfg,
                subpixel_runner.as_mut(),
                face_elev_slice,
                node_elev_slice,
                reg_slice,
                self.composition.as_mut(),
                counting_state_opt.as_mut(),
                self.config
                    .counting
                    .enabled
                    .then_some(&mut self.crater_tags),
                cancel,
                None,
            )?
        };

        let mut batch_records = Vec::with_capacity(outcome.emplaced.len());
        for emp in &outcome.emplaced {
            let rec = emp.to_sim_crater_record();
            self.catalog_craters.insert(rec.id, rec.clone());
            state.emplaced_so_far.push(rec.clone());
            batch_records.push(rec);
        }

        if let Some(ref mut cnt) = counting_state_opt {
            if !cnt.save_observed {
                self.observed_craters.clear();
            } else {
                if outcome.cancelled {
                    cnt.run_tally_pass(
                        &self.grid,
                        self.face_elevation.as_slice().unwrap_or(&[]),
                        &self.face_area_m2,
                        &mut self.crater_tags,
                        body_r,
                        None,
                    )?;
                }
                let mut surviving = Vec::with_capacity(cnt.observed.len());
                for entry in cnt.observed.values() {
                    let mut rec = match entry.origin {
                        BatchObservedOrigin::PreExisting(idx) => prev_observed[idx].clone(),
                        BatchObservedOrigin::NewlyEmplaced(idx) => batch_records[idx].clone(),
                    };
                    if let Some(mr) = entry.measured_radius {
                        rec.measured_longitude = Some(rec.longitude);
                        rec.measured_latitude = Some(rec.latitude);
                        rec.measured_diameter = Some(2.0 * mr);
                        rec.measured_semimajor_axis = Some(mr);
                        rec.measured_semiminor_axis = Some(mr);
                        rec.measured_orientation = Some(rec.orientation.rem_euclid(360.0));
                    }
                    if let (Some(rh), Some(fe)) =
                        (entry.measured_rim_height, entry.measured_floor_elevation)
                    {
                        rec.depth = Some((rh - fe).max(0.0));
                    }
                    if let Some(kd) = entry.degradation_state {
                        rec.degradation_state = Some(kd);
                    }
                    surviving.push(rec);
                }
                surviving.sort_unstable_by_key(|r| r.id);
                self.observed_craters = surviving;
            }
        } else {
            self.observed_craters.clear();
        }

        let time_start_ma = state.time_start_ma;
        let time_end_ma = state.time_end_ma;
        let subpixel_applied = state.subpixel_applied || outcome.subpixel_applied;
        let cancelled = outcome.cancelled;

        if cancelled {
            state.next_step_idx = outcome.next_queue_idx;
            state.cursor_time_ma = outcome.cursor_time_ma;
            state.subpixel_applied = subpixel_applied;
            if let Some(ref sub) = subpixel_runner {
                state.kdiff_bins = sub.kdiff_bins.clone();
            }
            self.emplaced_craters = state.emplaced_so_far.clone();
            let track_chronology = state.track_chronology;
            self.paused_run = Some(PausedRunState {
                active_interval: Some(state),
                remaining_intervals: Vec::new(),
                track_chronology,
            });
        } else {
            let dt = (time_start_ma - time_end_ma).max(0.0);
            let dn1_m2 = prod_model
                .function(DSTD_M, time_start_ma, time_end_ma)
                .max(0.0);
            self.config.interval = state.next_interval;
            if state.track_chronology {
                self.config.time_ma = time_end_ma;
                self.config.elapsed_time_ma += dt;
                self.config.elapsed_n1 += dn1_m2 * 1.0e12;
            }
            self.config.rng_state = Some(get_state(&self.rng));
            self.emplaced_craters = state.emplaced_so_far;
            self.persist_current_interval(state.next_interval)?;
        }

        Ok(IntervalSummary {
            interval: self.config.interval,
            time_start_ma,
            time_end_ma,
            emplaced_count: self.emplaced_craters.len(),
            observed_count: self.observed_craters.len(),
            subpixel_applied,
            cancelled,
        })
    }

    /// Sample and emplace a single stochastic crater from the configured production & projectile models.
    pub fn step_single_sampled_crater(
        &mut self,
        schedule: &RunScheduleSpec,
    ) -> Result<Option<SimCraterRecord>> {
        self.step_single_sampled_crater_with_cancel(schedule, None)
    }

    /// Cancellable variant of [`Self::step_single_sampled_crater`].
    pub fn step_single_sampled_crater_with_cancel(
        &mut self,
        schedule: &RunScheduleSpec,
        cancel: Option<&AtomicBool>,
    ) -> Result<Option<SimCraterRecord>> {
        check_cancelled(cancel)?;
        let rng_before = self.rng.clone();
        let min_pix = self.min_face_area_m2.sqrt().max(1.0);
        let d_lo = self
            .config
            .smallest_crater
            .unwrap_or(2.5 * min_pix)
            .max(1.0);
        let d_hi = self
            .config
            .largest_crater
            .unwrap_or((0.35 * self.config.target.radius_m).max(d_lo * 4.0))
            .max(d_lo * 1.2);
        let prod_model = self
            .config
            .production
            .build_model(&self.config.target.name, self.config.target.radius_m)?;

        let t0 = schedule.time_start_ma.max(100.0);
        let mut d_grid = Vec::with_capacity(64);
        for k in 0..64 {
            let frac = (k as f64) / 63.0;
            d_grid.push(d_lo * (d_hi / d_lo).powf(frac));
        }
        let c_vals: Vec<f64> = d_grid
            .iter()
            .map(|&d| prod_model.function(d, t0, 0.0).max(0.0))
            .collect();
        let sampled_size = crate::montecarlo::sample_diameters(&mut self.rng, &d_grid, &c_vals, 1)?
            .into_iter()
            .next()
            .unwrap_or(d_lo * 2.0);

        let chosen_face = if let Some(ref reg) = self.local_region
            && !reg.face_indices.is_empty()
        {
            let lf: Vec<usize> = reg
                .face_indices
                .iter()
                .filter_map(|&i| (i >= 0 && (i as usize) < self.grid.n_face).then_some(i as usize))
                .collect();
            let w: Vec<f64> = lf.iter().map(|&f| self.face_area_m2[f]).collect();
            let dist = WeightedIndex::new(&w).map_err(|e| {
                CratermakerError::InvalidInput(format!("Invalid local face weights: {e}"))
            })?;
            lf[dist.sample(&mut self.rng)]
        } else {
            self.face_area_sampler.sample(&mut self.rng)
        };
        let (lons, lats) = random_locations_on_faces(
            &mut self.rng,
            self.grid.face_node_connectivity.view(),
            self.grid.node_x.as_slice().unwrap_or(&[]),
            self.grid.node_y.as_slice().unwrap_or(&[]),
            self.grid.node_z.as_slice().unwrap_or(&[]),
            &[chosen_face],
        )?;

        let spec = if prod_model.generator_kind() == GeneratorType::Projectile {
            ManualCraterSpec {
                lon_deg: lons[0],
                lat_deg: lats[0],
                diameter_m: None,
                projectile_diameter_m: Some(sampled_size),
                ..ManualCraterSpec::default()
            }
        } else {
            ManualCraterSpec {
                lon_deg: lons[0],
                lat_deg: lats[0],
                diameter_m: Some(sampled_size),
                projectile_diameter_m: None,
                ..ManualCraterSpec::default()
            }
        };
        match self.emplace_crater_with_cancel(&spec, true, cancel) {
            Ok(res) => Ok(res),
            Err(e) => {
                self.rng = rng_before;
                Err(e)
            }
        }
    }

    /// Reset all craters, counting records, and subsurface history back to pristine Interval 0
    /// while preserving `grid.zarr`.
    pub fn reset_keep_grid(&mut self) -> Result<()> {
        self.paused_run = None;
        self.solved_quasimc = None;
        self.surface_store.truncate_from(1)?;
        self.counting_store.truncate_from(1)?;
        self.catalog_craters.clear();
        self.observed_craters.clear();
        self.emplaced_craters.clear();
        self.rng = new_rng(self.config.seed, 0);
        self.config.rng_state = Some(get_state(&self.rng));
        self.config.interval = 0;
        self.config.elapsed_time_ma = 0.0;
        self.config.elapsed_n1 = 0.0;
        self.load_interval(0)?;
        self.config.save_yaml_file(&self.config.sim_dir)?;
        Ok(())
    }

    /// Destructively truncate all saved intervals `> interval` and load `interval` as the active state.
    pub fn truncate_after(&mut self, interval: i64) -> Result<()> {
        self.paused_run = None;
        self.solved_quasimc = None;
        let cut = interval + 1;
        self.surface_store.truncate_from(cut)?;
        self.counting_store.truncate_from(cut)?;
        self.rebuild_catalog_from_store()?;
        self.load_interval(interval)?;
        self.config.rng_state = Some(get_state(&self.rng));
        self.config.save_yaml_file(&self.config.sim_dir)?;
        Ok(())
    }

    /// Fork intervals `0 ..= interval` into a new `new_sim_dir` without modifying the current `sim_dir`.
    pub fn branch_to_dir(&mut self, interval: i64, new_sim_dir: &Path) -> Result<Self> {
        self.counting_store.flush()?;
        self.config.save_yaml_file(&self.config.sim_dir)?;
        copy_dir_recursive(&self.config.sim_dir, new_sim_dir)?;
        let mut branched = Self::open(new_sim_dir)?;
        if interval < branched.max_saved_interval() {
            branched.truncate_after(interval)?;
        } else {
            branched.load_interval(interval)?;
            branched.config.save_yaml_file(new_sim_dir)?;
        }
        Ok(branched)
    }

    // ---- Internal helpers ----

    fn global_kernel_view(&self) -> LocalSurfaceView<'_> {
        make_global_kernel_view(
            &self.grid,
            &self.face_area_m2,
            &self.face_elevation,
            &self.edge_length_m,
            &self.edge_face_distance_m,
        )
    }

    fn composition_transport_config(&self) -> Option<CraterTransportConfig> {
        let comp = self.composition.as_ref()?;
        Some(CraterTransportConfig {
            n_materials: comp.n_materials(),
            merge_tolerance: comp.merge_tolerance,
            min_layer_thickness: comp.min_layer_thickness,
            max_layers_per_face: comp.max_layers_per_face,
            transport_mode: comp.transport_mode,
            secondary_mixing_factor: comp.secondary_mixing_factor,
            secondary_mixing_params: comp.secondary_mixing_params,
            age_bin_config: comp.age_bin_config,
            glass_productions: comp.glass_productions.clone(),
            ejecta_material_id: comp.ejecta_material_id,
            breccia_material_id: comp.breccia_material_id,
            ejecta_track_age: comp
                .ejecta_material_id
                .and_then(|id| comp.materials.get(id))
                .is_some_and(|m| m.track_age),
            breccia_track_age: comp
                .breccia_material_id
                .and_then(|id| comp.materials.get(id))
                .is_some_and(|m| m.track_age),
        })
    }

    #[allow(clippy::too_many_arguments)]
    fn form_single_sampled_crater(
        &mut self,
        location: (f64, f64),
        impact: &crate::impact::Impact,
        morph: &crate::morphology::basicmoon::SampledBasicMoonMorphometry,
        peak: Option<&crate::morphology::basicmoon::RealMoonPeak>,
        age_ma: Option<f64>,
        name: Option<&str>,
        cancel: Option<&AtomicBool>,
    ) -> Result<Option<SimCraterRecord>> {
        check_cancelled(cancel)?;
        let mtype_str = impact.morphology_type.as_str();
        let mut bm_crater = morph.crater(impact.diameter, mtype_str);
        bm_crater.transient_radius = Some(0.5 * impact.transient_diameter);
        if let Some(pk) = peak {
            bm_crater.peak_height = pk.peak_height;
            bm_crater.peak_center_distance = pk.peak_center_distance;
            bm_crater.peak_center_bearing = pk.peak_center_bearing;
            bm_crater.peak_elongation = pk.peak_elongation;
            bm_crater.peak_elongation_bearing = pk.peak_elongation_bearing;
            bm_crater.peak_seed = pk.peak_seed;
        }

        let deg_params = self.config.morphology.degradation_params();
        let body_r = self.config.target.radius_m;
        let antipode = PI * body_r;
        let lower_r = (bm_crater.radius * 1.0001).min(antipode);
        let center_face = self
            .face_kdtree
            .query_nearest(location.0, location.1)
            .max(0) as usize;
        let min_area = self.min_face_area_m2;

        let r_reach = rmax_with_degradation(
            &bm_crater,
            1e-3,
            true,
            lower_r,
            antipode,
            Some(min_area),
            &deg_params,
        )
        .unwrap_or(bm_crater.radius * 3.0)
        .max(bm_crater.radius * 2.5)
        .min(antipode);

        let angle_rad = (r_reach / body_r).clamp(1e-7, PI);
        let mut seed_faces = self
            .face_kdtree
            .query_radius(location.0, location.1, angle_rad);
        if seed_faces.is_empty() {
            seed_faces.push(center_face as i64);
        }

        let gconn = GlobalConnectivity {
            face_edge: self.grid.face_edge_connectivity.view(),
            face_node: self.grid.face_node_connectivity.view(),
            face_face: self.grid.face_face_connectivity.view(),
            node_face: self.grid.node_face_connectivity.view(),
            edge_face: self.grid.edge_face_connectivity.view(),
            edge_node: self.grid.edge_node_connectivity.view(),
            n_face: self.grid.n_face,
            n_node: self.grid.n_node,
            n_edge: self.grid.n_edge,
            fill_value: INT_FILL_VALUE,
        };
        check_cancelled(cancel)?;
        let (f_idx, n_idx, e_idx) = build_region_indices(ArrayView1::from(&seed_faces), &gconn)?;
        if f_idx.len() < 3 || n_idx.len() < 3 {
            return Ok(None);
        }
        check_cancelled(cancel)?;
        let lconn = build_local_connectivity(
            ArrayView1::from(&f_idx),
            ArrayView1::from(&n_idx),
            ArrayView1::from(&e_idx),
            &gconn,
        )?;
        check_cancelled(cancel)?;

        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            self.grid.face_lon.view(),
            self.grid.face_lat.view(),
            Some(ArrayView1::from(&f_idx)),
            Some(location),
            Some(location),
            body_r,
            true,
        )?;
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            self.grid.node_lon.view(),
            self.grid.node_lat.view(),
            Some(ArrayView1::from(&n_idx)),
            Some(location),
            Some(location),
            body_r,
            true,
        )?;
        let (Some(fd), Some(fb), Some(fpx), Some(fpy)) = (fd, fb, fpx, fpy) else {
            return Ok(None);
        };
        let (Some(nd), Some(nb), Some(npx), Some(npy)) = (nd, nb, npx, npy) else {
            return Ok(None);
        };

        let reg_face_area = Array1::from_iter(f_idx.iter().map(|&i| self.face_area_m2[i as usize]));
        let reg_face_lon = Array1::from_iter(f_idx.iter().map(|&i| self.grid.face_lon[i as usize]));
        let reg_face_lat = Array1::from_iter(f_idx.iter().map(|&i| self.grid.face_lat[i as usize]));
        let reg_edge_len = Array1::from_iter(e_idx.iter().map(|&i| self.edge_length_m[i as usize]));
        let reg_edge_fdist =
            Array1::from_iter(e_idx.iter().map(|&i| self.edge_face_distance_m[i as usize]));

        let region_view = CraterRegionView {
            face_area: reg_face_area.view(),
            face_lon: reg_face_lon.view(),
            face_lat: reg_face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: reg_edge_len.view(),
            edge_face_distance: reg_edge_fdist.view(),
            face_edge_connectivity: lconn.face_edge.view(),
            face_node_connectivity: lconn.face_node.view(),
            face_face_connectivity: lconn.face_face.view(),
            node_face_connectivity: lconn.node_face.view(),
            edge_face_connectivity: lconn.edge_face.view(),
        };

        let local_cols = self.composition.as_ref().map(|comp| {
            f_idx
                .iter()
                .map(|&g| comp.columns[g as usize].clone())
                .collect::<Vec<FaceColumn>>()
        });
        let mut state = CraterSurfaceState {
            face_elevation: Array1::from_iter(
                f_idx.iter().map(|&i| self.face_elevation[i as usize]),
            ),
            node_elevation: Array1::from_iter(
                n_idx.iter().map(|&i| self.node_elevation[i as usize]),
            ),
            regolith_thickness: Array1::from_iter(
                f_idx.iter().map(|&i| self.regolith_thickness[i as usize]),
            ),
            composition: local_cols,
        };

        let ray_seed = if self.config.morphology.do_rays {
            Some(rng_integer(&mut self.rng, 0, (1i128 << 32) - 1)? as u64)
        } else {
            None
        };
        let critical_slope = self.config.morphology.do_slope_collapse.then(|| {
            self.config
                .morphology
                .critical_slope_angle_deg
                .to_radians()
                .tan()
        });
        let comp_cfg = self.composition_transport_config();
        let dist_from_local = if matches!(
            self.config.surface.model,
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface
        ) {
            let (llon, llat) = self.config.surface.local_location;
            Some(compute_one_distance(
                llon.to_radians(),
                llat.to_radians(),
                location.0.to_radians(),
                location.1.to_radians(),
                body_r,
            ))
        } else {
            None
        };
        let ev_infos = build_crater_event_infos(
            std::slice::from_ref(&bm_crater),
            Some(&[age_ma]),
            Some(&[0.0]),
            Some(&[impact.projectile_diameter]),
            Some(&[impact.velocity]),
            Some(self.config.target.gravity()),
            Some(&[dist_from_local]),
            Some(&[name.map(str::to_string)]),
        );
        let options = FormCraterOptions {
            conserve_volume: self.config.morphology.conserve_volume,
            ray_seed,
            ray_rotation: 0.0,
            degradation: deg_params,
            ray: self.config.morphology.ray_params(),
            ejecta_soften_factor: self.config.morphology.ejecta_soften_factor,
            critical_slope,
            diffusion_model: self.config.morphology.diffusion_model,
            regolith_sources: self.config.morphology.regolith_sources(),
            composition_config: comp_cfg,
            crater_event: ev_infos.first().copied(),
            scaling_mu: self.config.scaling.mu,
        };

        let reg_min_pix = reg_face_area
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min)
            .max(0.0)
            .sqrt()
            .max(1.0);
        let outcome_res = if self.config.morphology.model == MorphologyModelKind::RealMoon
            && let Some(hmodel) = self.hfield_model.clone()
        {
            let lunar_scale =
                LUNAR_TRANSITION_DIAMETER / impact.factors.transition_diameter.max(1.0);
            let hseed = peak.map(|p| p.hfield_seed);
            let job = hmodel.prepare_crater_job_seeded(
                &bm_crater,
                mtype_str,
                impact.diameter,
                lunar_scale,
                reg_min_pix,
                hseed,
                &mut self.rng,
            )?;
            let (scarp_r, scarp_h) = hmodel.draw_scarp_outline_seeded(
                &bm_crater,
                bm_crater.has_scarp(),
                lunar_scale,
                hseed,
                &mut self.rng,
            )?;
            let mut finished = hmodel.execute_prepared_batch(&[&job])?;
            check_cancelled(cancel)?;
            let (rim, field, rho_max) = finished.pop().expect("single batch item");
            let wall_opt = match &job {
                crate::morphology::realmoon_texture::PreparedHfieldJob::Finish {
                    wall: Some(w),
                    ..
                } => Some(WallLevels {
                    nominal: w.nominal.view(),
                    levels: w.levels.view(),
                    turbulence: w.turbulence,
                    wavelength: w.wavelength,
                    seed: w.seed,
                }),
                _ => None,
            };
            let min_wl = compute_min_wavelength_rho(reg_face_area.view(), bm_crater.radius);
            let rm_model = RealMoonModel {
                crater: &bm_crater,
                field: RealMoonField {
                    rim: rim.view(),
                    field: field.view(),
                    rho_max,
                    scarp_radius: scarp_r.view(),
                    scarp_height: scarp_h.view(),
                    wall: wall_opt,
                    min_wavelength_rho: min_wl,
                },
            };
            form_crater_cancellable(
                &rm_model as &dyn CraterProfile,
                &region_view,
                &mut state,
                &options,
                cancel,
            )
        } else {
            let bm_model = BasicMoonModel { crater: &bm_crater };
            form_crater_cancellable(
                &bm_model as &dyn CraterProfile,
                &region_view,
                &mut state,
                &options,
                cancel,
            )
        };

        let outcome = outcome_res?;
        if outcome.conservation_factor.is_none() {
            return Ok(None);
        }

        if let (Some(comp), Some(local_cols)) = (&mut self.composition, state.composition.take()) {
            for (&g, col) in f_idx.iter().zip(local_cols) {
                comp.columns[g as usize] = col;
            }
        }

        for (k, &g) in f_idx.iter().enumerate() {
            self.face_elevation[g as usize] = state.face_elevation[k];
            self.regolith_thickness[g as usize] = state.regolith_thickness[k];
        }
        for (k, &g) in n_idx.iter().enumerate() {
            self.node_elevation[g as usize] = state.node_elevation[k];
        }

        let semi_a = 0.5 * impact.diameter;
        let cid = crater_id(&[
            age_ma,
            Some(semi_a),
            Some(impact.angle),
            Some(location.0),
            Some(location.1),
            Some(impact.direction),
            Some(impact.transient_diameter),
            Some(impact.projectile_diameter),
            Some(impact.velocity),
            Some(impact.projectile_mass),
            Some(semi_a),
        ]);

        if self.config.counting.enabled {
            let should_tag =
                if !self.config.counting.count_superdomain && self.local_region.is_some() {
                    let tag_r = TAG_EXTENT * bm_crater.radius;
                    let (llon, llat) = self.config.surface.local_location;
                    let dist_to_loc = compute_one_distance(
                        llon.to_radians(),
                        llat.to_radians(),
                        location.0.to_radians(),
                        location.1.to_radians(),
                        body_r,
                    );
                    dist_to_loc <= self.config.surface.local_radius + tag_r
                } else {
                    true
                };

            let mut cavity_faces = Vec::new();
            let mut tag_faces = Vec::new();
            let tag_limit = TAG_EXTENT * bm_crater.radius;
            for (k, &d) in fd.iter().enumerate() {
                let gf = f_idx[k] as usize;
                if d < bm_crater.radius {
                    cavity_faces.push(gf);
                }
                if should_tag && d <= tag_limit {
                    tag_faces.push(gf);
                }
            }
            if !cavity_faces.is_empty() {
                let old_ids = self.crater_tags.unique_u64(Some(&cavity_faces))?;
                if !old_ids.is_empty() {
                    self.crater_tags.remove_u64(&old_ids, Some(&cavity_faces))?;
                }
            }
            if tag_faces.len() >= 4 {
                self.crater_tags.push_u64(&tag_faces, cid)?;
            }
        }

        let initial_depth = (bm_crater.rim_height - bm_crater.floor_elevation).max(0.0);
        Ok(Some(SimCraterRecord {
            id: cid,
            longitude: location.0,
            latitude: location.1,
            diameter: impact.diameter,
            semimajor_axis: semi_a,
            semiminor_axis: semi_a,
            orientation: impact.direction,
            measured_longitude: Some(location.0),
            measured_latitude: Some(location.1),
            measured_diameter: Some(impact.diameter),
            measured_semimajor_axis: Some(semi_a),
            measured_semiminor_axis: Some(semi_a),
            measured_orientation: Some(impact.direction),
            depth: Some(initial_depth),
            morphology_type: mtype_str.to_string(),
            degradation_state: Some(0.0),
            time: age_ma,
            initial_morphometry: Some(bm_crater),
        }))
    }

    /// Simple-to-complex transition diameter (`m`) resolved from the active target & scaling configuration.
    pub fn transition_diameter(&self) -> f64 {
        build_final_scaling(&self.config)
            .map_or(LUNAR_TRANSITION_DIAMETER, |fs| fs.transition_nominal)
    }

    /// Measure the full suite of morphometric parameters and $1\sigma$ uncertainties for `crater`
    /// directly on the current surface topography via localized KD-tree + BFS extraction.
    pub fn measure_crater_morphometry(
        &self,
        crater: &SimCraterRecord,
    ) -> Result<MeasuredMorphometry> {
        let dtr = self.transition_diameter();
        let (initial, _) = crater.initial_or_nominal_morphometry(dtr);
        let (lon_deg, lat_deg) = crater.effective_lonlat();
        let seed_face = self
            .face_kdtree
            .query_nearest_index(lon_deg, lat_deg)
            .unwrap_or(0);
        let input = MorphometryCraterInput {
            id: (crater.id != 0).then_some(crater.id),
            lon_deg,
            lat_deg,
            initial,
            morphology_type: crater.morphology_type.clone(),
            seed_face: Some(seed_face),
        };
        measure_single_crater_morphometry_bfs(
            &input,
            &MorphometryMeasureOptions::default(),
            seed_face,
            self.face_elevation.view(),
            self.face_area_m2.view(),
            self.grid.face_lon.view(),
            self.grid.face_lat.view(),
            self.grid.face_face_connectivity.view(),
            Some(&self.crater_tags),
            self.config.target.radius_m,
        )
    }

    /// Re-measure all tagged craters across the mesh and filter by `DepthCountModel` visibility.
    pub fn retally_observed(&mut self) -> Result<()> {
        if !self.config.counting.enabled {
            self.observed_craters.clear();
            return Ok(());
        }
        let present_ids = self.crater_tags.unique_u64(None)?;
        if present_ids.is_empty() {
            self.observed_craters.clear();
            return Ok(());
        }

        let mut inputs = Vec::with_capacity(present_ids.len());
        let mut records = Vec::with_capacity(present_ids.len());
        for id in present_ids {
            if let Some(rec) = self.catalog_craters.get(&id) {
                inputs.push(TallyCraterInput {
                    id,
                    lon_deg: rec.longitude,
                    lat_deg: rec.latitude,
                    radius: 0.5 * rec.diameter,
                    multiring: rec.morphology_type == "multiring",
                });
                records.push(rec.clone());
            }
        }
        if inputs.is_empty() {
            self.observed_craters.clear();
            return Ok(());
        }

        let active_faces = if !self.config.counting.count_superdomain
            && let Some(ref reg) = self.local_region
        {
            Some(reg.face_indices.view())
        } else {
            None
        };

        let (measurements, _) = tally_craters_ragged_cancellable(
            &inputs,
            self.face_elevation.view(),
            self.face_area_m2.view(),
            self.grid.face_lon.view(),
            self.grid.face_lat.view(),
            self.grid.face_face_connectivity.view(),
            &self.crater_tags,
            self.config.target.radius_m,
            active_faces,
            false,
            None,
        )?;

        let final_scaling = build_final_scaling(&self.config)?;
        let depth_model = DepthCountModel {
            d_over_d_cutoff: self.config.counting.d_over_d_cutoff,
            kv1: None,
            gamma: self.config.morphology.deg_gamma,
            transition_diameter: final_scaling.transition_nominal,
        };

        let mut surviving = Vec::new();
        let mut purge_ids = Vec::new();
        for (mut rec, meas) in records.into_iter().zip(measurements) {
            if !meas.evaluated {
                continue;
            }
            if !meas.has_tags {
                purge_ids.push(rec.id);
                continue;
            }
            let Some(rim) = meas.rim else {
                purge_ids.push(rec.id);
                continue;
            };
            let meas_diam = 2.0 * rim.radius;
            let meas_depth = (rim.rim_height - rim.floor_elevation).max(0.0);
            let meas_d_over_d = if meas_diam > 0.0 {
                Some(meas_depth / meas_diam)
            } else {
                None
            };
            let init_d_over_d = rec
                .initial_morphometry
                .map(|bm| (bm.rim_height - bm.floor_elevation).max(0.0) / rec.diameter)
                .or_else(|| rec.depth.filter(|&d| d > 0.0).map(|d| d / rec.diameter));
            let ctype = if rec.morphology_type == "simple" {
                CountedType::Simple
            } else {
                CountedType::NonSimple
            };
            let cc = CountedCrater {
                diameter: rec.diameter,
                measured_d_over_d: meas_d_over_d,
                initial_d_over_d: init_d_over_d,
                morphology: ctype,
            };
            let kd = depth_model.degradation_state(&cc);
            let kv = depth_model.visibility(&cc);
            if kd <= kv {
                rec.measured_longitude = Some(rec.longitude);
                rec.measured_latitude = Some(rec.latitude);
                rec.measured_diameter = Some(meas_diam);
                rec.measured_semimajor_axis = Some(rim.radius);
                rec.measured_semiminor_axis = Some(rim.radius);
                rec.measured_orientation = Some(rec.orientation);
                rec.depth = Some(meas_depth);
                rec.degradation_state = Some(kd);
                surviving.push(rec);
            } else {
                purge_ids.push(rec.id);
            }
        }
        if !purge_ids.is_empty() {
            self.crater_tags.remove_u64(&purge_ids, None)?;
        }
        surviving.sort_unstable_by_key(|r| r.id);
        self.observed_craters = surviving;
        Ok(())
    }

    fn save_static_masks(&mut self) -> Result<()> {
        if let Some(ref reg) = self.local_region {
            let mut is_local_face = vec![0u8; self.grid.n_face];
            for &fi in reg.face_indices.iter() {
                if fi >= 0 && (fi as usize) < self.grid.n_face {
                    is_local_face[fi as usize] = 1;
                }
            }
            let mut is_local_node = vec![0u8; self.grid.n_node];
            for &ni in reg.node_indices.iter() {
                if ni >= 0 && (ni as usize) < self.grid.n_node {
                    is_local_node[ni as usize] = 1;
                }
            }
            let mut statics = BTreeMap::new();
            statics.insert(
                "is_local_face".to_string(),
                VarPayload {
                    dims: vec!["n_face".to_string()],
                    shape: vec![self.grid.n_face],
                    attrs: serde_json::Map::new(),
                    data: VarData::Bool(is_local_face),
                },
            );
            statics.insert(
                "is_local_node".to_string(),
                VarPayload {
                    dims: vec!["n_node".to_string()],
                    shape: vec![self.grid.n_node],
                    attrs: serde_json::Map::new(),
                    data: VarData::Bool(is_local_node),
                },
            );
            self.surface_store.save_static(&statics)?;
        }
        Ok(())
    }

    fn persist_current_interval(&mut self, interval: i64) -> Result<()> {
        let mut vars_ref: BTreeMap<&str, VarPayloadRef<'_>> = BTreeMap::new();
        vars_ref.insert(
            "face_elevation",
            VarPayloadRef {
                dims: vec!["n_face".to_string()],
                shape: vec![self.grid.n_face],
                attrs: serde_json::Map::new(),
                data: VarDataRef::F64(self.face_elevation.as_slice().unwrap_or(&[])),
            },
        );
        vars_ref.insert(
            "node_elevation",
            VarPayloadRef {
                dims: vec!["n_node".to_string()],
                shape: vec![self.grid.n_node],
                attrs: serde_json::Map::new(),
                data: VarDataRef::F64(self.node_elevation.as_slice().unwrap_or(&[])),
            },
        );
        vars_ref.insert(
            "regolith_thickness",
            VarPayloadRef {
                dims: vec!["n_face".to_string()],
                shape: vec![self.grid.n_face],
                attrs: serde_json::Map::new(),
                data: VarDataRef::F64(self.regolith_thickness.as_slice().unwrap_or(&[])),
            },
        );
        for (name, layer) in &self.data_layers {
            vars_ref.insert(name.as_str(), layer.as_ref());
        }

        let mut tv = BTreeMap::new();
        tv.insert("time".to_string(), self.config.time_ma);
        tv.insert("elapsed_time".to_string(), self.config.elapsed_time_ma);
        tv.insert("elapsed_n1".to_string(), self.config.elapsed_n1);

        self.surface_store
            .save_interval_borrowed(interval, &vars_ref, &tv)?;

        let mut ragged_inputs: BTreeMap<&str, RaggedInput<'_>> = BTreeMap::new();
        ragged_inputs.insert("crater_id", RaggedInput::FaceData(&self.crater_tags));
        if let Some(ref stack) = self.composition {
            ragged_inputs.insert(SUBSURFACE_COMPOSITION_KEY, RaggedInput::Composition(stack));
        }
        self.surface_store
            .save_ragged_inputs(interval, &ragged_inputs)?;

        if self.config.counting.enabled {
            let obs_tbl = self
                .config
                .counting
                .save_observed
                .then(|| records_to_crater_table(&self.observed_craters, true));
            let emp_tbl = self
                .config
                .counting
                .save_emplaced
                .then(|| records_to_crater_table(&self.emplaced_craters, false));
            self.counting_store.save_interval(
                interval,
                obs_tbl.as_ref(),
                emp_tbl.as_ref(),
                &tv,
                true,
            )?;
        }

        self.config.rng_state = Some(get_state(&self.rng));
        self.config.save_yaml_file(&self.config.sim_dir)?;
        Ok(())
    }

    fn rebuild_catalog_from_store(&mut self) -> Result<()> {
        self.catalog_craters.clear();
        let (obs_ivs, emp_ivs) = self.counting_store.get_saved_interval_numbers();
        for iv in emp_ivs {
            if let Ok(tbl) = self.counting_store.load_emplaced(iv) {
                for rec in crater_table_to_records(&tbl, &BTreeMap::new()) {
                    self.catalog_craters.insert(rec.id, rec);
                }
            }
        }
        for iv in obs_ivs {
            if let Ok(tbl) = self.counting_store.load_observed(iv) {
                for rec in crater_table_to_records(&tbl, &self.catalog_craters) {
                    self.catalog_craters.entry(rec.id).or_insert(rec);
                }
            }
        }
        Ok(())
    }
}

fn resolve_store_paths(sim_dir: &Path) -> Result<(PathBuf, PathBuf, PathBuf)> {
    let data_dir = sim_dir.join("data");
    if data_dir.join("grid.zarr").is_dir() {
        return Ok((
            data_dir.join("grid.zarr"),
            data_dir.join("surface.zarr"),
            data_dir.join("craters.parquet"),
        ));
    }
    if sim_dir.join("grid.zarr").is_dir() {
        return Ok((
            sim_dir.join("grid.zarr"),
            sim_dir.join("surface.zarr"),
            sim_dir.join("craters.parquet"),
        ));
    }
    Err(CratermakerError::NotFound(format!(
        "No grid.zarr found inside {}",
        sim_dir.display()
    )))
}

fn make_global_kernel_view<'a>(
    grid: &'a SurfaceGrid,
    face_area_m2: &'a Array1<f64>,
    face_elevation: &'a Array1<f64>,
    edge_length_m: &'a Array1<f64>,
    edge_face_distance_m: &'a Array1<f64>,
) -> LocalSurfaceView<'a> {
    LocalSurfaceView {
        n_face: grid.n_face,
        face_area: face_area_m2.view(),
        face_elevation: face_elevation.view(),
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
    }
}

fn build_final_scaling(config: &SimulationConfig) -> Result<FinalScaling> {
    let g = config.target.gravity();
    let tst = config.target.parsed_transition_type();
    let mut fs = match config.scaling.model {
        ScalingModelKind::MonteCarlo => FinalScaling::montecarlo(g, tst, None)?,
        ScalingModelKind::Ctem => FinalScaling::ctem(g, tst, None)?,
    };
    if let Some(dtr) = config.scaling.transition_diameter_override
        && dtr > 0.0
    {
        fs.transition_nominal = dtr;
    }
    fs.simple_enlargement = config.scaling.simple_enlargement;
    fs.complex_enlargement = config.scaling.complex_enlargement;
    fs.final_exp = config.scaling.final_exp;
    Ok(fs)
}

fn build_impact_model(config: &SimulationConfig) -> Result<ImpactModel> {
    let final_scaling = build_final_scaling(config)?;
    let mc = config.projectile.monte_carlo && config.scaling.model == ScalingModelKind::MonteCarlo;
    let mean_vel = if config.projectile.monte_carlo {
        config.projectile.mean_velocity
    } else {
        config.projectile.velocity
    };
    Ok(ImpactModel {
        k1: config.scaling.k1,
        mu: config.scaling.mu,
        ybar: config.scaling.ybar,
        target_density: config.target.target_density,
        gravity: config.target.gravity(),
        escape_velocity: config.target.escape_velocity(),
        projectile_density: config.projectile.density,
        mean_velocity: mean_vel,
        final_scaling,
        monte_carlo: mc,
        nominal_angle: config.projectile.angle_deg,
        nominal_direction: config.projectile.direction_deg,
    })
}

fn build_surface_mesh_cancellable(
    config: &SimulationConfig,
    final_scaling: &FinalScaling,
    cancel: Option<&AtomicBool>,
    mut on_stage: Option<BuildStageCallback<'_>>,
) -> Result<(SurfaceGrid, Option<GridRegion>, Option<Array1<f64>>)> {
    let body_r = config.target.radius_m;
    match config.surface.model {
        SurfaceModelKind::Icosphere => {
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Subdividing icosphere Voronoi mesh...", 0.12);
            }
            let ico = build_icosphere_voronoi_cancellable(
                config.surface.grid_level,
                INT_FILL_VALUE,
                cancel,
            )?;
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Deriving UGRID mesh connectivity...", 0.55);
            }
            let fnc = Array2::from_shape_vec((ico.n_face, 6), ico.face_node_connectivity)
                .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;
            let grid = SurfaceGrid::from_topology_cancellable(
                Array1::from_vec(ico.node_lon),
                Array1::from_vec(ico.node_lat),
                fnc,
                cancel,
            )?;
            Ok((grid, None, None))
        }
        SurfaceModelKind::Arbitrary => {
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Distributing Deserno sphere points...", 0.08);
            }
            let target_nf = config.surface.arbitrary_n_face.max(12) as f64;
            let dist = (4.0 * PI / target_nf).sqrt();
            let (xs, ys, zs) = distribute_points_deserno_cancellable(
                dist,
                1.0,
                (-180.0, 180.0),
                (-90.0, 90.0),
                cancel,
            )?;
            let pts: Vec<[f64; 3]> = xs
                .into_iter()
                .zip(ys)
                .zip(zs)
                .map(|((x, y), z)| [x, y, z])
                .collect();
            let vor = if let Some(cb) = on_stage.as_deref_mut() {
                let mut vor_cb = |f: f32| cb("Building spherical Voronoi dual...", 0.15 + 0.45 * f);
                build_spherical_voronoi_cancellable(
                    &pts,
                    1e-9,
                    INT_FILL_VALUE,
                    cancel,
                    Some(&mut vor_cb),
                )?
            } else {
                build_spherical_voronoi_cancellable(&pts, 1e-9, INT_FILL_VALUE, cancel, None)?
            };
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Deriving UGRID mesh connectivity...", 0.62);
            }
            let fnc =
                Array2::from_shape_vec((vor.n_face, vor.n_max_corners), vor.face_node_connectivity)
                    .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;
            let grid = SurfaceGrid::from_topology_cancellable(
                Array1::from_vec(vor.node_lon),
                Array1::from_vec(vor.node_lat),
                fnc,
                cancel,
            )?;
            Ok((grid, None, None))
        }
        SurfaceModelKind::HiResLocal => {
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Fitting superdomain & local cap points...", 0.08);
            }
            let pix = config.surface.pix.max(1.0);
            let loc_r = config.surface.local_radius.max(2.0 * pix);
            let (llon, llat) = config.surface.local_location;
            let deg_params = config.morphology.degradation_params();
            let (slope, exponent) =
                resolve_superdomain_params(config, final_scaling, pix, loc_r, &deg_params);
            let (_, _, pts) = build_hireslocal_face_distribution_cancellable(
                pix, loc_r, body_r, llon, llat, slope, exponent, cancel,
            )?;
            let vor = if let Some(cb) = on_stage.as_deref_mut() {
                let mut vor_cb = |f: f32| cb("Building spherical Voronoi dual...", 0.18 + 0.42 * f);
                build_spherical_voronoi_cancellable(
                    &pts,
                    1e-8,
                    INT_FILL_VALUE,
                    cancel,
                    Some(&mut vor_cb),
                )?
            } else {
                build_spherical_voronoi_cancellable(&pts, 1e-8, INT_FILL_VALUE, cancel, None)?
            };
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Deriving UGRID mesh connectivity...", 0.62);
            }
            let fnc =
                Array2::from_shape_vec((vor.n_face, vor.n_max_corners), vor.face_node_connectivity)
                    .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;
            let grid = SurfaceGrid::from_topology_cancellable(
                Array1::from_vec(vor.node_lon),
                Array1::from_vec(vor.node_lat),
                fnc,
                cancel,
            )?;
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Extracting local high-resolution cap...", 0.74);
            }
            let local_reg = build_local_cap_region(&grid, llon, llat, loc_r, body_r, pix)?;
            Ok((grid, Some(local_reg), None))
        }
        SurfaceModelKind::DataSurface => {
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Preparing DataSurface & superdomain...", 0.08);
            }
            let pix = config.surface.pix.max(1.0);
            let loc_r = config.surface.local_radius.max(2.0 * pix);
            let (llon, llat) = config.surface.local_location;
            let deg_params = config.morphology.degradation_params();
            let (slope, exponent) =
                resolve_superdomain_params(config, final_scaling, pix, loc_r, &deg_params);

            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Extracting local DEM raster patch...", 0.12);
            }
            let dem_refs: Vec<&str> = config
                .surface
                .dem_files
                .iter()
                .map(String::as_str)
                .collect();
            let patch = extract_local_dem_patch(
                &dem_refs,
                llon,
                llat,
                loc_r,
                Some(pix),
                &config.target.name,
                body_r,
            )?;
            check_cancelled(cancel)?;
            if patch.interior_lon_deg.len() as u64 > MAX_SAFE_GRID_FACES {
                return Err(CratermakerError::InvalidInput(format!(
                    "Extracted DEM patch has {} points, exceeding safety limit ({MAX_SAFE_GRID_FACES})",
                    patch.interior_lon_deg.len()
                )));
            }
            let mut pts: Vec<[f64; 3]> = patch
                .interior_lon_deg
                .iter()
                .zip(patch.interior_lat_deg.iter())
                .map(|(&lo, &la)| lonlat_deg_to_unit_xyz(lo, la))
                .collect();

            let theta_start = (loc_r + 0.5 * pix) / body_r;
            let ext_north = build_superdomain_rings_cancellable(
                theta_start,
                pix,
                loc_r,
                body_r,
                slope,
                exponent,
                cancel,
            )?;
            let ext_rot = rotate_point_cloud_from_north_pole(&ext_north, llon, llat);
            pts.extend_from_slice(&ext_rot);
            pts.sort_unstable_by(|a, b| {
                a[0].total_cmp(&b[0])
                    .then_with(|| a[1].total_cmp(&b[1]))
                    .then_with(|| a[2].total_cmp(&b[2]))
            });
            pts.dedup();
            check_cancelled(cancel)?;

            let vor = if let Some(cb) = on_stage.as_deref_mut() {
                let mut vor_cb = |f: f32| cb("Building spherical Voronoi dual...", 0.22 + 0.38 * f);
                build_spherical_voronoi_cancellable(
                    &pts,
                    1e-8,
                    INT_FILL_VALUE,
                    cancel,
                    Some(&mut vor_cb),
                )?
            } else {
                build_spherical_voronoi_cancellable(&pts, 1e-8, INT_FILL_VALUE, cancel, None)?
            };
            if let Some(cb) = on_stage.as_deref_mut() {
                cb("Deriving UGRID mesh connectivity...", 0.62);
            }
            let fnc =
                Array2::from_shape_vec((vor.n_face, vor.n_max_corners), vor.face_node_connectivity)
                    .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;
            let grid = SurfaceGrid::from_topology_cancellable(
                Array1::from_vec(vor.node_lon),
                Array1::from_vec(vor.node_lat),
                fnc,
                cancel,
            )?;
            let local_reg = build_local_cap_region(&grid, llon, llat, loc_r, body_r, pix)?;

            if let Some(cb) = on_stage {
                cb("Sampling DEM elevations onto mesh...", 0.74);
            }
            check_cancelled(cancel)?;
            let flons = grid.face_lon.as_slice().unwrap_or(&[]);
            let flats = grid.face_lat.as_slice().unwrap_or(&[]);
            // Local faces take the DEM patch; the rest take the superdomain DEM, if there is one.
            let mut is_local = vec![false; grid.n_face];
            for &f in local_reg.face_indices.iter() {
                is_local[f as usize] = true;
            }
            let (local_ids, exterior_ids): (Vec<usize>, Vec<usize>) =
                (0..grid.n_face).partition(|&f| is_local[f]);
            let pick =
                |ids: &[usize], v: &[f64]| -> Vec<f64> { ids.iter().map(|&f| v[f]).collect() };
            let mut face_elev = Array1::<f64>::zeros(grid.n_face);
            let local_elev =
                patch.sample_lonlat(&pick(&local_ids, flons), &pick(&local_ids, flats));
            for (&f, &z) in local_ids.iter().zip(&local_elev) {
                if z.is_finite() {
                    face_elev[f] = z;
                }
            }
            check_cancelled(cancel)?;
            if let Some(ref sd_file) = config.surface.superdomain_dem_file
                && !sd_file.trim().is_empty()
                && !exterior_ids.is_empty()
            {
                let super_elev = sample_raster(
                    sd_file,
                    &pick(&exterior_ids, flons),
                    &pick(&exterior_ids, flats),
                    &config.target.name,
                    body_r,
                    RasterQuantity::Elevation,
                    1,
                    cancel,
                )?;
                // Points the superdomain DEM does not cover take the mean of those it does.
                let (sum, n) = super_elev
                    .iter()
                    .filter(|z| z.is_finite())
                    .fold((0.0, 0usize), |(s, n), &z| (s + z, n + 1));
                let fill = if n > 0 { sum / n as f64 } else { 0.0 };
                for (&f, &z) in exterior_ids.iter().zip(&super_elev) {
                    face_elev[f] = if z.is_finite() { z } else { fill };
                }
            }
            Ok((grid, Some(local_reg), Some(face_elev)))
        }
    }
}

/// Fill in a DataSurface's local DEM files when none are given: the LOLA/SLDEM2015 products that
/// cover the local region at the resolution closest to `pix`, whose pixel size then becomes `pix`.
/// Only the Moon has such a default.
fn select_datasurface_dem_files(config: &mut SimulationConfig) -> Result<()> {
    if !config.surface.dem_files.is_empty() {
        return Ok(());
    }
    if !config.target.name.eq_ignore_ascii_case("moon") {
        return Err(CratermakerError::InvalidInput(format!(
            "A DataSurface on {} needs DEM files: only the Moon has default (LOLA/SLDEM2015) DEMs.",
            config.target.name
        )));
    }
    let (lon, lat) = config.surface.local_location;
    let (lon_min, lon_max, lat_min, lat_max) = location_extents_deg(
        lon,
        lat,
        config.surface.local_radius,
        config.target.radius_m,
    );
    let (files, pix) =
        lola_dem_file_list(config.surface.pix, (lat_min, lat_max), (lon_min, lon_max))?;
    config.surface.dem_files = files;
    config.surface.pix = pix;
    Ok(())
}

/// Fill in a lunar DataSurface's superdomain DEM when none is given: the global LOLA DEM matched to
/// the superdomain's cell size (the scale factor, or the cell size at the antipode when it is fitted).
fn select_datasurface_superdomain_dem(
    config: &mut SimulationConfig,
    final_scaling: &FinalScaling,
) -> Result<()> {
    let unset = config
        .surface
        .superdomain_dem_file
        .as_deref()
        .is_none_or(|f| f.trim().is_empty());
    if !unset || !config.target.name.eq_ignore_ascii_case("moon") {
        return Ok(());
    }
    let pix = config.surface.pix.max(1.0);
    let loc_r = config.surface.local_radius.max(2.0 * pix);
    let scale = if config.surface.superdomain_scale_factor > 0.0 {
        config.surface.superdomain_scale_factor
    } else {
        let deg_params = config.morphology.degradation_params();
        let (slope, exponent) =
            resolve_superdomain_params(config, final_scaling, pix, loc_r, &deg_params);
        superdomain_pix(PI * config.target.radius_m, pix, loc_r, slope, exponent)
    };
    config.surface.superdomain_dem_file = Some(default_superdomain_dem_url(
        scale,
        pix,
        config.target.radius_m,
    )?);
    Ok(())
}

fn resolve_superdomain_params(
    config: &SimulationConfig,
    final_scaling: &FinalScaling,
    pix: f64,
    loc_r: f64,
    deg_params: &crate::morphology::basicmoon::DegradationParams,
) -> (f64, f64) {
    if let (Some(s), Some(e)) = (
        config.surface.superdomain_function_slope,
        config.surface.superdomain_function_exponent,
    ) {
        return (s, e);
    }
    if config.surface.superdomain_scale_factor > 0.0 {
        let antipode = PI * config.target.radius_m;
        let max_pix = config.surface.superdomain_scale_factor * pix;
        let span = (antipode - loc_r).max(pix);
        return (((max_pix - pix).max(0.0)) / span, 1.0);
    }
    fit_superdomain_parameters(
        config.target.radius_m,
        pix,
        final_scaling.transition_nominal,
        Some(final_scaling),
        config.morphology.fe,
        deg_params,
    )
}

fn build_local_cap_region(
    grid: &SurfaceGrid,
    lon_deg: f64,
    lat_deg: f64,
    local_radius: f64,
    body_r: f64,
    pix: f64,
) -> Result<GridRegion> {
    let lon0 = lon_deg.to_radians();
    let lat0 = lat_deg.to_radians();
    let seed_faces: Vec<i64> = (0..grid.n_face)
        .filter(|&f| {
            compute_one_distance(
                lon0,
                lat0,
                grid.face_lon[f].to_radians(),
                grid.face_lat[f].to_radians(),
                body_r,
            ) <= local_radius
        })
        .map(|f| f as i64)
        .collect();

    let gconn = GlobalConnectivity {
        face_edge: grid.face_edge_connectivity.view(),
        face_node: grid.face_node_connectivity.view(),
        face_face: grid.face_face_connectivity.view(),
        node_face: grid.node_face_connectivity.view(),
        edge_face: grid.edge_face_connectivity.view(),
        edge_node: grid.edge_node_connectivity.view(),
        n_face: grid.n_face,
        n_node: grid.n_node,
        n_edge: grid.n_edge,
        fill_value: INT_FILL_VALUE,
    };
    let (f_idx, n_idx, e_idx) = build_region_indices(ArrayView1::from(&seed_faces), &gconn)?;
    let mut attrs = serde_json::Map::new();
    attrs.insert("local_lon".into(), serde_json::Value::from(lon_deg));
    attrs.insert("local_lat".into(), serde_json::Value::from(lat_deg));
    attrs.insert("local_radius".into(), serde_json::Value::from(local_radius));
    attrs.insert("pix".into(), serde_json::Value::from(pix));
    Ok(GridRegion {
        face_indices: Array1::from_vec(f_idx),
        node_indices: Array1::from_vec(n_idx),
        edge_indices: Array1::from_vec(e_idx),
        attrs,
    })
}

fn push_deposit_onto_stack(
    stack: &mut CompositionStack,
    deposit: &SubsurfaceDepositSpec,
    faces: &[usize],
) -> Result<()> {
    if faces.is_empty() || deposit.thickness_m <= 0.0 {
        return Ok(());
    }
    let mat_idx = match stack.material_index(&deposit.material_name) {
        Some(i) => i,
        None => stack.add_material(MaterialSpec {
            name: deposit.material_name.clone(),
            bulk_density: DEFAULT_MATERIAL_DENSITY,
            conductivity: DEFAULT_MATERIAL_CONDUCTIVITY,
            albedo: DEFAULT_MATERIAL_ALBEDO,
            flow: true,
            track_age: deposit.age_ma.is_some(),
        })?,
    };
    let mut fracs = vec![0.0_f64; stack.n_materials()];
    fracs[mat_idx] = 1.0;
    let frag = deposit.fragmented.clamp(0.0, 1.0);
    let merge_tol = stack.merge_tolerance;
    let min_thick = stack.min_layer_thickness;
    let max_layers = stack.max_layers_per_face;
    for &f in faces {
        stack.columns[f].push(
            deposit.thickness_m,
            &fracs,
            frag,
            merge_tol,
            min_thick,
            max_layers,
        );
    }
    Ok(())
}

fn build_initial_composition(
    config: &SimulationConfig,
    grid: &SurfaceGrid,
    face_area_m2: &Array1<f64>,
    local_faces: Option<&[i64]>,
    regolith_thickness: &mut Array1<f64>,
) -> Result<Option<CompositionStack>> {
    if !config.subsurface.enabled {
        return Ok(None);
    }
    let mut stack = CompositionStack::new(grid.n_face);
    stack.transport_mode = config.subsurface.transport_mode;
    stack.secondary_mixing_factor = config.subsurface.secondary_mixing_factor;
    stack.secondary_mixing_params = config.subsurface.secondary_mixing_params;
    stack.age_bin_config = config.subsurface.age_bin_config;
    stack.max_layers_per_face = config.subsurface.max_layers_per_face.max(4);
    stack.min_layer_thickness = config.subsurface.min_layer_thickness.max(1e-8);
    stack.merge_tolerance = config.subsurface.merge_tolerance.max(1e-8);

    for mat in &config.subsurface.materials {
        stack.add_material(mat.clone())?;
    }
    if stack.n_materials() == 0 {
        stack.add_material(MaterialSpec {
            name: "crust".to_string(),
            bulk_density: config.target.target_density,
            conductivity: DEFAULT_MATERIAL_CONDUCTIVITY,
            albedo: DEFAULT_MATERIAL_ALBEDO,
            flow: false,
            track_age: false,
        })?;
    }
    let base_name = if stack
        .material_index(&config.subsurface.basement_material)
        .is_some()
    {
        config.subsurface.basement_material.clone()
    } else {
        stack.materials[0].name.clone()
    };
    stack.set_basement_uniform(&base_name, config.subsurface.basement_fragmented)?;

    if config.subsurface.initial_regolith_m > 0.0 {
        let thicks = vec![config.subsurface.initial_regolith_m; grid.n_face];
        stack.add_initial_layer(&base_name, &thicks, 1.0)?;
    }
    stack.set_deposit_materials(
        config.subsurface.ejecta_material.as_deref(),
        config.subsurface.breccia_material.as_deref(),
    )?;
    stack.glass_productions = config.subsurface.glass_productions.clone();

    for dep in &config.subsurface.deposits {
        let (faces, _) = select_faces_and_area(
            &dep.shape,
            grid.face_lon.as_slice().unwrap_or(&[]),
            grid.face_lat.as_slice().unwrap_or(&[]),
            face_area_m2.as_slice().unwrap_or(&[]),
            local_faces,
            config.target.radius_m,
        );
        push_deposit_onto_stack(&mut stack, dep, &faces)?;
    }

    *regolith_thickness = stack.regolith_thickness(0.5, None)?;
    Ok(Some(stack))
}

fn records_to_crater_table(records: &[SimCraterRecord], include_measured: bool) -> CraterTable {
    let mut ids = Vec::with_capacity(records.len());
    let mut lon = Vec::with_capacity(records.len());
    let mut lat = Vec::with_capacity(records.len());
    let mut diam = Vec::with_capacity(records.len());
    let mut rad = Vec::with_capacity(records.len());
    let mut sma = Vec::with_capacity(records.len());
    let mut smi = Vec::with_capacity(records.len());
    let mut ori = Vec::with_capacity(records.len());
    let mut mtype = Vec::with_capacity(records.len());
    let mut time = Vec::with_capacity(records.len());

    let mut rim_h = Vec::with_capacity(records.len());
    let mut rim_w = Vec::with_capacity(records.len());
    let mut fl_elev = Vec::with_capacity(records.len());
    let mut fl_rad = Vec::with_capacity(records.len());
    let mut wall_c = Vec::with_capacity(records.len());
    let mut fl_blend = Vec::with_capacity(records.len());
    let mut frac_ej = Vec::with_capacity(records.len());
    let mut ej_prof = Vec::with_capacity(records.len());
    let mut pk_h = Vec::with_capacity(records.len());
    let mut pk_w = Vec::with_capacity(records.len());
    let mut pk_rr = Vec::with_capacity(records.len());
    let mut fl_tilt = Vec::with_capacity(records.len());
    let mut fl_tbear = Vec::with_capacity(records.len());
    let mut sc_rad = Vec::with_capacity(records.len());
    let mut sc_h = Vec::with_capacity(records.len());
    let mut sc_w = Vec::with_capacity(records.len());
    let mut any_morph = false;

    let mut mlon = Vec::with_capacity(records.len());
    let mut mlat = Vec::with_capacity(records.len());
    let mut mdiam = Vec::with_capacity(records.len());
    let mut mrad = Vec::with_capacity(records.len());
    let mut msma = Vec::with_capacity(records.len());
    let mut msmi = Vec::with_capacity(records.len());
    let mut mori = Vec::with_capacity(records.len());
    let mut mdepth = Vec::with_capacity(records.len());
    let mut kdeg = Vec::with_capacity(records.len());

    for r in records {
        ids.push(r.id);
        lon.push(Some(r.longitude));
        lat.push(Some(r.latitude));
        diam.push(Some(r.diameter));
        rad.push(Some(0.5 * r.diameter));
        sma.push(Some(r.semimajor_axis));
        smi.push(Some(r.semiminor_axis));
        ori.push(Some(r.orientation));
        mtype.push(Some(r.morphology_type.clone()));
        time.push(r.time);

        if let Some(bm) = r.initial_morphometry {
            any_morph = true;
            rim_h.push(Some(bm.rim_height));
            rim_w.push(Some(bm.rim_width));
            fl_elev.push(Some(bm.floor_elevation));
            fl_rad.push(Some(bm.floor_radius));
            wall_c.push(Some(bm.wall_curvature));
            fl_blend.push(Some(bm.floor_blend));
            frac_ej.push(Some(bm.frac_ejrim));
            ej_prof.push(Some(bm.ejprofile));
            pk_h.push(Some(bm.peak_height));
            pk_w.push(Some(bm.peak_width));
            pk_rr.push(Some(bm.peak_ring_radius));
            fl_tilt.push(Some(bm.floor_tilt));
            fl_tbear.push(Some(bm.floor_tilt_bearing));
            sc_rad.push(Some(bm.scarp_radius));
            sc_h.push(Some(bm.scarp_height));
            sc_w.push(Some(bm.scarp_width));
        } else {
            rim_h.push(None);
            rim_w.push(None);
            fl_elev.push(None);
            fl_rad.push(None);
            wall_c.push(None);
            fl_blend.push(None);
            frac_ej.push(None);
            ej_prof.push(None);
            pk_h.push(None);
            pk_w.push(None);
            pk_rr.push(None);
            fl_tilt.push(None);
            fl_tbear.push(None);
            sc_rad.push(None);
            sc_h.push(None);
            sc_w.push(None);
        }

        if include_measured {
            mlon.push(r.measured_longitude.or(Some(r.longitude)));
            mlat.push(r.measured_latitude.or(Some(r.latitude)));
            let md = r.measured_diameter.unwrap_or(r.diameter);
            mdiam.push(Some(md));
            mrad.push(Some(0.5 * md));
            msma.push(r.measured_semimajor_axis.or(Some(r.semimajor_axis)));
            msmi.push(r.measured_semiminor_axis.or(Some(r.semiminor_axis)));
            mori.push(r.measured_orientation.or(Some(r.orientation)));
            mdepth.push(r.depth);
            kdeg.push(r.degradation_state);
        }
    }

    let mut columns = BTreeMap::new();
    columns.insert("longitude".to_string(), ColData::F64(lon));
    columns.insert("latitude".to_string(), ColData::F64(lat));
    columns.insert("diameter".to_string(), ColData::F64(diam));
    columns.insert("radius".to_string(), ColData::F64(rad));
    columns.insert("semimajor_axis".to_string(), ColData::F64(sma));
    columns.insert("semiminor_axis".to_string(), ColData::F64(smi));
    columns.insert("orientation".to_string(), ColData::F64(ori));
    columns.insert("morphology_type".to_string(), ColData::Str(mtype));
    columns.insert("time".to_string(), ColData::F64(time));

    if any_morph {
        columns.insert("rim_height".to_string(), ColData::F64(rim_h));
        columns.insert("rim_width".to_string(), ColData::F64(rim_w));
        columns.insert("floor_elevation".to_string(), ColData::F64(fl_elev));
        columns.insert("floor_radius".to_string(), ColData::F64(fl_rad));
        columns.insert("wall_curvature".to_string(), ColData::F64(wall_c));
        columns.insert("floor_blend".to_string(), ColData::F64(fl_blend));
        columns.insert("frac_ejrim".to_string(), ColData::F64(frac_ej));
        columns.insert("ejprofile".to_string(), ColData::F64(ej_prof));
        columns.insert("peak_height".to_string(), ColData::F64(pk_h));
        columns.insert("peak_width".to_string(), ColData::F64(pk_w));
        columns.insert("peak_ring_radius".to_string(), ColData::F64(pk_rr));
        columns.insert("floor_tilt".to_string(), ColData::F64(fl_tilt));
        columns.insert("floor_tilt_bearing".to_string(), ColData::F64(fl_tbear));
        columns.insert("scarp_radius".to_string(), ColData::F64(sc_rad));
        columns.insert("scarp_height".to_string(), ColData::F64(sc_h));
        columns.insert("scarp_width".to_string(), ColData::F64(sc_w));
    }

    if include_measured {
        columns.insert("measured_longitude".to_string(), ColData::F64(mlon));
        columns.insert("measured_latitude".to_string(), ColData::F64(mlat));
        columns.insert("measured_diameter".to_string(), ColData::F64(mdiam));
        columns.insert("measured_radius".to_string(), ColData::F64(mrad));
        columns.insert("measured_semimajor_axis".to_string(), ColData::F64(msma));
        columns.insert("measured_semiminor_axis".to_string(), ColData::F64(msmi));
        columns.insert("measured_orientation".to_string(), ColData::F64(mori));
        columns.insert("measured_depth".to_string(), ColData::F64(mdepth));
        columns.insert("degradation_state".to_string(), ColData::F64(kdeg));
    }

    CraterTable { ids, columns }
}

fn crater_table_to_records(
    table: &CraterTable,
    fallback_catalog: &BTreeMap<u64, SimCraterRecord>,
) -> Vec<SimCraterRecord> {
    let get_f64 = |col_name: &str, row: usize| -> Option<f64> {
        match table.columns.get(col_name)? {
            ColData::F64(v) => v.get(row).copied().flatten(),
            ColData::I64(v) => v.get(row).copied().flatten().map(|x| x as f64),
            ColData::U64(v) => v.get(row).copied().flatten().map(|x| x as f64),
            _ => None,
        }
    };
    let get_str = |col_name: &str, row: usize| -> Option<String> {
        match table.columns.get(col_name)? {
            ColData::Str(v) => v.get(row).cloned().flatten(),
            _ => None,
        }
    };

    let mut out = Vec::with_capacity(table.ids.len());
    for (i, &id) in table.ids.iter().enumerate() {
        let fb = fallback_catalog.get(&id);
        let diam = get_f64("diameter", i)
            .or_else(|| get_f64("measured_diameter", i))
            .or_else(|| fb.map(|r| r.diameter))
            .unwrap_or(1000.0);
        let lon = get_f64("longitude", i)
            .or_else(|| get_f64("measured_longitude", i))
            .or_else(|| fb.map(|r| r.longitude))
            .unwrap_or(0.0);
        let lat = get_f64("latitude", i)
            .or_else(|| get_f64("measured_latitude", i))
            .or_else(|| fb.map(|r| r.latitude))
            .unwrap_or(0.0);
        let sma = get_f64("semimajor_axis", i)
            .or_else(|| fb.map(|r| r.semimajor_axis))
            .unwrap_or(0.5 * diam);
        let smi = get_f64("semiminor_axis", i)
            .or_else(|| fb.map(|r| r.semiminor_axis))
            .unwrap_or(0.5 * diam);
        let ori = get_f64("orientation", i)
            .or_else(|| fb.map(|r| r.orientation))
            .unwrap_or(0.0);
        let mtype = get_str("morphology_type", i)
            .or_else(|| fb.map(|r| r.morphology_type.clone()))
            .unwrap_or_else(|| "simple".to_string());
        let time = get_f64("time", i).or_else(|| fb.and_then(|r| r.time));
        let depth = get_f64("measured_depth", i)
            .or_else(|| get_f64("depth", i))
            .or_else(|| {
                let rh = get_f64("measured_rim_height", i)?;
                let fd = get_f64("measured_floor_depth", i)
                    .or_else(|| get_f64("measured_floor_elevation", i))?;
                Some((rh - fd).max(0.0))
            })
            .or_else(|| fb.and_then(|r| r.depth));

        let has_stored_morph = [
            "rim_height",
            "floor_elevation",
            "floor_radius",
            "rim_width",
            "wall_curvature",
            "floor_blend",
            "ejprofile",
        ]
        .iter()
        .any(|k| get_f64(k, i).is_some());

        let initial_morphometry = if has_stored_morph {
            let settings = MorphometrySettings {
                valid_d_min: 0.0,
                valid_d_max: f64::INFINITY,
                compute_nominal: true,
                conserve_volume: false,
                peak_in_profile: true,
                ejecta_truncation: 20.0,
                transition_diameter: LUNAR_TRANSITION_DIAMETER,
            };
            let mut bm = fb.and_then(|r| r.initial_morphometry).unwrap_or_else(|| {
                let mut nom = sample_basicmoon_morphometry(
                    diam.max(1.0),
                    &mtype,
                    &settings,
                    &MorphometryOverrides::default(),
                    0,
                )
                .crater(diam.max(1.0), &mtype);
                nom.level_floor = mtype != "simple";
                nom
            });
            bm.diameter = diam;
            bm.radius = get_f64("radius", i).unwrap_or(0.5 * diam);
            if let Some(v) = get_f64("rim_height", i) {
                bm.rim_height = v;
            }
            if let Some(v) = get_f64("rim_width", i) {
                bm.rim_width = v;
            }
            if let Some(v) = get_f64("floor_elevation", i) {
                bm.floor_elevation = v;
            }
            if let Some(v) = get_f64("floor_radius", i) {
                bm.floor_radius = v;
            }
            if let Some(v) = get_f64("wall_curvature", i) {
                bm.wall_curvature = v;
            }
            if let Some(v) = get_f64("floor_blend", i) {
                bm.floor_blend = v;
            }
            if let Some(v) = get_f64("frac_ejrim", i) {
                bm.frac_ejrim = v;
            }
            if let Some(v) = get_f64("ejprofile", i) {
                bm.ejprofile = v;
            }
            if let Some(v) = get_f64("peak_height", i) {
                bm.peak_height = v;
            }
            if let Some(v) = get_f64("peak_width", i) {
                bm.peak_width = v;
            }
            if let Some(v) = get_f64("peak_ring_radius", i) {
                bm.peak_ring_radius = v;
            }
            if let Some(v) = get_f64("floor_tilt", i) {
                bm.floor_tilt = v;
            }
            if let Some(v) = get_f64("floor_tilt_bearing", i) {
                bm.floor_tilt_bearing = v;
            }
            if let Some(v) = get_f64("scarp_radius", i) {
                bm.scarp_radius = v;
            }
            if let Some(v) = get_f64("scarp_height", i) {
                bm.scarp_height = v;
            }
            if let Some(v) = get_f64("scarp_width", i) {
                bm.scarp_width = v;
            }
            Some(bm)
        } else {
            fb.and_then(|r| r.initial_morphometry)
        };

        out.push(SimCraterRecord {
            id,
            longitude: lon,
            latitude: lat,
            diameter: diam,
            semimajor_axis: sma,
            semiminor_axis: smi,
            orientation: ori,
            measured_longitude: get_f64("measured_longitude", i).or(Some(lon)),
            measured_latitude: get_f64("measured_latitude", i).or(Some(lat)),
            measured_diameter: get_f64("measured_diameter", i).or(Some(diam)),
            measured_semimajor_axis: get_f64("measured_semimajor_axis", i).or(Some(sma)),
            measured_semiminor_axis: get_f64("measured_semiminor_axis", i).or(Some(smi)),
            measured_orientation: get_f64("measured_orientation", i).or(Some(ori)),
            depth,
            morphology_type: mtype,
            degradation_state: get_f64("degradation_state", i),
            time,
            initial_morphometry,
        });
    }
    out
}

/// Write `vals` into `field` at `ids`, replacing or adding; non-finite values leave a point as it
/// was. Returns how many points changed.
fn merge_values(field: &mut Array1<f64>, ids: &[usize], vals: &[f64], overwrite: bool) -> usize {
    let mut n = 0;
    for (&i, &v) in ids.iter().zip(vals) {
        if v.is_finite() {
            if overwrite {
                field[i] = v;
            } else {
                field[i] += v;
            }
            n += 1;
        }
    }
    n
}

/// The nodes on the corners of `faces`, sorted and without repeats.
fn nodes_of_faces(grid: &SurfaceGrid, faces: &[usize]) -> Vec<usize> {
    let mut nodes: Vec<usize> = faces
        .iter()
        .flat_map(|&f| grid.face_node_connectivity.row(f).to_vec())
        .filter(|&n| n >= 0 && (n as usize) < grid.n_node)
        .map(|n| n as usize)
        .collect();
    nodes.sort_unstable();
    nodes.dedup();
    nodes
}

fn validate_layer_name(name: &str) -> Result<()> {
    let ok = !name.is_empty()
        && !name.starts_with(|c: char| c.is_ascii_digit())
        && name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
    if !ok {
        return Err(CratermakerError::InvalidInput(format!(
            "'{name}' is not a valid data layer name: use letters, digits and underscores, not starting with a digit."
        )));
    }
    if RESERVED_LAYER_NAMES.contains(&name) {
        return Err(CratermakerError::InvalidInput(format!(
            "'{name}' is a built-in surface variable; choose another name for the data layer."
        )));
    }
    Ok(())
}

fn var_to_f64(data: &VarData) -> Option<Vec<f64>> {
    match data {
        VarData::F64(v) => Some(v.clone()),
        VarData::F32(v) => Some(v.iter().map(|&x| x as f64).collect()),
        VarData::I64(v) => Some(v.iter().map(|&x| x as f64).collect()),
        VarData::I32(v) => Some(v.iter().map(|&x| x as f64).collect()),
        VarData::U64(v) => Some(v.iter().map(|&x| x as f64).collect()),
        VarData::U32(v) => Some(v.iter().map(|&x| x as f64).collect()),
        VarData::Bool(v) => Some(v.iter().map(|&x| x as f64).collect()),
    }
}

/// Nominal final crater diameter (`m`) corresponding to `spec` under `config` scaling laws.
pub fn estimate_crater_diameter_m(config: &SimulationConfig, spec: &ManualCraterSpec) -> f64 {
    if let Some(proj_d) = spec.projectile_diameter_m {
        if let Ok(mut model) = build_impact_model(config) {
            model.monte_carlo = false;
            let given = Given {
                velocity: spec.velocity_m_s,
                angle: spec.angle_deg,
                direction: spec.direction_deg,
                morphology_type: spec
                    .morphology_override
                    .as_deref()
                    .and_then(|s| MorphologyType::parse(s).ok()),
            };
            let mut rng = new_rng(Some(0), 0);
            if let Ok(imp) = model.sample(&mut rng, SizeKind::Projectile, proj_d.max(0.01), &given)
            {
                return imp.diameter.max(1.0);
            }
        }
        return (proj_d * 15.0).max(1.0);
    }
    spec.diameter_m.unwrap_or(25_000.0).max(1.0)
}

/// Inverse nominal projectile diameter (`m`) needed to produce `crater_diameter_m` under `config` & `spec`.
pub fn estimate_projectile_diameter_m(
    config: &SimulationConfig,
    crater_diameter_m: f64,
    spec: &ManualCraterSpec,
) -> f64 {
    if let Ok(mut model) = build_impact_model(config) {
        model.monte_carlo = false;
        let given = Given {
            velocity: spec.velocity_m_s,
            angle: spec.angle_deg,
            direction: spec.direction_deg,
            morphology_type: spec
                .morphology_override
                .as_deref()
                .and_then(|s| MorphologyType::parse(s).ok()),
        };
        let mut rng = new_rng(Some(0), 0);
        if let Ok(imp) = model.sample(
            &mut rng,
            SizeKind::Final,
            crater_diameter_m.max(1.0),
            &given,
        ) {
            return imp.projectile_diameter.max(0.01);
        }
    }
    (crater_diameter_m / 15.0).max(0.01)
}

fn copy_dir_recursive(src: &Path, dst: &Path) -> Result<()> {
    fs::create_dir_all(dst).map_err(|e| {
        CratermakerError::Storage(format!("Failed to create {}: {e}", dst.display()))
    })?;
    for entry in fs::read_dir(src)
        .map_err(|e| CratermakerError::Storage(format!("Failed to read {}: {e}", src.display())))?
    {
        let entry = entry.map_err(|e| CratermakerError::Storage(e.to_string()))?;
        let path = entry.path();
        let target = dst.join(entry.file_name());
        if path.is_dir() {
            copy_dir_recursive(&path, &target)?;
        } else {
            fs::copy(&path, &target).map_err(|e| {
                CratermakerError::Storage(format!(
                    "Failed to copy {} -> {}: {e}",
                    path.display(),
                    target.display()
                ))
            })?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::simulation::polygon::RegionShape;

    /// A global geographic GeoTIFF of the Moon whose value is the latitude, with no data (NaN)
    /// between 100E and 140E.
    fn write_latitude_raster(path: &Path, radius_m: f64) {
        use gdal::DriverManager;
        use gdal::raster::Buffer;
        let (w, h, res) = (720usize, 360usize, 0.5);
        let data: Vec<f32> = (0..h)
            .flat_map(|r| {
                (0..w).map(move |c| {
                    let lon = -180.0 + (c as f64 + 0.5) * res;
                    let lat = 90.0 - (r as f64 + 0.5) * res;
                    if (100.0..140.0).contains(&lon) {
                        f32::NAN
                    } else {
                        lat as f32
                    }
                })
            })
            .collect();
        let drv = DriverManager::get_driver_by_name("GTiff").unwrap();
        let mut ds = drv.create_with_band_type::<f32, _>(path, w, h, 1).unwrap();
        ds.set_projection(&crate::gis::planetary_geographic_wkt("Moon", radius_m))
            .unwrap();
        ds.set_geo_transform(&[-180.0, res, 0.0, 90.0, 0.0, -res])
            .unwrap();
        let mut band = ds.rasterband(1).unwrap();
        band.set_no_data_value(Some(f64::NAN)).unwrap();
        band.write((0, 0), (w, h), &mut Buffer::new((w, h), data))
            .unwrap();
    }

    // ---- Network tests: the GUI's equivalents of gallery examples 1.5, 1.7 and 1.9. ----
    // Run with `cargo test -p cratermaker-core --features gdal -- --ignored network_`. With
    // `CM_NETWORK_OUT` set, each writes `<name>.csv` (face lon, lat, value) there for comparison
    // with the Python package.

    fn network_sim_dir(name: &str) -> PathBuf {
        match std::env::var_os("CM_NETWORK_OUT") {
            Some(dir) => PathBuf::from(dir).join(name),
            None => std::env::temp_dir().join(format!("cm_{name}_{}", std::process::id())),
        }
    }

    fn write_face_csv(sim: &Simulation, name: &str, values: &[f64]) {
        let Some(dir) = std::env::var_os("CM_NETWORK_OUT") else {
            return;
        };
        let mut out = String::from("lon,lat,value\n");
        for ((lon, lat), v) in sim.grid.face_lon.iter().zip(&sim.grid.face_lat).zip(values) {
            out.push_str(&format!("{lon},{lat},{v}\n"));
        }
        fs::write(PathBuf::from(dir).join(format!("{name}.csv")), out).unwrap();
    }

    fn lunar_datasurface(name: &str, location: (f64, f64), radius_m: f64, pix: f64) -> Simulation {
        let dir = network_sim_dir(name);
        let _ = fs::remove_dir_all(&dir);
        let mut cfg = SimulationConfig {
            sim_dir: dir,
            ..SimulationConfig::default()
        };
        cfg.surface.model = SurfaceModelKind::DataSurface;
        cfg.surface.local_location = location;
        cfg.surface.local_radius = radius_m;
        cfg.surface.pix = pix;
        Simulation::create(cfg).expect("build the DataSurface")
    }

    /// Example 1.5: a DataSurface on Kepler crater from automatically chosen LOLA DEMs.
    #[test]
    #[ignore = "network"]
    fn network_kepler_datasurface() {
        let sim = lunar_datasurface("kepler", (321.9913, 8.121), 50e3, 200.0);
        let s = &sim.config.surface;
        assert_eq!(s.dem_files.len(), 1);
        assert!(
            s.dem_files[0].ends_with("/ldem_128_float.xml"),
            "{:?}",
            s.dem_files
        );
        assert!((s.pix - 236.901_175_188_667_8).abs() < 1e-6, "{}", s.pix);
        let sd = s.superdomain_dem_file.as_deref().unwrap();
        assert!(sd.ends_with("/ldem_4_float.xml"), "{sd}");
        let local = sim.local_region.as_ref().unwrap().face_indices.to_vec();
        let elev: Vec<f64> = local
            .iter()
            .map(|&f| sim.face_elevation[f as usize])
            .collect();
        let (lo, hi) = elev
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), &z| (l.min(z), h.max(z)));
        // Kepler is ~31 km across and ~2.6 km deep.
        assert!(hi - lo > 2_000.0 && hi - lo < 6_000.0, "relief {lo}..{hi}");
        write_face_csv(&sim, "kepler", sim.face_elevation.as_slice().unwrap());
    }

    /// Example 1.7: Phobos's global DEM (USGS GeoTIFF) on an icosphere.
    #[test]
    #[ignore = "network"]
    fn network_phobos_dem() {
        let dir = network_sim_dir("phobos");
        let _ = fs::remove_dir_all(&dir);
        let mut cfg = SimulationConfig {
            sim_dir: dir,
            ..SimulationConfig::default()
        };
        cfg.apply_target_defaults("Phobos");
        cfg.surface.grid_level = 7;
        let mut sim = Simulation::create(cfg).unwrap();
        let spec = RasterApplySpec {
            sources: vec![
                "https://planetarymaps.usgs.gov/mosaic/Phobos_ME_HRSC_DEM_Global_2ppd.tif".into(),
            ],
            target: RasterTarget::Elevation,
            region: RegionShape::FullDomain,
            overwrite: true,
            resampling_order: 1,
        };
        let n = sim.apply_raster(&spec, true).unwrap();
        assert_eq!(n, sim.grid.n_face + sim.grid.n_node);
        let (lo, hi) = sim
            .face_elevation
            .iter()
            .fold((f64::MAX, f64::MIN), |(l, h), &z| (l.min(z), h.max(z)));
        assert!(hi - lo > 5_000.0 && hi - lo < 30_000.0, "relief {lo}..{hi}");
        write_face_csv(&sim, "phobos", sim.face_elevation.as_slice().unwrap());
    }

    /// Example 1.9: Diviner bolometric temperature anomaly painted on Bandfield crater.
    #[test]
    #[ignore = "network"]
    fn network_bandfield_diviner_layer() {
        // The Python DataSurface's default pixel size for this radius (about 1e6 local faces).
        let pix = (PI * 20e3_f64.powi(2) / 1e6).sqrt();
        let mut sim = lunar_datasurface("bandfield", (90.7652, -5.3949), 20e3, pix);
        assert!(
            sim.config.surface.dem_files[0].ends_with("/sldem2015_512_30s_00s_090_135_float.xml")
        );
        let spec = RasterApplySpec {
            sources: vec![
                "https://pds-geosciences.wustl.edu/lro/urn-nasa-pds-lro_diviner_derived1/data_derived_ghrm/geotiff/dghrm_tbol_anom_70s70n_tif.xml".into(),
            ],
            target: RasterTarget::DataLayer {
                name: "tbol_anom".into(),
                long_name: Some("Diviner Negative Bolometric Temperature Anomaly".into()),
                units: Some("K".into()),
            },
            region: RegionShape::LocalRegion,
            overwrite: true,
            resampling_order: 3,
        };
        let n = sim.apply_raster(&spec, true).unwrap();
        let n_local = sim.local_region.as_ref().unwrap().face_indices.len();
        assert_eq!(n, n_local);
        let vals = var_to_f64(&sim.data_layers["tbol_anom"].data).unwrap();
        let coldest = vals.iter().copied().fold(f64::MAX, f64::min);
        assert!(coldest < -2.0, "coldest anomaly {coldest}");
        write_face_csv(&sim, "bandfield", &vals);
    }

    #[test]
    fn rasters_paint_elevation_and_data_layers() {
        let tmp = std::env::temp_dir().join(format!("cm_raster_apply_{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp);
        fs::create_dir_all(&tmp).unwrap();
        let tif = tmp.join("lat.tif");
        let mut cfg = SimulationConfig {
            sim_dir: tmp.join("sim"),
            ..SimulationConfig::default()
        };
        cfg.surface.grid_level = 4;
        write_latitude_raster(&tif, cfg.target.radius_m);
        let tif = tif.to_str().unwrap().to_string();
        let mut sim = Simulation::create(cfg).unwrap();
        // Inside the gap no data; near its edges either; elsewhere the latitude.
        let in_gap = |lon: f64| (100.5..139.5).contains(&lon.rem_euclid(360.0));
        let near_gap = |lon: f64| (99.5..140.5).contains(&lon.rem_euclid(360.0));

        // Elevation over the whole surface, replacing the old values; the gap keeps them (0).
        let spec = RasterApplySpec {
            sources: vec![tif.clone()],
            target: RasterTarget::Elevation,
            region: RegionShape::FullDomain,
            overwrite: true,
            resampling_order: 1,
        };
        let n_elev = sim.apply_raster(&spec, false).unwrap();
        assert!(n_elev > sim.grid.n_face / 2);
        for f in 0..sim.grid.n_face {
            let (lon, lat) = (sim.grid.face_lon[f], sim.grid.face_lat[f]);
            if in_gap(lon) {
                assert_eq!(
                    sim.face_elevation[f], 0.0,
                    "gap face {f} lon {lon} lat {lat}"
                );
            } else if !near_gap(lon) && lat.abs() < 89.0 {
                assert!(
                    (sim.face_elevation[f] - lat).abs() < 1e-4,
                    "face {f} lon {lon} lat {lat} got {}",
                    sim.face_elevation[f]
                );
            }
        }
        for n in 0..sim.grid.n_node {
            let (lon, lat) = (sim.grid.node_lon[n], sim.grid.node_lat[n]);
            if !near_gap(lon) && lat.abs() < 89.0 {
                assert!(
                    (sim.node_elevation[n] - lat).abs() < 1e-4,
                    "node {n} lon {lon} lat {lat} got {}",
                    sim.node_elevation[n]
                );
            }
        }

        // A new data layer in a cap: 0 outside it, the raster inside; then added to itself.
        let cap = RegionShape::SphericalCap {
            lon_deg: 0.0,
            lat_deg: 10.0,
            radius_m: 400e3,
        };
        let mut spec = RasterApplySpec {
            sources: vec![tif.clone()],
            target: RasterTarget::DataLayer {
                name: "lat_copy".into(),
                long_name: Some("Latitude copy".into()),
                units: Some("deg".into()),
            },
            region: cap.clone(),
            overwrite: true,
            resampling_order: 3,
        };
        let n_cap = sim.apply_raster(&spec, false).unwrap();
        assert!(n_cap > 0);
        spec.overwrite = false;
        assert_eq!(sim.apply_raster(&spec, true).unwrap(), n_cap);
        assert_eq!(sim.max_saved_interval(), 1);

        let sim = Simulation::open(&sim.config.sim_dir).unwrap();
        let layer = &sim.data_layers["lat_copy"];
        assert_eq!(layer.attrs["long_name"], "Latitude copy");
        assert_eq!(layer.attrs["units"], "deg");
        let vals = var_to_f64(&layer.data).unwrap();
        let (cap_faces, _) = select_faces_and_area(
            &cap,
            sim.grid.face_lon.as_slice().unwrap(),
            sim.grid.face_lat.as_slice().unwrap(),
            sim.face_area_m2.as_slice().unwrap(),
            None,
            sim.config.target.radius_m,
        );
        assert_eq!(cap_faces.len(), n_cap);
        for (f, &val) in vals.iter().enumerate() {
            let want = if cap_faces.contains(&f) {
                2.0 * sim.grid.face_lat[f]
            } else {
                0.0
            };
            assert!((val - want).abs() < 1e-4, "face {f}: {val} vs {want}");
            assert!(
                (sim.face_elevation[f] - sim.grid.face_lat[f]).abs() < 1e-4
                    || near_gap(sim.grid.face_lon[f])
                    || sim.grid.face_lat[f].abs() >= 89.0
            );
        }

        // Bad names and missing files are errors that leave the simulation alone.
        let mut sim = sim;
        for bad in ["face_elevation", "2fast", "has space"] {
            spec.target = RasterTarget::DataLayer {
                name: bad.into(),
                long_name: None,
                units: None,
            };
            assert!(sim.apply_raster(&spec, false).is_err(), "{bad}");
        }
        spec.sources = vec![tmp.join("missing.tif").to_str().unwrap().to_string()];
        spec.target = RasterTarget::Elevation;
        let err = sim.apply_raster(&spec, false).unwrap_err().to_string();
        assert!(err.contains("Could not open raster"), "{err}");
        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn pure_rust_simulation_end_to_end_branch_and_scrub() {
        let tmp =
            std::env::temp_dir().join(format!("cm_pure_rust_sim_{}_{}", std::process::id(), 17));
        let branch_dir = tmp.with_extension("branched");
        let _ = fs::remove_dir_all(&tmp);
        let _ = fs::remove_dir_all(&branch_dir);

        let mut cfg = SimulationConfig {
            sim_dir: tmp.clone(),
            ..SimulationConfig::default()
        };
        cfg.surface.grid_level = 5; // 10,242 faces (pix ~60 km) -> fast & well-resolved for 250-450 km craters
        cfg.subsurface.enabled = true;
        cfg.subsurface.initial_regolith_m = 5.0;
        cfg.morphology.model = MorphologyModelKind::RealMoon;

        let mut sim = Simulation::create(cfg).expect("create pure-Rust Simulation");
        assert_eq!(sim.grid.n_face, 10_242);
        assert_eq!(sim.saved_intervals(), vec![0]);

        // Apply a regional mare basalt spherical polygon deposit
        let dep = SubsurfaceDepositSpec {
            label: "Mare Patch".to_string(),
            material_name: "mare_basalt".to_string(),
            thickness_m: 120.0,
            fragmented: 0.0,
            age_ma: Some(3500.0),
            add_to_surface_elevation: true,
            shape: RegionShape::SphericalPolygon {
                vertices_lonlat: vec![(-20.0, -20.0), (20.0, -20.0), (20.0, 20.0), (-20.0, 20.0)],
            },
        };
        let n_dep = sim
            .apply_subsurface_deposit(&dep, true)
            .expect("apply polygon deposit");
        assert!(n_dep > 50);
        assert_eq!(sim.max_saved_interval(), 1);

        // Emplace a manual RealMoon complex crater inside the mare patch
        let rec = sim
            .emplace_crater(
                &ManualCraterSpec {
                    lon_deg: 0.0,
                    lat_deg: 0.0,
                    diameter_m: Some(360_000.0),
                    age_ma: Some(3200.0),
                    ..ManualCraterSpec::default()
                },
                true,
            )
            .expect("emplace RealMoon crater")
            .expect("crater formed");
        assert!(rec.diameter > 300_000.0);
        assert_eq!(sim.max_saved_interval(), 2);
        assert!(!sim.observed_craters.is_empty());

        // Populate a stochastic interval
        sim.config.smallest_crater = Some(150_000.0);
        let summary = sim
            .populate_interval(3900.0, 3700.0, Some(6), None, None)
            .expect("populate_interval");
        assert_eq!(summary.interval, 3);
        assert!(!summary.cancelled);

        // Reopen from disk and scrub across intervals 0..=3
        let mut reopened = Simulation::open(&tmp).expect("reopen sim_dir");
        assert_eq!(reopened.saved_intervals(), vec![0, 1, 2, 3]);
        reopened.load_interval(0).expect("scrub to 0");
        assert!(reopened.observed_craters.is_empty());
        assert!(reopened.face_elevation.iter().all(|&z| z.abs() < 1e-9));

        reopened.load_interval(2).expect("scrub to 2");
        assert!(!reopened.observed_craters.is_empty());

        // Branch from interval 2 into a sibling sim_dir without modifying original
        let branched = reopened
            .branch_to_dir(2, &branch_dir)
            .expect("branch_to_dir");
        assert_eq!(branched.saved_intervals(), vec![0, 1, 2]);
        assert_eq!(reopened.saved_intervals(), vec![0, 1, 2, 3]);

        let _ = fs::remove_dir_all(&tmp);
        let _ = fs::remove_dir_all(&branch_dir);
    }

    #[test]
    fn pause_and_resume_mid_interval_retains_craters_and_time_interval_resolves() {
        use crate::simulation::config::{IntervalSubdivisionMode, PopulateSpec, RunScheduleMode};

        let tmp =
            std::env::temp_dir().join(format!("cm_pause_resume_{}_{}", std::process::id(), 29));
        let _ = fs::remove_dir_all(&tmp);

        let mut cfg = SimulationConfig {
            sim_dir: tmp.clone(),
            seed: Some(1234),
            ..SimulationConfig::default()
        };
        cfg.surface.grid_level = 5;
        cfg.smallest_crater = Some(130_000.0);

        let prod_model = cfg
            .production
            .build_model(&cfg.target.name, cfg.target.radius_m)
            .expect("build prod model");

        // Verify equal time_interval subdivision in both Time and N>D schedule modes
        let sched_time = RunScheduleSpec {
            mode: RunScheduleMode::Time,
            subdivision: IntervalSubdivisionMode::TimeInterval,
            time_start_ma: 1000.0,
            time_end_ma: 150.0,
            time_interval_ma: 300.0,
            ..RunScheduleSpec::default()
        };
        let ivs = sched_time
            .resolve_intervals(&prod_model)
            .expect("resolve time_interval");
        assert_eq!(ivs, vec![(1000.0, 700.0), (700.0, 400.0), (400.0, 150.0)]);

        let pop = PopulateSpec {
            mode: RunScheduleMode::NumberDensity,
            d_ref_m: 1_000.0,
            n_per_1e6km2: 2_500.0,
            ..PopulateSpec::default()
        };
        let (pt0, pt1) = pop.resolve_time_span(&prod_model).expect("populate span");
        assert!(pt0 > 1000.0 && pt1 == 0.0);

        // Verify mid-interval pause retains formed craters and resume completes the interval
        let mut sim = Simulation::create(cfg).expect("create sim");
        let cancel = AtomicBool::new(false);
        let mut seen = 0usize;
        let mut cb = |prog: &SimulationProgress, _: &[f64], _: &[f64]| {
            seen = prog.crater_index;
            if prog.crater_index >= 2 && prog.total_craters > 2 {
                cancel.store(true, Ordering::Relaxed);
            }
        };
        let partial = sim
            .populate_interval(3950.0, 3500.0, Some(6), Some(&cancel), Some(&mut cb))
            .expect("populate with pause");
        if partial.cancelled {
            assert!(seen >= 2);
            assert!(sim.has_paused_run());
            assert!(
                sim.face_elevation.iter().any(|&z| z.abs() > 1.0),
                "paused simulation must retain formed craters on mesh"
            );
            assert!(!sim.emplaced_craters.is_empty());

            cancel.store(false, Ordering::Relaxed);
            let resumed = sim
                .resume_active_paused_interval(Some(&cancel), None)
                .expect("resume")
                .expect("had active paused interval");
            assert!(!resumed.cancelled);
            assert!(!sim.has_paused_run());
            assert_eq!(sim.config.interval, 1);
            assert_eq!(sim.max_saved_interval(), 1);
        }

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn subsurface_composition_ragged_key_and_legacy_fallback_work() {
        let tmp = std::env::temp_dir().join(format!(
            "cm_subsurface_key_test_{}_{}",
            std::process::id(),
            31
        ));
        let _ = fs::remove_dir_all(&tmp);

        let mut cfg = SimulationConfig {
            sim_dir: tmp.clone(),
            ..SimulationConfig::default()
        };
        cfg.surface.grid_level = 3;
        cfg.subsurface.enabled = true;
        cfg.subsurface.initial_regolith_m = 4.0;
        cfg.set_scaling_model(ScalingModelKind::Ctem);

        let mut sim = Simulation::create(cfg).expect("create sim with ctem and subsurface");
        let ragged_iv0 = sim
            .surface_store
            .load_ragged_interval(0, None)
            .expect("load ragged iv 0");
        assert!(
            ragged_iv0.contains_key(SUBSURFACE_COMPOSITION_KEY),
            "must persist canonical 'subsurface_composition' ragged key"
        );
        assert!(!ragged_iv0.contains_key("composition"));

        // Write a synthetic interval 99 using legacy `"composition"` key and verify `load_interval` reads it
        let mut legacy_ragged = BTreeMap::new();
        legacy_ragged.insert("crater_id".to_string(), sim.crater_tags.clone());
        legacy_ragged.insert(
            "composition".to_string(),
            sim.composition
                .as_ref()
                .unwrap()
                .to_ragged_face_data()
                .unwrap(),
        );
        let mut vars = BTreeMap::new();
        vars.insert(
            "face_elevation".to_string(),
            VarPayload {
                dims: vec!["n_face".to_string()],
                shape: vec![sim.grid.n_face],
                attrs: serde_json::Map::new(),
                data: VarData::F64(sim.face_elevation.to_vec()),
            },
        );
        let mut tv = BTreeMap::new();
        tv.insert("time".to_string(), 3000.0);
        sim.surface_store.save_interval(99, &vars, &tv).unwrap();
        sim.surface_store
            .save_ragged_interval(99, &legacy_ragged)
            .unwrap();

        sim.composition = None;
        sim.load_interval(99).expect("load legacy composition key");
        assert!(sim.composition.is_some());

        let _ = fs::remove_dir_all(&tmp);
    }

    #[test]
    fn cancelled_grid_rebuild_preserves_existing_sim_dir_and_cancelled_emplace_is_atomic() {
        let tmp = std::env::temp_dir().join(format!(
            "cm_cancel_preservation_test_{}_{}",
            std::process::id(),
            43
        ));
        let _ = fs::remove_dir_all(&tmp);

        let mut cfg = SimulationConfig {
            sim_dir: tmp.clone(),
            seed: Some(777),
            ..SimulationConfig::default()
        };
        cfg.surface.grid_level = 4;
        cfg.subsurface.enabled = true;
        cfg.subsurface.initial_regolith_m = 6.0;

        let mut sim = Simulation::create(cfg.clone()).expect("initial create");
        let rec = sim
            .emplace_crater(
                &ManualCraterSpec {
                    lon_deg: 10.0,
                    lat_deg: -5.0,
                    diameter_m: Some(280_000.0),
                    ..ManualCraterSpec::default()
                },
                true,
            )
            .expect("emplace initial crater")
            .expect("crater formed");
        assert_eq!(sim.max_saved_interval(), 1);

        // Snapshot state before a cancelled manual crater emplacement
        let pre_elev = sim.face_elevation.clone();
        let pre_reg = sim.regolith_thickness.clone();
        let pre_rng = get_state(&sim.rng);
        let pre_col0_reg = sim.composition.as_ref().unwrap().columns[0].regolith_thickness(0.5);
        let pre_cancelled = AtomicBool::new(true);
        let err = sim
            .emplace_crater_with_cancel(
                &ManualCraterSpec {
                    lon_deg: 10.0,
                    lat_deg: -5.0,
                    diameter_m: Some(320_000.0),
                    ..ManualCraterSpec::default()
                },
                true,
                Some(&pre_cancelled),
            )
            .expect_err("must cancel immediately");
        assert!(err.is_cancelled());
        assert_eq!(sim.face_elevation, pre_elev);
        assert_eq!(sim.regolith_thickness, pre_reg);
        assert_eq!(get_state(&sim.rng), pre_rng);
        assert_eq!(
            sim.composition.as_ref().unwrap().columns[0].regolith_thickness(0.5),
            pre_col0_reg
        );
        assert_eq!(sim.max_saved_interval(), 1);
        drop(sim);

        // Attempt a mid-build cancelled rebuild on the same `sim_dir`
        let mut rebuild_cfg = cfg;
        rebuild_cfg.surface.model = SurfaceModelKind::Arbitrary;
        rebuild_cfg.surface.arbitrary_n_face = 40_000;
        let rebuild_cancel = AtomicBool::new(false);
        let mut stage_cb = |_msg: &str, frac: f32| {
            if frac >= 0.15 {
                rebuild_cancel.store(true, Ordering::Relaxed);
            }
        };
        let rebuild_res = Simulation::create_with_options(
            rebuild_cfg,
            Some(&rebuild_cancel),
            Some(&mut stage_cb),
        );
        assert!(rebuild_res.is_err());
        assert!(rebuild_res.err().unwrap().is_cancelled());

        // Existing `sim_dir` must still open cleanly at Interval 1 with `rec` intact and no staging dirs!
        let reopened = Simulation::open(&tmp).expect("reopen preserved sim_dir");
        assert_eq!(reopened.saved_intervals(), vec![0, 1]);
        assert!(reopened.catalog_craters.contains_key(&rec.id));
        for entry in fs::read_dir(&tmp).unwrap().flatten() {
            let name = entry.file_name().to_string_lossy().to_string();
            assert!(
                !name.starts_with(".data.staging"),
                "leftover staging dir: {name}"
            );
        }

        let _ = fs::remove_dir_all(&tmp);
    }
}
