//! Pure-Rust 3D planetary simulation workbench and GUI for Cratermaker (`iced 0.14` + `wgpu`).

pub mod app;
pub mod bundle;
pub mod camera;
pub mod canvases;
pub mod colormap;
pub mod datasource;
pub mod exporters;
pub mod overlays;
pub mod scene;
pub mod selftest;
pub mod ui_bottom;
pub mod ui_header;
pub mod ui_left;
pub mod ui_right;
pub mod updater;
pub mod viewport;
pub mod wgpu_renderer;

use camera::{RegionCap, ViewMode, ViewportCamera};
use canvases::{
    BoreholeViewData, CsfdPlotMode, CsfdStats, compute_region_csfd, extract_borehole_from_sim,
};
use colormap::Colormap;
use cratermaker_core::counting::MeasuredMorphometry;
use cratermaker_core::gis::geodesic_ellipse_lonlat;
use cratermaker_core::morphology::basicmoon::BasicMoonCrater;
use cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER;
use cratermaker_core::simulation::polygon::point_in_spherical_polygon;
use cratermaker_core::simulation::{
    ManualCraterSpec, PopulateSpec, ProtectedZoneSpec, RegionShape, RunScheduleSpec,
    SHOWCASE_DEMO_FOCUS_LONLAT, SHOWCASE_DEMO_INSPECT_LONLAT, SimCraterRecord, Simulation,
    SimulationConfig, SubsurfaceDepositSpec, SurfaceModelKind, estimate_crater_diameter_m,
    estimate_projectile_diameter_m,
};
use cratermaker_core::surface::spherical_distance_m;
use overlays::{LineVertex, OverlayBuildContext, OverlaySettings, build_overlay_lines};
use scene::{LoadedScene, PresetEntry, RenderMesh, discover_presets};
use std::fs::{self, File};
use std::io::BufWriter;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use viewport::{CapTarget, PolygonTarget};
use wgpu_renderer::{FrameLightingParams, SceneUniforms};

const DEFAULT_WINDOW_WIDTH: u32 = 1440;
const DEFAULT_WINDOW_HEIGHT: u32 = 900;
const MIN_CLI_REGION_RADIUS_M: f64 = 50.0;
const DEFAULT_MANUAL_CRATER_LON_DEG: f64 = 15.0;
const DEFAULT_MANUAL_CRATER_LAT_DEG: f64 = 10.0;
const DEFAULT_MANUAL_CRATER_DIAM_M: f64 = 120_000.0;
const DEFAULT_DEPOSIT_THICKNESS_M: f64 = 250.0;
const DEFAULT_DEPOSIT_AGE_MA: f64 = 3500.0;
const DEFAULT_DEPOSIT_LON_DEG: f64 = 18.0;
const DEFAULT_DEPOSIT_LAT_DEG: f64 = 14.0;
const DEFAULT_DEPOSIT_RADIUS_M: f64 = 320_000.0;
const DEFAULT_ZONE_MAX_DIAM_KM: f64 = 15.0;
const DEFAULT_ZONE_STANDOFF_RADII: f64 = 3.0;
const DEFAULT_MANUAL_VMIN: f32 = -4000.0;
const DEFAULT_MANUAL_VMAX: f32 = 4000.0;
const DEFAULT_SENSING_DEPTH_M: f64 = 1.0;
const MIN_SENSING_DEPTH_CLAMP_M: f64 = 0.01;
const MAX_SENSING_DEPTH_CLAMP_M: f64 = 5_000.0;
const MIN_VERTICAL_EXAG: f32 = 0.1;
const MAX_VERTICAL_EXAG: f32 = 30.0;
const MAX_CLI_VERTICAL_EXAG: f32 = 50.0;
const DEFAULT_SUN_AZIMUTH_DEG: f32 = 315.0;
const DEFAULT_SUN_ELEVATION_DEG: f32 = 35.0;
const DEFAULT_AMBIENT_STRENGTH: f32 = 0.05;
const DEFAULT_LOCAL_FALLBACK_RADIUS_FRAC: f64 = 0.14;
const RING_HIT_TOLERANCE_PX: f32 = 12.0;
const BOREHOLE_HIT_TOLERANCE_PX: f32 = 13.0;
const CAP_RING_PICK_SEGMENTS: usize = 64;
const CAP_BOX_PICK_SEGMENTS: usize = 24;
const CRATER_HIT_RADIUS_SCALE: f64 = 1.12;
const CRATER_INSPECT_RADIUS_SCALE: f64 = 1.15;
const MIN_EMPLACE_DIAM_M: f64 = 50.0;
const MAX_EMPLACE_DIAM_BODY_FRAC: f64 = 1.8;
const MIN_EMPLACE_VELOCITY_M_S: f64 = 500.0;
const MAX_EMPLACE_VELOCITY_M_S: f64 = 100_000.0;

/// Command-line options for `cratermaker-gui`.
#[derive(Debug, Clone, Default)]
pub struct CliOptions {
    /// Print CLI usage text and exit without launching a window.
    pub show_help: bool,
    /// Print package version and exit without launching a window.
    pub show_version: bool,
    /// Optional `.vtksz` or `sim_dir` path to open on launch.
    pub open_path: Option<PathBuf>,
    /// Substring query to match against discovered presets.
    pub preset_query: Option<String>,
    /// Launch with a freshly generated multi-interval Moon showcase simulation.
    pub demo_sim: bool,
    /// Print discovered gallery and local simulation presets and exit.
    pub list_presets: bool,
    /// Render the 3D viewport offscreen to a PNG file and exit.
    pub screenshot_path: Option<PathBuf>,
    /// Capture the full GUI window + 3D viewport to a PNG file and exit.
    pub ui_screenshot_path: Option<PathBuf>,
    /// Initial window or offscreen render width in pixels.
    pub width: u32,
    /// Initial window or offscreen render height in pixels.
    pub height: u32,
    /// Optional initial `Global` or `Local` projection mode.
    pub mode: Option<ViewMode>,
    /// Optional initial spherical cap region override.
    pub region: Option<RegionCap>,
    /// Optional initial colormap override.
    pub colormap: Option<Colormap>,
    /// Optional initial vertical exaggeration override.
    pub vertical_exag: Option<f32>,
    /// Optional initial simulation interval index (`0..N-1`).
    pub interval_idx: Option<usize>,
    /// Optional initial scalar field name (`"none"`, `"face_elevation"`, etc.).
    pub scalar_name: Option<String>,
    /// Optional initial 2D UI theme name.
    pub ui_theme: Option<String>,
    /// Check the bundled GDAL / PROJ runtime and resources, print a report, and exit.
    pub self_test: bool,
    /// Remote raster URL to open through GDAL's `/vsicurl/` reader during `--self-test`.
    pub self_test_url: Option<String>,
}

impl CliOptions {
    /// Formatted `--help` usage message for `cratermaker-gui`.
    pub fn usage_text() -> &'static str {
        "Usage: cratermaker-gui [OPTIONS] [PATH]\n\
         Options:\n\
         \x20 --list                         List discovered gallery .vtksz & simulation presets\n\
         \x20 --open <PATH>                  Open a Cratermaker simulation directory or .vtksz scene\n\
         \x20 --preset <SUBSTR>              Open first preset matching substring (e.g. '1.2' or '1.5')\n\
         \x20 --demo-sim                     Launch with an initialized multi-interval Moon simulation\n\
         \x20 --mode <global|local>          Set initial projection mode\n\
         \x20 --region <lon,lat,radius_km>   Select spherical cap region (in degrees & km)\n\
         \x20 --colormap <NAME>              Matte Grey | Cividis | Lunar Greys | Viridis | Inferno | Coolwarm | Shaded Clay\n\
         \x20 --exag <FLOAT>                 Vertical exaggeration factor\n\
         \x20 --interval <IDX>               Simulation interval index (0..N-1)\n\
         \x20 --scalar <VAR>                 Active scalar field name\n\
         \x20 --theme <NAME>                 UI theme (System | Dark | Light | Nord | Solarized Dark | ...)\n\
         \x20 --screenshot <OUT.PNG>         Render 3D viewport headlessly to PNG and exit\n\
         \x20 --ui-screenshot <OUT.PNG>      Open full GUI window, snapshot UI + 3D view, and exit\n\
         \x20 --size <WxH>                   Screenshot/window dimensions (default: 1440x900)\n\
         \x20 --self-test [--url <URL>]      Check the GDAL/PROJ runtime and bundled data, then exit\n\
         \x20 -V, --version                  Print version information and exit"
    }

    /// Parse command-line arguments from `std::env::args()`.
    pub fn parse_from_env() -> Result<Self, String> {
        let mut opts = Self {
            width: DEFAULT_WINDOW_WIDTH,
            height: DEFAULT_WINDOW_HEIGHT,
            ..Self::default()
        };
        let args: Vec<String> = std::env::args().skip(1).collect();
        let mut i = 0;
        while i < args.len() {
            match args[i].as_str() {
                "--list" => {
                    opts.list_presets = true;
                }
                "--demo-sim" => {
                    opts.demo_sim = true;
                }
                "--open" => {
                    i += 1;
                    let p = args.get(i).ok_or("--open requires a path")?;
                    opts.open_path = Some(PathBuf::from(p));
                }
                "--preset" => {
                    i += 1;
                    let q = args.get(i).ok_or("--preset requires a query substring")?;
                    opts.preset_query = Some(q.clone());
                }
                "--screenshot" => {
                    i += 1;
                    let p = args
                        .get(i)
                        .ok_or("--screenshot requires an output .png path")?;
                    opts.screenshot_path = Some(PathBuf::from(p));
                }
                "--ui-screenshot" => {
                    i += 1;
                    let p = args
                        .get(i)
                        .ok_or("--ui-screenshot requires an output .png path")?;
                    opts.ui_screenshot_path = Some(PathBuf::from(p));
                }
                "--size" => {
                    i += 1;
                    let s = args.get(i).ok_or("--size requires WxH (e.g. 1440x900)")?;
                    let (w, h) = s.split_once('x').ok_or("--size must be formatted as WxH")?;
                    opts.width = w.parse().map_err(|_| "invalid width")?;
                    opts.height = h.parse().map_err(|_| "invalid height")?;
                }
                "--mode" => {
                    i += 1;
                    let m = args.get(i).ok_or("--mode requires 'global' or 'local'")?;
                    opts.mode = match m.to_ascii_lowercase().as_str() {
                        "global" => Some(ViewMode::Global),
                        "local" => Some(ViewMode::Local),
                        _ => return Err(format!("Invalid --mode '{m}', expected global|local")),
                    };
                }
                "--region" => {
                    i += 1;
                    let r = args
                        .get(i)
                        .ok_or("--region requires lon_deg,lat_deg,radius_km")?;
                    let parts: Vec<&str> = r.split(',').collect();
                    if parts.len() != 3 {
                        return Err(
                            "--region must have 3 comma-separated numbers: lon,lat,radius_km"
                                .into(),
                        );
                    }
                    let lon_deg: f64 = parts[0].parse().map_err(|_| "invalid region lon_deg")?;
                    let lat_deg: f64 = parts[1].parse().map_err(|_| "invalid region lat_deg")?;
                    let radius_km: f64 =
                        parts[2].parse().map_err(|_| "invalid region radius_km")?;
                    opts.region = Some(RegionCap {
                        lon_deg,
                        lat_deg,
                        radius_m: (radius_km * 1_000.0).max(MIN_CLI_REGION_RADIUS_M),
                    });
                }
                "--colormap" => {
                    i += 1;
                    let c = args.get(i).ok_or("--colormap requires a name")?;
                    opts.colormap = Some(Colormap::from_name(c));
                }
                "--exag" => {
                    i += 1;
                    let v = args.get(i).ok_or("--exag requires a float")?;
                    opts.vertical_exag = Some(v.parse().map_err(|_| "invalid --exag float")?);
                }
                "--interval" => {
                    i += 1;
                    let iv = args.get(i).ok_or("--interval requires an index")?;
                    opts.interval_idx = Some(iv.parse().map_err(|_| "invalid --interval index")?);
                }
                "--scalar" => {
                    i += 1;
                    let sc = args.get(i).ok_or("--scalar requires a variable name")?;
                    opts.scalar_name = Some(sc.clone());
                }
                "--theme" => {
                    i += 1;
                    let th = args
                        .get(i)
                        .ok_or("--theme requires a theme name (e.g. System, Dark, Light)")?;
                    opts.ui_theme = Some(th.clone());
                }
                "--self-test" => {
                    opts.self_test = true;
                }
                "--url" => {
                    i += 1;
                    let u = args.get(i).ok_or("--url requires a remote raster URL")?;
                    opts.self_test_url = Some(u.clone());
                }
                "--help" | "-h" => {
                    opts.show_help = true;
                }
                "--version" | "-V" => {
                    opts.show_version = true;
                }
                psn if psn.starts_with("-psn_") => {
                    // Ignore macOS LaunchServices Finder process serial number argument.
                }
                positional if !positional.starts_with('-') && opts.open_path.is_none() => {
                    opts.open_path = Some(PathBuf::from(positional));
                }
                unknown => {
                    return Err(format!(
                        "Unknown argument '{unknown}' (pass --help for usage)"
                    ));
                }
            }
            i += 1;
        }
        Ok(opts)
    }
}

/// Active mode of the 3-way execution slider toggle (`Emplace` | `Populate` | `Run`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum ExecutionMode {
    Emplace,
    Populate,
    #[default]
    Run,
}

/// Whether `Emplace` diameter input specifies final Crater diameter or Impactor/Projectile diameter.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum EmplaceSizeMode {
    #[default]
    Crater,
    Projectile,
}

/// Selectable 3D scene items in `Select` mode (via click or marquee box-drag).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SelectedItem {
    UserCap(usize),
    UserPolygon(usize),
    ProtectedZone(usize),
    MaterialDeposit(usize),
    Borehole,
    Crater(u64),
    Face(usize),
    NativeLocalCap,
}

/// Undoable user actions triggered by `Cmd+Z` (macOS) or `Ctrl+Z` (Linux/Windows).
#[derive(Clone, Debug)]
pub enum UndoAction {
    RestoreLocalView {
        prev_mode: ViewMode,
        prev_override: Option<RegionCap>,
        prev_camera: ViewportCamera,
    },
    RemoveAddedCap,
    RemoveAddedPolygon,
    RestoreDeleted {
        user_caps: Vec<RegionCap>,
        user_polygons: Vec<Vec<(f64, f64)>>,
        protected_zones: Vec<ProtectedZoneSpec>,
        deposits: Vec<SubsurfaceDepositSpec>,
        inspected_point: Option<InspectedPoint>,
        analysis_region: RegionShape,
        local_view_cap_override: Option<RegionCap>,
        selected_items: Vec<SelectedItem>,
    },
}

/// Clicked surface point summary in the Right Sidebar Inspector.
#[derive(Clone, Copy, Debug)]
pub struct InspectedPoint {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub face_idx: usize,
    pub elevation_m: f64,
    pub scalar_val: f32,
}

/// Original vs. measured full morphometric parameters for the currently inspected/selected crater.
#[derive(Clone, Debug)]
pub struct InspectedCraterMorphometry {
    /// Crater 64-bit identifier.
    pub crater_id: u64,
    /// Original morphometric parameters at formation (or nominal scaling fallback).
    pub initial: BasicMoonCrater,
    /// `true` when `initial` was stored at formation / in `catalog_*.parquet`, `false` if nominal.
    pub initial_is_exact: bool,
    /// Fitted morphometric parameters and $1\sigma$ uncertainties measured from current topography.
    pub measured: Result<MeasuredMorphometry, String>,
}

/// Settings for sampling a raster onto the mesh, edited in the left sidebar; the source, layer
/// name, long name and units are text inputs kept in the form buffers.
#[derive(Clone, Debug)]
pub struct PendingRaster {
    /// Write to a named data layer instead of elevation.
    pub to_data_layer: bool,
    pub region: RegionShape,
    /// Replace the old values instead of adding to them.
    pub overwrite: bool,
    /// B-spline order of the resampling, 0 (nearest) to 5.
    pub resampling_order: u8,
}

impl Default for PendingRaster {
    fn default() -> Self {
        Self {
            to_data_layer: false,
            region: RegionShape::FullDomain,
            overwrite: true,
            resampling_order: 1,
        }
    }
}

/// Core 3D viewer, configuration, simulation, selection, undo, and inspection state.
pub struct ViewerState {
    pub presets: Vec<PresetEntry>,
    pub selected_preset_idx: Option<usize>,

    pub config: SimulationConfig,
    pub sim: Option<Box<Simulation>>,
    pub grid_locked: bool,

    pub execution_mode: ExecutionMode,
    pub emplace_size_mode: EmplaceSizeMode,
    pub populate_spec: PopulateSpec,
    pub schedule: RunScheduleSpec,
    pub branch_on_run: bool,
    pub live_intra_interval: bool,
    pub manual_crater: ManualCraterSpec,
    pub pending_deposit: SubsurfaceDepositSpec,
    pub pending_raster: PendingRaster,
    /// The DataSurface DEMs (local / superdomain) were left for the engine to choose (the LOLA
    /// defaults), so they are cleared again when the surface settings they were chosen for change.
    pub dem_files_auto: bool,
    pub superdomain_dem_auto: bool,
    pub pending_zone_max_diam_km: f64,
    pub pending_zone_standoff: f64,

    pub scene: LoadedScene,
    pub camera: ViewportCamera,
    pub show_scalar_layer: bool,
    pub colormap: Colormap,
    pub auto_scalar_range: bool,
    pub manual_vmin: f32,
    pub manual_vmax: f32,
    pub sensing_depth_m: f64,
    pub vertical_exag: f32,
    pub sun_azimuth_deg: f32,
    pub sun_elevation_deg: f32,
    pub hillshade_strength: f32,
    pub ambient_strength: f32,

    pub overlay_settings: OverlaySettings,
    pub analysis_region: RegionShape,
    pub csfd_mode: CsfdPlotMode,
    pub csfd_stats: CsfdStats,

    pub inspected_point: Option<InspectedPoint>,
    pub inspected_crater: Option<SimCraterRecord>,
    pub inspected_morphometry: Option<InspectedCraterMorphometry>,
    pub inspected_borehole: Option<BoreholeViewData>,

    /// Explicit local-view cap override (separate from `Draw Cap` selection so drawing a cap never
    /// clobbers a `DataSurface` or `HiResLocal` native local view until requested!).
    pub local_view_cap_override: Option<RegionCap>,
    pub user_caps: Vec<RegionCap>,
    pub user_polygons: Vec<Vec<(f64, f64)>>,
    pub selected_items: Vec<SelectedItem>,
    pub select_marquee_rect: Option<(f32, f32, f32, f32)>,
    pub undo_stack: Vec<UndoAction>,

    cap_drag: Option<(CapTarget, (f64, f64))>,
    emplace_drag_anchor: Option<(f64, f64)>,
    pub show_emplace_cursor: bool,
    pub live_cap_preview: Option<(RegionCap, [f32; 4])>,
    pub live_polygon_vertices: Vec<(f64, f64)>,
    pub cursor_lonlat: Option<(f64, f64)>,
    pub status_text: String,

    pub cached_observed_craters: Vec<SimCraterRecord>,
    pub cached_emplaced_craters: Vec<SimCraterRecord>,
    cached_mesh: Arc<RenderMesh>,
    mesh_rev: u64,
    cached_overlay_lines: Arc<Vec<LineVertex>>,
    overlay_rev: u64,
}

impl ViewerState {
    /// Initialize state from [`CliOptions`].
    pub fn from_cli(opts: &CliOptions) -> Result<Self, String> {
        let presets = discover_presets();
        let default_cfg = default_gui_config();
        let preview_scene = LoadedScene::from_preview_config(&default_cfg);
        let init_csfd = compute_region_csfd(
            &[],
            &RegionShape::FullDomain,
            None,
            default_cfg.target.radius_m,
            CsfdPlotMode::Cumulative,
        );
        let init_vel = default_cfg.projectile.mean_velocity;
        let init_angle_deg = default_cfg.projectile.angle_deg;
        let init_direction_deg = default_cfg.projectile.direction_deg;

        let mut state = Self {
            presets,
            selected_preset_idx: None,
            config: default_cfg,
            sim: None,
            grid_locked: false,
            execution_mode: ExecutionMode::Run,
            emplace_size_mode: EmplaceSizeMode::Crater,
            populate_spec: PopulateSpec::default(),
            schedule: RunScheduleSpec::default(),
            branch_on_run: false,
            live_intra_interval: true,
            manual_crater: ManualCraterSpec {
                lon_deg: DEFAULT_MANUAL_CRATER_LON_DEG,
                lat_deg: DEFAULT_MANUAL_CRATER_LAT_DEG,
                diameter_m: Some(DEFAULT_MANUAL_CRATER_DIAM_M),
                projectile_diameter_m: None,
                velocity_m_s: Some(init_vel),
                angle_deg: Some(init_angle_deg),
                direction_deg: Some(init_direction_deg),
                ..ManualCraterSpec::default()
            },
            pending_deposit: SubsurfaceDepositSpec {
                label: "Mare Flow".to_string(),
                material_name: "mare_basalt".to_string(),
                thickness_m: DEFAULT_DEPOSIT_THICKNESS_M,
                fragmented: 0.0,
                age_ma: Some(DEFAULT_DEPOSIT_AGE_MA),
                add_to_surface_elevation: false,
                shape: RegionShape::SphericalCap {
                    lon_deg: DEFAULT_DEPOSIT_LON_DEG,
                    lat_deg: DEFAULT_DEPOSIT_LAT_DEG,
                    radius_m: DEFAULT_DEPOSIT_RADIUS_M,
                },
            },
            pending_raster: PendingRaster::default(),
            dem_files_auto: false,
            superdomain_dem_auto: false,
            pending_zone_max_diam_km: DEFAULT_ZONE_MAX_DIAM_KM,
            pending_zone_standoff: DEFAULT_ZONE_STANDOFF_RADII,
            scene: preview_scene,
            camera: ViewportCamera::default(),
            show_scalar_layer: false,
            colormap: Colormap::Cividis,
            auto_scalar_range: true,
            manual_vmin: DEFAULT_MANUAL_VMIN,
            manual_vmax: DEFAULT_MANUAL_VMAX,
            sensing_depth_m: DEFAULT_SENSING_DEPTH_M,
            vertical_exag: 1.0,
            sun_azimuth_deg: DEFAULT_SUN_AZIMUTH_DEG,
            sun_elevation_deg: DEFAULT_SUN_ELEVATION_DEG,
            hillshade_strength: 1.0,
            ambient_strength: DEFAULT_AMBIENT_STRENGTH,
            overlay_settings: OverlaySettings::default(),
            analysis_region: RegionShape::FullDomain,
            csfd_mode: CsfdPlotMode::Cumulative,
            csfd_stats: init_csfd,
            inspected_point: None,
            inspected_crater: None,
            inspected_morphometry: None,
            inspected_borehole: None,
            local_view_cap_override: None,
            user_caps: Vec::new(),
            user_polygons: Vec::new(),
            selected_items: Vec::new(),
            select_marquee_rect: None,
            undo_stack: Vec::new(),
            cap_drag: None,
            emplace_drag_anchor: None,
            show_emplace_cursor: false,
            live_cap_preview: None,
            live_polygon_vertices: Vec::new(),
            cursor_lonlat: None,
            status_text: String::new(),
            cached_observed_craters: Vec::new(),
            cached_emplaced_craters: Vec::new(),
            cached_mesh: Arc::new(RenderMesh {
                vertices: Vec::new(),
                indices: Vec::new(),
                scalar_min: 0.0,
                scalar_max: 1.0,
                elev_min_m: 0.0,
                elev_max_m: 0.0,
                mean_elev_m: 0.0,
                active_faces: 0,
            }),
            mesh_rev: 0,
            cached_overlay_lines: Arc::new(Vec::new()),
            overlay_rev: 0,
        };

        if opts.demo_sim {
            state.initialize_demo_simulation()?;
        } else if let Some(path) = &opts.open_path {
            state.open_external_path(path)?;
        } else if let Some(query) = &opts.preset_query {
            let q = query.to_ascii_lowercase();
            let idx = state
                .presets
                .iter()
                .position(|p| p.label.to_ascii_lowercase().contains(&q))
                .ok_or_else(|| format!("No preset matched '{query}'"))?;
            state.select_preset(idx)?;
        } else if opts.screenshot_path.is_some() {
            if let Some(idx) = state
                .presets
                .iter()
                .position(|p| p.label.starts_with("1.2 "))
            {
                let _ = state.select_preset(idx);
            } else {
                state.rebuild_all();
            }
        } else {
            state.apply_scene_defaults();
            state.rebuild_all();
        }

        // Apply CLI overrides
        if let Some(iv) = opts.interval_idx {
            state.set_interval_index(iv);
        }
        if let Some(sc_name) = &opts.scalar_name {
            if sc_name.eq_ignore_ascii_case("none") {
                state.show_scalar_layer = false;
            } else if let Some(pos) = state
                .scene
                .scalar_names
                .iter()
                .position(|s| s.eq_ignore_ascii_case(sc_name))
            {
                state.set_scalar_index(pos);
            }
        }
        if let Some(reg) = opts.region {
            state.local_view_cap_override = Some(reg);
            state.user_caps.push(reg);
            state.analysis_region = RegionShape::SphericalCap {
                lon_deg: reg.lon_deg,
                lat_deg: reg.lat_deg,
                radius_m: reg.radius_m,
            };
            state.camera.focus_global_on(reg.lon_deg, reg.lat_deg);
            if opts.mode.is_none() {
                state.camera.mode = ViewMode::Local;
            }
        }
        if let Some(mode) = opts.mode {
            state.camera.mode = mode;
        }
        if let Some(cm) = opts.colormap {
            state.apply_colormap_choice(cm);
        }
        if let Some(ex) = opts.vertical_exag {
            state.vertical_exag = ex.clamp(MIN_VERTICAL_EXAG, MAX_CLI_VERTICAL_EXAG);
        }

        state.rebuild_all();
        Ok(state)
    }

    /// Build a fast, self-contained pure-Rust multi-interval Moon simulation (`--demo-sim`).
    pub fn initialize_demo_simulation(&mut self) -> Result<(), String> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static DEMO_SEQ: AtomicU64 = AtomicU64::new(0);
        let seq = DEMO_SEQ.fetch_add(1, Ordering::Relaxed);
        let demo_dir =
            std::env::temp_dir().join(format!("cratermaker_gui_demo_{}_{seq}", std::process::id()));
        let sim = Simulation::create_showcase_demo(demo_dir).map_err(|e| e.to_string())?;
        self.attach_simulation(Box::new(sim));
        self.camera
            .focus_global_on(SHOWCASE_DEMO_FOCUS_LONLAT.0, SHOWCASE_DEMO_FOCUS_LONLAT.1);
        self.inspect_lonlat(
            SHOWCASE_DEMO_INSPECT_LONLAT.0,
            SHOWCASE_DEMO_INSPECT_LONLAT.1,
        );
        Ok(())
    }

    /// Attach a live pure-Rust [`Simulation`], locking `Target` & `Surface` and syncing all views.
    pub fn attach_simulation(&mut self, sim: Box<Simulation>) {
        self.config = sim.config.clone();
        self.cached_observed_craters = sim.observed_craters.clone();
        self.cached_emplaced_craters = sim.emplaced_craters.clone();
        let was_locked = self.grid_locked;
        self.scene = LoadedScene::from_simulation(&sim, self.sensing_depth_m);
        self.grid_locked = true;
        self.sim = Some(sim);
        if !was_locked {
            self.apply_scene_defaults();
        }
        if let Some(pt) = self.inspected_point
            && let Some(ref s) = self.sim
        {
            self.inspected_borehole = extract_borehole_from_sim(s, pt.face_idx);
        }
        self.sync_selection_side_effects();
        self.refresh_inspected_morphometry();
        self.rebuild_all();
    }

    /// Synchronize scene, craters, borehole, and CSFD after mutating `self.sim` in place.
    pub fn sync_after_sim_mutation(&mut self) {
        if let Some(ref sim) = self.sim {
            self.config = sim.config.clone();
            self.cached_observed_craters = sim.observed_craters.clone();
            self.cached_emplaced_craters = sim.emplaced_craters.clone();
            self.scene.sync_from_simulation(sim, self.sensing_depth_m);
        }
        self.rebuild_all();
        let has_selected_crater = self
            .selected_items
            .iter()
            .any(|s| matches!(s, SelectedItem::Crater(_)));
        if has_selected_crater {
            if let Some(pt) = self.inspected_point
                && let Some(ref s) = self.sim
            {
                let elev = s
                    .face_elevation_slice()
                    .get(pt.face_idx)
                    .copied()
                    .unwrap_or(0.0);
                let sc = self.scene.scalar_at_face(pt.face_idx);
                self.inspected_point = Some(InspectedPoint {
                    elevation_m: elev,
                    scalar_val: sc,
                    ..pt
                });
                self.inspected_borehole = extract_borehole_from_sim(s, pt.face_idx);
            }
            self.sync_selection_side_effects();
        } else if let Some(pt) = self.inspected_point {
            self.inspect_lonlat(pt.lon_deg, pt.lat_deg);
        } else {
            self.refresh_inspected_morphometry();
        }
    }

    /// Reset to a fresh unlocked Moon Setup Preview (`New` or `Rebuild Target & Surface`).
    pub fn reset_to_unlocked_preview(&mut self, delete_existing_sim_dir: bool) {
        if delete_existing_sim_dir && let Some(ref sim) = self.sim {
            let data_dir = sim.config.sim_dir.join("data");
            if data_dir.exists() {
                let _ = fs::remove_dir_all(&data_dir);
            }
        }
        self.sim = None;
        self.grid_locked = false;
        self.selected_preset_idx = None;
        self.cached_observed_craters.clear();
        self.cached_emplaced_craters.clear();
        self.inspected_point = None;
        self.inspected_crater = None;
        self.inspected_morphometry = None;
        self.inspected_borehole = None;
        self.local_view_cap_override = None;
        self.user_caps.clear();
        self.user_polygons.clear();
        self.selected_items.clear();
        self.undo_stack.clear();
        self.analysis_region = RegionShape::FullDomain;
        self.scene = LoadedScene::from_preview_config(&self.config);
        self.apply_scene_defaults();
        self.rebuild_all();
        self.status_text = format!(
            "Target & Surface setup — configure parameters and click 'Build Surface Grid' ({})",
            self.config.sim_dir.display()
        );
    }

    /// Refresh the unlocked preview globe when `Target` or `Surface` parameters change in Setup Mode.
    pub fn refresh_setup_preview(&mut self) {
        self.clear_auto_dem_sources();
        if !self.grid_locked && self.sim.is_none() {
            self.scene = LoadedScene::from_preview_config(&self.config);
            if let Some(cap) = self.scene.native_local_cap {
                self.camera.focus_global_on(cap.lon_deg, cap.lat_deg);
            }
            self.rebuild_all();
        }
    }

    /// Before a job that builds the grid from `config`: note which DataSurface DEMs are left for
    /// the engine to choose, so that they can be cleared once the surface settings change.
    pub fn note_dem_sources_left_to_engine(&mut self) {
        if self.sim.is_some() || self.config.surface.model != SurfaceModelKind::DataSurface {
            return;
        }
        let s = &self.config.surface;
        self.dem_files_auto = s.dem_files.is_empty();
        self.superdomain_dem_auto = s
            .superdomain_dem_file
            .as_deref()
            .is_none_or(|f| f.trim().is_empty());
    }

    /// The simulation, handed to a worker job (which builds one from `config` if there is none).
    pub fn take_sim_for_job(&mut self) -> Option<Box<Simulation>> {
        self.note_dem_sources_left_to_engine();
        self.sim.take()
    }

    /// Forget DataSurface DEMs the engine chose for earlier surface settings, so the next build
    /// chooses them again.
    pub fn clear_auto_dem_sources(&mut self) {
        if self.dem_files_auto {
            self.config.surface.dem_files.clear();
            self.dem_files_auto = false;
        }
        if self.superdomain_dem_auto {
            self.config.surface.superdomain_dem_file = None;
            self.superdomain_dem_auto = false;
        }
    }

    fn apply_scene_defaults(&mut self) {
        self.local_view_cap_override = None;
        self.user_caps.clear();
        self.user_polygons.clear();
        self.selected_items.clear();
        self.select_marquee_rect = None;
        self.undo_stack.clear();
        self.cap_drag = None;
        self.emplace_drag_anchor = None;
        self.live_cap_preview = None;
        self.live_polygon_vertices.clear();
        self.camera = ViewportCamera::default();
        self.camera.mode = if self.grid_locked {
            self.scene.default_view_mode()
        } else {
            ViewMode::Global
        };

        if let Some(cap) = self.scene.native_local_cap {
            self.camera.focus_global_on(cap.lon_deg, cap.lat_deg);
        }

        self.show_scalar_layer = false;
        self.colormap =
            default_colormap_for_scalar(self.scene.current_scalar_name(), Colormap::Cividis);
        self.vertical_exag = 1.0;
    }

    /// Select and load a discovered preset by index.
    pub fn select_preset(&mut self, idx: usize) -> Result<(), String> {
        let Some(preset) = self.presets.get(idx).cloned() else {
            return Err("Invalid preset index".into());
        };
        if let Some(ref path) = preset.path
            && path.is_dir()
            && let Ok(sim) = Simulation::open(path)
        {
            self.selected_preset_idx = Some(idx);
            self.grid_locked = false;
            self.attach_simulation(Box::new(sim));
            return Ok(());
        }

        let scene = LoadedScene::load_preset(&preset)?;
        self.selected_preset_idx = Some(idx);
        self.sim = None;
        self.grid_locked = true;
        self.cached_observed_craters.clear();
        self.cached_emplaced_craters.clear();
        self.inspected_point = None;
        self.inspected_crater = None;
        self.inspected_morphometry = None;
        self.inspected_borehole = None;
        self.scene = scene;
        self.config.target.name = self.scene.body_name.clone();
        self.config.target.radius_m = self.scene.body_radius_m;
        self.apply_scene_defaults();
        self.rebuild_all();
        Ok(())
    }

    fn select_or_insert_preset(&mut self, path: &Path, prefix: &str, fallback_name: &str) {
        if let Some(idx) = self
            .presets
            .iter()
            .position(|p| p.path.as_deref() == Some(path))
        {
            self.selected_preset_idx = Some(idx);
        } else {
            let name = path
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or(fallback_name);
            self.presets.insert(
                0,
                PresetEntry {
                    label: format!("{prefix}: {name}"),
                    path: Some(path.to_path_buf()),
                },
            );
            self.selected_preset_idx = Some(0);
        }
    }

    /// Attach an opened `sim_dir` [`Simulation`] and record it in the preset list.
    pub fn attach_opened_simulation(&mut self, path: &Path, sim: Box<Simulation>) {
        self.select_or_insert_preset(path, "Simulation", "simulation");
        self.grid_locked = false;
        self.attach_simulation(sim);
    }

    /// Attach an opened static `.vtksz` [`LoadedScene`] and record it in the preset list.
    pub fn attach_opened_scene(&mut self, path: &Path, scene: LoadedScene) {
        self.select_or_insert_preset(path, "Opened", "dataset");
        self.sim = None;
        self.grid_locked = true;
        self.cached_observed_craters.clear();
        self.cached_emplaced_craters.clear();
        self.inspected_point = None;
        self.inspected_crater = None;
        self.inspected_morphometry = None;
        self.inspected_borehole = None;
        self.scene = scene;
        self.apply_scene_defaults();
        self.rebuild_all();
    }

    /// Open a `.vtksz` scene archive, `cratermaker.yaml`, or `sim_dir` directory from disk.
    pub fn open_external_path(&mut self, path: &Path) -> Result<(), String> {
        let target_dir = if path.is_file()
            && path.file_name().and_then(|s| s.to_str()) == Some("cratermaker.yaml")
        {
            path.parent().unwrap_or(path)
        } else {
            path
        };

        if target_dir.is_dir()
            && let Ok(sim) = Simulation::open(target_dir)
        {
            self.attach_opened_simulation(target_dir, Box::new(sim));
            return Ok(());
        }

        let scene = LoadedScene::load_path(path)?;
        self.attach_opened_scene(path, scene);
        Ok(())
    }

    /// Switch between [`ViewMode::Global`] and [`ViewMode::Local`], recording an undo checkpoint.
    pub fn set_view_mode(&mut self, mode: ViewMode) {
        if self.camera.mode == mode {
            return;
        }
        let prev_mode = self.camera.mode;
        let prev_override = self.local_view_cap_override;
        let prev_camera = self.camera;

        if mode == ViewMode::Local && self.active_region_cap().is_none() {
            let cap = self.selected_cap().unwrap_or(RegionCap {
                lon_deg: self.camera.global_lon_deg as f64,
                lat_deg: self.camera.global_lat_deg as f64,
                radius_m: (DEFAULT_LOCAL_FALLBACK_RADIUS_FRAC * self.scene.body_radius_m)
                    .max(1_000.0),
            });
            self.local_view_cap_override = Some(cap);
            self.camera.reset_active();
        }
        if mode == ViewMode::Global
            && let Some(cap) = self.active_region_cap()
        {
            self.camera.focus_global_on(cap.lon_deg, cap.lat_deg);
        }
        self.undo_stack.push(UndoAction::RestoreLocalView {
            prev_mode,
            prev_override,
            prev_camera,
        });
        self.camera.mode = mode;
        self.rebuild_all();
    }

    /// Explicitly extract/open a Local View from a selected cap (`Draw Cap` -> `Create Local View`),
    /// recording an undo checkpoint so `Cmd+Z`/`Ctrl+Z` or `Default View` restores the previous view.
    pub fn create_local_view_from_cap(&mut self, cap: RegionCap) {
        self.undo_stack.push(UndoAction::RestoreLocalView {
            prev_mode: self.camera.mode,
            prev_override: self.local_view_cap_override,
            prev_camera: self.camera,
        });
        self.local_view_cap_override = Some(cap);
        self.camera.mode = ViewMode::Local;
        self.camera.reset_active();
        self.rebuild_all();
        self.status_text = format!(
            "Created Local View at ({:+.2}°, {:+.2}°), R = {:.1} km — press Cmd/Ctrl+Z or 'Default View' to restore",
            cap.lon_deg,
            cap.lat_deg,
            cap.radius_m * 1e-3
        );
    }

    /// Reset Local View back to the dataset's default view (`scene.native_local_cap` or Global).
    pub fn reset_to_default_view(&mut self) {
        self.undo_stack.push(UndoAction::RestoreLocalView {
            prev_mode: self.camera.mode,
            prev_override: self.local_view_cap_override,
            prev_camera: self.camera,
        });
        self.local_view_cap_override = None;
        self.camera.mode = self.scene.default_view_mode();
        if let Some(ncap) = self.scene.native_local_cap {
            self.camera.focus_global_on(ncap.lon_deg, ncap.lat_deg);
        }
        self.camera.reset_active();
        self.rebuild_all();
        self.status_text = "Restored default surface view.".to_string();
    }

    /// Return the `RegionCap` of the primary selected cap-like object, if one is selected.
    pub fn selected_cap(&self) -> Option<RegionCap> {
        for &item in &self.selected_items {
            match item {
                SelectedItem::UserCap(i) => {
                    if let Some(&c) = self.user_caps.get(i) {
                        return Some(c);
                    }
                }
                SelectedItem::ProtectedZone(i) => {
                    if let Some(z) = self.config.production.protected_zones.get(i) {
                        return Some(RegionCap {
                            lon_deg: z.lon_deg,
                            lat_deg: z.lat_deg,
                            radius_m: z.radius_m,
                        });
                    }
                }
                SelectedItem::MaterialDeposit(i) => {
                    if let Some(dep) = self.config.subsurface.deposits.get(i)
                        && let RegionShape::SphericalCap {
                            lon_deg,
                            lat_deg,
                            radius_m,
                        } = dep.shape
                    {
                        return Some(RegionCap {
                            lon_deg,
                            lat_deg,
                            radius_m,
                        });
                    }
                }
                SelectedItem::NativeLocalCap => {
                    if let Some(ncap) = self.scene.native_local_cap {
                        return Some(ncap);
                    }
                }
                _ => {}
            }
        }
        None
    }

    /// Human-readable summary of the current `selected_items`.
    pub fn selection_summary(&self) -> Option<String> {
        if self.selected_items.is_empty() {
            return None;
        }
        if self.selected_items.len() == 1 {
            let desc = match self.selected_items[0] {
                SelectedItem::UserCap(i) => {
                    if let Some(c) = self.user_caps.get(i) {
                        format!(
                            "Cap #{} ({:+.2}°, {:+.2}°, R = {:.1} km)",
                            i + 1,
                            c.lon_deg,
                            c.lat_deg,
                            c.radius_m * 1e-3
                        )
                    } else {
                        format!("Cap #{}", i + 1)
                    }
                }
                SelectedItem::UserPolygon(i) => {
                    let nv = self.user_polygons.get(i).map_or(0, Vec::len);
                    format!("Polygon #{} ({nv} vertices)", i + 1)
                }
                SelectedItem::ProtectedZone(i) => {
                    if let Some(z) = self.config.production.protected_zones.get(i) {
                        format!(
                            "Protected zone #{} ({:+.1}°, {:+.1}°, R = {:.1} km)",
                            i + 1,
                            z.lon_deg,
                            z.lat_deg,
                            z.radius_m * 1e-3
                        )
                    } else {
                        format!("Protected zone #{}", i + 1)
                    }
                }
                SelectedItem::MaterialDeposit(i) => {
                    if let Some(d) = self.config.subsurface.deposits.get(i) {
                        format!("Material source '{}' ({})", d.material_name, d.label)
                    } else {
                        format!("Material source #{}", i + 1)
                    }
                }
                SelectedItem::Borehole => {
                    if let Some(pt) = self.inspected_point {
                        format!(
                            "Borehole / Face #{} ({:+.2}°, {:+.2}°)",
                            pt.face_idx, pt.lon_deg, pt.lat_deg
                        )
                    } else {
                        "Borehole marker".to_string()
                    }
                }
                SelectedItem::Crater(id) => format!("Crater #{id}"),
                SelectedItem::Face(f) => format!("Mesh face #{f}"),
                SelectedItem::NativeLocalCap => "Native local surface cap".to_string(),
            };
            Some(desc)
        } else {
            let n_caps = self
                .selected_items
                .iter()
                .filter(|s| matches!(s, SelectedItem::UserCap(_)))
                .count();
            let n_polys = self
                .selected_items
                .iter()
                .filter(|s| matches!(s, SelectedItem::UserPolygon(_)))
                .count();
            let n_craters = self
                .selected_items
                .iter()
                .filter(|s| matches!(s, SelectedItem::Crater(_)))
                .count();
            let n_other = self.selected_items.len() - n_caps - n_polys - n_craters;
            let mut parts = Vec::new();
            if n_caps > 0 {
                parts.push(format!("{n_caps} cap(s)"));
            }
            if n_polys > 0 {
                parts.push(format!("{n_polys} polygon(s)"));
            }
            if n_craters > 0 {
                parts.push(format!("{n_craters} crater(s)"));
            }
            if n_other > 0 {
                parts.push(format!("{n_other} marker/source(s)"));
            }
            Some(format!(
                "{} items ({})",
                self.selected_items.len(),
                parts.join(", ")
            ))
        }
    }

    /// Return `true` if any currently selected item can be deleted with `Delete` / `Backspace`.
    pub fn has_deletable_selection(&self) -> bool {
        self.selected_items.iter().any(|s| {
            matches!(
                s,
                SelectedItem::UserCap(_)
                    | SelectedItem::UserPolygon(_)
                    | SelectedItem::ProtectedZone(_)
                    | SelectedItem::MaterialDeposit(_)
                    | SelectedItem::Borehole
                    | SelectedItem::Face(_)
            )
        })
    }

    /// Delete all currently selected deletable items (`UserCap`, `UserPolygon`, `ProtectedZone`,
    /// `MaterialDeposit`, `Borehole`), pushing an undo snapshot onto `undo_stack`.
    pub fn delete_selected_items(&mut self) -> usize {
        if !self.has_deletable_selection() {
            return 0;
        }
        self.undo_stack.push(UndoAction::RestoreDeleted {
            user_caps: self.user_caps.clone(),
            user_polygons: self.user_polygons.clone(),
            protected_zones: self.config.production.protected_zones.clone(),
            deposits: self.config.subsurface.deposits.clone(),
            inspected_point: self.inspected_point,
            analysis_region: self.analysis_region.clone(),
            local_view_cap_override: self.local_view_cap_override,
            selected_items: self.selected_items.clone(),
        });

        let mut deleted = 0usize;
        let selected_snapshot = self.selected_items.clone();

        let analysis_region = &mut self.analysis_region;
        deleted += remove_selected_indices(
            &mut self.user_caps,
            &selected_snapshot,
            |s| match s {
                SelectedItem::UserCap(i) => Some(i),
                _ => None,
            },
            |_, removed| {
                if let RegionShape::SphericalCap {
                    lon_deg,
                    lat_deg,
                    radius_m,
                } = *analysis_region
                    && (lon_deg - removed.lon_deg).abs() < 1e-5
                    && (lat_deg - removed.lat_deg).abs() < 1e-5
                    && (radius_m - removed.radius_m).abs() < 1.0
                {
                    *analysis_region = RegionShape::FullDomain;
                }
            },
        );

        let analysis_region = &mut self.analysis_region;
        deleted += remove_selected_indices(
            &mut self.user_polygons,
            &selected_snapshot,
            |s| match s {
                SelectedItem::UserPolygon(i) => Some(i),
                _ => None,
            },
            |_, removed| {
                if let RegionShape::SphericalPolygon {
                    ref vertices_lonlat,
                } = *analysis_region
                    && vertices_lonlat == &removed
                {
                    *analysis_region = RegionShape::FullDomain;
                }
            },
        );

        let sim_opt = &mut self.sim;
        deleted += remove_selected_indices(
            &mut self.config.production.protected_zones,
            &selected_snapshot,
            |s| match s {
                SelectedItem::ProtectedZone(i) => Some(i),
                _ => None,
            },
            |idx, _| {
                if let Some(sim) = sim_opt.as_mut()
                    && idx < sim.config.production.protected_zones.len()
                {
                    sim.config.production.protected_zones.remove(idx);
                }
            },
        );

        let sim_opt = &mut self.sim;
        deleted += remove_selected_indices(
            &mut self.config.subsurface.deposits,
            &selected_snapshot,
            |s| match s {
                SelectedItem::MaterialDeposit(i) => Some(i),
                _ => None,
            },
            |idx, _| {
                if let Some(sim) = sim_opt.as_mut()
                    && idx < sim.config.subsurface.deposits.len()
                {
                    sim.config.subsurface.deposits.remove(idx);
                }
            },
        );

        if selected_snapshot
            .iter()
            .any(|s| matches!(s, SelectedItem::Borehole | SelectedItem::Face(_)))
            && self.inspected_point.is_some()
        {
            self.inspected_point = None;
            self.inspected_borehole = None;
            deleted += 1;
        }

        self.selected_items.clear();
        self.rebuild_all();
        if deleted > 0 {
            self.status_text =
                format!("Deleted {deleted} selected item(s) — press Cmd/Ctrl+Z to undo.");
        }
        deleted
    }

    /// Pop and execute the most recent [`UndoAction`] (`Cmd+Z` / `Ctrl+Z`).
    pub fn undo_last_action(&mut self) -> bool {
        let Some(action) = self.undo_stack.pop() else {
            self.status_text = "Nothing to undo.".to_string();
            return false;
        };
        match action {
            UndoAction::RestoreLocalView {
                prev_mode,
                prev_override,
                prev_camera,
            } => {
                self.local_view_cap_override = prev_override;
                self.camera = prev_camera;
                self.camera.mode = prev_mode;
                self.rebuild_all();
                self.status_text = "Undid Local View change.".to_string();
            }
            UndoAction::RemoveAddedCap => {
                self.user_caps.pop();
                self.selected_items.clear();
                self.analysis_region = RegionShape::FullDomain;
                self.rebuild_all();
                self.status_text = "Undid drawn cap.".to_string();
            }
            UndoAction::RemoveAddedPolygon => {
                self.user_polygons.pop();
                self.selected_items.clear();
                self.analysis_region = RegionShape::FullDomain;
                self.rebuild_all();
                self.status_text = "Undid drawn polygon.".to_string();
            }
            UndoAction::RestoreDeleted {
                user_caps,
                user_polygons,
                protected_zones,
                deposits,
                inspected_point,
                analysis_region,
                local_view_cap_override,
                selected_items,
            } => {
                self.user_caps = user_caps;
                self.user_polygons = user_polygons;
                self.config.production.protected_zones = protected_zones.clone();
                self.config.subsurface.deposits = deposits.clone();
                if let Some(ref mut sim) = self.sim {
                    sim.config.production.protected_zones = protected_zones;
                    sim.config.subsurface.deposits = deposits;
                }
                self.inspected_point = inspected_point;
                if let (Some(pt), Some(sim)) = (inspected_point, self.sim.as_ref()) {
                    self.inspected_borehole = extract_borehole_from_sim(sim, pt.face_idx);
                } else {
                    self.inspected_borehole = None;
                }
                self.analysis_region = analysis_region;
                self.local_view_cap_override = local_view_cap_override;
                self.selected_items = selected_items;
                self.rebuild_all();
                self.status_text = "Restored deleted item(s).".to_string();
            }
        }
        true
    }

    /// Scrub to saved interval index `idx` and refresh mesh, craters, and telemetry.
    pub fn set_interval_index(&mut self, idx: usize) {
        if let Some(ref mut sim) = self.sim {
            let saved = sim.saved_intervals();
            if let Some(&iv_num) = saved.get(idx.min(saved.len().saturating_sub(1)))
                && iv_num != sim.config.interval
                && sim.load_interval(iv_num).is_ok()
            {
                self.sync_after_sim_mutation();
                return;
            }
        }
        if self.scene.set_interval_index(idx).is_ok() {
            self.refresh_inspected_morphometry();
            self.rebuild_all();
        }
    }

    /// Select scalar field index `idx`, enabling scalar colormapping and updating the default LUT.
    pub fn set_scalar_index(&mut self, idx: usize) {
        self.show_scalar_layer = true;
        let fallback = if self.colormap == Colormap::MatteGrey {
            Colormap::Cividis
        } else {
            self.colormap
        };
        if self.scene.set_scalar_index(idx).is_ok() {
            self.colormap = default_colormap_for_scalar(self.scene.current_scalar_name(), fallback);
            self.rebuild_mesh();
        } else {
            self.colormap = fallback;
        }
    }

    /// Apply a user-selected [`Colormap`], toggling scalar layer visibility for [`Colormap::MatteGrey`].
    pub fn apply_colormap_choice(&mut self, cm: Colormap) {
        if cm == Colormap::MatteGrey {
            self.show_scalar_layer = false;
        } else {
            self.show_scalar_layer = true;
            self.colormap = cm;
        }
    }

    /// Active colormap LUT uploaded to GPU (`MatteGrey` when `Layer == "none"`).
    pub fn effective_colormap(&self) -> Colormap {
        if self.show_scalar_layer {
            self.colormap
        } else {
            Colormap::MatteGrey
        }
    }

    /// Set subsurface compositional sensing depth (`m`) and refresh surface scalar layers.
    pub fn set_sensing_depth(&mut self, depth_m: f64) {
        self.sensing_depth_m = depth_m.clamp(MIN_SENSING_DEPTH_CLAMP_M, MAX_SENSING_DEPTH_CLAMP_M);
        if let Some(ref sim) = self.sim {
            self.scene.sync_from_simulation(sim, self.sensing_depth_m);
            self.rebuild_mesh();
        }
    }

    /// Set vertical relief exaggeration factor and rebuild mesh and overlays.
    pub fn set_vertical_exag(&mut self, exag: f32) {
        let clamped = exag.clamp(MIN_VERTICAL_EXAG, MAX_VERTICAL_EXAG);
        if (clamped - self.vertical_exag).abs() > 1.0e-4 {
            self.vertical_exag = clamped;
            self.rebuild_all();
        }
    }

    /// Clear custom CSFD analysis region back to `RegionShape::FullDomain`.
    pub fn clear_custom_region(&mut self) {
        self.analysis_region = RegionShape::FullDomain;
        self.selected_items.clear();
        self.rebuild_all();
    }

    /// Clear all selected items (and clear `inspected_crater` if a crater was selected).
    pub fn clear_selection(&mut self) {
        let had_crater = self
            .selected_items
            .iter()
            .any(|s| matches!(s, SelectedItem::Crater(_)));
        self.selected_items.clear();
        if had_crater {
            self.inspected_crater = None;
            self.inspected_morphometry = None;
        }
        self.rebuild_overlays();
        self.refresh_status_text();
    }

    /// Active spherical cap used for Local ENU projection (`local_view_cap_override` overrides `scene.native_local_cap`).
    pub fn active_region_cap(&self) -> Option<RegionCap> {
        self.local_view_cap_override.or(self.scene.native_local_cap)
    }

    /// Pick `(lon_deg, lat_deg)` from cursor `(x, y)` in either Global Sphere or Local ENU view.
    pub fn pick_viewport_lonlat(&self, x: f32, y: f32, w: f32, h: f32) -> Option<(f64, f64)> {
        self.camera.pick_lonlat(
            x,
            y,
            w,
            h,
            self.active_region_cap(),
            self.scene.body_radius_m,
        )
    }

    fn sample_elevation_at(&self, lon_deg: f64, lat_deg: f64) -> f64 {
        if let Some(ref sim) = self.sim {
            if let Some(idx) = sim.face_kdtree.query_nearest_index(lon_deg, lat_deg) {
                return sim.face_elevation_slice().get(idx).copied().unwrap_or(0.0);
            }
            return 0.0;
        }
        self.scene
            .nearest_face_index(lon_deg, lat_deg)
            .map_or(0.0, |idx| self.scene.elevation_at_face(idx))
    }

    fn project_point_screen(&self, lon: f64, lat: f64, w: f32, h: f32) -> Option<(f32, f32)> {
        let elev = self.sample_elevation_at(lon, lat);
        self.camera.project_lonlat_to_screen(
            lon,
            lat,
            elev,
            self.cached_mesh.mean_elev_m,
            self.vertical_exag,
            self.active_region_cap(),
            self.scene.body_radius_m,
            w,
            h,
        )
    }

    /// Interactive click selection in `Select` mode:
    /// Hit-tests borehole marker, cap boundary rings, polygon edges/interiors, crater rims,
    /// cap interiors, and surface faces, updating `selected_items` + Inspector feedback.
    pub fn select_at_screen(&mut self, x: f32, y: f32, w: f32, h: f32, additive: bool) {
        let r0 = self.scene.body_radius_m.max(1.0);
        let ring_tol_px = RING_HIT_TOLERANCE_PX;
        let mut chosen: Option<SelectedItem> = None;

        // 1. Check Borehole marker in screen space
        if let Some(pt) = self.inspected_point
            && let Some((bx, by)) = self.project_point_screen(pt.lon_deg, pt.lat_deg, w, h)
            && (bx - x).hypot(by - y) <= BOREHOLE_HIT_TOLERANCE_PX
        {
            chosen = Some(SelectedItem::Borehole);
        }

        // Helper: minimum pixel distance from `(x, y)` to a projected geodesic ellipse boundary
        let dist_to_ellipse_ring = |lon: f64, lat: f64, a_m: f64, b_m: f64, ori_deg: f64| -> f32 {
            let (lons, lats) =
                geodesic_ellipse_lonlat(lon, lat, a_m, b_m, ori_deg, r0, CAP_RING_PICK_SEGMENTS);
            let pts: Vec<Option<(f32, f32)>> = lons
                .into_iter()
                .zip(lats)
                .map(|(lo, la)| self.project_point_screen(lo, la, w, h))
                .collect();
            let mut best = f32::INFINITY;
            for i in 0..pts.len() {
                if let (Some(a), Some(b)) = (pts[i], pts[(i + 1) % pts.len()]) {
                    best = best.min(point_to_segment_dist_px((x, y), a, b));
                }
            }
            best
        };
        let dist_to_cap_ring = |cap: RegionCap| -> f32 {
            dist_to_ellipse_ring(cap.lon_deg, cap.lat_deg, cap.radius_m, cap.radius_m, 0.0)
        };

        // 2. Check boundary rings of UserCaps, ProtectedZones, MaterialDeposits, Crater circles, and NativeLocalCap
        if chosen.is_none() {
            let mut best_ring = ring_tol_px;
            for (i, &cap) in self.user_caps.iter().enumerate() {
                let d = dist_to_cap_ring(cap);
                if d < best_ring {
                    best_ring = d;
                    chosen = Some(SelectedItem::UserCap(i));
                }
            }
            for (i, z) in self.config.production.protected_zones.iter().enumerate() {
                let d = dist_to_cap_ring(RegionCap {
                    lon_deg: z.lon_deg,
                    lat_deg: z.lat_deg,
                    radius_m: z.radius_m,
                });
                if d < best_ring {
                    best_ring = d;
                    chosen = Some(SelectedItem::ProtectedZone(i));
                }
            }
            for (i, dep) in self.config.subsurface.deposits.iter().enumerate() {
                if let RegionShape::SphericalCap {
                    lon_deg,
                    lat_deg,
                    radius_m,
                } = dep.shape
                {
                    let d = dist_to_cap_ring(RegionCap {
                        lon_deg,
                        lat_deg,
                        radius_m,
                    });
                    if d < best_ring {
                        best_ring = d;
                        chosen = Some(SelectedItem::MaterialDeposit(i));
                    }
                }
            }
            let min_d_m = (self.overlay_settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
            if self.overlay_settings.show_observed_craters {
                for c in self.cached_observed_craters.iter().take(2_500) {
                    let diam = c.effective_diameter_m();
                    if diam < min_d_m {
                        continue;
                    }
                    let (clon, clat) = c.effective_lonlat();
                    let sma = c.measured_semimajor_axis.unwrap_or(0.5 * diam);
                    let smi = c.measured_semiminor_axis.unwrap_or(0.5 * diam);
                    let ori = c.measured_orientation.unwrap_or(c.orientation);
                    let d = dist_to_ellipse_ring(clon, clat, sma, smi, ori);
                    if d < best_ring {
                        best_ring = d;
                        chosen = Some(SelectedItem::Crater(c.id));
                    }
                }
            }
            if self.overlay_settings.show_emplaced_craters {
                for c in self.cached_emplaced_craters.iter().take(1_500) {
                    if c.diameter < min_d_m {
                        continue;
                    }
                    let d = dist_to_ellipse_ring(
                        c.longitude,
                        c.latitude,
                        c.semimajor_axis,
                        c.semiminor_axis,
                        c.orientation,
                    );
                    if d < best_ring {
                        best_ring = d;
                        chosen = Some(SelectedItem::Crater(c.id));
                    }
                }
            }
            if self.camera.mode == ViewMode::Global
                && let Some(ncap) = self.scene.native_local_cap
            {
                let d = dist_to_cap_ring(ncap);
                if d < best_ring {
                    chosen = Some(SelectedItem::NativeLocalCap);
                }
            }
        }

        // 3. Check UserPolygons & Polygon MaterialDeposits edges
        if chosen.is_none() {
            let mut best_edge = ring_tol_px;
            for (i, verts) in self.user_polygons.iter().enumerate() {
                for k in 0..verts.len() {
                    let a = verts[k];
                    let b = verts[(k + 1) % verts.len()];
                    if let (Some(pa), Some(pb)) = (
                        self.project_point_screen(a.0, a.1, w, h),
                        self.project_point_screen(b.0, b.1, w, h),
                    ) {
                        let d = point_to_segment_dist_px((x, y), pa, pb);
                        if d < best_edge {
                            best_edge = d;
                            chosen = Some(SelectedItem::UserPolygon(i));
                        }
                    }
                }
            }
        }

        // 4. Geodesic interior hit-testing on the 3D surface at `(lon, lat)`
        if let Some((lon, lat)) = self.pick_viewport_lonlat(x, y, w, h) {
            self.inspect_lonlat_inner(lon, lat, false);

            if chosen.is_none() {
                // Find tightest enclosing object (smallest radius/extent wins so nested items are selectable!)
                let mut best_extent_m = f64::INFINITY;
                let min_d_m =
                    (self.overlay_settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;

                if self.overlay_settings.show_observed_craters {
                    for c in &self.cached_observed_craters {
                        let diam = c.effective_diameter_m();
                        if diam < min_d_m {
                            continue;
                        }
                        let (clon, clat) = c.effective_lonlat();
                        let rad = 0.5 * diam;
                        if spherical_distance_m((lon, lat), (clon, clat), r0)
                            <= rad * CRATER_HIT_RADIUS_SCALE
                            && rad < best_extent_m
                        {
                            best_extent_m = rad;
                            chosen = Some(SelectedItem::Crater(c.id));
                        }
                    }
                }
                if self.overlay_settings.show_emplaced_craters {
                    for c in &self.cached_emplaced_craters {
                        if c.diameter < min_d_m {
                            continue;
                        }
                        let rad = 0.5 * c.diameter;
                        if spherical_distance_m((lon, lat), (c.longitude, c.latitude), r0)
                            <= rad * CRATER_HIT_RADIUS_SCALE
                            && rad < best_extent_m
                        {
                            best_extent_m = rad;
                            chosen = Some(SelectedItem::Crater(c.id));
                        }
                    }
                }
                for (i, &cap) in self.user_caps.iter().enumerate() {
                    if spherical_distance_m((lon, lat), (cap.lon_deg, cap.lat_deg), r0)
                        <= cap.radius_m
                        && cap.radius_m < best_extent_m
                    {
                        best_extent_m = cap.radius_m;
                        chosen = Some(SelectedItem::UserCap(i));
                    }
                }
                for (i, verts) in self.user_polygons.iter().enumerate() {
                    if point_in_spherical_polygon(lon, lat, verts) {
                        let approx_r = RegionShape::SphericalPolygon {
                            vertices_lonlat: verts.clone(),
                        }
                        .bounding_cap(r0)
                        .map_or(0.25 * r0, |c| c.2);
                        if approx_r < best_extent_m {
                            best_extent_m = approx_r;
                            chosen = Some(SelectedItem::UserPolygon(i));
                        }
                    }
                }
                for (i, z) in self.config.production.protected_zones.iter().enumerate() {
                    if spherical_distance_m((lon, lat), (z.lon_deg, z.lat_deg), r0) <= z.radius_m
                        && z.radius_m < best_extent_m
                    {
                        best_extent_m = z.radius_m;
                        chosen = Some(SelectedItem::ProtectedZone(i));
                    }
                }
                for (i, dep) in self.config.subsurface.deposits.iter().enumerate() {
                    match &dep.shape {
                        RegionShape::SphericalCap {
                            lon_deg,
                            lat_deg,
                            radius_m,
                        } => {
                            if spherical_distance_m((lon, lat), (*lon_deg, *lat_deg), r0)
                                <= *radius_m
                                && *radius_m < best_extent_m
                            {
                                best_extent_m = *radius_m;
                                chosen = Some(SelectedItem::MaterialDeposit(i));
                            }
                        }
                        RegionShape::SphericalPolygon { vertices_lonlat }
                            if point_in_spherical_polygon(lon, lat, vertices_lonlat) =>
                        {
                            let approx_r = dep.shape.bounding_cap(r0).map_or(0.3 * r0, |c| c.2);
                            if approx_r < best_extent_m {
                                best_extent_m = approx_r;
                                chosen = Some(SelectedItem::MaterialDeposit(i));
                            }
                        }
                        _ => {}
                    }
                }

                if chosen.is_none()
                    && let Some(pt) = self.inspected_point
                {
                    chosen = Some(SelectedItem::Face(pt.face_idx));
                }
            }
        }

        if !additive {
            self.selected_items.clear();
        }
        if let Some(item) = chosen {
            if let Some(pos) = self.selected_items.iter().position(|&x| x == item) {
                if additive {
                    self.selected_items.remove(pos);
                }
            } else {
                self.selected_items.push(item);
                if matches!(item, SelectedItem::Face(_)) {
                    self.selected_items.push(SelectedItem::Borehole);
                }
            }
            self.sync_selection_side_effects();
        } else {
            self.refresh_inspected_morphometry();
        }
        self.rebuild_all();
        if let Some(summary) = self.selection_summary() {
            self.status_text = format!(
                "Selected: {summary} — press Delete/Backspace to remove, or drag a box to select multiple."
            );
        } else {
            self.status_text = "Selection cleared.".to_string();
        }
    }

    /// Interactive 2D marquee box selection in `Select` mode (`SelectBoxEnd`).
    #[allow(clippy::too_many_arguments)]
    pub fn select_in_screen_box(
        &mut self,
        start_x: f32,
        start_y: f32,
        end_x: f32,
        end_y: f32,
        w: f32,
        h: f32,
        additive: bool,
    ) {
        self.select_marquee_rect = None;
        let min_x = start_x.min(end_x);
        let max_x = start_x.max(end_x);
        let min_y = start_y.min(end_y);
        let max_y = start_y.max(end_y);
        let in_box =
            |(px, py): (f32, f32)| px >= min_x && px <= max_x && py >= min_y && py <= max_y;

        let r0 = self.scene.body_radius_m.max(1.0);
        let cap_hits_box = |cap: RegionCap| -> bool {
            if self
                .project_point_screen(cap.lon_deg, cap.lat_deg, w, h)
                .is_some_and(in_box)
            {
                return true;
            }
            let (lons, lats) = geodesic_ellipse_lonlat(
                cap.lon_deg,
                cap.lat_deg,
                cap.radius_m,
                cap.radius_m,
                0.0,
                r0,
                CAP_BOX_PICK_SEGMENTS,
            );
            let hits = lons
                .into_iter()
                .zip(lats)
                .filter(|&(lo, la)| self.project_point_screen(lo, la, w, h).is_some_and(in_box))
                .count();
            hits >= 3
        };

        let mut hits_list = if additive {
            self.selected_items.clone()
        } else {
            Vec::new()
        };
        let push_unique = |list: &mut Vec<SelectedItem>, item: SelectedItem| {
            if !list.contains(&item) {
                list.push(item);
            }
        };

        for (i, &cap) in self.user_caps.iter().enumerate() {
            if cap_hits_box(cap) {
                push_unique(&mut hits_list, SelectedItem::UserCap(i));
            }
        }
        for (i, verts) in self.user_polygons.iter().enumerate() {
            if verts
                .iter()
                .any(|&(lo, la)| self.project_point_screen(lo, la, w, h).is_some_and(in_box))
            {
                push_unique(&mut hits_list, SelectedItem::UserPolygon(i));
            }
        }
        for (i, z) in self.config.production.protected_zones.iter().enumerate() {
            if cap_hits_box(RegionCap {
                lon_deg: z.lon_deg,
                lat_deg: z.lat_deg,
                radius_m: z.radius_m,
            }) {
                push_unique(&mut hits_list, SelectedItem::ProtectedZone(i));
            }
        }
        for (i, dep) in self.config.subsurface.deposits.iter().enumerate() {
            match &dep.shape {
                RegionShape::SphericalCap {
                    lon_deg,
                    lat_deg,
                    radius_m,
                } => {
                    if cap_hits_box(RegionCap {
                        lon_deg: *lon_deg,
                        lat_deg: *lat_deg,
                        radius_m: *radius_m,
                    }) {
                        push_unique(&mut hits_list, SelectedItem::MaterialDeposit(i));
                    }
                }
                RegionShape::SphericalPolygon { vertices_lonlat }
                    if vertices_lonlat.iter().any(|&(lo, la)| {
                        self.project_point_screen(lo, la, w, h).is_some_and(in_box)
                    }) =>
                {
                    push_unique(&mut hits_list, SelectedItem::MaterialDeposit(i));
                }
                _ => {}
            }
        }
        if let Some(pt) = self.inspected_point
            && self
                .project_point_screen(pt.lon_deg, pt.lat_deg, w, h)
                .is_some_and(in_box)
        {
            push_unique(&mut hits_list, SelectedItem::Borehole);
        }

        if self.camera.mode == ViewMode::Global
            && let Some(ncap) = self.scene.native_local_cap
            && cap_hits_box(ncap)
        {
            push_unique(&mut hits_list, SelectedItem::NativeLocalCap);
        }

        let min_d_m = (self.overlay_settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
        if self.overlay_settings.show_observed_craters {
            for c in &self.cached_observed_craters {
                if c.effective_diameter_m() < min_d_m {
                    continue;
                }
                let (clon, clat) = c.effective_lonlat();
                if self
                    .project_point_screen(clon, clat, w, h)
                    .is_some_and(in_box)
                {
                    push_unique(&mut hits_list, SelectedItem::Crater(c.id));
                }
            }
        }
        if self.overlay_settings.show_emplaced_craters {
            for c in &self.cached_emplaced_craters {
                if c.diameter < min_d_m {
                    continue;
                }
                if self
                    .project_point_screen(c.longitude, c.latitude, w, h)
                    .is_some_and(in_box)
                {
                    push_unique(&mut hits_list, SelectedItem::Crater(c.id));
                }
            }
        }

        if hits_list.is_empty() {
            // If no vector overlays fell inside the box, inspect the box midpoint on the surface
            let mid_x = 0.5 * (min_x + max_x);
            let mid_y = 0.5 * (min_y + max_y);
            if let Some((lon, lat)) = self.pick_viewport_lonlat(mid_x, mid_y, w, h) {
                self.inspect_lonlat_without_clearing_selection(lon, lat);
                if let Some(pt) = self.inspected_point {
                    let _ = r0;
                    push_unique(&mut hits_list, SelectedItem::Face(pt.face_idx));
                    push_unique(&mut hits_list, SelectedItem::Borehole);
                }
            }
        }
        self.selected_items = hits_list;

        self.sync_selection_side_effects();
        self.rebuild_all();
        if let Some(summary) = self.selection_summary() {
            self.status_text = format!("Box-selected: {summary}");
        } else {
            self.status_text = "No selectable items inside box.".to_string();
        }
    }

    fn sync_selection_side_effects(&mut self) {
        // Sync analysis region & inspected crater to match selection
        for &item in &self.selected_items {
            match item {
                SelectedItem::UserCap(i) => {
                    if let Some(&cap) = self.user_caps.get(i) {
                        self.analysis_region = RegionShape::SphericalCap {
                            lon_deg: cap.lon_deg,
                            lat_deg: cap.lat_deg,
                            radius_m: cap.radius_m,
                        };
                    }
                }
                SelectedItem::UserPolygon(i) => {
                    if let Some(verts) = self.user_polygons.get(i) {
                        self.analysis_region = RegionShape::SphericalPolygon {
                            vertices_lonlat: verts.clone(),
                        };
                    }
                }
                SelectedItem::Crater(id) => {
                    if let Some(c) = self
                        .cached_observed_craters
                        .iter()
                        .find(|c| c.id == id)
                        .or_else(|| self.cached_emplaced_craters.iter().find(|c| c.id == id))
                        .or_else(|| self.sim.as_ref().and_then(|s| s.catalog_craters.get(&id)))
                    {
                        self.inspected_crater = Some(c.clone());
                    }
                }
                _ => {}
            }
        }
        self.refresh_inspected_morphometry();
    }

    fn refresh_inspected_morphometry(&mut self) {
        let Some(ref cur) = self.inspected_crater else {
            self.inspected_morphometry = None;
            return;
        };
        let mut rec = cur.clone();
        if rec.initial_morphometry.is_none()
            && let Some(ref sim) = self.sim
            && let Some(cat) = sim.catalog_craters.get(&rec.id)
        {
            rec.initial_morphometry = cat.initial_morphometry;
        }
        let dtr = self
            .sim
            .as_ref()
            .map_or(LUNAR_TRANSITION_DIAMETER, |s| s.transition_diameter());
        let (initial, initial_is_exact) = rec.initial_or_nominal_morphometry(dtr);
        let measured = if let Some(ref sim) = self.sim {
            sim.measure_crater_morphometry(&rec)
                .map_err(|e| e.to_string())
        } else if let Some(res) = self.scene.measure_crater_morphometry(&rec, dtr) {
            res
        } else {
            Err("Mesh connectivity unavailable for static scene.".to_string())
        };
        self.inspected_morphometry = Some(InspectedCraterMorphometry {
            crater_id: rec.id,
            initial,
            initial_is_exact,
            measured,
        });
    }

    fn inspect_lonlat_without_clearing_selection(&mut self, lon_deg: f64, lat_deg: f64) {
        self.inspect_lonlat_inner(lon_deg, lat_deg, true);
    }

    fn inspect_lonlat_inner(&mut self, lon_deg: f64, lat_deg: f64, compute_morph: bool) {
        let r0 = self.scene.body_radius_m.max(1.0);
        if let Some(ref sim) = self.sim {
            let idx = sim
                .face_kdtree
                .query_nearest_index(lon_deg, lat_deg)
                .unwrap_or(0);
            let elev = sim.face_elevation_slice().get(idx).copied().unwrap_or(0.0);
            let sc = self.scene.scalar_at_face(idx);
            self.inspected_point = Some(InspectedPoint {
                lon_deg,
                lat_deg,
                face_idx: idx,
                elevation_m: elev,
                scalar_val: sc,
            });
            self.inspected_borehole = extract_borehole_from_sim(sim, idx);
        } else if let Some(idx) = self.scene.nearest_face_index(lon_deg, lat_deg) {
            self.inspected_point = Some(InspectedPoint {
                lon_deg,
                lat_deg,
                face_idx: idx,
                elevation_m: self.scene.elevation_at_face(idx),
                scalar_val: self.scene.scalar_at_face(idx),
            });
            self.inspected_borehole = None;
        }

        let min_d_m = (self.overlay_settings.min_observed_diam_km.max(0.0) as f64) * 1_000.0;
        let mut best_crater: Option<SimCraterRecord> = None;
        if self.overlay_settings.show_observed_craters {
            for c in &self.cached_observed_craters {
                let diam = c.effective_diameter_m();
                if diam < min_d_m {
                    continue;
                }
                let (clon, clat) = c.effective_lonlat();
                let rad = 0.5 * diam;
                let dist = spherical_distance_m((lon_deg, lat_deg), (clon, clat), r0);
                if dist <= rad * CRATER_INSPECT_RADIUS_SCALE {
                    let replace = best_crater
                        .as_ref()
                        .is_none_or(|prev| diam < prev.effective_diameter_m());
                    if replace {
                        best_crater = Some(c.clone());
                    }
                }
            }
        }
        if self.overlay_settings.show_emplaced_craters {
            for c in &self.cached_emplaced_craters {
                if c.diameter < min_d_m {
                    continue;
                }
                let rad = 0.5 * c.diameter;
                let dist = spherical_distance_m((lon_deg, lat_deg), (c.longitude, c.latitude), r0);
                if dist <= rad * CRATER_INSPECT_RADIUS_SCALE {
                    let replace = best_crater
                        .as_ref()
                        .is_none_or(|prev| c.diameter < prev.effective_diameter_m());
                    if replace {
                        best_crater = Some(c.clone());
                    }
                }
            }
        }
        self.inspected_crater = best_crater;
        if compute_morph {
            self.refresh_inspected_morphometry();
        }
    }

    /// Inspect surface face, nearest observed crater, and 1D borehole column at `(lon_deg, lat_deg)`.
    pub fn inspect_lonlat(&mut self, lon_deg: f64, lat_deg: f64) {
        self.inspect_lonlat_without_clearing_selection(lon_deg, lat_deg);
        self.rebuild_overlays();
        self.refresh_status_text();
    }

    /// Begin dragging a spherical cap centered at cursor `(x, y)`.
    pub fn begin_cap_drag(&mut self, target: CapTarget, x: f32, y: f32, w: f32, h: f32) -> bool {
        if let Some(anchor) = self.pick_viewport_lonlat(x, y, w, h) {
            let min_r = (0.01 * self.scene.body_radius_m).max(200.0);
            let cap = RegionCap {
                lon_deg: anchor.0,
                lat_deg: anchor.1,
                radius_m: min_r,
            };
            self.cap_drag = Some((target, anchor));
            self.live_cap_preview = Some((cap, cap_target_color(target)));
            self.rebuild_overlays();
            self.status_text = format!(
                "{}: ({:+.1}°, {:+.1}°) — drag outward to size radius...",
                target.label(),
                anchor.0,
                anchor.1
            );
            true
        } else {
            false
        }
    }

    /// Update the live spherical cap radius while dragging to cursor `(x, y)`.
    pub fn update_cap_drag(&mut self, x: f32, y: f32, w: f32, h: f32) -> bool {
        let Some((target, anchor)) = self.cap_drag else {
            return false;
        };
        if let Some(cur) = self.pick_viewport_lonlat(x, y, w, h) {
            let min_r = match self.camera.mode {
                ViewMode::Local => {
                    let cap_r = self
                        .active_region_cap()
                        .map_or(0.05 * self.scene.body_radius_m, |c| c.radius_m);
                    (0.015 * cap_r).max(25.0)
                }
                ViewMode::Global => (0.005 * self.scene.body_radius_m).max(100.0),
            };
            let max_r = 0.90 * self.scene.body_radius_m;
            let dist =
                spherical_distance_m(anchor, cur, self.scene.body_radius_m).clamp(min_r, max_r);
            let cap = RegionCap {
                lon_deg: anchor.0,
                lat_deg: anchor.1,
                radius_m: dist,
            };
            self.live_cap_preview = Some((cap, cap_target_color(target)));
            self.rebuild_overlays();
            self.status_text = format!(
                "{}: ({:+.1}°, {:+.1}°), R = {:.1} km",
                target.label(),
                anchor.0,
                anchor.1,
                dist * 1e-3
            );
            true
        } else {
            false
        }
    }

    /// Finalize an active spherical cap drag and commit it to its [`CapTarget`].
    pub fn finish_cap_drag(&mut self) -> Option<(CapTarget, RegionCap)> {
        let (target, _) = self.cap_drag.take()?;
        let (cap, _) = self.live_cap_preview.take()?;
        match target {
            CapTarget::AnalysisFocus => {
                // Draw Cap is a selection tool — it NEVER automatically overwrites the Local View!
                let idx = self.user_caps.len();
                self.user_caps.push(cap);
                self.undo_stack.push(UndoAction::RemoveAddedCap);
                self.selected_items = vec![SelectedItem::UserCap(idx)];
                self.analysis_region = RegionShape::SphericalCap {
                    lon_deg: cap.lon_deg,
                    lat_deg: cap.lat_deg,
                    radius_m: cap.radius_m,
                };
                self.rebuild_all();
                self.status_text = format!(
                    "Selected Cap #{} ({:+.2}°, {:+.2}°, R = {:.1} km) — click 'Create Local View' to zoom in, or Delete to remove.",
                    idx + 1,
                    cap.lon_deg,
                    cap.lat_deg,
                    cap.radius_m * 1e-3
                );
            }
            CapTarget::SurfaceLocal => {
                self.config.surface.local_location = (cap.lon_deg, cap.lat_deg);
                self.config.surface.local_radius = cap.radius_m;
                if self.config.surface.model == SurfaceModelKind::Icosphere {
                    self.config.surface.model = SurfaceModelKind::HiResLocal;
                }
                self.refresh_setup_preview();
            }
            CapTarget::ProtectedZone => {
                let z = ProtectedZoneSpec {
                    lon_deg: cap.lon_deg,
                    lat_deg: cap.lat_deg,
                    radius_m: cap.radius_m,
                    max_diameter_m: self.pending_zone_max_diam_km.max(0.001) * 1_000.0,
                    standoff_radii: self.pending_zone_standoff.max(1.0),
                    time_start_ma: None,
                    time_end_ma: None,
                };
                let idx = self.config.production.protected_zones.len();
                self.config.production.protected_zones.push(z);
                if let Some(ref mut sim) = self.sim {
                    sim.config.production.protected_zones.push(z);
                }
                self.selected_items = vec![SelectedItem::ProtectedZone(idx)];
                self.rebuild_overlays();
            }
            CapTarget::SubsurfaceDeposit => {
                self.pending_deposit.shape = RegionShape::SphericalCap {
                    lon_deg: cap.lon_deg,
                    lat_deg: cap.lat_deg,
                    radius_m: cap.radius_m,
                };
                self.rebuild_overlays();
            }
            CapTarget::RasterRegion => {
                self.pending_raster.region = RegionShape::SphericalCap {
                    lon_deg: cap.lon_deg,
                    lat_deg: cap.lat_deg,
                    radius_m: cap.radius_m,
                };
                self.rebuild_overlays();
            }
        }
        Some((target, cap))
    }

    /// Append a vertex at cursor `(x, y)` to the active spherical polygon preview.
    pub fn add_polygon_vertex(&mut self, x: f32, y: f32, w: f32, h: f32) -> bool {
        if let Some(ll) = self.pick_viewport_lonlat(x, y, w, h) {
            self.live_polygon_vertices.push(ll);
            self.rebuild_overlays();
            self.status_text = format!(
                "Polygon vertex #{} at ({:+.1}°, {:+.1}°) — double-click or click 'Close Polygon' when >= 3",
                self.live_polygon_vertices.len(),
                ll.0,
                ll.1
            );
            true
        } else {
            false
        }
    }

    /// Close and commit the active spherical polygon (`>= 3` vertices) to `target`.
    pub fn close_polygon(&mut self, target: PolygonTarget) -> Option<RegionShape> {
        if self.live_polygon_vertices.len() < 3 {
            self.live_polygon_vertices.clear();
            self.rebuild_overlays();
            return None;
        }
        let verts = std::mem::take(&mut self.live_polygon_vertices);
        let shape = RegionShape::SphericalPolygon {
            vertices_lonlat: verts.clone(),
        };
        match target {
            PolygonTarget::AnalysisRegion => {
                let idx = self.user_polygons.len();
                self.user_polygons.push(verts);
                self.undo_stack.push(UndoAction::RemoveAddedPolygon);
                self.selected_items = vec![SelectedItem::UserPolygon(idx)];
                self.analysis_region = shape.clone();
                self.rebuild_all();
            }
            PolygonTarget::SubsurfaceDeposit => {
                self.pending_deposit.shape = shape.clone();
                self.rebuild_overlays();
            }
            PolygonTarget::RasterRegion => {
                self.pending_raster.region = shape.clone();
                self.rebuild_overlays();
            }
        }
        Some(shape)
    }

    /// Predicted final crater diameter (`m`) for the current `manual_crater` settings (used by the
    /// live `Emplace` circle pointer).
    pub fn current_emplace_crater_diameter_m(&self) -> f64 {
        estimate_crater_diameter_m(&self.config, &self.manual_crater)
    }

    /// Anchor an interactive `Emplace` click or diameter-drag gesture at cursor `(x, y)`.
    pub fn begin_emplace_press(&mut self, x: f32, y: f32, w: f32, h: f32) {
        if let Some(ll) = self.pick_viewport_lonlat(x, y, w, h) {
            self.emplace_drag_anchor = Some(ll);
            self.manual_crater.lon_deg = ll.0;
            self.manual_crater.lat_deg = ll.1;
            self.rebuild_overlays();
        }
    }

    /// Interactive click-and-drag in `Emplace` mode: adjusts crater/projectile diameter **without**
    /// emplacing on release (single-click or the red circular button emplaces).
    pub fn drag_emplace_diameter(&mut self, x: f32, y: f32, dx: f32, dy: f32, w: f32, h: f32) {
        let r0 = self.scene.body_radius_m.max(1.0);
        let new_crater_diam_m = if let (Some(anchor), Some(cur)) = (
            self.emplace_drag_anchor,
            self.pick_viewport_lonlat(x, y, w, h),
        ) {
            let dist = spherical_distance_m(anchor, cur, r0);
            (2.0 * dist).clamp(MIN_EMPLACE_DIAM_M, MAX_EMPLACE_DIAM_BODY_FRAC * r0)
        } else {
            let cur_d = self.current_emplace_crater_diameter_m();
            let scale = ((dx - dy) * 0.008).exp() as f64;
            (cur_d * scale).clamp(MIN_EMPLACE_DIAM_M, MAX_EMPLACE_DIAM_BODY_FRAC * r0)
        };

        match self.emplace_size_mode {
            EmplaceSizeMode::Crater => {
                self.manual_crater.diameter_m = Some(new_crater_diam_m);
                self.manual_crater.projectile_diameter_m = None;
            }
            EmplaceSizeMode::Projectile => {
                let pd = estimate_projectile_diameter_m(
                    &self.config,
                    new_crater_diam_m,
                    &self.manual_crater,
                );
                self.manual_crater.projectile_diameter_m = Some(pd);
                self.manual_crater.diameter_m = None;
            }
        }
        self.rebuild_overlays();
        self.status_text = format!(
            "Emplace circle diameter = {:.2} km — single-click on surface or press the red button to emplace",
            self.current_emplace_crater_diameter_m() * 1e-3
        );
    }

    /// Clear the `Emplace` drag anchor without forming a crater.
    pub fn finish_emplace_drag_only(&mut self) {
        self.emplace_drag_anchor = None;
        self.rebuild_overlays();
    }

    /// Adjust impactor velocity via mouse wheel scroll while `Emplace` is active.
    pub fn scroll_emplace_velocity(&mut self, scroll_lines: f32) {
        let default_v = if self.config.projectile.monte_carlo {
            self.config.projectile.mean_velocity
        } else {
            self.config.projectile.velocity
        };
        let cur_v = self.manual_crater.velocity_m_s.unwrap_or(default_v);
        let factor = (scroll_lines as f64 * 0.05).exp();
        let next_v = (cur_v * factor).clamp(MIN_EMPLACE_VELOCITY_M_S, MAX_EMPLACE_VELOCITY_M_S);
        self.manual_crater.velocity_m_s = Some(next_v);
        self.rebuild_overlays();
        self.status_text = format!(
            "Impactor velocity = {:.2} km/s (predicted crater D = {:.2} km)",
            next_v * 1e-3,
            self.current_emplace_crater_diameter_m() * 1e-3
        );
    }

    /// Rebuild mesh, 3D vector overlays, CSFD statistics, and status text.
    pub fn rebuild_all(&mut self) {
        self.rebuild_mesh();
        self.recompute_csfd();
        self.rebuild_overlays();
        self.refresh_status_text();
    }

    /// Rebuild the cached GPU [`RenderMesh`] for the active view mode and vertical exaggeration.
    pub fn rebuild_mesh(&mut self) {
        let mesh = self.scene.build_render_mesh(
            self.camera.mode,
            self.local_view_cap_override,
            self.vertical_exag,
        );
        if self.auto_scalar_range {
            self.manual_vmin = mesh.scalar_min;
            self.manual_vmax = mesh.scalar_max;
        }
        self.cached_mesh = Arc::new(mesh);
        self.mesh_rev = self.mesh_rev.wrapping_add(1);
    }

    /// Recompute region-filtered CSFD / R-plot statistics for the Right Sidebar canvas.
    pub fn recompute_csfd(&mut self) {
        self.csfd_stats = compute_region_csfd(
            &self.cached_observed_craters,
            &self.analysis_region,
            self.active_region_cap(),
            self.scene.body_radius_m,
            self.csfd_mode,
        );
    }

    /// Rebuild cached 3D vector overlay line vertices.
    pub fn rebuild_overlays(&mut self) {
        let sample_elev = |lon: f64, lat: f64| -> f64 { self.sample_elevation_at(lon, lat) };
        let emplace_cursor_cap = if self.show_emplace_cursor {
            let (lon, lat) = self
                .cursor_lonlat
                .unwrap_or((self.manual_crater.lon_deg, self.manual_crater.lat_deg));
            Some(RegionCap {
                lon_deg: lon,
                lat_deg: lat,
                radius_m: 0.5 * self.current_emplace_crater_diameter_m(),
            })
        } else {
            None
        };

        let ctx = OverlayBuildContext {
            mode: self.camera.mode,
            local_cap: self.active_region_cap(),
            native_local_cap: self.scene.native_local_cap,
            body_radius_m: self.scene.body_radius_m,
            vertical_exag: self.vertical_exag,
            mean_elev_m: self.cached_mesh.mean_elev_m,
            settings: &self.overlay_settings,
            observed_craters: &self.cached_observed_craters,
            emplaced_craters: &self.cached_emplaced_craters,
            protected_zones: &self.config.production.protected_zones,
            deposits: &self.config.subsurface.deposits,
            user_caps: &self.user_caps,
            user_polygons: &self.user_polygons,
            borehole_lonlat: self.inspected_point.map(|p| (p.lon_deg, p.lat_deg)),
            selected_items: &self.selected_items,
            analysis_region: &self.analysis_region,
            live_cap_preview: self.live_cap_preview,
            emplace_cursor_cap,
            live_polygon_vertices: &self.live_polygon_vertices,
            cursor_lonlat: self.cursor_lonlat,
            sample_elev: &sample_elev,
        };
        let lines = build_overlay_lines(&ctx);
        self.cached_overlay_lines = Arc::new(lines);
        self.overlay_rev = self.overlay_rev.wrapping_add(1);
    }

    /// Refresh the bottom dock status summary string.
    pub fn refresh_status_text(&mut self) {
        let mode_str = match self.camera.mode {
            ViewMode::Global => "Global sphere",
            ViewMode::Local => "Local view",
        };
        let lock_str = if self.grid_locked {
            "Grid locked"
        } else {
            "Setup mode"
        };
        let sel_str = if let Some(sel) = self.selection_summary() {
            format!(" | Selected: {sel}")
        } else {
            String::new()
        };
        let cursor_str = if let Some((lon, lat)) = self.cursor_lonlat {
            format!(" | Cursor ({lon:+.2}°, {lat:+.2}°)")
        } else {
            String::new()
        };
        self.status_text = format!(
            "{} | {} | {} | {} triangles | Observed craters: {}{}{}",
            self.scene.body_name,
            lock_str,
            mode_str,
            self.cached_mesh.active_faces,
            self.cached_observed_craters.len(),
            sel_str,
            cursor_str
        );
    }

    /// Return a reference to the cached GPU [`RenderMesh`].
    pub fn mesh(&self) -> &Arc<RenderMesh> {
        &self.cached_mesh
    }

    /// Monotonic revision counter incremented whenever [`Self::mesh`] changes.
    pub fn mesh_revision(&self) -> u64 {
        self.mesh_rev
    }

    /// Return a reference to the cached 3D vector overlay line buffer.
    pub fn overlay_lines(&self) -> &Arc<Vec<LineVertex>> {
        &self.cached_overlay_lines
    }

    /// Monotonic revision counter incremented whenever [`Self::overlay_lines`] changes.
    pub fn overlay_revision(&self) -> u64 {
        self.overlay_rev
    }

    /// Build [`FrameLightingParams`] for the current lighting, cap highlight, and scalar range state.
    pub fn lighting_params(&self) -> FrameLightingParams {
        FrameLightingParams {
            sun_azimuth_deg: self.sun_azimuth_deg,
            sun_elevation_deg: self.sun_elevation_deg,
            ambient: self.ambient_strength,
            hillshade: self.hillshade_strength,
            body_radius_m: self.scene.body_radius_m,
            highlight_cap: self.active_region_cap(),
            scalar_range_override: (!self.auto_scalar_range)
                .then_some((self.manual_vmin, self.manual_vmax)),
        }
    }

    /// Build [`SceneUniforms`] for a viewport of `(width, height)` logical pixels.
    pub fn build_uniforms(&self, width: f32, height: f32) -> SceneUniforms {
        let aspect = (width.max(1.0)) / (height.max(1.0));
        let params = self.lighting_params();
        SceneUniforms::build(&self.camera, aspect, &self.cached_mesh, &params)
    }

    /// Formatted timeline readout (`"Interval k (i/N) • T Ma"`) for the bottom scrubber dock.
    pub fn interval_summary(&self) -> String {
        let iv = self.scene.current_interval();
        let total = self.scene.intervals.len();
        if let Some(t_ma) = self.scene.current_time_ma() {
            format!(
                "Interval {iv} ({}/{total}) • {t_ma:.1} Ma",
                self.scene.current_interval_idx + 1
            )
        } else {
            format!(
                "Interval {iv} ({}/{total})",
                self.scene.current_interval_idx + 1
            )
        }
    }
}

fn default_colormap_for_scalar(scalar_name: &str, fallback: Colormap) -> Colormap {
    if scalar_name.contains("tbol") || scalar_name.contains("temp") {
        Colormap::Inferno
    } else if scalar_name == "surface_albedo" {
        Colormap::LunarGreys
    } else {
        fallback
    }
}

fn remove_selected_indices<T>(
    vec: &mut Vec<T>,
    items: &[SelectedItem],
    extract: impl Fn(SelectedItem) -> Option<usize>,
    mut on_removed: impl FnMut(usize, T),
) -> usize {
    let mut idxs: Vec<usize> = items.iter().copied().filter_map(extract).collect();
    idxs.sort_unstable();
    idxs.dedup();
    let mut removed_count = 0usize;
    for &idx in idxs.iter().rev() {
        if idx < vec.len() {
            let removed = vec.remove(idx);
            on_removed(idx, removed);
            removed_count += 1;
        }
    }
    removed_count
}

fn point_to_segment_dist_px(p: (f32, f32), a: (f32, f32), b: (f32, f32)) -> f32 {
    let vx = b.0 - a.0;
    let vy = b.1 - a.1;
    let len2 = vx * vx + vy * vy;
    if len2 <= 1.0e-5 {
        return (p.0 - a.0).hypot(p.1 - a.1);
    }
    let t = (((p.0 - a.0) * vx + (p.1 - a.1) * vy) / len2).clamp(0.0, 1.0);
    let qx = a.0 + t * vx;
    let qy = a.1 + t * vy;
    (p.0 - qx).hypot(p.1 - qy)
}

fn default_gui_config() -> SimulationConfig {
    SimulationConfig {
        sim_dir: std::env::temp_dir().join("cratermaker_gui_workspace"),
        ..SimulationConfig::default()
    }
}

fn cap_target_color(target: CapTarget) -> [f32; 4] {
    match target {
        CapTarget::AnalysisFocus => [0.18, 0.92, 1.0, 0.96],
        CapTarget::SurfaceLocal => [0.35, 0.85, 1.0, 0.96],
        CapTarget::ProtectedZone => [0.22, 0.94, 0.56, 0.96],
        CapTarget::SubsurfaceDeposit => [0.78, 0.52, 0.98, 0.96],
        CapTarget::RasterRegion => [0.98, 0.72, 0.30, 0.96],
    }
}

/// Write an RGBA8 pixel buffer (`width * height * 4` bytes) to a PNG file.
pub fn save_rgba8_png(path: &Path, width: u32, height: u32, rgba: &[u8]) -> Result<(), String> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)
            .map_err(|e| format!("Failed creating {}: {e}", parent.display()))?;
    }
    let file =
        File::create(path).map_err(|e| format!("Failed creating {}: {e}", path.display()))?;
    let mut encoder = png::Encoder::new(BufWriter::new(file), width, height);
    encoder.set_color(png::ColorType::Rgba);
    encoder.set_depth(png::BitDepth::Eight);
    let mut writer = encoder
        .write_header()
        .map_err(|e| format!("PNG header error: {e}"))?;
    writer
        .write_image_data(rgba)
        .map_err(|e| format!("PNG write error: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn builtin_demo_global_and_local_enu_extraction_work() {
        let mut scene = LoadedScene::builtin_demo();
        assert_eq!(scene.intervals.len(), 4);
        assert_eq!(scene.default_view_mode(), ViewMode::Global);

        let global_mesh = scene.build_render_mesh(ViewMode::Global, None, 2.0);
        assert!(!global_mesh.vertices.is_empty());
        assert!(!global_mesh.indices.is_empty());
        assert!(global_mesh.elev_max_m > global_mesh.elev_min_m);

        let cap = RegionCap {
            lon_deg: 18.0,
            lat_deg: 14.0,
            radius_m: 350e3,
        };
        let local_mesh = scene.build_render_mesh(ViewMode::Local, Some(cap), 2.5);
        assert!(local_mesh.active_faces > 10);
        assert!(local_mesh.active_faces < global_mesh.active_faces);

        scene.set_interval_index(1).unwrap();
        scene.set_scalar_index(1).unwrap();
        assert_eq!(scene.current_scalar_name(), "regolith_thickness");
    }

    #[test]
    fn prerendered_vtksz_global_and_local_detection() {
        // Always verify global vs local `.vtksz` detection on synthesized archives (even when Git LFS is unhydrated in CI)
        let tmp_dir =
            std::env::temp_dir().join(format!("cm_gui_vtksz_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp_dir);
        fs::create_dir_all(&tmp_dir).unwrap();

        let (global_vtksz, local_vtksz) = write_test_global_and_local_vtksz(&tmp_dir);
        let sc_g = LoadedScene::load_vtksz(&global_vtksz).unwrap();
        assert!(sc_g.is_global_coverage);
        assert_eq!(sc_g.default_view_mode(), ViewMode::Global);

        let sc_l = LoadedScene::load_vtksz(&local_vtksz).unwrap();
        assert!(!sc_l.is_global_coverage);
        assert_eq!(sc_l.default_view_mode(), ViewMode::Local);
        let gmesh = sc_l.build_render_mesh(ViewMode::Global, None, 1.5);
        let lmesh = sc_l.build_render_mesh(ViewMode::Local, None, 1.5);
        assert!(gmesh.vertices.len() > lmesh.vertices.len());
        let _ = fs::remove_dir_all(&tmp_dir);

        let presets = discover_presets();
        assert!(!presets.is_empty());

        for p in &presets {
            let Some(path) = &p.path else { continue };
            if path.extension().and_then(|s| s.to_str()) != Some("vtksz") {
                continue;
            }
            let raw = path.file_stem().and_then(|s| s.to_str()).unwrap_or("");
            let stem = raw
                .strip_prefix("sphx_glr_")
                .unwrap_or(raw)
                .to_ascii_lowercase();
            if stem.starts_with("1.1-") || stem.starts_with("1.5-kepler_crater_datasurface_001") {
                let sc = LoadedScene::load_vtksz(path).unwrap();
                if stem.starts_with("1.1-") {
                    assert!(sc.is_global_coverage);
                    assert_eq!(sc.default_view_mode(), ViewMode::Global);
                } else {
                    assert!(!sc.is_global_coverage);
                    assert_eq!(sc.default_view_mode(), ViewMode::Local);
                    let gmesh = sc.build_render_mesh(ViewMode::Global, None, 1.5);
                    let lmesh = sc.build_render_mesh(ViewMode::Local, None, 1.5);
                    assert!(gmesh.vertices.len() > lmesh.vertices.len());
                }
            }
        }
    }

    fn write_test_global_and_local_vtksz(dir: &Path) -> (PathBuf, PathBuf) {
        use cratermaker_core::surface::vtksz::{
            BoundingCap, build_dual_mesh_from_grid, build_icosphere_grid, compute_tri_unit_centers,
            export_cartesian_positions_m, extract_local_enu_mesh, write_vtksz_scene,
        };
        use cratermaker_core::target::LUNAR_RADIUS_M;

        let grid = build_icosphere_grid(4).expect("icosphere");
        let (unit_dirs, tris) = build_dual_mesh_from_grid(&grid);
        let tri_centers = compute_tri_unit_centers(&unit_dirs, &tris);
        let elev = vec![0.0_f64; unit_dirs.len()];
        let scalars = vec![0.0_f32; unit_dirs.len()];
        let global_pos = export_cartesian_positions_m(&unit_dirs, &elev, LUNAR_RADIUS_M);

        let global_path = dir.join("global_test.vtksz");
        write_vtksz_scene(
            &global_path,
            "Moon",
            LUNAR_RADIUS_M,
            &global_pos,
            &tris,
            &[("face_elevation", &scalars)],
        )
        .expect("write global vtksz");

        // Extract a regional spherical cap patch (`280 km` radius on the Moon) so `is_global_coverage == false`
        let cap = BoundingCap {
            lon_deg: -38.0,
            lat_deg: 8.1,
            radius_m: 280_000.0,
        };
        let local_extract = extract_local_enu_mesh(
            &unit_dirs,
            &elev,
            &scalars,
            &tris,
            &tri_centers,
            cap,
            LUNAR_RADIUS_M,
            1.0,
            false,
        );
        let local_unit_f64: Vec<[f64; 3]> = local_extract
            .unit_dirs
            .iter()
            .map(|&[x, y, z]| [x as f64, y as f64, z as f64])
            .collect();
        let local_elev = vec![0.0_f64; local_unit_f64.len()];
        let local_pos = export_cartesian_positions_m(&local_unit_f64, &local_elev, LUNAR_RADIUS_M);
        let local_tris = local_extract.indices.as_chunks::<3>().0;

        let local_path = dir.join("local_kepler_test.vtksz");
        write_vtksz_scene(
            &local_path,
            "Moon",
            LUNAR_RADIUS_M,
            &local_pos,
            local_tris,
            &[("face_elevation", &local_extract.scalars)],
        )
        .expect("write local vtksz");

        (global_path, local_path)
    }

    #[test]
    fn all_discovered_vtksz_and_simdir_presets_load_cleanly() {
        let presets = discover_presets();
        assert!(
            !presets.is_empty(),
            "expected at least built-in demo preset"
        );
        for preset in &presets {
            let mut scene = LoadedScene::load_preset(preset)
                .unwrap_or_else(|e| panic!("Failed loading preset '{}': {e}", preset.label));
            let mesh = scene.build_render_mesh(scene.default_view_mode(), None, 1.5);
            assert!(
                !mesh.vertices.is_empty() && !mesh.indices.is_empty(),
                "Empty mesh for '{}'",
                preset.label
            );
            if scene.intervals.len() > 1 {
                scene.set_interval_index(0).unwrap();
                let m0 = scene.build_render_mesh(scene.default_view_mode(), None, 1.5);
                assert!(!m0.vertices.is_empty());
            }
        }
    }

    #[test]
    fn demo_sim_populates_overlays_borehole_and_csfd() {
        let opts = CliOptions {
            demo_sim: true,
            width: 1280,
            height: 800,
            ..CliOptions::default()
        };
        let state = ViewerState::from_cli(&opts).expect("demo sim viewer state");
        assert!(state.grid_locked);
        assert!(state.sim.is_some());
        assert!(!state.cached_observed_craters.is_empty());
        assert!(!state.overlay_lines().is_empty());
        assert!(state.inspected_borehole.is_some());
        assert!(state.csfd_stats.crater_count > 0);
        if let Some(ref sim) = state.sim {
            let _ = fs::remove_dir_all(&sim.config.sim_dir);
        }
    }

    #[test]
    fn draw_cap_preserves_kepler_local_view_and_supports_undo_and_delete() {
        let tmp_dir =
            std::env::temp_dir().join(format!("cm_gui_kepler_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp_dir);

        let has_hydrated_kepler = discover_presets()
            .iter()
            .any(|p| p.label.to_ascii_lowercase().contains("1.5a"));
        let opts = if has_hydrated_kepler {
            CliOptions {
                preset_query: Some("1.5a".to_string()),
                width: 1280,
                height: 800,
                ..CliOptions::default()
            }
        } else {
            fs::create_dir_all(&tmp_dir).unwrap();
            let (_, local_vtksz) = write_test_global_and_local_vtksz(&tmp_dir);
            CliOptions {
                open_path: Some(local_vtksz),
                width: 1280,
                height: 800,
                ..CliOptions::default()
            }
        };
        let mut state = ViewerState::from_cli(&opts).expect("load local vtksz");
        let native_cap = state.scene.native_local_cap.expect("Kepler native cap");
        let native_faces = state.mesh().active_faces;
        assert_eq!(state.camera.mode, ViewMode::Local);
        assert!(state.local_view_cap_override.is_none());

        // Simulate drawing a smaller cap inside Kepler local view: must NOT overwrite local view!
        state.cap_drag = Some((
            CapTarget::AnalysisFocus,
            (native_cap.lon_deg, native_cap.lat_deg),
        ));
        let sub_cap = RegionCap {
            lon_deg: native_cap.lon_deg,
            lat_deg: native_cap.lat_deg,
            radius_m: native_cap.radius_m * 0.35,
        };
        state.live_cap_preview = Some((sub_cap, [0.2, 0.9, 1.0, 1.0]));
        state.finish_cap_drag();

        assert!(state.local_view_cap_override.is_none());
        assert_eq!(state.mesh().active_faces, native_faces);
        assert_eq!(state.selected_items, vec![SelectedItem::UserCap(0)]);

        // Explicitly create Local View from the selected cap, then Undo (`Cmd+Z`/`Ctrl+Z`) back to native Kepler!
        state.create_local_view_from_cap(sub_cap);
        assert_eq!(state.local_view_cap_override, Some(sub_cap));
        assert!(state.mesh().active_faces < native_faces);

        assert!(state.undo_last_action());
        assert!(state.local_view_cap_override.is_none());
        assert_eq!(state.mesh().active_faces, native_faces);

        // Delete the selected cap (`Backspace` / `Delete`) and verify undo restores it
        assert_eq!(state.delete_selected_items(), 1);
        assert!(state.user_caps.is_empty());
        assert!(state.undo_last_action());
        assert_eq!(state.user_caps.len(), 1);
        let _ = fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn worker_cancel_aborts_grid_build_and_restores_sim_on_cancelled_run() {
        use crate::datasource::{ActiveWorkerHandle, WorkerJob, WorkerOutcome, WorkerUpdate};
        use cratermaker_core::simulation::SurfaceModelKind;
        use std::time::{Duration, Instant};

        let tmp_dir =
            std::env::temp_dir().join(format!("cm_gui_worker_cancel_{}", std::process::id()));
        let _ = fs::remove_dir_all(&tmp_dir);

        // 1. Cancel a large background BuildGrid job and verify prompt AbortedNoChange completion
        let mut big_cfg = SimulationConfig {
            sim_dir: tmp_dir.clone(),
            ..SimulationConfig::default()
        };
        big_cfg.surface.model = SurfaceModelKind::HiResLocal;
        big_cfg.surface.pix = 20.0;
        big_cfg.surface.local_radius = 25_000.0; // ~4.9M faces -> takes several seconds if uncancelled

        let handle = ActiveWorkerHandle::spawn(WorkerJob::BuildGrid(Box::new(big_cfg)));
        assert!(!handle.supports_pause());
        handle.request_cancel();
        assert!(handle.is_cancelling());

        let deadline = Instant::now() + Duration::from_secs(10);
        let mut aborted_ok = false;
        while Instant::now() < deadline && !aborted_ok {
            for ev in handle.drain_updates() {
                if let WorkerUpdate::Finished(WorkerOutcome::AbortedNoChange { status }) = ev {
                    assert!(status.to_ascii_lowercase().contains("cancel"));
                    aborted_ok = true;
                }
            }
            if !aborted_ok {
                std::thread::sleep(Duration::from_millis(10));
            }
        }
        assert!(aborted_ok, "BuildGrid worker must abort promptly on cancel");

        // 2. Cancel a RunIntervals job and verify SimulationReady returns sim cleanly at Interval 0
        let mut small_cfg = SimulationConfig {
            sim_dir: tmp_dir.clone(),
            seed: Some(42),
            ..SimulationConfig::default()
        };
        small_cfg.surface.grid_level = 4;
        small_cfg.smallest_crater = Some(80_000.0);
        let sim = Simulation::create(small_cfg.clone()).expect("create small sim");

        let run_handle = ActiveWorkerHandle::spawn(WorkerJob::RunIntervals {
            sim: Some(Box::new(sim)),
            config: Box::new(small_cfg),
            intervals: vec![(3950.0, 3000.0)],
            track_chronology: true,
            live_intra: false,
        });
        assert!(run_handle.supports_pause());
        run_handle.request_cancel();

        let deadline2 = Instant::now() + Duration::from_secs(10);
        let mut returned_sim = None;
        while Instant::now() < deadline2 && returned_sim.is_none() {
            for ev in run_handle.drain_updates() {
                if let WorkerUpdate::Finished(WorkerOutcome::SimulationReady { sim, .. }) = ev {
                    returned_sim = Some(sim);
                }
            }
            if returned_sim.is_none() {
                std::thread::sleep(Duration::from_millis(10));
            }
        }
        let returned_sim =
            returned_sim.expect("RunIntervals must return SimulationReady on cancel");
        assert!(!returned_sim.has_paused_run());
        assert_eq!(returned_sim.config.interval, 0);

        let _ = fs::remove_dir_all(&tmp_dir);
    }

    #[test]
    fn selecting_crater_circle_computes_exact_initial_and_measured_morphometry() {
        let opts = CliOptions {
            demo_sim: true,
            width: 1280,
            height: 800,
            ..CliOptions::default()
        };
        let mut state = ViewerState::from_cli(&opts).expect("demo sim viewer state");
        let target_crater = state
            .cached_observed_craters
            .iter()
            .max_by(|a, b| {
                a.effective_diameter_m()
                    .total_cmp(&b.effective_diameter_m())
            })
            .cloned()
            .expect("at least one observed crater");

        let (clon, clat) = target_crater.effective_lonlat();
        state.camera.focus_global_on(clon, clat);
        state.rebuild_all();

        // Click directly on the rendered crater circle rim
        let sma = target_crater
            .measured_semimajor_axis
            .unwrap_or(0.5 * target_crater.effective_diameter_m());
        let smi = target_crater
            .measured_semiminor_axis
            .unwrap_or(0.5 * target_crater.effective_diameter_m());
        let ori = target_crater
            .measured_orientation
            .unwrap_or(target_crater.orientation);
        let (lons, lats) = geodesic_ellipse_lonlat(
            clon,
            clat,
            sma,
            smi,
            ori,
            state.scene.body_radius_m,
            CAP_RING_PICK_SEGMENTS,
        );
        let (px, py) = lons
            .into_iter()
            .zip(lats)
            .find_map(|(lo, la)| state.project_point_screen(lo, la, 1280.0, 800.0))
            .expect("projected rim point on screen");

        state.select_at_screen(px, py, 1280.0, 800.0, false);
        assert_eq!(
            state.selected_items,
            vec![SelectedItem::Crater(target_crater.id)]
        );
        assert_eq!(
            state.inspected_crater.as_ref().map(|c| c.id),
            Some(target_crater.id)
        );
        let info = state
            .inspected_morphometry
            .as_ref()
            .expect("inspected_morphometry populated on circle click");
        assert_eq!(info.crater_id, target_crater.id);
        assert!(
            info.initial_is_exact,
            "initial morphometry must be exact stored values"
        );
        let meas = info
            .measured
            .as_ref()
            .expect("morphometry fit must succeed on demo basin");
        assert!(meas.diameter > 0.0 && meas.rim_height > 0.0 && meas.floor_elevation < 0.0);

        // Verify Parquet catalog roundtrip preserves exact `initial_morphometry`
        let sim_dir = state.sim.as_ref().unwrap().config.sim_dir.clone();
        let reopened = Simulation::open(&sim_dir).expect("reopen demo sim");
        let rec_reopened = reopened
            .catalog_craters
            .get(&target_crater.id)
            .expect("crater in reopened catalog");
        assert!(rec_reopened.initial_morphometry.is_some());

        let _ = fs::remove_dir_all(&sim_dir);
    }
}
