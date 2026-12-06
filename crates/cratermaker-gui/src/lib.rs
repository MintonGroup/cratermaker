//! Pure-Rust 3D planetary simulation workbench and GUI for Cratermaker (`iced 0.14` + `wgpu`).

pub mod app;
pub mod camera;
pub mod canvases;
pub mod colormap;
pub mod datasource;
pub mod exporters;
pub mod overlays;
pub mod scene;
pub mod ui_bottom;
pub mod ui_header;
pub mod ui_left;
pub mod ui_right;
pub mod viewport;
pub mod wgpu_renderer;

use camera::{RegionCap, ViewMode, ViewportCamera, spherical_distance_m};
use canvases::{
    BoreholeViewData, CsfdPlotMode, CsfdStats, compute_region_csfd, extract_borehole_from_sim,
};
use colormap::Colormap;
use cratermaker_components::simulation::{
    ManualCraterSpec, ProtectedZoneSpec, RegionShape, RunScheduleSpec, SimCraterRecord, Simulation,
    SimulationConfig, SubsurfaceDepositSpec, SurfaceModelKind,
};
use overlays::{LineVertex, OverlayBuildContext, OverlaySettings, build_overlay_lines};
use scene::{LoadedScene, PresetEntry, RenderMesh, discover_presets};
use std::fs::{self, File};
use std::io::BufWriter;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use viewport::{CapTarget, PolygonTarget};
use wgpu_renderer::{FrameLightingParams, SceneUniforms};

/// Command-line options for `cratermaker-gui`.
#[derive(Debug, Clone, Default)]
pub struct CliOptions {
    pub open_path: Option<PathBuf>,
    pub preset_query: Option<String>,
    pub demo_sim: bool,
    pub list_presets: bool,
    pub screenshot_path: Option<PathBuf>,
    pub ui_screenshot_path: Option<PathBuf>,
    pub width: u32,
    pub height: u32,
    pub mode: Option<ViewMode>,
    pub region: Option<RegionCap>,
    pub colormap: Option<Colormap>,
    pub vertical_exag: Option<f32>,
    pub interval_idx: Option<usize>,
    pub scalar_name: Option<String>,
    pub ui_theme: Option<String>,
}

impl CliOptions {
    pub fn parse_from_env() -> Result<Self, String> {
        let mut opts = Self {
            width: 1440,
            height: 900,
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
                        radius_m: (radius_km * 1_000.0).max(50.0),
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
                "--help" | "-h" => {
                    println!(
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
                         \x20 --size <WxH>                   Screenshot/window dimensions (default: 1440x900)"
                    );
                    std::process::exit(0);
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

/// Clicked surface point summary in the Right Sidebar Inspector.
#[derive(Clone, Copy, Debug)]
pub struct InspectedPoint {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub face_idx: usize,
    pub elevation_m: f64,
    pub scalar_val: f32,
}

/// Core 3D viewer, configuration, simulation, overlay, and Phase 3 inspection state.
pub struct ViewerState {
    pub presets: Vec<PresetEntry>,
    pub selected_preset_idx: Option<usize>,

    pub config: SimulationConfig,
    pub sim: Option<Box<Simulation>>,
    pub grid_locked: bool,

    pub schedule: RunScheduleSpec,
    pub branch_on_run: bool,
    pub live_intra_interval: bool,
    pub manual_crater: ManualCraterSpec,
    pub pending_deposit: SubsurfaceDepositSpec,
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
    pub inspected_borehole: Option<BoreholeViewData>,

    pub custom_region: Option<RegionCap>,
    cap_drag: Option<(CapTarget, (f64, f64))>,
    emote_drag_anchor: Option<(f64, f64)>,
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
    /// Fresh launches (`open_path: None`, `preset_query: None`, `demo_sim: false`) start in
    /// unlocked Moon Setup Preview (`grid_locked = false`) per the approved Cratermaker GUI design.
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

        let mut state = Self {
            presets,
            selected_preset_idx: None,
            config: default_cfg,
            sim: None,
            grid_locked: false,
            schedule: RunScheduleSpec::default(),
            branch_on_run: false,
            live_intra_interval: true,
            manual_crater: ManualCraterSpec {
                lon_deg: 15.0,
                lat_deg: 10.0,
                diameter_m: Some(120_000.0),
                ..ManualCraterSpec::default()
            },
            pending_deposit: SubsurfaceDepositSpec {
                label: "Mare Flow".to_string(),
                material_name: "mare_basalt".to_string(),
                thickness_m: 250.0,
                fragmented: 0.0,
                age_ma: Some(3500.0),
                add_to_surface_elevation: false,
                shape: RegionShape::SphericalCap {
                    lon_deg: 18.0,
                    lat_deg: 14.0,
                    radius_m: 320_000.0,
                },
            },
            pending_zone_max_diam_km: 15.0,
            pending_zone_standoff: 3.0,
            scene: preview_scene,
            camera: ViewportCamera::default(),
            show_scalar_layer: false,
            colormap: Colormap::Cividis,
            auto_scalar_range: true,
            manual_vmin: -4000.0,
            manual_vmax: 4000.0,
            sensing_depth_m: 1.0,
            vertical_exag: 1.0,
            sun_azimuth_deg: 315.0,
            sun_elevation_deg: 35.0,
            hillshade_strength: 1.0,
            ambient_strength: 0.05,
            overlay_settings: OverlaySettings::default(),
            analysis_region: RegionShape::FullDomain,
            csfd_mode: CsfdPlotMode::Cumulative,
            csfd_stats: init_csfd,
            inspected_point: None,
            inspected_crater: None,
            inspected_borehole: None,
            custom_region: None,
            cap_drag: None,
            emote_drag_anchor: None,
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
            // Headless `--screenshot` with no explicit target defaults to `1.2` preset if present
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
            state.custom_region = Some(reg);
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
            if cm == Colormap::MatteGrey {
                state.show_scalar_layer = false;
            } else {
                state.show_scalar_layer = true;
                state.colormap = cm;
            }
        }
        if let Some(ex) = opts.vertical_exag {
            state.vertical_exag = ex.clamp(0.1, 50.0);
        }

        state.rebuild_all();
        Ok(state)
    }

    /// Build a fast, self-contained pure-Rust multi-interval Moon simulation (`--demo-sim`)
    /// with Subsurface stratigraphy, Regional Mare Deposit, Protected Zone, Observed Craters,
    /// Borehole inspection, and CSFD curve populated.
    pub fn initialize_demo_simulation(&mut self) -> Result<(), String> {
        let demo_dir =
            std::env::temp_dir().join(format!("cratermaker_gui_demo_{}", std::process::id()));
        let _ = fs::remove_dir_all(&demo_dir);
        let mut cfg = default_gui_config();
        cfg.sim_dir = demo_dir;
        cfg.surface.grid_level = 5;
        cfg.subsurface.enabled = true;
        cfg.subsurface.initial_regolith_m = 8.0;
        cfg.smallest_crater = Some(130_000.0);
        cfg.production.protected_zones.push(ProtectedZoneSpec {
            lon_deg: -14.0,
            lat_deg: -8.0,
            radius_m: 180_000.0,
            max_diameter_m: 250_000.0,
            standoff_radii: 2.0,
            time_start_ma: None,
            time_end_ma: None,
        });

        let mut sim = Simulation::create(cfg).map_err(|e| e.to_string())?;
        let mare_dep = SubsurfaceDepositSpec {
            label: "Mare Imbrium Flow".to_string(),
            material_name: "mare_basalt".to_string(),
            thickness_m: 450.0,
            fragmented: 0.0,
            age_ma: Some(3600.0),
            add_to_surface_elevation: false,
            shape: RegionShape::SphericalCap {
                lon_deg: 18.0,
                lat_deg: 16.0,
                radius_m: 420_000.0,
            },
        };
        sim.config.subsurface.deposits.push(mare_dep.clone());
        let _ = sim
            .apply_subsurface_deposit(&mare_dep, false)
            .map_err(|e| e.to_string())?;

        let _ = sim
            .populate_interval(3950.0, 3800.0, Some(18), None, None)
            .map_err(|e| e.to_string())?;
        let _ = sim
            .populate_interval(3800.0, 3200.0, Some(12), None, None)
            .map_err(|e| e.to_string())?;
        let _ = sim
            .emplace_crater(
                &ManualCraterSpec {
                    lon_deg: 18.0,
                    lat_deg: 16.0,
                    diameter_m: Some(340_000.0),
                    ..ManualCraterSpec::default()
                },
                true,
            )
            .map_err(|e| e.to_string())?;

        self.attach_simulation(Box::new(sim));
        self.camera.focus_global_on(18.0, 16.0);
        self.inspect_lonlat(22.0, 18.0);
        Ok(())
    }

    /// Attach a live pure-Rust [`Simulation`], locking `Target` & `Surface` and syncing all views.
    pub fn attach_simulation(&mut self, sim: Box<Simulation>) {
        self.config = sim.config.clone();
        self.cached_observed_craters = sim.observed_craters.clone();
        self.cached_emplaced_craters = sim.emplaced_craters.clone();
        self.scene = LoadedScene::from_simulation(&sim, self.sensing_depth_m);
        self.grid_locked = true;
        self.sim = Some(sim);
        self.apply_scene_defaults();
        if let Some(pt) = self.inspected_point
            && let Some(ref s) = self.sim
        {
            self.inspected_borehole = extract_borehole_from_sim(s, pt.face_idx);
        }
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
        if let Some(pt) = self.inspected_point {
            self.inspect_lonlat(pt.lon_deg, pt.lat_deg);
        }
    }

    /// Reset to a fresh unlocked Moon Setup Preview (`New` or `Unlock Target & Surface (Full Regrid)`).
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
        self.inspected_borehole = None;
        self.custom_region = None;
        self.analysis_region = RegionShape::FullDomain;
        self.scene = LoadedScene::from_preview_config(&self.config);
        self.apply_scene_defaults();
        self.rebuild_all();
        self.status_text = format!(
            "Setup mode unlocked — configure Target & Surface, then click 'Build Surface Grid' ({})",
            self.config.sim_dir.display()
        );
    }

    /// Refresh the unlocked preview globe when `Target` or `Surface` parameters change in Setup Mode.
    pub fn refresh_setup_preview(&mut self) {
        if !self.grid_locked && self.sim.is_none() {
            self.scene = LoadedScene::from_preview_config(&self.config);
            if let Some(cap) = self.scene.native_local_cap {
                self.camera.focus_global_on(cap.lon_deg, cap.lat_deg);
            }
            self.rebuild_all();
        }
    }

    fn apply_scene_defaults(&mut self) {
        self.custom_region = None;
        self.cap_drag = None;
        self.emote_drag_anchor = None;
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

        // Default to Cratermaker's uniform `#e0e0e0` diffuse matte grey (`show_scalar_layer = false`),
        // with `Cividis` preselected when the user turns on a scalar layer.
        self.show_scalar_layer = false;
        let sc_name = self.scene.current_scalar_name();
        if sc_name.contains("tbol") || sc_name.contains("temp") {
            self.colormap = Colormap::Inferno;
        } else if sc_name == "surface_albedo" {
            self.colormap = Colormap::LunarGreys;
        } else {
            self.colormap = Colormap::Cividis;
        }
        self.vertical_exag = 1.0;
    }

    pub fn select_preset(&mut self, idx: usize) -> Result<(), String> {
        let Some(preset) = self.presets.get(idx).cloned() else {
            return Err("Invalid preset index".into());
        };
        if let Some(ref path) = preset.path
            && path.is_dir()
            && let Ok(sim) = Simulation::open(path)
        {
            self.selected_preset_idx = Some(idx);
            self.attach_simulation(Box::new(sim));
            return Ok(());
        }

        let scene = LoadedScene::load_preset(&preset)?;
        self.selected_preset_idx = Some(idx);
        self.sim = None;
        self.grid_locked = true;
        self.cached_observed_craters.clear();
        self.cached_emplaced_craters.clear();
        self.inspected_crater = None;
        self.inspected_borehole = None;
        self.scene = scene;
        self.config.target.name = self.scene.body_name.clone();
        self.config.target.radius_m = self.scene.body_radius_m;
        self.apply_scene_defaults();
        self.rebuild_all();
        Ok(())
    }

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
            if let Some(idx) = self
                .presets
                .iter()
                .position(|p| p.path.as_deref() == Some(target_dir))
            {
                self.selected_preset_idx = Some(idx);
            } else {
                let label = format!(
                    "Simulation: {}",
                    target_dir
                        .file_name()
                        .and_then(|s| s.to_str())
                        .unwrap_or("simulation")
                );
                self.presets.insert(
                    0,
                    PresetEntry {
                        label,
                        path: Some(target_dir.to_path_buf()),
                    },
                );
                self.selected_preset_idx = Some(0);
            }
            self.attach_simulation(Box::new(sim));
            return Ok(());
        }

        let scene = LoadedScene::load_path(path)?;
        if let Some(idx) = self
            .presets
            .iter()
            .position(|p| p.path.as_deref() == Some(path))
        {
            self.selected_preset_idx = Some(idx);
        } else {
            let label = format!(
                "Opened: {}",
                path.file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("dataset")
            );
            self.presets.insert(
                0,
                PresetEntry {
                    label,
                    path: Some(path.to_path_buf()),
                },
            );
            self.selected_preset_idx = Some(0);
        }
        self.sim = None;
        self.grid_locked = true;
        self.cached_observed_craters.clear();
        self.cached_emplaced_craters.clear();
        self.inspected_crater = None;
        self.inspected_borehole = None;
        self.scene = scene;
        self.apply_scene_defaults();
        self.rebuild_all();
        Ok(())
    }

    pub fn set_view_mode(&mut self, mode: ViewMode) {
        if self.camera.mode == mode {
            return;
        }
        if mode == ViewMode::Local && self.active_region_cap().is_none() {
            self.custom_region = Some(RegionCap {
                lon_deg: self.camera.global_lon_deg as f64,
                lat_deg: self.camera.global_lat_deg as f64,
                radius_m: (0.14 * self.scene.body_radius_m).max(1_000.0),
            });
            self.camera.reset_active();
        }
        if mode == ViewMode::Global
            && let Some(cap) = self.active_region_cap()
        {
            self.camera.focus_global_on(cap.lon_deg, cap.lat_deg);
        }
        self.camera.mode = mode;
        self.rebuild_all();
    }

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
            self.rebuild_all();
        }
    }

    pub fn set_scalar_index(&mut self, idx: usize) {
        self.show_scalar_layer = true;
        if self.scene.set_scalar_index(idx).is_ok() {
            let sc_name = self.scene.current_scalar_name();
            if sc_name.contains("tbol") || sc_name.contains("temp") {
                self.colormap = Colormap::Inferno;
            } else if sc_name == "surface_albedo" {
                self.colormap = Colormap::LunarGreys;
            } else if self.colormap == Colormap::MatteGrey {
                self.colormap = Colormap::Cividis;
            }
            self.rebuild_mesh();
        } else {
            // Index was already active; ensure scalar visibility is enabled and non-matte LUT selected
            if self.colormap == Colormap::MatteGrey {
                self.colormap = Colormap::Cividis;
            }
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

    pub fn set_sensing_depth(&mut self, depth_m: f64) {
        self.sensing_depth_m = depth_m.clamp(0.01, 5_000.0);
        if let Some(ref sim) = self.sim {
            self.scene.sync_from_simulation(sim, self.sensing_depth_m);
            self.rebuild_mesh();
        }
    }

    pub fn set_vertical_exag(&mut self, exag: f32) {
        let clamped = exag.clamp(0.1, 30.0);
        if (clamped - self.vertical_exag).abs() > 1.0e-4 {
            self.vertical_exag = clamped;
            self.rebuild_all();
        }
    }

    pub fn clear_custom_region(&mut self) {
        self.custom_region = None;
        self.analysis_region = RegionShape::FullDomain;
        if self.scene.native_local_cap.is_none() && self.camera.mode == ViewMode::Local {
            self.camera.mode = ViewMode::Global;
        }
        self.rebuild_all();
    }

    /// Active spherical cap used for Local ENU projection (`custom_region` overrides `scene.native_local_cap`).
    pub fn active_region_cap(&self) -> Option<RegionCap> {
        self.custom_region.or(self.scene.native_local_cap)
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

    /// Inspect surface face, nearest observed crater, and 1D borehole column at `(lon_deg, lat_deg)`.
    pub fn inspect_lonlat(&mut self, lon_deg: f64, lat_deg: f64) {
        let r0 = self.scene.body_radius_m.max(1.0);
        if let Some(ref sim) = self.sim {
            let idx = sim.face_kdtree.query_nearest(lon_deg, lat_deg).max(0) as usize;
            let elev = sim.face_elevation.get(idx).copied().unwrap_or(0.0);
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

        // Find smallest observed crater whose rim encloses `(lon_deg, lat_deg)`
        let mut best_crater: Option<SimCraterRecord> = None;
        for c in &self.cached_observed_craters {
            let (clon, clat) = c.effective_lonlat();
            let rad = 0.5 * c.effective_diameter_m();
            let dist = spherical_distance_m((lon_deg, lat_deg), (clon, clat), r0);
            if dist <= rad * 1.15 {
                let replace = best_crater
                    .as_ref()
                    .is_none_or(|prev| c.effective_diameter_m() < prev.effective_diameter_m());
                if replace {
                    best_crater = Some(c.clone());
                }
            }
        }
        self.inspected_crater = best_crater;
        self.rebuild_overlays();
        self.refresh_status_text();
    }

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

    pub fn update_cap_drag(&mut self, x: f32, y: f32, w: f32, h: f32) -> bool {
        let Some((target, anchor)) = self.cap_drag else {
            return false;
        };
        if let Some(cur) = self.pick_viewport_lonlat(x, y, w, h) {
            let min_r = (0.005 * self.scene.body_radius_m).max(100.0);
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

    pub fn finish_cap_drag(&mut self) -> Option<(CapTarget, RegionCap)> {
        let (target, _) = self.cap_drag.take()?;
        let (cap, _) = self.live_cap_preview.take()?;
        match target {
            CapTarget::AnalysisFocus => {
                self.custom_region = Some(cap);
                self.analysis_region = RegionShape::SphericalCap {
                    lon_deg: cap.lon_deg,
                    lat_deg: cap.lat_deg,
                    radius_m: cap.radius_m,
                };
                self.camera.mode = ViewMode::Local;
                self.camera.reset_active();
                self.rebuild_all();
            }
            CapTarget::SurfaceLocal => {
                if !self.grid_locked {
                    self.config.surface.local_location = (cap.lon_deg, cap.lat_deg);
                    self.config.surface.local_radius = cap.radius_m;
                    if self.config.surface.model == SurfaceModelKind::Icosphere {
                        self.config.surface.model = SurfaceModelKind::HiResLocal;
                    }
                    self.refresh_setup_preview();
                }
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
                self.config.production.protected_zones.push(z);
                if let Some(ref mut sim) = self.sim {
                    sim.config.production.protected_zones.push(z);
                }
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
        }
        Some((target, cap))
    }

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

    pub fn close_polygon(&mut self, target: PolygonTarget) -> Option<RegionShape> {
        if self.live_polygon_vertices.len() < 3 {
            self.live_polygon_vertices.clear();
            self.rebuild_overlays();
            return None;
        }
        let verts = std::mem::take(&mut self.live_polygon_vertices);
        let shape = RegionShape::SphericalPolygon {
            vertices_lonlat: verts,
        };
        match target {
            PolygonTarget::AnalysisRegion => {
                self.analysis_region = shape.clone();
                if let Some((clon, clat, rad)) = shape.bounding_cap(self.scene.body_radius_m) {
                    self.custom_region = Some(RegionCap {
                        lon_deg: clon,
                        lat_deg: clat,
                        radius_m: (rad * 1.18).max(1_000.0),
                    });
                }
                self.rebuild_all();
            }
            PolygonTarget::SubsurfaceDeposit => {
                self.pending_deposit.shape = shape.clone();
                self.rebuild_overlays();
            }
        }
        Some(shape)
    }

    pub fn begin_emplace_drag(&mut self, x: f32, y: f32, w: f32, h: f32) {
        if let Some(ll) = self.pick_viewport_lonlat(x, y, w, h) {
            self.emote_drag_anchor = Some(ll);
            let r_default = 0.5 * self.manual_crater.diameter_m.unwrap_or(25_000.0);
            self.live_cap_preview = Some((
                RegionCap {
                    lon_deg: ll.0,
                    lat_deg: ll.1,
                    radius_m: r_default,
                },
                [1.0, 0.45, 0.25, 0.95],
            ));
            self.rebuild_overlays();
        }
    }

    pub fn update_emplace_drag(&mut self, x: f32, y: f32, w: f32, h: f32) {
        let Some(anchor) = self.emote_drag_anchor else {
            return;
        };
        if let Some(cur) = self.pick_viewport_lonlat(x, y, w, h) {
            let dist = spherical_distance_m(anchor, cur, self.scene.body_radius_m);
            let r = if dist > 0.004 * self.scene.body_radius_m {
                dist
            } else {
                0.5 * self.manual_crater.diameter_m.unwrap_or(25_000.0)
            };
            self.live_cap_preview = Some((
                RegionCap {
                    lon_deg: anchor.0,
                    lat_deg: anchor.1,
                    radius_m: r,
                },
                [1.0, 0.45, 0.25, 0.95],
            ));
            self.rebuild_overlays();
            self.status_text = format!(
                "Emplace Crater at ({:+.1}°, {:+.1}°), D = {:.1} km — release to form crater",
                anchor.0,
                anchor.1,
                2.0 * r * 1e-3
            );
        }
    }

    pub fn finish_emplace_drag(
        &mut self,
        x: f32,
        y: f32,
        w: f32,
        h: f32,
    ) -> Option<ManualCraterSpec> {
        let anchor = self.emote_drag_anchor.take()?;
        let preview = self.live_cap_preview.take();
        let diam_m = if let Some(cur) = self.pick_viewport_lonlat(x, y, w, h) {
            let dist = spherical_distance_m(anchor, cur, self.scene.body_radius_m);
            if dist > 0.006 * self.scene.body_radius_m {
                2.0 * dist
            } else {
                self.manual_crater.diameter_m.unwrap_or(25_000.0)
            }
        } else {
            preview
                .map(|(c, _)| 2.0 * c.radius_m)
                .unwrap_or_else(|| self.manual_crater.diameter_m.unwrap_or(25_000.0))
        };
        self.manual_crater.lon_deg = anchor.0;
        self.manual_crater.lat_deg = anchor.1;
        self.manual_crater.diameter_m = Some(diam_m);
        self.rebuild_overlays();
        Some(self.manual_crater.clone())
    }

    /// Rebuild mesh, 3D vector overlays, CSFD statistics, and status text.
    pub fn rebuild_all(&mut self) {
        self.rebuild_mesh();
        self.recompute_csfd();
        self.rebuild_overlays();
        self.refresh_status_text();
    }

    pub fn rebuild_mesh(&mut self) {
        let mesh =
            self.scene
                .build_render_mesh(self.camera.mode, self.custom_region, self.vertical_exag);
        if self.auto_scalar_range {
            self.manual_vmin = mesh.scalar_min;
            self.manual_vmax = mesh.scalar_max;
        }
        self.cached_mesh = Arc::new(mesh);
        self.mesh_rev = self.mesh_rev.wrapping_add(1);
    }

    pub fn recompute_csfd(&mut self) {
        self.csfd_stats = compute_region_csfd(
            &self.cached_observed_craters,
            &self.analysis_region,
            self.active_region_cap(),
            self.scene.body_radius_m,
            self.csfd_mode,
        );
    }

    pub fn rebuild_overlays(&mut self) {
        let sample_elev = |lon: f64, lat: f64| -> f64 {
            if let Some(ref sim) = self.sim {
                let idx = sim.face_kdtree.query_nearest(lon, lat);
                if idx >= 0 {
                    return sim.face_elevation[idx as usize];
                }
            }
            0.0
        };
        let ctx = OverlayBuildContext {
            mode: self.camera.mode,
            local_cap: self.active_region_cap(),
            body_radius_m: self.scene.body_radius_m,
            vertical_exag: self.vertical_exag,
            mean_elev_m: self.cached_mesh.mean_elev_m,
            settings: &self.overlay_settings,
            observed_craters: &self.cached_observed_craters,
            emplaced_craters: &self.cached_emplaced_craters,
            selected_crater_id: self.inspected_crater.as_ref().map(|c| c.id),
            protected_zones: &self.config.production.protected_zones,
            deposits: &self.config.subsurface.deposits,
            analysis_region: &self.analysis_region,
            live_cap_preview: self.live_cap_preview,
            live_polygon_vertices: &self.live_polygon_vertices,
            cursor_lonlat: self.cursor_lonlat,
            sample_elev: &sample_elev,
        };
        let lines = build_overlay_lines(&ctx);
        self.cached_overlay_lines = Arc::new(lines);
        self.overlay_rev = self.overlay_rev.wrapping_add(1);
    }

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
        let cursor_str = if let Some((lon, lat)) = self.cursor_lonlat {
            format!(" | Cursor ({lon:+.2}°, {lat:+.2}°)")
        } else {
            String::new()
        };
        self.status_text = format!(
            "{} | {} | {} | {} triangles | Elevation [{:.0} m, {:+.0} m] | Observed craters: {}{}",
            self.scene.body_name,
            lock_str,
            mode_str,
            self.cached_mesh.active_faces,
            self.cached_mesh.elev_min_m,
            self.cached_mesh.elev_max_m,
            self.cached_observed_craters.len(),
            cursor_str
        );
    }

    pub fn mesh(&self) -> &Arc<RenderMesh> {
        &self.cached_mesh
    }

    pub fn mesh_revision(&self) -> u64 {
        self.mesh_rev
    }

    pub fn overlay_lines(&self) -> &Arc<Vec<LineVertex>> {
        &self.cached_overlay_lines
    }

    pub fn overlay_revision(&self) -> u64 {
        self.overlay_rev
    }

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

    pub fn build_uniforms(&self, width: f32, height: f32) -> SceneUniforms {
        let aspect = (width.max(1.0)) / (height.max(1.0));
        let params = self.lighting_params();
        SceneUniforms::build(&self.camera, aspect, &self.cached_mesh, &params)
    }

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

    #[test]
    fn all_discovered_vtksz_and_simdir_presets_load_cleanly() {
        let presets = discover_presets();
        assert!(presets.len() >= 10, "expected gallery .vtksz presets");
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
}
