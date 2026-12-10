//! Top-level Iced application state, message routing, keyboard shortcuts (`Cmd/Ctrl+Z`,
//! `Delete`/`Backspace`), floating `Target & Surface Setup` viewport dialog, modal dialogs,
//! async worker polling, and dual-sidebar workbench layout for `cratermaker-gui`.

use crate::camera::{RegionCap, ViewMode};
use crate::datasource::{
    ActiveWorkerHandle, WatchedDirMonitor, WorkerJob, WorkerOutcome, WorkerUpdate,
};
use crate::exporters::{
    CraterExportFormat, SurfaceExportFormat, export_borehole_matplotlib_bundle,
    export_csfd_matplotlib_bundle, export_filtered_craters, export_hpc_bundle,
    export_repro_scripts, export_surface_data,
};
use crate::scene::PresetEntry;
use crate::ui_bottom::{BottomMsg, PlaybackSpeed, build_bottom_dock};
use crate::ui_header::{HpcAction, ResetAction, build_header};
use crate::ui_left::{LeftMsg, RefDiameterChoice, build_left_sidebar, build_target_surface_dialog};
use crate::ui_right::{RightMsg, build_right_sidebar};
use crate::updater::{
    DEFAULT_DOWNLOADS_URL, DownloadState, UpdaterController, launch_installer, open_external_url,
};
use crate::viewport::{
    CapTarget, PolygonTarget, ViewportInteraction, ViewportTool, terrain_viewport,
};
use crate::wgpu_renderer::TerrainGpuRenderer;
use crate::{CliOptions, EmplaceSizeMode, ExecutionMode, ViewerState, save_rgba8_png};
use cratermaker_core::spline::MAX_SPLINE_ORDER;

use cratermaker_core::simulation::{
    RasterApplySpec, RasterTarget, RegionShape, Simulation, SubsurfaceDepositSpec,
    estimate_crater_diameter_m, estimate_projectile_diameter_m, load_quasimc_csv,
};
use cratermaker_core::subsurface::{
    DEFAULT_MATERIAL_ALBEDO, DEFAULT_MATERIAL_CONDUCTIVITY, DEFAULT_MATERIAL_DENSITY, MaterialSpec,
    TransportMode,
};

use iced::keyboard;
use iced::widget::{
    Space, button, center, checkbox, column, container, opaque, progress_bar, row, rule, stack,
    text, text_input,
};
use iced::{Border, Color, Element, Event, Length, Subscription, Task, Theme};
use std::path::PathBuf;
use std::time::{Duration, Instant};

const MIN_MATERIAL_DENSITY_KG_M3: f64 = 100.0;
const DEFAULT_SLURM_CPUS: usize = 64;
const UI_SCREENSHOT_SETTLE_DELAY: Duration = Duration::from_millis(360);
const WATCH_DIR_POLL_INTERVAL: Duration = Duration::from_millis(1200);
const HIGH_RES_EXPORT_WIDTH: u32 = 2560;
const HIGH_RES_EXPORT_HEIGHT: u32 = 1600;
const MODAL_DIALOG_WIDTH: f32 = 470.0;
const MODAL_BACKDROP_ALPHA: f32 = 0.55;
const MIN_PLAYBACK_FPS: f32 = 0.25;

/// User-selectable 2D UI theme (`System` follows OS dark/light mode, or any built-in Iced theme).
#[derive(Clone, Debug, PartialEq)]
pub enum UiThemeChoice {
    /// Follow operating system appearance.
    System,
    /// Explicit built-in Iced [`Theme`].
    Builtin(Theme),
}

impl UiThemeChoice {
    /// Return all selectable UI themes in picker order.
    pub fn all() -> Vec<Self> {
        let mut list = vec![
            Self::System,
            Self::Builtin(Theme::Dark),
            Self::Builtin(Theme::Light),
        ];
        for t in Theme::ALL {
            if *t != Theme::Dark && *t != Theme::Light {
                list.push(Self::Builtin(t.clone()));
            }
        }
        list
    }

    /// Parse a theme name (`"System"`, `"Dark"`, `"Light"`, etc.), falling back to [`Self::System`].
    pub fn from_name(name: &str) -> Self {
        let trimmed = name.trim();
        if trimmed.is_empty()
            || trimmed.eq_ignore_ascii_case("system")
            || trimmed.eq_ignore_ascii_case("auto")
            || trimmed.eq_ignore_ascii_case("default")
        {
            return Self::System;
        }
        for t in Theme::ALL {
            if t.to_string().eq_ignore_ascii_case(trimmed) {
                return Self::Builtin(t.clone());
            }
        }
        Self::System
    }

    /// Convert to an `Option<Theme>` (`None` delegates to Iced's OS theme detection).
    pub fn to_iced_theme(&self) -> Option<Theme> {
        match self {
            Self::System => None,
            Self::Builtin(t) => Some(t.clone()),
        }
    }
}

impl std::fmt::Display for UiThemeChoice {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::System => f.write_str("System"),
            Self::Builtin(t) => write!(f, "{t}"),
        }
    }
}

fn load_window_icon() -> Option<iced::window::Icon> {
    const ICON_PNG: &[u8] = include_bytes!("../assets/icon-64.png");
    let decoder = png::Decoder::new(std::io::Cursor::new(ICON_PNG));
    let mut reader = decoder.read_info().ok()?;
    let mut buf = vec![0u8; reader.output_buffer_size()];
    let info = reader.next_frame(&mut buf).ok()?;
    if info.color_type != png::ColorType::Rgba {
        return None;
    }
    buf.truncate(info.buffer_size());
    iced::window::icon::from_rgba(buf, info.width, info.height).ok()
}

/// Run the interactive Iced GUI window.
pub fn run_gui(cli: CliOptions) -> Result<(), String> {
    let win_w = cli.width as f32;
    let win_h = cli.height as f32;
    iced::application(
        move || CratermakerApp::boot(cli.clone()),
        CratermakerApp::update,
        CratermakerApp::view,
    )
    .title(CratermakerApp::title)
    .subscription(CratermakerApp::subscription)
    .theme(CratermakerApp::theme)
    .window(iced::window::Settings {
        size: iced::Size::new(win_w, win_h),
        icon: load_window_icon(),
        ..Default::default()
    })
    .centered()
    .run()
    .map_err(|e| e.to_string())
}

/// String buffers backing numeric/text inputs so typing decimals (`"12."`) or scientific notation
/// (`"7.6e6"`) never strips intermediate keystrokes.
#[derive(Clone, Debug, Default)]
pub struct FormTextBuffers {
    pub target_radius_km: String,
    pub target_mass_kg: String,
    pub target_density: String,

    pub surface_pix_m: String,
    pub surface_local_lon: String,
    pub surface_local_lat: String,
    pub surface_local_rad_km: String,
    pub surface_super_scale: String,
    pub surface_arb_faces: String,
    pub dem_url: String,
    pub superdomain_dem: String,

    pub raster_source: String,
    pub raster_name: String,
    pub raster_long_name: String,
    pub raster_units: String,

    pub sub_init_regolith: String,
    pub sub_sec_mixing: String,
    pub sub_max_layers: String,
    pub new_mat_name: String,
    pub new_mat_density: String,
    pub new_mat_albedo: String,
    pub dep_thickness_m: String,
    pub dep_fragmented: String,
    pub dep_age_ma: String,

    pub count_cutoff: String,
    pub count_shard: String,

    pub proj_velocity: String,
    pub proj_angle: String,
    pub proj_direction: String,
    pub proj_density: String,

    pub scal_k1: String,
    pub scal_mu: String,
    pub scal_ybar: String,
    pub scal_simple_enl: String,
    pub scal_complex_enl: String,
    pub scal_final_exp: String,

    pub prod_version: String,
    pub prod_pl_n1: String,
    pub prod_pl_slope: String,
    pub smallest_crater_m: String,
    pub largest_crater_m: String,
    pub zone_max_diam_km: String,
    pub zone_standoff: String,

    pub morph_fe: String,
    pub morph_soften: String,
    pub morph_deg_factor: String,
    pub morph_deg_rb: String,
    pub morph_deg_psi_1: String,
    pub morph_deg_psi_2: String,
    pub morph_deg_delta: String,

    // Emplace mode inputs
    pub manual_diam_km: String,
    pub manual_velocity_kms: String,
    pub manual_angle: String,
    pub manual_direction: String,
    pub manual_lon: String,
    pub manual_lat: String,

    // Populate mode inputs
    pub pop_custom_d_km: String,
    pub pop_n_val: String,
    pub pop_time_start: String,
    pub pop_time_end: String,

    // Run mode inputs
    pub sched_time_start: String,
    pub sched_time_end: String,
    pub sched_d_ref_km: String,
    pub sched_n_start: String,
    pub sched_n_end: String,
    pub sched_ninterval: String,
    pub sched_time_interval: String,
    pub seed_str: String,

    pub manual_vmin: String,
    pub manual_vmax: String,
}

impl FormTextBuffers {
    /// Synchronize all form string buffers from `v`.
    pub fn sync_from_viewer(&mut self, v: &ViewerState) {
        let c = &v.config;
        self.target_radius_km = format!("{:.2}", c.target.radius_m * 1e-3);
        self.target_mass_kg = format!("{:.4e}", c.target.mass_kg);
        self.target_density = format!("{:.1}", c.target.target_density);

        self.surface_pix_m = format!("{:.1}", c.surface.pix);
        self.surface_local_lon = format!("{:.2}", c.surface.local_location.0);
        self.surface_local_lat = format!("{:.2}", c.surface.local_location.1);
        self.surface_local_rad_km = format!("{:.1}", c.surface.local_radius * 1e-3);
        self.surface_super_scale = format!("{:.1}", c.surface.superdomain_scale_factor);
        self.surface_arb_faces = format!("{}", c.surface.arbitrary_n_face);
        self.superdomain_dem = c.surface.superdomain_dem_file.clone().unwrap_or_default();

        self.sub_init_regolith = format!("{:.2}", c.subsurface.initial_regolith_m);
        self.sub_sec_mixing = format!("{:.2}", c.subsurface.secondary_mixing_factor);
        self.sub_max_layers = format!("{}", c.subsurface.max_layers_per_face);
        if self.new_mat_name.is_empty() {
            self.new_mat_name = "ejecta_unit".to_string();
            self.new_mat_density = format!("{DEFAULT_MATERIAL_DENSITY:.0}");
            self.new_mat_albedo = format!("{DEFAULT_MATERIAL_ALBEDO:.2}");
        }
        self.dep_thickness_m = format!("{:.1}", v.pending_deposit.thickness_m);
        self.dep_fragmented = format!("{:.2}", v.pending_deposit.fragmented);
        self.dep_age_ma = v
            .pending_deposit
            .age_ma
            .map(|a| format!("{a:.1}"))
            .unwrap_or_default();

        self.count_cutoff = format!("{:.4}", c.counting.d_over_d_cutoff);
        self.count_shard = format!("{}", c.counting.shard_size);

        let vel = if c.projectile.monte_carlo {
            c.projectile.mean_velocity
        } else {
            c.projectile.velocity
        };
        self.proj_velocity = format!("{vel:.0}");
        self.proj_angle = format!("{:.1}", c.projectile.angle_deg);
        self.proj_direction = format!("{:.1}", c.projectile.direction_deg);
        self.proj_density = format!("{:.0}", c.projectile.density);

        self.scal_k1 = format!("{:.3}", c.scaling.k1);
        self.scal_mu = format!("{:.3}", c.scaling.mu);
        self.scal_ybar = format!("{:.2e}", c.scaling.ybar);
        self.scal_simple_enl = format!("{:.2}", c.scaling.simple_enlargement);
        self.scal_complex_enl = format!("{:.2}", c.scaling.complex_enlargement);
        self.scal_final_exp = format!("{:.2}", c.scaling.final_exp);

        self.prod_version = c.production.version.clone();
        self.prod_pl_n1 = format!("{:.2e}", c.production.powerlaw_n1);
        self.prod_pl_slope = format!("{:.2}", c.production.powerlaw_slope);
        self.smallest_crater_m = c
            .smallest_crater
            .map(|d| format!("{d:.1}"))
            .unwrap_or_default();
        self.largest_crater_m = c
            .largest_crater
            .map(|d| format!("{d:.1}"))
            .unwrap_or_default();
        self.zone_max_diam_km = format!("{:.1}", v.pending_zone_max_diam_km);
        self.zone_standoff = format!("{:.1}", v.pending_zone_standoff);

        self.morph_fe = format!("{:.1}", c.morphology.fe);
        self.morph_soften = format!("{:.2}", c.morphology.ejecta_soften_factor);
        self.morph_deg_factor = format!("{:.2}", c.morphology.deg_factor);
        self.morph_deg_rb = format!("{:.1}", c.morphology.deg_rb);
        self.morph_deg_psi_1 = format!("{:.2}", c.morphology.deg_psi_1);
        self.morph_deg_psi_2 = format!("{:.2}", c.morphology.deg_psi_2);
        self.morph_deg_delta = format!("{:.2}", c.morphology.deg_delta);

        let size_m = match v.emplace_size_mode {
            EmplaceSizeMode::Crater => v.manual_crater.diameter_m.unwrap_or(25_000.0),
            EmplaceSizeMode::Projectile => v.manual_crater.projectile_diameter_m.unwrap_or(1_500.0),
        };
        self.manual_diam_km = format!("{:.3}", size_m * 1e-3);
        self.manual_velocity_kms =
            format!("{:.2}", v.manual_crater.velocity_m_s.unwrap_or(vel) * 1e-3);
        self.manual_angle = format!(
            "{:.1}",
            v.manual_crater.angle_deg.unwrap_or(c.projectile.angle_deg)
        );
        self.manual_direction = format!(
            "{:.1}",
            v.manual_crater
                .direction_deg
                .unwrap_or(c.projectile.direction_deg)
        );
        self.manual_lon = format!("{:.2}", v.manual_crater.lon_deg);
        self.manual_lat = format!("{:.2}", v.manual_crater.lat_deg);

        self.pop_custom_d_km = format!("{:.2}", v.populate_spec.d_ref_m * 1e-3);
        self.pop_n_val = format!("{:.1}", v.populate_spec.n_per_1e6km2);
        self.pop_time_start = format!("{:.1}", v.populate_spec.time_start_ma);
        self.pop_time_end = format!("{:.1}", v.populate_spec.time_end_ma);

        self.sched_time_start = format!("{:.1}", v.schedule.time_start_ma);
        self.sched_time_end = format!("{:.1}", v.schedule.time_end_ma);
        self.sched_d_ref_km = format!("{:.2}", v.schedule.d_ref_m * 1e-3);
        self.sched_n_start = format!("{:.1}", v.schedule.n_start_per_1e6km2);
        self.sched_n_end = format!("{:.1}", v.schedule.n_end_per_1e6km2);
        self.sched_ninterval = format!("{}", v.schedule.ninterval);
        self.sched_time_interval = format!("{:.1}", v.schedule.time_interval_ma);
        self.seed_str = c.seed.map(|s| s.to_string()).unwrap_or_default();

        self.manual_vmin = format!("{:.2}", v.manual_vmin);
        self.manual_vmax = format!("{:.2}", v.manual_vmax);
    }
}

/// Modal dialog overlays rendered over the entire window.
#[derive(Clone, Debug)]
pub enum ModalState {
    ConfirmResetKeepGrid,
    ConfirmOverwriteFutureIntervals {
        from_interval: i64,
        intervals: Vec<(f64, f64)>,
        track_chronology: bool,
    },
    ExportHpcBundle {
        account: String,
        partition: String,
        cpus: String,
        walltime: String,
    },
    WatchSimDir {
        local_dir: String,
        remote_rsync: String,
    },
    UpdateDialog,
}

/// Top-level message enum routed through [`CratermakerApp::update`].
#[derive(Debug, Clone)]
pub enum Message {
    ToggleLeftSidebar,
    ToggleRightSidebar,
    ThemeSelected(UiThemeChoice),
    NewSimulation,
    OpenSurfaceSetupDialog,
    CloseSurfaceSetupDialog,
    OpenDatasetDialog,
    OpenDatasetPicked(Option<PathBuf>),
    SetSimDirDialog,
    SetSimDirPicked(Option<PathBuf>),
    PresetSelected(PresetEntry),
    HpcActionSelected(HpcAction),
    ResetActionSelected(ResetAction),

    SetViewportTool(ViewportTool),
    CloseActivePolygon(PolygonTarget),
    CreateLocalViewFromSelection,
    ResetToDefaultView,
    DeleteSelectedItems,
    ClearSelection,
    UndoAction,
    EscapePressed,
    SetViewMode(ViewMode),
    ResetCamera,
    ShiftChanged(bool),
    Viewport(ViewportInteraction),

    Left(LeftMsg),
    Right(RightMsg),
    Bottom(BottomMsg),

    DemFilesPicked(Vec<PathBuf>),
    RasterFilePicked(Option<PathBuf>),
    QuasiMcFilePicked(Option<PathBuf>),
    ExportFilePicked {
        path: Option<PathBuf>,
        kind: ExportDialogKind,
    },
    ExportFolderPicked {
        dir: Option<PathBuf>,
        kind: FolderExportKind,
    },

    // Modal interactions
    CloseModal,
    ConfirmKeepGridResetNow,
    ConfirmOverwriteAndRun {
        intervals: Vec<(f64, f64)>,
        track_chronology: bool,
    },
    BranchAndRunInstead {
        intervals: Vec<(f64, f64)>,
        track_chronology: bool,
    },
    BranchFolderPicked {
        dir: Option<PathBuf>,
        intervals: Vec<(f64, f64)>,
        track_chronology: bool,
    },
    HpcModalAccount(String),
    HpcModalPartition(String),
    HpcModalCpus(String),
    HpcModalWalltime(String),
    HpcModalChooseFolder,
    WatchModalLocalInput(String),
    WatchModalBrowseLocal,
    WatchModalLocalPicked(Option<PathBuf>),
    WatchModalRemoteInput(String),
    WatchModalStart,

    // Application updates (`Option 1`)
    OpenUpdateDialog,
    CheckForUpdatesNow,
    ToggleAutoCheckUpdates(bool),
    DismissAvailableUpdate,
    StartUpdateDownload,
    LaunchVerifiedInstallerAndQuit,
    OpenExternalUrl(String),

    // Worker & directory watcher tick
    CancelActiveWorker,
    PollBackgroundTick,

    // Automated UI screenshot capture
    WindowOpened(iced::window::Id),
    TriggerUiScreenshot(iced::window::Id),
    UiScreenshotCaptured(iced::window::Screenshot),
}

/// File-save dialog target category.
#[derive(Debug, Clone, Copy)]
pub enum ExportDialogKind {
    Craters(CraterExportFormat),
    Surface(SurfaceExportFormat),
    ScreenshotPng,
    CsfdScript,
    BoreholeScript,
}

/// Folder-picker export target category.
#[derive(Debug, Clone)]
pub enum FolderExportKind {
    ReproScripts,
    HpcBundle {
        account: String,
        partition: String,
        cpus: usize,
        walltime: String,
    },
}

/// Root Iced application owning [`ViewerState`], form text buffers, modal dialogs, and worker state.
pub struct CratermakerApp {
    pub viewer: ViewerState,
    pub inputs: FormTextBuffers,
    pub ui_theme: UiThemeChoice,
    pub left_open: bool,
    pub right_open: bool,
    pub left_top_expanded: bool,
    pub left_bottom_expanded: bool,
    /// Floating `Target & Surface Setup` dialog over the central 3D viewport.
    pub show_surface_setup: bool,
    pub pop_d_choice: RefDiameterChoice,
    pub run_d_choice: RefDiameterChoice,
    pub active_tool: ViewportTool,
    pub shift_held: bool,
    pub playback_playing: bool,
    pub playback_speed: PlaybackSpeed,
    pub playback_loop: bool,
    last_playback_step: Instant,
    pub worker: Option<ActiveWorkerHandle>,
    pub worker_progress_frac: f32,
    pub watch_monitor: Option<WatchedDirMonitor>,
    last_watch_poll: Instant,
    pub updater: UpdaterController,
    pub active_modal: Option<ModalState>,
    ui_screenshot_path: Option<PathBuf>,
}

impl CratermakerApp {
    /// Boot the application from parsed [`CliOptions`].
    pub fn boot(cli: CliOptions) -> (Self, Task<Message>) {
        let ui_screenshot_path = cli.ui_screenshot_path.clone();
        let ui_theme = cli
            .ui_theme
            .as_deref()
            .map(UiThemeChoice::from_name)
            .unwrap_or(UiThemeChoice::System);
        let viewer = ViewerState::from_cli(&cli).unwrap_or_else(|err| {
            let mut fallback =
                ViewerState::from_cli(&CliOptions::default()).expect("fallback viewer state");
            fallback.status_text = format!("Warning: {err}");
            fallback
        });
        let show_surface_setup = !viewer.grid_locked;
        let pop_d_choice = RefDiameterChoice::from_meters(viewer.populate_spec.d_ref_m);
        let run_d_choice = RefDiameterChoice::from_meters(viewer.schedule.d_ref_m);
        let mut inputs = FormTextBuffers::default();
        inputs.sync_from_viewer(&viewer);
        let updater = UpdaterController::new(ui_screenshot_path.is_none());
        (
            Self {
                viewer,
                inputs,
                ui_theme,
                left_open: true,
                right_open: true,
                left_top_expanded: true,
                left_bottom_expanded: true,
                show_surface_setup,
                pop_d_choice,
                run_d_choice,
                active_tool: ViewportTool::Navigate,
                shift_held: false,
                playback_playing: false,
                playback_speed: PlaybackSpeed::Fps2,
                playback_loop: false,
                last_playback_step: Instant::now(),
                worker: None,
                worker_progress_frac: 0.0,
                watch_monitor: None,
                last_watch_poll: Instant::now(),
                updater,
                active_modal: None,
                ui_screenshot_path,
            },
            Task::none(),
        )
    }

    /// Dynamic window title string.
    pub fn title(&self) -> String {
        format!("Cratermaker — {}", self.viewer.scene.title)
    }

    /// Active Iced UI [`Theme`] (`None` follows OS theme).
    pub fn theme(&self) -> Option<Theme> {
        self.ui_theme.to_iced_theme()
    }

    /// Keyboard, animation frame, and window event subscriptions.
    pub fn subscription(&self) -> Subscription<Message> {
        let mut subs = Vec::new();
        subs.push(iced::event::listen_with(|event, status, _id| match event {
            Event::Keyboard(keyboard::Event::ModifiersChanged(mods)) => {
                Some(Message::ShiftChanged(mods.shift()))
            }
            Event::Keyboard(keyboard::Event::KeyPressed { key, modifiers, .. })
                if status == iced::event::Status::Ignored =>
            {
                match key {
                    keyboard::Key::Named(
                        keyboard::key::Named::Delete | keyboard::key::Named::Backspace,
                    ) => Some(Message::DeleteSelectedItems),
                    keyboard::Key::Named(keyboard::key::Named::Escape) => {
                        Some(Message::EscapePressed)
                    }
                    keyboard::Key::Character(ch)
                        if modifiers.command() && ch.eq_ignore_ascii_case("z") =>
                    {
                        Some(Message::UndoAction)
                    }
                    _ => None,
                }
            }
            _ => None,
        }));

        if self.worker.is_some()
            || self.watch_monitor.is_some()
            || self.playback_playing
            || self.updater.is_busy()
        {
            subs.push(iced::window::frames().map(|_| Message::PollBackgroundTick));
        }

        if self.ui_screenshot_path.is_some() {
            subs.push(iced::window::open_events().map(Message::WindowOpened));
        }
        Subscription::batch(subs)
    }

    /// Process a single [`Message`] and return any follow-up async [`Task`].
    pub fn update(&mut self, msg: Message) -> Task<Message> {
        match msg {
            Message::ToggleLeftSidebar => {
                self.left_open = !self.left_open;
            }
            Message::ToggleRightSidebar => {
                self.right_open = !self.right_open;
            }
            Message::ThemeSelected(choice) => {
                self.ui_theme = choice;
            }
            Message::NewSimulation => {
                self.playback_playing = false;
                self.watch_monitor = None;
                self.active_tool = ViewportTool::Navigate;
                self.viewer.show_emplace_cursor = false;
                self.viewer.reset_to_unlocked_preview(false);
                self.show_surface_setup = true;
                self.inputs.sync_from_viewer(&self.viewer);
            }
            Message::OpenSurfaceSetupDialog => {
                self.playback_playing = false;
                self.show_surface_setup = true;
            }
            Message::CloseSurfaceSetupDialog => {
                if self.viewer.grid_locked {
                    self.show_surface_setup = false;
                    if self.active_tool == ViewportTool::DrawCap(CapTarget::SurfaceLocal) {
                        self.active_tool = ViewportTool::Navigate;
                    }
                }
            }
            Message::OpenDatasetDialog => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Open Cratermaker Simulation Directory or Scene")
                            .pick_folder()
                            .or_else(|| {
                                rfd::FileDialog::new()
                                    .add_filter("Cratermaker / VTK.js", &["vtksz", "yaml"])
                                    .pick_file()
                            })
                    },
                    Message::OpenDatasetPicked,
                );
            }
            Message::OpenDatasetPicked(Some(path)) => {
                self.playback_playing = false;
                self.watch_monitor = None;
                if self.worker.is_none() {
                    self.worker_progress_frac = 0.1;
                    self.viewer.status_text = format!("Opening {}...", path.display());
                    self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::OpenDataset(path)));
                }
            }
            Message::OpenDatasetPicked(None) => {}
            Message::SetSimDirDialog => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Select Target Simulation Directory")
                            .pick_folder()
                    },
                    Message::SetSimDirPicked,
                );
            }
            Message::SetSimDirPicked(Some(dir)) => {
                self.viewer.config.sim_dir = dir.clone();
                self.viewer.status_text = format!("Simulation directory set to {}", dir.display());
            }
            Message::SetSimDirPicked(None) => {}
            Message::PresetSelected(entry) => {
                self.playback_playing = false;
                self.watch_monitor = None;
                if let Some(idx) = self.viewer.presets.iter().position(|p| p == &entry) {
                    if let Err(e) = self.viewer.select_preset(idx) {
                        self.viewer.status_text = format!("Load error: {e}");
                    } else {
                        self.show_surface_setup = false;
                        self.inputs.sync_from_viewer(&self.viewer);
                    }
                }
            }
            Message::HpcActionSelected(act) => match act {
                HpcAction::ExportBundle => {
                    self.active_modal = Some(ModalState::ExportHpcBundle {
                        account: "standby".to_string(),
                        partition: "cpu".to_string(),
                        cpus: "64".to_string(),
                        walltime: "04:00:00".to_string(),
                    });
                }
                HpcAction::WatchSimDir => {
                    self.active_modal = Some(ModalState::WatchSimDir {
                        local_dir: self.viewer.config.sim_dir.display().to_string(),
                        remote_rsync: String::new(),
                    });
                }
                HpcAction::StopWatching => {
                    self.watch_monitor = None;
                    self.viewer.status_text = "Stopped watching simulation directory.".into();
                }
            },
            Message::ResetActionSelected(act) => match act {
                ResetAction::KeepGrid => {
                    if self.viewer.sim.is_some() {
                        self.active_modal = Some(ModalState::ConfirmResetKeepGrid);
                    } else {
                        self.viewer.status_text =
                            "No active simulation data to reset (already in Setup/Static mode)."
                                .into();
                    }
                }
                ResetAction::RebuildSurface => {
                    self.playback_playing = false;
                    self.show_surface_setup = true;
                }
            },
            Message::SetViewportTool(tool) => {
                self.active_tool = tool;
                self.viewer.show_emplace_cursor = tool == ViewportTool::EmplaceCrater;
                self.viewer.live_polygon_vertices.clear();
                self.viewer.live_cap_preview = None;
                self.viewer.select_marquee_rect = None;
                self.viewer.rebuild_overlays();
                self.viewer.status_text = match tool {
                    ViewportTool::Navigate => {
                        "Navigate mode (hand cursor): Left-drag to rotate, Right-drag to pan, Scroll to zoom."
                            .into()
                    }
                    ViewportTool::Select => {
                        "Select mode (arrow cursor): Click or drag a selection box over caps, polygons, craters, boreholes, or faces."
                            .into()
                    }
                    ViewportTool::DrawCap(t) => format!(
                        "{}: click center and drag outward on the 3D surface.",
                        t.label()
                    ),
                    ViewportTool::DrawPolygon(t) => format!(
                        "{}: click vertices on the 3D surface; double-click or press 'Close Polygon' to finish.",
                        t.label()
                    ),
                    ViewportTool::EmplaceCrater => {
                        "Emplace circle pointer: move to position • click-drag to resize diameter • scroll wheel for velocity • single-click to emplace (+1 interval)."
                            .into()
                    }
                };
            }
            Message::CloseActivePolygon(target) => {
                if self.viewer.close_polygon(target).is_some() {
                    self.active_tool = match target {
                        PolygonTarget::AnalysisRegion => ViewportTool::Select,
                        PolygonTarget::SubsurfaceDeposit | PolygonTarget::RasterRegion => {
                            ViewportTool::Navigate
                        }
                    };
                    self.inputs.sync_from_viewer(&self.viewer);
                }
            }
            Message::CreateLocalViewFromSelection => {
                if let Some(cap) = self.viewer.selected_cap() {
                    self.viewer.create_local_view_from_cap(cap);
                }
            }
            Message::ResetToDefaultView => {
                self.viewer.reset_to_default_view();
            }
            Message::DeleteSelectedItems => {
                self.viewer.delete_selected_items();
            }
            Message::ClearSelection => {
                self.viewer.clear_selection();
            }
            Message::UndoAction => {
                self.viewer.undo_last_action();
                self.inputs.sync_from_viewer(&self.viewer);
            }
            Message::EscapePressed => {
                if let Some(ref w) = self.worker {
                    w.request_cancel();
                    self.viewer.status_text = format!("Cancelling ({})...", w.label);
                } else if !self.viewer.live_polygon_vertices.is_empty() {
                    self.viewer.live_polygon_vertices.clear();
                    self.viewer.rebuild_overlays();
                } else if self.viewer.select_marquee_rect.is_some() {
                    self.viewer.select_marquee_rect = None;
                } else if self.show_surface_setup && self.viewer.grid_locked {
                    self.show_surface_setup = false;
                } else if !self.viewer.selected_items.is_empty() {
                    self.viewer.selected_items.clear();
                    self.viewer.rebuild_overlays();
                }
            }
            Message::SetViewMode(mode) => {
                self.viewer.set_view_mode(mode);
            }
            Message::ResetCamera => {
                self.viewer.camera.reset_active();
            }
            Message::ShiftChanged(shift) => {
                self.shift_held = shift;
            }
            Message::Viewport(vp) => {
                self.handle_viewport_interaction(vp);
            }
            Message::Left(lmsg) => {
                return self.handle_left_msg(lmsg);
            }
            Message::Right(rmsg) => {
                return self.handle_right_msg(rmsg);
            }
            Message::Bottom(bmsg) => {
                return self.handle_bottom_msg(bmsg);
            }
            Message::DemFilesPicked(paths) => {
                if !paths.is_empty() {
                    self.add_dem_sources(paths.iter().map(|p| p.display().to_string()).collect());
                }
            }
            Message::RasterFilePicked(Some(path)) => {
                self.inputs.raster_source = path.display().to_string();
            }
            Message::RasterFilePicked(None) => {}
            Message::QuasiMcFilePicked(Some(path)) => {
                match load_quasimc_csv(
                    &path,
                    self.viewer.config.production.d_conversion_factor,
                    self.viewer.config.production.n_conversion_factor,
                ) {
                    Ok(entries) => {
                        let count = entries.len();
                        self.viewer.config.production.quasimc_file =
                            Some(path.display().to_string());
                        self.viewer.config.production.quasimc_craters = entries.clone();
                        if let Some(ref mut sim) = self.viewer.sim {
                            sim.config.production.quasimc_file = Some(path.display().to_string());
                            sim.config.production.quasimc_craters = entries;
                        }
                        self.viewer.status_text = format!(
                            "Loaded {count} Quasi-Monte Carlo craters from {}",
                            path.display()
                        );
                    }
                    Err(e) => {
                        self.viewer.status_text = format!("Quasi-Monte Carlo CSV error: {e}");
                    }
                }
            }
            Message::QuasiMcFilePicked(None) => {}
            Message::ExportFilePicked {
                path: Some(path),
                kind,
            } => {
                self.execute_file_export(&path, kind);
            }
            Message::ExportFilePicked { path: None, .. } => {}
            Message::ExportFolderPicked {
                dir: Some(dir),
                kind,
            } => {
                self.execute_folder_export(&dir, kind);
            }
            Message::ExportFolderPicked { dir: None, .. } => {}

            // ---- Modals ----
            Message::CloseModal => {
                self.active_modal = None;
            }
            Message::ConfirmKeepGridResetNow => {
                self.active_modal = None;
                if let Some(ref mut sim) = self.viewer.sim {
                    match sim.reset_keep_grid() {
                        Ok(()) => {
                            self.viewer.sync_after_sim_mutation();
                            self.inputs.sync_from_viewer(&self.viewer);
                            self.viewer.status_text =
                                "Reset craters & history back to Interval 0 (mesh preserved)."
                                    .into();
                        }
                        Err(e) => {
                            self.viewer.status_text = format!("Reset error: {e}");
                        }
                    }
                }
            }
            Message::ConfirmOverwriteAndRun {
                intervals,
                track_chronology,
            } => {
                self.active_modal = None;
                self.launch_intervals_on_current_sim(intervals, track_chronology);
            }
            Message::BranchAndRunInstead {
                intervals,
                track_chronology,
            } => {
                self.active_modal = None;
                self.viewer.branch_on_run = true;
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Choose Empty Folder for Branched Simulation Directory")
                            .pick_folder()
                    },
                    move |dir| Message::BranchFolderPicked {
                        dir,
                        intervals,
                        track_chronology,
                    },
                );
            }
            Message::BranchFolderPicked {
                dir: Some(new_dir),
                intervals,
                track_chronology,
            } => {
                if let Some(ref mut sim) = self.viewer.sim {
                    let cur_iv = sim.config.interval;
                    match sim.branch_to_dir(cur_iv, &new_dir) {
                        Ok(branched) => {
                            self.viewer.attach_simulation(Box::new(branched));
                            self.inputs.sync_from_viewer(&self.viewer);
                            self.launch_intervals_on_current_sim(intervals, track_chronology);
                        }
                        Err(e) => {
                            self.viewer.status_text = format!("Branch failed: {e}");
                        }
                    }
                }
            }
            Message::BranchFolderPicked { dir: None, .. } => {}

            Message::HpcModalAccount(v) => {
                if let Some(ModalState::ExportHpcBundle { account, .. }) = &mut self.active_modal {
                    *account = v;
                }
            }
            Message::HpcModalPartition(v) => {
                if let Some(ModalState::ExportHpcBundle { partition, .. }) = &mut self.active_modal
                {
                    *partition = v;
                }
            }
            Message::HpcModalCpus(v) => {
                if let Some(ModalState::ExportHpcBundle { cpus, .. }) = &mut self.active_modal {
                    *cpus = v;
                }
            }
            Message::HpcModalWalltime(v) => {
                if let Some(ModalState::ExportHpcBundle { walltime, .. }) = &mut self.active_modal {
                    *walltime = v;
                }
            }
            Message::HpcModalChooseFolder => {
                if let Some(ModalState::ExportHpcBundle {
                    account,
                    partition,
                    cpus,
                    walltime,
                }) = self.active_modal.take()
                {
                    let n_cpus = cpus
                        .trim()
                        .parse::<usize>()
                        .unwrap_or(DEFAULT_SLURM_CPUS)
                        .max(1);
                    let kind = FolderExportKind::HpcBundle {
                        account,
                        partition,
                        cpus: n_cpus,
                        walltime,
                    };
                    return Task::perform(
                        async {
                            rfd::FileDialog::new()
                                .set_title("Select Output Folder for HPC SLURM Bundle")
                                .pick_folder()
                        },
                        move |dir| Message::ExportFolderPicked { dir, kind },
                    );
                }
            }

            Message::WatchModalLocalInput(v) => {
                if let Some(ModalState::WatchSimDir { local_dir, .. }) = &mut self.active_modal {
                    *local_dir = v;
                }
            }
            Message::WatchModalBrowseLocal => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Select Watched Local or SSHFS Simulation Directory")
                            .pick_folder()
                    },
                    Message::WatchModalLocalPicked,
                );
            }
            Message::WatchModalLocalPicked(Some(p)) => {
                if let Some(ModalState::WatchSimDir { local_dir, .. }) = &mut self.active_modal {
                    *local_dir = p.display().to_string();
                }
            }
            Message::WatchModalLocalPicked(None) => {}
            Message::WatchModalRemoteInput(v) => {
                if let Some(ModalState::WatchSimDir { remote_rsync, .. }) = &mut self.active_modal {
                    *remote_rsync = v;
                }
            }
            Message::WatchModalStart => {
                if let Some(ModalState::WatchSimDir {
                    local_dir,
                    remote_rsync,
                }) = self.active_modal.take()
                {
                    let path = PathBuf::from(local_dir.trim());
                    let rem = (!remote_rsync.trim().is_empty()).then_some(remote_rsync);
                    let mut mon = WatchedDirMonitor::new(path.clone(), rem);
                    let _ = mon.check_for_updates();
                    if path.is_dir() {
                        let _ = self.viewer.open_external_path(&path);
                        self.show_surface_setup = false;
                        self.inputs.sync_from_viewer(&self.viewer);
                    }
                    self.watch_monitor = Some(mon);
                    self.viewer.status_text =
                        format!("Watching {} for new HPC intervals...", path.display());
                }
            }

            Message::OpenUpdateDialog => {
                self.active_modal = Some(ModalState::UpdateDialog);
                if self.updater.available_update.is_none() && !self.updater.is_busy() {
                    self.updater.start_check(true);
                }
            }
            Message::CheckForUpdatesNow => {
                self.updater.start_check(true);
            }
            Message::ToggleAutoCheckUpdates(enabled) => {
                self.updater.set_auto_check(enabled);
            }
            Message::DismissAvailableUpdate => {
                self.updater.dismiss_current_update();
                self.active_modal = None;
            }
            Message::StartUpdateDownload => {
                self.updater.start_download();
            }
            Message::LaunchVerifiedInstallerAndQuit => {
                if let DownloadState::Verified(ref path) = self.updater.download {
                    match launch_installer(path) {
                        Ok(()) => {
                            return iced::exit();
                        }
                        Err(err) => {
                            self.updater.download = DownloadState::Failed(err);
                        }
                    }
                }
            }
            Message::OpenExternalUrl(url) => {
                if let Err(err) = open_external_url(&url) {
                    self.viewer.status_text = format!("Browser launch error: {err}");
                }
            }

            Message::CancelActiveWorker => {
                if let Some(ref w) = self.worker {
                    w.request_cancel();
                    self.viewer.status_text = format!("Cancelling ({})...", w.label);
                }
            }

            Message::PollBackgroundTick => {
                self.poll_background_state();
            }

            Message::WindowOpened(id) => {
                if self.ui_screenshot_path.is_some() {
                    return Task::perform(
                        async move {
                            std::thread::sleep(UI_SCREENSHOT_SETTLE_DELAY);
                            id
                        },
                        Message::TriggerUiScreenshot,
                    );
                }
            }
            Message::TriggerUiScreenshot(id) => {
                return iced::window::screenshot(id).map(Message::UiScreenshotCaptured);
            }
            Message::UiScreenshotCaptured(shot) => {
                if let Some(out) = self.ui_screenshot_path.take() {
                    let _ = save_rgba8_png(&out, shot.size.width, shot.size.height, &shot.rgba);
                    println!(
                        "[cratermaker-gui] Captured full UI window ({}x{}) -> {}",
                        shot.size.width,
                        shot.size.height,
                        out.display()
                    );
                }
                return iced::exit();
            }
        }
        Task::none()
    }

    fn handle_viewport_interaction(&mut self, vp: ViewportInteraction) {
        match vp {
            ViewportInteraction::Orbit { dx, dy, height } => {
                self.viewer.camera.orbit_drag(dx, dy, height);
            }
            ViewportInteraction::Pan { dx, dy, height } => {
                self.viewer.camera.pan_drag(dx, dy, height);
            }
            ViewportInteraction::Zoom(lines) => {
                self.viewer.camera.zoom(lines);
            }
            ViewportInteraction::Hover { x, y, w, h } => {
                let picked = self.viewer.pick_viewport_lonlat(x, y, w, h);
                self.viewer.cursor_lonlat = picked;
                if self.active_tool == ViewportTool::EmplaceCrater {
                    if let Some((lon, lat)) = picked {
                        self.viewer.manual_crater.lon_deg = lon;
                        self.viewer.manual_crater.lat_deg = lat;
                        self.inputs.manual_lon = format!("{lon:.2}");
                        self.inputs.manual_lat = format!("{lat:.2}");
                    }
                    self.viewer.rebuild_overlays();
                } else if !self.viewer.live_polygon_vertices.is_empty() {
                    self.viewer.rebuild_overlays();
                }
                self.viewer.refresh_status_text();
            }
            ViewportInteraction::SelectClick {
                x,
                y,
                w,
                h,
                additive,
            } => {
                self.viewer.select_at_screen(x, y, w, h, additive);
            }
            ViewportInteraction::SelectBoxMove {
                start_x,
                start_y,
                cur_x,
                cur_y,
            } => {
                self.viewer.select_marquee_rect = Some((start_x, start_y, cur_x, cur_y));
            }
            ViewportInteraction::SelectBoxEnd {
                start_x,
                start_y,
                end_x,
                end_y,
                w,
                h,
                additive,
            } => {
                self.viewer
                    .select_in_screen_box(start_x, start_y, end_x, end_y, w, h, additive);
            }
            ViewportInteraction::CapDragStart { target, x, y, w, h } => {
                self.viewer.begin_cap_drag(target, x, y, w, h);
            }
            ViewportInteraction::CapDragMove { x, y, w, h } => {
                self.viewer.update_cap_drag(x, y, w, h);
            }
            ViewportInteraction::CapDragEnd { .. } => {
                if let Some((target, _)) = self.viewer.finish_cap_drag() {
                    self.active_tool = match target {
                        CapTarget::AnalysisFocus | CapTarget::ProtectedZone => ViewportTool::Select,
                        CapTarget::SurfaceLocal
                        | CapTarget::SubsurfaceDeposit
                        | CapTarget::RasterRegion => ViewportTool::Navigate,
                    };
                    self.viewer.show_emplace_cursor = false;
                    self.inputs.sync_from_viewer(&self.viewer);
                }
            }
            ViewportInteraction::PolygonVertexClick { x, y, w, h, .. } => {
                self.viewer.add_polygon_vertex(x, y, w, h);
            }
            ViewportInteraction::PolygonClose { target } => {
                if self.viewer.close_polygon(target).is_some() {
                    self.active_tool = match target {
                        PolygonTarget::AnalysisRegion => ViewportTool::Select,
                        PolygonTarget::SubsurfaceDeposit | PolygonTarget::RasterRegion => {
                            ViewportTool::Navigate
                        }
                    };
                    self.inputs.sync_from_viewer(&self.viewer);
                }
            }
            ViewportInteraction::EmplacePress { x, y, w, h } => {
                self.viewer.begin_emplace_press(x, y, w, h);
            }
            ViewportInteraction::EmplaceDragDiameter { x, y, dx, dy, w, h } => {
                self.viewer.drag_emplace_diameter(x, y, dx, dy, w, h);
                let size_m = match self.viewer.emplace_size_mode {
                    EmplaceSizeMode::Crater => {
                        self.viewer.manual_crater.diameter_m.unwrap_or(25_000.0)
                    }
                    EmplaceSizeMode::Projectile => self
                        .viewer
                        .manual_crater
                        .projectile_diameter_m
                        .unwrap_or(1_500.0),
                };
                self.inputs.manual_diam_km = format!("{:.3}", size_m * 1e-3);
            }
            ViewportInteraction::EmplaceDragFinish => {
                self.viewer.finish_emplace_drag_only();
            }
            ViewportInteraction::EmplaceSingleClick { x, y, w, h } => {
                if let Some((lon, lat)) = self.viewer.pick_viewport_lonlat(x, y, w, h) {
                    self.viewer.manual_crater.lon_deg = lon;
                    self.viewer.manual_crater.lat_deg = lat;
                    self.inputs.manual_lon = format!("{lon:.2}");
                    self.inputs.manual_lat = format!("{lat:.2}");
                    let spec = self.viewer.manual_crater.clone();
                    self.emplace_manual_crater_spec(&spec);
                }
            }
            ViewportInteraction::EmplaceVelocityScroll(lines) => {
                self.viewer.scroll_emplace_velocity(lines);
                if let Some(v_ms) = self.viewer.manual_crater.velocity_m_s {
                    self.inputs.manual_velocity_kms = format!("{:.2}", v_ms * 1e-3);
                }
            }
        }
    }

    fn handle_left_msg(&mut self, msg: LeftMsg) -> Task<Message> {
        match msg {
            LeftMsg::ToggleTopCard => {
                self.left_top_expanded = !self.left_top_expanded;
            }
            LeftMsg::ToggleBottomCard => {
                self.left_bottom_expanded = !self.left_bottom_expanded;
            }
            LeftMsg::TargetBodySelected(name) => {
                if name != "Custom" {
                    self.viewer.config.apply_target_defaults(&name);
                } else {
                    self.viewer.config.target.name = "Custom".to_string();
                }
                self.viewer.refresh_setup_preview();
                self.inputs.sync_from_viewer(&self.viewer);
            }
            LeftMsg::TargetRadiusKmInput(s) => {
                self.inputs.target_radius_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.01
                {
                    self.viewer.config.target.radius_m = v * 1_000.0;
                    self.viewer.refresh_setup_preview();
                }
            }
            LeftMsg::TargetMassKgInput(s) => {
                self.inputs.target_mass_kg = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 1.0
                {
                    self.viewer.config.target.mass_kg = v;
                }
            }
            LeftMsg::TargetMaterialSelected(mat) => {
                self.viewer.config.apply_material_preset(&mat);
                self.inputs.sync_from_viewer(&self.viewer);
            }
            LeftMsg::TargetTransitionSelected(tr) => {
                self.viewer.config.target.transition_scale_type = tr;
            }
            LeftMsg::TargetDensityInput(s) => {
                self.inputs.target_density = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 10.0
                {
                    self.viewer.config.target.target_density = v;
                }
            }
            LeftMsg::SurfaceModelSelected(m) => {
                self.viewer.config.surface.model = m;
                self.viewer.refresh_setup_preview();
            }
            LeftMsg::SurfaceGridLevelChanged(gl) => {
                self.viewer.config.surface.grid_level = (gl.round() as usize).clamp(1, 12);
                self.viewer.refresh_setup_preview();
            }
            LeftMsg::SurfacePixInput(s) => {
                self.inputs.surface_pix_m = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.1
                {
                    self.viewer.config.surface.pix = v;
                    self.viewer.clear_auto_dem_sources();
                }
            }
            LeftMsg::SurfaceLocalLonInput(s) => {
                self.inputs.surface_local_lon = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.config.surface.local_location.0 = v.clamp(-180.0, 180.0);
                    self.viewer.refresh_setup_preview();
                }
            }
            LeftMsg::SurfaceLocalLatInput(s) => {
                self.inputs.surface_local_lat = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.config.surface.local_location.1 = v.clamp(-90.0, 90.0);
                    self.viewer.refresh_setup_preview();
                }
            }
            LeftMsg::SurfaceLocalRadiusKmInput(s) => {
                self.inputs.surface_local_rad_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.05
                {
                    self.viewer.config.surface.local_radius = v * 1_000.0;
                    self.viewer.refresh_setup_preview();
                }
            }
            LeftMsg::SurfaceSuperdomainScaleInput(s) => {
                self.inputs.surface_super_scale = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.config.surface.superdomain_scale_factor = v;
                    self.viewer.clear_auto_dem_sources();
                }
            }
            LeftMsg::SurfaceArbitraryFacesInput(s) => {
                self.inputs.surface_arb_faces = s.clone();
                if let Ok(v) = s.trim().parse::<usize>()
                    && v >= 12
                {
                    self.viewer.config.surface.arbitrary_n_face = v;
                }
            }
            LeftMsg::AddDemDialog => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Select DEM Raster(s) (GeoTIFF, PDS3, PDS4, ISIS3)")
                            .add_filter(
                                "Planetary Rasters",
                                &["tif", "tiff", "img", "lbl", "xml", "cub", "vrt", "nc"],
                            )
                            .pick_files()
                            .unwrap_or_default()
                    },
                    Message::DemFilesPicked,
                );
            }
            LeftMsg::ClearDemFiles => {
                self.viewer.config.surface.dem_files.clear();
                self.viewer.dem_files_auto = false;
            }
            LeftMsg::RemoveDemFile(i) => {
                let files = &mut self.viewer.config.surface.dem_files;
                if i < files.len() {
                    files.remove(i);
                }
                self.viewer.dem_files_auto = false;
            }
            LeftMsg::DemUrlInput(s) => {
                self.inputs.dem_url = s;
            }
            LeftMsg::AddDemUrl => {
                let url = self.inputs.dem_url.trim().to_string();
                if !url.is_empty() {
                    self.add_dem_sources(vec![url]);
                    self.inputs.dem_url.clear();
                }
            }
            LeftMsg::SuperdomainDemInput(s) => {
                let t = s.trim();
                self.viewer.config.surface.superdomain_dem_file =
                    (!t.is_empty()).then(|| t.to_string());
                self.viewer.superdomain_dem_auto = false;
                self.inputs.superdomain_dem = s;
            }
            LeftMsg::RasterSourceInput(s) => {
                self.inputs.raster_source = s;
            }
            LeftMsg::BrowseRaster => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Select a Raster (GeoTIFF, PDS3, PDS4, ISIS3)")
                            .add_filter(
                                "Planetary Rasters",
                                &["tif", "tiff", "img", "lbl", "xml", "cub", "vrt", "nc"],
                            )
                            .pick_file()
                    },
                    Message::RasterFilePicked,
                );
            }
            LeftMsg::RasterToDataLayer(to_data) => {
                let pr = &mut self.viewer.pending_raster;
                if pr.to_data_layer != to_data {
                    pr.to_data_layer = to_data;
                    // The Python package's defaults: bilinear for elevation, nearest for data.
                    pr.resampling_order = if to_data { 0 } else { 1 };
                }
            }
            LeftMsg::RasterNameInput(s) => {
                self.inputs.raster_name = s;
            }
            LeftMsg::RasterLongNameInput(s) => {
                self.inputs.raster_long_name = s;
            }
            LeftMsg::RasterUnitsInput(s) => {
                self.inputs.raster_units = s;
            }
            LeftMsg::RasterOrderSelected(order) => {
                self.viewer.pending_raster.resampling_order = order.min(MAX_SPLINE_ORDER);
            }
            LeftMsg::RasterOverwriteToggled(b) => {
                self.viewer.pending_raster.overwrite = b;
            }
            LeftMsg::RasterRegionLocal => {
                self.viewer.pending_raster.region = RegionShape::LocalRegion;
            }
            LeftMsg::RasterRegionWhole => {
                self.viewer.pending_raster.region = RegionShape::FullDomain;
            }
            LeftMsg::ApplyRaster => {
                self.apply_pending_raster();
            }
            LeftMsg::BuildSurfaceGrid => {
                if self.worker.is_none() {
                    self.watch_monitor = None;
                    self.viewer.note_dem_sources_left_to_engine();
                    let cfg = self.viewer.config.clone();
                    self.worker_progress_frac = 0.02;
                    self.viewer.status_text = format!(
                        "Building {} {} mesh in {}...",
                        cfg.target.name,
                        cfg.surface.model,
                        cfg.sim_dir.display()
                    );
                    self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::BuildGrid(Box::new(
                        cfg,
                    ))));
                }
            }
            LeftMsg::ToggleSubsurface(en) => {
                self.set_config_and_sim(|c| c.subsurface.enabled = en);
            }
            LeftMsg::TransportModeSelected(s) => {
                let tm = if s == "well_mixed" {
                    TransportMode::WellMixed
                } else {
                    TransportMode::InvertedStratigraphy
                };
                self.set_config_and_sim(|c| c.subsurface.transport_mode = tm);
            }
            LeftMsg::InitialRegolithInput(s) => {
                self.inputs.sub_init_regolith = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.config.subsurface.initial_regolith_m = v;
                }
            }
            LeftMsg::SecondaryMixingInput(s) => {
                self.inputs.sub_sec_mixing = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.set_config_and_sim(|c| c.subsurface.secondary_mixing_factor = v);
                }
            }
            LeftMsg::MaxLayersInput(s) => {
                self.inputs.sub_max_layers = s.clone();
                if let Ok(v) = s.trim().parse::<usize>()
                    && v >= 2
                {
                    self.set_config_and_sim(|c| c.subsurface.max_layers_per_face = v);
                }
            }
            LeftMsg::NewMaterialNameInput(s) => self.inputs.new_mat_name = s,
            LeftMsg::NewMaterialDensityInput(s) => self.inputs.new_mat_density = s,
            LeftMsg::NewMaterialAlbedoInput(s) => self.inputs.new_mat_albedo = s,
            LeftMsg::AddMaterial => {
                let name = self.inputs.new_mat_name.trim().to_string();
                if !name.is_empty()
                    && !self
                        .viewer
                        .config
                        .subsurface
                        .materials
                        .iter()
                        .any(|m| m.name.eq_ignore_ascii_case(&name))
                {
                    let rho = self
                        .inputs
                        .new_mat_density
                        .trim()
                        .parse::<f64>()
                        .unwrap_or(DEFAULT_MATERIAL_DENSITY)
                        .max(MIN_MATERIAL_DENSITY_KG_M3);
                    let alb = self
                        .inputs
                        .new_mat_albedo
                        .trim()
                        .parse::<f64>()
                        .unwrap_or(DEFAULT_MATERIAL_ALBEDO)
                        .clamp(0.0, 1.0);
                    let spec = MaterialSpec {
                        name: name.clone(),
                        bulk_density: rho,
                        conductivity: DEFAULT_MATERIAL_CONDUCTIVITY,
                        albedo: alb,
                        flow: false,
                        track_age: false,
                    };
                    self.viewer.config.subsurface.materials.push(spec.clone());
                    self.viewer.pending_deposit.material_name = name;
                    if let Some(ref mut sim) = self.viewer.sim {
                        sim.config.subsurface.materials.push(spec.clone());
                        if let Some(ref mut stack) = sim.composition {
                            let _ = stack.add_material(spec);
                        }
                        self.viewer.sync_after_sim_mutation();
                    }
                }
            }
            LeftMsg::DepositMaterialSelected(m) => {
                self.viewer.pending_deposit.material_name = m;
            }
            LeftMsg::DepositThicknessInput(s) => {
                self.inputs.dep_thickness_m = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.pending_deposit.thickness_m = v;
                }
            }
            LeftMsg::DepositFragmentedInput(s) => {
                self.inputs.dep_fragmented = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.pending_deposit.fragmented = v.clamp(0.0, 1.0);
                }
            }
            LeftMsg::DepositAgeInput(s) => {
                self.inputs.dep_age_ma = s.clone();
                self.viewer.pending_deposit.age_ma = s.trim().parse::<f64>().ok();
            }
            LeftMsg::DepositAddElevToggled(b) => {
                self.viewer.pending_deposit.add_to_surface_elevation = b;
            }
            LeftMsg::ApplyUniformDeposit => {
                let mut dep = self.viewer.pending_deposit.clone();
                dep.shape = RegionShape::FullDomain;
                self.apply_deposit_spec(dep);
            }
            LeftMsg::ApplyShapedDeposit => {
                let dep = self.viewer.pending_deposit.clone();
                self.apply_deposit_spec(dep);
            }
            LeftMsg::ToggleCounting(b) => {
                self.set_config_and_sim(|c| c.counting.enabled = b);
            }
            LeftMsg::ToggleSaveObserved(b) => {
                self.set_config_and_sim(|c| c.counting.save_observed = b);
            }
            LeftMsg::ToggleSaveEmplaced(b) => {
                self.set_config_and_sim(|c| c.counting.save_emplaced = b);
            }
            LeftMsg::ToggleCountSuperdomain(b) => {
                self.set_config_and_sim(|c| c.counting.count_superdomain = b);
            }
            LeftMsg::CutoffInput(s) => {
                self.inputs.count_cutoff = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.counting.d_over_d_cutoff = v);
                }
            }
            LeftMsg::ShardSizeInput(s) => {
                self.inputs.count_shard = s.clone();
                if let Ok(v) = s.trim().parse::<usize>()
                    && v >= 1
                {
                    self.set_config_and_sim(|c| c.counting.shard_size = v);
                }
            }
            LeftMsg::ProjectileModelSelected(m) => {
                self.set_config_and_sim(|c| c.set_projectile_population(m));
                self.viewer.manual_crater.velocity_m_s =
                    Some(self.viewer.config.projectile.mean_velocity);
                self.inputs.sync_from_viewer(&self.viewer);
                self.viewer.rebuild_overlays();
            }
            LeftMsg::ProjectileMonteCarloToggled(b) => {
                self.set_config_and_sim(|c| c.projectile.monte_carlo = b);
            }
            LeftMsg::ProjectileVelocityInput(s) => {
                self.inputs.proj_velocity = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 10.0
                {
                    self.set_config_and_sim(|c| {
                        c.projectile.mean_velocity = v;
                        c.projectile.velocity = v;
                    });
                }
            }
            LeftMsg::ProjectileAngleInput(s) => {
                self.inputs.proj_angle = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.set_config_and_sim(|c| c.projectile.angle_deg = v.clamp(1.0, 90.0));
                }
            }
            LeftMsg::ProjectileDirectionInput(s) => {
                self.inputs.proj_direction = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.set_config_and_sim(|c| c.projectile.direction_deg = v.rem_euclid(360.0));
                }
            }
            LeftMsg::ProjectileDensityInput(s) => {
                self.inputs.proj_density = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 50.0
                {
                    self.set_config_and_sim(|c| c.projectile.density = v);
                }
            }
            LeftMsg::ScalingModelSelected(m) => {
                self.set_config_and_sim(|c| c.set_scaling_model(m));
                self.inputs.sync_from_viewer(&self.viewer);
                self.viewer.rebuild_overlays();
            }
            LeftMsg::ScalingMaterialSelected(mat) => {
                self.set_config_and_sim(|c| c.apply_material_preset(&mat));
                self.inputs.sync_from_viewer(&self.viewer);
                self.viewer.rebuild_overlays();
            }
            LeftMsg::ScalingK1Input(s) => {
                self.inputs.scal_k1 = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.k1 = v);
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ScalingMuInput(s) => {
                self.inputs.scal_mu = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.mu = v);
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ScalingYbarInput(s) => {
                self.inputs.scal_ybar = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.ybar = v);
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ScalingSimpleEnlInput(s) => {
                self.inputs.scal_simple_enl = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.1
                {
                    self.set_config_and_sim(|c| c.scaling.simple_enlargement = v);
                }
            }
            LeftMsg::ScalingComplexEnlInput(s) => {
                self.inputs.scal_complex_enl = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.1
                {
                    self.set_config_and_sim(|c| c.scaling.complex_enlargement = v);
                }
            }
            LeftMsg::ScalingFinalExpInput(s) => {
                self.inputs.scal_final_exp = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.final_exp = v);
                }
            }
            LeftMsg::ProductionModelSelected(m) => {
                self.set_config_and_sim(|c| c.production.model = m);
            }
            LeftMsg::ProductionVersionInput(s) => {
                self.inputs.prod_version = s.clone();
                self.set_config_and_sim(|c| c.production.version = s.clone());
            }
            LeftMsg::ProductionZahnleCaseSelected(s) => {
                self.set_config_and_sim(|c| c.production.zahnle_case = s.clone());
            }
            LeftMsg::ProductionDecayToggled(b) => {
                self.set_config_and_sim(|c| c.production.decay = b);
            }
            LeftMsg::ProductionPowerlawN1Input(s) => {
                self.inputs.prod_pl_n1 = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.production.powerlaw_n1 = v);
                }
            }
            LeftMsg::ProductionPowerlawSlopeInput(s) => {
                self.inputs.prod_pl_slope = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.set_config_and_sim(|c| c.production.powerlaw_slope = v);
                }
            }
            LeftMsg::SmallestCraterInput(s) => {
                self.inputs.smallest_crater_m = s.clone();
                let parsed = s.trim().parse::<f64>().ok().filter(|&v| v > 0.0);
                self.set_config_and_sim(|c| c.smallest_crater = parsed);
            }
            LeftMsg::LargestCraterInput(s) => {
                self.inputs.largest_crater_m = s.clone();
                let parsed = s.trim().parse::<f64>().ok().filter(|&v| v > 0.0);
                self.set_config_and_sim(|c| c.largest_crater = parsed);
            }
            LeftMsg::LoadQuasiMcDialog => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Load Quasi-Monte Carlo Craters CSV")
                            .add_filter("CSV", &["csv"])
                            .pick_file()
                    },
                    Message::QuasiMcFilePicked,
                );
            }
            LeftMsg::ClearQuasiMc => {
                self.set_config_and_sim(|c| {
                    c.production.quasimc_file = None;
                    c.production.quasimc_craters.clear();
                });
                self.viewer.status_text = "Cleared Quasi-Monte Carlo crater list.".into();
            }
            LeftMsg::ZoneMaxDiamKmInput(s) => {
                self.inputs.zone_max_diam_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.pending_zone_max_diam_km = v;
                }
            }
            LeftMsg::ZoneStandoffInput(s) => {
                self.inputs.zone_standoff = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 1.0
                {
                    self.viewer.pending_zone_standoff = v;
                }
            }
            LeftMsg::ClearProtectedZones => {
                self.set_config_and_sim(|c| c.production.protected_zones.clear());
                self.viewer.rebuild_overlays();
            }
            LeftMsg::MorphologyModelSelected(m) => {
                self.set_config_and_sim(|c| c.morphology.model = m);
            }
            LeftMsg::RayModelSelected(m) => {
                self.set_config_and_sim(|c| {
                    let defaults = cratermaker_core::morphology::basicmoon::RayParams::for_model(m);
                    c.morphology.ray_model = m;
                    c.morphology.ray_nmax = defaults.nmax;
                    c.morphology.ray_npatt = defaults.npatt;
                    c.morphology.ray_reduction = defaults.reduction;
                    c.morphology.ray_p = defaults.p;
                    c.morphology.ray_q = defaults.q;
                });
            }
            LeftMsg::ToggleRays(b) => {
                self.set_config_and_sim(|c| c.morphology.do_rays = b);
            }
            LeftMsg::ToggleSlopeCollapse(b) => {
                self.set_config_and_sim(|c| c.morphology.do_slope_collapse = b);
            }
            LeftMsg::ToggleSubpixelDeg(b) => {
                self.set_config_and_sim(|c| c.morphology.do_subpixel_degradation = b);
            }
            LeftMsg::ToggleConserveVolume(b) => {
                self.set_config_and_sim(|c| c.morphology.conserve_volume = b);
            }
            LeftMsg::MorphFeInput(s) => {
                self.inputs.morph_fe = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 1.0
                {
                    self.set_config_and_sim(|c| c.morphology.fe = v);
                }
            }
            LeftMsg::MorphEjectaSoftenInput(s) => {
                self.inputs.morph_soften = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.set_config_and_sim(|c| c.morphology.ejecta_soften_factor = v);
                }
            }
            LeftMsg::MorphDegFactorInput(s) => {
                self.inputs.morph_deg_factor = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v.is_finite()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.morphology.deg_factor = v);
                }
            }
            LeftMsg::MorphDegRbInput(s) => {
                self.inputs.morph_deg_rb = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v.is_finite()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.morphology.deg_rb = v);
                }
            }
            LeftMsg::MorphDegPsi1Input(s) => {
                self.inputs.morph_deg_psi_1 = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v.is_finite()
                {
                    self.set_config_and_sim(|c| c.morphology.deg_psi_1 = v);
                }
            }
            LeftMsg::MorphDegPsi2Input(s) => {
                self.inputs.morph_deg_psi_2 = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v.is_finite()
                {
                    self.set_config_and_sim(|c| c.morphology.deg_psi_2 = v);
                }
            }
            LeftMsg::MorphDegDeltaInput(s) => {
                self.inputs.morph_deg_delta = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v.is_finite()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.morphology.deg_delta = v);
                }
            }
            LeftMsg::ToggleRegEjecta(b) => {
                self.set_config_and_sim(|c| c.morphology.regolith_ejecta = b);
            }
            LeftMsg::ToggleRegBreccia(b) => {
                self.set_config_and_sim(|c| c.morphology.regolith_breccia_lens = b);
            }
            LeftMsg::ToggleRegDiffusion(b) => {
                self.set_config_and_sim(|c| c.morphology.regolith_diffusion = b);
            }
            LeftMsg::ToggleRegSlope(b) => {
                self.set_config_and_sim(|c| c.morphology.regolith_slope_collapse = b);
            }

            // ---- 3-Way Slider Toggle (`Emplace` | `Populate` | `Run`) ----
            LeftMsg::ExecutionModeSelected(mode) => {
                self.viewer.execution_mode = mode;
                if mode == ExecutionMode::Emplace {
                    self.active_tool = ViewportTool::EmplaceCrater;
                    self.viewer.show_emplace_cursor = true;
                    self.viewer.status_text =
                        "Emplace active: position circle over surface • drag to resize • scroll wheel for velocity • click or press ● to emplace (+1 interval)."
                            .into();
                } else {
                    self.viewer.show_emplace_cursor = false;
                    if self.active_tool == ViewportTool::EmplaceCrater {
                        self.active_tool = ViewportTool::Navigate;
                    }
                }
                self.viewer.rebuild_overlays();
            }

            LeftMsg::EmplaceSizeModeSelected(sm) => {
                if self.viewer.emplace_size_mode != sm {
                    let cur_crater_d =
                        estimate_crater_diameter_m(&self.viewer.config, &self.viewer.manual_crater);
                    self.viewer.emplace_size_mode = sm;
                    match sm {
                        EmplaceSizeMode::Crater => {
                            self.viewer.manual_crater.diameter_m = Some(cur_crater_d);
                            self.viewer.manual_crater.projectile_diameter_m = None;
                            self.inputs.manual_diam_km = format!("{:.3}", cur_crater_d * 1e-3);
                        }
                        EmplaceSizeMode::Projectile => {
                            let pd = estimate_projectile_diameter_m(
                                &self.viewer.config,
                                cur_crater_d,
                                &self.viewer.manual_crater,
                            );
                            self.viewer.manual_crater.projectile_diameter_m = Some(pd);
                            self.viewer.manual_crater.diameter_m = None;
                            self.inputs.manual_diam_km = format!("{:.3}", pd * 1e-3);
                        }
                    }
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ManualDiamKmInput(s) => {
                self.inputs.manual_diam_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 1.0e-5
                {
                    let m = v * 1_000.0;
                    match self.viewer.emplace_size_mode {
                        EmplaceSizeMode::Crater => {
                            self.viewer.manual_crater.diameter_m = Some(m);
                            self.viewer.manual_crater.projectile_diameter_m = None;
                        }
                        EmplaceSizeMode::Projectile => {
                            self.viewer.manual_crater.projectile_diameter_m = Some(m);
                            self.viewer.manual_crater.diameter_m = None;
                        }
                    }
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ManualVelocityKmsInput(s) => {
                self.inputs.manual_velocity_kms = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.05
                {
                    self.viewer.manual_crater.velocity_m_s = Some(v * 1_000.0);
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ManualAngleInput(s) => {
                self.inputs.manual_angle = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.manual_crater.angle_deg = Some(v.clamp(1.0, 90.0));
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ManualDirectionInput(s) => {
                self.inputs.manual_direction = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.manual_crater.direction_deg = Some(v.rem_euclid(360.0));
                }
            }
            LeftMsg::ManualLonInput(s) => {
                self.inputs.manual_lon = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.manual_crater.lon_deg = v.clamp(-180.0, 180.0);
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ManualLatInput(s) => {
                self.inputs.manual_lat = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.manual_crater.lat_deg = v.clamp(-90.0, 90.0);
                    self.viewer.rebuild_overlays();
                }
            }
            LeftMsg::ManualMorphOverrideSelected(s) => {
                self.viewer.manual_crater.morphology_override = (s != "auto").then_some(s);
                self.viewer.rebuild_overlays();
            }
            LeftMsg::EmplaceManualNow => {
                self.playback_playing = false;
                let spec = self.viewer.manual_crater.clone();
                self.emplace_manual_crater_spec(&spec);
            }

            // ---- Populate Mode ----
            LeftMsg::PopulateModeSelected(m) => {
                self.viewer.populate_spec.mode = m;
            }
            LeftMsg::PopulateDChoiceSelected(ch) => {
                self.pop_d_choice = ch;
                if let Some(d_m) = ch.meters() {
                    self.viewer.populate_spec.d_ref_m = d_m;
                    self.inputs.pop_custom_d_km = format!("{:.2}", d_m * 1e-3);
                }
            }
            LeftMsg::PopulateCustomDKmInput(s) => {
                self.inputs.pop_custom_d_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.populate_spec.d_ref_m = v * 1_000.0;
                }
            }
            LeftMsg::PopulateNInput(s) => {
                self.inputs.pop_n_val = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.populate_spec.n_per_1e6km2 = v;
                }
            }
            LeftMsg::PopulateTimeStartInput(s) => {
                self.inputs.pop_time_start = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.populate_spec.time_start_ma = v;
                }
            }
            LeftMsg::PopulateTimeEndInput(s) => {
                self.inputs.pop_time_end = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.populate_spec.time_end_ma = v;
                }
            }
            LeftMsg::ExecutePopulateNow => {
                self.playback_playing = false;
                if self.worker.is_some() {
                    return Task::none();
                }
                let model = match self.viewer.config.production.build_model(
                    &self.viewer.config.target.name,
                    self.viewer.config.target.radius_m,
                ) {
                    Ok(m) => m,
                    Err(e) => {
                        self.viewer.status_text = format!("Production error: {e}");
                        return Task::none();
                    }
                };
                match self.viewer.populate_spec.resolve_time_span(&model) {
                    Ok((t0, t1)) => {
                        return self.prepare_interval_execution(vec![(t0, t1)], false);
                    }
                    Err(e) => {
                        self.viewer.status_text = format!("Populate error: {e}");
                    }
                }
            }

            // ---- Run Mode ----
            LeftMsg::RunnerModeSelected(m) => {
                self.viewer.schedule.mode = m;
            }
            LeftMsg::RunnerSubdivisionSelected(sub) => {
                self.viewer.schedule.subdivision = sub;
            }
            LeftMsg::RunnerDChoiceSelected(ch) => {
                self.run_d_choice = ch;
                if let Some(d_m) = ch.meters() {
                    self.viewer.schedule.d_ref_m = d_m;
                    self.inputs.sched_d_ref_km = format!("{:.2}", d_m * 1e-3);
                }
            }
            LeftMsg::RunnerCustomDKmInput(s) => {
                self.inputs.sched_d_ref_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.schedule.d_ref_m = v * 1_000.0;
                }
            }
            LeftMsg::RunnerTimeStartInput(s) => {
                self.inputs.sched_time_start = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.schedule.time_start_ma = v;
                }
            }
            LeftMsg::RunnerTimeEndInput(s) => {
                self.inputs.sched_time_end = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.schedule.time_end_ma = v;
                }
            }
            LeftMsg::RunnerNStartInput(s) => {
                self.inputs.sched_n_start = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.schedule.n_start_per_1e6km2 = v;
                }
            }
            LeftMsg::RunnerNEndInput(s) => {
                self.inputs.sched_n_end = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.viewer.schedule.n_end_per_1e6km2 = v;
                }
            }
            LeftMsg::RunnerNIntervalInput(s) => {
                self.inputs.sched_ninterval = s.clone();
                if let Ok(v) = s.trim().parse::<usize>()
                    && v >= 1
                {
                    self.viewer.schedule.ninterval = v;
                }
            }
            LeftMsg::RunnerTimeIntervalInput(s) => {
                self.inputs.sched_time_interval = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.schedule.time_interval_ma = v;
                }
            }
            LeftMsg::RunnerSeedInput(s) => {
                self.inputs.seed_str = s.clone();
                let seed = s.trim().parse::<u64>().ok();
                self.set_config_and_sim(|c| c.seed = seed);
            }
            LeftMsg::RunnerToggleBranch(b) => {
                self.viewer.branch_on_run = b;
            }
            LeftMsg::RunnerToggleLiveIntra(b) => {
                self.viewer.live_intra_interval = b;
            }
            LeftMsg::StartRunNow => {
                self.playback_playing = false;
                if self.worker.is_some() {
                    return Task::none();
                }
                match self.resolve_requested_intervals() {
                    Ok(intervals) => return self.prepare_interval_execution(intervals, true),
                    Err(e) => self.viewer.status_text = format!("Schedule error: {e}"),
                }
            }
            LeftMsg::PauseSimulation => {
                if let Some(ref w) = self.worker {
                    w.request_pause();
                    self.viewer.status_text =
                        "Pausing simulation — retaining current craters & state in memory..."
                            .into();
                }
            }
            LeftMsg::ResumeSimulation => {
                self.playback_playing = false;
                if self.worker.is_none()
                    && self.viewer.sim.as_ref().is_some_and(|s| s.has_paused_run())
                    && let Some(mut sim) = self.viewer.sim.take()
                {
                    sim.config = self.viewer.config.clone();
                    let live_intra = self.viewer.live_intra_interval;
                    self.worker_progress_frac = 0.05;
                    self.viewer.status_text = "Resuming paused simulation...".into();
                    self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::ResumePausedRun {
                        sim,
                        live_intra,
                    }));
                }
            }
            LeftMsg::DiscardPausedRun => {
                if let Some(ref mut sim) = self.viewer.sim {
                    match sim.discard_paused_run() {
                        Ok(()) => {
                            self.viewer.sync_after_sim_mutation();
                            self.inputs.sync_from_viewer(&self.viewer);
                            self.viewer.status_text =
                                "Discarded paused mid-interval state and restored last saved interval."
                                    .into();
                        }
                        Err(e) => {
                            self.viewer.status_text = format!("Discard error: {e}");
                        }
                    }
                }
            }
        }
        Task::none()
    }

    fn handle_right_msg(&mut self, msg: RightMsg) -> Task<Message> {
        match msg {
            RightMsg::ScalarSelected(name) => {
                if name == "none" {
                    self.viewer.show_scalar_layer = false;
                } else if let Some(idx) = self
                    .viewer
                    .scene
                    .scalar_names
                    .iter()
                    .position(|s| s == &name)
                {
                    self.viewer.set_scalar_index(idx);
                    self.inputs.manual_vmin = format!("{:.2}", self.viewer.manual_vmin);
                    self.inputs.manual_vmax = format!("{:.2}", self.viewer.manual_vmax);
                }
            }
            RightMsg::SensingDepthChanged(d) => {
                self.viewer.set_sensing_depth(d as f64);
            }
            RightMsg::ColormapSelected(cm) => {
                self.viewer.apply_colormap_choice(cm);
            }
            RightMsg::ToggleAutoRange(auto) => {
                self.viewer.auto_scalar_range = auto;
                if auto {
                    self.viewer.manual_vmin = self.viewer.mesh().scalar_min;
                    self.viewer.manual_vmax = self.viewer.mesh().scalar_max;
                    self.inputs.manual_vmin = format!("{:.2}", self.viewer.manual_vmin);
                    self.inputs.manual_vmax = format!("{:.2}", self.viewer.manual_vmax);
                }
            }
            RightMsg::ManualVminInput(s) => {
                self.inputs.manual_vmin = s.clone();
                if let Ok(v) = s.trim().parse::<f32>() {
                    self.viewer.manual_vmin = v;
                }
            }
            RightMsg::ManualVmaxInput(s) => {
                self.inputs.manual_vmax = s.clone();
                if let Ok(v) = s.trim().parse::<f32>() {
                    self.viewer.manual_vmax = v;
                }
            }
            RightMsg::VerticalExagChanged(v) => {
                self.viewer.set_vertical_exag(v);
            }
            RightMsg::SunAzimuthChanged(az) => {
                self.viewer.sun_azimuth_deg = az;
            }
            RightMsg::SunElevationChanged(el) => {
                self.viewer.sun_elevation_deg = el;
            }
            RightMsg::HillshadeChanged(hs) => {
                self.viewer.hillshade_strength = hs;
            }
            RightMsg::ToggleObservedOverlay(b) => {
                self.viewer.overlay_settings.show_observed_craters = b;
                self.viewer.rebuild_overlays();
            }
            RightMsg::MinObservedDiamChanged(d) => {
                self.viewer.overlay_settings.min_observed_diam_km = d;
                self.viewer.rebuild_overlays();
            }
            RightMsg::ToggleEmplacedOverlay(b) => {
                self.viewer.overlay_settings.show_emplaced_craters = b;
                self.viewer.rebuild_overlays();
            }
            RightMsg::ToggleProtectedOverlay(b) => {
                self.viewer.overlay_settings.show_protected_zones = b;
                self.viewer.rebuild_overlays();
            }
            RightMsg::ToggleMaterialRegionsOverlay(b) => {
                self.viewer.overlay_settings.show_material_regions = b;
                self.viewer.rebuild_overlays();
            }
            RightMsg::ToggleAnalysisOverlay(b) => {
                self.viewer.overlay_settings.show_analysis_region = b;
                self.viewer.rebuild_overlays();
            }
            RightMsg::ToggleGraticuleOverlay(b) => {
                self.viewer.overlay_settings.show_graticule = b;
                self.viewer.rebuild_overlays();
            }
            RightMsg::SelectAnalysisFullDomain => {
                self.viewer.analysis_region = RegionShape::FullDomain;
                self.viewer.recompute_csfd();
                self.viewer.rebuild_overlays();
            }
            RightMsg::SelectAnalysisLocalRegion => {
                if let Some(cap) = self.viewer.active_region_cap() {
                    self.viewer.analysis_region = RegionShape::SphericalCap {
                        lon_deg: cap.lon_deg,
                        lat_deg: cap.lat_deg,
                        radius_m: cap.radius_m,
                    };
                } else {
                    self.viewer.analysis_region = RegionShape::LocalRegion;
                }
                self.viewer.recompute_csfd();
                self.viewer.rebuild_overlays();
            }
            RightMsg::ClearAnalysisRegion => {
                self.viewer.clear_custom_region();
            }
            RightMsg::CsfdModeSelected(m) => {
                self.viewer.csfd_mode = m;
                self.viewer.recompute_csfd();
            }
            RightMsg::ExportCraters(fmt) => {
                let ext = fmt.extension();
                let label = fmt.label();
                let default_name =
                    format!("craters_iv{}.{ext}", self.viewer.scene.current_interval());
                let kind = ExportDialogKind::Craters(fmt);
                return Task::perform(
                    async move {
                        rfd::FileDialog::new()
                            .set_title(label)
                            .set_file_name(&default_name)
                            .add_filter(label, &[ext])
                            .save_file()
                    },
                    move |path| Message::ExportFilePicked { path, kind },
                );
            }
            RightMsg::ExportSurface(fmt) => {
                let ext = fmt.extension();
                let label = fmt.label();
                let default_name =
                    format!("surface_iv{}.{ext}", self.viewer.scene.current_interval());
                let kind = ExportDialogKind::Surface(fmt);
                return Task::perform(
                    async move {
                        rfd::FileDialog::new()
                            .set_title(label)
                            .set_file_name(&default_name)
                            .add_filter(label, &[ext])
                            .save_file()
                    },
                    move |path| Message::ExportFilePicked { path, kind },
                );
            }
            RightMsg::ExportScreenshotPng => {
                let kind = ExportDialogKind::ScreenshotPng;
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Save High-Resolution 3D Viewport PNG")
                            .set_file_name("cratermaker_3d.png")
                            .add_filter("PNG Image", &["png"])
                            .save_file()
                    },
                    move |path| Message::ExportFilePicked { path, kind },
                );
            }
            RightMsg::ExportCsfdScript => {
                let kind = ExportDialogKind::CsfdScript;
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Save Standalone Python+Matplotlib CSFD Script")
                            .set_file_name("plot_csfd.py")
                            .add_filter("Python Script", &["py"])
                            .save_file()
                    },
                    move |path| Message::ExportFilePicked { path, kind },
                );
            }
            RightMsg::ExportBoreholeScript => {
                if self.viewer.inspected_borehole.is_none() {
                    self.viewer.status_text =
                        "Click a point on the 3D surface first to inspect its borehole column."
                            .into();
                    return Task::none();
                }
                let kind = ExportDialogKind::BoreholeScript;
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Save Standalone Python+Matplotlib Borehole Script")
                            .set_file_name("plot_borehole.py")
                            .add_filter("Python Script", &["py"])
                            .save_file()
                    },
                    move |path| Message::ExportFilePicked { path, kind },
                );
            }
            RightMsg::ExportReproScripts => {
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Choose Folder for Configuration & Python Script")
                            .pick_folder()
                    },
                    |dir| Message::ExportFolderPicked {
                        dir,
                        kind: FolderExportKind::ReproScripts,
                    },
                );
            }
        }
        Task::none()
    }

    fn handle_bottom_msg(&mut self, msg: BottomMsg) -> Task<Message> {
        let n_iv = self.viewer.scene.intervals.len();
        let last_idx = n_iv.saturating_sub(1);
        let cur_idx = self.viewer.scene.current_interval_idx.min(last_idx);

        match msg {
            BottomMsg::GoFirst => {
                self.playback_playing = false;
                self.viewer.set_interval_index(0);
            }
            BottomMsg::StepBack10 => {
                self.playback_playing = false;
                self.viewer.set_interval_index(cur_idx.saturating_sub(10));
            }
            BottomMsg::StepBack1 => {
                self.playback_playing = false;
                self.viewer.set_interval_index(cur_idx.saturating_sub(1));
            }
            BottomMsg::TogglePlay => {
                if self.playback_playing {
                    self.playback_playing = false;
                } else if n_iv > 1 && self.worker.is_none() {
                    if cur_idx >= last_idx {
                        self.viewer.set_interval_index(0);
                    }
                    self.last_playback_step = Instant::now();
                    self.playback_playing = true;
                }
            }
            BottomMsg::StepForward1 => {
                self.playback_playing = false;
                self.viewer.set_interval_index((cur_idx + 1).min(last_idx));
            }
            BottomMsg::StepForward10 => {
                self.playback_playing = false;
                self.viewer.set_interval_index((cur_idx + 10).min(last_idx));
            }
            BottomMsg::GoLast => {
                self.playback_playing = false;
                self.viewer.set_interval_index(last_idx);
            }
            BottomMsg::TimelineScrub(val) => {
                self.playback_playing = false;
                self.viewer.set_interval_index(val.round() as usize);
            }
            BottomMsg::SpeedSelected(sp) => {
                self.playback_speed = sp;
            }
            BottomMsg::ToggleLoop(lp) => {
                self.playback_loop = lp;
            }
        }
        Task::none()
    }

    fn set_config_and_sim(
        &mut self,
        mut mutate: impl FnMut(&mut cratermaker_core::simulation::SimulationConfig),
    ) {
        mutate(&mut self.viewer.config);
        if let Some(ref mut sim) = self.viewer.sim {
            mutate(&mut sim.config);
        }
    }

    fn resolve_requested_intervals(&self) -> Result<Vec<(f64, f64)>, String> {
        let model = self
            .viewer
            .config
            .production
            .build_model(
                &self.viewer.config.target.name,
                self.viewer.config.target.radius_m,
            )
            .map_err(|e| e.to_string())?;
        let mut all = self
            .viewer
            .schedule
            .resolve_intervals(&model)
            .map_err(|e| e.to_string())?;

        if let Some(ref sim) = self.viewer.sim
            && sim.config.interval > 0
        {
            let cur_t = sim.config.time_ma;
            let remaining: Vec<(f64, f64)> = all
                .iter()
                .copied()
                .filter(|&(t0, t1)| t1 < cur_t - 1.0e-9 && t0 <= cur_t + 1.0e-6)
                .collect();
            if !remaining.is_empty() {
                all = remaining;
            }
        }
        Ok(all)
    }

    fn prepare_interval_execution(
        &mut self,
        intervals: Vec<(f64, f64)>,
        track_chronology: bool,
    ) -> Task<Message> {
        if let Some(ref sim) = self.viewer.sim {
            let cur_iv = sim.config.interval;
            let max_iv = sim.max_saved_interval();
            if cur_iv < max_iv {
                if self.viewer.branch_on_run {
                    return Task::perform(
                        async {
                            rfd::FileDialog::new()
                                .set_title("Choose Folder for Branched Simulation Directory")
                                .pick_folder()
                        },
                        move |dir| Message::BranchFolderPicked {
                            dir,
                            intervals,
                            track_chronology,
                        },
                    );
                } else {
                    self.active_modal = Some(ModalState::ConfirmOverwriteFutureIntervals {
                        from_interval: cur_iv,
                        intervals,
                        track_chronology,
                    });
                    return Task::none();
                }
            }
        }
        self.launch_intervals_on_current_sim(intervals, track_chronology);
        Task::none()
    }

    fn launch_intervals_on_current_sim(
        &mut self,
        intervals: Vec<(f64, f64)>,
        track_chronology: bool,
    ) {
        if self.worker.is_some() {
            return;
        }
        let sim = self.viewer.take_sim_for_job();
        let config = Box::new(self.viewer.config.clone());
        self.worker_progress_frac = 0.02;
        self.viewer.status_text = if track_chronology {
            format!("Running {} interval(s)...", intervals.len())
        } else {
            "Populating surface...".to_string()
        };
        let live_intra = self.viewer.live_intra_interval;
        self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::RunIntervals {
            sim,
            config,
            intervals,
            track_chronology,
            live_intra,
        }));
    }

    fn apply_deposit_spec(&mut self, dep: SubsurfaceDepositSpec) {
        if self.worker.is_some() {
            return;
        }
        let sim = self.viewer.take_sim_for_job();
        let config = Box::new(self.viewer.config.clone());
        self.worker_progress_frac = 0.05;
        self.viewer.status_text = format!(
            "Applying {:.1} m '{}' deposit...",
            dep.thickness_m, dep.material_name
        );
        self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::ApplyDeposit {
            sim,
            config,
            deposit: dep,
        }));
    }

    /// Add DEM files or URLs to a DataSurface, replacing DEMs the engine chose itself.
    fn add_dem_sources(&mut self, sources: Vec<String>) {
        if self.viewer.dem_files_auto {
            self.viewer.config.surface.dem_files.clear();
            self.viewer.dem_files_auto = false;
        }
        self.viewer.config.surface.dem_files.extend(sources);
        self.viewer.status_text = format!(
            "DEM rasters: {} selected",
            self.viewer.config.surface.dem_files.len()
        );
    }

    /// Sample the raster in the sidebar onto elevation or a data layer, as a new interval.
    fn apply_pending_raster(&mut self) {
        if self.worker.is_some() {
            return;
        }
        let source = self.inputs.raster_source.trim().to_string();
        if source.is_empty() {
            self.viewer.status_text = "Enter a raster file path or URL first.".into();
            return;
        }
        let pr = self.viewer.pending_raster.clone();
        let text = |s: &str| (!s.trim().is_empty()).then(|| s.trim().to_string());
        let target = if pr.to_data_layer {
            let name = self.inputs.raster_name.trim().to_string();
            if name.is_empty() {
                self.viewer.status_text = "Enter a name for the data layer first.".into();
                return;
            }
            RasterTarget::DataLayer {
                name,
                long_name: text(&self.inputs.raster_long_name),
                units: text(&self.inputs.raster_units),
            }
        } else {
            RasterTarget::Elevation
        };
        let spec = RasterApplySpec {
            sources: vec![source],
            target,
            region: pr.region,
            overwrite: pr.overwrite,
            resampling_order: pr.resampling_order,
        };
        let sim = self.viewer.take_sim_for_job();
        let config = Box::new(self.viewer.config.clone());
        self.worker_progress_frac = 0.05;
        self.viewer.status_text = "Reading raster data...".into();
        self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::ApplyRaster {
            sim,
            config,
            spec,
        }));
    }

    fn emplace_manual_crater_spec(
        &mut self,
        spec: &cratermaker_core::simulation::ManualCraterSpec,
    ) {
        if self.worker.is_some() {
            return;
        }
        let est_km = estimate_crater_diameter_m(&self.viewer.config, spec) * 1e-3;
        let sim = self.viewer.take_sim_for_job();
        let config = Box::new(self.viewer.config.clone());
        self.worker_progress_frac = 0.1;
        self.viewer.status_text = format!(
            "Emplacing crater (D ≈ {est_km:.2} km) at ({:+.2}°, {:+.2}°)...",
            spec.lon_deg, spec.lat_deg
        );
        self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::EmplaceCrater {
            sim,
            config,
            spec: spec.clone(),
        }));
    }

    fn execute_file_export(&mut self, path: &std::path::Path, kind: ExportDialogKind) {
        match kind {
            ExportDialogKind::Craters(fmt) => {
                match export_filtered_craters(
                    path,
                    fmt,
                    &self.viewer.cached_observed_craters,
                    true,
                    &self.viewer.analysis_region,
                    self.viewer.active_region_cap(),
                    &self.viewer.scene.body_name,
                    self.viewer.scene.body_radius_m,
                ) {
                    Ok(n) => {
                        self.viewer.status_text = format!(
                            "Exported {n} craters ({}) -> {}",
                            fmt.label(),
                            path.display()
                        );
                    }
                    Err(e) => self.viewer.status_text = format!("Export failed: {e}"),
                }
            }
            ExportDialogKind::Surface(fmt) => {
                let focus_cap = self.viewer.active_region_cap().unwrap_or(RegionCap {
                    lon_deg: self.viewer.camera.global_lon_deg as f64,
                    lat_deg: self.viewer.camera.global_lat_deg as f64,
                    radius_m: (0.18 * self.viewer.scene.body_radius_m).max(5_000.0),
                });
                match export_surface_data(
                    path,
                    fmt,
                    &self.viewer.scene,
                    self.viewer.sim.as_deref(),
                    focus_cap,
                ) {
                    Ok(msg) => self.viewer.status_text = msg,
                    Err(e) => self.viewer.status_text = format!("Surface export failed: {e}"),
                }
            }
            ExportDialogKind::ScreenshotPng => {
                match TerrainGpuRenderer::render_headless_png(
                    &mut self.viewer,
                    HIGH_RES_EXPORT_WIDTH,
                    HIGH_RES_EXPORT_HEIGHT,
                    path,
                ) {
                    Ok(()) => {
                        self.viewer.status_text = format!(
                            "Saved {HIGH_RES_EXPORT_WIDTH}x{HIGH_RES_EXPORT_HEIGHT} 3D PNG -> {}",
                            path.display()
                        );
                    }
                    Err(e) => self.viewer.status_text = format!("PNG render error: {e}"),
                }
            }
            ExportDialogKind::CsfdScript => {
                match export_csfd_matplotlib_bundle(path, &self.viewer.csfd_stats) {
                    Ok((py, csv)) => {
                        self.viewer.status_text = format!(
                            "Saved Matplotlib CSFD bundle -> {} & {}",
                            py.display(),
                            csv.display()
                        );
                    }
                    Err(e) => self.viewer.status_text = format!("Script export failed: {e}"),
                }
            }
            ExportDialogKind::BoreholeScript => {
                if let Some(ref bh) = self.viewer.inspected_borehole {
                    match export_borehole_matplotlib_bundle(path, bh) {
                        Ok((py, csv)) => {
                            self.viewer.status_text = format!(
                                "Saved Matplotlib Borehole bundle -> {} & {}",
                                py.display(),
                                csv.display()
                            );
                        }
                        Err(e) => self.viewer.status_text = format!("Script export failed: {e}"),
                    }
                }
            }
        }
    }

    fn execute_folder_export(&mut self, dir: &std::path::Path, kind: FolderExportKind) {
        match kind {
            FolderExportKind::ReproScripts => {
                match export_repro_scripts(dir, &self.viewer.config, &self.viewer.schedule) {
                    Ok((yaml, py)) => {
                        self.viewer.status_text =
                            format!("Exported {} & {}", yaml.display(), py.display());
                    }
                    Err(e) => self.viewer.status_text = format!("Export failed: {e}"),
                }
            }
            FolderExportKind::HpcBundle {
                account,
                partition,
                cpus,
                walltime,
            } => {
                let cfg = self
                    .viewer
                    .sim
                    .as_deref()
                    .map_or(&self.viewer.config, |s| &s.config);
                match export_hpc_bundle(
                    dir,
                    cfg,
                    &self.viewer.schedule,
                    &account,
                    &partition,
                    cpus,
                    &walltime,
                ) {
                    Ok((_, _, slurm)) => {
                        self.viewer.status_text =
                            format!("Exported HPC SLURM bundle -> {}", slurm.display());
                    }
                    Err(e) => self.viewer.status_text = format!("HPC export failed: {e}"),
                }
            }
        }
    }

    fn poll_background_state(&mut self) {
        let mut finished_outcome: Option<WorkerOutcome> = None;
        if let Some(ref worker) = self.worker {
            for ev in worker.drain_updates() {
                match ev {
                    WorkerUpdate::StageProgress { message, fraction } => {
                        self.worker_progress_frac = fraction;
                        if !worker.is_cancelling() {
                            self.viewer.status_text = message;
                        }
                    }
                    WorkerUpdate::IntraProgress {
                        progress,
                        interval_step,
                        interval_total,
                        live_elev,
                    } => {
                        let iv_frac = if progress.total_craters > 0 {
                            (progress.crater_index as f32) / (progress.total_craters as f32)
                        } else {
                            0.5
                        };
                        self.worker_progress_frac = (((interval_step - 1) as f32 + iv_frac)
                            / (interval_total.max(1) as f32))
                            .clamp(0.02, 0.99);
                        if let Some(elev) = live_elev {
                            self.viewer.scene.update_live_elevations(&elev);
                            self.viewer.rebuild_mesh();
                        }
                        if !worker.is_cancelling() {
                            self.viewer.status_text = format!(
                                "Interval {} ({interval_step}/{interval_total}): crater {}/{} (last D = {:.1} km)",
                                progress.interval,
                                progress.crater_index,
                                progress.total_craters,
                                progress.last_diameter_m * 1e-3
                            );
                        }
                    }
                    WorkerUpdate::IntervalCompleted {
                        summary,
                        interval_step,
                        interval_total,
                        live_elev,
                    } => {
                        self.worker_progress_frac = ((interval_step as f32)
                            / (interval_total.max(1) as f32))
                            .clamp(0.05, 1.0);
                        self.viewer.scene.update_live_elevations(&live_elev);
                        self.viewer.rebuild_mesh();
                        if !worker.is_cancelling() {
                            self.viewer.status_text = format!(
                                "Saved Interval {} ({:.1} -> {:.1} Ma): {} emplaced, {} observed",
                                summary.interval,
                                summary.time_start_ma,
                                summary.time_end_ma,
                                summary.emplaced_count,
                                summary.observed_count
                            );
                        }
                    }
                    WorkerUpdate::Finished(outcome) => {
                        finished_outcome = Some(outcome);
                    }
                }
            }
        }

        if let Some(outcome) = finished_outcome {
            self.worker = None;
            self.worker_progress_frac = 0.0;
            match outcome {
                WorkerOutcome::SimulationReady {
                    sim,
                    status,
                    close_setup,
                    inspect_lonlat,
                } => {
                    self.viewer.attach_simulation(sim);
                    if close_setup {
                        self.show_surface_setup = false;
                    }
                    if let Some((lon, lat)) = inspect_lonlat {
                        self.viewer.inspect_lonlat(lon, lat);
                    }
                    self.inputs.sync_from_viewer(&self.viewer);
                    self.viewer.status_text = status;
                }
                WorkerOutcome::DatasetSimOpened { path, sim, status } => {
                    self.viewer.attach_opened_simulation(&path, sim);
                    self.show_surface_setup = false;
                    self.inputs.sync_from_viewer(&self.viewer);
                    self.viewer.status_text = status;
                }
                WorkerOutcome::SceneOpened {
                    path,
                    scene,
                    status,
                } => {
                    self.viewer.attach_opened_scene(&path, *scene);
                    self.show_surface_setup = false;
                    self.inputs.sync_from_viewer(&self.viewer);
                    self.viewer.status_text = status;
                }
                WorkerOutcome::AbortedNoChange { status } => {
                    self.viewer.status_text = status;
                }
            }
        }

        if self.worker.is_none() && self.playback_playing {
            let step_dt =
                Duration::from_secs_f32(1.0 / self.playback_speed.fps().max(MIN_PLAYBACK_FPS));
            if self.last_playback_step.elapsed() >= step_dt {
                self.last_playback_step = Instant::now();
                let n_iv = self.viewer.scene.intervals.len();
                let last_idx = n_iv.saturating_sub(1);
                let cur_idx = self.viewer.scene.current_interval_idx;
                if n_iv <= 1 {
                    self.playback_playing = false;
                } else if cur_idx < last_idx {
                    self.viewer.set_interval_index(cur_idx + 1);
                } else if self.playback_loop {
                    self.viewer.set_interval_index(0);
                } else {
                    self.playback_playing = false;
                }
            }
        }

        self.updater.poll();

        if self.worker.is_none()
            && self.last_watch_poll.elapsed() >= WATCH_DIR_POLL_INTERVAL
            && let Some(ref mut mon) = self.watch_monitor
        {
            self.last_watch_poll = Instant::now();
            if mon.check_for_updates() {
                let dir = mon.local_sim_dir.clone();
                if let Ok(sim) = Simulation::open(&dir) {
                    let iv = sim.config.interval;
                    self.viewer.attach_simulation(Box::new(sim));
                    self.show_surface_setup = false;
                    self.inputs.sync_from_viewer(&self.viewer);
                    self.viewer.status_text = format!(
                        "Watched simulation directory auto-reloaded Interval {iv} from {}",
                        dir.display()
                    );
                }
            }
        }
    }

    /// Render the complete 4-panel Cratermaker GUI layout (plus any active modal dialog).
    pub fn view(&self) -> Element<'_, Message> {
        let header = build_header(self);
        let viewport = terrain_viewport(
            &self.viewer,
            self.active_tool,
            self.shift_held,
            Message::Viewport,
        );
        let viewport_area: Element<'_, Message> = if self.show_surface_setup {
            stack![viewport, build_target_surface_dialog(self)]
                .width(Length::Fill)
                .height(Length::Fill)
                .into()
        } else {
            viewport
        };

        let bottom = build_bottom_dock(self);

        let mut center_row = row![].height(Length::Fill);
        if self.left_open {
            center_row = center_row
                .push(build_left_sidebar(self))
                .push(rule::vertical(1));
        }
        center_row = center_row.push(viewport_area);
        if self.right_open {
            center_row = center_row
                .push(rule::vertical(1))
                .push(build_right_sidebar(self));
        }

        let main_ui: Element<'_, Message> = column![
            header,
            rule::horizontal(1),
            center_row,
            rule::horizontal(1),
            bottom,
        ]
        .into();

        if let Some(ref modal) = self.active_modal {
            stack![main_ui, build_modal_overlay(modal, &self.updater)].into()
        } else {
            main_ui
        }
    }
}

fn build_modal_overlay<'a>(
    modal: &'a ModalState,
    updater: &'a UpdaterController,
) -> Element<'a, Message> {
    let dialog_body: Element<'_, Message> = match modal {
        ModalState::ConfirmResetKeepGrid => column![
            text("Reset Craters & Data (Keep Grid)?")
                .size(15)
                .style(text::warning),
            text(
                "This deletes all emplaced and observed craters and intervals > 0 back to pristine Interval 0 while preserving your surface mesh."
            )
            .size(12),
            row![
                Space::new().width(Length::Fill),
                button(text("Cancel").size(12))
                    .style(button::secondary)
                    .on_press(Message::CloseModal),
                button(text("Reset to Interval 0").size(12))
                    .style(button::danger)
                    .on_press(Message::ConfirmKeepGridResetNow),
            ]
            .spacing(8),
        ]
        .spacing(12)
        .into(),

        ModalState::ConfirmOverwriteFutureIntervals {
            from_interval,
            intervals,
            track_chronology,
        } => column![
            text(format!(
                "Continue from Interval {from_interval} — Branch or Overwrite?"
            ))
            .size(15)
            .style(text::primary),
            text(format!(
                "You scrubbed back to Interval {from_interval} while '⑂ Branch' is Off. Continuing in place will overwrite saved intervals > {from_interval}. Alternatively, fork intervals 0..={from_interval} into a new simulation directory."
            ))
            .size(12),
            row![
                Space::new().width(Length::Fill),
                button(text("Cancel").size(12))
                    .style(button::secondary)
                    .on_press(Message::CloseModal),
                button(text("⑂ Branch to New Directory...").size(12))
                    .style(button::success)
                    .on_press(Message::BranchAndRunInstead {
                        intervals: intervals.clone(),
                        track_chronology: *track_chronology,
                    }),
                button(text("Overwrite Future Intervals").size(12))
                    .style(button::danger)
                    .on_press(Message::ConfirmOverwriteAndRun {
                        intervals: intervals.clone(),
                        track_chronology: *track_chronology,
                    }),
            ]
            .spacing(8),
        ]
        .spacing(12)
        .into(),

        ModalState::ExportHpcBundle {
            account,
            partition,
            cpus,
            walltime,
        } => column![
            text("Export Remote HPC SLURM Bundle")
                .size(15)
                .style(text::primary),
            text(
                "Generates configuration, Python runner script, and SLURM submission script ready for sbatch on Gautschi / Bell / Negishi."
            )
            .size(11.5)
            .style(text::secondary),
            modal_field("SLURM account", account, Message::HpcModalAccount),
            modal_field("Partition", partition, Message::HpcModalPartition),
            modal_field("CPUs per task", cpus, Message::HpcModalCpus),
            modal_field("Walltime", walltime, Message::HpcModalWalltime),
            row![
                Space::new().width(Length::Fill),
                button(text("Cancel").size(12))
                    .style(button::secondary)
                    .on_press(Message::CloseModal),
                button(text("Choose Folder & Export...").size(12))
                    .style(button::primary)
                    .on_press(Message::HpcModalChooseFolder),
            ]
            .spacing(8),
        ]
        .spacing(9)
        .into(),

        ModalState::WatchSimDir {
            local_dir,
            remote_rsync,
        } => column![
            text("Watch Local / Remote Simulation Directory")
                .size(15)
                .style(text::primary),
            text(
                "Automatically reloads newly completed intervals from an SSHFS-mounted or local simulation directory (with optional periodic rsync pull)."
            )
            .size(11.5)
            .style(text::secondary),
            row![
                text_input("Local simulation directory path", local_dir)
                    .on_input(Message::WatchModalLocalInput)
                    .size(12)
                    .padding(5)
                    .width(Length::Fill),
                button(text("Browse...").size(12))
                    .style(button::secondary)
                    .on_press(Message::WatchModalBrowseLocal),
            ]
            .spacing(6),
            modal_field(
                "Optional rsync source (user@host:/scratch/.../)",
                remote_rsync,
                Message::WatchModalRemoteInput,
            ),
            row![
                Space::new().width(Length::Fill),
                button(text("Cancel").size(12))
                    .style(button::secondary)
                    .on_press(Message::CloseModal),
                button(text("Start Watching").size(12))
                    .style(button::primary)
                    .on_press(Message::WatchModalStart),
            ]
            .spacing(8),
        ]
        .spacing(9)
        .into(),

        ModalState::UpdateDialog => build_update_dialog_body(updater),
    };

    opaque(
        container(center(
            container(dialog_body)
                .width(Length::Fixed(MODAL_DIALOG_WIDTH))
                .padding(18)
                .style(|theme: &Theme| {
                    let ext = theme.extended_palette();
                    container::Style {
                        background: Some(ext.background.weakest.color.into()),
                        text_color: Some(ext.background.weakest.text),
                        border: Border {
                            color: ext.background.strong.color,
                            width: 1.5,
                            radius: 8.0.into(),
                        },
                        ..Default::default()
                    }
                }),
        ))
        .width(Length::Fill)
        .height(Length::Fill)
        .style(|_| container::Style {
            background: Some(
                Color {
                    a: MODAL_BACKDROP_ALPHA,
                    ..Color::BLACK
                }
                .into(),
            ),
            ..Default::default()
        }),
    )
}

fn modal_field<'a>(
    label: &'a str,
    val: &'a str,
    on_change: fn(String) -> Message,
) -> Element<'a, Message> {
    column![
        text(label).size(11).style(text::secondary),
        text_input("", val)
            .on_input(on_change)
            .size(12)
            .padding([4, 7])
            .width(Length::Fill),
    ]
    .spacing(3)
    .into()
}

fn build_update_dialog_body<'a>(updater: &'a UpdaterController) -> Element<'a, Message> {
    let mut body = column![
        text("Software Updates").size(15).style(text::primary),
        text(format!("Installed version: v{}", updater.current_version))
            .size(11.5)
            .style(text::secondary),
    ]
    .spacing(9);

    if updater.checking {
        body = body.push(
            text("Checking GitHub Releases for updates...")
                .size(12)
                .style(text::secondary),
        );
    } else if let Some(ref manifest) = updater.available_update {
        body = body.push(
            row![
                text(format!("Update available: v{}", manifest.version))
                    .size(13)
                    .style(text::success),
                Space::new().width(Length::Fill),
                button(text("Release Notes").size(11.5))
                    .style(button::secondary)
                    .padding([3, 9])
                    .on_press(Message::OpenExternalUrl(manifest.notes_url().to_string())),
            ]
            .spacing(8),
        );

        let matched = updater.matched_asset();
        if updater.channel.supports_direct_installer() && matched.is_some() {
            let asset_name = matched.map(|a| a.filename.as_str()).unwrap_or("installer");
            match updater.download {
                DownloadState::Idle => {
                    body = body.push(
                        text(format!(
                            "Ready to download {} and verify its SHA-256 checksum before launching the system installer.",
                            asset_name
                        ))
                        .size(11.5)
                        .style(text::secondary),
                    );
                    body = body.push(
                        row![
                            button(text("Download & Install Update").size(12))
                                .style(button::primary)
                                .on_press(Message::StartUpdateDownload),
                            button(text("Skip This Version").size(12))
                                .style(button::secondary)
                                .on_press(Message::DismissAvailableUpdate),
                        ]
                        .spacing(8),
                    );
                }
                DownloadState::Downloading(frac) => {
                    body = body.push(progress_bar(0.0..=1.0, frac));
                    body = body.push(
                        text(format!(
                            "Downloading & verifying SHA-256 ({asset_name})... {:.0}%",
                            frac * 100.0
                        ))
                        .size(11.5)
                        .style(text::secondary),
                    );
                }
                DownloadState::Verified(_) => {
                    body = body.push(
                        text(format!(
                            "SHA-256 checksum verified for {asset_name}. Launch the installer to complete the upgrade."
                        ))
                        .size(11.5)
                        .style(text::success),
                    );
                    body = body.push(
                        row![
                            button(text("Launch Installer & Quit").size(12))
                                .style(button::primary)
                                .on_press(Message::LaunchVerifiedInstallerAndQuit),
                        ]
                        .spacing(8),
                    );
                }
                DownloadState::Failed(ref err) => {
                    body = body.push(text(err.clone()).size(11.5).style(text::danger));
                    body = body.push(
                        row![
                            button(text("Retry Download").size(12))
                                .style(button::primary)
                                .on_press(Message::StartUpdateDownload),
                            button(text("Open Downloads Page").size(12))
                                .style(button::secondary)
                                .on_press(Message::OpenExternalUrl(
                                    manifest.downloads_url().to_string(),
                                )),
                        ]
                        .spacing(8),
                    );
                }
            }
        } else {
            let hint = updater.channel.upgrade_hint(matched);
            if !hint.is_empty() {
                body = body.push(
                    column![
                        text("Upgrade command:").size(11).style(text::secondary),
                        text_input("", &hint)
                            .size(11.5)
                            .padding([4, 7])
                            .width(Length::Fill),
                    ]
                    .spacing(3),
                );
            }
            body = body.push(
                row![
                    button(text("Open Downloads Page").size(12))
                        .style(button::primary)
                        .on_press(Message::OpenExternalUrl(
                            manifest.downloads_url().to_string(),
                        )),
                    button(text("Skip This Version").size(12))
                        .style(button::secondary)
                        .on_press(Message::DismissAvailableUpdate),
                ]
                .spacing(8),
            );
        }
    } else {
        if updater.confirmed_up_to_date {
            body = body.push(
                text("Cratermaker is up to date.")
                    .size(12)
                    .style(text::success),
            );
        }
        if let DownloadState::Failed(ref err) = updater.download {
            body = body.push(text(err.clone()).size(11.5).style(text::danger));
        }
        body = body.push(
            row![
                button(text("Check Now").size(12))
                    .style(button::primary)
                    .on_press_maybe((!updater.is_busy()).then_some(Message::CheckForUpdatesNow)),
                button(text("Open Downloads Page").size(12))
                    .style(button::secondary)
                    .on_press(Message::OpenExternalUrl(DEFAULT_DOWNLOADS_URL.to_string())),
            ]
            .spacing(8),
        );
    }

    body = body.push(rule::horizontal(1));
    body = body.push(
        checkbox(updater.prefs.check_updates_on_startup)
            .label("Automatically check for updates on startup")
            .on_toggle(Message::ToggleAutoCheckUpdates)
            .text_size(11.5)
            .size(14),
    );
    body = body.push(
        row![
            Space::new().width(Length::Fill),
            button(text("Close").size(12))
                .style(button::secondary)
                .on_press(Message::CloseModal),
        ]
        .spacing(8),
    );

    body.into()
}
