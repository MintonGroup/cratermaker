//! Top-level Iced application state, message routing, modal dialogs, async worker polling,
//! and dual-sidebar workbench layout for `cratermaker-gui`.

use crate::camera::{RegionCap, ViewMode};
use crate::colormap::Colormap;
use crate::datasource::{ActiveWorkerHandle, WatchedDirMonitor, WorkerJob, WorkerUpdate};
use crate::exporters::{
    CraterExportFormat, SurfaceExportFormat, export_borehole_matplotlib_bundle,
    export_csfd_matplotlib_bundle, export_filtered_craters, export_repro_scripts,
    export_surface_data,
};
use crate::scene::PresetEntry;
use crate::ui_bottom::{BottomMsg, PlaybackSpeed, build_bottom_dock};
use crate::ui_header::{HpcAction, ResetAction, build_header};
use crate::ui_left::{LeftMsg, build_left_sidebar};
use crate::ui_right::{RightMsg, build_right_sidebar};
use crate::viewport::{PolygonTarget, ViewportInteraction, ViewportTool, terrain_viewport};
use crate::wgpu_renderer::TerrainGpuRenderer;
use crate::{CliOptions, ViewerState, save_rgba8_png};

use cratermaker_components::impact::{
    DEFAULT_ASTEROID_DENSITY, DEFAULT_COMET_DENSITY, DEFAULT_GENERIC_DENSITY,
    DEFAULT_GENERIC_VELOCITY, lookup_asteroid_velocity, lookup_comet_velocity,
};
use cratermaker_components::simulation::{
    ProjectileModelKind, RegionShape, Simulation, SubsurfaceDepositSpec, load_quasimc_csv,
};
use cratermaker_components::subsurface::{MaterialSpec, TransportMode};

use iced::keyboard;
use iced::widget::{
    Space, button, center, column, container, opaque, row, rule, stack, text, text_input,
};
use iced::{Border, Color, Element, Event, Length, Subscription, Task, Theme};
use std::path::PathBuf;
use std::time::{Duration, Instant};

/// User-selectable 2D UI theme (`System` follows OS dark/light mode, or any built-in Iced theme).
#[derive(Clone, Debug, PartialEq)]
pub enum UiThemeChoice {
    System,
    Builtin(Theme),
}

impl UiThemeChoice {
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
    .window_size((win_w, win_h))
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
    pub manual_diam_km: String,
    pub manual_lon: String,
    pub manual_lat: String,

    pub manual_vmin: String,
    pub manual_vmax: String,

    pub sched_time_start: String,
    pub sched_time_end: String,
    pub sched_d_ref: String,
    pub sched_n_start: String,
    pub sched_n_end: String,
    pub sched_ninterval: String,
    pub seed_str: String,
}

impl FormTextBuffers {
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

        self.sub_init_regolith = format!("{:.2}", c.subsurface.initial_regolith_m);
        self.sub_sec_mixing = format!("{:.2}", c.subsurface.secondary_mixing_factor);
        self.sub_max_layers = format!("{}", c.subsurface.max_layers_per_face);
        if self.new_mat_name.is_empty() {
            self.new_mat_name = "ejecta_unit".to_string();
            self.new_mat_density = "2650".to_string();
            self.new_mat_albedo = "0.14".to_string();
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
        self.manual_diam_km = format!(
            "{:.2}",
            v.manual_crater.diameter_m.unwrap_or(25_000.0) * 1e-3
        );
        self.manual_lon = format!("{:.2}", v.manual_crater.lon_deg);
        self.manual_lat = format!("{:.2}", v.manual_crater.lat_deg);

        self.manual_vmin = format!("{:.2}", v.manual_vmin);
        self.manual_vmax = format!("{:.2}", v.manual_vmax);

        self.sched_time_start = format!("{:.1}", v.schedule.time_start_ma);
        self.sched_time_end = format!("{:.1}", v.schedule.time_end_ma);
        self.sched_d_ref = format!("{:.0}", v.schedule.d_ref_m);
        self.sched_n_start = format!("{:.1}", v.schedule.n_start_per_1e6km2);
        self.sched_n_end = format!("{:.1}", v.schedule.n_end_per_1e6km2);
        self.sched_ninterval = format!("{}", v.schedule.ninterval);
        self.seed_str = c.seed.map(|s| s.to_string()).unwrap_or_default();
    }
}

/// Modal dialog overlays rendered over the main workspace.
#[derive(Clone, Debug)]
pub enum ModalState {
    ConfirmResetKeepGrid,
    ConfirmUnlockFullRegrid,
    ConfirmOverwriteFutureIntervals {
        from_interval: i64,
        intervals: Vec<(f64, f64)>,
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
}

#[derive(Debug, Clone)]
pub enum Message {
    ToggleLeftSidebar,
    ToggleRightSidebar,
    ThemeSelected(UiThemeChoice),
    NewSimulation,
    OpenDatasetDialog,
    OpenDatasetPicked(Option<PathBuf>),
    SetSimDirDialog,
    SetSimDirPicked(Option<PathBuf>),
    PresetSelected(PresetEntry),
    HpcActionSelected(HpcAction),
    ResetActionSelected(ResetAction),

    SetViewportTool(ViewportTool),
    CloseActivePolygon(PolygonTarget),
    SetViewMode(ViewMode),
    ResetCamera,
    ShiftChanged(bool),
    Viewport(ViewportInteraction),

    Left(LeftMsg),
    Right(RightMsg),
    Bottom(BottomMsg),

    DemFilesPicked(Vec<PathBuf>),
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
    ConfirmFullUnlockNow,
    ConfirmOverwriteAndRun(Vec<(f64, f64)>),
    BranchAndRunInstead(Vec<(f64, f64)>),
    BranchFolderPicked {
        dir: Option<PathBuf>,
        intervals: Vec<(f64, f64)>,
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

    // Worker & directory watcher tick
    PollBackgroundTick,

    // Automated UI screenshot capture
    WindowOpened(iced::window::Id),
    TriggerUiScreenshot(iced::window::Id),
    UiScreenshotCaptured(iced::window::Screenshot),
}

#[derive(Debug, Clone, Copy)]
pub enum ExportDialogKind {
    Craters(CraterExportFormat),
    Surface(SurfaceExportFormat),
    ScreenshotPng,
    CsfdScript,
    BoreholeScript,
}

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

pub struct CratermakerApp {
    pub viewer: ViewerState,
    pub inputs: FormTextBuffers,
    pub ui_theme: UiThemeChoice,
    pub left_open: bool,
    pub right_open: bool,
    pub left_top_expanded: bool,
    pub left_bottom_expanded: bool,
    pub left_runner_expanded: bool,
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
    pub active_modal: Option<ModalState>,
    ui_screenshot_path: Option<PathBuf>,
}

impl CratermakerApp {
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
        let mut inputs = FormTextBuffers::default();
        inputs.sync_from_viewer(&viewer);
        (
            Self {
                viewer,
                inputs,
                ui_theme,
                left_open: true,
                right_open: true,
                left_top_expanded: true,
                left_bottom_expanded: true,
                left_runner_expanded: true,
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
                active_modal: None,
                ui_screenshot_path,
            },
            Task::none(),
        )
    }

    pub fn title(&self) -> String {
        format!("Cratermaker — {}", self.viewer.scene.title)
    }

    pub fn theme(&self) -> Option<Theme> {
        self.ui_theme.to_iced_theme()
    }

    pub fn subscription(&self) -> Subscription<Message> {
        let mut subs = Vec::new();
        subs.push(iced::event::listen_with(
            |event, _status, _id| match event {
                Event::Keyboard(keyboard::Event::ModifiersChanged(mods)) => {
                    Some(Message::ShiftChanged(mods.shift()))
                }
                _ => None,
            },
        ));

        if self.worker.is_some() || self.watch_monitor.is_some() || self.playback_playing {
            subs.push(iced::window::frames().map(|_| Message::PollBackgroundTick));
        }

        if self.ui_screenshot_path.is_some() {
            subs.push(iced::window::open_events().map(Message::WindowOpened));
        }
        Subscription::batch(subs)
    }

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
                self.viewer.reset_to_unlocked_preview(false);
                self.inputs.sync_from_viewer(&self.viewer);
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
                if let Err(e) = self.viewer.open_external_path(&path) {
                    self.viewer.status_text = format!("Open error: {e}");
                } else {
                    self.inputs.sync_from_viewer(&self.viewer);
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
                ResetAction::UnlockFullRegrid => {
                    if self.viewer.grid_locked {
                        self.active_modal = Some(ModalState::ConfirmUnlockFullRegrid);
                    } else {
                        self.viewer.status_text = "Target & Surface are already unlocked.".into();
                    }
                }
            },
            Message::SetViewportTool(tool) => {
                self.active_tool = tool;
                self.viewer.live_polygon_vertices.clear();
                self.viewer.live_cap_preview = None;
                self.viewer.rebuild_overlays();
                self.viewer.status_text = match tool {
                    ViewportTool::Navigate => {
                        "Navigate mode (hand cursor): Left-drag to rotate, Right-drag to pan, Scroll to zoom."
                            .into()
                    }
                    ViewportTool::Select => {
                        "Select mode (arrow cursor): Left-click on the surface to inspect face, crater & 1D borehole."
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
                        "Emplace Crater tool: click (or click-drag radius) on the 3D surface to form a crater."
                            .into()
                    }
                };
            }
            Message::CloseActivePolygon(target) => {
                if self.viewer.close_polygon(target).is_some() {
                    self.active_tool = ViewportTool::Navigate;
                    self.inputs.sync_from_viewer(&self.viewer);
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
                for p in paths {
                    self.viewer
                        .config
                        .surface
                        .dem_files
                        .push(p.display().to_string());
                }
                self.viewer.status_text = format!(
                    "Added DEM raster(s) ({} total)",
                    self.viewer.config.surface.dem_files.len()
                );
            }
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
            Message::ConfirmFullUnlockNow => {
                self.active_modal = None;
                self.watch_monitor = None;
                self.viewer.reset_to_unlocked_preview(true);
                self.inputs.sync_from_viewer(&self.viewer);
            }
            Message::ConfirmOverwriteAndRun(intervals) => {
                self.active_modal = None;
                self.launch_intervals_on_current_sim(intervals);
            }
            Message::BranchAndRunInstead(intervals) => {
                self.active_modal = None;
                self.viewer.branch_on_run = true;
                return Task::perform(
                    async {
                        rfd::FileDialog::new()
                            .set_title("Choose Empty Folder for Branched Simulation Directory")
                            .pick_folder()
                    },
                    move |dir| Message::BranchFolderPicked { dir, intervals },
                );
            }
            Message::BranchFolderPicked {
                dir: Some(new_dir),
                intervals,
            } => {
                if let Some(ref mut sim) = self.viewer.sim {
                    let cur_iv = sim.config.interval;
                    match sim.branch_to_dir(cur_iv, &new_dir) {
                        Ok(branched) => {
                            self.viewer.attach_simulation(Box::new(branched));
                            self.inputs.sync_from_viewer(&self.viewer);
                            self.launch_intervals_on_current_sim(intervals);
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
                    let n_cpus = cpus.trim().parse::<usize>().unwrap_or(64).max(1);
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
                        self.inputs.sync_from_viewer(&self.viewer);
                    }
                    self.watch_monitor = Some(mon);
                    self.viewer.status_text =
                        format!("Watching {} for new HPC intervals...", path.display());
                }
            }

            Message::PollBackgroundTick => {
                self.poll_background_state();
            }

            Message::WindowOpened(id) => {
                if self.ui_screenshot_path.is_some() {
                    return Task::perform(
                        async move {
                            std::thread::sleep(Duration::from_millis(360));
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
                self.viewer.cursor_lonlat = self.viewer.pick_viewport_lonlat(x, y, w, h);
                if !self.viewer.live_polygon_vertices.is_empty() {
                    self.viewer.rebuild_overlays();
                }
                self.viewer.refresh_status_text();
            }
            ViewportInteraction::InspectClick { x, y, w, h } => {
                if let Some((lon, lat)) = self.viewer.pick_viewport_lonlat(x, y, w, h) {
                    self.viewer.inspect_lonlat(lon, lat);
                }
            }
            ViewportInteraction::CapDragStart { target, x, y, w, h } => {
                self.viewer.begin_cap_drag(target, x, y, w, h);
            }
            ViewportInteraction::CapDragMove { x, y, w, h } => {
                self.viewer.update_cap_drag(x, y, w, h);
            }
            ViewportInteraction::CapDragEnd { .. } => {
                if self.viewer.finish_cap_drag().is_some() {
                    self.active_tool = ViewportTool::Navigate;
                    self.inputs.sync_from_viewer(&self.viewer);
                }
            }
            ViewportInteraction::PolygonVertexClick { x, y, w, h, .. } => {
                self.viewer.add_polygon_vertex(x, y, w, h);
            }
            ViewportInteraction::PolygonClose { target } => {
                if self.viewer.close_polygon(target).is_some() {
                    self.active_tool = ViewportTool::Navigate;
                    self.inputs.sync_from_viewer(&self.viewer);
                }
            }
            ViewportInteraction::EmplaceStart { x, y, w, h } => {
                self.viewer.begin_emplace_drag(x, y, w, h);
            }
            ViewportInteraction::EmplaceMove { x, y, w, h } => {
                self.viewer.update_emplace_drag(x, y, w, h);
            }
            ViewportInteraction::EmplaceEnd { x, y, w, h } => {
                if let Some(spec) = self.viewer.finish_emplace_drag(x, y, w, h) {
                    self.inputs.sync_from_viewer(&self.viewer);
                    self.emplace_manual_crater_spec(&spec);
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
                if !self.viewer.grid_locked {
                    if name != "Custom" {
                        self.viewer.config.apply_target_defaults(&name);
                    } else {
                        self.viewer.config.target.name = "Custom".to_string();
                    }
                    self.viewer.refresh_setup_preview();
                    self.inputs.sync_from_viewer(&self.viewer);
                }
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
                if !self.viewer.grid_locked {
                    self.viewer.config.apply_material_preset(&mat);
                    self.inputs.sync_from_viewer(&self.viewer);
                }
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
                if !self.viewer.grid_locked {
                    self.viewer.config.surface.model = m;
                    self.viewer.refresh_setup_preview();
                }
            }
            LeftMsg::SurfaceGridLevelChanged(gl) => {
                if !self.viewer.grid_locked {
                    self.viewer.config.surface.grid_level = (gl.round() as usize).clamp(1, 12);
                    self.viewer.refresh_setup_preview();
                }
            }
            LeftMsg::SurfacePixInput(s) => {
                self.inputs.surface_pix_m = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.1
                {
                    self.viewer.config.surface.pix = v;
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
            }
            LeftMsg::BuildSurfaceGrid => {
                if self.worker.is_none() {
                    let cfg = self.viewer.config.clone();
                    self.worker_progress_frac = 0.25;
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
                self.viewer.config.subsurface.enabled = en;
                if let Some(ref mut sim) = self.viewer.sim {
                    sim.config.subsurface.enabled = en;
                }
            }
            LeftMsg::TransportModeSelected(s) => {
                let tm = if s == "well_mixed" {
                    TransportMode::WellMixed
                } else {
                    TransportMode::InvertedStratigraphy
                };
                self.viewer.config.subsurface.transport_mode = tm;
                if let Some(ref mut sim) = self.viewer.sim {
                    sim.config.subsurface.transport_mode = tm;
                }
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
                    self.viewer.config.subsurface.secondary_mixing_factor = v;
                    if let Some(ref mut sim) = self.viewer.sim {
                        sim.config.subsurface.secondary_mixing_factor = v;
                    }
                }
            }
            LeftMsg::MaxLayersInput(s) => {
                self.inputs.sub_max_layers = s.clone();
                if let Ok(v) = s.trim().parse::<usize>()
                    && v >= 2
                {
                    self.viewer.config.subsurface.max_layers_per_face = v;
                    if let Some(ref mut sim) = self.viewer.sim {
                        sim.config.subsurface.max_layers_per_face = v;
                    }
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
                        .unwrap_or(2700.0)
                        .max(100.0);
                    let alb = self
                        .inputs
                        .new_mat_albedo
                        .trim()
                        .parse::<f64>()
                        .unwrap_or(0.12)
                        .clamp(0.0, 1.0);
                    let spec = MaterialSpec {
                        name: name.clone(),
                        bulk_density: rho,
                        conductivity: 1.6,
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
                let target = self.viewer.config.target.name.clone();
                self.set_config_and_sim(|c| {
                    c.projectile.model = m;
                    match m {
                        ProjectileModelKind::Asteroids => {
                            c.projectile.density = DEFAULT_ASTEROID_DENSITY;
                            let v = lookup_asteroid_velocity(&target)
                                .unwrap_or(DEFAULT_GENERIC_VELOCITY);
                            c.projectile.mean_velocity = v;
                            c.projectile.velocity = v;
                        }
                        ProjectileModelKind::Comets => {
                            c.projectile.density = DEFAULT_COMET_DENSITY;
                            let v =
                                lookup_comet_velocity(&target).unwrap_or(DEFAULT_GENERIC_VELOCITY);
                            c.projectile.mean_velocity = v;
                            c.projectile.velocity = v;
                        }
                        ProjectileModelKind::Generic => {
                            c.projectile.density = DEFAULT_GENERIC_DENSITY;
                            c.projectile.mean_velocity = DEFAULT_GENERIC_VELOCITY;
                            c.projectile.velocity = DEFAULT_GENERIC_VELOCITY;
                        }
                    }
                });
                self.inputs.sync_from_viewer(&self.viewer);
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
                self.set_config_and_sim(|c| c.scaling.model = m);
            }
            LeftMsg::ScalingMaterialSelected(mat) => {
                self.set_config_and_sim(|c| c.apply_material_preset(&mat));
                self.inputs.sync_from_viewer(&self.viewer);
            }
            LeftMsg::ScalingK1Input(s) => {
                self.inputs.scal_k1 = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.k1 = v);
                }
            }
            LeftMsg::ScalingMuInput(s) => {
                self.inputs.scal_mu = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.mu = v);
                }
            }
            LeftMsg::ScalingYbarInput(s) => {
                self.inputs.scal_ybar = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v >= 0.0
                {
                    self.set_config_and_sim(|c| c.scaling.ybar = v);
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
            LeftMsg::ManualDiamKmInput(s) => {
                self.inputs.manual_diam_km = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.001
                {
                    self.viewer.manual_crater.diameter_m = Some(v * 1_000.0);
                }
            }
            LeftMsg::ManualLonInput(s) => {
                self.inputs.manual_lon = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.manual_crater.lon_deg = v.clamp(-180.0, 180.0);
                }
            }
            LeftMsg::ManualLatInput(s) => {
                self.inputs.manual_lat = s.clone();
                if let Ok(v) = s.trim().parse::<f64>() {
                    self.viewer.manual_crater.lat_deg = v.clamp(-90.0, 90.0);
                }
            }
            LeftMsg::ManualMorphOverrideSelected(s) => {
                self.viewer.manual_crater.morphology_override = (s != "auto").then_some(s);
            }
            LeftMsg::EmplaceManualNow => {
                self.playback_playing = false;
                let spec = self.viewer.manual_crater.clone();
                self.emplace_manual_crater_spec(&spec);
            }
            LeftMsg::ToggleRunnerCard => {
                self.left_runner_expanded = !self.left_runner_expanded;
            }
            LeftMsg::RunnerModeSelected(m) => {
                self.viewer.schedule.mode = m;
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
            LeftMsg::RunnerDRefInput(s) => {
                self.inputs.sched_d_ref = s.clone();
                if let Ok(v) = s.trim().parse::<f64>()
                    && v > 0.0
                {
                    self.viewer.schedule.d_ref_m = v;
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
            LeftMsg::RunOrStopSimulation => {
                self.playback_playing = false;
                if let Some(ref w) = self.worker {
                    w.request_pause();
                    self.viewer.status_text = "Stopping simulation...".into();
                    return Task::none();
                }
                if let Err(e) = self.ensure_active_simulation() {
                    self.viewer.status_text = format!("Simulation setup error: {e}");
                    return Task::none();
                }
                match self.resolve_requested_intervals(false) {
                    Ok(intervals) => return self.prepare_interval_execution(intervals),
                    Err(e) => self.viewer.status_text = format!("Schedule error: {e}"),
                }
            }
            LeftMsg::AdvanceOneInterval => {
                self.playback_playing = false;
                if self.worker.is_some() {
                    return Task::none();
                }
                if let Err(e) = self.ensure_active_simulation() {
                    self.viewer.status_text = format!("Simulation setup error: {e}");
                    return Task::none();
                }
                match self.resolve_requested_intervals(true) {
                    Ok(intervals) => return self.prepare_interval_execution(intervals),
                    Err(e) => self.viewer.status_text = format!("Schedule error: {e}"),
                }
            }
            LeftMsg::SampleOneCrater => {
                self.playback_playing = false;
                if self.worker.is_some() {
                    return Task::none();
                }
                if let Err(e) = self.ensure_active_simulation() {
                    self.viewer.status_text = format!("Simulation setup error: {e}");
                    return Task::none();
                }
                if let Some(sim) = self.viewer.sim.take() {
                    let sched = self.viewer.schedule.clone();
                    self.worker_progress_frac = 0.5;
                    self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::SampleOneCrater {
                        sim,
                        schedule: sched,
                    }));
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
                if cm == Colormap::MatteGrey {
                    self.viewer.show_scalar_layer = false;
                } else {
                    self.viewer.show_scalar_layer = true;
                    self.viewer.colormap = cm;
                }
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
        mut mutate: impl FnMut(&mut cratermaker_components::simulation::SimulationConfig),
    ) {
        mutate(&mut self.viewer.config);
        if let Some(ref mut sim) = self.viewer.sim {
            mutate(&mut sim.config);
        }
    }

    fn ensure_active_simulation(&mut self) -> Result<(), String> {
        if self.viewer.sim.is_none() {
            let sim = Simulation::create(self.viewer.config.clone()).map_err(|e| e.to_string())?;
            self.viewer.attach_simulation(Box::new(sim));
            self.inputs.sync_from_viewer(&self.viewer);
        }
        Ok(())
    }

    fn resolve_requested_intervals(&self, single_step: bool) -> Result<Vec<(f64, f64)>, String> {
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

        // If already past Interval 0 inside the schedule, pick up from current simulation time if applicable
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

        if single_step && !all.is_empty() {
            all.truncate(1);
        }
        Ok(all)
    }

    fn prepare_interval_execution(&mut self, intervals: Vec<(f64, f64)>) -> Task<Message> {
        let Some(ref sim) = self.viewer.sim else {
            return Task::none();
        };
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
                    move |dir| Message::BranchFolderPicked { dir, intervals },
                );
            } else {
                self.active_modal = Some(ModalState::ConfirmOverwriteFutureIntervals {
                    from_interval: cur_iv,
                    intervals,
                });
                return Task::none();
            }
        }
        self.launch_intervals_on_current_sim(intervals);
        Task::none()
    }

    fn launch_intervals_on_current_sim(&mut self, intervals: Vec<(f64, f64)>) {
        let Some(mut sim) = self.viewer.sim.take() else {
            return;
        };
        sim.config = self.viewer.config.clone();
        self.worker_progress_frac = 0.02;
        self.viewer.status_text = format!("Running {} interval(s)...", intervals.len());
        let live_intra = self.viewer.live_intra_interval;
        self.worker = Some(ActiveWorkerHandle::spawn(WorkerJob::RunIntervals {
            sim,
            intervals,
            live_intra,
        }));
    }

    fn apply_deposit_spec(&mut self, dep: SubsurfaceDepositSpec) {
        if let Err(e) = self.ensure_active_simulation() {
            self.viewer.status_text = format!("Setup error: {e}");
            return;
        }
        self.viewer.config.subsurface.deposits.push(dep.clone());
        if let Some(ref mut sim) = self.viewer.sim {
            sim.config.subsurface.deposits.push(dep.clone());
            match sim.apply_subsurface_deposit(&dep, true) {
                Ok(n_faces) => {
                    self.viewer.sync_after_sim_mutation();
                    self.viewer.status_text = format!(
                        "Applied {:.1} m '{}' deposit onto {n_faces} mesh faces (saved Interval {})",
                        dep.thickness_m, dep.material_name, self.viewer.config.interval
                    );
                }
                Err(e) => {
                    self.viewer.status_text = format!("Deposit error: {e}");
                }
            }
        }
    }

    fn emplace_manual_crater_spec(
        &mut self,
        spec: &cratermaker_components::simulation::ManualCraterSpec,
    ) {
        if let Some(ref mut sim) = self.viewer.sim {
            sim.config = self.viewer.config.clone();
            match sim.emplace_crater(spec, true) {
                Ok(Some(rec)) => {
                    self.viewer.sync_after_sim_mutation();
                    self.viewer.inspect_lonlat(rec.longitude, rec.latitude);
                    self.viewer.status_text = format!(
                        "Emplaced crater #{} (D = {:.2} km, {}) at ({:+.2}°, {:+.2}°)",
                        rec.id,
                        rec.diameter * 1e-3,
                        rec.morphology_type,
                        rec.longitude,
                        rec.latitude
                    );
                }
                Ok(None) => {
                    self.viewer.status_text =
                        "Crater diameter was below mesh cell resolution — increase Diameter (km)."
                            .into();
                }
                Err(e) => {
                    self.viewer.status_text = format!("Emplace crater error: {e}");
                }
            }
        }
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
                match TerrainGpuRenderer::render_headless_png(&mut self.viewer, 2560, 1600, path) {
                    Ok(()) => {
                        self.viewer.status_text =
                            format!("Saved 2560x1600 3D PNG -> {}", path.display());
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
                if let Some(ref sim) = self.viewer.sim {
                    match sim.export_hpc_bundle(
                        dir,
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
                } else {
                    match export_repro_scripts(dir, &self.viewer.config, &self.viewer.schedule) {
                        Ok(_) => {
                            let slurm = dir.join("submit_rcac.slurm");
                            let script = format!(
                                "#!/bin/bash\n#SBATCH --account={account}\n#SBATCH --partition={partition}\n#SBATCH --cpus-per-task={cpus}\n#SBATCH --time={walltime}\nexport RAYON_NUM_THREADS={cpus}\nexport OMP_NUM_THREADS=1\npython3 run_simulation.py\n"
                            );
                            let _ = std::fs::write(&slurm, script);
                            self.viewer.status_text =
                                format!("Exported HPC SLURM bundle -> {}", slurm.display());
                        }
                        Err(e) => self.viewer.status_text = format!("HPC export failed: {e}"),
                    }
                }
            }
        }
    }

    fn poll_background_state(&mut self) {
        let mut finished_payload: Option<(Result<Box<Simulation>, String>, String)> = None;
        if let Some(ref worker) = self.worker {
            for ev in worker.drain_updates() {
                match ev {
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
                        self.viewer.status_text = format!(
                            "Interval {} ({interval_step}/{interval_total}): crater {}/{} (last D = {:.1} km)",
                            progress.interval,
                            progress.crater_index,
                            progress.total_craters,
                            progress.last_diameter_m * 1e-3
                        );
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
                        self.viewer.status_text = format!(
                            "Saved Interval {} ({:.1} -> {:.1} Ma): {} emplaced, {} observed",
                            summary.interval,
                            summary.time_start_ma,
                            summary.time_end_ma,
                            summary.emplaced_count,
                            summary.observed_count
                        );
                    }
                    WorkerUpdate::Finished { sim, status } => {
                        finished_payload = Some((sim, status));
                    }
                }
            }
        }

        if let Some((sim_res, status)) = finished_payload {
            self.worker = None;
            self.worker_progress_frac = 0.0;
            if let Ok(sim) = sim_res {
                self.viewer.attach_simulation(sim);
                self.inputs.sync_from_viewer(&self.viewer);
            }
            self.viewer.status_text = status;
        }

        if self.worker.is_none() && self.playback_playing {
            let step_dt = Duration::from_secs_f32(1.0 / self.playback_speed.fps().max(0.25));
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

        if self.worker.is_none()
            && self.last_watch_poll.elapsed() >= Duration::from_millis(1200)
            && let Some(ref mut mon) = self.watch_monitor
        {
            self.last_watch_poll = Instant::now();
            if mon.check_for_updates() {
                let dir = mon.local_sim_dir.clone();
                if let Ok(sim) = Simulation::open(&dir) {
                    let iv = sim.config.interval;
                    self.viewer.attach_simulation(Box::new(sim));
                    self.inputs.sync_from_viewer(&self.viewer);
                    self.viewer.status_text = format!(
                        "Watched simulation directory auto-reloaded Interval {iv} from {}",
                        dir.display()
                    );
                }
            }
        }
    }

    pub fn view(&self) -> Element<'_, Message> {
        let header = build_header(self);
        let viewport = terrain_viewport(
            &self.viewer,
            self.active_tool,
            self.shift_held,
            Message::Viewport,
        );
        let bottom = build_bottom_dock(self);

        let mut center_row = row![].height(Length::Fill);
        if self.left_open {
            center_row = center_row
                .push(build_left_sidebar(self))
                .push(rule::vertical(1));
        }
        center_row = center_row.push(viewport);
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
            stack![main_ui, build_modal_overlay(modal)].into()
        } else {
            main_ui
        }
    }
}

fn build_modal_overlay(modal: &ModalState) -> Element<'_, Message> {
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

        ModalState::ConfirmUnlockFullRegrid => column![
            text("Unlock Target & Surface (Full Regrid)?")
                .size(15)
                .style(text::danger),
            text(
                "Changing the target body or surface mesh topology invalidates existing simulation arrays. Confirming removes saved data inside the simulation directory and returns to unlocked setup mode."
            )
            .size(12),
            row![
                Space::new().width(Length::Fill),
                button(text("Cancel").size(12))
                    .style(button::secondary)
                    .on_press(Message::CloseModal),
                button(text("Delete Data & Unlock").size(12))
                    .style(button::danger)
                    .on_press(Message::ConfirmFullUnlockNow),
            ]
            .spacing(8),
        ]
        .spacing(12)
        .into(),

        ModalState::ConfirmOverwriteFutureIntervals {
            from_interval,
            intervals,
        } => column![
            text(format!(
                "Resume from Interval {from_interval} — Branch or Overwrite?"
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
                    .on_press(Message::BranchAndRunInstead(intervals.clone())),
                button(text("Overwrite Future Intervals").size(12))
                    .style(button::danger)
                    .on_press(Message::ConfirmOverwriteAndRun(intervals.clone())),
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
    };

    opaque(
        container(center(
            container(dialog_body)
                .width(Length::Fixed(470.0))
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
                    a: 0.55,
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
