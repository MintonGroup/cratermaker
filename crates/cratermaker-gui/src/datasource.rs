//! Background pure-Rust simulation execution worker, cancellation handle,
//! and [`SimulationDataSource`] directory watcher for local and remote HPC runs.

use crate::scene::LoadedScene;
use cratermaker_core::simulation::{
    IntervalSummary, ManualCraterSpec, PausedRunState, RasterApplySpec, RasterTarget,
    RunScheduleSpec, Simulation, SimulationConfig, SimulationProgress, SubsurfaceDepositSpec,
};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant, SystemTime};

const PROGRESS_EMIT_MIN_INTERVAL: Duration = Duration::from_millis(120);
const RSYNC_POLL_INTERVAL: Duration = Duration::from_secs(6);

/// Abstraction over local interactive [`Simulation`] runs vs watched local/HPC `sim_dir`s.
pub trait SimulationDataSource {
    /// Human-readable label of the data source backend.
    fn kind_label(&self) -> &'static str;
    /// Whether interactive surface mutations are disabled for this data source.
    fn is_read_only(&self) -> bool;
}

/// Asynchronous job executed on a dedicated background worker thread so heavy mesh generation,
/// GDAL DEM warping, crater emplacement, subsurface deposition, dataset loading, and multi-interval
/// cratering never block the 60 FPS `wgpu` UI and can always be cooperatively interrupted.
pub enum WorkerJob {
    /// Build a new `SurfaceGrid` and initialize `Interval 0`.
    BuildGrid(Box<SimulationConfig>),
    /// Open an existing `sim_dir`, `cratermaker.yaml`, or `.vtksz` scene archive from disk.
    OpenDataset(PathBuf),
    /// Execute one or more `(time_start_ma, time_end_ma)` cratering intervals (building the grid first if `sim` is `None`).
    RunIntervals {
        /// Existing simulation instance moved to the worker thread, or `None` to build from `config` first.
        sim: Option<Box<Simulation>>,
        /// Active configuration snapshot.
        config: Box<SimulationConfig>,
        /// Ordered `(time_start_ma, time_end_ma)` interval windows.
        intervals: Vec<(f64, f64)>,
        /// Whether to advance elapsed chronology and save intervals.
        track_chronology: bool,
        /// Whether to stream intra-interval surface elevation snapshots back to the viewport.
        live_intra: bool,
    },
    /// Resume a mid-interval paused checkpoint stored on `sim.paused_run`.
    ResumePausedRun {
        /// Simulation instance holding `paused_run`.
        sim: Box<Simulation>,
        /// Whether to stream intra-interval surface elevation snapshots back to the viewport.
        live_intra: bool,
    },
    /// Manually emplace a single crater (building the grid first if `sim` is `None`).
    EmplaceCrater {
        /// Existing simulation instance, or `None` to build from `config` first.
        sim: Option<Box<Simulation>>,
        /// Active configuration snapshot.
        config: Box<SimulationConfig>,
        /// Manual crater parameters.
        spec: ManualCraterSpec,
    },
    /// Sample and emplace a single stochastic crater from `schedule` (building the grid first if `sim` is `None`).
    SampleOneCrater {
        /// Existing simulation instance, or `None` to build from `config` first.
        sim: Option<Box<Simulation>>,
        /// Active configuration snapshot.
        config: Box<SimulationConfig>,
        /// Active run schedule specification.
        schedule: RunScheduleSpec,
    },
    /// Apply a subsurface stratigraphic deposit (building the grid first if `sim` is `None`).
    ApplyDeposit {
        /// Existing simulation instance, or `None` to build from `config` first.
        sim: Option<Box<Simulation>>,
        /// Active configuration snapshot.
        config: Box<SimulationConfig>,
        /// Stratigraphic deposit specification.
        deposit: SubsurfaceDepositSpec,
    },
    /// Sample rasters (files or URLs) onto elevation or a data layer (building the grid first if
    /// `sim` is `None`).
    ApplyRaster {
        /// Existing simulation instance, or `None` to build from `config` first.
        sim: Option<Box<Simulation>>,
        /// Active configuration snapshot.
        config: Box<SimulationConfig>,
        /// Rasters, target, region and resampling.
        spec: RasterApplySpec,
    },
}

/// Terminal outcome of a finished or cancelled [`WorkerJob`].
pub enum WorkerOutcome {
    /// Returns ownership of an active [`Simulation`] to the UI thread.
    SimulationReady {
        /// Resulting simulation instance.
        sim: Box<Simulation>,
        /// Status bar summary string.
        status: String,
        /// Whether to close the `Target & Surface Setup` dialog upon completion.
        close_setup: bool,
        /// Optional `(lon_deg, lat_deg)` point to inspect (e.g. newly emplaced crater center).
        inspect_lonlat: Option<(f64, f64)>,
    },
    /// Opened an existing `sim_dir` from `path`.
    DatasetSimOpened {
        /// Source directory path.
        path: PathBuf,
        /// Loaded simulation instance.
        sim: Box<Simulation>,
        /// Status bar summary string.
        status: String,
    },
    /// Opened a standalone static scene archive (`.vtksz`) from `path`.
    SceneOpened {
        /// Source file path.
        path: PathBuf,
        /// Loaded 3D scene.
        scene: Box<LoadedScene>,
        /// Status bar summary string.
        status: String,
    },
    /// Operation was cancelled or failed before creating/modifying a simulation; preserve existing UI state.
    AbortedNoChange {
        /// Status bar summary string.
        status: String,
    },
}

/// Telemetry and completion events streamed back from [`ActiveWorkerHandle`] to the Iced UI loop.
pub enum WorkerUpdate {
    /// Stage message and `[0.0, 1.0]` progress fraction emitted during grid generation or single-step jobs.
    StageProgress {
        /// Human-readable stage description.
        message: String,
        /// Progress fraction in `[0.0, 1.0]`.
        fraction: f32,
    },
    /// Throttled intra-interval crater progress update.
    IntraProgress {
        /// Latest formed crater telemetry.
        progress: SimulationProgress,
        /// 1-based index of the active interval in the current batch.
        interval_step: usize,
        /// Total intervals in the current batch.
        interval_total: usize,
        /// Optional live `face_elevation` snapshot (`m`).
        live_elev: Option<Vec<f64>>,
    },
    /// Notification emitted upon completing and saving one full interval.
    IntervalCompleted {
        /// Completed interval summary.
        summary: IntervalSummary,
        /// 1-based index of the completed interval in the current batch.
        interval_step: usize,
        /// Total intervals in the current batch.
        interval_total: usize,
        /// Saved `face_elevation` snapshot (`m`).
        live_elev: Vec<f64>,
    },
    /// Terminal message completing the background job.
    Finished(WorkerOutcome),
}

/// Handle to a running background simulation, grid-building, emplacement, or dataset-loading thread.
pub struct ActiveWorkerHandle {
    /// Human-readable description of the active background task.
    pub label: String,
    supports_pause: bool,
    cancel: Arc<AtomicBool>,
    abort_discard: Arc<AtomicBool>,
    rx: Mutex<Receiver<WorkerUpdate>>,
}

impl ActiveWorkerHandle {
    /// Spawn a background OS thread executing `job` and return its polling/cancellation handle.
    pub fn spawn(job: WorkerJob) -> Self {
        let (tx, rx) = mpsc::channel::<WorkerUpdate>();
        let cancel = Arc::new(AtomicBool::new(false));
        let abort_discard = Arc::new(AtomicBool::new(false));
        let cancel_bg = cancel.clone();
        let abort_bg = abort_discard.clone();

        let supports_pause = matches!(
            job,
            WorkerJob::RunIntervals { .. } | WorkerJob::ResumePausedRun { .. }
        );

        let label = match &job {
            WorkerJob::BuildGrid(cfg) => {
                format!(
                    "Building {} ({}) mesh...",
                    cfg.target.name, cfg.surface.model
                )
            }
            WorkerJob::OpenDataset(path) => {
                let name = path
                    .file_name()
                    .and_then(|s| s.to_str())
                    .unwrap_or("dataset");
                format!("Opening {name}...")
            }
            WorkerJob::RunIntervals {
                intervals,
                track_chronology,
                ..
            } => {
                if *track_chronology {
                    format!("Running {} interval(s)...", intervals.len())
                } else {
                    "Populating surface...".to_string()
                }
            }
            WorkerJob::ResumePausedRun { .. } => "Resuming simulation...".to_string(),
            WorkerJob::EmplaceCrater { .. } => "Emplacing crater...".to_string(),
            WorkerJob::SampleOneCrater { .. } => "Sampling +1 crater...".to_string(),
            WorkerJob::ApplyDeposit { deposit, .. } => {
                format!("Applying '{}' deposit...", deposit.material_name)
            }
            WorkerJob::ApplyRaster { spec, .. } => {
                format!("Reading {}...", raster_target_label(&spec.target))
            }
        };

        std::thread::spawn(move || {
            let emit_stage = |msg: &str, frac: f32| {
                let _ = tx.send(WorkerUpdate::StageProgress {
                    message: msg.to_string(),
                    fraction: frac.clamp(0.01, 0.99),
                });
            };

            let ensure_sim = |sim_opt: Option<Box<Simulation>>,
                              cfg: Box<SimulationConfig>|
             -> Result<(Box<Simulation>, bool), WorkerOutcome> {
                if let Some(mut existing) = sim_opt {
                    existing.config = *cfg;
                    return Ok((existing, false));
                }
                let mut stage_cb = |stage: &str, frac: f32| {
                    emit_stage(&format!("Building surface grid — {stage}"), frac * 0.5);
                };
                match Simulation::create_with_options(*cfg, Some(&cancel_bg), Some(&mut stage_cb)) {
                    Ok(created) => Ok((Box::new(created), true)),
                    Err(e) if e.is_cancelled() => Err(WorkerOutcome::AbortedNoChange {
                        status: "Operation cancelled during initial grid build.".into(),
                    }),
                    Err(e) => Err(WorkerOutcome::AbortedNoChange {
                        status: format!("Simulation setup error: {e}"),
                    }),
                }
            };

            match job {
                WorkerJob::BuildGrid(cfg) => {
                    let target_name = cfg.target.name.clone();
                    let surf_model = cfg.surface.model;
                    let mut stage_cb = |stage: &str, frac: f32| {
                        emit_stage(
                            &format!("Building {target_name} ({surf_model}) — {stage}"),
                            frac,
                        );
                    };
                    let outcome = match Simulation::create_with_options(
                        *cfg,
                        Some(&cancel_bg),
                        Some(&mut stage_cb),
                    ) {
                        Ok(sim) => {
                            let status = format!(
                                "Built {} {} grid ({} faces) -> {}",
                                sim.config.target.name,
                                sim.config.surface.model,
                                sim.grid.n_face,
                                sim.config.sim_dir.display()
                            );
                            WorkerOutcome::SimulationReady {
                                sim: Box::new(sim),
                                status,
                                close_setup: true,
                                inspect_lonlat: None,
                            }
                        }
                        Err(e) if e.is_cancelled() => WorkerOutcome::AbortedNoChange {
                            status: "Surface grid generation cancelled — previous state preserved."
                                .into(),
                        },
                        Err(e) => WorkerOutcome::AbortedNoChange {
                            status: format!("Grid build failed: {e}"),
                        },
                    };
                    let _ = tx.send(WorkerUpdate::Finished(outcome));
                }

                WorkerJob::OpenDataset(path) => {
                    emit_stage(&format!("Opening {}...", path.display()), 0.2);
                    let target_dir = if path.is_file()
                        && path.file_name().and_then(|s| s.to_str()) == Some("cratermaker.yaml")
                    {
                        path.parent().unwrap_or(&path).to_path_buf()
                    } else {
                        path.clone()
                    };

                    let outcome = if target_dir.is_dir()
                        && (target_dir.join("data").join("grid.zarr").is_dir()
                            || target_dir.join("grid.zarr").is_dir())
                    {
                        match Simulation::open_with_cancel(&target_dir, Some(&cancel_bg)) {
                            Ok(sim) => {
                                let status = format!(
                                    "Opened simulation ({} faces, Interval {}) from {}",
                                    sim.grid.n_face,
                                    sim.config.interval,
                                    target_dir.display()
                                );
                                WorkerOutcome::DatasetSimOpened {
                                    path: target_dir,
                                    sim: Box::new(sim),
                                    status,
                                }
                            }
                            Err(e) if e.is_cancelled() => WorkerOutcome::AbortedNoChange {
                                status: "Dataset open cancelled.".into(),
                            },
                            Err(e) => WorkerOutcome::AbortedNoChange {
                                status: format!("Open error: {e}"),
                            },
                        }
                    } else if cancel_bg.load(Ordering::Relaxed) {
                        WorkerOutcome::AbortedNoChange {
                            status: "Dataset open cancelled.".into(),
                        }
                    } else {
                        match LoadedScene::load_path(&path) {
                            Ok(scene) => {
                                let status = format!("Opened scene from {}", path.display());
                                WorkerOutcome::SceneOpened {
                                    path,
                                    scene: Box::new(scene),
                                    status,
                                }
                            }
                            Err(e) => WorkerOutcome::AbortedNoChange {
                                status: format!("Open error: {e}"),
                            },
                        }
                    };
                    let _ = tx.send(WorkerUpdate::Finished(outcome));
                }

                WorkerJob::EmplaceCrater { sim, config, spec } => {
                    let (mut sim, built_fresh) = match ensure_sim(sim, config) {
                        Ok(pair) => pair,
                        Err(aborted) => {
                            let _ = tx.send(WorkerUpdate::Finished(aborted));
                            return;
                        }
                    };
                    emit_stage("Forming crater, ejecta & slope collapse...", 0.65);
                    let outcome = match sim.emplace_crater_with_cancel(&spec, true, Some(&cancel_bg))
                    {
                        Ok(Some(rec)) => {
                            let iv = sim.config.interval;
                            let status = format!(
                                "Emplaced crater #{} (D = {:.2} km, {}) at ({:+.2}°, {:+.2}°) — advanced to Interval {iv}",
                                rec.id,
                                rec.diameter * 1e-3,
                                rec.morphology_type,
                                rec.longitude,
                                rec.latitude
                            );
                            WorkerOutcome::SimulationReady {
                                sim,
                                status,
                                close_setup: built_fresh,
                                inspect_lonlat: Some((rec.longitude, rec.latitude)),
                            }
                        }
                        Ok(None) => WorkerOutcome::SimulationReady {
                            sim,
                            status:
                                "Crater diameter was below mesh cell resolution — increase diameter."
                                    .into(),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                        Err(e) if e.is_cancelled() => WorkerOutcome::SimulationReady {
                            sim,
                            status: "Crater emplacement cancelled — surface unchanged.".into(),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                        Err(e) => WorkerOutcome::SimulationReady {
                            sim,
                            status: format!("Emplace crater error: {e}"),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                    };
                    let _ = tx.send(WorkerUpdate::Finished(outcome));
                }

                WorkerJob::SampleOneCrater {
                    sim,
                    config,
                    schedule,
                } => {
                    let (mut sim, built_fresh) = match ensure_sim(sim, config) {
                        Ok(pair) => pair,
                        Err(aborted) => {
                            let _ = tx.send(WorkerUpdate::Finished(aborted));
                            return;
                        }
                    };
                    emit_stage("Sampling & emplacing +1 crater...", 0.6);
                    let outcome = match sim
                        .step_single_sampled_crater_with_cancel(&schedule, Some(&cancel_bg))
                    {
                        Ok(Some(rec)) => {
                            let status = format!(
                                "Emplaced sampled crater #{} (D = {:.2} km) at ({:+.1}°, {:+.1}°)",
                                rec.id,
                                rec.diameter * 1e-3,
                                rec.longitude,
                                rec.latitude
                            );
                            WorkerOutcome::SimulationReady {
                                sim,
                                status,
                                close_setup: built_fresh,
                                inspect_lonlat: Some((rec.longitude, rec.latitude)),
                            }
                        }
                        Ok(None) => WorkerOutcome::SimulationReady {
                            sim,
                            status: "Sampled crater was smaller than mesh resolution".into(),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                        Err(e) if e.is_cancelled() => WorkerOutcome::SimulationReady {
                            sim,
                            status: "Sampled crater cancelled — surface unchanged.".into(),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                        Err(e) => WorkerOutcome::SimulationReady {
                            sim,
                            status: format!("Sample crater error: {e}"),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                    };
                    let _ = tx.send(WorkerUpdate::Finished(outcome));
                }

                WorkerJob::ApplyDeposit {
                    sim,
                    config,
                    deposit,
                } => {
                    let (mut sim, built_fresh) = match ensure_sim(sim, config) {
                        Ok(pair) => pair,
                        Err(aborted) => {
                            let _ = tx.send(WorkerUpdate::Finished(aborted));
                            return;
                        }
                    };
                    emit_stage("Applying subsurface deposit & saving interval...", 0.65);
                    let outcome = match sim.apply_subsurface_deposit_with_cancel(
                        &deposit,
                        true,
                        Some(&cancel_bg),
                    ) {
                        Ok(n_faces) => {
                            sim.config.subsurface.deposits.push(deposit.clone());
                            let iv = sim.config.interval;
                            let status = format!(
                                "Applied {:.1} m '{}' deposit onto {n_faces} mesh faces (saved Interval {iv})",
                                deposit.thickness_m, deposit.material_name
                            );
                            WorkerOutcome::SimulationReady {
                                sim,
                                status,
                                close_setup: built_fresh,
                                inspect_lonlat: None,
                            }
                        }
                        Err(e) if e.is_cancelled() => WorkerOutcome::SimulationReady {
                            sim,
                            status: "Deposit cancelled — stratigraphy unchanged.".into(),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                        Err(e) => WorkerOutcome::SimulationReady {
                            sim,
                            status: format!("Deposit error: {e}"),
                            close_setup: built_fresh,
                            inspect_lonlat: None,
                        },
                    };
                    let _ = tx.send(WorkerUpdate::Finished(outcome));
                }

                WorkerJob::ApplyRaster { sim, config, spec } => {
                    let (mut sim, built_fresh) = match ensure_sim(sim, config) {
                        Ok(pair) => pair,
                        Err(aborted) => {
                            let _ = tx.send(WorkerUpdate::Finished(aborted));
                            return;
                        }
                    };
                    let what = raster_target_label(&spec.target);
                    emit_stage(&format!("Reading raster data for {what}..."), 0.6);
                    let status = match sim.apply_raster_with_cancel(&spec, true, Some(&cancel_bg)) {
                        Ok(0) => {
                            format!("No raster data covers the selected region; {what} unchanged.")
                        }
                        Ok(n) => format!(
                            "Applied raster data to {what} at {n} mesh points (saved Interval {}).",
                            sim.config.interval
                        ),
                        Err(e) if e.is_cancelled() => {
                            format!("Raster cancelled — {what} unchanged.")
                        }
                        Err(e) => format!("Raster error: {e}"),
                    };
                    let _ = tx.send(WorkerUpdate::Finished(WorkerOutcome::SimulationReady {
                        sim,
                        status,
                        close_setup: built_fresh,
                        inspect_lonlat: None,
                    }));
                }

                WorkerJob::RunIntervals {
                    sim,
                    config,
                    intervals,
                    track_chronology,
                    live_intra,
                } => {
                    let (mut sim, built_fresh) = match ensure_sim(sim, config) {
                        Ok(pair) => pair,
                        Err(aborted) => {
                            let _ = tx.send(WorkerUpdate::Finished(aborted));
                            return;
                        }
                    };
                    let err_msg = run_or_resume_intervals(
                        &mut sim,
                        intervals,
                        track_chronology,
                        live_intra,
                        &cancel_bg,
                        &tx,
                    );
                    let status = if let Some(e) = err_msg {
                        format!("Simulation error: {e}")
                    } else if abort_bg.load(Ordering::Relaxed) {
                        let _ = sim.discard_paused_run();
                        format!(
                            "Cancelled — restored cleanly to saved Interval {}.",
                            sim.config.interval
                        )
                    } else {
                        build_worker_completion_status(&sim, &cancel_bg)
                    };
                    let _ = tx.send(WorkerUpdate::Finished(WorkerOutcome::SimulationReady {
                        sim,
                        status,
                        close_setup: built_fresh,
                        inspect_lonlat: None,
                    }));
                }

                WorkerJob::ResumePausedRun {
                    mut sim,
                    live_intra,
                } => {
                    let mut err_msg: Option<String> = None;
                    let mut last_emit = Instant::now();
                    let rem_after_active = sim
                        .paused_run
                        .as_ref()
                        .map(|p| (p.remaining_intervals.clone(), p.track_chronology))
                        .unwrap_or_default();
                    let total_iv = (rem_after_active.0.len() + 1).max(1);

                    {
                        let mut progress_cb =
                            make_progress_callback(&tx, &mut last_emit, 1, total_iv, live_intra);
                        match sim
                            .resume_active_paused_interval(Some(&cancel_bg), Some(&mut progress_cb))
                        {
                            Ok(Some(summary)) => {
                                if !summary.cancelled {
                                    let _ = tx.send(WorkerUpdate::IntervalCompleted {
                                        summary,
                                        interval_step: 1,
                                        interval_total: total_iv,
                                        live_elev: sim.face_elevation_slice().to_vec(),
                                    });
                                }
                            }
                            Ok(None) => {}
                            Err(e) => err_msg = Some(e.to_string()),
                        }
                    }

                    if err_msg.is_none() && !cancel_bg.load(Ordering::Relaxed) {
                        let next_ivs = sim
                            .paused_run
                            .take()
                            .map(|p| (p.remaining_intervals, p.track_chronology));
                        if let Some((rem, track_chron)) = next_ivs
                            && !rem.is_empty()
                        {
                            err_msg = run_or_resume_intervals(
                                &mut sim,
                                rem,
                                track_chron,
                                live_intra,
                                &cancel_bg,
                                &tx,
                            );
                        }
                    }

                    let status = if let Some(e) = err_msg {
                        format!("Simulation error while resuming: {e}")
                    } else if abort_bg.load(Ordering::Relaxed) {
                        let _ = sim.discard_paused_run();
                        format!(
                            "Cancelled — restored cleanly to saved Interval {}.",
                            sim.config.interval
                        )
                    } else {
                        build_worker_completion_status(&sim, &cancel_bg)
                    };
                    let _ = tx.send(WorkerUpdate::Finished(WorkerOutcome::SimulationReady {
                        sim,
                        status,
                        close_setup: false,
                        inspect_lonlat: None,
                    }));
                }
            }
        });

        Self {
            label,
            supports_pause,
            cancel,
            abort_discard,
            rx: Mutex::new(rx),
        }
    }

    /// Whether this background worker supports pausing with an in-memory resume checkpoint (`Populate` / `Run`).
    pub fn supports_pause(&self) -> bool {
        self.supports_pause
    }

    /// Whether cooperative pause or cancellation has already been requested.
    pub fn is_cancelling(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }

    /// Signal the background worker to pause cleanly, retaining any completed craters in memory.
    pub fn request_pause(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    /// Signal the background worker to abort immediately and roll back any unsaved in-flight state.
    pub fn request_cancel(&self) {
        self.abort_discard.store(true, Ordering::Relaxed);
        self.cancel.store(true, Ordering::Relaxed);
    }

    /// Drain all queued [`WorkerUpdate`] events without blocking.
    pub fn drain_updates(&self) -> Vec<WorkerUpdate> {
        let mut out = Vec::new();
        if let Ok(rx) = self.rx.lock() {
            while let Ok(ev) = rx.try_recv() {
                out.push(ev);
            }
        }
        out
    }
}

/// Poller for `HPC ▾ -> Watch simulation directory...` (local/SSHFS-mounted or `rsync`-mirrored HPC run folder).
#[derive(Clone, Debug)]
pub struct WatchedDirMonitor {
    /// Local path of the watched simulation directory.
    pub local_sim_dir: PathBuf,
    /// Optional remote `user@host:/path/` source synced periodically via `rsync -az`.
    pub remote_rsync_source: Option<String>,
    last_seen_mtime: Option<SystemTime>,
    last_rsync_check: Option<Instant>,
}

impl SimulationDataSource for WatchedDirMonitor {
    fn kind_label(&self) -> &'static str {
        if self.remote_rsync_source.is_some() {
            "Remote HPC (rsync)"
        } else {
            "Watched sim_dir"
        }
    }

    fn is_read_only(&self) -> bool {
        true
    }
}

impl WatchedDirMonitor {
    /// Create a directory watcher for `local_sim_dir` with optional periodic `rsync` pull.
    pub fn new(local_sim_dir: PathBuf, remote_rsync_source: Option<String>) -> Self {
        let mtime = Self::probe_mtime(&local_sim_dir);
        Self {
            local_sim_dir,
            remote_rsync_source: remote_rsync_source.filter(|s| !s.trim().is_empty()),
            last_seen_mtime: mtime,
            last_rsync_check: None,
        }
    }

    fn probe_mtime(sim_dir: &Path) -> Option<SystemTime> {
        let candidates = [
            sim_dir
                .join("data")
                .join("surface.zarr")
                .join("cratermaker_index.json"),
            sim_dir.join("surface.zarr").join("cratermaker_index.json"),
            sim_dir.join("cratermaker.yaml"),
        ];
        candidates
            .iter()
            .filter_map(|p| fs::metadata(p).ok()?.modified().ok())
            .max()
    }

    /// Check if new intervals have landed (running incremental `rsync -az` periodically if configured).
    pub fn check_for_updates(&mut self) -> bool {
        if let Some(ref remote) = self.remote_rsync_source {
            let due = self
                .last_rsync_check
                .is_none_or(|t| t.elapsed() >= RSYNC_POLL_INTERVAL);
            if due {
                self.last_rsync_check = Some(Instant::now());
                let _ = fs::create_dir_all(&self.local_sim_dir);
                let _ = Command::new("rsync")
                    .arg("-az")
                    .arg(remote)
                    .arg(&self.local_sim_dir)
                    .status();
            }
        }
        let cur = Self::probe_mtime(&self.local_sim_dir);
        if cur.is_some() && cur != self.last_seen_mtime {
            self.last_seen_mtime = cur;
            true
        } else {
            false
        }
    }
}

fn make_progress_callback<'a>(
    tx: &'a mpsc::Sender<WorkerUpdate>,
    last_emit: &'a mut Instant,
    interval_step: usize,
    interval_total: usize,
    live_intra: bool,
) -> impl FnMut(&SimulationProgress, &[f64], &[f64]) + 'a {
    let interval_total = interval_total.max(1);
    move |prog: &SimulationProgress, face_elev: &[f64], _node_elev: &[f64]| {
        if last_emit.elapsed() >= PROGRESS_EMIT_MIN_INTERVAL
            || prog.crater_index == prog.total_craters
        {
            *last_emit = Instant::now();
            let live_elev = live_intra.then(|| face_elev.to_vec());
            let _ = tx.send(WorkerUpdate::IntraProgress {
                progress: prog.clone(),
                interval_step,
                interval_total,
                live_elev,
            });
        }
    }
}

fn run_or_resume_intervals(
    sim: &mut Simulation,
    intervals: Vec<(f64, f64)>,
    track_chronology: bool,
    live_intra: bool,
    cancel_bg: &AtomicBool,
    tx: &mpsc::Sender<WorkerUpdate>,
) -> Option<String> {
    let total_iv = intervals.len().max(1);
    let mut last_emit = Instant::now();

    for (step_i, &(t_start, t_end)) in intervals.iter().enumerate() {
        if cancel_bg.load(Ordering::Relaxed) {
            sim.paused_run = Some(PausedRunState {
                active_interval: None,
                remaining_intervals: intervals[step_i..].to_vec(),
                track_chronology,
            });
            return None;
        }
        let step_num = step_i + 1;
        let mut progress_cb =
            make_progress_callback(tx, &mut last_emit, step_num, total_iv, live_intra);

        match sim.populate_interval_with_options(
            t_start,
            t_end,
            None,
            track_chronology,
            Some(cancel_bg),
            Some(&mut progress_cb),
        ) {
            Ok(summary) => {
                if summary.cancelled {
                    if let Some(ref mut p) = sim.paused_run {
                        p.remaining_intervals = intervals[step_i + 1..].to_vec();
                        p.track_chronology = track_chronology;
                    }
                    return None;
                }
                let _ = tx.send(WorkerUpdate::IntervalCompleted {
                    summary,
                    interval_step: step_num,
                    interval_total: total_iv,
                    live_elev: sim.face_elevation_slice().to_vec(),
                });
            }
            Err(e) => return Some(e.to_string()),
        }
    }
    None
}

fn build_worker_completion_status(sim: &Simulation, cancel_bg: &AtomicBool) -> String {
    if cancel_bg.load(Ordering::Relaxed) || sim.has_paused_run() {
        if let Some((done, total, rem_iv)) = sim.paused_status_counts() {
            if total > 0 {
                format!(
                    "Simulation paused — {done}/{total} craters formed in current interval ({rem_iv} interval(s) remaining). Click Resume to continue."
                )
            } else {
                format!(
                    "Simulation paused at Interval {} ({rem_iv} interval(s) remaining). Click Resume to continue.",
                    sim.config.interval
                )
            }
        } else {
            format!(
                "Simulation paused at Interval {} — state retained in memory.",
                sim.config.interval
            )
        }
    } else {
        format!(
            "Completed — now at Interval {} ({:.1} Ma, {} observed craters)",
            sim.config.interval,
            sim.config.time_ma,
            sim.observed_craters.len()
        )
    }
}

/// How a raster target is named in status messages.
fn raster_target_label(target: &RasterTarget) -> String {
    match target {
        RasterTarget::Elevation => "elevation".to_string(),
        RasterTarget::DataLayer { name, .. } => format!("data layer '{name}'"),
    }
}
