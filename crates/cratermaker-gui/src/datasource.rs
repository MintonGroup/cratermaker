//! Background pure-Rust simulation execution worker, cancellation handle,
//! and [`SimulationDataSource`] directory watcher for local and remote HPC runs.

use cratermaker_core::simulation::{
    IntervalSummary, PausedRunState, RunScheduleSpec, Simulation, SimulationConfig,
    SimulationProgress,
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
/// GDAL DEM warping, and multi-interval cratering never block the 60 FPS `wgpu` UI.
pub enum WorkerJob {
    /// Build a new `SurfaceGrid` and initialize `Interval 0`.
    BuildGrid(Box<SimulationConfig>),
    /// Execute one or more `(time_start_ma, time_end_ma)` cratering intervals.
    RunIntervals {
        /// Simulation instance moved to the worker thread during execution.
        sim: Box<Simulation>,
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
    /// Sample and emplace a single stochastic crater from `schedule`.
    SampleOneCrater {
        /// Simulation instance.
        sim: Box<Simulation>,
        /// Active run schedule specification.
        schedule: RunScheduleSpec,
    },
}

/// Telemetry and completion events streamed back from [`ActiveWorkerHandle`] to the Iced UI loop.
pub enum WorkerUpdate {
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
    /// Terminal message returning ownership of [`Simulation`] to the UI thread.
    Finished {
        /// Resulting simulation state or error message.
        sim: Result<Box<Simulation>, String>,
        /// Status bar summary string.
        status: String,
    },
}

/// Handle to a running background simulation or grid-building thread.
pub struct ActiveWorkerHandle {
    /// Human-readable description of the active background task.
    pub label: String,
    cancel: Arc<AtomicBool>,
    rx: Mutex<Receiver<WorkerUpdate>>,
}

impl ActiveWorkerHandle {
    /// Spawn a background OS thread executing `job` and return its polling/cancellation handle.
    pub fn spawn(job: WorkerJob) -> Self {
        let (tx, rx) = mpsc::channel::<WorkerUpdate>();
        let cancel = Arc::new(AtomicBool::new(false));
        let cancel_bg = cancel.clone();

        let label = match &job {
            WorkerJob::BuildGrid(cfg) => {
                format!(
                    "Building {} ({}) mesh...",
                    cfg.target.name, cfg.surface.model
                )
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
            WorkerJob::SampleOneCrater { .. } => "Sampling +1 crater...".to_string(),
        };

        std::thread::spawn(move || match job {
            WorkerJob::BuildGrid(cfg) => {
                let res = Simulation::create(*cfg)
                    .map(Box::new)
                    .map_err(|e| e.to_string());
                let status = match &res {
                    Ok(sim) => format!(
                        "Built {} {} grid ({} faces) -> {}",
                        sim.config.target.name,
                        sim.config.surface.model,
                        sim.grid.n_face,
                        sim.config.sim_dir.display()
                    ),
                    Err(e) => format!("Grid build failed: {e}"),
                };
                let _ = tx.send(WorkerUpdate::Finished { sim: res, status });
            }
            WorkerJob::SampleOneCrater { mut sim, schedule } => {
                match sim.step_single_sampled_crater(&schedule) {
                    Ok(Some(rec)) => {
                        let status = format!(
                            "Emplaced sampled crater #{} (D = {:.2} km) at ({:+.1}°, {:+.1}°)",
                            rec.id,
                            rec.diameter * 1e-3,
                            rec.longitude,
                            rec.latitude
                        );
                        let _ = tx.send(WorkerUpdate::Finished {
                            sim: Ok(sim),
                            status,
                        });
                    }
                    Ok(None) => {
                        let _ = tx.send(WorkerUpdate::Finished {
                            sim: Ok(sim),
                            status: "Sampled crater was smaller than mesh resolution".into(),
                        });
                    }
                    Err(e) => {
                        let _ = tx.send(WorkerUpdate::Finished {
                            sim: Ok(sim),
                            status: format!("Sample crater error: {e}"),
                        });
                    }
                }
            }
            WorkerJob::RunIntervals {
                mut sim,
                intervals,
                track_chronology,
                live_intra,
            } => {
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
                } else {
                    build_worker_completion_status(&sim, &cancel_bg)
                };
                let _ = tx.send(WorkerUpdate::Finished {
                    sim: Ok(sim),
                    status,
                });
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
                } else {
                    build_worker_completion_status(&sim, &cancel_bg)
                };
                let _ = tx.send(WorkerUpdate::Finished {
                    sim: Ok(sim),
                    status,
                });
            }
        });

        Self {
            label,
            cancel,
            rx: Mutex::new(rx),
        }
    }

    /// Signal the background worker to pause cleanly after the current crater finishes.
    pub fn request_pause(&self) {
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
