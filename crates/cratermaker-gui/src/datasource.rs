//! Background pure-Rust simulation execution worker, cancellation handle,
//! and `SimulationDataSource` directory watcher for local & remote HPC runs.

use cratermaker_components::simulation::{
    IntervalSummary, RunScheduleSpec, Simulation, SimulationConfig, SimulationProgress,
};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant, SystemTime};

/// Clean abstraction over local interactive `Simulation` runs vs watched local/HPC `sim_dir`s,
/// keeping a clean seam for future SSH/gRPC remote daemon streaming.
pub trait SimulationDataSource {
    fn kind_label(&self) -> &'static str;
    fn is_read_only(&self) -> bool;
}

/// Asynchronous job executed on a dedicated background worker thread so heavy mesh generation,
/// GDAL DEM warping, and multi-interval cratering never block the 60 FPS `wgpu` UI.
pub enum WorkerJob {
    BuildGrid(Box<SimulationConfig>),
    RunIntervals {
        sim: Box<Simulation>,
        intervals: Vec<(f64, f64)>,
        live_intra: bool,
    },
    SampleOneCrater {
        sim: Box<Simulation>,
        schedule: RunScheduleSpec,
    },
}

/// Telemetry & completion events streamed back from [`ActiveWorkerHandle`] to the Iced UI loop.
pub enum WorkerUpdate {
    IntraProgress {
        progress: SimulationProgress,
        interval_step: usize,
        interval_total: usize,
        live_elev: Option<Vec<f64>>,
    },
    IntervalCompleted {
        summary: IntervalSummary,
        interval_step: usize,
        interval_total: usize,
        live_elev: Vec<f64>,
    },
    Finished {
        sim: Result<Box<Simulation>, String>,
        status: String,
    },
}

/// Handle to a running background simulation or grid-building thread.
pub struct ActiveWorkerHandle {
    pub label: String,
    cancel: Arc<AtomicBool>,
    rx: Mutex<Receiver<WorkerUpdate>>,
}

impl ActiveWorkerHandle {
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
            WorkerJob::RunIntervals { intervals, .. } => {
                format!("Running {} interval(s)...", intervals.len())
            }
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
                live_intra,
            } => {
                let total_iv = intervals.len().max(1);
                let mut completed_steps = 0usize;
                let mut last_emit = Instant::now();
                let mut err_msg: Option<String> = None;

                for (step_i, &(t_start, t_end)) in intervals.iter().enumerate() {
                    if cancel_bg.load(Ordering::Relaxed) {
                        break;
                    }
                    let step_num = step_i + 1;
                    let tx_prog = &tx;
                    let mut progress_cb =
                        |prog: &SimulationProgress,
                         face_elev: &ndarray::Array1<f64>,
                         _node_elev: &ndarray::Array1<f64>| {
                            if last_emit.elapsed() >= Duration::from_millis(110)
                                || prog.crater_index == prog.total_craters
                            {
                                last_emit = Instant::now();
                                let snap = if live_intra {
                                    Some(face_elev.to_vec())
                                } else {
                                    None
                                };
                                let _ = tx_prog.send(WorkerUpdate::IntraProgress {
                                    progress: prog.clone(),
                                    interval_step: step_num,
                                    interval_total: total_iv,
                                    live_elev: snap,
                                });
                            }
                        };

                    match sim.populate_interval(
                        t_start,
                        t_end,
                        None,
                        Some(&cancel_bg),
                        Some(&mut progress_cb),
                    ) {
                        Ok(summary) => {
                            if summary.cancelled {
                                break;
                            }
                            completed_steps += 1;
                            let _ = tx.send(WorkerUpdate::IntervalCompleted {
                                summary,
                                interval_step: step_num,
                                interval_total: total_iv,
                                live_elev: sim.face_elevation.to_vec(),
                            });
                        }
                        Err(e) => {
                            err_msg = Some(e.to_string());
                            break;
                        }
                    }
                }

                // If paused mid-interval, reload last cleanly persisted interval so `sim` stays consistent
                if cancel_bg.load(Ordering::Relaxed) {
                    let saved_last = sim.max_saved_interval();
                    let _ = sim.load_interval(saved_last);
                }

                let status = if let Some(e) = err_msg {
                    format!("Simulation error after {completed_steps} interval(s): {e}")
                } else if cancel_bg.load(Ordering::Relaxed) {
                    format!(
                        "Paused at Interval {} ({completed_steps}/{total_iv} step(s) saved)",
                        sim.config.interval
                    )
                } else {
                    format!(
                        "Completed {completed_steps} interval(s) — now at Interval {} ({:.1} Ma, {} observed craters)",
                        sim.config.interval,
                        sim.config.time_ma,
                        sim.observed_craters.len()
                    )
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

    pub fn request_pause(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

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

/// Poller for `HPC ▾ -> Watch sim_dir...` (local/SSHFS-mounted or `rsync`-mirrored HPC run folder).
#[derive(Clone, Debug)]
pub struct WatchedDirMonitor {
    pub local_sim_dir: PathBuf,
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

    /// Check if new intervals have landed (running incremental `rsync -az` every ~6s if configured).
    pub fn check_for_updates(&mut self) -> bool {
        if let Some(ref remote) = self.remote_rsync_source {
            let due = self
                .last_rsync_check
                .is_none_or(|t| t.elapsed() >= Duration::from_secs(6));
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
