//! PyO3 bindings for `cratermaker_core::progress` (`TerminalProgress` and terminal log helpers).

use cratermaker_core::progress::{
    CapturedProgressSink, ProgressMode, TerminalProgress, current_active_progress,
    is_stderr_interactive_tty as core_is_stderr_tty,
    is_stdout_interactive_tty as core_is_stdout_tty,
    log_terminal_message as core_log_terminal_message, terminal_columns as core_terminal_columns,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::sync::Arc;

fn parse_mode(mode: &str) -> PyResult<ProgressMode> {
    match mode.trim().to_ascii_lowercase().as_str() {
        "disabled" | "off" | "none" | "quiet" => Ok(ProgressMode::Disabled),
        "tty" | "interactive" => Ok(ProgressMode::InteractiveTty),
        "summary" | "nontty" | "non_tty" | "batch" => Ok(ProgressMode::NonTtySummary),
        other => Err(PyValueError::new_err(format!(
            "Invalid progress mode '{other}'. Expected 'tty', 'summary', or 'disabled'."
        ))),
    }
}

fn mode_name(mode: ProgressMode) -> &'static str {
    match mode {
        ProgressMode::Disabled => "disabled",
        ProgressMode::InteractiveTty => "tty",
        ProgressMode::NonTtySummary => "summary",
    }
}

/// Rust-backed resize-safe progress bar and synchronized log controller.
#[pyclass(name = "TerminalProgress")]
pub struct PyTerminalProgress {
    pub inner: Arc<TerminalProgress>,
    captured: Option<Arc<CapturedProgressSink>>,
}

#[pymethods]
impl PyTerminalProgress {
    /// Start a dual-column simulation run progress controller.
    #[staticmethod]
    #[pyo3(signature = (total_intervals, initial_interval=0, quiet=false, leave=true))]
    pub fn simulation(
        total_intervals: usize,
        initial_interval: usize,
        quiet: bool,
        leave: bool,
    ) -> Self {
        Self {
            inner: TerminalProgress::new_simulation(
                total_intervals,
                initial_interval,
                quiet,
                leave,
            ),
            captured: None,
        }
    }

    /// Start a single-column task progress bar (automatically nesting as a subtask if an
    /// interactive dual-column simulation bar is active).
    #[staticmethod]
    #[pyo3(signature = (desc, unit="", total=0, quiet=false, leave=false))]
    pub fn task(desc: &str, unit: &str, total: usize, quiet: bool, leave: bool) -> Self {
        Self {
            inner: TerminalProgress::new_task(desc, unit, total, quiet, leave),
            captured: None,
        }
    }

    /// Create an in-memory captured dual-column controller for unit testing resize and log interleaving.
    #[staticmethod]
    #[pyo3(signature = (total_intervals, initial_interval=0, mode="tty", cols=120, ascii=false, leave=true))]
    pub fn simulation_captured(
        total_intervals: usize,
        initial_interval: usize,
        mode: &str,
        cols: usize,
        ascii: bool,
        leave: bool,
    ) -> PyResult<Self> {
        let pmode = parse_mode(mode)?;
        let sink = CapturedProgressSink::new(cols);
        let inner = TerminalProgress::new_simulation_for_test(
            total_intervals,
            initial_interval,
            pmode,
            ascii,
            leave,
            Arc::clone(&sink),
        );
        Ok(Self {
            inner,
            captured: Some(sink),
        })
    }

    /// Create an in-memory captured single-column task controller for unit testing.
    #[staticmethod]
    #[pyo3(signature = (desc, unit="", total=0, mode="tty", cols=120, ascii=false, leave=false))]
    pub fn task_captured(
        desc: &str,
        unit: &str,
        total: usize,
        mode: &str,
        cols: usize,
        ascii: bool,
        leave: bool,
    ) -> PyResult<Self> {
        let pmode = parse_mode(mode)?;
        let sink = CapturedProgressSink::new(cols);
        let inner = TerminalProgress::new_task_for_test(
            desc,
            unit,
            total,
            pmode,
            ascii,
            leave,
            Arc::clone(&sink),
        );
        Ok(Self {
            inner,
            captured: Some(sink),
        })
    }

    /// Active mode string: `'tty'`, `'summary'`, or `'disabled'`.
    #[getter]
    pub fn mode(&self) -> &'static str {
        mode_name(self.inner.mode())
    }

    /// Whether live interactive ANSI rendering is active.
    #[getter]
    pub fn is_interactive(&self) -> bool {
        self.inner.is_interactive()
    }

    /// Begin interval `interval_1based` (`1..=total_intervals`) with optional `time_label`.
    #[pyo3(signature = (interval_1based, time_label=None))]
    pub fn begin_interval(&self, interval_1based: usize, time_label: Option<&str>) {
        self.inner.begin_interval(interval_1based, time_label);
    }

    /// Transition the current interval to crater emplacement with `total` craters.
    pub fn begin_emplacement(&self, total: usize) {
        self.inner.begin_emplacement(total);
    }

    /// Update current position `(done, total)` (throttled lock-free fast path).
    pub fn set_position(&self, done: usize, total: usize) {
        self.inner.set_position(done, total);
    }

    /// Advance current position by `delta`.
    #[pyo3(signature = (delta=1))]
    pub fn advance(&self, delta: usize) {
        self.inner.advance(delta);
    }

    /// Transition the current interval into the `save()` / `save_actions` phase.
    #[pyo3(signature = (time_label=None))]
    pub fn begin_saving(&self, time_label: Option<&str>) {
        self.inner.begin_saving(time_label);
    }

    /// Mark the current interval complete (emitting plain summary line in `'summary'` mode).
    #[pyo3(signature = (time_label=None))]
    pub fn finish_interval(&self, time_label: Option<&str>) {
        self.inner.finish_interval(time_label);
    }

    /// Update description or simulation time label.
    pub fn set_description(&self, text: &str) {
        self.inner.set_description(text);
    }

    /// Write a log line cleanly above any active interactive progress bar.
    #[pyo3(signature = (text, is_stderr=false))]
    pub fn log_line(&self, text: &str, is_stderr: bool) {
        self.inner.log_line(text, is_stderr);
    }

    /// Force an immediate redraw of the active bar.
    pub fn redraw(&self) {
        self.inner.redraw_now();
    }

    /// Finalize and clean up the progress bar.
    #[pyo3(signature = (final_time_label=None))]
    pub fn finish(&self, final_time_label: Option<&str>) {
        self.inner.finish(final_time_label);
    }

    /// Set simulated column count on a `*_captured` test instance.
    pub fn set_captured_columns(&self, cols: usize) {
        if let Some(ref cap) = self.captured {
            cap.set_columns(cols);
        }
    }

    /// Drain captured output from a `*_captured` test instance.
    pub fn take_captured_output(&self) -> String {
        match self.captured {
            Some(ref cap) => cap.take_output(),
            None => String::new(),
        }
    }
}

/// Write a log line through the global active terminal progress controller (if any).
#[pyfunction]
#[pyo3(signature = (text, is_stderr=false))]
pub fn log_terminal_message(text: &str, is_stderr: bool) {
    core_log_terminal_message(text, is_stderr);
}

/// Return `True` if an interactive Rust progress bar is currently active.
#[pyfunction]
pub fn has_active_progress() -> bool {
    current_active_progress().is_some()
}

/// Return `True` if OS `stderr` (`fd 2`) is an interactive ANSI-capable terminal.
#[pyfunction]
pub fn is_stderr_interactive_tty() -> bool {
    core_is_stderr_tty()
}

/// Return `True` if OS `stdout` (`fd 1`) is an interactive terminal.
#[pyfunction]
pub fn is_stdout_interactive_tty() -> bool {
    core_is_stdout_tty()
}

/// Query live terminal column width.
#[pyfunction]
pub fn terminal_columns() -> usize {
    core_terminal_columns()
}
