//! Resize-safe terminal progress bars and synchronized message logging.
//!
//! Provides two coordinated terminal progress layouts:
//! - **Dual-column simulation bar**: left column tracks intra-interval crater emplacement (or active
//!   save/subtask stage); right column tracks overall multi-interval simulation progress, simulation
//!   epoch, elapsed wall time, and ETA.
//! - **Single-column task bar**: standalone progress bar for exports, animations, dataset conversion,
//!   and storage migration, which automatically attaches as a subtask if a parent simulation bar is
//!   already active on the terminal.
//!
//! By querying the live terminal width before every draw and capping the rendered line strictly below
//! `term_cols` on a single physical row, terminal window resizing never causes multi-line cursor drift.
//! All log messages (`stdout` and `stderr`) pass through [`TerminalProgress::log_line`], which
//! atomically clears the active bar, writes the log line into normal scrollback, and redraws the bar.

use std::io::{IsTerminal, Write};
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock, Weak};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

/// Minimum interval (nanoseconds) between throttled progress redraws (`40 ms` = 25 Hz).
const MIN_REDRAW_INTERVAL_NS: u64 = 40_000_000;
/// Background resize & elapsed-clock poll cadence (`80 ms`).
const TICKER_POLL_MS: u64 = 80;
/// Maximum rendered bar line width so ultrawide terminals stay compact and readable.
const MAX_RENDER_COLS: usize = 132;
/// Default fallback column count when OS ioctl and `$COLUMNS` are unavailable.
const DEFAULT_COLS: usize = 100;

const BLOCK_EIGHTHS: [char; 8] = [' ', '▏', '▎', '▍', '▌', '▋', '▊', '▉'];

/// Output mode selected for a progress session.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ProgressMode {
    /// Suppress all progress bars and interval summaries (explicit `log_line` still writes).
    Disabled,
    /// Live 1-line ANSI status bar on `stderr` with synchronized `stdout`/`stderr` log clearing.
    InteractiveTty,
    /// Redirected non-TTY output (e.g., HPC/SLURM batch log): plain-text per-interval summary lines,
    /// zero `\r` or ANSI escape sequences.
    NonTtySummary,
}

/// Active phase of the current simulation interval (left column of dual-column mode).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum IntervalPhase {
    /// Sampling crater population prior to emplacement.
    Sampling,
    /// Forming craters on the surface (`done` of `total`).
    Emplacing { done: usize, total: usize },
    /// Running interval-end save and `save_actions` (with optional nested subtask).
    Saving {
        subtask: Option<(String, usize, usize)>,
    },
    /// Completed interval (`total` craters formed).
    Completed { total: usize },
}

/// Snapshot of dual-column simulation progress used by pure formatting functions.
#[derive(Clone, Debug)]
pub struct DualProgressSnapshot {
    /// 1-based current interval index (`1..=total_intervals`).
    pub current_interval: usize,
    /// Total number of intervals in the run (`>= 1`).
    pub total_intervals: usize,
    /// Starting interval at the beginning of this session (`0..total_intervals`), used for accurate ETA on resumed runs.
    pub initial_interval: usize,
    /// Human-readable simulation time label (e.g. `"2.64 Gy bp"`), if available.
    pub time_label: String,
    /// Current intra-interval phase.
    pub phase: IntervalPhase,
    /// Elapsed wall-clock seconds since this run session started.
    pub elapsed_secs: f64,
}

/// Snapshot of single-column task progress used by pure formatting functions.
#[derive(Clone, Debug)]
pub struct SingleProgressSnapshot {
    /// Short task description (e.g. `"Rendering animation frames"`).
    pub desc: String,
    /// Unit noun (e.g. `"frame"`, `"crater"`, `"interval"`).
    pub unit: String,
    /// Completed items.
    pub done: usize,
    /// Total items (`0` if indeterminate).
    pub total: usize,
    /// Elapsed wall-clock seconds.
    pub elapsed_secs: f64,
}

// ---------------------------------------------------------------------------
// OS Terminal Detection & Live Column Width Query (Zero External Crate Deps)
// ---------------------------------------------------------------------------

/// Return `true` if environment variables disable progress output (`CRATERMAKER_NO_PROGRESS`,
/// `TQDM_DISABLE`, or `PYVISTA_BUILDING_GALLERY`).
pub fn is_progress_env_disabled() -> bool {
    for key in ["CRATERMAKER_NO_PROGRESS", "TQDM_DISABLE"] {
        if let Ok(val) = std::env::var(key) {
            let v = val.trim();
            if v == "1"
                || v.eq_ignore_ascii_case("true")
                || v.eq_ignore_ascii_case("yes")
                || v.eq_ignore_ascii_case("on")
            {
                return true;
            }
        }
    }
    if let Ok(val) = std::env::var("PYVISTA_BUILDING_GALLERY") {
        let v = val.trim();
        if v == "1" || v.eq_ignore_ascii_case("true") {
            return true;
        }
    }
    false
}

/// Return `true` if `stderr` is attached to an interactive OS terminal that supports ANSI control codes.
pub fn is_stderr_interactive_tty() -> bool {
    if !std::io::stderr().is_terminal() {
        return false;
    }
    if let Ok(term) = std::env::var("TERM")
        && term.eq_ignore_ascii_case("dumb")
    {
        return false;
    }
    ensure_windows_vt_mode();
    true
}

/// Return `true` if `stdout` is attached to an interactive OS terminal.
pub fn is_stdout_interactive_tty() -> bool {
    std::io::stdout().is_terminal()
}

/// Return `true` when ASCII-only bar characters should be preferred over Unicode block elements.
pub fn prefer_ascii_bars() -> bool {
    if let Ok(v) = std::env::var("CRATERMAKER_ASCII_PROGRESS")
        && (v == "1" || v.eq_ignore_ascii_case("true"))
    {
        return true;
    }
    if let Ok(term) = std::env::var("TERM")
        && (term.eq_ignore_ascii_case("linux") || term.eq_ignore_ascii_case("vt100"))
    {
        return true;
    }
    false
}

fn terminal_reflows_wrapped_lines() -> bool {
    if std::env::var_os("TMUX").is_some() {
        return false;
    }
    if let Ok(term) = std::env::var("TERM")
        && term.starts_with("screen")
    {
        return false;
    }
    true
}

/// Query the live column width of the controlling terminal (`stderr`, falling back to `stdout`,
/// `$COLUMNS`, or `100`).
pub fn terminal_columns() -> usize {
    if let Some(cols) = os_terminal_columns()
        && cols > 0
    {
        return cols;
    }
    if let Ok(val) = std::env::var("COLUMNS")
        && let Ok(parsed) = val.trim().parse::<usize>()
        && parsed > 0
    {
        return parsed;
    }
    DEFAULT_COLS
}

#[cfg(unix)]
fn os_terminal_columns() -> Option<usize> {
    #[repr(C)]
    struct Winsize {
        ws_row: u16,
        ws_col: u16,
        ws_xpixel: u16,
        ws_ypixel: u16,
    }

    #[cfg(any(
        target_os = "macos",
        target_os = "ios",
        target_os = "freebsd",
        target_os = "netbsd",
        target_os = "openbsd",
        target_os = "dragonfly"
    ))]
    const TIOCGWINSZ: std::ffi::c_ulong = 0x4008_7468;

    #[cfg(any(target_os = "linux", target_os = "android"))]
    const TIOCGWINSZ: std::ffi::c_ulong = 0x5413;

    #[cfg(not(any(
        target_os = "macos",
        target_os = "ios",
        target_os = "freebsd",
        target_os = "netbsd",
        target_os = "openbsd",
        target_os = "dragonfly",
        target_os = "linux",
        target_os = "android"
    )))]
    {
        None
    }

    #[cfg(any(
        target_os = "macos",
        target_os = "ios",
        target_os = "freebsd",
        target_os = "netbsd",
        target_os = "openbsd",
        target_os = "dragonfly",
        target_os = "linux",
        target_os = "android"
    ))]
    {
        unsafe extern "C" {
            fn ioctl(fd: std::ffi::c_int, request: std::ffi::c_ulong, ...) -> std::ffi::c_int;
        }

        for fd in [2, 1] {
            let mut ws = Winsize {
                ws_row: 0,
                ws_col: 0,
                ws_xpixel: 0,
                ws_ypixel: 0,
            };
            // SAFETY: `ws` is a valid stack-allocated `winsize` struct passed to `TIOCGWINSZ`.
            let rc = unsafe { ioctl(fd, TIOCGWINSZ, &mut ws) };
            if rc == 0 && ws.ws_col > 0 {
                return Some(ws.ws_col as usize);
            }
        }
        None
    }
}

#[cfg(windows)]
fn os_terminal_columns() -> Option<usize> {
    #[repr(C)]
    #[derive(Copy, Clone)]
    struct Coord {
        x: i16,
        y: i16,
    }
    #[repr(C)]
    #[derive(Copy, Clone)]
    struct SmallRect {
        left: i16,
        top: i16,
        right: i16,
        bottom: i16,
    }
    #[repr(C)]
    struct ConsoleScreenBufferInfo {
        size: Coord,
        cursor_position: Coord,
        attributes: u16,
        window: SmallRect,
        maximum_window_size: Coord,
    }

    const STD_ERROR_HANDLE: u32 = -12i32 as u32;
    const STD_OUTPUT_HANDLE: u32 = -11i32 as u32;

    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetStdHandle(n_std_handle: u32) -> *mut std::ffi::c_void;
        fn GetConsoleScreenBufferInfo(
            h_console_output: *mut std::ffi::c_void,
            lp_console_screen_buffer_info: *mut ConsoleScreenBufferInfo,
        ) -> i32;
    }

    for handle_id in [STD_ERROR_HANDLE, STD_OUTPUT_HANDLE] {
        // SAFETY: Querying standard console handle and screen buffer info on Windows.
        unsafe {
            let handle = GetStdHandle(handle_id);
            if handle.is_null() || handle as isize == -1 {
                continue;
            }
            let mut info = std::mem::zeroed::<ConsoleScreenBufferInfo>();
            if GetConsoleScreenBufferInfo(handle, &mut info) != 0 {
                let width = (info.window.right as i32) - (info.window.left as i32) + 1;
                if width > 0 {
                    return Some(width as usize);
                }
            }
        }
    }
    None
}

#[cfg(not(any(unix, windows)))]
fn os_terminal_columns() -> Option<usize> {
    None
}

#[cfg(windows)]
fn ensure_windows_vt_mode() {
    static VT_INIT: OnceLock<()> = OnceLock::new();
    VT_INIT.get_or_init(|| {
        const STD_ERROR_HANDLE: u32 = -12i32 as u32;
        const STD_OUTPUT_HANDLE: u32 = -11i32 as u32;
        const ENABLE_VIRTUAL_TERMINAL_PROCESSING: u32 = 0x0004;

        #[link(name = "kernel32")]
        unsafe extern "system" {
            fn GetStdHandle(n_std_handle: u32) -> *mut std::ffi::c_void;
            fn GetConsoleMode(h_console_handle: *mut std::ffi::c_void, lp_mode: *mut u32) -> i32;
            fn SetConsoleMode(h_console_handle: *mut std::ffi::c_void, dw_mode: u32) -> i32;
        }

        for handle_id in [STD_ERROR_HANDLE, STD_OUTPUT_HANDLE] {
            // SAFETY: Standard Windows VT100 mode activation on stdout/stderr handles.
            unsafe {
                let handle = GetStdHandle(handle_id);
                if handle.is_null() || handle as isize == -1 {
                    continue;
                }
                let mut mode: u32 = 0;
                if GetConsoleMode(handle, &mut mode) != 0 {
                    let _ = SetConsoleMode(handle, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING);
                }
            }
        }
    });
}

#[cfg(not(windows))]
fn ensure_windows_vt_mode() {}

// ---------------------------------------------------------------------------
// Pure Formatting Helpers (Width-Exact, Zero Line-Wrap Guarantee)
// ---------------------------------------------------------------------------

/// Format elapsed or ETA duration in compact `MM:SS` or `H:MM:SS` form.
pub fn format_duration_compact(secs: f64) -> String {
    if !secs.is_finite() || secs < 0.0 {
        return "--:--".to_string();
    }
    let total = secs.round() as u64;
    let s = total % 60;
    let m = (total / 60) % 60;
    let h = total / 3600;
    if h > 0 {
        format!("{h}:{m:02}:{s:02}")
    } else {
        format!("{m:02}:{s:02}")
    }
}

/// Format an integer count concisely (`0..9999` exact, `10.0k..999k`, `1.00M+`).
pub fn format_count_compact(n: usize) -> String {
    if n < 10_000 {
        format!("{n}")
    } else if n < 100_000 {
        format!("{:.1}k", (n as f64) * 1e-3)
    } else if n < 1_000_000 {
        format!("{:.0}k", (n as f64) * 1e-3)
    } else {
        format!("{:.2}M", (n as f64) * 1e-6)
    }
}

/// Format geologic time in Ma into a compact Cratermaker-style string (`Gy`, `My`, `ky`).
pub fn format_time_ma_compact(time_ma: f64) -> String {
    if !time_ma.is_finite() {
        return String::new();
    }
    let abs_t = time_ma.abs();
    if abs_t == 0.0 {
        "0 My".to_string()
    } else if abs_t >= 1000.0 {
        format!("{:.2} Gy", time_ma / 1000.0)
    } else if abs_t >= 10.0 {
        format!("{:.0} My", time_ma)
    } else if abs_t >= 1.0 {
        format!("{:.1} My", time_ma)
    } else if abs_t >= 1.0e-3 {
        format!("{:.1} ky", time_ma * 1000.0)
    } else {
        format!("{:.0} yr", time_ma * 1.0e6)
    }
}

/// Render a bracketed progress bar (`[████▍░░░░░]`) with `inner_width` character cells inside `[...]`.
pub fn render_bar(fraction: f64, inner_width: usize, ascii: bool) -> String {
    if inner_width == 0 {
        return String::new();
    }
    let f = fraction.clamp(0.0, 1.0);
    let mut out = String::with_capacity(inner_width * 4 + 2);
    out.push('[');
    if ascii {
        let filled = (f * (inner_width as f64)).floor() as usize;
        for i in 0..inner_width {
            if i < filled {
                out.push('=');
            } else if i == filled && f > 0.0 && f < 1.0 {
                out.push('>');
            } else {
                out.push('-');
            }
        }
    } else {
        let total_eighths = (f * ((inner_width * 8) as f64)).round() as usize;
        let full_cells = (total_eighths / 8).min(inner_width);
        let rem_eighth = total_eighths % 8;
        for i in 0..inner_width {
            if i < full_cells {
                out.push('█');
            } else if i == full_cells && rem_eighth > 0 {
                out.push(BLOCK_EIGHTHS[rem_eighth]);
            } else {
                out.push('░');
            }
        }
    }
    out.push(']');
    out
}

fn truncate_or_pad_exact(s: &str, exact_chars: usize, pad_to_exact: bool) -> (String, usize) {
    let mut out = String::with_capacity(exact_chars * 2);
    let mut count = 0usize;
    for ch in s.chars() {
        if count >= exact_chars {
            break;
        }
        out.push(ch);
        count += 1;
    }
    if pad_to_exact && count < exact_chars {
        for _ in count..exact_chars {
            out.push(' ');
        }
        count = exact_chars;
    }
    (out, count)
}

fn render_column_to_budget(
    prefix: &str,
    fraction: f64,
    suffix: &str,
    budget: usize,
    ascii: bool,
    pad_exact: bool,
) -> (String, usize) {
    if budget == 0 {
        return (String::new(), 0);
    }
    let p_len = prefix.chars().count();
    let s_len = suffix.chars().count();
    // Need at least `p_len + s_len + 2` (for `[` and `]`) + `min_bar`
    let overhead = p_len + s_len + 2;
    if budget >= overhead + 4 {
        let bar_inner = budget - overhead;
        let bar = render_bar(fraction, bar_inner, ascii);
        let combined = format!("{prefix}{bar}{suffix}");
        truncate_or_pad_exact(&combined, budget, pad_exact)
    } else {
        let compact = format!("{prefix}{suffix}");
        truncate_or_pad_exact(&compact, budget, pad_exact)
    }
}

fn estimate_eta_str(elapsed_secs: f64, session_fraction: f64) -> String {
    let f = session_fraction.clamp(0.0, 1.0);
    if f >= 0.999_999 {
        "00:00".to_string()
    } else if f < 0.005 || elapsed_secs < 0.2 {
        "--:--".to_string()
    } else {
        let rem = elapsed_secs * (1.0 - f) / f;
        format_duration_compact(rem)
    }
}

/// Format a dual-column simulation progress line guaranteed to fit within `term_cols` without wrapping.
///
/// Returns `(rendered_line, char_width)`.
pub fn format_dual_column_line(
    snap: &DualProgressSnapshot,
    term_cols: usize,
    ascii: bool,
) -> (String, usize) {
    let usable = term_cols.saturating_sub(2).clamp(1, MAX_RENDER_COLS);
    let total_iv = snap.total_intervals.max(1);
    let cur_iv = snap.current_interval.clamp(1, total_iv);
    let completed_before = cur_iv.saturating_sub(1);

    let (iv_frac, stage_full, stage_short) = match &snap.phase {
        IntervalPhase::Sampling => (0.0, " (sampling)".to_string(), String::new()),
        IntervalPhase::Emplacing { done, total } => {
            if *total == 0 {
                (1.0, " (0/0)".to_string(), String::new())
            } else {
                let d = (*done).min(*total);
                let f = (d as f64) / (*total as f64);
                (
                    f,
                    format!(
                        " ({}/{})",
                        format_count_compact(d),
                        format_count_compact(*total)
                    ),
                    String::new(),
                )
            }
        }
        IntervalPhase::Saving { subtask } => {
            if let Some((desc, done, tot)) = subtask {
                let f = if *tot > 0 {
                    ((*done).min(*tot) as f64) / (*tot as f64)
                } else {
                    1.0
                };
                let short_desc: String = desc.chars().take(12).collect();
                (f, format!(" ({short_desc})"), String::new())
            } else {
                (1.0, " (saving)".to_string(), " save".to_string())
            }
        }
        IntervalPhase::Completed { total } => (
            1.0,
            format!(
                " ({}/{})",
                format_count_compact(*total),
                format_count_compact(*total)
            ),
            String::new(),
        ),
    };

    let run_frac = ((completed_before as f64) + iv_frac.clamp(0.0, 1.0)) / (total_iv as f64);
    let init_iv = snap.initial_interval.min(total_iv.saturating_sub(1));
    let session_total = (total_iv - init_iv).max(1) as f64;
    let session_done =
        ((completed_before.saturating_sub(init_iv)) as f64) + iv_frac.clamp(0.0, 1.0);
    let session_frac = (session_done / session_total).clamp(0.0, 1.0);

    let iv_pct = (iv_frac * 100.0).round().clamp(0.0, 100.0) as usize;
    let run_pct = (run_frac * 100.0).round().clamp(0.0, 100.0) as usize;
    let elapsed_s = format_duration_compact(snap.elapsed_secs);
    let eta_s = estimate_eta_str(snap.elapsed_secs, session_frac);

    if usable < 42 {
        let sep = if ascii { "|" } else { "│" };
        let tiny = format!("I:{iv_pct:3}% {sep} R:{run_pct:3}%");
        return truncate_or_pad_exact(&tiny, usable, false);
    }

    let div = if ascii { " | " } else { " │ " };
    let content_budget = usable - 3;
    let left_budget = content_budget / 2;
    let right_budget = content_budget - left_budget;

    let (left_str, left_len) = if usable >= 96 {
        let prefix = match &snap.phase {
            IntervalPhase::Saving { .. } => "Saving ".to_string(),
            _ => "Emplace ".to_string(),
        };
        let suffix = format!(" {iv_pct:3}%{stage_full}");
        render_column_to_budget(&prefix, iv_frac, &suffix, left_budget, ascii, true)
    } else if usable >= 68 {
        let prefix = format!("Int {cur_iv}/{total_iv} ");
        let suffix = format!(" {iv_pct:3}%{stage_short}");
        render_column_to_budget(&prefix, iv_frac, &suffix, left_budget, ascii, true)
    } else {
        let prefix = format!("I {cur_iv}/{total_iv} ");
        let suffix = format!(" {iv_pct:3}%");
        render_column_to_budget(&prefix, iv_frac, &suffix, left_budget, ascii, true)
    };

    let t_lbl = snap.time_label.trim();
    let (right_str, right_len) = if usable >= 96 {
        let prefix = if t_lbl.is_empty() {
            format!("Run {cur_iv}/{total_iv} ")
        } else {
            format!("Run {cur_iv}/{total_iv} ({t_lbl}) ")
        };
        let suffix = format!(" {run_pct:3}% {elapsed_s}<{eta_s}");
        render_column_to_budget(&prefix, run_frac, &suffix, right_budget, ascii, false)
    } else if usable >= 68 {
        let prefix = if t_lbl.is_empty() {
            "Run ".to_string()
        } else {
            format!("Run {t_lbl} ")
        };
        let suffix = format!(" {run_pct:3}% {elapsed_s}<{eta_s}");
        render_column_to_budget(&prefix, run_frac, &suffix, right_budget, ascii, false)
    } else {
        let prefix = "R ";
        let suffix = format!(" {run_pct:3}% {elapsed_s}");
        render_column_to_budget(prefix, run_frac, &suffix, right_budget, ascii, false)
    };

    let full = format!("{left_str}{div}{right_str}");
    let total_len = left_len + 3 + right_len;
    if total_len <= usable {
        (full, total_len)
    } else {
        truncate_or_pad_exact(&full, usable, false)
    }
}

/// Format a single-column task progress line guaranteed to fit within `term_cols` without wrapping.
///
/// Returns `(rendered_line, char_width)`.
pub fn format_single_column_line(
    snap: &SingleProgressSnapshot,
    term_cols: usize,
    ascii: bool,
) -> (String, usize) {
    let usable = term_cols.saturating_sub(2).clamp(1, 112);
    let frac = if snap.total > 0 {
        ((snap.done.min(snap.total)) as f64) / (snap.total as f64)
    } else {
        0.0
    };
    let pct = (frac * 100.0).round().clamp(0.0, 100.0) as usize;
    let elapsed_s = format_duration_compact(snap.elapsed_secs);
    let eta_s = estimate_eta_str(snap.elapsed_secs, frac);
    let desc = snap.desc.trim();

    if usable < 36 {
        let short_d: String = desc.chars().take(usable.saturating_sub(6)).collect();
        let tiny = if short_d.is_empty() {
            format!("{pct:3}%")
        } else {
            format!("{short_d} {pct:3}%")
        };
        return truncate_or_pad_exact(&tiny, usable, false);
    }

    let prefix = if desc.is_empty() {
        String::new()
    } else if usable >= 64 {
        let cap: String = desc.chars().take(36).collect();
        format!("{cap} ")
    } else {
        let cap: String = desc.chars().take(18).collect();
        format!("{cap} ")
    };

    let unit_str = if snap.unit.is_empty() || usable < 76 {
        String::new()
    } else {
        format!(" {}", snap.unit)
    };

    let suffix = if snap.total > 0 {
        if usable >= 64 {
            format!(
                " {pct:3}% ({}/{}{unit_str}) {elapsed_s}<{eta_s}",
                format_count_compact(snap.done.min(snap.total)),
                format_count_compact(snap.total),
            )
        } else {
            format!(" {pct:3}% {elapsed_s}")
        }
    } else {
        format!(
            " ({}{unit_str}) {elapsed_s}",
            format_count_compact(snap.done)
        )
    };

    render_column_to_budget(&prefix, frac, &suffix, usable, ascii, false)
}

// ---------------------------------------------------------------------------
// Output Target Abstraction (Real OS Terminal vs. Deterministic Test Sink)
// ---------------------------------------------------------------------------

trait ProgressSink: Send + Sync {
    fn columns(&self) -> usize;
    fn reflows_on_shrink(&self) -> bool;
    fn write_bar(&self, bytes: &[u8]);
    fn write_log(&self, line: &str, is_stderr: bool);
}

struct OsTerminalSink;

impl ProgressSink for OsTerminalSink {
    fn columns(&self) -> usize {
        terminal_columns()
    }

    fn reflows_on_shrink(&self) -> bool {
        terminal_reflows_wrapped_lines()
    }

    fn write_bar(&self, bytes: &[u8]) {
        let mut err = std::io::stderr().lock();
        let _ = err.write_all(bytes);
        let _ = err.flush();
    }

    fn write_log(&self, text: &str, is_stderr: bool) {
        if is_stderr {
            let mut err = std::io::stderr().lock();
            let _ = err.write_all(text.as_bytes());
            if !text.ends_with('\n') {
                let _ = err.write_all(b"\n");
            }
            let _ = err.flush();
        } else {
            let mut out = std::io::stdout().lock();
            let _ = out.write_all(text.as_bytes());
            if !text.ends_with('\n') {
                let _ = out.write_all(b"\n");
            }
            let _ = out.flush();
        }
    }
}

/// In-memory sink used for unit and integration testing of resize and log interleaving.
pub struct CapturedProgressSink {
    cols: AtomicUsize,
    events: Mutex<Vec<u8>>,
}

impl CapturedProgressSink {
    /// Create a captured sink with initial terminal width `cols`.
    pub fn new(cols: usize) -> Arc<Self> {
        Arc::new(Self {
            cols: AtomicUsize::new(cols.max(1)),
            events: Mutex::new(Vec::new()),
        })
    }

    /// Dynamically change the simulated terminal width (simulating `SIGWINCH` / window drag).
    pub fn set_columns(&self, cols: usize) {
        self.cols.store(cols.max(1), Ordering::SeqCst);
    }

    /// Return raw UTF-8 stream captured across both bar updates and log writes.
    pub fn take_output(&self) -> String {
        let mut guard = self.events.lock().unwrap_or_else(|e| e.into_inner());
        let bytes = std::mem::take(&mut *guard);
        String::from_utf8_lossy(&bytes).into_owned()
    }
}

impl ProgressSink for CapturedProgressSink {
    fn columns(&self) -> usize {
        self.cols.load(Ordering::SeqCst)
    }

    fn reflows_on_shrink(&self) -> bool {
        true
    }

    fn write_bar(&self, bytes: &[u8]) {
        let mut guard = self.events.lock().unwrap_or_else(|e| e.into_inner());
        guard.extend_from_slice(bytes);
    }

    fn write_log(&self, text: &str, _is_stderr: bool) {
        let mut guard = self.events.lock().unwrap_or_else(|e| e.into_inner());
        guard.extend_from_slice(text.as_bytes());
        if !text.ends_with('\n') {
            guard.push(b'\n');
        }
    }
}

// ---------------------------------------------------------------------------
// Thread-Safe Terminal Progress Controller & Global Active Coordinator
// ---------------------------------------------------------------------------

enum ActiveLayout {
    Dual {
        current_interval: usize,
        total_intervals: usize,
        initial_interval: usize,
        time_label: String,
        phase_kind: PhaseKind,
        subtask: Option<(String, usize, usize)>,
    },
    Single {
        desc: String,
        unit: String,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PhaseKind {
    Sampling,
    Emplacing,
    Saving,
    Completed,
}

struct MutableRenderState {
    layout: ActiveLayout,
    bar_visible: bool,
    last_visible_len: usize,
    last_cols: usize,
    finished: bool,
}

/// Thread-safe Rust controller for either a dual-column simulation run bar or a single-column task bar.
pub struct TerminalProgress {
    mode: ProgressMode,
    ascii: bool,
    leave: bool,
    start_instant: Instant,
    done_atomic: AtomicUsize,
    total_atomic: AtomicUsize,
    last_draw_ns: AtomicU64,
    stop_ticker: AtomicBool,
    ticker_cv: Condvar,
    state: Mutex<MutableRenderState>,
    ticker_handle: Mutex<Option<JoinHandle<()>>>,
    sink: Arc<dyn ProgressSink>,
    detached_subtask_parent: Option<Arc<TerminalProgress>>,
}

static ACTIVE_TERMINAL_PROGRESS: OnceLock<Mutex<Weak<TerminalProgress>>> = OnceLock::new();

fn active_slot() -> &'static Mutex<Weak<TerminalProgress>> {
    ACTIVE_TERMINAL_PROGRESS.get_or_init(|| Mutex::new(Weak::new()))
}

/// Return the currently active interactive [`TerminalProgress`] controller, if any.
pub fn current_active_progress() -> Option<Arc<TerminalProgress>> {
    let guard = active_slot().lock().unwrap_or_else(|e| e.into_inner());
    guard.upgrade()
}

/// Write a log line to `stdout` (`is_stderr = false`) or `stderr` (`is_stderr = true`),
/// automatically clearing and redrawing any active interactive progress bar.
pub fn log_terminal_message(text: &str, is_stderr: bool) {
    if let Some(active) = current_active_progress() {
        active.log_line(text, is_stderr);
    } else if is_stderr {
        let mut err = std::io::stderr().lock();
        let _ = err.write_all(text.as_bytes());
        if !text.ends_with('\n') {
            let _ = err.write_all(b"\n");
        }
        let _ = err.flush();
    } else {
        let mut out = std::io::stdout().lock();
        let _ = out.write_all(text.as_bytes());
        if !text.ends_with('\n') {
            let _ = out.write_all(b"\n");
        }
        let _ = out.flush();
    }
}

impl TerminalProgress {
    /// Resolve [`ProgressMode`] from an explicit `quiet` flag and the current OS / environment state.
    pub fn resolve_mode(quiet: bool) -> ProgressMode {
        if quiet || is_progress_env_disabled() {
            ProgressMode::Disabled
        } else if is_stderr_interactive_tty() {
            ProgressMode::InteractiveTty
        } else {
            ProgressMode::NonTtySummary
        }
    }

    /// Create and start a dual-column simulation run progress controller.
    pub fn new_simulation(
        total_intervals: usize,
        initial_interval: usize,
        quiet: bool,
        leave: bool,
    ) -> Arc<Self> {
        let mode = Self::resolve_mode(quiet);
        Self::new_simulation_with_sink(
            total_intervals,
            initial_interval,
            mode,
            prefer_ascii_bars(),
            leave,
            Arc::new(OsTerminalSink),
            true,
        )
    }

    /// Create a dual-column controller backed by a custom sink (for deterministic testing).
    pub fn new_simulation_for_test(
        total_intervals: usize,
        initial_interval: usize,
        mode: ProgressMode,
        ascii: bool,
        leave: bool,
        sink: Arc<CapturedProgressSink>,
    ) -> Arc<Self> {
        Self::new_simulation_with_sink(
            total_intervals,
            initial_interval,
            mode,
            ascii,
            leave,
            sink,
            false,
        )
    }

    fn new_simulation_with_sink(
        total_intervals: usize,
        initial_interval: usize,
        mode: ProgressMode,
        ascii: bool,
        leave: bool,
        sink: Arc<dyn ProgressSink>,
        spawn_ticker: bool,
    ) -> Arc<Self> {
        let total_iv = total_intervals.max(1);
        let init_iv = initial_interval.min(total_iv);
        let cur_iv = (init_iv + 1).min(total_iv);

        let me = Arc::new(Self {
            mode,
            ascii,
            leave,
            start_instant: Instant::now(),
            done_atomic: AtomicUsize::new(0),
            total_atomic: AtomicUsize::new(0),
            last_draw_ns: AtomicU64::new(0),
            stop_ticker: AtomicBool::new(false),
            ticker_cv: Condvar::new(),
            state: Mutex::new(MutableRenderState {
                layout: ActiveLayout::Dual {
                    current_interval: cur_iv,
                    total_intervals: total_iv,
                    initial_interval: init_iv,
                    time_label: String::new(),
                    phase_kind: PhaseKind::Sampling,
                    subtask: None,
                },
                bar_visible: false,
                last_visible_len: 0,
                last_cols: sink.columns(),
                finished: false,
            }),
            ticker_handle: Mutex::new(None),
            sink,
            detached_subtask_parent: None,
        });

        if mode == ProgressMode::InteractiveTty {
            {
                let mut slot = active_slot().lock().unwrap_or_else(|e| e.into_inner());
                *slot = Arc::downgrade(&me);
            }
            me.redraw_now();
            if spawn_ticker {
                Self::start_background_ticker(&me);
            }
        }
        me
    }

    /// Create and start a single-column task progress bar (automatically nesting as a subtask if
    /// an interactive simulation bar is already active).
    pub fn new_task(
        desc: impl Into<String>,
        unit: impl Into<String>,
        total: usize,
        quiet: bool,
        leave: bool,
    ) -> Arc<Self> {
        let desc_s = desc.into();
        let unit_s = unit.into();

        if !quiet
            && let Some(parent) = current_active_progress()
            && parent.is_dual_active()
        {
            parent.set_subtask(Some((desc_s.clone(), 0, total)));
            return Arc::new(Self {
                mode: ProgressMode::Disabled,
                ascii: parent.ascii,
                leave: false,
                start_instant: Instant::now(),
                done_atomic: AtomicUsize::new(0),
                total_atomic: AtomicUsize::new(total),
                last_draw_ns: AtomicU64::new(0),
                stop_ticker: AtomicBool::new(true),
                ticker_cv: Condvar::new(),
                state: Mutex::new(MutableRenderState {
                    layout: ActiveLayout::Single {
                        desc: desc_s,
                        unit: unit_s,
                    },
                    bar_visible: false,
                    last_visible_len: 0,
                    last_cols: DEFAULT_COLS,
                    finished: false,
                }),
                ticker_handle: Mutex::new(None),
                sink: Arc::new(OsTerminalSink),
                detached_subtask_parent: Some(parent),
            });
        }

        // Standalone single-column tasks only render on interactive TTYs (avoiding noise in batch logs).
        let mode = match Self::resolve_mode(quiet) {
            ProgressMode::InteractiveTty => ProgressMode::InteractiveTty,
            _ => ProgressMode::Disabled,
        };
        Self::new_task_with_sink(
            desc_s,
            unit_s,
            total,
            mode,
            prefer_ascii_bars(),
            leave,
            Arc::new(OsTerminalSink),
            mode == ProgressMode::InteractiveTty,
        )
    }

    /// Create a standalone single-column task controller backed by a custom sink (for testing).
    pub fn new_task_for_test(
        desc: impl Into<String>,
        unit: impl Into<String>,
        total: usize,
        mode: ProgressMode,
        ascii: bool,
        leave: bool,
        sink: Arc<CapturedProgressSink>,
    ) -> Arc<Self> {
        Self::new_task_with_sink(
            desc.into(),
            unit.into(),
            total,
            mode,
            ascii,
            leave,
            sink,
            false,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn new_task_with_sink(
        desc: String,
        unit: String,
        total: usize,
        mode: ProgressMode,
        ascii: bool,
        leave: bool,
        sink: Arc<dyn ProgressSink>,
        spawn_ticker: bool,
    ) -> Arc<Self> {
        let me = Arc::new(Self {
            mode,
            ascii,
            leave,
            start_instant: Instant::now(),
            done_atomic: AtomicUsize::new(0),
            total_atomic: AtomicUsize::new(total),
            last_draw_ns: AtomicU64::new(0),
            stop_ticker: AtomicBool::new(false),
            ticker_cv: Condvar::new(),
            state: Mutex::new(MutableRenderState {
                layout: ActiveLayout::Single { desc, unit },
                bar_visible: false,
                last_visible_len: 0,
                last_cols: sink.columns(),
                finished: false,
            }),
            ticker_handle: Mutex::new(None),
            sink,
            detached_subtask_parent: None,
        });

        if mode == ProgressMode::InteractiveTty {
            {
                let mut slot = active_slot().lock().unwrap_or_else(|e| e.into_inner());
                *slot = Arc::downgrade(&me);
            }
            me.redraw_now();
            if spawn_ticker {
                Self::start_background_ticker(&me);
            }
        }
        me
    }

    fn start_background_ticker(me: &Arc<Self>) {
        let weak = Arc::downgrade(me);
        let handle = thread::Builder::new()
            .name("cm-progress".into())
            .spawn(move || {
                let mut last_sec = 0u64;
                loop {
                    let Some(arc) = weak.upgrade() else {
                        break;
                    };
                    if arc.stop_ticker.load(Ordering::Acquire) {
                        break;
                    }
                    let guard = arc.state.lock().unwrap_or_else(|e| e.into_inner());
                    if guard.finished || arc.stop_ticker.load(Ordering::Acquire) {
                        break;
                    }
                    let (mut guard, _) = arc
                        .ticker_cv
                        .wait_timeout(guard, Duration::from_millis(TICKER_POLL_MS))
                        .unwrap_or_else(|e| e.into_inner());
                    if guard.finished || arc.stop_ticker.load(Ordering::Acquire) {
                        break;
                    }
                    let cur_cols = arc.sink.columns();
                    let cur_sec = arc.start_instant.elapsed().as_secs();
                    if cur_cols != guard.last_cols || cur_sec != last_sec {
                        last_sec = cur_sec;
                        arc.redraw_locked(&mut guard, cur_cols);
                    }
                }
            })
            .ok();
        if let Some(h) = handle {
            let mut th = me.ticker_handle.lock().unwrap_or_else(|e| e.into_inner());
            *th = Some(h);
        }
    }

    /// Return the active [`ProgressMode`] of this controller.
    pub fn mode(&self) -> ProgressMode {
        self.mode
    }

    /// Return `true` if this controller is an active interactive TTY bar.
    pub fn is_interactive(&self) -> bool {
        self.mode == ProgressMode::InteractiveTty
    }

    fn is_dual_active(&self) -> bool {
        if self.mode != ProgressMode::InteractiveTty {
            return false;
        }
        let guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        !guard.finished && matches!(guard.layout, ActiveLayout::Dual { .. })
    }

    fn set_subtask(&self, subtask: Option<(String, usize, usize)>) {
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if guard.finished {
            return;
        }
        if let ActiveLayout::Dual {
            subtask: ref mut st,
            ..
        } = guard.layout
        {
            *st = subtask;
            let cols = self.sink.columns();
            self.redraw_locked(&mut guard, cols);
        }
    }

    /// Begin a new interval (`interval_1based` in `1..=total_intervals`) with optional formatted `time_label`.
    pub fn begin_interval(&self, interval_1based: usize, time_label: Option<&str>) {
        self.done_atomic.store(0, Ordering::Relaxed);
        self.total_atomic.store(0, Ordering::Relaxed);
        if self.mode == ProgressMode::Disabled {
            return;
        }
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if guard.finished {
            return;
        }
        if let ActiveLayout::Dual {
            ref mut current_interval,
            total_intervals,
            time_label: ref mut tl,
            ref mut phase_kind,
            ref mut subtask,
            ..
        } = guard.layout
        {
            *current_interval = interval_1based.clamp(1, total_intervals);
            if let Some(s) = time_label {
                *tl = s.to_string();
            }
            *phase_kind = PhaseKind::Sampling;
            *subtask = None;
            if self.mode == ProgressMode::InteractiveTty {
                let cols = self.sink.columns();
                self.redraw_locked(&mut guard, cols);
            }
        }
    }

    /// Transition the current interval into the crater emplacement phase with `total` queued craters.
    pub fn begin_emplacement(&self, total: usize) {
        self.done_atomic.store(0, Ordering::Relaxed);
        self.total_atomic.store(total, Ordering::Relaxed);
        if let Some(ref parent) = self.detached_subtask_parent {
            let desc = {
                let g = self.state.lock().unwrap_or_else(|e| e.into_inner());
                match &g.layout {
                    ActiveLayout::Single { desc, .. } => desc.clone(),
                    _ => "Working".to_string(),
                }
            };
            parent.set_subtask(Some((desc, 0, total)));
            return;
        }
        if self.mode != ProgressMode::InteractiveTty {
            return;
        }
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if guard.finished {
            return;
        }
        if let ActiveLayout::Dual {
            ref mut phase_kind,
            ref mut subtask,
            ..
        } = guard.layout
        {
            *phase_kind = PhaseKind::Emplacing;
            *subtask = None;
        }
        let cols = self.sink.columns();
        self.redraw_locked(&mut guard, cols);
    }

    /// Lock-free fast-path progress update for hot loops (`execute_crater_queue_batch` or Python iterators).
    ///
    /// Updates atomic counters on every call (~2 ns) and only locks/redraws the terminal at most
    /// every `40 ms` (or when reaching `total`).
    pub fn set_position(&self, done: usize, total: usize) {
        self.done_atomic.store(done, Ordering::Relaxed);
        self.total_atomic.store(total, Ordering::Relaxed);

        let now_ns = self.start_instant.elapsed().as_nanos() as u64;
        let prev_ns = self.last_draw_ns.load(Ordering::Relaxed);
        let is_boundary = done == 0 || (total > 0 && done >= total);
        if !is_boundary && now_ns.saturating_sub(prev_ns) < MIN_REDRAW_INTERVAL_NS {
            return;
        }

        if let Some(ref parent) = self.detached_subtask_parent {
            self.last_draw_ns.store(now_ns, Ordering::Relaxed);
            let desc = {
                let g = self.state.lock().unwrap_or_else(|e| e.into_inner());
                match &g.layout {
                    ActiveLayout::Single { desc, .. } => desc.clone(),
                    _ => "Working".to_string(),
                }
            };
            parent.set_subtask(Some((desc, done, total)));
            return;
        }

        if self.mode != ProgressMode::InteractiveTty {
            return;
        }

        let Ok(mut guard) = self.state.try_lock() else {
            if is_boundary {
                let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
                if !guard.finished {
                    if let ActiveLayout::Dual {
                        ref mut phase_kind, ..
                    } = guard.layout
                        && *phase_kind == PhaseKind::Sampling
                    {
                        *phase_kind = PhaseKind::Emplacing;
                    }
                    let cols = self.sink.columns();
                    self.redraw_locked(&mut guard, cols);
                }
            }
            return;
        };
        if guard.finished {
            return;
        }
        if let ActiveLayout::Dual {
            ref mut phase_kind, ..
        } = guard.layout
            && *phase_kind == PhaseKind::Sampling
        {
            *phase_kind = PhaseKind::Emplacing;
        }
        let cols = self.sink.columns();
        self.redraw_locked(&mut guard, cols);
    }

    /// Advance progress counter by `delta`.
    pub fn advance(&self, delta: usize) {
        let new_done = self
            .done_atomic
            .fetch_add(delta, Ordering::Relaxed)
            .saturating_add(delta);
        let total = self.total_atomic.load(Ordering::Relaxed);
        self.set_position(new_done, total);
    }

    /// Transition the current interval into the saving / `save_actions` phase.
    pub fn begin_saving(&self, time_label: Option<&str>) {
        if self.mode != ProgressMode::InteractiveTty {
            return;
        }
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if guard.finished {
            return;
        }
        if let ActiveLayout::Dual {
            ref mut phase_kind,
            time_label: ref mut tl,
            ..
        } = guard.layout
        {
            *phase_kind = PhaseKind::Saving;
            if let Some(s) = time_label {
                *tl = s.to_string();
            }
            let cols = self.sink.columns();
            self.redraw_locked(&mut guard, cols);
        }
    }

    /// Mark the current interval complete (emitting a clean 1-line summary in `NonTtySummary` mode).
    pub fn finish_interval(&self, time_label: Option<&str>) {
        if self.mode == ProgressMode::Disabled {
            return;
        }
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if guard.finished {
            return;
        }
        let total_emplaced = self.total_atomic.load(Ordering::Relaxed);
        self.done_atomic.store(total_emplaced, Ordering::Relaxed);

        if let ActiveLayout::Dual {
            current_interval,
            total_intervals,
            time_label: ref mut tl,
            ref mut phase_kind,
            ref mut subtask,
            ..
        } = guard.layout
        {
            if let Some(s) = time_label {
                *tl = s.to_string();
            }
            *phase_kind = PhaseKind::Completed;
            *subtask = None;

            match self.mode {
                ProgressMode::InteractiveTty => {
                    let cols = self.sink.columns();
                    self.redraw_locked(&mut guard, cols);
                }
                ProgressMode::NonTtySummary => {
                    let elapsed_s =
                        format_duration_compact(self.start_instant.elapsed().as_secs_f64());
                    let t_part = if tl.trim().is_empty() {
                        String::new()
                    } else {
                        format!(" | t={}", tl.trim())
                    };
                    let summary = format!(
                        "[Interval {current_interval}/{total_intervals}]{t_part} | emplaced={total_emplaced} | elapsed={elapsed_s}"
                    );
                    self.sink.write_log(&summary, true);
                }
                ProgressMode::Disabled => {}
            }
        }
    }

    /// Update description text (for single-column tasks or dual-column `time_label`).
    pub fn set_description(&self, text: &str) {
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if guard.finished {
            return;
        }
        match guard.layout {
            ActiveLayout::Dual {
                ref mut time_label, ..
            } => {
                *time_label = text.to_string();
            }
            ActiveLayout::Single { ref mut desc, .. } => {
                *desc = text.to_string();
            }
        }
        if self.mode == ProgressMode::InteractiveTty {
            let cols = self.sink.columns();
            self.redraw_locked(&mut guard, cols);
        }
    }

    /// Atomically clear the active bar, emit one or more log lines into terminal scrollback,
    /// and redraw the progress bar beneath them.
    pub fn log_line(&self, text: &str, is_stderr: bool) {
        if let Some(ref parent) = self.detached_subtask_parent {
            parent.log_line(text, is_stderr);
            return;
        }
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if self.mode == ProgressMode::InteractiveTty && guard.bar_visible && !guard.finished {
            let cols = self.sink.columns();
            let mut clear_buf = Vec::with_capacity(32);
            Self::append_clear_sequence(
                &mut clear_buf,
                guard.last_visible_len,
                cols,
                self.sink.reflows_on_shrink(),
            );
            self.sink.write_bar(&clear_buf);
            guard.bar_visible = false;
            self.sink.write_log(text, is_stderr);
            self.redraw_locked(&mut guard, cols);
        } else {
            self.sink.write_log(text, is_stderr);
        }
    }

    /// Force an immediate redraw of the progress bar (used after resize or phase change).
    pub fn redraw_now(&self) {
        if self.mode != ProgressMode::InteractiveTty {
            return;
        }
        let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
        if !guard.finished {
            let cols = self.sink.columns();
            self.redraw_locked(&mut guard, cols);
        }
    }

    /// Finalize and clean up the progress bar, stopping any background resize/clock thread.
    pub fn finish(&self, final_time_label: Option<&str>) {
        if let Some(ref parent) = self.detached_subtask_parent {
            parent.set_subtask(None);
        }

        self.stop_ticker.store(true, Ordering::Release);
        self.ticker_cv.notify_all();

        {
            let mut guard = self.state.lock().unwrap_or_else(|e| e.into_inner());
            if guard.finished {
                return;
            }
            if let Some(lbl) = final_time_label
                && let ActiveLayout::Dual {
                    ref mut time_label, ..
                } = guard.layout
            {
                *time_label = lbl.to_string();
            }

            if self.mode == ProgressMode::InteractiveTty {
                let cols = self.sink.columns();
                if self.leave {
                    // Render final 100% state and commit with a newline
                    let tot = self.total_atomic.load(Ordering::Relaxed);
                    self.done_atomic.store(tot, Ordering::Relaxed);
                    if let ActiveLayout::Dual {
                        total_intervals,
                        ref mut current_interval,
                        ref mut phase_kind,
                        ref mut subtask,
                        ..
                    } = guard.layout
                    {
                        *current_interval = total_intervals;
                        *phase_kind = PhaseKind::Completed;
                        *subtask = None;
                    }
                    self.redraw_locked(&mut guard, cols);
                    self.sink.write_bar(b"\n");
                    guard.bar_visible = false;
                } else if guard.bar_visible {
                    let mut clear_buf = Vec::with_capacity(32);
                    Self::append_clear_sequence(
                        &mut clear_buf,
                        guard.last_visible_len,
                        cols,
                        self.sink.reflows_on_shrink(),
                    );
                    self.sink.write_bar(&clear_buf);
                    guard.bar_visible = false;
                }
            }
            guard.finished = true;
        }

        let handle = {
            let mut th = self.ticker_handle.lock().unwrap_or_else(|e| e.into_inner());
            th.take()
        };
        if let Some(h) = handle
            && h.thread().id() != thread::current().id()
        {
            let _ = h.join();
        }
    }

    fn append_clear_sequence(
        buf: &mut Vec<u8>,
        prev_visible_len: usize,
        cur_cols: usize,
        reflows: bool,
    ) {
        buf.extend_from_slice(b"\r\x1b[2K");
        if reflows && cur_cols > 0 && prev_visible_len > cur_cols {
            let extra_rows = (prev_visible_len - 1) / cur_cols;
            for _ in 0..extra_rows {
                buf.extend_from_slice(b"\x1b[1A\r\x1b[2K");
            }
        }
    }

    fn redraw_locked(&self, guard: &mut MutableRenderState, cols: usize) {
        let elapsed_secs = self.start_instant.elapsed().as_secs_f64();
        let done = self.done_atomic.load(Ordering::Relaxed);
        let total = self.total_atomic.load(Ordering::Relaxed);

        let (line, visible_len) = match &guard.layout {
            ActiveLayout::Dual {
                current_interval,
                total_intervals,
                initial_interval,
                time_label,
                phase_kind,
                subtask,
            } => {
                let phase = match phase_kind {
                    PhaseKind::Sampling => IntervalPhase::Sampling,
                    PhaseKind::Emplacing => IntervalPhase::Emplacing { done, total },
                    PhaseKind::Saving => IntervalPhase::Saving {
                        subtask: subtask.clone(),
                    },
                    PhaseKind::Completed => IntervalPhase::Completed { total },
                };
                let snap = DualProgressSnapshot {
                    current_interval: *current_interval,
                    total_intervals: *total_intervals,
                    initial_interval: *initial_interval,
                    time_label: time_label.clone(),
                    phase,
                    elapsed_secs,
                };
                format_dual_column_line(&snap, cols, self.ascii)
            }
            ActiveLayout::Single { desc, unit } => {
                let snap = SingleProgressSnapshot {
                    desc: desc.clone(),
                    unit: unit.clone(),
                    done,
                    total,
                    elapsed_secs,
                };
                format_single_column_line(&snap, cols, self.ascii)
            }
        };

        let mut out = Vec::with_capacity(line.len() + 32);
        if guard.bar_visible {
            Self::append_clear_sequence(
                &mut out,
                guard.last_visible_len,
                cols,
                self.sink.reflows_on_shrink(),
            );
        } else {
            out.push(b'\r');
        }
        out.extend_from_slice(line.as_bytes());
        out.extend_from_slice(b"\x1b[K");

        self.sink.write_bar(&out);
        self.last_draw_ns.store(
            self.start_instant.elapsed().as_nanos() as u64,
            Ordering::Relaxed,
        );
        guard.bar_visible = true;
        guard.last_visible_len = visible_len;
        guard.last_cols = cols;
    }
}

impl Drop for TerminalProgress {
    fn drop(&mut self) {
        self.stop_ticker.store(true, Ordering::Release);
        self.ticker_cv.notify_all();
        if let Ok(mut guard) = self.state.lock()
            && !guard.finished
        {
            if self.mode == ProgressMode::InteractiveTty && guard.bar_visible {
                let cols = self.sink.columns();
                let mut clear_buf = Vec::with_capacity(32);
                Self::append_clear_sequence(
                    &mut clear_buf,
                    guard.last_visible_len,
                    cols,
                    self.sink.reflows_on_shrink(),
                );
                self.sink.write_bar(&clear_buf);
                guard.bar_visible = false;
            }
            guard.finished = true;
        }
        if let Ok(mut th) = self.ticker_handle.lock()
            && let Some(h) = th.take()
            && h.thread().id() != thread::current().id()
        {
            let _ = h.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dual_column_never_exceeds_terminal_width_across_all_resizes() {
        for cols in [12, 24, 38, 42, 55, 68, 80, 96, 110, 120, 160, 240] {
            for phase in [
                IntervalPhase::Sampling,
                IntervalPhase::Emplacing {
                    done: 3490,
                    total: 6012,
                },
                IntervalPhase::Saving {
                    subtask: Some(("Exporting GPKG".to_string(), 45, 100)),
                },
                IntervalPhase::Completed { total: 6012 },
            ] {
                let snap = DualProgressSnapshot {
                    current_interval: 12,
                    total_intervals: 100,
                    initial_interval: 0,
                    time_label: "2.64 Gy bp".to_string(),
                    phase,
                    elapsed_secs: 14.2,
                };
                for ascii in [false, true] {
                    let (line, len) = format_dual_column_line(&snap, cols, ascii);
                    assert_eq!(len, line.chars().count());
                    let max_allowed = cols.saturating_sub(2).max(1);
                    assert!(
                        len <= max_allowed,
                        "cols={cols}, ascii={ascii}, len={len} > {max_allowed}: {line:?}"
                    );
                    assert!(!line.contains('\n') && !line.contains('\r'));
                }
            }
        }
    }

    #[test]
    fn dual_column_divider_stays_pinned_as_counts_grow() {
        let cols = 120;
        let mut divider_positions = Vec::new();
        for done in [0usize, 5, 87, 945, 5999, 12_500] {
            let snap = DualProgressSnapshot {
                current_interval: 3,
                total_intervals: 10,
                initial_interval: 0,
                time_label: "3.00 Gy bp".to_string(),
                phase: IntervalPhase::Emplacing {
                    done,
                    total: 12_500,
                },
                elapsed_secs: 8.5,
            };
            let (line, _) = format_dual_column_line(&snap, cols, false);
            let div_idx = line
                .chars()
                .position(|c| c == '│')
                .expect("divider present at 120 cols");
            divider_positions.push(div_idx);
        }
        assert!(
            divider_positions.windows(2).all(|w| w[0] == w[1]),
            "divider shifted across updates: {divider_positions:?}"
        );
    }

    #[test]
    fn single_column_never_exceeds_terminal_width() {
        for cols in [10, 20, 35, 48, 64, 80, 120, 200] {
            let snap = SingleProgressSnapshot {
                desc: "Rendering animation frames".to_string(),
                unit: "frame".to_string(),
                done: 42,
                total: 100,
                elapsed_secs: 12.4,
            };
            let (line, len) = format_single_column_line(&snap, cols, false);
            assert_eq!(len, line.chars().count());
            assert!(len <= cols.saturating_sub(2).max(1));
        }
    }

    #[test]
    fn interactive_resize_and_interleaved_log_clears_reflowed_rows() {
        let sink = CapturedProgressSink::new(120);
        let prog = TerminalProgress::new_simulation_for_test(
            4,
            0,
            ProgressMode::InteractiveTty,
            true,
            true,
            Arc::clone(&sink),
        );
        prog.begin_interval(1, Some("3.00 Gy bp"));
        prog.begin_emplacement(100);
        prog.set_position(50, 100);
        let _ = sink.take_output();

        // Simulate user shrinking window from 120 cols down to 50 cols (causing 118-char bar to wrap across 3 rows)
        sink.set_columns(50);
        prog.log_line("Save action: wrote hillshade_000001.png", false);
        let out = sink.take_output();

        // Must emit cursor-up clears (`\x1b[1A\r\x1b[2K`) before printing the log line, then redraw at <= 48 cols!
        assert!(
            out.contains("\x1b[1A\r\x1b[2K"),
            "missing reflow clear: {out:?}"
        );
        assert!(out.contains("Save action: wrote hillshade_000001.png\n"));

        prog.finish(Some("0 My bp"));
        let fin_out = sink.take_output();
        assert!(fin_out.ends_with('\n'));
    }

    #[test]
    fn non_tty_summary_mode_emits_plain_lines_without_ansi() {
        let sink = CapturedProgressSink::new(100);
        let prog = TerminalProgress::new_simulation_for_test(
            2,
            0,
            ProgressMode::NonTtySummary,
            false,
            true,
            Arc::clone(&sink),
        );
        prog.begin_interval(1, Some("3.00 Gy bp"));
        prog.begin_emplacement(250);
        prog.set_position(125, 250);
        prog.log_line("Custom callback output", false);
        prog.finish_interval(Some("1.50 Gy bp"));
        prog.finish(Some("0 My bp"));

        let out = sink.take_output();
        assert!(
            !out.contains('\x1b'),
            "unexpected ANSI escape in non-TTY output: {out:?}"
        );
        assert!(
            !out.contains('\r'),
            "unexpected CR in non-TTY output: {out:?}"
        );
        assert!(out.contains("Custom callback output\n"));
        assert!(out.contains("[Interval 1/2] | t=1.50 Gy bp | emplaced=250 | elapsed="));
    }
}
