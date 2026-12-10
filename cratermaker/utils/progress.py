"""Rust-backed terminal progress bars and synchronized stdout/stderr message logging."""

from __future__ import annotations

import os
import sys
import threading
from collections.abc import Iterable, Iterator
from typing import Any

from cratermaker.bindings import progress_bindings

_STREAM_LOCK = threading.RLock()
_ACTIVE_PROXY_DEPTH = 0
_SAVED_STDOUT: Any = None
_SAVED_STDERR: Any = None


def _stream_matches_os_tty(stream: Any, expected_fd: int) -> bool:
    """Return True if ``stream`` is directly backed by OS file descriptor ``expected_fd`` and is a TTY."""
    if stream is None:
        return False
    try:
        fd = stream.fileno()
    except (AttributeError, OSError, ValueError):
        return False
    if fd != expected_fd:
        return False
    try:
        return os.isatty(fd)
    except OSError:
        return False


class _ProgressStreamProxy:
    """Line-buffered stream proxy that routes Python ``print`` / ``warnings`` through Rust ``TerminalProgress.log_line``."""

    def __init__(self, wrapped: Any, rust_progress: progress_bindings.TerminalProgress, *, is_stderr: bool) -> None:
        self._wrapped = wrapped
        self._rust = rust_progress
        self._is_stderr = is_stderr
        self._buf = ""
        self._lock = threading.Lock()

    def write(self, s: str) -> int:
        if not s:
            return 0
        if not isinstance(s, str):
            s = str(s)
        with self._lock:
            self._buf += s
            while "\n" in self._buf:
                line, self._buf = self._buf.split("\n", 1)
                self._rust.log_line(line.rstrip("\r"), self._is_stderr)
        return len(s)

    def writelines(self, lines: Iterable[str]) -> None:
        for line in lines:
            self.write(line)

    def flush(self) -> None:
        return

    def flush_remainder(self) -> None:
        with self._lock:
            if self._buf:
                rem = self._buf.rstrip("\r")
                self._buf = ""
                if rem:
                    self._rust.log_line(rem, self._is_stderr)

    def isatty(self) -> bool:
        try:
            return bool(self._wrapped.isatty())
        except Exception:
            return False

    def fileno(self) -> int:
        return int(self._wrapped.fileno())

    def readable(self) -> bool:
        return False

    def writable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return False

    @property
    def encoding(self) -> str:
        return getattr(self._wrapped, "encoding", "utf-8") or "utf-8"

    @property
    def errors(self) -> str:
        return getattr(self._wrapped, "errors", "replace") or "replace"

    @property
    def closed(self) -> bool:
        return bool(getattr(self._wrapped, "closed", False))

    def __getattr__(self, name: str) -> Any:
        return getattr(self._wrapped, name)


def _enter_stream_proxy(rust_progress: progress_bindings.TerminalProgress, *, force_capture: bool = False) -> bool:
    """Install synchronized ``sys.stdout`` / ``sys.stderr`` proxies when an interactive TTY bar is active."""
    global _ACTIVE_PROXY_DEPTH, _SAVED_STDOUT, _SAVED_STDERR

    if not rust_progress.is_interactive:
        return False

    with _STREAM_LOCK:
        if _ACTIVE_PROXY_DEPTH > 0:
            _ACTIVE_PROXY_DEPTH += 1
            return True

        wrap_stderr = force_capture or _stream_matches_os_tty(sys.stderr, 2)
        if not wrap_stderr:
            return False

        wrap_stdout = force_capture or _stream_matches_os_tty(sys.stdout, 1)
        try:
            if sys.stdout is not None:
                sys.stdout.flush()
            if sys.stderr is not None:
                sys.stderr.flush()
        except Exception:  # noqa: S110
            pass

        _SAVED_STDOUT = sys.stdout
        _SAVED_STDERR = sys.stderr
        if wrap_stdout:
            sys.stdout = _ProgressStreamProxy(_SAVED_STDOUT, rust_progress, is_stderr=False)
        sys.stderr = _ProgressStreamProxy(_SAVED_STDERR, rust_progress, is_stderr=True)
        _ACTIVE_PROXY_DEPTH = 1
        return True


def _exit_stream_proxy(installed: bool) -> None:
    """Flush trailing partial lines and restore ``sys.stdout`` / ``sys.stderr`` when the outermost bar finishes."""
    global _ACTIVE_PROXY_DEPTH, _SAVED_STDOUT, _SAVED_STDERR

    if not installed:
        return

    with _STREAM_LOCK:
        if _ACTIVE_PROXY_DEPTH <= 0:
            return
        _ACTIVE_PROXY_DEPTH -= 1
        if _ACTIVE_PROXY_DEPTH == 0:
            cur_out = sys.stdout
            cur_err = sys.stderr
            if isinstance(cur_out, _ProgressStreamProxy):
                cur_out.flush_remainder()
            if isinstance(cur_err, _ProgressStreamProxy):
                cur_err.flush_remainder()
            if _SAVED_STDOUT is not None:
                sys.stdout = _SAVED_STDOUT
            if _SAVED_STDERR is not None:
                sys.stderr = _SAVED_STDERR
            _SAVED_STDOUT = None
            _SAVED_STDERR = None


class SimulationProgress:
    """Context manager driving the Rust dual-column simulation progress bar and message log."""

    def __init__(
        self,
        total_intervals: int,
        *,
        initial_interval: int = 0,
        quiet: bool = False,
        leave: bool = True,
        _rust_override: progress_bindings.TerminalProgress | None = None,
        _force_capture: bool = False,
    ) -> None:
        self._rust = (
            _rust_override
            if _rust_override is not None
            else progress_bindings.TerminalProgress.simulation(
                max(int(total_intervals), 1),
                max(int(initial_interval), 0),
                bool(quiet),
                bool(leave),
            )
        )
        self._force_capture = _force_capture
        self._proxy_installed = False
        self._final_time_label: str | None = None

    @property
    def rust(self) -> progress_bindings.TerminalProgress:
        """Underlying Rust ``TerminalProgress`` handle."""
        return self._rust

    def __enter__(self) -> SimulationProgress:
        self._proxy_installed = _enter_stream_proxy(self._rust, force_capture=self._force_capture)
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        try:
            _exit_stream_proxy(self._proxy_installed)
        finally:
            self._proxy_installed = False
            self._rust.finish(self._final_time_label if exc_type is None else None)

    def begin_interval(self, interval_1based: int, time_label: str | None = None) -> None:
        """Start interval ``interval_1based`` (`1..=total_intervals`)."""
        self._rust.begin_interval(int(interval_1based), time_label)

    def begin_emplacement(self, total: int) -> None:
        """Mark the start of crater emplacement for the current interval."""
        self._rust.begin_emplacement(max(int(total), 0))

    def set_position(self, done: int, total: int) -> None:
        """Update intra-interval emplacement position."""
        self._rust.set_position(max(int(done), 0), max(int(total), 0))

    def begin_saving(self, time_label: str | None = None) -> None:
        """Mark the start of interval saving and ``save_actions``."""
        if time_label is not None:
            self._final_time_label = time_label
        self._rust.begin_saving(time_label)

    def finish_interval(self, time_label: str | None = None) -> None:
        """Mark the current interval complete."""
        if time_label is not None:
            self._final_time_label = time_label
        self._rust.finish_interval(time_label)


class ProgressBar[T]:
    """Context-managed or iterable single-column Rust progress bar (automatically nests inside ``SimulationProgress``)."""

    def __init__(
        self,
        iterable: Iterable[T] | None = None,
        *,
        total: int | None = None,
        desc: str = "",
        unit: str = "",
        quiet: bool = False,
        disable: bool = False,
        leave: bool = False,
        _rust_override: progress_bindings.TerminalProgress | None = None,
        _force_capture: bool = False,
    ) -> None:
        self._iterable = iterable
        if total is None and iterable is not None and hasattr(iterable, "__len__"):
            try:
                total = len(iterable)  # type: ignore[arg-type]
            except TypeError:
                total = 0
        self._total = max(int(total or 0), 0)
        self._done = 0
        self._disabled = bool(quiet or disable)
        self._rust = (
            _rust_override
            if _rust_override is not None
            else progress_bindings.TerminalProgress.task(
                desc,
                unit=unit,
                total=self._total,
                quiet=self._disabled,
                leave=bool(leave),
            )
        )
        self._force_capture = _force_capture
        self._proxy_installed = False
        self._closed = False

    @property
    def rust(self) -> progress_bindings.TerminalProgress:
        """Underlying Rust ``TerminalProgress`` handle."""
        return self._rust

    def update(self, n: int = 1) -> None:
        """Advance progress by ``n`` items."""
        if self._closed or self._disabled:
            return
        self._done += int(n)
        self._rust.set_position(self._done, self._total)

    def set_description(self, desc: str) -> None:
        """Update the task description text."""
        if not self._closed and not self._disabled:
            self._rust.set_description(desc)

    def close(self) -> None:
        """Finalize and clean up the progress bar."""
        if self._closed:
            return
        self._closed = True
        try:
            _exit_stream_proxy(self._proxy_installed)
        finally:
            self._proxy_installed = False
            self._rust.finish(None)

    def __enter__(self) -> ProgressBar[T]:
        if not self._disabled:
            self._proxy_installed = _enter_stream_proxy(self._rust, force_capture=self._force_capture)
        return self

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        self.close()

    def __iter__(self) -> Iterator[T]:
        if self._iterable is None:
            raise TypeError("ProgressBar has no iterable to iterate over.")
        if self._disabled:
            yield from self._iterable
            return
        self._proxy_installed = _enter_stream_proxy(self._rust, force_capture=self._force_capture)
        try:
            for item in self._iterable:
                yield item
                self._done += 1
                self._rust.set_position(self._done, self._total)
        finally:
            self.close()


def progress_bar[T](
    iterable: Iterable[T] | None = None,
    *,
    total: int | None = None,
    desc: str = "",
    unit: str = "",
    quiet: bool = False,
    disable: bool = False,
    leave: bool = False,
) -> ProgressBar[T]:
    """Create a Rust-backed :class:`ProgressBar` usable either in a ``for`` loop or ``with`` statement."""
    return ProgressBar(
        iterable,
        total=total,
        desc=desc,
        unit=unit,
        quiet=quiet,
        disable=disable,
        leave=leave,
    )
