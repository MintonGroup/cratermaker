"""Tests for the Rust-backed dual-column SimulationProgress, ProgressBar, resize handling, and stream logging."""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

import pytest

from cratermaker import ProgressBar, progress_bar
from cratermaker.bindings import progress_bindings
from cratermaker.utils.progress import SimulationProgress

ANSI_ESCAPE_RE = re.compile(r"\x1b\[[0-9;?]*[A-Za-z]")


def test_captured_dual_column_resize_and_stream_proxy_interleaving() -> None:
    """Simulated terminal resizes and interleaved print()/stderr writes never wrap or clobber the dual-column bar."""
    rust_prog = progress_bindings.TerminalProgress.simulation_captured(
        total_intervals=3,
        initial_interval=0,
        mode="tty",
        cols=120,
        ascii=False,
        leave=True,
    )

    with SimulationProgress(total_intervals=3, _rust_override=rust_prog, _force_capture=True) as prog:
        prog.begin_interval(1, "3.00 Gy bp")
        prog.begin_emplacement(200)
        prog.set_position(100, 200)

        # Narrow the terminal mid-interval from 120 -> 54 cols and print a multi-part message
        rust_prog.set_captured_columns(54)
        print("save_action:", "wrote frame 1")
        sys.stderr.write("warning: minor rim overlap\n")

        # Widen to 96 cols for interval 2
        rust_prog.set_captured_columns(96)
        prog.begin_saving("2.00 Gy bp")
        with progress_bar(range(15), desc="Exporting GPKG", unit="crater"):
            pass
        prog.finish_interval("2.00 Gy bp")

        # Narrow to 36 cols for interval 3
        rust_prog.set_captured_columns(36)
        prog.begin_interval(3, "1.00 Gy bp")
        prog.begin_emplacement(50)
        prog.set_position(50, 50)
        prog.finish_interval("0 My bp")

    raw = rust_prog.take_captured_output()
    assert "save_action: wrote frame 1\n" in raw
    assert "warning: minor rim overlap\n" in raw
    # Shrinking from 120 -> 54 cols must emit cursor-up clear sequences before printing the log line
    assert "\x1b[1A\r\x1b[2K" in raw
    assert raw.endswith("\n")


def test_non_tty_batch_mode_emits_plain_interval_summaries_without_ansi(tmp_path: Path) -> None:
    """When redirected to a non-TTY stream with quiet=False, one plain summary line is emitted per interval."""
    script = (
        "import cratermaker as cm\n"
        f"sim = cm.Simulation(sim_dir={str(tmp_path / 'sim')!r}, grid_level=3, morphology='basicmoon', "
        "overwrite=True, save_actions=[], quiet=False, seed=42)\n"
        "def log_action(interval=None, **_kw):\n"
        "    print(f'ACTION_LOG interval={interval}', flush=True)\n"
        "sim.add_save_action({log_action: {}})\n"
        "sim.run(age=500.0, n_intervals=2)\n"
    )
    env = {k: v for k, v in os.environ.items() if k not in ("CRATERMAKER_NO_PROGRESS", "TQDM_DISABLE", "PYVISTA_BUILDING_GALLERY")}
    env.setdefault("MPLCONFIGDIR", str(tmp_path / "mpl"))
    proc = subprocess.run(
        [sys.executable, "-P", "-c", script],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        env=env,
        check=True,
    )
    assert "ACTION_LOG interval=1" in proc.stdout
    assert "ACTION_LOG interval=2" in proc.stdout
    assert "\x1b" not in proc.stderr
    assert "\r" not in proc.stderr
    assert "[Interval 1/2]" in proc.stderr
    assert "[Interval 2/2]" in proc.stderr


def test_quiet_and_env_disable_suppress_all_progress(tmp_path: Path) -> None:
    """quiet=True and CRATERMAKER_NO_PROGRESS=1 suppress both TTY bars and batch interval summaries."""
    script = (
        "import cratermaker as cm\n"
        f"sim = cm.Simulation(sim_dir={str(tmp_path / 'sim_q')!r}, grid_level=3, morphology='basicmoon', "
        "overwrite=True, save_actions=[], quiet=True, seed=42)\n"
        "sim.run(age=500.0, n_intervals=2)\n"
        "print('DONE_OK')\n"
    )
    env = dict(os.environ)
    env.setdefault("MPLCONFIGDIR", str(tmp_path / "mpl"))
    proc = subprocess.run(
        [sys.executable, "-P", "-c", script],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        env=env,
        check=True,
    )
    assert proc.stdout.strip() == "DONE_OK"
    assert "[Interval" not in proc.stderr


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX pty test")
def test_real_pty_simulation_run_with_live_ioctl_resize_and_save_actions(tmp_path: Path) -> None:
    """End-to-end POSIX PTY test verifying dual-column rendering, TIOCGWINSZ resize, and save_action prints."""
    import fcntl
    import pty
    import select
    import struct
    import termios

    master_fd, slave_fd = pty.openpty()
    try:
        # Start terminal at 120 columns
        fcntl.ioctl(slave_fd, termios.TIOCGWINSZ, struct.pack("HHHH", 30, 120, 0, 0))

        script = (
            "import fcntl, struct, sys, termios\n"
            "import cratermaker as cm\n"
            f"sim = cm.Simulation(sim_dir={str(tmp_path / 'pty_sim')!r}, grid_level=4, morphology='basicmoon', "
            "overwrite=True, save_actions=[], quiet=False, seed=7)\n"
            "widths = [120, 74, 52, 108]\n"
            "def on_save(interval=None, **_kw):\n"
            "    idx = (interval or 0) % len(widths)\n"
            "    fcntl.ioctl(2, termios.TIOCGWINSZ, struct.pack('HHHH', 30, widths[idx], 0, 0))\n"
            "    print(f'SAVE_HOOK_{interval}')\n"
            "sim.add_save_action({on_save: {}})\n"
            "sim.run(age=1500.0, n_intervals=3)\n"
        )
        env = {
            k: v
            for k, v in os.environ.items()
            if k not in ("CRATERMAKER_NO_PROGRESS", "TQDM_DISABLE", "PYVISTA_BUILDING_GALLERY")
        }
        env["TERM"] = "xterm-256color"
        env.setdefault("MPLCONFIGDIR", str(tmp_path / "mpl"))

        proc = subprocess.Popen(
            [sys.executable, "-P", "-c", script],
            cwd=tmp_path,
            stdin=slave_fd,
            stdout=slave_fd,
            stderr=slave_fd,
            env=env,
            close_fds=True,
        )
        os.close(slave_fd)
        slave_fd = -1

        chunks: list[bytes] = []
        while True:
            rlist, _, _ = select.select([master_fd], [], [], 0.1)
            if rlist:
                try:
                    data = os.read(master_fd, 8192)
                except OSError:
                    break
                if not data:
                    break
                chunks.append(data)
            elif proc.poll() is not None:
                break
        rc = proc.wait(timeout=30)
        assert rc == 0

        text = b"".join(chunks).decode("utf-8", errors="replace")
        clean = ANSI_ESCAPE_RE.sub("", text)
        assert "SAVE_HOOK_0" in clean
        assert "SAVE_HOOK_1" in clean
        assert "SAVE_HOOK_2" in clean
        assert "SAVE_HOOK_3" in clean
        # Dual-column markers rendered during interactive TTY run
        assert ("│" in clean) or ("|" in clean)
        assert "Run" in clean
    finally:
        if slave_fd >= 0:
            os.close(slave_fd)
        os.close(master_fd)


def test_progress_bar_standalone_iteration_and_context_manager() -> None:
    """ProgressBar works both as an iterator wrapper and as a manual update() context manager."""
    items = list(progress_bar(range(25), desc="Testing iter", unit="item", quiet=True))
    assert items == list(range(25))

    with ProgressBar(total=10, desc="Testing ctx", unit="step", quiet=True) as pbar:
        for _ in range(10):
            pbar.update(1)


@pytest.mark.skipif(sys.platform == "win32", reason="POSIX SIGINT test")
def test_sigint_interrupts_native_populate_mid_interval(tmp_path: Path) -> None:
    """Sending SIGINT (Ctrl-C) while Rust is inside detached native crater formation raises KeyboardInterrupt promptly."""
    import signal
    import time

    script = (
        "import sys, time\n"
        "import cratermaker as cm\n"
        f"sim = cm.Simulation(sim_dir={str(tmp_path / 'sigint_sim')!r}, surface='hireslocal', "
        "local_radius=500.0, resolution=3.0, morphology='realmoon', fe=80.0, "
        "overwrite=True, save_actions=[], quiet=True, seed=11)\n"
        "print('READY_IN_SIM', flush=True)\n"
        "try:\n"
        "    sim.run(age=3500.0, n_intervals=1)\n"
        "except KeyboardInterrupt:\n"
        "    print('CAUGHT_KEYBOARD_INTERRUPT', flush=True)\n"
        "    sys.exit(0)\n"
        "sys.exit(2)\n"
    )
    env = dict(os.environ)
    env.setdefault("MPLCONFIGDIR", str(tmp_path / "mpl"))

    proc = subprocess.Popen(
        [sys.executable, "-P", "-c", script],
        cwd=tmp_path,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
    )
    assert proc.stdout is not None
    ready_line = proc.stdout.readline().strip()
    assert ready_line == "READY_IN_SIM"

    # Let native populate_and_emplace_native enter the multi-second detached Rust batch loop
    time.sleep(0.25)
    t0 = time.perf_counter()
    proc.send_signal(signal.SIGINT)
    out, err = proc.communicate(timeout=5.0)
    latency = time.perf_counter() - t0

    assert proc.returncode == 0, f"Expected clean KeyboardInterrupt exit, got rc={proc.returncode}, stderr={err}"
    assert "CAUGHT_KEYBOARD_INTERRUPT" in out
    assert latency < 3.0, f"SIGINT cancellation took too long ({latency:.2f}s)"

