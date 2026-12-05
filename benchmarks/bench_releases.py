"""Track Cratermaker's performance across releases.

Each version gets its own virtual environment: published releases are installed from their PyPI wheels, ``current`` is
built from the working tree, and ``git:<ref>`` is built from a git ref. Every benchmark task runs in a fresh subprocess
(so peak RSS and import time are exact), from a scratch directory (so the repository's own ``cratermaker`` package is
never imported by accident). Tasks are interleaved across versions within each repeat, so slow drifts in machine state
(thermal throttling, background load) affect all versions alike.

The worker adapts to the API of the version it runs under (argument names have changed between releases): it uses the
names the installed version prefers, detected from its signatures, so the same work is timed in every version.

Usage
-----
    python benchmarks/bench_releases.py                                   # last two PyPI releases + current, all tasks
    python benchmarks/bench_releases.py --versions 2026.11.0a0 current --tasks global_sim local_mare --repeat 3
    python benchmarks/bench_releases.py --profile                         # also dump a cProfile .prof per version and task
    python benchmarks/bench_releases.py --plot benchmarks/results/<file>.json

Results are written to ``benchmarks/results/bench_<date>.json`` with a comparison figure alongside.
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent
QMC_CSV = REPO_ROOT / "docs" / "_static" / "qmc_input.csv"
DEFAULT_WORK_DIR = Path.home() / ".cache" / "cratermaker-bench"
RESULTS_DIR = HERE / "results"
PYTHON_VERSION = "3.13"
RESULT_TAG = "RESULT_JSON:"

# name -> (label, description). Tasks run in this order; reload_and_read and export reuse global_sim's output.
TASKS: dict[str, tuple[str, str]] = {
    "import": ("Import", "import cratermaker and resolve Simulation (lazy exports load the components on first use)"),
    "mesh_icosphere9": ("Icosphere mesh (gl=9)", "generate and save a grid level 9 icosphere surface"),
    "mesh_hireslocal": ("Hireslocal mesh (20 m)", "generate and save a 20 m/px, 15 km radius hireslocal surface"),
    "global_sim": ("Global sim (gl=8, 5 iv)", "realmoon, gl=8, quasi-MC craters, 4310-4290 Ma, largest crater 200 km"),
    "local_highlands": ("Local highlands (500 m)", "realmoon hireslocal 500 m/px, 250 km radius, 4200-4195 Ma"),
    "local_mare": ("Local mare (20 m)", "realmoon hireslocal 20 m/px, 10 km radius, 3540-3530 Ma"),
    "reload_and_read": ("Reload + read 6 iv", "load the global_sim simulation and read every saved interval"),
    "export": ("Export (global)", "export the last global_sim interval: GeoTIFF, VTK, crater CSV"),
}
DEPENDS_ON_GLOBAL = {"reload_and_read", "export"}


# ----------------------------------------------------------------------------------------------------------------------
# Worker side: runs inside the environment of the version being measured
# ----------------------------------------------------------------------------------------------------------------------


def _dir_size_breakdown(path: Path) -> dict[str, int]:
    """Bytes under ``path``: total, static grid, time-varying surface data, crater counting data, and other."""
    out = dict.fromkeys(("total", "grid", "surface_data", "counting_data", "other"), 0)
    if not path.exists():
        return out
    grid_files = {"grid.nc", "local_grid.nc", "local_grid_indices.npz"}
    for root, _dirs, files in os.walk(path):
        for f in files:
            fp = Path(root) / f
            try:
                size = fp.stat().st_size
            except OSError:
                continue
            rel = fp.relative_to(path)
            parts = rel.parts
            out["total"] += size
            if f in grid_files or "grid.zarr" in parts:
                out["grid"] += size
            elif "surface.zarr" in parts or parts[0] == "surface":
                out["surface_data"] += size
            elif f == "craters.parquet" or "craters.parquet" in parts or parts[0] == "counting":
                out["counting_data"] += size
            else:
                out["other"] += size
    return out


class _Api:
    """The argument names of the installed Cratermaker version."""

    def __init__(self, cm) -> None:
        import inspect

        self.cm = cm
        self.sim_params = inspect.signature(cm.Simulation.__init__).parameters
        # Releases from 2026.12 rename the arguments (keeping the old names as deprecated aliases)
        self.new = "sim_dir" in self.sim_params
        self.inspect = inspect

    def sim_kwargs(self, sim_dir: Path, seed: int | None = None, **kw) -> dict:
        """Arguments for a new (overwritten) Simulation; kw uses the new names grid_level and resolution."""
        if self.new:
            out = {"sim_dir": str(sim_dir), "overwrite": True}
            if seed is not None:
                out["seed"] = seed
        else:
            out = {"simdir": str(sim_dir), "reset": True, "ask_overwrite": False}
            if seed is not None:
                out["rng_seed"] = seed
            renames = {"grid_level": "gridlevel", "resolution": "pix"}
            kw = {renames.get(k, k): v for k, v in kw.items()}
        return {**out, **kw}

    def run(self, sim, **kw) -> None:
        if not self.new and "n_intervals" in kw:
            kw["ninterval"] = kw.pop("n_intervals")
        sim.run(**kw)

    def load(self, sim_dir: Path):
        # Before 2026.12, Simulation.load(interval) loaded a saved interval, not a simulation directory
        if self.new:
            if hasattr(self.cm.Simulation, "load"):
                return self.cm.Simulation.load(str(sim_dir))
            return self.cm.Simulation(sim_dir=str(sim_dir), overwrite=False)
        return self.cm.Simulation(simdir=str(sim_dir), reset=False, ask_overwrite=False)

    def pick(self, func, *candidates: str) -> str:
        """The first of the candidate argument names that func takes explicitly (else the last, the oldest name)."""
        params = self.inspect.signature(func).parameters
        return next((c for c in candidates if c in params), candidates[-1])


def _sim_extra(sim) -> dict:
    extra = {"n_face": int(sim.surface.n_face)}
    counting = getattr(sim, "counting", None)
    for name in ("observed", "emplaced"):
        n = getattr(counting, f"n_{name}", None)
        if n is None:
            try:
                n = len(getattr(counting, name))
            except Exception:
                n = None
        extra[f"n_{name}"] = None if n is None else int(n)
    return extra


def _task(api: _Api, task: str, sim_path: Path) -> dict:
    """Run one task and return extra metrics about the work done. The caller times this function."""
    cm = api.cm
    if task in DEPENDS_ON_GLOBAL:
        if not sim_path.exists():
            raise RuntimeError(f"{task} needs the output of global_sim at {sim_path}")
    elif sim_path.exists():
        shutil.rmtree(sim_path)

    if task == "mesh_icosphere9":
        maker = cm.Surface.maker
        kw = {
            api.pick(maker, "sim_dir", "simdir"): str(sim_path),
            api.pick(maker, "grid_level", "gridlevel"): 9,
            api.pick(maker, "reset"): True,
        }
        if not api.new:
            kw["ask_overwrite"] = False
        surf = maker(surface="icosphere", **kw)
        return {"n_face": int(surf.n_face), "n_node": int(surf.n_node)}

    if task == "mesh_hireslocal":
        sim = cm.Simulation(
            **api.sim_kwargs(sim_path, surface="hireslocal", resolution=20.0, local_location=(0.0, 0.0), local_radius=15e3)
        )
        return {"n_face": int(sim.surface.n_face)}

    if task == "global_sim":
        sim = cm.Simulation(
            **api.sim_kwargs(
                sim_path,
                seed=2452346,
                target="Moon",
                morphology="realmoon",
                grid_level=8,
                save_observed=True,
                save_emplaced=True,
                quasimc_file=str(QMC_CSV),
                save_actions=[],
            )
        )
        sim.largest_crater = 200e3
        api.run(sim, time_start=4310, time_end=4290, n_intervals=5)
        return _sim_extra(sim)

    if task == "local_highlands":
        sim = cm.Simulation(
            **api.sim_kwargs(
                sim_path,
                seed=1123661,
                surface="hireslocal",
                morphology="realmoon",
                resolution=500.0,
                local_radius=250.0e3,
                save_observed=True,
                save_emplaced=True,
                save_actions=[],
            )
        )
        api.run(sim, time_start=4200, time_end=4195, n_intervals=5)
        return _sim_extra(sim)

    if task == "local_mare":
        sim = cm.Simulation(
            **api.sim_kwargs(
                sim_path,
                seed=349572341964,
                surface="hireslocal",
                morphology="realmoon",
                resolution=20.0,
                local_radius=10.0e3,
                save_observed=True,
                save_emplaced=True,
                save_actions=[],
            )
        )
        api.run(sim, time_start=3540, time_end=3530, n_intervals=5)
        return _sim_extra(sim)

    if task == "reload_and_read":
        sim = api.load(sim_path)
        for iv in range(6):
            sim.surface.read_saved_output(interval=iv)
        return {"n_face": int(sim.surface.n_face)}

    if task == "export":
        sim = api.load(sim_path)
        export_dir = Path(sim.export_dir)
        if export_dir.exists():
            shutil.rmtree(export_dir)
        export_dir.mkdir(parents=True, exist_ok=True)
        iv = 5
        steps = {
            "surface_geotiff": lambda: sim.surface.export(driver="GeoTIFF", interval=iv, ask_overwrite=False),
            "surface_vtk": lambda: sim.surface.export(driver="VTK", interval=iv, ask_overwrite=False),
            "counting_csv": lambda: sim.counting.export(driver="CSV", interval=iv, ask_overwrite=False),
        }
        timings: dict[str, float | str] = {}
        for name, fn in steps.items():
            t0 = time.perf_counter()
            try:
                fn()
                timings[name] = time.perf_counter() - t0
            except Exception as e:  # an older release may not support a driver; record it instead of failing the task
                timings[name] = f"failed: {type(e).__name__}: {e}"[:300]
        return {"step_wall_s": timings}

    raise ValueError(f"Unknown task: {task}")


def run_worker(task: str, sim_dir: str, profile_path: str | None) -> None:
    import resource
    import warnings

    warnings.simplefilter("ignore")
    t0 = time.perf_counter()
    import cratermaker as cm

    t_import = time.perf_counter() - t0
    sim_path = Path(sim_dir)
    extra: dict = {}
    if task == "import":
        _ = cm.Simulation
        wall = time.perf_counter() - t0
    else:
        api = _Api(cm)
        profiler = None
        if profile_path:
            import cProfile

            profiler = cProfile.Profile()
            profiler.enable()
        t0 = time.perf_counter()
        extra = _task(api, task, sim_path)
        wall = time.perf_counter() - t0
        if profiler is not None:
            profiler.disable()
            profiler.dump_stats(profile_path)
    # ru_maxrss is in bytes on macOS and in KiB on Linux
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    rss_mib = rss / 1024**2 if sys.platform == "darwin" else rss / 1024
    result = {
        "version": cm.__version__,
        "wall_s": wall,
        "import_s": t_import,
        "peak_rss_mib": rss_mib,
        "disk": _dir_size_breakdown(sim_path) if task != "import" else None,
        "extra": extra,
    }
    print(RESULT_TAG + json.dumps(result))


# ----------------------------------------------------------------------------------------------------------------------
# Driver side: builds the environments, runs the tasks, writes and plots the results
# ----------------------------------------------------------------------------------------------------------------------


def _version_key(v: str) -> tuple:
    """Sort key for PEP 440-style release strings such as 2026.12.0a0 (numerically, not alphabetically)."""
    m = re.match(r"^(\d+(?:\.\d+)*)(?:(a|b|rc)(\d+))?", v)
    if not m:
        return ((),)
    nums = tuple(int(x) for x in m.group(1).split("."))
    pre = {"a": 0, "b": 1, "rc": 2, None: 3}[m.group(2)]
    return (nums, pre, int(m.group(3) or 0))


def latest_pypi_releases(n: int) -> list[str]:
    import urllib.request

    with urllib.request.urlopen("https://pypi.org/pypi/cratermaker/json", timeout=30) as r:
        releases = json.load(r)["releases"]
    published = [v for v, files in releases.items() if files]
    return sorted(published, key=_version_key)[-n:]


def _sh(cmd: list[str], **kw) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if proc.returncode != 0:
        raise RuntimeError(f"Command failed: {' '.join(cmd)}\n{proc.stdout}\n{proc.stderr}")
    return proc


def ensure_env(version: str, work_dir: Path, rebuild: bool) -> Path:
    """The Python of the environment for a version, created if needed. ``current`` is rebuilt from the working tree every run."""
    safe = version.replace("/", "_").replace(":", "_")
    env = work_dir / "envs" / safe
    python = env / "bin" / "python"
    marker = env / ".bench-installed"
    if version != "current" and marker.exists() and not rebuild:
        return python
    if rebuild and env.exists():
        shutil.rmtree(env)
    if not python.exists():
        _sh(["uv", "venv", "--quiet", "--python", PYTHON_VERSION, str(env)])
    # Compile the bytecode at install time, so that the first import is not slowed down by it
    install = ["uv", "pip", "install", "--quiet", "--compile-bytecode", "--python", str(python)]
    if version == "current":
        print("  building the working tree (release profile)...", flush=True)
        _sh(install + ["--reinstall-package", "cratermaker", "--refresh-package", "cratermaker", str(REPO_ROOT)])
    elif version.startswith("git:"):
        ref = version[4:]
        src = work_dir / "src" / safe
        if src.exists():
            _sh(["git", "-C", str(REPO_ROOT), "worktree", "remove", "--force", str(src)])
        _sh(["git", "-C", str(REPO_ROOT), "worktree", "add", "--detach", str(src), ref])
        print(f"  building {ref} from source...", flush=True)
        _sh(install + [str(src)])
    else:
        _sh(install + [f"cratermaker=={version}"])
    marker.write_text(dt.datetime.now().isoformat())
    return python


def env_info(python: Path) -> dict:
    code = (
        "import json, importlib.metadata as m\n"
        "pk = ['cratermaker', 'numpy', 'scipy', 'xarray', 'uxarray', 'numba', 'zarr']\n"
        "out = {}\n"
        "for p in pk:\n"
        "    try: out[p] = m.version(p)\n"
        "    except Exception: out[p] = None\n"
        "print(json.dumps(out))"
    )
    return json.loads(_sh([str(python), "-c", code]).stdout)


def invoke(python: Path, task: str, sim_dir: Path, work_dir: Path, profile_path: Path | None) -> dict:
    env = os.environ.copy()
    env.pop("PYTHONPATH", None)
    env.pop("VIRTUAL_ENV", None)
    env["MPLBACKEND"] = "Agg"
    env["MPLCONFIGDIR"] = str(work_dir / "mpl")
    cmd = [str(python), str(Path(__file__).resolve()), "--worker", task, str(sim_dir)]
    if profile_path is not None:
        profile_path.parent.mkdir(parents=True, exist_ok=True)
        cmd += ["--profile-path", str(profile_path)]
    scratch = work_dir / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(cmd, cwd=scratch, env=env, capture_output=True, text=True)
    for line in reversed(proc.stdout.splitlines()):
        if line.startswith(RESULT_TAG):
            return json.loads(line[len(RESULT_TAG) :])
    tail = "\n".join(proc.stderr.strip().splitlines()[-15:])
    return {"error": f"exit {proc.returncode}: {tail}"}


def summarize(results: dict, versions: list[str], tasks: list[str]) -> str:
    """A text table of the fastest wall time per task and version, with ratios to the first version."""
    base = versions[0]
    head = f"{'task':<26}" + "".join(f"{v:>16}" for v in versions) + "".join(f"{'speedup ' + v:>22}" for v in versions[1:])
    lines = [head, "-" * len(head)]
    for task in tasks:
        row = f"{TASKS[task][0]:<26}"
        best = {}
        for v in versions:
            runs = [r for r in results[v].get(task, []) if "wall_s" in r]
            best[v] = min((r["wall_s"] for r in runs), default=None)
            row += f"{best[v]:>15.2f}s" if best[v] is not None else f"{'failed':>16}"
        for v in versions[1:]:
            ok = best[v] and best[base]
            row += f"{best[base] / best[v]:>21.2f}x" if ok else f"{'-':>22}"
        lines.append(row)
    return "\n".join(lines)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--versions", nargs="+", help="PyPI versions, 'current', or 'git:<ref>' (default: last 2 releases + current)")
    p.add_argument("--tasks", nargs="+", choices=list(TASKS), help="tasks to run (default: all)")
    p.add_argument("--repeat", type=int, default=1, help="runs of each task per version (the fastest is reported)")
    p.add_argument("--work-dir", type=Path, default=DEFAULT_WORK_DIR, help="environments and simulation output")
    p.add_argument("--rebuild", action="store_true", help="recreate the environments of the releases")
    p.add_argument("--profile", action="store_true", help="dump a cProfile .prof per version and task (adds overhead)")
    p.add_argument("--out", type=Path, help="results JSON (default: benchmarks/results/bench_<date>.json)")
    p.add_argument("--plot", type=Path, metavar="JSON", help="only plot an earlier results file")
    p.add_argument("--worker", nargs=2, metavar=("TASK", "SIM_DIR"), help=argparse.SUPPRESS)
    p.add_argument("--profile-path", help=argparse.SUPPRESS)
    args = p.parse_args()

    if args.worker:
        run_worker(args.worker[0], args.worker[1], args.profile_path)
        return
    if args.plot:
        from plot_bench import plot_results

        print(f"Saved {plot_results(args.plot)}")
        return

    versions = args.versions or [*latest_pypi_releases(2), "current"]
    tasks = args.tasks or list(TASKS)
    if any(t in DEPENDS_ON_GLOBAL for t in tasks) and "global_sim" not in tasks:
        tasks = ["global_sim", *tasks]
    tasks = [t for t in TASKS if t in tasks]
    work_dir = args.work_dir.expanduser().resolve()
    work_dir.mkdir(parents=True, exist_ok=True)

    print(f"Versions: {', '.join(versions)}\nTasks: {', '.join(tasks)}\nWork dir: {work_dir}", flush=True)
    pythons, infos = {}, {}
    for v in versions:
        print(f"[env] {v}", flush=True)
        pythons[v] = ensure_env(v, work_dir, args.rebuild)
        infos[v] = env_info(pythons[v])
        print(f"  cratermaker {infos[v]['cratermaker']}, numpy {infos[v]['numpy']}, uxarray {infos[v]['uxarray']}", flush=True)

    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    out = args.out or RESULTS_DIR / f"bench_{stamp}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    git_rev = _sh(["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"]).stdout.strip()
    dirty = bool(_sh(["git", "-C", str(REPO_ROOT), "status", "--porcelain", "--untracked-files=no"]).stdout.strip())
    meta = {
        "date": dt.datetime.now().isoformat(timespec="seconds"),
        "machine": platform.platform(),
        "processor": _sh(["sysctl", "-n", "machdep.cpu.brand_string"]).stdout.strip() if sys.platform == "darwin" else platform.processor(),
        "cpu_count": os.cpu_count(),
        "current_git": f"{git_rev}{'+dirty' if dirty else ''}",
        "repeat": args.repeat,
        "versions": versions,
        "tasks": {t: {"label": TASKS[t][0], "description": TASKS[t][1]} for t in tasks},
        "environments": infos,
    }
    results: dict[str, dict[str, list]] = {v: {t: [] for t in tasks} for v in versions}

    # One untimed import per version first, to fill the file-system and JIT caches equally for every version
    for v in versions:
        invoke(pythons[v], "import", work_dir / "scratch", work_dir, None)

    total_runs = args.repeat * len(tasks) * len(versions)
    step_width = len(str(total_runs))
    step_idx = 0
    for _rep in range(args.repeat):
        for task in tasks:
            for v in versions:
                step_idx += 1
                sim_dir = work_dir / "runs" / v.replace(":", "_") / ("global_sim" if task in DEPENDS_ON_GLOBAL else task)
                prof = work_dir / "profiles" / v.replace(":", "_") / f"{task}.prof" if args.profile else None
                print(f"[{step_idx:>{step_width}}/{total_runs}] {TASKS[task][0]:<26} {v:<14}", end=" ", flush=True)
                res = invoke(pythons[v], task, sim_dir, work_dir, prof)
                results[v][task].append(res)
                if "error" in res:
                    print(f"FAILED\n{res['error']}", flush=True)
                else:
                    disk = res["disk"]["total"] / 1024**2 if res["disk"] else 0.0
                    n_emp = res["extra"].get("n_emplaced")
                    print(
                        f"wall {res['wall_s']:8.2f} s | RSS {res['peak_rss_mib']:7.0f} MiB | disk {disk:7.1f} MiB"
                        + (f" | {n_emp} emplaced" if n_emp is not None else ""),
                        flush=True,
                    )
                out.write_text(json.dumps({"meta": meta, "results": results}, indent=2))

    print("\n" + summarize(results, versions, tasks))
    print(f"\nSaved results to {out}")
    try:
        from plot_bench import plot_results

        print(f"Saved {plot_results(out)}")
    except Exception as e:
        print(f"(plot failed: {e})")


if __name__ == "__main__":
    main()
