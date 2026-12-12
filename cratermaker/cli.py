"""Unified command-line interface for Cratermaker (`cratermaker <command> ...`)."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path


def _cmd_show3d(args: argparse.Namespace) -> int:
    simdir = args.simdir.expanduser().resolve()
    if not simdir.is_dir():
        print(f"[ERROR] Simulation directory not found: {simdir}", file=sys.stderr)
        return 1

    from cratermaker import Simulation

    sim = Simulation.load(simdir)

    show_kwargs: dict = {
        "interval": args.interval,
        "theme": args.theme,
        "enable_interactive": True,
    }
    if args.variable_name is not None:
        show_kwargs["variable_name"] = args.variable_name
    if args.cmap is not None:
        show_kwargs["cmap"] = args.cmap
    if args.superdomain:
        show_kwargs["superdomain"] = True
    if args.no_counting:
        show_kwargs["include_counting"] = False
    if args.no_label:
        show_kwargs["label"] = None

    sim.show3d(**show_kwargs)
    return 0


def _cmd_plot(args: argparse.Namespace) -> int:
    simdir = args.simdir.expanduser().resolve()
    if not simdir.is_dir():
        print(f"[ERROR] Simulation directory not found: {simdir}", file=sys.stderr)
        return 1

    from cratermaker import Simulation

    sim = Simulation.load(simdir)

    if args.panels:
        panels = [name for item in args.panels for name in item.split(",") if name]
        panel_kwargs: dict = {
            "panels": panels,
            "interval": args.interval,
            "show": not args.no_show,
            "save": args.save or (args.filename is not None),
            "close_when_done": args.no_show,
        }
        if args.filename is not None:
            panel_kwargs["filename"] = args.filename
        if args.no_label:
            panel_kwargs["suptitle"] = None
        sim.plot_panels(**panel_kwargs)
        return 0

    plot_kwargs: dict = {
        "interval": args.interval,
        "plot_style": args.plot_style,
        "show": not args.no_show,
        "save": args.save or (args.filename is not None),
        "close_when_done": args.no_show,
        "include_counting": args.include_counting,
        "superdomain": args.superdomain,
    }
    if args.variable_name is not None:
        plot_kwargs["variable_name"] = args.variable_name
    if args.cmap is not None:
        plot_kwargs["cmap"] = args.cmap
    if args.filename is not None:
        plot_kwargs["filename"] = args.filename
    if args.no_label:
        plot_kwargs["label"] = None

    sim.plot(**plot_kwargs)
    return 0


def _find_gui_binary(repo_root: Path | None = None) -> Path | None:
    """Locate the ``cratermaker-gui`` executable.

    Checked in order: the ``cratermaker-gui`` wheel installed in this Python environment (``pip install
    "cratermaker[gui]"``), ``PATH``, and a source checkout's ``<repo_root>/target/{release,debug}/``.
    """
    try:
        from cratermaker_gui import executable
    except ImportError:
        pass
    else:
        bundled = executable()
        if bundled.is_file():
            return bundled

    on_path = shutil.which("cratermaker-gui")
    if on_path is not None:
        return Path(on_path)

    root = Path(__file__).resolve().parents[1] if repo_root is None else Path(repo_root)
    exe_name = "cratermaker-gui.exe" if sys.platform == "win32" else "cratermaker-gui"
    for profile in ("release", "debug"):
        candidate = root / "target" / profile / exe_name
        if candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate
    return None


def _cmd_gui(args: argparse.Namespace) -> int:
    gui_bin = _find_gui_binary()
    if gui_bin is None:
        print(
            "[ERROR] The 'cratermaker-gui' executable was not found.\n"
            "Install the prebuilt GUI for this Cratermaker version with:\n"
            '  pip install "cratermaker[gui]"\n'
            "From a Cratermaker source checkout (requires system GDAL >= 3.8) you can instead build it once with\n"
            "  cargo build --release -p cratermaker-gui\n"
            "or build and launch it in one step with:\n"
            "  cargo run --release -p cratermaker-gui\n"
            "Run `cratermaker --help` for the other cratermaker commands.",
            file=sys.stderr,
        )
        return 1

    forwarded = list(getattr(args, "gui_args", None) or [])
    if forwarded[:1] == ["--"]:
        forwarded = forwarded[1:]
    proc = subprocess.run([str(gui_bin), *forwarded], check=False, **_windows_std_handles())  # noqa: S603
    return int(proc.returncode)


def _windows_std_handles() -> dict:
    """On Windows, hand this process's stdout/stderr to the GUI explicitly.

    The release GUI is a windowed (not console) program, which receives no standard handles unless they are passed
    to it, so ``--help``, ``--version`` and ``--self-test`` output would otherwise be lost.
    """
    if sys.platform != "win32":
        return {}
    try:
        return {"stdout": sys.stdout.fileno(), "stderr": sys.stderr.fileno()}
    except (AttributeError, OSError, ValueError):  # e.g. streams replaced by a notebook or IDE
        return {}


def _cmd_migrate(args: argparse.Namespace) -> int:
    from cratermaker.utils.migrate_storage import run_migration_cli

    return run_migration_cli(args)


def _dir_size_mb(path: Path) -> float:
    if not path.exists():
        return 0.0
    if path.is_file():
        return path.stat().st_size / 1e6
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file()) / 1e6


def _print_mesh_info(grid_store: Path) -> None:
    """Print the face and node counts of a ``grid.zarr`` store, split into local region and superdomain if it has one.

    Only the store's metadata and the local region's index arrays are read, so the surface itself is never built.
    """
    from cratermaker.bindings import surface_bindings
    from cratermaker.components.surface.hireslocal import _LOCAL_REGION_NAME

    try:
        attrs = surface_bindings.read_grid_attrs(grid_store)
        region = surface_bindings.load_grid_region(grid_store, _LOCAL_REGION_NAME)
    except Exception as e:  # noqa: BLE001 - a damaged store should not stop the rest of the report
        print(f"  Mesh       : unreadable ({e})")
        return
    n_face = int(attrs["n_face"])
    n_node = int(attrs["n_node"])
    print(f"  Mesh       : {n_face:,} faces, {n_node:,} nodes")
    if region is not None:
        n_local_face = len(region["face_indices"])
        n_local_node = len(region["node_indices"])
        print(f"    Local      : {n_local_face:,} faces, {n_local_node:,} nodes")
        print(f"    Superdomain: {n_face - n_local_face:,} faces, {n_node - n_local_node:,} nodes")


def _cmd_info(args: argparse.Namespace) -> int:
    import json

    import yaml

    simdir = args.simdir.expanduser().resolve()
    if not simdir.is_dir():
        print(f"[ERROR] Simulation directory not found: {simdir}", file=sys.stderr)
        return 1

    print(f"Simulation: {simdir}")
    cfg_file = simdir / "cratermaker.yaml"
    cfg: dict = {}
    if cfg_file.exists():
        with cfg_file.open(encoding="utf-8") as f:
            cfg = yaml.safe_load(f) or {}
        # The DEM file lists can be long, so they are reported on their own lines below instead of in the config dict
        surface_config = dict(cfg.get("surface_config") or {})
        dem_file_list = surface_config.pop("dem_file_list", None)
        superdomain_dem_file = surface_config.pop("superdomain_dem_file", None)
        print(f"  Target     : {cfg.get('target', 'unknown')}")
        print(f"  Surface    : {cfg.get('surface', 'unknown')} ({surface_config})")
        if dem_file_list is not None:
            if isinstance(dem_file_list, (str, Path)):
                dem_file_list = [dem_file_list]
            print(f"  Local DEM  : {len(dem_file_list)} file(s)")
            for dem_file in dem_file_list:
                print(f"    {dem_file}")
        if superdomain_dem_file is not None:
            print("  Superdomain DEM:")
            print(f"    {superdomain_dem_file}")
        print(f"  Morphology : {cfg.get('morphology', 'unknown')}")
        print(f"  Interval   : {cfg.get('interval', 'unknown')} (elapsed={cfg.get('elapsed_time')} My, time={cfg.get('time')} My BP)")

    data_dir = simdir / "data"
    sdir = data_dir if (data_dir / "surface.zarr").exists() or (data_dir / "grid.zarr").exists() else (simdir / "surface")
    if (sdir / "grid.zarr").exists():
        _print_mesh_info(sdir / "grid.zarr")
    if sdir.is_dir():
        zarr_idx = sdir / "surface.zarr" / "cratermaker_index.json"
        if zarr_idx.exists():
            m = json.loads(zarr_idx.read_text(encoding="utf-8"))
            n_iv = sum(len(s["intervals"]) for s in m.get("shards", []))
            n_sh = len(m.get("shards", []))
            prec = m.get("storage_precision")
            print(
                f"  Surface db : Zarr v3 ({n_iv} intervals, {n_sh} shards, precision={prec}, "
                f"{_dir_size_mb(sdir / 'surface.zarr'):.2f} MB)"
            )
        else:
            legacy = list(sdir.glob("surface[0-9]*.nc"))
            size_mb = sum(f.stat().st_size for f in legacy) / 1e6
            print(f"  Surface db : Legacy NetCDF ({len(legacy)} files, {size_mb:.2f} MB)")
        if (sdir / "grid.zarr").exists():
            print(f"  Grid store : grid.zarr ({_dir_size_mb(sdir / 'grid.zarr'):.2f} MB)")
        elif (sdir / "grid.nc").exists():
            print(f"  Grid file  : grid.nc, legacy ({_dir_size_mb(sdir / 'grid.nc'):.2f} MB)")

    cdir = data_dir if (data_dir / "craters.parquet").exists() else (simdir / "counting")
    if cdir.is_dir():
        pq_idx = cdir / "craters.parquet" / "cratermaker_counting_index.json"
        if pq_idx.exists():
            m = json.loads(pq_idx.read_text(encoding="utf-8"))
            print(
                f"  Counting db: Parquet ({len(m.get('observed_intervals', []))} observed, "
                f"{len(m.get('emplaced_intervals', []))} emplaced intervals, "
                f"{_dir_size_mb(cdir / 'craters.parquet'):.2f} MB)"
            )
        else:
            legacy = list(cdir.glob("*_craters[0-9]*.nc"))
            if legacy:
                size_mb = sum(f.stat().st_size for f in legacy) / 1e6
                print(f"  Counting db: Legacy NetCDF ({len(legacy)} files, {size_mb:.2f} MB)")
            else:
                print("  Counting db: none")
    return 0


def _build_arg_parser() -> argparse.ArgumentParser:
    from cratermaker._version_utils import get_version

    parser = argparse.ArgumentParser(
        prog="cratermaker",
        description="Cratermaker command-line tools for inspecting, visualizing, and migrating simulations.",
        epilog="Run `cratermaker` with no command to launch the desktop GUI (the same as `cratermaker gui`).",
    )
    parser.add_argument("--version", action="version", version=f"cratermaker {get_version()}")
    subparsers = parser.add_subparsers(dest="command", required=True, metavar="<command>")

    # show3d
    p_show3d = subparsers.add_parser(
        "show3d",
        help="Open an interactive 3D PyVista viewer for a saved simulation.",
    )
    p_show3d.add_argument("simdir", nargs="?", type=Path, default=Path(), help="Simulation directory (default: .).")
    p_show3d.add_argument("-i", "--interval", type=int, default=None, help="Initial interval (default: latest).")
    p_show3d.add_argument("-v", "--variable", dest="variable_name", type=str, default=None, help="Face variable to color the surface.")
    p_show3d.add_argument("--cmap", type=str, default=None, help="Colormap name.")
    p_show3d.add_argument("--superdomain", action="store_true", help="Show full superdomain (HiResLocalSurface).")
    p_show3d.add_argument("--no-counting", action="store_true", help="Disable crater overlays.")
    p_show3d.add_argument("--no-label", action="store_true", help="Hide simulation time label.")
    p_show3d.add_argument("--theme", type=str, default="cratermaker", help="PyVista plot theme (default: cratermaker).")
    p_show3d.set_defaults(func=_cmd_show3d)

    # plot
    p_plot = subparsers.add_parser(
        "plot",
        help="Generate a 2D map, hillshade, or multi-panel plot of a saved simulation.",
    )
    p_plot.add_argument("simdir", nargs="?", type=Path, default=Path(), help="Simulation directory (default: .).")
    p_plot.add_argument("-i", "--interval", type=int, default=None, help="Interval to plot (default: latest).")
    p_plot.add_argument("--style", dest="plot_style", choices=["hillshade", "map"], default="hillshade", help="Plot style (default: hillshade).")
    p_plot.add_argument(
        "--panels",
        nargs="+",
        metavar="PANEL",
        default=None,
        help="Compose a multi-panel figure instead of a single plot, e.g. '--panels hillshade csfd' or '--panels hillshade,csfd'. "
        "Available: hillshade, map, counting, csfd, dsfd, rplot, hartmann, density_vs_time, isochrons, composition, core, transect, age_distribution.",
    )
    p_plot.add_argument("-v", "--variable", dest="variable_name", type=str, default=None, help="Face variable to plot.")
    p_plot.add_argument("--cmap", type=str, default=None, help="Colormap name.")
    p_plot.add_argument("-o", "--output", dest="filename", type=Path, default=None, help="Output image path.")
    p_plot.add_argument("--save", action="store_true", help="Save plot to simulation plot directory.")
    p_plot.add_argument("--no-show", action="store_true", help="Do not display interactive matplotlib window.")
    p_plot.add_argument("--superdomain", action="store_true", help="Plot full superdomain (HiResLocalSurface).")
    p_plot.add_argument("--include-counting", action="store_true", help="Overlay observed craters.")
    p_plot.add_argument("--no-label", action="store_true", help="Hide simulation label.")
    p_plot.set_defaults(func=_cmd_plot)

    # migrate
    p_mig = subparsers.add_parser(
        "migrate",
        help="Migrate legacy NetCDF surface/counting files to Zarr v3 / Apache Parquet.",
    )
    p_mig.add_argument("paths", nargs="+", type=Path, help="Simulation director(ies) to migrate.")
    p_mig.add_argument("--shard-size", type=int, default=50, help="Max intervals per keyframe shard (default: 50; 0 for unlimited).")
    p_mig.add_argument("--precision", type=float, default=None, help="Optional tolerance (e.g. 1e-4) for intermediate surface deltas.")
    p_mig.add_argument("--verify", choices=["sample", "all", "none"], default="sample", help="Verification level (default: sample).")
    p_mig.add_argument("--remove-legacy", action="store_true", help="Delete legacy *.nc interval files after verified migration.")
    p_mig.add_argument("--overwrite", action="store_true", help="Overwrite existing Zarr/Parquet stores.")
    p_mig.add_argument("--surface-only", action="store_true", help="Only migrate surface data.")
    p_mig.add_argument("--counting-only", action="store_true", help="Only migrate counting data.")
    p_mig.add_argument("--quiet", action="store_true", help="Disable progress bars.")
    p_mig.set_defaults(func=_cmd_migrate)

    # gui
    p_gui = subparsers.add_parser(
        "gui",
        help="Launch the native Rust 3D desktop workbench (cratermaker-gui).",
    )
    p_gui.add_argument(
        "gui_args",
        nargs=argparse.REMAINDER,
        help="Optional arguments forwarded directly to cratermaker-gui.",
    )
    p_gui.set_defaults(func=_cmd_gui)

    # info
    p_info = subparsers.add_parser(
        "info",
        help="Show summary metadata and storage stats for a saved simulation.",
    )
    p_info.add_argument("simdir", nargs="?", type=Path, default=Path(), help="Simulation directory (default: .).")
    p_info.set_defaults(func=_cmd_info)

    return parser


def main(argv: list[str] | None = None) -> int:
    """
    Execute the ``cratermaker`` command-line interface.

    Parameters
    ----------
    argv : list[str] or None, optional
        Command-line arguments excluding the program name. When ``None``, ``sys.argv[1:]`` is used. No arguments at
        all is the same as ``["gui"]``: launch the desktop GUI.

    Returns
    -------
    int
        Process exit status code (``0`` on success, non-zero on error).
    """
    raw_argv = list(sys.argv[1:] if argv is None else argv)
    if not raw_argv:
        # A bare `cratermaker` launches the desktop GUI.
        raw_argv = ["gui"]
    parser = _build_arg_parser()
    if raw_argv[:1] == ["gui"] and raw_argv[1:] not in (["-h"], ["--help"]):
        args = parser.parse_args(["gui"])
        extra = raw_argv[1:]
        if extra[:1] == ["--"]:
            extra = extra[1:]
        args.gui_args = extra
    else:
        args = parser.parse_args(raw_argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
