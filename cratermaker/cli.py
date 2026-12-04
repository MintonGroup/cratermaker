"""Unified command-line interface for Cratermaker (`cratermaker <command> ...`)."""

from __future__ import annotations

import argparse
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


def _cmd_migrate(args: argparse.Namespace) -> int:
    from cratermaker.utils.migrate_storage import migrate_counting_storage, migrate_surface_storage

    shard_size = None if args.shard_size <= 0 else args.shard_size
    verify_opt: bool | str = {"sample": True, "all": "all", "none": False}[args.verify]

    exit_code = 0
    for p in args.paths:
        if not args.counting_only:
            try:
                res = migrate_surface_storage(
                    p,
                    shard_size=shard_size,
                    storage_precision=args.precision,
                    verify=verify_opt,
                    remove_legacy=args.remove_legacy,
                    overwrite=args.overwrite,
                    show_progress=not args.quiet,
                )
                print(
                    f"[OK surface] {res['zarr_store_path']} | {res['n_intervals']} intervals -> {res['n_shards']} shards | "
                    f"{res['original_bytes'] / 1e6:.2f} MB -> {res['zarr_bytes'] / 1e6:.2f} MB "
                    f"({res['compression_ratio']:.2f}x) | {res['elapsed_seconds']:.1f}s | "
                    f"verified={res['verified']} | removed_legacy={res['removed_legacy_files']}"
                )
            except FileNotFoundError:
                if args.surface_only:
                    print(f"[ERROR surface] {p}: No legacy surface*.nc files found", file=sys.stderr)
                    exit_code = 1
            except Exception as exc:
                print(f"[ERROR surface] {p}: {exc}", file=sys.stderr)
                exit_code = 1

        if not args.surface_only:
            try:
                res = migrate_counting_storage(
                    p,
                    shard_size=shard_size,
                    verify=verify_opt,
                    remove_legacy=args.remove_legacy,
                    overwrite=args.overwrite,
                    show_progress=not args.quiet,
                )
                print(
                    f"[OK counting] {res['parquet_store_path']} | {res['n_intervals']} intervals -> {res['n_parquet_files']} parquet files | "
                    f"{res['original_bytes'] / 1e6:.2f} MB -> {res['parquet_bytes'] / 1e6:.2f} MB "
                    f"({res['compression_ratio']:.2f}x) | {res['elapsed_seconds']:.1f}s | "
                    f"verified={res['verified']} | removed_legacy={res['removed_legacy_files']}"
                )
            except FileNotFoundError:
                if args.counting_only:
                    print(f"[ERROR counting] {p}: No legacy counting *.nc files found", file=sys.stderr)
                    exit_code = 1
            except Exception as exc:
                print(f"[ERROR counting] {p}: {exc}", file=sys.stderr)
                exit_code = 1
    return exit_code


def _dir_size_mb(path: Path) -> float:
    if not path.exists():
        return 0.0
    if path.is_file():
        return path.stat().st_size / 1e6
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file()) / 1e6


def _cmd_info(args: argparse.Namespace) -> int:
    import json

    import yaml

    simdir = args.simdir.expanduser().resolve()
    if not simdir.is_dir():
        print(f"[ERROR] Simulation directory not found: {simdir}", file=sys.stderr)
        return 1

    print(f"Simulation: {simdir}")
    cfg_file = simdir / "cratermaker.yaml"
    if cfg_file.exists():
        with cfg_file.open() as f:
            cfg = yaml.safe_load(f) or {}
        print(f"  Target     : {cfg.get('target', 'unknown')}")
        print(f"  Surface    : {cfg.get('surface', 'unknown')} ({cfg.get('surface_config', {})})")
        print(f"  Morphology : {cfg.get('morphology', 'unknown')}")
        print(f"  Interval   : {cfg.get('interval', 'unknown')} (elapsed={cfg.get('elapsed_time')} My, time={cfg.get('time')} My BP)")

    sdir = simdir / "surface"
    if sdir.is_dir():
        zarr_idx = sdir / "surface.zarr" / "cratermaker_index.json"
        if zarr_idx.exists():
            m = json.loads(zarr_idx.read_text())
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

    cdir = simdir / "counting"
    if cdir.is_dir():
        pq_idx = cdir / "craters.parquet" / "cratermaker_counting_index.json"
        if pq_idx.exists():
            m = json.loads(pq_idx.read_text())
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
    )
    parser.add_argument("--version", action="version", version=f"cratermaker {get_version()}")
    subparsers = parser.add_subparsers(dest="command", required=True, metavar="<command>")

    # show3d
    p_show3d = subparsers.add_parser(
        "show3d",
        help="Open an interactive 3D PyVista viewer for a saved simulation.",
    )
    p_show3d.add_argument("simdir", nargs="?", type=Path, default=Path("."), help="Simulation directory (default: .).")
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
        help="Generate a 2D map or hillshade plot of a saved simulation.",
    )
    p_plot.add_argument("simdir", nargs="?", type=Path, default=Path("."), help="Simulation directory (default: .).")
    p_plot.add_argument("-i", "--interval", type=int, default=None, help="Interval to plot (default: latest).")
    p_plot.add_argument("--style", dest="plot_style", choices=["hillshade", "map"], default="hillshade", help="Plot style (default: hillshade).")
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

    # info
    p_info = subparsers.add_parser(
        "info",
        help="Show summary metadata and storage stats for a saved simulation.",
    )
    p_info.add_argument("simdir", nargs="?", type=Path, default=Path("."), help="Simulation directory (default: .).")
    p_info.set_defaults(func=_cmd_info)

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
