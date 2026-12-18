"""Migrate legacy per-interval NetCDF surface files (`surface*.nc`) to the Rust Zarr v3 sharded store (`surface.zarr`)."""

from __future__ import annotations

import argparse
import re
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import xarray as xr

from cratermaker.bindings import counting_bindings, surface_bindings
from cratermaker.components.counting import Counting
from cratermaker.components.counting._storage import _TIME_VARIABLE_PREFIX
from cratermaker.components.surface import _STATIC_VAR_NAMES
from cratermaker.components.surface._grid import convert_legacy_grid_file
from cratermaker.utils.general_utils import default_netcdf_engine
from cratermaker.utils.progress import progress_bar

_INTERVAL_FILE_RE = re.compile(r"^surface(\d+)\.nc$")
_OBSERVED_FILE_RE = re.compile(r"^observed_craters(\d+)\.nc$")
_EMPLACED_FILE_RE = re.compile(r"^emplaced_craters(\d+)\.nc$")


def _resolve_surface_dir(path: str | Path) -> Path:
    """Resolve either a simulation directory (`sim_dir`), its `data/` directory, or a legacy `surface/` subdirectory."""
    p = Path(path).expanduser().resolve()
    if (p / "data").is_dir():
        return p / "data"
    if (p / "surface").is_dir():
        return p / "surface"
    return p


def _find_legacy_surface_files(surface_dir: Path) -> list[tuple[int, Path]]:
    """Return sorted `(interval_number, path)` pairs for legacy `surfaceXXXXXX.nc` files."""
    found: list[tuple[int, Path]] = []
    for entry in surface_dir.iterdir():
        if not entry.is_file():
            continue
        m = _INTERVAL_FILE_RE.match(entry.name)
        if m is not None:
            found.append((int(m.group(1)), entry))
    found.sort(key=lambda x: x[0])
    return found


def _read_legacy_nc(
    path: Path,
    fallback_interval: int,
) -> tuple[int, dict[str, tuple[list[str], np.ndarray, dict[str, Any]]], dict[str, tuple[list[str], np.ndarray, dict[str, Any]]], dict[str, float]]:
    """Read a single legacy `surfaceXXXXXX.nc` file into `(interval, dynamic_vars, static_vars, time_vars)`."""
    with xr.open_dataset(path, engine=default_netcdf_engine()) as ds:
        if "interval" in ds.coords and ds["interval"].size > 0:
            iv = int(np.asarray(ds["interval"].values).ravel()[0])
        else:
            iv = fallback_interval
        ds0 = ds.isel(interval=0) if "interval" in ds.dims else ds

        dynamic_vars: dict[str, tuple[list[str], np.ndarray, dict[str, Any]]] = {}
        static_vars: dict[str, tuple[list[str], np.ndarray, dict[str, Any]]] = {}
        time_vars: dict[str, float] = {}

        for name in ds.data_vars:
            da = ds[name]
            if da.dims == ("interval",):
                time_vars[name] = float(np.asarray(da.values).ravel()[0])
                continue
            da0 = ds0[name]
            arr = np.ascontiguousarray(da0.values)
            if "layer" in da0.dims and arr.dtype != np.uint64:
                arr = arr.astype(np.uint64)
            entry = (list(da0.dims), arr, dict(da.attrs))
            if name in _STATIC_VAR_NAMES:
                static_vars[name] = entry
            else:
                dynamic_vars[name] = entry

    return iv, dynamic_vars, static_vars, time_vars


def _dir_size_bytes(path: Path) -> int:
    return sum(p.stat().st_size for p in path.rglob("*") if p.is_file())


def migrate_surface_storage(
    path: str | Path,
    *,
    shard_size: int | None = 50,
    storage_precision: float | None = None,
    verify: bool | str = True,
    remove_legacy: bool = False,
    overwrite: bool = False,
    show_progress: bool = True,
) -> dict[str, Any]:
    """
    Migrate legacy per-interval NetCDF surface files (`surfaceXXXXXX.nc`) to the sharded Zarr v3 store (`surface.zarr`).

    Conversion streams one interval at a time (constant memory footprint) into a staging directory (`surface.zarr.migrating`),
    verifies integrity before atomically moving it into place as `surface.zarr`. A legacy UGRID grid file (`grid.nc`) is converted
    to the grid store (`grid.zarr`) if that store does not exist yet; `grid.nc` and `local_grid.nc` themselves are never touched.

    Parameters
    ----------
    path : str | Path
        Path to either a Cratermaker simulation directory (`simdir`) or its `surface/` subdirectory.
    shard_size : int | None, optional
        Maximum number of intervals per keyframe shard. Default is 50. Set to None for a single shard (subject to byte budget).
    storage_precision : float | None, optional
        Optional tolerance (in variable units, e.g. meters) for intermediate delta compression. Default is None (strictly
        bit-identical `float64` on every interval). When set, shard keyframes and the latest interval remain strictly bit-identical.
    verify : bool | str, optional
        Verify the migrated store against the legacy `.nc` files before finalizing.
        - True (default): verifies first, last, and up to 10 evenly spaced intervals (bit-exact when `storage_precision is None`).
        - "all": verifies every single interval.
        - False: skips verification.
    remove_legacy : bool, optional
        If True, deletes the legacy `surfaceXXXXXX.nc` files after successful migration (and verification, if enabled).
        Never removes `grid.nc` or `local_grid.nc`. Default is False.
    overwrite : bool, optional
        If True, replaces an existing `surface.zarr` store. Default is False (raises `FileExistsError`).
    show_progress : bool, optional
        If True, displays a terminal progress bar. Default is True.

    Returns
    -------
    dict[str, Any]
        Summary dictionary with keys: `surface_dir`, `zarr_store_path`, `n_intervals`, `n_shards`,
        `original_bytes`, `zarr_bytes`, `compression_ratio`, `elapsed_seconds`, `verified`, `removed_legacy_files`,
        `grid_converted`.
    """
    surface_dir = _resolve_surface_dir(path)
    if not surface_dir.is_dir():
        raise FileNotFoundError(f"Surface directory not found: {surface_dir}")

    grid_converted = (surface_dir / "grid.nc").exists() and not (surface_dir / "grid.zarr").exists()
    if grid_converted:
        convert_legacy_grid_file(surface_dir / "grid.nc", surface_dir / "grid.zarr")

    legacy_files = _find_legacy_surface_files(surface_dir)
    if not legacy_files:
        raise FileNotFoundError(f"No legacy surface*.nc interval files found in {surface_dir}")

    zarr_path = surface_dir / "surface.zarr"
    if zarr_path.exists():
        if not overwrite:
            raise FileExistsError(
                f"Target Zarr store already exists: {zarr_path}. Pass overwrite=True to replace it."
            )

    staging_path = surface_dir / "surface.zarr.migrating"
    if staging_path.exists():
        shutil.rmtree(staging_path)

    t_start = time.perf_counter()
    original_bytes = sum(f.stat().st_size for _, f in legacy_files)
    static_written = False

    try:
        store = surface_bindings.SurfaceStore(
            str(staging_path),
            shard_size=shard_size,
            storage_precision=storage_precision,
        )

        iterator = progress_bar(
            legacy_files,
            desc=f"Migrating {surface_dir.parent.name}",
            unit="interval",
            disable=not show_progress,
        )
        for fallback_iv, fpath in iterator:
            iv, dyn_vars, static_vars, time_vars = _read_legacy_nc(fpath, fallback_iv)
            if static_vars and not static_written:
                store.save_static(static_vars)
                static_written = True
            store.save_interval(int(iv), dyn_vars, time_vars)

        # Verification before finalizing
        verified = False
        if verify:
            if verify == "all":
                check_positions = list(range(len(legacy_files)))
            else:
                n_check = min(10, len(legacy_files))
                check_positions = sorted(set(np.linspace(0, len(legacy_files) - 1, n_check, dtype=int).tolist()))

            reopened = surface_bindings.SurfaceStore(
                str(staging_path),
                shard_size=shard_size,
                storage_precision=storage_precision,
            )
            saved_ivs = reopened.get_saved_interval_numbers()
            if len(saved_ivs) != len(legacy_files):
                raise RuntimeError(
                    f"Interval count mismatch after migration: expected {len(legacy_files)}, got {len(saved_ivs)}"
                )

            v_iter = progress_bar(
                check_positions,
                desc="Verifying",
                unit="interval",
                disable=not show_progress,
            )
            for pos in v_iter:
                fallback_iv, fpath = legacy_files[pos]
                iv, ref_dyn, ref_static, _ = _read_legacy_nc(fpath, fallback_iv)
                loaded = reopened.load_interval(int(iv), None, True)

                must_be_exact = storage_precision is None or pos in (0, len(legacy_files) - 1)
                for vname, (_dims, ref_arr, _attrs) in ref_dyn.items():
                    if vname not in loaded:
                        raise RuntimeError(f"Missing variable '{vname}' at interval {iv}")
                    got_arr = loaded[vname][1]
                    if must_be_exact or not np.issubdtype(ref_arr.dtype, np.floating):
                        if not np.array_equal(ref_arr.view(np.uint8), got_arr.view(np.uint8)):
                            raise RuntimeError(f"Bit-exact verification failed for '{vname}' at interval {iv}")
                    else:
                        max_err = float(np.max(np.abs(ref_arr - got_arr))) if ref_arr.size else 0.0
                        if max_err > storage_precision * 1.001:
                            raise RuntimeError(
                                f"Precision verification failed for '{vname}' at interval {iv}: max_err={max_err:.3e} > {storage_precision:.3e}"
                            )
                for vname, (_dims, ref_arr, _attrs) in ref_static.items():
                    if vname not in loaded or not np.array_equal(ref_arr, loaded[vname][1]):
                        raise RuntimeError(f"Static variable verification failed for '{vname}'")
            verified = True

        # Atomically move staging store into final destination
        if zarr_path.exists():
            shutil.rmtree(zarr_path)
        shutil.move(str(staging_path), str(zarr_path))
    except Exception:
        if staging_path.exists():
            shutil.rmtree(staging_path, ignore_errors=True)
        raise

    removed_count = 0
    if remove_legacy:
        for _, fpath in legacy_files:
            fpath.unlink(missing_ok=True)
            removed_count += 1

    elapsed = time.perf_counter() - t_start
    zarr_bytes = _dir_size_bytes(zarr_path)
    shards_dir = zarr_path / "shards"
    n_shards = len(list(shards_dir.glob("shard_*"))) if shards_dir.is_dir() else 0

    return {
        "surface_dir": surface_dir,
        "zarr_store_path": zarr_path,
        "n_intervals": len(legacy_files),
        "n_shards": n_shards,
        "original_bytes": original_bytes,
        "zarr_bytes": zarr_bytes,
        "compression_ratio": original_bytes / max(zarr_bytes, 1),
        "elapsed_seconds": elapsed,
        "verified": verified,
        "removed_legacy_files": removed_count,
        "grid_converted": grid_converted,
    }


def _resolve_counting_dir(path: str | Path) -> Path:
    """Resolve either a simulation directory (`sim_dir`), its `data/` directory, or a legacy `counting/` subdirectory."""
    p = Path(path).expanduser().resolve()
    if (p / "data").is_dir():
        return p / "data"
    if (p / "counting").is_dir():
        return p / "counting"
    return p


def _find_legacy_counting_files(counting_dir: Path) -> tuple[dict[int, Path], dict[int, Path]]:
    """Return `(observed_by_interval, emplaced_by_interval)` maps for legacy counting `.nc` files."""
    observed: dict[int, Path] = {}
    emplaced: dict[int, Path] = {}
    if not counting_dir.is_dir():
        return observed, emplaced
    for entry in counting_dir.iterdir():
        if not entry.is_file():
            continue
        m_obs = _OBSERVED_FILE_RE.match(entry.name)
        if m_obs is not None:
            observed[int(m_obs.group(1))] = entry
            continue
        m_emp = _EMPLACED_FILE_RE.match(entry.name)
        if m_emp is not None:
            emplaced[int(m_emp.group(1))] = entry
    return observed, emplaced


def _read_legacy_counting_nc(path: Path) -> tuple[tuple[np.ndarray, dict[str, Any]] | None, dict[str, float]]:
    with xr.open_dataset(path, engine=default_netcdf_engine()) as ds:
        ds.load()
        tvars: dict[str, float] = {}
        for name in ds.data_vars:
            if ds[name].dims == ("interval",):
                tvars[name.removeprefix(_TIME_VARIABLE_PREFIX)] = float(np.asarray(ds[name].values).ravel()[0])
        tbl = Counting._xarray_to_table(ds)
    return tbl, tvars


def migrate_counting_storage(
    path: str | Path,
    *,
    shard_size: int | None = 50,
    verify: bool | str = True,
    remove_legacy: bool = False,
    overwrite: bool = False,
    show_progress: bool = True,
) -> dict[str, Any]:
    """Migrate legacy per-interval NetCDF counting files (`observed_craters*.nc`, `emplaced_craters*.nc`) to the Rust Apache Parquet sharded store (`counting/craters.parquet/`)."""
    counting_dir = _resolve_counting_dir(path)
    if not counting_dir.is_dir():
        raise FileNotFoundError(f"Counting directory not found: {counting_dir}")

    obs_files, emp_files = _find_legacy_counting_files(counting_dir)
    all_intervals = sorted(set(obs_files.keys()) | set(emp_files.keys()))
    if not all_intervals:
        raise FileNotFoundError(f"No legacy counting *.nc files found in {counting_dir}")

    pq_path = counting_dir / "craters.parquet"
    if pq_path.exists() and not overwrite:
        raise FileExistsError(f"Target Parquet store already exists: {pq_path}. Pass overwrite=True to replace it.")

    staging_path = counting_dir / "craters.parquet.migrating"
    if staging_path.exists():
        shutil.rmtree(staging_path)

    t_start = time.perf_counter()
    all_legacy_paths = list(obs_files.values()) + list(emp_files.values())
    original_bytes = sum(f.stat().st_size for f in all_legacy_paths)

    try:
        store = counting_bindings.CountingStore(str(staging_path), shard_size=shard_size)
        iterator = progress_bar(
            all_intervals,
            desc=f"Migrating counting ({counting_dir.parent.name})",
            unit="interval",
            disable=not show_progress,
        )
        for iv in iterator:
            obs_tbl = None
            emp_tbl = None
            tvars: dict[str, float] = {}
            if iv in obs_files:
                obs_tbl, tv_o = _read_legacy_counting_nc(obs_files[iv])
                tvars.update(tv_o)
            if iv in emp_files:
                emp_tbl, tv_e = _read_legacy_counting_nc(emp_files[iv])
                tvars.update(tv_e)
            if obs_tbl is not None or emp_tbl is not None:
                store.save_interval(int(iv), observed=obs_tbl, emplaced=emp_tbl, time_variables=tvars, flush=False)
        store.flush()

        verified = False
        if verify:
            check_positions = (
                list(range(len(all_intervals)))
                if verify == "all"
                else sorted(set(np.linspace(0, len(all_intervals) - 1, min(10, len(all_intervals)), dtype=int).tolist()))
            )
            reopened = counting_bindings.CountingStore(str(staging_path), shard_size=shard_size)
            v_iter = progress_bar(
                check_positions,
                desc="Verifying counting",
                unit="interval",
                disable=not show_progress,
            )
            for pos in v_iter:
                iv = all_intervals[pos]
                if iv in obs_files:
                    ref_tbl, _ = _read_legacy_counting_nc(obs_files[iv])
                    got_ids, got_cols = reopened.load_observed(int(iv))
                    if ref_tbl is not None:
                        np.testing.assert_array_equal(ref_tbl[0], got_ids)
                        for k, _ref_v in ref_tbl[1].items():
                            if k not in got_cols:
                                raise RuntimeError(f"Missing observed column '{k}' at interval {iv}")
                if iv in emp_files:
                    ref_tbl, _ = _read_legacy_counting_nc(emp_files[iv])
                    got_ids, got_cols = reopened.load_emplaced(int(iv))
                    if ref_tbl is not None:
                        np.testing.assert_array_equal(ref_tbl[0], got_ids)
            verified = True

        if pq_path.exists():
            shutil.rmtree(pq_path)
        shutil.move(str(staging_path), str(pq_path))
    except Exception:
        if staging_path.exists():
            shutil.rmtree(staging_path, ignore_errors=True)
        raise

    removed_count = 0
    if remove_legacy:
        for fpath in all_legacy_paths:
            fpath.unlink(missing_ok=True)
            removed_count += 1

    elapsed = time.perf_counter() - t_start
    pq_bytes = _dir_size_bytes(pq_path)
    n_shards = len(list(pq_path.glob("*.parquet")))

    return {
        "counting_dir": counting_dir,
        "parquet_store_path": pq_path,
        "n_intervals": len(all_intervals),
        "n_parquet_files": n_shards,
        "original_bytes": original_bytes,
        "parquet_bytes": pq_bytes,
        "compression_ratio": original_bytes / max(pq_bytes, 1),
        "elapsed_seconds": elapsed,
        "verified": verified,
        "removed_legacy_files": removed_count,
    }


def _build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="cratermaker-migrate",
        description="Migrate legacy Cratermaker surface*.nc and counting *.nc files to Zarr v3 / Apache Parquet stores.",
    )
    parser.add_argument(
        "paths",
        nargs="+",
        type=Path,
        help="One or more simulation directories (simdir), surface/, or counting/ subdirectories to migrate.",
    )
    parser.add_argument(
        "--shard-size",
        type=int,
        default=50,
        help="Maximum intervals per keyframe shard (default: 50; use 0 for unlimited).",
    )
    parser.add_argument(
        "--precision",
        type=float,
        default=None,
        help="Optional tolerance (e.g. 1e-4) for intermediate surface deltas. Keyframes and latest always stay bit-exact float64.",
    )
    parser.add_argument(
        "--verify",
        choices=["sample", "all", "none"],
        default="sample",
        help="Verification level before finalizing (default: sample).",
    )
    parser.add_argument(
        "--remove-legacy",
        action="store_true",
        help="Delete legacy *.nc interval files after successful migration and verification (grid.nc is never deleted).",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite existing surface.zarr / craters.parquet stores if present.",
    )
    parser.add_argument(
        "--surface-only",
        action="store_true",
        help="Only migrate surface data (skip counting).",
    )
    parser.add_argument(
        "--counting-only",
        action="store_true",
        help="Only migrate counting data (skip surface).",
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Disable progress bars.",
    )
    return parser


def run_migration_cli(args: argparse.Namespace) -> int:
    """Execute surface and/or counting storage migration from parsed CLI arguments."""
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


def main(argv: list[str] | None = None) -> int:
    parser = _build_arg_parser()
    args = parser.parse_args(argv)
    return run_migration_cli(args)


if __name__ == "__main__":
    raise SystemExit(main())
