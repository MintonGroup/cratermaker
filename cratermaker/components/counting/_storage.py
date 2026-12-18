"""Parquet catalog persistence and xarray conversion mixin for Counting."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Literal

import numpy as np
import xarray as xr
from numpy.typing import NDArray

from cratermaker.bindings import counting_bindings
from cratermaker.components.crater import _TALLY_LONG_NAME, Crater

_OBS_DIAMETER_COLS = [
    "radius",
    "diameter",
    "semimajor_axis",
    "measured_radius",
    "measured_diameter",
    "measured_semimajor_axis",
]
_EMP_DIAMETER_COLS = ["radius", "diameter", "semimajor_axis", "longitude", "latitude"]
_TIME_VARIABLE_PREFIX = "interval_"
"""Prefix of the time variables of an interval (``interval_time``, ``interval_elapsed_time``, ...) in crater datasets and data
frames, which keeps them apart from the crater columns of the same name (such as the ``time`` of each crater)."""


class _CraterTable:
    """
    Saved craters held as the columns they were read in, made into Crater objects only when they are needed.

    It stands in for the native emplaced batch in ``Counting._pending_emplaced_batch`` after a load, with the same methods.
    """

    def __init__(self, ids: np.ndarray, columns: dict[str, Any]) -> None:
        self._ids = np.ascontiguousarray(ids, dtype=np.uint64)
        self._columns = columns

    def __len__(self) -> int:
        return len(self._ids)

    def __bool__(self) -> bool:
        return len(self._ids) > 0

    def ids(self) -> np.ndarray:
        return self._ids

    def table(self) -> tuple[np.ndarray, dict[str, Any]]:
        return self._ids, self._columns

    def diameters_lons_lats(self) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        cols = self._columns
        d = _CountingStorageMixin._extract_diameters_from_columns(cols, use_measured_properties=False)
        return d, np.asarray(cols["longitude"], dtype=np.float64), np.asarray(cols["latitude"], dtype=np.float64)

    def materialize(self, morphology: Any, reuse_observed: dict | None = None) -> list[Crater]:
        crater_cls = morphology.Crater if morphology is not None else Crater
        craters = crater_cls.from_columns(self._ids, self._columns)
        if reuse_observed:
            craters = [reuse_observed.get(c.id, c) for c in craters]
        return craters


class _CountingStorageMixin:
    """Catalog storage, xarray conversion, and diameter extraction methods for :class:`Counting`."""

    @property
    def parquet_store_path(self) -> Path:
        """Path to the sharded Apache Parquet counting store."""
        return self.output_dir / f"{self._output_file_prefix}.parquet"

    def _has_parquet_store(self) -> bool:
        return (self.parquet_store_path / "cratermaker_counting_index.json").exists()

    def _get_counting_store(self, create: bool = True):
        store = self._counting_store
        if store is not None and self._has_parquet_store():
            return store
        if not create and not self._has_parquet_store():
            return None
        self.output_dir.mkdir(parents=True, exist_ok=True)
        store = counting_bindings.CountingStore(
            str(self.parquet_store_path),
            shard_size=self._shard_size,
        )
        object.__setattr__(self, "_counting_store", store)
        return store

    def saved_output_files(self, **kwargs: Any) -> list[Path]:
        output_files = super().saved_output_files(**kwargs)
        if self.parquet_store_path.exists() and self.parquet_store_path not in output_files:
            output_files.append(self.parquet_store_path)
        return output_files

    def get_saved_interval_numbers(self) -> tuple[list[int] | None, list[int] | None]:
        if self._has_parquet_store():
            store = self._get_counting_store(create=False)
            obs_ivs, emp_ivs = store.get_saved_interval_numbers()
            return (obs_ivs if obs_ivs else None, emp_ivs if emp_ivs else None)
        return super().get_saved_interval_numbers()

    def get_time_variables(self, interval: int | None = None, **kwargs: Any):
        if self._has_parquet_store():
            store = self._get_counting_store(create=False)
            tv_map = store.get_time_variables(interval=interval)
            if not tv_map:
                empty = xr.DataArray()
                return (empty, empty)
            intervals = sorted(tv_map.keys())
            all_keys = sorted({k for d in tv_map.values() for k in d})
            coord_dict = {
                k: ("interval", np.asarray([tv_map[iv].get(k, np.nan) for iv in intervals], dtype=np.float64))
                for k in all_keys
            }
            tda = xr.DataArray(
                data=np.asarray(intervals, dtype=np.int64),
                dims=["interval"],
                name="interval",
                coords=coord_dict,
            )
            return (tda, tda)
        return super().get_time_variables(interval=interval, **kwargs)

    @staticmethod
    def _xarray_to_table(ds: xr.Dataset) -> tuple[np.ndarray, dict[str, Any]] | None:
        if ds is None or len(ds.data_vars) == 0 or "id" not in ds.coords or ds.coords["id"].size == 0:
            return None
        ds0 = ds.isel(interval=0) if "interval" in ds.dims else ds
        ids = np.ascontiguousarray(ds0.coords["id"].values, dtype=np.uint64)
        cols: dict[str, Any] = {}
        for name in ds0.data_vars:
            da = ds0[name]
            if "id" not in da.dims:
                continue
            arr = np.asarray(da.values)
            if arr.dtype.kind in ("U", "S", "O"):
                cols[name] = arr.tolist()
            else:
                cols[name] = np.ascontiguousarray(arr)
        return ids, cols

    @staticmethod
    def _table_to_xarray(
        ids: np.ndarray,
        cols: dict[str, Any],
        interval: int,
        time_vars: dict[str, float] | None = None,
    ) -> xr.Dataset:
        if len(ids) == 0:
            return xr.Dataset()
        data_vars: dict[str, Any] = {}
        for name, vals in cols.items():
            arr = np.asarray(vals, dtype=object) if isinstance(vals, list) else np.asarray(vals)
            data_vars[name] = (("interval", "id"), arr[np.newaxis, :])
        if time_vars:
            for tk, tv in time_vars.items():
                data_vars[_TIME_VARIABLE_PREFIX + tk] = (("interval",), np.array([tv], dtype=np.float64))
        return xr.Dataset(
            data_vars=data_vars,
            coords={
                "id": (("id",), np.asarray(ids, dtype=np.uint64), {"long_name": _TALLY_LONG_NAME}),
                "interval": (("interval",), np.array([int(interval)], dtype=np.int64)),
            },
        )

    def read_saved_output(self, interval: int | None = None, **kwargs: Any) -> tuple[xr.Dataset | dict | None, xr.Dataset | dict | None]:
        if not self._has_parquet_store():
            return super().read_saved_output(interval=interval, **kwargs)

        store = self._get_counting_store(create=False)
        obs_ivs, emp_ivs = store.get_saved_interval_numbers()
        tv_all = store.get_time_variables(interval=None)

        def _load_kind(ivs: list[int], loader) -> xr.Dataset | dict[int, xr.Dataset] | None:
            if not ivs:
                return None
            if interval is not None:
                if interval < 0:
                    target = ivs[interval]
                elif interval in ivs:
                    target = interval
                else:
                    return xr.Dataset()
                ids, cols = loader(int(target))
                return self._table_to_xarray(ids, cols, int(target), tv_all.get(int(target)))

            # interval is None -> load all saved intervals
            if len(ivs) == 1:
                iv = int(ivs[0])
                ids, cols = loader(iv)
                return self._table_to_xarray(ids, cols, iv, tv_all.get(iv))
            out_dict: dict[int, xr.Dataset] = {}
            for iv in ivs:
                ids, cols = loader(int(iv))
                out_dict[int(iv)] = self._table_to_xarray(ids, cols, int(iv), tv_all.get(int(iv)))
            return out_dict

        return (
            _load_kind(obs_ivs, store.load_observed),
            _load_kind(emp_ivs, store.load_emplaced),
        )

    def load(self, interval: int, **kwargs: Any) -> None:
        """
        Loads old crater counts from file.

        Parameters
        ----------
        interval : int
            The interval number to load data from
        """
        self._tagged_faces = {}
        self._has_superdomain_tags = True
        self._observed.clear()
        self._emplaced = []
        object.__setattr__(self, "_pending_emplaced_batch", None)
        if not self._has_parquet_store():
            observed, emplaced = self.read_saved_output(interval=interval)
            if observed:
                obs_iv = observed.interval.values[-1]
                for crater in self.Crater.from_xarray(observed, interval=obs_iv):
                    self._observed[crater.id] = crater
            if emplaced:
                emp_iv = emplaced.interval.values[-1]
                self._emplaced = self.Crater.from_xarray(emplaced, interval=emp_iv)
            return

        store = self._get_counting_store(create=False)
        obs_ivs, emp_ivs = store.get_saved_interval_numbers()
        obs_iv = self._resolve_saved_interval(obs_ivs, interval)
        if obs_iv is not None:
            ids, cols = store.load_observed(obs_iv)
            for crater in self.Crater.from_columns(ids, cols):
                self._observed[crater.id] = crater
        # The emplaced craters are only made into Crater objects when Counting.emplaced is first used
        emp_iv = self._resolve_saved_interval(emp_ivs, interval)
        if emp_iv is not None:
            ids, cols = store.load_emplaced(emp_iv)
            if len(ids) > 0:
                object.__setattr__(self, "_pending_emplaced_batch", _CraterTable(ids, cols))
        return

    @staticmethod
    def _resolve_saved_interval(saved: list[int], interval: int | None) -> int | None:
        """The saved interval that `interval` names (an index when negative, the last when None), or None if not saved."""
        if not saved:
            return None
        if interval is None:
            return int(saved[-1])
        if interval < 0:
            return int(saved[interval]) if -len(saved) <= interval else None
        return int(interval) if interval in saved else None

    def _read_saved_craters(self, crater_type: Literal["observed", "emplaced"], interval: int | None) -> list[Crater]:
        """
        Read the saved craters of one type and interval as Crater objects.

        Parameters
        ----------
        crater_type : {"observed", "emplaced"}
            Which craters to read.
        interval : int or None
            The interval (an index when negative, the last saved when None).

        Returns
        -------
        list[Crater]
            The craters, empty if none were saved for the interval.
        """
        if not self._has_parquet_store():
            observed, emplaced = self.read_saved_output(interval=-1 if interval is None else interval)
            ds = observed if crater_type == "observed" else emplaced
            return self.Crater.from_xarray(ds) if ds else []
        store = self._get_counting_store(create=False)
        obs_ivs, emp_ivs = store.get_saved_interval_numbers()
        iv = self._resolve_saved_interval(obs_ivs if crater_type == "observed" else emp_ivs, interval)
        if iv is None:
            return []
        loader = store.load_observed if crater_type == "observed" else store.load_emplaced
        ids, cols = loader(iv)
        return self.Crater.from_columns(ids, cols)

    @staticmethod
    def to_xarray(craters: dict[int, Crater] | list[Crater]) -> xr.Dataset:
        """
        Convert a list or dictionary of Crater objects to an xarray Dataset.

        Parameters
        ----------
        craters : dict[int, Crater] | list[Crater]
            A dictionary or list of Crater objects to convert.

        Returns
        -------
        xr.Dataset
            An xarray Dataset containing the crater data.
        """
        if len(craters) == 0:
            return xr.Dataset()

        items = list(craters.values()) if isinstance(craters, dict) else list(craters)
        items.sort(key=lambda c: c.id)
        n = len(items)

        tuple_map = {
            "location": ("longitude", "latitude"),
            "measured_location": ("measured_longitude", "measured_latitude"),
            "production_ND": ("production_D", "production_N", "production_N_stdev"),
            "production_time": ("production_time", "production_time_stdev"),
        }

        ids = np.empty(n, dtype=np.uint64)
        cols: dict[str, list[Any]] = {}
        counts: dict[str, int] = {}

        def _put(key: str, row_idx: int, val: Any) -> None:
            if val is None or val == "":
                return
            col = cols.get(key)
            if col is None:
                col = [np.nan] * n
                cols[key] = col
                counts[key] = 0
            col[row_idx] = val
            counts[key] += 1

        for i, c in enumerate(items):
            d = c.as_dict(skip_complex_data=True)
            ids[i] = d.pop("id")
            for k, v in d.items():
                if k in tuple_map:
                    if v is not None:
                        for sub_k, sub_v in zip(tuple_map[k], v, strict=False):
                            _put(sub_k, i, sub_v)
                else:
                    _put(k, i, v)

        data_vars: dict[str, tuple[tuple[str], np.ndarray]] = {}
        for k, col in cols.items():
            if counts[k] == n:
                arr = np.asarray(col)
            else:
                try:
                    arr = np.asarray(col, dtype=np.float64)
                except (TypeError, ValueError):
                    arr = np.asarray(col, dtype=object)
            data_vars[k] = (("id",), arr)

        return xr.Dataset(
            data_vars=data_vars,
            coords={"id": (("id",), ids, {"long_name": _TALLY_LONG_NAME})},
        )

    def to_dataframe(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        interval: int | None = None,
        columns: list[str] | None = None,
        backend: Literal["pandas", "polars", "pyarrow"] = "pandas",
    ) -> Any:
        """
        Read the saved craters into a data frame, one row per crater and interval.

        The rows are read straight from the Parquet store, without making Crater objects. Each row has the ``id`` of the
        crater, the ``interval`` it was saved in, the crater columns, and the time variables of the interval prefixed with
        ``interval_`` (``interval_time``, ``interval_elapsed_time``, ...) so that they are not confused with the ``time`` of
        each crater. Observed craters are the craters on the surface at the end of each interval; emplaced craters are those
        made during it, so the emplaced craters of all intervals together are the whole catalog of the simulation. Missing
        values are null.

        Parameters
        ----------
        crater_type : {"observed", "emplaced"}, default="observed"
            Which craters to read.
        interval : int, optional
            The interval to read: its number, or an index into the saved intervals when negative. If None, all saved
            intervals are read, one after another.
        columns : list[str], optional
            The crater columns to read. If None, all are read. The ``id``, ``interval`` and time variable columns are always
            included.
        backend : {"pandas", "polars", "pyarrow"}, default="pandas"
            The type of data frame to return: a `pandas.DataFrame`, a `polars.DataFrame` (polars must be installed) or a
            `pyarrow.Table`.

        Returns
        -------
        pandas.DataFrame, polars.DataFrame or pyarrow.Table
            The craters. It has no rows if none were saved for the interval.

        Examples
        --------
        .. code-block:: python

            sim = cratermaker.Simulation.load("my_simulation")
            catalog = sim.counting.to_dataframe("emplaced")
            surface_now = sim.counting.to_dataframe("observed", interval=-1, backend="polars")
        """
        import pyarrow as pa

        if crater_type not in ("observed", "emplaced"):
            raise ValueError("crater_type must be 'observed' or 'emplaced'.")
        if backend not in ("pandas", "polars", "pyarrow"):
            raise ValueError("backend must be 'pandas', 'polars' or 'pyarrow'.")
        if not self._has_parquet_store():
            raise FileNotFoundError(f"No saved craters were found in {self.parquet_store_path}.")

        store = self._get_counting_store(create=False)
        obs_ivs, emp_ivs = store.get_saved_interval_numbers()
        saved = obs_ivs if crater_type == "observed" else emp_ivs
        if interval is None:
            intervals = [int(iv) for iv in saved]
        else:
            iv = self._resolve_saved_interval(saved, interval)
            intervals = [] if iv is None else [iv]
        loader = store.load_observed if crater_type == "observed" else store.load_emplaced
        time_vars = store.get_time_variables(interval=None)

        tables = []
        for iv in intervals:
            ids, cols = loader(iv, columns=columns)
            n = len(ids)
            data = {"id": pa.array(ids, type=pa.uint64()), "interval": pa.array(np.full(n, iv, dtype=np.int64))}
            for name, val in sorted(time_vars.get(iv, {}).items()):
                data[_TIME_VARIABLE_PREFIX + name] = pa.array(np.full(n, val, dtype=np.float64))
            for name, vals in cols.items():
                data[name] = pa.array(vals, from_pandas=True)
            tables.append(pa.table(data))
        if tables:
            table = pa.concat_tables(tables, promote_options="default")
        else:
            table = pa.table({"id": pa.array([], type=pa.uint64()), "interval": pa.array([], type=pa.int64())})

        if backend == "pyarrow":
            return table
        if backend == "polars":
            try:
                import polars as pl
            except ImportError as e:
                raise ImportError("backend='polars' needs polars, which can be installed with 'pip install polars'.") from e
            return pl.from_arrow(table)
        return table.to_pandas()

    def save(
        self,
        crater_type: Literal["observed", "emplaced", "both"] = "both",
        interval: int = 0,
        time_variables: dict | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Dump the crater lists to a file and reset the emplaced crater list.

        Parameters
        ----------
        crater_type : str, optional
            The type of craters to export. Options are "observed", "emplaced", and "both". Default is "observed".
        interval : int, default=0
            The interval number for the output file naming.
        time_variables: dict | None, optional
            A dictionary of time variables to include in the output file.
        **kwargs : Any
            |kwargs|
        """
        if crater_type not in ["observed", "emplaced", "both"]:
            raise ValueError(f"Invalid crater_type: {crater_type}. Must be one of 'observed', 'emplaced', or 'both'.")
        if time_variables is not None and not isinstance(time_variables, dict):
            raise TypeError("time_variables must be a dictionary")

        self.remove_complex_data()

        obs_src = self.observed if (crater_type in ("observed", "both") and self.observed) else None
        if isinstance(self._pending_emplaced_batch, _CraterTable):
            self._materialize_pending_emplaced()
        pending_emp = self._pending_emplaced_batch
        if crater_type in ("emplaced", "both"):
            if pending_emp is not None and not self._emplaced:
                emp_src = pending_emp if len(pending_emp) > 0 else None
            else:
                emp_src = self.emplaced if self.emplaced else None
        else:
            emp_src = None

        if obs_src is not None or emp_src is not None:
            store = self._get_counting_store(create=True)
            tv_clean = {k: float(v) for k, v in (time_variables or {}).items() if v is not None}
            saved_direct = (
                store.save_craters_interval(
                    int(interval),
                    observed=obs_src,
                    emplaced=emp_src,
                    time_variables=tv_clean,
                )
                if hasattr(store, "save_craters_interval")
                else False
            )
            if not saved_direct:
                if emp_src is pending_emp and pending_emp is not None:
                    emp_src = self.emplaced if self.emplaced else None
                obs_tbl = self._xarray_to_table(self.to_xarray(obs_src)) if obs_src is not None else None
                emp_tbl = self._xarray_to_table(self.to_xarray(emp_src)) if emp_src is not None else None
                if obs_tbl is not None or emp_tbl is not None:
                    store.save_interval(
                        int(interval),
                        observed=obs_tbl,
                        emplaced=emp_tbl,
                        time_variables=tv_clean,
                    )

        save_args = {"interval": interval, **kwargs}
        super().save(**save_args)
        return

    @staticmethod
    def _extract_diameters_from_columns(
        cols: dict[str, Any],
        use_measured_properties: bool = True,
        *,
        filter_bounds: bool = False,
        d_min: float | None = None,
        d_max: float | None = None,
    ) -> NDArray[np.float64]:
        """Extract crater diameters in meters from a columnar Parquet dict or xarray Dataset via Rust."""
        if not cols:
            return np.empty(0, dtype=np.float64)
        keys = set(cols.keys()) if isinstance(cols, dict) else set(cols.data_vars)

        def _opt(name: str) -> NDArray[np.float64] | None:
            if name not in keys:
                return None
            v = cols[name]
            return np.ascontiguousarray(
                np.asarray(v.values if hasattr(v, "values") else v, dtype=np.float64).ravel()
            )

        return counting_bindings.resolve_diameters_from_columns(
            radius=_opt("radius"),
            diameter=_opt("diameter"),
            semimajor_axis=_opt("semimajor_axis"),
            measured_radius=_opt("measured_radius"),
            measured_diameter=_opt("measured_diameter"),
            measured_semimajor_axis=_opt("measured_semimajor_axis"),
            use_measured_properties=bool(use_measured_properties),
            filter_bounds=bool(filter_bounds),
            d_min=None if d_min is None else float(d_min),
            d_max=None if d_max is None else float(d_max),
        )

    def get_diameters(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        interval: int | None = None,
        use_measured_properties: bool = True,
        cumulative_emplaced: bool = True,
        d_min: float | None = None,
        d_max: float | None = None,
    ) -> NDArray[np.float64]:
        """
        Return crater diameters in meters for the requested dataset and interval using fast columnar reads.

        Parameters
        ----------
        crater_type : {"observed", "emplaced"}, default="observed"
            Which crater population to extract.
        interval : int, optional
            Saved interval number. If None, uses the current in-memory state (or latest saved interval).
        use_measured_properties : bool, default=True
            Use measured diameters for observed craters when available.
        cumulative_emplaced : bool, default=True
            When ``crater_type="emplaced"``, accumulate emplaced craters across all saved intervals
            up to ``interval`` (since per-interval emplaced lists are cleared between intervals).
        d_min, d_max : float, optional
            Optional lower and upper diameter filter bounds in meters.

        Returns
        -------
        ndarray of float64
            Crater diameters in meters.
        """
        if crater_type not in ("observed", "emplaced"):
            raise ValueError("crater_type must be 'observed' or 'emplaced'.")

        d_min_f = None if d_min is None else float(d_min)
        d_max_f = None if d_max is None else float(d_max)

        def _apply_bounds(arr: NDArray[np.float64]) -> NDArray[np.float64]:
            return counting_bindings.clean_diameters(
                np.ascontiguousarray(arr, dtype=np.float64),
                d_min=d_min_f,
                d_max=d_max_f,
            )

        if crater_type == "observed":
            if interval is None and self.observed:
                if use_measured_properties:
                    d = np.fromiter(
                        (c.measured_diameter if c.measured_diameter is not None else c.diameter for c in self.observed.values()),
                        dtype=np.float64,
                        count=len(self.observed),
                    )
                else:
                    d = np.fromiter((c.diameter for c in self.observed.values()), dtype=np.float64, count=len(self.observed))
                return _apply_bounds(d)

            if self._has_parquet_store():
                store = self._get_counting_store(create=False)
                obs_ivs, _ = store.get_saved_interval_numbers()
                if not obs_ivs:
                    return np.empty(0, dtype=np.float64)
                target = obs_ivs[-1] if interval is None else (obs_ivs[interval] if interval < 0 else interval)
                if target not in obs_ivs:
                    return np.empty(0, dtype=np.float64)
                _, cols = store.load_observed(int(target), columns=_OBS_DIAMETER_COLS)
                return self._extract_diameters_from_columns(
                    cols,
                    use_measured_properties=use_measured_properties,
                    filter_bounds=True,
                    d_min=d_min_f,
                    d_max=d_max_f,
                )

            obs_ds, _ = self.read_saved_output(interval=interval if interval is not None else -1)
            if isinstance(obs_ds, xr.Dataset) and len(obs_ds.data_vars) > 0:
                ds0 = obs_ds.isel(interval=-1) if "interval" in obs_ds.dims else obs_ds
                return self._extract_diameters_from_columns(
                    ds0,
                    use_measured_properties=use_measured_properties,
                    filter_bounds=True,
                    d_min=d_min_f,
                    d_max=d_max_f,
                )
            return np.empty(0, dtype=np.float64)

        # crater_type == "emplaced"
        def _craters_to_chunk(craters_seq) -> NDArray[np.float64] | None:
            n_seq = len(craters_seq)
            if n_seq == 0:
                return None
            ed = np.fromiter((c.diameter for c in craters_seq), dtype=np.float64, count=n_seq)
            lons = np.fromiter((c.location[0] for c in craters_seq), dtype=np.float64, count=n_seq)
            lats = np.fromiter((c.location[1] for c in craters_seq), dtype=np.float64, count=n_seq)
            filtered = _apply_bounds(self._filter_to_counting_region(ed, lons, lats))
            return filtered if filtered.size > 0 else None

        def _pending_batch_to_chunk(batch, exclude_ids: set[int] | None = None) -> tuple[bool, NDArray[np.float64] | None]:
            if len(batch) == 0:
                return False, None
            ed, lons, lats = batch.diameters_lons_lats()
            if exclude_ids:
                bids = batch.ids()
                excl = np.fromiter(exclude_ids, dtype=np.uint64, count=len(exclude_ids))
                keep = np.isin(bids, excl, invert=True)
                if not np.any(keep):
                    return False, None
                ed = ed[keep]
                lons = lons[keep]
                lats = lats[keep]
            filtered = _apply_bounds(self._filter_to_counting_region(ed, lons, lats))
            return True, (filtered if filtered.size > 0 else None)

        pending_emp = self._pending_emplaced_batch if not self._emplaced else None
        has_in_mem_emp = bool(self._emplaced) or (pending_emp is not None and len(pending_emp) > 0)

        chunks: list[NDArray[np.float64]] = []
        if self._has_parquet_store():
            store = self._get_counting_store(create=False)
            _, emp_ivs = store.get_saved_interval_numbers()
            loaded_ids: set[int] = set()
            if emp_ivs:
                if interval is None:
                    target_ivs = emp_ivs if cumulative_emplaced else [emp_ivs[-1]]
                else:
                    target = emp_ivs[interval] if interval < 0 else interval
                    target_ivs = [iv for iv in emp_ivs if iv <= target] if cumulative_emplaced else ([target] if target in emp_ivs else [])
                for iv in target_ivs:
                    ids, cols = store.load_emplaced(int(iv), columns=_EMP_DIAMETER_COLS)
                    if interval is None:
                        loaded_ids.update(int(x) for x in ids)
                    if not cols:
                        continue
                    ed = self._extract_diameters_from_columns(cols, use_measured_properties=False)
                    lons = np.asarray(cols["longitude"], dtype=np.float64) if "longitude" in cols else None
                    lats = np.asarray(cols["latitude"], dtype=np.float64) if "latitude" in cols else None
                    filtered = _apply_bounds(self._filter_to_counting_region(ed, lons, lats))
                    if filtered.size > 0:
                        chunks.append(filtered)
                if interval is None and not cumulative_emplaced and len(emp_ivs) > 1 and has_in_mem_emp:
                    # Also exclude IDs from earlier saved shards when checking for unsaved craters
                    for iv in emp_ivs[:-1]:
                        prev_ids, _ = store.load_emplaced(int(iv), columns=[])
                        loaded_ids.update(int(x) for x in prev_ids)
            if interval is None and has_in_mem_emp:
                if pending_emp is not None:
                    had_unsaved, chunk = _pending_batch_to_chunk(pending_emp, loaded_ids)
                    if had_unsaved:
                        if not cumulative_emplaced:
                            chunks.clear()
                        if chunk is not None:
                            chunks.append(chunk)
                else:
                    unsaved = [c for c in self.emplaced if int(c.id) not in loaded_ids]
                    if unsaved:
                        if not cumulative_emplaced:
                            chunks.clear()
                        chunk = _craters_to_chunk(unsaved)
                        if chunk is not None:
                            chunks.append(chunk)
        elif has_in_mem_emp:
            if pending_emp is not None:
                _, chunk = _pending_batch_to_chunk(pending_emp, None)
            else:
                chunk = _craters_to_chunk(self.emplaced)
            if chunk is not None:
                chunks.append(chunk)

        if not chunks:
            return np.empty(0, dtype=np.float64)
        return np.concatenate(chunks) if len(chunks) > 1 else chunks[0]
