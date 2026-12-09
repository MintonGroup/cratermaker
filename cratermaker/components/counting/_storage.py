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
                data_vars[tk] = (("interval",), np.array([tv], dtype=np.float64))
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
        observed, emplaced = self.read_saved_output(interval=interval)
        if observed:
            obs_iv = observed.interval.values[-1]
            obs_list = self.Crater.from_xarray(observed, interval=obs_iv)
            for crater in obs_list:
                self._observed[crater.id] = crater
        if emplaced:
            emp_iv = emplaced.interval.values[-1]
            self._emplaced = self.Crater.from_xarray(emplaced, interval=emp_iv)
        return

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
