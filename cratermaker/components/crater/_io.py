"""File, CSV, SCC, and xarray Dataset import mixin and helpers for Crater."""

from __future__ import annotations

import math
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import xarray as xr

from cratermaker.utils.progress import progress_bar

if TYPE_CHECKING:
    from cratermaker.components.crater import Crater


def _drop_legacy_rings(crater_data: dict) -> dict | None:
    """
    Remove the nested rings of files written by versions that modeled the rings of multiring basins as separate ring craters.

    Those files hold each ring as a row of its own (morphology type "ring", with the id of its crater in "parent") and an
    "isring" flag on every row. Multiring basins now carry their ring as the ring scarp parameters of the crater, so the ring
    rows are skipped and the two columns are dropped.

    Parameters
    ----------
    crater_data : dict
        The values of one row of the file.

    Returns
    -------
    dict or None
        The values without the ring columns, or None for a ring row.
    """
    if crater_data.get("morphology_type") == "ring":
        return None
    return {k: v for k, v in crater_data.items() if k not in ("isring", "parent")}


def _convert_tuple_vars(input_dict: dict, inverse: bool = False) -> dict:
    tuple_map = {
        "location": ["longitude", "latitude"],
        "measured_location": ["measured_longitude", "measured_latitude"],
        "production_ND": ["production_D", "production_N", "production_N_stdev"],
        "production_time": ["production_time", "production_time_stdev"],
    }
    work = dict(input_dict)
    new_dict = {k: v for k, v in work.items() if v is not None and v != ""}

    if inverse:
        # Process aliases
        if "production_D" in work and "production_N" in work:
            prod_diam = work.pop("production_D")
            nval = work.pop("production_N")
            nstdev = work.pop("production_N_stdev", 0.0)
            for k in ("production_D", "production_N", "production_N_stdev"):
                new_dict.pop(k, None)
            if nstdev is None or nstdev == "":
                nstdev = 0.0
            new_dict["production_ND"] = [prod_diam, nval, nstdev]
        if "production_time" in work and not isinstance(work["production_time"], (list, tuple)):
            time_mean = work.pop("production_time")
            time_stdev = work.pop("production_time_stdev", 0.0)
            new_dict.pop("production_time_stdev", None)
            if time_stdev is None or time_stdev == "":
                time_stdev = 0.0
            new_dict["production_time"] = [time_mean, time_stdev]

    for tup, varlist in tuple_map.items():
        if inverse:
            if any(var in varlist for var in work):
                if tup not in work:
                    new_dict[tup] = [None] * len(varlist)
                for idx, var in enumerate(varlist):
                    if var != tup and var in work and work[var] is not None:
                        new_dict[tup][idx] = work.get(var)
                        new_dict.pop(var, None)
        else:
            if tup in work:
                _ = new_dict.pop(tup, None)
                for idx, var in enumerate(varlist):
                    new_dict[var] = work[tup][idx]
    return new_dict


def _read_scc_columns_fallback(input_file: Path) -> tuple[list[float], list[float], list[float]]:
    """Parse ``(diam_km, lon_deg, lat_deg)`` from an OpenCraterTools/Craterstats ``.scc`` file without ``craterstats``."""
    diams: list[float] = []
    lons: list[float] = []
    lats: list[float] = []
    in_crater_block = False
    diam_idx, lon_idx, lat_idx = 0, 2, 3

    for raw_line in input_file.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.split("#", 1)[0].strip()
        if not line:
            continue
        if not in_crater_block:
            if line.lower().startswith("crater") and "{" in line:
                in_crater_block = True
                col_spec = line.split("{", 1)[1].rstrip("}").strip()
                if col_spec:
                    cols = [c.strip().lower() for c in col_spec.split(",")]
                    if "diam" in cols:
                        diam_idx = cols.index("diam")
                    if "lon" in cols:
                        lon_idx = cols.index("lon")
                    if "lat" in cols:
                        lat_idx = cols.index("lat")
            continue
        if line.startswith("}"):
            break
        parts = line.rstrip("}").split()
        if len(parts) > max(diam_idx, lon_idx, lat_idx):
            diams.append(float(parts[diam_idx]))
            lons.append(float(parts[lon_idx]))
            lats.append(float(parts[lat_idx]))
        if "}" in line:
            break
    return diams, lons, lats


class _CraterIOMixin:
    """File and Dataset import classmethods for :class:`Crater`."""

    @classmethod
    def from_file(cls, filename: str | Path, conserve_volume: bool = False, **kwargs: Any) -> list[Crater] | None:
        """
        Load a list of craters from a file.

        Parameters
        ----------
        filename : str | Path
            The path to the file to load from.
        conserve_volume : bool, optional
            Indicate whether to perform a volume conservation operation that will adjust the rim elevation and ejecta thickness values. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        list[Crater] | None
            A list of Crater objects loaded from the file, or None if no data.
        """
        filename = Path(filename)
        if not filename.exists():
            raise FileNotFoundError(f"File {filename} does not exist.")
        extension = filename.suffix.lower().lstrip(".")
        if extension == "nc":
            from cratermaker.utils.general_utils import default_netcdf_engine

            with xr.open_dataset(filename, engine=default_netcdf_engine()) as ds:
                ds.load()
            craters = cls.from_xarray(ds, conserve_volume=conserve_volume, **kwargs)
        elif extension == "csv":
            craters = cls.from_csv_file(filename, conserve_volume=conserve_volume, **kwargs)
        elif extension == "scc":
            craters = cls.from_scc_file(filename, conserve_volume=conserve_volume, **kwargs)
        elif extension == "parquet":
            import pandas as pd

            df = pd.read_parquet(filename)
            ds = xr.Dataset.from_dataframe(df)
            craters = cls.from_xarray(ds, conserve_volume=conserve_volume, **kwargs)
        else:
            raise ValueError(
                f"Unsupported crater file extension '.{extension}'; expected .nc, .csv, .scc, or .parquet."
            )
        return craters

    @classmethod
    def from_csv_file(cls, input_file: Path | str, conserve_volume: bool = False, **kwargs: Any) -> list[Crater]:
        """
        Import crater data from a CSV file.

        Parameters
        ----------
        input_file : Path | str
            The path to the CSV file containing crater data.
        conserve_volume : bool, optional
            Indicate whether to perform a volume conservation operation that will adjust the rim elevation and ejecta thickness values. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        list[Crater]
            A list of Crater objects imported from the CSV file.
        """
        import csv

        craters = {}
        input_file = Path(input_file)
        if not input_file.exists():
            raise FileNotFoundError(f"Input file '{input_file}' does not exist.")
        with input_file.open(mode="r", newline="", encoding="utf-8") as csvfile:
            reader = csv.DictReader(csvfile)
            for row in reader:
                crater_data = _convert_tuple_vars(input_dict=row, inverse=True)
                crater_data = {k: v for k, v in crater_data.items() if v is not None and v != ""}
                for key, value in crater_data.items():
                    if key in ["id", "production_sequence"]:
                        crater_data[key] = int(value)
                    elif isinstance(value, tuple | list):
                        vnew = []
                        for v in value:
                            if v is None or v == "":
                                continue
                            vnew.append(float(v))
                        if len(vnew) == len(value):
                            crater_data[key] = vnew
                        else:
                            crater_data[key] = None
                    else:
                        try:
                            crater_data[key] = float(value)
                        except ValueError:
                            continue
                crater_data = {k: v for k, v in crater_data.items() if v is not None}
                crater_data = _drop_legacy_rings(crater_data)
                if crater_data is None:
                    continue
                # Values read from the file take priority over any keyword arguments of the same name
                crater = cls.maker(**{**kwargs, **crater_data}, conserve_volume=conserve_volume, check_redundant_inputs=False)
                craters[crater.id] = crater

        return list(craters.values())

    @classmethod
    def from_scc_file(cls, input_file: Path | str, conserve_volume: bool = False, **kwargs: Any) -> list[Crater]:
        """
        Import crater data from a Spatial Crater Count file.

        Parameters
        ----------
        input_file : Path | str
            The path to the SCC file containing crater data.
        conserve_volume : bool, optional
            Indicate whether to perform a volume conservation operation that will adjust the rim elevation and ejecta thickness values. Default is False.
        **kwargs: Any
            |kwargs|

        Returns
        -------
        list[Crater]
            A list of Crater objects imported from the SCC file.
        """
        input_file = Path(input_file)
        if not input_file.exists():
            raise FileNotFoundError(f"Input file '{input_file}' does not exist.")
        if input_file.suffix != ".scc":
            raise ValueError(f"Input file '{input_file}' is not a .scc file.")

        try:
            from craterstats import Spatialcount
        except ModuleNotFoundError:
            diams, lons, lats = _read_scc_columns_fallback(input_file)
        else:
            try:
                scc = Spatialcount(filename=str(input_file))
                diams, lons, lats = scc.diam, scc.lon, scc.lat
            except UnicodeDecodeError:
                diams, lons, lats = _read_scc_columns_fallback(input_file)

        craters = []
        for diam, lon, lat in zip(diams, lons, lats, strict=True):
            crater = cls.maker(
                **{**kwargs, "diameter": diam * 1e3, "location": (lon, lat)},
                conserve_volume=conserve_volume,
                check_redundant_inputs=False,
            )
            craters.append(crater)

        return craters

    @classmethod
    def from_columns(
        cls,
        ids: np.ndarray,
        columns: dict[str, Any],
        morphology: Any = None,
    ) -> list[Crater]:
        """
        Make craters from the columns of a saved crater catalog, such as those read from a Counting store.

        The rows must be complete, as Counting saves them: every parameter of the crater is taken as it is and nothing is
        derived or drawn again, unlike `Crater.maker` (which `from_xarray` calls for each row). Columns that are not
        parameters of the crater, such as the derived diameter, are ignored. A missing value is NaN in a float column and
        None in any other.

        Parameters
        ----------
        ids : array of uint64
            The crater ids, one per row.
        columns : dict[str, array_like]
            The values of each column, keyed by name, each as long as `ids`.
        morphology : Morphology, optional
            The morphology of the craters, for a crater class that keeps one.

        Returns
        -------
        list[Crater]
            The craters, in the order of the rows.
        """
        import inspect

        from cratermaker.components.crater import _dataclass_fields

        n = len(ids)
        if n == 0:
            return []
        init_params = inspect.signature(cls.__init__).parameters
        fixed_cls = init_params["fixed_cls"].default
        variable_cls = init_params["variable_cls"].default
        int_fields = {f.name for f in _dataclass_fields(fixed_cls) if "int" in str(f.type)}

        def _values(name: str) -> list[Any]:
            vals = columns[name]
            if not isinstance(vals, np.ndarray):
                return list(vals)
            out = vals.tolist()
            if vals.dtype.kind == "f":
                missing = np.isnan(vals)
                if name in int_fields:
                    out = [None if m else int(v) for v, m in zip(out, missing.tolist(), strict=True)]
                elif missing.any():
                    out = [None if m else v for v, m in zip(out, missing.tolist(), strict=True)]
            return out

        def _tuples(*names: str) -> list[tuple | None] | None:
            if names[0] not in columns:
                return None
            parts = [np.asarray(columns[k], dtype=np.float64) if k in columns else np.zeros(n) for k in names]
            missing = np.isnan(parts[0]).tolist()
            return [None if m else row for m, row in zip(missing, zip(*(p.tolist() for p in parts), strict=True), strict=True)]

        fixed_names = {f.name for f in _dataclass_fields(fixed_cls) if f.init}
        tuple_cols = {
            "location": ("longitude", "latitude"),
            "measured_location": ("measured_longitude", "measured_latitude"),
            "production_time": ("production_time", "production_time_stdev"),
            "production_ND": ("production_D", "production_N", "production_N_stdev"),
        }
        tuple_parts = {k for names in tuple_cols.values() for k in names}
        fixed_vals: dict[str, list[Any]] = {"id": [np.uint64(v) for v in np.asarray(ids, dtype=np.uint64).tolist()]}
        var_vals: dict[str, list[Any]] = {}
        for name in columns:
            if name in tuple_parts or name == "id":
                continue
            (fixed_vals if name in fixed_names else var_vals)[name] = _values(name)
        for name, parts in tuple_cols.items():
            vals = _tuples(*parts)
            if vals is not None:
                (fixed_vals if name in fixed_names else var_vals)[name] = vals

        fixed_items = list(fixed_vals.items())
        var_items = list(var_vals.items())
        var_extra = {} if morphology is None else {"morphology": morphology}
        new = object.__new__
        setattr_ = object.__setattr__
        craters = []
        for i in range(n):
            crater = new(cls)
            setattr_(crater, "_fixed", fixed_cls(**{k: v[i] for k, v in fixed_items}))
            setattr_(crater, "_var", variable_cls(**{k: v[i] for k, v in var_items if v[i] is not None}, **var_extra))
            craters.append(crater)
        return craters

    @classmethod
    def from_xarray(
        cls,
        dataset: xr.Dataset | dict,
        interval: int | None = None,
        conserve_volume: bool = False,
        **kwargs,
    ) -> list[Crater]:
        """
        Import crater data from an xarray Dataset.

        Parameters
        ----------
        dataset : xr.Dataset | dict
            The xarray Dataset containing crater data or a dictionary of xarray Datasets keyed by interval number.
        interval : int, optional
            The interval to import. It selects from a dictionary of datasets, or along the interval coordinate of a dataset that
            has one. If None, the last interval is used. If the requested interval is missing, an empty list is returned. Default
            is None.
        conserve_volume : bool, optional
            Indicate whether to perform a volume conservation operation that will adjust the rim elevation and ejecta thickness values. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        list[Crater]
            A list of Crater objects imported from the xarray Dataset.
        """
        if isinstance(dataset, dict):
            if not dataset:
                return []
            if interval is None or interval < 0:
                keys = list(dataset.keys())
                idx = -1 if interval is None else interval
                if -len(keys) <= idx < len(keys):
                    dataset = dataset[keys[idx]]
                else:
                    return []
            elif interval in dataset:
                dataset = dataset[interval]
            else:
                return []
        if "interval" in dataset.coords:
            if interval is None:
                dataset = dataset.isel(interval=-1)
            elif interval in dataset.interval:
                dataset = dataset.sel(interval=interval)
            else:
                return []
        dataset.load()
        if len(dataset) == 0:
            return []
        dims = dataset.dims
        if len(dims) > 1:
            raise ValueError(f"Dataset has more than one dimension: {dims}. Cannot convert to Crater objects.")
        dimname = next(iter(dims))
        n_rows = dataset.sizes[dimname]
        if n_rows == 0:
            return []

        from cratermaker.components.morphology import Morphology, MorphologyCrater

        call_kwargs = dict(kwargs)
        if issubclass(cls, MorphologyCrater):
            bound_morphology = getattr(cls, "_morphology", None)
            if bound_morphology is not None:
                call_kwargs["morphology"] = bound_morphology
            else:
                morph_arg = call_kwargs.pop("morphology", None)
                call_kwargs["morphology"] = Morphology.maker(morph_arg, **call_kwargs)

        def _clean_column(arr: np.ndarray) -> list[Any]:
            if arr.ndim == 0:
                v = arr.item()
                if v is None or v == "" or (isinstance(v, float) and math.isnan(v)):
                    return [None] * n_rows
                return [v] * n_rows
            vals = arr.tolist()
            if arr.dtype.kind == "f":
                if not np.isnan(arr).any():
                    return vals
                return [None if (v is None or math.isnan(v)) else v for v in vals]
            if arr.dtype.kind in ("i", "u", "b"):
                return vals
            return [
                None if (v is None or v == "" or (isinstance(v, float) and math.isnan(v))) else v
                for v in vals
            ]

        columns: dict[str, list[Any]] = {
            k: _clean_column(np.asarray(var.values))
            for k, var in dataset.data_vars.items()
            if k not in ("isring", "parent")
        }
        coord_vals = np.atleast_1d(dataset.coords[dimname].values).tolist()
        mtype_col = columns.get("morphology_type")

        # Identify tuple component columns once rather than rebuilding dicts in _convert_tuple_vars per row
        lon_col = columns.pop("longitude", None)
        lat_col = columns.pop("latitude", None)
        mlon_col = columns.pop("measured_longitude", None)
        mlat_col = columns.pop("measured_latitude", None)
        prod_d_col = columns.pop("production_D", None)
        prod_n_col = columns.pop("production_N", None)
        prod_nsd_col = columns.pop("production_N_stdev", None)
        prod_t_col = columns.pop("production_time", None)
        prod_tsd_col = columns.pop("production_time_stdev", None)
        col_items = list(columns.items())

        craters: dict[Any, Crater] = {}
        io_quiet = bool(kwargs.get("quiet", False))
        row_iter = (
            progress_bar(
                range(n_rows),
                desc="Converting xarray Dataset to Crater objects",
                unit="crater",
                quiet=io_quiet,
                leave=False,
            )
            if n_rows > 10
            else range(n_rows)
        )
        for i in row_iter:
            if mtype_col is not None and mtype_col[i] == "ring":
                continue

            crater_data: dict[str, Any] = {k: vals[i] for k, vals in col_items if vals[i] is not None}
            if lon_col is not None or lat_col is not None:
                lon_v = lon_col[i] if lon_col is not None else None
                lat_v = lat_col[i] if lat_col is not None else None
                if lon_v is not None or lat_v is not None:
                    crater_data["location"] = [lon_v, lat_v]
            if mlon_col is not None or mlat_col is not None:
                mlon_v = mlon_col[i] if mlon_col is not None else None
                mlat_v = mlat_col[i] if mlat_col is not None else None
                if mlon_v is not None or mlat_v is not None:
                    crater_data["measured_location"] = [mlon_v, mlat_v]
            if prod_d_col is not None and prod_n_col is not None:
                pd_v, pn_v = prod_d_col[i], prod_n_col[i]
                if pd_v is not None and pn_v is not None:
                    pnsd_v = prod_nsd_col[i] if prod_nsd_col is not None and prod_nsd_col[i] is not None else 0.0
                    crater_data["production_ND"] = [pd_v, pn_v, pnsd_v]
            if prod_t_col is not None and prod_t_col[i] is not None:
                ptsd_v = prod_tsd_col[i] if prod_tsd_col is not None and prod_tsd_col[i] is not None else 0.0
                crater_data["production_time"] = [prod_t_col[i], ptsd_v]

            crater_data[dimname] = coord_vals[i]
            # Values read from the dataset take priority over any keyword arguments of the same name
            crater = cls.maker(
                **{**call_kwargs, **crater_data},
                conserve_volume=conserve_volume,
                monte_carlo=False,
                check_redundant_inputs=False,
            )
            craters[crater.id] = crater

        return list(craters.values())
