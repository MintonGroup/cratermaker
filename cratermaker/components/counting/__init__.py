from __future__ import annotations

from abc import abstractmethod
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike, NDArray
from tqdm import tqdm

from cratermaker import __version__ as cratermaker_version
from cratermaker.bindings import basicmoon_bindings, counting_bindings
from cratermaker.components.crater import _TALLY_LONG_NAME, Crater
from cratermaker.components.morphology import Morphology, MorphologyCrater
from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP, FloatLike
from cratermaker.core.base import ComponentBase, import_components
from cratermaker.utils.general_utils import parameter

DRIVER_TO_EXTENSION_MAP = {"SCC": "scc", "VTK": "vtp", "VTP": "vtp", "CSV": "csv", **VECTOR_DRIVER_TO_EXTENSION_MAP}


if TYPE_CHECKING:
    import pyvista
    from geopandas import GeoSeries
    from matplotlib.axes import Axes
    from vtk import vtkPolyData

    from cratermaker.components.production import Production
    from cratermaker.components.surface import LocalSurface, Surface
    from cratermaker.utils.plotting_utils import SFDPlot, TimeSeriesPlot


# The number of layers used for tagging faces with crater ids. This allows a single face to contain multiple crater ids
_N_LAYER = 8

# The minimum number of faces required in a region to perform crater counting, which corresponds to a roughly 6-8 pix diameter crater
_MIN_FACE_FOR_COUNTING = 100



def _ring_vertex_count(radius: FloatLike, surface: Surface | LocalSurface) -> int:
    """
    The number of vertices of a ring of the given radius drawn on the surface.

    The vertices are about two of the finest faces of the surface apart (at least 121), so that the straight segments between
    them do not cut through the surface.
    """
    finest_face = float(np.min(surface.face_size))
    return int(np.clip(2 * np.pi * radius / (2 * finest_face), 120, 20000)) + 1


def _ring_polydata(rings_lonlat: list[NDArray], surface: Surface | LocalSurface) -> vtkPolyData:
    """
    Polylines of rings on the surface that follow its topography.

    Each vertex is placed on the surface beneath it (its nearest node), lifted by a tenth of the size of the face beneath it so
    that the line is not hidden in the surface it lies on. The elevations of all the rings are looked up at once.

    Parameters
    ----------
    rings_lonlat : list of (n, 2) arrays
        The longitudes and latitudes of the vertices of each ring, in degrees.
    surface : Surface | LocalSurface
        The surface the rings are drawn on.

    Returns
    -------
    vtkPolyData
        The rings as polylines.
    """
    from vtk import vtkCellArray, vtkPoints, vtkPolyLine

    from vtk import vtkPolyData

    poly_data = vtkPolyData()
    if not rings_lonlat:
        return poly_data
    lonlat = np.concatenate(rings_lonlat)
    nodes = surface.find_nearest_nodes(lonlat[:, 0], lonlat[:, 1])
    faces = surface.find_nearest_faces(lonlat[:, 0], lonlat[:, 1])
    elevation = np.asarray(surface.node_elevation)[nodes] + 0.1 * np.asarray(surface.face_size)[faces]
    lon, lat = np.deg2rad(lonlat[:, 0]), np.deg2rad(lonlat[:, 1])
    r = surface.radius + elevation
    xyz = np.column_stack([r * np.cos(lat) * np.cos(lon), r * np.cos(lat) * np.sin(lon), r * np.sin(lat)])

    points = vtkPoints()
    lines = vtkCellArray()
    point_id = 0  # Keep track of the point ID across all rings
    for ring in rings_lonlat:
        for x, y, z in xyz[point_id : point_id + len(ring)]:
            points.InsertNextPoint(float(x), float(y), float(z))
        polyline = vtkPolyLine()
        polyline.GetPointIds().SetNumberOfIds(len(ring))
        for i in range(len(ring)):
            polyline.GetPointIds().SetId(i, point_id + i)
        point_id += len(ring)
        lines.InsertNextCell(polyline)
    poly_data.SetPoints(points)
    poly_data.SetLines(lines)
    return poly_data


class Counting(ComponentBase):
    """
    Base class for all crater counting models. It defines the interface for tallying the observable craters on a surface.
    """

    _registry: dict[str, Counting] = {}

    def __init__(
        self,
        surface: Surface | LocalSurface,
        reset: bool = True,
        count_superdomain: bool = False,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        surface : Surface | LocalSurface
            The surface or local surface view to be counted.
        reset : bool, optional
            Flag to indicate whether to reset the count and delete any old output files. Default is True.
        count_superdomain : bool, optional
            If True, craters whose tagging region lies in the superdomain of a |HiResLocalSurface| are tagged for counting as
            well as those in the local region. Default is False.
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.components.surface import Surface

        if "sim_dir" not in kwargs and "simdir" not in kwargs and hasattr(surface, "simdir"):
            kwargs["sim_dir"] = surface.simdir

        super().__init__(reset=reset, **kwargs)

        object.__setattr__(self, "_emplaced", [])
        object.__setattr__(self, "_observed", {})
        object.__setattr__(self, "_tagged_faces", {})
        object.__setattr__(self, "_has_superdomain_tags", False)
        object.__setattr__(self, "_output_dir_name", "data")
        object.__setattr__(self, "_legacy_output_dir_name", "counting")
        object.__setattr__(self, "_output_file_prefix", "craters")
        object.__setattr__(self, "_output_file_extension", "nc")
        object.__setattr__(self, "_shard_size", kwargs.pop("shard_size", 50))
        object.__setattr__(self, "_counting_store", None)
        object.__setattr__(self, "_surface", None)
        object.__setattr__(self, "_morphology", None)
        object.__setattr__(self, "_count_superdomain", False)
        self.count_superdomain = count_superdomain
        object.__setattr__(
            self,
            "_driver_to_extension_map",
            {"SCC": "scc", "VTK": "vtk", "VTP": "vtp", "CSV": "csv", **VECTOR_DRIVER_TO_EXTENSION_MAP},
        )
        self._surface = Surface.maker(surface, reset=reset, **kwargs)
        self._output_file_pattern += [
            f"observed_{self._output_file_prefix}*.{self._output_file_extension}",
            f"emplaced_{self._output_file_prefix}*.{self._output_file_extension}",
        ]

        if not reset:
            self.load(interval=-1)

        return

    @classmethod
    def maker(
        cls,
        counting: str | Counting | None = None,
        surface: Surface | LocalSurface | None = None,
        reset: bool = True,
        count_superdomain: bool = False,
        **kwargs: Any,
    ) -> Counting:
        """
        Initialize a Counting model with the given name or instance.

        Parameters
        ----------
        counting : str, Counting or None, default=None
            The name of the counting model to initialize. If None, the default model is used.
        surface : Surface | LocalSurface
            The surface or local surface view to be counted.
        reset : bool, optional
            Flag to indicate whether to reset the count and delete any old output files. Default is True
        count_superdomain : bool, optional
            If True, craters whose tagging region lies in the superdomain of a |HiResLocalSurface| are tagged for counting as
            well as those in the local region. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Counting
            An instance of the specified counting model.

        Raises
        ------
        KeyError
            If the specified counting component name not found in the registry.
        TypeError
            If the specified counting component type is not a string or a subclass of Counting.
        """
        if counting is None:
            counting = "depthcount"

        counting = super().maker(
            component=counting,
            surface=surface,
            reset=reset,
            count_superdomain=count_superdomain,
            **kwargs,
        )

        return counting

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Number of observed craters: {self.n_observed}\n"
        str_repr += f"Number of emplaced craters: {self.n_emplaced}\n"
        str_repr += f"Surface: <{self.surface.component_name}>\n"
        return str_repr

    def reset(self, **kwargs: Any) -> None:
        """
        Remove all craters count records from the surface and delete any output files.

        Parameters
        ----------
        **kwargs : Any
            |kwargs|
        """
        self.surface.add_tag(name="crater_id", long_name=_TALLY_LONG_NAME, tag=None, n_layer=self.n_layer)
        self._emplaced = []
        self._observed = {}
        self._tagged_faces = {}
        self._has_superdomain_tags = False
        object.__setattr__(self, "_counting_store", None)
        if self.parquet_store_path.exists():
            import shutil

            shutil.rmtree(self.parquet_store_path, ignore_errors=True)

        super().reset(**kwargs)
        return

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
        observed, emplaced = self.read_saved_output(interval=interval)
        if observed:
            interval = observed.interval.values[-1]
            observed = self.Crater.from_xarray(observed, interval=interval)
            for crater in observed:
                self._observed[crater.id] = crater
            if emplaced:
                self._emplaced = self.Crater.from_xarray(emplaced, interval=interval)
        return

    def add(
        self, crater: MorphologyCrater, add_to_observed: bool = True, add_to_emplaced: bool = True, **kwargs: Any
    ) -> MorphologyCrater:
        """
        Add a crater to the surface.

        Parameters
        ----------
        crater : Crater
            The crater to be added to the surface.
        add_to_observed : bool, optional
            If True, then craters that are big enough to be evaluated for counting will be added to a tally layer on the Surface so that it can be tracked for observability. If False, then the crater won't be stored for tallying in the observed list. Default is True.
        add_to_emplaced : bool, optional
            If True, then craters will be added to the list of emplaced craters if it is big enough. If False, then the crater won't be stored in the emplaced list. Default is True.
        **kwargs : Any
            |kwargs| ``count_superdomain`` overrides the model's :py:attr:`count_superdomain` for this crater.

        Returns
        -------
        MorphologyCrater or None
            The emplaced crater, or None if the crater has no region on the surface (it is too small or lies outside it).
        """
        if not isinstance(crater, Crater):
            raise TypeError("crater must be an instance of Crater")
        if not isinstance(crater, self.morphology._CraterType):
            crater = self.morphology.Crater.maker(crater=crater)

        if self.surface.uxds is None:
            raise ValueError(
                "Surface must have an associated Uxarray dataset to use for counting. This is commonly caused by using a HiResLocal surface type without setting the superdomain_scale_factor."
            )

        # Only tag if the crater is big enough
        base_region = crater.crater_region
        if base_region is None:
            return
        if add_to_emplaced:
            self.emplaced.append(crater)

        # The rest only tags the crater for observation, so skip extracting its tagging region when it will not be used
        if not add_to_observed or base_region.n_face < _MIN_FACE_FOR_COUNTING:
            return crater

        base_faces = (
            np.arange(self.surface.n_face, dtype=np.int64)[base_region.face_indices]
            if isinstance(base_region.face_indices, slice)
            else np.asarray(base_region.face_indices, dtype=np.int64)
        )
        tag_radius = counting_bindings.TAG_EXTENT * crater.radius
        if tag_radius < base_region.region_radius:
            seed_faces = base_faces[base_region.face_distance <= tag_radius]
            if seed_faces.size == 0:
                return crater
            tag_faces = self.surface._region_indices(seed_faces)[0]
        else:
            tag_faces = base_faces

        if tag_faces.size >= _MIN_FACE_FOR_COUNTING:
            count_superdomain = kwargs.pop("count_superdomain", self.count_superdomain)
            if count_superdomain:
                self._has_superdomain_tags = True
            is_local_face = None
            if not count_superdomain and not self.surface.is_global and "is_local_face" in self.surface.uxds.variables:
                is_local_face = self.surface.uxds.variables["is_local_face"].data
                tag_faces = tag_faces[is_local_face[tag_faces]]
                if tag_faces.size < _MIN_FACE_FOR_COUNTING:
                    return crater

            if "crater_id" not in self.surface.ragged:
                self.surface.add_tag(name="crater_id", long_name=_TALLY_LONG_NAME, tag=None)

            cid_rdata = self.surface.ragged["crater_id"]
            tag_faces_contig = np.ascontiguousarray(tag_faces, dtype=np.int64)
            cid_rdata.push_u64(tag_faces_contig, int(crater.id))

            self._tagged_faces[crater.id] = tag_faces_contig
            self.observed[crater.id] = crater

            # Cookie cutting: remove any smaller craters that are overlapped by this new crater's interior
            int_seed = base_faces[base_region.face_distance <= crater.radius]
            if int_seed.size > 0:
                interior_faces = (
                    self.surface._region_indices(int_seed)[0]
                    if crater.radius < base_region.region_radius
                    else base_faces
                )
                if is_local_face is not None:
                    interior_faces = interior_faces[is_local_face[interior_faces]]
                if interior_faces.size > 0:
                    interior_faces_contig = np.ascontiguousarray(interior_faces, dtype=np.int64)
                    unique_ids = cid_rdata.unique_u64(interior_faces_contig)
                    if unique_ids.size > 0:
                        removes = [
                            int(uid)
                            for uid in unique_ids
                            if int(uid) != crater.id
                            and (obs := self.observed.get(int(uid))) is not None
                            and obs.diameter < crater.diameter
                        ]
                        if removes:
                            cid_rdata.remove_u64(
                                np.asarray(removes, dtype=np.uint64),
                                interior_faces_contig,
                            )
                            for remove_id in removes:
                                tf = self._tagged_faces.get(remove_id)
                                still_present = cid_rdata.contains_u64(remove_id, tf)
                                if not still_present:
                                    self.observed.pop(remove_id, None)
                                    self._tagged_faces.pop(remove_id, None)

        return crater

    def remove(self, crater_id: int) -> None:
        """
        Remove all instances of a crater id from the surface.

        Parameters
        ----------
        crater_id : int
            The ID of the crater to be removed.
        """
        cid = int(crater_id)
        if "crater_id" in self.surface.ragged:
            cid_rdata = self.surface.ragged["crater_id"]
            tf = self._tagged_faces.pop(cid, None)
            cid_rdata.remove_u64(np.array([cid], dtype=np.uint64), tf)
        else:
            self._tagged_faces.pop(cid, None)
        self.observed.pop(cid, None)
        return

    def remove_many(self, crater_ids: ArrayLike) -> None:
        """
        Remove all instances of multiple crater IDs from the surface in a single pass.

        Parameters
        ----------
        crater_ids : array-like of int
            Collection of crater IDs to remove.
        """
        ids_arr = np.ascontiguousarray(np.atleast_1d(np.asarray(crater_ids, dtype=np.uint64)).ravel())
        if ids_arr.size == 0:
            return
        if "crater_id" in self.surface.ragged:
            cid_rdata = self.surface.ragged["crater_id"]
            if ids_arr.size <= 32 and all(int(uid) in self._tagged_faces for uid in ids_arr):
                faces = np.unique(np.concatenate([self._tagged_faces[int(uid)] for uid in ids_arr]))
                cid_rdata.remove_u64(ids_arr, np.ascontiguousarray(faces, dtype=np.int64))
            else:
                active_faces = None
                if (
                    not (self.count_superdomain or self._has_superdomain_tags)
                    and not self.surface.is_global
                    and hasattr(self.surface, "local")
                    and self.surface.local is not None
                ):
                    active_faces = np.ascontiguousarray(self.surface.local.face_indices, dtype=np.int64)
                cid_rdata.remove_u64(ids_arr, active_faces)
        for uid in ids_arr:
            cid = int(uid)
            self.observed.pop(cid, None)
            self._tagged_faces.pop(cid, None)
        return

    def fit_crater(self, crater: Crater, fit_vars: list[str, ...], fit_bounds: dict[str, tuple] | None = None, **kwargs) -> Crater:
        """
        Find the rim region of a crater on the surface.

        Parameters
        ----------
        crater : Crater
            The crater for which to find the rim region.
        fit_vars: list[str,...]
            List of crater parameters that will fit.
        fit_bounds: dict[str,tuple], optional
            Mapping of fit lower,upper bounds to fit parameters. If not provided, defaults will be used.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Crater
            A new Crater object with updated measured rim parameters.
        """
        if not isinstance(crater, Crater):
            raise TypeError("crater must be an instance of Crater")
        # TODO: Replace with new version that doesn't use OpenBLAS
        return crater

    def tally(self, region: LocalSurface | None = None, quiet: bool = False, **kwargs: Any) -> None:
        """
        Tally the craters on the surface using the method of Minton et al. (2019) [#]_.

        Parameters
        ----------
        region : LocalSurface, optional
            A LocalSurface region to count. If not supplied, then the associated surface property is used.
        quiet : bool, optional
            If True, suppress progress output. Default is False.
        **kwargs : Any
            |kwargs|

        References
        ----------
        .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_

        """
        from cratermaker.components.surface import LocalSurface, Surface

        surface = self.surface
        use_superdomain = bool(self.count_superdomain or kwargs.get("count_superdomain", False) or self._has_superdomain_tags)
        if region is None:
            is_full_tally = True
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            if not use_superdomain and not surface.is_global and hasattr(surface, "local") and surface.local is not None:
                active_faces = np.ascontiguousarray(surface.local.face_indices, dtype=np.int64)
                tags_complete = True
            else:
                active_faces = None
                tags_complete = False
        elif isinstance(region, Surface):
            is_full_tally = True
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            active_faces = None
            tags_complete = False
        elif isinstance(region, LocalSurface):
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            if region.is_global:
                is_full_tally = True
                active_faces = None
                tags_complete = False
            else:
                is_local_domain = (
                    not use_superdomain
                    and not surface.is_global
                    and hasattr(surface, "local")
                    and surface.local is not None
                    and region is surface.local
                )
                is_full_tally = is_local_domain
                active_faces = (
                    np.arange(*region.face_indices.indices(surface.n_face), dtype=np.int64)
                    if isinstance(region.face_indices, slice)
                    else np.ascontiguousarray(np.asarray(region.face_indices, dtype=np.int64).ravel())
                )
                tags_complete = is_local_domain
        else:
            raise TypeError(f"Expected a LocalSurface, but got {type(region).__name__}.")

        obs_craters = list(self.observed.values())
        n_obs = len(obs_craters)
        ids = np.fromiter((c.id for c in obs_craters), dtype=np.uint64, count=n_obs)
        locations = np.array(
            [c._var._measured_location or c._fixed.location for c in obs_craters], dtype=np.float64
        ).reshape(n_obs, 2)
        radii = np.fromiter((c.radius for c in obs_craters), dtype=np.float64, count=n_obs)
        multiring = np.fromiter((c.morphology_type == "multiring" for c in obs_craters), dtype=bool, count=n_obs)

        cid_offsets, cid_cols, *_ = surface.ragged["crater_id"].to_csr()
        tally = counting_bindings.tally_craters(
            ids=ids,
            lons=np.ascontiguousarray(locations[:, 0]),
            lats=np.ascontiguousarray(locations[:, 1]),
            radii=radii,
            multiring=multiring,
            face_elevation=np.ascontiguousarray(surface.uxds.variables["face_elevation"].data, dtype=np.float64),
            face_area=np.ascontiguousarray(surface.face_area, dtype=np.float64),
            face_lon=np.ascontiguousarray(surface.face_lon, dtype=np.float64),
            face_lat=np.ascontiguousarray(surface.face_lat, dtype=np.float64),
            face_face_connectivity=surface._global_connectivity_args["face_face_connectivity"],
            crater_id_offsets=np.ascontiguousarray(cid_offsets, dtype=np.uint64),
            crater_id_values=np.ascontiguousarray(cid_cols["values"], dtype=np.uint64),
            surface_radius=float(surface.radius),
            active_faces=active_faces,
            tags_complete_in_active=tags_complete,
        )

        remove_ids: list[int] = [int(oid) for oid in tally["orphan_ids"]]
        evaluated, has_tags = tally["evaluated"], tally["has_tags"]
        if is_full_tally:
            remove_ids.extend(ids[evaluated & ~has_tags].tolist())

        # Record the measured rim crest and floor of each measured crater, drop those that could not be measured, and drop those
        # degraded beyond recognition
        measured = np.flatnonzero(evaluated & has_tags)
        radius, rim, floor = (tally[k][measured] for k in ("radius", "rim_height", "floor_elevation"))
        valid = np.isfinite(radius) & np.isfinite(rim) & np.isfinite(floor)
        for k, r, h, z in zip(measured[valid].tolist(), radius[valid].tolist(), rim[valid].tolist(), floor[valid].tolist(), strict=True):
            crater = obs_craters[k]
            crater._var.measured_radius = r
            crater._var._measured_rim_height = h
            crater._var._measured_floor_elevation = z
        remove_ids.extend(ids[measured[~valid]].tolist())
        counted = measured[valid]
        if counted.size > 0:
            relief = rim[valid] - floor[valid]
            Kd, Kv = self._degradation_and_visibility([obs_craters[k] for k in counted], relief, **kwargs)
            remove_ids.extend(ids[counted[Kd >= Kv]].tolist())

        if remove_ids:
            self.remove_many(remove_ids)

        self.remove_complex_data()

        return

    def _degradation_and_visibility(
        self, craters: Sequence[Crater], relief: NDArray[np.float64], **kwargs: Any
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        The degradation states and visibility thresholds of craters whose rim and floor were just measured by `tally`.

        `relief` is the measured rim height minus floor elevation of each crater. Counting models may compute them for all
        the craters at once; by default, each crater is measured in turn with
        :py:meth:`measure_degradation_state` and :py:meth:`visibility_function`, using the measurements of the tally.
        """
        n = len(craters)
        Kd, Kv = np.empty(n), np.empty(n)
        for k, crater in enumerate(craters):
            crater._var._tally_cached = True
            try:
                Kd[k] = self.measure_degradation_state(crater, **kwargs)
                Kv[k] = self.visibility_function(crater, **kwargs)
            finally:
                crater._var._tally_cached = False
        return Kd, Kv

    @abstractmethod
    def measure_degradation_state(self, crater: Crater, **kwargs: Any) -> float: ...

    @abstractmethod
    def visibility_function(self, crater: Crater, Kv1: float = 0.17, gamma: float = 2.0, **kwargs: Any) -> float: ...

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

        obs_tbl = None
        emp_tbl = None
        if crater_type in ("observed", "both") and self.observed:
            obs_tbl = self._xarray_to_table(self.to_xarray(self.observed))
        if crater_type in ("emplaced", "both") and self.emplaced:
            emp_tbl = self._xarray_to_table(self.to_xarray(self.emplaced))

        if obs_tbl is not None or emp_tbl is not None:
            store = self._get_counting_store(create=True)
            tv_clean = {k: float(v) for k, v in (time_variables or {}).items() if v is not None}
            store.save_interval(
                int(interval),
                observed=obs_tbl,
                emplaced=emp_tbl,
                time_variables=tv_clean,
            )

        save_args = {"interval": interval, **kwargs}
        super().save(**save_args)
        return

    def export(
        self,
        crater_type: Literal["observed", "emplaced", "both"] = "both",
        interval: int | None = None,
        driver: str = "SCC",
        ask_overwrite: bool | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Exports crater lists to a file.

        Parameters
        ----------
        crater_type : str, optional
            The type of craters to export. Options are "observed", "emplaced", and "both". Default is "observed".
        interval : int | None, optional
            |interval_export|
        driver : str, default='SCC'
            The export driver used to save. The valid drivers are given by the `valid_drivers` attribute of this object.
        ask_overwrite : bool, optional
            |ask_overwrite_methods|
        **kwargs : Any
            |kwargs|
        """
        # Check if the requested driver is a supported one for crater counts, and return silently if not.
        if driver.upper() not in self.valid_drivers:
            return

        # Temporarily set the ask_overwrite attribute for the duration of the export, but reset it to its original value afterwards.
        ask_overwrite_orig = self.ask_overwrite
        if ask_overwrite is not None:
            self.ask_overwrite = ask_overwrite
        if crater_type not in ["observed", "emplaced", "both"]:
            raise ValueError("crater_type must be 'observed', 'emplaced', or 'both")

        observed, emplaced = self.read_saved_output(interval=interval)
        if crater_type == "both":
            crater_types = ["observed", "emplaced"]
            crater_ds_list = [observed, emplaced]
        else:
            crater_types = [crater_type]
            if crater_type == "observed":
                crater_ds_list = [observed]
            elif crater_type == "emplaced":
                crater_ds_list = [emplaced]

        for crater_type, crater_ds in zip(crater_types, crater_ds_list, strict=True):
            if isinstance(crater_ds, dict):
                interval_numbers = list(crater_ds.keys())
            elif isinstance(crater_ds, xr.Dataset) and "interval" in crater_ds.coords:
                interval_numbers = crater_ds.interval.values
            else:
                if interval is None:
                    interval_numbers = [0]
                else:
                    interval_numbers = [interval]
            for interval in interval_numbers:
                if driver.upper() == "SCC":
                    # Fast columnar path: pass the xarray Dataset directly without materializing Crater objects
                    scc_craters = (
                        crater_ds.sel(interval=interval)
                        if (crater_ds is not None and "interval" in crater_ds.dims)
                        else (crater_ds if crater_ds is not None else [])
                    )
                    self.to_scc_file(
                        craters=scc_craters,
                        interval=interval,
                        crater_type=crater_type,
                        **kwargs,
                    )
                    continue
                if driver.upper() == "CSV" and crater_ds is not None:
                    csv_craters = crater_ds.sel(interval=interval) if "interval" in crater_ds.dims else crater_ds
                    self.to_csv_file(
                        craters=csv_craters,
                        interval=interval,
                        crater_type=crater_type,
                        **kwargs,
                    )
                    continue
                if driver.upper() in VECTOR_DRIVER_TO_EXTENSION_MAP and crater_ds is not None:
                    vec_craters = crater_ds.sel(interval=interval) if "interval" in crater_ds.dims else crater_ds
                    self.to_vector_file(
                        craters=vec_craters,
                        interval=interval,
                        crater_type=crater_type,
                        driver=driver,
                        **kwargs,
                    )
                    continue
                craters = self.Crater.from_xarray(crater_ds, interval=interval) if crater_ds is not None else []
                if driver.upper() in ["VTK", "VTP"] and crater_ds is not None:
                    self.to_vtk_file(
                        craters=craters,
                        interval=interval,
                        crater_type=crater_type,
                        **kwargs,
                    )

        self.ask_overwrite = ask_overwrite_orig
        return

    def plot(
        self,
        filename: str | Path | None = None,
        interval: int | None = None,
        observed_color: str | None = "white",
        observed_original_color: str | None = None,
        emplaced_color: str | None = None,
        plot_style: Literal["map", "hillshade", "sfd", "csfd", "dsfd", "rplot", "relative", "hartmann", "density_vs_time"] = "map",
        variable_name: str | None = None,
        cmap: str | None = None,
        label: str | None = None,
        scalebar: bool | None = None,
        colorbar: bool = True,
        show: bool = False,
        save: bool = True,
        ax: Axes | None = None,
        close_when_done: bool = True,
        minimum_plot_width: float | None = 800,
        surface: Surface | LocalSurface | None = None,
        **kwargs: Any,
    ) -> Axes:
        """
        Plot an image of the local region.

        Parameters
        ----------
        filename : str or Path, optional
            The name of the file to save the plot to. If None, a default name is generated in the default plot directory. Default is None.
        interval : int | None, optional
            The interval number to load the emplaced crater data from. If None, then all emplaced data currently saved to file is used. Default is None.
        observed_color : str | None, optional
            The color to use for observed craters using their measured properties. If None, observed craters will not be plotted. Default is "white".
        observed_original_color : str | None, optional
            The color to use for observed craters using their original properties. If None, observed craters will not be plotted. Default is None.
        emplaced_color : str | None, optional
            The color to use for emplaced craters. If None, emplaced craters will not be plotted. Default is None.
        plot_style : str, optional
            The style of the plot. Options are "map" and "hillshade". In "map" mode, the variable is displayed as a colored map. In "hillshade" mode, a hillshade image is generated using "face_elevation" data. If a different variable is passed to `variable`, then the hillshade will be overlayed with that variable's data. Default is "map".
        variable_name : str | None, optional
            The variable to plot. If None is provided then "face_elevation" is used in "map" mode.
        cmap : str, optional
            The colormap to use for the plot. If None, a default colormap will be used ("cividis" by default and "grey" when plot_style=="hillshade" and variable=="face_elevation").
        label : str | None, optional
            A label for the plot. If None, no label will be added.
        scalebar : bool, optional
            If True, a scalebar will be added to the plot. If None, a scalebar is added for local surfaces but not for global surfaces. Default is None.
        colorbar : bool, optional
            If True, a colorbar will be added to the plot when using "map" plot_style or "hillshade" with a variable overlay. Default is True.
        show : bool, optional
            If True, the plot will be displayed. Default is False.
        save : bool, optional
            If True, the plot will be saved to the default plot directory. Default is True.
        ax : matplotlib.axes.Axes, optional
            An existing Axes object to plot on. If None, a new figure and axes will be created.
        close_when_done : bool, optional
            If True, the figure will be closed after plotting. Default is True when save is True and show is False, and False otherwise.
        minimum_plot_width : float, optional
            Because the width of the plot is determined by the number of faces, small regions will generate small plots with labels that are hard to read. This parameter sets a lower limit to the width of the image that is generated by the plot. By default it is 800. Set to None to turn it off.
        surface : Surface | LocalSurface, optional
            The surface or local surface view to plot. If None, uses the associated surface property. Default is None.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        matplotlib.axes.Axes
            The Axes object created by the surface plot method, with crater counts plotted on top if specified.
        """
        import matplotlib.pyplot as plt

        from cratermaker.components.surface import LocalSurface
        from cratermaker.components.surface.hireslocal import HiResLocalSurface

        style_lower = plot_style.lower()
        if style_lower in ("sfd", "csfd", "dsfd", "rplot", "relative", "hartmann"):
            y_axis = "cumulative" if style_lower == "sfd" else style_lower
            return self.plot_sfd(
                y_axis=y_axis,
                interval=interval,
                filename=filename,
                title=label,
                show=show,
                save=save,
                ax=ax,
                close_when_done=close_when_done,
                **kwargs,
            )
        if style_lower == "density_vs_time":
            return self.plot_density_vs_time(
                filename=filename,
                title=label,
                show=show,
                save=save,
                ax=ax,
                close_when_done=close_when_done,
                **kwargs,
            )

        if close_when_done is None:
            close_when_done = save and not show

        if surface is None:
            surface = self.surface
            if isinstance(self.surface, HiResLocalSurface):
                superdomain = kwargs.pop("superdomain", False)
                if not superdomain and self.surface.local is not None:
                    surface = self.surface.local

        crs = surface.crs
        split_antimeridian = not isinstance(surface, LocalSurface)
        file_prefix = f"{self.surface.output_file_prefix}"

        # Handle the HiResLocal surface case where we may or may not be plotting the global surface
        file_prefix += f"_{self.output_file_prefix}"
        if variable_name is not None:
            file_prefix += f"_{variable_name}"
        if interval is not None:
            observed_intervals, emplaced_intervals = self.get_saved_interval_numbers()
            # Check if we are in the current interval, otherwise we have to read data from file.
            trigger_read = False
            if observed_intervals is not None and (len(observed_intervals) == 0 or observed_intervals[-1] == interval):
                observed = list(self.observed.values())
            else:
                observed = None
                trigger_read = True
            if emplaced_intervals is not None and (len(emplaced_intervals) == 0 or emplaced_intervals[-1] == interval):
                emplaced = self.emplaced
            else:
                emplaced = None
                trigger_read = True

            if trigger_read:
                observed_ds, emplaced_ds = self.read_saved_output(interval=interval)
                if observed is None and observed_ds:
                    interval = observed_ds.interval.values[-1]
                    observed = self.Crater.from_xarray(observed_ds, interval=interval)
                if emplaced is None and emplaced_ds:
                    emplaced_interval = emplaced.interval.values[-1]
                    if emplaced_interval == interval:
                        emplaced = self.Crater.from_xarray(emplaced_ds, interval=interval)
            if filename is None:
                filename = self.plot_dir / f"{file_prefix}{interval:06d}.{self.surface.output_image_file_extension}"
        else:
            observed = list(self.observed.values())
            emplaced = self.emplaced
            if filename is None:
                filename = self.plot_dir / f"{file_prefix}.{self.surface.output_image_file_extension}"

        ax = surface.plot(
            plot_style=plot_style,
            variable_name=variable_name,
            interval=interval,
            cmap=cmap,
            label=label,
            scalebar=scalebar,
            colorbar=colorbar,
            show=False,
            save=False,
            ax=ax,
            minimum_plot_width=minimum_plot_width,
            close_when_done=False,
            **kwargs,
        )

        xlim = ax.get_xlim()
        ylim = ax.get_ylim()

        if emplaced_color is not None and emplaced is not None and len(emplaced) > 0:
            gs = self.to_geoseries(
                craters=emplaced, use_measured_properties=False, split_antimeridian=split_antimeridian
            ).to_crs(crs)
            facecolor = kwargs.pop("facecolor", "none")
            edgecolor = emplaced_color
            linewidth = kwargs.pop("linewidth", 0.1)
            linestyle = kwargs.pop("linestyle", "solid")
            ax = gs.plot(
                ax=ax, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle, autolim=False, zorder=100
            )
        if observed_original_color is not None and observed is not None and len(observed) > 0:
            gs = self.to_geoseries(
                craters=observed, use_measured_properties=False, split_antimeridian=split_antimeridian
            ).to_crs(crs)
            facecolor = kwargs.pop("facecolor", "none")
            edgecolor = observed_original_color
            linewidth = kwargs.pop("linewidth", 0.1)
            linestyle = kwargs.pop("linestyle", ":")
            ax = gs.plot(
                ax=ax, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle, autolim=False, zorder=200
            )

        if observed_color is not None and observed is not None and len(observed) > 0:
            gs = self.to_geoseries(
                craters=observed, use_measured_properties=True, split_antimeridian=split_antimeridian
            ).to_crs(crs)
            facecolor = kwargs.pop("facecolor", "none")
            edgecolor = observed_color
            linewidth = kwargs.pop("linewidth", 0.1)
            linestyle = kwargs.pop("linestyle", "solid")
            ax = gs.plot(
                ax=ax, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle, autolim=False, zorder=300
            )

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)

        if save:
            Path(filename).parent.mkdir(parents=True, exist_ok=True)
            plt.savefig(filename, dpi=ax.figure.get_dpi())
        if show:
            plt.show()
        if close_when_done and (save or show):
            plt.close()
        return ax

    @staticmethod
    def _extract_diameters_from_columns(cols: dict[str, Any], use_measured_properties: bool = True) -> NDArray[np.float64]:
        """Extract crater diameters in meters from a columnar Parquet dict or xarray Dataset."""
        if not cols:
            return np.empty(0, dtype=np.float64)
        keys = set(cols.keys()) if isinstance(cols, dict) else set(cols.data_vars)

        def _arr(name: str) -> NDArray[np.float64]:
            v = cols[name]
            return np.asarray(v.values if hasattr(v, "values") else v, dtype=np.float64).ravel()

        if "radius" in keys:
            d0 = 2.0 * _arr("radius")
        elif "diameter" in keys:
            d0 = _arr("diameter")
        elif "semimajor_axis" in keys:
            d0 = 2.0 * _arr("semimajor_axis")
        else:
            return np.empty(0, dtype=np.float64)

        if use_measured_properties:
            if "measured_radius" in keys:
                dm = 2.0 * _arr("measured_radius")
                d0 = np.where(np.isnan(dm), d0, dm)
            elif "measured_diameter" in keys:
                dm = _arr("measured_diameter")
                d0 = np.where(np.isnan(dm), d0, dm)
            elif "measured_semimajor_axis" in keys:
                dm = 2.0 * _arr("measured_semimajor_axis")
                d0 = np.where(np.isnan(dm), d0, dm)
        return d0

    @property
    def counting_area(self) -> float:
        """Effective crater counting area in m^2 (local region for HiResLocalSurface unless count_superdomain=True)."""
        if (
            not self.count_superdomain
            and hasattr(self.surface, "local")
            and self.surface.local is not None
            and hasattr(self.surface.local, "area")
        ):
            return float(self.surface.local.area)
        return float(self.surface.area)

    @property
    def completeness_diameter(self) -> float:
        """Estimated mesh-tagging completeness diameter in meters based on finest face area and ``_MIN_FACE_FOR_COUNTING``."""
        surf = (
            self.surface.local
            if (not self.count_superdomain and hasattr(self.surface, "local") and self.surface.local is not None)
            else self.surface
        )
        min_face_area = float(np.min(surf.face_area))
        return float(2.0 * np.sqrt(_MIN_FACE_FOR_COUNTING * min_face_area / np.pi))

    def _filter_to_counting_region(
        self,
        diameters: NDArray[np.float64],
        lons: NDArray[np.float64] | None,
        lats: NDArray[np.float64] | None,
    ) -> NDArray[np.float64]:
        """Filter crater diameters to the local counting region for HiResLocalSurface when not counting superdomain."""
        if (
            self.count_superdomain
            or lons is None
            or lats is None
            or not (hasattr(self.surface, "local_radius") and hasattr(self.surface, "local_location"))
        ):
            return diameters
        if diameters.size == 0:
            return diameters
        dists = np.asarray(
            self.surface.compute_distances(
                reference_location=self.surface.local_location,
                locations=np.column_stack((lons, lats)),
            ),
            dtype=np.float64,
        )
        return diameters[dists <= float(self.surface.local_radius)]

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

        def _apply_bounds(arr: NDArray[np.float64]) -> NDArray[np.float64]:
            arr = arr[np.isfinite(arr) & (arr > 0.0)]
            if d_min is not None:
                arr = arr[arr >= d_min]
            if d_max is not None:
                arr = arr[arr <= d_max]
            return arr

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
                _, cols = store.load_observed(int(target))
                return _apply_bounds(self._extract_diameters_from_columns(cols, use_measured_properties=use_measured_properties))

            obs_ds, _ = self.read_saved_output(interval=interval if interval is not None else -1)
            if isinstance(obs_ds, xr.Dataset) and len(obs_ds.data_vars) > 0:
                ds0 = obs_ds.isel(interval=-1) if "interval" in obs_ds.dims else obs_ds
                return _apply_bounds(self._extract_diameters_from_columns(ds0, use_measured_properties=use_measured_properties))
            return np.empty(0, dtype=np.float64)

        # crater_type == "emplaced"
        chunks: list[NDArray[np.float64]] = []
        if self._has_parquet_store():
            store = self._get_counting_store(create=False)
            _, emp_ivs = store.get_saved_interval_numbers()
            if emp_ivs:
                if interval is None:
                    target_ivs = emp_ivs if cumulative_emplaced else [emp_ivs[-1]]
                else:
                    target = emp_ivs[interval] if interval < 0 else interval
                    target_ivs = [iv for iv in emp_ivs if iv <= target] if cumulative_emplaced else ([target] if target in emp_ivs else [])
                for iv in target_ivs:
                    _, cols = store.load_emplaced(int(iv))
                    if not cols:
                        continue
                    ed = self._extract_diameters_from_columns(cols, use_measured_properties=False)
                    mask = np.isfinite(ed) & (ed > 0.0)
                    if d_min is not None:
                        mask &= ed >= d_min
                    if d_max is not None:
                        mask &= ed <= d_max
                    if not np.any(mask):
                        continue
                    lons = np.asarray(cols["longitude"], dtype=np.float64)[mask] if "longitude" in cols else None
                    lats = np.asarray(cols["latitude"], dtype=np.float64)[mask] if "latitude" in cols else None
                    chunks.append(self._filter_to_counting_region(ed[mask], lons, lats))
            if interval is None and self.emplaced and not (emp_ivs and len(self.emplaced) == 0):
                # Include unsaved in-memory emplaced craters if not yet written to the store
                pass
        elif self.emplaced:
            ed = np.fromiter((c.diameter for c in self.emplaced), dtype=np.float64, count=len(self.emplaced))
            lons = np.fromiter((c.location[0] for c in self.emplaced), dtype=np.float64, count=len(self.emplaced))
            lats = np.fromiter((c.location[1] for c in self.emplaced), dtype=np.float64, count=len(self.emplaced))
            chunks.append(self._filter_to_counting_region(_apply_bounds(ed), lons[np.isfinite(ed) & (ed > 0.0)], lats[np.isfinite(ed) & (ed > 0.0)]))

        if not chunks:
            return np.empty(0, dtype=np.float64)
        return _apply_bounds(np.concatenate(chunks))

    def to_craterstats(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        interval: int | None = None,
        use_measured_properties: bool = True,
        d_min: float | None = None,
        d_max: float | None = None,
    ) -> Any:
        """
        Convert crater counts directly to a ``craterstats.Cratercount`` instance (km / km^2 units).

        Returns
        -------
        craterstats.Cratercount
        """
        import craterstats as cst

        diam_km = (
            self.get_diameters(
                crater_type=crater_type,
                interval=interval,
                use_measured_properties=use_measured_properties,
                d_min=d_min,
                d_max=d_max,
            )
            * 1e-3
        )
        cc = cst.Cratercount()
        cc.area = self.counting_area * 1e-6
        cc.diam = diam_km
        cc.fraction = np.ones_like(diam_km, dtype=np.float64)
        cc.prebinned = False
        cc.buffered = False
        cc.filename = f"{crater_type}{interval:06d}" if interval is not None else crater_type
        return cc

    def sfd_plot(
        self,
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        interval: int | None = None,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        production: Production | None = None,
        elapsed_n1: float | None = None,
        time_start: float | None = None,
        time_end: float = 0.0,
        d_min: float | None = None,
        d_max: float | None = None,
        palette: dict[str, str] | None = None,
    ) -> SFDPlot:
        """
        Create a composable, axis-validated :py:class:`~cratermaker.utils.plotting_utils.SFDPlot` bound to this Counting model.

        Declare ``y_axis`` and ``x_axis`` upfront, then add/compare elements fluently via
        ``.add_observed()``, ``.add_emplaced()``, ``.add_expected()``, ``.add_equilibrium()``,
        ``.add_saturation()``, ``.add_completeness()``, and ``.finalize()``. Access ``.fig`` and
        ``.ax`` at any point for direct Matplotlib customization.

        Examples
        --------
        >>> p = counting.sfd_plot(y_axis="relative", units="auto", interval=354)
        >>> p.add_observed("sash").add_observed("binned").add_equilibrium().finalize()
        >>> p.ax.set_title("Custom R-plot")
        """
        from cratermaker.utils.plotting_utils import SFDPlot

        return SFDPlot(
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            palette=palette,
            counting=self,
            interval=interval,
            production=production,
            elapsed_n1=elapsed_n1,
            d_min=d_min,
            d_max=d_max,
        )

    def plot_sfd(
        self,
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        interval: int | None = None,
        *,
        observed: bool | str | list[str] = True,
        emplaced: bool | str | list[str] = False,
        expected: bool = True,
        equilibrium: bool | str | float = True,
        saturation: bool = True,
        completeness: bool | float = False,
        isochrons: ArrayLike | None = None,
        errors: bool | str = "gamma_log",
        binning: str | None = None,
        use_measured_properties: bool = True,
        cumulative_emplaced: bool = True,
        production: Production | None = None,
        elapsed_n1: float | None = None,
        time_start: float | None = None,
        time_end: float = 0.0,
        d_min: float | None = None,
        d_max: float | None = None,
        inline_labels: bool = False,
        legend: bool = True,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = True,
        ax: Axes | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
        return_plot: bool = False,
        observed_kwargs: dict[str, Any] | None = None,
        emplaced_kwargs: dict[str, Any] | None = None,
        expected_kwargs: dict[str, Any] | None = None,
        equilibrium_kwargs: dict[str, Any] | None = None,
        saturation_kwargs: dict[str, Any] | None = None,
        **kwargs: Any,
    ) -> Axes | SFDPlot:
        """
        Generate a single-panel crater Size-Frequency Distribution (SFD) plot.

        Defaults to the Bell & Robbins (2026) [#]_ cumulative step function with exact Gamma 1-sigma
        log-error band and natural length ticks (``100 m``, ``1 km``). Pass a list of methods to
        ``observed`` or ``emplaced`` (e.g. ``observed=["sash", "binned", "kde"]``) to compare
        multiple estimators on the same axes.

        Parameters
        ----------
        y_axis : {"cumulative", "differential", "relative", "hartmann"}, default="cumulative"
            Y-axis SFD presentation (aliases ``"csfd"``, ``"dsfd"``, ``"rplot"`` also accepted).
        x_axis : {"diameter", "radius"}, default="diameter"
            X-axis size variable.
        units : {"auto", "m", "km"}, default="auto"
            Length/area unit system. ``"auto"`` uses natural length ticks (``100 m``, ``1 km``) and km-based densities.
        interval : int, optional
            Saved interval to plot. If None, uses the current state / latest saved interval.
        observed : bool, str, or list of str, default=True
            Observed crater estimator(s) to plot. ``True`` uses the presentation default (``"step"`` for cumulative,
            ``"sash"`` for differential/relative, ``"binned"`` for hartmann). Pass a string or list of strings to
            select or compare specific estimators.
        emplaced : bool, str, or list of str, default=False
            Emplaced crater estimator(s) to plot.
        expected : bool, default=True
            Plot the expected production curve if ``production`` is supplied.
        equilibrium : bool, str, or float, default=True
            Plot an equilibrium reference curve (``True`` -> ``"minton2019"``, or ``"trask1966"``, ``"hartmann1984"``, or float ``f_geom``).
        saturation : bool, default=True
            Plot Melosh (1989) [#]_ geometric saturation (automatically skipped on R-plots unless explicitly customized).
        completeness : bool or float, default=False
            Plot a vertical completeness line (``True`` uses ``self.completeness_diameter``, or pass a diameter in meters).
        isochrons : array-like of float, optional
            Ages in My at which to draw faint production isochrons (requires ``production``).
        errors : bool or str, default="gamma_log"
            Uncertainty estimator (``"gamma_log"``, ``"gamma_linear"``, ``"sqrt"``, or ``False``).
        return_plot : bool, default=False
            If True, return the :py:class:`~cratermaker.utils.plotting_utils.SFDPlot` object (with ``.fig`` and ``.ax``)
            instead of only ``Axes``.

        Returns
        -------
        matplotlib.axes.Axes or SFDPlot

        References
        ----------
        .. [#] Bell, S.W., Robbins, S.J., 2026. The theory of cratering statistics: Significant improvements to existing methods for ages, slopes, and plots. ESS Open Archive. `doi:10.22541/essoar.15003583/v1 <https://doi.org/10.22541/essoar.15003583/v1>`_
        .. [#] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`_
        """
        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None

        p = self.sfd_plot(
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            interval=interval,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            production=production,
            elapsed_n1=elapsed_n1,
            time_start=time_start,
            time_end=time_end,
            d_min=d_min,
            d_max=d_max,
            palette=palette,
        )

        show_err = bool(errors)
        err_meth = "gamma_log" if errors is True else (errors if isinstance(errors, str) else None)

        def _normalize_methods(spec: bool | str | list[str]) -> list[str]:
            if spec is False or spec is None:
                return []
            if spec is True:
                return ["auto"]
            if isinstance(spec, str):
                return [spec]
            return list(spec)

        obs_kw = dict(observed_kwargs or {})
        for meth in _normalize_methods(observed):
            p.add_observed(
                method=meth,
                use_measured_properties=use_measured_properties,
                binning=binning,
                error_method=err_meth,
                show_errors=show_err,
                **obs_kw,
            )

        emp_kw = dict(emplaced_kwargs or {})
        for meth in _normalize_methods(emplaced):
            p.add_emplaced(
                method=meth,
                cumulative_emplaced=cumulative_emplaced,
                binning=binning,
                error_method=err_meth,
                **emp_kw,
            )

        if expected and production is not None:
            p.add_expected(
                production=production,
                elapsed_n1=elapsed_n1,
                time_start=time_start,
                time_end=time_end,
                **(expected_kwargs or {}),
            )

        if isochrons is not None and production is not None:
            p.add_isochrons(ages_my=isochrons, production=production)

        if equilibrium is not False and equilibrium is not None:
            eq_model = "minton2019" if equilibrium is True else equilibrium
            p.add_equilibrium(model=eq_model, inline_label=inline_labels, **(equilibrium_kwargs or {}))

        if saturation and (p.y_axis != "relative" or saturation_kwargs):
            p.add_saturation(inline_label=inline_labels, **(saturation_kwargs or {}))

        if completeness is not False and completeness is not None:
            comp_d = self.completeness_diameter if completeness is True else float(completeness)
            p.add_completeness(diameter_m=comp_d)

        p.finalize(xlim=xlim, ylim=ylim, legend=legend, title=title)

        if save and ax is None:
            if filename is None:
                iv_suffix = f"{interval:06d}" if interval is not None else ""
                filename = self.plot_dir / f"{self.output_file_prefix}_sfd_{p.y_axis}{iv_suffix}.{self.output_image_file_extension}"
            p.save(filename, dpi=dpi)
        if show and ax is None:
            p.show()
        if close_when_done:
            p.close()

        return p if return_plot else p.ax

    def time_series_plot(
        self,
        x_axis: Literal["elapsed_time", "time", "elapsed_n1", "interval"] = "elapsed_time",
        y_axis: Literal["cumulative", "neq1", "count"] = "cumulative",
        *,
        time_units: Literal["Gy", "My"] = "Gy",
        density_units: Literal["km", "m"] = "km",
        d_ref: float | None = None,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (7.2, 4.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ) -> TimeSeriesPlot:
        """Create a composable :py:class:`~cratermaker.utils.plotting_utils.TimeSeriesPlot` for crater density evolution."""
        from cratermaker.utils.plotting_utils import TimeSeriesPlot

        return TimeSeriesPlot(
            x_axis=x_axis,
            y_axis=y_axis,
            time_units=time_units,
            density_units=density_units,
            d_ref_m=d_ref if d_ref is not None else self.completeness_diameter,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            palette=palette,
        )

    def plot_density_vs_time(
        self,
        d_ref: float | None = None,
        *,
        y_axis: Literal["cumulative", "neq1", "count"] = "neq1",
        x_axis: Literal["elapsed_time", "time", "elapsed_n1", "interval"] = "elapsed_time",
        time_units: Literal["Gy", "My"] = "Gy",
        density_units: Literal["km", "m"] = "km",
        intervals: list[int] | None = None,
        current_interval: int | None = None,
        equilibrium: bool | str | float = True,
        use_measured_properties: bool = True,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        legend: bool = True,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = True,
        ax: Axes | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (7.2, 4.4),
        dpi: int = 150,
        return_plot: bool = False,
        **kwargs: Any,
    ) -> Axes | TimeSeriesPlot:
        """
        Plot observed crater density (or equilibrium coefficient ``n_eq,1``) versus time across saved intervals.

        Parameters
        ----------
        d_ref : float, optional
            Threshold crater diameter in meters. Defaults to ``self.completeness_diameter``.
        y_axis : {"cumulative", "neq1", "count"}, default="neq1"
            Y-axis quantity: ``"cumulative"`` (``N(>d_ref)``), ``"neq1"`` (``n_>r * r^2``), or ``"count"``.
        x_axis : {"elapsed_time", "time", "elapsed_n1", "interval"}, default="elapsed_time"
            X-axis time coordinate.
        current_interval : int, optional
            Highlight a specific interval with a vertical marker (useful in animations).
        equilibrium : bool, str, or float, default=True
            Show a horizontal equilibrium reference line (when ``y_axis`` is ``"neq1"`` or ``"cumulative"``).
        return_plot : bool, default=False
            If True, return the :py:class:`~cratermaker.utils.plotting_utils.TimeSeriesPlot` object.
        """
        from cratermaker.utils.sfd_utils import EQUILIBRIUM_MODELS

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None

        d_thresh = float(d_ref) if d_ref is not None else self.completeness_diameter
        area_m2 = self.counting_area
        tda, _ = self.get_time_variables()
        if tda.size == 0:
            obs_ivs, _ = self.get_saved_interval_numbers()
            ivs = list(obs_ivs or [])
            x_vals = np.asarray(ivs, dtype=np.float64)
        else:
            ivs = [int(v) for v in np.asarray(tda.values).ravel()]
            if intervals is not None:
                iv_set = set(intervals)
                keep = [i for i, iv in enumerate(ivs) if iv in iv_set]
                ivs = [ivs[i] for i in keep]
                tda = tda.isel(interval=keep)
            if x_axis == "interval" or x_axis not in tda.coords:
                x_vals = np.asarray(ivs, dtype=np.float64)
            else:
                x_vals = np.asarray(tda.coords[x_axis].values, dtype=np.float64)
                if x_axis in ("elapsed_time", "time") and time_units == "Gy":
                    x_vals = x_vals * 1e-3

        counts = np.zeros(len(ivs), dtype=np.float64)
        for i, iv in enumerate(ivs):
            ds = self.get_diameters("observed", interval=iv, use_measured_properties=use_measured_properties, d_min=d_thresh)
            counts[i] = float(ds.size)

        if y_axis == "count":
            y_vals = counts
        elif y_axis == "neq1":
            y_vals = (counts / area_m2) * ((0.5 * d_thresh) ** 2)
        else:
            area_u = area_m2 * (1e-6 if density_units == "km" else 1.0)
            y_vals = counts / area_u

        p = self.time_series_plot(
            x_axis=x_axis,
            y_axis=y_axis,
            time_units=time_units,
            density_units=density_units,
            d_ref=d_thresh,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
        )
        p.add_series(x_vals, y_vals, label="Observed")

        if equilibrium is not False and equilibrium is not None and y_axis in ("neq1", "cumulative"):
            if equilibrium is True:
                f_geom, eq_lbl = EQUILIBRIUM_MODELS["minton2019"]
            elif isinstance(equilibrium, str):
                f_geom, eq_lbl = EQUILIBRIUM_MODELS[equilibrium.strip().lower()]
            else:
                f_geom = float(equilibrium)
                eq_lbl = f"Equilibrium ({100.0 * f_geom:.2g}% geom. sat.)"
            eq_val = (0.385 * f_geom) if y_axis == "neq1" else (1.54 * f_geom * ((d_thresh * (1e-3 if density_units == "km" else 1.0)) ** -2))
            p.add_equilibrium(eq_val, label=eq_lbl)

        if current_interval is not None and current_interval in ivs:
            idx = ivs.index(current_interval)
            p.add_current_marker(float(x_vals[idx]), float(y_vals[idx]))

        p.finalize(xlim=xlim, ylim=ylim, legend=legend, title=title)

        if save and ax is None:
            if filename is None:
                filename = self.plot_dir / f"{self.output_file_prefix}_density_vs_time.{self.output_image_file_extension}"
            p.save(filename, dpi=dpi)
        if show and ax is None:
            p.show()
        if close_when_done:
            p.close()

        return p if return_plot else p.ax

    def pyvista_plotter(
        self,
        crater_type: Literal["observed", "emplaced", "both"] = "both",
        interval: int | None = None,
        enable_interactive: bool = True,
        crater_color: str | tuple[str] = ("white", "red"),
        crater_style: Literal["rings", "points", "impacts", "spheres"] = "rings",
        surface: Surface | LocalSurface | None = None,
        plotter: pyvista.Plotter | None = None,
        theme: str | None = "cratermaker",
        transparent_background: bool | None = None,
        crater_size_scale_factor: FloatLike = 1.0,
        local_region_color: str = "cyan",
        **kwargs: Any,
    ) -> pyvista.Plotter:
        """
        Passes through to the surface pyvista_plotter method and adds crater counts to it.

        When enable_interactive is True (the default), this will add all saved crater data (observed and emplaced) with all plot styles (rings, points, and impacts) and allow them to be activated by key presses. If False, this will only plot one set of data with one style.

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced", "both"] | list[Crater], optional
            This is only used if enable_interactive is False, in which case it controls which crater data will be plotted. Default is "both".
        interval : int, optional
            The interval number to load the emplaced crater data from. if None, then all emplaced data currently saved to file is used. Default is None.
        enable_interactive : bool, optional
            If True, enables key events to toggle the visibility of all saved crater count types (observed and emplaced) with all styles (rings, points, and impacts), which are activated by keypresses ("c" for observed craters, and "t" for emplaced craters), and all are not visible on initialization. If False, only one set of data is plotted, and is visible on initialization.
        crater_color : str or tuple of str, optional
            The color to use for the plots. When used with enable_interactive or when craters is set to "both", this is a tuple where the first element is the color of observed craters and the second is the color of emplaced craters. Default is ("white", "red").
        crater_style : Literal["rings", "points", "impacts", "spheres"], optional
            Only used when enable_interactive is False. Sets the style of the mesh. Options are "rings", which creates polyline circles over the rim of each crater, "points" which creates a small sphere at the center of each crater, and "impacts" which places a point above the floor of the center of the crater and "spheres" which creates spheres with radius equal to the projectile radius at the location of each crater. Default is "rings".
        surface : Surface | LocalSurface, optional
            The surface or local surface view to be displayed. If None, uses the associated surface property
        plotter : pyvista.Plotter, optional
            An existing pyvista Plotter to add the crater counts to. If None, a new Plotter will be created by the surface pyvista_plotter method. Default is None.
        theme : str, optional
            The PyVista plot theme to use. If None, the default PyVista theme will be used. Default is "cratermaker".
        transparent_background : bool, optional
            If True, the background of the plot will be transparent. Default is None, which will use the default background setting for the chosen plot theme.
        crater_size_scale_factor : FloatLike, optional
            A factor to scale the size of the craters in "point", "impacts", or "spheres" styles. Default is 1.0.
        local_region_color : str, optional
            The color of the outline of the local region of a |HiResLocalSurface|, drawn when the superdomain is shown
            (``superdomain=True``) and enable_interactive is True, and toggled by the "o" key (not visible on initialization).
            Default is "cyan".
        **kwargs : Any
            |kwargs|

        Returns
        -------
        plotter : pyvista.Plotter
            The pyvista plotter with the crater counts added.

        """
        from cratermaker.constants import PYVISTA_ADD_MESH_KWARGS
        from cratermaker.utils.visualization_utils import toggle_pyvista_actor, update_pyvista_help_message

        def _draw_craters(craters, crater_color, name, crater_style, use_measured_properties, **kwargs):
            add_mesh_kwargs = {k: v for k, v in kwargs.items() if k in PYVISTA_ADD_MESH_KWARGS}
            add_mesh_kwargs = {"color": crater_color, **add_mesh_kwargs}
            if crater_style == "rings":
                add_mesh_kwargs = {**add_mesh_kwargs, "line_width": 2}
                point_size = 1
            elif crater_style == "points":
                add_mesh_kwargs["render_points_as_spheres"] = True
                add_mesh_kwargs["style"] = "points_gaussian"
                add_mesh_kwargs["emissive"] = True
                point_size = 1
                size_scale = np.array([crater_size_scale_factor * surface.face_size[c.face_index] for c in craters])
            elif crater_style == "impacts":
                add_mesh_kwargs["render_points_as_spheres"] = False
                add_mesh_kwargs["style"] = "points_gaussian"
                add_mesh_kwargs["emissive"] = True
                add_mesh_kwargs["pbr"] = True
                size_scale = np.array([crater_size_scale_factor * c.floor_radius for c in craters])
                point_size = 1
            elif crater_style == "spheres":
                add_mesh_kwargs["render_points_as_spheres"] = True
                add_mesh_kwargs["style"] = "points_gaussian"
                add_mesh_kwargs["pbr"] = True
                point_size = 1
                size_scale = np.array([crater_size_scale_factor * c.projectile_radius for c in craters])
            mesh = self.to_vtk_mesh(
                craters=craters,
                use_measured_properties=use_measured_properties,
                crater_style=crater_style,
                crater_size_scale_factor=crater_size_scale_factor,
                **kwargs,
            )
            import pyvista

            pdata = pyvista.PolyData(mesh)
            if crater_style in ["points", "impacts", "spheres"]:
                pdata["size_scale"] = size_scale
            actor_name = f"{name}_{crater_style}"
            actor = plotter.add_mesh(pdata, name=actor_name, point_size=point_size, **add_mesh_kwargs)
            if crater_style in ["points", "impacts", "spheres"]:
                actor.mapper.scale_array = "size_scale"
            return actor

        def update_crater_style(plotter, actor_list):
            inext = 0
            for i, actor in enumerate(actor_list):
                if actor.GetVisibility():
                    actor.SetVisibility(False)
                    inext = i + 1
                    break
            if inext < len(actor_list):
                actor_list[inext].SetVisibility(True)
            plotter.update()
            return

        new_plotter = plotter is None
        surface = self.surface
        plotter = surface.pyvista_plotter(
            enable_interactive=enable_interactive,
            plotter=plotter,
            interval=interval,
            theme=theme,
            transparent_background=transparent_background,
            **kwargs,
        )
        valid_crater_styles = ["rings", "points", "impacts", "spheres"]
        if not enable_interactive:
            crater_style = crater_style.lower()
            if crater_style not in valid_crater_styles:
                raise ValueError(f"Invalid crater_style: {crater_style}. Must be one of {valid_crater_styles}.")

        if interval is None:
            interval = -1

        if isinstance(crater_color, str):
            crater_color = [crater_color]
        elif not isinstance(crater_color, (tuple, list)) or (crater_type == "both" and len(crater_color) != 2):
            raise ValueError(
                "crater_color must be a tuple with the first element the color of observed craters and the second the color of emplaced craters."
            )

        if isinstance(crater_type, str):
            if crater_type not in ["observed", "emplaced", "both"]:
                raise ValueError("crater_type must be 'observed', 'emplaced', 'both', or a list of Crater objects")
            if interval == -1:
                observed = list(self.observed.values()) or None
                emplaced = self.emplaced or None
            else:
                observed, emplaced = self.read_saved_output(interval=interval)
                if observed is not None and len(observed) > 0:
                    observed = self.Crater.from_xarray(observed)
                else:
                    observed = None
                if emplaced is not None and len(emplaced) > 0:
                    emplaced = self.Crater.from_xarray(emplaced)
                else:
                    emplaced = None
            if crater_type == "both":
                craterlistlist = [observed, emplaced]
                namelist = ["observed", "emplaced"]
                measured = [True, False]
                toggle = ["c", "t"]
            elif crater_type == "observed":
                craterlistlist = [observed]
                namelist = ["observed"]
                measured = [True]
                toggle = ["c"]
                crater_color = [crater_color[0]]
            elif crater_type == "emplaced":
                craterlistlist = [emplaced]
                namelist = ["emplaced"]
                measured = [False]
                toggle = ["t"]
                crater_color = [crater_color[-1]]

        if enable_interactive:
            styles = valid_crater_styles
        else:
            styles = [crater_style]

        for name, craters, use_measured_properties, col, key in zip(
            namelist, craterlistlist, measured, crater_color, toggle, strict=True
        ):
            if not craters:
                continue
            actor_list = []
            for crater_style in styles:
                actor = _draw_craters(craters, col, name, crater_style, use_measured_properties, **kwargs)

                if enable_interactive:
                    actor.SetVisibility(False)
                    actor_list.append(actor)
            if enable_interactive and new_plotter:
                new_message = f"{key} Toggle {name} craters"
                plotter = update_pyvista_help_message(plotter, new_message=new_message)
                plotter.add_key_event(key, lambda plotter=plotter, actor_list=actor_list: update_crater_style(plotter, actor_list))

        # When the superdomain of a hireslocal surface is shown, the outline of the local region (where the superdomain begins)
        local_radius = getattr(surface, "local_radius", None)
        if enable_interactive and kwargs.get("superdomain", False) and local_radius is not None:
            from pyproj import Geod

            n = _ring_vertex_count(local_radius, surface)
            lon0, lat0 = surface.local_location
            bearings = np.linspace(0.0, 360.0, n)
            geod = Geod(a=surface.radius, b=surface.radius)
            ring_lon, ring_lat, _ = geod.fwd(np.full(n, lon0), np.full(n, lat0), bearings, np.full(n, local_radius))
            import pyvista

            outline = pyvista.PolyData(_ring_polydata([np.column_stack([ring_lon, ring_lat])], surface))
            actor = plotter.add_mesh(outline, name="local_region", color=local_region_color, line_width=2)
            actor.SetVisibility(False)
            if new_plotter:
                plotter = update_pyvista_help_message(plotter, new_message="o Toggle local region outline")
                plotter.add_key_event("o", lambda plotter=plotter, actor=actor: toggle_pyvista_actor(plotter, actor))

        return plotter

    def to_geoseries(
        self,
        craters: list[Crater] | None = None,
        use_measured_properties: bool = True,
        split_antimeridian: bool = False,
        **kwargs: Any,
    ) -> GeoSeries:
        if craters is None:
            craters = [c for _, c in self.observed.items()]
        surface = self.surface
        crater_gs = []
        for crater in tqdm(
            craters,
            total=len(craters),
            desc="Converting craters to GeoSeries polygons",
            unit="crater",
            position=0,
            leave=False,
        ):
            crater_gs.append(
                crater.to_geoseries(
                    surface=surface, split_antimeridian=split_antimeridian, use_measured_properties=use_measured_properties
                )
            )
        import pandas as pd

        return pd.concat(crater_gs)

    def _validate_export_args(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        interval: int | None = None,
        craters: list[Crater] | dict[int, Any] | xr.Dataset | None = None,
    ) -> list[Crater]:
        if crater_type not in ["observed", "emplaced"]:
            raise ValueError("crater_type must be 'observed' or 'emplaced'")
        if craters is None:
            craters = getattr(self, crater_type)
        if isinstance(craters, dict):
            if not craters:
                return []
            first_val = next(iter(craters.values()))
            if isinstance(first_val, xr.Dataset):
                craters = craters.get(interval, [])
            else:
                return list(craters.values())

        if isinstance(craters, xr.Dataset):
            craters = self.Crater.from_xarray(craters, interval=interval)
        elif isinstance(craters, list):
            if not all(isinstance(c, Crater) for c in craters):
                raise TypeError("All elements of the craters list must be Crater objects.")
        else:
            raise TypeError(f"Unrecognized type for craters: {type(craters)}")

        return craters

    def to_vector_file(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        craters: xr.Dataset | list[Crater] | dict[int, Crater] | None = None,
        interval: int | None = None,
        driver: str = "GPKG",
        use_measured_properties: bool = True,
        output_file: str | Path | None = None,
        n_vertices: int = 36,
        **kwargs,
    ) -> None:
        """
        Export the crater data as rim polygons with attributes to a vector file (GPKG, ESRI Shapefile, etc.).

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced"], optional
            The name of the crater dataset to export, either "observed" or "emplaced". Default is "observed".
        craters : xr.Dataset | list[Crater] | dict[int, Crater] | None, optional
            The crater data to export. Can be provided as an xarray Dataset, a list of Crater objects, or a dictionary
            mapping crater IDs (or interval numbers) to Crater objects / Datasets. If None, uses ``self.observed`` or
            ``self.emplaced``. Default is None.
        interval : int | None, optional
            |interval_export|
        driver : str, optional
            The OGR/GeoPandas vector driver to use (e.g. ``'GPKG'``, ``'ESRI Shapefile'``, ``'GeoJSON'``). Default is ``'GPKG'``.
        use_measured_properties : bool, optional
            If True, use measured crater radius and location when available; otherwise use initial emplacement values.
            Default is True.
        output_file : str | Path | None, optional
            Explicit output file path. If None, writes to ``self.export_dir``.
        n_vertices : int, optional
            Number of vertices per crater rim polygon. Default is 36.
        **kwargs : Any
            Additional keyword arguments passed to ``GeoDataFrame.to_file``.
        """
        import geopandas as gpd
        import pandas as pd
        from shapely.geometry import Polygon

        from cratermaker.components.crater import _convert_tuple_vars
        from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP

        def shp_key_fix(columns: list[str]) -> dict[str, str]:
            """Map column names to unique <=10-character uppercase ESRI Shapefile field names."""
            alt_names = {
                "projectile_": "proj",
                "morphology_": "morph",
                "diameter": "diam",
                "longitude": "lon",
                "latitude": "lat",
                "density": "dens",
                "velocity": "vel",
                "direction": "dir",
                "location": "loc",
                "angle": "ang",
                "transient_": "tr",
                "semimajor_axis": "a",
                "semiminor_axis": "b",
                "orientation": "orient",
                "measured_": "meas",
                "degradation_state": "kdeg",
            }
            used: set[str] = set()
            mapping: dict[str, str] = {}
            for col in columns:
                key = col
                for long, short in alt_names.items():
                    if long in key:
                        key = key.replace(long, short)
                base = key[:10].upper()
                cand = base
                suffix = 1
                while cand in used:
                    s = str(suffix)
                    cand = f"{base[: 10 - len(s)]}{s}"
                    suffix += 1
                used.add(cand)
                mapping[col] = cand
            return mapping

        if driver.upper() == "SHP":
            driver = "ESRI Shapefile"
        if driver.upper() not in VECTOR_DRIVER_TO_EXTENSION_MAP:
            raise ValueError(f"Cannot infer file extension from driver {driver}.")
        file_extension = VECTOR_DRIVER_TO_EXTENSION_MAP[driver.upper()]
        format_has_layers = file_extension != "shp"

        if interval is None:
            interval = 0

        surface = self.surface
        self.export_dir.mkdir(parents=True, exist_ok=True)

        # Build attributes DataFrame and (lon, lat, radius) arrays without unnecessary Crater materialization
        if isinstance(craters, xr.Dataset):
            ds = craters.sel(interval=interval) if "interval" in craters.dims else craters
            if "id" in ds.dims and ds.sizes["id"] > 0:
                attrs_df = ds.to_dataframe().reset_index()
                drop_cols = [c for c in ("interval", "isring", "parent") if c in attrs_df.columns]
                if drop_cols:
                    attrs_df = attrs_df.drop(columns=drop_cols)
                loc_lon = np.asarray(ds["longitude"].values, dtype=np.float64)
                loc_lat = np.asarray(ds["latitude"].values, dtype=np.float64)
                rad0 = (
                    np.asarray(ds["radius"].values, dtype=np.float64)
                    if "radius" in ds
                    else 0.5 * np.asarray(ds["diameter"].values, dtype=np.float64)
                )
                if use_measured_properties and "measured_longitude" in ds:
                    mlon = np.asarray(ds["measured_longitude"].values, dtype=np.float64)
                    mlat = np.asarray(ds["measured_latitude"].values, dtype=np.float64)
                    lons = np.where(np.isnan(mlon), loc_lon, mlon)
                    lats = np.where(np.isnan(mlat), loc_lat, mlat)
                else:
                    lons, lats = loc_lon, loc_lat
                if use_measured_properties and "measured_radius" in ds:
                    mr = np.asarray(ds["measured_radius"].values, dtype=np.float64)
                    rads = np.where(np.isnan(mr), rad0, mr)
                elif use_measured_properties and "measured_diameter" in ds:
                    md = 0.5 * np.asarray(ds["measured_diameter"].values, dtype=np.float64)
                    rads = np.where(np.isnan(md), rad0, md)
                else:
                    rads = rad0
            else:
                attrs_df = pd.DataFrame()
                lons = lats = rads = np.empty(0, dtype=np.float64)
        else:
            crater_list = self._validate_export_args(crater_type=crater_type, interval=interval, craters=craters)
            if len(crater_list) > 0:
                rows = [_convert_tuple_vars(input_dict=c.as_dict(skip_complex_data=True), inverse=False) for c in crater_list]
                attrs_df = pd.DataFrame(rows)
                if use_measured_properties:
                    lons = np.fromiter((c.measured_location[0] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    lats = np.fromiter((c.measured_location[1] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    rads = np.fromiter((c.measured_radius for c in crater_list), dtype=np.float64, count=len(crater_list))
                else:
                    lons = np.fromiter((c.location[0] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    lats = np.fromiter((c.location[1] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    rads = np.fromiter((c.radius for c in crater_list), dtype=np.float64, count=len(crater_list))
            else:
                attrs_df = pd.DataFrame()
                lons = lats = rads = np.empty(0, dtype=np.float64)

        # Build rim polygons via fast vectorized spherical trigonometry on the target sphere
        n_craters = len(rads)
        geoms: list[Polygon] = []
        if n_craters > 0:
            bearings = np.linspace(0.0, 2.0 * np.pi, n_vertices, endpoint=False)
            cos_b = np.cos(bearings)[None, :]
            sin_b = np.sin(bearings)[None, :]
            lat0 = np.deg2rad(lats)[:, None]
            lon0 = np.deg2rad(lons)[:, None]
            ang = (rads / float(surface.radius))[:, None]
            sin_lat0 = np.sin(lat0)
            cos_lat0 = np.cos(lat0)
            sin_ang = np.sin(ang)
            cos_ang = np.cos(ang)

            lat_ring = np.arcsin(np.clip(sin_lat0 * cos_ang + cos_lat0 * sin_ang * cos_b, -1.0, 1.0))
            lon_ring = lon0 + np.arctan2(sin_b * sin_ang * cos_lat0, cos_ang - sin_lat0 * np.sin(lat_ring))
            lon_ring_deg = (np.rad2deg(lon_ring) + 180.0) % 360.0 - 180.0
            lat_ring_deg = np.rad2deg(lat_ring)

            coords = np.stack((lon_ring_deg, lat_ring_deg), axis=-1)
            geoms = [Polygon(coords[i]) for i in range(n_craters)]

        # OGR has no unsigned 64-bit integer field type; reinterpret uint64 columns as int64 losslessly
        for col in attrs_df.columns:
            if attrs_df[col].dtype == np.uint64:
                attrs_df[col] = attrs_df[col].to_numpy().view(np.int64)

        if driver.upper() == "ESRI SHAPEFILE" and len(attrs_df.columns) > 0:
            attrs_df = attrs_df.rename(columns=shp_key_fix(list(attrs_df.columns)))

        gdf = gpd.GeoDataFrame(data=attrs_df, geometry=geoms, crs=surface.crs)
        if output_file is not None:
            out_path = Path(output_file)
        elif format_has_layers:
            out_path = self.export_dir / f"{self.output_file_prefix}{interval:06d}.{file_extension}"
        else:
            out_path = self.export_dir / f"{crater_type}_{self.output_file_prefix}{interval:06d}.{file_extension}"

        if not format_has_layers and not self._overwrite_check(out_path):
            return

        out_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"Saving {crater_type} layer to vector file: '{out_path}'...")
        if driver.upper() == "ESRI SHAPEFILE" and hasattr(self.surface, "local") and self.surface.local is not None:
            self.surface.local.export_region_polygon(driver=driver)

        try:
            if format_has_layers:
                gdf.to_file(out_path, layer=crater_type, driver=driver, **kwargs)
            else:
                gdf.to_file(out_path, driver=driver, **kwargs)
        except Exception as e:
            raise RuntimeError(f"Error saving {out_path}: {e}") from e

        return

    def to_vtk_mesh(
        self,
        crater_type: Literal["observed", "emplaced"] | None = None,
        interval: int | None = None,
        craters: list[Crater] | None = None,
        use_measured_properties: bool = True,
        crater_style: Literal["rings", "points", "impacts", "spheres"] = "rings",
        crater_size_scale_factor: FloatLike = 1.0,
        **kwargs: Any,
    ) -> vtkPolyData:
        """
        Convert the crater data to a VTK PolyData mesh.

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced"], optional
            The name of the crater dataset to convert, either "observed" or "emplaced". If None is provided, then a list of Crater objects must be provided directly to the `craters` parameter. Default is None.
        interval : int | None, optional
            The interval number to load if craters is not provided directly. If None, then the most recent interval will be used. Default is None.
        craters : list[Crater], optional
            A list of Crater objects to convert. If None is provided, then the crater dataset will be determined by the `name` parameter. Default is None.
        use_measured_properties : bool, optional
            If True, use the current measured crater properties (semimajor_axis, semiminor_axis, location, orientation) instead of the initial ones, by default True.
        crater_style : Literal["rings", "points", "impacts", "spheres"], optional
            Sets the style of the mesh. Options are "rings", which creates polyline circles over the rim of each crater, "points" which creates a small sphere at the center of each crater, and "impacts" which places a point above the floor of the center of the crater and "spheres" which creates spheres with radius equal to the projectile radius at the location of each crater. Default is "rings".
        crater_size_scale_factor : FloatLike, optional
            A factor to scale the size of the craters in "point", "impacts", or "spheres" styles, which places the center point of the actor above the surface by its radius. Default is 1.0.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        vtkPolyData
            A VTK PolyData object representing the crater geometries.
        """
        from vtk import (
            vtkCellArray,
            vtkPoints,
            vtkPolyLine,
        )

        def lonlat_to_xyz(R):
            def _f(lon_deg, lat_deg, z=0.0):
                lon = np.deg2rad(lon_deg)
                lat = np.deg2rad(lat_deg)
                X = (R + z) * np.cos(lat) * np.cos(lon)
                Y = (R + z) * np.cos(lat) * np.sin(lon)
                Z = (R + z) * np.sin(lat)
                return X, Y, Z

            return _f

        def draw_rings(craters, surface):
            # The rings follow the topography (see _ring_polydata)
            rings_lonlat = []
            for crater in craters:
                radius = crater.measured_radius if use_measured_properties and crater.measured_radius else crater.radius
                n = _ring_vertex_count(radius, surface)
                g = crater.to_geoseries(
                    n=n,
                    surface=surface,
                    split_antimeridian=False,
                    use_measured_properties=use_measured_properties,
                    follow_topography=False,
                    **kwargs,
                )
                geom = g.item()
                parts = [geom] if geom.geom_type == "Polygon" else list(geom.geoms)
                for part in parts:
                    rings_lonlat.append(np.asarray(part.exterior.coords)[:, :2])
            return _ring_polydata(rings_lonlat, surface)

        def draw_points(craters, surface, crater_style):
            from shapely.geometry import Point
            from vtk import VTK_FLOAT
            from vtkmodules.util.numpy_support import numpy_to_vtk

            geoms = []
            for crater in craters:
                z = surface.face_elevation[crater.face_index]
                if crater_style == "points":
                    z += crater_size_scale_factor * surface.face_size[crater.face_index] / 2
                elif crater_style == "spheres":
                    z += crater_size_scale_factor * crater.projectile_radius
                elif crater_style == "impacts":
                    z += np.sqrt(crater_size_scale_factor) * crater.floor_radius / 2
                geoms.append(Point(crater.location[0], crater.location[1], z))
            from geopandas import GeoSeries

            gs = GeoSeries(geoms, crs=surface.crs)

            # Convert to Cartesian coordinates using transform
            R = surface.radius
            points = vtkPoints()
            for geom in gs:
                x, y, z = lonlat_to_xyz(R)(geom.x, geom.y, geom.z)
                points.InsertNextPoint(float(x), float(y), float(z))
            from vtk import vtkPolyData

            poly_data = vtkPolyData()
            poly_data.SetPoints(points)
            return poly_data

        valid_crater_styles = ["rings", "points", "impacts", "spheres"]
        crater_style = crater_style.lower()
        if crater_style not in valid_crater_styles:
            vtxt = ", ".join(f'"{s}"' for s in valid_crater_styles)
            raise ValueError(f"{crater_style} is not a recognized crater_style. Valid options are {vtxt}.")

        surface = self.surface

        if craters is None:
            if crater_type is None:
                raise ValueError(
                    "If craters is not provided directly, then name must be provided to determine which crater dataset to use."
                )
            elif crater_type not in ["observed", "emplaced"]:
                raise ValueError("name must be either 'observed' or 'emplaced'")
            if interval is None:
                if crater_type == "observed":
                    craters = list(self.observed.values())
                else:
                    craters = self.emplaced
            else:
                observed, emplaced = self.read_saved_output(interval=interval)
                if crater_type == "observed":
                    if observed is None or len(observed) == 0:
                        return None
                    interval = observed.interval.values[-1]
                    craters = self.Crater.from_xarray(observed, interval=interval)
                else:
                    if emplaced is None or len(emplaced) == 0:
                        return None
                    interval = emplaced.interval.values[-1]
                    craters = self.Crater.from_xarray(emplaced, interval=interval)
            if craters is None:
                return None

        if crater_style == "rings":
            return draw_rings(craters, surface)
        else:
            return draw_points(craters, surface, crater_style)

    def to_vtk_file(
        self,
        crater_type: Literal["observed", "emplaced"] | None = None,
        interval: int | None = None,
        craters: list[Crater] | None = None,
        use_measured_properties: bool = True,
        crater_style: Literal["rings", "points", "impacts", "spheres"] = "rings",
        crater_size_scale_factor: FloatLike = 1.0,
        output_file: str | None = None,
        **kwargs,
    ) -> None:
        """
        Export the crater data to a VTK file and stores it in the default export directory.

        Notes: In order for the crater and surface to be synced up when saving to VTK/VTP format, the initial conditions (no craters) must be saved. Otherwise, saving to file only occurs if there are craters to save.

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced"], optional
            The name of the crater dataset to convert, either "observed" or "emplaced". If None is provided, then a list of Crater objects must be provided directly to the `craters` parameter. Default is None.
        interval : int | None, optional
           |interval_export|
        craters : list[Crater], optional
            A list of Crater objects to convert. If None is provided, then the crater dataset will be determined by the `crater_type` parameter. Default is None.
        use_measured_properties : bool, optional
            If True, use the current measured crater properties (semimajor_axis, semiminor_axis, location, orientation) instead of the initial ones, by default True.
        crater_style : Literal["rings", "points", "impacts", "spheres"], optional
            Sets the style of the mesh. Options are "rings", which creates polyline circles over the rim of each crater, "points" which creates a small sphere at the center of each crater, and "impacts" which places a point above the floor of the center of the crater and "spheres" which creates spheres with radius equal to the projectile radius at the location of each crater. Default is "rings".
        crater_size_scale_factor : FloatLike, optional
            A factor to scale the size of the craters in "point", "impacts", or "spheres" styles, which places the center point of the actor above the surface by its radius. Default is 1.0.
        output_file : str | None, optional
            The file path to save the VTK file to. If None, the file will be
        **kwargs : Any
            |kwargs|
        """
        from vtk import vtkXMLPolyDataWriter

        craters = self._validate_export_args(crater_type=crater_type, interval=interval, craters=craters)

        if output_file is None:
            filename_base = self.output_filename(interval).replace(self.output_file_extension, "vtp")
            output_file = self.export_dir / f"{crater_type}_{filename_base}"
        else:
            output_file = Path(output_file)
        if not self._overwrite_check(output_file):
            return
        output_file.parent.mkdir(parents=True, exist_ok=True)
        print(f"Saving crater data to VTK file: '{output_file}'...")
        poly_data = self.to_vtk_mesh(
            craters=craters,
            use_measured_properties=use_measured_properties,
            crater_style=crater_style,
            crater_size_scale_factor=crater_size_scale_factor,
            **kwargs,
        )

        # Write the poly_data to a VTK file
        writer = vtkXMLPolyDataWriter()
        writer.SetFileName(str(output_file))
        writer.SetInputData(poly_data)

        # Optional: set the data mode to binary to save disk space
        writer.SetDataModeToBinary()
        writer.Write()
        return

    def to_csv_file(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        craters: xr.Dataset | list[Crater] | dict[int, Crater] | None = None,
        interval: int | None = None,
        output_file: str | None = None,
        **kwargs,
    ) -> None:
        """
        Export the crater data to a CSV file and stores it in the default export directory.

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced"], optional
            The type of the crater dataset to export, either "observed" or "emplaced".
        craters : xr.Dataset | list[Crater] | dict[int, Crater] | None, optional
            The crater data to export. Can be provided as an xarray Dataset, a list of Crater objects, or a dictionary mapping interval numbers to Crater objects. If None, the crater data will be the attribute of the class corresponding to the crater_type parameter (self.observed or self.emplaced). Default is None.
        interval : int | None, optional
            |interval_export|
        output_file : str | None, optional
            The file path to save the CSV file to. If None, the file will be saved to the default export directory with a filename based on the crater_type and interval. Default is None.
        **kwargs : Any
            |kwargs|
        """
        import csv

        from cratermaker.components.crater import _convert_tuple_vars

        if output_file is None:
            filename_base = self.output_filename(interval).replace(self.output_file_extension, "csv")
            output_file = self.export_dir / f"{crater_type}_{filename_base}"
        else:
            output_file = Path(output_file)
        if not self._overwrite_check(output_file):
            return
        output_file.parent.mkdir(parents=True, exist_ok=True)
        print(f"Saving crater data to CSV file: '{output_file}'...")

        # Fast columnar path for xarray Dataset (avoids materializing Python Crater objects)
        if isinstance(craters, xr.Dataset):
            ds = craters.sel(interval=interval) if ("interval" in craters.dims and interval is not None) else craters
            if "id" in ds.dims and ds.sizes["id"] > 0:
                df = ds.to_dataframe().reset_index()
                drop_cols = [c for c in ("interval", "isring", "parent") if c in df.columns]
                if drop_cols:
                    df = df.drop(columns=drop_cols)
                df.to_csv(output_file, index=False)
            else:
                output_file.write_text("")
            return

        craters = self._validate_export_args(crater_type=crater_type, interval=interval, craters=craters)
        with output_file.open(mode="w", newline="") as csvfile:
            writer = csv.writer(csvfile)
            header_written = False
            for crater in craters:
                crater_dict = crater.as_dict(skip_complex_data=True)
                crater_dict = _convert_tuple_vars(input_dict=crater_dict, inverse=False)

                # Check if the crater is circular, and if so convert semimajor/semiminor to diameter
                if (
                    "measured_semimajor_axis" in crater_dict
                    and "measured_semiminor_axis" in crater_dict
                    and crater_dict["measured_semimajor_axis"] == crater_dict["measured_semiminor_axis"]
                ):
                    measured_diameter = 2.0 * crater_dict.pop("measured_semimajor_axis")
                    crater_dict.pop("measured_semiminor_axis")
                    items = list(crater_dict.items())
                    crater_dict = {"id": crater_dict["id"], "measured_diameter": measured_diameter}
                    crater_dict.update(items[1:])

                if crater_dict["semimajor_axis"] == crater_dict["semiminor_axis"]:
                    diameter = 2.0 * crater_dict.pop("semimajor_axis")
                    crater_dict.pop("semiminor_axis")
                    items = list(crater_dict.items())
                    crater_dict = {"id": crater_dict["id"], "diameter": diameter}
                    crater_dict.update(items[1:])

                # Pop out any None values
                for k, v in crater_dict.items():
                    if v is None:
                        crater_dict[k] = ""

                if not header_written:
                    header = list(crater_dict.keys())
                    writer.writerow(header)
                    header_written = True
                row = [crater_dict.get(key, "") for key in header]
                writer.writerow(row)

        return

    def to_scc_file(
        self,
        crater_type: Literal["observed", "emplaced"] = "observed",
        craters: xr.Dataset | list[Crater] | dict[int, Crater] | None = None,
        interval: int | None = None,
        output_file: str | None = None,
        **kwargs,
    ) -> None:
        """
        Export the crater data to Craterstats and OpenCraterTools-compatible SCC file and stores it in the default export directory.

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced"], optional
            The type of the crater dataset to export, either "observed" or "emplaced".
        craters : xr.Dataset | list[Crater] | dict[int, Crater] | None, optional
            The crater data to export. Can be provided as an xarray Dataset, a list of Crater objects, or a dictionary mapping interval numbers to Crater objects. If None, the crater data will be the attribute of the class corresponding to the crater_type parameter (self.observed or self.emplaced). Default is None.
        interval : int | None, optional
            |interval_export|
        output_file : str | None, optional
            The file path to save the SCC file to. If None, the file will be saved
        **kwargs : Any
            |kwargs|
        """
        import datetime

        # Fast columnar path for xarray Dataset (avoids constructing thousands of Python Crater objects)
        is_ds = isinstance(craters, xr.Dataset)
        if is_ds:
            if "interval" in craters.dims and interval is not None:
                craters = craters.sel(interval=interval)
            if "id" in craters.dims and craters.sizes["id"] > 0:
                if "measured_radius" in craters and "radius" in craters:
                    mr = np.asarray(craters["measured_radius"].values, dtype=np.float64)
                    r0 = np.asarray(craters["radius"].values, dtype=np.float64)
                    m_rad = np.where(np.isnan(mr), r0, mr)
                elif "measured_radius" in craters:
                    m_rad = np.asarray(craters["measured_radius"].values, dtype=np.float64)
                elif "measured_diameter" in craters:
                    m_rad = 0.5 * np.asarray(craters["measured_diameter"].values, dtype=np.float64)
                else:
                    m_rad = 0.5 * np.asarray(craters["diameter"].values, dtype=np.float64)

                loc_lon = np.asarray(craters["longitude"].values, dtype=np.float64)
                loc_lat = np.asarray(craters["latitude"].values, dtype=np.float64)
                if "measured_longitude" in craters:
                    mlon = np.asarray(craters["measured_longitude"].values, dtype=np.float64)
                    mlat = np.asarray(craters["measured_latitude"].values, dtype=np.float64)
                    m_lon = np.where(np.isnan(mlon), loc_lon, mlon)
                    m_lat = np.where(np.isnan(mlat), loc_lat, mlat)
                else:
                    m_lon = loc_lon
                    m_lat = loc_lat

                valid_mask = np.isfinite(m_rad) & np.isfinite(m_lon) & np.isfinite(m_lat)
                m_rad = m_rad[valid_mask]
                m_lon = m_lon[valid_mask]
                m_lat = m_lat[valid_mask]
                loc_lon = loc_lon[valid_mask]
                loc_lat = loc_lat[valid_mask]
            else:
                m_rad = np.empty(0, dtype=np.float64)
                m_lon = np.empty(0, dtype=np.float64)
                m_lat = np.empty(0, dtype=np.float64)
                loc_lon = np.empty(0, dtype=np.float64)
                loc_lat = np.empty(0, dtype=np.float64)
        else:
            craters = self._validate_export_args(crater_type=crater_type, interval=interval, craters=craters)
            n_c = len(craters)
            m_rad = np.fromiter((c.measured_radius for c in craters), dtype=np.float64, count=n_c)
            m_lon = np.fromiter((c.measured_location[0] for c in craters), dtype=np.float64, count=n_c)
            m_lat = np.fromiter((c.measured_location[1] for c in craters), dtype=np.float64, count=n_c)
            loc_lon = np.fromiter((c.location[0] for c in craters), dtype=np.float64, count=n_c)
            loc_lat = np.fromiter((c.location[1] for c in craters), dtype=np.float64, count=n_c)

        region_poly = None

        if output_file is None:
            output_file = self.export_dir / f"{crater_type}{interval:06d}.scc"
        else:
            output_file = Path(output_file)
        if not self._overwrite_check(output_file):
            return
        output_file.parent.mkdir(parents=True, exist_ok=True)
        print(f"Saving crater data to {output_file}")
        with output_file.open(mode="w") as f:
            f.write(f"# Spatial crater count Cratermaker version {cratermaker_version}\n")
            f.write("#\n")
            f.write(f"# Exported on {datetime.datetime.now().isoformat()}\n")
            f.write("#\n")
            f.write("# Ellipsoid axes\n")
            f.write(f"a-axis radius = {self.surface.radius * 1e-3:.3f} <km>\n")
            f.write(f"b-axis radius = {self.surface.radius * 1e-3:.3f} <km>\n")
            f.write(f"c-axis radius = {self.surface.radius * 1e-3:.3f} <km>\n")

            # Start with regional area
            boundary_points = []

            if hasattr(self.surface, "local_radius") and hasattr(self.surface, "local_location"):
                f.write(f"coordinate_system_name = {self.surface.local.crs.name}\n")
                region_circle = self.Crater.maker(
                    radius=self.surface.local_radius, location=self.surface.local_location, conserve_volume=False
                )
                region_poly = (
                    region_circle.to_geoseries(surface=self.surface, split_antimeridian=False, use_measured_properties=False)
                    .to_crs(self.surface.crs)
                    .item()
                )
                boundary_points = list(region_poly.exterior.coords)
                area = self.surface.local.area
            else:
                f.write(f"coordinate_system_name = {self.surface.crs.name}\n")
                boundary_points = [(-180.0, -90.0), (180.0, -90.0), (180.0, 90.0), (-180.0, 90.0), (-180.0, -90.0)]
                area = self.surface.area
                region_poly = None
            f.write("# area_shapes:\n")
            f.write("unit_boundary = {vertex, sub_area, tag, lon, lat\n")
            for i, p in enumerate(boundary_points):
                f.write(f"{i}\t1\text\t{p[0]}\t{p[1]}\n")
            f.write("}\n")
            f.write("#\n")
            f.write("# area_info:\n")
            f.write(f"Total_area = {area * 1e-6} <km²>\n")
            f.write("#\n")
            f.write("# crater_diameters\n")
            f.write("crater = {diam, fraction, lon, lat, topo_scale_factor\n")
            n_out = len(m_rad)
            if n_out > 0:
                fracs = np.ones(n_out, dtype=np.float64)
                if region_poly is not None:
                    dists = np.asarray(
                        self.surface.compute_distances(
                            reference_location=self.surface.local_location,
                            locations=np.column_stack((loc_lon, loc_lat)),
                        ),
                        dtype=np.float64,
                    )
                    straddle = np.flatnonzero(dists + m_rad > self.surface.local_radius)
                    for idx in straddle:
                        c_obj = (
                            self.Crater.maker(
                                radius=float(m_rad[idx]),
                                location=(float(m_lon[idx]), float(m_lat[idx])),
                                conserve_volume=False,
                            )
                            if is_ds
                            else craters[idx]
                        )
                        crater_poly = c_obj.to_geoseries(
                            surface=self.surface, split_antimeridian=False, use_measured_properties=not is_ds
                        ).to_crs(self.surface.crs)
                        if not crater_poly.is_valid[0]:
                            crater_poly = crater_poly.make_valid()
                        overlap_area = crater_poly.intersection(region_poly).to_crs(self.surface.local.crs).area.item()
                        fracs[idx] = overlap_area / crater_poly.to_crs(self.surface.local.crs).area.item()
                m_diam_km = (2.0 * m_rad) * 1e-3
                lines = [
                    f"{m_diam_km[i]}\t{fracs[i]}\t{m_lon[i]}\t{m_lat[i]}\t 1\n"
                    for i in range(n_out)
                ]
                f.writelines(lines)
            f.write("}\n")

        return

    def remove_complex_data(self):
        """
        Remove complex data from all observed and emplaced craters to free up memory. This is typically called after the tally step to clear out things like the affect node and face index sets.
        """
        for v in self.observed.values():
            v.remove_complex_data()
        for v in self.emplaced:
            v.remove_complex_data()
        return

    @property
    def surface(self):
        """The Surface object associated with this Counting object."""
        return self._surface

    @surface.setter
    def surface(self, value):
        from cratermaker.components.surface import LocalSurface, Surface

        if not isinstance(value, (Surface | LocalSurface)):
            raise TypeError("surface must be an instance of Surface or LocalSurface")
        self._surface = value

    @parameter
    def count_superdomain(self) -> bool:
        """Whether craters whose tagging region lies in the superdomain of a |HiResLocalSurface| are tagged for counting."""
        return self._count_superdomain

    @count_superdomain.setter
    def count_superdomain(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("count_superdomain must be a boolean value")
        self._count_superdomain = value

    @property
    def n_layer(self) -> int:
        """Number of layers in the counting model."""
        return _N_LAYER

    @property
    def observed(self) -> dict[int, Crater]:
        """Dictionary of observed craters on the surface keyed to the crater id."""
        return self._observed

    @property
    def emplaced(self) -> list[Crater]:
        """List of craters that have been emplaced in the simulation in the current interval in chronological order."""
        return self._emplaced

    @property
    def n_emplaced(self) -> int:
        """Number of craters that have been emplaced in the simulation in the current interval."""
        return len(self._emplaced)

    @property
    def n_observed(self) -> int:
        """Number of craters that have been observed on the surface in the current interval."""
        return len(self._observed)

    @property
    def Crater(self) -> type[Crater]:
        """The Crater class used for this counting component, which is determined by the morphology component."""
        if self._morphology is None:
            return Crater
        else:
            return self._morphology.Crater

    @property
    def morphology(self) -> Morphology:
        """
        The morphology component associated with this counting component, which determines the Crater class and the crater properties that are tracked in the simulation.

        Notes
        -----
        The Morphology component requires a Counting component, so this property is set by the Morphology component on initialization, rather than by the Counting component itself.
        """
        return self._morphology

    @morphology.setter
    def morphology(self, value):
        from cratermaker.components.morphology import Morphology

        if not isinstance(value, Morphology):
            raise TypeError("morphology must be an instance of the Morphology class.")
        self._morphology = value
        # Re-run any saved emplaced or observed craters through the new object's maker function so that we promote them to the new type
        for i, crater in enumerate(self.emplaced):
            self.emplaced[i] = self.Crater.maker(crater=crater)
        for id, crater in self.observed.items():
            self.observed[id] = self.Crater.maker(crater=crater)
        return


def R_to_CSFD(
    R: Callable[[FloatLike | ArrayLike], FloatLike | ArrayLike],
    D: FloatLike | ArrayLike,
    Dlim: FloatLike = 1e6,
    *args: Any,
) -> FloatLike | ArrayLike:
    """
    Convert R values to cumulative N values for a given D using the R-plot function.

    Parameters
    ----------
    R : R = f(D)
        A function that computes R given D.
    D : FloatLike or ArrayLike
        diameter in units of km.
    Dlim : FloatLike
        Upper limit on the diameter over which to evaluate the integral
    args : Any
        Additional arguments to pass to the R function

    Returns
    -------
    float or ArrayLike
        The cumulative number of craters greater than D in diameter.
    """

    def _R_to_CSFD_scalar(R, D, Dlim, *args):
        # Helper function to integrate the R function
        def integrand(D):
            return R(D, *args) / D**3  # This is dN/dD

        N = 0.0
        D_i = D
        while D_i < Dlim:
            D_next = D_i * np.sqrt(2.0)
            D_mid = (D_i + D_next) / 2  # Mid-point of the bin
            bin_width = D_next - D_i
            R_value = integrand(D_mid)
            N += R_value * bin_width
            D_i = D_next  # Move to the next bin

        return N

    return _R_to_CSFD_scalar(R, D, Dlim, *args) if np.isscalar(D) else np.vectorize(_R_to_CSFD_scalar)(R, D, Dlim, *args)


def csfd_geometric_saturation(diameter: FloatLike | ArrayLike) -> FloatLike | ArrayLike:
    """
    Calculate the cumulative number of craters at geometric saturation for a given diameter.

    We use the definition of geometric saturation from Melosh (1989) [#]_.

    Parameters
    ----------
    diameter : FloatLike or ArrayLike
        The diameter(s) for which to calculate the cumulative number of craters at geometric saturation.

    Returns
    -------
    FloatLike or ArrayLike
        The cumulative number of craters at geometric saturation for the given diameter(s).

    References
    ----------
    .. [#] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`_

    """
    return 1.54 * diameter ** (-2)


def csfd_equilibrium(diameter: FloatLike | ArrayLike, f_geometric=0.0218) -> FloatLike | ArrayLike:
    """
    Calculate the cumulative number of craters at equilibrium for a given diameter.

    Parameters
    ----------
    diameter : FloatLike or ArrayLike
        The diameter(s) for which to calculate the cumulative number of craters at equilibrium.
    f_geometric : float, optional
        The fraction of geometric saturation at which equilibrium occurs. The default value is 0.0218, which is the value used in Minton et al. (2019) [#]_.


    Returns
    -------
    FloatLike or ArrayLike
        The cumulative number of craters at equilibrium for the given diameter(s).

    References
    ----------
    .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_

    """
    return f_geometric * csfd_geometric_saturation(diameter)


import_components(__name__, __path__)
