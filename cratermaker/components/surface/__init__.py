from __future__ import annotations

import hashlib
import os
import shutil
import sys
import tempfile
import threading
import warnings
from abc import abstractmethod
from contextlib import AbstractContextManager
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import uxarray as uxr
import xarray as xr
from numpy.typing import ArrayLike, NDArray
from uxarray import INT_FILL_VALUE, UxDataArray, UxDataset

if TYPE_CHECKING:
    import pyvista as pv
    from matplotlib.axes import Axes
    from pyproj import CRS, Transformer
    from rasterio import DatasetReader
    from rasterio.windows import Window
    from vtk import vtkUnstructuredGrid

from cratermaker.bindings import basicmoon_bindings, montecarlo_bindings, surface_bindings
from cratermaker.components.surface._grid import (
    convert_legacy_grid_file,
    load_uxgrid,
    save_grid,
    uxgrid_from_arrays,
)
from cratermaker.components.target import Target
from cratermaker.constants import _SMALLFAC, _VSMALL, FloatLike, PairOfFloats
from cratermaker.core.base import ComponentBase, CratermakerBase, import_components
from cratermaker.utils.general_utils import convert_deg2m_res, format_large_units, validate_and_normalize_location

LOLA_LUNAR_RADIUS = 1737400.0

_unique_scratch = threading.local()


def _is_raster_source(obj: Any) -> bool:
    """Return True if `obj` is a raster source (path, URL, list, or rasterio DatasetReader) without importing rasterio."""
    if isinstance(obj, str | os.PathLike | list):
        return True
    rio = sys.modules.get("rasterio")
    return rio is not None and isinstance(obj, rio.DatasetReader)


def _unique_indices(indices: NDArray, n_total: int) -> NDArray:
    """
    Return the sorted, unique, valid entries of an array of global mesh indices.

    This is equivalent to ``u = np.unique(indices); u[u != INT_FILL_VALUE]``, but avoids NumPy's hash-based unique, which is
    the dominant cost when it is called on every crater's region. Instead, it uses a reusable scratch array of size
    `n_total`: each value records the position of its last occurrence, so exactly one position per distinct value matches.
    Only the (much smaller) set of distinct values is then sorted.

    Parameters
    ----------
    indices : NDArray
        Array of global indices in the range [0, n_total), possibly containing INT_FILL_VALUE entries. Any shape.
    n_total : int
        The total number of items in the global index domain (e.g., the number of nodes on the surface).

    Returns
    -------
    NDArray
        1D sorted array of the unique valid indices.
    """
    indices = np.asarray(indices).ravel()
    indices = indices[indices != INT_FILL_VALUE]
    if indices.size == 0:
        return indices
    buffers = getattr(_unique_scratch, "buffers", None)
    if buffers is None:
        buffers = _unique_scratch.buffers = {}
    scratch = buffers.get(n_total)
    if scratch is None:
        scratch = buffers[n_total] = np.empty(n_total, dtype=np.intp)
    positions = np.arange(indices.size, dtype=np.intp)
    scratch[indices] = positions
    unique = indices[scratch[indices] == positions]
    unique.sort()
    return unique


# The height (inches, for a figure 1 inch wide) added to a plot for its colorbar (see LocalSurface.plot)
_COLORBAR_HEIGHT = 0.22
# Nodes of a new grid closer together than this fraction of the face size are merged
_COINCIDENT_NODE_TOLERANCE = 1e-6

# Deprecated surface variable names mapped to their canonical replacements.
_VARIABLE_ALIASES: dict[str, str] = {
    "ejecta_thickness": "regolith_thickness",
}

# Ergonomic short aliases resolved silently to canonical surface variable names.
_SHORT_VARIABLE_ALIASES: dict[str, str] = {
    "elevation": "face_elevation",
    "regolith": "regolith_thickness",
    "albedo": "surface_albedo",
}

# Surface variables that are constant across all intervals and stored once in `/static/`.
_STATIC_VAR_NAMES: frozenset[str] = frozenset({"is_local_face", "is_local_node"})


def _resolve_variable_name(name: str, uxds: UxDataset | None = None, *, stacklevel: int = 3) -> str:
    """
    Resolve a short or deprecated surface variable alias to its canonical name.

    Parameters
    ----------
    name : str
        The requested variable name.
    uxds : UxDataset, optional
        If given and `name` is already present directly in `uxds`, `name` is returned unchanged.
    stacklevel : int, optional
        Stack level for the deprecation warning.

    Returns
    -------
    str
        The canonical variable name.
    """
    short = _SHORT_VARIABLE_ALIASES.get(name)
    if short is not None:
        if uxds is not None and name in uxds and short not in uxds:
            return name
        return short
    canonical = _VARIABLE_ALIASES.get(name)
    if canonical is None:
        return name
    if uxds is not None and name in uxds and canonical not in uxds:
        return name
    warnings.warn(
        f"Surface variable '{name}' has been renamed to '{canonical}'; using '{canonical}' instead.",
        DeprecationWarning,
        stacklevel=stacklevel,
    )
    return canonical


# Grid-builder geometry/topology version tag stamped into Surface._id (single source of truth in Rust).
# Bump GRID_BUILDER_VERSION in crates/cratermaker-core/src/surface/grid.rs whenever mesh point distribution,
# Voronoi node merging, connectivity ordering, or region extraction changes.
_GRID_BUILDER_VERSION: str = surface_bindings.GRID_BUILDER_VERSION

# The number of values that depend only on a mesh (the pixel-to-face maps of rasters, the duals of meshes) kept by a surface
# (see LocalSurface._surface_cache_get)
_SURFACE_CACHE_SIZE = 6

_SUBSURFACE_RAGGED_KEY = "subsurface_composition"


class _RaggedDict(dict):
    """Dictionary of per-face ``RaggedFaceData`` that lazily materializes ``'subsurface_composition'`` on Python read."""

    __slots__ = ("_surface",)

    def __init__(self, surface: Surface) -> None:
        super().__init__()
        self._surface = surface

    def _live_comp_model(self) -> Any | None:
        comp = self._surface.__dict__.get("_live_composition")
        if comp is not None and comp.n_materials > 0:
            return comp
        return None

    def _ensure_comp_materialized(self) -> None:
        if not dict.__contains__(self, _SUBSURFACE_RAGGED_KEY):
            comp = self._live_comp_model()
            if comp is not None:
                dict.__setitem__(self, _SUBSURFACE_RAGGED_KEY, comp._stack.to_ragged())

    def __contains__(self, key: object) -> bool:
        if dict.__contains__(self, key):
            return True
        return key == _SUBSURFACE_RAGGED_KEY and self._live_comp_model() is not None

    def __getitem__(self, key: str) -> Any:
        if key == _SUBSURFACE_RAGGED_KEY and not dict.__contains__(self, key):
            comp = self._live_comp_model()
            if comp is not None:
                val = comp._stack.to_ragged()
                dict.__setitem__(self, key, val)
                return val
        return dict.__getitem__(self, key)

    def get(self, key: str, default: Any = None) -> Any:
        if key == _SUBSURFACE_RAGGED_KEY and not dict.__contains__(self, key):
            comp = self._live_comp_model()
            if comp is not None:
                val = comp._stack.to_ragged()
                dict.__setitem__(self, key, val)
                return val
        return dict.get(self, key, default)

    def pop(self, key: str, *args: Any) -> Any:
        if key == _SUBSURFACE_RAGGED_KEY and not dict.__contains__(self, key):
            comp = self._live_comp_model()
            if comp is not None:
                object.__setattr__(self._surface, "_live_composition", None)
                return comp._stack.to_ragged()
        if key == _SUBSURFACE_RAGGED_KEY:
            object.__setattr__(self._surface, "_live_composition", None)
        return dict.pop(self, key, *args)

    def clear(self) -> None:
        object.__setattr__(self._surface, "_live_composition", None)
        dict.clear(self)

    def __len__(self) -> int:
        n = dict.__len__(self)
        if not dict.__contains__(self, _SUBSURFACE_RAGGED_KEY) and self._live_comp_model() is not None:
            return n + 1
        return n

    def __bool__(self) -> bool:
        return dict.__len__(self) > 0 or self._live_comp_model() is not None

    def __iter__(self):
        yield from dict.__iter__(self)
        if not dict.__contains__(self, _SUBSURFACE_RAGGED_KEY) and self._live_comp_model() is not None:
            yield _SUBSURFACE_RAGGED_KEY

    def keys(self):
        self._ensure_comp_materialized()
        return dict.keys(self)

    def values(self):
        self._ensure_comp_materialized()
        return dict.values(self)

    def items(self):
        self._ensure_comp_materialized()
        return dict.items(self)


class Surface(ComponentBase):
    _registry: dict[str, type[Surface]] = {}

    """
    Used for handling surface-related data and operations in the cratermaker project.

    It provides methods for setting elevation data, calculating distances and bearings, and other surface-related computations.
    The Surface class extends UxDataset for the cratermaker project.
    """

    def __init__(
        self,
        target: Target | str | None = None,
        simdir: str | Path | None = None,
        **kwargs,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        target : Target, optional
            The target body or name of a known target body for the impact simulation.
        reset : bool, optional
            Flag to indicate whether to reset the surface. Default is the value of `regrid`
        regrid : bool, optional
            Flag to indicate whether to regrid the surface. Default is False.
        simdir : str | Path
            |simdir|
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.components.target import Target

        super().__init__(simdir=simdir, **kwargs)

        object.__setattr__(self, "_target", None)
        object.__setattr__(self, "_uxds", None)
        object.__setattr__(self, "_pix", None)
        object.__setattr__(self, "_pix_mean", None)
        object.__setattr__(self, "_pix_std", None)
        object.__setattr__(self, "_pix_min", None)
        object.__setattr__(self, "_pix_max", None)
        object.__setattr__(self, "_area", None)
        object.__setattr__(self, "_edge_tree", None)
        object.__setattr__(self, "_edge_face_distance", None)
        object.__setattr__(self, "_edge_lengths", None)
        object.__setattr__(self, "_edge_indices", None)
        object.__setattr__(self, "_node_tree", None)
        object.__setattr__(self, "_face_tree", None)
        object.__setattr__(self, "_node_kdtree", None)
        object.__setattr__(self, "_face_kdtree", None)
        object.__setattr__(self, "_face_area", None)
        object.__setattr__(self, "_face_size", None)
        object.__setattr__(self, "_face_bin_indices", None)
        object.__setattr__(self, "_face_bin_argmin", None)
        object.__setattr__(self, "_face_bin_argmax", None)
        object.__setattr__(self, "_face_bin_area", None)
        object.__setattr__(self, "_face_node_connectivity", None)
        object.__setattr__(self, "_face_face_connectivity", None)
        object.__setattr__(self, "_face_edge_connectivity", None)
        object.__setattr__(self, "_node_face_connectivity", None)
        object.__setattr__(self, "_edge_face_connectivity", None)
        object.__setattr__(self, "_edge_node_connectivity", None)
        object.__setattr__(self, "_face_x", None)
        object.__setattr__(self, "_face_y", None)
        object.__setattr__(self, "_face_z", None)
        object.__setattr__(self, "_face_lon", None)
        object.__setattr__(self, "_face_lat", None)
        object.__setattr__(self, "_node_x", None)
        object.__setattr__(self, "_node_y", None)
        object.__setattr__(self, "_node_z", None)
        object.__setattr__(self, "_node_lon", None)
        object.__setattr__(self, "_node_lat", None)
        object.__setattr__(self, "_face_indices", None)
        object.__setattr__(self, "_node_indices", None)
        object.__setattr__(self, "_n_nodes_per_face", None)
        object.__setattr__(self, "_n_max_face_faces", None)
        object.__setattr__(self, "_smallest_length", None)
        object.__setattr__(self, "_crs", None)
        object.__setattr__(self, "_output_file_prefix", "surface")
        object.__setattr__(self, "_output_dir_name", "data")
        object.__setattr__(self, "_legacy_output_dir_name", "surface")
        object.__setattr__(self, "_grid_file_prefix", "grid")
        object.__setattr__(self, "_output_file_extension", "nc")
        object.__setattr__(self, "_is_new", None)
        object.__setattr__(self, "_shard_size", kwargs.pop("shard_size", 50))
        object.__setattr__(self, "_storage_precision", kwargs.pop("storage_precision", None))
        object.__setattr__(self, "_surface_store", None)
        object.__setattr__(self, "_grid_handle", None)
        object.__setattr__(self, "_cached_uxgrid", None)
        object.__setattr__(self, "_static_vars_synced", False)
        object.__setattr__(self, "_live_composition", None)
        object.__setattr__(self, "_ragged", _RaggedDict(self))

        self._output_file_pattern = [
            f"{self._output_file_prefix}*.{self._output_file_extension}",
            f"{self._grid_file_prefix}.{self._output_file_extension}",
        ]

        self._data_variable_init = {
            "node_elevation": {
                "units": "m",
                "long_name": "elevation of nodes",
                "initial_value": 0.0,
                "isfacedata": False,
            },
            "face_elevation": {
                "units": "m",
                "long_name": "elevation of faces",
                "initial_value": 0.0,
                "isfacedata": True,
            },
        }

        self.target = Target.maker(target, **kwargs)

        return

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Target: {self.target.name}\n"
        str_repr += f"Grid File: {self.grid_file}\n"
        str_repr += f"Number of faces: {self.n_face}\n"
        str_repr += f"Number of nodes: {self.n_node}\n"
        return str_repr

    @classmethod
    def maker(
        cls: Surface,
        surface: str | Surface | None = None,
        target: Target | str | None = None,
        reset: bool = True,
        regrid: bool = False,
        simdir: str | Path | None = None,
        **kwargs,
    ) -> Surface:
        """
        Initialize a Surface model with the given name or instance.

        Parameters
        ----------
        surface : str or Surface, optional
            The name of the type of grid used for the surface. Default is "icosphere".
        target : Target, optional
            The target body or name of a known target body for the impact simulation.
        reset : bool, optional
            Flag to indicate whether to reset the surface. Default is True.
        regrid : bool, optional
            Flag to indicate whether to regrid the surface. Default is False.
        simdir : str | Path
            |simdir|
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Surface
            An initialized Surface object.
        """
        if surface is None:
            surface = "icosphere"

        surface = super().maker(
            component=surface,
            target=target,
            reset=reset,
            regrid=regrid,
            simdir=simdir,
            **kwargs,
        )
        return surface

    def __getattr__(self, name: str):
        """
        Get attribute values from the uxds dataset.

        Parameters
        ----------
        name : str
            The name of the attribute to retrieve.
        """
        if not hasattr(self, "uxds"):
            raise AttributeError(f"{type(self).__name__!s} has no attribute {name!r}")
        uxds = object.__getattribute__(self, "uxds")
        if uxds is not None:
            resolved = _resolve_variable_name(name, uxds)
            if resolved in uxds:
                # Access the underlying Variable directly; uxds[name] constructs a new UxDataArray on every call, which is slow.
                return uxds.variables[resolved].data
        ragged = self.__dict__.get("_ragged")
        if ragged is not None and name in ragged:
            return ragged[name]
        raise AttributeError(f"{type(self).__name__!s} has no attribute {name!r}")

    def saved_output_files(self, **kwargs: Any) -> list[Path]:
        """
        Check if the component has any output files in its output directory.

        Returns
        -------
        list[Path]
            A list of Path objects representing the files that would be removed during a reset operation. Returns an empty list if no files found
        """
        return self._full().saved_output_files(**kwargs)

    def reset(self, **kwargs: Any) -> None:
        """
        Reset the surface to its initial state.

        Parameters
        ----------
        **kwargs : Any
            |kwargs|
        """
        super().reset(**kwargs)
        object.__setattr__(self, "_surface_store", None)
        object.__setattr__(self, "_static_vars_synced", False)
        self._ragged.clear()
        if self.zarr_store_path.exists():
            shutil.rmtree(self.zarr_store_path, ignore_errors=True)

        # Remove all old data from the dataset
        varlist = list(self.uxds.data_vars)
        for name in varlist:
            if name not in self._data_variable_init:
                del self.uxds[name]
        for name, entry in self._data_variable_init.items():
            self._add_new_data(
                name=name,
                data=entry["initial_value"],
                long_name=entry["long_name"],
                units=entry["units"],
                isfacedata=entry["isfacedata"],
                save_to_file=False,
            )
        self._save_data(self.uxds, interval=0)
        self.is_new = True

        return

    _CONNECTIVITY_NAMES = (
        "face_edge_connectivity",
        "face_node_connectivity",
        "face_face_connectivity",
        "node_face_connectivity",
        "edge_face_connectivity",
        "edge_node_connectivity",
    )

    @property
    def _global_connectivity_args(self) -> dict[str, Any]:
        """
        The global connectivity arrays and sizes, as keyword arguments for the Rust region builders.

        This is built once and reused, since it is needed for every region that is extracted. It is rebuilt if any of the cached
        global connectivity arrays is replaced.
        """
        cache = self.__dict__.get("_global_connectivity_args_cache")
        if cache is not None:
            # Compare against the cached arrays directly, which avoids calling the six properties on every region extraction
            attrs = self.__dict__
            if all(attrs.get("_" + name) is a for name, a in zip(self._CONNECTIVITY_NAMES, cache[0], strict=True)):
                return cache[1]
        sources = tuple(getattr(self, name) for name in self._CONNECTIVITY_NAMES)
        args = {
            # No copy for the int64, C-contiguous arrays that come from uxarray
            name: np.ascontiguousarray(a, dtype=np.int64)
            for name, a in zip(self._CONNECTIVITY_NAMES, sources, strict=True)
        }
        args.update(n_face=self.n_face, n_node=self.n_node, n_edge=self.n_edge, fill_value=INT_FILL_VALUE)
        object.__setattr__(self, "_global_connectivity_args_cache", (sources, args))
        return args

    def _get_grid_handle(self) -> surface_bindings.SurfaceGridHandle:
        """Return the persistent Rust ``SurfaceGridHandle`` for this surface, building it lazily if needed."""
        handle = self.__dict__.get("_grid_handle")
        if handle is None or handle.n_face != self.n_face:
            handle = surface_bindings.SurfaceGridHandle(
                np.ascontiguousarray(self.node_lon, dtype=np.float64),
                np.ascontiguousarray(self.node_lat, dtype=np.float64),
                np.ascontiguousarray(self.face_node_connectivity, dtype=np.int64),
            )
            object.__setattr__(self, "_grid_handle", handle)
        return handle

    def _region_indices(self, seed_faces: ArrayLike) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]:
        """
        Determine the face, node, and edge indices of a local region from a set of seed faces.

        The edges are those attached to the seed faces. The faces are the seed faces plus a buffer of every face that shares a
        face, node, or edge with them (needed for diffusion calculations), and the nodes are those attached to all of the faces,
        including the buffer. Each array is sorted and unique.

        Parameters
        ----------
        seed_faces : ArrayLike
            Global indices of the faces inside the region.

        Returns
        -------
        tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]
            The face, node, and edge indices of the region.
        """
        return surface_bindings.build_region_indices_from_handle(
            self._get_grid_handle(),
            np.ascontiguousarray(np.ravel(seed_faces), dtype=np.int64),
        )

    def _prepare_regions_batch(self, regions: list[LocalSurface]) -> None:
        """Precompute local connectivity, projected distances/bearings, and sliced geometric metrics in parallel via Rust Rayon."""
        todo: list[LocalSurface] = []
        fi_list: list[NDArray[np.int64]] = []
        ni_list: list[NDArray[np.int64]] = []
        ei_list: list[NDArray[np.int64]] = []
        origins: list[tuple[float, float]] = []
        for reg in regions:
            if reg._location is None or (
                reg._face_edge_connectivity is not None
                and reg._face_distance is not None
                and reg._face_area is not None
            ):
                continue
            fi, ni, ei = reg.face_indices, reg.node_indices, reg.edge_indices
            if not all(isinstance(idx, np.ndarray) and idx.dtype.kind in "iu" for idx in (fi, ni, ei)):
                continue
            todo.append(reg)
            fi_list.append(np.ascontiguousarray(fi.ravel(), dtype=np.int64))
            ni_list.append(np.ascontiguousarray(ni.ravel(), dtype=np.int64))
            ei_list.append(np.ascontiguousarray(ei.ravel(), dtype=np.int64))
            origins.append((float(reg._location[0]), float(reg._location[1])))
        if not todo:
            return
        results = surface_bindings.prepare_regions_from_handle(
            self._get_grid_handle(),
            fi_list,
            ni_list,
            ei_list,
            origins,
            float(self.radius),
        )
        for reg, (conn, f_dist, n_dist, metrics) in zip(todo, results, strict=True):
            (
                reg._face_edge_connectivity,
                reg._face_node_connectivity,
                reg._face_face_connectivity,
                reg._node_face_connectivity,
                reg._edge_face_connectivity,
                reg._edge_node_connectivity,
            ) = conn
            reg._face_distance, reg._face_bearing, reg._face_proj_x, reg._face_proj_y = f_dist
            reg._node_distance, reg._node_bearing, reg._node_proj_x, reg._node_proj_y = n_dist
            reg._face_area, reg._face_lon, reg._face_lat, reg._edge_length, reg._edge_face_distance = metrics

    def _extract_regions_batch(
        self,
        locations: list[tuple[float, float]],
        region_radii: list[float],
    ) -> list[LocalSurface | None]:
        """
        Extract a batch of ``LocalSurface`` views in parallel in a single Rust FFI call on ``SurfaceGridHandle``.
        """
        n = len(locations)
        if n == 0:
            return []
        loc_pairs = [(float(loc[0]), float(loc[1])) for loc in locations]
        rad_floats = [float(r) for r in region_radii]
        extracted = surface_bindings.extract_region_indices_from_handle(
            self._get_grid_handle(),
            loc_pairs,
            rad_floats,
            float(self.radius),
            False,
        )
        out: list[LocalSurface | None] = [None] * n
        full_fi: NDArray[np.int64] | None = None
        full_ni: NDArray[np.int64] | None = None
        full_ei: NDArray[np.int64] | None = None
        for i, (loc, kind, indices) in enumerate(extracted):
            if kind == 2 and indices is not None:
                fi, ni, ei = indices
                out[i] = LocalSurface(
                    surface=self,
                    face_indices=fi,
                    node_indices=ni,
                    edge_indices=ei,
                    location=loc,
                    region_radius=rad_floats[i],
                )
            elif kind == 1:
                if full_fi is None:
                    full_fi = self.face_indices
                    full_ni = self.node_indices
                    full_ei = self.edge_indices
                out[i] = LocalSurface(
                    surface=self,
                    face_indices=full_fi,
                    node_indices=full_ni,
                    edge_indices=full_ei,
                    location=loc,
                    region_radius=rad_floats[i],
                )
        return out

    def extract_region(
        self,
        location: tuple[FloatLike, FloatLike],
        region_radius: FloatLike,
        at_least_one_face: bool = False,
        **kwargs: Any,
    ) -> LocalSurface | None:
        """
        Extract a regional grid based on a given location and radius.

        Parameters
        ----------
        location : tuple[float, float]
            tuple containing the longitude and latitude of the location in degrees.
        region_radius : float
            The radius of the region to extract in meters.
        at_least_one_face : bool, optional
            If True, ensure that at least one face is returned, even if the region radius is very small. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        LocalSurface
            A LocalSurface object containing a view of the regional grid.

        """
        if len(location) == 1:
            location = location.item()
        if not isinstance(location, tuple | list | np.ndarray) or len(location) != 2:
            location = validate_and_normalize_location(location)

        rad_f = float(region_radius)
        loc_norm, kind, indices = surface_bindings.extract_region_indices_from_handle(
            self._get_grid_handle(),
            [(float(location[0]), float(location[1]))],
            [rad_f],
            float(self.radius),
            bool(at_least_one_face),
        )[0]
        if kind == 0:
            return None
        if kind == 2 and indices is not None:
            face_indices, node_indices, edge_indices = indices
        else:
            face_indices = self.face_indices
            node_indices = self.node_indices
            edge_indices = self.edge_indices

        return LocalSurface(
            surface=self,
            face_indices=face_indices,
            node_indices=node_indices,
            edge_indices=edge_indices,
            location=loc_norm,
            region_radius=region_radius,
        )

    def add_data(
        self,
        name: str,
        data: FloatLike | NDArray,
        long_name: str | None = None,
        units: str | None = None,
        isfacedata: bool = True,
        overwrite: bool = True,
        fill_value: float = 0.0,
        dtype=np.float64,
        positive_only: bool = False,
        **kwargs: Any,
    ) -> None:
        """
        Adds new data to the surface.

        If the data variable already exists, it will be overwritten if `overwrite` is set to True.

        Parameters
        ----------
        name : str
            Name of the data variable. This will also be used as the data file name.
        data : scalar or array-like
            Data file to be saved. If data is a scalar, then the data file will be filled with that value. If data is an array, then the data file will be filled with the array values. The data array must have the same size as the number of faces or nodes in the grid.
        long_name : str, optional
            Long name of the data variable that will be saved as an attribute if this is new data. If the data already exists on the surface, this will be ignored.
        units : str, optional
            Units of the data variable that will be saved as an attribute if this is new data. If the data already exists on the surface, this will be ignored.
        isfacedata : bool, optional, default True
            Flag to indicate whether the data is face data or node data. This is only needed if `data` is a scalar, otherwise it is ignored
        overwrite : bool, optional, default True
            If True (default), existing data is overwritten. If False, new data is added to the old data.
        fill_value : float, optional
            The fill value to use for new data variables. Default is 0.0.
        dtype : data-type, optional
            The data type of the data variable. Default is np.float64.
        positive_only: bool, optional
            If True, only allow positive values on the data (data will be clipped at 0.0). Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        None
        """
        return self._full().add_data(
            name=name,
            data=data,
            long_name=long_name,
            units=units,
            isfacedata=isfacedata,
            overwrite=overwrite,
            fill_value=fill_value,
            dtype=dtype,
            positive_only=positive_only,
            **kwargs,
        )

    def update_elevation(
        self,
        new_elevation: ArrayLike | FloatLike,
        overwrite: bool = False,
        **kwargs: Any,
    ) -> None:
        """
        Update the elevation data for the target's surface mesh. This method will determine whether to update the node or face data (or both) depending on the size of the input data. If a scalar is passed, both node and face elevation will be updated to that value. By default, the elevation data will be added to the existing data. If `overwrite` is set to True, the existing data will be replaced with the new data.

        Parameters
        ----------
        new_elevation : ArrayLike | FloatLike
            Elevation to be added (or replaced, if overwrite is True). This can be a scalar, an array with the same size as the number of faces, an array with the same size as the number of nodes, or an array with the same size as the number of faces + nodes.
        overwrite : bool, optional
            If True, the existing data will be replaced with the new data. Default is False.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        When passing combined data, the first part of the array will be used for face elevation and the second part for node elevation.
        """
        return self._full().update_elevation(new_elevation=new_elevation, overwrite=overwrite, **kwargs)

    def add_tag(
        self,
        name: str,
        tag: int | None = None,
        long_name: str | None = None,
        **kwargs: Any,
    ) -> bool:
        """
        Adds an integer tag to the surface, backed by a variable-length :class:`RaggedFaceData`.

        Used primarily for tracking crater ids without any fixed per-face layer cap.

        Parameters
        ----------
        name : str
            The name of the tag variable to perform the add operation on.
        tag : int | None
            The value of the tag. If None is provided, the tag dataset is reset to empty per-face lists.
        long_name : str | None
            The long name of the tag variable. If None, no long name will be added.
        **kwargs : Any
            |kwargs|
        """
        return self._full().add_tag(name=name, tag=tag, long_name=long_name, **kwargs)

    def remove_tag(self, name: str, tag: int | ArrayLike, **kwargs: Any) -> None:
        """
        Removes one or more integer tags from the surface.

        Parameters
        ----------
        name : str
            The name of the tag variable to perform the remove operation on.
        tag : int or array-like of int
            The tag or collection of tags to be removed.
        **kwargs : Any
            |kwargs|
        """
        return self._full().remove_tag(name=name, tag=tag, **kwargs)

    @property
    def ragged(self) -> dict[str, Any]:
        """Dictionary of Rust-backed per-face ragged datasets attached to this surface."""
        return self._ragged

    def get_ragged(self, name: str) -> Any:
        """Return the attached :class:`RaggedFaceData` dataset named ``name``."""
        if name not in self._ragged:
            raise KeyError(f"Ragged dataset {name!r} does not exist on the surface")
        return self._ragged[name]

    def add_ragged_data(
        self,
        name: str,
        kind: Literal["scalar", "record", "nested"] = "scalar",
        *,
        dtype: str = "uint64",
        fields: dict[str, str] | None = None,
        outer_fields: dict[str, str] | None = None,
        inner_field_name: str | None = None,
        inner_fields: dict[str, str] | None = None,
        attrs: dict[str, Any] | None = None,
        data: Any | None = None,
    ) -> Any:
        """
        Create or attach a Rust-backed variable-length per-face ragged dataset.

        Supports three schema shapes:
        - ``"scalar"``: variable-length 1D list per face (e.g. ``crater_id`` tags).
        - ``"record"``: variable-length stack of flat typed records per face (CTEM-style stratigraphy).
        - ``"nested"``: 2-level nested ragged records per face (Lunarstrat-style layers -> sub-populations).

        Parameters
        ----------
        name : str
            Name of the ragged dataset.
        kind : {"scalar", "record", "nested"}, optional
            Schema kind when creating a new dataset. Ignored if ``data`` is provided.
        dtype : str, optional
            Element dtype for ``kind="scalar"`` (e.g. ``"uint64"``, ``"float64"``).
        fields : dict[str, str], optional
            Field-name to dtype mapping for ``kind="record"``.
        outer_fields : dict[str, str], optional
            Outer-layer field mapping for ``kind="nested"``.
        inner_field_name : str, optional
            Name of the nested inner record list field for ``kind="nested"``.
        inner_fields : dict[str, str], optional
            Inner record field mapping for ``kind="nested"``.
        attrs : dict[str, Any], optional
            Arbitrary JSON-serializable metadata (e.g. interned material/population registries).
        data : RaggedFaceData, optional
            Existing :class:`RaggedFaceData` instance to attach directly.

        Returns
        -------
        RaggedFaceData
            The attached ragged dataset.
        """
        if data is not None:
            if not isinstance(data, surface_bindings.RaggedFaceData):
                raise TypeError("data must be a RaggedFaceData instance")
            if data.n_face != self.n_face:
                raise ValueError(f"RaggedFaceData n_face ({data.n_face}) does not match surface n_face ({self.n_face})")
            self._ragged[name] = data
            return data

        if kind == "scalar":
            rdata = surface_bindings.RaggedFaceData.scalar(self.n_face, dtype, attrs=attrs)
        elif kind == "record":
            if not fields:
                raise ValueError("fields dict is required for kind='record'")
            rdata = surface_bindings.RaggedFaceData.record(self.n_face, fields, attrs=attrs)
        elif kind == "nested":
            if not outer_fields or not inner_field_name or not inner_fields:
                raise ValueError("outer_fields, inner_field_name, and inner_fields are required for kind='nested'")
            rdata = surface_bindings.RaggedFaceData.nested(
                self.n_face,
                outer_fields,
                inner_field_name,
                inner_fields,
                attrs=attrs,
            )
        else:
            raise ValueError(f"Unknown ragged kind {kind!r}; expected 'scalar', 'record', or 'nested'")

        self._ragged[name] = rdata
        return rdata

    def read_saved_ragged(self, interval: int = -1, names: list[str] | None = None) -> dict[str, Any]:
        """Load saved ragged per-face datasets for ``interval`` from the Zarr store."""
        if not self._has_zarr_store():
            return {}
        store = self._get_surface_store(create=False)
        saved = store.get_saved_interval_numbers()
        if not saved:
            return {}
        iv = saved[interval] if interval < 0 else interval
        return store.load_ragged_interval(int(iv), names=names)

    def apply_diffusion(
        self,
        kdiff: FloatLike | NDArray,
        track_regolith: bool = True,
        model: str = "transport_length",
        critical_slope_angle: FloatLike = basicmoon_bindings.DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE,
    ) -> None:
        """
        Apply diffusion to the surface.

        Parameters
        ----------
        kdiff : float or array-like
            The degradation state of the surface, which is the product of diffusivity and time. It can be a scalar or an array of the same size as the number of faces in the grid.
            If it is a scalar, the same value is applied to all faces. If it is an array, it must have the same size as the number of faces in the grid.
            The value of kdiff must be greater than 0.0.
        track_regolith : bool, optional
            If True, add the diffusive elevation change to ``regolith_thickness``. Default is True.
        model : {"transport_length", "linear"}, optional
            The diffusion model. ``"transport_length"`` (the default) is transport-length hillslope diffusion (Davy and Lague,
            2009 [#davy_fluvial_2009]_; Carretier et al., 2016 [#carretier_modelling_2016]_), in which part of the material
            entering each face passes through it downslope, approaching the nonlinear flux law of Roering et al. (1999)
            [#roering_evidence_1999]_ on steep slopes. ``"linear"`` is linear diffusion.
        critical_slope_angle : float, optional
            The critical slope angle (degrees) of the transport-length model. Default is 38.66.

        References
        ----------
        .. [#davy_fluvial_2009] Davy, P., Lague, D., 2009. Fluvial erosion/transport equation of landscape evolution models revisited. Journal of Geophysical Research: Earth Surface 114. `doi:10.1029/2008JF001146 <https://doi.org/10.1029/2008JF001146>`_
        .. [#carretier_modelling_2016] Carretier, S., Martinod, P., Reich, M., Godderis, Y., 2016. Modelling sediment clasts transport during landscape evolution. Earth Surface Dynamics 4, 237-251. `doi:10.5194/esurf-4-237-2016 <https://doi.org/10.5194/esurf-4-237-2016>`_
        .. [#roering_evidence_1999] Roering, J.J., Kirchner, J.W., Dietrich, W.E., 1999. Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. Water Resources Research 35, 853-870. `doi:10.1029/1998WR900090 <https://doi.org/10.1029/1998WR900090>`_
        """
        return self._full().apply_diffusion(
            kdiff, track_regolith=track_regolith, model=model, critical_slope_angle=critical_slope_angle
        )

    def slope_collapse(self, critical_slope_angle: FloatLike = 40.0, track_regolith: bool = True) -> None:
        """
        Collapse all slopes larger than the critical slope angle.

        Parameters
        ----------
        critical_slope_angle : float, optional
            The critical slope angle (angle of repose) in degrees. Default is 40.0.
        track_regolith : bool, optional
            If True, add the slope-collapse elevation change to ``regolith_thickness``. Default is True.
        """
        return self._full().slope_collapse(critical_slope_angle, track_regolith=track_regolith)

    def compute_slope(self) -> NDArray[np.float64]:
        """
        Compute the slope of the surface and store it as a new variable "face_slope" in degrees.
        """
        return self._full().compute_slope()

    def apply_noise(
        self,
        model: str = "turbulence",
        noise_width: FloatLike = 1000e3,
        noise_height: FloatLike = 1e3,
        **kwargs: Any,
    ) -> None:
        """
        Apply noise to the surface.

        Parameters
        ----------
        model : str
            The noise model to use. Options are "turbulence"
        noise_width : float
            The width of the noise in meters.
        noise_height : float
            The height of the noise in meters.
        kwargs : Any
            Additional arguments to pass to the noise model.
        """
        return self._full().apply_noise(model=model, noise_width=noise_width, noise_height=noise_height, **kwargs)

    def calculate_face_and_node_distances(self, location: tuple[float, float], validate: bool = True) -> tuple[NDArray, NDArray]:
        """
        Computes the distances from a given location to all faces and nodes.

        Parameters
        ----------
        location : tuple[float, float]
            tuple containing the longitude and latitude of the location in degrees.
        validate : bool, optional
            If the location should be validated and normalized. Only use if the validation is causing a performance bottleneck.

        Returns
        -------
        NDArray
            Array of distances for each face in meters.
        NDArray
            Array of distances for each node in meters.
        """
        return self._full().calculate_face_and_node_distances(location, validate=validate)

    def calculate_face_and_node_bearings(self, location: tuple[float, float]) -> tuple[NDArray, NDArray]:
        """
        Computes the initial bearing (relative to North) from a given location to all faces and nodes.

        Parameters
        ----------
        location : tuple[float, float]
            tuple containing the longitude and latitude of the location in degrees.

        Returns
        -------
        NDArray
            Array of initial bearings for each face in degrees.
        NDArray
            Array of initial bearings for each node in degrees.

        Notes
        -----
        This is intended to be used as a helper to calculate_face_and_node_bearings.
        """
        return self._full().calculate_face_and_node_bearings(location)

    def _get_node_kdtree(self):
        if self._node_kdtree is None:
            tree = surface_bindings.SphericalKDTree(
                np.ascontiguousarray(self.node_x, dtype=np.float64),
                np.ascontiguousarray(self.node_y, dtype=np.float64),
                np.ascontiguousarray(self.node_z, dtype=np.float64),
                float(self.radius),
            )
            object.__setattr__(self, "_node_kdtree", tree)
        return self._node_kdtree

    def _get_face_kdtree(self):
        if self._face_kdtree is None:
            tree = surface_bindings.SphericalKDTree(
                np.ascontiguousarray(self.face_x, dtype=np.float64),
                np.ascontiguousarray(self.face_y, dtype=np.float64),
                np.ascontiguousarray(self.face_z, dtype=np.float64),
                float(self.radius),
            )
            object.__setattr__(self, "_face_kdtree", tree)
        return self._face_kdtree

    def find_nearest_node(self, location):
        """
        Find the index of the nearest node to a given point.

        Parameters
        ----------
        location : tuple
            A tuple containing two elements: (longitude, latitude) in degrees.

        Returns
        -------
        int
            The index of the nearest node in the grid to the given point.
        """
        location = validate_and_normalize_location(location)
        if len(location) == 1:
            location = location.item()
        return int(self._get_grid_handle().query_nearest_node(float(location[0]), float(location[1])))

    def find_nearest_face(self, location):
        """
        Find the index of the nearest face to a given point.

        This method uses a fast Rust 3D unit-sphere k-d tree on the face centers.

        Parameters
        ----------
        location : tuple
            A tuple containing two elements: (longitude, latitude) in degrees.

        Returns
        -------
        int
            The index of the nearest face in the grid to the given point.
        """
        location = validate_and_normalize_location(location)
        if len(location) == 1:
            location = location.item()
        return int(self._get_grid_handle().query_nearest_face(float(location[0]), float(location[1])))

    def find_nearest_nodes(self, lon: ArrayLike, lat: ArrayLike) -> NDArray[np.int64]:
        """
        Find the indices of the nearest nodes to many points at once.
        """
        lon_arr = np.ascontiguousarray(np.asarray(lon, dtype=np.float64))
        lat_arr = np.ascontiguousarray(np.asarray(lat, dtype=np.float64))
        orig_shape = np.broadcast_shapes(lon_arr.shape, lat_arr.shape)
        if lon_arr.shape != orig_shape:
            lon_arr = np.ascontiguousarray(np.broadcast_to(lon_arr, orig_shape))
        if lat_arr.shape != orig_shape:
            lat_arr = np.ascontiguousarray(np.broadcast_to(lat_arr, orig_shape))
        out = self._get_grid_handle().query_nearest_nodes(lon_arr.ravel(), lat_arr.ravel())
        return out.reshape(orig_shape) if orig_shape else out.item()

    def find_nearest_faces(self, lon: ArrayLike, lat: ArrayLike) -> NDArray[np.int64]:
        """
        Find the indices of the faces whose centers are nearest to many points at once.
        """
        lon_arr = np.ascontiguousarray(np.asarray(lon, dtype=np.float64))
        lat_arr = np.ascontiguousarray(np.asarray(lat, dtype=np.float64))
        orig_shape = np.broadcast_shapes(lon_arr.shape, lat_arr.shape)
        if lon_arr.shape != orig_shape:
            lon_arr = np.ascontiguousarray(np.broadcast_to(lon_arr, orig_shape))
        if lat_arr.shape != orig_shape:
            lat_arr = np.ascontiguousarray(np.broadcast_to(lat_arr, orig_shape))
        out = self._get_grid_handle().query_nearest_faces(lon_arr.ravel(), lat_arr.ravel())
        return out.reshape(orig_shape) if orig_shape else out.item()

    def interpolate_node_elevation_from_faces(self) -> None:
        """
        Update node elevations by area-weighted averaging of adjacent face elevations.

        For each node, the elevation is computed as the area-weighted average of the elevations
        of the surrounding faces.

        Returns
        -------
        None
        """
        return self._full().interpolate_node_elevation_from_faces()

    def get_random_location_on_face(self, face_index: int, **kwargs: Any) -> float | tuple[float, float] | ArrayLike:
        """
        Generate a random coordinate within a given face of the mesh.

        Parameters
        ----------
        face_index : int | NDArray[np.int64]
            The index or array of indices of the face within the grid to obtain the random sample. One location is generated per face index.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        NDArray
            A structured array with fields "lon" and "lat" (in degrees), with one entry per face index.

        Notes
        -----
        The locations are drawn in Rust (``montecarlo_bindings.random_locations_on_faces``), as in :py:meth:`cratermaker.utils.montecarlo_utils.get_random_location_on_face`.
        """
        face_index = np.atleast_1d(face_index)
        lon, lat = montecarlo_bindings.random_locations_on_faces(
            self.rng,
            np.ascontiguousarray(self.face_node_connectivity, dtype=np.int64),
            np.ascontiguousarray(self.node_x, dtype=np.float64),
            np.ascontiguousarray(self.node_y, dtype=np.float64),
            np.ascontiguousarray(self.node_z, dtype=np.float64),
            np.ascontiguousarray(face_index, dtype=np.int64),
        )
        locations = np.empty(face_index.size, dtype=[("lon", "f8"), ("lat", "f8")])
        locations["lon"] = lon
        locations["lat"] = lat
        return locations

    def elevation_to_cartesian(self, element="face") -> NDArray[np.float64]:
        """
        Convert either the face or node elevations to Cartesian coordinates.

        Parameters
        ----------
        element : str, optional
            The type of element to convert. Can be "face" or "node". Default is "face".

        Returns
        -------
        NDArray[np.float64, 3]
            The Cartesian coordinates of the face elevations.
        """
        return self._full().elevation_to_cartesian(element=element)

    def save(
        self,
        interval: int = 0,
        time_variables: dict | None = None,
        filename: str | None = None,
        **kwargs,
    ) -> None:
        """
        Save the surface data to the specified directory.

        Each data variable is saved to a separate NetCDF file. If 'time_variables' is specified, then a one or more variables will be added to the dataset along the time dimension.

        Parameters
        ----------
        interval : int, optional
            Interval number to append to the data file name. Default is 0.
        time_variables : dict, optional
            Dictionary containing one or more variable name and value pairs. These will be added to the dataset along the time dimension. Default is None.
        filename : str, optional
            The path to the output file. If None, the default output file name for the interval is used. Default is None.
        **kwargs : Any
            |kwargs|
        """
        return self._full().save(
            interval=interval,
            time_variables=time_variables,
            filename=filename,
            **kwargs,
        )

    def export(self, driver: str = "GPKG", interval: int | None = None, ask_overwrite: bool | None = None, **kwargs: Any) -> None:
        """
        Export the surface data to the specified format.

        Parameters
        ----------
        driver : str, optional
            The driver to use export the data to. Supported formats are 'VTK' or a driver supported by GeoPandas ('GPKG', 'ESRI Shapefile', etc.), and 'GeoTIFF'.
        interval : int | None, optional
            |interval_export|
        ask_overwrite : bool, optional
            |ask_overwrite_methods|
        **kwargs : Any
            |kwargs|
        """
        return self._full().export(
            driver=driver,
            interval=interval,
            ask_overwrite=ask_overwrite,
            **kwargs,
        )

    def to_vector_file(
        self,
        driver: str = "GPKG",
        interval: int | None = None,
        **kwargs,
    ) -> None:
        """
        Export the face-associated data from the surface view data to a vector file using GeoPandas.

        See `geopandas.GeoDataFrame.to_file <https://geopandas.org/en/stable/docs/reference/api/geopandas.GeoDataFrame.to_file.html>`_ for more detailed information on the available parameters.

        Parameters
        ----------
        driver : str, optional
            The file format driver to use for exporting. Default is 'GPKG'.
        interval : int | None, optional
            |interval_export|
        **kwargs : Any
            |kwargs|
        """
        return self._full().to_vector_file(driver=driver, interval=interval, **kwargs)

    def to_raster(
        self, variable_name: str = "face_elevation", uxda: UxDataArray | None = None, **kwargs: Any
    ) -> tuple[NDArray[np.float32], tuple[float, float, float, float], Any, CRS]:
        """
        Rasterize a face-based variable into a 2D raster using rasterio.

        Parameters
        ----------
        variable_name : str, optional
            The name of the variable to rasterize. Default is "face_elevation".
        uxda : UxDataArray | None
            The UxDataArray containing the face-based variable to rasterize. If None, the method will use currently loaded dataset. Default is None.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        raster : NDArray[np.float32]
            The rasterized variable as a 2D numpy array.
        extent : tuple[float, float, float, float]
            The extent of the raster in the format (xmin, xmax, ymin, ymax).
        transform : Affine
            The affine transform for the raster.
        crs : CRS
            The coordinate reference system of the raster.
        """
        return self._full().to_raster(variable_name=variable_name, uxda=uxda, **kwargs)

    def get_raster_dims(self):
        """
        Get the dimensions of the raster based on the target radius and pixel size.

        Returns
        -------
        tuple[int, int]
            The width and height of the raster in pixels.
        """
        return self._full().get_raster_dims()

    def to_geotiff_file(
        self,
        interval: int | None = None,
        variable_name: str = "face_elevation",
        **kwargs,
    ) -> None:
        """
        Rasterize a face-based elevation variable into a GeoTIFF using rasterio.

        Parameters
        ----------
        interval : int | None, optional
            |interval_export|
        variable_name : str, optional
            The name of the variable to rasterize. Default is "face_elevation".
        **kwargs : Any
            |kwargs|
        """
        return self._full().to_geotiff_file(
            interval=interval,
            variable_name=variable_name,
            **kwargs,
        )

    def to_vtk_mesh(self, uxds: UxDataset | None = None, interval: int | None = None, **kwargs: Any) -> vtkUnstructuredGrid:
        """
        Exports the surface to a VTK PolyData object.

        Parameters
        ----------
        uxds : UxDataset, optional
            The dataset to export. If None, the method will use currently loaded data in the surface. Default is None.
        interval : int, optional
            The interval number to export. If provided, the method will either extract the interval number from uxds (if it has intervals saved), or, if no uxds is passed, load a saved interval from file.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        vtkUnstructuredGrid
            The VTK PolyData object representing the regional mesh.
        """
        return self._full().to_vtk_mesh(uxds=uxds, interval=interval, **kwargs)

    def to_vtk_file(
        self,
        interval: int | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Export the surface mesh to a VTK file and store it in the default export directory.

        Parameters
        ----------
        interval : int | None, optional
            |interval_export|
        **kwargs : Any
            |kwargs|
        """
        return self._full().to_vtk_file(
            interval=interval,
            **kwargs,
        )

    def plot(
        self,
        filename: str | Path | None = None,
        plot_style: Literal["map", "hillshade"] = "map",
        variable_name: str | None = None,
        variable: ArrayLike | UxDataArray | None = None,
        interval: int | None = None,
        cmap: str | None = None,
        label: str | None = None,
        scalebar: bool | None = None,
        colorbar: bool = True,
        show: bool = True,
        save: bool = False,
        ax: Axes | None = None,
        close_when_done: bool | None = None,
        minimum_plot_width: float | None = 800.0,
        **kwargs: Any,
    ) -> Axes:
        """
        Plot an image of the surface.

        Parameters
        ----------
        filename : Path | str | None, optional
            The path to save the plot to. If None, and save is True, the plot will be saved to the default plot directory with a filename based on the interval number. Default is None.
        plot_style : str, optional
            The style of the plot. Options are "map" and "hillshade". In "map" mode, the variable is displayed as a colored map. In "hillshade" mode, a hillshade image is generated using "face_elevation" data. If a different variable is passed to `variable` or `variable_name`, then the hillshade will be overlayed with that variable's data. Default is "map".
        variable_name : str | None, optional
            The name of the variable to plot (or the colorbar label when `variable` is passed as an array). If None and `variable` is None, "face_elevation" is used in "map" mode.
        variable : (n_face) array or UxDataArray, optional
            An array of face values to plot directly without adding it to the surface dataset.
        interval: int | None, optional
            The interval number of the surface to plot. If None, the currently loaded surface data will be used.
        cmap : str, optional
            The colormap to use for the plot. If None, a default colormap will be used ("cividis" by default and "grey" when plot_style=="hillshade" and variable=="face_elevation").
        label : str | None, optional
            A label for the plot. If None, no label will be added.
        scalebar : bool, optional
            If True, a scalebar will be added to the plot. Default is False for global surfaces.
        colorbar : bool, optional
            If True, a colorbar will be added to the plot when using "map" plot_style or "hillshade" with a variable overlay. Default is True.
        show : bool, optional
            If True, the plot will be displayed. Default for local surfaces is True.
        save : bool, optional
            If True, the plot will be saved to the default plot directory. Default is False.
        ax : matplotlib.axes.Axes, optional
            An existing Axes object to plot on. If None, a new figure and axes will be created.
        close_when_done : bool, optional
            If True, the figure will be closed after plotting. Default is True when save is True and show is False, and False otherwise.
        minimum_plot_width : float, optional
            Because the width of the plot is determined by the number of faces, small regions will generate small plots with labels that are hard to read. This parameter sets a lower limit to the width of the image that is generated by the plot. By default it is 800. Set to None to turn it off.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        matplotlib.axes.Axes
            A Matplotlib Axes object containing the plot.
        """
        if scalebar is None:
            scalebar = False
        return self._full().plot(
            variable_name=variable_name,
            variable=variable,
            plot_style=plot_style,
            filename=filename,
            cmap=cmap,
            interval=interval,
            label=label,
            scalebar=scalebar,
            colorbar=colorbar,
            show=show,
            save=save,
            ax=ax,
            minimum_plot_width=minimum_plot_width,
            **kwargs,
        )

    def pyvista_plotter(
        self,
        variable_name: str | None = None,
        variable: ArrayLike | None = None,
        interval: int | None = None,
        theme: str | None = "cratermaker",
        transparent_background: bool | None = None,
        plotter: pv.Plotter | None = None,
        enable_interactive: bool = True,
        log_scale: bool = False,
        **kwargs: Any,
    ) -> pv.Plotter:
        """
        Show the surface region using an interactive 3D plot with PyVista.

        Parameters
        ----------
        variable_name : str, optional
            The name of the variable to plot. If the name of the variable is not already stored on the surface mesh, then the `variable` argument must also be passed. Default is None, which will plot the surface with a uniform light grey matte material.
        variable: (n_face) array, optional
            An array face values that will be used to color the surface mesh. This is required if `variable_name` is not stored on the mesh.
        interval : int | None, optional
            The interval number of the surface to show. If None, the currently loaded surface data will be displayed. Default is None.
        theme : str, optional
            The PyVista theme to use for the plot. If None, the default PyVista theme will be used. Default is "cratermaker".
        transparent_background : bool, optional
            If True, the background of the plot will be transparent. Default is None, which will use the default background setting for the chosen plot theme.
        plotter : pv.Plotter, optional
            An existing PyVista Plotter object to use for the plot. If None, a new Plotter object will be created. Default is None.
        enable_interactive : bool, optional
            If True, the key events for the plotter will be updated to include custom events for navigating between intervals, cycling scalar variables, and toggling log scale. Default is True.
        log_scale : bool, optional
            If True, use a logarithmic (base-10) color scale for scalar values. Non-positive values are clamped to the bottom of the colorbar; press ``g`` during an interactive session to toggle between linear and log scale. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        pyvista.Plotter
            The PyVista Plotter object for further customization.
        """
        return self._full().pyvista_plotter(
            variable_name=variable_name,
            variable=variable,
            interval=interval,
            theme=theme,
            transparent_background=transparent_background,
            plotter=plotter,
            enable_interactive=enable_interactive,
            log_scale=log_scale,
            **kwargs,
        )

    def compute_distances(
        self,
        locations: ArrayLike,
        reference_location: PairOfFloats,
    ) -> NDArray[np.float64]:
        """
        Calculate the great circle distance between one point and one or more other points in meters.

        Parameters
        ----------
        locations : FloatLike or ArrayLike
            Array of (lon, lat) locations of the second point or array of points in degrees.
        reference_location : PairOfFloats
            (lon, lat) location of the reference point in degrees.

        Returns
        -------
        NDArray
            Great circle distance between the two points in meters.

        Notes
        -----
        This is a wrapper for a compiled Rust function and is intended to be used as a helper to calculate_face_and_node_distances.
        """
        return self._full().compute_distances(locations=locations, reference_location=reference_location)

    def compute_bearings(
        self,
        locations: ArrayLike,
        reference_location: PairOfFloats,
    ) -> NDArray[np.float64]:
        """
        Calculate the initial bearing relative to North from one point to one or more other points in degrees.

        Parameters
        ----------
        locations : ArrayLike
            Longitude and latitude of the second point or array of points in degrees.
        reference_location : PairOfFloats
            Longitude and latitude of the first point in degrees.

        Returns
        -------
        NDArray
            Initial bearing from the first point to the second point or points in degrees.
        """
        return self._full().compute_bearings(locations=locations, reference_location=reference_location)

    def compute_location_from_distance_bearing(
        self,
        distances: FloatLike | ArrayLike,
        bearings: FloatLike | ArrayLike,
        reference_location: PairOfFloats,
    ) -> NDArray[np.float64]:
        """
        Calculate the longitude and latitude of one or more points given a reference point, initial bearings, and distances.

        Parameters
        ----------
        distances : FloatLike or ArrayLike
            Great circle distance from the reference point to the target point or points in meters.
        bearings : FloatLike or ArrayLike
            Initial bearing from the reference point to the target point or points in degrees.
        reference_location : PairOfFloats
            Longitude and latitude of the reference point in degrees.

        Returns
        -------
        NDArray
            Longitude and latitude of the target point or points in degrees.
        """
        return self._full().compute_location_from_distance_bearing(
            distances=distances,
            bearings=bearings,
            reference_location=reference_location,
        )

    @staticmethod
    def _compute_elevation_to_cartesian(position: NDArray, elevation: NDArray) -> NDArray:
        """
        Convert elevation values to Cartesian coordinates.

        Parameters
        ----------
        position : NDArray
            The position of the points in Cartesian coordinates.
        elevation : NDArray
            The elevation values to convert.

        Returns
        -------
        NDArray
            The Cartesian coordinates of the points with the given elevation.
        """
        runit = position / np.linalg.norm(position, axis=1, keepdims=True)

        return position + elevation[:, np.newaxis] * runit

    def read_saved_output(self, interval: int | None = None, reset: bool = False, **kwargs: Any) -> UxDataset:
        """
        Load the grid and data files into a UxDataset object.

        Parameters
        ----------
        interval : int, optional
            Interval number to read from the data files. Default is None (all saved intervals)
        reset : bool, optional
            Flag to indicate whether to reset the surface. If True it reads in the grid but creates an empty dataset. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        UxDataset
            An initialized UxDataset object containing the grid and data.
        """
        return self._full().read_saved_output(interval=interval, reset=reset, **kwargs)

    def _load_from_files(self, interval: int = -1, reset: bool = False, regrid: bool = False, **kwargs: Any) -> None:
        """
        Load the grid and data files into the surface object.

        This function loads the grid file and data files from the specified directory. If the grid file does not exist, it will attempt to create a new grid.  If the data files do not exist, it will create an empty dataset. If reset is True, it will delete all data files except the grid file.

        Parameters
        ----------
        interval : int, optional
            Interval number to read from the data files. Default is -1 (the last saved interval).
        reset : bool, optional
            Flag to indicate whether to reset the surface. Default is False.
        regrid : bool, optional
            Flag to indicate whether to regrid the surface. Default is False.
        """
        # Get the names of all data files in the data directory that are not the grid file
        regrid = self._regrid_if_needed(regrid=regrid, reset=reset, **kwargs)
        reset = reset or regrid
        self.is_new = reset
        ask_overwrite = self.ask_overwrite  # Store this in case of regridding. If regridding, we need it to be False for the reset
        if regrid:
            self.ask_overwrite = False

        # Read in only the last saved data file
        uxds = self.read_saved_output(interval=interval, reset=reset, **kwargs)
        if "interval" in uxds.dims:
            uxds = uxds.isel(interval=-1)
        object.__setattr__(self, "_uxds", uxds)

        if reset:
            self.reset(**kwargs)
        else:
            self._ragged.clear()
            if self._has_zarr_store():
                loaded_ragged = self.read_saved_ragged(interval=interval)
                self._ragged.update(loaded_ragged)
            # Upgrade legacy dense 2D (n_face, n_layer) uint64 tag arrays (e.g. crater_id) into RaggedFaceData
            for vname in list(uxds.data_vars):
                da = uxds[vname]
                if (
                    vname not in self._ragged
                    and da.ndim == 2
                    and da.dims[0] == "n_face"
                    and "layer" in da.dims
                    and np.issubdtype(da.dtype, np.unsignedinteger)
                ):
                    self._ragged[vname] = surface_bindings.RaggedFaceData.from_dense_u64(
                        np.ascontiguousarray(da.values, dtype=np.uint64),
                        attrs=dict(da.attrs),
                    )
                    del uxds[vname]

        self.ask_overwrite = ask_overwrite  # Restore in case we had to set it to False for the reset during regridding

        return

    def _save_grid(self, node_lon: NDArray, node_lat: NDArray, face_node_connectivity: NDArray) -> None:
        """
        Write a newly generated grid topology to the grid store and update the face sizes from it.

        Parameters
        ----------
        node_lon, node_lat : NDArray
            Node longitude and latitude in degrees.
        face_node_connectivity : NDArray
            Indices of the nodes of each face, counter-clockwise, padded with ``INT_FILL_VALUE``.
        """
        lon_c = np.ascontiguousarray(node_lon, dtype=np.float64)
        lat_c = np.ascontiguousarray(node_lat, dtype=np.float64)
        fnc_c = np.ascontiguousarray(face_node_connectivity, dtype=np.int64)
        grid_id = self._id
        save_grid(self.grid_file, lon_c, lat_c, fnc_c, grid_id)
        if not self._is_same_grid:
            raise ValueError("Grid file does not match the expected parameters.")
        grid, handle = surface_bindings.build_surface_grid_with_handle(lon_c, lat_c, fnc_c)
        attrs: dict[str, Any] = {
            "cratermaker_format": "grid-v1",
            "n_face": int(grid["n_face"]),
            "n_node": int(grid["n_node"]),
        }
        if grid_id is not None:
            attrs["_id"] = grid_id
        uxgrid = uxgrid_from_arrays(grid, attrs)
        zarr_meta = self.grid_file / "zarr.json"
        mtime_ns = zarr_meta.stat().st_mtime_ns if zarr_meta.exists() else None
        object.__setattr__(self, "_grid_handle", handle)
        object.__setattr__(self, "_cached_uxgrid", (str(self.grid_file), mtime_ns, uxgrid))
        self._compute_face_size(grid["face_areas"])
        return

    def _load_uxgrid(self) -> uxr.Grid:
        """Load the grid store as a UXarray Grid, reusing the in-memory build when already up to date."""
        if not self.grid_file.exists():
            raise ValueError(f"No grid file found at {self.grid_file}.")
        zarr_meta = self.grid_file / "zarr.json"
        mtime_ns = zarr_meta.stat().st_mtime_ns if zarr_meta.exists() else None
        cached = self.__dict__.get("_cached_uxgrid")
        if cached is not None and cached[0] == str(self.grid_file) and cached[1] == mtime_ns:
            return cached[2]
        arrays, attrs, handle = surface_bindings.load_surface_grid_with_handle(self.grid_file)
        uxgrid = uxgrid_from_arrays(arrays, attrs)
        object.__setattr__(self, "_grid_handle", handle)
        object.__setattr__(self, "_cached_uxgrid", (str(self.grid_file), mtime_ns, uxgrid))
        return uxgrid

    def _generate_grid(self, **kwargs: Any) -> None:
        """
        Generate a tessellated mesh of a sphere based on the particular Surface component that is being used.
        """
        from uxarray.constants import INT_FILL_VALUE

        points = self._generate_face_distribution(**kwargs)
        pts_arr = np.asarray(points, dtype=np.float64)
        if pts_arr.ndim == 2 and pts_arr.shape[0] == 3 and pts_arr.shape[1] != 3:
            pts_arr = pts_arr.T
        pts = np.ascontiguousarray(pts_arr, dtype=np.float64)
        node_lon, node_lat, face_node_conn = surface_bindings.build_spherical_voronoi(
            pts,
            float(_COINCIDENT_NODE_TOLERANCE * self.pix / self.radius),
            int(INT_FILL_VALUE),
        )
        self._save_grid(node_lon, node_lat, face_node_conn)
        return

    def _expected_grid_counts(self) -> tuple[int, int] | None:
        """Return expected ``(n_face, n_node)`` if known analytically for this surface type, else None."""
        return None

    def _check_same_grid(self, allow_legacy: bool = False) -> bool:
        """Check if the existing grid matches the one defined by the current parameters (metadata-only read).

        When ``allow_legacy`` is True (i.e. loading an archived run with ``reset=False`` and ``regrid=False``),
        an existing structurally valid grid store whose dimensions match any saved store is accepted even if its
        ``_id`` hash was produced by an older Cratermaker grid-geometry version.
        """
        try:
            grid_attrs = surface_bindings.read_grid_attrs(self.grid_file)
            id_matches = grid_attrs.get("_id") == self._id
            if not id_matches and not allow_legacy:
                return False

            n_face = int(grid_attrs.get("n_face", 0))
            n_node = int(grid_attrs.get("n_node", 0))
            if n_face <= 0 or n_node <= 0:
                return False

            expected = self._expected_grid_counts()
            if expected is not None and (n_face, n_node) != expected:
                return False

            # Also verify saved Zarr store dimensions match the grid if a store already exists
            if self._has_zarr_store():
                import json

                with (self.zarr_store_path / "cratermaker_index.json").open(encoding="utf-8") as mf:
                    manifest = json.load(mf)
                for var_map in (manifest.get("static_vars", {}), *(s.get("schema", {}) for s in manifest.get("shards", []))):
                    for meta in var_map.values():
                        dims = meta.get("dims", [])
                        shape = meta.get("shape", [])
                        for dname, dlen in zip(dims, shape, strict=False):
                            if dname == "n_face" and int(dlen) != n_face:
                                return False
                            if dname == "n_node" and int(dlen) != n_node:
                                return False
                for rshard in manifest.get("ragged_shards", []):
                    for rmeta in rshard.get("datasets", {}).values():
                        if int(rmeta.get("n_face", n_face)) != n_face:
                            return False
        except Exception:
            # Failed to open an old file for whatever reason, so we'll need to regrid
            if not self.quiet:
                print("Generating a new grid.")
            return False
        else:
            return True

    @property
    def _is_same_grid(self):
        """Check if the existing grid matches the one defined by the current parameters (metadata-only read)."""
        return self._check_same_grid(allow_legacy=False)

    def _regrid_if_needed(
        self,
        regrid: bool = False,
        reset: bool = False,
        allow_legacy: bool = False,
        **kwargs: Any,
    ) -> bool:
        """
        Check if the existing grid matches the desired parameters determine if regridding is necessary.

        This function checks if a grid file exists and matches the specified parameters based on a unique hash generated from these
        parameters. If the grid does not exist or does not match the parameters it generates a new grid and returns True.

        Parameters
        ----------
        regrid: bool, optional
            Flag to force regridding even if the grid file exists. Default is False.
        reset: bool, optional
            Flag to indicate whether to reset the surface. Default is False.
        allow_legacy: bool, optional
            When True (and ``reset`` is False), allow structurally valid archived grids whose ``_id`` hash came
            from an older grid-geometry version. Only enabled when loading an existing simulation directly from
            its saved YAML config with no changed parameters. Default is False.

        Returns
        -------
        bool
            A boolean indicating whether grid was regenerated.
        """
        # Find out if the file exists, if it does't we'll need to make a new grid
        self.output_dir.mkdir(parents=True, exist_ok=True)
        if not regrid and not self.grid_file.exists() and self.legacy_grid_file.exists():
            convert_legacy_grid_file(self.legacy_grid_file, self.grid_file)
        regrid = regrid or not self.grid_file.exists()

        if not regrid:
            regrid = not self._check_same_grid(allow_legacy=allow_legacy and not reset)

        if regrid:
            if not self.quiet:
                print("Creating a new grid")
            if self.zarr_store_path.exists():
                shutil.rmtree(self.zarr_store_path, ignore_errors=True)
            object.__setattr__(self, "_surface_store", None)
            object.__setattr__(self, "_static_vars_synced", False)
            object.__setattr__(self, "_grid_handle", None)
            object.__setattr__(self, "_cached_uxgrid", None)
            self._generate_grid(**kwargs)

        return regrid

    @property
    def is_global(self) -> bool:
        """Whether the surface's mesh covers the whole sphere at its resolution (True; False for surfaces whose fine mesh is a local region, such as hireslocal)."""
        return True

    def _full(self) -> LocalSurface:
        return LocalSurface(
            self,
            face_indices=slice(None),
            node_indices=slice(None),
            edge_indices=slice(None),
        )

    def _has_zarr_store(self) -> bool:
        """Return True if a Zarr v3 sharded surface store exists in the output directory."""
        return (self.zarr_store_path / "cratermaker_index.json").exists()

    def _get_surface_store(self, create: bool = True):
        """Return the Rust Zarr v3 SurfaceStore for this surface, creating it if requested."""
        store = self._surface_store
        if store is not None and self._has_zarr_store():
            return store
        if not create and not self._has_zarr_store():
            return None
        self.output_dir.mkdir(parents=True, exist_ok=True)
        store = surface_bindings.SurfaceStore(
            str(self.zarr_store_path),
            shard_size=self._shard_size,
            storage_precision=self._storage_precision,
        )
        object.__setattr__(self, "_surface_store", store)
        object.__setattr__(self, "_static_vars_synced", False)
        return store

    def get_saved_interval_numbers(self) -> tuple[list[int] | None, ...] | None:
        """Return saved interval numbers from the Zarr store if present, else legacy NetCDF files."""
        if self._has_zarr_store():
            store = self._get_surface_store(create=False)
            return (store.get_saved_interval_numbers(), [])
        return super().get_saved_interval_numbers()

    def get_time_variables(self, interval: int | None = None, **kwargs: Any) -> xr.DataArray | None:
        """Return saved time variables (metadata-only O(1) read when using the Zarr store)."""
        if self._has_zarr_store():
            store = self._get_surface_store(create=False)
            tv_map = store.get_time_variables(interval=interval)
            if not tv_map:
                return xr.DataArray()
            intervals = sorted(tv_map.keys())
            all_keys = sorted({k for d in tv_map.values() for k in d})
            coord_dict = {
                k: ("interval", np.asarray([tv_map[iv].get(k, np.nan) for iv in intervals], dtype=np.float64))
                for k in all_keys
            }
            return xr.DataArray(
                data=np.asarray(intervals, dtype=np.int64),
                dims=["interval"],
                name="interval",
                coords=coord_dict,
            )
        return super().get_time_variables(interval=interval, **kwargs)

    def _save_data(
        self,
        ds: xr.Dataset | xr.DataArray,
        interval: int = 0,
        filename: Path | None = None,
        reset: bool = False,
        time_variables: dict[str, Any] | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Save the data to the specified directory.

        When `filename` is None (default), writes to the Rust Zarr v3 keyframe-sharded store (`surface.zarr`).
        When an explicit `filename` is provided, writes a standalone NetCDF4 file to that path.
        """
        if isinstance(ds, xr.DataArray):
            ds = ds.to_dataset()

        if filename is None:
            has_interval_dim = "interval" in ds.dims
            ds_squeezed = ds.isel(interval=0) if has_interval_dim else ds
            tv_out: dict[str, float] = {}
            if time_variables is not None:
                for tk, tv in time_variables.items():
                    tv_out[str(tk)] = float(np.asarray(tv).ravel()[0]) if not isinstance(tv, int | float) else float(tv)
            static_vars: dict[str, tuple[list[str], NDArray, dict[str, Any]]] = {}
            dynamic_vars: dict[str, tuple[list[str], NDArray, dict[str, Any]]] = {}
            skip_static = bool(self.__dict__.get("_static_vars_synced", False))

            squeezed_vars = ds_squeezed.variables
            for name in ds.data_vars:
                v_orig = ds.variables[name]
                v_sq = squeezed_vars[name]
                if v_sq.dims == () or (has_interval_dim and v_orig.dims == ("interval",)):
                    if name not in tv_out:
                        tv_out[name] = float(np.asarray(v_orig.data).ravel()[0])
                    continue
                if name in _STATIC_VAR_NAMES and skip_static:
                    continue
                arr = np.ascontiguousarray(v_sq.data)
                dims = list(v_sq.dims)
                attrs = dict(v_sq.attrs)
                if name in _STATIC_VAR_NAMES:
                    static_vars[name] = (dims, arr, attrs)
                else:
                    dynamic_vars[name] = (dims, arr, attrs)

            store = self._get_surface_store(create=True)
            if static_vars:
                store.save_static(static_vars)
                object.__setattr__(self, "_static_vars_synced", True)
            store.save_interval(int(interval), dynamic_vars, tv_out)
            comp_model = self._ragged._live_comp_model() if isinstance(self._ragged, _RaggedDict) else None
            comp_stack = comp_model._stack if comp_model is not None else None
            if dict.__len__(self._ragged) > 0 or comp_stack is not None:
                store.save_ragged_interval(int(interval), self._ragged, composition=comp_stack)
            return

        # Explicit custom filename -> write standalone NetCDF4 file
        if "interval" not in ds.dims:
            ds = ds.expand_dims(["interval"])
        if "interval" not in ds.coords:
            ds = ds.assign_coords({"interval": [interval]})

        ds.load()
        from cratermaker.utils.general_utils import default_netcdf_engine

        nc_engine = kwargs.pop("engine", None) or default_netcdf_engine()
        filename = Path(filename)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True, **kwargs) as temp_dir:
            data_file = self.output_dir / filename
            if data_file.exists():
                try:
                    with xr.open_mfdataset(data_file, engine=nc_engine) as ds_old:
                        ds_old = ds_old.load()
                    ds_file = ds.merge(ds_old, compat="override")
                except Exception:
                    ds_file = ds
            else:
                ds_file = ds

            temp_file = Path(temp_dir) / filename

            comp = {"zlib": True, "complevel": 1, "shuffle": True}
            encoding = dict.fromkeys(ds_file.data_vars, comp)
            ds_file.to_netcdf(temp_file, engine=nc_engine, encoding=encoding)
            ds_file.close()
            ds.close()
            shutil.move(temp_file, data_file)

        return

    def _add_new_data(
        self,
        name: str,
        long_name: str | None = None,
        units: str | None = None,
        data: FloatLike | NDArray | None = None,
        isfacedata: bool = True,
        save_to_file: bool = False,
        interval: int = 0,
        dtype=np.float64,
        **kwargs: Any,
    ) -> None:
        """
        Generate either a node or face data variable and optionally save it to a file. If the data variable already exists, it will be overwritten.

        Parameters
        ----------
        name : str
            Name of the data variable. This will also be used as the data file name.
        long_name : str, optional
            Long name of the data variable that will be saved as an attribute.
        units : str, optional
            Units of the data variable that will be saved as an attribute.
        data : scalar or array-like
            Data file to be saved. If data is a scalar, then the data file will be filled with that value. If data is an array, then the data file will be filled with the array values. The data array must have the same size as the number of faces or nodes in the grid.
        isfacedata : bool, optional
            Flag to indicate whether the data is face data or node data. Default is True.
        save_to_file: bool, optional
            Specify whether the data should be saved to a file. Default is False.
        interval : int, optional, default 0
            The interval number to use when saving the data to the data file.
        dtype : data-type, optional
            The data type of the data variable. Default is np.float64.
        **kwargs : Any
            |kwargs|
        """
        _ = kwargs.pop("resampling_order", None)
        uxgrid = self._load_uxgrid() if self.uxgrid is None else self.uxgrid
        if long_name is None and units is None:
            attrs = None
        else:
            attrs = {}
            if long_name:
                attrs["long_name"] = long_name
            if units:
                attrs["units"] = units

        if isfacedata:
            dims = "n_face"
            size = uxgrid.n_face
        else:
            dims = "n_node"
            size = uxgrid.n_node

        if data is None:
            data = np.zeros(size, dtype=dtype)
        elif np.isscalar(data):
            data = np.full(size, data, dtype=dtype)
        else:
            if data.size != size:
                raise ValueError("data must have the same size as the number of faces or nodes in the grid")
        uxda = UxDataArray(data=data, dims=dims, attrs=attrs, name=name, uxgrid=uxgrid, **kwargs)

        self._uxds[name] = uxda
        if name in _STATIC_VAR_NAMES:
            object.__setattr__(self, "_static_vars_synced", False)

        if save_to_file:
            self._save_data(uxda, interval=interval, **kwargs)
        return

    def _generate_face_distribution(self, **kwargs: Any) -> NDArray:
        """Return unit-sphere face center points ``(3, n)`` for subclasses that use the default Voronoi grid generator."""
        raise NotImplementedError(f"{type(self).__name__} must implement _generate_face_distribution or override _generate_grid.")

    def _compute_face_size(self, face_areas: NDArray[np.float64] | None = None) -> None:
        """
        Compute the effective pixel size of the mesh based on the face areas.

        Parameters
        ----------
        face_areas : NDArray, optional
            The face areas on the unit sphere. If not set, they are taken from the current grid.
        """
        if face_areas is None:
            if self.uxgrid is None:
                return
            face_areas = self.uxgrid.face_areas.data
        self._face_area = face_areas * self.radius**2
        self._face_size = np.sqrt(self._face_area)
        self._pix_mean = float(self._face_size.mean().item())
        self._pix_std = float(self._face_size.std().item())
        self._pix_min = float(self._face_size.min().item())
        self._pix_max = float(self._face_size.max().item())
        return

    def get_location_extents(self, location: PairOfFloats, radius: FloatLike) -> tuple[float, float, float, float]:
        """
        Computes the longitude and latitude extents of a given region.

        Parameters
        ----------
        location : PairOfFloats
            The center of the region.
        radius : FloatLike
            The radius of the region.

        Returns
        -------
        lon_min : float
            Minimum longitude in degrees.
        lon_max : float
            Maximum longitude in degrees.
        lat_min : float
            Minimum latitude in degrees.
        lat_max : float
            Maximum latitude in degrees.

        """
        lon0, lat0 = location
        return surface_bindings.location_extents_deg(
            float(lon0),
            float(lat0),
            float(radius),
            float(self.target.radius),
        )

    @property
    def _hashvars(self):
        """
        The variables used to generate the hash.
        """
        return [self.component_name, self.target.name, self.radius]

    @property
    def _id(self):
        """
        The hash id of the grid. This is used for determining if the grid needs to be regridded.
        """
        combined = ":".join(str(v) for v in self._hashvars)
        combined += f":{_GRID_BUILDER_VERSION}"
        hash_object = hashlib.sha256(combined.encode())
        return hash_object.hexdigest()

    @property
    def resolution(self) -> float:
        """Characteristic face resolution of the surface in meters (alias for :py:attr:`pix`)."""
        return self.pix

    @property
    def uxds(self) -> UxDataset:
        """The data associated with the surface as an instance of UxDataset."""
        return self._uxds

    @property
    def uxgrid(self):
        """The grid object as an instance of a UxArray Grid."""
        if self.uxds is not None:
            return self.uxds.uxgrid

    @property
    def gridtype(self):
        """The name of the grid type."""
        return self._component_name

    @property
    def grid_file(self) -> Path:
        """Path to the grid store (``grid.zarr``) holding the mesh topology."""
        return self.output_dir / f"{self._grid_file_prefix}.zarr"

    @property
    def legacy_grid_file(self) -> Path:
        """Path to the legacy UGRID NetCDF grid file (``grid.nc``) written by older versions of Cratermaker."""
        return self.output_dir / f"{self._grid_file_prefix}.{self._output_file_extension}"

    @property
    def zarr_store_path(self) -> Path:
        """Path to the sharded Zarr v3 surface history store."""
        return self.output_dir / f"{self._output_file_prefix}.zarr"

    @property
    def target(self):
        """The Target object associated with this Surface object."""
        return self._target

    @target.setter
    def target(self, value):
        from cratermaker.components.target import Target

        self._target = Target.maker(value, **vars(self.common_args))
        return

    @property
    def pix(self) -> float:
        """The effective pixel size of the mesh in meters."""
        if self._pix is None:
            self._pix = self.pix_mean
        return self._pix

    @property
    def pix_mean(self) -> float:
        """The mean pixel size of the mesh in meters."""
        if self._pix_mean is None and self.uxgrid is not None:
            self._compute_face_size()
        return self._pix_mean

    @property
    def pix_std(self) -> float:
        """The standard deviation of the pixel size of the mesh in meters."""
        if self._pix_std is None and self.uxgrid is not None:
            self._compute_face_size()
        return self._pix_std

    @property
    def pix_min(self) -> float:
        """The minimum pixel size of the mesh in meters."""
        if self._pix_min is None and self.uxgrid is not None:
            self._compute_face_size()
        return self._pix_min

    @property
    def pix_max(self) -> float:
        """The maximum pixel size of the mesh in meters."""
        if self._pix_max is None and self.uxgrid is not None:
            self._compute_face_size()
        return self._pix_max

    @property
    def radius(self) -> float:
        """Radius of the target body in meters."""
        return self.target.radius

    @property
    def area(self) -> float:
        """Total surface area of the target body in m²."""
        if self._area is None:
            self._area = float(self.face_area.sum())
        return self._area

    @property
    def face_area(self) -> NDArray[np.float64]:
        """An array of areas of each individual face in m²."""
        if self._face_area is None:
            self._compute_face_size()
        return self._face_area

    @property
    def face_size(self) -> NDArray[np.float64]:
        """The effective size of each face in meters, which is simply the square root of the face area, but is useful for certain comparisons and is equivalent to the `pix` variable from CTEM."""
        if self._face_size is None:
            self._compute_face_size()
        return self._face_size

    @property
    def smallest_length(self) -> float:
        """The smallest length of the mesh in meters."""
        if self._smallest_length is None:
            self._smallest_length = float(np.min(self.face_size) * _SMALLFAC)
        return self._smallest_length

    @property
    def face_lat(self) -> NDArray[np.float64]:
        """Latitude of the center of each face in degrees."""
        if self._face_lat is None:
            self._face_lat = self.uxgrid.face_lat.data
        return self._face_lat

    @property
    def face_lon(self) -> NDArray[np.float64]:
        """Longitude of the center of each face in degrees."""
        if self._face_lon is None:
            self._face_lon = self.uxgrid.face_lon.data
        return self._face_lon

    @property
    def face_x(self) -> NDArray[np.float64]:
        """Cartesian x location of the center of each face in meters."""
        if self._face_x is None:
            self._face_x = self.uxgrid.face_x.data * self.radius
        return self._face_x

    @property
    def face_y(self) -> NDArray[np.float64]:
        """Cartesian y location of the center of each face in meters."""
        if self._face_y is None:
            self._face_y = self.uxgrid.face_y.data * self.radius
        return self._face_y

    @property
    def face_z(self) -> NDArray[np.float64]:
        """Cartesian z location of the center of each face in meters."""
        if self._face_z is None:
            self._face_z = self.uxgrid.face_z.data * self.radius
        return self._face_z

    @property
    def node_lat(self) -> NDArray[np.float64]:
        """Latitude of each node in degrees."""
        if self._node_lat is None:
            self._node_lat = self.uxgrid.node_lat.data
        return self._node_lat

    @property
    def node_lon(self) -> NDArray[np.float64]:
        """Longitude of each node in degrees."""
        if self._node_lon is None:
            self._node_lon = self.uxgrid.node_lon.data
        return self._node_lon

    @property
    def node_x(self) -> NDArray[np.float64]:
        """Cartesian x location of each node in meters."""
        if self._node_x is None:
            self._node_x = self.uxgrid.node_x.data * self.radius
        return self._node_x

    @property
    def node_y(self) -> NDArray[np.float64]:
        """Cartesian y location of each node in meters."""
        if self._node_y is None:
            self._node_y = self.uxgrid.node_y.data * self.radius
        return self._node_y

    @property
    def node_z(self) -> NDArray[np.float64]:
        """Cartesian z location of each node in meters."""
        if self._node_z is None:
            self._node_z = self.uxgrid.node_z.data * self.radius
        return self._node_z

    @property
    def face_indices(self) -> NDArray[np.int64]:
        """The indices of the faces of the surface."""
        if self._face_indices is None:
            self._face_indices = self.uxds.n_face.data
        return self._face_indices

    @property
    def node_indices(self) -> NDArray[np.int64]:
        """The indices of the nodes of the surface."""
        if self._node_indices is None:
            self._node_indices = self.uxds.n_node.data
        return self._node_indices

    @property
    def edge_indices(self) -> NDArray[np.int64]:
        """The indices of the edges of the surface."""
        if self._edge_indices is None:
            self._edge_indices = np.arange(self.uxgrid.n_edge, dtype=np.int64)
        return self._edge_indices

    def _compute_face_bins(self) -> None:
        """
        Compute the face bins based on the face areas. This is used to bin faces by their area for crater generation.
        """
        areas = np.ascontiguousarray(self.face_area, dtype=np.float64)
        (
            self._face_bin_indices,
            self._face_bin_area,
            self._face_bin_argmin,
            self._face_bin_argmax,
        ) = surface_bindings.compute_face_bins(areas)
        return

    @property
    def face_bin_indices(self) -> list[NDArray]:
        """
        Faces binned based on their area.

        All faces within a factor of 2 in area are in the same bin. This property returns a list of face indices lists for each bin.
        The keys are the bin indices, and the values are lists of face indices of faces within that bin.

        This is used when generating craters on surfaces with varying face sizes, so that the smallest crater is sized for the smallest face of a particular bin, rather than for the entire surface.
        """
        if self._face_bin_indices is None:
            self._compute_face_bins()

        return self._face_bin_indices

    @property
    def face_bin_area(self) -> list[float]:
        """The total area of all faces in each bin in m²."""
        if self._face_bin_area is None:
            self._compute_face_bins()

        return self._face_bin_area

    @property
    def face_bin_argmin(self) -> list[int]:
        """The index of the smallest face in each bin."""
        if self._face_bin_argmin is None:
            self._compute_face_bins()

        return self._face_bin_argmin

    @property
    def face_bin_argmax(self) -> list[int]:
        """The index of the largest face in each bin."""
        if self._face_bin_argmax is None:
            self._compute_face_bins()

        return self._face_bin_argmax

    @property
    def face_bin_min_areas(self) -> list[float]:
        """The area of the smallest face in each bin in m²."""
        if self._face_bin_argmin is None:
            self._compute_face_bins()

        return [float(self.face_area[face_index]) for face_index in self.face_bin_argmin]

    @property
    def face_bin_max_areas(self) -> list[float]:
        """The area of the largest face in each bin in m²."""
        if self._face_bin_argmax is None:
            self._compute_face_bins()

        return [float(self.face_area[face_index]) for face_index in self.face_bin_argmax]

    @property
    def face_bin_min_sizes(self) -> list[float]:
        """The effective size of the smallest face in each bin in meters."""
        if self._face_bin_argmin is None:
            self._compute_face_bins()

        return [float(self.face_size[face_index]) for face_index in self.face_bin_argmin]

    @property
    def face_bin_max_sizes(self) -> list[float]:
        """The effective size of the largest face in each bin in meters."""
        if self._face_bin_argmax is None:
            self._compute_face_bins()

        return [float(self.face_size[face_index]) for face_index in self.face_bin_argmax]

    @property
    def n_face(self) -> int:
        """Total number of faces."""
        return int(self.uxgrid.n_face)

    @property
    def n_node(self) -> int:
        """Total number of nodes."""
        return int(self.uxgrid.n_node)

    @property
    def n_edge(self) -> int:
        """Total number of edges."""
        return int(self.uxgrid.n_edge)

    @property
    def n_nodes_per_face(self) -> NDArray[np.int64]:
        """
        The number of nodes that make up each face.

        Dimensions: `(n_face, )`
        """
        if self._n_nodes_per_face is None:
            self._n_nodes_per_face = self.uxgrid.n_nodes_per_face.data
        return self._n_nodes_per_face

    @property
    def n_max_face_faces(self) -> int:
        """The maximum number of faces that surround a face."""
        if self._n_max_face_faces is None:
            self._n_max_face_faces = int(self.uxgrid.n_max_face_faces)
        return self._n_max_face_faces

    @property
    def edge_face_distance(self) -> NDArray[np.float64]:
        """Distances between the centers of the faces that saddle each edge in meters."""
        if self._edge_face_distance is None:
            self._edge_face_distance = self._get_grid_handle().edge_face_distance(float(self.radius))
        return self._edge_face_distance

    @property
    def edge_length(self) -> NDArray[np.float64]:
        """
        Lengths of each edge in meters.

        Notes
        -----
        This is computed as the distance between the nodes that define the edge
        """
        if self._edge_lengths is None:
            self._edge_lengths = self._get_grid_handle().edge_length(float(self.radius))
        return self._edge_lengths

    @property
    def face_node_connectivity(self) -> NDArray[np.int64]:
        """
        Indices of the nodes that make up each face.

        Dimensions: `(n_face, n_max_face_nodes)`

        Nodes are in counter-clockwise order.
        """
        if self._face_node_connectivity is None:
            self._face_node_connectivity = self.uxgrid.face_node_connectivity.data
        return self._face_node_connectivity

    @property
    def face_face_connectivity(self) -> NDArray[np.int64]:
        """
        Indices of the faces that surround each face.

        Dimensions: `(n_face, n_max_face_faces)`
        """
        if self._face_face_connectivity is None:
            self._face_face_connectivity = self.uxgrid.face_face_connectivity.data
        return self._face_face_connectivity

    @property
    def face_edge_connectivity(self) -> NDArray[np.int64]:
        """
        Indices of the edges that surround each face.

        Dimensions (n_face, n_max_face_edges)

        """
        if self._face_edge_connectivity is None:
            self._face_edge_connectivity = self.uxgrid.face_edge_connectivity.data
        return self._face_edge_connectivity

    @property
    def node_face_connectivity(self) -> NDArray[np.int64]:
        """
        Indices of the faces that surround each node.

        Dimensions: `(n_node, n_max_node_faces)`
        """
        if self._node_face_connectivity is None:
            self._node_face_connectivity = self.uxgrid.node_face_connectivity.data
        return self._node_face_connectivity

    @property
    def edge_face_connectivity(self) -> NDArray[np.int64]:
        """
        Indices of the faces that saddle each edge.

        Dimensions (n_edge, 2)

        """
        if self._edge_face_connectivity is None:
            self._edge_face_connectivity = self.uxgrid.edge_face_connectivity.data
        return self._edge_face_connectivity

    @property
    def edge_node_connectivity(self) -> NDArray[np.int64]:
        """
        Indices of the nodes that define each edge.

        Dimensions (n_edge, 2)

        """
        if self._edge_node_connectivity is None:
            self._edge_node_connectivity = self.uxgrid.edge_node_connectivity.data
        return self._edge_node_connectivity

    @property
    def face_tree(self):
        """The BallTree for the face centers, which can be used for efficient spatial queries."""
        if self._face_tree is None:
            self._face_tree = self.uxgrid.get_ball_tree(
                "face centers",
                distance_metric="haversine",
                coordinate_system="spherical",
                reconstruct=True,
            )

        return self._face_tree

    @property
    def node_tree(self):
        """The BallTree for the nodes, which can be used for efficient spatial queries."""
        if self._node_tree is None:
            self._node_tree = self.uxgrid.get_ball_tree(
                "nodes",
                distance_metric="haversine",
                coordinate_system="spherical",
                reconstruct=True,
            )

        return self._node_tree

    @property
    def edge_tree(self):
        """The BallTree for the edge centers, which can be used for efficient spatial queries."""
        if self._edge_tree is None:
            self._edge_tree = self.uxgrid.get_ball_tree(
                "edge centers",
                distance_metric="haversine",
                coordinate_system="spherical",
                reconstruct=True,
            )

        return self._edge_tree

    @staticmethod
    def get_crs(radius: float, name: str, location: tuple[float, float] | None = None) -> CRS:
        """
        Returns either a CRS for a global sphere or a local azimuthal equidistant projection centered at the given location if one is provided.

        Parameters
        ----------
        radius : float
            The radius of the sphere in meters.
        name : str
            The name of the target body.
        location : tuple[float, float] | None, optional
            The location of the center of the azimuthal equidistant projection in degrees. If None, a global CRS is returned. Default is None.
        """
        if location is None:
            wkt = (
                f'GEOGCS["GCS_{name}_global",\n'
                f'    DATUM["D_{name}",\n'
                f'        ELLIPSOID["{name}",{radius:.6f},0,\n'
                f'            LENGTHUNIT["metre",1]]],\n'
                f'    PRIMEM["Reference_Meridian",0,\n'
                f'        ANGLEUNIT["degree",0.0174532925199433]]],\n'
                f"    CS[ellipsoidal,2],\n"
                f'        AXIS["geodetic latitude (Lat)",north,\n'
                f"            ORDER[1],\n"
                f'            ANGLEUNIT["degree",0.0174532925199433]],\n'
                f'        AXIS["geodetic longitude (Lon)",east,\n'
                f"            ORDER[2],\n"
                f'            ANGLEUNIT["degree",0.0174532925199433]],\n'
                f'REMARK["Created by Cratermaker"]]'
            )
        else:
            lon0, lat0 = location
            wkt = (
                f'PROJCRS["Proj_{name}_region_location_{lon0}_{lat0}_Azimuthal_Equidistant",\n'
                f'    BASEGEOGCRS["GCS_{name}_global",\n'
                f'        DATUM["D_{name}",\n'
                f'            ELLIPSOID["{name}",{radius:.6f},0,\n'
                f'                LENGTHUNIT["metre",1]]],\n'
                f'        PRIMEM["Reference_Meridian",0,\n'
                f'            ANGLEUNIT["degree",0.0174532925199433]]],\n'
                f'        CONVERSION["Sphere_Azimuthal_Equidistant",\n'
                f'            METHOD["Azimuthal Equidistant",\n'
                f'                ID["EPSG",1125]],\n'
                f'            PARAMETER["Latitude of natural origin",{lat0},\n'
                f'                ANGLEUNIT["degree",0.0174532925199433],\n'
                f'                ID["EPSG",8801]],\n'
                f'            PARAMETER["Longitude of natural origin",{lon0},\n'
                f'                ANGLEUNIT["degree",0.0174532925199433],\n'
                f'                ID["EPSG",8802]],\n'
                f'            PARAMETER["False easting",0,\n'
                f'                LENGTHUNIT["metre",1],\n'
                f'                ID["EPSG",8806]],\n'
                f'            PARAMETER["False northing",0,\n'
                f'                LENGTHUNIT["metre",1],\n'
                f'                ID["EPSG",8807]]],\n'
                f"        CS[Cartesian,2],\n"
                f'            AXIS["(E)",east,\n'
                f"                ORDER[1],\n"
                f'                LENGTHUNIT["metre",1]],\n'
                f'            AXIS["(N)",north,\n'
                f"                ORDER[2],\n"
                f'                LENGTHUNIT["metre",1]]],\n'
                f'REMARK["Created by Cratermaker"]'
            )

        from pyproj import CRS

        return CRS.from_wkt(wkt)

    @property
    def crs(self) -> CRS:
        """Return a geographic CRS (lon/lat in degrees) on a sphere using the target radius from the surface. Axis order is Lon/East, Lat/North."""
        if self._crs is None:
            self._crs = self.get_crs(radius=self.radius, name=self.target.name)
        return self._crs

    @property
    def is_new(self) -> bool:
        """Whether this surface is newly created or has been loaded from disk and not reset."""
        return self._is_new

    @is_new.setter
    def is_new(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("is_new must be a boolean value.")
        self._is_new = value
        return

    def compute_radial_gradient(self, variable: str | NDArray[np.float64]) -> NDArray[np.float64]:
        """Compute the radial gradient of a face variable on the full surface."""
        return self._full().compute_radial_gradient(variable=variable)

    def compute_azimuthal_gradient(self, variable: str | NDArray[np.float64]) -> NDArray[np.float64]:
        """Compute the azimuthal gradient of a face variable on the full surface."""
        return self._full().compute_azimuthal_gradient(variable=variable)

    def data_composer(self) -> DataComposer:
        """
        Creates a ``DataComposer`` tied to this ``Surface``. This should usually be called in a ``with`` statement.

        Returns
        -------
        DataComposer
        """
        return self._full().data_composer()

    @property
    def face_variables(self) -> list[str]:
        """
        Returns a list of the data variables currently being stored on the faces.
        """
        return self._full().face_variables

    @property
    def node_variables(self) -> list[str]:
        """
        Returns a list of the data variables currently being stored on the nodes.
        """
        return self._full().node_variables

    def measure_morphometry(self, crater: Any, **kwargs: Any):
        """
        Measure morphometric parameters for a ``Crater`` or sequence of ``Crater`` objects on this surface.

        Parameters
        ----------
        crater : Crater or Sequence[Crater]
            Crater object (or sequence of craters) specifying the center ``location`` and initial morphometry guess.
        **kwargs : Any
            Options forwarded to :py:meth:`~cratermaker.components.counting.Counting.measure_morphometry`
            (e.g. ``fast``, ``fit_range``, ``plane_annulus``, ``n_radial_bins``, ``warp_to_rim``, ``use_tags``,
            ``fit_vars``, ``update_crater``).

        Returns
        -------
        MeasuredMorphometry or MeasuredMorphometryBatch
        """
        from cratermaker.components.counting._morphometry import measure_surface_morphometry

        return measure_surface_morphometry(self, crater, **kwargs)




from cratermaker.components.surface.composer import DataComposer  # noqa: E402
from cratermaker.components.surface.local import LocalSurface  # noqa: E402

__all__ = ["Surface", "LocalSurface", "DataComposer", "LOLA_LUNAR_RADIUS"]

import_components(__name__, __path__)
