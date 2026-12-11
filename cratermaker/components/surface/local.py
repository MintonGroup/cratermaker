"""LocalSurface regional mesh view, physics operations, plotting, and export."""

from __future__ import annotations

import shutil
from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import uxarray as uxr
import xarray as xr
from numpy.typing import ArrayLike, NDArray
from uxarray import INT_FILL_VALUE, UxDataset

if TYPE_CHECKING:
    from pyproj import CRS, Transformer

from cratermaker.bindings import basicmoon_bindings, surface_bindings
from cratermaker.components.surface import (
    _STATIC_VAR_NAMES,
    _SUBSURFACE_RAGGED_KEY,
    _VARIABLE_ALIASES,
    Surface,
    _is_raster_source,
    _RaggedDict,
    _resolve_variable_name,
    _unique_indices,
)
from cratermaker.components.surface._export import _LocalSurfaceExportMixin
from cratermaker.components.surface._grid import uxgrid_from_arrays
from cratermaker.components.surface._plotting import _LocalSurfacePlotMixin
from cratermaker.components.surface._raster import _LocalSurfaceRasterMixin
from cratermaker.components.surface.composer import DataComposer
from cratermaker.constants import _VSMALL, FloatLike, PairOfFloats
from cratermaker.core.base import CratermakerBase
from cratermaker.utils.general_utils import format_large_units, validate_and_normalize_location


class LocalSurface(_LocalSurfaceExportMixin, _LocalSurfaceRasterMixin, _LocalSurfacePlotMixin, CratermakerBase):
    """
    Generates a regional view of a subset of the surface mesh without making copies of any of the data.

    Parameters
    ----------
    surface : Surface
        The surface object that contains the mesh data.
    face_indices : NDArray | slice
        The indices of the faces to include in the view.
    node_indices : NDArray | slice | None, optional
        The indices of the nodes to include in the view. If None, all nodes connected to the faces will be extracted when required
    edge_indices : NDArray | slice | None, optional
        The indices of the edges to include in the view. If None, all edges connected to the faces will be extracted when required.
    location : tuple[float, float] | None, optional
        The location of the center of the view in degrees. This is intended to be passed via the extract_region method of Surface.
    region_radius : FloatLike | None, optional
        The radius of the region to include in the view in meters. This is intended to be passed via the extract_region method of Surface.
    reset : bool, optional
        Flag to indicate whether to remove any existing data files in the output directory. Default is True.
    **kwargs : Any
        |kwargs|
    """

    def __init__(
        self,
        surface: Surface,
        face_indices: NDArray | slice,
        node_indices: NDArray | slice | None = None,
        edge_indices: NDArray | slice | None = None,
        location: tuple[float, float] | None = None,
        region_radius: FloatLike | None = None,
        **kwargs: Any,
    ):
        # Fast-path for standard LocalSurface / LocalHiResLocalSurface instantiation on an initialized Surface:
        # avoids Surface.maker, Path.mkdir/resolve syscalls, _warn_deprecated stack inspection, and rng.state serialization.
        if (
            isinstance(surface, Surface)
            and "sim_dir" not in kwargs
            and "seed" not in kwargs
            and kwargs.get("simdir", surface._simdir) is surface._simdir
            and kwargs.get("rng", surface._rng) is surface._rng
            and kwargs.get("rng_seed", surface._rng_seed) == surface._rng_seed
            and (kwargs.get("rng_state") is None or surface._rng is not None)
        ):
            ask_ow = kwargs.get("ask_overwrite")
            if ask_ow is None:
                ask_ow_bool = bool(surface._ask_overwrite)
            elif isinstance(ask_ow, bool):
                ask_ow_bool = ask_ow
            else:
                raise TypeError("ask_overwrite must be a bool")

            if location is not None:
                if (
                    type(location) is tuple
                    and len(location) == 2
                    and type(location[0]) is float
                    and type(location[1]) is float
                    and -180.0 <= location[0] < 180.0
                    and -89.99999 <= location[1] <= 89.99999
                ):
                    loc_norm = location
                else:
                    loc_norm = validate_and_normalize_location(location)
                out_prefix = "local_surface"
                grid_prefix = "local_grid"
                out_pattern = ["local_surface*.nc", "local_grid.nc"]
                reg_rad = region_radius
            else:
                loc_norm = None
                out_prefix = surface._output_file_prefix
                grid_prefix = surface._grid_file_prefix
                out_pattern = surface._output_file_pattern
                reg_rad = surface.radius

            d = self.__dict__
            if "_user_defined" not in d:
                d["_user_defined"] = set()
            d.update(
                _surface=surface,
                _rng=surface._rng,
                _rng_seed=surface._rng_seed,
                _rng_state=None,
                _simdir=surface._simdir,
                _temp_dir=None,
                _output_dir_name=surface._output_dir_name,
                _legacy_output_dir_name=getattr(surface, "_legacy_output_dir_name", None),
                _output_file_pattern=out_pattern,
                _output_file_prefix=out_prefix,
                _grid_file_prefix=grid_prefix,
                _output_file_extension="nc",
                _output_image_file_extension="png",
                _plot_dir_name="plots",
                _export_dir_name="exports",
                _ask_overwrite=ask_ow_bool,
                _save_actions=[],
                _driver_to_extension_map={},
                _uxds=None,
                _uxgrid=None,
                _face_indices=face_indices,
                _node_indices=node_indices,
                _edge_indices=edge_indices,
                _region_radius=reg_rad,
                _location=loc_norm,
                _area=None,
                _n_edge=None,
                _n_face=None,
                _n_node=None,
                _face_distance=None,
                _node_distance=None,
                _face_bearing=None,
                _node_bearing=None,
                _face_area=None,
                _face_lon=None,
                _face_lat=None,
                _edge_length=None,
                _edge_face_distance=None,
                _diffusion_topology=None,
                _edge_face_connectivity=None,
                _edge_node_connectivity=None,
                _face_edge_connectivity=None,
                _face_node_connectivity=None,
                _face_face_connectivity=None,
                _node_face_connectivity=None,
                _crs=None,
                _from_surface=None,
                _to_surface=None,
                _face_proj_x=None,
                _face_proj_y=None,
                _node_proj_x=None,
                _node_proj_y=None,
                _desloped_face_elevation=None,
            )
            return

        object.__setattr__(self, "_surface", Surface.maker(surface))
        super().__init__(**{**kwargs, "simdir": self.surface.simdir})

        object.__setattr__(self, "_uxds", None)
        object.__setattr__(self, "_uxgrid", None)
        object.__setattr__(self, "_face_indices", face_indices)
        object.__setattr__(self, "_node_indices", node_indices)
        object.__setattr__(self, "_edge_indices", edge_indices)
        object.__setattr__(self, "_region_radius", region_radius)
        object.__setattr__(self, "_location", None)
        object.__setattr__(self, "_area", None)
        object.__setattr__(self, "_n_edge", None)
        object.__setattr__(self, "_n_face", None)
        object.__setattr__(self, "_n_node", None)
        object.__setattr__(self, "_face_distance", None)
        object.__setattr__(self, "_node_distance", None)
        object.__setattr__(self, "_face_bearing", None)
        object.__setattr__(self, "_node_bearing", None)
        object.__setattr__(self, "_face_area", None)
        object.__setattr__(self, "_face_lon", None)
        object.__setattr__(self, "_face_lat", None)
        object.__setattr__(self, "_edge_length", None)
        object.__setattr__(self, "_edge_face_distance", None)
        object.__setattr__(self, "_diffusion_topology", None)
        object.__setattr__(self, "_edge_face_connectivity", None)
        object.__setattr__(self, "_edge_node_connectivity", None)
        object.__setattr__(self, "_face_edge_connectivity", None)
        object.__setattr__(self, "_face_node_connectivity", None)
        object.__setattr__(self, "_face_face_connectivity", None)
        object.__setattr__(self, "_node_face_connectivity", None)
        object.__setattr__(self, "_crs", None)
        object.__setattr__(self, "_output_file_extension", "nc")
        object.__setattr__(self, "_from_surface", None)
        object.__setattr__(self, "_to_surface", None)
        object.__setattr__(self, "_face_proj_x", None)
        object.__setattr__(self, "_face_proj_y", None)
        object.__setattr__(self, "_node_proj_x", None)
        object.__setattr__(self, "_node_proj_y", None)
        object.__setattr__(self, "_desloped_face_elevation", None)

        self._output_dir_name = self.surface._output_dir_name
        self._legacy_output_dir_name = getattr(self.surface, "_legacy_output_dir_name", None)

        if location is not None:  # This is a true LocalSurface object
            self._location = validate_and_normalize_location(location)
            self._output_file_prefix = "local_surface"
            object.__setattr__(self, "_output_file_prefix", "local_surface")
            object.__setattr__(self, "_grid_file_prefix", "local_grid")
            self._output_file_pattern = [
                f"{self._output_file_prefix}*.{self._output_file_extension}",
                f"{self._grid_file_prefix}.{self._output_file_extension}",
            ]
        else:  # This is really a Surface object wearing a LocalSurface costume.
            object.__setattr__(self, "_output_file_prefix", self.surface._output_file_prefix)
            object.__setattr__(self, "_grid_file_prefix", self.surface._grid_file_prefix)
            object.__setattr__(self, "_region_radius", self.surface.radius)
            self._output_file_pattern = self.surface._output_file_pattern

        return

    def __str__(self) -> str:
        """
        String representation of the LocalSurface object.
        """
        str_repr = "<LocalSurface>\n"
        if self.is_local:
            str_repr += f"Location: {self.location[0]:.2f}°, {self.location[1]:.2f}°\n"

        if self.region_radius:
            str_repr += f"Region Radius: {format_large_units(self.region_radius, quantity='length')}\n"

        str_repr += f"Number of faces: {self.n_face}\n"
        str_repr += f"Number of nodes: {self.n_node}\n"
        return str_repr

    def __getattr__(self, name: str):
        """
        Get attribute from the surface's uxds.

        If the attribute is face-, node-, or edge-based, slice it to only include the faces, nodes, or edges in the local surface.

        Parameters
        ----------
        name : str
            Name of the attribute to get.
        """
        uxds = self.surface.uxds
        if uxds is not None:
            resolved = _resolve_variable_name(name, uxds)
            if resolved in uxds:
                # Access the underlying Variable directly; uxds[name] constructs a new UxDataArray on every call, which is slow.
                arr = uxds.variables[resolved].data
                if arr.ndim >= 1:
                    if arr.shape[0] == self.surface.n_face:
                        fi = self.face_indices
                        return arr if isinstance(fi, slice) and fi == slice(None) else arr[fi, ...]
                    elif arr.shape[0] == self.surface.n_node:
                        ni = self.node_indices
                        return arr if isinstance(ni, slice) and ni == slice(None) else arr[ni, ...]
                    elif arr.shape[0] == self.surface.n_edge:
                        ei = self.edge_indices
                        return arr if isinstance(ei, slice) and ei == slice(None) else arr[ei, ...]
                    else:
                        raise AttributeError(
                            f"Cannot match attribute {name!r} with shape {arr.shape} to face, node, or edge data of the surface"
                        )
                return arr
        raise AttributeError(f"{type(self).__name__!s} has no attribute {name!r}")

    def add_data(
        self,
        data: FloatLike | NDArray,
        name: str,
        long_name: str | None = None,
        units: str | None = None,
        isfacedata: bool = True,
        overwrite: bool = True,
        fill_value: float = 0.0,
        dtype=np.float64,
        positive_only: bool = False,
        **kwargs,
    ) -> None:
        """
        Adds new data to the surface.

        Parameters
        ----------
        data : scalar or array-like
            Data file to be saved. If data is a scalar, then the data file will be filled with that value. If data is an array, then the data file will be filled with the array values. The data array must have the same size as the number of faces or nodes in the grid.
        name : str
            Name of the data variable. This will also be used as the data file name.
        long_name : str, optional
            Long name of the data variable that will be saved as an attribute if this is new data. If the data already exists on the surface, this will be ignored.
        units : str, optional
            Units of the data variable that will be saved as an attribute if this is new data. If the data already exists on the surface, this will be ignored.
        isfacedata : bool, optional, default True
            Flag to indicate whether the data is face data or node data. This is only needed if `data` is a scalar, otherwise it is ignored
        overwrite : bool, optional, default True
            If True, the data is overwritten, replacing any old data with the new data. If False, new data is added to the old data.
        fill_value : float, optional
            The fill value to use for new data variables. Default is 0.0.
        dtype : data-type, optional
            The data type of the data variable. Default is np.float64.
        positive_only: bool, optional
            If True, only allow positive values on the data (data will be clipped at 0.0). Default is False.
        **kwargs
            |kwargs|

        """
        name = _resolve_variable_name(name, self.surface.uxds)
        if name in _STATIC_VAR_NAMES:
            object.__setattr__(self.surface, "_static_vars_synced", False)
        if _is_raster_source(data):
            with self.data_composer() as composer:
                composer.add_data(
                    data=data, name=name, long_name=long_name, units=units, isfacedata=isfacedata, overwrite=overwrite, **kwargs
                )
            return

        # Check if the data is a scalar or an array
        if np.isscalar(data):
            n = self.n_face if isfacedata else self.n_node
            data = np.full(n, data, dtype=dtype)
        elif isinstance(data, list):
            data = np.array(data, dtype=dtype)
        else:
            data = np.asarray(data, dtype=dtype)
        if data.size == self.n_face:
            isfacedata = True
            indices = self.face_indices
        elif data.size == self.n_node:
            isfacedata = False
            indices = self.node_indices
        else:
            raise ValueError("data must be a scalar or an array with the same size as the number of faces or nodes in the grid")

        if name not in self.surface.uxds.data_vars:
            self.surface._add_new_data(
                name, data=fill_value, long_name=long_name, units=units, isfacedata=isfacedata, dtype=dtype, **kwargs
            )
            overwrite = True
        # Access the underlying Variable directly; uxds[name] constructs a new UxDataArray on every call, which is slow.
        # As documented, long_name and units are only used when creating new data; they are ignored for existing data.
        variable = self.surface.uxds.variables[name]

        if np.any(np.isnan(data)):
            if np.all(np.isnan(data)):
                return
            if overwrite:
                data[np.isnan(data)] = variable.data[indices][np.isnan(data)]
            else:
                data[np.isnan(data)] = 0.0

        if overwrite:
            variable.data[indices] = data
        else:
            variable.data[indices] += data

        if positive_only:
            variable.data[indices] = np.maximum(0.0, variable.data[indices])

        return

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

        def raise_invalid_elevation_error(e: Exception | None = None):
            raise ValueError(
                "new_elev must be None, a scalar, or an array with the same size as the number of nodes, faces, or nodes+faces, a rasterio DatasetReader object or list of objects, or a string, pathlike, or url (or list of such types) that can be read by rasterio."
            ) from e

        try:
            if _is_raster_source(new_elevation):
                with self.data_composer() as composer:
                    composer.update_elevation(new_elevation, **kwargs)
                return
            new_elevation = np.asarray(new_elevation)

            if np.asarray(new_elevation).size == 1:
                update_node = True
                update_face = True
                new_face_elev = np.full(self.n_face, new_elevation.item())
                new_node_elev = np.full(self.n_node, new_elevation.item())
            else:
                if new_elevation.size == self.n_face:
                    update_face = True
                    update_node = False
                    new_face_elev = new_elevation
                elif new_elevation.size == self.n_node:
                    update_face = False
                    update_node = True
                    new_node_elev = new_elevation
                elif new_elevation.size == self.n_face + self.n_node:
                    update_face = True
                    update_node = True
                    new_face_elev = new_elevation[: self.n_face]
                    new_node_elev = new_elevation[self.n_face :]
                else:
                    raise_invalid_elevation_error()
        except Exception as e:
            raise_invalid_elevation_error(e)

        if update_face:
            self.add_data(name="face_elevation", data=new_face_elev, overwrite=overwrite)
            if not update_node:
                self.interpolate_node_elevation_from_faces()
        if update_node:
            self.add_data(name="node_elevation", data=new_node_elev, overwrite=overwrite)
        self._desloped_face_elevation = None

        return

    def _face_index_array(self) -> NDArray[np.int64] | None:
        """Return contiguous int64 global face indices for this local surface, or None if it spans the full surface."""
        if isinstance(self.face_indices, slice):
            if self.face_indices == slice(None):
                return None
            return np.arange(*self.face_indices.indices(self.surface.n_face), dtype=np.int64)
        return np.ascontiguousarray(np.asarray(self.face_indices, dtype=np.int64).ravel())

    def get_ragged(self, name: str) -> Any:
        """Return the underlying full-surface :class:`RaggedFaceData` dataset named ``name``."""
        return self.surface.get_ragged(name)

    def get_ragged_csr(self, name: str) -> dict[str, Any]:
        """Return a CSR view of ragged dataset ``name`` sliced to this local surface's faces."""
        ragged = self.surface._ragged
        if (
            name == _SUBSURFACE_RAGGED_KEY
            and isinstance(ragged, _RaggedDict)
            and not dict.__contains__(ragged, name)
        ):
            comp = ragged._live_comp_model()
            if comp is not None:
                return comp._stack.to_csr(self._face_index_array())
        return self.surface.get_ragged(name).to_csr(self._face_index_array())

    def get_ragged_awkward(self, name: str) -> Any:
        """Return an Awkward Array view of ragged dataset ``name`` sliced to this local surface's faces."""
        return self.surface.get_ragged(name).to_awkward(self._face_index_array())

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
            The name of the tag to be added.
        tag : int | None
            The value of the tag. If None is provided, the tag dataset is reset to empty per-face lists.
        long_name : str | None
            The long name of the tag to be added. If None, no long name will be added.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        bool
            True if the tag was written to at least one face, False otherwise.
        """
        kwargs.pop("n_layer", None)
        # Reset the ragged tag dataset if tag is None or does not yet exist on the surface
        if name not in self.surface._ragged or tag is None:
            attrs = {"long_name": long_name} if long_name is not None else {}
            self.surface._ragged[name] = surface_bindings.RaggedFaceData.scalar(
                self.surface.n_face,
                "uint64",
                attrs=attrs,
            )
            if name in self.surface._uxds:
                del self.surface._uxds[name]
            if tag is None:
                return False

        if self.n_face == 0:
            return False

        idx = self._face_index_array()
        if idx is None:
            idx = np.arange(self.surface.n_face, dtype=np.int64)
        self.surface._ragged[name].push_u64(idx, int(tag))
        self._desloped_face_elevation = None

        return True

    def remove_tag(self, name: str, tag: int | ArrayLike) -> None:
        """
        Removes one or more integer tags from the local surface.

        Parameters
        ----------
        name : str
            The name of the tag variable to perform the remove operation on.
        tag : int or array-like of int
            The tag or collection of tags to be removed.
        """
        if name not in self.surface._ragged:
            raise ValueError(f"Tag {name} does not exist on the surface")

        tags_arr = np.ascontiguousarray(np.atleast_1d(np.asarray(tag, dtype=np.uint64)).ravel())
        if tags_arr.size == 0:
            return

        self.surface._ragged[name].remove_u64(tags_arr, self._face_index_array())
        return

    def sort_tags(self, name: str) -> None:
        """
        Sort tag layers in descending order (no-op for ragged tag datasets, kept for backwards compatibility).

        Parameters
        ----------
        name : str
            The name of the tag to be sorted.
        """
        if name in self.surface._ragged:
            return
        if name not in self.surface.uxds.variables:
            raise ValueError(f"Tag {name} does not exist on the surface")
        full_data = self.surface.uxds.variables[name].data
        sorted_data = np.sort(full_data[self.face_indices, :], axis=1)[:, ::-1]
        full_data[self.face_indices, :] = sorted_data
        return

    @property
    def _is_identity_global_view(self) -> bool:
        """True if this view spans all faces of the parent surface in unmodified global order."""
        fi = self._face_indices
        if isinstance(fi, slice) and fi == slice(None):
            return True
        return isinstance(fi, np.ndarray) and fi is self.surface._face_indices

    def _get_diffusion_topology(self):
        """Return (lazily building once) a cached Rust ``DiffusionTopology`` for this local region."""
        topo = self.__dict__.get("_diffusion_topology")
        if topo is None:
            topo = surface_bindings.build_diffusion_topology(self)
            object.__setattr__(self, "_diffusion_topology", topo)
        return topo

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
        if np.isscalar(kdiff):
            if float(kdiff) < 0.0:
                raise ValueError("kdiff must be greater than 0.0")
            if abs(float(kdiff)) < _VSMALL:
                return
            kdiff = np.full(self.n_face, float(kdiff), dtype=np.float64)
        else:
            kdiff = np.asarray(kdiff, dtype=np.float64)
            if kdiff.size != self.n_face:
                raise ValueError("kdiff must be a scalar or an array with the same size as the number of faces in the grid")
            if np.any(kdiff < 0.0):
                raise ValueError("kdiff must be greater than 0.0")
            if abs(float(np.max(kdiff))) < _VSMALL:
                return

        subsurface = getattr(self.surface, "_subsurface", None)
        comp_stack = (
            subsurface.composition._stack
            if subsurface is not None and subsurface.composition is not None and subsurface.composition.n_materials > 0
            else None
        )
        if self._is_identity_global_view:
            delta_face_elevation = surface_bindings.apply_diffusion(
                face_kappa=kdiff,
                face_variable=self.face_elevation,
                region=self,
                composition=comp_stack,
                grid_handle=self.surface._get_grid_handle(),
                radius=float(self.surface.radius),
                diffusion_model=model,
                diffusion_critical_slope_angle=float(critical_slope_angle),
            )
        else:
            delta_face_elevation = surface_bindings.apply_diffusion(
                face_kappa=kdiff,
                face_variable=self.face_elevation,
                region=self,
                composition=comp_stack,
                topology=self._get_diffusion_topology(),
                diffusion_model=model,
                diffusion_critical_slope_angle=float(critical_slope_angle),
            )
        self.update_elevation(delta_face_elevation)
        if comp_stack is not None:
            subsurface.composition.sync_regolith_region(self)
        elif track_regolith:
            self.add_data(
                name="regolith_thickness",
                long_name="regolith thickness",
                units="m",
                data=delta_face_elevation,
                positive_only=True,
                overwrite=False,
            )
        return

    def slope_collapse(
        self,
        critical_slope_angle: FloatLike = basicmoon_bindings.DEFAULT_CRITICAL_SLOPE_ANGLE,
        track_regolith: bool = True,
    ) -> NDArray:
        """
        Collapse all slopes larger than the critical slope angle.

        Parameters
        ----------
        critical_slope_angle : float, optional
            The critical slope angle (angle of repose) in degrees. Default is 40.0.
        track_regolith : bool, optional
            If True, add the slope-collapse elevation change to ``regolith_thickness``. Default is True.
        """
        try:
            critical_slope = float(np.tan(np.deg2rad(critical_slope_angle)))
        except ValueError as e:
            raise ValueError("critical_slope_angle must be between 0 and 90 degrees") from e

        subsurface = getattr(self.surface, "_subsurface", None)
        comp_stack = (
            subsurface.composition._stack
            if subsurface is not None and subsurface.composition is not None and subsurface.composition.n_materials > 0
            else None
        )
        if self._is_identity_global_view:
            delta_face_elevation = surface_bindings.slope_collapse(
                critical_slope=critical_slope,
                region=self,
                composition=comp_stack,
                grid_handle=self.surface._get_grid_handle(),
                radius=float(self.surface.radius),
            )
        else:
            delta_face_elevation = surface_bindings.slope_collapse(
                critical_slope=critical_slope,
                region=self,
                composition=comp_stack,
                topology=self._get_diffusion_topology(),
            )
        self.update_elevation(delta_face_elevation)
        if comp_stack is not None:
            subsurface.composition.sync_regolith_region(self)
        elif track_regolith:
            self.add_data(
                name="regolith_thickness",
                long_name="regolith thickness",
                units="m",
                data=delta_face_elevation,
                positive_only=True,
                overwrite=False,
            )
        return

    def compute_slope(self) -> None:
        """
        Compute the slope of the surface and stores it as a new variable "face_slope".
        """
        if self._is_identity_global_view:
            slope = surface_bindings.compute_slope(
                region=self,
                grid_handle=self.surface._get_grid_handle(),
                radius=float(self.surface.radius),
            )
        else:
            slope = surface_bindings.compute_slope(
                region=self,
                topology=self._get_diffusion_topology(),
            )
        self.add_data(name="face_slope", long_name="face slope", units="deg", data=np.rad2deg(np.arctan(slope)), overwrite=True)
        return

    def apply_noise(
        self,
        model: str = "turbulence",
        noise_width: FloatLike = 1000e3,
        noise_height: FloatLike = 1e3,
        **kwargs: Any,
    ) -> None:
        """
        Apply noise to the node elevations of the surface view.

        Parameters
        ----------
        model : str
            The noise model to use. Options are "turbulence"
        noise_width : float
            The spatial wavelength of the noise.
        noise_height : float
            The amplitude of the noise.
        """
        num_octaves = kwargs.pop("num_octaves", 12)
        anchor = kwargs.pop(
            "anchor",
            self.surface.rng.uniform(0, 2 * np.pi, size=(num_octaves, 3)),
        )
        x = np.concatenate([self.face_x, self.node_x]) / self.surface.radius
        y = np.concatenate([self.face_y, self.node_y]) / self.surface.radius
        z = np.concatenate([self.face_z, self.node_z]) / self.surface.radius

        if model == "turbulence":
            noise = surface_bindings.turbulence_noise(
                x=x,
                y=y,
                z=z,
                noise_height=noise_height,
                noise_width=noise_width / self.surface.radius,
                freq=2.0,
                pers=0.5,
                anchor=anchor,
                seed=self.surface.rng.integers(0, 2**32 - 1),
                face_area=np.ascontiguousarray(self.face_area, dtype=np.float64),
            )
        else:
            raise ValueError(f"Unknown noise model: {model}")
        self.update_elevation(noise)
        return

    def calculate_face_and_node_distances(
        self, location: tuple[float, float] | None = None, validate: bool = True
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Computes the distances between nodes and faces and a given location.

        Parameters
        ----------
        location : tuple[float, float], option
            tuple containing the longitude and latitude of the location in degrees. If None, the location of the view center is used if it is set.
        validate : bool, optional
            If the location should be validated and normalized. Only use if the validation is causing a performance bottleneck.

        Returns
        -------
        NDArray
            Array of face distances in meters.
        NDArray
            Array of node distances in meters.
        """
        if location is None:
            if self.is_local:
                location = self.location
                validate = False
            else:
                raise ValueError("A value for location must be provided for global surfaces.")

        if len(location) == 1:
            location = location.item()
        if len(location) != 2:
            raise ValueError("location must be a single pair of (longitude, latitude).")
        if validate:
            location = validate_and_normalize_location(location)
        result = self._compute_distances_and_bearings(distance_origin=location)
        return result["face"][0], result["node"][0]

    def calculate_face_and_node_bearings(self, location: tuple[float, float] | None = None) -> tuple[NDArray, NDArray]:
        """
        Computes the initial bearing between nodes and faces and a given location.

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
        """
        if location is None:
            if self.is_local:
                location = self.location
            else:
                raise ValueError("A value for location must be provided for global surfaces.")

        if len(location) == 1:
            location = location.item()
        if len(location) != 2:
            raise ValueError("location must be a single pair of (longitude, latitude).")
        location = validate_and_normalize_location(location)
        result = self._compute_distances_and_bearings(bearing_origin=location)
        return result["face"][1], result["node"][1]

    def _compute_distances_and_bearings(
        self,
        distance_origin: tuple[float, float] | None = None,
        bearing_origin: tuple[float, float] | None = None,
        with_projection: bool = False,
    ) -> dict[str, tuple[NDArray | None, NDArray | None, NDArray | None, NDArray | None]]:
        """
        Compute distances, initial bearings, and projected coordinates from origin points to the faces and nodes of the view.

        Each of the faces and nodes is handled by a single Rust call.

        Parameters
        ----------
        distance_origin : tuple[float, float], optional
            The (longitude, latitude) in degrees to measure distances from. If None, distances are not computed.
        bearing_origin : tuple[float, float], optional
            The (longitude, latitude) in degrees to measure bearings from. If None, bearings are not computed.
        with_projection : bool, optional
            If True, also compute the projected coordinates x = distance * sin(bearing) and y = distance * cos(bearing). This
            requires both origins. Default is False.

        Returns
        -------
        dict
            Maps "face" and "node" to (distances in m, bearings in degrees, projected x in m, projected y in m), with None in
            place of any output that was not requested.
        """
        surface = self.surface
        result = {}
        for key, lon, lat, indices, n_total in (
            ("face", surface.face_lon, surface.face_lat, self.face_indices, surface.n_face),
            ("node", surface.node_lon, surface.node_lat, self.node_indices, surface.n_node),
        ):
            if isinstance(indices, slice):
                indices = None if indices == slice(None) else np.arange(n_total)[indices]
            result[key] = surface_bindings.compute_distances_and_bearings(
                lon=lon,
                lat=lat,
                radius=surface.radius,
                indices=None if indices is None else np.ascontiguousarray(indices, dtype=np.int64),
                distance_origin=None if distance_origin is None else tuple(map(float, distance_origin)),
                bearing_origin=None if bearing_origin is None else tuple(map(float, bearing_origin)),
                with_projection=with_projection,
            )
        return result

    def _set_distances_and_bearings(self) -> None:
        """
        Compute and cache the face and node distances, bearings, and projected coordinates from the view's location together.

        Only values that are not already cached are filled in, so values that were set explicitly are kept.
        """
        location = self.location
        result = self._compute_distances_and_bearings(
            distance_origin=location, bearing_origin=validate_and_normalize_location(location), with_projection=True
        )
        for key in ("face", "node"):
            names = (f"_{key}_distance", f"_{key}_bearing", f"_{key}_proj_x", f"_{key}_proj_y")
            for name, value in zip(names, result[key], strict=True):
                if getattr(self, name) is None:
                    setattr(self, name, value)

    def interpolate_node_elevation_from_faces(self) -> None:
        """
        Update node elevations by area-weighted averaging of adjacent face elevations.

        For each node, the elevation is computed as the area-weighted average of the elevations
        of the surrounding faces.

        Returns
        -------
        None
        """
        node_elevation = surface_bindings.interpolate_node_elevation_from_faces(region=self)
        self.add_data(name="node_elevation", data=node_elevation, overwrite=True)
        return

    def get_reference_surface(
        self, reference_radius: float | None = None, only_faces: bool = False, **kwargs: Any
    ) -> NDArray[np.float64]:
        """
        Calculate the orientation of a hemispherical cap that represents the average surface within a given region.

        Parameters
        ----------
        reference_radius : float
            The radius of the reference region to compute the average over in meters. If None, the region_radius of the LocalSurface is used.
        only_faces : bool
            If True, only return the face elevation data of the reference surface. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        NDArray[np.float64]
            The face and node elevation points of the reference sphere, or the original elevation points if the reference region is too small
        """
        if reference_radius is None:
            reference_radius = self.region_radius

        self.set_face_proj()
        if only_faces:
            x, y, z, distance = self.face_proj_x, self.face_proj_y, self.face_elevation, self.face_distance
        else:
            # If no nodes fall within the reference radius, the original elevations are used as the reference
            if not np.any(self.node_distance <= reference_radius):
                return np.concatenate([self.face_elevation, self.node_elevation])
            self.set_node_proj()
            x = np.concatenate([self.face_proj_x, self.node_proj_x])
            y = np.concatenate([self.face_proj_y, self.node_proj_y])
            z = np.concatenate([self.face_elevation, self.node_elevation])
            distance = np.concatenate([self.face_distance, self.node_distance])

        # Fit a mean plane to the points within the reference radius and evaluate it there. If fewer than 5 points fall within
        # the radius, the original elevations are returned.
        return surface_bindings.reference_surface(
            x=np.ascontiguousarray(x, dtype=np.float64),
            y=np.ascontiguousarray(y, dtype=np.float64),
            elevation=np.ascontiguousarray(z, dtype=np.float64),
            distance=np.ascontiguousarray(distance, dtype=np.float64),
            reference_radius=float(reference_radius),
        )

    def extract_subregion(self, subregion_radius: FloatLike, **kwargs) -> LocalSurface | None:
        """
        Extract a subset of the LocalSurface region with a smaller radius than the original region.

        Parameters
        ----------
        subregion_radius : float
            The radius of the subregion to extract in meters.
        **kwargs
            |kwargs|

        Returns
        -------
        LocalSurface
            A LocalSurface object containing a view of the regional grid.

        """
        if subregion_radius < self.region_radius:
            if isinstance(self.face_indices, slice):
                face_indices = np.arange(self.n_face)[self.face_indices][self.face_distance <= subregion_radius]
            else:
                face_indices = self.face_indices[self.face_distance <= subregion_radius]
            if face_indices.size == 0:
                return None

            # Build the region exactly as extract_region does: the edges of these faces, a buffer of every face connected to them
            # (needed for diffusion calculations), and all nodes attached to the buffered faces
            face_indices, node_indices, edge_indices = self.surface._region_indices(face_indices)

        else:
            face_indices = self.face_indices
            edge_indices = self.edge_indices
            node_indices = self.node_indices

        return LocalSurface(
            surface=self.surface,
            face_indices=face_indices,
            node_indices=node_indices,
            edge_indices=edge_indices,
            location=self.location,
            region_radius=subregion_radius,
            **vars(self.common_args),
        )

    def extract_slice(
        self,
        *,
        bearing: FloatLike = 90.0,
        half_width: FloatLike | None = None,
        max_distance: FloatLike | None = None,
        variables: Sequence[str] | None = None,
    ) -> dict[str, NDArray]:
        """
        Extract a 1D cross-section slice of mesh faces through the center of the local surface.

        Faces within ``half_width`` perpendicular to the transect azimuth ``bearing`` are selected
        and sorted in ascending order of signed distance along the transect.

        Parameters
        ----------
        bearing : float, default=90.0
            Azimuth of the positive slice direction in degrees clockwise from north
            (``90.0`` = east–west, positive eastward; ``0.0`` = south–north, positive northward).
        half_width : float, optional
            Half-width of the strip perpendicular to the slice in meters.
            Defaults to ``0.6 * self.pix``.
        max_distance : float, optional
            Maximum absolute signed distance along the slice in meters. If ``None``, all faces
            in the strip across the local surface are returned.
        variables : sequence of str, optional
            Face variable names to sample along the slice. Defaults to
            ``("face_elevation", "regolith_thickness")`` (including any that exist on the surface).

        Returns
        -------
        dict[str, NDArray]
            Dictionary containing ``"distance"`` (signed distance along ``bearing`` in meters),
            ``"face_indices"`` (local face indices in sorted order), ``"global_face_indices"``
            (parent surface face indices in sorted order), and a copy of each sampled variable array.
        """
        self.set_face_proj()
        px = np.ascontiguousarray(self.face_proj_x, dtype=np.float64)
        py = np.ascontiguousarray(self.face_proj_y, dtype=np.float64)
        hw = 0.6 * float(self.pix) if half_width is None else float(half_width)
        fi = None if isinstance(self.face_indices, slice) else np.ascontiguousarray(self.face_indices, dtype=np.int64)

        distance, sorted_local_idx, global_idx = surface_bindings.extract_slice(
            px,
            py,
            bearing_deg=float(bearing),
            half_width=hw,
            max_distance=None if max_distance is None else float(max_distance),
            face_indices=fi,
        )

        result: dict[str, NDArray] = {
            "distance": distance,
            "face_indices": sorted_local_idx,
            "global_face_indices": global_idx,
        }

        if variables is None:
            var_list = [v for v in ("face_elevation", "regolith_thickness") if v in self.uxds or hasattr(self, v)]
        else:
            var_list = list(variables)

        for name in var_list:
            resolved = _resolve_variable_name(name)
            arr = np.asarray(getattr(self, resolved) if hasattr(self, resolved) else self.uxds[resolved].values)
            result[name] = arr[sorted_local_idx].copy()

        return result

    def plot_cross_section(
        self,
        *,
        bearing: FloatLike = 90.0,
        half_width: FloatLike | None = None,
        max_distance: FloatLike | None = None,
        x_units: str = "m",
        z_units: str = "m",
        show_thickness: bool = False,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = False,
        ax: Any | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] | None = None,
        dpi: int = 150,
        return_plot: bool = False,
    ):
        """
        Plot a 2D topographic and regolith cross-section through the center of the local surface.

        Parameters
        ----------
        bearing : float, default=90.0
            Azimuth of the positive slice direction in degrees clockwise from north.
        half_width : float, optional
            Half-width of the selection strip perpendicular to the slice in meters.
        max_distance : float, optional
            Maximum absolute signed distance along the slice in meters.
        x_units : {"m", "km"}, default="m"
            Horizontal axis units.
        z_units : {"m", "km"}, default="m"
            Vertical elevation axis units.
        show_thickness : bool, default=False
            When ``True`` and ``ax`` is ``None``, adds a lower panel showing regolith thickness
            along the slice.
        xlim, ylim : tuple of float, optional
            Axis limits in plot units.
        title : str, optional
            Title for the cross-section axes.
        filename : str or Path, optional
            Output path when ``save=True``.
        show : bool, default=False
            Call ``plt.show()`` before returning.
        save : bool, default=False
            Save figure to ``filename``.
        ax : matplotlib.axes.Axes, optional
            Existing axes to draw into.
        close_when_done : bool, optional
            Close figure after saving when not showing or returning the plot object.
        figsize : tuple of float, optional
            Figure size in inches.
        dpi : int, default=150
            Figure resolution in dots per inch.
        return_plot : bool, default=False
            Return the :py:class:`~cratermaker.utils.plotting_utils.CrossSectionPlot` instance instead
            of the Matplotlib axes.
        """
        import matplotlib.pyplot as plt

        from cratermaker.utils.plotting_utils import CrossSectionPlot

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None

        sl = self.extract_slice(bearing=bearing, half_width=half_width, max_distance=max_distance)
        has_regolith = "regolith_thickness" in sl

        ax_bot = None
        if show_thickness and has_regolith and ax is None:
            fig, (ax_top, ax_bot) = plt.subplots(
                2,
                1,
                figsize=figsize or (9.5, 6.2),
                dpi=dpi,
                sharex=True,
                gridspec_kw={"height_ratios": [1.35, 1.0]},
                layout="constrained",
            )
            p = CrossSectionPlot(x_units=x_units, z_units=z_units, ax=ax_top, dpi=dpi)
        else:
            p = CrossSectionPlot(x_units=x_units, z_units=z_units, ax=ax, figsize=figsize or (9.5, 4.2), dpi=dpi)

        if has_regolith:
            p.add_regolith_evolution([sl])
        else:
            p.add_surface(sl["distance"], sl["face_elevation"])

        p.finalize(
            xlim=xlim,
            ylim=ylim,
            xlabel="" if ax_bot is not None else None,
            title=title,
        )

        if ax_bot is not None:
            xf = 1e-3 if x_units == "km" else 1.0
            zf = 1e-3 if z_units == "km" else 1.0
            x_plot = sl["distance"] * xf
            t_plot = sl["regolith_thickness"] * zf
            ax_bot.fill_between(x_plot, 0.0, t_plot, color="#1f4e79", alpha=0.28)
            ax_bot.plot(x_plot, t_plot, color="#1f4e79", lw=1.8, label="Regolith thickness")
            ax_bot.set_xlabel(f"Horizontal distance along slice ({x_units})")
            ax_bot.set_ylabel(f"Regolith thickness ({z_units})")
            ax_bot.set_ylim(0.0, max(float(np.nanmax(t_plot)) * 1.15, 1e-6))
            if xlim is not None:
                ax_bot.set_xlim(*xlim)
            ax_bot.grid(True, alpha=0.25)

        if save and filename is not None:
            p.save(filename, dpi=dpi)
        if show:
            p.show()
        if close_when_done:
            p.close()
        return p if return_plot else p.ax

    def compute_volume(self, elevation: NDArray) -> NDArray:
        """
        Compute the volume of an array of elevation points.

        Parameters
        ----------
        elevation : NDArray
            The elevation values to compute. This should be the same size as the number of faces in the grid.

        Returns
        -------
        float
            The volume of the elevation points
        """
        if elevation.size != self.n_face:
            raise ValueError("elevation must be an array with the same size as the number of faces in the grid")
        return np.sum(elevation * self.face_area)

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
        if element not in ("face", "node"):
            raise ValueError("element must be either 'face' or 'node'")
        if element == "face":
            position = np.column_stack((self.face_x, self.face_y, self.face_z))
            elevation = self.face_elevation
        elif element == "node":
            position = np.column_stack((self.node_x, self.node_y, self.node_z))
            elevation = self.node_elevation

        return self.surface._compute_elevation_to_cartesian(position, elevation)

    def compute_radial_gradient(self, variable: str | NDArray[np.float64]) -> NDArray[np.float64]:
        """
        Compute the radial gradient of the local surface variable with respect to the local_location center.

        Parameters
        ----------
        variable : str or NDArray[np.float64]
            The variable to compute the radial gradient of. This can be a string (the name of a variable in the surface data) or an array of values the same size as the number of faces in the grid.

        Returns
        -------
        NDArray[np.float64]
            The radial gradient of all faces in meters per meter.
        """
        if isinstance(variable, str):
            if variable not in self.uxds:
                raise ValueError(f"Variable {variable} not found in the surface data.")
            variable = self.uxds[variable].data
        elif variable.size != self.n_face:
            raise ValueError("variable must be a string or an array with the same size as the number of faces in the grid")
        radial_gradient = surface_bindings.compute_radial_gradient(
            variable=variable,
            region=self,
        )

        return radial_gradient

    def compute_azimuthal_gradient(self, variable: str | NDArray[np.float64]) -> NDArray[np.float64]:
        """
        Compute the azimuthal (tangential) gradient of a local surface variable around the local center.

        Parameters
        ----------
        variable : str or NDArray[np.float64]
            Name of a face variable in ``self.uxds`` or a 1D array of length ``self.n_face``.

        Returns
        -------
        NDArray[np.float64]
            The azimuthal gradient on each face in units per meter.
        """
        if isinstance(variable, str):
            if variable not in self.uxds:
                raise ValueError(f"Variable {variable} not found in the surface data.")
            variable = self.uxds[variable].data
        elif variable.size != self.n_face:
            raise ValueError("variable must be a string or an array with the same size as the number of faces in the grid")
        return surface_bindings.compute_azimuthal_gradient(
            variable=np.ascontiguousarray(variable, dtype=np.float64),
            region=self,
        )

    def save(
        self,
        interval: int = 0,
        time_variables: dict | None = None,
        filename: Path | str | None = None,
        **kwargs,
    ) -> None:
        """
        Save the region surface data to the specified directory.

        Each data variable is saved to a separate NetCDF file. If 'time_variables' is specified, then a one or more variables will be added to the dataset along the time dimension.

        Parameters
        ----------
        interval : int, optional
            Interval number to append to the data file name. Default is 0.
        time_variables : dict, optional
            Dictionary containing one or more variable name and value pairs. These will be added to the dataset along the time dimension. Default is None.
        filename : Path | str, optional
            The path to the output file. If None, the default output file name for the interval is used. Default is None.
        **kwargs : Any
            |kwargs|
        """
        self.surface.output_dir.mkdir(parents=True, exist_ok=True)
        if interval is None:
            interval = 0
        if time_variables is not None and not isinstance(time_variables, dict):
            raise TypeError("time_variables must be a dictionary")

        # Sort any layers that we might have before saving
        uxds = self.uxds
        for var in uxds.data_vars:
            if "layer" in uxds.variables[var].dims:
                self.sort_tags(name=var)

        if filename is None:
            self.surface._save_data(
                uxds,
                interval=interval,
                filename=None,
                time_variables=time_variables,
            )
        else:
            uxds.close()
            ds = uxds.expand_dims(dim="interval").assign_coords({"interval": [interval]})
            if time_variables is not None:
                for k, v in time_variables.items():
                    ds[k] = xr.DataArray(data=[v], name=k, dims=["interval"], coords={"interval": [interval]})
            self.surface._save_data(
                ds,
                interval=interval,
                filename=filename,
            )

        save_args = {
            "interval": interval,
            "time_variables": time_variables,
            "filename": filename,
            **kwargs,
        }
        super().save(**save_args)

        return

    def compute_distances(
        self,
        locations: ArrayLike,
        reference_location: PairOfFloats | None = None,
        validate: bool = True,
    ) -> NDArray[np.float64]:
        """
        Calculate the great circle distance between one point and one or more other points in meters.

        Parameters
        ----------
        locations : ArrayLike
            Longitude and latitude of the second point or array of points in degrees.
        reference_location : PairOfFloats | None, optional
            Longitude and latitude of the first point in degrees. If None, then the center of the local region will be used. Default is None.
        validate : bool, optional
            If the locations should be validated and normalized. Only use if the validation is causing a performance bottleneck.

        Returns
        -------
        NDArray
            Great circle distance between the two points in meters.

        Notes
        -----
        This is a wrapper for a compiled Rust function and is intended to be used as a helper to calculate_face_and_node_distances.
        """
        if reference_location is None:
            if self.is_local:
                reference_location = self.location
            else:
                raise ValueError("reference_location must be provided for global surfaces")

        if validate:
            locations = validate_and_normalize_location(locations)
            reference_location = validate_and_normalize_location(reference_location)
        locations = np.radians(locations)
        lon1, lat1 = np.radians(reference_location)
        if locations.ndim == 1 and locations.size == 2:
            locations = np.expand_dims(locations, axis=0)

        return surface_bindings.compute_distances(
            lon1=lon1, lat1=lat1, lon2=locations[:, 0], lat2=locations[:, 1], radius=self.surface.radius
        )

    def compute_bearings(self, locations: ArrayLike, reference_location: PairOfFloats | None = None) -> NDArray[np.float64]:
        """
        Calculate the initial bearing from one point to one or more other points in degrees.

        Parameters
        ----------
        locations : ArrayLike
            Longitude and latitude of the second point or array of points in degrees.
        reference_location : PairOfFloats | None, optional
            Longitude and latitude of the first point in degrees. If None, then the center of the local region will be used. Default is None.

        Returns
        -------
        NDArray
            Initial bearing from the first point to the second point or points in degrees.

        Notes
        -----
        This is intended to be used as a helper to calculate_face_and_node_bearings.
        """
        if reference_location is None:
            if self.is_local:
                reference_location = self.location
            else:
                raise ValueError("reference_location must be provided for global surfaces")
        locations = np.asarray(locations, dtype=np.float64)
        if locations.ndim == 1 and locations.size == 2:
            locations = locations.reshape((1, 2))

        lon1, lat1 = np.radians(validate_and_normalize_location(reference_location))
        lon2, lat2 = np.radians(locations[:, 0]), np.radians(locations[:, 1])
        bearing = surface_bindings.compute_bearings(lon1=lon1, lat1=lat1, lon2=lon2, lat2=lat2)
        return np.degrees(bearing)

    def compute_location_from_distance_bearing(
        self,
        distances: FloatLike | ArrayLike,
        bearings: FloatLike | ArrayLike,
        reference_location: PairOfFloats | None = None,
    ) -> NDArray[np.float64]:
        """
        Calculate the longitude and latitude of one or more points given a reference point, initial bearings, and distances.

        Parameters
        ----------
        distances : FloatLike | ArrayLike
            One or more great circle distance from the reference point to the target point or points in meters.
        bearings : FloatLike | ArrayLike
            One or more initial bearing values from the reference point to the target point or points in degrees.
        reference_location : PairOfFloats | None, optional
            One pair of longitude and latitude of the reference point in degrees. If None, then the center of the local region will be used. Default is None.

        Returns
        -------
        NDArray
            Longitude and latitude of the target point or points in degrees, the same length as bearings and distances.
        """
        if reference_location is None:
            if self.is_local:
                reference_location = self.location
            else:
                raise ValueError("reference_location must be provided for global surfaces")
        lon1, lat1 = np.radians(validate_and_normalize_location(reference_location))
        bearings = np.atleast_1d(np.radians(bearings))
        distances = np.atleast_1d(distances).astype(np.float64)
        if bearings.shape != distances.shape:
            raise ValueError("bearing and distance must have the same shape")
        if bearings.ndim > 1:
            raise ValueError("bearing and distance must have the same number of elements")
        lonlat2 = surface_bindings.compute_location_from_distance_bearing(
            lon1=lon1, lat1=lat1, distances=distances, bearings=bearings, radius=self.surface.radius
        )
        return validate_and_normalize_location(np.degrees(lonlat2))

    @staticmethod
    def _remap_connectivity_to_local(
        connectivity_array: np.ndarray,
        row_indices: np.ndarray,
        value_indices: np.ndarray,
        total_value_size: int,
        fill_value: int = INT_FILL_VALUE,
    ) -> np.ndarray:
        """
        Remap a 2D connectivity array where the rows are indexed by one entity (e.g., edges) and the values are global references to another entity (e.g., faces).

        Only rows in `row_indices` are retained, and their values are remapped from global to local indices using `value_indices`.

        Parameters
        ----------
        connectivity_array : np.ndarray
            The global 2D connectivity array of shape (N, K).
        row_indices : np.ndarray
            Global indices indicating which rows to retain.
        value_indices : np.ndarray
            Global indices of values to remap (e.g., face indices).
        total_value_size : int
            Total number of global items in the value domain (e.g., total number of faces).
        fill_value : int, optional
            Fill value indicating invalid entries (default is INT_FILL_VALUE).

        Returns
        -------
        np.ndarray
            A new 2D connectivity array of shape (len(row_indices), K) with local indices or fill_value where not applicable.
        """
        if isinstance(row_indices, slice) and row_indices == slice(None):  # This is a global slice. Just return the original array
            return connectivity_array
        if isinstance(value_indices, slice):
            value_indices = np.arange(*value_indices.indices(total_value_size))
        else:
            value_indices = np.asarray(value_indices)
        if isinstance(row_indices, slice):
            row_indices = np.arange(*row_indices.indices(connectivity_array.shape[0]))
        else:
            row_indices = np.asarray(row_indices)

        if (
            connectivity_array.dtype == np.int64
            and connectivity_array.ndim == 2
            and row_indices.dtype.kind in "iu"
            and value_indices.dtype.kind in "iu"
        ):
            # Fast path: one pass in Rust using a reusable global-to-local lookup table, with the same semantics as the code below.
            return surface_bindings.remap_connectivity_to_local(
                connectivity=connectivity_array,
                row_indices=row_indices.astype(np.int64, copy=False).ravel(),
                value_indices=value_indices.astype(np.int64, copy=False).ravel(),
                total_value_size=total_value_size,
                fill_value=fill_value,
            )

        subset = connectivity_array[row_indices]
        remapped = np.full_like(subset, fill_value)
        valid = subset != fill_value
        values = subset[valid]
        if value_indices.size == 0 or values.size == 0:
            return remapped

        # Avoid allocating a lookup table the size of the global mesh: the table only needs to span the range of indices
        # actually involved. When that span is still large compared to the amount of work, use a binary search instead.
        lo = min(int(value_indices.min()), int(values.min()))
        span = max(int(value_indices.max()), int(values.max())) - lo + 1
        if span <= 64 * values.size:
            mapping = np.full(span, fill_value, dtype=np.int64)
            mapping[value_indices - lo] = np.arange(value_indices.size)
            remapped[valid] = mapping[values - lo]
        else:
            if value_indices.size > 1 and not np.all(value_indices[1:] > value_indices[:-1]):
                sorter = np.argsort(value_indices, kind="stable")
                sorted_values = value_indices[sorter]
            else:
                sorter = None
                sorted_values = value_indices
            pos = np.searchsorted(sorted_values, values)
            np.minimum(pos, sorted_values.size - 1, out=pos)
            local = pos if sorter is None else sorter[pos]
            remapped[valid] = np.where(sorted_values[pos] == values, local, fill_value)

        return remapped

    def saved_output_files(self, **kwargs: Any) -> list[Path]:
        """
        Check if the component has any output files in its output directory.

        Returns
        -------
        list[Path]
            A list of Path objects representing the files that would be removed during a reset operation. Returns an empty list if no files found
        """
        output_files = super().saved_output_files(**kwargs)
        # remove the grid (and any legacy grid file) from the list, as it is not removed during reset
        for grid_file in (self.grid_file, self.surface.legacy_grid_file):
            if grid_file in output_files:
                output_files.remove(grid_file)
        if self.surface.zarr_store_path.exists() and self.surface.zarr_store_path not in output_files:
            output_files.append(self.surface.zarr_store_path)

        return output_files

    def get_saved_interval_numbers(self) -> tuple[list[int] | None, ...] | None:
        """Return saved interval numbers from the Zarr store if present, else legacy NetCDF files."""
        if self.surface._has_zarr_store():
            return self.surface.get_saved_interval_numbers()
        return super().get_saved_interval_numbers()

    def get_time_variables(self, interval: int | None = None, **kwargs: Any) -> xr.DataArray | None:
        """Return saved time variables from the Zarr store if present, else legacy NetCDF files."""
        if self.surface._has_zarr_store():
            return self.surface.get_time_variables(interval=interval, **kwargs)
        return super().get_time_variables(interval=interval, **kwargs)

    def get_location_extents(self) -> tuple[float, float, float, float]:
        """
        Computes the longitude and latitude extents of the local region.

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
        if self.is_global:
            raise ValueError("Cannot get the location extents of a global region.")

        return self.surface.get_location_extents(self.location, self.radius)

    @property
    def surface(self) -> Surface:
        """The Surface object that contains the mesh data for the global surface."""
        return self._surface

    @property
    def target(self):
        """The Target object associated with the LocalSurface."""
        return self.surface.target

    @property
    def n_edge(self) -> int:
        """The number of edges in the view."""
        if self._n_edge is None:
            if isinstance(self._edge_indices, slice):
                if np.isscalar(self._surface._uxds.uxgrid.n_edge):
                    self._n_edge = int(self._surface._uxds.uxgrid.n_edge)
                else:
                    self._n_edge = int(self._surface._uxds.uxgrid.n_edge[self._edge_indices].size)
            else:
                self._n_edge = self._edge_indices.size
        return self._n_edge

    @property
    def n_face(self) -> int:
        """The number of faces in the view."""
        if self._n_face is None:
            if isinstance(self.face_indices, slice):
                self._n_face = len(range(*self.face_indices.indices(self.surface.n_face)))
            elif isinstance(self.face_indices, np.ndarray):
                self._n_face = int(self.face_indices.size)

        return self._n_face

    @property
    def n_node(self) -> int:
        """The number of nodes in the view."""
        if self._n_node is None:
            if isinstance(self.node_indices, slice):
                self._n_node = len(range(*self.node_indices.indices(self.surface.n_node)))
            elif isinstance(self.node_indices, np.ndarray):
                self._n_node = int(self.node_indices.size)

        return self._n_node

    @property
    def node_elevation(self) -> NDArray:
        return self.surface.node_elevation[self.node_indices]

    @property
    def n_nodes_per_face(self) -> NDArray:
        """The number of nodes per face in the view."""
        return self.surface.n_nodes_per_face[self.face_indices]

    @property
    def face_size(self) -> NDArray:
        """The effective pixel size of faces in the view in meters."""
        return self.surface.face_size[self.face_indices]

    @property
    def resolution(self) -> float:
        """Characteristic face resolution of the local view in meters (alias for :py:attr:`pix`)."""
        return self.pix

    @property
    def location(self) -> tuple[float, float]:
        """The (longitude, latitude) location of the center of the view in degrees."""
        return self._location

    @property
    def region_radius(self) -> FloatLike:
        """The radius of the region to include in the view in meters."""
        return self._region_radius

    @property
    def face_bearing(self) -> NDArray:
        """The initial bearing from the location to the faces measured clockwise relative to North in degrees."""
        if self._location is not None and self._face_bearing is None:
            self._set_distances_and_bearings()
        return self._face_bearing

    @property
    def node_bearing(self) -> NDArray:
        """The initial bearing from the location to the nodes measured clockwise relative to North in degrees."""
        if self._location is not None and self._node_bearing is None:
            self._set_distances_and_bearings()
        return self._node_bearing

    @property
    def face_distance(self) -> NDArray:
        """The distance from the location to the faces in meters."""
        if self._location is not None and self._face_distance is None:
            self._set_distances_and_bearings()
        return self._face_distance

    @property
    def node_distance(self) -> NDArray:
        """The distance from the location to the nodes in meters."""
        if self._location is not None and self._node_distance is None:
            self._set_distances_and_bearings()
        return self._node_distance

    @property
    def face_area(self) -> NDArray:
        """The areas of the faces in the view in m²."""
        if self._face_area is None:
            fi = self.face_indices
            self._face_area = (
                self.surface.face_area
                if isinstance(fi, slice) and fi == slice(None)
                else self.surface.face_area[fi]
            )
        return self._face_area

    @property
    def face_lat(self) -> NDArray:
        """Latitude of the center of the faces in the view in degrees."""
        if self._face_lat is None:
            fi = self.face_indices
            self._face_lat = (
                self.surface.face_lat
                if isinstance(fi, slice) and fi == slice(None)
                else self.surface.face_lat[fi]
            )
        return self._face_lat

    @property
    def face_lon(self) -> NDArray:
        """Longitude of the center of the faces in the view in degrees."""
        if self._face_lon is None:
            fi = self.face_indices
            self._face_lon = (
                self.surface.face_lon
                if isinstance(fi, slice) and fi == slice(None)
                else self.surface.face_lon[fi]
            )
        return self._face_lon

    @property
    def face_x(self) -> NDArray:
        """Cartesian x location of the center of the faces in the view in meters."""
        return self.surface.face_x[self.face_indices]

    @property
    def face_y(self) -> NDArray:
        """Cartesian y location of the center of the faces in the view in meters."""
        return self.surface.face_y[self.face_indices]

    @property
    def face_z(self) -> NDArray:
        """Cartesian z location of the center of the faces in the view in meters."""
        return self.surface.face_z[self.face_indices]

    @property
    def edge_face_distance(self) -> NDArray:
        """
        Distances between the edges and the faces in the view in meters.

        Dimensions: `(n_edge)`
        """
        if self._edge_face_distance is None:
            ei = self.edge_indices
            self._edge_face_distance = (
                self.surface.edge_face_distance
                if isinstance(ei, slice) and ei == slice(None)
                else self.surface.edge_face_distance[ei]
            )
        return self._edge_face_distance

    @property
    def edge_length(self) -> NDArray:
        """
        Lengths of the edges in the view in meters.

        Dimensions: `(n_edge)`
        """
        if self._edge_length is None:
            ei = self.edge_indices
            self._edge_length = (
                self.surface.edge_length
                if isinstance(ei, slice) and ei == slice(None)
                else self.surface.edge_length[ei]
            )
        return self._edge_length

    @property
    def node_lat(self) -> NDArray:
        """Latitude of the nodes in the view in degrees."""
        return self.surface.node_lat[self.node_indices]

    @property
    def node_lon(self) -> NDArray:
        """Longitude of the nodes in the view in degrees."""
        return self.surface.node_lon[self.node_indices]

    @property
    def node_x(self) -> NDArray:
        """Cartesian x location of the nodes in the view in meters."""
        return self.surface.node_x[self.node_indices]

    @property
    def node_y(self) -> NDArray:
        """Cartesian y location of the nodes in the view in meters."""
        return self.surface.node_y[self.node_indices]

    @property
    def node_z(self) -> NDArray:
        """Cartesian z location of the nodes in the view in meters."""
        return self.surface.node_z[self.node_indices]

    @property
    def area(self) -> float:
        """The total area of the faces in the view in m²."""
        if self._area is None:
            self._area = float(self.face_area.sum())
        return self._area

    @property
    def face_indices(self) -> NDArray:
        """The indices of the faces in the view."""
        if self._face_indices is None:
            raise ValueError("face_indices must be set to use this object.")
        return self._face_indices

    @property
    def node_indices(self) -> NDArray:
        """The indices of the nodes in the view."""
        if self._node_indices is None:
            self._node_indices = _unique_indices(self.surface.face_node_connectivity[self.face_indices], self.surface.n_node)

        return self._node_indices

    @property
    def edge_indices(self) -> NDArray:
        """The indices of the edges in the view."""
        if self._edge_indices is None:
            self._edge_indices = _unique_indices(self.surface.face_edge_connectivity[self.face_indices], self.surface.n_edge)
        return self._edge_indices

    def _build_local_connectivity(self) -> bool:
        """
        Build all six local connectivity arrays at once with a single Rust call, if the view's indices allow it.

        Each array is identical to what `_remap_connectivity_to_local` produces for it individually. Building them together means
        the global-to-local map of each index domain (faces, nodes, edges) is only built once.

        Returns
        -------
        bool
            True if the arrays were built, or False if the indices are not all integer arrays (e.g. a slice for a global view),
            in which case the caller should fall back to `_remap_connectivity_to_local`.
        """
        face_indices, node_indices, edge_indices = self.face_indices, self.node_indices, self.edge_indices
        if not all(isinstance(idx, np.ndarray) and idx.dtype.kind in "iu" for idx in (face_indices, node_indices, edge_indices)):
            return False
        (
            self._face_edge_connectivity,
            self._face_node_connectivity,
            self._face_face_connectivity,
            self._node_face_connectivity,
            self._edge_face_connectivity,
            self._edge_node_connectivity,
        ) = surface_bindings.build_local_connectivity_from_handle(
            self.surface._get_grid_handle(),
            np.ascontiguousarray(face_indices.ravel(), dtype=np.int64),
            np.ascontiguousarray(node_indices.ravel(), dtype=np.int64),
            np.ascontiguousarray(edge_indices.ravel(), dtype=np.int64),
        )
        return True

    @property
    def edge_face_connectivity(self) -> NDArray:
        """
        Local indices of the faces that make up the edges.

        Dimensions: `(n_edge, 2)`
        """
        if self._edge_face_connectivity is None and not self._build_local_connectivity():
            self._edge_face_connectivity = self._remap_connectivity_to_local(
                connectivity_array=self.surface.edge_face_connectivity,
                row_indices=self.edge_indices,
                value_indices=self.face_indices,
                total_value_size=self.surface.n_face,
            )
        return self._edge_face_connectivity

    @property
    def face_edge_connectivity(self) -> NDArray:
        """
        Local indices of the edges that make up the faces.

        Dimensions: `(n_face, n_max_face_edges)`
        """
        if self._face_edge_connectivity is None and not self._build_local_connectivity():
            self._face_edge_connectivity = self._remap_connectivity_to_local(
                connectivity_array=self.surface.face_edge_connectivity,
                row_indices=self.face_indices,
                value_indices=self.edge_indices,
                total_value_size=self.surface.n_edge,
            )
        return self._face_edge_connectivity

    @property
    def face_node_connectivity(self) -> NDArray:
        """
        Local indices of the nodes that make up the faces.

        Dimensions: `(n_face, n_max_face_nodes)`

        Nodes are in counter-clockwise order.
        """
        if self._face_node_connectivity is None and not self._build_local_connectivity():
            self._face_node_connectivity = self._remap_connectivity_to_local(
                connectivity_array=self.surface.face_node_connectivity,
                row_indices=self.face_indices,
                value_indices=self.node_indices,
                total_value_size=self.surface.n_node,
            )
        return self._face_node_connectivity

    @property
    def face_face_connectivity(self) -> NDArray:
        """
        Indices of the faces that surround the faces.

        Dimensions: `(n_face, n_max_face_faces)`
        """
        if self._face_face_connectivity is None and not self._build_local_connectivity():
            self._face_face_connectivity = self._remap_connectivity_to_local(
                connectivity_array=self.surface.face_face_connectivity,
                row_indices=self.face_indices,
                value_indices=self.face_indices,
                total_value_size=self.surface.n_face,
            )
        return self._face_face_connectivity

    @property
    def node_face_connectivity(self) -> NDArray:
        """
        Indices of the faces that surround the nodes.

        Dimensions: `(n_node, n_max_node_faces)`
        """
        if self._node_face_connectivity is None and not self._build_local_connectivity():
            self._node_face_connectivity = self._remap_connectivity_to_local(
                connectivity_array=self.surface.node_face_connectivity,
                row_indices=self.node_indices,
                value_indices=self.face_indices,
                total_value_size=self.surface.n_face,
            )
        return self._node_face_connectivity

    @property
    def edge_node_connectivity(self) -> NDArray:
        """
        Local indices of the nodes that make up the edges.

        Dimensions: `(n_edge, 2)`
        """
        if self._edge_node_connectivity is None and not self._build_local_connectivity():
            self._edge_node_connectivity = self._remap_connectivity_to_local(
                connectivity_array=self.surface.edge_node_connectivity,
                row_indices=self.edge_indices,
                value_indices=self.node_indices,
                total_value_size=self.surface.n_node,
            )
        return self._edge_node_connectivity

    @property
    def crs(self) -> CRS:
        """
        Return a local Azimuthal Equidistant (AEQD) CRS centered on `self.location` (in meters).

        If `self.location` is not set, fall back to the parent `Surface` geographic CRS.
        The AEQD CRS uses the target body's spherical radius.
        """
        if self._crs is None:
            self._crs = self.surface.get_crs(
                radius=self.surface.radius,
                name=self.surface.target.name,
                location=self.location,
            )
        return self._crs

    def read_saved_output(
        self,
        interval: int | None = None,
        reset: bool = False,
        variables: list[str] | None = None,
        **kwargs: Any,
    ) -> uxr.UxDataset:
        """
        Read the saved local surface data from disk for a given interval number and return it as a UxDataset.

        Parameters
        ----------
        interval : int | None, optional
            Interval number of data file to read. Default is None (all intervals are read).
        reset : bool, optional
            Flag to indicate whether to reset the surface. If True it reads in the grid but creates an empty dataset and saves it to interval 0. Default is False.
        variables : list[str] | None, optional
            Optional list of variable names to lazy-load (supported by the Zarr v3 store). Default is None (all variables).
        **kwargs : Any
            |kwargs|

        Returns
        -------
        UxDataset
            An initialized UxDataset object containing the grid and data.
        """
        if self.is_local:
            uxds_global = self.surface.read_saved_output(interval=interval, reset=reset, variables=variables, **kwargs)
            if not reset:
                if "n_face" in uxds_global.dims:
                    return uxr.UxDataset(uxds_global.sel(n_face=self.face_indices), uxgrid=self.uxgrid)
                return uxr.UxDataset(uxds_global, uxgrid=self.uxgrid)
            else:
                return uxr.UxDataset(uxgrid=self.uxgrid)

        # Reuse the in-memory grid when available to avoid reloading the grid store on every interval load
        uxgrid = self.surface.uxgrid
        if uxgrid is None:
            uxgrid = self.surface._load_uxgrid()

        if reset:
            filename = self.output_dir / self.output_filename(0)
            filename.unlink(missing_ok=True)
            object.__setattr__(self.surface, "_surface_store", None)
            if self.surface.zarr_store_path.exists():
                shutil.rmtree(self.surface.zarr_store_path, ignore_errors=True)
            return uxr.UxDataset(uxgrid=uxgrid)

        if self.surface._has_zarr_store():
            store = self.surface._get_surface_store(create=False)
            saved_intervals = store.get_saved_interval_numbers()
            if not saved_intervals:
                return uxr.UxDataset(uxgrid=uxgrid)

            if interval is None:
                target_intervals = saved_intervals
            elif interval < 0:
                target_intervals = [saved_intervals[interval]]
            elif interval in saved_intervals:
                target_intervals = [interval]
            else:
                return uxr.UxDataset(uxgrid=uxgrid)

            tv_all = store.get_time_variables(interval=None)
            ds_list = []
            for iv in target_intervals:
                loaded = store.load_interval(int(iv), var_names=variables, include_static=(variables is None))
                data_vars: dict[str, Any] = {}
                for vname, (dims, arr, attrs) in loaded.items():
                    data_vars[vname] = (["interval", *dims], arr[np.newaxis, ...], attrs)
                for tk, tv in tv_all.get(int(iv), {}).items():
                    data_vars[tk] = (["interval"], np.array([tv], dtype=np.float64))
                ds_list.append(xr.Dataset(data_vars=data_vars, coords={"interval": [int(iv)]}))

            ds = ds_list[0] if len(ds_list) == 1 else xr.concat(ds_list, dim="interval", join="outer")
        else:
            files = super().read_saved_output(interval=interval, **kwargs)
            if isinstance(files, tuple):
                ds, _grid = files
            else:
                ds = None
            if ds is None:
                return uxr.UxDataset(uxgrid=uxgrid)

        uxds = uxr.UxDataset.from_xarray(ds, uxgrid=uxgrid)
        for v in uxds.data_vars:
            uxds[v].attrs = ds[v].attrs.copy()
            # Ensure that the tags are the correct data type
            if "layer" in ds[v].dims:
                uxds[v] = uxds[v].astype(np.uint64)
        for old_name, new_name in _VARIABLE_ALIASES.items():
            if old_name in uxds.data_vars and new_name not in uxds.data_vars:
                uxds = uxds.rename({old_name: new_name})
                if uxds[new_name].attrs.get("long_name") == old_name.replace("_", " "):
                    uxds[new_name].attrs["long_name"] = new_name.replace("_", " ")
        return uxds

    @property
    def uxgrid(self) -> uxr.Grid:
        """The Uxarrray Grid representation of the local surface."""
        if self._uxgrid is None:
            if self.is_global:
                self._uxgrid = self.surface.uxgrid
            else:
                # face_x/y/z and node_x/y/z are passed in meters, as before
                arrays = {
                    name: getattr(self, name)
                    for name in (
                        "face_x",
                        "face_y",
                        "face_z",
                        "face_lat",
                        "face_lon",
                        "node_x",
                        "node_y",
                        "node_z",
                        "node_lat",
                        "node_lon",
                        "edge_face_distance",
                        "edge_length",
                        "edge_face_connectivity",
                        "face_edge_connectivity",
                        "face_node_connectivity",
                        "face_face_connectivity",
                        "node_face_connectivity",
                        "edge_node_connectivity",
                    )
                }
                self._uxgrid = uxgrid_from_arrays(arrays)
        return self._uxgrid

    @property
    def uxds(self) -> UxDataset:
        """The UxDataset representation of the local surface."""
        if self.is_global:
            return self.surface.uxds
        return uxr.UxDataset(self.surface.uxds.loc[{"n_face": self.face_indices}], uxgrid=self.uxgrid)

    @property
    def grid_file(self) -> Path:
        """Path to the grid store of the parent surface, which holds this surface's mesh."""
        return self.surface.grid_file

    @property
    def zarr_store_path(self) -> Path:
        """Path to the sharded Zarr v3 surface history store."""
        return self.output_dir / f"{self._output_file_prefix}.zarr"

    @property
    def pix(self) -> float:
        """The effective pixel size of the base surface in meters."""
        return self.surface.pix

    @property
    def radius(self) -> float:
        """The radius of the local region in meters."""
        return self.region_radius

    @property
    def plot_dir(self) -> Path:
        """The directory to save plots to."""
        return self.surface.plot_dir

    @property
    def from_surface(self) -> Transformer:
        """A pyproj Transformer object to convert from the surface CRS to the local CRS."""
        if self._from_surface is None:
            from pyproj import Transformer

            self._from_surface = Transformer.from_crs(
                self.surface.crs,
                self.crs,
                always_xy=True,
            )
        return self._from_surface

    @property
    def to_surface(self) -> Transformer:
        """A pyproj Transformer object to convert from the local CRS to the surface CRS."""
        if self._to_surface is None:
            from pyproj import Transformer

            self._to_surface = Transformer.from_crs(
                self.crs,
                self.surface.crs,
                always_xy=True,
            )
        return self._to_surface

    def set_face_proj(self):
        """
        Set the projected x and y coordinates of the faces relative to the LocalSurface center.
        """
        if self._face_proj_x is None and self._location is not None:
            self._set_distances_and_bearings()
        if self._face_proj_x is None and self.face_distance is not None and self.face_bearing is not None:
            # Distances and bearings were set explicitly without a location
            self._face_proj_x = self.face_distance * np.sin(np.radians(self.face_bearing))
            self._face_proj_y = self.face_distance * np.cos(np.radians(self.face_bearing))
        return

    def set_node_proj(self):
        """
        Set the projected x and y coordinates of the nodes relative to the LocalSurface center.
        """
        if self._node_proj_x is None and self._location is not None:
            self._set_distances_and_bearings()
        if self._node_proj_x is None and self.node_distance is not None and self.node_bearing is not None:
            # Distances and bearings were set explicitly without a location
            self._node_proj_x = self.node_distance * np.sin(np.radians(self.node_bearing))
            self._node_proj_y = self.node_distance * np.cos(np.radians(self.node_bearing))
        return

    @property
    def face_proj_x(self) -> NDArray:
        """The projected x coordinates of the faces relative to the LocalSurface center in meters."""
        return self._face_proj_x

    @property
    def face_proj_y(self) -> NDArray:
        """The projected y coordinates of the faces relative to the LocalSurface center in meters."""
        return self._face_proj_y

    @property
    def node_proj_x(self) -> NDArray:
        """The projected x coordinates of the nodes relative to the LocalSurface center in meters."""
        return self._node_proj_x

    @property
    def node_proj_y(self) -> NDArray:
        """The projected y coordinates of the nodes relative to the LocalSurface center in meters."""
        return self._node_proj_y

    @property
    def desloped_face_elevation(self) -> NDArray | None:
        """The local face elevations with the regional reference plane removed, or None if not yet computed."""
        return self._desloped_face_elevation

    def compute_desloped_face_elevation(self, reference_radius: FloatLike | None = None):
        """Compute the face elevations with the mean slope of the region removed."""
        if self.is_local and (self._desloped_face_elevation is None or reference_radius is not None):
            reference_elevation = self.get_reference_surface(reference_radius=reference_radius, only_faces=True)
            self._desloped_face_elevation = np.asarray(self.face_elevation, dtype=np.float64) - reference_elevation
        return

    @property
    def is_local(self) -> bool:
        """Whether this surface is a local region or the full global surface."""
        return self.location is not None

    @property
    def is_global(self) -> bool:
        """Whether this surface is the full global surface."""
        return self.location is None

    def data_composer(self) -> DataComposer:
        """
        Creates a ``DataComposer`` tied to this ``LocalSurface``. This should usually be called in a ``with`` statement.

        Returns
        -------
        DataComposer
        """
        return DataComposer(self)

    @property
    def face_variables(self) -> list[str]:
        """
        Returns a list of the data variables currently being stored on the faces.
        """
        return [v for v in self.uxds.variables if "n_face" in self.uxds[v].dims]

    @property
    def node_variables(self) -> list[str]:
        """
        Returns a list of the data variables currently being stored on the nodes.
        """
        return [v for v in self.uxds.variables if "n_node" in self.uxds[v].dims]

    def measure_morphometry(self, crater: Any, **kwargs: Any):
        """
        Measure morphometric parameters for a ``Crater`` or sequence of ``Crater`` objects on this local region.

        Parameters
        ----------
        crater : Crater or Sequence[Crater]
            Crater object (or sequence of craters) specifying the center ``location`` and initial morphometry guess.
        **kwargs : Any
            Options forwarded to :py:meth:`~cratermaker.components.counting.Counting.measure_morphometry`.

        Returns
        -------
        MeasuredMorphometry or MeasuredMorphometryBatch
        """
        from cratermaker.components.counting._morphometry import measure_surface_morphometry

        return measure_surface_morphometry(self, crater, **kwargs)


