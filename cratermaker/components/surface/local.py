"""LocalSurface regional mesh view, physics operations, plotting, and export."""

from __future__ import annotations

import os
import shutil
import sys
import tempfile
import warnings
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import uxarray as uxr
import xarray as xr
from numpy.typing import ArrayLike, NDArray
from tqdm import tqdm
from uxarray import INT_FILL_VALUE, UxDataArray, UxDataset

if TYPE_CHECKING:
    import pyvista as pv
    from matplotlib.axes import Axes
    from pyproj import CRS, Transformer
    from vtk import vtkUnstructuredGrid

from cratermaker.bindings import surface_bindings
from cratermaker.components.surface import (
    _COLORBAR_HEIGHT,
    _N_TAG_LAYERS,
    _STATIC_VAR_NAMES,
    _SURFACE_CACHE_SIZE,
    _VARIABLE_ALIASES,
    _is_raster_source,
    _resolve_variable_name,
    _unique_indices,
    _unit_vectors,
    Surface,
)
from cratermaker.components.surface.composer import DataComposer
from cratermaker.constants import _SMALLFAC, _VSMALL, FloatLike, PairOfFloats
from cratermaker.core.base import CratermakerBase
from cratermaker.utils.general_utils import convert_deg2m_res, format_large_units, validate_and_normalize_location
from cratermaker.utils.montecarlo_utils import _get_one_random_location


class LocalSurface(CratermakerBase):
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
                        return arr[self.face_indices, ...]
                    elif arr.shape[0] == self.surface.n_node:
                        return arr[self.node_indices, ...]
                    elif arr.shape[0] == self.surface.n_edge:
                        return arr[self.edge_indices, ...]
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

        def raise_invalid_elevation_error(e):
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

    def apply_diffusion(self, kdiff: FloatLike | NDArray, track_regolith: bool = True) -> None:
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

        """
        if np.isscalar(kdiff):
            kdiff = np.full(self.n_face, kdiff)
        elif kdiff.size != self.n_face:
            raise ValueError("kdiff must be a scalar or an array with the same size as the number of faces in the grid")
        if np.any(kdiff < 0.0):
            raise ValueError("kdiff must be greater than 0.0")
        kdiff = np.asarray(kdiff, dtype=np.float64)
        kdiffmax = np.max(kdiff)

        if abs(kdiffmax) < _VSMALL:
            return

        subsurface = getattr(self.surface, "_subsurface", None)
        comp_stack = (
            subsurface.composition._stack
            if subsurface is not None and subsurface.composition is not None and subsurface.composition.n_materials > 0
            else None
        )
        delta_face_elevation = surface_bindings.apply_diffusion(
            face_kappa=kdiff,
            face_variable=self.face_elevation,
            region=self,
            composition=comp_stack,
        )
        self.update_elevation(delta_face_elevation)
        if comp_stack is not None:
            subsurface.composition.sync_regolith_to_surface()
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

    def slope_collapse(self, critical_slope_angle: FloatLike = 40.0, track_regolith: bool = True) -> NDArray:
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
            critical_slope = np.tan(np.deg2rad(critical_slope_angle))
        except ValueError as e:
            raise ValueError("critical_slope_angle must be between 0 and 90 degrees") from e

        subsurface = getattr(self.surface, "_subsurface", None)
        comp_stack = (
            subsurface.composition._stack
            if subsurface is not None and subsurface.composition is not None and subsurface.composition.n_materials > 0
            else None
        )
        delta_face_elevation = surface_bindings.slope_collapse(
            critical_slope=critical_slope,
            region=self,
            composition=comp_stack,
        )
        self.update_elevation(delta_face_elevation)
        if comp_stack is not None:
            subsurface.composition.sync_regolith_to_surface()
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
        slope = surface_bindings.compute_slope(region=self)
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
            )
        else:
            raise ValueError(f"Unknown noise model: {model}")
        # Compute the weighted mean to ensure volume conservation
        mean = np.sum(noise[: self.n_face] * self.face_area) / self.area
        noise -= mean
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

    def export(
        self,
        driver: str = "GPKG",
        interval: int | None = None,
        ask_overwrite: bool | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Export the surface view data to a specified file format and stores it in the default export directory.

        If the format is "VTK," the data will be exported using the :py:meth:`Surface.to_vtk_file` method. Otherwise, it will use the :py:meth:`Surface.to_vector_file` to export the data.

        Parameters
        ----------
        driver : str, optional
            The driver to use export the data to. Supported formats are 'VTK' or a driver supported by GeoPandas ('GPKG', 'ESRI Shapefile', etc.), and 'GeoTIFF'.
        interval : int | None, optional
            |interval_export|
        ask_overwrite : bool | None, optional
            |ask_overwrite_methods|
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP

        # Temporarily set the ask_overwrite attribute for the duration of the export, but reset it to its original value afterwards.
        ask_overwrite_orig = self.ask_overwrite
        if ask_overwrite is not None:
            self.ask_overwrite = ask_overwrite

        saved = self.surface.get_saved_interval_numbers()
        saved_intervals = saved[0] if saved and saved[0] else []
        if interval is not None:
            if interval < 0 and saved_intervals:
                interval = saved_intervals[interval]
            if interval >= 0 and interval not in saved_intervals:
                self.surface.save(interval=interval, **kwargs, skip_actions=True)
        if driver.upper() in ["VTK", "VTP"]:
            self.to_vtk_file(
                interval=interval,
                **kwargs,
            )
        elif driver.upper() in ["GEOTIFF", "GTIFF", "TIFF", "TIF"]:
            self.to_geotiff_file(
                interval=interval,
                **kwargs,
            )
        elif driver.upper() in VECTOR_DRIVER_TO_EXTENSION_MAP:
            self.to_vector_file(
                driver=driver,
                interval=interval,
                **kwargs,
            )
        self.ask_overwrite = ask_overwrite_orig
        return

    def to_vector_file(
        self,
        driver: str = "GPKG",
        interval: int | None = None,
        to_file_kwargs: dict | None = None,
        **kwargs: Any,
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
        to_file_kwargs : dict | None, optional
            Additional keyword arguments to pass to the GeoDataFrame.to_file method.
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP

        def _write_dataset(uxds, filename, layer_name, driver, **kwargs):
            if self.is_global:
                # Exclude periodic elements for global surfaces. For some reason, UxArray gets the windings wrong when using the split argument, so we have to exclude instead.
                gdfargs = {"engine": "geopandas", "periodic_elements": "exclude"}
            else:
                gdfargs = {"engine": "geopandas", "periodic_elements": "ignore"}

            # Convert to GeoDataFrame once, then attach face variables without rebuilding geometries per variable
            gdf = uxds.uxgrid.to_geodataframe(**gdfargs).set_crs(self.surface.crs).to_crs(self.crs)
            variables = [v for v in uxds.data_vars if any(dim == "n_face" for dim in uxds[v].dims)]
            if not variables:
                raise ValueError("No face-based variables found to export to file.")

            # Shapefile can't store the crater id layers, so we remove variables with the pattern "idXX"
            if driver == "ESRI Shapefile":
                variables = [var for var in variables if not var.startswith("id")]

            # If periodic elements were excluded, map the kept face indices once via uxgrid._non_periodic_face_indices
            # or a single variable's DataFrame alignment, avoiding repeated polygon construction.
            n_gdf = len(gdf)
            if n_gdf == uxds.uxgrid.n_face:
                for var in variables:
                    if len(uxds[var].dims) == 1:
                        gdf[var] = np.asarray(uxds[var].values)
                    elif "layer" in uxds[var].dims:
                        vals = np.asarray(uxds[var].values)
                        for layer in range(uxds.layer.size):
                            gdf[f"{var}{layer:02d}"] = vals[:, layer]
            else:
                # Periodic faces were excluded: extract the kept face mask once using a dummy index array
                idx_da = uxr.UxDataArray(
                    data=np.arange(uxds.uxgrid.n_face, dtype=np.int64),
                    dims=("n_face",),
                    name="_face_idx",
                    uxgrid=uxds.uxgrid,
                )
                kept_faces = idx_da.to_geodataframe(**gdfargs)["_face_idx"].to_numpy(dtype=np.int64)
                for var in variables:
                    if len(uxds[var].dims) == 1:
                        gdf[var] = np.asarray(uxds[var].values)[kept_faces]
                    elif "layer" in uxds[var].dims:
                        vals = np.asarray(uxds[var].values)
                        for layer in range(uxds.layer.size):
                            gdf[f"{var}{layer:02d}"] = vals[kept_faces, layer]

            # Rename columns if exporting to Shapefile to comply with field name length limits
            if driver == "ESRI Shapefile":
                gdf = gdf.rename(columns={col: shp_key_fix(col) for col in gdf.columns})

            # OGR has no unsigned 64-bit field type, so uint64 values >= 2**63 (e.g. hashed crater ids) overflow on write.
            # Reinterpret the bits as int64, which is lossless: recover the original ids with `.to_numpy().view(np.uint64)`.
            for col in gdf.columns:
                if gdf[col].dtype == np.uint64:
                    gdf[col] = gdf[col].to_numpy().view(np.int64)

            print(f"Exporting to {filename} using driver {driver}")
            if not self._overwrite_check(filename):
                return
            gdf.to_file(filename, layer=layer_name, driver=driver, **kwargs)
            return

        def shp_key_fix(key: str) -> str:
            """
            ESRI Shapefile format limits field names to 10 characters, so this function substitues longer names with shorter alternatives, truncates the results, and sets them to upper case.
            """
            alt_names = {
                "face_elevation": "faceelev",
                "face_distance": "facedis",
                "face_bearing": "facebearng",
                "face_indices": "faceindx",
            }
            for long, short in alt_names.items():
                if long in key:
                    key = key.replace(long, short)
            return key[:10].upper()

        # Common alias for Shapefile
        if driver.upper() == "SHP":
            driver = "ESRI Shapefile"

        if driver.upper() in VECTOR_DRIVER_TO_EXTENSION_MAP:
            file_extension = VECTOR_DRIVER_TO_EXTENSION_MAP[driver.upper()]
        else:
            raise ValueError(f"Cannot infer file extension from driver {driver}.")

        uxds = self.read_saved_output(interval=interval, reset=False)
        interval_numbers = uxds.interval.data

        for interval in interval_numbers:
            uxdsi = uxds.sel(interval=interval).load()
            filename = self.export_dir / self.output_filename(interval).replace(self.output_file_extension, file_extension)
            filename.parent.mkdir(parents=True, exist_ok=True)
            _write_dataset(
                uxdsi,
                filename=filename,
                layer_name="face_data",
                driver=driver,
                **to_file_kwargs if to_file_kwargs is not None else {},
            )
        return

    def to_vtk_dual_mesh(self, uxds: UxDataset | None = None, interval: int | None = None) -> pv.PolyData:
        """
        The dual of the mesh as a PyVista mesh, for display: one polygon for each node, joining the centers of the faces around it (uxarray's `Grid.get_dual`), each raised by its face's elevation, with the face variables as its point data.

        The mesh itself is drawn from its nodes, whose elevations are averages of the faces around them, so its surface is
        smoothed by about a face; the dual shows each face at its own elevation. The dual's polygons depend only on the mesh,
        and are cached on the surface (see `_surface_cache_get`).

        Parameters
        ----------
        uxds : UxDataset, optional
            The dataset to show. If None, the currently loaded data of the region (or the saved data of `interval`). Default
            is None.
        interval : int, optional
            The interval to load, if no dataset is given. Default is None.

        Returns
        -------
        pyvista.PolyData
            The dual mesh, with a point for each face of the region.
        """
        if uxds is None:
            uxds = self.uxds if interval is None else self.read_saved_output(interval=interval, reset=False).isel(interval=0)
        key = ("dual", *self._grid_key(self.uxgrid))
        polygons = self._surface_cache_get(key)
        if polygons is None:
            # The dual's faces (one around each node of the mesh: triangles, and squares where four faces of a square lattice
            # meet), as VTK polygons [n, i_1, ..., i_n]
            conn = np.asarray(self.uxgrid.get_dual().face_node_connectivity.values)
            n = (conn >= 0).sum(axis=1)
            rows = n >= 3
            conn, n = conn[rows], n[rows]
            cells = np.column_stack([n, np.where(conn >= 0, conn, 0)])
            polygons = cells[np.arange(cells.shape[1])[None, :] <= n[:, None]]
            self._surface_cache_set(key, polygons)
        face_xyz = np.c_[self.face_x, self.face_y, self.face_z]
        up = face_xyz / np.linalg.norm(face_xyz, axis=1)[:, None]
        points = face_xyz + (np.asarray(uxds["face_elevation"].data)[:, None] * up if "face_elevation" in uxds else 0.0)
        import pyvista as pv

        mesh = pv.PolyData(points, polygons)
        for v in uxds.data_vars:
            if uxds[v].dtype != np.dtype("bool") and uxds[v].ndim > 0 and uxds[v].shape[0] == self.n_face:
                mesh.point_data[v] = uxds[v].data
        return mesh

    def to_vtk_mesh(self, uxds: UxDataset | None = None, interval: int | None = None, **kwargs: Any) -> vtkUnstructuredGrid:
        """
        Exports the regional mesh to a VTK PolyData object.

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
        from vtk import vtkCellArray, vtkPoints, vtkPolyData
        from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
        from vtkmodules.vtkFiltersCore import vtkPolyDataNormals

        if uxds is None:
            if interval is None:
                uxds = self.uxds
            else:
                uxds = self.read_saved_output(interval=interval, reset=False).isel(interval=0)
                interval = None

        if interval is not None:
            if "interval" not in uxds:
                raise ValueError("uxds does not have an 'interval' variable")
            uxds = uxds.isel(interval=interval)

        node_xyz = np.c_[self.node_x, self.node_y, self.node_z]
        node_normals = node_xyz / self.surface.radius
        vtk_point_normals = numpy_to_vtk(np.ascontiguousarray(node_normals, dtype=np.float32), deep=True)
        vtk_point_normals.SetNumberOfComponents(3)
        vtk_point_normals.SetName("Normals")

        # Warp the mesh according to node elevation if it exists
        if "node_elevation" in uxds:
            warped_xyz = np.ascontiguousarray(node_xyz + uxds.node_elevation.data[:, None] * node_normals, dtype=np.float64)
        else:
            warped_xyz = np.ascontiguousarray(node_xyz, dtype=np.float64)

        # Vectorized vtkPoints + vtkPolyData (zero Python loops, no DeepCopy, no vtkGeometryFilter)
        nodes = vtkPoints()
        nodes.SetData(numpy_to_vtk(warped_xyz, deep=True))

        conn = np.asarray(self.face_node_connectivity, dtype=np.int64)
        n_per_face = np.asarray(self.n_nodes_per_face, dtype=np.int64)
        offsets = np.empty(len(n_per_face) + 1, dtype=np.int64)
        offsets[0] = 0
        np.cumsum(n_per_face, out=offsets[1:])
        valid_mask = np.arange(conn.shape[1])[None, :] < n_per_face[:, None]
        flat_conn = np.ascontiguousarray(conn[valid_mask], dtype=np.int64)

        cells = vtkCellArray()
        cells.SetData(numpy_to_vtkIdTypeArray(offsets, deep=True), numpy_to_vtkIdTypeArray(flat_conn, deep=True))

        poly_data = vtkPolyData()
        poly_data.SetPoints(nodes)
        poly_data.SetPolys(cells)

        for v in uxds.variables:
            if uxds[v].dtype == np.dtype("bool"):
                continue
            if "n_node" in uxds[v].dims and not isinstance(self.node_indices, slice) and len(uxds[v].data) > len(self.node_indices):
                array = np.ascontiguousarray(uxds[v].data[self.node_indices])
            else:
                array = np.ascontiguousarray(uxds[v].data)
            array = numpy_to_vtk(array, deep=True)
            array.SetName(v)
            if "n_face" in uxds[v].dims:
                poly_data.GetCellData().AddArray(array)
            elif "n_node" in uxds[v].dims:
                poly_data.GetPointData().AddArray(array)
                if v == "node_elevation":
                    poly_data.GetPointData().SetActiveScalars(v)
            elif uxds[v].dims == ("time",) or uxds[v].size == 1:
                poly_data.GetFieldData().AddArray(array)

        poly_data.GetPointData().SetNormals(vtk_point_normals)
        normals_filter = vtkPolyDataNormals()
        normals_filter.SetInputData(poly_data)
        normals_filter.ComputeCellNormalsOn()
        normals_filter.Update()
        mesh = normals_filter.GetOutput()

        return mesh

    def to_vtk_file(
        self,
        interval: int | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Export the regional mesh to a VTK file and store it in the default export directory.

        Parameters
        ----------
        interval : int, optional
            |interval_export|
        **kwargs : Any
            |kwargs|
        """

        def _write_current_mesh(mesh, output_filename):
            from vtk import vtkXMLPolyDataWriter

            writer = vtkXMLPolyDataWriter()
            writer.SetDataModeToBinary()
            writer.SetCompressorTypeToZLib()
            if not self._overwrite_check(output_filename):
                return
            if output_filename.exists():
                output_filename.unlink()

            writer.SetFileName(str(output_filename))
            writer.SetInputData(mesh)
            print(f"Exporting to {output_filename}")
            writer.Write()
            return

        uxds = self.read_saved_output(interval=interval, reset=False)
        interval_numbers = uxds.interval.data
        if interval is not None:
            if interval < 0:
                interval = interval_numbers[interval]
            interval_numbers = [interval]

        # Check if we need to save the geometry file
        grid_filename = self.export_dir / f"{self._grid_file_prefix}.vtp"
        grid_filename.parent.mkdir(parents=True, exist_ok=True)

        if not grid_filename.exists():
            grid = self.to_vtk_mesh(uxds=self.uxgrid.to_xarray())
            _write_current_mesh(grid, grid_filename)

        for interval in interval_numbers:
            uxdsi = uxds.sel(interval=interval).load()
            mesh = self.to_vtk_mesh(uxds=uxdsi)

            filename = self.export_dir / self.output_filename(interval=interval).replace(self.output_file_extension, "vtp")
            _write_current_mesh(mesh, filename)

        return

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
            The UxDataArray containing the face-based variable to rasterize. If None, the method will use currently loaded data in the surface with "face_elevation" as the default variable. Default is None.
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
        # Check if rasterio is installed, and if not, just return without plotting
        try:
            from rasterio.features import rasterize
            from rasterio.transform import Affine, from_bounds
        except ImportError:
            warnings.warn(
                "rasterio is not installed. Cannot generate plot. On some platforms, you may need to install GDAL first before installing rasterio.",
                stacklevel=2,
            )
            return

        if uxda is None:
            variable_name = _resolve_variable_name(variable_name, self.uxds)
            uxda = self.uxds[variable_name].load()

        W, H = self.get_raster_dims()
        if self.is_global:
            crs = self.crs
            xmin, xmax = -180.0, 180.0
            ymin, ymax = -90.0, 90.0
            transform = from_bounds(xmin, ymin, xmax, ymax, W, H)
        else:
            crs = self.crs
            pix = self.pix
            # The raster pixels are exactly the mesh spacing, with an odd number of them so that one is centered on the
            # region's center. The local mesh is a nearly square lattice of faces centered there, so this puts pixel centers on
            # face centers. If the pixels are a different size than the faces, the two grids drift in and out of alignment, and
            # if pixel edges fall on rows of face centers, pixels along those rows are assigned inconsistently. Either way the
            # result is a grid of lines (a moire pattern) in hillshaded plots.
            # A border of 4 * pix ensures that the pixels along the border of the local region are plotted in full.
            n_half = int(np.ceil((self.region_radius + 4 * pix) / pix))
            W = H = 2 * n_half + 1
            R = 0.5 * W * pix
            xmin, xmax = -R, R
            ymin, ymax = -R, R
            # upper-left at (-R, +R); y increases downward in rasters
            transform = Affine(pix, 0.0, -R, 0.0, -pix, R)
        extent = (xmin, xmax, ymin, ymax)

        # Each pixel takes the value of the face it is assigned (see `_raster_face_index`), which depends only on the mesh and
        # the raster, so it is computed once and reused for every variable and interval
        index = self._raster_face_index(uxda.uxgrid, W, H, transform, crs)
        values = np.asarray(uxda.values, dtype=np.float32)
        raster = np.full((H, W), np.nan, dtype=np.float32)
        inside = index >= 0
        raster[inside] = values[index[inside]]
        return raster, extent, transform, crs

    def _raster_face_index(self, uxgrid: uxr.Grid, W: int, H: int, transform: Any, crs: CRS) -> NDArray[np.int32]:
        """
        The index of the face each pixel of a raster takes its value from (-1 where none), cached on the surface for the mesh and the raster (see `_surface_cache_get`), so that it is reused by every region object made for them.

        The faces are rasterized as polygons (their nodes projected to the raster's CRS), burning in their indices. For a local
        region, the pixels are centered on the faces and the same size, so assigning each pixel the face that contains its
        center gives every pixel exactly its own face. With all_touched, each face would also claim the pixels around its edges,
        and those pixels would take the value of whichever neighboring face happened to be drawn last, which creates seams. A
        global raster can have faces smaller than a pixel, so it uses all_touched to avoid gaps, and leaves out the faces that
        cross the antimeridian (splitting them makes a hash of the raster).
        """
        from rasterio.features import rasterize

        key = ("raster", *self._grid_key(uxgrid), W, H, tuple(transform)[:6], str(crs))
        cached = self._surface_cache_get(key)
        if cached is not None:
            return cached
        node_lon = np.asarray(uxgrid.node_lon.values, dtype=np.float64)
        node_lat = np.asarray(uxgrid.node_lat.values, dtype=np.float64)

        if self.is_global:
            x, y = node_lon, node_lat
        else:
            from pyproj import Transformer

            x, y = Transformer.from_crs(self.surface.crs, crs, always_xy=True).transform(node_lon, node_lat)
        conn = np.asarray(uxgrid.face_node_connectivity.values)
        n_nodes = (conn >= 0).sum(axis=1)
        keep = n_nodes >= 3
        if self.is_global:
            keep[np.asarray(uxgrid.antimeridian_face_indices, dtype=np.int64)] = False
        # The polygons, built for the faces with each number of nodes at once, and drawn in face order
        shapes = [None] * uxgrid.n_face
        for k in np.unique(n_nodes[keep]):
            faces = np.flatnonzero(keep & (n_nodes == k))
            nodes = conn[faces, :k]
            rings = np.stack([x[nodes], y[nodes]], axis=-1)
            rings = np.concatenate([rings, rings[:, :1]], axis=1).tolist()
            for f, ring in zip(faces.tolist(), rings, strict=True):
                shapes[f] = ({"type": "Polygon", "coordinates": [ring]}, f)
        shapes = [shape for shape in shapes if shape is not None]
        index = rasterize(
            shapes=shapes,
            out_shape=(H, W),
            transform=transform,
            fill=-1,
            dtype=np.int32,
            all_touched=self.is_global,
        )
        self._surface_cache_set(key, index)
        return index

    @staticmethod
    def _grid_key(uxgrid: uxr.Grid) -> tuple:
        """A key identifying a mesh (its sizes and a checksum of its node coordinates), for the caches of `_surface_cache_get`."""
        return (
            uxgrid.n_face,
            uxgrid.n_node,
            float(np.sum(uxgrid.node_lon.values, dtype=np.float64)),
            float(np.sum(uxgrid.node_lat.values, dtype=np.float64)),
        )

    def _surface_cache_get(self, key: tuple) -> Any:
        """A value cached on the surface (shared by every region object made for it) for things that depend only on a mesh, such as the pixel-to-face map of a raster or the dual of the mesh; None if it is not cached. The most recent _SURFACE_CACHE_SIZE values are kept."""
        return self.surface.__dict__.setdefault("_mesh_cache", {}).get(key)

    def _surface_cache_set(self, key: tuple, value: Any) -> None:
        """Cache a value on the surface (see `_surface_cache_get`)."""
        cache = self.surface.__dict__.setdefault("_mesh_cache", {})
        cache[key] = value
        while len(cache) > _SURFACE_CACHE_SIZE:
            cache.pop(next(iter(cache)))

    def get_raster_dims(self) -> tuple[int, int]:
        """
        Get the dimensions of the raster based on the region radius (or target, if this is a global surface) and pixel size.

        Returns
        -------
        tuple[int, int]
            The width and height of the raster in pixels.
        """
        if self.is_global:
            # Splitting doesn't work well and makes a hash of the raster. So we'll just drop the periodic elements instead
            xmin, xmax = -180.0, 180.0
            ymin, ymax = -90.0, 90.0
            # Get the approximate pixel size based on the number of faces
            npix = self.surface.n_face
            pix_area = 4.0 * np.pi * (self.surface.radius**2) / npix
            pix = np.sqrt(pix_area)
            deg_per_pix = 180.0 * pix / (np.pi * self.surface.radius)
            xres = yres = deg_per_pix
            W = int(np.ceil((xmax - xmin) / xres))
            H = int(np.ceil((ymax - ymin) / yres))
        else:
            R = self.region_radius
            xmin, xmax = -R, R
            ymin, ymax = -R, R
            pix = self.pix
            W = H = int(max(1, np.ceil((2.0 * R) / pix)))
        return W, H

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
        interval : int, optional
            |interval_export|
        variable_name : str, optional
            The name of the variable to rasterize. Default is "face_elevation".
        """
        import rasterio as rio

        def _write_dataset(uxda, output_filename, **kwargs):
            raster, _, transform, crs = self.to_raster(variable_name=variable_name, uxda=uxda, **kwargs)

            H, W = raster.shape
            profile = {
                "driver": "GTiff",
                "height": H,
                "width": W,
                "count": 1,
                "dtype": raster.dtype,
                "crs": crs,
                "transform": transform,
                "nodata": np.nan,
            }
            if not self._overwrite_check(output_filename):
                return
            print(f"Exporting to {output_filename}")
            with rio.open(output_filename, "w", **profile) as dst:
                dst.write(raster, 1)
            return

        # load data and select the face-based variables
        uxds = self.read_saved_output(interval=interval, reset=False)
        variable_name = _resolve_variable_name(variable_name, uxds)
        interval_numbers = uxds.interval.data
        file_extension = "tif"

        for interval in interval_numbers:
            uxda = uxds.sel(interval=interval)[variable_name].load()
            filename = self.export_dir / f"{self._output_file_prefix}{interval:06d}.{file_extension}"
            filename.parent.mkdir(parents=True, exist_ok=True)
            _write_dataset(
                uxda,
                filename,
                **kwargs,
            )

        return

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
        for var in self.uxds.data_vars:
            if "layer" in self.uxds[var].dims:
                self.sort_tags(name=var)

        self.uxds.close()

        ds = self.uxds.expand_dims(dim="interval").assign_coords({"interval": [interval]})
        if time_variables is not None:
            for k, v in time_variables.items():
                ds[k] = xr.DataArray(data=[v], name=k, dims=["interval"], coords={"interval": [interval]})

        self.surface._save_data(
            ds,
            interval=interval,
            filename=filename,
        )

        if self.is_local:  # Save the local grid if this is a local surface
            self._write_grid_file()

        save_args = {
            "interval": interval,
            "time_variables": time_variables,
            "filename": filename,
            **kwargs,
        }
        super().save(**save_args)

        return

    def _write_grid_file(self, uxgrid: uxr.Grid | None = None, grid_file: Path | str | None = None, **kwargs: Any) -> None:
        """
        Write the grid to a NetCDF file.

        Parameters
        ----------
        uxgrid : uxr.Grid, optional
            The grid to be written to the file. If None, the grid will be obtained from the surface object. Default is None.
        grid_file : Path, str, optional
            The path to the grid file. If None, the path will be obtained from the surface object. Default is None.
        **kwargs : Any
            |kwargs|
        """
        if uxgrid is None:
            uxgrid = self.uxgrid
        if grid_file is None:
            grid_file = self.surface.output_dir / f"{self._grid_file_prefix}.{self._output_file_extension}"
        else:
            grid_file = Path(grid_file)
        self.surface._write_grid_file(uxgrid=uxgrid, grid_file=grid_file, **kwargs)

        return

    def plot(
        self,
        filename: Path | str | None = None,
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
        minimum_plot_width: float | None = 800,
        **kwargs: Any,
    ) -> Axes:
        """
        Plot an image of the local region.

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
            If True, a scalebar will be added to the plot. Default is True.
        colorbar : bool, optional
            If True, a colorbar will be added to the plot when using "map" plot_style or "hillshade" with a variable overlay. Default is True.
        show : bool, optional
            If True, the plot will be displayed. Default for local surfaces is True.
        save : bool, optional
            If True, the plot will be saved to the default plot directory. Default is False unless filename is provided, in which case the default is True.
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
        import matplotlib.pyplot as plt
        from matplotlib import rc_context, rcParams
        from matplotlib.colors import LightSource, Normalize

        if scalebar is None:
            scalebar = True
        interval_numbers = self.surface.get_saved_interval_numbers()[0]
        if interval is None or (interval_numbers and interval == interval_numbers[-1]):
            uxds = self.uxds
        else:
            uxds = self.read_saved_output(interval=interval, reset=False)
            if uxds is None or "interval" not in uxds.coords:
                raise ValueError(
                    f"Interval {interval} was not found in saved surface outputs (available intervals: {interval_numbers})."
                )
            interval = uxds.interval.data.item()
            uxds = uxds.sel(interval=interval)

        variable_uxda = None
        variable_long_name = ""
        variable_units = ""
        if variable is not None:
            if isinstance(variable, UxDataArray):
                variable_uxda = variable
                variable_long_name = variable.attrs.get("long_name", variable_name or variable.name or "")
                variable_units = variable.attrs.get("units", kwargs.pop("units", ""))
            else:
                arr = np.asarray(variable)
                if arr.size != self.n_face:
                    raise ValueError(
                        f"Variable array length ({arr.size}) does not match number of faces ({self.n_face})."
                    )
                variable_uxda = uxds["face_elevation"].copy(data=arr)
                variable_long_name = kwargs.pop("long_name", None) or variable_name or ""
                variable_units = kwargs.pop("units", "")
        else:
            if variable_name is not None:
                variable_name = _resolve_variable_name(variable_name, uxds)
            if variable_name is not None and variable_name not in uxds:
                raise ValueError(f"Variable '{variable_name}' not found in the surface data.")
            if variable_name is None and plot_style == "map":
                variable_name = "face_elevation"
            if variable_name is not None:
                variable_uxda = uxds[variable_name].load()
                variable_long_name = uxds[variable_name].attrs.get("long_name", variable_name)
                variable_units = uxds[variable_name].attrs.get("units", "")

        if plot_style == "hillshade":
            do_overlay = variable_uxda is not None
        if close_when_done is None:
            close_when_done = save and not show
        colorbar = colorbar and (plot_style == "map" or do_overlay)

        if variable_uxda is not None:
            ret = self.to_raster(uxda=variable_uxda)
            variable_raster = ret[0]
            extent = ret[1]
            H, W = variable_raster.shape
            vmin = kwargs.pop("vmin", None)
            vmax = kwargs.pop("vmax", None)
            if vmin is None:
                vmin = np.nanmin(variable_raster) if np.any(~np.isnan(variable_raster)) else 0.0
            if vmax is None:
                vmax = np.nanmax(variable_raster) if np.any(~np.isnan(variable_raster)) else 1.0
            norm = Normalize(vmin=vmin, vmax=vmax)
        else:
            vmin = kwargs.pop("vmin", 0.0)
            vmax = kwargs.pop("vmax", 1.0)

        if plot_style == "hillshade":
            hill_args = {"dx": self.pix, "dy": self.pix, "fraction": 1.0}
            ret = self.to_raster(uxda=uxds["face_elevation"].load())
            elevation = ret[0]
            extent = ret[1]
            H, W = elevation.shape
            azimuth = kwargs.pop("azimuth", 300)
            solar_angle = kwargs.pop("solar_angle", 20.0)
            ls = LightSource(azdeg=azimuth, altdeg=solar_angle)
            if do_overlay:
                if cmap is None:
                    cmap = "cividis"
                cmap = plt.get_cmap(cmap)
                variable_raster = np.clip((variable_raster - vmin) / (vmax - vmin), 0.0, 1.0)
                rgb = cmap(variable_raster)
                blend_mode = kwargs.pop("blend_mode", "overlay")
                blended = ls.shade_rgb(rgb, elevation, blend_mode=blend_mode, **hill_args)
                if np.any(np.isnan(variable_raster[~np.isnan(elevation)])):
                    hillshade = ls.hillshade(elevation, **hill_args)
                    graymap = plt.get_cmap("gray")
                    hillshade = graymap(hillshade)
                    cvals = np.where(blended == 0, hillshade, blended)
                else:
                    cvals = blended
            else:
                if cmap is None:
                    cmap = "gray"
                cvals = ls.hillshade(elevation, **hill_args)
            interpolation = kwargs.pop("interpolation", "lanczos")
        elif plot_style == "map":
            if cmap is None:
                cmap = "cividis"
            cvals = variable_raster
            interpolation = kwargs.pop("interpolation", "bicubic")
        else:
            raise ValueError("plot_style must be either 'map' or 'hillshade'")

        if minimum_plot_width is not None:
            dpi = max(minimum_plot_width, W)

        # Plot with a figure 1 inch wide, as tall as the raster's aspect ratio (2:1 for a global map), plus room for the
        # colorbar beneath it, and dpi=resolution for exact pixel size
        ax_width_inches = 1.0
        if ax is None:
            raster_height, raster_width = np.shape(cvals)[:2]
            fig_height = raster_height / raster_width + (_COLORBAR_HEIGHT if colorbar else 0.0)
            _, ax = plt.subplots(figsize=(1, fig_height), dpi=dpi, frameon=False, layout="constrained")
            # Scale point-sized elements relative to the 1-inch high-DPI figure width
            scale_fraction = 72 * ax_width_inches / dpi
            scaled_params = {
                k: v * scale_fraction
                for k, v in rcParams.items()
                if v is not None and type(v) is float and ("pad" in k or "width" in k or "size" in k)
            }
            scaled_params["font.size"] = 24 * scale_fraction
        else:
            # Caller-managed Axes already uses standard Matplotlib figure sizing and DPI
            ax_width_inches = ax.get_position().width * ax.figure.get_figwidth()
            scaled_params = {"font.size": max(8.0, min(14.0, 2.0 * ax_width_inches))}

        with rc_context(scaled_params):
            ax.imshow(cvals, interpolation=interpolation, cmap=cmap, vmin=vmin, vmax=vmax, aspect="equal", extent=extent)
            ax.axis("off")
            xmin, xmax, ymin, ymax = extent
            # Add scale bar before saving/showing image
            if scalebar and self.is_local:
                # Determine max physical size for the scale bar
                max_physical_size = xmax / 2 / np.sqrt(2)

                # Choose "nice" scale bar length
                nice_values = np.array([1, 10, 100, 200, 500, 1000, 2000, 5000, 10000, 20000, 50000, 100000])  # in meters
                scale_length = nice_values[nice_values <= max_physical_size].max()
                bar_height = 0.2 * scale_length
                scale_text = f"{int(scale_length)} m" if scale_length < 1000 else f"{int(scale_length / 1000)} km"

                # Position in lower right corner
                x_start = xmax - scale_length + xmin * 0.05
                y_start = -(ymax - bar_height + ymin * 0.05)

                rect = plt.Rectangle((x_start, y_start), scale_length, bar_height, color="black")
                ax.add_patch(rect)
                # Label above the scale bar
                ax.text(
                    x_start + scale_length / 2,
                    y_start + 2 * bar_height,
                    scale_text,
                    color="black",
                    ha="center",
                    va="bottom",
                    fontweight="bold",
                )
            if label:
                # Label in the upper left corner
                x_start = xmin
                y_start = ymax
                if self.is_local:
                    va = "top"  # Local surfaces are a circle with empty corners, so we can put the label in the upper left corner without it overlapping the surface image.
                else:
                    va = "bottom"  # Global surfaces fill most of the entire image, so we need to place the label above the plotting area to avoid overlap.
                ax.text(
                    x_start,
                    y_start,
                    label,
                    color="black",
                    ha="left",
                    va=va,
                    fontweight="bold",
                )
            if colorbar:
                norm = Normalize(vmin=vmin, vmax=vmax)
                sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
                cbar = plt.colorbar(sm, ax=ax, orientation="horizontal", shrink=0.5)
                cbar_label = f"{variable_long_name} [{variable_units}]" if variable_units else variable_long_name
                if cbar_label:
                    cbar.set_label(label=cbar_label)

            if save:
                file_prefix = f"{self.output_file_prefix}_{plot_style}"
                if variable_name is not None:
                    file_prefix += f"_{variable_name}"
                if interval is None:
                    uxds = self.uxds
                    if filename is None:
                        filename = self.plot_dir / f"{file_prefix}.{self.output_image_file_extension}"
                else:
                    uxds = self.read_saved_output(interval=interval, reset=False)
                    interval = uxds.interval.data.item()
                    uxds = uxds.sel(interval=interval)
                    if filename is None:
                        filename = self.plot_dir / f"{file_prefix}{interval:06d}.{self.output_image_file_extension}"

                Path(filename).parent.mkdir(parents=True, exist_ok=True)
                plt.savefig(filename, pad_inches=0, dpi=ax.figure.get_dpi())
            if show:
                plt.show()
            if close_when_done and (save or show):
                plt.close()
        return ax

    @staticmethod
    def _compute_scalar_range(
        arr: ArrayLike,
        log_scale: bool = False,
        clim: tuple[float, float] | None = None,
    ) -> tuple[float, float] | None:
        """
        Compute a safe scalar color range for linear or log10 PyVista color mapping.

        When ``log_scale=True``, returns a strictly positive ``(vmin, vmax)`` range so VTK's
        log lookup table never receives non-positive bounds. If the data contain non-positive
        values (e.g., negative crater floors in ``face_elevation`` or exact zeros in
        ``regolith_thickness``), the lower bound is clamped to ``max(min_pos, vmax * 1e-4)``
        so floating-point dust does not stretch the colorbar across ~15 decades. Returns
        ``None`` when ``log_scale=True`` and no positive finite values exist.
        """
        vals = np.asarray(arr, dtype=np.float64)
        finite = vals[np.isfinite(vals)]
        if finite.size == 0:
            return None if log_scale else (0.0, 1.0)

        if not log_scale:
            if clim is not None:
                return (float(clim[0]), float(clim[1]))
            return (float(finite.min()), float(finite.max()))

        if clim is not None and clim[0] > 0.0 and clim[1] > clim[0]:
            return (float(clim[0]), float(clim[1]))

        pos = finite[finite > 0.0]
        if pos.size == 0:
            return None

        vmax = float(pos.max())
        vmin = float(pos.min())
        if float(finite.min()) <= 0.0:
            vmin = max(vmin, vmax * 1e-4)
        if vmin >= vmax:
            return (vmax * 0.1, vmax * 10.0)
        return (vmin, vmax)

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
        Show the local surface region using an interactive 3D plot with PyVista.

        Parameters
        ----------
        variable_name : str | None, optional
            The name of the variable to plot. If the name of the variable is not already stored on the surface mesh, then the `variable` argument must also be passed. Default is None, which will plot the surface with a uniform light grey matte material.
        variable : (n_face) array, optional
            An array face values that will be used to color the surface mesh. This is required if `variable_name` is not a face variable that is already saved in the the uxds dataset. Default is None.
        interval : int | None, optional
            The interval number of the surface to plot. If None, the currently loaded surface data will be used. Default is None.
        theme : str, optional
            The PyVista plot theme to use. If None, the default PyVista theme will be used. Default is "cratermaker".
        transparent_background : bool, optional
            If True, the background of the plot will be transparent. Default is None, which will use the default background setting for the chosen plot theme.
        plotter : pyvista.Plotter, optional
            A pre-existing Plotter object to use. If None, then a new one will be created and returned. Default is None.
        enable_interactive : bool, optional
            If True, the default PyVista key events will be updated to include custom events for toggling scalar visibility, changing the camera view, and showing a help message. Default is True.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        pyvista.Plotter
            The PyVista Plotter object for further customization.
        """
        from cratermaker.constants import PYVISTA_ADD_MESH_KWARGS
        from cratermaker.utils.visualization_utils import toggle_pyvista_actor, update_pyvista_help_message

        def _set_title(uxds, variable_name):
            if variable_name in uxds and "long_name" in uxds[variable_name].attrs:
                if "units" in uxds[variable_name].attrs:
                    title = f"{uxds[variable_name].attrs['long_name']} ({uxds[variable_name].attrs['units']})"
                else:
                    title = uxds[variable_name].attrs["long_name"]
            else:
                title = variable_name
            return title

        def _format_title(base_title: str, is_log: bool) -> str:
            clean = base_title[:-6] if base_title.endswith(" (log)") else base_title
            return f"{clean} (log)" if is_log else clean

        def _apply_scalar_scale(plotter, mesh_actor, arr_name: str, want_log: bool, user_clim=None) -> bool:
            """Apply linear or log10 scale and a safe scalar range to ``mesh_actor``."""
            arr = mesh_actor.mapper.dataset[arr_name]
            rng = self._compute_scalar_range(arr, log_scale=want_log, clim=user_clim)
            actual_log = want_log
            if want_log and rng is None:
                # No positive finite values available for log10; fall back cleanly to linear.
                actual_log = False
                rng = self._compute_scalar_range(arr, log_scale=False, clim=user_clim)
            mesh_actor.mapper.lookup_table.log_scale = actual_log
            if rng is not None:
                mesh_actor.mapper.scalar_range = rng
            if plotter.scalar_bars:
                sb_key = next(iter(plotter.scalar_bars.keys()))
                sb = plotter.scalar_bars[sb_key]
                base = "Albedo" if arr_name == "albedo" else _set_title(self.uxds, arr_name)
                sb.SetTitle(_format_title(base, actual_log))
            return actual_log

        def toggle_log_scale(plotter, explicit_clim=None):
            mesh_actor = plotter.actors[self.target.name]
            if not mesh_actor.mapper.GetScalarVisibility():
                return
            arr_name = mesh_actor.mapper.array_name
            if not arr_name or arr_name not in mesh_actor.mapper.dataset.point_data:
                return
            want_log = not bool(mesh_actor.mapper.lookup_table.log_scale)
            eff_clim = explicit_clim if explicit_clim is not None else ((0.0, 1.0) if arr_name == "albedo" else None)
            _apply_scalar_scale(plotter, mesh_actor, arr_name, want_log, user_clim=eff_clim)
            plotter.update()
            return

        def update_scalars(plotter, explicit_cmap=None, explicit_clim=None):
            camera_orig = plotter.camera
            mesh_actor = plotter.actors[self.target.name]
            if not plotter.scalar_bars:
                scalar_bar_actor = None
            else:
                old_title = next(iter(plotter.scalar_bars.keys()))
                scalar_bar_actor = plotter.scalar_bars[old_title]
            scalar_names = [""]  # Add entry for no scalars
            for v in mesh_actor.mapper.dataset.array_names:
                if v in mesh_actor.mapper.dataset.point_data and v != "Normals":
                    scalar_names.append(v)
            scalar_names = list(set(scalar_names))  # Remove duplicates
            scalar_names.sort()
            if mesh_actor.mapper.GetScalarVisibility():
                idx = scalar_names.index(mesh_actor.mapper.array_name)
                idx += 1
                if idx == len(scalar_names):
                    idx = 0
            else:  # We are currently not showing scalars, so start over from the first non-empty slot
                idx = 1

            next_scalar_name = scalar_names[idx]
            if next_scalar_name == "":
                mesh_actor.mapper.SetScalarVisibility(False)
                if scalar_bar_actor is not None:
                    scalar_bar_actor.SetVisibility(False)
            else:
                want_log = bool(mesh_actor.mapper.lookup_table.log_scale)
                next_cmap = explicit_cmap if explicit_cmap is not None else ("gray" if next_scalar_name == "albedo" else "cividis")
                next_clim = (
                    explicit_clim if explicit_clim is not None else ((0.0, 1.0) if next_scalar_name == "albedo" else None)
                )
                mesh_actor.mapper.SetScalarVisibility(True)
                mesh_actor.mapper.array_name = next_scalar_name
                mesh_actor.mapper.dataset.active_scalars_name = next_scalar_name
                mesh_actor.mapper.SetColorModeToMapScalars()
                mesh_actor.mapper.lookup_table.cmap = next_cmap
                mesh_actor.mapper.SetScalarVisibility(True)
                actual_log = _apply_scalar_scale(plotter, mesh_actor, next_scalar_name, want_log, user_clim=next_clim)
                base_title = "Albedo" if next_scalar_name == "albedo" else _set_title(self.uxds, next_scalar_name)
                title = _format_title(base_title, actual_log)
                if scalar_bar_actor is None:
                    scalar_bar_actor = plotter.add_scalar_bar(title=title, mapper=mesh_actor.mapper)
                else:
                    scalar_bar_actor.SetVisibility(True)
                    scalar_bar_actor.SetTitle(title)
            plotter.camera = camera_orig
            plotter.update()
            return

        def _help_message(help_message: str | None = None):
            import pyvista as pv

            help_message += "\nv: Isometric view"
            help_message += "\nUp/Down: Zoom in/out"
            help_message += "\n+/-: Increase/decrease point size"
            help_message += "\nw: Wireframe view"
            help_message += "\ns: Shaded view"
            help_message += "\nC: Enable cell picking"
            help_message += "\nh: Toggle this help message"
            help_message += "\nq: Quit"
            help_actor = pv.CornerAnnotation(0, help_message, name="help")
            help_actor.SetVisibility(False)
            return help_actor

        def reset_view(plotter):
            if self.is_global:
                plotter.reset_camera()
                plotter.view_yz()
            else:
                # Compute camera position so that it sits over the local region and the region fills the frame
                center_face_ind = self.surface.find_nearest_face(self.location)
                local_center = np.array(
                    [
                        self.surface.face_x[center_face_ind],
                        self.surface.face_y[center_face_ind],
                        self.surface.face_z[center_face_ind],
                    ]
                )
                # Add a 20% buffer to keep the region fully in view
                d = 1.2 * self.radius / np.tan(np.radians(plotter.camera.view_angle / 2))
                distance_multiplier = 1.0 + d / self.target.radius
                plotter.camera_position = local_center * distance_multiplier
                plotter.camera.focal_point = local_center
                plotter.camera.clipping_range = (0.35 * plotter.camera.distance, 2.0 * plotter.camera.distance)
            return

        import pyvista as pv

        if theme is not None:
            pv.set_plot_theme(theme)
        if transparent_background is not None:
            pv.global_theme.transparent_background = transparent_background

        new_plotter = plotter is None
        if new_plotter:
            if theme == "cratermaker":
                plotter = pv.Plotter(lighting="none")
                plotter.add_light(pv.Light(position=(1, 1, 1), light_type="camera light"))
                plotter.add_light(pv.Light(position=(-1, -1, 0), intensity=0.1, light_type="camera light"))
                plotter.enable_hidden_line_removal()
            else:
                plotter = pv.Plotter()

        if interval is None:
            uxds = self.uxds
        else:
            lazy_vars = None
            if self.surface._has_zarr_store():
                # to_vtk_dual_mesh only uses face variables; skip node_elevation (up to 50% of I/O)
                if not enable_interactive:
                    lazy_vars = ["face_elevation"]
                    if variable_name is not None and variable is None:
                        resolved_vn = _resolve_variable_name(variable_name, self.uxds)
                        if resolved_vn not in lazy_vars:
                            lazy_vars.append(resolved_vn)
                elif self.uxds is not None:
                    lazy_vars = [
                        v
                        for v in self.uxds.data_vars
                        if "n_face" in self.uxds[v].dims and v not in _STATIC_VAR_NAMES and self.uxds[v].dtype != np.dtype("bool")
                    ] or None
            uxds = self.read_saved_output(interval=interval, variables=lazy_vars).isel(interval=0)
            interval = None
        # The surface is shown as the dual of the mesh, each face at its own elevation (see `to_vtk_dual_mesh`), with the face
        # variables at its points
        mesh = self.to_vtk_dual_mesh(uxds)

        has_subsurface_albedo = False
        subsurface = getattr(self.surface, "_subsurface", None)
        if (
            subsurface is not None
            and getattr(subsurface, "_composition", None) is not None
            and subsurface._composition.n_materials > 0
            and "albedo" not in mesh.point_data
        ):
            mesh.point_data["albedo"] = subsurface._composition.surface_albedo(depth=0.0, region=self)
            has_subsurface_albedo = True

        if new_plotter:
            reset_view(plotter)

        face_variables = [v for v in mesh.point_data.keys() if v in uxds.data_vars or v == "albedo"]
        component_variables = [v for v in face_variables if v in uxds.data_vars and uxds[v].ndim == 2]

        if variable_name is not None and variable is None:
            variable_name = _resolve_variable_name(variable_name, uxds)
        component = kwargs.pop("component", None)
        if variable_name is not None and variable_name in face_variables:
            title = "Albedo" if variable_name == "albedo" else _set_title(uxds, variable_name)
            if variable_name in component_variables:
                component = 0 if component is None else component
                title += f" (layer {component})"
        else:
            if variable is not None:
                variable = np.asarray(variable, dtype=np.float64)
                if variable.shape[0] != self.n_face:
                    raise ValueError("variable must be a string or an array with the same size as the number of faces in the grid")
                mesh.point_data[variable_name] = variable
                title = variable_name
                if variable.ndim == 2:
                    component = 0 if component is None else component
                    title += f" (layer {component})"
            elif variable_name is not None:
                raise ValueError(
                    f"Variable '{variable_name}' not found in the surface data. The 'variable' argument must be provided with scalar values for the faces."
                )

        use_default_albedo = variable_name is None and has_subsurface_albedo
        if use_default_albedo:
            scalars = "albedo"
        elif variable_name is None:
            scalars = "face_elevation"  # Add a default scalar to enable the cmap to be applied properly if we decide to turn them back on later
        else:
            scalars = variable_name

        explicit_cmap = kwargs.pop("cmap", None)
        explicit_clim = kwargs.get("clim", None)
        cmap = explicit_cmap if explicit_cmap is not None else ("gray" if scalars == "albedo" else "cividis")
        effective_clim = explicit_clim if explicit_clim is not None else ((0.0, 1.0) if scalars == "albedo" else None)
        add_mesh_kwargs = {k: v for k, v in kwargs.items() if k in PYVISTA_ADD_MESH_KWARGS}
        if scalars == "albedo" and "clim" not in add_mesh_kwargs:
            add_mesh_kwargs["clim"] = (0.0, 1.0)
        effective_log_scale = bool(log_scale)
        if effective_log_scale and scalars in mesh.point_data:
            log_clim = self._compute_scalar_range(mesh.point_data[scalars], log_scale=True, clim=effective_clim)
            if log_clim is not None:
                add_mesh_kwargs["clim"] = log_clim
                add_mesh_kwargs["log_scale"] = True
            else:
                effective_log_scale = False
                add_mesh_kwargs["log_scale"] = False
        else:
            add_mesh_kwargs["log_scale"] = False

        add_mesh_kwargs = {
            "name": self.target.name,
            "show_edges": False,
            "show_scalar_bar": False,
            # A light grey, matte (purely diffuse) surface, which shows the topography with more contrast against the dark
            # background than a physically based material under the camera lights
            "color": "#e0e0e0",
            "pbr": False,
            "ambient": 0.05,
            "diffuse": 1.0,
            "specular": 0.0,
            "smooth_shading": True,
            **add_mesh_kwargs,
        }
        mesh_actor = plotter.add_mesh(mesh, scalars=scalars, component=component, cmap=cmap, **add_mesh_kwargs)
        if new_plotter and self.is_global:
            plotter.view_yz()

        if variable_name is None and not use_default_albedo:
            mesh_actor.mapper.SetScalarVisibility(False)
        elif variable_name is not None:
            plotter.add_scalar_bar(title=_format_title(title, effective_log_scale), mapper=mesh_actor.mapper)
        if enable_interactive and new_plotter:
            plotter = update_pyvista_help_message(plotter, new_message="j: Cycle through scalar face variables")
            plotter = update_pyvista_help_message(plotter, new_message="g: Toggle linear/log scalar scale")
            plotter.add_key_event(
                "j",
                lambda plotter=plotter, explicit_cmap=explicit_cmap, explicit_clim=explicit_clim: update_scalars(
                    plotter, explicit_cmap=explicit_cmap, explicit_clim=explicit_clim
                ),
            )
            plotter.add_key_event(
                "g",
                lambda plotter=plotter, explicit_clim=explicit_clim: toggle_log_scale(plotter, explicit_clim=explicit_clim),
            )
            plotter.add_key_event("r", lambda plotter=plotter: reset_view(plotter))

        prop = pv.Property()
        for k, v in kwargs.items():
            if hasattr(prop, k):
                setattr(prop, k, v)
        return plotter

    def _update_pyvista_mesh_interval(
        self,
        plotter: pv.Plotter,
        prev_interval: int,
        new_interval: int,
        step_state: dict[str, Any] | None = None,
    ) -> dict[str, Any] | None:
        """
        Update an existing PyVista surface actor in place when stepping between intervals in `show3d()`.

        Uses Rust `SurfaceStore.step_interval()` for O(1) incremental XOR stepping when backed by `surface.zarr`,
        avoiding mesh/polygon reconstruction and skipping unused node variables.
        """
        mesh_actor = plotter.actors.get(self.target.name)
        if mesh_actor is None:
            return None
        mesh = mesh_actor.mapper.dataset
        face_vars = [v for v in mesh.point_data.keys() if v != "Normals"]
        if "face_elevation" not in face_vars:
            face_vars.append("face_elevation")

        new_arrays: dict[str, NDArray] = {}
        if self.surface._has_zarr_store():
            store = self.surface._get_surface_store(create=False)
            if step_state is None:
                step_state = store.load_interval(int(prev_interval), var_names=face_vars, include_static=False)
            step_state = store.step_interval(int(prev_interval), int(new_interval), step_state, var_names=face_vars)
            for v, (_dims, arr, _attrs) in step_state.items():
                new_arrays[v] = arr[self.face_indices] if self.is_local else arr
        else:
            uxds = self.read_saved_output(interval=new_interval).isel(interval=0)
            for v in face_vars:
                if v in uxds:
                    new_arrays[v] = np.asarray(uxds[v].data)

        if "face_elevation" in new_arrays:
            geom_key = ("dual_geom", *self._grid_key(self.uxgrid))
            geom = self._surface_cache_get(geom_key)
            if geom is None:
                face_xyz = np.c_[self.face_x, self.face_y, self.face_z]
                up = face_xyz / np.linalg.norm(face_xyz, axis=1)[:, None]
                geom = (face_xyz, up)
                self._surface_cache_set(geom_key, geom)
            face_xyz, up = geom
            mesh.points = face_xyz + new_arrays["face_elevation"][:, None] * up
            if "Normals" in mesh.point_data:
                mesh.compute_normals(cell_normals=False, point_normals=True, inplace=True)

        for v, arr in new_arrays.items():
            if v in mesh.point_data:
                mesh.point_data[v] = arr

        if mesh_actor.mapper.GetScalarVisibility() and mesh_actor.mapper.array_name in mesh.point_data:
            is_log = bool(mesh_actor.mapper.lookup_table.log_scale)
            rng = self._compute_scalar_range(mesh.point_data[mesh_actor.mapper.array_name], log_scale=is_log)
            if is_log and rng is None:
                mesh_actor.mapper.lookup_table.log_scale = False
                rng = self._compute_scalar_range(mesh.point_data[mesh_actor.mapper.array_name], log_scale=False)
            if rng is not None:
                mesh_actor.mapper.scalar_range = rng
        mesh.Modified()
        return step_state

    def export_region_polygon(self, driver: str = "GPKG", **kwargs: Any) -> None:
        """
        Export the local surface region as a polygon to a vector file.

        This will create a polygon that can be used for the `OpenCraterTool <https://github.com/thomasheyer/OpenCraterTool>`__ plugin in QGIS.

        Parameters
        ----------
        driver : str, optional
            The OGR driver to use for exporting the polygon. Default is "GPKG"
        **kwargs : Any
            |kwargs|
        """
        import geopandas as gpd
        import pandas as pd

        from cratermaker.components.crater import Crater
        from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP

        if driver.upper() in VECTOR_DRIVER_TO_EXTENSION_MAP:
            file_extension = VECTOR_DRIVER_TO_EXTENSION_MAP[driver.upper()]
        else:
            raise ValueError(f"Cannot infer file extension from driver {driver}.")

        # If this is a local surface, we will use the Crater functionality to generate a polygon representation of it
        if self.is_local:
            region = Crater.maker(radius=self.region_radius, location=self.location, target=self.target)
            geoms = region.to_geoseries(surface=self.surface, split_antimeridian=False, use_measured_properties=False).to_crs(
                self.crs
            )
            df = pd.DataFrame(
                {"area": [self.area], "area_name": ["local_region"]},
                index=[0],
            )
            gdf = gpd.GeoDataFrame(data=df, geometry=geoms, crs=self.crs)
            filename = self.export_dir / f"local_surface_AREA.{file_extension}"
            filename.parent.mkdir(parents=True, exist_ok=True)

            if file_extension == "shp":
                gdf.to_file(filename, driver=driver, **kwargs)
            else:
                gdf.to_file(filename, layer="local_surface_AREA", driver=driver, **kwargs)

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
        # remove grid file from the list, as it is not removed during reset
        if self.grid_file in output_files:
            output_files.remove(self.grid_file)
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
        return self.surface.face_area[self.face_indices]

    @property
    def face_lat(self) -> NDArray:
        """Latitude of the center of the faces in the view in degrees."""
        return self.surface.face_lat[self.face_indices]

    @property
    def face_lon(self) -> NDArray:
        """Longitude of the center of the faces in the view in degrees."""
        return self.surface.face_lon[self.face_indices]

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
        return self.surface.edge_face_distance[self.edge_indices]

    @property
    def edge_length(self) -> NDArray:
        """
        Lengths of the edges in the view in meters.

        Dimensions: `(n_edge)`
        """
        return self.surface.edge_length[self.edge_indices]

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
        ) = surface_bindings.build_local_connectivity(
            face_indices=np.ascontiguousarray(face_indices.ravel(), dtype=np.int64),
            node_indices=np.ascontiguousarray(node_indices.ravel(), dtype=np.int64),
            edge_indices=np.ascontiguousarray(edge_indices.ravel(), dtype=np.int64),
            **self.surface._global_connectivity_args,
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

        # Reuse the in-memory grid when available to avoid re-reading grid.nc (60-210 MB) on every interval load
        uxgrid = self.surface.uxgrid
        if uxgrid is None:
            if not self.grid_file.exists():
                raise ValueError("No grid file found.")
            with xr.open_dataset(self.grid_file, engine="h5netcdf") as grid_ds:
                grid_ds.load()
                uxgrid = uxr.Grid.from_dataset(grid_ds)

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
                grid_ds = xr.Dataset(
                    data_vars={
                        "face_x": (("n_face",), self.face_x),
                        "face_y": (("n_face",), self.face_y),
                        "face_z": (("n_face",), self.face_z),
                        "face_lat": (("n_face",), self.face_lat),
                        "face_lon": (("n_face",), self.face_lon),
                        "node_x": (("n_node",), self.node_x),
                        "node_y": (("n_node",), self.node_y),
                        "node_z": (("n_node",), self.node_z),
                        "node_lat": (("n_node",), self.node_lat),
                        "node_lon": (("n_node",), self.node_lon),
                        "edge_face_distance": (("n_edge",), self.edge_face_distance),
                        "edge_length": (("n_edge",), self.edge_length),
                        "edge_face_connectivity": (
                            ("n_edge", "two"),
                            self.edge_face_connectivity,
                        ),
                        "face_edge_connectivity": (
                            ("n_face", "n_max_face_edges"),
                            self.face_edge_connectivity,
                        ),
                        "face_node_connectivity": (
                            ("n_face", "n_max_face_nodes"),
                            self.face_node_connectivity,
                        ),
                        "face_face_connectivity": (
                            ("n_face", "n_max_face_faces"),
                            self.face_face_connectivity,
                        ),
                        "node_face_connectivity": (
                            ("n_node", "n_max_node_faces"),
                            self.node_face_connectivity,
                        ),
                        "edge_node_connectivity": (
                            ("n_edge", "two"),
                            self.edge_node_connectivity,
                        ),
                    },
                )
                grid_ds["grid_topology"] = self.surface.uxgrid._ds.grid_topology
                self._uxgrid = uxr.Grid.from_dataset(grid_ds)
        return self._uxgrid

    @property
    def uxds(self) -> UxDataset:
        """The UxDataset representation of the local surface."""
        if self.is_global:
            return self.surface.uxds
        return uxr.UxDataset(self.surface.uxds.loc[{"n_face": self.face_indices}], uxgrid=self.uxgrid)

    @property
    def grid_file(self):
        """Path to the grid file."""
        return self.output_dir / f"{self._grid_file_prefix}.{self._output_file_extension}"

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


