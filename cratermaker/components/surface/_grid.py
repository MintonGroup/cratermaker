"""Bridges between the Rust surface grid (``grid.zarr`` and the arrays derived from it) and UXarray."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import uxarray as uxr
import xarray as xr
from numpy.typing import NDArray

from cratermaker.bindings import surface_bindings

# Dimensions of every grid array that can be handed to UXarray, keyed by the UGRID/UXarray variable name.
_GRID_DIMS: dict[str, tuple[str, ...]] = {
    "node_lon": ("n_node",),
    "node_lat": ("n_node",),
    "node_x": ("n_node",),
    "node_y": ("n_node",),
    "node_z": ("n_node",),
    "face_lon": ("n_face",),
    "face_lat": ("n_face",),
    "face_x": ("n_face",),
    "face_y": ("n_face",),
    "face_z": ("n_face",),
    "face_areas": ("n_face",),
    "n_nodes_per_face": ("n_face",),
    "edge_face_distance": ("n_edge",),
    "edge_length": ("n_edge",),
    "face_node_connectivity": ("n_face", "n_max_face_nodes"),
    "edge_node_connectivity": ("n_edge", "two"),
    "face_edge_connectivity": ("n_face", "n_max_face_edges"),
    "edge_face_connectivity": ("n_edge", "two"),
    "face_face_connectivity": ("n_face", "n_max_face_faces"),
    "node_face_connectivity": ("n_node", "n_max_node_faces"),
}


def uxgrid_from_arrays(arrays: dict[str, Any], attrs: dict[str, Any] | None = None) -> uxr.Grid:
    """
    Wrap precomputed grid arrays in a UXarray Grid without UXarray recomputing (or copying) any of them.

    Parameters
    ----------
    arrays : dict[str, Any]
        Grid arrays keyed by their UGRID/UXarray names (as returned by ``surface_bindings.build_surface_grid`` or
        ``load_surface_grid``). Must include ``node_lon``, ``node_lat``, and ``face_node_connectivity``; any other
        recognised array is passed through, and unrecognised keys are ignored.
    attrs : dict[str, Any], optional
        Attributes for the grid (e.g. the grid hash ``_id``).

    Returns
    -------
    uxr.Grid
    """
    import uxarray.conventions.ugrid as ugrid

    data_vars = {name: (dims, arrays[name]) for name, dims in _GRID_DIMS.items() if name in arrays}
    grid_ds = xr.Dataset(data_vars=data_vars, attrs=dict(attrs or {}))
    grid_ds["grid_topology"] = xr.DataArray(-1, attrs=ugrid.BASE_GRID_TOPOLOGY_ATTRS)
    return uxr.Grid.from_dataset(grid_ds)


def load_uxgrid(grid_file: Path | str) -> uxr.Grid:
    """Load ``grid.zarr``, derive all geometry and connectivity in Rust, and wrap the result as a UXarray Grid."""
    arrays, attrs = surface_bindings.load_surface_grid(Path(grid_file))
    return uxgrid_from_arrays(arrays, attrs)


def save_grid(
    grid_file: Path | str,
    node_lon: NDArray[np.float64],
    node_lat: NDArray[np.float64],
    face_node_connectivity: NDArray[np.int64],
    grid_id: str | None,
) -> None:
    """Write a grid topology to ``grid.zarr`` (replacing any existing store), stamped with the grid hash ``grid_id``."""
    attrs = {} if grid_id is None else {"_id": grid_id}
    surface_bindings.save_grid_store(
        Path(grid_file),
        np.ascontiguousarray(node_lon, dtype=np.float64),
        np.ascontiguousarray(node_lat, dtype=np.float64),
        np.ascontiguousarray(face_node_connectivity, dtype=np.int64),
        attrs,
    )


def convert_legacy_grid_file(nc_file: Path | str, grid_file: Path | str) -> None:
    """
    Convert a legacy UGRID NetCDF grid file (``grid.nc``) into a ``grid.zarr`` store, keeping its grid hash.

    The NetCDF file is left in place.
    """
    from cratermaker.utils.general_utils import default_netcdf_engine

    nc_file = Path(nc_file)
    with xr.open_dataset(nc_file, engine=default_netcdf_engine()) as ds:
        ds.load()
    grid_id = ds.attrs.get("_id")
    if grid_id is None and "grid_topology" in ds:
        grid_id = ds["grid_topology"].attrs.get("_id")
    uxgrid = uxr.Grid.from_dataset(ds)
    node_lon = np.ascontiguousarray(uxgrid.node_lon.values, dtype=np.float64)
    node_lat = np.ascontiguousarray(uxgrid.node_lat.values, dtype=np.float64)
    face_node_connectivity = np.ascontiguousarray(uxgrid.face_node_connectivity.values, dtype=np.int64)
    save_grid(grid_file, node_lon, node_lat, face_node_connectivity, None if grid_id is None else str(grid_id))

    # Verify the round trip before relying on the new store
    arrays, _ = surface_bindings.load_surface_grid(Path(grid_file))
    if not (
        np.array_equal(arrays["node_lon"], node_lon)
        and np.array_equal(arrays["node_lat"], node_lat)
        and np.array_equal(arrays["face_node_connectivity"], face_node_connectivity)
    ):
        raise RuntimeError(f"Verification of the grid converted from {nc_file} failed.")
    print(f"Converted legacy grid file {nc_file.name} to {Path(grid_file).name}")
