"""Projected rasterization and Cloud-Optimized GeoTIFF export mixin for LocalSurface."""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import uxarray as uxr
from numpy.typing import NDArray
from uxarray import UxDataArray

from cratermaker.components.surface import _SURFACE_CACHE_SIZE, _resolve_variable_name

if TYPE_CHECKING:
    from pyproj import CRS


class _LocalSurfaceRasterMixin:
    """Rasterization and GeoTIFF export methods for :class:`~cratermaker.components.surface.local.LocalSurface`."""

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
        filename: str | Path | None = None,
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
        filename : str | Path, optional
            Explicit output path when exporting a single interval.
        """
        import rasterio as rio

        def _write_dataset(uxda, output_filename, **kw):
            raster, _, transform, crs = self.to_raster(variable_name=variable_name, uxda=uxda, **kw)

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

        for iv in interval_numbers:
            uxda = uxds.sel(interval=iv)[variable_name].load()
            out_path = (
                Path(filename)
                if filename is not None and len(interval_numbers) == 1
                else self.export_dir / f"{self._output_file_prefix}{iv:06d}.{file_extension}"
            )
            out_path.parent.mkdir(parents=True, exist_ok=True)
            _write_dataset(
                uxda,
                out_path,
                **kwargs,
            )

        return
