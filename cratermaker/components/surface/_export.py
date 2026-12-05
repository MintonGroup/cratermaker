"""GIS vector, VTK dual/primal mesh, and region polygon export mixin for LocalSurface."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
import uxarray as uxr
from uxarray import UxDataset

if TYPE_CHECKING:
    import pyvista as pv
    from vtk import vtkUnstructuredGrid


class _LocalSurfaceExportMixin:
    """Vector and VTK export methods for :class:`~cratermaker.components.surface.local.LocalSurface`."""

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
            # The mesh's own arrays only: the derived connectivity and face centers the grid also holds add nothing to a
            # VTK file, whose cells carry the connectivity
            grid_vars = ["node_lon", "node_lat", "node_x", "node_y", "node_z", "face_node_connectivity", "n_nodes_per_face", "face_areas"]
            grid_ds = self.uxgrid.to_xarray()
            grid = self.to_vtk_mesh(uxds=grid_ds[[v for v in grid_vars if v in grid_ds.variables]])
            _write_current_mesh(grid, grid_filename)

        for interval in interval_numbers:
            uxdsi = uxds.sel(interval=interval).load()
            mesh = self.to_vtk_mesh(uxds=uxdsi)

            filename = self.export_dir / self.output_filename(interval=interval).replace(self.output_file_extension, "vtp")
            _write_current_mesh(mesh, filename)

        return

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
