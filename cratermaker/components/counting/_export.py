"""GIS vector, VTK, CSV, SCC, and Craterstats export mixin for Counting."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
import xarray as xr
from tqdm import tqdm

from cratermaker import __version__ as cratermaker_version
from cratermaker.bindings import surface_bindings
from cratermaker.components.counting._plotting import _ring_polydata, _ring_vertex_count
from cratermaker.components.crater import Crater
from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP, FloatLike

if TYPE_CHECKING:
    from geopandas import GeoSeries
    from vtk import vtkPolyData


class _CountingExportMixin:
    """Export and format-conversion methods for :class:`Counting`."""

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

        for c_type, crater_ds in zip(crater_types, crater_ds_list, strict=True):
            if isinstance(crater_ds, dict):
                interval_numbers = list(crater_ds.keys())
            elif isinstance(crater_ds, xr.Dataset) and "interval" in crater_ds.coords:
                interval_numbers = list(crater_ds.interval.values)
            else:
                interval_numbers = [0] if interval is None else [interval]
            for iv in interval_numbers:
                ds_iv = crater_ds.get(iv) if isinstance(crater_ds, dict) else crater_ds
                if ds_iv is not None and isinstance(ds_iv, xr.Dataset) and "interval" in ds_iv.dims:
                    ds_iv = ds_iv.sel(interval=iv)
                if driver.upper() == "SCC":
                    scc_craters = ds_iv if ds_iv is not None else []
                    self.to_scc_file(
                        craters=scc_craters,
                        interval=iv,
                        crater_type=c_type,
                        **kwargs,
                    )
                    continue
                if driver.upper() == "CSV" and ds_iv is not None:
                    self.to_csv_file(
                        craters=ds_iv,
                        interval=iv,
                        crater_type=c_type,
                        **kwargs,
                    )
                    continue
                if driver.upper() in VECTOR_DRIVER_TO_EXTENSION_MAP and ds_iv is not None:
                    self.to_vector_file(
                        craters=ds_iv,
                        interval=iv,
                        crater_type=c_type,
                        driver=driver,
                        **kwargs,
                    )
                    continue
                craters = self.Crater.from_xarray(ds_iv, interval=iv) if ds_iv is not None else []
                if driver.upper() in ["VTK", "VTP"] and ds_iv is not None:
                    self.to_vtk_file(
                        craters=craters,
                        interval=iv,
                        crater_type=c_type,
                        **kwargs,
                    )

        self.ask_overwrite = ask_overwrite_orig
        return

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
                semimajor = (
                    np.asarray(ds["semimajor_axis"].values, dtype=np.float64)
                    if "semimajor_axis" in ds
                    else rads.copy()
                )
                semiminor = (
                    np.asarray(ds["semiminor_axis"].values, dtype=np.float64)
                    if "semiminor_axis" in ds
                    else rads.copy()
                )
                orient = (
                    np.asarray(ds["orientation"].values, dtype=np.float64)
                    if "orientation" in ds
                    else np.zeros_like(rads)
                )
                if use_measured_properties:
                    if "measured_semimajor_axis" in ds:
                        ma = np.asarray(ds["measured_semimajor_axis"].values, dtype=np.float64)
                        semimajor = np.where(np.isnan(ma), semimajor, ma)
                    if "measured_semiminor_axis" in ds:
                        mb = np.asarray(ds["measured_semiminor_axis"].values, dtype=np.float64)
                        semiminor = np.where(np.isnan(mb), semiminor, mb)
                    if "measured_orientation" in ds:
                        mo = np.asarray(ds["measured_orientation"].values, dtype=np.float64)
                        orient = np.where(np.isnan(mo), orient, mo)
            else:
                attrs_df = pd.DataFrame()
                lons = lats = semimajor = semiminor = orient = np.empty(0, dtype=np.float64)
        else:
            crater_list = self._validate_export_args(crater_type=crater_type, interval=interval, craters=craters)
            if len(crater_list) > 0:
                rows = [_convert_tuple_vars(input_dict=c.as_dict(skip_complex_data=True), inverse=False) for c in crater_list]
                attrs_df = pd.DataFrame(rows)
                if use_measured_properties:
                    lons = np.fromiter((c.measured_location[0] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    lats = np.fromiter((c.measured_location[1] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    semimajor = np.fromiter(
                        (c.measured_semimajor_axis for c in crater_list), dtype=np.float64, count=len(crater_list)
                    )
                    semiminor = np.fromiter(
                        (c.measured_semiminor_axis for c in crater_list), dtype=np.float64, count=len(crater_list)
                    )
                    orient = np.fromiter(
                        (c.measured_orientation for c in crater_list), dtype=np.float64, count=len(crater_list)
                    )
                else:
                    lons = np.fromiter((c.location[0] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    lats = np.fromiter((c.location[1] for c in crater_list), dtype=np.float64, count=len(crater_list))
                    semimajor = np.fromiter((c.semimajor_axis for c in crater_list), dtype=np.float64, count=len(crater_list))
                    semiminor = np.fromiter((c.semiminor_axis for c in crater_list), dtype=np.float64, count=len(crater_list))
                    orient = np.fromiter((c.orientation for c in crater_list), dtype=np.float64, count=len(crater_list))
            else:
                attrs_df = pd.DataFrame()
                lons = lats = semimajor = semiminor = orient = np.empty(0, dtype=np.float64)

        # Build rim polygons via Rust geodesic ellipse evaluation on the target sphere
        n_craters = len(lons)
        geoms: list[Polygon] = []
        if n_craters > 0:
            body_radius = float(surface.radius)
            n_pts = int(n_vertices) + 1
            for i in range(n_craters):
                poly_lon, poly_lat = surface_bindings.geodesic_ellipse_lonlat(
                    float(lons[i]),
                    float(lats[i]),
                    float(semimajor[i]),
                    float(semiminor[i]),
                    float(orient[i]),
                    body_radius,
                    n_pts,
                )
                geoms.append(Polygon(np.column_stack((poly_lon, poly_lat))))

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
            vtkPoints,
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
