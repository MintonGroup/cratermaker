"""DataComposer DEM raster mosaicking and NASA PDS LOLA data helpers."""

from __future__ import annotations

from contextlib import AbstractContextManager
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from numpy.typing import NDArray

if TYPE_CHECKING:
    from rasterio import DatasetReader
    from rasterio.windows import Window

    from cratermaker.components.surface import LocalSurface

from cratermaker.bindings import surface_bindings
from cratermaker.constants import FloatLike, PairOfFloats
from cratermaker.utils.progress import progress_bar


class DataComposer(AbstractContextManager):
    """
    Created using ``Surface.data_composer`` or ``LocalSurface.data_composer``. Contains some static methods for loading LOLA data.
    """

    def __init__(self, surface: LocalSurface):
        """
        **Warning:** This object should not be instantiated directly. Instead, use ``Surface.data_composer()`` or ``LocalSurface.data_composer()``.
        """
        object.__setattr__(self, "_name", None)
        object.__setattr__(self, "_long_name", None)
        object.__setattr__(self, "_units", None)
        object.__setattr__(self, "_isfacedata", None)
        object.__setattr__(self, "_overwrite", None)
        object.__setattr__(self, "_iselevation", False)
        object.__setattr__(self, "_resampling_order", 0)
        object.__setattr__(self, "_finished", False)
        object.__setattr__(self, "_surface", surface)
        object.__setattr__(self, "_data", None)
        self._data_list: list[DatasetReader] = []

    def update_elevation(
        self,
        data: DatasetReader | str | list[DatasetReader | str],
        overwrite: bool = True,
        resampling_order: int = 1,
        **kwargs: Any,
    ):
        """
        Adds elevation data to eventually be applied to the surface.

        The data isn't applied until ``finish`` is called or, if applicable, ``self`` exits the ``with`` context.

        Parameters
        ----------
        data : DatasetReader | str | list[DatasetReader | str]
            A single dataset or a list of multiple datasets to be merged.
            Calls ``rasterio.open`` when necessary.
        overwrite : bool, optional, default True
            By default, new data is added to the old data. This flag indicates that the data should be overwritten, replacing any old data with the new data.
        resampling_order: int, optional, default 1
            Order of the resampling of data from the raster file to the surface face locations using scipy.ndimage.map_coordinates. Default is 1 (bilinear). Other common options are 0 (nearest neighbor), 3 (cubic), etc. up to 5. See `scipy.ndimage.map_coordinates <https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.map_coordinates.html>`_ for more details.
        **kwargs : Any
            |kwargs|
        """
        self._iselevation = True
        return self.add_data(
            data=data, name="elevation", long_name=None, units="m", overwrite=overwrite, resampling_order=resampling_order, **kwargs
        )

    def add_data(
        self,
        data: DatasetReader | str | list[DatasetReader | str],
        name: str,
        long_name: str | None = None,
        units: str | None = None,
        isfacedata: bool = True,
        overwrite: bool = True,
        resampling_order: int = 0,
        **kwargs: Any,
    ):
        """
        Adds data to eventually be applied to the surface.

        The data isn't applied until ``finish`` is called or, if applicable, ``self`` exits the ``with`` context.

        Parameters
        ----------
        data : DatasetReader | str | list[DatasetReader | str]
            A single dataset or a list of multiple datasets to be merged.
            Calls ``rasterio.open`` when necessary.
        name: str
            Name of the data variable to store the added data on the surface.
        long_name : str, optional
            Long name of the data variable that will be saved as an attribute if this is new data. If the data already exists on the surface, this will be ignored.
        units : str, optional
            Units of the data variable that will be saved as an attribute if this is new data. If the data already exists on the surface, this will be ignored.
        isfacedata : bool, optional, default True
            Flag to indicate whether the data is face data or node data.
        overwrite : bool, optional, default True
            By default, new data is added to the old data. This flag indicates that the data should be overwritten, replacing any old data with the new data.
        resampling_order: int, optional, default 0
            Order of the resampling of data from the raster file to the surface face locations using scipy.ndimage.map_coordinates. Default is 0 (nearest neighbor). Other common options are 1 (bilinear), 3 (cubic), etc. up to 5. See `scipy.ndimage.map_coordinates <https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.map_coordinates.html>`_ for more details.
        **kwargs : Any
            |kwargs|
        """
        if self._finished:
            raise ValueError(f"{type(self).__name__} is already finished or cancelled.")

        self.name = name
        self.long_name = long_name
        if self.name is None and units is None:
            self.units = "m"
        else:
            self.units = units
        self.isfacedata = isfacedata
        self.overwrite = overwrite
        self.resampling_order = resampling_order

        if not isinstance(data, list):
            self._data = [data].copy()
        else:
            self._data = data.copy()

        import rasterio
        from rasterio import DatasetReader

        for i, src in enumerate(self._data):
            if not isinstance(src, DatasetReader):
                self._data[i] = rasterio.open(src)

            self._data_list.append(self._data[i])

    def cancel(self):
        """
        Cancels the execution and closes all open datasets.
        """
        for dataset in self._data_list:
            dataset.close()
        self._data_list = []
        self._finished = True

    def finish(self):
        """
        Apply all the datasets to the mesh and close them. This is implicitly called when exiting a with context.
        """
        import os

        import scipy.ndimage
        from pyproj import Transformer
        from rasterio.windows import Window

        os.environ["PROJ_IGNORE_CELESTIAL_BODY"] = "YES"

        if self._finished:
            raise ValueError(f"{type(self).__name__} is already finished or cancelled.")

        def _read(dataset: DatasetReader, window: Window | None = None) -> tuple[NDArray, Window]:
            # Constrain the requested window to the actual dataset bounds
            full_window = Window(0, 0, dataset.width, dataset.height)
            if window is None:
                res_window = full_window
            else:
                res_window = window.intersection(full_window).round_offsets().round_lengths()

            print(f"    Reading {dataset.name} ({res_window.width}x{res_window.height}px of {dataset.width}x{dataset.height}px)")

            res = np.empty((res_window.height, res_window.width), dtype=dataset.dtypes[0])

            chunk_size = 1000
            for chunk_row_start in progress_bar(
                range(0, res_window.height, chunk_size), desc="Reading data...", unit="chunks"
            ):
                chunk_height = min(chunk_size, res_window.height - chunk_row_start)

                # Define the sub-window on the remote dataset
                read_window = Window(
                    col_off=res_window.col_off,
                    row_off=res_window.row_off + chunk_row_start,
                    width=res_window.width,
                    height=chunk_height,
                )

                # Read the chunk and place it into our pre-allocated array
                res[chunk_row_start : chunk_row_start + chunk_height, :] = dataset.read(
                    1, window=read_window, out_dtype=np.float32, boundless=True
                )

            return res, res_window

        print(f"Applying {len(self._data_list)} dataset{'' if len(self._data_list) == 1 else 's'} to the mesh")
        if self._iselevation:
            lons = np.concatenate((self._surface.face_lon, self._surface.node_lon))
            lats = np.concatenate((self._surface.face_lat, self._surface.node_lat))
        else:
            lons = self._surface.face_lon
            lats = self._surface.face_lat

        datavals = np.full(lons.shape, np.nan)
        for dataset in self._data_list:
            to_data = Transformer.from_crs(self._surface.surface.crs, dataset.crs, always_xy=True)

            x_coords, y_coords = to_data.transform(lons, lats)

            mask1 = np.isfinite(x_coords) & np.isfinite(y_coords)

            # Transform to fractional grid location so data can be interpolated from the source to the grid
            inv_transform = ~dataset.transform
            cols_frac, rows_frac = inv_transform @ (x_coords[mask1], y_coords[mask1])

            # Filter valid indices using fractional coordinates
            mask2 = (cols_frac >= 0) & (cols_frac < dataset.width) & (rows_frac >= 0) & (rows_frac < dataset.height)
            mask1[mask1] = mask2

            # The inverse transform puts pixel centres at i + 0.5; map_coordinates puts them at i.
            rows_frac = rows_frac[mask2] - 0.5
            cols_frac = cols_frac[mask2] - 0.5

            if self._surface.is_local and len(rows_frac) > 0:
                # Create a window based on the min/max of the exact bounds
                cmin, cmax = int(np.floor(cols_frac.min())), int(np.ceil(cols_frac.max()))
                rmin, rmax = int(np.floor(rows_frac.min())), int(np.ceil(rows_frac.max()))
                target_window = Window(cmin, rmin, cmax - cmin + 1, rmax - rmin + 1)
                data, window = _read(dataset, window=target_window)
            else:
                data, window = _read(dataset)

            # RESAMPLING: Map exact fractional coords to our local window grid
            win_rows = rows_frac - window.row_off
            win_cols = cols_frac - window.col_off

            # Identify valid data points in the source raster
            nodata_val = dataset.nodata
            if nodata_val is None:
                valid_mask = np.isfinite(data)
            else:
                valid_mask = np.isfinite(data) & (data != nodata_val)

            # Convert to float64 to prevent overflow/rounding artifacts during division
            clean_data = np.where(valid_mask, data, 0.0).astype(np.float64)
            weight_grid = valid_mask.astype(np.float64)

            # Interpolate the values (with invalid areas filled with 0.0)
            interpolated_values = scipy.ndimage.map_coordinates(
                clean_data, [win_rows, win_cols], order=self.resampling_order, mode="nearest"
            )

            # Interpolate the weights using the exact same grid transform
            interpolated_weights = scipy.ndimage.map_coordinates(
                weight_grid, [win_rows, win_cols], order=self.resampling_order, mode="nearest"
            )

            # Divide interpolated values by weights to scale out the effect of 0.0 nodata pixels.
            # Avoid division by zero where weights are 0.0
            with np.errstate(invalid="ignore", divide="ignore"):
                values = np.where(interpolated_weights > 0.0, interpolated_values / interpolated_weights, np.nan)

            # Apply a strict threshold on the weights (e.g., 0.5) to define the clean boundary edge.
            # If weight is < 0.5, the point is too close to/outside the valid boundary.
            mask3 = np.isfinite(values) & (interpolated_weights >= 0.5)

            mask1[mask1] = mask3

            scale_factor = 1000.0 if self.units == "m" and "KILOMETER" in dataset.units else 1.0

            datavals[mask1] = values[mask3] * scale_factor
            dataset.close()

        if self._iselevation:
            self._surface.update_elevation(datavals, overwrite=self.overwrite)
        else:
            self._surface.add_data(
                name=self.name,
                data=datavals,
                long_name=self.long_name,
                units=self.units,
                isfacedata=self.isfacedata,
                overwrite=self.overwrite,
            )
        self._data_list = []
        self._data = None
        self._finished = True

    def __enter__(self) -> DataComposer:
        return self

    def __exit__(self, exc_type, exc_val, exc_tb):
        if self.finished:
            return
        if exc_type is None:
            self.finish()
        else:
            self.cancel()

    @staticmethod
    def _get_lola_cylindrical_url_from_pds(
        pds_file_resolution: int,
        location: PairOfFloats,
        boundary_offset: tuple[int, int] = (0, 0),
        dem_src: Literal["sldem", "ldem"] = "sldem",
    ) -> str:
        """
        Retrieve the appropriate LOLA DEM file url for a given location and resolution from the PDS.

        Parameters
        ----------
        pds_file_resolution : int
            DEM resolution in meters per pixel.
        location : PairOfFloats,
            The longitude and latitude of the location in degrees.
        boundary_offset : tuple[int, int], optional
            Offset to apply to tile index to access neighboring tiles. Default is (0, 0). This is used when the local region crosses one or more tile boundaries.
        dem_src : Literal["sldem","ldem]
            Source of DEM files (Kaguya/LOLA SLDEM or LOLA-only LDEM)

        Returns
        -------
        url : str
            Link to the DEM file

        Notes
        -----
        This is meant to be used for mid-latitude regions on the Moon between -60 and 60 degrees latitude.
        For resolutions of 128, 256, and 512 pix/deg, this will return the SLDEM2015 datasets.

        """
        return surface_bindings.lola_cylindrical_url(
            int(pds_file_resolution), (float(location[0]), float(location[1])), tuple(boundary_offset), dem_src
        )

    @staticmethod
    def get_lola_cylindrical_files_from_pds(
        resolution: FloatLike, lat_range: PairOfFloats, lon_range: PairOfFloats
    ) -> tuple[list[str], float]:
        """
        Retrieve the appropriate cylindrically projected LOLA DEM file url or list of urls for a given location and resolution from the PDS.

        This will determine which, if any, boundaries are crossed and will return a list of files to cover a region.

        Parameters
        ----------
        resolution : FloatLike
            Requested resolution in degrees per pixel. The closest available resolution will be used.
        lat_range : tuple of float, optional
            The (min_lat, max_lat) in degrees of the local region.
        lon_range : tuple of float, optional
            The (min_lon, max_lon) in degrees of the local region.
        """
        return surface_bindings.lola_cylindrical_files(
            float(resolution), (float(lat_range[0]), float(lat_range[1])), (float(lon_range[0]), float(lon_range[1]))
        )

    @staticmethod
    def get_lola_polar_files_from_pds(resolution: FloatLike, lat_range: PairOfFloats) -> tuple[list[str], float]:
        """
        Retrieve the appropriate polar projected LOLA DEM file url for a given location and resolution from the PDS.

        Parameters
        ----------
        resolution : FloatLike
            Requested resolution in meters per pixel. The closest available resolution will be used.
        lat_range : tuple of float
            The (min_lat, max_lat) in degrees of the local region.

        """
        return surface_bindings.lola_polar_files(float(resolution), (float(lat_range[0]), float(lat_range[1])))

    @staticmethod
    def get_lola_dem_file_list(
        pix: FloatLike,
        lat_range: PairOfFloats,
        lon_range: PairOfFloats,
    ) -> tuple[list[str], float]:
        """
        Determine the set of LOLA DEM files needed to cover the local region.

        Parameters
        ----------
        pix : FloatLike
            The approximate resolution in meters per pixel to use to select the DEM files.
        lat_range : PairOfFloats, optional
            The (min_lat, max_lat) in degrees of the local region.
        lon_range : PairOfFloats, optional
            The (min_lon, max_lon) in degrees of the local region.
        """
        return surface_bindings.lola_dem_file_list(
            float(pix), (float(lat_range[0]), float(lat_range[1])), (float(lon_range[0]), float(lon_range[1]))
        )

    def populate_with_lola_data(self, pix: FloatLike | None = None):
        """
        Loads the DEM files from LOLA needed to cover the surface.

        Parameters
        ----------
        pix : FloatLike
            The approximate resolution in meters per pixel to use to select the DEM files.
            Defaults to the resolution of the surface used.
        """
        if pix is None:
            pix = self._surface.pix

        if self._surface.is_local:
            lon_min, lon_max, lat_min, lat_max = self._surface.get_location_extents()
            self.update_elevation(
                DataComposer.get_lola_dem_file_list(pix, lat_range=(lat_min, lat_max), lon_range=(lon_min, lon_max))[0]
            )
        else:
            self.update_elevation(DataComposer.get_lola_dem_file_list(pix, lat_range=(-60, 60), lon_range=(-180, 180))[0])
            self.update_elevation(DataComposer.get_lola_polar_files_from_pds(pix, lat_range=(60, -60))[0])
            self.update_elevation(DataComposer.get_lola_polar_files_from_pds(pix, lat_range=(-60, 60))[0])

    @property
    def surface(self) -> LocalSurface:
        """
        The ``LocalSurface`` used to create the ``DataComposer``.
        """
        return self._surface

    @property
    def finished(self):
        """
        Whether ``finish()`` or ``cancel()`` has been called or not.
        """
        return self._finished

    @property
    def name(self) -> str:
        return self._name

    @name.setter
    def name(self, value):
        if not isinstance(value, str):
            raise TypeError("name must be str type")
        self._name = value

    @property
    def long_name(self) -> str | None:
        return self._long_name

    @long_name.setter
    def long_name(self, value):
        if not isinstance(value, str | None):
            raise TypeError("long_name must be str type or None")
        self._long_name = value

    @property
    def units(self) -> str | None:
        return self._units

    @units.setter
    def units(self, value):
        if not isinstance(value, str | None):
            raise TypeError("units must be str type or None")
        self._units = value

    @property
    def isfacedata(self) -> bool:
        return self._isfacedata

    @isfacedata.setter
    def isfacedata(self, value):
        if not isinstance(value, bool):
            raise TypeError("isfacedata must be bool type")
        self._isfacedata = value

    @property
    def overwrite(self) -> bool:
        return self._overwrite

    @overwrite.setter
    def overwrite(self, value):
        if not isinstance(value, bool):
            raise TypeError("overwrite must be bool type")
        self._overwrite = value

    @property
    def resampling_order(self) -> int:
        return self._resampling_order

    @resampling_order.setter
    def resampling_order(self, value):
        value = int(value)
        if value < 0 or value > 5:
            raise ValueError("resampling order must be an integer between 0 and 5")
        self._resampling_order = value
