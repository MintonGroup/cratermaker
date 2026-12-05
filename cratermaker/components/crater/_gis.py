"""Geodesic polygon generation and GeoSeries export mixin for Crater."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np

if TYPE_CHECKING:
    from geopandas import GeoSeries

    from cratermaker.components.surface import Surface


class _CraterGISMixin:
    """Geodesic GIS geometry methods for :class:`Crater`."""

    def to_geoseries(
        self,
        n: int = 121,
        surface: Surface | None = None,
        split_antimeridian: bool = True,
        use_measured_properties: bool = True,
        follow_topography: bool = True,
        **kwargs: Any,
    ) -> GeoSeries:
        """
        Geodesic ellipse on a sphere: for each bearing theta from the center, we shoot a geodesic with distance r(theta) = (a*b)/sqrt((b*ct)^2 + (a*st)^2), then rotate all bearings by the crater's orientation.

        Each vertex has the elevation of the surface beneath it (that of its nearest node), so the outline follows the topography,
        unless `follow_topography` is False.

        Parameters
        ----------
        n : int, optional
            Number of points to use for the polygon, by default 121 (every 3 degrees plus the end point).
        surface : Surface | None, optional
            Surface object providing planetary radius and CRS.
        split_antimeridian : bool, optional
            If True, split the polygon into a GeometryCollection if it crosses the antimeridian, by default True.
        use_measured_properties : bool, optional
            If True, use the current measured crater properties (semimajor_axis, semiminor_axis, location, orientation) instead of the initial ones, by default True.
        follow_topography : bool, optional
            If True, each vertex has the elevation of the surface beneath it. If False, the vertices have zero elevation (for
            callers that set the elevations of many outlines at once). Default is True.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        geopandas.GeoSeries
            A GeoSeries containing a Shapely Polygon in lon/lat degrees.
        """
        from pyproj import Geod
        from shapely.geometry import GeometryCollection, LineString, Polygon
        from shapely.ops import split

        from cratermaker.components.surface import Surface

        if surface is None and getattr(self, "morphology", None) is not None:
            surface = self.morphology.surface
        surface = Surface.maker(surface)
        geod = Geod(a=surface.target.radius, b=surface.target.radius)
        theta = np.linspace(0.0, 360.0, num=n, endpoint=True)
        if use_measured_properties:
            a = self.measured_semimajor_axis
            b = self.measured_semiminor_axis
            lon, lat = self.measured_location
            phi = self.measured_orientation
        else:
            a = self.semimajor_axis
            b = self.semiminor_axis
            lon, lat = self.location
            phi = self.orientation

        # Polar radius of an axis-aligned ellipse in a Euclidean tangent plane
        ct = np.cos(np.deg2rad(theta))
        st = np.sin(np.deg2rad(theta))
        r = (a * b) / np.sqrt((b * ct) ** 2 + (a * st) ** 2)

        # Bearings (from east, CCW) rotated by azimuth
        bearings = theta + phi % 360.0

        # Forward geodesic for each bearing/distance
        poly_lon, poly_lat, _ = geod.fwd(lon * np.ones_like(bearings), lat * np.ones_like(bearings), bearings, r)

        # The elevation of each vertex is that of the surface beneath it (its nearest node), so the outline follows the topography
        if follow_topography:
            z = np.asarray(surface.node_elevation)[surface.find_nearest_nodes(poly_lon, poly_lat)]
        else:
            z = np.zeros_like(poly_lon)

        # Correct for potential antimeridian crossing
        if split_antimeridian and np.ptp(poly_lon) > 180.0:
            center_sign = np.sign(lon)
            poly_lon = np.where(np.sign(poly_lon) != center_sign, poly_lon + 360.0 * center_sign, poly_lon)
            poly = Polygon(zip(poly_lon, poly_lat, z, strict=True))
            merdian_lon = 180.0 * center_sign
            meridian = LineString([(merdian_lon, -90.0), (merdian_lon, 90.0)])
            poly = split(poly, meridian)

            def lon_flip(lon, lat, z=None):
                lon = np.where(np.abs(lon) >= 180.0, lon - 360.0 * np.sign(lon), lon)
                return lon, lat

            new_geoms = []
            for p in poly.geoms:
                if np.abs(p.centroid.x) > 180.0:
                    from shapely import transform

                    p = transform(p, lon_flip, interleaved=False)
                new_geoms.append(p)
            poly = GeometryCollection(new_geoms)

        else:
            poly = Polygon(zip(poly_lon, poly_lat, z, strict=True))

        from geopandas import GeoSeries

        return GeoSeries([poly], crs=surface.crs)
