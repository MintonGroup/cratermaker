from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

from cratermaker.components.surface import Surface
from cratermaker.components.target import Target
from cratermaker.constants import FloatLike, PairOfFloats
from cratermaker.utils.general_utils import format_large_units, parameter


@Surface.register("arbitrary_resolution")
class ArbitraryResolutionSurface(Surface):
    """
    Create a uniform grid configuration with an arbitrary user-defined face resolution. This will not be as regular as IcosphereSurface, but can be any resolution desired.

    Parameters
    ----------
    resolution : float
        The approximate face size for the mesh in meters.
    target : Target, optional
        The target body or name of a known target body for the impact simulation.
    reset : bool, optional
        Flag to indicate whether to reset the surface. Default is True.
    regrid : bool, optional
        Flag to indicate whether to regrid the surface. Default is False.
    sim_dir : str | Path, optional
        |sim_dir|

    Returns
    -------
    ArbitraryResolutionSurface
        An instance of the ArbitraryResolutionSurface class initialized with the given resolution.
    """

    def __init__(
        self,
        resolution: FloatLike | None = None,
        target: Target | str | None = None,
        reset: bool = True,
        regrid: bool = False,
        sim_dir: str | Path | None = None,
        *,
        pix: FloatLike | None = None,
        simdir: str | Path | None = None,
        **kwargs: Any,
    ):
        from cratermaker.utils.general_utils import _warn_deprecated, coerce_length

        if resolution is not None and pix is not None and resolution != pix:
            raise ValueError("Specify only one of 'resolution' or 'pix', not both.")
        elif pix is not None and resolution is None:
            _warn_deprecated("pix", "resolution", external_only=True)
        if resolution is not None:
            pix = resolution
        super().__init__(target=target, sim_dir=sim_dir, simdir=simdir, **kwargs)
        self.resolution = coerce_length(pix)
        self._load_from_files(reset=reset, regrid=regrid, **kwargs)

    def __str__(self) -> str:
        str_repr = super().__str__()
        pix_mean = format_large_units(self.pix_mean, quantity="length")
        pix_std = format_large_units(self.pix_std, quantity="length")
        str_repr += f"Effective pixel size: {pix_mean} +/- {pix_std}"
        return str_repr

    @property
    def _hashvars(self):
        """
        The variables used to generate the hash.
        """
        return super()._hashvars + [self.pix]

    @parameter
    def resolution(self) -> float:
        """
        The approximate face size for a cell of the mesh in meters.
        """
        return self._pix

    @resolution.setter
    def resolution(self, value: FloatLike | None) -> None:
        if value is None:
            value = (
                np.sqrt(4 * np.pi * self.radius**2) * 1e-3
            )  # Default mesh scale that is somewhat comparable to a 1000x1000 CTEM grid
        elif not isinstance(value, FloatLike) or np.isnan(value) or np.isinf(value) or value <= 0:
            raise TypeError("pix must be a positive float")
        self._pix = float(value)

    @property
    def pix(self) -> float:
        """Alias for :py:attr:`resolution`."""
        return self._pix

    @pix.setter
    def pix(self, value: FloatLike | None) -> None:
        self.resolution = value

    @staticmethod
    def _distribute_points(
        distance: FloatLike,
        radius: FloatLike = 1.0,
        lon_range: PairOfFloats = (-180, 180),
        lat_range: PairOfFloats = (-90, 90),
    ) -> NDArray:
        """
        Distributes points on a sphere using Deserno's algorithm (Deserno, 2004 [#deserno_how_2004]_).

        Parameters
        ----------
        distance : float
            Approximate distance between points, used to determine the number of points, where n = 1/distance**2 when distributed over the whole sphere.
        radius : float, optional
            Radius of the sphere. Default is 1.0
        lon_range : tuple, optional
            Range of longitudes in degrees. Default is (-180,180).
        lat_range : tuple, optional
            Range of latitudes in degrees. Default is (-90,90).

        Returns
        -------
        (3,n) ndarray of np.float64
            Array of cartesian points on the sphere.

        References
        ----------
        .. [#deserno_how_2004] Deserno, M., 2004. How to generate equidistributed points on the surface of a sphere. Max-Planck-Institut für Polymerforschung. `PDF <https://www.cmu.edu/biolphys/deserno/pdf/sphere_equi.pdf>`_

        """
        from cratermaker.bindings import surface_bindings

        points = surface_bindings.distribute_points_deserno(
            float(distance),
            float(radius),
            (float(lon_range[0]), float(lon_range[1])),
            (float(lat_range[0]), float(lat_range[1])),
        )
        if points.shape[1] == 0:
            return
        return points

    def _generate_face_distribution(self, **kwargs: Any) -> NDArray:
        """
        Creates the points that define the mesh centers.

        Returns
        -------
        (3,n) ndarray of np.float64
            Array of points on a unit sphere.
        """
        pix_str = format_large_units(self.pix, quantity="length")
        if not self.quiet:
            print(f"Generating a mesh with uniformly distributed faces of size ~{pix_str}.")
        points = self._distribute_points(distance=self.pix / self.radius)
        points[:, 0] = np.array([0, 0, 1])
        points[:, -1] = np.array([0, 0, -1])
        return points
