import math
from pathlib import Path
from typing import Any

from cratermaker.components.surface import Surface
from cratermaker.components.target import Target
from cratermaker.utils.general_utils import format_large_units, parameter


@Surface.register("icosphere")
class IcosphereSurface(Surface):
    r"""
    Create a uniform grid configuration using an icosphere. This is the most accurate and efficient way to create a uniform grid, but is limited to a few resolutions.

    Parameters
    ----------
    grid_level : int, default 8
        The subdivision level of the icosphere.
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
    IcosphereSurface
        An instance of the IcosphereSurface class initialized with the given subdivision level.

    Notes
    -----
    The number of faces of the icosphere is given by the formula:

    .. math::

        n_{face} = 10 * 4^{\text{grid\_level}} + 2

    The number of nodes is given by the formula:

    .. math::

        n_{node} = 20 * 4^{\text{grid\_level}}
    """

    def __init__(
        self,
        grid_level: int | None = None,
        target: Target | str | None = None,
        reset: bool = True,
        regrid: bool = False,
        sim_dir: str | Path | None = None,
        *,
        gridlevel: int | None = None,
        simdir: str | Path | None = None,
        **kwargs: Any,
    ):
        if grid_level is not None and gridlevel is not None and grid_level != gridlevel:
            raise ValueError("Specify only one of 'grid_level' or 'gridlevel', not both.")
        elif gridlevel is not None and grid_level is None:
            from cratermaker.utils.general_utils import _warn_deprecated

            _warn_deprecated("gridlevel", "grid_level", external_only=True)
        level = grid_level if grid_level is not None else (gridlevel if gridlevel is not None else 8)
        super().__init__(target=target, sim_dir=sim_dir, simdir=simdir, **kwargs)
        self.grid_level = level
        self._load_from_files(reset=reset, regrid=regrid, **kwargs)

    @parameter
    def grid_level(self) -> int:
        """The subdivision level of the icosphere."""
        return self._gridlevel

    @grid_level.setter
    def grid_level(self, value: int) -> None:
        if value < 0:
            raise ValueError("The value of gridlevel must be a non-negative integer.")
        self._gridlevel = int(value)

    @property
    def gridlevel(self) -> int:
        """Alias for :py:attr:`grid_level`."""
        return self._gridlevel

    @gridlevel.setter
    def gridlevel(self, value: int) -> None:
        self.grid_level = value

    def __str__(self) -> str:
        str_repr = super().__str__()
        pix_mean = format_large_units(self.pix_mean, quantity="length")
        pix_std = format_large_units(self.pix_std, quantity="length")
        str_repr += f"Grid Level: {self.gridlevel}\n"
        str_repr += f"Effective pixel size: {pix_mean} +/- {pix_std}\n"
        return str_repr

    @property
    def _hashvars(self):
        """
        The variables used to generate the hash.
        """
        return super()._hashvars + [self.gridlevel]

    def _expected_grid_counts(self) -> tuple[int, int]:
        n_face = 10 * (4**self.gridlevel) + 2
        n_node = 20 * (4**self.gridlevel)
        return (n_face, n_node)

    def _generate_grid(self, **kwargs: Any) -> None:
        """Generate the exact analytical spherical Voronoi dual mesh of the icosphere in Rust."""
        from uxarray.constants import INT_FILL_VALUE

        from cratermaker.bindings import surface_bindings

        if not self.quiet:
            print(f"Generating a mesh with icosphere level {self.gridlevel}.")
        node_lon, node_lat, face_node_conn = surface_bindings.build_icosphere_voronoi(
            self.gridlevel,
            int(INT_FILL_VALUE),
        )
        self._save_grid(node_lon, node_lat, face_node_conn)

    @property
    def pix(self) -> float:
        """The approximate face size for a cell of the mesh in meters."""
        if self._pix is None:
            nfaces = 10 * 4**self.gridlevel + 2
            self._pix = (4 * math.pi * self.radius**2 / nfaces) ** 0.5
        return self._pix
