from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import basicmoon_bindings, scaling_bindings
from cratermaker.components.crater import Crater, CraterFixed
from cratermaker.components.morphology import Morphology, MorphologyCrater, MorphologyCraterVariable
from cratermaker.components.surface import Surface
from cratermaker.constants import FloatLike
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import (
    format_large_units,
    parameter,
    validate_and_normalize_location,
)

_MIN_VOLUME_RETRY_FACES = 8
_SKIP_WARNING_FACES = 50
_CRATER_MAKER_NON_NONE_OVERRIDES = frozenset(
    {
        "crater",
        "id",
        "diameter",
        "radius",
        "final_diameter",
        "final_radius",
        "transient_diameter",
        "transient_radius",
        "morphology_type",
        "semimajor_axis",
        "semiminor_axis",
        "orientation",
        "projectile_diameter",
        "projectile_radius",
        "projectile_mass",
        "projectile_density",
        "projectile_velocity",
        "projectile_mean_velocity",
        "projectile_vertical_velocity",
        "projectile_angle",
        "projectile_direction",
        "projectile_location",
        "location",
        "longitude",
        "latitude",
        "relative_location",
        "time",
        "name",
        "measured_semimajor_axis",
        "measured_semiminor_axis",
        "measured_orientation",
        "measured_diameter",
        "measured_radius",
        "measured_location",
        "measured_rim_height",
        "measured_floor_elevation",
        "degradation_state",
        "production_time",
        "production_ND",
        "production_sequence",
        "ray_rotation",
        "ray_target",
        "seed",
        "rng_seed",
        "rng_state",
        "compute_nominal",
        "floor_elevation",
        "floor_radius",
        "wall_curvature",
        "floor_blend",
        "rim_width",
        "rim_height",
        "frac_ejrim",
        "ejprofile",
        "peak_height",
        "peak_width",
        "peak_ring_radius",
        "peak_center_distance",
        "peak_center_bearing",
        "peak_elongation",
        "peak_elongation_bearing",
        "peak_seed",
        "hfield_seed",
        "ray_seed",
        "floor_tilt",
        "floor_tilt_bearing",
        "scarp_radius",
        "scarp_height",
        "scarp_width",
    }
)
# The names of the morphometric parameters, in the order basicmoon_bindings.sample_basicmoon_morphometry returns them
_MORPHOMETRY_NAMES = tuple(basicmoon_bindings.morphometry_parameter_names())
# The parameters of a realmoon crater's peak and its seeds (realmoon_bindings.sample_realmoon_peak), drawn after its morphometry
_REALMOON_PEAK_NAMES = (
    "peak_height",
    "peak_width",
    "peak_ring_radius",
    "peak_center_distance",
    "peak_center_bearing",
    "peak_elongation",
    "peak_elongation_bearing",
    "peak_seed",
    "hfield_seed",
)

# The crater properties that define the axisymmetric profile, as read by the compiled profile and volume functions
_PROFILE_PARAMETERS = (
    "diameter",
    "radius",
    "transient_radius",
    "floor_elevation",
    "floor_radius",
    "wall_curvature",
    "floor_blend",
    "rim_width",
    "rim_height",
    "frac_ejrim",
    "ejprofile",
    "peak_height",
    "peak_width",
    "peak_ring_radius",
    "peak_center_distance",
    "peak_center_bearing",
    "peak_elongation",
    "peak_elongation_bearing",
    "floor_tilt",
    "floor_tilt_bearing",
    "level_floor",
    "peak_seed",
    "scarp_radius",
    "scarp_height",
    "scarp_width",
)


@dataclass(frozen=True, slots=True)
class BasicMoonCraterFixed(CraterFixed):
    """The fixed (immutable) parameters of a basicmoon crater: its morphometric parameters, set when the crater is made."""

    rim_height: float | None = None
    """Original rim height of the crater in meters relative to the reference surface."""
    floor_elevation: float | None = None
    """Original floor elevation of the crater in meters relative to the reference surface."""
    floor_radius: float | None = None
    """Original floor radius of the crater in meters."""
    wall_curvature: float | None = None
    """A factor that controls the curvature of the crater wall (0 for straight walls, and 1.0 for very curvy walls)."""
    floor_blend: float | None = None
    """A factor that controls how sharply the wall and floor blend (0 for sharp floor-to-wall transition, 1.0 for gentle floor-to-wall transition)."""
    rim_width: float | None = None
    """The width of the crater rim in meters."""
    ejprofile: float | None = None
    """Power law exponent for the ejecta thickness profile of the crater."""
    peak_height: float | None = None
    """Central peak height of the crater in meters relative to the reference surface. 0 for simple craters."""
    peak_width: float | None = None
    """Central peak width of the crater in meters. 0 for simple craters."""
    peak_ring_radius: float | None = None
    """Radius of peak ring in meters. 0 for central peaks."""
    peak_center_distance: float | None = None
    """Distance of the center of the central peak or peak ring from the crater center in meters (used by realmoon)."""
    peak_center_bearing: float | None = None
    """Bearing of the center of the central peak or peak ring from the crater center in degrees clockwise from north (used by realmoon)."""
    peak_elongation: float | None = None
    """Ratio of the long to the short axis of the central peak, at least 1 (used by realmoon; peak rings stay circular)."""
    peak_elongation_bearing: float | None = None
    """Bearing of the long axis of the central peak in degrees clockwise from north (used by realmoon)."""
    peak_seed: int | None = None
    """Seed of the noise of the central peak or peak ring (used by realmoon)."""
    floor_tilt: float | None = None
    """Tilt of the crater floor from level in degrees (relative to the level of the crater's reference plane at its center)."""
    floor_tilt_bearing: float | None = None
    """Bearing the crater floor descends towards in degrees clockwise from north."""
    hfield_seed: int | None = None
    """Seed of the rim outline, field of variation, wall levels and ring scarp variation of the crater (used by realmoon)."""
    ray_seed: int | None = None
    """Seed of the ray pattern of the crater's ejecta. None to draw one when the crater is formed."""
    scarp_radius: float | None = None
    """Radius of the crest of the ring scarp (the nested ring fault of a multiring basin) in meters. 0 for no scarp."""
    scarp_height: float | None = None
    """Height of the crest of the ring scarp above the rest of the profile in meters."""
    scarp_width: float | None = None
    """Width of the inward-facing face of the ring scarp in meters."""

    @property
    def depth_to_diameter(self) -> float | None:
        """
        The depth to diameter ratio of the crater.

        This is computed from `rim_height`-`floor_elevation`.
        """
        floor_elevation = self.floor_elevation
        rim_height = self.rim_height
        if floor_elevation is not None and rim_height is not None:
            return (rim_height - floor_elevation) / self.diameter
        else:
            return None


@Crater.register("basicmooncrater")
class BasicMoonCrater(MorphologyCrater):
    """The basic lunar crater, with an axisymmetric profile and its morphometric parameters (rim height, floor, peak, etc.)."""

    def __init__(
        self,
        crater: Crater | None = None,
        fixed_cls=BasicMoonCraterFixed,
        variable_cls=MorphologyCraterVariable,
        **kwargs,
    ):
        super().__init__(
            crater=crater,
            fixed_cls=fixed_cls,
            variable_cls=variable_cls,
            **kwargs,
        )

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += (
            f"Rim height: {format_large_units(self.rim_height, quantity='length')}\n"
            f"Ejecta fraction of rim: {self.frac_ejrim}\n"
            f"Ejecta profile: {self.ejprofile}\n"
            f"Rim width: {format_large_units(self.rim_width, quantity='length')}\n"
            f"Floor elevation: {format_large_units(self.floor_elevation, quantity='length')}\n"
            f"Floor radius: {format_large_units(self.floor_radius, quantity='length')}\n"
            f"Floor blend factor: {self.floor_blend}\n"
            f"Wall curvature factor: {self.wall_curvature}\n"
            f"Central peak height: {format_large_units(self.peak_height, quantity='length') if self.peak_height else 'None'}\n"
            f"Central peak width: {format_large_units(self.peak_width, quantity='length') if self.peak_width else 'None'}\n"
            f"Central peak offset: {format_large_units(self.peak_ring_radius, quantity='length') if self.peak_ring_radius else 'None'}\n"
            f"Ring scarp radius: {format_large_units(self.scarp_radius, quantity='length') if self.scarp_radius else 'None'}\n"
            f"Ring scarp height: {format_large_units(self.scarp_height, quantity='length') if self.scarp_radius else 'None'}\n"
            f"Ring scarp width: {format_large_units(self.scarp_width, quantity='length') if self.scarp_radius else 'None'}\n"
        )
        return str_repr

    @classmethod
    def maker(
        cls,
        crater: Crater | None = None,
        morphology: Morphology | None = None,
        floor_elevation: float | None = None,
        floor_radius: float | None = None,
        wall_curvature: float | None = None,
        floor_blend: float | None = None,
        rim_width: float | None = None,
        rim_height: float | None = None,
        frac_ejrim: float | None = None,
        ejprofile: float | None = None,
        peak_height: float | None = None,
        peak_width: float | None = None,
        peak_ring_radius: float | None = None,
        peak_center_distance: float | None = None,
        peak_center_bearing: float | None = None,
        peak_elongation: float | None = None,
        peak_elongation_bearing: float | None = None,
        peak_seed: int | None = None,
        hfield_seed: int | None = None,
        ray_seed: int | None = None,
        floor_tilt: float | None = None,
        floor_tilt_bearing: float | None = None,
        scarp_radius: float | None = None,
        scarp_height: float | None = None,
        scarp_width: float | None = None,
        conserve_volume: bool = True,
        monte_carlo: bool | None = None,
        **kwargs: Any,
    ) -> BasicMoonCrater:
        """
        Initialize a BasicMoonCrater object either from an existing Crater object or from parameters.

        This generates a specialized Crater object with morphology parameters.

        Parameters
        ----------
        crater : Crater, optional
            The crater object to be converted into a BasicMoonCrater. If None, then a new crater is created using the provided parameters.
        morphology : Morphology, optional
            The morphology model to use for generating morphology parameters.
        rim_height : float, optional
            Original rim height of the crater in meters relative to the reference surface. If None, it will be computed.
        floor_elevation : float, optional
            Original floor elevation of the crater in meters relative to the reference surface. If None, it will be computed.
        floor_radius : float, optional
            Original floor radius of the crater in meters. If None, it will be computed.
        wall_curvature : float, optional
            A factor that controls the curvature of the crater wall (0 for straight walls, and 1.0 for very curvy walls). If None, it will be computed based on the morphology type and diameter.
        floor_blend: float, optional
            A factor that controls how sharply the wall and floor blend (0 for sharp floor-to-wall transition, 1.0 for gentle floor-to-wall transition). If None, it will be computed based on the morphology type and diameter.
        rim_width : float, optional
            Original width of the crater rim in meters. If None, it will be computed.
        frac_ejrim : float, optional
            The fraction of the rim height that is ejecta (the ejecta thickness at the rim divided by the rim height). If None, it is 0.3 (or that of Orientale for multiring basins), subject to volume conservation.
        ejprofile : float, optional
            The power law exponent of the ejecta thickness profile. If None, it is -3 (or that of Orientale for multiring basins), subject to volume conservation.
        peak_height : float, optional
            Original central peak height of the crater in meters relative to the reference surface. If None, it will be computed for complex craters and multiring basins and set to 0 for all other types.
        peak_width : float, optional
            Original central peak width (standard deviation) of the crater in meters. If None, it will be computed for complex craters and multiring basins (widening to that of the peak ring of Schrodinger as the peak opens into a ring) and set to 0 for all other types.
        peak_ring_radius : float, optional
            Original radius of the peak ring of the crater in meters. If None, it follows the peak ring layout of the morphometry (morphometry.rs): 0 (a central peak) below 200 km, opening into a peak ring between 200 and 300 km, at about 0.4 of the rim radius.
        peak_center_distance : float, optional
            Distance of the center of the central peak or peak ring from the crater center (m). The basicmoon profile is
            axisymmetric and ignores it (default 0); realmoon builds its peaks around this offset center, and if it is None draws
            a random offset (see realmoon._PEAK_OFFSET_SIGMA).
        peak_center_bearing : float, optional
            Bearing of the center of the central peak or peak ring from the crater center (degrees, clockwise from north). The
            basicmoon profile ignores it (default 0); realmoon draws a random bearing if it is None.
        peak_elongation : float, optional
            Ratio of the long to the short axis of the central peak (at least 1; peak rings stay circular). The basicmoon profile
            ignores it (default 1); realmoon draws it if it is None.
        peak_elongation_bearing : float, optional
            Bearing of the long axis of the central peak (degrees, clockwise from north). The basicmoon profile ignores it
            (default 0); realmoon draws it if it is None.
        floor_tilt : float, optional
            Tilt of the crater floor from level (degrees): the floor is level at the level of the crater's reference plane at its
            center (see `form_crater`), tilted by this amount. Drawn if it is None (see the floor tilt of the morphometry, morphometry.rs); 0 for nominal
            craters.
        floor_tilt_bearing : float, optional
            Bearing the crater floor descends towards (degrees, clockwise from north). Drawn if it is None.
        peak_seed : int, optional
            Seed of the noise of the central peak or peak ring (where its massifs stand and how steep their flanks are). The
            basicmoon profile ignores it (default 0); realmoon draws it if it is None.
        hfield_seed : int, optional
            Seed of the rim outline, the field of variation, the wall levels and the variation of the ring scarp of a realmoon
            crater (all drawn from it, so a crater with the same parameters and seed has the same shape). The basicmoon profile
            ignores it; realmoon draws it if it is None.
        ray_seed : int, optional
            Seed of the ray pattern of the crater's ejecta. If None, one is drawn when the crater is formed.
        scarp_radius : float, optional
            Radius of the crest of the ring scarp (the nested ring fault of a multiring basin) in meters; 0 for no scarp. If None, it follows the scarp layout of the morphometry (morphometry.rs): multiring basins have the Outer Rook ring of Orientale, at 0.67 of the rim radius, and other craters none.
        scarp_height : float, optional
            Height of the crest of the ring scarp above the rest of the profile in meters. If None, it follows the scarp layout (0.0025 of the diameter, rising from 0 as multiring basins grow from 500 to 650 km).
        scarp_width : float, optional
            Width of the inward-facing face of the ring scarp in meters; its back slope is three times as wide. If None, it follows the scarp layout (0.074 of the rim radius).
        conserve_volume: bool, optional
            If True, then the ejecta parameters (ejprofile and frac_ejrim) will be adjusted in order to attempt to conserve volume between excavation and deposition; the rim height is never changed. Craters with a ring scarp (multiring basins) are exempt. Note that even when True, further adjustments may be needed when emplacing the crater due to the local topography. Default is True.
        monte_carlo : bool or None, optional
            If True, then crater parameters will be drawn from random distributions. If False, then nominal values will be used for all parameters. If None, then the value of the ``monte_carlo`` of the associated Scaling object will be used. Default is None.
        **kwargs : Any
            The keyword arguments provided are passed down to :py:meth:`MorphologyCrater.maker() <cratermaker.components.morphology.MorphologyCrater.maker>`.  Refer to its documentation for a detailed description of valid keyword arguments.

        Returns
        -------
        BasicMoonCrater
            The new crater.
        """
        # TODO: Add a References section citing Minton et al. (2026) once it is published.
        input_args = locals()
        source = crater
        from cratermaker.components.morphology import Morphology

        if crater is not None and isinstance(crater, BasicMoonCrater):
            for k in ["__class__", "kwargs", "morphology", "crater", "conserve_volume", "cls"]:
                input_args.pop(k, None)
            conserve_volume = conserve_volume and any(v is not None for v in input_args.values())
            # This is a copy operation, to use old values for any un-specified arguments
            floor_elevation = crater.floor_elevation if floor_elevation is None else floor_elevation
            floor_radius = crater.floor_radius if floor_radius is None else floor_radius
            wall_curvature = crater.wall_curvature if wall_curvature is None else wall_curvature
            floor_blend = crater.floor_blend if floor_blend is None else floor_blend
            rim_width = crater.rim_width if rim_width is None else rim_width
            rim_height = crater.rim_height if rim_height is None else rim_height
            frac_ejrim = crater.frac_ejrim if frac_ejrim is None else frac_ejrim
            ejprofile = crater.ejprofile if ejprofile is None else ejprofile
            peak_height = crater.peak_height if peak_height is None else peak_height
            peak_width = crater.peak_width if peak_width is None else peak_width
            peak_ring_radius = crater.peak_ring_radius if peak_ring_radius is None else peak_ring_radius
            peak_center_distance = crater.peak_center_distance if peak_center_distance is None else peak_center_distance
            peak_center_bearing = crater.peak_center_bearing if peak_center_bearing is None else peak_center_bearing
            peak_elongation = crater.peak_elongation if peak_elongation is None else peak_elongation
            peak_elongation_bearing = crater.peak_elongation_bearing if peak_elongation_bearing is None else peak_elongation_bearing
            peak_seed = crater.peak_seed if peak_seed is None else peak_seed
            floor_tilt = crater.floor_tilt if floor_tilt is None else floor_tilt
            floor_tilt_bearing = crater.floor_tilt_bearing if floor_tilt_bearing is None else floor_tilt_bearing
            hfield_seed = crater.hfield_seed if hfield_seed is None else hfield_seed
            ray_seed = crater.ray_seed if ray_seed is None else ray_seed
            scarp_radius = crater.scarp_radius if scarp_radius is None else scarp_radius
            scarp_height = crater.scarp_height if scarp_height is None else scarp_height
            scarp_width = crater.scarp_width if scarp_width is None else scarp_width

        if morphology is None and isinstance(crater, MorphologyCrater):
            morphology = crater.morphology
        if not isinstance(morphology, Morphology):
            morphology = Morphology.maker(morphology, **kwargs)
        crater = super().maker(crater=crater, morphology=morphology, monte_carlo=monte_carlo, **kwargs)
        monte_carlo = monte_carlo if monte_carlo is not None else morphology.scaling.monte_carlo
        compute_nominal = not monte_carlo
        rng = morphology.rng

        # Sample the morphometric parameters that were not given and solve the volume balance of the ejecta, in Rust (see
        # sample_basicmoon_morphometry in morphometry.rs for the fits of the fresh lunar craters they come from)
        given = {
            "rim_height": rim_height,
            "rim_width": rim_width,
            "floor_elevation": floor_elevation,
            "floor_radius": floor_radius,
            "wall_curvature": wall_curvature,
            "floor_blend": floor_blend,
            "frac_ejrim": frac_ejrim,
            "ejprofile": ejprofile,
            "peak_height": peak_height,
            "peak_width": peak_width,
            "peak_ring_radius": peak_ring_radius,
            "floor_tilt": floor_tilt,
            "floor_tilt_bearing": floor_tilt_bearing,
            "scarp_radius": scarp_radius,
            "scarp_height": scarp_height,
            "scarp_width": scarp_width,
        }
        # A crater with every parameter given (such as a copy) draws nothing
        drawn = not compute_nominal and any(v is None for v in given.values())
        seed = int(rng.integers(0, 2**63)) if drawn else 0
        values = basicmoon_bindings.sample_basicmoon_morphometry(
            float(crater.diameter),
            str(crater.morphology_type),
            *morphology._morphometry_settings(compute_nominal, conserve_volume),
            seed,
            transition_diameter=float(morphology.scaling.transition_nominal),
            **{k: float(v) for k, v in given.items() if v is not None},
        )
        kwargs.update(zip(_MORPHOMETRY_NAMES, values, strict=True))
        kwargs.update(
            peak_center_distance=0.0 if peak_center_distance is None else peak_center_distance,
            peak_center_bearing=0.0 if peak_center_bearing is None else peak_center_bearing,
            peak_elongation=1.0 if peak_elongation is None else peak_elongation,
            peak_elongation_bearing=0.0 if peak_elongation_bearing is None else peak_elongation_bearing,
            peak_seed=0 if peak_seed is None else int(peak_seed),
            hfield_seed=None if hfield_seed is None else int(hfield_seed),
            ray_seed=None if ray_seed is None else int(ray_seed),
        )
        return cls(_raw_init=True, crater=crater, morphology=morphology, **kwargs)

    @property
    def rim_height(self) -> float | None:
        """Original rim height of the crater in meters relative to the reference surface."""
        return self._fixed.rim_height

    @property
    def floor_elevation(self) -> float | None:
        """Original floor depth of the crater in meters relative to the reference surface."""
        return self._fixed.floor_elevation

    @property
    def floor_radius(self) -> float | None:
        """Original floor diameter of the crater in meters."""
        return self._fixed.floor_radius

    @property
    def wall_curvature(self) -> float | None:
        """A factor that controls the curvature of the crater wall (0 for straight walls, and 1.0 for very curvy walls). If None, it will be computed based on the morphology type and diameter."""
        return self._fixed.wall_curvature

    @property
    def floor_blend(self) -> float | None:
        """A factor that controls how sharply the wall and floor blend (0 for sharp floor-to-wall transition, 1.0 for gentle floor-to-wall transition)."""
        return self._fixed.floor_blend

    @property
    def rim_width(self) -> float | None:
        """The width of the crater rim in meters."""
        return self._fixed.rim_width

    @property
    def ejprofile(self) -> float | None:
        """Power law exponent for the ejecta thickness profile of the crater."""
        return self._fixed.ejprofile

    @property
    def peak_height(self) -> float | None:
        """Central peak height of the crater in meters relative to the reference surface. 0 for simple craters."""
        return self._fixed.peak_height

    @property
    def peak_width(self) -> float | None:
        """Central peak width of the crater in meters. 0 for simple craters."""
        return self._fixed.peak_width

    @property
    def peak_ring_radius(self) -> float | None:
        """Radius of peak ring in meters. 0 for central peaks."""
        return self._fixed.peak_ring_radius

    @property
    def peak_center_distance(self) -> float | None:
        """Distance of central peak/peak ring from crater center in meters."""
        return self._fixed.peak_center_distance

    @property
    def peak_center_bearing(self) -> float | None:
        """Bearing of the center of the central peak or peak ring from the crater center in degrees clockwise from north."""
        return self._fixed.peak_center_bearing

    @property
    def peak_elongation(self) -> float | None:
        """Ratio of the long to the short axis of the central peak (used by realmoon)."""
        return self._fixed.peak_elongation

    @property
    def peak_elongation_bearing(self) -> float | None:
        """Bearing of the long axis of the central peak in degrees clockwise from north (used by realmoon)."""
        return self._fixed.peak_elongation_bearing

    @property
    def level_floor(self) -> bool:
        """
        Whether the crater's floor is level (tilted by `floor_tilt`) rather than following its reference plane.

        True for craters with a flat floor (all but simple craters); a simple crater (a bowl) follows the local topography.
        """
        return self.morphology_type != "simple"

    @property
    def floor_tilt(self) -> float | None:
        """Tilt of the crater floor from level in degrees (relative to the level of its reference plane at its center)."""
        return self._fixed.floor_tilt

    @property
    def floor_tilt_bearing(self) -> float | None:
        """Bearing the crater floor descends towards in degrees clockwise from north."""
        return self._fixed.floor_tilt_bearing

    @property
    def peak_seed(self) -> int | None:
        """Seed of the noise of the central peak or peak ring (used by realmoon)."""
        return self._fixed.peak_seed

    @property
    def hfield_seed(self) -> int | None:
        """Seed of the rim outline, field of variation, wall levels and ring scarp variation (used by realmoon)."""
        return self._fixed.hfield_seed

    @property
    def ray_seed(self) -> int | None:
        """Seed of the ray pattern of the crater's ejecta, or None to draw one when the crater is formed."""
        return self._fixed.ray_seed

    @property
    def scarp_radius(self) -> float | None:
        """Radius of the crest of the ring scarp (the nested ring fault of a multiring basin) in meters. 0 for no scarp."""
        return self._fixed.scarp_radius

    @property
    def scarp_height(self) -> float | None:
        """Height of the crest of the ring scarp above the rest of the profile in meters."""
        return self._fixed.scarp_height

    @property
    def scarp_width(self) -> float | None:
        """Width of the inward-facing face of the ring scarp in meters."""
        return self._fixed.scarp_width

    @property
    def has_scarp(self) -> bool:
        """Whether the crater has a ring scarp (a multiring basin)."""
        return bool(self.scarp_radius) and self.scarp_radius > 0.0

    @property
    def frac_ejrim(self) -> float | None:
        """Ejecta rim thickness of the crater in meters."""
        return self._var._frac_ejrim


@Morphology.register("basicmoon")
class BasicMoonMorphology(Morphology):
    """
    An operations class for computing the morphology of a crater and applying it to a surface mesh.
    """

    # Whether the central peak is part of the crater's profile (the Gaussian peak of the basic profile), and so of the volume
    # the ejecta is balanced against. A morphology that builds its peak separately, with a volume of its own taken from the
    # crater floor, sets this to False.
    peak_in_profile = True

    # The crater type's fixed fields and maker, and whether its craters have realmoon peaks (see `make_craters`)
    _crater_fixed_cls = BasicMoonCraterFixed
    _crater_maker = BasicMoonCrater.maker.__func__
    _draws_realmoon_peaks = False

    def __init__(
        self,
        surface: Surface | str | None = None,
        ejecta_truncation: FloatLike | None = None,
        dorays: bool | None = None,
        do_rays: bool | None = None,
        fe: FloatLike | None = None,
        deg_factor: FloatLike | None = None,
        deg_rb: FloatLike | None = None,
        deg_psi_1: FloatLike | None = None,
        deg_psi_2: FloatLike | None = None,
        deg_delta: FloatLike | None = None,
        deg_kv1: FloatLike | None = None,
        deg_neq1: FloatLike | None = None,
        deg_eta: FloatLike | None = None,
        deg_gamma: FloatLike | None = None,
        deg_beta: FloatLike | None = None,
        deg_kd1: FloatLike | None = None,
        ejecta_soften_factor: FloatLike | None = None,
        diffusion_model: str | None = None,
        diffusion_critical_slope_angle: FloatLike | None = None,
        ray_model: str | None = None,
        ray_nmax: int | None = None,
        ray_npatt: int | None = None,
        ray_reduction: FloatLike | None = None,
        ray_p: FloatLike | None = None,
        ray_q: int | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        r"""
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        surface : str or Surface, optional
            The name of a Surface object, or an instance of Surface, to be associated the morphology model.
        ejecta_truncation : float, optional
            The relative distance from the rim of the crater to truncate the ejecta blanket, default is None, which will compute a
            truncation distance based on where the ejecta thickness reaches a small value.
        do_rays : bool, optional
            A flag to determine if the ray pattern should be used instead of the homogeneous ejecta blanket (alias: ``dorays``). Default is False.
        ray_model : {"Blevins25", "Minton19", "Huang17"}, optional
            Ray-system spatial modulation model used when ``do_rays=True``. Default is ``"Blevins25"``.
        fe : float, optional
            Distal degradation and ray extent factor in crater radii ``R``. Default is ``20.0``.
        deg_factor : float, optional
            Empirical calibration multiplier on $K_{d,1}$ accounting for diffusive rim-crest expansion and spatially
            clustered ray degradation relative to Minton et al. (2019) Eq. 32. Default is ``1.70``.
        deg_rb : float, optional
            Breakpoint crater radius $r_b$ (m) in the smoothly broken power-law degradation function. Default is ``600.0``.
        deg_psi_1 : float, optional
            Small-crater degradation power-law slope $\psi_1$ below $r_b$. Default is ``2.0``.
        deg_psi_2 : float, optional
            Large-crater degradation power-law slope $\psi_2$ above $r_b$ (set equal to ``deg_psi_1`` for an unbroken power law).
            Default is ``1.0``.
        deg_delta : float, optional
            Smoothing width $\Delta$ of the broken power-law transition across $r_b$. Default is ``0.5``.
        deg_kv1 : float, optional
            Calibrated single-crater visibility threshold $K_{v,1}$ in Minton et al. (2019) Eq. 32.
        deg_neq1 : float, optional
            Empirical mare equilibrium cumulative coefficient $N_{\mathrm{eq},1}$ in Minton et al. (2019) Eq. 32. Default is ``0.0084``.
        deg_eta, deg_gamma, deg_beta : float, optional
            Analytical equilibrium scaling exponents $(\eta, \gamma, \beta)$ in Minton et al. (2019) Eq. 32.
        deg_kd1 : float or None, optional
            Optional direct override for the small-crater degradation coefficient $K_{d,1}$.
        ejecta_soften_factor : float, optional
            Scaling factor for ejecta burial degradation ($k = \text{ejecta\_soften\_factor} \cdot t^2$).
        diffusion_model : {"transport_length", "linear"}, optional
            The model of the topographic diffusion that degrades the surface. Default is ``"transport_length"``.
        diffusion_critical_slope_angle : float, optional
            The critical slope angle (degrees) of the transport-length diffusion model. Default is ``38.66``.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        if do_rays is not None and dorays is not None and do_rays != dorays:
            raise ValueError("Specify only one of 'do_rays' or 'dorays', not both.")
        elif dorays is not None and do_rays is None:
            from cratermaker.utils.general_utils import _warn_deprecated

            _warn_deprecated("dorays", "do_rays", external_only=True)
        rays_val = do_rays if do_rays is not None else (dorays if dorays is not None else False)
        object.__setattr__(self, "_ejecta_truncation", None)
        object.__setattr__(self, "_fe", float(basicmoon_bindings.DEFAULT_DEGRADATION_FE))
        object.__setattr__(self, "_deg_factor", float(getattr(basicmoon_bindings, "DEFAULT_DEG_FACTOR", 1.70)))
        object.__setattr__(self, "_deg_rb", float(basicmoon_bindings.DEFAULT_DEG_RB))
        object.__setattr__(self, "_deg_psi_1", float(basicmoon_bindings.DEFAULT_DEG_PSI_1))
        object.__setattr__(self, "_deg_psi_2", float(basicmoon_bindings.DEFAULT_DEG_PSI_2))
        object.__setattr__(self, "_deg_delta", float(basicmoon_bindings.DEFAULT_DEG_DELTA))
        object.__setattr__(self, "_deg_kv1", float(basicmoon_bindings.DEFAULT_DEG_KV1))
        object.__setattr__(self, "_deg_neq1", float(basicmoon_bindings.DEFAULT_DEG_NEQ1))
        object.__setattr__(self, "_deg_eta", float(basicmoon_bindings.DEFAULT_DEG_ETA))
        object.__setattr__(self, "_deg_gamma", float(basicmoon_bindings.DEFAULT_DEG_GAMMA))
        object.__setattr__(self, "_deg_beta", float(basicmoon_bindings.DEFAULT_DEG_BETA))
        object.__setattr__(self, "_deg_kd1", None)
        object.__setattr__(self, "_ejecta_soften_factor", float(basicmoon_bindings.DEFAULT_EJECTA_SOFTEN_FACTOR))
        object.__setattr__(self, "_diffusion_model", "transport_length")
        object.__setattr__(
            self, "_diffusion_critical_slope_angle", float(basicmoon_bindings.DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE)
        )
        object.__setattr__(self, "_ray_model", str(getattr(basicmoon_bindings, "DEFAULT_RAY_MODEL", "Blevins25")))
        object.__setattr__(self, "_ray_nmax", int(basicmoon_bindings.DEFAULT_RAY_NMAX))
        object.__setattr__(self, "_ray_npatt", int(basicmoon_bindings.DEFAULT_RAY_NPATT))
        object.__setattr__(self, "_ray_reduction", float(basicmoon_bindings.DEFAULT_RAY_REDUCTION))
        object.__setattr__(self, "_ray_p", float(basicmoon_bindings.DEFAULT_RAY_P))
        object.__setattr__(self, "_ray_q", int(basicmoon_bindings.DEFAULT_RAY_Q))
        object.__setattr__(self, "_ray_nmax_explicit", False)
        object.__setattr__(self, "_ray_npatt_explicit", False)
        object.__setattr__(self, "_ray_reduction_explicit", False)
        object.__setattr__(self, "_node", None)
        self.ejecta_truncation = ejecta_truncation
        self.do_rays = rays_val
        if ray_model is not None:
            self.ray_model = ray_model
        model_nmax, model_npatt, model_reduction = self._default_ray_tuple(self._ray_model)
        for name, val in (
            ("fe", fe),
            ("deg_factor", deg_factor),
            ("deg_rb", deg_rb),
            ("deg_psi_1", deg_psi_1),
            ("deg_psi_2", deg_psi_2),
            ("deg_delta", deg_delta),
            ("deg_kv1", deg_kv1),
            ("deg_neq1", deg_neq1),
            ("deg_eta", deg_eta),
            ("deg_gamma", deg_gamma),
            ("deg_beta", deg_beta),
            ("deg_kd1", deg_kd1),
            ("ejecta_soften_factor", ejecta_soften_factor),
            ("diffusion_model", diffusion_model),
            ("diffusion_critical_slope_angle", diffusion_critical_slope_angle),
            ("ray_nmax", ray_nmax),
            ("ray_npatt", ray_npatt),
            ("ray_reduction", ray_reduction),
            ("ray_p", ray_p),
            ("ray_q", ray_q),
        ):
            if val is not None:
                setattr(self, name, val)
        if ray_nmax is not None and self._ray_nmax == model_nmax:
            object.__setattr__(self, "_ray_nmax_explicit", False)
        if ray_npatt is not None and self._ray_npatt == model_npatt:
            object.__setattr__(self, "_ray_npatt_explicit", False)
        if ray_reduction is not None and self._ray_reduction == model_reduction:
            object.__setattr__(self, "_ray_reduction_explicit", False)

        super().__init__(surface=surface, rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
        return

    @parameter
    def do_rays(self) -> bool:
        """
        Whether the ray pattern should be used instead of a homogeneous ejecta blanket.

        Returns
        -------
        bool
        """
        return self._dorays

    @do_rays.setter
    def do_rays(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("dorays must be of type bool")
        self._dorays = value

    def __str__(self) -> str:
        str_repr = super().__str__()
        if self.ejecta_truncation is not None:
            str_repr += f"Ejecta Truncation: {self.ejecta_truncation:.2f} * crater.radius\n"
        else:
            str_repr += "Ejecta Truncation: Off\n"
        str_repr += f"Ejecta Rays: {self.dorays}\n"
        if self.dorays:
            str_repr += f"Ray Model: {self.ray_model}\n"
        return str_repr

    # The compiled function that forms a batch of craters of this model's crater type. Models with a different crater type
    # override this.
    _form_craters_binding = staticmethod(basicmoon_bindings.form_craters)

    # The critical angle used for slope collapse after a crater forms, in degrees. The interiors of fresh lunar craters measured
    # with the same mesh gradient (Lunar_Morphometry_Revisited, scripts/interior_slopes.py) sit at the angle of repose, about 35
    # degrees on their walls, but rarely exceed 40 degrees (0.1% of the interior of simple craters at the SLDEM spacing), so
    # collapse removes only slopes steeper than real craters have.
    _CRITICAL_SLOPE_ANGLE = float(basicmoon_bindings.DEFAULT_CRITICAL_SLOPE_ANGLE)

    def form_crater(self, crater: Crater, **kwargs: Any) -> None:
        """
        Form a crater and its ejecta blanket on the surface.

        This alters the face and node elevations and the ejecta thickness of the surface around the crater: the crater is drawn
        relative to a reference plane fitted to the pre-impact surface, the ejecta is scaled to conserve volume (if
        `conserve_volume` is set), the pre-existing surface is degraded by ejecta burial and by the crater's degradation function,
        and steep slopes are collapsed (if `do_slope_collapse` is set).

        A crater whose shape removes no net volume from the surface mesh is not formed, and is not recorded by the counting
        component. This happens to some craters that are only a few faces across, where the sampled rim uplift outweighs the
        sampled bowl, and keeps the craters and their ejecta from adding volume to the surface.

        Parameters
        ----------
        crater : Crater
            The crater object to be formed.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        This is a wrapper for a compiled Rust function that runs the whole formation sequence in a single call.
        """
        self.form_craters([crater], **kwargs)
        return

    def form_craters(self, craters: list[Crater], **kwargs: Any) -> None:
        """
        Form a batch of craters whose regions do not overlap.

        Each crater is formed as described in `form_crater`. The bookkeeping that must happen in order (drawing each crater's
        random numbers, and then recording the craters that were formed with the counting component) is done one crater at a
        time in Python, and all of the craters are formed in parallel by a single compiled call in between. Because their
        regions do not overlap, the result is the same as forming them one after another.

        Parameters
        ----------
        craters : list of Crater
            The craters to be formed. Their regions (see `overlap_function`) must not share any faces or nodes.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        This is a wrapper for a compiled Rust function that forms the craters in parallel.
        """
        formed = []
        regions = []
        ray_seeds = []
        for crater in craters:
            if not isinstance(crater, Crater):
                raise TypeError("crater must be an instance of Crater")
            if not isinstance(crater, self._CraterType):
                crater = self.Crater.maker(crater=crater, **kwargs)
            if not crater.emplaceable:
                continue

            # Ejecta thinner at the rim than the smallest length the surface represents (as from a vanishingly low rim) is not
            # part of the crater: the crater's region does not reach it (see `rmax`), and scaling it to conserve volume would
            # pile the excavated volume onto the faces just outside the rim
            if crater.frac_ejrim * crater.rim_height < self.surface.smallest_length:
                crater.frac_ejrim = 0.0

            region = crater.crater_region
            crater_area = math.pi * region.radius**2

            # Skip craters that are smaller than the face they are centered on
            if crater_area <= self.surface.face_area[crater.face_index]:
                crater.reset()
                continue

            # The crater and ejecta are computed on the same set of faces and nodes
            ejecta_region = crater.ejecta_region
            if ejecta_region is not None and ejecta_region is not region:
                if ejecta_region.n_face != region.n_face or ejecta_region.n_node != region.n_node:
                    raise ValueError("The crater and ejecta regions of a crater must contain the same faces and nodes")

            # Any crater data that is generated lazily from the random number generator must exist before the ray seed is drawn,
            # so that random numbers are drawn in the same order as when the crater shape was computed in Python
            self._prepare_crater(crater)

            formed.append(crater)
            regions.append(region)
            if not self.dorays:
                ray_seeds.append(None)
            else:
                ray_seeds.append(crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1)))

        if not formed:
            return

        self._finalize_prepared_craters(formed)

        surface = regions[0].surface
        surface._prepare_regions_batch(regions)
        if "regolith_thickness" not in surface.uxds.data_vars:
            if "ejecta_thickness" in surface.uxds.data_vars:
                surface._uxds = surface._uxds.rename({"ejecta_thickness": "regolith_thickness"})
                if surface._uxds["regolith_thickness"].attrs.get("long_name") == "ejecta thickness":
                    surface._uxds["regolith_thickness"].attrs["long_name"] = "regolith thickness"
            else:
                surface._add_new_data("regolith_thickness", long_name="regolith thickness", units="m", data=0.0, isfacedata=True)
        variables = surface.uxds.variables

        def _global_indices(indices, n_total):
            if isinstance(indices, slice):
                indices = np.arange(n_total)[indices]
            return np.ascontiguousarray(indices, dtype=np.int64)

        subsurface = getattr(surface, "_subsurface", None)
        comp_stack = (
            subsurface._composition._stack
            if subsurface is not None
            and subsurface._composition is not None
            and subsurface._composition.n_materials > 0
            else None
        )

        crater_ages = None
        crater_melt_fractions = None
        crater_distances_from_local = None
        crater_projectile_diameters = None
        crater_impact_velocities = None
        crater_names = None
        g_target = None
        if comp_stack is not None:
            crater_ages = [float(c.time) if c.time is not None else None for c in formed]
            crater_names = [str(c.name) if getattr(c, "name", None) is not None else None for c in formed]
            g_target = float(self.scaling.target.gravity)
            if comp_stack.has_glass_production:
                from cratermaker.bindings import subsurface_bindings

                default_vel = float(self.scaling.projectile.mean_velocity)
                crater_projectile_diameters = [
                    float(c.projectile_diameter)
                    if c.projectile_diameter is not None
                    else float(self.scaling.nominal_final_to_projectile(float(c.diameter)))
                    for c in formed
                ]
                crater_impact_velocities = [
                    float(c.projectile_velocity) if c.projectile_velocity is not None else default_vel
                    for c in formed
                ]
                e_melt = subsurface._composition._glass_melt_energy or 3.4e6
                crater_melt_fractions = [
                    float(subsurface_bindings.abramov_melt_fraction(di, g_target, vi, e_melt))
                    for di, vi in zip(crater_projectile_diameters, crater_impact_velocities, strict=False)
                ]
                local_loc = getattr(surface, "local_location", None)
                if local_loc is not None and formed:
                    dists = surface.compute_distances(
                        np.asarray([c.location for c in formed], dtype=np.float64),
                        local_loc,
                    )
                    crater_distances_from_local = [float(d) for d in np.atleast_1d(dists)]

        ray_rotations = [
            self._resolve_ray_rotation_rad(c, rseed, surface) for c, rseed in zip(formed, ray_seeds, strict=True)
        ]

        results = self._form_craters_binding(
            craters=formed,
            regions=regions,
            face_indices=[_global_indices(region.face_indices, surface.n_face) for region in regions],
            node_indices=[_global_indices(region.node_indices, surface.n_node) for region in regions],
            ray_seeds=ray_seeds,
            ray_rotations=ray_rotations,
            face_elevation=variables["face_elevation"].data,
            node_elevation=variables["node_elevation"].data,
            regolith_thickness=variables["regolith_thickness"].data,
            conserve_volume=kwargs.get("conserve_volume", self.conserve_volume),
            critical_slope=float(np.tan(np.deg2rad(self._CRITICAL_SLOPE_ANGLE))) if self.do_slope_collapse else None,
            regolith_sources=self.regolith_sources,
            composition=comp_stack,
            crater_ages=crater_ages,
            crater_melt_fractions=crater_melt_fractions,
            crater_distances_from_local=crater_distances_from_local,
            crater_projectile_diameters=crater_projectile_diameters,
            crater_impact_velocities=crater_impact_velocities,
            gravity=g_target,
            crater_names=crater_names,
            fe=self.fe,
            degradation_params=self._degradation_params_dict(),
            ray_params=self._ray_params_dict(),
            ejecta_soften_factor=self.ejecta_soften_factor,
            ray_model=self.ray_model,
            scaling_mu=float(self.scaling.mu) if getattr(self.scaling, "mu", None) is not None else None,
            diffusion_model=self.diffusion_model,
            diffusion_critical_slope_angle=self.diffusion_critical_slope_angle,
        )

        _retry_depth = int(kwargs.pop("_volume_retry_depth", 0))
        _max_volume_retries = 5

        had_retry = False
        batch_craters: list[BasicMoonCrater] = []
        batch_regions = []
        all_to_reset: list[BasicMoonCrater] = []

        for crater, region, (excavated_volume, conservation_factor) in zip(formed, regions, results, strict=True):
            # A crater that removes no net volume on the mesh is not formed, and is not recorded. This is expected of a crater the
            # mesh barely resolves; for a well-resolved crater, silently redraw fresh morphometry/H-field parameters before giving up.
            face_width = math.sqrt(self.surface.face_area[crater.face_index])
            if conservation_factor is None and crater.diameter >= _MIN_VOLUME_RETRY_FACES * face_width:
                if _retry_depth < _max_volume_retries:
                    if not had_retry and batch_craters and self.counting is not None:
                        self.counting.add_batch(
                            batch_craters,
                            regions=batch_regions,
                            add_to_observed=self.save_observed,
                            add_to_emplaced=self.save_emplaced,
                            **kwargs,
                        )
                        batch_craters.clear()
                        batch_regions.clear()
                    had_retry = True
                    redraw_kwargs: dict[str, Any] = {
                        "diameter": crater.diameter,
                        "location": crater.location,
                        "time": crater.time,
                        "morphology_type": crater.morphology_type,
                        "morphology": self,
                    }
                    if "monte_carlo" in kwargs:
                        redraw_kwargs["monte_carlo"] = kwargs["monte_carlo"]
                    if getattr(crater, "name", None) is not None:
                        redraw_kwargs["name"] = crater.name
                    if getattr(crater, "projectile_velocity", None) is not None:
                        redraw_kwargs["projectile_velocity"] = crater.projectile_velocity
                    if getattr(crater, "projectile_angle", None) is not None:
                        redraw_kwargs["projectile_angle"] = crater.projectile_angle
                    crater.reset()
                    redrawn = self.Crater.maker(**redraw_kwargs)
                    crater._fixed = redrawn._fixed
                    crater._var = redrawn._var
                    self.form_craters([crater], _volume_retry_depth=_retry_depth + 1, **kwargs)
                    continue
                if crater.diameter >= _SKIP_WARNING_FACES * face_width:
                    warnings.warn(
                        f"A crater {crater.diameter / 1e3:.3g} km across at {crater.location} was not formed after "
                        f"{_max_volume_retries} retries: its shape relative to its reference plane removes no net volume "
                        f"({excavated_volume:.3g} m3), so its ejecta could not balance it",
                        stacklevel=2,
                    )
            if conservation_factor is not None:
                self._scale_ejecta_rim(crater, conservation_factor)
                if self.counting is not None:
                    if had_retry:
                        self.counting.add(crater, add_to_observed=self.save_observed, add_to_emplaced=self.save_emplaced, **kwargs)
                    else:
                        batch_craters.append(crater)
                        batch_regions.append(region)
            all_to_reset.append(crater)

        if batch_craters and self.counting is not None:
            self.counting.add_batch(
                batch_craters,
                regions=batch_regions,
                add_to_observed=self.save_observed,
                add_to_emplaced=self.save_emplaced,
                **kwargs,
            )
        for crater in all_to_reset:
            crater.reset()
        return

    def _prepare_crater(self, crater: BasicMoonCrater) -> None:
        """
        Generate any crater data that is created lazily from the morphology's random number generator.

        This is called by `form_craters` before it draws any random numbers of its own. Models whose craters draw random numbers
        on first access to some of their data override this to access that data, in the order the compiled `form_craters` reads
        it. The basic model has no such data.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater about to be formed.
        """
        return

    def _finalize_prepared_craters(self, craters: list[BasicMoonCrater]) -> None:
        """Finalize any batched crater preparations (e.g., parallel texture finishing) before Rust `form_craters`."""
        return

    def crater_profile(
        self,
        crater: BasicMoonCrater,
        radial_distances: ArrayLike,
        bearings: ArrayLike | None = None,
        reference_elevations: ArrayLike | None = None,
        crater_cls: type[Crater] = BasicMoonCrater,
        profile_func: Callable = basicmoon_bindings.basicmoon_profile,
        include_crater: bool = True,
        include_ejecta: bool = False,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Compute the crater profile elevation at a given radial distance.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the crater profile.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike, optional.
            Bearings (in degrees) corresponding to the radial distances for profiles that are non-axisymmetric.
        reference_elevations : ArrayLike, optional
            Reference elevation values to be modified by the crater profile.
        crater_cls : type[Crater], optional
            The class of the crater type used. If the crater object doesn't match, then it is cast as this type. Default is BasicMoonCrater.
        profile_func: Callable, optional
            The backend function used to draw the crater profile. Default is the basicmoon_profile from the basicmoon_bindings Rust library.
        include_crater : bool, optional
            Draws the crater profile without the ejecta. Default is True.
        include_ejecta : bool, optional
            Draws the ejecta profile without the crater. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        elevation : NDArray[np.float64]
            The computed crater elevation profile at each radial point.

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        if not isinstance(crater, crater_cls):
            crater = crater_cls.maker(crater, morphology=self)
        if reference_elevations is None:
            reference_elevations = np.zeros_like(radial_distances)

        if np.isscalar(radial_distances):
            radial_distances = np.array([radial_distances], dtype=np.float64)
        elif isinstance(radial_distances, (list | tuple)):
            radial_distances = np.array(radial_distances, dtype=np.float64)

        # flatten r to 1D array
        orig_shape = radial_distances.shape
        radial_distances = np.ravel(radial_distances)
        reference_elevations = np.ravel(reference_elevations)
        if bearings is None:
            bearings = np.zeros_like(radial_distances)
        else:
            bearings = np.ravel(np.radians(bearings))

        elevation = profile_func(
            radial_distances=radial_distances,
            bearings=bearings,
            reference_elevations=reference_elevations,
            crater=crater,
            include_crater=include_crater,
            include_ejecta=include_ejecta,
        )
        elevation = np.array(elevation, dtype=np.float64)
        elevation = np.reshape(elevation, orig_shape)

        return elevation

    def ejecta_profile(
        self,
        crater: BasicMoonCrater,
        radial_distances: ArrayLike,
        bearings: ArrayLike | None = None,
        crater_cls: type[Crater] = BasicMoonCrater,
        profile_func: Callable = basicmoon_bindings.basicmoon_profile,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Compute the ejecta elevation profile at a given radial distance.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ejecta profile.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike, optional.
            Bearings (in degrees) corresponding to the radial distances for profiles that are non-axisymmetric.
        crater_cls : type[Crater], optional
            The class of the crater type used. If the crater object doesn't match, then it is cast as this type. Default is BasicMoonCrater.
        profile_func: Callable, optional
            The backend function used to draw the crater profile. Default is the basicmoon_profile from the basicmoon_bindings Rust library.
        kwargs : Any
            |kwargs|

        Returns
        -------
        elevation : NDArray[np.float64]
            The computed ejecta profile at each radial point.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        return self.crater_profile(
            crater=crater,
            radial_distances=radial_distances,
            bearings=bearings,
            crater_cls=crater_cls,
            profile_func=profile_func,
            include_crater=False,
            include_ejecta=True,
            **kwargs,
        )

    def _resolve_ray_rotation_rad(
        self,
        crater: BasicMoonCrater,
        ray_seed: int | None,
        surface: Surface | None = None,
    ) -> float:
        """Return clockwise ray rotation in radians from explicit `ray_rotation` or `ray_target`."""
        if getattr(crater, "ray_rotation", None) is not None:
            return math.radians(float(crater.ray_rotation)) % (2.0 * math.pi)
        ray_target = getattr(crater, "ray_target", None)
        if ray_target is None or ray_seed is None:
            return 0.0
        surf = surface if surface is not None else self.surface
        if surf is None or crater.location is None:
            return 0.0
        target_loc = validate_and_normalize_location(ray_target)
        target_arr = np.asarray(target_loc, dtype=np.float64)
        r_target = float(np.atleast_1d(surf.compute_distances(target_arr, crater.location))[0])
        b_target_deg = float(np.atleast_1d(surf.compute_bearings(target_arr, crater.location))[0])
        return float(
            basicmoon_bindings.resolve_ray_rotation_rad(
                r_target,
                math.radians(b_target_deg),
                float(crater.diameter),
                int(ray_seed),
                fe=self.fe,
                ray_params=self._ray_params_dict(),
                ray_model=self.ray_model,
            )
        )

    def ejecta_distribution(
        self, crater, radial_distances: ArrayLike, bearings: ArrayLike
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Compute the ejecta thickness distribution modulated by ray patterns.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ejecta distribution.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike
            Angular bearingss from the crater center (in degrees).

        Returns
        -------
        thickness : NDArray[np.float64]
            The computed ejecta thickness for each (radial_distance, bearing) pair.
        ray_intensity : NDArray[np.float64]
            The computed ray intensity for each (radial_distance, bearing) pair.

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)
        r_arr = np.asarray(radial_distances, dtype=np.float64)
        orig_shape = r_arr.shape
        thickness = self.ejecta_profile(crater, r_arr, bearings=bearings)
        r_flat = np.ravel(r_arr)
        seed = crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1))
        rot_rad = self._resolve_ray_rotation_rad(crater, seed, self.surface)
        b_flat = (np.ravel(np.radians(bearings)) - rot_rad) % (2.0 * np.pi)
        intensity = basicmoon_bindings.ray_intensity(
            radial_distances=r_flat,
            bearings=b_flat,
            crater_diameter=crater.diameter,
            seed=seed,
            fe=self.fe,
            ray_params=self._ray_params_dict(),
            ray_model=self.ray_model,
        )
        thickness = np.reshape(np.array(thickness, dtype=np.float64), r_flat.shape)
        intensity = np.array(intensity, dtype=np.float64)
        thickness *= intensity
        return np.reshape(thickness, orig_shape), np.reshape(intensity, orig_shape)

    def ray_intensity(self, crater: BasicMoonCrater, radial_distances: ArrayLike, bearings: ArrayLike) -> NDArray[np.float64]:
        """
        Compute the ray pattern intensity modulation at each (r, theta) pair.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ray intensity.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings: ArrayLike
            Angular bearings from the crater center (in degrees).

        Returns
        -------
        intensity : NDArray[np.float64]
            The computed ray intensity values.

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)
        r_arr = np.asarray(radial_distances, dtype=np.float64)
        orig_shape = r_arr.shape
        r_flat = np.ravel(r_arr)
        seed = crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1))
        rot_rad = self._resolve_ray_rotation_rad(crater, seed, self.surface)
        b_flat = (np.ravel(np.radians(bearings)) - rot_rad) % (2.0 * np.pi)
        intensity = basicmoon_bindings.ray_intensity(
            r_flat,
            b_flat,
            crater.diameter,
            seed=seed,
            fe=self.fe,
            ray_params=self._ray_params_dict(),
            ray_model=self.ray_model,
        )
        intensity = np.array(intensity, dtype=np.float64)
        return np.reshape(intensity, orig_shape)

    def ray_patterns(
        self, crater: BasicMoonCrater, radial_distances: ArrayLike, bearings: ArrayLike
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Compute both the ejecta-thickness and distal-degradation ray patterns at each ``(r, theta)`` pair.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ray patterns.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike
            Angular bearings from the crater center (in degrees).

        Returns
        -------
        ejecta_intensity : NDArray[np.float64]
            Ray-modulated ejecta thickness multiplier.
        degradation_intensity : NDArray[np.float64]
            Ray-modulated distal degradation multiplier conserving the 2D area average over ``fe * R``.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)
        r_arr = np.asarray(radial_distances, dtype=np.float64)
        orig_shape = r_arr.shape
        r_flat = np.ravel(r_arr)
        seed = crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1))
        rot_rad = self._resolve_ray_rotation_rad(crater, seed, self.surface)
        b_flat = (np.ravel(np.radians(bearings)) - rot_rad) % (2.0 * np.pi)
        ej, diff = basicmoon_bindings.ray_patterns(
            r_flat,
            b_flat,
            crater.diameter,
            seed=seed,
            fe=self.fe,
            ray_params=self._ray_params_dict(),
            ray_model=self.ray_model,
        )
        return (
            np.reshape(np.array(ej, dtype=np.float64), orig_shape),
            np.reshape(np.array(diff, dtype=np.float64), orig_shape),
        )

    def _get_subpixel_degradation_cache(
        self,
    ) -> tuple[
        NDArray[np.float64],
        NDArray[np.float64],
        NDArray[np.int64],
        NDArray[np.float64] | None,
        NDArray[np.float64],
        list[NDArray[np.int64]],
    ]:
        """
        Return the cached subpixel degradation central log-difference quadrature, precomputed separable CSFD rates, and face bins.

        Returns
        -------
        tuple
            `(eval_both, quad_w_arr, quad_bin_arr, base_rates, bin_min_areas, bin_indices)` where `eval_both` concatenates
            `[d_lo, d_hi]` (mapped to projectile diameters when `generator_type == "projectile"`), `quad_w_arr` holds the
            per-node log-difference kernel weights (`m^4`), `base_rates` holds per-bin 1-My degradation rates (`m^2 / My`) when
            `self.production` is separable (`None` otherwise), `bin_min_areas` holds the minimum face area per bin, and
            `bin_indices` holds the contiguous `int64` face index arrays per bin.
        """
        from cratermaker.components.production import Production

        face_bin_indices = self.surface.face_bin_indices
        deg_params = self._degradation_params_dict()
        fe = float(self.fe)
        prod = self.production
        prod_cls = type(prod) if prod is not None else None
        gen_type = prod.generator_type if prod is not None else "crater"
        prod_state = (
            None
            if prod is None
            else (
                id(prod),
                prod_cls,
                tuple(
                    sorted(
                        (k, v)
                        for k, v in prod.__dict__.items()
                        if isinstance(v, (int, float, str, bool)) or v is None
                    )
                ),
                getattr(getattr(prod, "target", None), "name", None),
                getattr(getattr(prod, "target", None), "radius", None),
            )
        )
        cache_key = (id(self.surface), len(face_bin_indices), tuple(deg_params.items()), gen_type, id(self.scaling), prod_state)
        cache = getattr(self, "_subpixel_cache", None)
        if cache is not None and cache[0] == cache_key:
            return cache[1:]

        dc_min = float(getattr(basicmoon_bindings, "SUBPIXEL_DC_MIN_M", 1.0e-6))
        bin_indices = [np.ascontiguousarray(idx, dtype=np.int64) for idx in face_bin_indices]
        face_area = self.surface.face_area
        bin_min_areas = np.array([float(np.min(face_area[idx])) for idx in bin_indices], dtype=np.float64)

        d_lo_parts, d_hi_parts, quad_w_parts, quad_bin_parts = [], [], [], []
        for i, dc_max in enumerate(self.surface.face_bin_max_sizes):
            d_lo, d_hi, wt_diff = basicmoon_bindings.subpixel_degradation_log_diff_quadrature(
                dc_min, float(dc_max), fe=fe, degradation_params=deg_params
            )
            d_lo_1d = np.ravel(d_lo)
            if d_lo_1d.size > 0:
                d_lo_parts.append(d_lo_1d)
                d_hi_parts.append(np.ravel(d_hi))
                quad_w_parts.append(np.ravel(wt_diff))
                quad_bin_parts.append(np.full(d_lo_1d.size, i, dtype=np.int64))

        if d_lo_parts:
            d_lo_arr = np.concatenate(d_lo_parts)
            d_hi_arr = np.concatenate(d_hi_parts)
            quad_w_arr = np.concatenate(quad_w_parts)
            quad_bin_arr = np.concatenate(quad_bin_parts)
            both_d = np.concatenate([d_lo_arr, d_hi_arr])
            if gen_type == "projectile" and self.scaling is not None:
                eval_both = np.asarray(self.scaling.nominal_final_to_projectile(both_d), dtype=np.float64).ravel()
            else:
                eval_both = both_d
        else:
            eval_both = np.empty(0, dtype=np.float64)
            quad_w_arr = np.empty(0, dtype=np.float64)
            quad_bin_arr = np.empty(0, dtype=np.int64)

        is_separable = (
            prod is not None
            and prod_cls._function is Production._function
            and prod_cls.function is Production.function
            and "_function" not in prod.__dict__
            and "function" not in prod.__dict__
        )
        base_rates: NDArray[np.float64] | None = None
        if is_separable:
            if eval_both.size > 0:
                m = quad_w_arr.size
                csfd_both = np.asarray(prod.csfd(diameter=eval_both, validate_inputs=False), dtype=np.float64).ravel()
                dn = np.maximum(csfd_both[:m] - csfd_both[m:], 0.0)
                base_rates = np.bincount(quad_bin_arr, weights=quad_w_arr * dn, minlength=len(bin_indices)).astype(
                    np.float64, copy=False
                )
            else:
                base_rates = np.zeros(len(bin_indices), dtype=np.float64)

        self._subpixel_cache = (cache_key, eval_both, quad_w_arr, quad_bin_arr, base_rates, bin_min_areas, bin_indices)
        if (
            not hasattr(self, "_Kdiff_bins")
            or getattr(self, "_kdiff_surface_id", None) != id(self.surface)
            or self._Kdiff_bins.size != len(bin_indices)
        ):
            self._Kdiff_bins = np.zeros(len(bin_indices), dtype=np.float64)
            object.__setattr__(self, "_kdiff_surface_id", id(self.surface))
        return self._subpixel_cache[1:]

    def compute_subpixel_degradation(
        self,
        time_start: float,
        time_end: float,
        **kwargs,
    ) -> None:
        """
        Performs the subpixel degradation.

        This models the combined degradation of the part of the production population that is below the resolution of the mesh on each face. It is called between batches of craters by the `emplace` method.

        Parameters
        ----------
        time_start : float
            The time of the surface at the start of the degradation.
        time_end : float
            The time of the surface at the end of the degradation.
            |kwargs|
        """
        if time_end >= time_start:
            raise ValueError("time_end must be less than time_start.")
        if self.production is None:
            raise RuntimeError("Production model must be set in the Morphology object to compute subpixel degradation.")

        eval_both, quad_w, quad_bin, base_rates, bin_min_areas, _ = self._get_subpixel_degradation_cache()
        if base_rates is not None:
            chron = float(
                self.production.chronology(
                    time_start=float(time_start), time_end=float(time_end), validate_inputs=False
                )
            )
            if chron > 0.0:
                self._Kdiff_bins += base_rates * chron
        elif eval_both.size > 0:
            m = quad_w.size
            n_both = np.asarray(
                self.production.function(
                    diameter=eval_both, time_start=time_start, time_end=time_end, validate_inputs=False
                ),
                dtype=np.float64,
            ).ravel()
            dn = np.maximum(n_both[:m] - n_both[m:], 0.0)
            self._Kdiff_bins += np.bincount(quad_bin, weights=quad_w * dn, minlength=bin_min_areas.size)

        # Hybrid Minton et al. (2019) -> Costello et al. (2018, 2020) Poisson overturning on subsurface stacks
        subsurface = getattr(self.surface, "_subsurface", None)
        if subsurface is not None and getattr(subsurface, "_composition", None) is not None:
            use_rust_deg = type(self).degradation_function is BasicMoonMorphology.degradation_function
            subsurface._composition.apply_subpixel_poisson_mixing(
                production=self.production,
                time_start=time_start,
                time_end=time_end,
                rng=self.rng,
                degradation_function=None if use_rust_deg else self.degradation_function,
                degradation_params=self._degradation_params_dict() if use_rust_deg else None,
                fe=self.fe,
                scaling=self.scaling,
            )

        # If any Kdiff value reaches a threshold where a meaningful amount of diffusion will occur on the surface, then go ahead and apply it.
        # Otherwise, degradation will continue to accumulate until the next batch of craters is processed.
        if np.any(self._Kdiff_bins > bin_min_areas):
            self.apply_subpixel_degradation()
            if self.save_observed:
                self.counting.tally(**kwargs)

        return

    def apply_subpixel_degradation(self, **kwargs) -> None:
        """
        Apply subpixel degradation to the surface using the current Kdiff values.

        This method is called after all craters have been processed and is used to
        apply the accumulated degradation effects.
        """
        if not hasattr(self, "_Kdiff_bins") or not np.any(self._Kdiff_bins > 0.0):
            return

        *_, bin_indices = self._get_subpixel_degradation_cache()
        kdiff = basicmoon_bindings.expand_bin_kdiff(self.surface.n_face, bin_indices, self._Kdiff_bins)
        self.surface.apply_diffusion(
            kdiff,
            track_regolith=self.regolith_sources["diffusion"],
            model=self.diffusion_model,
            critical_slope_angle=self.diffusion_critical_slope_angle,
        )
        self._Kdiff_bins.fill(0.0)
        return

    def _resolve_min_face_area(self) -> float | None:
        if self.surface is None:
            return None
        min_face_area = getattr(self, "_min_face_area", None)
        if min_face_area is None:
            fa = getattr(self.surface, "face_area", None)
            if fa is not None and len(fa) > 0:
                min_face_area = float(np.min(fa))
                object.__setattr__(self, "_min_face_area", min_face_area)
            else:
                pix = getattr(self.surface, "pix", None)
                if pix is not None and pix > 0:
                    min_face_area = float(pix) ** 2
        return min_face_area

    def rmax(
        self,
        crater: Crater,
        minimum_thickness: FloatLike,
        feature: str = "ejecta",
    ) -> float:
        """
        Compute the maximum extent of the crater based on the minimum thickness of a feature, or the ejecta_truncation factor, whichever is smaller.

        Parameters
        ----------
        crater : Crater
            The crater object to be used.
        minimum_thickness : FloatLike
            The minimum thickness of the feature blanket in meters.
        feature : str, optional, default = "ejecta"
            The feature to compute the maximum extent. Either "crater" or "ejecta". If "crater" is chosen, the rmax is based
            on where the raised rim is smaller than minimum thickness.

        Returns
        -------
        float
            The maximum extent of the crater or ejecta blanket in meters.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)

        if feature not in ("crater", "ejecta"):
            raise ValueError("Unknown feature type. Choose either 'crater' or 'ejecta'")

        # Get the maximum extent
        lower_limit = crater.radius * 1.0001
        upper_limit = self.ejecta_truncation * crater.radius if self.ejecta_truncation else np.pi * self.surface.target.radius
        min_face_area = self._resolve_min_face_area() if feature == "ejecta" else None

        return float(
            basicmoon_bindings.rmax(
                crater=crater,
                minimum_thickness=float(minimum_thickness),
                feature=feature,
                lower_limit=float(lower_limit),
                upper_limit=float(upper_limit),
                min_face_area=min_face_area,
                fe=float(self.fe),
                degradation_params=self._degradation_params_dict(),
            )
        )

    def _rmax_pair_batch(
        self,
        craters: list[Crater],
        minimum_thickness: FloatLike,
    ) -> tuple[list[float], list[float]]:
        if not craters:
            return [], []
        if (
            type(self).rmax is not BasicMoonMorphology.rmax
            or not hasattr(basicmoon_bindings, "rmax_batch")
            or any(not isinstance(c, self._CraterType) for c in craters)
        ):
            return super()._rmax_pair_batch(craters, minimum_thickness)
        cr_arr, er_arr = basicmoon_bindings.rmax_batch(
            craters=craters,
            minimum_thickness=float(minimum_thickness),
            max_surface_distance=float(np.pi * self.surface.target.radius),
            ejecta_truncation=float(self.ejecta_truncation) if self.ejecta_truncation else None,
            min_face_area=self._resolve_min_face_area(),
            fe=float(self.fe),
            degradation_params=self._degradation_params_dict(),
        )
        return cr_arr.tolist(), er_arr.tolist()

    def estimate_volume(self, crater: BasicMoonCrater, include_crater: bool, include_ejecta: bool, **kwargs) -> np.float64:
        """
        Estimates the volume change of a crater by integrating its axisymmetric profile.

        The integral is computed in Rust with a composite Gauss-Legendre rule whose subintervals are split at the radii where
        the profile changes character (floor blend, rim, central peak), out to the ejecta truncation (20 crater radii if not
        set).

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater (or any object with its profile parameters).
        include_crater, include_ejecta : bool
            The parts of the profile included: the crater (relative to the ejecta), the ejecta, or both.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        float
            The volume change in m³.
        """
        return np.float64(
            basicmoon_bindings.estimate_volume(crater, bool(include_crater), bool(include_ejecta), self._ejecta_truncation_radii)
        )

    @property
    def _ejecta_truncation_radii(self) -> float:
        """The distance in crater radii at which the ejecta is truncated (20 if not set)."""
        return 20.0 if self.ejecta_truncation is None else float(self.ejecta_truncation)

    def _has_crater_maker_overrides(self, kwargs: dict[str, Any]) -> bool:
        """Return `True` only when `kwargs` carries actual crater-level overrides rather than simulation/populate flags."""
        if not kwargs:
            return False
        for k, v in kwargs.items():
            if v is None:
                continue
            if k in _CRATER_MAKER_NON_NONE_OVERRIDES:
                return True
            if k == "morphology" and v is not self:
                return True
            if k == "scaling" and v is not self.scaling:
                return True
            if k == "target" and v is not self.scaling.target:
                return True
            if k == "projectile" and v is not self.scaling.projectile:
                return True
            if k == "rng" and v is not self.rng:
                return True
            if k == "monte_carlo" and bool(v) != bool(self.scaling.monte_carlo):
                return True
        return False

    def make_craters(
        self, sizes: ArrayLike, locations: ArrayLike, times: ArrayLike, kind: str = "diameter", **kwargs: Any
    ) -> list[BasicMoonCrater]:
        """
        Make new craters of this morphology, one for each size, location and time (see `Morphology.make_craters`).

        Their impacts, normalized coordinates, IDs, and morphometry are drawn in Rust, all at once, with the same draws, in
        the same order, as `Crater.maker` makes them one at a time. Craters with crater-specific keyword overrides, or of a
        crater type, scaling model or projectile model with Python behavior of its own, are made one at a time.
        """
        model = None if self._has_crater_maker_overrides(kwargs) else self._new_crater_model()
        if model is None:
            return super().make_craters(sizes, locations, times, kind=kind, **kwargs)
        sizes_arr = np.ascontiguousarray(np.asarray(sizes, dtype=np.float64).reshape(-1))
        n = sizes_arr.size
        locs_arr = np.ascontiguousarray(np.asarray(locations, dtype=np.float64).reshape(n, 2))
        times_arr = np.ascontiguousarray(np.asarray(times, dtype=np.float64).reshape(n))
        if n == 0 and kind in ("diameter", "transient_diameter", "projectile_diameter"):
            return []
        realmoon = type(self)._draws_realmoon_peaks
        conserve_vol_req = bool(kwargs.get("conserve_volume", self.conserve_volume))
        valid_d_min, valid_d_max, _, conserve_volume, peak_in_profile, ejecta_truncation = self._morphometry_settings(
            False, conserve_vol_req
        )
        new = basicmoon_bindings.sample_new_craters(
            self.rng,
            model,
            kind,
            sizes_arr,
            valid_d_min,
            valid_d_max,
            conserve_volume,
            peak_in_profile,
            ejecta_truncation,
            realmoon,
            locations=locs_arr,
            times=times_arr,
        )
        radius = new["diameter"] * 0.5
        lons_list = new["longitude"].tolist()
        lats_list = new["latitude"].tolist()
        ids_arr = np.asarray(new["id"], dtype=np.uint64)

        # The columns of the fixed fields, then those of the variable fields, of each crater
        fixed = {
            "semimajor_axis": radius,
            "semiminor_axis": radius,
            "orientation": new["projectile_direction"],
            "transient_diameter": new["transient_diameter"],
            "projectile_diameter": new["projectile_diameter"],
            "projectile_velocity": new["projectile_velocity"],
            "projectile_angle": new["projectile_angle"],
            "projectile_mass": new["projectile_mass"],
            "time": times_arr,
        }
        morphometry = new["morphometry"]
        for j, name in enumerate(_MORPHOMETRY_NAMES):
            if name != "frac_ejrim":
                fixed[name] = morphometry[:, j]
        frac_ejrim = morphometry[:, _MORPHOMETRY_NAMES.index("frac_ejrim")].tolist()
        if realmoon:
            for name in _REALMOON_PEAK_NAMES:
                fixed[name] = new[name]
        names = list(fixed)
        rows = zip(*(fixed[k].tolist() for k in names), strict=True)
        fixed_cls = type(self)._crater_fixed_cls
        variable_cls = MorphologyCraterVariable
        crater_cls = self._CraterType
        craters: list[BasicMoonCrater] = []
        for idx_c, (row, lon_i, lat_i, morphology_type, f) in enumerate(
            zip(rows, lons_list, lats_list, new["morphology_type"], frac_ejrim, strict=True)
        ):
            location = (lon_i, lat_i)
            values = dict(zip(names, row, strict=True))
            values["id"] = ids_arr[idx_c]
            radius_i = values["semimajor_axis"]
            orientation_i = values["orientation"]
            if not realmoon:
                values.update(
                    peak_center_distance=0.0,
                    peak_center_bearing=0.0,
                    peak_elongation=1.0,
                    peak_elongation_bearing=0.0,
                    peak_seed=0,
                )
            crater = object.__new__(crater_cls)
            crater._fixed = fixed_cls(location=location, morphology_type=morphology_type, **values)
            var = object.__new__(variable_cls)
            var.__dict__ = {
                "_measured_semimajor_axis": radius_i,
                "_measured_semiminor_axis": radius_i,
                "_measured_radius": None,
                "_measured_orientation": orientation_i % 360.0,
                "_measured_location": location,
                "_measured_rim_height": None,
                "_measured_floor_elevation": None,
                "_degradation_state": None,
                "_production_time": None,
                "_production_ND": None,
                "_production_sequence": None,
                "_name": None,
                "_morphology": self,
                "_ejecta_region": None,
                "_crater_region": None,
                "_face_index": None,
                "_affected_face_indices": None,
                "_affected_node_indices": None,
                "_ejecta_rmax": None,
                "_crater_rmax": None,
                "_emplaceable": None,
                "_Crater": None,
                "_frac_ejrim": f,
                "_tally_cached": False,
            }
            crater._var = var
            craters.append(crater)
        return craters

    def _new_crater_model(self) -> scaling_bindings.ImpactModel | None:
        """
        The Rust model of the impacts of `make_craters`, or None if its craters must be made one at a time.

        They are when the crater type's `maker` is not that of this morphology's crater type, or when the scaling model,
        projectile model and morphology do not draw from the same generator with the same Monte Carlo setting.
        """
        if self._CraterType.maker.__func__ is not type(self)._crater_maker or not hasattr(self.scaling, "_impact_model"):
            return None
        scaling = self.scaling
        projectile = scaling.projectile
        if scaling.rng is not self.rng or projectile.rng is not self.rng or projectile.monte_carlo != scaling.monte_carlo:
            return None
        if type(self)._draws_realmoon_peaks and self.peak_in_profile:
            # RealMoonCrater.maker solves the volume balance again with the peak in the profile
            return None
        return scaling._impact_model()

    def _morphometry_settings(self, compute_nominal: bool, conserve_volume: bool) -> tuple:
        """The settings of basicmoon_bindings.sample_basicmoon_morphometry that come from this morphology."""
        return (
            float(self.valid_diameter_range[0]),
            float(self.valid_diameter_range[1]),
            bool(compute_nominal),
            bool(conserve_volume),
            bool(type(self).peak_in_profile),
            self._ejecta_truncation_radii,
        )

    def degradation_function(
        self,
        diameter: FloatLike,
        fe: FloatLike | None = None,
    ) -> float:
        """
        Computes the degradation function, which defines the topographic degradation that each crater contributes to the surface.

        This function implements a combination of the model by Minton et al. (2019) [#minton_equilibrium_2019]_ for small craters and Riedel et al. (2020) [#riedel_degradation_2020]_ for large craters. It is currently not well-constrained, so may change in the future.

        Parameters
        ----------
        diameter : FloatLike
            The final diameter of the crater in meters.
        fe : FloatLike, optional
            The degradation function size factor (in crater radii). Defaults to ``self.fe``.

        Returns
        -------
        float
            The computed degradation function


        References
        ----------
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#riedel_degradation_2020] Riedel, C., Minton, D.A., Michael, G., Orgel, C., van der Bogert, C.H., Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_
        """
        fe_val = float(self.fe if fe is None else fe)
        deg_params = self._degradation_params_dict(fe=fe_val)
        if np.ndim(diameter) == 0:
            return basicmoon_bindings.degradation_function(float(diameter), fe=fe_val, degradation_params=deg_params)
        diameter = np.asarray(diameter, dtype=np.float64)
        degradation = basicmoon_bindings.degradation_function_array(
            np.ascontiguousarray(diameter.ravel()), fe=fe_val, degradation_params=deg_params
        )
        return degradation.reshape(diameter.shape)

    @staticmethod
    def overlap_function(crater: BasicMoonCrater) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
        """
        Get the affected node and face indices for the crater.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object to be used.

        Returns
        -------
        tuple[NDArray[np.int64], NDArray[np.int64]]
            The affected global node and face indices for the crater.
        """
        if not crater.emplaceable or crater.affected_node_indices is None or crater.affected_face_indices is None:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty
        else:
            return crater.affected_node_indices, crater.affected_face_indices

    @parameter
    def ejecta_truncation(self) -> float:
        """
        The radius at which the crater is truncated relative to the crater radius.

        Returns
        -------
        float or None
        """
        return self._ejecta_truncation

    @ejecta_truncation.setter
    def ejecta_truncation(self, value: FloatLike | None):
        if value is not None:
            if not isinstance(value, FloatLike):
                raise TypeError("truction_radius must be of type FloatLike")
            self._ejecta_truncation = float(value)
        else:
            self._ejecta_truncation = None

    def _degradation_params_dict(self, fe: float | None = None) -> dict[str, float]:
        params = {
            "fe": float(self._fe if fe is None else fe),
            "factor": float(self._deg_factor),
            "rb": float(self._deg_rb),
            "psi_1": float(self._deg_psi_1),
            "psi_2": float(self._deg_psi_2),
            "delta": float(self._deg_delta),
            "kv1": float(self._deg_kv1),
            "neq1": float(self._deg_neq1),
            "eta": float(self._deg_eta),
            "gamma": float(self._deg_gamma),
            "beta": float(self._deg_beta),
        }
        if self._deg_kd1 is not None:
            params["kd1"] = float(self._deg_kd1)
        return params

    _CANONICAL_RAY_MODELS: dict[str, str] = {
        "blevins25": "Blevins25",
        "blevins2025": "Blevins25",
        "minton19": "Minton19",
        "minton2019": "Minton19",
        "huang17": "Huang17",
        "huang2017": "Huang17",
    }

    @staticmethod
    def _default_ray_tuple(model: str) -> tuple[int, int, float]:
        if model == "Minton19":
            return (
                int(getattr(basicmoon_bindings, "DEFAULT_MINTON19_RAY_NMAX", 16)),
                int(getattr(basicmoon_bindings, "DEFAULT_MINTON19_RAY_NPATT", 1)),
                1.0,
            )
        return (
            int(basicmoon_bindings.DEFAULT_RAY_NMAX),
            int(basicmoon_bindings.DEFAULT_RAY_NPATT),
            float(basicmoon_bindings.DEFAULT_RAY_REDUCTION),
        )

    def _ray_params_dict(self) -> dict[str, float]:
        return {
            "nmax": float(self._ray_nmax),
            "npatt": float(self._ray_npatt),
            "reduction": float(self._ray_reduction),
            "p": float(self._ray_p),
            "q": float(self._ray_q),
        }

    def _invalidate_subpixel_cache(self) -> None:
        if hasattr(self, "_subpixel_cache"):
            self._subpixel_cache = None

    @parameter
    def fe(self) -> float:
        """
        Distal degradation and ray extent factor (in crater radii ``R``, Minton et al. 2019 [#minton_equilibrium_2019]_).

        Controls the outer extent of rays and distal degradation, the normalization of ``ray_patterns``,
        ``degradation_function``, subpixel degradation quadrature, and ``HiResLocalSurface`` superdomain sizing.
        """
        return self._fe

    @fe.setter
    def fe(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("fe must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 1.0):
            raise ValueError("fe must be finite and greater than 1.0")
        self._fe = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_factor(self) -> float:
        """Empirical calibration multiplier on $K_{d,1}$ accounting for diffusive rim expansion and clustered ray overkill."""
        return self._deg_factor

    @deg_factor.setter
    def deg_factor(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_factor must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_factor must be finite and positive")
        self._deg_factor = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_rb(self) -> float:
        """Breakpoint radius $r_b$ (m) between mare-scale (Minton et al., 2019 [#minton_equilibrium_2019]_) and highlands-scale (Riedel et al., 2020 [#riedel_degradation_2020]_) degradation power laws."""
        return self._deg_rb

    @deg_rb.setter
    def deg_rb(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_rb must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_rb must be finite and positive")
        self._deg_rb = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_psi_1(self) -> float:
        r"""Mare-scale (small-crater) degradation power-law slope $\psi_1$."""
        return self._deg_psi_1

    @deg_psi_1.setter
    def deg_psi_1(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_psi_1 must be a numeric value")
        val = float(value)
        if not np.isfinite(val):
            raise ValueError("deg_psi_1 must be finite")
        self._deg_psi_1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_psi_2(self) -> float:
        r"""Highlands-scale (large-crater) degradation power-law slope $\psi_2$."""
        return self._deg_psi_2

    @deg_psi_2.setter
    def deg_psi_2(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_psi_2 must be a numeric value")
        val = float(value)
        if not np.isfinite(val):
            raise ValueError("deg_psi_2 must be finite")
        self._deg_psi_2 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_delta(self) -> float:
        r"""Smoothing width $\Delta$ of the broken power-law degradation function."""
        return self._deg_delta

    @deg_delta.setter
    def deg_delta(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_delta must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_delta must be finite and positive")
        self._deg_delta = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_kv1(self) -> float:
        """Calibrated visibility threshold coefficient $K_{v,1}$ in Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 32."""
        return self._deg_kv1

    @deg_kv1.setter
    def deg_kv1(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_kv1 must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_kv1 must be finite and positive")
        self._deg_kv1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_neq1(self) -> float:
        """Mare equilibrium density normalization $N_{eq,1}$ in Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 32."""
        return self._deg_neq1

    @deg_neq1.setter
    def deg_neq1(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_neq1 must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_neq1 must be finite and positive")
        self._deg_neq1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_eta(self) -> float:
        r"""Production function slope $\eta$ in Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 32."""
        return self._deg_eta

    @deg_eta.setter
    def deg_eta(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_eta must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 2.0):
            raise ValueError("deg_eta must be finite and greater than 2.0")
        self._deg_eta = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_gamma(self) -> float:
        r"""Visibility power-law exponent $\gamma$ in Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 32."""
        return self._deg_gamma

    @deg_gamma.setter
    def deg_gamma(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_gamma must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_gamma must be finite and positive")
        self._deg_gamma = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_beta(self) -> float:
        r"""Crater-to-degradation scaling exponent $\beta$ in Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 32."""
        return self._deg_beta

    @deg_beta.setter
    def deg_beta(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_beta must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_beta must be finite and positive")
        self._deg_beta = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_kd1(self) -> float:
        r"""Small-crater degradation coefficient $K_{d,1}$ (Minton et al. 2019 [#minton_equilibrium_2019]_ Eq. 11 & Eq. 32).

        If not explicitly set (or reset to ``None``), computed dynamically from
        ``(deg_kv1, fe, deg_neq1, deg_eta, deg_gamma, deg_beta)`` via Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 32.
        When set explicitly (e.g., ``3.127e-3`` for Ray Model 2 with ``fe=10`` in Fig. 18),
        overrides Eq. 32 directly so $K_d(r) \to K_{d,1} r^{\psi_1}$ as $r \to 0$.
        """
        if self._deg_kd1 is not None:
            return self._deg_kd1
        return float(basicmoon_bindings.deg_kd1(fe=self._fe, degradation_params=self._degradation_params_dict()))

    @deg_kd1.setter
    def deg_kd1(self, value: FloatLike | None) -> None:
        if value is None:
            self._deg_kd1 = None
            self._invalidate_subpixel_cache()
            return
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_kd1 must be a numeric value or None")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_kd1 must be finite and positive")
        self._deg_kd1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def ejecta_soften_factor(self) -> float:
        r"""Scaling factor for ejecta burial degradation ($k = \text{ejecta\_soften\_factor} \cdot t^2$)."""
        return self._ejecta_soften_factor

    @ejecta_soften_factor.setter
    def ejecta_soften_factor(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("ejecta_soften_factor must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val >= 0.0):
            raise ValueError("ejecta_soften_factor must be finite and non-negative")
        self._ejecta_soften_factor = val

    @parameter
    def diffusion_model(self) -> str:
        r"""
        The model of the topographic diffusion that degrades the surface (ejecta burial and distal and subpixel degradation).

        Supported options:

        - ``"transport_length"`` (default): Transport-length hillslope diffusion (Davy and Lague, 2009 [#davy_fluvial_2009]_;
          Carretier et al., 2016 [#carretier_modelling_2016]_), as in Landlab's ``TransportLengthHillslopeDiffuser``. Of the
          material entering a face, a fraction $(S/S_c)^2$ passes through it downslope, where $S$ is the slope and $S_c$ the
          critical slope (see ``diffusion_critical_slope_angle``). On gentle slopes this is linear diffusion, and on steady
          slopes its flux approaches the nonlinear law $q = -K\nabla z / (1 - (|\nabla z|/S_c)^2)$ of Roering et al. (1999)
          [#roering_evidence_1999]_.
        - ``"linear"``: Linear diffusion, $q = -K\nabla z$.

        References
        ----------
        .. [#davy_fluvial_2009] Davy, P., Lague, D., 2009. Fluvial erosion/transport equation of landscape evolution models revisited. Journal of Geophysical Research: Earth Surface 114. `doi:10.1029/2008JF001146 <https://doi.org/10.1029/2008JF001146>`_
        .. [#carretier_modelling_2016] Carretier, S., Martinod, P., Reich, M., Godderis, Y., 2016. Modelling sediment clasts transport during landscape evolution. Earth Surface Dynamics 4, 237-251. `doi:10.5194/esurf-4-237-2016 <https://doi.org/10.5194/esurf-4-237-2016>`_
        .. [#roering_evidence_1999] Roering, J.J., Kirchner, J.W., Dietrich, W.E., 1999. Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. Water Resources Research 35, 853-870. `doi:10.1029/1998WR900090 <https://doi.org/10.1029/1998WR900090>`_
        """
        return self._diffusion_model

    @diffusion_model.setter
    def diffusion_model(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("diffusion_model must be a string")
        val = value.strip().lower()
        if val not in ("transport_length", "linear"):
            raise ValueError("diffusion_model must be 'transport_length' or 'linear'")
        self._diffusion_model = val

    @parameter
    def diffusion_critical_slope_angle(self) -> float:
        r"""
        The critical slope angle $\arctan S_c$ (degrees) of the transport-length diffusion model.

        The default, 38.66 degrees, is the value Xie (2026) [#xie_flux_2026]_ adopted for the nonlinear degradation of lunar
        craters, from the impact experiments on granular slopes of Omura et al. (2021) [#omura_centroid_2021]_.

        References
        ----------
        .. [#xie_flux_2026] Xie, M., 2026. The Flux of Large Impacts on the Moon Enhanced near the Beginning of the Copernican Period. The Planetary Science Journal 7, 49. `doi:10.3847/PSJ/ae40a9 <https://doi.org/10.3847/PSJ/ae40a9>`_
        .. [#omura_centroid_2021] Omura, T., Takizawa, S., Katsuragi, H., 2021. Centroid migration on an impacted granular slope due to asymmetric ejecta deposition and landsliding. Monthly Notices of the Royal Astronomical Society 502, 293-299. `doi:10.1093/mnras/staa3982 <https://doi.org/10.1093/mnras/staa3982>`_
        """
        return self._diffusion_critical_slope_angle

    @diffusion_critical_slope_angle.setter
    def diffusion_critical_slope_angle(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("diffusion_critical_slope_angle must be a numeric value")
        val = float(value)
        if not (0.0 < val < 90.0):
            raise ValueError("diffusion_critical_slope_angle must be between 0 and 90 degrees")
        self._diffusion_critical_slope_angle = val

    @parameter
    def ray_model(self) -> str:
        """
        Ray-system spatial modulation model used when ``do_rays=True``.

        Supported options:

        - ``"Blevins25"`` (default): Layered narrow Gaussian ray model from Blevins et al. (2025) [#blevins_apollo_2025]_.
        - ``"Minton19"``: Single-layer narrow Gaussian ray model ("Ray Model 2") from Minton et al. (2019) [#minton_equilibrium_2019]_.
        - ``"Huang17"``: Gielis (2003) [#gielis_generic_2003]_ Superformula spike and flowery ray model from Huang et al. (2017) [#huang_heterogeneous_2017]_.

        References
        ----------
        .. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.-H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#gielis_generic_2003] Gielis, J., 2003. A generic geometric transformation that unifies a wide range of natural and abstract shapes. American Journal of Botany 90, 333-338. `doi:10.3732/ajb.90.3.333 <https://doi.org/10.3732/ajb.90.3.333>`_
        .. [#huang_heterogeneous_2017] Huang, Y.-H., Minton, D.A., Hirabayashi, M., Elliott, J.R., Richardson, J.E., Fassett, C.I., Zellner, N.E.B., 2017. Heterogeneous impact transport on the Moon. Journal of Geophysical Research: Planets 122, 1158-1180. `doi:10.1002/2016JE005160 <https://doi.org/10.1002/2016JE005160>`_
        """
        return self._ray_model

    @ray_model.setter
    def ray_model(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("ray_model must be a string")
        canonical = self._CANONICAL_RAY_MODELS.get(value.strip().lower())
        if canonical is None:
            raise ValueError(
                f"Unknown ray_model '{value}'. Valid options are 'Blevins25', 'Minton19', or 'Huang17'"
            )
        self._ray_model = canonical
        def_nmax, def_npatt, def_reduction = self._default_ray_tuple(canonical)
        if not getattr(self, "_ray_nmax_explicit", False):
            self._ray_nmax = def_nmax
        if not getattr(self, "_ray_npatt_explicit", False):
            self._ray_npatt = def_npatt
        if not getattr(self, "_ray_reduction_explicit", False):
            self._ray_reduction = def_reduction

    @parameter
    def ray_nmax(self) -> int:
        """
        Ray count parameter for ``"Blevins25"`` (`5` by default; Blevins et al., 2025 [#blevins_apollo_2025]_) or ``"Minton19"`` (`16` by default; Minton et al., 2019 [#minton_equilibrium_2019]_).

        References
        ----------
        .. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        """
        return self._ray_nmax

    @ray_nmax.setter
    def ray_nmax(self, value: int) -> None:
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise TypeError("ray_nmax must be an integer")
        val = int(value)
        if val < 1:
            raise ValueError("ray_nmax must be >= 1")
        self._ray_nmax = val
        self._ray_nmax_explicit = True

    @parameter
    def ray_npatt(self) -> int:
        """Number of overlaid ray pattern layers (`8` for ``"Blevins25"``, `1` for ``"Minton19"``)."""
        return self._ray_npatt

    @ray_npatt.setter
    def ray_npatt(self, value: int) -> None:
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise TypeError("ray_npatt must be an integer")
        val = int(value)
        if val < 1:
            raise ValueError("ray_npatt must be >= 1")
        self._ray_npatt = val
        self._ray_npatt_explicit = True

    @parameter
    def ray_reduction(self) -> float:
        """Geometric weight reduction factor per overlaid ray pattern layer in ``(0, 1]``."""
        return self._ray_reduction

    @ray_reduction.setter
    def ray_reduction(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("ray_reduction must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and 0.0 < val <= 1.0):
            raise ValueError("ray_reduction must be finite and in (0, 1]")
        self._ray_reduction = val
        self._ray_reduction_explicit = True

    @parameter
    def ray_p(self) -> float:
        """Ray-length rank power exponent $p$ in the CTEM ray pattern model."""
        return self._ray_p

    @ray_p.setter
    def ray_p(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("ray_p must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("ray_p must be finite and positive")
        self._ray_p = val

    @parameter
    def ray_q(self) -> int:
        """Distal degradation radial rise exponent $q$ in Minton et al. (2019) [#minton_equilibrium_2019]_ Eq. 42."""
        return self._ray_q

    @ray_q.setter
    def ray_q(self, value: int) -> None:
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise TypeError("ray_q must be an integer")
        val = int(value)
        if val < 1:
            raise ValueError("ray_q must be >= 1")
        self._ray_q = val

    @property
    def dorays(self) -> bool:
        """Alias for :py:attr:`do_rays`."""
        return self._dorays

    @dorays.setter
    def dorays(self, value: bool) -> None:
        self.do_rays = value

    @property
    def _CraterType(self) -> type[BasicMoonCrater]:
        """
        The class definition of the associated Crater type.
        """
        return BasicMoonCrater

    @property
    def valid_diameter_range(self) -> tuple[float, float]:
        """
        Valid diameter range for the morphometric property models.

        Craters with diameters outside the range will use the morphometric property models at the nearest boundary diameter.
        """
        return (float(basicmoon_bindings.VALID_DIAMETER_MIN), float(basicmoon_bindings.VALID_DIAMETER_MAX))
