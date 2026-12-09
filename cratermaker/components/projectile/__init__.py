from __future__ import annotations

import math
from typing import TYPE_CHECKING, Any, Self
from warnings import warn

import numpy as np

from cratermaker.bindings import projectile_bindings
from cratermaker.constants import FloatLike
from cratermaker.core.base import ComponentBase, import_components
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import (
    format_large_units,
    parameter,
    validate_and_normalize_location,
)

if TYPE_CHECKING:
    from cratermaker.components.target import Target

_TARGET_OVERRIDE_KEYS = frozenset(
    {
        "target_radius",
        "target_diameter",
        "target_mass",
        "target_transition_scale_type",
        "transition_scale_type",
        "target_material",
        "target_density",
        "radius",
        "diameter",
        "mass",
        "material",
        "density",
    }
)


def _is_normalized_lonlat(value: Any) -> bool:
    return (
        isinstance(value, tuple)
        and len(value) == 2
        and type(value[0]) is float
        and type(value[1]) is float
        and -180.0 <= value[0] < 180.0
        and -89.99999 <= value[1] <= 89.99999
    )


class Projectile(ComponentBase):
    """
    An abstract base class for all projectile models. It defines the interface for generating projectile velocities, angles, and densities for a given target body.
    """

    _registry: dict[str, Projectile] = {}
    _catalogue = None

    def __init__(
        self,
        monte_carlo: bool = True,
        projectile_mean_velocity: FloatLike | None = None,
        projectile_velocity: FloatLike | None = None,
        projectile_density: FloatLike | None = None,
        projectile_angle: FloatLike | None = None,
        projectile_direction: FloatLike | None = None,
        projectile_location: tuple[float, float] | None = None,
        target: Target | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs,
    ):
        """

        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        monte_carlo : bool
            Flag that determines whether to sample impact velocities, angles, and directions from distributions. If set to True, the `projectile_mean_velocity` argument is required. If set to False, the `projectile_velocity` argument is required.
        projectile_mean_velocity : float, optional
            The mean projectile_velocity of the projectile in m/s. Required if `monte_carlo` is True, ignored if `monte_carlo` is False.
        projectile_velocity : float | None
            The impact projectile_velocity in m/s. If `monte_carlo` is True, this value is ignored. If `monte_carlo` is False, this value is required.
        projectile_density : float, optional
            The projectile_density of the projectile in kg/m³.
        projectile_angle : float, optional
            The impact projectile_angle in degrees. Default is 45.0 degrees if `monte_carlo` is False. If `monte_carlo` is True, this value is ignored.
        projectile_direction : float | None
            The impact projectile_direction in degrees. Default is 0.0 degrees (due North) if `monte_carlo` is False. If `monte_carlo` is True, this value is ignored.
        projectile_location : tuple[float, float] | None
            The projectile_location of the projectile on the target body in (lon, lat) coordinates. If None, the projectile_location will be sampled from a distribution.
        target : Target or str.
            The name of the target body for the impact. Default is "Moon"
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.components.target import Target

        super().__init__(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)

        object.__setattr__(self, "_monte_carlo", None)
        object.__setattr__(self, "_mean_velocity", None)
        object.__setattr__(self, "_velocity", None)
        object.__setattr__(self, "_density", None)
        object.__setattr__(self, "_angle", None)
        object.__setattr__(self, "_direction", None)
        object.__setattr__(self, "_location", None)
        target_obj = (
            target
            if isinstance(target, Target) and not (kwargs.keys() & _TARGET_OVERRIDE_KEYS)
            else Target.maker(target, **kwargs)
        )
        object.__setattr__(self, "_target", target_obj)

        self.monte_carlo = monte_carlo
        if projectile_mean_velocity is not None:
            self.projectile_mean_velocity = projectile_mean_velocity
        if projectile_velocity is not None:
            self.projectile_velocity = projectile_velocity
        if projectile_density is not None:
            self.projectile_density = projectile_density
        if projectile_angle is not None:
            self.projectile_angle = projectile_angle
        if projectile_direction is not None:
            self.projectile_direction = projectile_direction
        if projectile_location is not None:
            self.projectile_location = projectile_location

        if self.monte_carlo:
            if self.projectile_mean_velocity is None:
                raise ValueError("projectile_mean_velocity must be provided when monte_carlo is True")
        else:
            if self.projectile_velocity is None:
                raise ValueError("projectile_velocity must be provided when monte_carlo is False")
            if self.projectile_angle is None:
                raise ValueError("projectile_angle must be provided when monte_carlo is False")
            if self.projectile_direction is None:
                raise ValueError("projectile_direction must be provided when monte_carlo is False")
            if self.projectile_location is None:
                raise ValueError("projectile_location must be provided when monte_carlo is False")

        if self.projectile_density is None:
            raise ValueError("projectile_density must be provided")
        return

    def __str__(self) -> str:
        str_repr = super().__str__()
        if self.monte_carlo:
            str_repr += f"Sample from distributions: {self.monte_carlo}\n"
            str_repr += f"Mean Velocity: {format_large_units(self.projectile_mean_velocity, quantity='velocity')}\n"
        else:
            str_repr += f"Velocity: {format_large_units(self.projectile_velocity, quantity='velocity')}\n"
            str_repr += f"Angle: {self.projectile_angle:.1f}°\n"
            str_repr += f"Direction: {self.projectile_direction:.1f}°\n"
        str_repr += f"Density: {self.projectile_density:.1f} kg/m³\n"
        return str_repr

    def _copy(self, deep: bool = True, memo: dict[int, Any] | None = None) -> Self:
        import copy
        import inspect

        copier = copy.deepcopy if deep else copy.copy
        memo = {} if memo is None else memo

        # Get all init parameters except 'self'
        cls = self.__class__
        sig = inspect.signature(cls.__init__)
        init_keys = sig.parameters.keys() - {"self"}

        # Extract values for those keys
        init_kwargs = {}
        for k in init_keys:
            if k == "target":
                init_kwargs[k] = self.target
            elif k == "rng":
                init_kwargs[k] = self.rng
            else:
                attr = getattr(self, k, None)
                init_kwargs[k] = copier(attr, memo) if deep else copier(attr)

        return cls(**init_kwargs)

    def __copy__(self) -> Self:
        return self._copy(deep=False)

    def __deepcopy__(self, memo: dict[int, Any] | None = None) -> Self:
        return self._copy(deep=True, memo=memo)

    @classmethod
    def maker(
        cls,
        projectile: Projectile | str | None = None,
        projectile_mean_velocity: FloatLike | None = None,
        projectile_density: FloatLike | None = None,
        monte_carlo: bool = True,
        projectile_angle: FloatLike | None = None,
        projectile_velocity: FloatLike | None = None,
        projectile_direction: FloatLike | None = None,
        projectile_location: tuple[float, float] | None = None,
        target: Target | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ) -> Projectile:
        """
        Initialize a Projectile model with the given name or instance.

        Parameters
        ----------
        projectile : Projectile or str
            The projectile model to initialize. Can be a class or a string representing the model name.
        projectile_mean_velocity : float
            The mean projectile_velocity of the projectile in m/s.
        projectile_density : float
            The projectile_density of the projectile in kg/m³.
        monte_carlo : bool
            Flag that determines whether to sample impact velocities, angles, and directions from distributions. If set to False, impact velocities will be set to the mean projectile_velocity, impact angles will be set to 45 degrees, and directions will be 0.
        projectile_angle : float
            The impact projectile_angle in degrees.
        projectile_velocity : float | None
            The impact projectile_velocity in m/s. If None, the projectile_velocity will be sampled from a distribution.
        projectile_direction : float | None
            The impact projectile_direction in degrees. If None, the projectile_direction will be sampled from a distribution.
        projectile_location : tuple[float, float]
            The projectile_location of the projectile on the target body in (lon, lat) coordinates. If None, the projectile_location will be sampled from a distribution
        target : Target or str.
            The name of the target body for the impact. Default is "Moon"
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Projectile
            The initialized projectile model.

        Raises
        ------
        KeyError
            If the specified projectile model is not found in the registry.
        TypeError
            If the specified projectile component type is not a string or a subclass of Projectile.
        """
        from cratermaker.bindings import target_bindings
        from cratermaker.components.target import Target

        was_instance = isinstance(projectile, Projectile)
        if not (isinstance(target, Target) and not (kwargs.keys() & _TARGET_OVERRIDE_KEYS)):
            target = Target.maker(target, **kwargs)
        if projectile is None:
            projectile = target_bindings.default_projectile_model(target.name)
            if projectile is None:
                raise ValueError(
                    f"Target '{target.name}' is not in the built-in impactor catalogues; "
                    "please specify 'projectile' explicitly (e.g., 'asteroids', 'comets', or 'generic')."
                )

        has_overrides = (
            projectile_velocity is not None
            or projectile_angle is not None
            or projectile_direction is not None
            or projectile_location is not None
            or projectile_density is not None
        )
        if was_instance:
            if has_overrides:
                return projectile.new_projectile(
                    projectile_velocity=projectile_velocity,
                    projectile_angle=projectile_angle,
                    projectile_direction=projectile_direction,
                    projectile_location=projectile_location,
                    projectile_density=projectile_density,
                    **kwargs,
                )
            return projectile

        proj = super().maker(
            component=projectile,
            projectile_mean_velocity=projectile_mean_velocity,
            projectile_density=projectile_density,
            monte_carlo=monte_carlo,
            projectile_angle=projectile_angle,
            projectile_velocity=projectile_velocity,
            projectile_direction=projectile_direction,
            projectile_location=projectile_location,
            target=target,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )
        if type(proj).new_projectile is not Projectile.new_projectile:
            return proj.new_projectile(
                projectile_velocity=projectile_velocity,
                projectile_angle=projectile_angle,
                projectile_direction=projectile_direction,
                projectile_location=projectile_location,
                projectile_density=projectile_density,
                **kwargs,
            )
        proj._populate_kinematics(
            projectile_velocity=projectile_velocity,
            projectile_angle=projectile_angle,
            projectile_direction=projectile_direction,
            projectile_location=projectile_location,
            projectile_density=projectile_density,
        )
        return proj

    def _resolve_kinematics(
        self,
        projectile_velocity: FloatLike | None = None,
        projectile_angle: FloatLike | None = None,
        projectile_direction: FloatLike | None = None,
        projectile_location: tuple[float, float] | None = None,
        projectile_density: FloatLike | None = None,
    ) -> tuple[float, float, float, tuple[float, float], float]:
        """Resolve and validate `(velocity, angle, direction, location, density)`, drawing missing fields in 1 FFI call."""
        vel_opt: float | None = None
        if projectile_velocity is not None:
            if not isinstance(projectile_velocity, FloatLike):
                raise TypeError("projectile_velocity must be a numeric value")
            vel_opt = float(projectile_velocity)
            if vel_opt < 0.0:
                raise ValueError("projectile_velocity must be a positive number")

        ang_opt: float | None = None
        if projectile_angle is not None:
            v_ang = projectile_angle.item() if isinstance(projectile_angle, np.ndarray) else projectile_angle
            if not isinstance(v_ang, FloatLike) or isinstance(v_ang, bool):
                raise TypeError("projectile_angle must be a numeric value")
            ang_opt = float(v_ang)
            if ang_opt < 0.0 or ang_opt > 90.0:
                raise ValueError("projectile_angle must be between 0 and 90 degrees")

        dir_opt: float | None = None
        if projectile_direction is not None:
            v_dir = projectile_direction.item() if isinstance(projectile_direction, np.ndarray) else projectile_direction
            if not isinstance(v_dir, FloatLike):
                raise TypeError("projectile_direction must be a numeric value")
            dir_opt = float(v_dir)
            if dir_opt < 0.0:
                raise ValueError("projectile_direction must be a positive number")

        loc_opt: tuple[float, float] | None = None
        if projectile_location is not None:
            loc_opt = (
                projectile_location
                if _is_normalized_lonlat(projectile_location)
                else validate_and_normalize_location(projectile_location)
            )

        if projectile_density is None:
            dens = float(self._density)
        else:
            if not isinstance(projectile_density, FloatLike) or isinstance(projectile_density, bool):
                raise TypeError("projectile_density must be a numeric value")
            dens = float(projectile_density)
            if dens <= 0.0:
                raise ValueError("projectile_density must be a positive number")

        if self._monte_carlo:
            if vel_opt is None or ang_opt is None or dir_opt is None or loc_opt is None:
                vel, ang, direc, loc = projectile_bindings.sample_projectile_kinematics(
                    self.rng,
                    float(self._mean_velocity),
                    float(self._target.escape_velocity),
                    vel_opt,
                    ang_opt,
                    dir_opt,
                    loc_opt,
                )
            else:
                vel, ang, direc, loc = vel_opt, ang_opt, dir_opt, loc_opt
        else:
            vel = float(self._mean_velocity) if vel_opt is None else vel_opt
            ang = (
                (self._angle if self._angle is not None else float(projectile_bindings.DEFAULT_NOMINAL_ANGLE))
                if ang_opt is None
                else ang_opt
            )
            direc = (
                (self._direction if self._direction is not None else float(projectile_bindings.DEFAULT_NOMINAL_DIRECTION))
                if dir_opt is None
                else dir_opt
            )
            loc = (self._location if self._location is not None else (0.0, 0.0)) if loc_opt is None else loc_opt

        return vel, ang, direc, loc, dens

    def _populate_kinematics(
        self,
        projectile_velocity: FloatLike | None = None,
        projectile_angle: FloatLike | None = None,
        projectile_direction: FloatLike | None = None,
        projectile_location: tuple[float, float] | None = None,
        projectile_density: FloatLike | None = None,
    ) -> None:
        """Populate sampled or nominal kinematics in-place on a freshly constructed Projectile."""
        vel, ang, direc, loc, dens = self._resolve_kinematics(
            projectile_velocity=projectile_velocity,
            projectile_angle=projectile_angle,
            projectile_direction=projectile_direction,
            projectile_location=projectile_location,
            projectile_density=projectile_density,
        )
        self._velocity = vel
        self._angle = ang
        self._direction = direc
        self._location = loc
        self._density = dens

    def new_projectile(
        self,
        projectile_velocity: FloatLike | None = None,
        projectile_angle: FloatLike | None = None,
        projectile_direction: FloatLike | None = None,
        projectile_location: tuple[float, float] | None = None,
        projectile_density: FloatLike | None = None,
        **kwargs: Any,
    ) -> Self:
        """
        Returns a new projectile instance with updated sampled or default values, based on the original instance.

        Parameters
        ----------
        projectile_velocity : float | None
            The impact projectile_velocity in m/s. If None, the projectile_velocity will be sampled from a distribution if `monte_carlo` is True, otherwise it will be set to the value of `projectile_mean_velocity`.
        projectile_angle : float, optional
            The impact projectile_angle in degrees. Default is 45.0 degrees if `monte_carlo` is False.
        projectile_direction : float | None
            The impact projectile_direction in degrees. If None, the projectile_direction will be sampled from a distribution if `monte_carlo` is False.
        projectile_location : tuple[float, float] | None
            The projectile_location of the projectile on the target body in (lon, lat) coordinates. If None, the projectile_location will be sampled from a distribution.
        projectile_density : float | None
            The projectile_density of the projectile in kg/m³. If None, the projectile_density will be the default for this Projectile type.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Projectile
            A new Projectile instance with updated properties.
        """
        vel, ang, direc, loc, dens = self._resolve_kinematics(
            projectile_velocity=projectile_velocity,
            projectile_angle=projectile_angle,
            projectile_direction=projectile_direction,
            projectile_location=projectile_location,
            projectile_density=projectile_density,
        )

        # Combine the kwargs with the common_args (simdir, rng, etc.), giving common_args priority
        merged_kwargs = {**kwargs, **vars(self.common_args)} if kwargs else vars(self.common_args)

        return self.__class__(
            projectile_velocity=vel,
            projectile_angle=ang,
            projectile_direction=direc,
            projectile_location=loc,
            projectile_density=dens,
            projectile_mean_velocity=self.projectile_mean_velocity,
            monte_carlo=self.monte_carlo,
            target=self.target,
            **merged_kwargs,
        )

    @parameter
    def monte_carlo(self):
        """
        Flag that determines whether to sample velocities, angles, and directions from distributions. If set to False, impact velocities will be set to the mean projectile_velocity, impact angles will be set to 45 degrees, and directions will be 0.

        Returns
        -------
        bool
        """
        return self._monte_carlo

    @monte_carlo.setter
    def monte_carlo(self, value):
        if not isinstance(value, bool):
            raise TypeError("monte_carlo must be a boolean value")
        self._monte_carlo = value
        return

    @parameter
    def projectile_mean_velocity(self):
        """
        The mean projectile_velocity of the projectile in m/s.

        Returns
        -------
        float
        """
        return self._mean_velocity

    @projectile_mean_velocity.setter
    def projectile_mean_velocity(self, value):
        if isinstance(value, np.ndarray):
            value = value.item()
        if isinstance(value, FloatLike):
            if value < 0:
                raise ValueError("projectile_mean_velocity must be a positive number")
            self._mean_velocity = float(value)
        else:
            raise TypeError("projectile_mean_velocity must be a numeric value")
        return

    @property
    def mean_velocity(self):
        """
        The mean projectile_velocity of the projectile in m/s.

        Returns
        -------
        float
        """
        return self._mean_velocity

    @mean_velocity.setter
    def mean_velocity(self, value):
        self.projectile_mean_velocity = value

    @property
    def projectile_angle(self):
        """The impact projectile_angle relative to horizontal in degrees."""
        return self._angle

    @projectile_angle.setter
    def projectile_angle(self, value):
        if isinstance(value, np.ndarray):
            value = value.item()
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("projectile_angle must be a numeric value")
        if value < 0 or value > 90:
            raise ValueError("projectile_angle must be between 0 and 90 degrees")
        self._angle = float(value)

    @property
    def angle(self):
        """The impact projectile_angle relative to horizontal in degrees."""
        return self._angle

    @angle.setter
    def angle(self, value):
        self.projectile_angle = value

    @property
    def projectile_direction(self):
        """The impact projectile_direction measured clockwise from North in degrees."""
        return self._direction

    @projectile_direction.setter
    def projectile_direction(self, value):
        if isinstance(value, np.ndarray):
            value = value.item()
        if not isinstance(value, FloatLike):
            raise TypeError("projectile_direction must be a numeric value")
        if value < 0:
            raise ValueError("projectile_direction must be a positive number")
        self._direction = float(value)

    @property
    def direction(self):
        """The impact projectile_direction measured clockwise from North in degrees."""
        return self._direction

    @direction.setter
    def direction(self, value):
        self.projectile_direction = value

    @property
    def projectile_location(self) -> tuple[float, float]:
        """The projectile_location of the projectile (longitude, latitude) in degrees on the target body."""
        return self._location

    @projectile_location.setter
    def projectile_location(self, value: tuple[float, float]):
        self._location = value if _is_normalized_lonlat(value) else validate_and_normalize_location(value)

    @property
    def location(self) -> tuple[float, float]:
        """The projectile_location of the projectile (longitude, latitude) in degrees on the target body."""
        return self._location

    @location.setter
    def location(self, value):
        self.projectile_location = value

    @property
    def projectile_velocity(self):
        """The impact projectile_velocity in m/s."""
        return self._velocity

    @projectile_velocity.setter
    def projectile_velocity(self, value):
        if value is not None:
            if not isinstance(value, FloatLike):
                raise TypeError("projectile_velocity must be a numeric value")
            if value < 0:
                raise ValueError("projectile_velocity must be a positive number")
            self._velocity = float(value)
        else:
            self._velocity = None
        return

    @property
    def velocity(self):
        """The impact projectile_velocity in m/s."""
        return self._velocity

    @velocity.setter
    def velocity(self, value):
        self.projectile_velocity = value

    @parameter
    def projectile_density(self):
        """The bulk projectile_density of the projectile in kg/m³."""
        return self._density

    @projectile_density.setter
    def projectile_density(self, value):
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("projectile_density must be a numeric value")
        if value <= 0:
            raise ValueError("projectile_density must be a positive number")
        self._density = float(value)

    @property
    def density(self):
        """The bulk projectile_density of the projectile in kg/m³."""
        return self._density

    @density.setter
    def density(self, value):
        self.projectile_density = value

    @property
    def vertical_velocity(self):
        """The vertical component of the impact projectile_velocity in m/s."""
        return self.projectile_velocity * math.sin(math.radians(self.projectile_angle))

    @property
    def projectile_vertical_velocity(self):
        """The vertical component of the impact projectile_velocity in m/s."""
        return self.vertical_velocity

    @property
    def population(self):
        """The name of the population of the projectile model."""
        return self._component_name

    @property
    def target(self):
        """The Target object associated with theprojectile model."""
        return self._target

    @target.setter
    def target(self, value):
        from cratermaker.components.target import Target

        self._target = Target.maker(value, **vars(self.common_args))

    @property
    def catalogue(self) -> str:
        """A string representation of the projectile catalogue for the target body."""
        from cratermaker.utils.general_utils import format_large_units

        if self.__class__._catalogue is None:
            return "This Projectile component does not have a catalogue."
        lines = []
        header1 = "Target"
        lines.append(f"\n{header1:<11}| Mean Velocity")
        lines.append(26 * "-")
        for name, projectile_velocity in self.__class__._catalogue.items():
            formatted_velocity = format_large_units(projectile_velocity, quantity="velocity")
            lines.append(f"{name:<11}|     {formatted_velocity}")
        return "\n".join(lines)


class CataloguedProjectile(Projectile):
    """Shared base class for target-catalogued projectile populations (e.g. asteroids and comets)."""

    _default_density: float = float(projectile_bindings.DEFAULT_GENERIC_DENSITY)
    _fallback_target_key: str = "Moon"

    def __init__(
        self,
        monte_carlo: bool = True,
        projectile_mean_velocity: FloatLike | None = None,
        projectile_velocity: FloatLike | None = None,
        projectile_density: FloatLike | None = None,
        projectile_angle: FloatLike | None = None,
        projectile_direction: FloatLike | None = None,
        projectile_location: tuple[FloatLike, FloatLike] | None = None,
        target: Target | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        from cratermaker.components.target import Target

        projectile_density = self._default_density if projectile_density is None else projectile_density
        target_obj = target if isinstance(target, Target) else Target.maker(target, **kwargs)
        object.__setattr__(self, "_target", target_obj)
        if projectile_mean_velocity is None:
            projectile_mean_velocity = self._lookup_mean_velocity()
        if not monte_carlo:
            projectile_velocity = projectile_mean_velocity if projectile_velocity is None else projectile_velocity
            projectile_angle = (
                float(projectile_bindings.DEFAULT_NOMINAL_ANGLE) if projectile_angle is None else projectile_angle
            )
            projectile_direction = (
                float(projectile_bindings.DEFAULT_NOMINAL_DIRECTION) if projectile_direction is None else projectile_direction
            )
            projectile_location = (0.0, 0.0) if projectile_location is None else projectile_location
        super().__init__(
            monte_carlo=monte_carlo,
            projectile_mean_velocity=projectile_mean_velocity,
            projectile_velocity=projectile_velocity,
            projectile_angle=projectile_angle,
            projectile_direction=projectile_direction,
            projectile_location=projectile_location,
            projectile_density=projectile_density,
            target=target_obj,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )

    def __str__(self) -> str:
        return super().__str__() + f"Target: {self.target.name}\n"

    def _lookup_mean_velocity(self) -> float:
        """Look up the default mean impact velocity (m/s) for ``self.target`` in ``_catalogue``."""
        cat = self.__class__._catalogue
        if self.target.name in cat:
            return float(cat[self.target.name])
        warn(
            f"Target {self.target.name} not found in known targets. "
            f"Known targets include {list(cat.keys())}. Defaulting to {self._fallback_target_key}.",
            stacklevel=3,
        )
        return float(cat[self._fallback_target_key])


import_components(__name__, __path__)
