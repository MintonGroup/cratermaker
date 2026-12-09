from __future__ import annotations

import math
from abc import abstractmethod
from typing import TYPE_CHECKING, Any, Literal

import numpy as np

from cratermaker.bindings import scaling_bindings
from cratermaker.constants import FloatLike
from cratermaker.core.base import ComponentBase, import_components
from cratermaker.core.rng import Rng

if TYPE_CHECKING:
    from cratermaker.components.projectile import Projectile
    from cratermaker.components.target import Target


class Scaling(ComponentBase):
    """
    The abstract base class for all scaling models. It defines the interface for converting between projectile and crater diameters.
    """

    _registry: dict[str, Scaling] = {}

    def __init__(
        self,
        target: Target | str | None = None,
        projectile: Projectile | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        target : Target | str, default="Moon"
            The target body for the impact. Can be a Target object or a string representing the target name.
        projectile : Projectile | str, default="asteroids"
            The projectile model for the impact. Can be an Projectile object or a string representing the projectile name.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.components.projectile import Projectile
        from cratermaker.components.target import Target

        super().__init__(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
        object.__setattr__(self, "_target", None)
        object.__setattr__(self, "_projectile", None)
        # combine the kwargs with the common_args, giving common_args priority
        kwargs = {**kwargs, **vars(self.common_args)}
        if target is None and isinstance(projectile, Projectile):
            target = projectile.target
        self._target = Target.maker(target, **kwargs)
        self._projectile = Projectile.maker(projectile, target=self.target, **kwargs)

    @classmethod
    def maker(
        cls,
        scaling: str | Scaling | None = None,
        target: Target | str | None = None,
        projectile: Projectile | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ) -> Scaling:
        """
        Initialize a Scaling model with the given name or instance.

        Parameters
        ----------
        scaling : str, Scaling, or None, default=None
            The name of the scaling model to initialize. If None, the default model is used.
        target : Target | str, default="Moon"
            The target body for the impact. Can be a Target object or a string representing the target name.
        projectile : Projectile | str, default="asteroids"
            The projectile model for the impact. Can be an Projectile object or a string representing the projectile name.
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
        Scaling
            An instance of the specified scaling model.

        Raises
        ------
        KeyError
            If the specified scaling component name not found in the registry.
        TypeError
            If the specified scaling component type is not a string or a subclass of Scaling.
        """
        was_instance = isinstance(scaling, Scaling)
        if scaling is None:
            scaling = "montecarlo"
        scaling = super().maker(
            component=scaling,
            target=target,
            projectile=projectile,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )
        if was_instance:
            if target is not None:
                scaling.target = target
            if projectile is not None:
                scaling.projectile = projectile

        return scaling

    @abstractmethod
    def projectile_to_transient(self, projectile_diameter: FloatLike, **kwargs: Any) -> float: ...
    @abstractmethod
    def transient_to_projectile(self, transient_diameter: FloatLike, **kwargs: Any) -> float: ...
    @abstractmethod
    def transient_to_final(self, transient_diameter: FloatLike, **kwargs: Any) -> tuple[float, str]: ...
    @abstractmethod
    def final_to_transient(self, final_diameter: FloatLike, morphology_type: str | None = None, **kwargs: Any) -> tuple[float, str]: ...
    @abstractmethod
    def recompute(self, **kwargs: Any) -> None: ...

    def projectile_to_final(self, projectile_diameter: FloatLike, **kwargs: Any) -> tuple[float, str]:
        """
        Computes the final diameter of a crater based on the properties of the projectile and target.

        Returns
        -------
        tuple[float, str]
            The final crater diameter in meters and the morphology type of the crater.
        """
        transient_diameter = self.projectile_to_transient(projectile_diameter=projectile_diameter, **kwargs)
        return self.transient_to_final(transient_diameter=transient_diameter, **kwargs)

    def final_to_projectile(self, final_diameter: FloatLike, morphology_type: str | None = None, **kwargs: Any) -> float:
        """
        Compute the projectile diameter that could have created a given final crater.

        Parameters
        ----------
        final_diameter : float
            The final rim-to-rim diameter of the crater in meters.
        morphology_type : str, optional
            The morphology type of the crater if known.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        float
            The computed projectile diameter for the crater in meters.
        """
        transient_diameter, _ = self.final_to_transient(final_diameter=final_diameter, morphology_type=morphology_type, **kwargs)
        return self.transient_to_projectile(transient_diameter, **kwargs)

    def nominal_final_to_projectile(self, final_diameter: Any) -> float | np.ndarray:
        """
        Convert one or more final crater diameters (m) to nominal projectile diameters (m) without advancing ``self.rng``.
        """
        is_scalar = np.ndim(final_diameter) == 0
        arr = np.asarray(final_diameter, dtype=np.float64)
        flat = arr.ravel()
        d_tr = float(getattr(self, "transition_nominal", scaling_bindings.LUNAR_TRANSITION_DIAMETER))
        out = np.array(
            [
                float(self.final_to_projectile(float(d), morphology_type="simple" if float(d) < d_tr else "complex"))
                for d in flat
            ],
            dtype=np.float64,
        )
        return float(out[0]) if is_scalar else out.reshape(arr.shape)

    def diameter_limit(
        self,
        limit: Literal["smallest", "largest"],
        crater_diameter: FloatLike | None = None,
        projectile_diameter: FloatLike | None = None,
        min_crater_d: float = 0.0,
        max_crater_d: float = math.inf,
    ) -> float:
        """
        Compute the deterministic extreme crater or projectile diameter limit.

        Evaluates extreme grazing/slow vs. vertical/fast impacts without advancing ``self.rng`` or mutating
        ``self.projectile``.
        """
        if (crater_diameter is None) == (projectile_diameter is None):
            raise ValueError("Must provide exactly one of either crater_diameter or projectile_diameter")
        if limit not in ("smallest", "largest"):
            raise ValueError("limit must either be 'smallest' or 'largest'")

        orig_proj = self._projectile
        orig_mc = self.monte_carlo
        mean_v = float(orig_proj.mean_velocity)
        try:
            self.monte_carlo = False
            if crater_diameter is None:
                angle = 1.0 if limit == "smallest" else 90.0
                vel = mean_v * (0.1 if limit == "smallest" else 10.0)
                self._projectile = orig_proj.new_projectile(
                    projectile_angle=angle,
                    projectile_velocity=vel,
                    projectile_direction=0.0,
                    projectile_location=(0.0, 0.0),
                )
                self.recompute()
                fd, _ = self.projectile_to_final(float(projectile_diameter))
                return float(min(max(float(fd), float(min_crater_d)), float(max_crater_d)))

            if limit == "smallest":
                angle = 90.0
                vel = mean_v * 10.0
                cd = max(float(crater_diameter), float(min_crater_d))
            else:
                angle = 1.0
                vel = mean_v * 0.1
                cd = min(float(crater_diameter), float(max_crater_d))
            self._projectile = orig_proj.new_projectile(
                projectile_angle=angle,
                projectile_velocity=vel,
                projectile_direction=0.0,
                projectile_location=(0.0, 0.0),
            )
            self.recompute()
            return float(self.final_to_projectile(cd))
        finally:
            self._projectile = orig_proj
            self.monte_carlo = orig_mc

    def _invalidate_caches(self) -> None:
        return

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Target: {self.target.name}\n"
        str_repr += f"Projectile: <{self.projectile.component_name}>\n"
        return str_repr

    @property
    def target(self):
        """The Target object associated with this Scaling object."""
        return self._target

    @target.setter
    def target(self, value):
        from cratermaker.components.target import Target

        self._target = value if isinstance(value, Target) else Target.maker(value, **vars(self.common_args))
        if self._projectile is not None:
            self._projectile.target = self._target
        self._invalidate_caches()
        return

    @property
    def projectile(self):
        """The Projectile object associated with this Scaling object."""
        return self._projectile

    @projectile.setter
    def projectile(self, value):
        from cratermaker.components.projectile import Projectile

        if isinstance(value, Projectile) and value._target is self._target:
            self._projectile = value
        else:
            self._projectile = Projectile.maker(value, target=self.target, **vars(self.common_args))
        self._invalidate_caches()
        return

    @property
    def monte_carlo(self):
        """Whether to vary scaling properties randomly (disabled in the base class, but included for API compatibility)."""
        return False

    @monte_carlo.setter
    def monte_carlo(self, value):
        return

    @property
    def model(self):
        """The name of the scaling model."""
        return self._component_name


import_components(__name__, __path__)
