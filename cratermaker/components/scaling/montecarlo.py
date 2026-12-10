import functools
import math
from typing import Any, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import projectile_bindings, scaling_bindings
from cratermaker.components.projectile import Projectile
from cratermaker.components.scaling import Scaling
from cratermaker.components.target import Target
from cratermaker.constants import FloatLike
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import (
    _set_properties,
    format_large_units,
    parameter,
)


@functools.cache
def _cls_supports_rust_impact_model(cls: type) -> bool:
    for name in (
        "recompute",
        "_get_morphology_type",
        "final_to_transient",
        "transient_to_final",
        "projectile_to_transient",
        "transient_to_projectile",
    ):
        if getattr(cls, name) is not getattr(MonteCarloScaling, name):
            return False
    return True


@Scaling.register("montecarlo")
class MonteCarloScaling(Scaling):
    """
    An operations class for computing the scaling relationships between projectiles and craters.

    This class encapsulates the logic for converting between projectile properties and crater properties, as well as determining crater morphology based on size and target properties. This implements the scaling laws similar to those in Richardson (2009) [#richardson_cratering_2009]_ that were implemented in CTEM. However, unlike in CTEM, we apply monte carlo methods to the scaling laws to account for the uncertainty in the scaling laws. We have also included updated simple-to-complex transition diameter values from Schenk et al. (2021) [#schenk_compositional_2021]_.

    Parameters
    ----------
    target : Target | str, default="Moon"
        The target body for the impact. Can be a Target object or a string representing the target name.
    projectile : Projectile | str, default="asteroids"
        The projectile model for the impact. Can be an Projectile object or a string representing the projectile name.
    material : str or None
        Name of the target material composition of the target body to look up from the built-in catalogue. Options include "water", "sand", "dry soil", "wet soil", "soft rock", "hard rock", and "ice".
    K1 : FloatLike, optional
        Variable used in crater scaling (see Richardson, 2009 [#richardson_cratering_2009]_)
    mu : FloatLike, optional
        Variable used in crater scaling (see Richardson, 2009 [#richardson_cratering_2009]_)
    Ybar : FloatLike, optional
        The strength of the target material, (Pa)
    density : FloatLike, optional
        Volumentric density of target material, (kg/m³)
    monte_carlo : bool, default=True
        If True, the scaling laws will be applied using monte carlo methods to account for the uncertainty in the scaling laws. If False, the scaling laws will be applied deterministically.
    rng : cratermaker.Rng | None
        |rng|
    rng_seed : int, optional
        |rng_seed|
    rng_state : dict, optional
        |rng_state|
    **kwargs : Any
        |kwargs|

    Notes
    -----
    - The `target` parameter is required and must be an instance of the `Target` class.
    - The `material` parameter is optional. If not provided, it will be retrieved from `target`. Setting it explicitly will override the value in `target`.
    - The `K1`, `mu`, `Ybar`, and `density` parameters are optional. If not provided, they will be retrieved from the material catalogue based on the `material`. Setting them explicitly will override the values in the catalogue.
    - The built-in material property values are from Holsapple (1993) [#holsapple_scaling_1993]_ and Kraus et al. (2011) [#kraus_impacts_2011]_.
    - Complex crater scaling parameters are a synthesis of Pike (1980) [#pike_control_1980]_, Croft (1985) [#croft_scaling_1985]_, and Schenk et al. (2004) [#schenk_ages_2004]_, with updated simple-to-complex transition diameter values from Schenk et al. (2021) [#schenk_compositional_2021]_.

    References
    ----------
    .. [#richardson_cratering_2009] Richardson, J.E., 2009. Cratering saturation and equilibrium: A new model looks at an old problem. Icarus 204, 697-715. `doi:10.1016/j.icarus.2009.07.029 <https://doi.org/10.1016/j.icarus.2009.07.029>`_
    .. [#holsapple_scaling_1993] Holsapple, K.A., 1993. The Scaling of Impact Processes in Planetary Sciences. Annual Review of Earth and Planetary Sciences 21, 333-373. `doi:10.1146/annurev.ea.21.050193.002001 <https://doi.org/10.1146/annurev.ea.21.050193.002001>`_
    .. [#kraus_impacts_2011] Kraus, R.G., Senft, L.E., Stewart, S.T., 2011. Impacts onto H2O ice: Scaling laws for melting, vaporization, excavation, and final crater size. Icarus 214, 724-738. `doi:10.1016/j.icarus.2011.05.016 <https://doi.org/10.1016/j.icarus.2011.05.016>`_
    .. [#pike_control_1980] Pike, R.J., 1980. Control of crater morphology by gravity and target type - Mars, earth, moon, in: Proceedings of the 11th Lunar and Planetary Science Conference. pp. 2159-2189. `ADS <https://ui.adsabs.harvard.edu/abs/1980LPSC...11.2159P/abstract>`__
    .. [#croft_scaling_1985] Croft, S.K., 1985. The scaling of complex craters. Journal of Geophysical Research: Solid Earth 90, C828-C842. `doi:10.1029/JB090iS02p0C828 <https://doi.org/10.1029/JB090iS02p0C828>`_
    .. [#schenk_ages_2004] Schenk, P.M., Chapman, C.R., Zahnle, K., Moore, J.M., 2004. Ages and interiors: the cratering record of the Galilean satellites, in: Jupiter: The Planet, Satellites and Magnetosphere. Cambridge University Press, Cambridge, UK, pp. 427-456. `ADS <https://ui.adsabs.harvard.edu/abs/2004jpsm.book..427S/abstract>`__
    .. [#schenk_compositional_2021] Schenk, P., Castillo-Rogez, J., Otto, K.A., Marchi, S., O'Brien, D., Bland, M., Hughson, K., Schmidt, B., Scully, J., Buczkowski, D., Krohn, K., Hoogenboom, T., Kramer, G., Bray, V., Neesemann, A., Hiesinger, H., Platz, T., De Sanctis, M.C., Schroeder, S., Le Corre, L., McFadden, L., Sykes, M., Raymond, C., Russell, C.T., 2021. Compositional control on impact crater formation on mid-sized planetary bodies: Dawn at Ceres and Vesta, Cassini at Saturn. Icarus 359, 114343. `doi:10.1016/j.icarus.2021.114343 <https://doi.org/10.1016/j.icarus.2021.114343>`_

    """

    def __init__(
        self,
        target: Target | str | None = None,
        projectile: Projectile | str | None = None,
        material: str | None = None,
        K1: FloatLike | None = None,
        mu: FloatLike | None = None,
        Ybar: FloatLike | None = None,
        density: FloatLike | None = None,
        monte_carlo: bool = True,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs,
    ):
        super().__init__(
            target=target,
            projectile=projectile,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )

        object.__setattr__(self, "_K1", None)
        object.__setattr__(self, "_mu", None)
        object.__setattr__(self, "_Ybar", None)
        object.__setattr__(self, "_transition_diameter", None)
        object.__setattr__(self, "_transition_nominal", None)
        object.__setattr__(self, "_complex_enlargement_factor", None)
        object.__setattr__(self, "_simple_enlargement_factor", None)
        object.__setattr__(self, "_final_exp", None)
        object.__setattr__(self, "_material_catalogue", None)
        object.__setattr__(self, "_monte_carlo", monte_carlo)
        object.__setattr__(self, "_multiring_transition", None)
        object.__setattr__(self, "_final_scaling", None)
        object.__setattr__(self, "_final_scaling_key", None)
        object.__setattr__(self, "_cached_impact_model", None)
        object.__setattr__(self, "_cached_impact_model_key", None)

        if material is None:
            self.material = self.target.material
        else:
            self.material = material

        _set_properties(
            self,
            material=self.material,
            K1=K1,
            mu=mu,
            Ybar=Ybar,
            catalogue=self.material_catalogue,
            **kwargs,
        )
        if density is not None:
            self.target.density = density
        elif self.target.density is None:
            self.target.density = self.material_catalogue[self.material]["density"]
        if self.projectile.density is None:
            self.projectile.density = self.target.density

        arg_check = sum(x is None for x in [self.target.density, self.K1, self.mu, self.Ybar])
        if arg_check > 0:
            raise ValueError("Scaling model is missing required parameters. Please check the material name and target properties.")
        # Initialize transition factors
        self.recompute()
        return

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Material: {self.material}\n"
        str_repr += f"K1: {self.K1:.3f}\n"
        str_repr += f"mu: {self.mu:.3f}\n"
        str_repr += f"Ybar: {format_large_units(self.Ybar, quantity='pressure')}\n"
        str_repr += f"Target density: {self.target.density:.0f} kg/m³\n"
        str_repr += f"Projectile density: {self.projectile.density:.0f} kg/m³\n"
        str_repr += (
            f"Nominal simple-complex transition diameter: {format_large_units(self.transition_nominal, quantity='length')}\n"
        )
        str_repr += f"Monte Carlo Scaling: {self._monte_carlo}\n"
        return str_repr

    def _get_morphology_type(self, diameter: FloatLike | None = None, **kwargs: Any) -> str:
        """
        Computes and the morphology type of a crater and returns a string corresponding to its type.

        The types follow the staggered transitions of Pike (1980) and Schenk et al. (2021): simple craters give way to
        transitional (immature complex) craters at the nominal transition diameter, and those to (mature, central peak) complex
        craters at 1.8 times it. With Monte Carlo scaling each transition is a logistic step in ln D, with the widths fitted to
        the morphology types of the curated fresh lunar craters (Lunar_Morphometry_Revisited, scripts/transition_statistics.py:
        50% not simple at 14.4 km, 50% complex at 25.8 km), and the type is drawn; otherwise the steps are sharp. Craters wider
        than the multiring transition (500 km on the Moon) are multiring basins.

        Parameters
        ----------
        diameter : float
            The diameter of the crater to compute.

        Returns
        -------
        str
            The type of crater "simple", "transitional", "complex" or "multiring"
        """
        if not isinstance(diameter, FloatLike) or diameter <= 0 or not np.isfinite(diameter):
            raise ValueError("diameter must be a positive finite number")
        return self._final_scaling.morphology_type(self.rng, float(diameter), self.monte_carlo)

    def final_to_transient(
        self,
        final_diameter: FloatLike | None = None,
        morphology_type: str | None = None,
        **kwargs,
    ) -> tuple[float, str]:
        """
        Computes the transient diameter of a crater based on its final diameter and morphology type.

        This method first ensures that the morphology type of the crater is computed. It then calculates
        the transient crater diameter based on the final diameter using scaling factors for simple or complex
        crater morphologies.

        Parameters
        ----------
        final_diameter : float-like
            The final crater diameter in meters for which to compute the transient diameter.
        morphology_type : str, optional
            The morphology type of the crater ("simple", "complex", "transitional")

        Returns
        -------
        float
            The crater transient diameter in meters
        str
            The morphology type of the crater
        """
        if not isinstance(final_diameter, FloatLike) or final_diameter <= 0 or not np.isfinite(final_diameter):
            raise ValueError("final_diameter must be a positive finite number")
        if not morphology_type:
            morphology_type = self._get_morphology_type(final_diameter)
        transient_diameter = scaling_bindings.FinalScaling.final_to_transient(self._factors, float(final_diameter), morphology_type)
        return transient_diameter, morphology_type

    def transient_to_final(self, transient_diameter: FloatLike, **kwargs: Any) -> tuple[float, str]:
        """
        Computes the final diameter of a crater based on its transient diameter and morphology type.

        This method first ensures that the morphology type of the crater is computed. It then calculates
        the final crater diameter based on the transient diameter using scaling factors for simple or complex
        crater morphologies. This is a bit more complicated than the final->transient calculation  because In
        the transition region, a particular transient crater diameter could be associate with simple, complex,
        or transitional crater morphologies. Therefore we need to monte carlo our way into a solution to avoid
        biasing in favor of one or another in the transient->final computation. The simple and complex candidates each get a
        morphology type; if they agree, that type and its diameter are the crater's. If one is simple, the simple candidate is
        chosen with a probability that grows as the complex candidate nears the transition diameter (1/2 of the way without
        Monte Carlo scaling). Otherwise the crater takes the complex diameter and either candidate's type at random (the type of
        the complex candidate without Monte Carlo scaling).

        Parameters
        ----------
        transient_diameter : FloatLike
            The transient diameter in meters of the crater to convert to final.

        Returns
        -------
        float
            The final crater diameter
        str
            The morphology type of the crater
        """
        # validate that transient_diameter is number and that it is positive and finite
        if not isinstance(transient_diameter, FloatLike) or transient_diameter <= 0 or not np.isfinite(transient_diameter):
            raise ValueError("transient_diameter must be a positive finite number")

        return self._final_scaling.transient_to_final(self.rng, self._factors, float(transient_diameter), self.monte_carlo)

    def projectile_to_transient(self, projectile_diameter: FloatLike, **kwargs: Any) -> float:
        """
        Calculate the transient diameter of a crater based on the properties of the projectile and target.

        Returns
        -------
        float
            The calculated transient diameter of the crater resulting from the impact.
        """
        if not isinstance(projectile_diameter, FloatLike) or projectile_diameter <= 0 or not np.isfinite(projectile_diameter):
            raise ValueError("projectile_diameter must be a positive finite number")

        return scaling_bindings.projectile_to_transient(
            projectile_diameter=float(projectile_diameter), **self._transient_scaling_args()
        )

    def transient_to_projectile(self, transient_diameter: FloatLike, **kwargs: Any) -> float:
        """
        Compute of the projectile that could have created a given transient crater.

        Parameters
        ----------
        transient_diameter : float
            The diameter of the crater in meters.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        float
            The computed projectile diameter for the crater.
        """
        if not isinstance(transient_diameter, FloatLike) or transient_diameter <= 0 or not np.isfinite(transient_diameter):
            raise ValueError("transient_diameter must be a positive finite number")

        return scaling_bindings.transient_to_projectile(
            transient_diameter=float(transient_diameter), **self._transient_scaling_args()
        )

    def nominal_final_to_projectile(self, final_diameter: ArrayLike | FloatLike) -> float | NDArray[np.float64]:
        """
        Convert one or more final crater diameters (m) to nominal projectile diameters (m) without advancing ``self.rng``.
        """
        v_vert = (
            float(self.projectile.mean_velocity)
            * math.sin(math.radians(float(projectile_bindings.DEFAULT_NOMINAL_ANGLE)))
            if self.projectile.monte_carlo
            else float(self.projectile.vertical_velocity)
        )
        is_scalar = np.ndim(final_diameter) == 0
        arr = np.asarray(final_diameter, dtype=np.float64)
        flat = np.ascontiguousarray(arr.ravel(), dtype=np.float64)
        out = self._final_scaling.nominal_final_to_projectile(
            flat,
            float(self.K1),
            float(self.mu),
            float(self.Ybar),
            float(self.target.density),
            float(self.projectile.density),
            float(self.target.gravity),
            v_vert,
        )
        if is_scalar:
            return float(out[0])
        return out.reshape(arr.shape)

    def diameter_limit(
        self,
        limit: Literal["smallest", "largest"],
        crater_diameter: FloatLike | None = None,
        projectile_diameter: FloatLike | None = None,
        min_crater_d: float = 0.0,
        max_crater_d: float = math.inf,
    ) -> float:
        """
        Compute the deterministic extreme crater or projectile diameter limit in Rust.

        Does not advance ``self.rng`` or mutate ``self.projectile``.
        """
        if (crater_diameter is None) == (projectile_diameter is None):
            raise ValueError("Must provide exactly one of either crater_diameter or projectile_diameter")
        if limit not in ("smallest", "largest"):
            raise ValueError("limit must either be 'smallest' or 'largest'")
        model = self._impact_model()
        if model is not None:
            return float(
                model.diameter_limit(
                    limit == "smallest",
                    None if crater_diameter is None else float(crater_diameter),
                    None if projectile_diameter is None else float(projectile_diameter),
                    float(min_crater_d),
                    float(max_crater_d),
                )
            )
        return super().diameter_limit(
            limit=limit,
            crater_diameter=crater_diameter,
            projectile_diameter=projectile_diameter,
            min_crater_d=min_crater_d,
            max_crater_d=max_crater_d,
        )

    def _transient_scaling_args(self) -> dict[str, float]:
        """The target, projectile, and material properties used by the compiled transient crater scaling functions."""
        return {
            "k1": float(self.K1),
            "mu": float(self.mu),
            "ybar": float(self.Ybar),
            "target_density": float(self.target.density),
            "projectile_density": float(self.projectile.density),
            "gravity": float(self.target.gravity),
            "vertical_velocity": float(self.projectile.vertical_velocity),
        }

    @property
    def material_catalogue(self):
        """
        The material catalogue used to look up material properties. Material property values are from Holsapple (1993) [#holsapple_scaling_1993]_ and Kraus et al. (2011) [#kraus_impacts_2011]_.

        Returns
        -------
        dict
            The material catalogue.

        References
        ----------
        .. [#holsapple_scaling_1993] Holsapple, K.A., 1993. The Scaling of Impact Processes in Planetary Sciences. Annual Review of Earth and Planetary Sciences 21, 333-373. `doi:10.1146/annurev.ea.21.050193.002001 <https://doi.org/10.1146/annurev.ea.21.050193.002001>`_
        .. [#kraus_impacts_2011] Kraus, R.G., Senft, L.E., Stewart, S.T., 2011. Impacts onto H2O ice: Scaling laws for melting, vaporization, excavation, and final crater size. Icarus 214, 724-738. `doi:10.1016/j.icarus.2011.05.016 <https://doi.org/10.1016/j.icarus.2011.05.016>`_
        """
        if self._material_catalogue is None:
            self._material_catalogue = scaling_bindings.material_catalogue()
        return self._material_catalogue

    def _invalidate_caches(self) -> None:
        object.__setattr__(self, "_final_scaling", None)
        object.__setattr__(self, "_final_scaling_key", None)
        object.__setattr__(self, "_cached_impact_model", None)
        object.__setattr__(self, "_cached_impact_model_key", None)

    def _ensure_final_scaling(self) -> scaling_bindings.FinalScaling:
        key = (
            type(self),
            float(self.target.gravity),
            str(self.target.transition_scale_type),
            self._multiring_transition,
        )
        fs = getattr(self, "_final_scaling", None)
        if fs is None or getattr(self, "_final_scaling_key", None) != key:
            fs = self._final_scaling_model()
            object.__setattr__(self, "_final_scaling", fs)
            object.__setattr__(self, "_final_scaling_key", key)
            self._transition_nominal = fs.nominal()[0]
        return fs

    def recompute(self):
        """
        Draws the scaling factors of a new crater (or sets them to their nominal values without Monte Carlo scaling).
        """
        fs = self._ensure_final_scaling()
        factors = fs.draw(self.rng) if self.monte_carlo else fs.nominal()
        (
            self._transition_diameter,
            self._simple_enlargement_factor,
            self._complex_enlargement_factor,
            self._final_exp,
        ) = factors
        return

    def _final_scaling_model(self) -> scaling_bindings.FinalScaling:
        """
        The relationship between transient and final craters and its scatter.

        The ratio of the transient to the simple crater diameter is 0.84 +/- 0.04 (Melosh 1989, pg. 129 just following eq.
        8.2.1; the depth of craters in Pike (1980) fig. 9 varies by about as much on either side of the transition). The
        enlargement of complex craters relative to the equivalent simple crater, D / D_simple = 1.10 (D / D_transition)^0.19,
        has the form of Holsapple (1993) eq. 28; the values are measured on the curated fresh lunar craters by the
        constant-volume argument of Holsapple (1993): the diameter of the simple crater with the same cavity volume
        (Lunar_Morphometry_Revisited, volume budget). The exponent is within the 0.15 +/- 0.04 of Croft (1985) (Holsapple's
        0.079 underpredicts the enlargement of large craters, 1.6 at 8 transition diameters, by about 25%); a little noise is
        added to it because nature is messy.

        The transition diameter follows fits to Fig. 7 of Schenk et al. (2021) as a function of gravity: for silicate bodies the
        slope fits the silicate bodies of the figure and the intercept puts the transition on the Moon at 14.4 km, where the
        curated fresh lunar craters stop being mostly simple (consistent with the 15 km depth/diameter transition of Pike (1980)
        and Croft (1985)). Each crater draws its own transition diameter from a lognormal distribution about it.
        """
        return scaling_bindings.FinalScaling.montecarlo(
            float(self.target.gravity),
            str(self.target.transition_scale_type),
            None if self._multiring_transition is None else float(self._multiring_transition),
        )

    @property
    def _factors(self) -> tuple[float, float, float, float]:
        """The scaling factors of the current crater, as the Rust functions take them."""
        return (self._transition_diameter, self._simple_enlargement_factor, self._complex_enlargement_factor, self._final_exp)

    def _impact_model(self) -> scaling_bindings.ImpactModel | None:
        """
        The Rust model that draws the impacts of a crater population from this scaling model and its projectile model.

        Returns None if either has Python behavior the Rust model does not have: a subclass that overrides how impacts are drawn
        or converted.
        """
        if not _cls_supports_rust_impact_model(type(self)):
            return None
        projectile = self.projectile
        if type(projectile).new_projectile is not Projectile.new_projectile:
            return None
        key = (
            type(self),
            self._K1,
            self._mu,
            self._Ybar,
            self.target._density,
            self.target.gravity,
            self.target.escape_velocity,
            self.target._transition_scale_type,
            self._multiring_transition,
            projectile._density,
            projectile._mean_velocity,
            self._monte_carlo,
            projectile._angle,
            projectile._direction,
        )
        cached = getattr(self, "_cached_impact_model", None)
        if cached is not None and getattr(self, "_cached_impact_model_key", None) == key:
            return cached
        model = scaling_bindings.ImpactModel(
            self._ensure_final_scaling(),
            k1=float(self.K1),
            mu=float(self.mu),
            ybar=float(self.Ybar),
            target_density=float(self.target.density),
            gravity=float(self.target.gravity),
            escape_velocity=float(self.target.escape_velocity),
            projectile_density=float(projectile.density),
            mean_velocity=float(projectile.projectile_mean_velocity),
            monte_carlo=bool(self.monte_carlo),
            nominal_angle=(
                float(projectile_bindings.DEFAULT_NOMINAL_ANGLE)
                if projectile.projectile_angle is None
                else float(projectile.projectile_angle)
            ),
            nominal_direction=(
                float(projectile_bindings.DEFAULT_NOMINAL_DIRECTION)
                if projectile.projectile_direction is None
                else float(projectile.projectile_direction)
            ),
        )
        object.__setattr__(self, "_cached_impact_model", model)
        object.__setattr__(self, "_cached_impact_model_key", key)
        return model

    @property
    def transition_diameter(self) -> float:
        """The transition diameter between simple and complex craters in m."""
        return self._transition_diameter

    @property
    def transition_nominal(self) -> float:
        """The nominal transition diameter between simple and complex craters in m."""
        return self._transition_nominal

    @property
    def simple_enlargement_factor(self) -> float:
        """The enlargement factor for simple craters."""
        return self._simple_enlargement_factor

    @property
    def complex_enlargement_factor(self) -> float:
        """The enlargement factor for complex craters."""
        return self._complex_enlargement_factor

    @property
    def final_exp(self) -> float:
        """The exponent used in the final rim radius to simple crater radius relationship."""
        return self._final_exp

    @parameter
    def K1(self):
        """The K₁ term in the crater scaling relationship."""
        return self._K1

    @K1.setter
    def K1(self, value):
        if not isinstance(value, FloatLike) and value is not None:
            raise TypeError("K1 must be a numeric value or None")
        if value is not None and value < 0:
            raise ValueError("K1 must be a positive number")
        self._K1 = float(value)
        self._cached_impact_model = None

    @parameter
    def mu(self):
        """The μ term in the crater scaling relationship."""
        return self._mu

    @mu.setter
    def mu(self, value):
        if not isinstance(value, FloatLike) and value is not None:
            raise TypeError("mu must be a numeric value or None")
        if value is not None and value < 0:
            raise ValueError("mu must be a positive number")
        self._mu = float(value)
        self._cached_impact_model = None

    @parameter
    def Ybar(self):
        """The Ȳ term in the crater scaling relationship, which is the strength of the material in Pa."""
        return self._Ybar

    @Ybar.setter
    def Ybar(self, value):
        if not isinstance(value, FloatLike) and value is not None:
            raise TypeError("Ybar must be a numeric value or None")
        if value is not None and value < 0:
            raise ValueError("Ybar must be a positive number")
        self._Ybar = float(value)
        self._cached_impact_model = None

    @property
    def catalogue_key(self):
        """The key used to identify the property used as the key in a catalogue."""
        return "material"

    @parameter
    def material(self):
        """The name of the material composition of the target body."""
        return self._material

    @material.setter
    def material(self, value):
        if value is None:
            return
        if not isinstance(value, str):
            raise TypeError("name must be a string or None")
        self._material = value.title()
        if self._material in self.material_catalogue:
            self.K1 = self.material_catalogue[self._material]["K1"]
            self.mu = self.material_catalogue[self._material]["mu"]
            self.Ybar = self.material_catalogue[self._material]["Ybar"]
            self.target.density = self.material_catalogue[self._material]["density"]

    @parameter
    def monte_carlo(self):
        """If True, the scaling laws will be applied using monte carlo methods to account for the uncertainty in the scaling laws. If False, the scaling laws will be applied deterministically."""
        return self._monte_carlo

    @monte_carlo.setter
    def monte_carlo(self, value):
        if not isinstance(value, bool):
            raise TypeError("monte_carlo must be a boolean")
        self._monte_carlo = value
        self._cached_impact_model = None
