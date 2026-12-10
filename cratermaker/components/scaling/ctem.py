from typing import Any

from cratermaker.bindings import scaling_bindings
from cratermaker.components.projectile import Projectile
from cratermaker.components.scaling import Scaling
from cratermaker.components.scaling.montecarlo import MonteCarloScaling
from cratermaker.components.target import Target
from cratermaker.constants import FloatLike


@Scaling.register("ctem")
class CTEMScaling(MonteCarloScaling):
    """
    An operations class for computing the scaling relationships between projectiles and craters.

    This class encapsulates the logic for converting between projectile properties and crater properties,
    as well as determining crater morphology based on size and target properties. Implements the scaling laws described in Richardson (2009) [#richardson_cratering_2009]_ that were implemented in CTEM.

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
        Volumetric density of target material, (kg/m³)
    **kwargs : Any
        |kwargs|

    Notes
    -----
    - The `target` parameter is required and must be an instance of the `Target` class.
    - The `material` parameter is optional. If not provided, it will be retrieved from `target`. Setting it explicitly will override the value in `target`.
    - The `K1`, `mu`, `Ybar`, and `density` parameters are optional. If not provided, they will be retrieved from the material catalogue based on the `material`. Setting them explicitly will override the values in the catalogue.
    - The built-in material property values are from Holsapple (1993) [#holsapple_scaling_1993]_ and Kraus et al. (2011) [#kraus_impacts_2011]_.
    - Complex crater scaling parameters are a synthesis of Pike (1980) [#pike_control_1980]_, Croft (1985) [#croft_scaling_1985]_, and Schenk et al. (2004) [#schenk_ages_2004]_.

    References
    ----------
    .. [#richardson_cratering_2009] Richardson, J.E., 2009. Cratering saturation and equilibrium: A new model looks at an old problem. Icarus 204, 697-715. `doi:10.1016/j.icarus.2009.07.029 <https://doi.org/10.1016/j.icarus.2009.07.029>`_
    .. [#holsapple_scaling_1993] Holsapple, K.A., 1993. The Scaling of Impact Processes in Planetary Sciences. Annual Review of Earth and Planetary Sciences 21, 333-373. `doi:10.1146/annurev.ea.21.050193.002001 <https://doi.org/10.1146/annurev.ea.21.050193.002001>`_
    .. [#kraus_impacts_2011] Kraus, R.G., Senft, L.E., Stewart, S.T., 2011. Impacts onto H2O ice: Scaling laws for melting, vaporization, excavation, and final crater size. Icarus 214, 724-738. `doi:10.1016/j.icarus.2011.05.016 <https://doi.org/10.1016/j.icarus.2011.05.016>`_
    .. [#pike_control_1980] Pike, R.J., 1980. Control of crater morphology by gravity and target type - Mars, earth, moon, in: Proceedings of the 11th Lunar and Planetary Science Conference. pp. 2159-2189. `ADS <https://ui.adsabs.harvard.edu/abs/1980LPSC...11.2159P/abstract>`__
    .. [#croft_scaling_1985] Croft, S.K., 1985. The scaling of complex craters. Journal of Geophysical Research: Solid Earth 90, C828-C842. `doi:10.1029/JB090iS02p0C828 <https://doi.org/10.1029/JB090iS02p0C828>`_
    .. [#schenk_ages_2004] Schenk, P.M., Chapman, C.R., Zahnle, K., Moore, J.M., 2004. Ages and interiors: the cratering record of the Galilean satellites, in: Jupiter: The Planet, Satellites and Magnetosphere. Cambridge University Press, Cambridge, UK, pp. 427-456. `ADS <https://ui.adsabs.harvard.edu/abs/2004jpsm.book..427S/abstract>`__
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
        **kwargs: Any,
    ):
        super().__init__(
            target=target,
            projectile=projectile,
            material=material,
            K1=K1,
            mu=mu,
            Ybar=Ybar,
            density=density,
            **kwargs,
        )
        object.__setattr__(self, "_monte_carlo", False)
        self._invalidate_caches()
        self.recompute()  # Recreate this with MC turned off

    def _final_scaling_model(self) -> scaling_bindings.FinalScaling:
        """
        The relationship between transient and final craters of CTEM, without scatter.

        The transition values come from CTEM and are a synthesis of Pike (1980), Croft (1985), Schenk et al. (2004). For silicate
        rock the transition on the Moon is 14.4 km, where the curated fresh lunar craters stop being mostly simple (consistent
        with the 15 km depth/diameter transition of Pike (1980) and Croft (1985)). The ratio of the transient to the simple
        crater diameter is 0.84 (Melosh (1989) pg. 129 just following eq. 8.2.1), and the enlargement of complex craters has the
        form of Holsapple (1993) eq. 28.
        """
        return scaling_bindings.FinalScaling.ctem(
            float(self.target.gravity),
            str(self.target.transition_scale_type),
            None if self._multiring_transition is None else float(self._multiring_transition),
        )
