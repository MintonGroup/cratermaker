from __future__ import annotations

from cratermaker.bindings import projectile_bindings
from cratermaker.components.projectile import CataloguedProjectile, Projectile


@Projectile.register("comets")
class CometProjectiles(CataloguedProjectile):
    """
    Projectile model for outer solar system cometary and Kuiper Belt impactor populations.

    Notes
    -----
    Mean impact velocities for outer solar system satellites and Pluto/Charon come from Table 1 of
    Zahnle et al. (2003) [#zahnle_cratering_2003]_, for Arrokoth from Greenstreet et al. (2019) [#greenstreet_crater_2019]_, and for
    macroscopic Jupiter-family comet (JFC) impacts in the inner solar system from Jeffers et al. (2001) [#jeffers_near-earth_2001]_
    and Anslow et al. (2023) [#anslow_can_2023]_.

    References
    ----------
    .. [#zahnle_cratering_2003] Zahnle, K., Schenk, P., Levison, H., Dones, L., 2003. Cratering rates in the outer Solar System. Icarus 163, 263-289. `doi:10.1016/S0019-1035(03)00048-4 <https://doi.org/10.1016/S0019-1035(03)00048-4>`_
    .. [#greenstreet_crater_2019] Greenstreet, S., Gladman, B., McKinnon, W.B., Kavelaars, J.J., Singer, K.N., 2019. Crater Density Predictions for New Horizons Flyby Target 2014 MU69. The Astrophysical Journal Letters 872, L5. `doi:10.3847/2041-8213/ab01db <https://doi.org/10.3847/2041-8213/ab01db>`_
    .. [#jeffers_near-earth_2001] Jeffers, S.V., Manley, S.P., Bailey, M.E., Asher, D.J., 2001. Near-Earth object velocity distributions and consequences for the Chicxulub impactor. Monthly Notices of the Royal Astronomical Society 327, 126-132. `doi:10.1046/j.1365-8711.2001.04747.x <https://doi.org/10.1046/j.1365-8711.2001.04747.x>`_
    .. [#anslow_can_2023] Anslow, R.J., Bonsor, A., Rimmer, P.B., 2023. Can comets deliver prebiotic molecules to rocky exoplanets? Proceedings of the Royal Society A 479, 20230434. `doi:10.1098/rspa.2023.0434 <https://doi.org/10.1098/rspa.2023.0434>`_
    """

    _default_density = float(projectile_bindings.DEFAULT_COMET_DENSITY)
    _fallback_target_key = "KBO"
    _catalogue = projectile_bindings.comet_velocities()
