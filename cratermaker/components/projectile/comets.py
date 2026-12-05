from __future__ import annotations

from cratermaker.components.projectile import CataloguedProjectile, Projectile


@Projectile.register("comets")
class CometProjectiles(CataloguedProjectile):
    """
    Projectile model for outer solar system cometary and Kuiper Belt impactor populations.

    Notes
    -----
    Mean impact velocities for outer solar system satellites and Pluto/Charon come from Table 1 of
    Zahnle et al. (2003) [#com_z03]_, for Arrokoth from Greenstreet et al. (2019) [#com_g19]_, and for
    macroscopic Jupiter-family comet (JFC) impacts in the inner solar system from Jeffers et al. (2001) [#com_j01]_
    and Anslow et al. (2023) [#com_a23]_.

    References
    ----------
    .. [#com_z03] Zahnle, K., Schenk, P., Levison, H., Dones, L., 2003. Cratering rates in the outer Solar System. Icarus 163, 263-289. `doi:10.1016/S0019-1035(03)00048-4 <https://doi.org/10.1016/S0019-1035(03)00048-4>`_
    .. [#com_g19] Greenstreet, S., Gladman, B., McKinnon, W.B., Kavelaars, J.J., Singer, K.N., 2019. Crater Density Predictions for New Horizons Flyby Target 2014 MU69. The Astrophysical Journal Letters 872, L5. `doi:10.3847/2041-8213/ab01db <https://doi.org/10.3847/2041-8213/ab01db>`_
    .. [#com_j01] Jeffers, S.V., Manley, S.P., Bailey, M.E., Asher, D.J., 2001. Near-Earth object velocity distributions and consequences for the Chicxulub impactor. Monthly Notices of the Royal Astronomical Society 327, 126-132. `doi:10.1046/j.1365-8711.2001.04747.x <https://doi.org/10.1046/j.1365-8711.2001.04747.x>`_
    .. [#com_a23] Anslow, R.J., Bonsor, A., Rimmer, P.B., 2023. Can comets deliver prebiotic molecules to rocky exoplanets? Proceedings of the Royal Society A 479, 20230434. `doi:10.1098/rspa.2023.0434 <https://doi.org/10.1098/rspa.2023.0434>`_
    """

    _default_density = 500.0
    _fallback_target_key = "KBO"
    _catalogue = {
        "Mercury": 42500.0,
        "Venus": 28700.0,
        "Earth": 24000.0,
        "Moon": 21300.0,
        "Mars": 17000.0,
        "Phobos": 16600.0,
        "Deimos": 16400.0,
        "Vesta": 10500.0,
        "Ceres": 8800.0,
        "Metis": 59000.0,
        "Amalthea": 50000.0,
        "Thebe": 45000.0,
        "Io": 32000.0,
        "Europa": 26000.0,
        "Ganymede": 20000.0,
        "Callisto": 15000.0,
        "Himalia": 6100.0,
        "Prometheus": 32000.0,
        "Pandora": 31000.0,
        "Epimetheus": 30000.0,
        "Janus": 30000.0,
        "Mimas": 27000.0,
        "Enceladus": 24000.0,
        "Tethys": 21000.0,
        "Telesto": 21000.0,
        "Calypso": 21000.0,
        "Dione": 19000.0,
        "Helene": 19000.0,
        "Rhea": 16000.0,
        "Titan": 10500.0,
        "Hyperion": 9400.0,
        "Iapetus": 6100.0,
        "Phoebe": 3200.0,
        "Cordelia": 20000.0,
        "Ophelia": 19000.0,
        "Bianca": 18000.0,
        "Cressida": 18000.0,
        "Desdemona": 18000.0,
        "Juliet": 18000.0,
        "Portia": 18000.0,
        "Rosalind": 17000.0,
        "Belinda": 16000.0,
        "Puck": 15000.0,
        "Miranda": 12500.0,
        "Ariel": 10300.0,
        "Umbriel": 8700.0,
        "Titania": 6800.0,
        "Oberon": 5900.0,
        "Naiad": 22000.0,
        "Thalassa": 22000.0,
        "Despina": 21000.0,
        "Galatea": 20000.0,
        "Larissa": 18000.0,
        "Proteus": 14000.0,
        "Triton": 8200.0,
        "Nereid": 2800.0,
        "Pluto": 1900.0,
        "Charon": 1800.0,
        # Flux-weighted mean impact speed onto 2014 MU69 / Arrokoth (Greenstreet et al., 2019)
        "Arrokoth": 500.0,
        "KBO": 1800.0,
    }
