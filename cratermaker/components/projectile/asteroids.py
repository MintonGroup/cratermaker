from __future__ import annotations

from cratermaker.components.projectile import CataloguedProjectile, Projectile


@Projectile.register("asteroids")
class AsteroidProjectiles(CataloguedProjectile):
    """
    Projectile model for inner solar system asteroid impactor populations.

    Notes
    -----
    Mean impact velocities for the terrestrial planets, Moon, and Martian satellites are taken from
    N-body main-belt asteroid dynamical simulations in Minton & Malhotra (2010) [#ast_mm10]_ and
    Yue et al. (2013) [#ast_y13]_, and for Vesta and Ceres from Marchi et al. (2012, 2016) [#ast_m12]_ [#ast_m16]_
    and O'Brien et al. (2014) [#ast_ob14]_.

    References
    ----------
    .. [#ast_mm10] Minton, D.A., Malhotra, R., 2010. Dynamical erosion of the asteroid belt and implications for large impacts in the inner Solar System. Icarus 207, 744-757. `doi:10.1016/j.icarus.2009.12.008 <https://doi.org/10.1016/j.icarus.2009.12.008>`_
    .. [#ast_y13] Yue, Z., Johnson, B.C., Minton, D.A., Melosh, H.J., Di, K., Hu, W., Liu, Y., 2013. Projectile remnants in central peaks of lunar impact craters. Nature Geoscience 6, 435-437. `doi:10.1038/ngeo1828 <https://doi.org/10.1038/ngeo1828>`_
    .. [#ast_m12] Marchi, S., McSween, H.Y., O'Brien, D.P., Schenk, P., De Sanctis, M.C., Gaskell, R., Jaumann, R., Mottola, S., Preusker, F., Raymond, C.A., Roatsch, T., Russell, C.T., 2012. The Violent Collisional History of Asteroid 4 Vesta. Science 336, 690-694. `doi:10.1126/science.1218757 <https://doi.org/10.1126/science.1218757>`_
    .. [#ast_m16] Marchi, S., Ermakov, A.I., Raymond, C.A., Fu, R.R., O'Brien, D.P., Bland, M.T., Ammannito, E., De Sanctis, M.C., Bowling, T., Schenk, P., Scully, J.E.C., Buczkowski, D.L., Williams, D.A., Hiesinger, H., Russell, C.T., 2016. The missing large impact craters on Ceres. Nature Communications 7, 12257. `doi:10.1038/ncomms12257 <https://doi.org/10.1038/ncomms12257>`_
    .. [#ast_ob14] O'Brien, D.P., Marchi, S., Morbidelli, A., Bottke, W.F., Schenk, P.M., Russell, C.T., Raymond, C.A., 2014. Constraining the cratering chronology of Vesta. Planetary and Space Science 103, 131-142. `doi:10.1016/j.pss.2014.05.013 <https://doi.org/10.1016/j.pss.2014.05.013>`_
    """

    _default_density = 2250.0
    _fallback_target_key = "Moon"
    _catalogue = {
        "Mercury": 40500.0,
        "Venus": 25900.0,
        "Earth": 20300.0,
        "Moon": 17400.0,
        "Mars": 13100.0,
        # Mars-system asteroid velocities with Mars gravitational focusing (sqrt(v_inf^2 + 3*v_orb^2 + v_esc^2))
        "Phobos": 12650.0,
        "Deimos": 12320.0,
        "Ceres": 4800.0,
        "Vesta": 5300.0,
        "MBA": 5300.0,
    }
