.. currentmodule:: cratermaker

.. ipython:: python
    :okwarning:
    :suppress:

    # Remove any existing output for a clean environment so we don't get prompted about overwriting files
    from cratermaker import cleanup
    cleanup()

.. _ug-defaults:

Default Behavior
================

Because Cratermaker is designed to be easy to use, every component class can be instantiated without arguments. When a :py:class:`Simulation <cratermaker.core.simulation.Simulation>` object is created, each component selects the default model that is best supported by current evidence and consistent with the chosen target body.

.. warning::

    Many model parameters in Cratermaker—particularly crater morphology, ejecta blanket scaling, diffusive degradation, and crater counting visibility—are calibrated with **lunar data** and may not be accurate on other planetary bodies without adjustment.

- :ref:`Target <ug-target>`: The default target is the Moon. A built-in catalogue provides radius, mass, surface gravity, and default material properties (rock/regolith for inner solar system bodies, ice for outer solar system icy satellites and KBOs) for terrestrial planets, moons, asteroids, and outer solar system bodies.
- :ref:`Scaling <ug-scaling>`: The default scaling model is :py:class:`"montecarlo" <cratermaker.components.scaling.montecarlo.MonteCarloScaling>`. It is based on Holsapple (1993) [#holsapple_scaling_1993]_ and Kraus et al. (2011) [#kraus_impacts_2011]_ (for ice), similar to CTEM [#richardson_cratering_2009]_ but with Monte Carlo variability in scaling parameters. A deterministic variant, :py:class:`"ctem" <cratermaker.components.scaling.ctem.CTEMScaling>`, is also available.
- :ref:`Production <ug-production>`: Five production function models are available: :py:class:`"neukum" <cratermaker.components.production.neukum.NeukumProduction>`, :py:class:`"robbins" <cratermaker.components.production.robbins.RobbinsProduction>`, :py:class:`"zahnle" <cratermaker.components.production.zahnle.ZahnleProduction>`, :py:class:`"kuiperbelt" <cratermaker.components.production.kuiperbelt.KuiperBeltProduction>`, and :py:class:`"powerlaw" <cratermaker.components.production.powerlaw.PowerLawProduction>`. The default is chosen automatically from the target body:

  - **Moon, inner solar system planets/moons, and main-belt asteroids** (Moon, Mars, Mercury, Venus, Earth, Phobos, Deimos, Vesta, Ceres): :py:class:`"neukum" <cratermaker.components.production.neukum.NeukumProduction>` (crater-based ``"Moon"`` [#neukum_cratering_2001]_ or ``"Mars"`` [#ivanov_mars-moon_2001]_ versions for the Moon and Mars; ``"Projectile"`` [#ivanov_size-frequency_2001]_ version for Mercury, Venus, Earth, Phobos, Deimos, Vesta, and Ceres, scaled by relative projectile flux ratios from Le Feuvre & Wieczorek, 2011 [#le_feuvre_nonuniform_2011]_, Marchi et al., 2012, 2016 [#marchi_violent_2012]_ [#marchi_missing_2016]_, and O'Brien et al., 2014 [#o_brien_constraining_2014]_).
  - **Giant-planet icy satellites** (Jovian, Saturnian, Uranian, and Neptunian moons, including Triton): :py:class:`"zahnle" <cratermaker.components.production.zahnle.ZahnleProduction>` Case A [#zahnle_cratering_2003]_ with the :math:`t^{-1}` decaying chronology.
  - **Kuiper Belt Objects** (Pluto, Charon, Arrokoth): :py:class:`"kuiperbelt" <cratermaker.components.production.kuiperbelt.KuiperBeltProduction>` knee-and-elbow KBO SFD of Singer et al. (2019) [#singer_impact_2019]_ and Greenstreet et al. (2019) [#greenstreet_crater_2019]_.
  - **Custom / uncatalogued targets**: Require explicit ``production`` and ``projectile`` arguments (e.g., ``production="powerlaw"`` and ``projectile="generic"``).

- :ref:`Projectile <ug-projectile>`: Three projectile models are available: :py:class:`"asteroids" <cratermaker.components.projectile.asteroids.AsteroidProjectiles>`, :py:class:`"comets" <cratermaker.components.projectile.comets.CometProjectiles>`, and :py:class:`"generic" <cratermaker.components.projectile.generic.GenericProjectiles>`. Inner solar system bodies (including Phobos, Deimos, Vesta, and Ceres) default to ``"asteroids"`` (velocities from Minton & Malhotra, 2010 [#minton_dynamical_2010]_, Yue et al., 2013 [#yue_projectile_2013]_, Marchi et al., 2012, 2016 [#marchi_violent_2012]_ [#marchi_missing_2016]_, and O'Brien et al., 2014 [#o_brien_constraining_2014]_). Outer solar system bodies default to ``"comets"`` (velocities from Zahnle et al., 2003 [#zahnle_cratering_2003]_ and Greenstreet et al., 2019 [#greenstreet_crater_2019]_; inner-body Jupiter-family comet speeds from Jeffers et al., 2001 [#jeffers_near-earth_2001]_ and Anslow et al., 2023 [#anslow_can_2023]_). When deterministic mode (``monte_carlo=False``) is selected, the default impact angle is ``45.0°``.
- :ref:`Surface <ug-surface>`: Four surface models are available: :py:class:`"icosphere" <cratermaker.components.surface.icosphere.IcosphereSurface>`, :py:class:`"arbitrary_resolution" <cratermaker.components.surface.arbitrary_resolution.ArbitraryResolutionSurface>`, :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>`, and :py:class:`"datasurface" <cratermaker.components.surface.datasurface.DataSurface>`. The default is ``"icosphere"`` with ``grid_level=8`` (:math:`10 \times 4^n + 2` faces).
- :ref:`Morphology <ug-morphology>`: Two morphology models are available: :py:class:`"realmoon" <cratermaker.components.morphology.realmoon.RealMoonMorphology>` (default, with ``do_rays=True``) and :py:class:`"basicmoon" <cratermaker.components.morphology.basicmoon.BasicMoonMorphology>` (axisymmetric profile, with ``do_rays=False``). Both use crater profiles calibrated to fresh lunar craters and ejecta scaling based on McGetchin et al. (1973) [#mcgetchin_radial_1973]_.
- :ref:`Counting <ug-counting>`: The default counting model is :py:class:`"depthcount" <cratermaker.components.counting.depthcount.DepthCount>`, based on the depth-to-diameter visibility cutoff method of Minton et al. (2019) [#minton_equilibrium_2019]_ with complex-crater corrections from Riedel et al. (2020) [#riedel_degradation_2020]_.
- :ref:`Subsurface <ug-subsurface>`: Opt-in (disabled by default, ``subsurface=None``). Pass ``subsurface=["composition"]`` to enable per-face vertical stratigraphy, lithological mixing, competent/fragmented regolith tracking, and age-binned impact products.

Because the |Simulation| class contains all components, you can inspect all active defaults by printing a simulation object or reading its ``cratermaker.yaml`` configuration file:

.. ipython:: python
    :okwarning:

    import cratermaker as cm
    sim = cm.Simulation()
    print(sim)

References
----------

.. [#holsapple_scaling_1993] Holsapple, K.A., 1993. The Scaling of Impact Processes in Planetary Sciences. Annual Review of Earth and Planetary Sciences 21, 333-373. `doi:10.1146/annurev.ea.21.050193.002001 <https://doi.org/10.1146/annurev.ea.21.050193.002001>`_
.. [#kraus_impacts_2011] Kraus, R.G., Senft, L.E., Stewart, S.T., 2011. Impacts onto H2O ice: Scaling laws for melting, vaporization, excavation, and final crater size. Icarus 214, 724-738. `doi:10.1016/j.icarus.2011.05.016 <https://doi.org/10.1016/j.icarus.2011.05.016>`_
.. [#richardson_cratering_2009] Richardson, J.E., 2009. Cratering saturation and equilibrium: A new model looks at an old problem. Icarus 204, 697-715. `doi:10.1016/j.icarus.2009.07.029 <https://doi.org/10.1016/j.icarus.2009.07.029>`_
.. [#neukum_cratering_2001] Neukum, G., Ivanov, B.A., Hartmann, W.K., 2001. Cratering Records in the Inner Solar System in Relation to the Lunar Reference System. Space Science Reviews 96, 55-86. `doi:10.1023/A:1011989004263 <https://doi.org/10.1023/A:1011989004263>`_
.. [#ivanov_mars-moon_2001] Ivanov, B.A., 2001. Mars/Moon Cratering Rate Ratio Estimates. Space Science Reviews 96, 87-104. `doi:10.1023/A:1011941121102 <https://doi.org/10.1023/A:1011941121102>`_
.. [#ivanov_size-frequency_2001] Ivanov, B.A., Neukum, G., Wagner, R., 2001. Size-Frequency Distributions of Planetary Impact Craters and Asteroids, in: Collisional Processes in the Solar System. Springer Netherlands, Dordrecht, pp. 1-34. `doi:10.1007/978-94-010-0712-2_1 <https://doi.org/10.1007/978-94-010-0712-2_1>`_
.. [#zahnle_cratering_2003] Zahnle, K., Schenk, P., Levison, H., Dones, L., 2003. Cratering rates in the outer Solar System. Icarus 163, 263-289. `doi:10.1016/S0019-1035(03)00048-4 <https://doi.org/10.1016/S0019-1035(03)00048-4>`_
.. [#singer_impact_2019] Singer, K.N., McKinnon, W.B., Gladman, B., Greenstreet, S., Bierhaus, E.B., Stern, S.A., et al., 2019. Impact craters on Pluto and Charon indicate a deficit of small Kuiper belt objects. Science 363, 955-959. `doi:10.1126/science.aap8628 <https://doi.org/10.1126/science.aap8628>`_
.. [#greenstreet_crater_2019] Greenstreet, S., Gladman, B., McKinnon, W.B., Kavelaars, J.J., Singer, K.N., 2019. Crater Density Predictions for New Horizons Flyby Target 2014 MU69. The Astrophysical Journal Letters 872, L5. `doi:10.3847/2041-8213/ab01db <https://doi.org/10.3847/2041-8213/ab01db>`_
.. [#yue_projectile_2013] Yue, Z., Johnson, B.C., Minton, D.A., Melosh, H.J., Di, K., Hu, W., Liu, Y., 2013. Projectile remnants in central peaks of lunar impact craters. Nature Geoscience 6, 435-437. `doi:10.1038/ngeo1828 <https://doi.org/10.1038/ngeo1828>`_
.. [#minton_dynamical_2010] Minton, D.A., Malhotra, R., 2010. Dynamical erosion of the asteroid belt and implications for large impacts in the inner Solar System. Icarus 207, 744-757. `doi:10.1016/j.icarus.2009.12.008 <https://doi.org/10.1016/j.icarus.2009.12.008>`_
.. [#mcgetchin_radial_1973] McGetchin, T.R., Settle, M., Head, J.W., 1973. Radial thickness variation in impact crater ejecta: Implications for lunar basin deposits. Earth and Planetary Science Letters 20, 226-236. `doi:10.1016/0012-821X(73)90162-3 <https://doi.org/10.1016/0012-821X(73)90162-3>`_
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#riedel_degradation_2020] Riedel, C., Minton, D.A., Michael, G., Orgel, C., van der Bogert, C.H., Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_
.. [#le_feuvre_nonuniform_2011] Le Feuvre, M., Wieczorek, M.A., 2011. Nonuniform cratering of the Moon and a revised crater chronology of the inner Solar System. Icarus 214, 1-20. `doi:10.1016/j.icarus.2011.03.010 <https://doi.org/10.1016/j.icarus.2011.03.010>`_
.. [#marchi_violent_2012] Marchi, S., McSween, H.Y., O'Brien, D.P., Schenk, P., De Sanctis, M.C., Gaskell, R., Jaumann, R., Mottola, S., Preusker, F., Raymond, C.A., Roatsch, T., Russell, C.T., 2012. The Violent Collisional History of Asteroid 4 Vesta. Science 336, 690-694. `doi:10.1126/science.1218757 <https://doi.org/10.1126/science.1218757>`_
.. [#marchi_missing_2016] Marchi, S., Ermakov, A.I., Raymond, C.A., Fu, R.R., O'Brien, D.P., Bland, M.T., Ammannito, E., De Sanctis, M.C., Bowling, T., Schenk, P., Scully, J.E.C., Buczkowski, D.L., Williams, D.A., Hiesinger, H., Russell, C.T., 2016. The missing large impact craters on Ceres. Nature Communications 7, 12257. `doi:10.1038/ncomms12257 <https://doi.org/10.1038/ncomms12257>`_
.. [#o_brien_constraining_2014] O'Brien, D.P., Marchi, S., Morbidelli, A., Bottke, W.F., Schenk, P.M., Russell, C.T., Raymond, C.A., 2014. Constraining the cratering chronology of Vesta. Planetary and Space Science 103, 131-142. `doi:10.1016/j.pss.2014.05.013 <https://doi.org/10.1016/j.pss.2014.05.013>`_
.. [#jeffers_near-earth_2001] Jeffers, S.V., Manley, S.P., Bailey, M.E., Asher, D.J., 2001. Near-Earth object velocity distributions and consequences for the Chicxulub impactor. Monthly Notices of the Royal Astronomical Society 327, 126-132. `doi:10.1046/j.1365-8711.2001.04747.x <https://doi.org/10.1046/j.1365-8711.2001.04747.x>`_
.. [#anslow_can_2023] Anslow, R.J., Bonsor, A., Rimmer, P.B., 2023. Can comets deliver prebiotic molecules to rocky exoplanets? Proceedings of the Royal Society A 479, 20230434. `doi:10.1098/rspa.2023.0434 <https://doi.org/10.1098/rspa.2023.0434>`_

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()
