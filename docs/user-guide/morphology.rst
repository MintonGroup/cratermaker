.. currentmodule:: cratermaker


.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()


.. image:: ../_images/morphology_icon_light.svg
    :alt: Morphology
    :align: center
    :width: 300px
    :class: only-light

.. image:: ../_images/morphology_icon_dark.svg
    :alt: Morphology
    :align: center
    :width: 300px
    :class: only-dark

.. _ug-morphology:

Morphology
==========

The Morphology component is used to alter the topography of a :ref:`Surface <ug-surface>` object using a :ref:`Crater <ug-crater>` object. The morphology model determines how crater geometry and ejecta are emplaced. Two models are available: ``"realmoon"`` (default, with ``do_rays=True``), which adds the irregular shapes, terraces, central peaks, and textures of real fresh lunar craters (see :ref:`ug-realmoon`), and ``"basicmoon"`` (with ``do_rays=False``), an axisymmetric model of lunar craters. Like other components, a :py:class:`~cratermaker.components.morphology.Morphology` model is instantiated directly via :py:class:`~cratermaker.components.morphology.Morphology` or configured through |Simulation|:

.. warning::

    Both ``"basicmoon"`` and ``"realmoon"`` morphometry, ejecta blanket scaling, and diffusive degradation parameters are calibrated with **lunar data** and may not be accurate on other planetary bodies without adjustment.

.. ipython:: python

    from cratermaker import Simulation
    sim = Simulation(grid_level=4, morphology="basicmoon", overwrite=True)
    print(sim.morphology)

Crater Emplacement
------------------

The main purpose of a Morphology model is to emplace craters on a surface. This is done using the queue-aware :py:meth:`~cratermaker.components.morphology.Morphology.emplace` method, which automatically handles crater preparation, overlap resolution, and surface modification. If you do not provide a surface object, the method will create a default one for you (see :ref:`ug-surface` for more details).

.. ipython:: python

    crater = sim.crater(diameter=25e3)
    sim.emplace(crater)

Internally, a morphology model maintains a queue of craters that can be processed in parallel batches, provided they do not affect overlapping regions of the surface mesh. This allows for physically plausible yet efficient crater emplacement across geologic timescales.

When a crater is emplaced, its shape is drawn relative to a plane fitted robustly to the surface within one crater diameter (so that the rims and cavities of older craters do not drag it), with, for transitional and complex craters, a level floor that blends into the plane up the wall (simple craters follow the plane). That floor is tilted by a small random amount (``floor_tilt``, in a random direction ``floor_tilt_bearing``; both drawn unless given), as the flat floors of fresh lunar complex craters tilt by a few tenths of a degree; and its rim uplift is scaled by how well the surface under it supports it (fully where the surface is at the plane's level or above it, not at all where it lies a rim height or more below it, as over an older crater's cavity). Its ejecta is scaled so that its volume matches the volume the crater excavates, the pre-existing surface under the ejecta is degraded by diffusion, and slopes steeper than 40° are collapsed. These steps can be turned off with the ``conserve_volume``, ``do_subpixel_degradation``, and ``do_slope_collapse`` arguments of the morphology model. The diffusion that degrades the surface (under the ejecta, in the distal degradation zone, and from subpixel craters) is transport-length hillslope diffusion by default, which approaches the nonlinear flux law of Roering et al. (1999) [#roering_evidence_1999]_ on steep slopes; the ``diffusion_model`` argument selects ``"transport_length"`` or ``"linear"``, and ``diffusion_critical_slope_angle`` sets its critical slope angle (38.66° by default, from Xie, 2026 [#xie_flux_2026]_).

Batch Emplacement
-----------------

You can enqueue multiple craters using :py:meth:`~cratermaker.components.morphology.Morphology.emplace`. Craters are emplaced in chronological order in batches of non-overlapping ejecta.

.. ipython:: python

    craters = [sim.crater(diameter=d) for d in (5e3, 10e3, 15e3)]
    sim.emplace(craters)

.. _ug-basicmoon:

The basicmoon model
-------------------

In the "basicmoon" model, a crater is an axisymmetric profile: a flat floor, a curved wall, a raised rim made of structural uplift and ejecta, and an ejecta blanket whose thickness falls off as a power law of distance (McGetchin et al., 1973 [#mcgetchin_radial_1973]_). Complex craters and basins also carry a Gaussian central peak or peak ring in the basic profile. Each crater's profile parameters (floor depth, rim height, rim width, floor radius, and the shape of the wall) are drawn from size relations fitted to a curated set of fresh lunar craters, with the scatter between craters of the same size; the scatter of the rim height and that of the floor depth are correlated as in those craters (in simple craters, a high rim goes with a shallow floor). The relations differ for simple craters (bowl-shaped, below about 14 km on the Moon) and non-simple (transitional and complex) craters, which have wide, flat floors.

Above the range of sizes of the fresh craters the relations are fitted to (138 km), vertical relief scales smoothly along the post-relaxation basin trend (:math:`D^{0.258}`, consistent with viscoelastic relaxation models of lunar basins; Freed et al., 2014 [#freed_formation_2014]_; Johnson et al., 2016 [#johnson_formation_2016]_; Trowbridge et al., 2020 [#trowbridge_why_2020]_), while ring positions follow the peak-ring basin Schrödinger (340 km), the multiring basin Orientale (989 km), and GRAIL basin ring statistics (Neumann et al., 2015 [#neumann_lunar_2015]_). Complex craters larger than about 200 km have a peak ring rather than a central peak: the peak opens into a ring between 200 and 300 km, at a little over 0.4 of the rim radius.

Multiring basins (larger than 500 km on the Moon) also have a ring scarp, the nested ring fault of Orientale's Outer Rook ring, set by three parameters alongside the others: ``scarp_radius`` (the radius of its crest, about 0.67 of the rim radius), ``scarp_height`` (the height of the crest above the rest of the profile) and ``scarp_width`` (the width of its steep, inward-facing face; its back slope is three times as wide). The scarp grows in as basins grow from 500 to 650 km. Because the final surface of a basin keeps little of the volume it excavated, basins are not held to volume conservation and keep Orientale's ejecta.

.. _ug-realmoon:

The realmoon model
------------------

Real craters are not axisymmetric. Their rims are polygonal, their walls are terraced and slumped, their floors are hummocky, and complex craters have central peaks. The "realmoon" model adds these features to the basicmoon crater:

.. ipython:: python

    sim = Simulation(grid_level=4, morphology="realmoon", overwrite=True)
    crater = sim.crater(diameter=60e3)
    print(crater.morphology_type, crater.peak_height, crater.peak_width)

A realmoon crater is built from three parts:

- **The basicmoon profile**, with the same size relations, warped by an irregular rim outline: the crest of the crater follows the drawn outline, whose lobes vary in strength from crater to crater.
- **A stacked wall** (for complex craters and basins): the rim crest and the terrace scarps below it are continuous, nearly round curves with lobes of their own, scarps whose height varies along them, and turbulent elevation offsets. They wobble into each other and merge where they collide, so the wall reads as a noisy staircase of overlapping arcs under a nearly round rim. For these craters the H-field below supplies only the fine texture.
- **A random field of variation around the profile** (the H-field), which holds the terraces, slumps, and texture of the walls and floor, and the texture of the ejecta. Building on the spectral analysis of fresh lunar crater outlines and 2-D topography by Du et al. (2024, 2025) [#du_spectral_2024]_ [#du_spectral_2025]_, it is drawn from an empirical model of the topography of fresh lunar craters as a function of size and morphology type: for each azimuthal wavenumber, the covariance of the variation between radii, decomposed into radial modes. Two craters of the same size have different shapes, but the same statistics. Its broad structure (the lowest azimuthal wavenumbers) is drawn as is; its fine texture is redrawn as a random field in the plane of the crater, with the same strength at each radius and the same distribution of wavelengths as the drawn texture, so that its features do not narrow towards the center and line up as radial spokes, and is made patchy (strong in places, quiet in others, as the texture of real craters is) by a turbulence envelope. Crater floors get fine roughness in islands (like blocks poking out of a melt sheet), calibrated on the floors of fresh craters by morphology type and size. Beyond the rim the field blends into the texture of the proximal ejecta itself (hummocks and ridges), measured on fresh craters formed on the smooth maria, where it is not masked by older terrain: an isotropic random field whose strength and distribution of wavelengths, by morphology type and distance from the rim, match those craters' ejecta out to two rim radii. Beyond that it fades with the thickness of the ejecta, ending where the thickness has fallen to 2% of its value at 1.8 rim radii.
- **A central peak or peak ring** (for transitional and complex craters and multiring basins), built on the surface after the crater forms. Columns rise from the floor where a noise field exceeds a threshold, shaped by a randomly offset and elongated Gaussian envelope, and each is built into a cone with slopes near the angle of repose, giving a patchy, rugged massif of height ``peak_height`` and width ``peak_width``. An elongated peak (up to three times as long as it is wide) is broken along its length into a loose, slightly curved chain of massifs, as the elongated peaks of fresh lunar craters are, rather than a straight ridge. The peak's volume is taken from the crater floor. The envelope is offset to a ring of radius ``peak_ring_radius`` in craters larger than about 200 km (see :ref:`ug-basicmoon`), giving a peak ring instead of a central peak.

The random properties of a realmoon crater are drawn when the crater is made, unless they are given: the offset of its peak's center (``peak_center_distance`` in m and ``peak_center_bearing`` in degrees clockwise from north; a few tenths of the peak's width by default), the elongation of its peak (``peak_elongation``, the ratio of its long to its short axis, at most 3 when drawn, and ``peak_elongation_bearing``, the bearing of its long axis; peak rings stay circular), the seed of the peak's texture (``peak_seed``), the seed of its rim outline, field of variation and wall (``hfield_seed``), and the seed of its rays (``ray_seed``). Giving them reproduces a crater exactly, for example a known crater in a quasi-Monte Carlo simulation.

The rim outline and the field are drawn when they are first needed and kept with the crater (``crater.hfield``), so a copy of a crater has the same shape. They are drawn only to the resolution of the surface where the crater forms: on a coarse surface, as here, a crater's field has only a few components, while on a fine surface it holds detail down to the size of the faces.

.. ipython:: python

    rim, field, rho_max = crater.hfield
    print(rim.shape, field.shape)

The ejecta zone of a realmoon crater is the pre-existing terrain, buried under the ejecta and degraded by it, plus the texture of the ejecta from the H-field, so craters formed on rough terrain inherit that terrain beneath their ejecta.

The H-field model is distributed with Cratermaker (``hfield_model.nc``). Another model file can be given with the ``hfield_model_file`` argument of the realmoon model, and the resolution the field is drawn to can be set with ``hfield_pix``.

Slope-Dependent Ballistic Ejecta Warping
----------------------------------------

When an impact occurs on sloped terrain—such as the inner wall of an older crater—the conical ejecta curtain is tilted along with the local pre-impact surface normal (Ross, 1968 [#ross_simplified_1968]_; Soderblom, 1970 [#soderblom_model_1970]_; Richardson, 2009 [#richardson_cratering_2009]_; Minton et al., 2019 [#minton_equilibrium_2019]_, Fig. 6). Both ``"basicmoon"`` and ``"realmoon"`` account for this ballistic asymmetry automatically during crater emplacement:

- Using the gravity-scaled Maxwell (1977) [#maxwell_simple_1977]_ Z-model launch velocity and angle distribution inside the transient crater (parameterized by the target material's velocity-scaling exponent ``mu`` from the active |Scaling| component), the flight of each parcel of ejecta is followed under gravity tilted with the fitted impact-site reference plane: it rises against the component of gravity normal to the plane and accelerates down the slope with its component in the plane, whatever its direction, until it reaches the actual pre-impact surface. Each surrounding mesh face and node is mapped to the distance :math:`r_{\mathrm{eq}}` and bearing at which the ejecta that lands on it would land on flat ground.
- Material launched downslope lands farther from the rim than on flat ground (:math:`r_{\mathrm{eq}} < r`), extending the downslope ejecta blanket and spreading it thinner, material launched upslope lands closer to the rim (:math:`r_{\mathrm{eq}} > r`), piling the upslope blanket closer to the rim and terminating cleanly where steep walls or cliffs shadow ballistic trajectories, and material launched across the slope drifts downslope (Soderblom, 1970 [#soderblom_model_1970]_). The thickness at each point is the flat-ground thickness at its flat-ground landing point times the ratio of the areas the ejecta covers on flat ground and on the slope, so the volume of the ejecta is the same as on flat ground and the deposit as a whole moves downslope. Rays and distal degradation follow the bearings on flat ground, so they bend downslope.
- Because the 1-to-1 coupling between ejecta deposition and diffusive degradation is evaluated at :math:`r_{\mathrm{eq}}` outside the crater rim, proximal burial softening, distal secondary-crater degradation, and crater ray patterns warp preferentially downslope alongside the ejecta blanket, while total excavated and deposited volume continues to be conserved on the mesh.

Ejecta Rays and Distal Degradation
----------------------------------

When ``do_rays=True`` (the default for ``"realmoon"``), distal ejecta thickness and distal secondary-crater diffusive degradation are modulated into discrete crater rays while conserving both the azimuthal mean of the ejecta blanket and the calibrated 2D area-integrated degradation power over the ``fe * R`` disk. Three CTEM ray-system models can be selected via ``ray_model`` (on either |Simulation| or ``Morphology.maker``):

- ``"Blevins25"`` (default): Layered narrow Gaussian ray model from Blevins et al. (2025) [#blevins_apollo_2025]_, superposing ``ray_npatt=8`` geometrically weighted ray layers (with ``6`` through ``13`` rays for ``ray_nmax=5``) with continuous active-ray normalization and smooth radial tip and outer-disk tapering so ray passages leave no artificial concentric step rings in hillshades.
- ``"Minton19"``: Unmodified historical single-layer narrow Gaussian ray model ("Ray Model 2") from Minton et al. (2019) [#minton_equilibrium_2019]_, using ``ray_nmax=16`` narrow rays with power-law length rank decay and 1-to-1 ray-length cutoff on both ejecta and distal degradation.
- ``"Huang17"``: Superposed Gielis (2003) [#gielis_generic_2003]_ Superformula model from Huang et al. (2017) [#huang_heterogeneous_2017]_, combining 6–14 slender spoke rays with 20 proximal flowery lobes and scaling both distal ejecta thickness and degradation intensity inversely with the azimuthal ray coverage fraction :math:`f(r)`.

Each crater's distal diffusive degradation contribution :math:`K_d(r)` follows a smoothly broken power law bridging the small-crater mare regime of Minton et al. (2019) [#minton_equilibrium_2019]_ and the large-crater complex regime of Riedel et al. (2020) [#riedel_degradation_2020]_. All parameters of the degradation function—including the breakpoint radius ``deg_rb`` (default ``600.0`` m), small- and large-crater slopes ``deg_psi_1`` (``2.0``) and ``deg_psi_2`` (``1.0``; set ``deg_psi_2=deg_psi_1`` for an unbroken power law), transition smoothness ``deg_delta`` (``0.5``), empirical calibration multiplier ``deg_factor`` (``1.70``, accounting for diffusive rim expansion and clustered ray overkill relative to homogeneous Eq. 32), analytical parameters ``deg_kv1``, ``deg_neq1``, ``deg_eta``, ``deg_gamma``, ``deg_beta``, and direct amplitude override ``deg_kd1``—can be freely configured on |Simulation| or ``Morphology``.

More Morphology Examples
------------------------

See more advanced usage examples in the gallery: :ref:`gal-topography`

References
----------

.. [#roering_evidence_1999] Roering, J.J., Kirchner, J.W., Dietrich, W.E., 1999. Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. Water Resources Research 35, 853-870. `doi:10.1029/1998WR900090 <https://doi.org/10.1029/1998WR900090>`_
.. [#xie_flux_2026] Xie, M., 2026. The Flux of Large Impacts on the Moon Enhanced near the Beginning of the Copernican Period. The Planetary Science Journal 7, 49. `doi:10.3847/PSJ/ae40a9 <https://doi.org/10.3847/PSJ/ae40a9>`_
.. [#mcgetchin_radial_1973] McGetchin, T.R., Settle, M., Head, J.W., 1973. Radial thickness variation in impact crater ejecta: Implications for lunar basin deposits. Earth and Planetary Science Letters 20, 226-236. `doi:10.1016/0012-821X(73)90162-3 <https://doi.org/10.1016/0012-821X(73)90162-3>`_
.. [#freed_formation_2014] Freed, A.M., Johnson, B.C., Blair, D.M., Melosh, H.J., Neumann, G.A., Phillips, R.J., Solomon, S.C., Wieczorek, M.A., Zuber, M.T., 2014. The formation of lunar mascon basins from impact to contemporary form. Journal of Geophysical Research: Planets 119, 2378-2397. `doi:10.1002/2014JE004657 <https://doi.org/10.1002/2014JE004657>`_
.. [#johnson_formation_2016] Johnson, B.C., Blair, D.M., Collins, G.S., Melosh, H.J., Freed, A.M., Taylor, G.J., Head, J.W., Wieczorek, M.A., Andrews-Hanna, J.C., Nimmo, F., Keane, J.T., Miljković, K., Soderblom, J.M., Zuber, M.T., 2016. Formation of the Orientale lunar multiring basin. Science 354, 441-444. `doi:10.1126/science.aag0518 <https://doi.org/10.1126/science.aag0518>`_
.. [#trowbridge_why_2020] Trowbridge, A.J., Johnson, B.C., Freed, A.M., Melosh, H.J., 2020. Why the lunar South Pole-Aitken Basin is not a mascon. Icarus 352, 113995. `doi:10.1016/j.icarus.2020.113995 <https://doi.org/10.1016/j.icarus.2020.113995>`_
.. [#neumann_lunar_2015] Neumann, G.A., Zuber, M.T., Wieczorek, M.A., Head, J.W., Baker, D.M.H., Solomon, S.C., Smith, D.E., Lemoine, F.G., Mazarico, E., Sabaka, T.J., Goossens, S.J., Melosh, H.J., Phillips, R.J., Asmar, S.W., Konopliv, A.S., Williams, J.G., Sori, M.M., Soderblom, J.M., Miljković, K., Andrews-Hanna, J.C., Nimmo, F., Kiefer, W.S., 2015. Lunar impact basins revealed by Gravity Recovery and Interior Laboratory measurements. Science Advances 1, e1500852. `doi:10.1126/sciadv.1500852 <https://doi.org/10.1126/sciadv.1500852>`_
.. [#du_spectral_2024] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2024. Spectral Analysis of the Morphology of Fresh Lunar Craters I: Rim Crest, Floor, and Rim Flank Outlines. Journal of Geophysical Research: Planets 129, e2024JE008357. `doi:10.1029/2024JE008357 <https://doi.org/10.1029/2024JE008357>`_
.. [#du_spectral_2025] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2025. Spectral Analysis of the Morphology of Fresh Lunar Craters II: Two-Dimensional Surface Elevations of the Continuous Ejecta, Wall, and Floor. Journal of Geophysical Research: Planets 130, e2024JE008890. `doi:10.1029/2024JE008890 <https://doi.org/10.1029/2024JE008890>`_
.. [#ross_simplified_1968] Ross, H.P., 1968. A simplified mathematical model for lunar crater erosion. Journal of Geophysical Research 73, 1343-1354. `doi:10.1029/JB073i004p01343 <https://doi.org/10.1029/JB073i004p01343>`_
.. [#soderblom_model_1970] Soderblom, L.A., 1970. A model for small-impact erosion applied to the lunar surface. Journal of Geophysical Research 75, 2655-2661. `doi:10.1029/JB075i014p02655 <https://doi.org/10.1029/JB075i014p02655>`_
.. [#richardson_cratering_2009] Richardson, J.E., 2009. Cratering saturation and equilibrium: A new model looks at an old problem. Icarus 204, 697-715. `doi:10.1016/j.icarus.2009.07.029 <https://doi.org/10.1016/j.icarus.2009.07.029>`_
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#maxwell_simple_1977] Maxwell, D.E., 1977. Simple Z model for cratering, ejection, and the overturned flap, in: Roddy, D.J., Pepin, R.O., Merrill, R.B. (Eds.), Impact and Explosion Cratering: Planetary and Terrestrial Implications. Pergamon Press, New York, pp. 1003-1008. `ADS <https://ui.adsabs.harvard.edu/abs/1977iecp.symp.1003M/abstract>`__
.. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.-H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
.. [#gielis_generic_2003] Gielis, J., 2003. A generic geometric transformation that unifies a wide range of natural and abstract shapes. American Journal of Botany 90, 333-338. `doi:10.3732/ajb.90.3.333 <https://doi.org/10.3732/ajb.90.3.333>`_
.. [#huang_heterogeneous_2017] Huang, Y.-H., Minton, D.A., Hirabayashi, M., Elliott, J.R., Richardson, J.E., Fassett, C.I., Zellner, N.E.B., 2017. Heterogeneous impact transport on the Moon. Journal of Geophysical Research: Planets 122, 1158-1180. `doi:10.1002/2016JE005160 <https://doi.org/10.1002/2016JE005160>`_
.. [#riedel_degradation_2020] Riedel, C., Minton, D.A., Michael, G., Orgel, C., van der Bogert, C.H., Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_

.. toctree::
   :maxdepth: 3
   :hidden:


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()
