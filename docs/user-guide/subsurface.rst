.. _ug-subsurface:

==========
Subsurface
==========

The |Subsurface| component adds per-face vertical stratigraphy tracking to a Cratermaker |Simulation|. Each mesh face maintains a dynamic bottom-to-top column of compositional layers sitting above a semi-infinite basement, backed by a parallel Rust engine and persisted inside ``surface.zarr/ragged_shards/``.

See the :ref:`gal-subsurface` gallery for full pre-rendered examples reproducing Huang et al. (2017) [#huang_heterogeneous_2017]_, Huang et al. (2018) [#huang_no_2018]_, and Hirabayashi et al. (2018) [#hirabayashi_role_2018]_, and :ref:`api-subsurface` for the full API reference.

Enabling Subsurface in a Simulation
===================================

Enable subsurface composition tracking by passing ``subsurface=["composition"]`` to |Simulation|, then register materials and set the initial stratigraphy through ``sim.subsurface.composition`` (a |CompositionModel|):

.. ipython:: python

    import tempfile
    import numpy as np
    import cratermaker as cm

    tmpdir = tempfile.TemporaryDirectory()
    sim = cm.Simulation(
        sim_dir=tmpdir.name,
        surface="hireslocal",
        local_location=(0.0, 0.0),
        local_radius=5e3,
        resolution=250.0,
        do_rays=True,
        subsurface=["composition"],
        seed=92741063,
                overwrite=True,
        save_actions=[],
        quiet=True,
    )

    comp = sim.subsurface.composition
    comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
    comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)

    # Competent anorthosite basement everywhere; 500 m competent basalt on the western half
    comp.set_basement("anorthosite")
    comp.add_initial_layer("basalt", thickness=np.where(sim.surface.face_lon < 0.0, 500.0, 0.0))

    print(sim.subsurface)

Impact Transport, Lateral Motion, and Mixing
============================================

When craters are emplaced, |Subsurface| automatically couples to Cratermaker's morphology and terrain-evolution kernels:

- **Excavation, floor breccia, and ejecta transport**: Excavates cavity columns, homogenizes the floor breccia lens in place, and deposits ejecta using either volume-matched inverted stratigraphy (``"maxwell_z"`` / ``"inverted_stratigraphy"``, default, following Maxwell, 1977 [#maxwell_simple_1977]_, mapping deeper inner-cavity material to distal ejecta and rays within azimuthal sectors, so ejecta stays on the side of the crater it was excavated from) or bulk homogenization (``"well_mixed"``).
- **Native lateral transport**: Diffusive degradation (crater burial, distal ejecta degradation, and subpixel diffusion) and slope collapse record exact net directed edge volume fluxes and transport surface layers laterally between neighboring faces, conserving every material's volume to machine precision.
- **Vertical impact gardening**: Enabled by default via ``comp.set_mixing("poisson", excavation_ratio=0.1, secondary_factor=0.1)``, combining stochastic Gault et al. (1974) [#gault_mixing_1974]_ / Costello et al. (2018) [#costello_mixing_2018]_ Poisson overturning over the subpixel primary crater SFD with a hybrid model combining Costello et al. (2018) [#costello_mixing_2018]_ with a degradation function spatial intensity based on Minton et al. (2019) [#minton_equilibrium_2019]_ for ejecta/ray secondary-crater mixing (:math:`z_{\text{sec}} = \beta_{\text{sec}}\sqrt{2 K_c}`) and Oberbeck (1975) [#oberbeck_role_1975]_ ballistic sedimentation. Set ``comp.set_mixing("none")`` to disable vertical gardening.

Competent vs. Fragmented Regolith
=================================

Every layer carries a ``fragmented_fraction`` in ``[0, 1]`` (``0`` = competent bedrock, ``1`` = fragmented regolith/breccia). Initial basements and layers default to competent bedrock (``fragmented=False``). Material transported by ejecta, floor breccia slumping, diffusive degradation, slope collapse, or overturned by vertical gardening is converted to fragmented regolith (``fragmented_fraction = 1.0``).

Whenever ``subsurface.composition`` is active, ``surface.regolith_thickness`` is automatically synced from ``comp.regolith_thickness()`` (contiguous surface fragmented depth).

.. ipython:: python

    sim.emplace(diameter=2e3, location=(-0.03, 0.0))

    basalt_frac = comp.surface_fraction("basalt", depth=1.0)
    albedo = comp.surface_albedo(depth=1.0)
    regolith = comp.regolith_thickness()

    # Virtual drill core near the contact on the highland side
    core = comp.sample_core(location=(0.03, 0.0), max_depth=20.0)
    print(f"Max local regolith thickness: {regolith.max():.2f} m")
    print(f"Core depths (m):       {np.round(core['depths'], 2)}")
    print(f"Core basalt frac:      {np.round(core['fractions']['basalt'], 3)}")
    print(f"Core fragmented frac:  {np.round(core['fragmented'], 3)}")

    tmpdir.cleanup()

Age-Binned Impact Products (Impact Glass Spherules)
===================================================

Materials registered with ``track_age=True`` store compact sparse age histograms per layer (for example, 50 Ma age bins over 3 Ga as in Huang et al., 2018 [#huang_no_2018]_). Built-in impact-melt and glass production and shock/melt destruction models (using melt scaling from Cintala & Grieve, 1998 [#cintala_scaling_1998]_ and Abramov et al., 2012 [#abramov_differential_2012]_) can be attached with ``set_production()``:

.. code-block:: python

    comp.add_material("regolith", bulk_density=2700.0, albedo=0.20)
    comp.add_material("impact glass", bulk_density=2800.0, albedo=0.15, track_age=True)
    comp.set_basement("regolith")
    comp.set_age_bins(time_start=3000.0, time_end=0.0, bin_width=50.0)
    comp.set_production(
        "impact glass",
        model="huang2018_glass",
        glass_fraction=0.05,
        onset_radius_ratio=10.0,
        shock_radius_ratio=1.5,
    )

    sim.run(time_start=3000.0, time_end=0.0, n_intervals=6)
    dist_10cm = comp.age_distribution("impact glass", depth=0.10, sigma=50.0)

Memory and Performance Tips for Large Age-Tracked Runs
======================================================

Multi-Ga simulations on high-resolution meshes (500k–1M+ faces with 60–85 age bins, such as Blevins et al., 2025a [#blevins_apollo_2025]_, b [#blevins_constraining_2025]_ basin melt age-distribution runs) can accumulate tens of millions of stratigraphic layers. A few configuration choices keep peak RAM and runtime well bounded:

- **Only enable ``track_age=True`` where needed**: Set ``track_age=True`` only on materials whose age histogram you actually need (e.g., generic ``"impact_melt"`` or ``"impact_glass"``). Leave ``track_age=False`` (the default) on named basin melts (e.g., ``"Imbrium_melt"``, ``"Serenitatis_melt"``), since their formation age is already known from the material name and they will incur zero age-bin memory or CPU overhead.
- **Tune layer compression on large meshes**: The default layer cap is ``max_layers_per_face=64`` with ``merge_tolerance=1e-3``. On 500k–1M+ face meshes, tightening compression via ``comp.set_compression(max_layers_per_face=32, merge_tolerance=5e-3)`` caps worst-case RAM while keeping the surface layer intact and preserving upper stratigraphic resolution.
- **Monitor stack memory between intervals**: Call ``comp.memory_bytes() / 1e6`` to inspect the exact in-memory footprint (in MB) of the Rust composition stack during long runs.

Volume Conservation and Persistence
===================================

- **Volume auditing**: Call ``comp.material_volumes(datum=-5000.0, superdomain=True)`` to integrate each column from the current surface elevation down to a fixed datum below the deepest excavation.
- **Visualization**: ``sim.show3d()`` automatically renders ``comp.surface_albedo()`` in grayscale when composition is active, and 2D hillshade overlays accept any surface array directly via ``sim.surface.local.plot(plot_style="hillshade", variable=basalt_frac, variable_name="Basalt Fraction")``. Virtual drill cores, binned transects, and age distributions can be plotted with ``comp.plot_core()``, ``comp.plot_transect()``, and ``comp.plot_age_distribution()``.
- **Cross-sections and slices**: Any |LocalSurface| (or |HiResLocalSurface|) provides :py:meth:`~cratermaker.components.surface.local.LocalSurface.extract_slice` to sample sorted surface variables (such as ``face_elevation`` and ``regolith_thickness``) along an arbitrary azimuth ``bearing`` through the region center, and :py:meth:`~cratermaker.components.surface.local.LocalSurface.plot_cross_section` to draw topographic and regolith/bedrock profiles. When ``subsurface=["composition"]`` is enabled, :py:meth:`~cratermaker.components.subsurface.composition.CompositionModel.plot_cross_section` renders a 2D compositional stratigraphic cross-section directly from virtual drill cores along the slice. For multi-stage comparisons (such as overlapping craters and breccia lenses), pass successive ``extract_slice()`` snapshots to :py:class:`~cratermaker.utils.plotting_utils.CrossSectionPlot` via ``add_regolith_evolution()`` (see :ref:`sphx_glr_auto_examples_06-subsurface_6.3-hirabayashi2018_breccia_lens.py`).
- **Zarr v3 storage**: On ``sim.save()``, composition stacks (material metadata, thicknesses, material fractions, fragmented fractions, and populated age bins) are packed into ``surface.zarr/ragged_shards/subsurface_composition/`` and restored automatically when reloading a simulation with ``reset=False``.

References
==========

.. [#huang_heterogeneous_2017] Huang, Y.-H., Minton, D.A., Hirabayashi, M., Elliott, J.R., Richardson, J.E., Fassett, C.I., Zellner, N.E.B., 2017. Heterogeneous impact transport on the Moon. Journal of Geophysical Research: Planets 122, 1158-1180. `doi:10.1002/2016JE005160 <https://doi.org/10.1002/2016JE005160>`_
.. [#huang_no_2018] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Fassett, C.I., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
.. [#hirabayashi_role_2018] Hirabayashi, M., Howl, B.A., Fassett, C.I., Soderblom, J.M., Minton, D.A., Melosh, H.J., 2018. The Role of Breccia Lenses in Regolith Generation From the Formation of Small, Simple Craters: Application to the Apollo 15 Landing Site. Journal of Geophysical Research: Planets 123, 527-543. `doi:10.1002/2017JE005377 <https://doi.org/10.1002/2017JE005377>`_
.. [#gault_mixing_1974] Gault, D.E., Hörz, F., Brownlee, D.E., Hartung, J.B., 1974. Mixing of the lunar regolith, in: Proceedings of the 5th Lunar Science Conference. pp. 2365-2386. `ADS <https://ui.adsabs.harvard.edu/abs/1974LPSC....5.2365G/abstract>`_
.. [#costello_mixing_2018] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#maxwell_simple_1977] Maxwell, D.E., 1977. Simple Z model for cratering, ejection, and the overturned flap, in: Roddy, D.J., Pepin, R.O., Merrill, R.B. (Eds.), Impact and Explosion Cratering: Planetary and Terrestrial Implications. Pergamon Press, New York, pp. 1003-1008. `ADS <https://ui.adsabs.harvard.edu/abs/1977iecp.symp.1003M/abstract>`__
.. [#oberbeck_role_1975] Oberbeck, V.R., 1975. The role of ballistic erosion and sedimentation in lunar stratigraphy. Reviews of Geophysics and Space Physics 13, 337-362. `doi:10.1029/RG013i002p00337 <https://doi.org/10.1029/RG013i002p00337>`_
.. [#cintala_scaling_1998] Cintala, M.J., Grieve, R.A.F., 1998. Scaling impact-melt and crater dimensions: Implications for the lunar cratering record. Meteoritics & Planetary Science 33, 889-912. `doi:10.1111/j.1945-5100.1998.tb01695.x <https://doi.org/10.1111/j.1945-5100.1998.tb01695.x>`_
.. [#abramov_differential_2012] Abramov, O., Wong, S.M., Kring, D.A., 2012. Differential melt scaling for oblique impacts on terrestrial planets. Icarus 218, 906-916. `doi:10.1016/j.icarus.2011.12.022 <https://doi.org/10.1016/j.icarus.2011.12.022>`_
.. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
.. [#blevins_constraining_2025] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Constraining the Source Craters of Apollo Impact Melts. Journal of Geophysical Research: Planets 130, e2025JE009137. `doi:10.1029/2025JE009137 <https://doi.org/10.1029/2025JE009137>`_
