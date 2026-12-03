.. _ug-subsurface:

==========
Subsurface
==========

The |Subsurface| component adds per-face vertical stratigraphy tracking to a Cratermaker |Simulation|. Each mesh face maintains a dynamic bottom-to-top column of compositional layers sitting above a semi-infinite basement, backed by a parallel Rust engine and persisted inside ``surface.zarr/ragged_shards/``.

See the :ref:`gal-subsurface` gallery for full pre-rendered examples reproducing Huang et al. (2017) and Huang et al. (2018), and :ref:`api-subsurface` for the full API reference.

Enabling Subsurface in a Simulation
===================================

Enable subsurface composition tracking by passing ``subsurface=["composition"]`` to |Simulation|, then register materials and set the initial stratigraphy through ``sim.subsurface.composition`` (a |CompositionModel|):

.. ipython:: python

    import tempfile
    import numpy as np
    import cratermaker as cm

    tmpdir = tempfile.TemporaryDirectory()
    sim = cm.Simulation(
        simdir=tmpdir.name,
        surface="hireslocal",
        local_location=(0.0, 0.0),
        local_radius=5e3,
        pix=250.0,
        dorays=True,
        subsurface=["composition"],
        rng_seed=42,
        ask_overwrite=False,
        reset=True,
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

- **Excavation, floor breccia, and ejecta transport**: Excavates cavity columns, homogenizes the floor breccia lens in place, and deposits ejecta using either volume-matched inverted stratigraphy (``"maxwell_z"`` / ``"inverted_stratigraphy"``, default, mapping deeper inner-cavity material to distal ejecta and rays) or bulk homogenization (``"well_mixed"``).
- **Native lateral transport**: Diffusive degradation (crater burial, distal ejecta degradation, and subpixel diffusion) and slope collapse record exact net directed edge volume fluxes and transport surface layers laterally between neighboring faces, conserving every material's volume to machine precision.
- **Vertical impact gardening**: Enabled by default via ``comp.set_mixing("poisson", excavation_ratio=0.1, secondary_factor=0.1)``, combining stochastic Gault (1974) / Costello et al. (2018) Poisson overturning over the subpixel primary crater SFD with Minton et al. (2019) ejecta/ray secondary-crater mixing ($z_{\text{sec}} = \beta_{\text{sec}}\sqrt{2 K_c}$). Set ``comp.set_mixing("none")`` to disable vertical gardening.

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

Materials registered with ``track_age=True`` store compact sparse age histograms per layer (for example, 50 Ma age bins over 3 Ga as in Huang et al., 2018). Built-in production and shock/melt destruction models can be attached with ``set_production()``:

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

    sim.run(time_start=3000.0, time_end=0.0, ninterval=6)
    dist_10cm = comp.age_distribution("impact glass", depth=0.10, sigma=50.0)

Memory and Performance Tips for Large Age-Tracked Runs
======================================================

Multi-Ga simulations on high-resolution meshes (500k–1M+ faces with 60–85 age bins, such as Blevins et al., 2025a,b basin melt age-distribution runs) can accumulate tens of millions of stratigraphic layers. A few configuration choices keep peak RAM and runtime well bounded:

- **Only enable ``track_age=True`` where needed**: Set ``track_age=True`` only on materials whose age histogram you actually need (e.g., generic ``"impact_melt"`` or ``"impact_glass"``). Leave ``track_age=False`` (the default) on named basin melts (e.g., ``"Imbrium_melt"``, ``"Serenitatis_melt"``), since their formation age is already known from the material name and they will incur zero age-bin memory or CPU overhead.
- **Tune layer compression on large meshes**: The default layer cap is ``max_layers_per_face=64`` with ``merge_tolerance=1e-3``. On 500k–1M+ face meshes, tightening compression via ``comp.set_compression(max_layers_per_face=32, merge_tolerance=5e-3)`` caps worst-case RAM while keeping the surface layer intact and preserving upper stratigraphic resolution.
- **Monitor stack memory between intervals**: Call ``comp.memory_bytes() / 1e6`` to inspect the exact in-memory footprint (in MB) of the Rust composition stack during long runs.

Volume Conservation and Persistence
===================================

- **Volume auditing**: Call ``comp.material_volumes(datum=-5000.0, superdomain=True)`` to integrate each column from the current surface elevation down to a fixed datum below the deepest excavation.
- **Visualization**: ``sim.show3d()`` automatically renders ``comp.surface_albedo()`` in grayscale when composition is active, and 2D hillshade overlays accept any surface array directly via ``sim.surface.local.plot(plot_style="hillshade", variable=basalt_frac, variable_name="Basalt Fraction")``.
- **Zarr v3 storage**: On ``sim.save()``, composition stacks (material metadata, thicknesses, material fractions, fragmented fractions, and populated age bins) are packed into ``surface.zarr/ragged_shards/subsurface_composition/`` and restored automatically when reloading a simulation with ``reset=False``.
