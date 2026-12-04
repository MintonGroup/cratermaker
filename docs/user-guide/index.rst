.. currentmodule:: cratermaker

.. _user-guide:

##########
User Guide
##########

Cratermaker is organized around a central :ref:`Simulation <ug-simulation>` driver that coordinates modular planetary cratering components. Every component can be configured through ``Simulation(...)`` or instantiated standalone directly (e.g., ``Target("Mars")``, ``Surface("hireslocal", ...)``).

.. warning::

    Many of Cratermaker's default model parameters—including crater morphology, ejecta blanket scaling, diffusive degradation, and crater counting—are calibrated with **lunar data** and may not be accurate on other planetary bodies without body-specific adjustments.

Getting Started
===============

.. grid:: 1 1 2 2
    :gutter: 2

    .. grid-item-card:: Simulation
        :img-top: ../_images/full_simulation.png
        :class-img-top: dark-light
        :link: simulation
        :link-type: doc

        Run cratered landscape evolution simulations, manage intervals, save actions, and Quasi Monte Carlo runs.

    .. grid-item-card:: Default Behavior
        :img-top: ../_images/cards/defaults_card_light.png
        :class-img-top: only-light
        :class-item: only-light
        :link: defaults
        :link-type: doc

        Summary of default models and target-dependent selections across all Cratermaker components.

    .. grid-item-card:: Default Behavior
        :img-top: ../_images/cards/defaults_card_dark.png
        :class-img-top: only-dark
        :class-item: only-dark
        :link: defaults
        :link-type: doc

        Summary of default models and target-dependent selections across all Cratermaker components.

    .. grid-item-card:: Exporting & Visualization
        :img-top: ../_images/cards/visualizing_card.png
        :class-img-top: dark-light
        :link: visualizing
        :link-type: doc

        Interactive 3D viewing (``show3d``), 2D hillshade plotting, and exporting to VTK, GeoTIFF, SCC, and GeoPackage.

    .. grid-item-card:: Command-Line Interface
        :img-top: ../_images/cards/cli_card.png
        :class-img-top: dark-light
        :link: cli
        :link-type: doc

        Inspect simulations, launch 3D/2D viewers, and migrate legacy NetCDF runs with the ``cratermaker`` CLI.

Core Modeling Components
========================

.. grid:: 1 1 2 3
    :gutter: 2

    .. grid-item-card:: Surface
        :img-top: ../_images/cards/surface_card.png
        :class-img-top: dark-light
        :link: surface
        :link-type: doc

        Spherical and high-resolution local meshes, topography, and Zarr v3 storage.

    .. grid-item-card:: Morphology
        :img-top: ../_images/cards/morphology_card.png
        :class-img-top: dark-light
        :link: morphology
        :link-type: doc

        3D crater geometry, ejecta blankets, rays, diffusive degradation, and slope collapse.

    .. grid-item-card:: Production & Chronology
        :img-top: ../_images/cards/production_card_light.png
        :class-img-top: only-light
        :class-item: only-light
        :link: production
        :link-type: doc

        Inner and outer solar system production functions, chronologies, and Quasi Monte Carlo sampling.

    .. grid-item-card:: Production & Chronology
        :img-top: ../_images/cards/production_card_dark.png
        :class-img-top: only-dark
        :class-item: only-dark
        :link: production
        :link-type: doc

        Inner and outer solar system production functions, chronologies, and Quasi Monte Carlo sampling.

    .. grid-item-card:: Subsurface
        :img-top: ../_images/cards/subsurface_card.png
        :class-img-top: dark-light
        :link: subsurface
        :link-type: doc

        Per-face vertical stratigraphy, lithological mixing, regolith fragmentation, and age-binned impact products.

    .. grid-item-card:: Counting
        :img-top: ../_images/cards/counting_card_light.png
        :class-img-top: only-light
        :class-item: only-light
        :link: counting
        :link-type: doc

        Simulated crater counting, degradation visibility cutoffs, and Parquet / SCC output.

    .. grid-item-card:: Counting
        :img-top: ../_images/cards/counting_card_dark.png
        :class-img-top: only-dark
        :class-item: only-dark
        :link: counting
        :link-type: doc

        Simulated crater counting, degradation visibility cutoffs, and Parquet / SCC output.

Physical & Data Components
==========================

.. grid:: 1 1 2 4
    :gutter: 2

    .. grid-item-card:: Target
        :img-top: ../_images/cards/target_card.png
        :class-img-top: dark-light
        :link: target
        :link-type: doc

        Target body radius, mass, gravity, and material catalogue.

    .. grid-item-card:: Projectile
        :img-top: ../_images/cards/projectile_card_light.png
        :class-img-top: only-light
        :class-item: only-light
        :link: projectile
        :link-type: doc

        Asteroid, comet, and generic impactor velocity and density models.

    .. grid-item-card:: Projectile
        :img-top: ../_images/cards/projectile_card_dark.png
        :class-img-top: only-dark
        :class-item: only-dark
        :link: projectile
        :link-type: doc

        Asteroid, comet, and generic impactor velocity and density models.

    .. grid-item-card:: Scaling
        :img-top: ../_images/cards/scaling_card_light.png
        :class-img-top: only-light
        :class-item: only-light
        :link: scaling
        :link-type: doc

        Projectile-to-transient and transient-to-final crater scaling laws.

    .. grid-item-card:: Scaling
        :img-top: ../_images/cards/scaling_card_dark.png
        :class-img-top: only-dark
        :class-item: only-dark
        :link: scaling
        :link-type: doc

        Projectile-to-transient and transient-to-final crater scaling laws.

    .. grid-item-card:: Crater
        :img-top: ../_images/cards/crater_card.png
        :class-img-top: dark-light
        :link: crater
        :link-type: doc

        Data model for individual craters, projectiles, and QMC constraints.

.. toctree::
   :maxdepth: 2
   :hidden:

   simulation
   defaults
   visualizing
   cli
   surface
   morphology
   production
   subsurface
   counting
   target
   projectile
   scaling
   crater
