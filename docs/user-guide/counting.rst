.. currentmodule:: cratermaker

.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()


.. image:: ../_images/counting_icon_light.svg
    :alt: Counting
    :align: center
    :width: 300px
    :class: only-light

.. image:: ../_images/counting_icon_dark.svg
    :alt: Counting
    :align: center
    :width: 300px
    :class: only-dark

.. _ug-counting:

Counting
========

The :py:class:`~cratermaker.components.counting.Counting` component tracks craters emplaced onto a surface, evaluates which craters remain recognizable over the course of a landscape evolution run, and provides fast, full-profile topographic morphometry measurements. During simulation runs, :py:meth:`~cratermaker.components.counting.Counting.tally` measures topographic rim crests and floor depths in parallel in Rust, :py:meth:`~cratermaker.components.counting.depthcount.DepthCount.measure_degradation_state` evaluates the diffusive degradation state of individual craters, and :py:meth:`~cratermaker.components.counting.Counting.measure_morphometry` fits the complete suite of axisymmetric and 3-D crater morphometric parameters directly from surface topography.

Tracking emplaced and observed craters
--------------------------------------

:py:class:`~cratermaker.components.counting.Counting` maintains two collections primarily used within a :ref:`Simulation <ug-simulation>`:

- :py:attr:`~cratermaker.components.counting.Counting.emplaced`: a list of all craters emplaced onto the surface *during the current run interval*.
- :py:attr:`~cratermaker.components.counting.Counting.observed`: a dictionary of all currently recognizable craters on the surface, keyed by each crater's unique 64-bit integer ``id``.

When a crater is emplaced and its buffered rim region (:math:`1.5\,R`) spans at least 100 mesh faces (:math:`D \gtrsim 7.5\,\text{pix}`), its ``id`` is recorded in the variable-length ``crater_id`` ragged face dataset on the surface. Smaller older craters whose tagged footprints are completely overwritten inside a newly emplaced crater's rim (:math:`r \le R`) are removed immediately ("cookie-cutting"). Periodically during emplacement—and whenever subpixel diffusive degradation is applied—:py:meth:`~cratermaker.components.counting.Counting.tally` evaluates all observed craters in parallel in Rust and removes any crater whose estimated degradation state :math:`K` reaches or exceeds its visibility threshold :math:`K_v`.

Reading saved craters
---------------------

The observed and emplaced craters of each saved interval are kept in a sharded Apache Parquet store (``data/craters.parquet``), described by its ``cratermaker_counting_index.json`` manifest. The observed craters are stored as a keyframe followed by the changes of each interval, so the files cannot be read as crater lists on their own. :py:meth:`~cratermaker.components.counting.Counting.to_dataframe` reads them into a data frame (``pandas``, ``polars`` or ``pyarrow``) without making Crater objects, one row per crater and interval, with the interval's time variables as ``interval_time``, ``interval_elapsed_time`` and so on:

.. code-block:: python

    sim = cratermaker.Simulation.load("my_simulation")
    catalog = sim.counting.to_dataframe("emplaced")  # every crater of the simulation
    surface_now = sim.counting.to_dataframe("observed", interval=-1, columns=["diameter", "longitude", "latitude"])
    history = sim.counting.to_dataframe("observed", backend="polars")  # the observed craters of all intervals

When a simulation is loaded, its observed craters are made from the saved columns directly, and its emplaced craters only when :py:attr:`~cratermaker.components.counting.Counting.emplaced` is first used.

Depth-based degradation and visibility (``depthcount``)
-------------------------------------------------------

The default counting component (:py:class:`~cratermaker.components.counting.depthcount.DepthCount`, registered as ``"depthcount"``) implements the diffusive degradation and visibility framework of Minton et al. (2019) [#minton_equilibrium_2019]_ and Riedel et al. (2020) [#riedel_degradation_2020]_, calibrated for Cratermaker's ``basicmoon`` and ``realmoon`` morphology models:

1. **Rim-to-floor depth measurement**: For each observed crater, a robust reference plane (iteratively reweighted least squares with Tukey's biweight and closed-form two-ring :math:`r^{-3}` distal-ejecta taring) is fitted on an exterior annulus (:math:`2.0\,R`–:math:`2.6\,R`) outside the cavity and proximal rim so the datum matches the pre-impact surface without rim or ejecta bias. The elevations of the surviving tagged faces relative to this plane are averaged on a polar grid about the crater center, out to :math:`1.5\,R`. The rim crest at each bearing is the first high point reached climbing out of the crater, as in the morphometry of fresh lunar craters: going outward from :math:`0.7` of the typical crest radius, the first point at least :math:`0.6` of the way from the floor to the typical crest height that is also the highest point over the next :math:`0.1` of the radius (so terraces are passed over). The logarithm of the crest radius is fitted robustly by a Fourier series up to wavenumber 8, so that bearings where the crest strays from the outline (a younger crater on the rim) are dropped. The measured radius is the geometric mean of the fitted crest, so it follows the rim as it moves outward when the crater degrades (to about :math:`1.4\,R`, as far as the crater's tags reach). The rim height is sampled at each bearing's detected crest, and the floor elevation is the lowest point of the radially smoothed inner profile within half the crest radius, below any central peak or peak ring. The measured depth-to-diameter is the rim-to-floor depth over the measured diameter.
2. **Degradation state proxy** (:py:meth:`~cratermaker.components.counting.depthcount.DepthCount.measure_degradation_state`): Using the ratio of measured depth-to-diameter to the crater's initial depth-to-diameter, :math:`d / d_0`, the diffusive degradation state :math:`K` (in :math:`\text{m}^2`, with :math:`r` the radius the crater formed at, since diffusion scales with it) is estimated by inverting

   .. math::

       \frac{d}{d_0} = \left(\frac{a(D)}{K / r^2 + a(D)}\right)^{p_0},

   where :math:`p_0` is a calibrated universal exponent and :math:`a(D)` is a continuous piecewise function of target-scaled crater diameter across the simple (:math:`114\text{ m} \le D \le 14.4\text{ km}` on the Moon, scaled by target transition diameter on other bodies) and non-simple (:math:`14.4\text{ km} \le D \le 650\text{ km}` lunar-equivalent) morphology regimes.
3. **Visibility function** (:py:meth:`~cratermaker.components.counting.depthcount.DepthCount.visibility_function`): A crater is removed from ``observed`` once :math:`K \ge K_v`. By default, :math:`K_v` is evaluated directly from the calibrated :math:`K(d/d_0, D)` relation at the recognition cutoff: simple craters become unrecognizable when their measured depth-to-diameter reaches :math:`(d/D)_{\text{cutoff}} = 0.025` (a provisional value, half that of Minton et al., 2019 [#minton_equilibrium_2019]_, pending a calibration against human crater counts), naturally capturing both the shallower initial depths of small simple craters (:math:`K_v / r^2 \approx 0.15` below :math:`114\text{ m}`, rising to :math:`0.21` at :math:`1\text{ km}` and :math:`0.24` at :math:`5\text{ km}`) and per-crater Monte Carlo depth scatter. Above :math:`D_{\text{tr}} = 14.4\text{ km}`, non-simple craters and basins—whose fresh :math:`d/D` falls below :math:`0.025` due to collapse and relaxation—transition continuously to a fractional relief retention cutoff. Passing an explicit ``Kv1`` uses the power-law form :math:`K_v = K_{v,1} r^\gamma`.


Measuring crater morphometry (``measure_morphometry``)
------------------------------------------------------

:py:meth:`~cratermaker.components.counting.Counting.measure_morphometry` (also exposed directly on :py:meth:`Simulation.measure_morphometry() <cratermaker.core.simulation.Simulation.measure_morphometry>`, :py:meth:`Surface.measure_morphometry() <cratermaker.components.surface.Surface.measure_morphometry>`, :py:meth:`LocalSurface.measure_morphometry() <cratermaker.components.surface.LocalSurface.measure_morphometry>`, and :py:meth:`Crater.measure_morphometry() <cratermaker.components.crater.Crater.measure_morphometry>`) provides unified topographic morphometry in two tiers:

- **Comprehensive profile fit (``fast=False``, default)**: Fits the complete suite of axisymmetric and 3-D crater morphometric parameters and :math:`1\sigma` uncertainties directly in Rust without requiring an external fitting package: ``diameter``, ``radius``, ``rim_height``, ``rim_width``, ``floor_elevation``, ``floor_radius``, ``wall_curvature``, ``floor_blend``, ``frac_ejrim``, ``ejprofile``, ``depth``, ``depth_to_diameter``, ``peak_height``, ``peak_width``, ``peak_ring_radius``, ``floor_tilt``, ``floor_tilt_bearing``, ``scarp_radius``, ``scarp_height``, and ``scarp_width`` (each paired with a ``*_std`` uncertainty), plus ``rms_misfit``, ``rms_misfit_rel``, ``reference_plane``, ``plane_rms``, and radial profile arrays (``radial_bins``, ``binned_elevation``, ``binned_std``, ``fitted_profile``).
- **Fast rim-and-floor mode (``fast=True``)**: Runs only the exterior-annulus reference plane and Fourier rim/floor detector used by :py:meth:`~cratermaker.components.counting.Counting.tally` and ``Crater.measured_rim_height`` / ``measured_floor_elevation`` / ``measured_depth_to_diameter``, populating ``diameter``, ``radius``, ``rim_height``, ``floor_elevation``, ``depth``, ``depth_to_diameter``, and ``reference_plane`` in tens of microseconds per crater while setting unfitted profile-shape parameters and uncertainties to ``NaN`` and radial profile arrays to empty arrays.
- **Unbiased exterior reference plane & rim warping**: Fits a robust Tukey-biweight plane on an exterior annulus (:math:`2.4\,R`–:math:`3.0\,R` by default, adapting automatically on smaller regions) while jointly accounting for residual distal ejecta thickness so the vertical datum is never biased upward by the crater's rim or proximal ejecta. Azimuthal rim-outline warping (:math:`R_{\text{geom}} / R_{\text{crest}}(\theta)`) eliminates crest smearing on lobate or polygonal rims, and :math:`>4.5\sigma` azimuthal outlier filtering rejects pits from smaller superposed craters.
- **Two execution modes**:

  1. **Saved emplaced or observed catalog (Mode 1)**: When ``save_emplaced=True`` (the default on |Simulation|), calling ``sim.measure_morphometry()`` with no arguments evaluates all saved emplaced craters in parallel in Rust using their surviving ``crater_id`` face tags and initial morphometry guesses, returning a :py:class:`~cratermaker.components.counting.MeasuredMorphometryBatch` (a ``list`` subclass with ``.to_dataframe()``, ``.to_xarray()``, and ``.by_id()`` helpers). Passing an integer ``crater_id`` returns a single :py:class:`~cratermaker.components.counting.MeasuredMorphometry`.
  2. **Explicit crater probe (Mode 2)**: Passing any |Crater| object (or sequence of craters) to ``sim.measure_morphometry(crater)``, ``surface.measure_morphometry(crater)``, ``region.measure_morphometry(crater)``, or ``crater.measure_morphometry()`` uses that crater's center ``location`` and initial parameter estimates (falling back to nominal scaling relations if only ``diameter`` and ``location`` are given), enabling direct measurement on synthetic surfaces or imported spacecraft DEMs (:py:class:`~cratermaker.components.surface.datasurface.DataSurface`).

.. code-block:: python

    from cratermaker import Crater, Simulation

    sim = Simulation(surface="hireslocal", local_radius=3000.0, resolution=8.0)
    crater = sim.emplace(diameter=1000.0, location=(0.0, 0.0))[0]

    # Mode 1: batch-measure all emplaced craters using saved crater_id tags
    batch = sim.measure_morphometry()
    df = batch.to_dataframe()

    # Mode 2: measure using an explicit Crater object (attribute or dict access)
    probe = Crater(diameter=1000.0, location=(0.0, 0.0))
    fit = sim.surface.measure_morphometry(probe)
    print(f"Rim height: {fit.rim_height:.2f} ± {fit.rim_height_std:.2f} m")
    print(f"Depth:      {fit['depth']:.2f} ± {fit['depth_std']:.2f} m")
    fit.plot(plotfile="measured_profile.png", initial_crater=crater)


More Counting examples
----------------------

See more examples at :ref:`gal-counting`.

References
----------

.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#riedel_degradation_2020] Riedel, C., Minton, D.A., Michael, G., Orgel, C., van der Bogert, C.H., Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()
