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

The :py:class:`~cratermaker.components.counting.Counting` component tracks craters emplaced onto a surface and evaluates which craters remain recognizable over the course of a landscape evolution run. During simulation runs, :py:meth:`~cratermaker.components.counting.Counting.tally` measures topographic rim crests and floor depths in parallel in Rust, while :py:meth:`~cratermaker.components.counting.depthcount.DepthCount.measure_degradation_state` evaluates the diffusive degradation state of individual craters.

Tracking emplaced and observed craters
--------------------------------------

:py:class:`~cratermaker.components.counting.Counting` maintains two collections primarily used within a :ref:`Simulation <ug-simulation>`:

- :py:attr:`~cratermaker.components.counting.Counting.emplaced`: a list of all craters emplaced onto the surface *during the current run interval*.
- :py:attr:`~cratermaker.components.counting.Counting.observed`: a dictionary of all currently recognizable craters on the surface, keyed by each crater's unique 64-bit integer ``id``.

When a crater is emplaced and its buffered rim region (:math:`1.5\,R`) spans at least 100 mesh faces (:math:`D \gtrsim 7.5\,\text{pix}`), its ``id`` is recorded in the variable-length ``crater_id`` ragged face dataset on the surface. Smaller older craters whose tagged footprints are completely overwritten inside a newly emplaced crater's rim (:math:`r \le R`) are removed immediately ("cookie-cutting"). Periodically during emplacement—and whenever subpixel diffusive degradation is applied—:py:meth:`~cratermaker.components.counting.Counting.tally` evaluates all observed craters in parallel in Rust and removes any crater whose estimated degradation state :math:`K` reaches or exceeds its visibility threshold :math:`K_v`.

Depth-based degradation and visibility (``depthcount``)
-------------------------------------------------------

The default counting component (:py:class:`~cratermaker.components.counting.depthcount.DepthCount`, registered as ``"depthcount"``) implements the diffusive degradation and visibility framework of Minton et al. (2019) [#minton2019]_ and Riedel et al. (2020) [#riedel2020]_, calibrated for Cratermaker's ``basicmoon`` and ``realmoon`` morphology models:

1. **Rim-to-floor depth measurement**: For each observed crater, a robust reference plane (iteratively reweighted least squares with Tukey's biweight) is fitted to mesh faces within one crater diameter (:math:`2R`) of the crater center, matching the reference plane used during crater formation. The elevations of the surviving tagged faces relative to this plane are averaged on a polar grid about the crater center, out to :math:`1.5\,R`. The rim crest at each bearing is the first high point reached climbing out of the crater, as in the morphometry of fresh lunar craters: going outward from :math:`0.7` of the typical crest radius, the first point at least :math:`0.6` of the way from the floor to the typical crest height that is also the highest point over the next :math:`0.1` of the radius (so terraces are passed over). The logarithm of the crest radius is fitted robustly by a Fourier series up to wavenumber 8, so that bearings where the crest strays from the outline (a younger crater on the rim) are dropped. The measured radius is the geometric mean of the fitted crest, so it follows the rim as it moves outward when the crater degrades (to about :math:`1.4\,R`, as far as the crater's tags reach). The rim height is the mean profile at the crest, and the floor elevation is the lowest point of the mean profile within half the crest radius, below any central peak or peak ring. The measured depth-to-diameter is the rim-to-floor depth over the measured diameter.
2. **Degradation state proxy** (:py:meth:`~cratermaker.components.counting.depthcount.DepthCount.measure_degradation_state`): Using the ratio of measured depth-to-diameter to the crater's initial depth-to-diameter, :math:`d / d_0`, the diffusive degradation state :math:`K` (in :math:`\text{m}^2`, with :math:`r` the radius the crater formed at, since diffusion scales with it) is estimated by inverting

   .. math::

       \frac{d}{d_0} = \left(\frac{a(D)}{K / r^2 + a(D)}\right)^{p_0},

   where :math:`p_0` is a calibrated universal exponent and :math:`a(D)` is a continuous piecewise function of target-scaled crater diameter across the simple (:math:`114\text{ m} \le D \le 14.4\text{ km}` on the Moon, scaled by target transition diameter on other bodies) and non-simple (:math:`14.4\text{ km} \le D \le 650\text{ km}` lunar-equivalent) morphology regimes.
3. **Visibility function** (:py:meth:`~cratermaker.components.counting.depthcount.DepthCount.visibility_function`): A crater is removed from ``observed`` once :math:`K \ge K_v`. By default, :math:`K_v` is evaluated directly from the calibrated :math:`K(d/d_0, D)` relation at the recognition cutoff: simple craters become unrecognizable when their measured depth-to-diameter reaches :math:`(d/D)_{\text{cutoff}} = 0.025` (a provisional value, half that of Minton et al., 2019 [#minton2019]_, pending a calibration against human crater counts), naturally capturing both the shallower initial depths of small simple craters (:math:`K_v / r^2 \approx 0.16` below :math:`114\text{ m}`, rising to :math:`0.22` at :math:`1\text{ km}` and :math:`0.24` at :math:`5\text{ km}`) and per-crater Monte Carlo depth scatter. Above :math:`D_{\text{tr}} = 14.4\text{ km}`, non-simple craters and basins—whose fresh :math:`d/D` falls below :math:`0.025` due to collapse and relaxation—transition continuously to a fractional relief retention cutoff. Passing an explicit ``Kv1`` uses the power-law form :math:`K_v = K_{v,1} r^\gamma`.


More Counting examples
----------------------

See more examples at :ref:`gal-counting`.

References
----------

.. [#minton2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#riedel2020] Riedel, C., Minton, D.A., Michael, G., Orgel, C., van der Bogert, C.H., Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()
