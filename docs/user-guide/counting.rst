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

The :py:class:`~cratermaker.components.counting.Counting` component tracks craters emplaced onto a surface and evaluates which craters remain recognizable over the course of a landscape evolution run. Automated rim fitting (measuring shifted diameters and centers directly from topography) is currently under active development; :py:meth:`~cratermaker.components.counting.Counting.fit_crater` and :py:meth:`~cratermaker.components.counting.Counting.score_rim` remain available as helper interfaces.

Tracking emplaced and observed craters
--------------------------------------

:py:class:`~cratermaker.components.counting.Counting` maintains two collections primarily used within a :ref:`Simulation <ug-simulation>`:

- :py:attr:`~cratermaker.components.counting.Counting.emplaced`: a list of all craters emplaced onto the surface *during the current run interval*.
- :py:attr:`~cratermaker.components.counting.Counting.observed`: a dictionary of all currently recognizable craters on the surface, keyed by each crater's unique 64-bit integer ``id``.

When a crater is emplaced and its buffered rim region ($1.5\,R$) spans at least 100 mesh faces ($D \gtrsim 7.5\,\text{pix}$), its ``id`` is recorded in the multi-layer ``crater_id`` face array on the surface. Smaller older craters whose tagged footprints are completely overwritten inside a newly emplaced crater's rim ($r \le R$) are removed immediately ("cookie-cutting"). Periodically during emplacement—and whenever subpixel diffusive degradation is applied—:py:meth:`~cratermaker.components.counting.Counting.tally` evaluates all observed craters in parallel in Rust and removes any crater whose estimated degradation state $K$ reaches or exceeds its visibility threshold $K_v$.

Depth-based degradation and visibility (``depthcount``)
-------------------------------------------------------

The default counting component (:py:class:`~cratermaker.components.counting.depthcount.DepthCount`, registered as ``"depthcount"``) implements the diffusive degradation and visibility framework of Minton et al. (2019) [#]_ and Riedel et al. (2020) [#]_, calibrated for Cratermaker's ``basicmoon`` and ``realmoon`` morphology models:

1. **Rim-to-floor depth measurement**: For each observed crater, a robust reference plane (iteratively reweighted least squares with Tukey's biweight) is fitted to mesh faces within one crater diameter ($2R$) of the crater center, matching the reference plane used during crater formation. Relative to this desloped surface, the rim height is measured on surviving tagged faces as the median across 12 azimuthal sectors of each sector's 90th-percentile crest elevation in $[0.90\,R, 1.25\,R]$. Floor elevation is measured as the 25th percentile inside $0.20\,R$ for simple craters and the 20th percentile inside $0.52\,R$ for transitional, complex, peak-ring, and multiring craters (avoiding central peaks, peak rings, and floor hummocks).
2. **Degradation state proxy** (:py:meth:`~cratermaker.components.counting.depthcount.DepthCount.measure_degradation_state`): Using the ratio of measured depth-to-diameter to the crater's initial depth-to-diameter, $d / d_0$, the diffusive degradation state $K$ (in $\text{m}^2$) is estimated by inverting

   .. math::

       \frac{d}{d_0} = \left(\frac{a(D)}{K / r^2 + a(D)}\right)^{p_0},

   where $p_0$ is a calibrated universal exponent and $a(D)$ is a continuous piecewise function of crater diameter across the simple ($114\text{ m} \le D \le 14.4\text{ km}$) and non-simple ($14.4\text{ km} \le D \le 650\text{ km}$) morphology regimes.
3. **Visibility function** (:py:meth:`~cratermaker.components.counting.depthcount.DepthCount.visibility_function`): A crater is removed from ``observed`` once $K \ge K_v$. By default, $K_v$ is evaluated directly from the calibrated $K(d/d_0, D)$ relation at the recognition cutoff: simple craters become unrecognizable when their depth-to-diameter reaches $(d/D)_{\text{cutoff}} = 0.050$ (Minton et al., 2019), naturally capturing both the shallower initial depths of small simple craters ($K_v / r^2 \approx 0.11$ below $100\text{ m}$, rising to $0.156$ at $1\text{ km}$ and $0.173$ at $5\text{ km}$) and per-crater Monte Carlo depth scatter. Above $D_{\text{tr}} = 14.4\text{ km}$, non-simple craters and basins—whose fresh $d/D$ falls below $0.050$ due to collapse and relaxation—transition continuously to a fractional relief retention cutoff. Passing an explicit ``Kv1`` uses the power-law form $K_v = K_{v,1} r^\gamma$.


More Counting examples
----------------------

See more examples at :ref:`gal-counting`.

References
----------

.. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#] Riedel, C., Minton, D.A., Michael, G., Orgel, C., Bogert, C.H. van der, Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()
