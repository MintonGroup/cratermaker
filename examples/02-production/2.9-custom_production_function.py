r"""
Define a custom production function
=====================================

.. rubric:: By David Minton

This example shows how to add your own production function to Cratermaker and use it in a simulation. A production function
gives the cumulative number of craters per m² larger than a diameter (in m) that form between two times (in My before
present). To write one, derive a class from :py:class:`~cratermaker.components.production.Production` and define either

* ``_function(diameter, time_start, time_end)``, the number of craters larger than ``diameter`` formed between ``time_start``
  and ``time_end``, which can describe any production function, including one whose size distribution changes with time; or
* ``_csfd(diameter)`` and ``_chronology(time_start, time_end)``, for a production function whose size distribution does not
  change with time: the number formed in the last 1 My, and the number formed between the two times relative to the last
  1 My. You can also derive from one of the built-in production functions and replace just one of these.

Then register a name for the class with ``@Production.register("name")``, and the name can be used anywhere a production
function is chosen, such as ``Simulation(production="name")``. The methods are called after the inputs have been validated,
and their arguments are NumPy arrays (or floats) that broadcast against each other. Everything else, including sampling
crater populations, converting crater densities to ages and back, and running simulations, comes from the base class.

Here we test a hypothesis about the early bombardment of the Moon. Nesvorný et al. (2023) [#nesvorny_early_2023]_ modeled the impacts of the
planetesimals left over from the formation of the terrestrial planets and of asteroids. They give the number of craters per
10⁶ km² on a surface of age :math:`T` (in My) larger than 1 km (their Eq. 6) and larger than 20 km (their Eq. 5) in the same
form,

.. math::

    N(T) = a \exp\left[-\left(\frac{t}{6\ \mathrm{My}}\right)^{0.45}\right]
         + b \exp\left[-\left(\frac{t}{65\ \mathrm{My}}\right)^{0.6}\right] + c\,T,

where :math:`t = 4570 - T` is the time since the formation of the Solar System. The first term stands for the leftover
planetesimals, the second for early asteroids, and the third for asteroids at the present rate. The coefficients are

=============================  =======================  ===============================
Term                           Larger than 1 km         Larger than 20 km
=============================  =======================  ===============================
:math:`a` (planetesimals)      :math:`9.4\times10^7`    :math:`6.7\times10^4`
:math:`b` (early asteroids)    :math:`5.6\times10^4`    :math:`40`
:math:`c` (asteroids)          :math:`1.0` My⁻¹         :math:`1.7\times10^{-3}` My⁻¹
=============================  =======================  ===============================

The ratio of the two columns is about 1400 for the first two terms and about 590 for the third, so the size distribution of
the craters changes with time: the early bombardment made relatively more small craters than the impacts of the last 3 Gy.
No single size distribution matches both equations, so this production function is not the product of a size distribution
and a chronology. We give each term its own power law in diameter through its values at 1 and 20 km, and define
``_function`` directly. Since the power laws only join the two calibrations, the model is meant for craters of about 1 to
20 km.

Below, we compare our production function with the two built-in lunar chronologies, Neukum et al. (2001) [#neukum_cratering_2001]_ and
Robbins (2014) [#robbins_new_2014]_, and with the crater densities measured at the Chang'e-5 landing site (Che et al., 2021 [#che_age_2021]_) and on
the Fra Mauro and Imbrium highlands (Orgel et al., 2018 [#orgel_ancient_2018]_). Then we use it in a simulation.

References
----------

.. [#nesvorny_early_2023] Nesvorný, D., Roig, F.V., Vokrouhlický, D., Bottke, W.F., Marchi, S., Morbidelli, A., Deienno, R., 2023. Early bombardment of the moon: Connecting the lunar crater record to the terrestrial planet formation. Icarus 399, 115545. `doi:10.1016/j.icarus.2023.115545 <https://doi.org/10.1016/j.icarus.2023.115545>`_
.. [#neukum_cratering_2001] Neukum, G., Ivanov, B.A., Hartmann, W.K., 2001. Cratering Records in the Inner Solar System in Relation to the Lunar Reference System. Space Science Reviews 96, 55-86. `doi:10.1023/A:1011989004263 <https://doi.org/10.1023/A:1011989004263>`_
.. [#robbins_new_2014] Robbins, S.J., 2014. New crater calibrations for the lunar crater-age chronology. Earth and Planetary Science Letters 403, 188-198. `doi:10.1016/j.epsl.2014.06.038 <https://doi.org/10.1016/j.epsl.2014.06.038>`_
.. [#che_age_2021] Che, X., Nemchin, A., Liu, D., Long, T., Wang, C., Norman, M.D., Joy, K.H., Tartese, R., Head, J., Jolliff, B., Snape, J.F., Neal, C.R., Whitehouse, M.J., Crow, C., Benedix, G., Jourdan, F., Yang, Z., Yang, C., Liu, J., Xie, S., Bao, Z., Fan, R., Li, D., Li, Z., Webb, S.G., 2021. Age and composition of young basalts on the Moon, measured from samples returned by Chang'e-5. Science 374, 887-890. `doi:10.1126/science.abl7957 <https://doi.org/10.1126/science.abl7957>`_
.. [#orgel_ancient_2018] Orgel, C., Michael, G., Fassett, C.I., van der Bogert, C.H., Riedel, C., Kneissl, T., Hiesinger, H., 2018. Ancient Bombardment of the Inner Solar System: Reinvestigation of the "Fingerprints" of Different Impactor Populations on the Lunar Surface. Journal of Geophysical Research: Planets 123, 748-762. `doi:10.1002/2017JE005451 <https://doi.org/10.1002/2017JE005451>`_
"""

import matplotlib.pyplot as plt
import numpy as np

from cratermaker import Production, Simulation

# The coefficients of the three terms for craters larger than 1 km (Eq. 6) and larger than 20 km (Eq. 5), per 10⁶ km²
N1 = np.array([9.4e7, 5.6e4, 1.0])
N20 = np.array([6.7e4, 40.0, 1.7e-3])
# The power-law slope of each term's cumulative size distribution, which joins its values at 1 and 20 km
SLOPE = np.log(N1 / N20) / np.log(20.0)


@Production.register("nesvorny2023")
class Nesvorny2023Production(Production):
    """The lunar production function of Nesvorný et al. (2023, Eqs. 5 and 6), whose size distribution changes with time."""

    def N(self, diameter, age):
        """The number of craters per 10⁶ km² larger than the diameter (m) on a surface of the given age (My)."""
        t = 4570.0 - age  # Time since the formation of the Solar System
        time_terms = [np.exp(-((t / 6.0) ** 0.45)), np.exp(-((t / 65.0) ** 0.6)), age]
        size_terms = [n1 * (diameter / 1000.0) ** -slope for n1, slope in zip(N1, SLOPE, strict=True)]
        return sum(s * f for s, f in zip(size_terms, time_terms, strict=True))

    def _function(self, diameter, time_start, time_end, **kwargs):
        # The craters formed between the two times, converted from per 10⁶ km² to per m²
        return (self.N(diameter, time_start) - self.N(diameter, time_end)) * 1e-12

    @property
    def valid_time(self):
        # The model holds from about 10 My after the formation of the Solar System
        return (0.0, 4560.0)


# %%
# Compare the chronologies
# ------------------------
#
# Here we make a version of Fig. 12 of Nesvorný et al. (2023) [#nesvorny_early_2023]_: the number of craters larger than 1 km and larger than 20 km
# as a function of the age of the surface, for our new production function and the two built-in lunar chronologies,
# Neukum et al. (2001) [#neukum_cratering_2001]_ and Robbins (2014) [#robbins_new_2014]_. Our production function is made like any other, by its registered name. The
# built-in functions have a fixed size distribution, so their two curves have the same shape; ours do not. The points with
# error bars are the crater density at the Chang'e-5 landing site, whose basalts are 1963 My old (Che et al., 2021 [#che_age_2021]_), and the
# density of craters larger than 20 km on the 3.92 Gy old Fra Mauro and Imbrium highlands (Orgel et al., 2018 [#orgel_ancient_2018]_).
nesvorny = Production("nesvorny2023")
neukum = Production("neukum")
robbins = Production("robbins")

ages = np.linspace(0.0, 4500.0, 1000)
fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), layout="constrained")
for ax, diameter in zip(axes, (1e3, 20e3), strict=True):
    for production, label, color in [
        (nesvorny, "Nesvorný et al. (2023)", "#257de0"),
        (neukum, "Neukum et al. (2001)", "#f47230"),
        (robbins, "Robbins (2014)", "#00b894"),
    ]:
        # function() gives the number of craters per m², so we convert to per 10⁶ km²
        n = production.function(diameter=diameter, age=ages) * 1e12
        ax.plot(ages * 1e-3, n, "-", color=color, linewidth=2.0, label=label)
    ax.set_yscale("log")
    ax.set_xlim(4.5, 0.0)
    ax.set_xlabel("Age (Gy)")
    ax.set_ylabel(f"N({diameter * 1e-3:.0f}) per 10⁶ km²")
axes[0].errorbar(1.963, 1500.0, xerr=0.057, yerr=300.0, fmt="o", color="black", label="Chang'e-5 (Che et al., 2021)")
axes[0].set_ylim(1e2, 1e7)
axes[1].errorbar(3.92, 26.0, yerr=5.0, fmt="s", color="black", label="Fra Mauro (Orgel et al., 2018)")
axes[1].set_ylim(1e-1, 1e4)
for ax in axes:
    ax.legend()
plt.show()

# %%
# Run it in a simulation
# ----------------------
#
# The registered name is all a simulation needs. Here we generate the craters larger than 20 km that formed on the whole
# Moon since 4.5 Gy ago (without emplacing them on the surface) and compare the histogram of their formation times with the
# number expected in each time bin, which is given by the production function between the edges of the bin. Nearly all of
# them formed in the first few hundred My.
sim = Simulation(sim_dir="simdata-2.9", production="nesvorny2023", seed=788563223, overwrite=True)
sim.smallest_crater = 20e3
craters = sim.populate(age=4500.0, emplace=False)
times = np.array([crater.time for crater in craters])

edges = np.arange(3000.0, 4500.0 + 1.0, 50.0)
expected = sim.production.function(diameter=sim.smallest_crater, time_start=edges[1:], time_end=edges[:-1])
expected *= sim.target.surface_area

fig, ax = plt.subplots(figsize=(7, 4.5), layout="constrained")
ax.hist(times * 1e-3, bins=edges * 1e-3, color="#257de0", alpha=0.6, label=f"Simulated ({len(craters)} craters)")
ax.step(edges[1:] * 1e-3, expected, where="pre", color="black", linewidth=1.5, label="Expected")
ax.set_yscale("log")
ax.set_xlim(4.5, 3.0)
ax.set_xlabel("Formation time (Gy ago)")
ax.set_ylabel("Craters larger than 20 km per 50 My")
ax.set_title("Craters larger than 20 km on the Moon (Nesvorný et al., 2023)")
ax.legend()

plt.show()
