r"""
Depth vs diameter of fresh lunar craters
========================================

.. rubric:: By David Minton

This example shows the initial rim-to-floor depth and depth-to-diameter ratio of fresh lunar craters in Cratermaker across five orders of magnitude in diameter, and compares them with measurements from the literature.

Sources
-------

- **Simple and complex crater baseline morphometry**: Floor depth and rim height (along with rim width, floor radius, wall curvature, and floor blend) are sampled from heteroskedastic quadratic-in-:math:`\ln D` size relations fitted to the ringless baseline profiles of a curated catalog of fresh lunar craters across simple (:math:`114\text{ m} \le D \le 16.0\text{ km}`) and non-simple (transitional and complex, :math:`12.1\text{ km} \le D \le 138.2\text{ km}`) regimes, building on the fresh lunar crater spectral morphometry dataset of Du et al. (2024, 2025) [#du_spectral_2024]_ [#du_spectral_2025]_. Intrinsic crater-to-crater scatter (modeled as normal or lognormal) is separated from measurement and local terrain-roughness uncertainty, including correlated scatter between rim height and floor depth (:math:`r \approx -0.50` for simple craters on smooth terrain and :math:`r \approx +0.73` for transitional and complex craters). Below :math:`114\text{ m}`, baseline profiles extrapolate by geometric similarity (:math:`d \propto D`).
- **Simple-to-complex transition**: Each crater's morphology regime is sampled probabilistically across the lunar simple-to-complex transition (:math:`D_{\text{tr}} = 14.4\text{ km}`) using the Monte Carlo scaling model calibrated to solar system crater observations (Pike, 1980 [#pike_control_1980]_; Croft, 1985 [#croft_scaling_1985]_; Schenk et al., 2021 [#schenk_compositional_2021]_).
- **Post-relaxation basin scaling**: Above the largest fresh complex craters in the baseline fit (:math:`D > 138.2\text{ km}`), floor depth and rim height continue smoothly with the :math:`C^1` tangent power-law slope (:math:`D^{0.258}`), reproducing the modeled post-relaxation, pre-mare equilibrium relief of lunar peak-ring and multiring basins (Freed et al., 2014 [#freed_formation_2014]_; Johnson et al., 2016 [#johnson_formation_2016]_; Trowbridge et al., 2020 [#trowbridge_why_2020]_).
- **Observational comparison datasets**: Measurements of depth-to-diameter values for fresh lunar craters are drawn from Pike (1974) [#pike_depthdiameter_1974]_, Stopar et al. (2017) [#stopar_relative_2017]_ (only the Class A craters), and Hoover et al. (2024) [#hoover_depth-diameter_2024]_.

References
----------

.. [#du_spectral_2024] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2024. Spectral Analysis of the Morphology of Fresh Lunar Craters I: Rim Crest, Floor, and Rim Flank Outlines. Journal of Geophysical Research: Planets 129, e2024JE008357. `doi:10.1029/2024JE008357 <https://doi.org/10.1029/2024JE008357>`_
.. [#du_spectral_2025] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2025. Spectral Analysis of the Morphology of Fresh Lunar Craters II: Two-Dimensional Surface Elevations of the Continuous Ejecta, Wall, and Floor. Journal of Geophysical Research: Planets 130, e2024JE008890. `doi:10.1029/2024JE008890 <https://doi.org/10.1029/2024JE008890>`_
.. [#pike_control_1980] Pike, R.J., 1980. Control of crater morphology by gravity and target type: Mars, Earth, Moon, in: Proceedings of the 11th Lunar and Planetary Science Conference. pp. 2159-2189. `ADS <https://ui.adsabs.harvard.edu/abs/1980LPSC...11.2159P/abstract>`__
.. [#croft_scaling_1985] Croft, S.K., 1985. The scaling of complex craters. Journal of Geophysical Research: Solid Earth 90, C828-C842. `doi:10.1029/JB090iS02p0C828 <https://doi.org/10.1029/JB090iS02p0C828>`_
.. [#schenk_compositional_2021] Schenk, P., Castillo-Rogez, J., Otto, K.A., Marchi, S., O'Brien, D., Bland, M., Hughson, K., Schmidt, B., Scully, J., Buczkowski, D., Krohn, K., Hoogenboom, T., Kramer, G., Bray, V., Neesemann, A., Hiesinger, H., Platz, T., De Sanctis, M.C., Schroeder, S., Le Corre, L., McFadden, L., Sykes, M., Raymond, C., Russell, C.T., 2021. Compositional control on impact crater formation on mid-sized planetary bodies: Dawn at Ceres and Vesta, Cassini at Saturn. Icarus 359, 114343. `doi:10.1016/j.icarus.2021.114343 <https://doi.org/10.1016/j.icarus.2021.114343>`_
.. [#freed_formation_2014] Freed, A.M., Johnson, B.C., Blair, D.M., Melosh, H.J., Neumann, G.A., Phillips, R.J., Solomon, S.C., Wieczorek, M.A., Zuber, M.T., 2014. The formation of lunar mascon basins from impact to contemporary form. Journal of Geophysical Research: Planets 119, 2378-2397. `doi:10.1002/2014JE004657 <https://doi.org/10.1002/2014JE004657>`_
.. [#johnson_formation_2016] Johnson, B.C., Blair, D.M., Collins, G.S., Melosh, H.J., Freed, A.M., Taylor, G.J., Head, J.W., Wieczorek, M.A., Andrews-Hanna, J.C., Nimmo, F., Keane, J.T., Miljković, K., Soderblom, J.M., Zuber, M.T., 2016. Formation of the Orientale lunar multiring basin. Science 354, 441-444. `doi:10.1126/science.aag0518 <https://doi.org/10.1126/science.aag0518>`_
.. [#trowbridge_why_2020] Trowbridge, A.J., Johnson, B.C., Freed, A.M., Melosh, H.J., 2020. Why the lunar South Pole-Aitken Basin is not a mascon. Icarus 352, 113995. `doi:10.1016/j.icarus.2020.113995 <https://doi.org/10.1016/j.icarus.2020.113995>`_
.. [#pike_depthdiameter_1974] Pike, R.J., 1974. Depth/diameter relations of fresh lunar craters: Revision from spacecraft data. Geophysical Research Letters 1, 291-294. `doi:10.1029/GL001i007p00291 <https://doi.org/10.1029/GL001i007p00291>`_
.. [#stopar_relative_2017] Stopar, J.D., Robinson, M.S., Barnouin, O.S., McEwen, A.S., Speyerer, E.J., Henriksen, M.R., Sutton, S.S., 2017. Relative depths of simple craters and the nature of the lunar regolith. Icarus 298, 34-48. `doi:10.1016/j.icarus.2017.05.022 <https://doi.org/10.1016/j.icarus.2017.05.022>`_
.. [#hoover_depth-diameter_2024] Hoover, R.H., Robbins, S.J., Hynek, B.M., Hayne, P.O., 2024. Depth-to-diameter Ratios of Fresh Craters on the Moon and Implications for Surface Age Estimates. The Planetary Science Journal 5, 26. `doi:10.3847/PSJ/ad18d4 <https://doi.org/10.3847/PSJ/ad18d4>`_
"""

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cratermaker import Simulation

simdir = "simdata-4.5"

xmin, xmax = 0.01, 1000.0
ymin, ymax = 0.0, 0.30


# Compute depth-to-diameter for 1000 craters in Cratermaker across the size range of interest
sim = Simulation(sim_dir=simdir, grid_level=0, overwrite=True)
cm_diameter = np.exp(sim.rng.uniform(low=np.log(xmin), high=np.log(xmax), size=1000))
cm_d_over_d = np.array([sim.crater(diameter=diameter).depth_to_diameter for diameter in cm_diameter * 1e3])


# Read in observational data
df_pike_mare = pd.read_csv("Pike1974-Mare.csv")
df_pike_highlands = pd.read_csv("Pike1974-Highlands.csv")
df_hoover = pd.read_csv("Hoover2024Table2.csv")
df_stopar = pd.read_csv("S2-Stopar_et_al._Simple_Craters.csv")
diam_stopar = df_stopar["Diameter, crater (m)"].to_numpy() * 1e-3
d_over_d_stopar = df_stopar["depth/ Diameter"].to_numpy()
class_stopar = df_stopar["Class (FINAL)"].to_numpy()

# Plot depth/diameter vs diameter
fig, ax = plt.subplots(figsize=(15, 8), layout="constrained")

ax.set_ylim(ymin, ymax)
ax.set_xlim(xmin, xmax)
ax.set_xscale("log")

ax.set_xlabel("Diameter (km)")
ax.set_ylabel("Depth/Diameter")

ax.scatter(
    x=df_pike_mare["Diameter (km)"],
    y=df_pike_mare["Depth (km)"] / df_pike_mare["Diameter (km)"],
    label="Pike (1974) Mare",
    zorder=10,
)
ax.scatter(
    x=df_pike_highlands["Diameter (km)"],
    y=df_pike_highlands["Depth (km)"] / df_pike_highlands["Diameter (km)"],
    label="Pike (1974) Highlands",
    zorder=10,
)

ax.errorbar(
    x=df_hoover["D(m)"] * 1e-3,
    y=df_hoover["d/D"],
    yerr=df_hoover["err"],
    fmt="s",
    label="Hoover et al. (2024)",
    zorder=10,
)

ax.scatter(
    x=diam_stopar[class_stopar == "A"],
    y=d_over_d_stopar[class_stopar == "A"],
    label="Stopar et al. (2017) Class A",
    zorder=10,
)

ax.scatter(
    x=cm_diameter,
    y=cm_d_over_d,
    label="Cratermaker",
    marker="o",
    color="black",
    s=5,
    zorder=1,
)
ax.legend(loc="upper right")
plt.show()


# Plot depth vs diameter
fig, ax = plt.subplots(figsize=(10, 8), layout="constrained")
ymin, ymax = 0.001, 10.0
ax.set_ylim(ymin, ymax)
ax.set_xlim(xmin, xmax)
ax.set_xscale("log")
ax.set_yscale("log")

ax.set_xlabel("Diameter (km)")
ax.set_ylabel("Depth (km)")

ax.scatter(
    x=df_pike_mare["Diameter (km)"],
    y=df_pike_mare["Depth (km)"],
    label="Pike 1974 Mare",
    zorder=10,
)
ax.scatter(
    x=df_pike_highlands["Diameter (km)"],
    y=df_pike_highlands["Depth (km)"],
    label="Pike 1974 Highlands",
    zorder=10,
)
ax.errorbar(
    x=df_hoover["D(m)"] * 1e-3,
    y=df_hoover["d/D"] * df_hoover["D(m)"] * 1e-3,
    yerr=df_hoover["D(m)"] * df_hoover["err"] * 1e-3,
    fmt="s",
    label="Hoover et al. (2024)",
    zorder=10,
)
ax.scatter(
    x=diam_stopar[class_stopar == "A"],
    y=d_over_d_stopar[class_stopar == "A"] * diam_stopar[class_stopar == "A"],
    label="Stopar et al. (2017) Class A",
    zorder=10,
)

ax.scatter(
    x=cm_diameter,
    y=cm_d_over_d * cm_diameter,
    label="Cratermaker",
    marker="o",
    color="black",
    s=5,
    zorder=1000,
)

ax.legend(loc="lower right")
plt.show()


###############################################################################
# Depth vs diameter measurement files
# -----------------------------------
#
#  :download:`Hoover2024Table2.csv </_static/Hoover2024Table2.csv>`
#  :download:`Pike1974-Mare.csv </_static/Pike1974-Mare.csv>`
#  :download:`Pike1974-Highlands.csv </_static/Pike1974-Highlands.csv>`
#  :download:`S2-Stopar et al. Simple Craters.csv </_static/S2-Stopar_et_al._Simple_Craters.csv>`
#
