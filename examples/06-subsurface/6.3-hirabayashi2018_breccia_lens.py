"""
Overlapping Simple Craters and Breccia Lens Regolith (Hirabayashi et al., 2018)
===============================================================================

.. rubric:: By David Minton

This example demonstrates how Cratermaker models regolith generation from both ejecta blankets and crater floor breccia lenses when simple craters overlap, recreating the two-crater cross-section of Hirabayashi et al. (2018) [#hirabayashi_role_2018]_.

Two simple craters (:math:`D = 100` m and :math:`D = 60` m) are emplaced 50 m apart along an east–west transect on a high-resolution |HiResLocalSurface| using the |BasicMoon| morphology model. After each impact, :py:meth:`~cratermaker.components.surface.local.LocalSurface.extract_slice` samples elevation and regolith thickness along the transect, and :py:class:`~cratermaker.utils.plotting_utils.CrossSectionPlot` renders intact bedrock, the regolith (ejecta and breccia lens) produced by the first crater, and the new ejecta and breccia lens excavated and deposited by the second crater. The bottom panel compares the total regolith thickness profile after each impact.

References
----------

.. [#hirabayashi_role_2018] Hirabayashi, M., Howl, B.A., Fassett, C.I., Soderblom, J.M., Minton, D.A., Melosh, H.J., 2018. The Role of Breccia Lenses in Regolith Generation From the Formation of Small, Simple Craters: Application to the Apollo 15 Landing Site. Journal of Geophysical Research: Planets 123, 527-543. `doi:10.1002/2017JE005377 <https://doi.org/10.1002/2017JE005377>`_
"""
# cratermaker: prerender=true

import matplotlib.pyplot as plt

import cratermaker as cm
from cratermaker.utils.plotting_utils import CrossSectionPlot

sim = cm.Simulation(
    sim_dir=None,
    surface="hireslocal",
    morphology="basicmoon",
    local_location=(0.0, 0.0),
    local_radius=200.0,
    resolution=1.0,
    overwrite=True,
    save_observed=False,
    do_slope_collapse=False,
    save_actions=[],
    quiet=True,
)

# Emplace Crater 1 (D = 100 m, 25 m west of center) and sample an east–west slice through the center
sim.emplace(diameter=100.0, relative_location={"distance": 25.0, "bearing": 270.0}, monte_carlo=False)
s1 = sim.surface.extract_slice(bearing=90.0, max_distance=150.0)

# Emplace Crater 2 (D = 60 m, 25 m east of center) overlapping Crater 1 and re-sample the same slice
sim.emplace(diameter=60.0, relative_location={"distance": 25.0, "bearing": 90.0}, monte_carlo=False)
s2 = sim.surface.extract_slice(bearing=90.0, max_distance=150.0)

# Plot in the style of Hirabayashi et al. (2018) Figure 2b
fig, (ax_top, ax_bot) = plt.subplots(
    2,
    1,
    figsize=(9.5, 6.4),
    sharex=True,
    gridspec_kw={"height_ratios": [1.35, 1.0]},
    layout="constrained",
)

cs = CrossSectionPlot(x_units="m", ax=ax_top)
cs.add_regolith_evolution(
    [s1, s2],
    labels=[
        "Crater 1 regolith (ejecta + breccia lens)",
        "Crater 2 regolith (new ejecta + breccia lens)",
    ],
    surface_labels=[
        "Surface after Crater 1",
        "Final surface (after Crater 2)",
    ],
    colors=["#f28e2b", "#1f4e79"],
)
cs.finalize(
    xlim=(-130, 130),
    xlabel="",
    title="Overlapping Simple Craters in Cratermaker (cf. Hirabayashi et al. 2018, Fig. 2b)",
    legend_kwargs={"loc": "lower right", "fontsize": 8.0, "framealpha": 0.92},
)

# Bottom panel: Regolith thickness along the horizontal slice
x = s1["distance"]
t1, t2 = s1["regolith_thickness"], s2["regolith_thickness"]
ax_bot.fill_between(x, 0.0, t1, color="#f28e2b", alpha=0.35)
ax_bot.plot(x, t1, color="#d95f02", ls="--", lw=1.6, label="Regolith thickness after Crater 1 ($D=100$ m)")
ax_bot.fill_between(x, 0.0, t2, color="#1f4e79", alpha=0.28)
ax_bot.plot(x, t2, color="#1f4e79", lw=2.0, label="Regolith thickness after Crater 2 ($D=60$ m)")
ax_bot.set_xlabel("Horizontal distance along slice, $x$ (m)")
ax_bot.set_ylabel("Regolith thickness (m)")
ax_bot.set_xlim(-130, 130)
ax_bot.set_ylim(0, max(t1.max(), t2.max()) * 1.15)
ax_bot.grid(True, alpha=0.25)
ax_bot.legend(loc="upper right", fontsize=9, framealpha=0.92)

plt.show()
