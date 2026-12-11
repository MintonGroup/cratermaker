r"""
Slope-dependent ballistic warping of ejecta
===========================================

.. rubric:: By David Minton

When an impact occurs on sloped terrain—such as the inner wall of an older, degraded crater—the conical ejecta curtain is tilted along with the local pre-impact surface normal (Ross, 1968 [#ross_simplified_1968]_; Soderblom, 1970 [#soderblom_model_1970]_; Richardson, 2009 [#richardson_cratering_2009]_; Minton et al., 2019 [#minton_equilibrium_2019]_). Gravity carries each parcel of ejecta down the slope as it flies: material launched downslope travels farther before intersecting the falling ground, extending the downslope ejecta blanket and spreading it thinner, material launched upslope intersects the rising ground closer to the rim, piling the upslope blanket closer to the rim, and material launched across the slope drifts downslope. The volume of the ejecta is the same as on flat ground, and the deposit as a whole moves downslope. On steep slopes (:math:`30^\circ`), the upslope inner crater wall also exceeds the angle of repose and slumps downslope via mass wasting.

This example reproduces the geometry of Fig. 6 of Minton et al. (2019) [#minton_equilibrium_2019]_ using Cratermaker's ``"basicmoon"`` morphology model on a |HiResLocalSurface|. Each cross-section is sampled directly from the mesh with :py:meth:`~cratermaker.components.surface.local.LocalSurface.extract_slice` and rendered with :py:class:`~cratermaker.utils.plotting_utils.CrossSectionPlot`: a lightly diffused :math:`D = 2\ \text{km}` host crater forms the background cross-section, and four inset cross-sections show identical :math:`D = 500\ \text{m}` simple craters emplaced on :math:`0^\circ`, :math:`10^\circ`, :math:`20^\circ`, and :math:`30^\circ` planar slopes.

References
----------
.. [#ross_simplified_1968] Ross, H.P., 1968. A simplified mathematical model for lunar crater erosion. Journal of Geophysical Research 73, 1343-1354. `doi:10.1029/JB073i004p01343 <https://doi.org/10.1029/JB073i004p01343>`_
.. [#soderblom_model_1970] Soderblom, L.A., 1970. A model for small-impact erosion applied to the lunar surface. Journal of Geophysical Research 75, 2655-2661. `doi:10.1029/JB075i014p02655 <https://doi.org/10.1029/JB075i014p02655>`_
.. [#richardson_cratering_2009] Richardson, J.E., 2009. Cratering saturation and equilibrium: A new model looks at an old problem. Icarus 204, 697-715. `doi:10.1016/j.icarus.2009.07.029 <https://doi.org/10.1016/j.icarus.2009.07.029>`_
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import ConnectionPatch

from cratermaker import Simulation
from cratermaker.utils.plotting_utils import CrossSectionPlot

slope_angles = (0, 10, 20, 30)

# 1. Build a lightly diffused host simple crater for the background cross-section.
host_diameter = 2.0e3
host_rc = 0.5 * host_diameter
host_sim = Simulation(
    sim_dir=None,
    surface="hireslocal",
    morphology="basicmoon",
    do_rays=False,
    local_radius=1.5 * host_rc,
    resolution=host_rc / 150.0,
    overwrite=True,
    save_observed=False,
    quiet=True,
    save_actions=[],
)
host_crater = host_sim.Crater(diameter=host_diameter, location=(0.0, 0.0), monte_carlo=False)
host_sim.emplace(host_crater)
# Diffuse slightly so the inner wall spans 0° to >30° smoothly from center to upper wall.
host_sim.surface.local.apply_diffusion(0.0025 * host_rc**2)

host_slice = host_sim.surface.extract_slice(bearing=90.0, max_distance=1.3 * host_rc)
x_host_m = host_slice["distance"]
z_host_m = host_slice["face_elevation"]
host_sim.close()

# Locate where the right-hand inner wall (0 <= x <= 0.98 R) reaches 0°, 10°, 20°, and 30°.
wall_mask = (x_host_m >= 0.0) & (x_host_m <= 0.98 * host_rc)
x_wall = x_host_m[wall_mask]
z_wall = z_host_m[wall_mask]
# Smooth discrete face-to-face jitter slightly when computing the wall slope angle for arrow placement.
z_wall_smooth = np.convolve(z_wall, np.ones(5) / 5.0, mode="same")
wall_slope_deg = np.degrees(np.arctan(np.gradient(z_wall_smooth, x_wall)))
imax = int(np.argmax(wall_slope_deg))
anchor_points = {}
for deg in slope_angles:
    if deg == 0:
        anchor_points[deg] = (0.0, float(np.interp(0.0, x_host_m, z_host_m)))
    else:
        idx = int(np.argmin(np.abs(wall_slope_deg[: imax + 1] - deg)))
        anchor_points[deg] = (float(x_wall[idx]), float(z_wall[idx]))

# 2. Emplace an identical D = 500 m simple crater on 0°, 10°, 20°, and 30° planar slopes.
crater_diameter = 500.0
rc = 0.5 * crater_diameter
slices = {}
for deg in slope_angles:
    sim = Simulation(
        sim_dir=None,
        surface="hireslocal",
        morphology="basicmoon",
        do_rays=False,
        do_slope_collapse=True,
        local_radius=2.5 * rc,
        resolution=rc / 80.0,
        overwrite=True,
        save_observed=False,
        quiet=True,
        save_actions=[],
    )
    surf = sim.surface
    locs = np.column_stack((surf.face_lon, surf.face_lat))
    r_all = np.asarray(surf.compute_distances(locs, (0.0, 0.0)), dtype=np.float64)
    b_all = np.radians(np.asarray(surf.compute_bearings(locs, (0.0, 0.0)), dtype=np.float64))
    px_all = r_all * np.sin(b_all)

    slope_tan = np.tan(np.radians(deg))
    surf.update_elevation(slope_tan * px_all)

    crater = sim.Crater(diameter=crater_diameter, location=(0.0, 0.0), monte_carlo=False)
    sim.emplace(crater)

    half_span_m = 2.0 * rc * np.cos(np.radians(deg))
    sl = surf.extract_slice(bearing=90.0, max_distance=half_span_m)
    sl["pre_elevation"] = slope_tan * sl["distance"]
    sl["half_span_m"] = half_span_m
    slices[deg] = sl
    sim.close()

# 3. Compose the figure in the style of Minton et al. (2019) Fig. 6 using CrossSectionPlot.
xmin_m, xmax_m = -0.5 * host_rc, 1.25 * host_rc
ymin_m = -0.52 * host_rc
ymax_m = ymin_m + (4.5 / 5.5) * (xmax_m - xmin_m)

fig, ax_main = plt.subplots(figsize=(8.0, 8.0 * (4.5 / 5.5)))
fig.subplots_adjust(left=0.015, right=0.985, bottom=0.015, top=0.985)

cs_main = CrossSectionPlot(x_units="m", z_units="m", ax=ax_main)
cs_main.add_bedrock(x_host_m, z_host_m, z_min_m=ymin_m, color="#e3e3e3", label=None)
cs_main.add_surface(x_host_m, z_host_m, color="#6e6e6e", linewidth=1.6, label=None)
ax_main.set_xlim(xmin_m, xmax_m)
ax_main.set_ylim(ymin_m, ymax_m)
ax_main.set_aspect("equal", adjustable="box")
ax_main.set_xticks([])
ax_main.set_yticks([])
for spine in ax_main.spines.values():
    spine.set_linewidth(1.1)

inset_width = 0.395
x_step = (1.0 - inset_width - 0.02) / 3.0
inset_specs = [
    (0, 0.010, 0.195, (-0.45 * rc, 0.45 * rc), 0.52),
    (10, 0.010 + x_step, 0.330, (-0.54 * rc, 0.54 * rc), 0.68),
    (20, 0.010 + 2.0 * x_step, 0.485, (-0.72 * rc, 0.72 * rc), 0.78),
    (30, 0.010 + 3.0 * x_step, 0.685, (-1.02 * rc, 1.02 * rc), 0.82),
]

for deg, x0, y0, (iy0_m, iy1_m), arrow_frac in inset_specs:
    sl = slices[deg]
    x_m = sl["distance"]
    z_pre_m = sl["pre_elevation"]
    z_post_m = sl["face_elevation"]
    half_span_m = float(sl["half_span_m"])
    y_span_m = iy1_m - iy0_m
    inset_height = inset_width * (y_span_m / (4.0 * rc)) * (5.5 / 4.5)

    ax_in = ax_main.inset_axes([x0, y0, inset_width, inset_height])
    ax_in.set_facecolor("white")
    z_sub_m = np.minimum(z_post_m, z_pre_m)

    cs_in = CrossSectionPlot(x_units="m", z_units="m", ax=ax_in)
    cs_in.add_bedrock(x_m, z_sub_m, z_min_m=iy0_m, color="#e3e3e3", label=None)
    cs_in.add_layer(x_m, z_pre_m, z_post_m, color="#1965b0", alpha=1.0, label=None)
    cs_in.add_surface(x_m, z_sub_m, color="#6e6e6e", linewidth=1.2, label=None)
    z_top_m = np.where(z_post_m > z_pre_m + 1.0e-4 * rc, z_post_m, np.nan)
    cs_in.add_surface(x_m, z_top_m, color="#6e6e6e", linewidth=1.2, label=None)

    ax_in.set_xlim(-half_span_m, half_span_m)
    ax_in.set_ylim(iy0_m, iy1_m)
    ax_in.set_aspect("equal", adjustable="box")
    ax_in.set_xticks([])
    ax_in.set_yticks([])
    for spine in ax_in.spines.values():
        spine.set_linewidth(1.1)
    ax_in.text(
        0.03,
        0.92,
        f"{deg}° slope",
        transform=ax_in.transAxes,
        ha="left",
        va="top",
        fontsize=12,
    )

    arrow_x_in = -half_span_m + arrow_frac * (2.0 * half_span_m)
    con = ConnectionPatch(
        xyA=(arrow_x_in, iy0_m),
        coordsA=ax_in.transData,
        xyB=anchor_points[deg],
        coordsB=ax_main.transData,
        arrowstyle="-|>,head_length=0.9,head_width=0.35",
        facecolor="black",
        edgecolor="black",
        linewidth=2.0,
        shrinkB=2.0,
        zorder=10,
    )
    fig.add_artist(con)

plt.show()
