r"""
Centroid migration of craters formed on slopes
==============================================

.. rubric:: By David Minton

A crater formed on a slope moves material downhill: ejecta thrown downslope flies farther than ejecta thrown upslope
(Soderblom, 1970 [#soderblom_model_1970]_), and on steep slopes the upslope wall of the new crater slides into it. Omura et
al. (2021) [#omura_centroid_2021]_ measured this in laboratory impacts of 6 mm projectiles into dry sand tilted by up to
33°. They subtracted the cavity of a crater formed on a level target (without its rim), :math:`z_{\mathrm{ref}}`, from the
shape of each crater, :math:`z`, both measured in the frame of the tilted surface, and computed the downslope migration of
the centroid of the target (their Eq. 3),

.. math::

    x_{\mathrm{mig}} = \frac{\sum (x - x_{\mathrm{imp}})\,(z - z_{\mathrm{ref}})}{\left|\sum z_{\mathrm{ref}}\right|},

where :math:`x` is the distance downslope and :math:`x_{\mathrm{imp}}` the impact point. For vertical impacts they found
:math:`x_{\mathrm{mig}}/D = K \tan\theta / [1 - (\tan\theta/\mu)^2] + c`, with :math:`K = 0.6`, :math:`\mu = 0.80`, and
:math:`c = 0.03` (their Eq. 4), the form of the nonlinear hillslope flux law of Roering et al. (1999)
[#roering_evidence_1999]_. At small slopes this is close to the :math:`x_{\mathrm{mig}} \approx (D/2)\tan\theta` of
Soderblom's model of asymmetric ejecta deposition, and as the slope approaches the friction angle :math:`\arctan\mu`
landsliding of the crater wall takes over.

This example repeats the measurement with Cratermaker craters, reproducing the vertical-impact row of Fig. 4 of Omura et al.
(2021) for slopes of 0°, 10°, 20°, and 30°. The experiment is scaled up by :math:`10^3`, so that millimeters become
meters: a :math:`D = 35\ \mathrm{m}` ``"basicmoon"`` crater (about the size of the craters in their Fig. 4) is formed on
a planar slope on a |HiResLocalSurface| with 0.3 m faces, and the centroid migration is measured in a 105 m by 65 m window
(the 105 mm by 65 mm of their height maps). The slope descends toward the left, as in their figure. Each height map shows
the crater, :math:`z`, in its upper half and the difference from the reference cavity, :math:`z - z_{\mathrm{ref}}`, in its
lower half, with the impact point (grey cross) and the migrated centroid (black cross). Below it is the profile through the
impact point, with the reference cavity. Cratermaker's craters do not depend on the angle of impact, so only vertical
impacts are shown. A second figure compares :math:`x_{\mathrm{mig}}/D` with Eq. 4 over the range of slopes of the
experiments.

References
----------
.. [#soderblom_model_1970] Soderblom, L.A., 1970. A model for small-impact erosion applied to the lunar surface. Journal of Geophysical Research 75, 2655-2661. `doi:10.1029/JB075i014p02655 <https://doi.org/10.1029/JB075i014p02655>`_
.. [#omura_centroid_2021] Omura, T., Takizawa, S., Katsuragi, H., 2021. Centroid migration on an impacted granular slope due to asymmetric ejecta deposition and landsliding. Monthly Notices of the Royal Astronomical Society 502, 293-299. `doi:10.1093/mnras/staa3982 <https://doi.org/10.1093/mnras/staa3982>`_
.. [#roering_evidence_1999] Roering, J.J., Kirchner, J.W., Dietrich, W.E., 1999. Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. Water Resources Research 35, 853-870. `doi:10.1029/1998WR900090 <https://doi.org/10.1029/1998WR900090>`_
"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.interpolate import RegularGridInterpolator

from cratermaker import Simulation

crater_diameter = 35.0  # m (35 mm in the experiments, scaled up by 10^3)
window_length = 105.0  # m along the slope
window_width = 65.0  # m across the slope
pix = 0.3  # m
fig4_angles = (0, 10, 20, 30)
all_angles = (0, 5, 10, 15, 20, 25, 30, 33)

# Omura et al. (2021), Eq. 4, for vertical impacts
K_omura, mu_omura, c_omura = 0.6, 0.80, 0.03


def omura_fit(tan_theta):
    return K_omura * tan_theta / (1.0 - (tan_theta / mu_omura) ** 2) + c_omura


def form_crater_on_slope(deg):
    """
    Form the crater on a plane rising toward the east at `deg` degrees, and return the change in elevation and the coordinates
    of the pixels of a raster of the local region (east and north of the crater, in m).
    """
    sim = Simulation(
        sim_dir=None,
        surface="hireslocal",
        morphology="basicmoon",
        do_rays=False,
        do_subpixel_degradation=False,
        local_radius=0.5 * np.hypot(window_length, window_width) + 10.0,
        resolution=pix,
        overwrite=True,
        save_observed=False,
        quiet=True,
        save_actions=[],
    )
    surf = sim.surface
    local = surf.local
    locs = np.column_stack((surf.face_lon, surf.face_lat))
    r = np.asarray(surf.compute_distances(locs, (0.0, 0.0)), dtype=np.float64)
    b = np.radians(np.asarray(surf.compute_bearings(locs, (0.0, 0.0)), dtype=np.float64))
    surf.update_elevation(np.tan(np.radians(deg)) * r * np.sin(b))

    before, extent, *_ = local.to_raster("face_elevation")
    sim.emplace(sim.Crater(diameter=crater_diameter, location=(0.0, 0.0), monte_carlo=False))
    after, *_ = local.to_raster("face_elevation")
    sim.close()

    nrow, ncol = before.shape
    east = extent[0] + (np.arange(ncol) + 0.5) * (extent[1] - extent[0]) / ncol
    north = extent[3] - (np.arange(nrow) + 0.5) * (extent[3] - extent[2]) / nrow
    return np.asarray(after - before, dtype=np.float64), east, north


# The reference cavity: the crater on a level target, without its rim
dh_flat, east, north = form_crater_on_slope(0)
E, N = np.meshgrid(east, north)
z_ref_flat = np.where(np.hypot(E, N) < 0.5 * crater_diameter, np.minimum(np.nan_to_num(dh_flat), 0.0), 0.0)
reference = RegularGridInterpolator((north[::-1], east), z_ref_flat[::-1], bounds_error=False, fill_value=0.0)

results = {}
for deg in all_angles:
    dh, east, north = (dh_flat, east, north) if deg == 0 else form_crater_on_slope(deg)
    cos_t = np.cos(np.radians(deg))
    # The frame of the tilted surface: x downslope (toward the west), y across it, and z normal to it
    x = -E / cos_t
    y = N
    z = np.nan_to_num(dh) * cos_t
    z_ref = reference(np.column_stack((y.ravel(), x.ravel()))).reshape(x.shape)
    z_dif = z - z_ref
    win = (np.abs(x) <= 0.5 * window_length) & (np.abs(y) <= 0.5 * window_width)
    x_mig = np.sum((x * z_dif)[win]) / abs(np.sum(z_ref[win]))
    # The migration inside the rim, measured on the crater alone (the reference cavity is symmetric about the impact point, so
    # its moment vanishes), as it is measured on lunar craters below
    rim = np.hypot(x, y) <= 0.5 * crater_diameter
    x_rim = np.sum((x * z)[rim]) / abs(np.sum(np.minimum(z, 0.0)[rim]))
    results[deg] = {"x": x, "y": y, "z": z, "z_ref": z_ref, "z_dif": z_dif, "x_mig": x_mig, "x_rim": x_rim}
    print(
        f"theta = {deg:2d} deg: x_mig/D = {x_mig / crater_diameter:6.3f}   "
        f"(Omura et al. 2021, Eq. 4: {omura_fit(np.tan(np.radians(deg))):5.3f})"
    )

# %%
# Height maps and profiles (Omura et al. 2021, Fig. 4, vertical impacts)
# -----------------------------------------------------------------------

text_ink, text_secondary = "#191919", "#666666"
crater_color = "#257de0"
# Diverging blue (material lost) to orange (material gained), with a neutral midpoint
diverging = LinearSegmentedColormap.from_list("lost_gained", ["#1757ac", "#84b9f3", "#efefef", "#f9b48f", "#c2531a"])
z_norm = TwoSlopeNorm(vmin=-8.0, vcenter=0.0, vmax=2.0)
dif_norm = TwoSlopeNorm(vmin=-6.0, vcenter=0.0, vmax=6.0)

fig, axes = plt.subplots(
    2,
    len(fig4_angles),
    figsize=(12.0, 4.6),
    gridspec_kw={"height_ratios": [window_width, 0.45 * window_width], "hspace": 0.08, "wspace": 0.08},
    constrained_layout=True,
)
for col, deg in enumerate(fig4_angles):
    res = results[deg]
    x, y = res["x"], res["y"]
    half_l, half_w = 0.5 * window_length, 0.5 * window_width
    # The pixels are uniform in x and y; x runs toward the left (downslope), as in Fig. 4 of Omura et al. (2021)
    im_extent = (x[0, 0] + 0.5 * (x[0, 0] - x[0, 1]), x[0, -1] - 0.5 * (x[0, 0] - x[0, 1]), y[-1, 0], y[0, 0])
    ax = axes[0, col]
    upper = np.where(y >= 0.0, res["z"], np.nan)
    lower = np.where(y < 0.0, res["z_dif"], np.nan)
    im_z = ax.imshow(upper, extent=im_extent, cmap="Greys_r", norm=z_norm, interpolation="nearest")
    im_dif = ax.imshow(lower, extent=im_extent, cmap=diverging, norm=dif_norm, interpolation="nearest")
    ax.plot(0.0, 0.0, marker="x", color="#9c9c9c", markersize=9, markeredgewidth=2.5, linestyle="none")
    ax.plot(res["x_mig"], 0.0, marker="x", color=text_ink, markersize=9, markeredgewidth=2.5, linestyle="none")
    ax.axhline(0.0, color=text_ink, linewidth=0.8)
    ax.set_xlim(half_l, -half_l)
    ax.set_ylim(-half_w, half_w)
    ax.set_title(rf"$\theta = {deg}^\circ$:  $x_{{\mathrm{{mig}}}}/D = {res['x_mig'] / crater_diameter:.3f}$", fontsize=10)
    ax.tick_params(labelsize=8, colors=text_secondary)
    if col == 0:
        ax.set_ylabel("y (m)", fontsize=9)
        ax.text(0.98, 0.96, r"$z$", transform=ax.transAxes, ha="right", va="top", fontsize=9)
        ax.text(0.98, 0.04, r"$z - z_{\mathrm{ref}}$", transform=ax.transAxes, ha="right", va="bottom", fontsize=9)
    else:
        ax.set_yticklabels([])
    ax.set_xticklabels([])

    # Profile through the impact point
    ax = axes[1, col]
    row = np.argmin(np.abs(y[:, 0]))
    order = np.argsort(x[row])
    ax.plot(x[row][order], res["z"][row][order], color=crater_color, linewidth=2, label="crater")
    ax.plot(x[row][order], res["z_ref"][row][order], color=text_secondary, linewidth=1.5, linestyle=":", label="reference")
    ax.set_xlim(half_l, -half_l)
    ax.set_ylim(-9.0, 3.0)
    ax.set_xlabel(r"$x$ (m), downslope $\leftarrow$", fontsize=9)
    ax.tick_params(labelsize=8, colors=text_secondary)
    if col == 0:
        ax.set_ylabel("z (m)", fontsize=9)
        ax.legend(fontsize=8, frameon=False, loc="lower left")
    else:
        ax.set_yticklabels([])

fig.colorbar(im_z, ax=axes[0, :], location="right", shrink=0.9, pad=0.01, label=r"$z$ (m), upper half")
fig.colorbar(im_dif, ax=axes[0, :], location="right", shrink=0.9, pad=0.01, label=r"$z - z_{\mathrm{ref}}$ (m), lower half")
fig.suptitle("Craters of D = 35 m formed on slopes (Fig. 4 of Omura et al. 2021, scaled up by $10^3$)", fontsize=11, color=text_ink)
plt.show()

# %%
# Centroid migration against slope
# --------------------------------
#
# The black curve is Eq. 4 of Omura et al. (2021), fitted to their experiments, which diverges at :math:`\tan\theta = \mu`.
# The dashed curve is Soderblom's (1970) linear model, :math:`x_{\mathrm{mig}} = (D/2)\tan\theta`.

tan_theta = np.tan(np.radians(np.array(all_angles, dtype=float)))
xmig_cm = np.array([results[deg]["x_mig"] / crater_diameter for deg in all_angles])
t_curve = np.linspace(0.0, 0.72, 200)

fig, ax = plt.subplots(figsize=(6.0, 4.0), constrained_layout=True)
ax.plot(t_curve, omura_fit(t_curve), color=text_ink, linewidth=2, label="Omura et al. (2021), Eq. 4")
ax.plot(t_curve, 0.5 * t_curve, color=text_secondary, linewidth=1.5, linestyle="--", label="Soderblom (1970)")
ax.plot(tan_theta, xmig_cm, color=crater_color, marker="o", markersize=8, linewidth=2, label="Cratermaker")
ax.axvline(np.tan(np.radians(34.0)), color="#9c9c9c", linewidth=0.8)
ax.text(np.tan(np.radians(34.0)) - 0.01, 1.45, "angle of repose\nof the sand (34°)", fontsize=8, color=text_secondary, ha="right")
ax.set_xlim(0.0, 0.72)
ax.set_ylim(-0.1, 1.6)
ax.set_xlabel(r"$\tan\theta$")
ax.set_ylabel(r"$x_{\mathrm{mig}}/D$")
ax.set_title("Downslope centroid migration of a crater formed on a slope", fontsize=11, color=text_ink)
ax.legend(frameon=False, loc="upper left")
plt.show()

# %%
# Lunar craters on slopes
# -----------------------
#
# On gentle slopes Cratermaker's craters migrate about ten times less than the experiments (:math:`x_{\mathrm{mig}}/D
# \approx 0.06\tan\theta` against :math:`0.6\tan\theta`), and the migration only grows quickly above about 20°, where the
# upslope wall begins to exceed the 40° critical angle of slope collapse. In the experiments the walls of the craters
# stand at the 34° angle of repose of the sand even on a level target, so any tilt brings part of the upslope wall to
# failure, and the wall slides into the cavity. The walls of fresh lunar craters are gentler, and the lunar craters
# themselves show which behavior applies on the Moon.
#
# The migration inside the rim needs no reference crater, because the reference cavity is symmetric about the impact
# point (assumed to be the center of the rim), so it can be measured on lunar craters. Below it is measured on two sets of
# fresh craters from lunar DEMs (LROC NAC DTMs, SLDEM2015 and LOLA), against the slope of a plane fitted to the terrain
# around each crater: the freshest craters (classes A and B) of the curated set of fresh craters used to build the
# ``"realmoon"`` model, and smaller craters with sharp rims superposed on them, which are fresh by construction. The
# points are the median in each bin of slope, with the standard error of the median. The craters in neither set show any
# downslope migration inside the rim up to 15° (the steepest slopes they sample), while craters behaving like the sand
# would have migrated by roughly half of :math:`0.6\tan\theta` inside the rim (the grey band shows 40–70% of it). So the
# lunar craters follow Cratermaker's craters, not the experiments. The difference reflects the material and its wall
# angle: craters in sand at its angle of repose relax downslope by landsliding as soon as they are tilted, while lunar
# craters on gentle slopes do not.

# Binned medians and their 1-sigma errors, from the Lunar Morphometry Revisited dataset: (median tan(theta), x_mig/D, error)
lunar_primaries = np.array([[0.013, 0.001, 0.002], [0.073, -0.003, 0.021], [0.136, -0.019, 0.020], [0.222, 0.037, 0.050]])
lunar_superposed = np.array([[0.024, -0.011, 0.007], [0.075, -0.015, 0.017], [0.135, -0.018, 0.018], [0.194, -0.059, 0.032]])
xrim_cm = np.array([results[deg]["x_rim"] / crater_diameter for deg in all_angles])
t_curve = np.linspace(0.0, 0.5, 100)

fig, ax = plt.subplots(figsize=(6.0, 4.0), constrained_layout=True)
ax.fill_between(
    t_curve, 0.4 * 0.6 * t_curve, 0.7 * 0.6 * t_curve, color="#d9d9d9", linewidth=0, label="like the sand (inside the rim)"
)
ax.axhline(0.0, color=text_secondary, linewidth=0.8)
ax.plot(tan_theta, xrim_cm, color=crater_color, marker="o", markersize=8, linewidth=2, label="Cratermaker (D = 35 m)")
ax.errorbar(
    lunar_primaries[:, 0],
    lunar_primaries[:, 1],
    yerr=lunar_primaries[:, 2],
    color=text_ink,
    marker="s",
    markersize=7,
    linestyle="none",
    capsize=3,
    label="lunar craters, classes A-B",
)
ax.errorbar(
    lunar_superposed[:, 0],
    lunar_superposed[:, 1],
    yerr=lunar_superposed[:, 2],
    color="#c2531a",
    marker="D",
    markersize=7,
    linestyle="none",
    capsize=3,
    label="sharp superposed lunar craters",
)
ax.set_xlim(0.0, 0.5)
ax.set_ylim(-0.12, 0.25)
ax.set_xlabel(r"$\tan\theta$")
ax.set_ylabel(r"$x_{\mathrm{mig}}/D$ inside the rim")
ax.set_title("Downslope centroid migration inside the rim", fontsize=11, color=text_ink)
ax.legend(frameon=False, loc="upper left", fontsize=8)
plt.show()
