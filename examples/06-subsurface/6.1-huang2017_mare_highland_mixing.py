"""
Mare/Highlands Impact Mixing Animation (Huang et al., 2017)
===========================================================

.. rubric:: By David Minton

This example uses Cratermaker's |Subsurface| component to model lateral and vertical impact mixing across a lunar mare/highlands contact over 3.5 Ga, inspired by Huang et al. (2017) [#]_.

We initialize a |HiResLocalSurface| centered on a sharp N–S mare/highlands contact with a semi-infinite bright highland anorthosite basement everywhere and a 3 km thick, Grimaldi-scale (~200 km across) mare basalt deposit extending westward into the superdomain. Craters are emplaced with the CTEM ray model of Blevins et al. (2025a) [#]_ enabled (``do_rays=True``), native lateral transport from diffusive degradation and slope collapse, and stochastic Gault (1974) [#]_ / Costello et al. (2018) [#]_ + Minton et al. (2019) [#]_ vertical gardening.

A ``save_action`` captures each interval's hillshaded basalt-fraction map alongside its mean compositional gradient profile (compared with the Clementine UV/VIS Grimaldi profile of Li & Mustard, 2000 [#]_), assembling the frames directly into a looping Matplotlib animation.

References
----------

.. [#] Huang, Y.-H., Minton, D.A., Hirabayashi, M., Elliott, J.R., Richardson, J.E., Fassett, C.I., Zellner, N.E.B., 2017. Heterogeneous impact transport on the Moon. Journal of Geophysical Research: Planets 122, 1158-1180. `doi:10.1002/2016JE005160 <https://doi.org/10.1002/2016JE005160>`_
.. [#] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
.. [#] Gault, D.E., Hörz, F., Brownlee, D.E., Hartung, J.B., 1974. Mixing of the lunar regolith, in: Proceedings of the 5th Lunar Science Conference. pp. 2365-2386. `ADS <https://ui.adsabs.harvard.edu/abs/1974LPSC....5.2365G/abstract>`__
.. [#] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
.. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#] Li, L., Mustard, J.F., 2000. Compositional gradients across mare-highland contacts: Importance and geological implication of lateral transport. Journal of Geophysical Research: Planets 105, 20431-20450. `doi:10.1029/1999JE001168 <https://doi.org/10.1029/1999JE001168>`_
"""
# cratermaker: prerender=true

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

import cratermaker as cm

# Clementine UV/VIS Grimaldi Crater mare/highland compositional gradient profile from
# Li & Mustard (2000) as plotted in Huang et al. (2017) Fig. 9 (distance in km, AMA in %).
LI_MUSTARD_2000_GRIMALDI_X_KM = np.arange(-23.5, 24.0, 0.5)
LI_MUSTARD_2000_GRIMALDI_AMA_PCT = np.array(
    [
        98.0,
        98.6,
        98.6,
        98.3,
        96.6,
        95.2,
        93.8,
        92.9,
        92.3,
        92.4,
        93.0,
        92.7,
        91.8,
        91.8,
        92.4,
        93.0,
        94.1,
        94.5,
        96.2,
        97.4,
        97.0,
        95.4,
        95.6,
        95.1,
        94.0,
        93.1,
        92.7,
        91.6,
        90.1,
        90.0,
        90.6,
        89.2,
        87.6,
        88.1,
        87.1,
        86.5,
        85.1,
        85.0,
        84.4,
        82.7,
        80.8,
        78.6,
        75.2,
        71.2,
        68.4,
        64.9,
        55.5,
        54.0,
        44.8,
        38.9,
        35.3,
        32.7,
        30.3,
        28.6,
        27.2,
        24.9,
        23.4,
        22.0,
        22.0,
        20.4,
        18.5,
        17.1,
        15.0,
        12.7,
        11.8,
        11.4,
        13.1,
        13.0,
        14.8,
        13.8,
        12.3,
        10.9,
        12.1,
        12.1,
        11.4,
        10.0,
        10.5,
        8.4,
        8.5,
        8.8,
        8.5,
        9.1,
        8.8,
        8.2,
        7.0,
        5.9,
        6.7,
        8.1,
        9.1,
        8.3,
        6.4,
        5.4,
        5.5,
        7.1,
        5.3,
    ],
    dtype=np.float64,
)

simdir = "simdata-6_1"

sim = cm.Simulation(
    sim_dir=simdir,
    surface="hireslocal",
    local_location=(0.0, 0.0),
    local_radius=20e3,
    resolution=100.0,
    do_rays=True,
    subsurface=["composition"],
    seed=23235112,
    overwrite=True,
    save_actions=[],
    quiet=True,
)

comp = sim.subsurface.composition
comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)

# Semi-infinite highland anorthosite basement everywhere; 3 km Grimaldi-scale mare fill (~200 km across)
comp.set_basement("anorthosite")
grimaldi_mare_diameter = 200e3
lon_rad = np.radians(sim.surface.face_lon)
lat_rad = np.radians(sim.surface.face_lat)
x_global = sim.surface.radius * lon_rad * np.cos(lat_rad)
y_global = sim.surface.radius * lat_rad
mare_mask = (x_global < 0.0) & (x_global >= -grimaldi_mare_diameter) & (np.abs(y_global) <= 0.5 * grimaldi_mare_diameter)
comp.add_initial_layer("basalt", thickness=np.where(mare_mask, 3000.0, 0.0))
comp.set_mixing("hybrid", excavation_ratio=0.1, secondary_factor=0.1)

huang_cmap = LinearSegmentedColormap.from_list("huang2017_mare", ["#d8d8d8", "#121212"])
rendered_frames: list[np.ndarray] = []


def capture_frame(interval: int | None = None, **_kwargs) -> None:
    """Render one interval's hillshade + mean profile frame directly into an RGBA buffer."""
    basalt_pct = np.asarray(comp.surface_fraction("basalt", depth=1.0), dtype=np.float32) * 100.0
    local = sim.surface.local
    r_km = local.region_radius / 1e3

    fig, (ax_map, ax_prof) = plt.subplots(
        1,
        2,
        figsize=(10.5, 4.8),
        dpi=110,
        gridspec_kw={"width_ratios": [1.1, 1.0]},
        constrained_layout=True,
    )
    elapsed_label = sim.labelmaker(interval=interval, time_label=False, elapsed_label=True, compact=True)
    local.plot(
        plot_style="hillshade",
        variable=basalt_pct,
        variable_name="Basalt Fraction (AMA)",
        units="%",
        cmap=huang_cmap,
        vmin=0.0,
        vmax=100.0,
        label=elapsed_label,
        colorbar=True,
        scalebar=True,
        show=False,
        save=False,
        ax=ax_map,
    )
    ax_map.set_title("Surface Mare Fraction")

    tp = comp.plot_transect(
        "basalt",
        depth=1.0,
        bin_width=500.0,
        min_count=20,
        xlim=(-r_km, r_km),
        ylim=(0.0, 100.0),
        xlabel="Distance, km",
        ylabel="AMA, %",
        title="Mean Compositional Profile",
        contact_x=0.0,
        left_label="Mare",
        right_label="Highland",
        ax=ax_prof,
        show=False,
        save=False,
        return_plot=True,
    )
    in_range = (-r_km <= LI_MUSTARD_2000_GRIMALDI_X_KM) & (r_km >= LI_MUSTARD_2000_GRIMALDI_X_KM)
    tp.add_reference(
        LI_MUSTARD_2000_GRIMALDI_X_KM[in_range],
        LI_MUSTARD_2000_GRIMALDI_AMA_PCT[in_range],
        label="Li & Mustard (2000) Grimaldi",
    )
    ax_prof.legend(frameon=False, loc="upper right", fontsize=9)

    fig.canvas.draw()
    frame_rgba = np.asarray(fig.canvas.buffer_rgba()).copy()
    rendered_frames.append(frame_rgba)
    plt.close(fig)


sim.add_save_action({capture_frame: {}})

# Run 3.5 Ga of post-mare lunar cratering with 350 saved intervals for a smooth animation
sim.largest_crater = 100e3
sim.run(time_start=3500.0, time_end=0.0, time_interval=10)

# Linger briefly on the final frame, then build the animation directly
rendered_frames.extend([rendered_frames[-1]] * 4)

h, w = rendered_frames[0].shape[:2]
anim_fig = plt.figure(figsize=(w / 110.0, h / 110.0), dpi=110)
anim_ax = anim_fig.add_axes([0.0, 0.0, 1.0, 1.0])
anim_ax.axis("off")
artists = [[anim_ax.imshow(frame, animated=True)] for frame in rendered_frames]
anim = animation.ArtistAnimation(anim_fig, artists, interval=400, repeat=True, blit=True)
plt.show()
