r"""
Simulating the equilibrium size-frequency distribution of small craters in the lunar maria
==========================================================================================

.. rubric:: By David Minton

This example demonstrates how the classic equilibrium size-frequency distribution observed in sub-kilometer craters develops in a lunar mare over 3.54 Gyr, reproducing the behavior shown in Minton et al. (2019) [#minton_equilibrium_2019]_ Supplemental Movies S11 and S12.

At small diameters, cumulative crater density climbs along the production function until distal ejecta burial, secondary-crater ray degradation, and direct cookie-cutting balance fresh crater production along the :math:`N_{>D} \propto D^{-2}` empirical lunar mare equilibrium curve (:math:`n_{\mathrm{eq},1} = 0.0084`). Craters are emplaced with distal extent :math:`f_e = 10` crater radii using Cratermaker's default layered Gaussian ray model of Blevins et al. (2025) [#blevins_apollo_2025]_ (``ray_model="Blevins25"``) with smoothed radial ray tips, where ray passages from larger regional impacts produce characteristic sawtooth excursions below the equilibrium curve followed by recovery along the production slope.

To keep the :math:`1\text{ km}`-wide mare counting unit representative of an un-obliterated mare patch, we configure four nested tiers of :py:attr:`~cratermaker.core.simulation.Simulation.protected_zones`:

1. **Local mare patch** (all times): excludes craters larger than :math:`350\text{ m}` whose rims (:math:`1\,R` standoff) would directly overlap and reset the :math:`500\text{ m}`-radius study patch, while allowing distal ejecta and ray degradation from exterior craters of all sizes.
2. **Post-Orientale mare epoch** (:math:`< 3.54\text{ Ga}`): excludes basin-forming impacts (:math:`D \ge 150\text{ km}`) within :math:`2000\text{ km}` (plus :math:`20` crater radii of standoff), reflecting the absence of new impact basins after mare emplacement.
3. **Copernican regional zone** (:math:`< 800\text{ Ma}`): excludes impacts as large as Copernicus (:math:`D \ge 90\text{ km}`) within :math:`500\text{ km}` (plus :math:`15` crater radii of standoff).
4. **Recent ray shield** (:math:`< 150\text{ Ma}`): excludes impacts as large as Tycho (:math:`D \ge 85\text{ km}`) within :math:`1000\text{ km}` and complex rayed impacts (:math:`D \ge 30\text{ km}`) within :math:`250\text{ km}` (plus :math:`15` crater radii) right before the present.

References
----------
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.-H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
"""

# cratermaker: prerender=true
import matplotlib.animation as animation
import matplotlib.pyplot as plt
import numpy as np

from cratermaker import Simulation

AGE = 3540.0  # Total mare simulation age in My
N_INTERVALS = 100  # Uniform steps in cumulative crater production (dimensionless time X)
FPS = 12

sim = Simulation(
    surface="hireslocal",
    sim_dir="simdata-5_3",
    resolution=5.0,
    local_radius=1000.0,
    fe=10.0,
    seed=32210964,
    save_observed=True,
    save_emplaced=True,
    save_actions=[],
    overwrite=True,
)

# 1. Main local mare patch: keep craters > 350 m from overlapping the 500 m-radius study area
sim.add_protected_zone(
    radius=500.0,
    max_diameter=350.0,
    standoff_radii=1.0,
    name="local_mare_patch",
)

# 2. Post-Orientale mare epoch (< 3.54 Ga): no new >= 150 km impact basins formed on the Moon after mare emplacement
sim.add_protected_zone(
    radius=2000.0e3,
    max_diameter=150.0e3,
    standoff_radii=20.0,
    name="post_orientale_basins",
)

# 3. Surrounding region (< 800 Ma): exclude Copernicus-scale (D >= 90 km) and larger impacts
sim.add_protected_zone(
    radius=500.0e3,
    max_diameter=90.0e3,
    standoff_radii=15.0,
    time_start=800.0,
    name="post_copernicus",
)

# 4. Wider surrounding region (< 150 Ma): exclude Tycho-scale (D >= 85 km) and nearby >= 30 km rayed impacts
sim.add_protected_zone(
    radius=1000.0e3,
    max_diameter=85.0e3,
    standoff_radii=15.0,
    time_start=150.0,
    name="post_tycho",
)
sim.add_protected_zone(
    radius=250.0e3,
    max_diameter=30.0e3,
    standoff_radii=15.0,
    time_start=150.0,
    name="recent_regional_rays",
)

panel_frames: list[np.ndarray] = []


def capture_equilibrium_frame(interval: int | None = None, **_kwargs) -> None:
    """Render side-by-side hillshade and CSFD panels for the current interval into an RGB frame."""
    fig, _ = sim.plot_panels(
        panels=("hillshade", "csfd"),
        interval=interval,
        dpi=120,
        show=False,
        save=False,
    )
    fig.canvas.draw()
    frame = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    panel_frames.append(frame)


sim.add_save_action({capture_equilibrium_frame: {}})

sim.run(age=AGE, n_intervals=N_INTERVALS)

h, w = panel_frames[0].shape[:2]
anim_fig = plt.figure(figsize=(w / 100.0, h / 100.0), dpi=100)
anim_ax = anim_fig.add_axes((0.0, 0.0, 1.0, 1.0))
anim_ax.axis("off")
artists = [[anim_ax.imshow(frame, animated=True)] for frame in panel_frames]
anim = animation.ArtistAnimation(anim_fig, artists, interval=1000 / FPS, repeat_delay=2000, blit=True)

sim.plot_dir.mkdir(parents=True, exist_ok=True)
anim.save(sim.plot_dir / "mare_equilibrium.mp4", fps=FPS)

plt.show()
