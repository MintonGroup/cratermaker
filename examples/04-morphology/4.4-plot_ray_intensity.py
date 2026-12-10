r"""
Plot the ray intensity maps for a crater
========================================

.. rubric:: By David Minton

This example compares the three ejecta ray-intensity models available in the ``"basicmoon"`` (and ``"realmoon"``) morphology models:

- ``"Huang17"`` (Huang et al., 2017 [#huang_heterogeneous_2017]_; Gielis, 2003 [#gielis_generic_2003]_): A Gielis Superformula indicator combining spike-like and flowery ray patterns outside the continuous ejecta blanket (:math:`r > 3 r_c`), normalized by the active ray-area fraction so the azimuthal mean equals unity at every radius.
- ``"Minton19"`` (Minton et al., 2019 [#minton_equilibrium_2019]_): A single-layer (:math:`N_{\text{patt}} = 1`, :math:`N_{\max} = 16`) narrow Gaussian ray pattern whose individual ray lengths follow a power-law distribution between :math:`3 r_{\min}` and :math:`f_e r_c`.
- ``"Blevins25"`` (Blevins et al., 2025 [#blevins_apollo_2025]_, default): A multi-layer (:math:`N_{\text{patt}} = 8`, :math:`N_{\max} = 5`) superposition of narrow Gaussian ray patterns that produces overlapping ray filaments of varying width and length.

Each model is evaluated on a 2D Cartesian grid normalized to the crater radius :math:`r_c` using the compiled Rust ``ray_intensity`` function and plotted on a shared linear color scale.

Note that in typical simulations, ``Morphology`` is coupled directly to a ``Surface`` through :py:class:`~cratermaker.Simulation`, which modulates both ejecta thickness and distal topographic degradation automatically during crater emplacement. Here we evaluate ``morphology.ray_intensity`` directly on a uniform grid to visualize the underlying intensity functions.

References
----------
.. [#huang_heterogeneous_2017] Huang, Y.-H., Minton, D.A., Hirabayashi, M., Elliott, J.R., Richardson, J.E., Fassett, C.I., Zellner, N.E.B., 2017. Heterogeneous impact transport on the Moon. Journal of Geophysical Research: Planets 122, 1158-1180. `doi:10.1002/2016JE005160 <https://doi.org/10.1002/2016JE005160>`_
.. [#gielis_generic_2003] Gielis, J., 2003. A generic geometric transformation that unifies a wide range of natural and abstract shapes. American Journal of Botany 90, 333-338. `doi:10.3732/ajb.90.3.333 <https://doi.org/10.3732/ajb.90.3.333>`_
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
.. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.-H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
"""

import matplotlib.pyplot as plt
import numpy as np

from cratermaker import Morphology

simdir = "simdata-4_4"
seed = 51940283
grid_size = 1000
rmax = 20.0

# Because we are not explicitly passing a Surface object, the Morphology constructor generates a default coarse surface.
morphology = Morphology(
    "basicmoon",
    sim_dir=simdir,
    grid_level=4,
    fe=rmax,
    ejecta_truncation=rmax,
    do_rays=True,
    seed=seed,
    overwrite=True,
)
crater = morphology.Crater(radius=10.0e3, ray_seed=seed)
rc = crater.radius

extent = rmax * rc
coords = np.linspace(-extent, extent, grid_size)
xx, yy = np.meshgrid(coords, coords)

# Convert Cartesian to polar coordinates. Bearings are measured clockwise from north (+y) toward east (+x), from 0 to 360 degrees.
r = np.hypot(xx, yy)
theta = np.degrees(np.arctan2(xx, yy)) % 360.0

ray_models = [
    ("Huang17", "Huang17 (Huang et al., 2017)"),
    ("Minton19", "Minton19 (Minton et al., 2019)"),
    ("Blevins25", "Blevins25 (Blevins et al., 2025)"),
]

fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.5), sharex=True, sharey=True, layout="constrained")

vmax = 6.0
im = None
for ax, (model_name, title) in zip(axes, ray_models, strict=True):
    morphology.ray_model = model_name
    intensity = morphology.ray_intensity(crater, r, theta)
    im = ax.imshow(
        intensity,
        vmin=0.0,
        vmax=vmax,
        origin="lower",
        extent=[-rmax, rmax, -rmax, rmax],
        cmap="inferno",
    )
    ax.set_xlabel("$x / r_c$")
    ax.set_title(title)

axes[0].set_ylabel("$y / r_c$")
fig.colorbar(im, ax=axes, label="Ray Intensity", extend="max", shrink=0.9)

plt.show()

