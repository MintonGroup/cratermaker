"""
Realistic crater morphology across sizes
========================================

.. rubric:: By David Minton

This example shows fresh craters made with the "realmoon" morphology model across the range of lunar crater sizes: a simple crater, a crater at the simple-to-complex transition, a complex crater, and a multiring basin.

Each crater is emplaced at the center of its own simulation using the "hireslocal" surface, which has a high resolution local region surrounded by a coarser superdomain covering the rest of the Moon. The local region is scaled to the size of each crater, with a radius equal to the crater diameter, so each crater and its continuous ejecta blanket fill the view at the same relative resolution. The images are generated with the simulation's own ``plot`` method, which draws a hillshade of the local region.

The "realmoon" model starts from the "basicmoon" crater (compare with the previous example) and warps it by an irregular rim outline, then adds a random field of terraces, slumps, and floor, wall, and ejecta texture. The outline and the field are drawn from an empirical spectral model of fresh lunar craters (the H-field model; Du et al., 2024, 2025 [#du_spectral_2024]_ [#du_spectral_2025]_), which depends on morphology type and size. Central peaks are built on the surface from a patchy population of columns whose flanks collapse to the critical slope (the angle of repose). Above about 200 km in diameter, central peaks open into peak rings, and multiring basins also get an outer ring scarp, set by the crater's ``scarp_radius``, ``scarp_height``, and ``scarp_width`` (calibrated to GRAIL-identified lunar basin rings; Neumann et al., 2015 [#neumann_lunar_2015]_). The resolution the field is drawn to can be set with the ``hfield_pix`` option, and a different H-field model can be loaded with the ``hfield_model_file`` option.

References
----------

.. [#du_spectral_2024] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2024. Spectral Analysis of the Morphology of Fresh Lunar Craters I: Rim Crest, Floor, and Rim Flank Outlines. Journal of Geophysical Research: Planets 129, e2024JE008357. `doi:10.1029/2024JE008357 <https://doi.org/10.1029/2024JE008357>`_
.. [#du_spectral_2025] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2025. Spectral Analysis of the Morphology of Fresh Lunar Craters II: Two-Dimensional Surface Elevations of the Continuous Ejecta, Wall, and Floor. Journal of Geophysical Research: Planets 130, e2024JE008890. `doi:10.1029/2024JE008890 <https://doi.org/10.1029/2024JE008890>`_
.. [#neumann_lunar_2015] Neumann, G.A., Zuber, M.T., Wieczorek, M.A., Head, J.W., Baker, D.M.H., Solomon, S.C., Smith, D.E., Lemoine, F.G., Mazarico, E., Sabaka, T.J., Goossens, S.J., Melosh, H.J., Phillips, R.J., Asmar, S.W., Konopliv, A.S., Williams, J.G., Sori, M.M., Soderblom, J.M., Miljković, K., Andrews-Hanna, J.C., Nimmo, F., Kiefer, W.S., 2015. Lunar impact basins revealed by Gravity Recovery and Interior Laboratory measurements. Science Advances 1, e1500852. `doi:10.1126/sciadv.1500852 <https://doi.org/10.1126/sciadv.1500852>`_
"""

import matplotlib.pyplot as plt

from cratermaker import Scaling, Simulation

# Number of pixels across the radius of the local region. This sets the resolution of each crater relative to its size.
pixels_per_radius = 500

# Each crater gets its own simulation directory. The transitional crater diameter is the nominal simple-to-complex transition
# diameter of the lunar scaling model.
examples = {
    "Simple": 4e3,
    "Transitional": Scaling(target="Moon").transition_nominal,
    "Complex": 100e3,
    "Multiring basin": 700e3,
}

fig, axes = plt.subplots(2, 2, figsize=(10, 10), layout="constrained")
for ax, (name, diameter) in zip(axes.flat, examples.items(), strict=True):
    sim = Simulation(
        surface="hireslocal",
        morphology="realmoon",
        sim_dir=f"simdata-4.7/{name.lower().replace(' ', '_')}",
        local_radius=diameter,
        resolution=diameter / pixels_per_radius,
        seed=4600,
        overwrite=True,
    )
    if name == "Transitional":
        sim.emplace(diameter=diameter, location=(0, 0), morphology_type="transitional")
    else:
        sim.emplace(diameter=diameter, location=(0, 0))
    sim.plot(label=f"{name} ({diameter / 1e3:.0f} km)", ax=ax, show=False, save=False, close_when_done=False)

plt.show()
