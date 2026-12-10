"""
Create a DataSurface centered on Kepler crater
==============================================

.. rubric:: By David Minton

This example demonstrates how to use the DataSurface to fetch real lunar DEM data (derived from LRO LOLA [#smith_initial_2010]_ and SELENE/LOLA SLDEM2015 [#barker_new_2016]_ mosaics) for a local region on the Moon. In this case, we center the surface on Kepler crater (321.9913E, 8.121N) with a radius of 50 km and a resolution of 200 m/pix. We then visualize the surface using PyVista both with and without the superdomain.

References
----------

.. [#smith_initial_2010] Smith, D.E., Zuber, M.T., Neumann, G.A., Lemoine, F.G., Mazarico, E., Torrence, M.H., McGarry, J.F., Rowlands, D.D., Head, J.W., Duxbury, T.H., Aharonson, O., Lucey, P.G., Robinson, M.S., Barnouin, O.S., Cavanaugh, J.F., Sun, X., Liiva, P., Mao, D.-d., Smith, J.C., Bartels, A.E., 2010. Initial observations from the Lunar Orbiter Laser Altimeter (LOLA). Geophysical Research Letters 37, L18204. `doi:10.1029/2010GL043751 <https://doi.org/10.1029/2010GL043751>`_
.. [#barker_new_2016] Barker, M.K., Mazarico, E., Neumann, G.A., Zuber, M.T., Haruyama, J., Smith, D.E., 2016. A new lunar digital elevation model from the Lunar Orbiter Laser Altimeter and SELENE Terrain Camera. Icarus 273, 346-355. `doi:10.1016/j.icarus.2015.07.039 <https://doi.org/10.1016/j.icarus.2015.07.039>`_
"""

from cratermaker import Surface

simdir = "simdata-1_5"

# We pass reset=True so re-running the example cleanly rebuilds the surface.
surface = Surface(
    "datasurface",
    local_location=(321.9913, 8.121),
    local_radius=50.0e3,
    resolution=200.0,
    sim_dir=simdir,
    reset=True,
)
surface.show3d(superdomain=False)
surface.show3d(superdomain=True)
