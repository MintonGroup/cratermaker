"""
Load a DEM of Phobos
====================

.. rubric:: By Leo Minton

This example shows how to load arbitrary DEM data onto a surface. The :py:meth:`~cratermaker.components.surface.Surface.update_elevation` method accepts a URL or a path to any raster file that can be read by rasterio (such as a GeoTIFF), and interpolates its elevation values onto the surface mesh.

"""

from cratermaker import Simulation

simdir = "simdata-1_7"

# We pass overwrite=True so re-running the example cleanly replaces previous output.
sim = Simulation(
    target="Phobos",
    surface="icosphere",
    sim_dir=simdir,
    grid_level=7,
    overwrite=True,
)

sim.surface.update_elevation("https://planetarymaps.usgs.gov/mosaic/Phobos_ME_HRSC_DEM_Global_2ppd.tif", overwrite=True)

sim.show3d()
