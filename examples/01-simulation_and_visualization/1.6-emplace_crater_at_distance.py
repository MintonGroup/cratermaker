"""
Emplace a crater a specific distance and bearing from the center of a HiResLocalSurface
=======================================================================================

.. rubric:: By David Minton

This example shows how to emplace a crater at a specific distance and bearing from the center of a HiResLocalSurface using the new `relative_location` arguments that can be passed to the `emplace` method. This is useful to place a crater on a HiResLocalSurface at a specific location relative to the center without trying to figure out what lat,lon coordinates to use. In this example, we will emplace a sequence of craters in a spiral pattern. This is not meant to be a realistic planetary surface, but it looks pretty cool!

"""

import cratermaker as cm

simdir = "simdata-1_6"

# We pass overwrite=True so re-running the example cleanly replaces previous output.
sim = cm.Simulation(
    surface="hireslocal",
    sim_dir=simdir,
    local_location=(0, 0),
    resolution=4.0,
    local_radius=2000.0,
    save_observed=False,
    overwrite=True,
)

# Emplace craters in a spiral pattern with craters getting slightly larger as they get farther from the center
total_rotation = 3 * 360.0
ncraters = 36
bearing_spacing = int(total_rotation / ncraters)
distance_spacing = sim.surface.local_radius / ncraters
for i in range(ncraters):
    bearing = i * bearing_spacing
    distance = i * distance_spacing
    diameter = 50.0 + i * 2.5
    sim.emplace(diameter=diameter, relative_location={"distance": distance, "bearing": bearing})

# Press the "t" key in the interactive window to toggle circles showing the emplaced craters (there are no observed craters
# to show with the "c" key, because save_observed=False)
sim.show3d(variable_name="face_elevation", cmap="cividis")
