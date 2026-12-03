"""
Manually emplace a single crater on the Moon and visualize it with PyVista
==========================================================================

.. rubric:: By David Minton

This example shows how to emplace a single large crater on the Moon using Cratermaker's `Simulation.emplace()` method. The crater is defined with a specific diameter and location. The resulting surface is visualized using PyVista.

"""

import cratermaker as cm

simdir = "simdata-1_1"

# We pass overwrite=True so re-running the example cleanly replaces previous output.
sim = cm.Simulation(sim_dir=simdir, overwrite=True)
sim.emplace(diameter=500e3, location=(15, 30))
sim.show3d(variable_name="face_elevation", cmap="cividis")
