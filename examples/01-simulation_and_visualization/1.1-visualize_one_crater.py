"""
Manually emplace a single crater on the Moon and visualize it with PyVista
==========================================================================

.. rubric:: By David Minton

This example shows how to emplace a single large crater on the Moon using Cratermaker's `Simulation.emplace()` method. The crater is defined with a specific diameter and location. The resulting surface is visualized using PyVista.

"""

import cratermaker as cm

simdir = "simdata-1_1"

# Note, that for these examples we pass ask_overwrite=False and reset=True to the Simulation constructor. This will suppress
# prompts that ask the user if they want to overwrite existing files, which would prevent these examples from running on their
# own when building the documentation pages. Alternatively, calling cm.cleanup(simdir) will remove all pre-existing output files.
sim = cm.Simulation(gridlevel=6, simdir=simdir, ask_overwrite=False, reset=True)
sim.emplace(diameter=500e3, location=(15, 30))
sim.show3d(variable_name="face_elevation", cmap="cividis")

# The default examples use low resolution grids in order to render for the docum
