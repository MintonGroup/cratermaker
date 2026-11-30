from cratermaker import Simulation

location = (-20.083686009550895, 9.667531660934062)
radius = 49383.4112315358
local_radius = 3 * radius
pix = local_radius / 500

sim = Simulation(
    simdir="copernicus",
    surface="datasurface",
    local_location=location,
    local_radius=local_radius,
    pix=pix,
    ask_overwrite=False,
    reset=True,
)
sim.plot(filename="datasurface_copernicus.png", show=False, save=True, label=None)
