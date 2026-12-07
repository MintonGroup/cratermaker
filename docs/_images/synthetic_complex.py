from cratermaker import Simulation

location = (-20.083686009550895, 9.667531660934062)
radius = 49383.4112315358
local_radius = 3 * radius
resolution = local_radius / 500

sim = Simulation(
    sim_dir="copernicus_synthetic",
    surface="hireslocal",
    local_location=location,
    local_radius=local_radius,
    resolution=resolution,
    ask_overwrite=False,
    reset=True,
)
sim.emplace(radius=radius, location=location)
sim.plot(filename="synthetic_complex.png", show=False, save=True, label=None)
