"""
Measure full crater morphometric parameters in Rust
===================================================

.. rubric:: By David Minton

This example demonstrates how to measure the complete suite of axisymmetric and 3-D crater morphometric parameters and 1-sigma uncertainties directly from surface topography in Rust using :py:meth:`Simulation.measure_morphometry() <cratermaker.core.simulation.Simulation.measure_morphometry>` and :py:meth:`Surface.measure_morphometry() <cratermaker.components.surface.Surface.measure_morphometry>`.

We emplace a :math:`D = 40` km complex lunar crater with a central peak and a tilted flat floor onto a |HiResLocalSurface|, followed by a younger :math:`D = 8` km simple crater superposed directly on its eastern rim. We then demonstrate both execution modes:

1. **Saved catalog mode**: Calling ``sim.measure_morphometry()`` with no arguments evaluates all saved emplaced craters in parallel using their ``crater_id`` face tags and initial morphometry values, returning a :py:class:`~cratermaker.components.counting.MeasuredMorphometryBatch` that converts directly to a ``pandas.DataFrame`` or ``xarray.Dataset``.
2. **Standalone crater probe**: Passing an untagged :py:class:`~cratermaker.components.crater.Crater` object with only ``diameter`` and ``location`` to ``sim.surface.measure_morphometry(...)`` measures the topography around that coordinate without relying on simulation history or ``crater_id`` tags.
"""
# cratermaker: prerender=true

import matplotlib.pyplot as plt

import cratermaker as cm

sim = cm.Simulation(
    sim_dir=None,
    target="Moon",
    surface="hireslocal",
    morphology="basicmoon",
    local_location=(0.0, 0.0),
    local_radius=65.0e3,
    resolution=350.0,
    seed=42,
    do_slope_collapse=False,
    save_actions=[],
    quiet=True,
)

# Emplace a 40 km complex crater with prescribed rim height, central peak, and tilted floor
c_complex = sim.crater(
    name="TargetComplex",
    diameter=40.0e3,
    location=(0.0, 0.0),
    rim_height=920.0,
    floor_elevation=-2150.0,
    peak_height=780.0,
    peak_width=1700.0,
    floor_tilt=1.6,
    floor_tilt_bearing=60.0,
    conserve_volume=False,
)
sim.emplace(c_complex, conserve_volume=False)

# Superpose a younger 8 km simple crater directly onto the eastern rim of the complex crater
sim.emplace(
    diameter=8.0e3,
    relative_location={"distance": 19.6e3, "bearing": 90.0},
    monte_carlo=False,
)

# %%
# Mode 1: Batch-measure all saved emplaced craters using ``crater_id`` tags
# -------------------------------------------------------------------------
# Calling ``sim.measure_morphometry()`` evaluates every saved crater in parallel in Rust and returns a
# ``MeasuredMorphometryBatch`` container supporting ``.by_id()``, ``.to_dataframe()``, and ``.to_xarray()``.

batch = sim.measure_morphometry()
df = batch.to_dataframe()
print(
    df[
        [
            "morphology_type",
            "diameter",
            "rim_height",
            "rim_height_std",
            "floor_elevation",
            "depth",
            "peak_height",
            "floor_tilt",
        ]
    ].to_string(index=False)
)

fit_tagged = batch.by_id()[int(c_complex.id)]
print("\nDetailed complex crater fit (Mode 1, tagged):")
print(fit_tagged)

# %%
# Mode 2: Measure directly with an untagged ``Crater`` probe on a ``Surface``
# ---------------------------------------------------------------------------
# On an imported DEM or arbitrary surface without emplacement history, pass a ``Crater`` specifying the
# approximate center ``location`` and ``diameter`` (nominal lunar scaling relations supply the initial guess).

probe = cm.Crater(diameter=40.0e3, location=(0.0, 0.0))
fit_probe = sim.surface.measure_morphometry(probe, use_tags=False)
print(
    f"\nUntagged probe recovery: rim_height = {fit_probe.rim_height:.1f} ± {fit_probe.rim_height_std:.1f} m "
    f"(prescribed {c_complex.rim_height:.1f} m), "
    f"floor_tilt = {fit_probe.floor_tilt:.2f}° towards {fit_probe.floor_tilt_bearing:.1f}° "
    f"(prescribed {c_complex.floor_tilt:.2f}° towards {c_complex.floor_tilt_bearing:.1f}°)"
)

# %%
# Plot the hillshaded topography alongside the measured radial profile fit
# ------------------------------------------------------------------------

fig, (ax_map, ax_prof) = plt.subplots(
    1,
    2,
    figsize=(13.5, 4.8),
    gridspec_kw={"width_ratios": [1.0, 1.15]},
    layout="constrained",
)

sim.surface.local.plot(
    plot_style="hillshade",
    variable_name="face_elevation",
    ax=ax_map,
    show=False,
    save=False,
    close_when_done=False,
    label="D = 40 km complex + 8 km rim impact",
)
fit_tagged.plot(ax=ax_prof, initial_crater=c_complex)
plt.show()
