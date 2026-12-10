"""
Impact Glass Spherule Age Distributions (Huang et al., 2018)
============================================================

.. rubric:: By David Minton

This example uses Cratermaker's |Subsurface| age-binned impact-product engine to reproduce the core result of Huang et al. (2018) [#huang_no_2018]_: under a **constant** 3.0 Ga lunar impact flux, shallow Apollo-like regolith sampling (10 cm depth) produces a strong apparent excess of young (<500 Ma) impact glass spherules when fresh glass is deposited distally in crater rays (>10 crater radii), whereas deeper sampling (1–3 m) recovers the true uniform age distribution.

Each simulation tracks impact glass spherules in 50 Ma age bins (0–3000 Ma), coupling:

- Abramov et al. (2012) [#abramov_differential_2012]_ melt-zone production (``model="huang2018_glass"``),
- Zone I (melt) and Zone III (shock > 5 GPa) destruction of preexisting glass vs. Zone II survival,
- Distal onset-distance cutoff (``onset_radius_ratio`` = 0, 3, 10, and 20 crater radii), and
- Crater rays as modeled by Huang et al. (2017) [#huang_heterogeneous_2017]_ (``do_rays=True, ray_model="Huang17"``), lateral diffusion/slope collapse, and a hybrid model of vertical gardening based on Costello et al. (2018) [#costello_mixing_2018]_ but with a treatment of ray-like distal/secondary effects derived from the model of Minton et al. (2019) [#minton_equilibrium_2019]_ vertical gardening.

References
----------

.. [#huang_no_2018] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Fassett, C.I., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
.. [#abramov_differential_2012] Abramov, O., Wong, S.M., Kring, D.A., 2012. Differential melt scaling for oblique impacts on terrestrial planets. Icarus 218, 906-916. `doi:10.1016/j.icarus.2011.12.022 <https://doi.org/10.1016/j.icarus.2011.12.022>`_
.. [#huang_heterogeneous_2017] Huang, Y.-H., Minton, D.A., Hirabayashi, M., Elliott, J.R., Richardson, J.E., Fassett, C.I., Zellner, N.E.B., 2017. Heterogeneous impact transport on the Moon. Journal of Geophysical Research: Planets 122, 1158-1180. `doi:10.1002/2016JE005160 <https://doi.org/10.1002/2016JE005160>`_
.. [#costello_mixing_2018] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
.. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
"""
# cratermaker: prerender=true

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import cratermaker as cm
from cratermaker.components.subsurface.composition import CompositionModel
from cratermaker.utils.plotting_utils import AgeDistributionPlot


def run_huang2018_ensemble(
    *,
    onset_values: tuple[float, ...] = (0.0, 3.0, 10.0, 20.0),
    depths: tuple[float, ...] = (0.10, 1.0, 3.0),
    reference_onset: float = 10.0,
    n_runs: int = 4,
    time_start: float = 3000.0,
    bin_width: float = 50.0,
    sigma: float = 50.0,
    local_radius: float = 5e3,
    pix: float = 25.0,
    largest_crater: float = 30e3,
    base_seed: int = 100,
) -> tuple[dict[float, dict[str, np.ndarray]], dict[float, dict[str, np.ndarray]]]:
    """Run a 4-seed ensemble of 3 Ga simulations tracking all glass onset distances simultaneously."""
    depth_runs: dict[float, list[dict[str, np.ndarray]]] = {d: [] for d in depths}
    onset_runs: dict[float, list[dict[str, np.ndarray]]] = {onset: [] for onset in onset_values}
    mat_names = {onset: f"impact glass ({onset:g} R)" for onset in onset_values}

    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
        for i in range(n_runs):
            sim = cm.Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=local_radius,
                resolution=pix,
                do_rays=True,
                ray_model="Huang17",
                save_observed=False,
                save_emplaced=False,
                subsurface=["composition"],
                seed=base_seed + i,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("regolith", bulk_density=2700.0, albedo=0.20)
            for onset in onset_values:
                comp.add_material(mat_names[onset], bulk_density=2800.0, albedo=0.15, track_age=True)
            comp.set_basement("regolith")
            comp.set_age_bins(time_start=time_start, time_end=0.0, bin_width=bin_width)
            for onset in onset_values:
                comp.set_production(
                    mat_names[onset],
                    model="huang2018_glass",
                    glass_fraction=0.05,
                    onset_radius_ratio=onset,
                )
            comp.set_mixing("hybrid", excavation_ratio=0.1, secondary_factor=0.1)

            sim.largest_crater = largest_crater
            sim.run(time_start=time_start, time_end=0.0, n_intervals=1)

            ref_mat = mat_names[reference_onset]
            for d in depths:
                depth_runs[d].append(comp.age_distribution(ref_mat, depth=d, sigma=sigma))
            for onset in onset_values:
                if onset == reference_onset and 0.10 in depths:
                    onset_runs[onset].append(depth_runs[0.10][-1])
                else:
                    onset_runs[onset].append(comp.age_distribution(mat_names[onset], depth=0.10, sigma=sigma))

    depth_results = {
        d: CompositionModel.average_age_distributions(runs, sigma=sigma) for d, runs in depth_runs.items()
    }
    onset_results = {
        onset: (
            depth_results[0.10]
            if (onset == reference_onset and 0.10 in depth_results)
            else CompositionModel.average_age_distributions(runs, sigma=sigma)
        )
        for onset, runs in onset_runs.items()
    }
    return depth_results, onset_results


depth_results, onset_results = run_huang2018_ensemble()

fig, (ax_depth, ax_onset) = plt.subplots(1, 2, figsize=(11.5, 4.6), constrained_layout=True)

p_depth = AgeDistributionPlot(ax=ax_depth)
depth_styles = [
    (0.10, "10 cm (Apollo scoop)", "#111111", 2.0),
    (1.0, "1 m", "#1b9e77", 1.5),
    (3.0, "3 m", "#7570b3", 1.5),
]
for d, label, color, lw in depth_styles:
    r = depth_results[d]
    p_depth.add_distribution(r, label=label, color=color, linewidth=lw)
    young_frac = float(r["abundances"][r["bin_centers"] < 500.0].sum() / max(r["abundances"].sum(), 1e-30))
    print(f"onset=10R, depth={d:4.2f} m -> fraction < 500 Ma: {100.0 * young_frac:5.1f}% (uniform = 16.7%)")
p_depth.add_reference_age(500.0).finalize(xlim=(0.0, 3000.0), title="Effect of Sampling Depth (Onset = 10 R)")

p_onset = AgeDistributionPlot(ax=ax_onset)
onset_styles = [
    (0.0, "Onset = 0 R (all ejecta)", "#7570b3", 1.4),
    (3.0, "Onset = 3 R (continuous ejecta)", "#1b9e77", 1.4),
    (10.0, "Onset = 10 R", "#d95f02", 1.7),
    (20.0, "Onset = 20 R (microtektite-like)", "#111111", 2.0),
]
for onset, label, color, lw in onset_styles:
    r = onset_results[onset]
    p_onset.add_distribution(r, label=label, color=color, linewidth=lw)
    young_frac = float(r["abundances"][r["bin_centers"] < 500.0].sum() / max(r["abundances"].sum(), 1e-30))
    print(f"depth=0.10 m, onset={onset:4.1f} R -> fraction < 500 Ma: {100.0 * young_frac:5.1f}% (uniform = 16.7%)")
p_onset.add_reference_age(500.0).finalize(xlim=(0.0, 3000.0), title="Effect of Glass Onset Distance (Depth = 10 cm)")

plt.show()
