"""
Impact Glass Spherule Age Distributions (Huang et al., 2018)
============================================================

.. rubric:: By David Minton

This example uses Cratermaker's |Subsurface| age-binned impact-product engine to reproduce the core result of Huang et al. (2018) [#]_: under a **constant** 3.0 Ga lunar impact flux, shallow Apollo-like regolith sampling (10 cm depth) produces a strong apparent excess of young (<500 Ma) impact glass spherules when fresh glass is deposited distally in crater rays (>10 crater radii), whereas deeper sampling (1–3 m) recovers the true uniform age distribution.

Each simulation tracks impact glass spherules in 50 Ma age bins (0–3000 Ma), coupling:

- Abramov et al. (2012) [#]_ melt-zone production (``model="huang2018_glass"``),
- Zone I (melt) and Zone III (shock > 5 GPa) destruction of preexisting glass vs. Zone II survival,
- Distal onset-distance cutoff (``onset_radius_ratio`` = 0, 3, 10, and 20 crater radii), and
- Crater rays as modeled by Blevins et al. (2025a) [#]_ (``do_rays=True``), lateral diffusion/slope collapse, and a hybrid model of vertical gardening based on Costello et al. (2018) [#]_ but with a treatment of ray-like distal/secondary effects derived from the model of Minton et al. (2019) [#]_ vertical gardening.

References
----------

.. [#] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Fassett, C.I., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
.. [#] Abramov, O., Wong, S.M., Kring, D.A., 2012. Differential melt scaling for oblique impacts on terrestrial planets. Icarus 218, 906-916. `doi:10.1016/j.icarus.2011.12.022 <https://doi.org/10.1016/j.icarus.2011.12.022>`_
.. [#] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
.. [#] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
.. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
"""
# cratermaker: prerender=true

import tempfile

import matplotlib.pyplot as plt
import numpy as np

import cratermaker as cm


def run_glass_ensemble(
    *,
    onset_radius_ratio: float = 10.0,
    n_runs: int = 4,
    depths: tuple[float, ...] = (0.10, 1.0, 3.0),
    time_start: float = 3000.0,
    bin_width: float = 50.0,
    sigma: float = 50.0,
    local_radius: float = 5e3,
    pix: float = 250.0,
    largest_crater: float = 30e3,
    base_seed: int = 100,
) -> dict[float, dict[str, np.ndarray]]:
    """Run an ensemble of independent 3 Ga simulations and average the impact-glass age PDFs."""
    accum_abund: dict[float, np.ndarray | None] = {d: None for d in depths}
    bin_centers = None
    ages_grid = None

    for i in range(n_runs):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cm.Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=local_radius,
                resolution=pix,
                do_rays=True,
                subsurface=["composition"],
                seed=base_seed + i,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("regolith", bulk_density=2700.0, albedo=0.20)
            comp.add_material("impact glass", bulk_density=2800.0, albedo=0.15, track_age=True)
            comp.set_basement("regolith")
            comp.set_age_bins(time_start=time_start, time_end=0.0, bin_width=bin_width)
            comp.set_production(
                "impact glass",
                model="huang2018_glass",
                glass_fraction=0.05,
                onset_radius_ratio=onset_radius_ratio,
            )
            comp.set_mixing("hybrid", excavation_ratio=0.1, secondary_factor=0.1)

            sim.largest_crater = largest_crater
            sim.run(time_start=time_start, time_end=0.0, n_intervals=6)

            for d in depths:
                res = comp.age_distribution("impact glass", depth=d, sigma=sigma)
                bin_centers = res["bin_centers"]
                ages_grid = res["ages"]
                if accum_abund[d] is None:
                    accum_abund[d] = res["abundances"].copy()
                else:
                    accum_abund[d] += res["abundances"]

    out: dict[float, dict[str, np.ndarray]] = {}
    for d in depths:
        mean_ab = accum_abund[d] / n_runs
        total = float(mean_ab.sum())
        rel_prob = np.zeros_like(ages_grid)
        if total > 0.0:
            weights = mean_ab / total
            diff = ages_grid[:, None] - bin_centers[None, :]
            rel_prob = np.sum(
                weights[None, :] * np.exp(-0.5 * (diff / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma),
                axis=1,
            )
            area = float(np.trapezoid(rel_prob, ages_grid))
            if area > 0.0:
                rel_prob /= area
        out[d] = {
            "bin_centers": bin_centers,
            "abundances": mean_ab,
            "ages": ages_grid,
            "relative_probability": rel_prob,
        }
    return out


# 1. Sampling-depth sweep at onset = 10 R (Huang et al., 2018, Fig. 4a-b vs 4e-f)
depth_results = run_glass_ensemble(onset_radius_ratio=10.0, n_runs=4, depths=(0.10, 1.0, 3.0))

# 2. Onset-distance sweep at 10 cm sampling depth (Fig. 4c-f)
onset_values = (0.0, 3.0, 10.0, 20.0)
onset_results: dict[float, dict[str, np.ndarray]] = {}
for onset in onset_values:
    if onset == 10.0:
        onset_results[onset] = depth_results[0.10]
    else:
        onset_results[onset] = run_glass_ensemble(onset_radius_ratio=onset, n_runs=4, depths=(0.10,))[0.10]

from cratermaker.utils.plotting_utils import AgeDistributionPlot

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
