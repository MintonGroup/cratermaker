"""
Track custom surface telemetry during a simulation with save actions
====================================================================

.. rubric:: By David Minton

When running simulations, you often want to compute custom diagnostics on intermediate states without having to reload every saved interval afterward. Cratermaker's ``save_actions`` hook lets you register any Python callable to run automatically each time an interval is saved.

In this example, we register a custom ``save_action`` that measures and logs the evolving **RMS topographic roughness** (standard deviation of local elevation), **mean regolith thickness**, and **observed crater count** at every interval during a 3.7 Ga lunar simulation. We then combine Cratermaker's built-in ``"hillshade"`` panel with a custom panel plotting our recorded telemetry via :py:meth:`~cratermaker.core.simulation.Simulation.plot_panels`.
"""

import numpy as np

from cratermaker import Simulation

simdir = "simdata-1_10"

sim = Simulation(
    surface="hireslocal",
    local_location=(0, 0),
    resolution=200.0,
    local_radius=20.0e3,
    sim_dir=simdir,
    overwrite=True,
    save_actions=[],
    seed=87398452,
)

# Record custom surface diagnostics at each saved interval
history: list[dict[str, float]] = []


def record_surface_telemetry(interval: int | None = None, **_kwargs) -> None:
    """Compute RMS elevation roughness and mean regolith thickness on the local surface."""
    local = sim.surface.local
    elev = np.asarray(local.face_elevation, dtype=np.float64)
    if "regolith_thickness" in local.uxds:
        reg = np.asarray(local.uxds["regolith_thickness"].values, dtype=np.float64)
    else:
        reg = np.zeros_like(elev)
    row = {
        "interval": int(sim.interval if interval is None else interval),
        "elapsed_gy": float(sim.elapsed_time) * 1e-3,
        "rms_elev_m": float(np.std(elev)),
        "mean_regolith_m": float(np.mean(reg)),
        "n_observed": int(sim.n_observed),
    }
    history.append(row)
    print(
        f"[iv {row['interval']:2d}] elapsed={row['elapsed_gy']:.2f} Ga | "
        f"RMS elev={row['rms_elev_m']:6.1f} m | mean regolith={row['mean_regolith_m']:5.1f} m | "
        f"observed={row['n_observed']}"
    )


sim.add_save_action({record_surface_telemetry: {}})

sim.run(age=3700, n_intervals=10)


def plot_telemetry(_sim, ax, _interval) -> None:
    """Custom panel plotting the RMS topographic roughness and mean regolith thickness."""
    t_gy = [r["elapsed_gy"] for r in history]
    rms_m = [r["rms_elev_m"] for r in history]
    reg_m = [r["mean_regolith_m"] for r in history]

    ax.plot(t_gy, rms_m, "-o", color="#2b8cbe", lw=1.8, ms=4.5, label="RMS elevation (m)")
    ax.set_xlabel("Elapsed Time (Ga)")
    ax.set_ylabel("RMS Elevation Roughness (m)", color="#2b8cbe")
    ax.tick_params(direction="in", top=True)

    ax2 = ax.twinx()
    ax2.plot(t_gy, reg_m, "--s", color="#d95f02", lw=1.6, ms=4.0, label="Mean regolith (m)")
    ax2.set_ylabel("Mean Regolith Thickness (m)", color="#d95f02")
    ax2.tick_params(direction="in")

    lines = ax.get_lines() + ax2.get_lines()
    ax.legend(lines, [line.get_label() for line in lines], loc="upper left", frameon=False, fontsize=9)
    ax.set_title("Surface Roughness & Regolith Growth")


sim.plot_panels(["hillshade", plot_telemetry], show=True, save=False)
