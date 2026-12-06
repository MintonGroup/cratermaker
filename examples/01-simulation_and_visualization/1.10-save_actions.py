"""
Track custom surface telemetry during a simulation with save actions
====================================================================

.. rubric:: By David Minton

When running simulations, you often want to compute custom diagnostics on intermediate states without having to reload every saved interval afterward. Cratermaker's ``save_actions`` hook lets you register any Python callable to run automatically each time an interval is saved.

In this example, we register custom ``save_action`` functions that run at every interval of a 4.2 Ga lunar simulation. The first replaces the default action: instead of writing a hillshade image file at every interval, it captures each hillshade frame in memory so that they can be stitched into an animation. The second measures the evolving **RMS topographic roughness** (standard deviation of local elevation) and the statistical distribution of **regolith thickness**. The third uses :py:meth:`~cratermaker.core.simulation.Simulation.plot_panels` to combine a hillshade overlaid with regolith thickness with two custom panels that plot the telemetry recorded so far. Stitched together, these frames make a second animation in which the time series build up as the simulation runs.
"""

import matplotlib.animation as animation
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
import numpy as np

from cratermaker import Simulation

simdir = "simdata-1_10"
AGE = 4200.0  # Total simulation time in My
N_INTERVALS = 100
REGOLITH_CMAP = "YlOrBr"
FPS = 10

sim = Simulation(
    surface="hireslocal",
    local_location=(0, 0),
    resolution=1000.0,
    local_radius=250.0e3,
    sim_dir=simdir,
    overwrite=True,
    seed=87398452,
    save_observed=False,
    save_emplaced=False,
    # With save_actions="default", Cratermaker saves a hillshade image of the surface to sim.plot_dir at every
    # interval. Here we start from an empty list and instead register our own actions below that capture each frame
    # in memory and stitch them into animations. To go back to saving the individual hillshade image files, set
    # save_actions="default" and remove the add_save_action({capture_hillshade_frame: {}}) line below. The other
    # custom actions added with add_save_action run alongside the default ones either way.
    save_actions=[],
)


def grab_frame(fig) -> np.ndarray:
    """Render a figure into an RGB array and close it."""
    fig.canvas.draw()
    frame = np.asarray(fig.canvas.buffer_rgba())[..., :3].copy()
    plt.close(fig)
    return frame


def frames_to_animation(frames: list[np.ndarray]) -> animation.ArtistAnimation:
    """Stitch a list of RGB frames into a looping Matplotlib animation."""
    h, w = frames[0].shape[:2]
    fig = plt.figure(figsize=(w / 100.0, h / 100.0), dpi=100)
    ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
    ax.axis("off")
    artists = [[ax.imshow(frame, animated=True)] for frame in frames]
    return animation.ArtistAnimation(fig, artists, interval=1000 / FPS, repeat_delay=2000, blit=True)


# %%
# Animate the default hillshade plot
# ----------------------------------
#
# This action makes the same hillshade plot as the default save action, but captures it in memory rather than saving it
# to an image file.

hillshade_frames: list[np.ndarray] = []


def capture_hillshade_frame(interval: int | None = None, **_kwargs) -> None:
    """Render the hillshade plot of the current interval into an in-memory frame."""
    ax = sim.plot(plot_style="hillshade", interval=interval, show=False, save=False, close_when_done=False)
    hillshade_frames.append(grab_frame(ax.figure))


sim.add_save_action({capture_hillshade_frame: {}})

# %%
# Record surface telemetry and plot it as it builds up
# ----------------------------------------------------
#
# At each interval we record the RMS elevation roughness and summary statistics of the regolith thickness
# distribution (the mean and the 5th, 16th, 84th, and 95th percentiles) on the local region. The two custom panel
# functions plot the history up to the requested interval, with the x-axis fixed to the whole simulation so that the
# curves grow from left to right as the animation plays.

history: list[dict[str, float]] = []


def local_regolith_thickness() -> np.ndarray:
    """Regolith thickness on the local region (zero before the first crater creates the variable)."""
    local = sim.surface.local
    if "regolith_thickness" in local.uxds:
        return np.asarray(local.uxds["regolith_thickness"].values, dtype=np.float64)
    return np.zeros(local.n_face)


def record_surface_telemetry(interval: int | None = None, **_kwargs) -> None:
    """Compute RMS elevation roughness and regolith thickness statistics on the local surface."""
    elev = np.asarray(sim.surface.local.face_elevation, dtype=np.float64)
    reg = local_regolith_thickness()
    p05, p16, p84, p95 = np.percentile(reg, [5.0, 16.0, 84.0, 95.0])
    row = {
        "interval": int(sim.interval if interval is None else interval),
        "elapsed_my": float(sim.elapsed_time),
        "rms_elev_m": float(np.std(elev)),
        "mean_regolith_m": float(np.mean(reg)),
        "p05_regolith_m": float(p05),
        "p16_regolith_m": float(p16),
        "p84_regolith_m": float(p84),
        "p95_regolith_m": float(p95),
    }
    history.append(row)
    print(
        f"[iv {row['interval']:3d}] elapsed={row['elapsed_my']:6.0f} My | "
        f"RMS elev={row['rms_elev_m']:6.1f} m | mean regolith={row['mean_regolith_m']:5.1f} m"
    )


def history_column(key: str, interval: int) -> np.ndarray:
    """Return one column of the telemetry history, up to and including ``interval``.

    The initial state (zero elapsed time) is left out, because it cannot be shown on the logarithmic time axis.
    """
    return np.array([r[key] for r in history if 0 < r["interval"] <= interval], dtype=np.float64)


def set_time_axis(ax) -> None:
    """Fix the time axis to span the whole simulation.

    The impact flux declines steeply with time, so most of the change happens early on. A logarithmic time axis
    spreads out this early evolution while still showing the whole simulation.
    """
    ax.set_xscale("log")
    ax.set_xlim(1.0, AGE)
    ax.xaxis.set_major_formatter(ticker.LogFormatter())
    ax.set_xlabel("Elapsed Time (My)")


def plot_rms_roughness(_sim, ax, interval) -> None:
    """Custom panel plotting the RMS elevation roughness vs. time."""
    rms_m = history_column("rms_elev_m", interval)
    ax.plot(history_column("elapsed_my", interval), rms_m, color="#2b8cbe", lw=2.0)
    set_time_axis(ax)
    ax.set_ylim(10.0, 4000.0)
    ax.set_yscale("log")
    # Label with plain numbers, including minor ticks when the range spans less than a decade
    ax.yaxis.set_major_formatter(ticker.LogFormatter())
    ax.yaxis.set_minor_formatter(ticker.LogFormatter(labelOnlyBase=False))
    ax.set_ylabel("RMS Elevation Roughness (m)")
    ax.set_title("Surface Roughness")
    ax.tick_params(direction="in", top=True, right=True)


def plot_regolith_thickness(_sim, ax, interval) -> None:
    """Custom panel plotting the regolith thickness distribution vs. time."""
    color = plt.get_cmap(REGOLITH_CMAP)(0.75)
    t_my = history_column("elapsed_my", interval)
    p95 = history_column("p95_regolith_m", interval)
    ax.fill_between(t_my, history_column("p05_regolith_m", interval), p95, color=color, alpha=0.18, lw=0, label="5th–95th pct")
    ax.fill_between(
        t_my,
        history_column("p16_regolith_m", interval),
        history_column("p84_regolith_m", interval),
        color=color,
        alpha=0.38,
        lw=0,
        label="16th–84th pct",
    )
    ax.plot(t_my, history_column("mean_regolith_m", interval), color=color, lw=2.0, label="Mean")
    set_time_axis(ax)
    ax.set_ylim(0.0, 4000.0)
    ax.set_ylabel("Regolith Thickness (m)")
    ax.set_title("Regolith Growth")
    ax.tick_params(direction="in", top=True, right=True)
    ax.legend(loc="lower right", frameon=False, fontsize=9)


panel_frames: list[np.ndarray] = []


def capture_panels_frame(interval: int | None = None, **_kwargs) -> None:
    """Render the multi-panel telemetry figure of the current interval into an in-memory frame."""
    regolith_overlay = {
        "variable": local_regolith_thickness(),
        "variable_name": "Regolith Thickness",
        "units": "m",
        "cmap": REGOLITH_CMAP,
        "blend_mode": "overlay",
        "vmin": 0.0,
        "vmax": 4000.0,
    }
    fig, _ = sim.plot_panels(
        panels=[("hillshade", regolith_overlay), plot_rms_roughness, plot_regolith_thickness],
        interval=interval,
        figsize=(15.0, 5.0),
        dpi=100,
        width_ratios=[1.0, 1.0, 1.0],
        show=False,
        save=False,
    )
    panel_frames.append(grab_frame(fig))


# Save actions run in the order they were added, so the telemetry is recorded before the panels are drawn
sim.add_save_action({record_surface_telemetry: {}})
sim.add_save_action({capture_panels_frame: {}})

sim.run(age=AGE, n_intervals=N_INTERVALS)

# %%
# Stitch the frames into animations
# ---------------------------------
#
# Each animation is also saved as an MP4 file in the simulation's plot directory (this requires ``ffmpeg``).

sim.plot_dir.mkdir(parents=True, exist_ok=True)
hillshade_anim = frames_to_animation(hillshade_frames)
hillshade_anim.save(sim.plot_dir / "hillshade.mp4", fps=FPS)

# %%

panels_anim = frames_to_animation(panel_frames)
panels_anim.save(sim.plot_dir / "telemetry.mp4", fps=FPS)

plt.show()
