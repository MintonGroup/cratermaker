"""Generate the user-guide card images.

Usage
-----
    python make_cards.py                  # all cards
    python make_cards.py scaling counting # selected cards
    python make_cards.py --list

Each card is one function below. Image cards (rendered terrain) are a single transparent PNG
used with ``:class-img-top: dark-light``. Plot cards (axes and text) are written as
``<name>_card_light.png`` and ``<name>_card_dark.png`` for the ``only-light``/``only-dark`` pairs.
"""

from __future__ import annotations

import argparse
import sys

import numpy as np
from common import (
    CARD_DPI,
    CARD_SIZE_IN,
    SEED,
    WINDOW_SIZE,
    card_axes,
    oblique_camera,
    offscreen_pyvista,
    out_path,
    run_dir,
    save_image_card,
    save_plot_card,
    theme,
)

from cratermaker import Simulation

CARDS = {}


def card(func):
    CARDS[func.__name__] = func
    return func


def local_sim(
    name: str, radius: float, location=(0.0, 0.0), extent: float = 3.0, npix: int = 500, reset: bool = True, **kwargs
) -> Simulation:
    """Hireslocal simulation centred on ``location`` covering ``extent`` crater radii.

    With ``reset=False`` an existing run in the card's run directory is reopened instead of wiped.
    """
    local_radius = extent * radius
    return Simulation(
        simdir=run_dir(name),
        surface="hireslocal",
        local_location=location,
        local_radius=local_radius,
        pix=local_radius / npix,
        seed=SEED,
        ask_overwrite=False,
        reset=reset,
        **kwargs,
    )


def plot_terrain(sim: Simulation, ax, **kwargs) -> None:
    sim.plot(
        ax=ax,
        plot_style="hillshade",
        label=None,
        scalebar=False,
        colorbar=False,
        save=False,
        show=False,
        close_when_done=False,
        **kwargs,
    )
    ax.set_axis_off()


# --------------------------------------------------------------------------- image cards


@card
def morphology():
    """One fresh complex crater: central peak, terraces, ejecta, rays."""
    radius = 25.0e3
    sim = local_sim("morphology", radius)
    sim.emplace(radius=radius, location=(0.0, 0.0))
    fig, (ax,) = card_axes()
    plot_terrain(sim, ax)
    save_image_card(fig, "morphology")


@card
def subsurface():
    """Ejecta thickness draped over hillshade around a fresh crater."""
    radius = 10.0e3
    sim = local_sim("subsurface", radius)
    sim.emplace(radius=radius, location=(0.0, 0.0))
    fig, (ax,) = card_axes()
    plot_terrain(sim, ax, variable_name="ejecta_thickness", cmap="magma")
    save_image_card(fig, "subsurface")


@card
def target():
    """One 50 km crater rendered in three body color schemes: Moon, Mars, Venus/Titan."""
    from matplotlib.colors import LinearSegmentedColormap

    radius = 25.0e3
    sim = local_sim("target", radius, npix=300)
    sim.emplace(radius=radius, location=(0.0, 0.0))
    # Hillshade colormaps: shadow -> body color (flat ground) -> sunlit highlight
    schemes = {
        "Moon": ["#1a1a1a", "#9a9a9a", "#f2f2f2"],
        "Mars": ["#3a1a0a", "#c8754a", "#ffd2b0"],
        "Venus": ["#3a2806", "#d9a640", "#fff0b8"],
    }
    fig, axes = card_axes(ncols=len(schemes))
    for ax, (body, colors) in zip(axes, schemes.items(), strict=True):
        plot_terrain(sim, ax, cmap=LinearSegmentedColormap.from_list(body, colors))
        # Crop to a tall strip centered on the crater so the three panels fill the 4:3 card
        (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
        cx, cy, half = (x0 + x1) / 2, (y0 + y1) / 2, (x1 - x0) / 2
        ax.set_xlim(cx - 0.40 * half, cx + 0.40 * half)
        ax.set_ylim(cy - 0.90 * half, cy + 0.90 * half)
        ax.set_aspect("auto")
    save_image_card(fig, "target")


def lonlat_to_xyz(lon_deg: float, lat_deg: float, radius: float) -> np.ndarray:
    lon, lat = np.radians(lon_deg), np.radians(lat_deg)
    return radius * np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def screenshot_3d(sim: Simulation, name: str, distance: float, location=(0.0, 0.0), **kwargs) -> None:
    """Render ``sim`` offscreen from an oblique camera and save the card."""
    offscreen_pyvista()
    kwargs.setdefault("include_counting", False)
    plotter = sim.pyvista_plotter(label=None, enable_interactive=False, transparent_background=True, **kwargs)
    plotter.window_size = WINDOW_SIZE
    oblique_camera(plotter, lonlat_to_xyz(*location, sim.target.radius), distance)
    path = out_path(name)
    plotter.screenshot(str(path), transparent_background=True)
    plotter.close()
    print(f"wrote {path}")


@card
def surface():
    """Close-up wireframe of the real mesh: one crater, local region blending into the superdomain."""
    radius = 20.0e3
    # Coarse pixels so the individual cells read as a wireframe at card size
    sim = local_sim("surface", radius, extent=2.0, npix=40)
    sim.emplace(radius=radius, location=(0.0, 0.0))
    screenshot_3d(sim, "surface", distance=5.0 * radius, superdomain=True, show_edges=True, edge_color="#555555", line_width=0.6)


@card
def visualizing():
    """Oblique 3D render of a mature cratered landscape."""
    radius = 250.0e3
    sim = local_sim("visualizing", radius, extent=3.0, npix=250, reset=True)
    if sim.interval == 0:
        sim.run(age=4200)
    screenshot_3d(sim, "visualizing", distance=6.0 * radius, elevation_deg=30.0)


# --------------------------------------------------------------------------- plot cards


@card
def production():
    """Isochrons of the default production function."""
    import matplotlib.pyplot as plt

    sim = local_sim("production", radius=5.0e3)

    def draw():
        sim.plot_isochrons(ages_my=np.array([1, 10, 100, 1000, 4000]), title=None)
        return plt.gcf()

    save_plot_card("production", draw)


@card
def scaling():
    """Simple-to-complex transition diameter vs. surface gravity (after examples/03, 3.1)."""
    import matplotlib.pyplot as plt

    from cratermaker import Scaling

    silicate = ["Vesta", "Moon", "Mercury", "Mars", "Earth", "Venus"]
    ice = ["Mimas", "Miranda", "Tethys", "Dione", "Rhea", "Ceres", "Ganymede", "Europa"]
    nsamples = 100
    samples = {}
    for body in silicate + ice:
        scaling = Scaling(target=body)
        Dt, g = [], []
        for _ in range(nsamples):
            Dt.append(scaling.transition_diameter * 1e-3)
            g.append(scaling.target.gravity * 100)
            scaling.recompute()
        samples[body] = (np.array(g), np.array(Dt))

    # Bodies with nearly equal gravity: push their labels apart sideways
    label_nudge = {
        "Mimas": ("right", 1.0, 1.0),
        "Miranda": ("left", 1.0, 1.0),
        "Dione": ("right", 0.97, 1.0),
        "Ceres": ("left", 1.03, 1.0),
        "Rhea": ("center", 1.0, 0.8),
        "Mercury": ("right", 0.97, 1.0),
        "Mars": ("left", 1.03, 1.0),
        "Venus": ("right", 0.97, 1.0),
        "Earth": ("left", 1.03, 1.0),
        "Ganymede": ("right", 0.97, 1.0),
        "Europa": ("left", 1.03, 1.0),
    }

    def draw():
        fig, ax = plt.subplots(layout="constrained")
        ax.set(xscale="log", yscale="log", xlim=(4, 2000), ylim=(0.8, 100))
        ax.set_xlabel("Surface gravity [cm/s²]")
        ax.set_ylabel("Transition diameter [km]")
        for body, (g, Dt) in samples.items():
            is_silicate = body in silicate
            marker = "o" if is_silicate else "^"
            mean, std = Dt.mean(), Dt.std()
            ax.plot(g, Dt, marker, markersize=2, alpha=0.5)
            ax.errorbar(g.mean(), mean, yerr=std, fmt=marker, color="k", capsize=2, markersize=4)
            ha, xshift, yshift = label_nudge.get(body, ("center", 1.0, 1.0))
            # Just beyond the sample cloud: above for silicate bodies, below for icy ones
            y = (Dt.max() * 1.08 if is_silicate else Dt.min() / 1.08) * yshift
            ax.text(g.mean() * xshift, y, body, fontsize=7, ha=ha, va="bottom" if is_silicate else "top")
        return fig

    save_plot_card("scaling", draw)


@card
def counting():
    """Crater SFD from a mature surface with the default counting settings (step binning, gamma errors)."""
    sim = local_sim("counting", radius=5.0e3, extent=3.0, npix=400)
    sim.run(age=3500)

    def draw():
        ax = sim.plot_sfd(title=None, save=False, show=False, close_when_done=False)
        return ax.figure

    save_plot_card("counting", draw)


# --------------------------------------------------------------------------- CLI


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cards", nargs="*", help="cards to build (default: all)")
    parser.add_argument("--list", action="store_true", help="list available cards")
    args = parser.parse_args(argv)

    if args.list:
        for name, func in CARDS.items():
            print(f"{name:12s} {func.__doc__.strip().splitlines()[0]}")
        return 0

    names = args.cards or list(CARDS)
    unknown = [n for n in names if n not in CARDS]
    if unknown:
        parser.error(f"unknown card(s): {', '.join(unknown)}. Use --list.")
    for name in names:
        print(f"--- {name}")
        CARDS[name]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
