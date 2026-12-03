"""Shared settings and helpers for the user-guide card images.

All cards share one aspect ratio, colormap, and seed so the grid looks like one set.
Simulation output goes to a run directory outside the repository; only the final PNGs
are written next to these scripts.

Set ``CRATERMAKER_CARD_RUNS`` to choose where the simulation runs are stored
(default: ``~/.cache/cratermaker/cards``).
"""

from __future__ import annotations

import os
from contextlib import contextmanager
from pathlib import Path

import matplotlib.pyplot as plt

OUT_DIR = Path(__file__).resolve().parent
RUN_DIR = Path(os.environ.get("CRATERMAKER_CARD_RUNS", Path.home() / ".cache" / "cratermaker" / "cards"))

SEED = 11019824234
CARD_SIZE_IN = (5.0, 3.75)  # 4:3, matches the sphinx-design card image area
CARD_DPI = 160  # 800 x 600 px
CMAP = "Greys_r"


def run_dir(name: str) -> Path:
    """Return (and create) the simulation directory for a card."""
    path = RUN_DIR / name
    path.mkdir(parents=True, exist_ok=True)
    return path


def out_path(name: str, theme: str | None = None) -> Path:
    """Return the output PNG path, e.g. ``scaling_card_light.png`` or ``production_card_dark.png``."""
    suffix = f"_{theme}" if theme else ""
    return OUT_DIR / f"{name}_card{suffix}.png"


def card_axes(nrows: int = 1, ncols: int = 1):
    """Make a borderless figure of card size with an ``nrows`` x ``ncols`` grid of image panels."""
    fig, axes = plt.subplots(nrows, ncols, figsize=CARD_SIZE_IN, dpi=CARD_DPI, layout="constrained", squeeze=False)
    axes = list(axes.flat)
    for ax in axes:
        ax.set_axis_off()
    return fig, axes


def save_image_card(fig, name: str) -> Path:
    """Save an image (non-plot) card with a transparent background. Works in light and dark mode."""
    path = out_path(name)
    # No bbox_inches="tight": every card keeps the exact CARD_SIZE_IN aspect ratio.
    fig.savefig(path, dpi=CARD_DPI, transparent=True)
    plt.close(fig)
    print(f"wrote {path}")
    return path


@contextmanager
def theme(mode: str):
    """Matplotlib style for plot cards that need separate light and dark versions."""
    fg = "white" if mode == "dark" else "black"
    rc = {
        "text.color": fg,
        "axes.labelcolor": fg,
        "axes.edgecolor": fg,
        "xtick.color": fg,
        "ytick.color": fg,
        "savefig.transparent": True,
    }
    with plt.rc_context(rc):
        yield


def recolor_figure(fig, mode: str) -> None:
    """Force text, lines, ticks, and spines to the theme foreground.

    Cratermaker's analysis plots set their own colors, so rcParams alone won't make a dark version.
    """
    from matplotlib.collections import LineCollection
    from matplotlib.colors import to_rgb
    from matplotlib.lines import Line2D
    from matplotlib.text import Text

    def is_dark(color) -> bool:
        try:
            r, g, b = to_rgb(color)
        except ValueError:
            return False
        return 0.299 * r + 0.587 * g + 0.114 * b < 0.3

    fg = "white" if mode == "dark" else "black"
    grid = "0.35" if mode == "dark" else "0.85"
    for ax in fig.axes:
        ax.set_facecolor("none")
        ax.tick_params(which="both", colors=fg)
        for spine in ax.spines.values():
            spine.set_color(fg)
        for line in ax.get_xgridlines() + ax.get_ygridlines():
            line.set_color(grid)
    for artist in fig.findobj(Text):
        artist.set_color(fg)
        if artist.get_bbox_patch() is not None:
            artist.get_bbox_patch().set_alpha(0)
    for artist in fig.findobj(Line2D):
        if artist.axes is None or artist in artist.axes.get_xgridlines() + artist.axes.get_ygridlines():
            continue
        # Only near-black lines follow the theme; colored series keep their color
        if is_dark(artist.get_color()):
            artist.set_color(fg)
        if is_dark(artist.get_markerfacecolor()):
            artist.set_markerfacecolor(fg)
        if is_dark(artist.get_markeredgecolor()):
            artist.set_markeredgecolor(fg)
    for coll in fig.findobj(LineCollection):
        colors = coll.get_colors()
        if len(colors) and all(is_dark(c[:3]) for c in colors):
            coll.set_color(fg)
    for ax in fig.axes:
        legend = ax.get_legend()
        if legend is not None:
            legend.get_frame().set_alpha(0)
    fig.patch.set_alpha(0)


WINDOW_SIZE = [int(CARD_SIZE_IN[0] * CARD_DPI), int(CARD_SIZE_IN[1] * CARD_DPI)]


def oblique_camera(plotter, center, distance: float, elevation_deg: float = 35.0, azimuth_deg: float = 30.0) -> None:
    """Point the camera at ``center`` (3D, on the sphere) from an oblique angle at ``distance``."""
    import numpy as np

    center = np.asarray(center, dtype=float)
    up = center / np.linalg.norm(center)
    # Horizontal direction tangent to the sphere at center
    east = np.cross([0.0, 0.0, 1.0], up)
    if np.linalg.norm(east) < 1e-8:
        east = np.array([1.0, 0.0, 0.0])
    east /= np.linalg.norm(east)
    north = np.cross(up, east)
    az, el = np.radians(azimuth_deg), np.radians(elevation_deg)
    horiz = np.cos(az) * -north + np.sin(az) * east
    direction = np.cos(el) * horiz + np.sin(el) * up
    plotter.camera.focal_point = center
    plotter.camera.position = center + distance * direction
    plotter.camera.up = up


def save_plot_card(name: str, draw) -> None:
    """Build light and dark versions of a plot card. ``draw()`` must return a matplotlib Figure."""
    for mode in ("light", "dark"):
        with theme(mode):
            fig = draw()
            fig.set_size_inches(*CARD_SIZE_IN)
            recolor_figure(fig, mode)
            path = out_path(name, mode)
            fig.savefig(path, dpi=CARD_DPI, transparent=True)
            plt.close(fig)
            print(f"wrote {path}")


def offscreen_pyvista() -> None:
    """Render PyVista offscreen so 3D cards can be scripted."""
    import pyvista as pv

    pv.OFF_SCREEN = True
