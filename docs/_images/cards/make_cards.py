"""Generate the user-guide card images.

Usage
-----
    python make_cards.py                  # all cards
    python make_cards.py scaling counting # selected cards
    python make_cards.py --list
    python make_cards.py --force          # rebuild even if inputs are unchanged

Each card is one function below. Image cards (rendered terrain) are a single transparent PNG
used with ``:class-img-top: dark-light``. Plot cards (axes and text) are written as
``<name>_card_light.png`` and ``<name>_card_dark.png`` for the ``only-light``/``only-dark`` pairs.

Composite cards (``gallery``) tile existing images, such as the example gallery's output from a docs
build, and are rebuilt when those images change.

A card is skipped when its inputs are unchanged since it was last built: the source of its
function, ``common.py``, and every tracked file of the cratermaker package (``cratermaker/``,
``crates/``). Edits to docstrings, comments, or formatting alone don't count as changes.
The fingerprints are kept in ``card_stamps.json`` next to the images.
"""

from __future__ import annotations

import argparse
import ast
import hashlib
import inspect
import json
import subprocess
import sys
import textwrap
from pathlib import Path

import numpy as np
from common import (
    CARD_DPI,
    CARD_SIZE_IN,
    OUT_DIR,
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
# Cards built from existing images: name -> {"light"/"dark": panels, each (image file, crop box or None)}
Panel = tuple[Path, tuple[float, float, float, float] | None]
COMPOSITES: dict[str, dict[str, tuple[Panel, ...]]] = {}


def card(func):
    CARDS[func.__name__] = func
    return func


def composite(light: tuple[Panel, ...], dark: tuple[Panel, ...]):
    """Register a card tiled from existing images, with separate ``light`` and ``dark`` panels.

    It is rebuilt when any of the images or crops change.
    """

    def register(func):
        COMPOSITES[func.__name__] = {"light": light, "dark": dark}
        return card(func)

    return register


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
def crater():
    """One fresh 1 km simple crater."""
    radius = 500.0
    sim = local_sim("crater", radius)
    sim.emplace(radius=radius, location=(0.0, 0.0))
    fig, (ax,) = card_axes()
    plot_terrain(sim, ax)
    save_image_card(fig, "crater")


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


def window(ax, title: str, face: str, bar: str, edge: str, title_color: str, bar_height: float = 0.09):
    """Draw an application window filling ``ax`` (axes coords): rounded frame, title bar, traffic lights."""
    from matplotlib.patches import Circle, FancyBboxPatch, Rectangle

    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    pad = 0.02
    ax.add_patch(
        FancyBboxPatch(
            (pad, pad),
            1 - 2 * pad,
            1 - 2 * pad,
            boxstyle="round,pad=0,rounding_size=0.03",
            facecolor=face,
            edgecolor=edge,
            linewidth=1.2,
            mutation_aspect=4 / 3,
        )
    )
    top = 1 - pad
    ax.add_patch(
        Rectangle((pad + 0.004, top - bar_height), 1 - 2 * pad - 0.008, bar_height - 0.012, facecolor=bar, edgecolor="none")
    )
    for i, color in enumerate(("#ff5f57", "#febc2e", "#28c840")):
        ax.add_patch(
            Circle((0.06 + 0.035 * i, top - bar_height / 2), 0.011, facecolor=color, edgecolor="none", transform=ax.transData)
        )
    ax.text(0.5, top - bar_height / 2, title, ha="center", va="center", fontsize=9, color=title_color)
    return top - bar_height


@card
def defaults():
    """Schematic of ``Simulation()`` and the default model each of its components selects."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch

    sim = Simulation(simdir=run_dir("defaults"), ask_overwrite=False, reset=True)
    nodes = [
        ("Target", f"{sim.target.name}"),
        ("Surface", f"{sim.surface._component_name} (level {sim.surface.gridlevel})"),
        ("Production", f"{sim.production._component_name} ({sim.production.version})"),
        ("Projectile", sim.projectile._component_name),
        ("Scaling", sim.scaling._component_name),
        ("Morphology", sim.morphology._component_name),
        ("Counting", sim.counting._component_name),
        ("Subsurface", "None (opt-in)"),
    ]

    def draw():
        fg = plt.rcParams["text.color"]
        fig, (ax,) = card_axes()
        ax.set(xlim=(0, 1), ylim=(0, 1))
        cx, cy, rx, ry = 0.5, 0.5, 0.33, 0.37
        ax.add_patch(
            FancyBboxPatch(
                (cx - 0.15, cy - 0.06),
                0.3,
                0.12,
                boxstyle="round,pad=0,rounding_size=0.03",
                facecolor="none",
                edgecolor=fg,
                linewidth=1.4,
                mutation_aspect=4 / 3,
            )
        )
        ax.text(cx, cy, "Simulation()", ha="center", va="center", fontsize=12, family="DejaVu Sans Mono", weight="bold")
        for i, (component, model) in enumerate(nodes):
            angle = np.pi / 2 - 2 * np.pi * i / len(nodes)
            dx, dy = np.cos(angle), np.sin(angle)
            # Spoke from the edge of the center box to just short of the label
            t0 = min(0.15 / max(abs(dx) * rx, 1e-9), 0.06 / max(abs(dy) * ry, 1e-9)) + 0.04
            ax.plot(
                [cx + t0 * rx * dx, cx + 0.72 * rx * dx],
                [cy + t0 * ry * dy, cy + 0.72 * ry * dy],
                "--" if model.startswith("None") else "-",
                color=fg,
                linewidth=0.9,
            )
            x, y = cx + rx * dx, cy + ry * dy
            ax.text(x, y + 0.025, component, ha="center", va="center", fontsize=10, weight="bold")
            ax.text(x, y - 0.03, model, ha="center", va="center", fontsize=8.5, family="DejaVu Sans Mono")
        return fig

    save_plot_card("defaults", draw)


@card
def cli():
    """Terminal window showing the real output of ``cratermaker show3d -h``."""
    import contextlib
    import io
    import os

    from cratermaker.cli import main as cli_main

    command = "cratermaker show3d -h"
    buffer = io.StringIO()
    columns = os.environ.get("COLUMNS")
    os.environ["COLUMNS"] = "64"  # argparse wraps help text to this width
    try:
        with contextlib.redirect_stdout(buffer), contextlib.suppress(SystemExit):
            cli_main(command.split()[1:])
    finally:
        if columns is None:
            del os.environ["COLUMNS"]
        else:
            os.environ["COLUMNS"] = columns
    lines = [f"$ {command}", *buffer.getvalue().rstrip().splitlines()]

    fig, (ax,) = card_axes()
    y = window(ax, "zsh — cratermaker", face="#1e1f29", bar="#2c2d3a", edge="#55576a", title_color="#c8c8d0")
    text = ax.text(
        0.05,
        y - 0.03,
        "\n".join(["", *lines[1:]]),
        ha="left",
        va="top",
        fontsize=7.2,
        linespacing=1.25,
        color="#d8d8e0",
        family="DejaVu Sans Mono",
        clip_on=True,
    )
    text.set_clip_box(ax.bbox)
    # Prompt line in color, drawn over the first (blank) line slot
    ax.text(0.05, y - 0.03, "$", ha="left", va="top", fontsize=7.2, color="#50fa7b", family="DejaVu Sans Mono")
    ax.text(0.075, y - 0.03, command, ha="left", va="top", fontsize=7.2, color="#f8f8f2", family="DejaVu Sans Mono", weight="bold")
    save_image_card(fig, "cli")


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
def projectile():
    """Impact velocity distributions of the default projectile populations on several bodies."""
    import matplotlib.pyplot as plt

    from cratermaker import Projectile
    from cratermaker.utils.montecarlo_utils import get_random_velocity

    bodies = ["Mercury", "Moon", "Mars", "Ceres", "Europa", "Pluto"]
    rng = np.random.default_rng(SEED)
    bins = np.geomspace(0.8, 100, 60)  # km/s
    centers = np.sqrt(bins[1:] * bins[:-1])
    curves = {}
    for body in bodies:
        proj = Projectile(target=body)
        v = get_random_velocity(proj.projectile_mean_velocity, proj.target.escape_velocity, size=200000, rng=rng) * 1e-3
        # Density per log-velocity interval, so curves at 2 and 40 km/s have comparable shapes
        hist, _ = np.histogram(np.log10(v), bins=np.log10(bins), density=True)
        curves[body] = (proj._component_name, hist)

    # Moon, Europa, and Mercury peak close together: push Moon and Mercury sideways, lift Europa
    label_nudge = {"Moon": ("right", 1.03), "Europa": ("center", 1.12), "Mercury": ("left", 1.03)}

    def draw():
        fig, ax = plt.subplots(layout="constrained")
        ax.set(xscale="log", xlim=(bins[0], bins[-1]))
        ax.set_xlabel("Impact velocity [km/s]")
        ax.set_ylabel("Probability density")
        for body, (model, hist) in curves.items():
            (line,) = ax.plot(centers, hist, "-" if model == "asteroids" else "--", linewidth=1.5)
            peak = np.argmax(hist)
            ha, yshift = label_nudge.get(body, ("center", 1.03))
            ax.text(centers[peak], hist[peak] * yshift, body, ha=ha, va="bottom", fontsize=8)
        ax.set_ylim(0, max(h.max() for _, h in curves.values()) * 1.15)
        ax.plot([], [], "-", color="k", label="asteroids")
        ax.plot([], [], "--", color="k", label="comets")
        ax.legend(loc="upper right", frameon=False, fontsize=8)
        return fig

    save_plot_card("projectile", draw)


@card
def counting():
    """Crater SFD from a mature surface with the default counting settings (step binning, gamma errors)."""
    sim = local_sim("counting", radius=5.0e3, extent=3.0, npix=250)
    sim.run(age=3500)

    def draw():
        ax = sim.plot_sfd(title=None, save=False, show=False, close_when_done=False)
        return ax.figure

    save_plot_card("counting", draw)


# --------------------------------------------------------------------------- composite cards


GALLERY_DIR = OUT_DIR.parents[1] / "auto_examples"  # written by the sphinx-gallery docs build


def gallery_image(section: str, image: str) -> Path:
    return GALLERY_DIR / section / "images" / image


SIM = "01-simulation_and_visualization"


# Panels: (image, crop box as fractions (left, top, right, bottom) or None for the whole image).
# The dark version uses the black-background PyVista renders, the light one the white-background plots.
# The crops frame each globe and drop the PyVista time label and colorbar; keep them 4:3 in pixels.
@composite(
    light=(
        (gallery_image("03-projectiles_and_scaling", "sphx_glr_3.1-plot_transition_diameter_001.png"), None),
        (gallery_image("04-morphology", "sphx_glr_4.4-plot_ray_intensity_001.png"), None),
        (gallery_image("04-morphology", "sphx_glr_4.7-realistic_morphology_examples_001.png"), None),
        (gallery_image("02-production", "sphx_glr_2.1-plot_isochron_001.png"), None),
    ),
    dark=(
        (gallery_image(SIM, "sphx_glr_1.8-Moon_quasimc_001.png"), (0.176, 0.176, 0.824, 0.824)),
        (gallery_image(SIM, "sphx_glr_1.9-Paint_with_PDS_001.png"), (0.11, 0.06, 0.89, 0.84)),
        (gallery_image(SIM, "sphx_glr_1.7-load_phobos_dem_001.png"), (0.216, 0.227, 0.776, 0.787)),
        (gallery_image(SIM, "sphx_glr_1.5-Kepler_crater_datasurface_001.png"), None),
    ),
)
def gallery():
    """Front-page Example gallery icon: 2x2 tiles of example-gallery images (build the docs first)."""
    from PIL import Image

    tile_w, tile_h = WINDOW_SIZE
    for mode, panels in COMPOSITES["gallery"].items():
        canvas = Image.new("RGB", (2 * tile_w, 2 * tile_h))
        for i, (path, crop) in enumerate(panels):
            if not path.exists():
                raise FileNotFoundError(f"{path} not found: build the documentation (make -C docs html) first")
            im = Image.open(path).convert("RGBA")
            background = Image.new("RGBA", im.size, im.getpixel((0, 0)))  # each image's own background color
            background.alpha_composite(im)
            im = background.convert("RGB")
            if crop is not None:
                w, h = im.size
                im = im.crop((round(crop[0] * w), round(crop[1] * h), round(crop[2] * w), round(crop[3] * h)))
            # Fit inside the tile, padded with the image's background color
            im.thumbnail((tile_w, tile_h), Image.Resampling.LANCZOS)
            tile = Image.new("RGB", (tile_w, tile_h), im.getpixel((0, 0)))
            tile.paste(im, ((tile_w - im.width) // 2, (tile_h - im.height) // 2))
            canvas.paste(tile, ((i % 2) * tile_w, (i // 2) * tile_h))
        save_path = out_path("gallery", mode)
        canvas.save(save_path)
        print(f"wrote {save_path}")


# --------------------------------------------------------------------------- CLI

STAMP_FILE = OUT_DIR / "card_stamps.json"
REPO_ROOT = OUT_DIR.parents[2]


def code_fingerprint(source: str, suffix: str) -> str:
    """Normalize source so edits to docstrings, comments, and formatting don't count as changes.

    Python is compared as its syntax tree with docstrings removed; Rust with comment lines and
    blank lines removed and indentation stripped. Other files are compared as-is.
    """
    if suffix == ".py":
        tree = ast.parse(textwrap.dedent(source))
        for node in ast.walk(tree):
            body = getattr(node, "body", None)
            if (
                isinstance(body, list)
                and body
                and isinstance(body[0], ast.Expr)
                and isinstance(body[0].value, ast.Constant)
                and isinstance(body[0].value.value, str)
            ):
                node.body = body[1:] or [ast.Pass()]
        return ast.dump(tree)
    if suffix == ".rs":
        lines = (line.strip() for line in source.splitlines())
        return "\n".join(line for line in lines if line and not line.startswith("//"))
    return source


def library_hash() -> str:
    """Hash of common.py and every tracked file of the cratermaker package, including uncommitted edits."""
    files = subprocess.run(
        ["git", "ls-files", "-z", "cratermaker", "crates", "Cargo.toml", "Cargo.lock", "pyproject.toml"],  # noqa: S607
        cwd=REPO_ROOT,
        capture_output=True,
        check=True,
    ).stdout.split(b"\0")
    common = OUT_DIR / "common.py"
    h = hashlib.sha256(code_fingerprint(common.read_text(), ".py").encode())
    for f in sorted(filter(None, files)):
        path = REPO_ROOT / f.decode()
        if not path.is_file():
            continue
        h.update(f + b"\0")
        if path.suffix in (".py", ".rs"):
            h.update(code_fingerprint(path.read_text(), path.suffix).encode())
        else:
            h.update(path.read_bytes())
    return h.hexdigest()


def card_hash(name: str, lib_hash: str) -> str:
    source = code_fingerprint(inspect.getsource(CARDS[name]), ".py")
    h = hashlib.sha256(source.encode())
    if name in COMPOSITES:
        # Inputs are the source images and their crops, not the library
        for path, crop in (panel for panels in COMPOSITES[name].values() for panel in panels):
            h.update(repr(crop).encode())
            h.update(path.read_bytes() if path.exists() else b"missing")
    else:
        h.update(lib_hash.encode())
    return h.hexdigest()


def card_outputs_exist(name: str) -> bool:
    return out_path(name).exists() or (out_path(name, "light").exists() and out_path(name, "dark").exists())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("cards", nargs="*", help="cards to build (default: all)")
    parser.add_argument("--list", action="store_true", help="list available cards")
    parser.add_argument("--force", action="store_true", help="rebuild cards even if their inputs are unchanged")
    args = parser.parse_args(argv)

    if args.list:
        for name, func in CARDS.items():
            print(f"{name:12s} {func.__doc__.strip().splitlines()[0]}")
        return 0

    names = args.cards or list(CARDS)
    unknown = [n for n in names if n not in CARDS]
    if unknown:
        parser.error(f"unknown card(s): {', '.join(unknown)}. Use --list.")
    stamps = json.loads(STAMP_FILE.read_text()) if STAMP_FILE.exists() else {}
    lib_hash = library_hash()
    for name in names:
        fingerprint = card_hash(name, lib_hash)
        if not args.force and stamps.get(name) == fingerprint and card_outputs_exist(name):
            print(f"--- {name} (unchanged, skipped)")
            continue
        print(f"--- {name}")
        CARDS[name]()
        stamps[name] = fingerprint
        STAMP_FILE.write_text(json.dumps(stamps, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
