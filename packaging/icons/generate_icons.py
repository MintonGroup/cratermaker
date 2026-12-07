#!/usr/bin/env python3
"""
Generate platform desktop application icons (`Cratermaker.icns`, `Cratermaker.ico`, `cratermaker.png`, `cratermaker-64.png`, `cratermaker.svg`).

Renders the official Cratermaker moon emblem (`docs/_images/logos/Cratermaker_Icon_dark.png` and `.svg`) inside a dark-slate
rounded-squircle badge so the icon remains high-contrast across both light and dark OS docks, taskbars, and file managers.
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw

ROOT_PATH = Path(__file__).resolve().parents[2]
DEFAULT_SRC_PNG = ROOT_PATH / "docs" / "_images" / "logos" / "Cratermaker_Icon_dark.png"
DEFAULT_SRC_SVG = ROOT_PATH / "docs" / "_images" / "logos" / "Cratermaker_Icon_dark.svg"
DEFAULT_OUT_DIR = Path(__file__).resolve().parent
GUI_ASSETS_ICON_64 = ROOT_PATH / "crates" / "cratermaker-gui" / "assets" / "icon-64.png"

BADGE_BG_RGBA = (27, 33, 44, 255)
BADGE_BORDER_RGBA = (58, 70, 92, 255)
CANVAS_SIZE = 1024
BADGE_INSET_FRAC = 0.055
BADGE_RADIUS_FRAC = 0.215
GLYPH_SCALE_FRAC = 0.68


def render_master_badge(src_png: Path, size: int = CANVAS_SIZE) -> Image.Image:
    """Composite ``src_png`` onto an antialiased rounded-squircle slate badge at ``size``x``size``."""
    supersample = 2
    ss = size * supersample
    canvas = Image.new("RGBA", (ss, ss), (0, 0, 0, 0))
    draw = ImageDraw.Draw(canvas)

    inset = round(ss * BADGE_INSET_FRAC)
    radius = round(ss * BADGE_RADIUS_FRAC)
    border_w = max(2, round(ss * 0.012))
    draw.rounded_rectangle(
        (inset, inset, ss - inset - 1, ss - inset - 1),
        radius=radius,
        fill=BADGE_BG_RGBA,
        outline=BADGE_BORDER_RGBA,
        width=border_w,
    )

    glyph = Image.open(src_png).convert("RGBA")
    glyph_dim = round(ss * GLYPH_SCALE_FRAC)
    glyph_resized = glyph.resize((glyph_dim, glyph_dim), Image.Resampling.LANCZOS)
    offset = (ss - glyph_dim) // 2
    canvas.alpha_composite(glyph_resized, dest=(offset, offset))

    return canvas.resize((size, size), Image.Resampling.LANCZOS)


def write_macos_icns(master: Image.Image, out_icns: Path) -> None:
    """Write ``Cratermaker.icns`` via macOS ``iconutil`` when available, falling back to Pillow ICNS."""
    iconutil = shutil.which("iconutil")
    if iconutil is not None:
        with tempfile.TemporaryDirectory() as tmp:
            iconset = Path(tmp) / "Cratermaker.iconset"
            iconset.mkdir(parents=True, exist_ok=True)
            for base_px in (16, 32, 128, 256, 512):
                img_1x = master.resize((base_px, base_px), Image.Resampling.LANCZOS)
                img_1x.save(iconset / f"icon_{base_px}x{base_px}.png", format="PNG", dpi=(72, 72))
                px_2x = base_px * 2
                img_2x = master.resize((px_2x, px_2x), Image.Resampling.LANCZOS)
                img_2x.save(iconset / f"icon_{base_px}x{base_px}@2x.png", format="PNG", dpi=(144, 144))
            proc = subprocess.run(
                [iconutil, "-c", "icns", str(iconset), "-o", str(out_icns)],
                check=False,
                capture_output=True,
                text=True,
            )
            if proc.returncode == 0 and out_icns.is_file():
                return

    master.save(out_icns, format="ICNS")


def write_windows_ico(master: Image.Image, out_ico: Path) -> None:
    """Write multi-resolution ``Cratermaker.ico`` (`16`..`256` px) for Windows shortcuts and MSI ARP."""
    ico_sizes = [(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)]
    master.save(out_ico, format="ICO", sizes=ico_sizes)


def write_scalable_svg(src_svg: Path, out_svg: Path) -> None:
    """Embed the vector paths from ``src_svg`` inside a matching `550x550` rounded-badge SVG for Linux `hicolor/scalable`."""
    raw = src_svg.read_text(encoding="utf-8")
    paths = re.findall(r"<path\b[^>]*/>", raw)
    if not paths:
        shutil.copyfile(src_svg, out_svg)
        return

    joined_paths = "\n    ".join(paths)
    svg_text = f"""<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 550 550">
  <defs>
    <style>.cls-1{{fill:#e6e6e6;}}</style>
  </defs>
  <rect x="24" y="24" width="502" height="502" rx="112" ry="112" fill="#1b212c" stroke="#3a465c" stroke-width="6"/>
  <g transform="translate(88, 88) scale(0.68)">
    {joined_paths}
  </g>
</svg>
"""
    out_svg.write_text(svg_text, encoding="utf-8")


def generate_all_icons(
    *,
    src_png: Path = DEFAULT_SRC_PNG,
    src_svg: Path = DEFAULT_SRC_SVG,
    out_dir: Path = DEFAULT_OUT_DIR,
) -> None:
    """Generate macOS, Windows, Linux, and embedded window icons in ``out_dir``."""
    out_dir.mkdir(parents=True, exist_ok=True)
    master = render_master_badge(src_png, size=CANVAS_SIZE)

    write_macos_icns(master, out_dir / "Cratermaker.icns")
    write_windows_ico(master, out_dir / "Cratermaker.ico")
    master.resize((512, 512), Image.Resampling.LANCZOS).save(out_dir / "cratermaker.png", format="PNG")
    icon_64 = master.resize((64, 64), Image.Resampling.LANCZOS)
    icon_64.save(out_dir / "cratermaker-64.png", format="PNG")
    if out_dir.resolve() == DEFAULT_OUT_DIR.resolve():
        GUI_ASSETS_ICON_64.parent.mkdir(parents=True, exist_ok=True)
        icon_64.save(GUI_ASSETS_ICON_64, format="PNG")
    write_scalable_svg(src_svg, out_dir / "cratermaker.svg")
    print(f"Generated icons in {out_dir}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate Cratermaker desktop icon assets.")
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory for generated icons.")
    args = parser.parse_args(argv)
    generate_all_icons(out_dir=args.out_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
