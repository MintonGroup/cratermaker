#!/usr/bin/env python3
"""
Normalize Cratermaker CalVer / git-describe versions across Cargo, macOS `.pkg`, Windows WiX `.msi`, Debian `.deb`, and RPM `.rpm`.

Packaging systems impose distinct syntactic and sorting constraints on CalVer (`2026.12.0`, `2026.12.0a0`):
- Cargo `Cargo.toml` requires strict SemVer 2.0 (`2026.12.0-a0`).
- Apple `pkgbuild` / `CFBundleVersion` expects a 3-integer numeric tuple (`2026.12.0`, non-zero for upgrades).
- Windows Installer (`.msi` `ProductVersion`) requires `Major <= 255` (`Major.Minor.Build`), mapped as `(year - 2000).minor.patch` (`26.12.0`).
- Debian `.deb` and Red Hat `.rpm` require `~` before pre-release tags (`2026.12.0~a0`) so final `2026.12.0` sorts newer than pre-releases.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
from pathlib import Path

ROOT_PATH = Path(__file__).resolve().parents[1]
_VERSION_UTILS_PATH = ROOT_PATH / "cratermaker" / "_version_utils.py"
_SPEC = importlib.util.spec_from_file_location("_version_utils", _VERSION_UTILS_PATH)
if _SPEC is None or _SPEC.loader is None:
    raise RuntimeError(f"Could not load {_VERSION_UTILS_PATH}")
_version_utils = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_version_utils)

FALLBACK_VERSION: str = _version_utils.FALLBACK_VERSION
git_version = _version_utils.git_version
to_cargo_semver = _version_utils.to_cargo_semver

FIELDS = ("display", "cargo", "macos_pkg", "msi", "deb", "rpm", "tag")

_SEMVER_RE = re.compile(
    r"^(?P<major>\d+)\.(?P<minor>\d+)\.(?P<patch>\d+)"
    r"(?:-(?P<pre>[0-9A-Za-z.-]+))?"
    r"(?:\+(?P<build>[0-9A-Za-z.-]+))?$"
)


def normalize_packaging_versions(raw_version: str) -> dict[str, str]:
    """Return normalized version strings for every target packaging format."""
    raw_stripped = raw_version.strip()
    cargo = to_cargo_semver(raw_stripped or FALLBACK_VERSION)
    m = _SEMVER_RE.match(cargo)
    if m is None:
        raise ValueError(f"Cannot parse '{raw_version}' (normalized to '{cargo}') as SemVer")

    major = int(m.group("major"))
    minor = int(m.group("minor"))
    patch = int(m.group("patch"))
    pre = m.group("pre") or ""
    build = m.group("build") or ""

    core = f"{major}.{minor}.{patch}"
    display = cargo

    macos_pkg = "0.1.0" if (major, minor, patch) == (0, 0, 0) else core

    msi_major = major - 2000 if major >= 2000 else major
    msi_major = min(max(msi_major, 0), 255)
    msi_minor = min(max(minor, 0), 255)
    msi_build = min(max(patch, 0), 65535)
    if (msi_major, msi_minor, msi_build) == (0, 0, 0):
        msi_minor = 1
    msi = f"{msi_major}.{msi_minor}.{msi_build}"

    deb_upstream = core
    if pre:
        deb_upstream += f"~{pre}"
    if build:
        deb_upstream += f"+{build}"
    deb = f"{deb_upstream}-1"

    rpm = core
    if pre:
        rpm += f"~{pre.replace('-', '.')}"
    if build:
        rpm += f".{build.replace('-', '.')}"

    if raw_stripped.startswith(("v", "V")) and "+" not in raw_stripped:
        tag = raw_stripped
    else:
        tag = f"v{display}"

    return {
        "display": display,
        "cargo": cargo,
        "macos_pkg": macos_pkg,
        "msi": msi,
        "deb": deb,
        "rpm": rpm,
        "tag": tag,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Normalize Cratermaker version strings for OS packaging.")
    parser.add_argument(
        "--version",
        default=None,
        help="Explicit raw version or git tag (defaults to live git describe or 0.0.0).",
    )
    parser.add_argument(
        "--field",
        choices=FIELDS,
        default=None,
        help="Print a single version field instead of the full JSON object.",
    )
    parser.add_argument(
        "--github-output",
        type=Path,
        default=None,
        help="Append key=value lines for all version fields to a GitHub Actions $GITHUB_OUTPUT file.",
    )
    args = parser.parse_args(argv)

    raw = args.version or git_version(ROOT_PATH) or FALLBACK_VERSION
    versions = normalize_packaging_versions(raw)

    if args.github_output is not None:
        with args.github_output.open("a", encoding="utf-8") as fh:
            for key, val in versions.items():
                fh.write(f"{key}={val}\n")

    if args.field is not None:
        print(versions[args.field])
    else:
        print(json.dumps(versions, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
