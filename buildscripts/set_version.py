#!/usr/bin/env python3
"""
Write ``cratermaker/_version.py`` (and optionally stamp ``Cargo.toml`` and the ``gui`` extra for release/CI wheel builds).

By default, tracked ``Cargo.toml`` files are NOT modified so local documentation builds and branch work never
dirty the Git working tree or create merge conflicts. Pass ``--cargo`` in CI release/wheel workflows to stamp
the workspace ``Cargo.toml`` before ``maturin`` builds wheels or source distributions, and to pin the ``gui`` extra in
``pyproject.toml`` to ``cratermaker-gui`` of the same version.
"""

from __future__ import annotations

import argparse
import importlib.util
import re
from pathlib import Path

ROOT_PATH = Path(__file__).resolve().parents[1]
_VERSION_UTILS_PATH = ROOT_PATH / "cratermaker" / "_version_utils.py"
_SPEC = importlib.util.spec_from_file_location("_version_utils", _VERSION_UTILS_PATH)
if _SPEC is None or _SPEC.loader is None:
    raise RuntimeError(f"Could not load {_VERSION_UTILS_PATH}")
_version_utils = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(_version_utils)
FALLBACK_VERSION = _version_utils.FALLBACK_VERSION
git_version = _version_utils.git_version
normalize_git_describe = _version_utils.normalize_git_describe
to_cargo_semver = _version_utils.to_cargo_semver


def write_version_files(
    repo_root: Path = ROOT_PATH,
    *,
    update_cargo: bool = False,
    explicit_version: str | None = None,
) -> str:
    version = normalize_git_describe(explicit_version) if explicit_version else (git_version(repo_root) or FALLBACK_VERSION)
    version_file = repo_root / "cratermaker" / "_version.py"
    version_file.write_text(f'__version__ = version = "{version}"\n', encoding="utf-8")
    print(f"Wrote {version_file} with version: {version}")

    if update_cargo:
        cargo_version = to_cargo_semver(version)
        workspace_cargo = repo_root / "Cargo.toml"
        cargo_contents = workspace_cargo.read_text(encoding="utf-8")
        new_cargo_contents, n_subs = re.subn(
            r'(\[workspace\.package\][^\[]*?^\s*version\s*=\s*)".*?"',
            rf'\1"{cargo_version}"',
            cargo_contents,
            count=1,
            flags=re.MULTILINE | re.DOTALL,
        )
        if n_subs == 0:
            raise RuntimeError(f"Could not find [workspace.package] version in {workspace_cargo}")
        workspace_cargo.write_text(new_cargo_contents, encoding="utf-8")
        print(f"Updated {workspace_cargo} [workspace.package] to version: {cargo_version}")

        # The `gui` extra must install the cratermaker-gui wheel built from the same commit: the GUI reads and writes
        # the same simulation files as the Python package.
        pyproject = repo_root / "pyproject.toml"
        pyproject_contents = pyproject.read_text(encoding="utf-8")
        new_pyproject_contents, n_subs = re.subn(
            r'^(gui\s*=\s*\[\s*")cratermaker-gui(?:==[^"]*)?("\s*\])',
            rf"\g<1>cratermaker-gui=={version}\g<2>",
            pyproject_contents,
            count=1,
            flags=re.MULTILINE,
        )
        if n_subs == 0:
            raise RuntimeError(f'Could not find the gui = ["cratermaker-gui"] extra in {pyproject}')
        pyproject.write_text(new_pyproject_contents, encoding="utf-8")
        print(f"Pinned the gui extra in {pyproject} to cratermaker-gui=={version}")

    return version


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate cratermaker/_version.py and optionally stamp Cargo.toml.")
    parser.add_argument(
        "--cargo",
        action="store_true",
        help="Also stamp [workspace.package] version in Cargo.toml and pin the gui extra in pyproject.toml "
        "(intended for CI wheel/sdist builds).",
    )
    parser.add_argument("--version", default=None, help="Override version string instead of querying git describe.")
    args = parser.parse_args(argv)
    write_version_files(update_cargo=args.cargo, explicit_version=args.version)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
