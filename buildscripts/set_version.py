#!/usr/bin/env python3
"""
Write ``cratermaker/_version.py`` (and optionally stamp ``Cargo.toml`` for release/CI wheel builds).

By default, tracked ``Cargo.toml`` files are NOT modified so local documentation builds and branch work never
dirty the Git working tree or create merge conflicts. Pass ``--cargo`` in CI release/wheel workflows to stamp
the workspace ``Cargo.toml`` before ``maturin`` builds wheels or source distributions.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

ROOT_PATH = Path(__file__).resolve().parents[1]
if str(ROOT_PATH) not in sys.path:
    sys.path.insert(0, str(ROOT_PATH))

from cratermaker._version_utils import FALLBACK_VERSION, git_version  # noqa: E402


def write_version_files(
    repo_root: Path = ROOT_PATH,
    *,
    update_cargo: bool = False,
    explicit_version: str | None = None,
) -> str:
    version = explicit_version or git_version(repo_root) or FALLBACK_VERSION
    version_file = repo_root / "cratermaker" / "_version.py"
    version_file.write_text(f'__version__ = version = "{version}"\n', encoding="utf-8")
    print(f"Wrote {version_file} with version: {version}")

    if update_cargo:
        workspace_cargo = repo_root / "Cargo.toml"
        cargo_contents = workspace_cargo.read_text(encoding="utf-8")
        new_cargo_contents, n_subs = re.subn(
            r'(\[workspace\.package\][^\[]*?^\s*version\s*=\s*)".*?"',
            rf'\1"{version}"',
            cargo_contents,
            count=1,
            flags=re.MULTILINE | re.DOTALL,
        )
        if n_subs == 0:
            raise RuntimeError(f"Could not find [workspace.package] version in {workspace_cargo}")
        workspace_cargo.write_text(new_cargo_contents, encoding="utf-8")
        print(f"Updated {workspace_cargo} [workspace.package] to version: {version}")

    return version


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate cratermaker/_version.py and optionally stamp Cargo.toml.")
    parser.add_argument(
        "--cargo",
        action="store_true",
        help="Also stamp [workspace.package] version in Cargo.toml (intended for CI wheel/sdist builds).",
    )
    parser.add_argument("--version", default=None, help="Override version string instead of querying git describe.")
    args = parser.parse_args(argv)
    write_version_files(update_cargo=args.cargo, explicit_version=args.version)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
