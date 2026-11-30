#!/usr/bin/env python3
"""Install tracked repository Git hooks from ``.githooks/`` into ``.git/hooks/`` without clobbering Git LFS hooks."""

from __future__ import annotations

import shutil
import stat
import subprocess
from pathlib import Path


def install_hooks(repo_root: Path | None = None) -> list[Path]:
    root = (Path(__file__).resolve().parents[1] if repo_root is None else Path(repo_root)).resolve()
    src_dir = root / ".githooks"
    git_dir_out = subprocess.run(
        ["git", "rev-parse", "--git-common-dir"],
        cwd=root,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    git_dir = Path(git_dir_out)
    if not git_dir.is_absolute():
        git_dir = (root / git_dir).resolve()
    hooks_dir = git_dir / "hooks"
    hooks_dir.mkdir(parents=True, exist_ok=True)

    installed: list[Path] = []
    for hook in sorted(src_dir.iterdir()):
        if not hook.is_file() or hook.name.startswith("."):
            continue
        dest = hooks_dir / hook.name
        shutil.copy2(hook, dest)
        dest.chmod(dest.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
        installed.append(dest)
    return installed


if __name__ == "__main__":
    paths = install_hooks()
    for p in paths:
        print(f"Installed Git hook: {p}")
