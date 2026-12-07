"""Runtime and build-time version resolution for Cratermaker."""

from __future__ import annotations

import re
import subprocess
from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as metadata_version
from pathlib import Path

FALLBACK_VERSION = "0.0.0"
_PRE_TAGS = (("alpha", "a"), ("beta", "b"), ("rc", "rc"))


def normalize_git_describe(raw: str) -> str:
    """
    Convert ``git describe --tags`` output into a version string valid in both Cargo SemVer and Python PEP 440.

    Examples
    --------
    - ``v2025.05.3-alpha`` -> ``2025.5.3-a0``
    - ``v2025.05.3-alpha-41-g7a2bba8`` -> ``2025.5.3-a41+g7a2bba8``
    - ``v2026.12.0`` -> ``2026.12.0``
    - ``v2026.12.0-5-g7a2bba8`` -> ``2026.12.0-dev5+g7a2bba8``
    """
    ver = raw.strip().lstrip("v")
    parts = ver.split(".", 2)
    if len(parts) >= 2 and parts[0].isdigit() and parts[1].isdigit():
        parts[0] = str(int(parts[0]))
        parts[1] = str(int(parts[1]))
        if len(parts) > 2:
            m = re.match(r"^(\d+)(.*)$", parts[2])
            if m:
                parts[2] = f"{int(m.group(1))}{m.group(2)}"
        ver = ".".join(parts)

    for word, short in _PRE_TAGS:
        marker = f"{word}-"
        if marker in ver:
            head, tail = ver.split(marker, 1)
            return f"{head}{short}{tail.replace('-', '+')}"
        if ver.endswith(f"-{word}") or ver.endswith(word):
            return re.sub(rf"{word}$", f"{short}0", ver)

    # Post-release commit count on a final tag: 2026.12.0-5-g7a2bba8 -> 2026.12.0-dev5+g7a2bba8
    m_post = re.match(r"^([0-9]+\.[0-9]+\.[0-9]+)-(\d+)-(g[0-9a-fA-F]+.*)$", ver)
    if m_post:
        return f"{m_post.group(1)}-dev{m_post.group(2)}+{m_post.group(3).replace('-', '.')}"
    return ver


def to_cargo_semver(version: str) -> str:
    """
    Ensure ``version`` is valid Cargo SemVer 2.0 (inserting ``-`` before PEP 440 pre-release suffixes like ``2026.12.0a0``).
    """
    ver = normalize_git_describe(version)
    m = re.match(r"^(\d+\.\d+\.\d+)(a|b|rc|dev)(\d+.*)$", ver)
    if m:
        return f"{m.group(1)}-{m.group(2)}{m.group(3)}"
    return ver


def git_version(repo_root: Path | None = None) -> str | None:
    """Return the normalized ``git describe --tags`` version for ``repo_root``, or ``None`` if unavailable."""
    root = (Path(__file__).resolve().parents[1] if repo_root is None else Path(repo_root)).resolve()
    if not (root / ".git").exists():
        return None
    try:
        out = subprocess.check_output(
            ["git", "describe", "--tags"],
            cwd=root,
            stderr=subprocess.DEVNULL,
            text=True,
        )
    except (OSError, subprocess.SubprocessError):
        try:
            sha = subprocess.check_output(
                ["git", "rev-parse", "--short", "HEAD"],
                cwd=root,
                stderr=subprocess.DEVNULL,
                text=True,
            ).strip()
        except (OSError, subprocess.SubprocessError):
            return None
        return f"{FALLBACK_VERSION}+g{sha}" if sha else None
    return normalize_git_describe(out)


def get_version(repo_root: Path | None = None) -> str:
    """
    Resolve Cratermaker's version without requiring any manual setup on fresh clones or ZIP downloads.

    Resolution order:
    1. Live ``git describe --tags`` when imported directly from a Git working tree (editable dev installs), so switching
       branches or making commits never reads a stale ``_version.py``.
    2. ``cratermaker._version`` if generated (wheels, sdists, and non-editable CI/RTD ``site-packages`` installs).
    3. Installed Python package metadata (``importlib.metadata.version("cratermaker")``), unless it is the ``0.0.0`` placeholder.
    4. ``FALLBACK_VERSION`` (``"0.0.0"``), e.g. a downloaded GitHub ZIP archive without Git tags.
    """
    from_git = git_version(repo_root=repo_root)
    if from_git:
        return from_git

    if repo_root is None:
        try:
            from cratermaker._version import version as static_version  # type: ignore[import-not-found]

            if static_version:
                return str(static_version)
        except ImportError:
            pass

        try:
            installed = metadata_version("cratermaker")
            if installed and installed != FALLBACK_VERSION:
                return installed
        except PackageNotFoundError:
            pass

    return FALLBACK_VERSION
