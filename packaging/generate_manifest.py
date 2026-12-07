#!/usr/bin/env python3
"""
Generate `release-manifest.json` and `SHA256SUMS.txt` for Cratermaker desktop installers.

The generated `release-manifest.json` schema is consumed by both:
1. `cratermaker-gui` (`crates/cratermaker-gui/src/updater.rs`) for in-app update notifications and SHA-256 verification.
2. `docs/_static/download-detect.js` on the documentation landing page.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from datetime import UTC, datetime
from pathlib import Path

EXPECTED_ASSETS: dict[str, str] = {
    "macos-aarch64": "Cratermaker-macos-arm64.pkg",
    "windows-x86_64": "Cratermaker-windows-x64.msi",
    "linux-deb-x86_64": "cratermaker_amd64.deb",
    "linux-deb-aarch64": "cratermaker_arm64.deb",
    "linux-rpm-x86_64": "cratermaker.x86_64.rpm",
    "linux-rpm-aarch64": "cratermaker.aarch64.rpm",
}

DEFAULT_REPO = "MintonGroup/cratermaker"
DEFAULT_DOWNLOADS_PAGE = "https://cratermaker.readthedocs.io/en/latest/download.html"


def sha256_file(path: Path) -> str:
    """Compute the lowercase hexadecimal SHA-256 digest of ``path``."""
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def build_release_manifest(
    dist_dir: Path,
    *,
    version: str,
    tag: str,
    repo: str = DEFAULT_REPO,
    downloads_page_url: str = DEFAULT_DOWNLOADS_PAGE,
    published_at: str | None = None,
    require_all: bool = False,
) -> dict[str, object]:
    """Scan ``dist_dir`` for built installers and return the manifest dictionary."""
    clean_version = version.strip().lstrip("vV")
    clean_tag = tag.strip() if tag.strip() else f"v{clean_version}"
    timestamp = published_at or datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")

    assets: dict[str, dict[str, str]] = {}
    missing: list[str] = []

    for platform_key, filename in EXPECTED_ASSETS.items():
        candidate = dist_dir / filename
        if not candidate.is_file():
            missing.append(f"{platform_key} ({filename})")
            continue
        assets[platform_key] = {
            "filename": filename,
            "url": f"https://github.com/{repo}/releases/download/{clean_tag}/{filename}",
            "sha256": sha256_file(candidate),
        }

    if require_all and missing:
        joined = ", ".join(missing)
        raise FileNotFoundError(f"Missing expected release installer artifacts in {dist_dir}: {joined}")

    return {
        "version": clean_version,
        "published_at": timestamp,
        "release_notes_url": f"https://github.com/{repo}/releases/tag/{clean_tag}",
        "downloads_page_url": downloads_page_url,
        "assets": assets,
    }


def write_manifest_and_checksums(
    dist_dir: Path,
    *,
    version: str,
    tag: str,
    repo: str = DEFAULT_REPO,
    downloads_page_url: str = DEFAULT_DOWNLOADS_PAGE,
    published_at: str | None = None,
    require_all: bool = False,
) -> tuple[Path, Path]:
    """Write ``release-manifest.json`` and ``SHA256SUMS.txt`` inside ``dist_dir``."""
    manifest = build_release_manifest(
        dist_dir,
        version=version,
        tag=tag,
        repo=repo,
        downloads_page_url=downloads_page_url,
        published_at=published_at,
        require_all=require_all,
    )
    manifest_path = dist_dir / "release-manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    assets = manifest["assets"]
    if not isinstance(assets, dict):
        raise TypeError("Expected 'assets' dictionary in release manifest")
    checksum_lines = [
        f"{entry['sha256']}  {entry['filename']}"
        for entry in sorted(assets.values(), key=lambda item: item["filename"])
    ]
    checksums_path = dist_dir / "SHA256SUMS.txt"
    checksums_path.write_text("\n".join(checksum_lines) + ("\n" if checksum_lines else ""), encoding="utf-8")
    return manifest_path, checksums_path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Generate release-manifest.json and SHA256SUMS.txt.")
    parser.add_argument("--dist-dir", type=Path, required=True, help="Directory containing built installer files.")
    parser.add_argument("--version", required=True, help="Normalized Cratermaker version string (e.g. 2026.12.0).")
    parser.add_argument("--tag", required=True, help="Git release tag (e.g. v2026.12.0).")
    parser.add_argument("--repo", default=DEFAULT_REPO, help="GitHub owner/repo slug.")
    parser.add_argument("--downloads-url", default=DEFAULT_DOWNLOADS_PAGE, help="Documentation downloads page URL.")
    parser.add_argument("--require-all", action="store_true", help="Fail if any of the 6 expected installers is absent.")
    args = parser.parse_args(argv)

    manifest_path, checksums_path = write_manifest_and_checksums(
        args.dist_dir,
        version=args.version,
        tag=args.tag,
        repo=args.repo,
        downloads_page_url=args.downloads_url,
        require_all=args.require_all,
    )
    print(f"Wrote {manifest_path} and {checksums_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
