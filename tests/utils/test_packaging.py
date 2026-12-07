"""Tests for Cratermaker desktop installer versioning, manifest generation, and icon helpers."""

from __future__ import annotations

import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

ROOT_PATH = Path(__file__).resolve().parents[2]


def _load_module(name: str, rel_path: str):
    path = ROOT_PATH / rel_path
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


normalize_mod = _load_module("normalize_version", "packaging/normalize_version.py")
manifest_mod = _load_module("generate_manifest", "packaging/generate_manifest.py")
icons_mod = _load_module("generate_icons", "packaging/icons/generate_icons.py")
elf_mod = _load_module("bundle_elf_libs", "packaging/linux/bundle_elf_libs.py")


class TestNormalizePackagingVersions:
    def test_final_calver_release(self) -> None:
        v = normalize_mod.normalize_packaging_versions("v2026.12.0")
        assert v["display"] == "2026.12.0"
        assert v["cargo"] == "2026.12.0"
        assert v["macos_pkg"] == "2026.12.0"
        assert v["msi"] == "26.12.0"
        assert v["deb"] == "2026.12.0-1"
        assert v["rpm"] == "2026.12.0"
        assert v["tag"] == "v2026.12.0"

    def test_pep440_and_git_prerelease_tags(self) -> None:
        v_pep = normalize_mod.normalize_packaging_versions("2026.12.0a0")
        assert v_pep["cargo"] == "2026.12.0-a0"
        assert v_pep["msi"] == "26.12.0"
        assert v_pep["deb"] == "2026.12.0~a0-1"
        assert v_pep["rpm"] == "2026.12.0~a0"

        v_git = normalize_mod.normalize_packaging_versions("v2026.05.3-alpha-41-g7a2bba8")
        assert v_git["cargo"] == "2026.5.3-a41+g7a2bba8"
        assert v_git["msi"] == "26.5.3"
        assert v_git["deb"] == "2026.5.3~a41+g7a2bba8-1"
        assert v_git["rpm"] == "2026.5.3~a41.g7a2bba8"

    def test_fallback_zero_version_is_upgrade_safe_for_pkg_and_msi(self) -> None:
        v_zero = normalize_mod.normalize_packaging_versions("0.0.0")
        assert v_zero["cargo"] == "0.0.0"
        assert v_zero["macos_pkg"] == "0.1.0"
        assert v_zero["msi"] == "0.1.0"

    def test_github_output_writer(self, tmp_path: Path) -> None:
        gh_out = tmp_path / "github_output.txt"
        rc = normalize_mod.main(["--version", "v2026.12.1", "--field", "msi", "--github-output", str(gh_out)])
        assert rc == 0
        lines = dict(line.split("=", 1) for line in gh_out.read_text(encoding="utf-8").splitlines())
        assert lines["msi"] == "26.12.1"
        assert lines["cargo"] == "2026.12.1"


class TestGenerateManifest:
    def test_manifest_and_sha256sums_generation(self, tmp_path: Path) -> None:
        for key, fname in manifest_mod.EXPECTED_ASSETS.items():
            (tmp_path / fname).write_bytes(f"installer-bytes-{key}".encode())

        manifest_path, checksums_path = manifest_mod.write_manifest_and_checksums(
            tmp_path,
            version="2026.12.0",
            tag="v2026.12.0",
            published_at="2026-12-06T22:00:00Z",
            require_all=True,
        )
        data = json.loads(manifest_path.read_text(encoding="utf-8"))
        assert data["version"] == "2026.12.0"
        assert data["published_at"] == "2026-12-06T22:00:00Z"
        assert set(data["assets"].keys()) == set(manifest_mod.EXPECTED_ASSETS.keys())

        expected_mac_sha = hashlib.sha256(b"installer-bytes-macos-aarch64").hexdigest()
        assert data["assets"]["macos-aarch64"]["sha256"] == expected_mac_sha
        assert (
            data["assets"]["macos-aarch64"]["url"]
            == "https://github.com/MintonGroup/cratermaker/releases/download/v2026.12.0/Cratermaker-macos-arm64.pkg"
        )

        sums_text = checksums_path.read_text(encoding="utf-8")
        assert f"{expected_mac_sha}  Cratermaker-macos-arm64.pkg" in sums_text

    def test_require_all_raises_when_installer_missing(self, tmp_path: Path) -> None:
        (tmp_path / "Cratermaker-macos-arm64.pkg").write_bytes(b"only-mac")
        with pytest.raises(FileNotFoundError, match="Missing expected release installer artifacts"):
            manifest_mod.build_release_manifest(
                tmp_path,
                version="2026.12.0",
                tag="v2026.12.0",
                require_all=True,
            )


class TestIconGenerator:
    def test_render_master_badge_dimensions(self) -> None:
        img = icons_mod.render_master_badge(icons_mod.DEFAULT_SRC_PNG, size=128)
        assert img.size == (128, 128)
        assert img.mode == "RGBA"


class TestLinuxElfBundling:
    def test_should_exclude_bundles_libnsl_and_libcrypt_but_excludes_glibc_and_gpu(self) -> None:
        assert elf_mod.should_exclude("libnsl.so.3") is False
        assert elf_mod.should_exclude("libcrypt.so.2") is False
        assert elf_mod.should_exclude("libgdal.so.36") is False
        assert elf_mod.should_exclude("libc.so.6") is True
        assert elf_mod.should_exclude("libm.so.6") is True
        assert elf_mod.should_exclude("libvulkan.so.1") is True
        assert elf_mod.should_exclude("libX11.so.6") is True
        assert elf_mod.should_exclude("libwayland-client.so.0") is True
