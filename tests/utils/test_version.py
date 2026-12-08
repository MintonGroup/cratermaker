from __future__ import annotations

import importlib.util
import subprocess
import tempfile
import unittest
from pathlib import Path

from cratermaker._version_utils import FALLBACK_VERSION, get_version, git_version, normalize_git_describe

_REPO_ROOT = Path(__file__).resolve().parents[2]
_SET_VERSION_PATH = _REPO_ROOT / "buildscripts" / "set_version.py"
_SPEC = importlib.util.spec_from_file_location("set_version", _SET_VERSION_PATH)
assert _SPEC is not None and _SPEC.loader is not None
set_version_mod = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(set_version_mod)


class TestVersioning(unittest.TestCase):
    def test_normalize_git_describe(self):
        self.assertEqual(normalize_git_describe("v2025.05.3-alpha"), "2025.5.3-a0")
        self.assertEqual(normalize_git_describe("v2025.05.3-alpha-41-g7a2bba8"), "2025.5.3-a41+g7a2bba8")
        self.assertEqual(normalize_git_describe("v2026.11.0-alpha-91-g1ebf1ce4"), "2026.11.0-a91+g1ebf1ce4")
        self.assertEqual(normalize_git_describe("v2026.12.0"), "2026.12.0")
        self.assertEqual(normalize_git_describe("v2026.12.0-5-g7a2bba8"), "2026.12.0-dev5+g7a2bba8")

    def test_zip_archive_without_git_or_version_file_never_fails(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            root = Path(tmp)
            (root / "cratermaker").mkdir()
            (root / "Cargo.toml").write_text('[workspace]\n[workspace.package]\nversion = "0.0.0"\n', encoding="utf-8")
            (root / "pyproject.toml").write_text('[project.optional-dependencies]\ngui = ["cratermaker-gui"]\n', encoding="utf-8")
            self.assertIsNone(git_version(root))
            self.assertEqual(get_version(repo_root=root), FALLBACK_VERSION)

            # set_version.py without --cargo writes _version.py and leaves Cargo.toml untouched
            cargo_before = (root / "Cargo.toml").read_text(encoding="utf-8")
            written = set_version_mod.write_version_files(repo_root=root, update_cargo=False)
            self.assertEqual(written, FALLBACK_VERSION)
            self.assertTrue((root / "cratermaker" / "_version.py").is_file())
            self.assertEqual((root / "Cargo.toml").read_text(encoding="utf-8"), cargo_before)

            # set_version.py --cargo stamps [workspace.package] version in Cargo.toml for CI wheel builds
            stamped = set_version_mod.write_version_files(
                repo_root=root,
                update_cargo=True,
                explicit_version="2026.11.1-a0",
            )
            self.assertEqual(stamped, "2026.11.1-a0")
            self.assertIn('version = "2026.11.1-a0"', (root / "Cargo.toml").read_text(encoding="utf-8"))
            # ...and pins the gui extra to the cratermaker-gui wheel of the same version, also when already pinned
            self.assertIn('gui = ["cratermaker-gui==2026.11.1-a0"]', (root / "pyproject.toml").read_text(encoding="utf-8"))
            set_version_mod.write_version_files(repo_root=root, update_cargo=True, explicit_version="2026.11.2")
            self.assertIn('gui = ["cratermaker-gui==2026.11.2"]', (root / "pyproject.toml").read_text(encoding="utf-8"))
            # Raw Git tag overrides (e.g. github.event.release.tag_name) are normalized consistently across all files
            tagged = set_version_mod.write_version_files(
                repo_root=root,
                update_cargo=True,
                explicit_version="v2026.12.1-alpha",
            )
            self.assertEqual(tagged, "2026.12.1-a0")
            self.assertIn('"2026.12.1-a0"', (root / "cratermaker" / "_version.py").read_text(encoding="utf-8"))
            self.assertIn('version = "2026.12.1-a0"', (root / "Cargo.toml").read_text(encoding="utf-8"))
            self.assertIn('gui = ["cratermaker-gui==2026.12.1-a0"]', (root / "pyproject.toml").read_text(encoding="utf-8"))

    def test_git_repo_without_version_file_and_shallow_tagless_clone(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            root = Path(tmp)
            (root / "cratermaker").mkdir()
            (root / "README.md").write_text("hi\n", encoding="utf-8")
            subprocess.run(["git", "init"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "config", "user.name", "Test"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "add", "README.md"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "commit", "-m", "init"], cwd=root, check=True, capture_output=True)

            # Tagless repo still resolves a deterministic 0.0.0+g<sha> without _version.py
            v_untagged = get_version(repo_root=root)
            self.assertTrue(v_untagged.startswith("0.0.0+g"), v_untagged)

            # Tagged repo resolves exact normalized tag version without _version.py
            subprocess.run(["git", "tag", "v2026.11.1-alpha"], cwd=root, check=True, capture_output=True)
            self.assertEqual(get_version(repo_root=root), "2026.11.1-a0")

    def test_set_version_runs_without_third_party_site_packages(self):
        """set_version.py runs in a bare Python environment (python -I -S) before dependencies like numpy are installed."""
        import sys

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            root = Path(tmp)
            (root / "cratermaker").mkdir()
            (root / "buildscripts").mkdir()
            (root / "Cargo.toml").write_text('[workspace]\n[workspace.package]\nversion = "0.0.0"\n', encoding="utf-8")
            (root / "pyproject.toml").write_text('[project.optional-dependencies]\ngui = ["cratermaker-gui"]\n', encoding="utf-8")
            (root / "cratermaker" / "_version_utils.py").write_text(
                (_REPO_ROOT / "cratermaker" / "_version_utils.py").read_text(encoding="utf-8"),
                encoding="utf-8",
            )
            # Even if cratermaker/__init__.py imports missing third-party packages, set_version.py must not import it
            (root / "cratermaker" / "__init__.py").write_text("import nonexistent_third_party_pkg\n", encoding="utf-8")
            script = root / "buildscripts" / "set_version.py"
            script.write_text(_SET_VERSION_PATH.read_text(encoding="utf-8"), encoding="utf-8")

            subprocess.run(
                [sys.executable, "-I", "-S", str(script), "--cargo", "--version", "2026.11.1-a0"],
                cwd=root,
                check=True,
                capture_output=True,
                text=True,
            )
            self.assertIn('version = "2026.11.1-a0"', (root / "Cargo.toml").read_text(encoding="utf-8"))
            self.assertIn('"2026.11.1-a0"', (root / "cratermaker" / "_version.py").read_text(encoding="utf-8"))
            self.assertIn('gui = ["cratermaker-gui==2026.11.1-a0"]', (root / "pyproject.toml").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
