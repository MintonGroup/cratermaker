from __future__ import annotations

import importlib.util
import subprocess
import tempfile
import unittest
from pathlib import Path

_REPO_ROOT = Path(__file__).resolve().parents[2]
_EXT_PATH = _REPO_ROOT / "docs" / "_exts" / "gallery_prerender.py"
_SPEC = importlib.util.spec_from_file_location("gallery_prerender", _EXT_PATH)
assert _SPEC is not None and _SPEC.loader is not None
gp = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(gp)


def _write_valid_fixture(root: Path, *, calls_show3d: bool = True) -> tuple[Path, Path]:
    ex_dir = root / "examples" / "01-demo"
    pre_dir = root / "docs" / "_prerendered" / "01-demo"
    (pre_dir / "images" / "thumb").mkdir(parents=True, exist_ok=True)
    ex_dir.mkdir(parents=True, exist_ok=True)

    stem = "1.1-demo"
    py_file = ex_dir / f"{stem}.py"
    body = "import cratermaker as cm\nsim = cm.Simulation()\n"
    if calls_show3d:
        body += "sim.show3d()\n"
    py_file.write_text(body, encoding="utf-8")

    (pre_dir / f"{stem}.py.md5").write_text(gp.compute_text_md5(body) + "\n", encoding="utf-8")
    (pre_dir / f"{stem}.rst").write_text(
        f".. offlineviewer:: images/sphx_glr_{stem}_001.vtksz\n",
        encoding="utf-8",
    )
    (pre_dir / "images" / f"sphx_glr_{stem}_001.png").write_bytes(b"\x89PNG\r\n\x1a\nfake")
    if calls_vtksz := calls_show3d:
        _ = calls_vtksz
        (pre_dir / "images" / f"sphx_glr_{stem}_001.vtksz").write_bytes(b"PK\x03\x04fakevtksz")
    (pre_dir / "images" / "thumb" / f"sphx_glr_{stem}_thumb.png").write_bytes(b"\x89PNG\r\n\x1a\nthumb")
    return py_file, pre_dir


class TestGalleryPrerenderCheck(unittest.TestCase):
    def test_repo_prerender_cache_is_up_to_date(self):
        """Every managed gallery example in the repository has an up-to-date, hydrated pre-rendered cache."""
        errors = gp.check_prerender_cache(_REPO_ROOT)
        self.assertEqual(errors, [], "\n".join(errors))

    def test_working_tree_detects_stale_missing_lfs_unnormalized_and_orphans(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            root = Path(tmp)
            py_file, pre_dir = _write_valid_fixture(root, calls_show3d=True)
            self.assertEqual(gp.check_prerender_cache(root), [])

            # 1. Missing .vtksz when show3d() is called
            vtksz = pre_dir / "images" / "sphx_glr_1.1-demo_001.vtksz"
            vtksz.unlink()
            errs = gp.check_prerender_cache(root)
            self.assertTrue(any(".vtksz" in e for e in errs), errs)

            # 2. Valid Git LFS pointer passes in CI mode (require_lfs=False) unless empty, and fails when require_lfs=True
            vtksz.write_bytes(b"version https://git-lfs.github.com/spec/v1\noid sha256:abc\nsize 123\n")
            self.assertEqual(gp.check_prerender_cache(root, require_lfs=False), [])
            errs = gp.check_prerender_cache(root, require_lfs=True)
            self.assertTrue(any("LFS pointer" in e for e in errs), errs)
            vtksz.write_bytes(b"version https://git-lfs.github.com/spec/v1\noid sha256:abc\nsize 0\n")
            errs = gp.check_prerender_cache(root, require_lfs=False)
            self.assertTrue(any("LFS pointer" in e for e in errs), errs)
            vtksz.write_bytes(b"PK\x03\x04fakevtksz")

            # 3. Non-portable absolute path in .rst
            rst_file = pre_dir / "1.1-demo.rst"
            rst_file.write_text(".. offlineviewer:: /Users/someone/docs/auto_examples/images/sphx_glr_1.1-demo_001.vtksz\n")
            errs = gp.check_prerender_cache(root)
            self.assertTrue(any("non-portable" in e for e in errs), errs)
            rst_file.write_text(".. offlineviewer:: images/sphx_glr_1.1-demo_001.vtksz\n")

            # 4. Stale MD5 after editing example
            py_file.write_text(py_file.read_text(encoding="utf-8") + "# edited\n", encoding="utf-8")
            errs = gp.check_prerender_cache(root)
            self.assertTrue(any("stale" in e for e in errs), errs)
            (pre_dir / "1.1-demo.py.md5").write_text(gp.compute_text_md5(py_file.read_bytes()) + "\n", encoding="utf-8")
            self.assertEqual(gp.check_prerender_cache(root), [])

            # 5. Orphaned .py.md5 file
            (pre_dir / "9.9-deleted.py.md5").write_text("0" * 32 + "\n", encoding="utf-8")
            errs = gp.check_prerender_cache(root)
            self.assertTrue(any("orphaned" in e for e in errs), errs)

    def test_staged_git_index_check_and_pre_commit_workflow(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            root = Path(tmp)
            py_file, pre_dir = _write_valid_fixture(root, calls_show3d=True)

            subprocess.run(["git", "init"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "config", "user.email", "test@example.com"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "config", "user.name", "Test"], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "add", "."], cwd=root, check=True, capture_output=True)
            subprocess.run(["git", "commit", "-m", "initial"], cwd=root, check=True, capture_output=True)

            self.assertEqual(gp.check_prerender_cache(root, staged=True), [])

            # Unstaged WIP edits to an example do not block unrelated code commits
            (root / "README.txt").write_text("code edit\n", encoding="utf-8")
            subprocess.run(["git", "add", "README.txt"], cwd=root, check=True, capture_output=True)
            orig_py = py_file.read_text(encoding="utf-8")
            py_file.write_text(orig_py + "# wip unstaged\n", encoding="utf-8")
            self.assertEqual(gp.check_prerender_cache(root, staged=True), [])

            # Staging the edited example while updating _prerendered ONLY on disk (forgetting git add docs/_prerendered) MUST fail
            updated_py = orig_py + "# committed change\n"
            py_file.write_text(updated_py, encoding="utf-8")
            (pre_dir / "1.1-demo.py.md5").write_text(gp.compute_text_md5(updated_py) + "\n", encoding="utf-8")
            subprocess.run(["git", "add", str(py_file.relative_to(root))], cwd=root, check=True, capture_output=True)
            errs = gp.check_prerender_cache(root, staged=True)
            self.assertTrue(any("stale" in e for e in errs), errs)

            # Staging docs/_prerendered resolves the error
            subprocess.run(["git", "add", "docs/_prerendered"], cwd=root, check=True, capture_output=True)
            self.assertEqual(gp.check_prerender_cache(root, staged=True), [])


if __name__ == "__main__":
    unittest.main()
