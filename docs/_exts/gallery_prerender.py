"""
Sphinx extension to pre-render high-resolution gallery examples locally and reuse them on ReadTheDocs.

How it works
------------
1. Examples remain clean user-facing scripts (no environment checks or Sphinx boilerplate).
2. Any gallery example calling ``show3d()`` or instantiating ``Simulation(...)`` with a real surface
   (i.e. excluding dummy ``gridlevel=0`` setups) is automatically managed by this extension. This can
   also be overridden per file with a ``# cratermaker: prerender=true|false`` comment.
3. Local pre-render build (``make -C docs prerender`` or ``CRATERMAKER_PRERENDER=1``):
   - Unchanged examples with an up-to-date cache in ``docs/_prerendered/`` are restored first so only new or
     modified examples need to execute (unless ``CRATERMAKER_PRERENDER_FORCE=1`` is set).
   - After Sphinx-Gallery finishes executing, each managed example's generated ``.rst`` (with portable
     relative ``offlineviewer`` paths), ``.py.md5``, ``.codeobj.json``, ``.cost.json``, ``.ipynb``,
     static ``.png``/thumbnail images, and interactive ``.vtksz`` scenes (when present) are saved to
     ``docs/_prerendered/``.
4. ReadTheDocs build (``READTHEDOCS=True``) and routine local builds (``make -C docs html``):
   - Before Sphinx-Gallery runs, matching pre-rendered artifacts are copied from ``docs/_prerendered/`` into
     ``docs/auto_examples/``.
   - Sphinx-Gallery sees matching ``.py.md5`` checksums and skips executing those scripts altogether, using zero
     simulation RAM/CPU on ReadTheDocs while preserving high-resolution interactive scenes, plots, stdout, and API links.
   - If a managed example on ReadTheDocs has a missing or stale cache, execution is skipped with a warning
     rather than risking an out-of-memory build failure.
"""

from __future__ import annotations

import ast
import os
import re
import shutil
import zipfile
from pathlib import Path
from typing import TYPE_CHECKING

from sphinx.util import logging
from sphinx_gallery.gen_rst import get_md5sum

if TYPE_CHECKING:
    from sphinx.application import Sphinx

logger = logging.getLogger(__name__)

_PRERENDER_COMMENT_RE = re.compile(r"^\s*#\s*cratermaker:\s*prerender\s*=\s*(true|false)\s*$", re.IGNORECASE | re.MULTILINE)
_OFFLINEVIEWER_RE = re.compile(r"^([ \t]*\.\.[ \t]+offlineviewer::[ \t]+)\S*?images/(sphx_glr_\S+\.vtksz)[ \t]*$", re.MULTILINE)
_LFS_POINTER_PREFIX = b"version https://git-lfs.github.com/spec/v1"


def _calls_show3d(tree: ast.AST) -> bool:
    """Return True if ``tree`` contains a ``show3d(...)`` call."""
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            func = node.func
            if isinstance(func, ast.Attribute) and func.attr == "show3d":
                return True
            if isinstance(func, ast.Name) and func.id == "show3d":
                return True
    return False


def _is_zero_literal(node: ast.AST) -> bool:
    return isinstance(node, ast.Constant) and node.value == 0 and not isinstance(node.value, bool)


def _calls_full_simulation(tree: ast.AST) -> bool:
    """Return True if ``tree`` calls ``Simulation(...)`` without a dummy ``gridlevel=0`` argument."""
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        is_sim = (isinstance(func, ast.Name) and func.id == "Simulation") or (
            isinstance(func, ast.Attribute) and func.attr == "Simulation"
        )
        if not is_sim:
            continue
        has_dummy_grid = any(kw.arg == "gridlevel" and _is_zero_literal(kw.value) for kw in node.keywords)
        if not has_dummy_grid:
            return True
    return False


def _classify_example(py_file: Path) -> tuple[bool, bool]:
    """Return ``(should_prerender, expects_vtksz)`` for ``py_file``."""
    try:
        source = py_file.read_text(encoding="utf-8")
    except OSError:
        return False, False

    try:
        tree = ast.parse(source, filename=str(py_file))
    except SyntaxError:
        return False, False

    has_show3d = _calls_show3d(tree)
    match = _PRERENDER_COMMENT_RE.search(source)
    if match is not None:
        enabled = match.group(1).lower() == "true"
        return enabled, enabled and has_show3d

    enabled = has_show3d or _calls_full_simulation(tree)
    return enabled, has_show3d


def should_prerender(py_file: Path) -> bool:
    """Determine whether an example script should be pre-rendered."""
    return _classify_example(py_file)[0]


def normalize_rst_paths(rst_text: str) -> str:
    """Rewrite machine-specific absolute ``offlineviewer`` paths to portable relative ``images/...`` paths."""
    return _OFFLINEVIEWER_RE.sub(r"\1images/\2", rst_text)


def _is_lfs_pointer(file_path: Path) -> bool:
    """Return True if ``file_path`` is an unfetched Git LFS text pointer rather than binary content."""
    try:
        if not file_path.is_file() or file_path.stat().st_size > 1024:
            return False
        with file_path.open("rb") as f:
            header = f.read(len(_LFS_POINTER_PREFIX))
        return header == _LFS_POINTER_PREFIX
    except OSError:
        return False


def _matching_images(images_dir: Path, stem: str) -> list[Path]:
    """Return all ``sphx_glr_<stem>_<NNN>.*`` files in ``images_dir``."""
    if not images_dir.is_dir():
        return []
    pattern = re.compile(rf"^sphx_glr_{re.escape(stem)}_\d+\..+$")
    return sorted(p for p in images_dir.iterdir() if p.is_file() and pattern.match(p.name))


def _matching_thumbs(thumb_dir: Path, stem: str) -> list[Path]:
    """Return all ``sphx_glr_<stem>_thumb.*`` files in ``thumb_dir``."""
    if not thumb_dir.is_dir():
        return []
    pattern = re.compile(rf"^sphx_glr_{re.escape(stem)}_thumb\..+$")
    return sorted(p for p in thumb_dir.iterdir() if p.is_file() and pattern.match(p.name))


def _iter_gallery_pairs(app: Sphinx) -> list[tuple[Path, Path]]:
    """Return ``(examples_root, gallery_root)`` directory pairs resolved from ``sphinx_gallery_conf``."""
    srcdir = Path(app.srcdir).resolve()
    gallery_conf = app.config.sphinx_gallery_conf
    examples_dirs = gallery_conf.get("examples_dirs", "../examples")
    gallery_dirs = gallery_conf.get("gallery_dirs", "auto_examples")
    if isinstance(examples_dirs, (str, Path)):
        examples_dirs = [examples_dirs]
    if isinstance(gallery_dirs, (str, Path)):
        gallery_dirs = [gallery_dirs]
    return [((srcdir / ex).resolve(), (srcdir / gal).resolve()) for ex, gal in zip(examples_dirs, gallery_dirs)]


def _iter_prerender_candidates(examples_root: Path) -> list[tuple[Path, bool]]:
    """Return sorted ``(py_file, expects_vtksz)`` pairs under ``examples_root`` that qualify for pre-rendering."""
    if not examples_root.is_dir():
        return []
    results: list[tuple[Path, bool]] = []
    for p in sorted(examples_root.rglob("*.py")):
        if p.is_file():
            enabled, expects_vtksz = _classify_example(p)
            if enabled:
                results.append((p, expects_vtksz))
    return results


def _write_example_zip(target_py: Path, target_ipynb: Path, target_zip: Path) -> None:
    """Create the downloadable ``<stem>.zip`` bundle expected by Sphinx-Gallery."""
    with zipfile.ZipFile(target_zip, mode="w", compression=zipfile.ZIP_DEFLATED) as zf:
        if target_py.is_file():
            zf.write(target_py, arcname=target_py.name)
        if target_ipynb.is_file():
            zf.write(target_ipynb, arcname=target_ipynb.name)


def _cache_is_valid(cache_dir: Path, fname: str, stem: str, expected_md5: str, expects_vtksz: bool) -> bool:
    """Check whether ``cache_dir`` holds a complete, matching, LFS-hydrated cache for ``fname``."""
    md5_file = cache_dir / f"{fname}.md5"
    rst_file = cache_dir / f"{stem}.rst"
    if not md5_file.is_file() or not rst_file.is_file():
        return False
    if md5_file.read_text(encoding="utf-8").strip() != expected_md5:
        return False

    images = _matching_images(cache_dir / "images", stem)
    if not images:
        return False
    if expects_vtksz and not any(p.suffix == ".vtksz" for p in images):
        return False

    for asset in images + _matching_thumbs(cache_dir / "images" / "thumb", stem):
        if _is_lfs_pointer(asset):
            logger.warning(
                "Pre-rendered asset '%s' is an unfetched Git LFS pointer. Run 'git lfs pull' to fetch high-res files.",
                asset,
            )
            return False
    return True


def _target_is_complete(target_dir: Path, fname: str, stem: str, expected_md5: str) -> bool:
    """Check whether ``auto_examples`` already has up-to-date artifacts for ``fname``."""
    md5_file = target_dir / f"{fname}.md5"
    if not md5_file.is_file() or md5_file.read_text(encoding="utf-8").strip() != expected_md5:
        return False
    required = [
        target_dir / fname,
        target_dir / f"{stem}.rst",
        target_dir / f"{stem}.ipynb",
        target_dir / f"{stem}.zip",
    ]
    if not all(p.is_file() for p in required):
        return False
    return bool(_matching_images(target_dir / "images", stem))


def _restore_one_example(src_file: Path, cache_dir: Path, target_dir: Path) -> None:
    """Copy cached gallery artifacts for ``src_file`` from ``cache_dir`` into ``target_dir``."""
    fname = src_file.name
    stem = src_file.stem
    target_dir.mkdir(parents=True, exist_ok=True)
    (target_dir / "images" / "thumb").mkdir(parents=True, exist_ok=True)

    target_py = target_dir / fname
    shutil.copy2(src_file, target_py)

    rst_text = normalize_rst_paths((cache_dir / f"{stem}.rst").read_text(encoding="utf-8"))
    (target_dir / f"{stem}.rst").write_text(rst_text, encoding="utf-8")

    for suffix in (f"{fname}.md5", f"{stem}.codeobj.json", f"{stem}.cost.json", f"{stem}.ipynb"):
        cached_item = cache_dir / suffix
        if cached_item.is_file():
            shutil.copy2(cached_item, target_dir / suffix)

    _write_example_zip(target_py, target_dir / f"{stem}.ipynb", target_dir / f"{stem}.zip")

    for old_img in _matching_images(target_dir / "images", stem):
        old_img.unlink()
    for old_thumb in _matching_thumbs(target_dir / "images" / "thumb", stem):
        old_thumb.unlink()

    for img in _matching_images(cache_dir / "images", stem):
        shutil.copy2(img, target_dir / "images" / img.name)
    for thumb in _matching_thumbs(cache_dir / "images" / "thumb", stem):
        shutil.copy2(thumb, target_dir / "images" / "thumb" / thumb.name)


def restore_prerendered_examples(app: Sphinx) -> None:
    """
    Restore pre-rendered high-resolution gallery outputs before Sphinx-Gallery runs.

    Connected to ``builder-inited`` with priority 100 (after Sphinx-Gallery initializes config at priority 10,
    and before ``generate_gallery_rst`` executes at priority 500).
    """
    srcdir = Path(app.srcdir).resolve()
    prerender_root = (srcdir / app.config.gallery_prerender_dir).resolve()

    is_rtd = os.environ.get("READTHEDOCS") == "True"
    is_prerender = os.environ.get("CRATERMAKER_PRERENDER") == "1" and not is_rtd
    is_force = os.environ.get("CRATERMAKER_PRERENDER_FORCE") == "1" and is_prerender
    filter_pattern = os.environ.get("CRATERMAKER_PRERENDER_FILTER", "").strip()
    filter_re = re.compile(filter_pattern) if filter_pattern else None

    restored_count = 0
    unrendered_rtd_filenames: list[str] = []

    for examples_root, gallery_root in _iter_gallery_pairs(app):
        for src_file, expects_vtksz in _iter_prerender_candidates(examples_root):
            rel_path = src_file.relative_to(examples_root)
            rel_subdir = rel_path.parent
            fname = src_file.name
            stem = src_file.stem

            cache_dir = prerender_root / rel_subdir
            target_dir = gallery_root / rel_subdir

            if is_force and (filter_re is None or filter_re.search(str(rel_path))):
                md5_target = target_dir / f"{fname}.md5"
                if md5_target.is_file():
                    md5_target.unlink()
                continue

            expected_md5 = get_md5sum(src_file, mode="t")
            if _cache_is_valid(cache_dir, fname, stem, expected_md5, expects_vtksz):
                if not _target_is_complete(target_dir, fname, stem, expected_md5):
                    _restore_one_example(src_file, cache_dir, target_dir)
                    restored_count += 1
                else:
                    target_rst = target_dir / f"{stem}.rst"
                    if target_rst.is_file():
                        normalized = normalize_rst_paths(target_rst.read_text(encoding="utf-8"))
                        target_rst.write_text(normalized, encoding="utf-8")
            elif is_rtd:
                logger.warning(
                    "Pre-rendered gallery cache is missing or out-of-date for '%s'. "
                    "Skipping execution on ReadTheDocs to avoid memory limits; "
                    "run 'make -C docs prerender' locally and commit '%s'.",
                    rel_path.as_posix(),
                    app.config.gallery_prerender_dir,
                )
                md5_target = target_dir / f"{fname}.md5"
                if md5_target.is_file():
                    md5_target.unlink()
                unrendered_rtd_filenames.append(fname)

    if restored_count:
        logger.info("[gallery_prerender] Restored %d pre-rendered gallery example(s) from %s", restored_count, prerender_root)

    if filter_pattern and is_prerender:
        app.config.sphinx_gallery_conf["filename_pattern"] = filter_pattern
    elif unrendered_rtd_filenames:
        gallery_conf = app.config.sphinx_gallery_conf
        orig_pattern = gallery_conf.get("filename_pattern", r"\.py")
        excluded = "|".join(re.escape(name) for name in unrendered_rtd_filenames)
        gallery_conf["filename_pattern"] = rf"^(?!.*(?:{excluded})$).*(?:{orig_pattern})"


def save_prerendered_examples(app: Sphinx) -> None:
    """
    Export freshly generated high-resolution gallery outputs into ``docs/_prerendered/``.

    Connected to ``builder-inited`` with priority 900 (immediately after ``generate_gallery_rst`` finishes).
    Only active when ``CRATERMAKER_PRERENDER=1`` and not on ReadTheDocs.
    """
    is_rtd = os.environ.get("READTHEDOCS") == "True"
    is_prerender = os.environ.get("CRATERMAKER_PRERENDER") == "1" and not is_rtd
    if not is_prerender:
        return

    srcdir = Path(app.srcdir).resolve()
    prerender_root = (srcdir / app.config.gallery_prerender_dir).resolve()
    filter_pattern = os.environ.get("CRATERMAKER_PRERENDER_FILTER", "").strip()
    filter_re = re.compile(filter_pattern) if filter_pattern else None

    saved_count = 0
    active_stems_by_subdir: dict[Path, set[str]] = {}

    for examples_root, gallery_root in _iter_gallery_pairs(app):
        for src_file, expects_vtksz in _iter_prerender_candidates(examples_root):
            rel_path = src_file.relative_to(examples_root)
            rel_subdir = rel_path.parent
            fname = src_file.name
            stem = src_file.stem
            active_stems_by_subdir.setdefault(rel_subdir, set()).add(stem)

            if filter_re is not None and not filter_re.search(str(rel_path)):
                continue

            target_dir = gallery_root / rel_subdir
            target_md5 = target_dir / f"{fname}.md5"
            target_rst = target_dir / f"{stem}.rst"
            expected_md5 = get_md5sum(src_file, mode="t")

            if not target_md5.is_file() or target_md5.read_text(encoding="utf-8").strip() != expected_md5:
                logger.warning("[gallery_prerender] Skipping save for '%s' (not executed or failed).", rel_path.as_posix())
                continue
            if not target_rst.is_file():
                continue

            images = _matching_images(target_dir / "images", stem)
            if not images or (expects_vtksz and not any(p.suffix == ".vtksz" for p in images)):
                logger.warning("[gallery_prerender] Skipping save for '%s' (missing expected output scene/images).", rel_path.as_posix())
                continue

            cache_dir = prerender_root / rel_subdir
            (cache_dir / "images" / "thumb").mkdir(parents=True, exist_ok=True)

            normalized_rst = normalize_rst_paths(target_rst.read_text(encoding="utf-8"))
            target_rst.write_text(normalized_rst, encoding="utf-8")
            (cache_dir / f"{stem}.rst").write_text(normalized_rst, encoding="utf-8")

            for suffix in (f"{fname}.md5", f"{stem}.codeobj.json", f"{stem}.cost.json", f"{stem}.ipynb"):
                src_item = target_dir / suffix
                if src_item.is_file():
                    shutil.copy2(src_item, cache_dir / suffix)

            for old_img in _matching_images(cache_dir / "images", stem):
                old_img.unlink()
            for old_thumb in _matching_thumbs(cache_dir / "images" / "thumb", stem):
                old_thumb.unlink()

            for img in images:
                shutil.copy2(img, cache_dir / "images" / img.name)
            for thumb in _matching_thumbs(target_dir / "images" / "thumb", stem):
                shutil.copy2(thumb, cache_dir / "images" / "thumb" / thumb.name)

            saved_count += 1

    # Prune orphaned cached stems on unfiltered full prerender runs
    if filter_re is None and prerender_root.is_dir():
        for md5_file in list(prerender_root.rglob("*.py.md5")):
            rel_subdir = md5_file.parent.relative_to(prerender_root)
            fname = md5_file.name[: -len(".md5")]
            stem = Path(fname).stem
            if stem not in active_stems_by_subdir.get(rel_subdir, set()):
                logger.info("[gallery_prerender] Removing obsolete pre-rendered cache for '%s/%s'", rel_subdir, fname)
                for p in md5_file.parent.glob(f"{stem}.*"):
                    if p.is_file():
                        p.unlink()
                for p in _matching_images(md5_file.parent / "images", stem):
                    p.unlink()
                for p in _matching_thumbs(md5_file.parent / "images" / "thumb", stem):
                    p.unlink()

    logger.info("[gallery_prerender] Saved %d pre-rendered gallery example(s) to %s", saved_count, prerender_root)


def _exclude_prerender_dir(app: Sphinx, config: object) -> None:
    prerender_dir = getattr(config, "gallery_prerender_dir", "_prerendered")
    if prerender_dir and prerender_dir not in config.exclude_patterns:
        config.exclude_patterns.append(prerender_dir)


def setup(app: Sphinx) -> dict[str, object]:
    app.add_config_value("gallery_prerender_dir", "_prerendered", "html")
    app.connect("config-inited", _exclude_prerender_dir)
    app.connect("builder-inited", restore_prerendered_examples, priority=100)
    app.connect("builder-inited", save_prerendered_examples, priority=900)
    return {
        "version": "0.1",
        "parallel_read_safe": True,
        "parallel_write_safe": True,
    }
