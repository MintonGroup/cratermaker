"""
Sphinx extension to pre-render high-resolution gallery examples locally and reuse them on ReadTheDocs.

How it works
------------
1. Examples remain clean user-facing scripts (no environment checks or Sphinx boilerplate).
2. Any gallery example calling ``show3d()`` or instantiating ``Simulation(...)`` with a real surface
   (i.e. excluding dummy ``grid_level=0`` setups) is automatically managed by this extension. This can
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

import argparse
import ast
import hashlib
import io
import logging as std_logging
import os
import posixpath
import re
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from sphinx.application import Sphinx

try:
    from sphinx.util import logging as sphinx_logging

    logger = sphinx_logging.getLogger(__name__)
except ImportError:  # pragma: no cover - standalone CLI / unit-test mode without Sphinx loaded
    logger = std_logging.getLogger(__name__)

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
    """Return True if ``tree`` calls ``Simulation(...)`` without a dummy ``grid_level=0`` / ``gridlevel=0`` argument."""
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        is_sim = (isinstance(func, ast.Name) and func.id == "Simulation") or (
            isinstance(func, ast.Attribute) and func.attr == "Simulation"
        )
        if not is_sim:
            continue
        has_dummy_grid = any(
            kw.arg in ("grid_level", "gridlevel") and _is_zero_literal(kw.value) for kw in node.keywords
        )
        if not has_dummy_grid:
            return True
    return False


def compute_text_md5(source: str | bytes) -> str:
    r"""
    Compute the text-mode MD5 checksum matching ``sphinx_gallery.gen_rst.get_md5sum(..., mode="t")``.

    Universal newline translation converts ``\r\n`` and ``\r`` to ``\n`` so hashes match across platforms
    without requiring ``sphinx_gallery`` to be imported in standalone/hook mode.
    """
    if isinstance(source, bytes):
        raw_text = source.decode("utf-8", errors="surrogateescape")
    else:
        raw_text = source
    normalized = io.StringIO(raw_text, newline=None).read()
    return hashlib.md5(normalized.encode("utf-8", errors="surrogateescape"), usedforsecurity=False).hexdigest()


def _file_text_md5(src_file: Path) -> str:
    """Return the Sphinx-Gallery-compatible text MD5 of ``src_file``."""
    return compute_text_md5(src_file.read_bytes())


def _classify_source(source: str, filename: str = "<example>") -> tuple[bool, bool]:
    """Return ``(should_prerender, expects_vtksz)`` for Python source text."""
    try:
        tree = ast.parse(source, filename=filename)
    except SyntaxError:
        return False, False

    has_show3d = _calls_show3d(tree)
    match = _PRERENDER_COMMENT_RE.search(source)
    if match is not None:
        enabled = match.group(1).lower() == "true"
        return enabled, enabled and has_show3d

    enabled = has_show3d or _calls_full_simulation(tree)
    return enabled, has_show3d


def _classify_example(py_file: Path) -> tuple[bool, bool]:
    """Return ``(should_prerender, expects_vtksz)`` for ``py_file``."""
    try:
        source = py_file.read_text(encoding="utf-8")
    except OSError:
        return False, False
    return _classify_source(source, filename=str(py_file))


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
    except OSError:
        return False
    else:
        return header == _LFS_POINTER_PREFIX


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
    return [((srcdir / ex).resolve(), (srcdir / gal).resolve()) for ex, gal in zip(examples_dirs, gallery_dirs, strict=True)]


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

            expected_md5 = _file_text_md5(src_file)
            if _cache_is_valid(cache_dir, fname, stem, expected_md5, expects_vtksz):
                if not _target_is_complete(target_dir, fname, stem, expected_md5):
                    _restore_one_example(src_file, cache_dir, target_dir)
                    restored_count += 1
                else:
                    target_rst = target_dir / f"{stem}.rst"
                    if target_rst.is_file():
                        normalized = normalize_rst_paths(target_rst.read_text(encoding="utf-8"))
                        target_rst.write_text(normalized, encoding="utf-8")
            elif is_prerender and (filter_re is None or filter_re.search(str(rel_path))):
                # Cache in _prerendered/ is missing or invalid: remove any stale .py.md5 in auto_examples/
                # so Sphinx-Gallery actually re-executes the script instead of copying stale auto_examples/ back.
                md5_target = target_dir / f"{fname}.md5"
                if md5_target.is_file():
                    md5_target.unlink()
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
            expected_md5 = _file_text_md5(src_file)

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
            # Sphinx-Gallery rewrites the thumbnail on every run but never deletes one with another extension (e.g. a
            # broken_example .png left behind by a failed run once the fixed example produces a .gif), and it prefers
            # .png when several exist. Cache only the newest thumbnail so a stale one cannot shadow it.
            thumbs = _matching_thumbs(target_dir / "images" / "thumb", stem)
            if thumbs:
                newest = max(thumbs, key=lambda p: p.stat().st_mtime)
                shutil.copy2(newest, cache_dir / "images" / "thumb" / newest.name)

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


def _git_staged_blobs(repo_root: Path, prefixes: tuple[str, ...]) -> dict[str, str]:
    """Return ``{posix_relpath: blob_sha}`` from the Git index for ``prefixes``."""
    proc = subprocess.run(
        ["git", "ls-files", "-s", "--", *prefixes],
        cwd=repo_root,
        check=True,
        capture_output=True,
        text=True,
    )
    entries: dict[str, str] = {}
    for line in proc.stdout.splitlines():
        if not line.strip():
            continue
        meta, relpath = line.split("\t", 1)
        parts = meta.split()
        if len(parts) >= 2:
            entries[relpath] = parts[1]
    return entries


def _git_read_blobs(repo_root: Path, shas: list[str]) -> dict[str, bytes]:
    """Read multiple Git blob SHAs in a single ``git cat-file --batch`` invocation."""
    if not shas:
        return {}
    unique_shas = list(dict.fromkeys(shas))
    payload = "".join(f"{sha}\n" for sha in unique_shas).encode("ascii")
    proc = subprocess.run(
        ["git", "cat-file", "--batch"],
        cwd=repo_root,
        input=payload,
        check=True,
        capture_output=True,
    )
    buf = proc.stdout
    pos = 0
    out: dict[str, bytes] = {}
    for _ in unique_shas:
        nl = buf.index(b"\n", pos)
        header = buf[pos:nl].decode("ascii").split()
        sha = header[0]
        if len(header) < 3 or header[1] == "missing":
            pos = nl + 1
            continue
        size = int(header[2])
        start = nl + 1
        out[sha] = buf[start : start + size]
        pos = start + size + 1  # trailing newline after blob payload
    return out


def _lfs_pointer_size(data: bytes) -> int | None:
    """If ``data`` is a Git LFS pointer, return its declared byte size; otherwise return ``None``."""
    if not data.startswith(_LFS_POINTER_PREFIX):
        return None
    for line in data.decode("utf-8", errors="replace").splitlines():
        if line.startswith("size "):
            try:
                return int(line.split()[1])
            except (IndexError, ValueError):
                return 0
    return 0


def _check_working_tree_cache(examples_root: Path, prerender_root: Path, *, require_lfs: bool = False) -> list[str]:
    """Validate ``prerender_root`` against ``examples_root`` in the working tree."""
    errors: list[str] = []
    if not examples_root.is_dir():
        return [f"Examples directory not found: {examples_root}"]

    active_stems: dict[Path, set[str]] = {}
    for src_file, expects_vtksz in _iter_prerender_candidates(examples_root):
        rel_path = src_file.relative_to(examples_root)
        rel_subdir = rel_path.parent
        fname = src_file.name
        stem = src_file.stem
        active_stems.setdefault(rel_subdir, set()).add(stem)

        cache_dir = prerender_root / rel_subdir
        md5_file = cache_dir / f"{fname}.md5"
        rst_file = cache_dir / f"{stem}.rst"
        expected_md5 = _file_text_md5(src_file)

        if not md5_file.is_file():
            errors.append(f"{rel_path.as_posix()}: missing pre-rendered checksum '{md5_file.relative_to(prerender_root.parent)}'")
            continue
        actual_md5 = md5_file.read_text(encoding="utf-8").strip()
        if actual_md5 != expected_md5:
            errors.append(
                f"{rel_path.as_posix()}: pre-rendered cache is stale (cached md5 {actual_md5[:8]} != source md5 {expected_md5[:8]})"
            )
        if not rst_file.is_file():
            errors.append(f"{rel_path.as_posix()}: missing pre-rendered RST '{rst_file.relative_to(prerender_root.parent)}'")
        else:
            rst_text = rst_file.read_text(encoding="utf-8")
            if normalize_rst_paths(rst_text) != rst_text:
                errors.append(f"{rel_path.as_posix()}: '{rst_file.name}' contains non-portable offlineviewer path(s)")

        images = _matching_images(cache_dir / "images", stem)
        thumbs = _matching_thumbs(cache_dir / "images" / "thumb", stem)
        if not images:
            errors.append(f"{rel_path.as_posix()}: no pre-rendered images found for '{stem}' in '{cache_dir / 'images'}'")
        elif expects_vtksz and not any(p.suffix == ".vtksz" for p in images):
            errors.append(f"{rel_path.as_posix()}: calls show3d() but no '.vtksz' scene is cached for '{stem}'")
        if not thumbs:
            errors.append(f"{rel_path.as_posix()}: missing thumbnail for '{stem}' in '{cache_dir / 'images' / 'thumb'}'")

        for asset in images + thumbs:
            if asset.stat().st_size == 0:
                errors.append(f"{rel_path.as_posix()}: '{asset.name}' is empty")
            elif _is_lfs_pointer(asset):
                ptr_size = _lfs_pointer_size(asset.read_bytes())
                if ptr_size is None or ptr_size <= 0:
                    errors.append(f"{rel_path.as_posix()}: '{asset.name}' is an invalid or empty Git LFS pointer")
                elif require_lfs:
                    errors.append(
                        f"{rel_path.as_posix()}: '{asset.name}' is an unfetched Git LFS pointer (run 'git lfs pull')"
                    )

    if prerender_root.is_dir():
        for md5_file in sorted(prerender_root.rglob("*.py.md5")):
            rel_subdir = md5_file.parent.relative_to(prerender_root)
            fname = md5_file.name[: -len(".md5")]
            stem = Path(fname).stem
            if stem not in active_stems.get(rel_subdir, set()):
                errors.append(
                    f"docs/_prerendered/{rel_subdir.as_posix()}/{md5_file.name}: orphaned pre-rendered cache (no matching active example)"
                )

    return errors


def _check_staged_cache(repo_root: Path, examples_rel: str = "examples", prerender_rel: str = "docs/_prerendered") -> list[str]:
    """Validate the staged Git index so commits cannot land out-of-sync ``examples/`` and ``docs/_prerendered/``."""
    errors: list[str] = []
    staged = _git_staged_blobs(repo_root, (examples_rel, prerender_rel))

    ex_prefix = f"{examples_rel.rstrip('/')}/"
    pre_prefix = f"{prerender_rel.rstrip('/')}/"

    py_entries = {p: sha for p, sha in staged.items() if p.startswith(ex_prefix) and p.endswith(".py")}
    md5_entries = {p: sha for p, sha in staged.items() if p.startswith(pre_prefix) and p.endswith(".py.md5")}
    rst_entries = {p: sha for p, sha in staged.items() if p.startswith(pre_prefix) and p.endswith(".rst")}

    text_blobs = _git_read_blobs(repo_root, [*py_entries.values(), *md5_entries.values(), *rst_entries.values()])

    pre_files_by_dir: dict[str, list[str]] = {}
    for p in staged:
        if p.startswith(pre_prefix):
            parent = posixpath.dirname(p)
            pre_files_by_dir.setdefault(parent, []).append(posixpath.basename(p))

    active_stems: dict[str, set[str]] = {}
    asset_shas_to_check: list[tuple[str, str]] = []

    for py_path in sorted(py_entries):
        raw_py = text_blobs.get(py_entries[py_path], b"")
        source = raw_py.decode("utf-8", errors="replace")
        enabled, expects_vtksz = _classify_source(source, filename=py_path)
        if not enabled:
            continue

        rel_from_examples = py_path[len(ex_prefix) :]
        rel_subdir = posixpath.dirname(rel_from_examples)
        fname = posixpath.basename(rel_from_examples)
        stem = fname[: -len(".py")]
        active_stems.setdefault(rel_subdir, set()).add(stem)

        cache_dir = f"{pre_prefix.rstrip('/')}/{rel_subdir}" if rel_subdir else pre_prefix.rstrip("/")
        md5_path = f"{cache_dir}/{fname}.md5"
        rst_path = f"{cache_dir}/{stem}.rst"
        expected_md5 = compute_text_md5(raw_py)

        if md5_path not in md5_entries:
            errors.append(f"{rel_from_examples}: missing staged checksum '{md5_path}' (did you run 'git add {prerender_rel}'?)")
            continue

        actual_md5 = text_blobs.get(md5_entries[md5_path], b"").decode("utf-8", errors="replace").strip()
        if actual_md5 != expected_md5:
            errors.append(
                f"{rel_from_examples}: staged pre-rendered cache '{md5_path}' is stale "
                f"(staged md5 {actual_md5[:8]} != staged source md5 {expected_md5[:8]})"
            )

        if rst_path not in rst_entries:
            errors.append(f"{rel_from_examples}: missing staged RST '{rst_path}'")
        else:
            rst_text = text_blobs.get(rst_entries[rst_path], b"").decode("utf-8", errors="replace")
            if normalize_rst_paths(rst_text) != rst_text:
                errors.append(f"{rel_from_examples}: staged '{rst_path}' contains non-portable offlineviewer path(s)")

        img_dir = f"{cache_dir}/images"
        thumb_dir = f"{cache_dir}/images/thumb"
        img_re = re.compile(rf"^sphx_glr_{re.escape(stem)}_\d+\..+$")
        thumb_re = re.compile(rf"^sphx_glr_{re.escape(stem)}_thumb\..+$")
        imgs = sorted(n for n in pre_files_by_dir.get(img_dir, []) if img_re.match(n))
        thumbs = sorted(n for n in pre_files_by_dir.get(thumb_dir, []) if thumb_re.match(n))

        if not imgs:
            errors.append(f"{rel_from_examples}: no staged images found for '{stem}' under '{img_dir}/'")
        elif expects_vtksz and not any(n.endswith(".vtksz") for n in imgs):
            errors.append(f"{rel_from_examples}: calls show3d() but no staged '.vtksz' scene found under '{img_dir}/'")
        if not thumbs:
            errors.append(f"{rel_from_examples}: missing staged thumbnail for '{stem}' under '{thumb_dir}/'")

        for n in imgs:
            asset_path = f"{img_dir}/{n}"
            asset_shas_to_check.append((asset_path, staged[asset_path]))
        for n in thumbs:
            asset_path = f"{thumb_dir}/{n}"
            asset_shas_to_check.append((asset_path, staged[asset_path]))

    asset_blobs = _git_read_blobs(repo_root, [sha for _, sha in asset_shas_to_check])
    for asset_path, sha in asset_shas_to_check:
        blob = asset_blobs.get(sha, b"")
        ptr_size = _lfs_pointer_size(blob)
        if len(blob) == 0 or (ptr_size is not None and ptr_size <= 0):
            errors.append(f"{asset_path}: staged asset is empty")

    for md5_path in sorted(md5_entries):
        rel_from_pre = md5_path[len(pre_prefix) :]
        rel_subdir = posixpath.dirname(rel_from_pre)
        fname = posixpath.basename(rel_from_pre)[: -len(".md5")]
        stem = Path(fname).stem
        if stem not in active_stems.get(rel_subdir, set()):
            errors.append(f"{md5_path}: orphaned staged pre-rendered cache (no matching staged active example)")

    # Also warn/fail if examples or _prerendered are staged in this commit while _prerendered still has unstaged/untracked changes
    staged_diff = subprocess.run(
        ["git", "diff", "--cached", "--name-only", "--", examples_rel, prerender_rel],
        cwd=repo_root,
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    if staged_diff:
        dirty_pre = subprocess.run(
            ["git", "status", "--porcelain", "--", prerender_rel],
            cwd=repo_root,
            check=True,
            capture_output=True,
            text=True,
        ).stdout.splitlines()
        unstaged = [line[3:] for line in dirty_pre if len(line) > 3 and (line[1] != " " or line[:2] == "??")]
        if unstaged:
            sample = ", ".join(unstaged[:5])
            more = f" (+{len(unstaged) - 5} more)" if len(unstaged) > 5 else ""
            errors.append(
                f"{prerender_rel} has unstaged or untracked files while committing gallery changes: {sample}{more} "
                f"(run 'git add {prerender_rel}')"
            )

    return errors


def check_prerender_cache(
    repo_root: Path | None = None,
    *,
    staged: bool = False,
    require_lfs: bool = False,
    examples_rel: str = "examples",
    prerender_rel: str = "docs/_prerendered",
) -> list[str]:
    """
    Check whether ``docs/_prerendered/`` is complete and up-to-date with ``examples/``.

    Parameters
    ----------
    repo_root : Path, optional
        Repository root directory. Defaults to two levels above ``docs/_exts/gallery_prerender.py``.
    staged : bool, default False
        If True, inspect the staged Git index rather than the working tree (intended for ``pre-commit`` hooks).
    require_lfs : bool, default False
        If True (working-tree mode), require Git LFS assets to be hydrated binary files rather than valid LFS pointer files.
        Left False by default so CI runners with ``lfs: false`` can validate checksums, RSTs, filenames, and non-zero LFS
        pointers without consuming Git LFS bandwidth.
    examples_rel : str, default "examples"
        Path to the examples directory relative to ``repo_root``.
    prerender_rel : str, default "docs/_prerendered"
        Path to the pre-rendered cache directory relative to ``repo_root``.

    Returns
    -------
    list[str]
        Human-readable validation errors (empty when everything is up-to-date).
    """
    root = (Path(__file__).resolve().parents[2] if repo_root is None else Path(repo_root)).resolve()
    if staged:
        return _check_staged_cache(root, examples_rel=examples_rel, prerender_rel=prerender_rel)
    return _check_working_tree_cache(root / examples_rel, root / prerender_rel, require_lfs=require_lfs)


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for checking pre-rendered gallery synchronization."""
    parser = argparse.ArgumentParser(description="Verify that docs/_prerendered matches examples/.")
    parser.add_argument("--check", action="store_true", help="Run the pre-rendered cache check (default action).")
    parser.add_argument("--staged", action="store_true", help="Validate staged Git index blobs (for git pre-commit hooks).")
    parser.add_argument(
        "--require-lfs",
        action="store_true",
        help="Require Git LFS assets in docs/_prerendered to be hydrated on disk rather than pointer files.",
    )
    parser.add_argument("--repo-root", type=Path, default=None, help="Override repository root directory.")
    args = parser.parse_args(argv)

    errors = check_prerender_cache(repo_root=args.repo_root, staged=args.staged, require_lfs=args.require_lfs)
    if errors:
        mode = "staged Git index" if args.staged else "working tree"
        print(f"[gallery_prerender] Documentation pre-render check failed ({mode}):", file=sys.stderr)
        for err in errors:
            print(f"  - {err}", file=sys.stderr)
        print(
            "\nTo update out-of-date gallery caches and stage them:\n"
            "  make -C docs prerender            # or EXAMPLE=<number>, e.g. EXAMPLE=1.1\n"
            "  git add docs/_prerendered\n",
            file=sys.stderr,
        )
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
