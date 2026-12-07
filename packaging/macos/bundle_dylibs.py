#!/usr/bin/env python3
"""
Recursively bundle non-system Mach-O `.dylib` dependencies into `Cratermaker.app/Contents/Frameworks`.

Rewrites install IDs and load commands to `@rpath/<lib>` and ensures the main executable's `LC_RPATH`
points strictly to `@executable_path/../Frameworks` (removing build-host Homebrew/Conda absolute rpaths).
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
from collections import deque
from pathlib import Path

SYSTEM_PREFIXES = ("/System/", "/usr/lib/")


def is_system_lib(dep: str) -> bool:
    """Return True if ``dep`` is an Apple OS-provided framework or `/usr/lib` dylib."""
    return dep.startswith(SYSTEM_PREFIXES)


def otool_linked_libs(binary: Path) -> list[str]:
    """Return linked Mach-O paths from ``otool -L`` (excluding ``binary``'s own install ID header line)."""
    out = subprocess.check_output(["otool", "-L", str(binary)], text=True)
    lines = out.splitlines()
    deps: list[str] = []
    for line in lines[1:]:
        stripped = line.strip()
        if not stripped:
            continue
        path_part = stripped.split(" (", 1)[0].strip()
        if path_part:
            deps.append(path_part)
    return deps


def otool_rpaths(binary: Path) -> list[str]:
    """Extract `LC_RPATH` entries from ``otool -l``."""
    out = subprocess.check_output(["otool", "-l", str(binary)], text=True)
    rpaths: list[str] = []
    lines = out.splitlines()
    for idx, line in enumerate(lines):
        if line.strip() == "cmd LC_RPATH":
            for sub in lines[idx + 1 : idx + 6]:
                s = sub.strip()
                if s.startswith("path "):
                    rpath = s[len("path ") :].split(" (offset ", 1)[0].strip()
                    rpaths.append(rpath)
                    break
    return rpaths


def resolve_dep_path(
    dep: str,
    *,
    loader_dir: Path,
    exe_dir: Path,
    rpaths: list[str],
    search_dirs: list[Path],
) -> Path:
    """Resolve `@rpath`, `@loader_path`, `@executable_path`, or filesystem path to an existing `.dylib`."""
    candidates: list[Path] = []
    if dep.startswith("@loader_path/"):
        rel = dep[len("@loader_path/") :]
        candidates.append(loader_dir / rel)
    elif dep.startswith("@executable_path/"):
        rel = dep[len("@executable_path/") :]
        candidates.append(exe_dir / rel)
    elif dep.startswith("@rpath/"):
        rel = dep[len("@rpath/") :]
        for rp in rpaths:
            if rp.startswith("@loader_path/"):
                rp_dir = loader_dir / rp[len("@loader_path/") :]
            elif rp.startswith("@loader_path"):
                rp_dir = loader_dir
            elif rp.startswith("@executable_path/"):
                rp_dir = exe_dir / rp[len("@executable_path/") :]
            else:
                rp_dir = Path(rp)
            candidates.append(rp_dir / rel)
        for sd in search_dirs:
            candidates.append(sd / rel)
    else:
        candidates.append(Path(dep))
        base = Path(dep).name
        for sd in search_dirs:
            candidates.append(sd / base)

    for cand in candidates:
        if cand.is_file():
            return cand.resolve()

    raise FileNotFoundError(f"Could not resolve Mach-O dependency '{dep}' (checked {[str(c) for c in candidates]})")


def bundle_app_dylibs(app_dir: Path, extra_search_dirs: list[Path]) -> list[Path]:
    """Copy transitive `.dylib`s into `Contents/Frameworks` and rewrite load commands."""
    exe_path = app_dir / "Contents" / "MacOS" / "cratermaker-gui"
    frameworks_dir = app_dir / "Contents" / "Frameworks"
    frameworks_dir.mkdir(parents=True, exist_ok=True)

    exe_dir = exe_path.parent
    bundled_by_name: dict[str, Path] = {}
    source_by_name: dict[str, Path] = {}

    # Queue entries: (target_macho_in_bundle, original_macho_on_host)
    queue: deque[tuple[Path, Path]] = deque([(exe_path, exe_path)])
    processed_targets: set[Path] = set()

    while queue:
        target_bin, origin_bin = queue.popleft()
        if target_bin in processed_targets:
            continue
        processed_targets.add(target_bin)

        is_main_exe = target_bin == exe_path
        origin_rpaths = otool_rpaths(origin_bin)
        deps = otool_linked_libs(target_bin)

        # Skip self-install-name if `otool -L` repeats the dylib's own ID on line 2
        target_name = target_bin.name
        changes: list[str] = []

        for dep in deps:
            if is_system_lib(dep):
                continue
            dep_base = Path(dep).name
            if not is_main_exe and dep_base == target_name:
                continue

            if dep_base not in bundled_by_name:
                resolved_src = resolve_dep_path(
                    dep,
                    loader_dir=origin_bin.parent,
                    exe_dir=exe_dir,
                    rpaths=origin_rpaths,
                    search_dirs=extra_search_dirs,
                )
                dest_dylib = frameworks_dir / dep_base
                shutil.copy2(resolved_src, dest_dylib)
                dest_dylib.chmod(0o755)
                subprocess.run(
                    ["install_name_tool", "-id", f"@rpath/{dep_base}", str(dest_dylib)],
                    check=True,
                )
                bundled_by_name[dep_base] = dest_dylib
                source_by_name[dep_base] = resolved_src
                queue.append((dest_dylib, resolved_src))

            new_ref = f"@rpath/{dep_base}"
            if dep != new_ref:
                changes.extend(["-change", dep, new_ref])

        if changes:
            subprocess.run(["install_name_tool", *changes, str(target_bin)], check=True)

        # Clean up host-specific absolute RPATHs and set portable bundle RPATH
        current_rpaths = otool_rpaths(target_bin)
        desired_rpath = "@executable_path/../Frameworks" if is_main_exe else "@loader_path"
        for rp in current_rpaths:
            if rp != desired_rpath and not rp.startswith(("/System/", "/usr/lib/")):
                subprocess.run(
                    ["install_name_tool", "-delete_rpath", rp, str(target_bin)],
                    check=False,
                    stderr=subprocess.DEVNULL,
                )
        if desired_rpath not in otool_rpaths(target_bin):
            subprocess.run(
                ["install_name_tool", "-add_rpath", desired_rpath, str(target_bin)],
                check=True,
            )

    return sorted(bundled_by_name.values())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Bundle Mach-O dylibs into Cratermaker.app.")
    parser.add_argument("--app", type=Path, required=True, help="Path to Cratermaker.app bundle.")
    parser.add_argument(
        "--search-dir",
        type=Path,
        action="append",
        default=[],
        help="Additional library search directory (e.g. $CONDA_PREFIX/lib or /opt/homebrew/lib).",
    )
    args = parser.parse_args(argv)

    search_dirs = list(args.search_dir)
    for env_key in ("GDAL_LIB_DIR", "CONDA_PREFIX"):
        val = os.environ.get(env_key)
        if val:
            cand = Path(val) / "lib" if env_key == "CONDA_PREFIX" else Path(val)
            if cand.is_dir():
                search_dirs.append(cand)

    bundled = bundle_app_dylibs(args.app.resolve(), search_dirs)
    print(f"Bundled {len(bundled)} Mach-O dylibs into {args.app / 'Contents' / 'Frameworks'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
