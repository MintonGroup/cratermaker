#!/usr/bin/env python3
"""
Bundle transitive non-glibc/non-GPU ELF shared libraries into `/usr/lib/cratermaker/lib` and patch `DT_RUNPATH`.

Ensures `.deb` and `.rpm` packages built against a `conda-forge` `libgdal-core` prefix are self-contained across
Ubuntu 22.04+, Debian 12+, RHEL/Rocky/AlmaLinux 9+, and Fedora 40+ without conflicting with system GIS packages.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
from collections import deque
from pathlib import Path

HOST_OS_LIB_PREFIXES = (
    "linux-vdso.so",
    "ld-linux",
    "libc.so",
    "libm.so",
    "libdl.so",
    "libpthread.so",
    "librt.so",
    "libresolv.so",
    "libutil.so",
    "libnsl.so",
    "libcrypt.so",
    "libanl.so",
    "libBrokenLocale.so",
    "libvulkan.so",
    "libGL.so",
    "libGLX.so",
    "libGLdispatch.so",
    "libEGL.so",
    "libgbm.so",
    "libdrm.so",
    "libX11",
    "libXcursor",
    "libXext",
    "libXfixes",
    "libXi.so",
    "libXinerama",
    "libXrandr",
    "libXrender",
    "libXxf86vm",
    "libxcb",
    "libXau.so",
    "libXdmcp.so",
    "libwayland-",
    "libxkbcommon",
    "libdbus-1.so",
    "libsystemd.so",
    "libudev.so",
)

_LDD_ARROW_RE = re.compile(r"^\s*(\S+)\s+=>\s+(\S+)\s+\(0x[0-9a-fA-F]+\)")


def should_exclude(soname: str) -> bool:
    """Return True if ``soname`` belongs to glibc, the dynamic loader, or host GPU/display drivers."""
    return soname.startswith(HOST_OS_LIB_PREFIXES)


def parse_ldd(elf_path: Path, env: dict[str, str]) -> list[tuple[str, Path]]:
    """Run ``ldd`` on ``elf_path`` and return `(soname, resolved_path)` pairs."""
    out = subprocess.check_output(["ldd", str(elf_path)], text=True, env=env)
    results: list[tuple[str, Path]] = []
    for line in out.splitlines():
        m = _LDD_ARROW_RE.match(line)
        if not m:
            continue
        soname, target = m.group(1), m.group(2)
        if target == "not" or not Path(target).is_file():
            continue
        results.append((soname, Path(target)))
    return results


def bundle_elf_dependencies(exe_path: Path, lib_out_dir: Path, extra_lib_dirs: list[Path]) -> list[Path]:
    """Copy transitive non-host `.so` libraries into ``lib_out_dir`` and set `$ORIGIN` `DT_RUNPATH`."""
    lib_out_dir.mkdir(parents=True, exist_ok=True)

    env = dict(os.environ)
    ld_parts = [str(d) for d in extra_lib_dirs if d.is_dir()]
    if env.get("LD_LIBRARY_PATH"):
        ld_parts.append(env["LD_LIBRARY_PATH"])
    if ld_parts:
        env["LD_LIBRARY_PATH"] = ":".join(ld_parts)

    bundled: dict[str, Path] = {}
    queue: deque[Path] = deque([exe_path])
    visited: set[Path] = set()

    while queue:
        cur = queue.popleft()
        if cur in visited:
            continue
        visited.add(cur)

        for soname, resolved in parse_ldd(cur, env):
            if should_exclude(soname):
                continue
            if soname not in bundled:
                dest = lib_out_dir / soname
                shutil.copy2(resolved.resolve(), dest)
                dest.chmod(0o755)
                subprocess.run(["patchelf", "--set-rpath", "$ORIGIN", str(dest)], check=True)
                bundled[soname] = dest
                queue.append(dest)

    subprocess.run(["patchelf", "--set-rpath", "$ORIGIN/lib", str(exe_path)], check=True)
    return sorted(bundled.values())


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Bundle ELF shared libraries for Cratermaker Linux packages.")
    parser.add_argument("--exe", type=Path, required=True, help="Staged cratermaker-gui ELF executable.")
    parser.add_argument("--lib-dir", type=Path, required=True, help="Output directory for bundled .so files.")
    parser.add_argument(
        "--search-dir",
        type=Path,
        action="append",
        default=[],
        help="Additional library search directory (e.g. $CONDA_PREFIX/lib).",
    )
    args = parser.parse_args(argv)

    search_dirs = list(args.search_dir)
    for key in ("GDAL_LIB_DIR", "CONDA_PREFIX"):
        val = os.environ.get(key)
        if val:
            cand = Path(val) / "lib" if key == "CONDA_PREFIX" else Path(val)
            if cand.is_dir():
                search_dirs.append(cand)

    copied = bundle_elf_dependencies(args.exe.resolve(), args.lib_dir.resolve(), search_dirs)
    print(f"Bundled {len(copied)} ELF shared libraries into {args.lib_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
