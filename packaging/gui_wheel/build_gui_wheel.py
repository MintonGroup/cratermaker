#!/usr/bin/env python3
"""Build the ``cratermaker-gui`` wheel: the GUI executable with GDAL statically linked, plus the data it needs.

Run from anywhere, on the platform to build for (Linux x86_64/aarch64 inside a manylinux_2_28 container, macOS arm64,
or Windows x86_64). CI runs exactly this script, so a local run reproduces the CI build::

    python buildscripts/set_version.py           # writes cratermaker/_version.py (the wheel's version)
    python -m pip install -r packaging/gui_wheel/requirements.txt
    python packaging/gui_wheel/build_gui_wheel.py

Steps:

1. Fetch vcpkg at the commit pinned in ``packaging/vcpkg/vcpkg.json`` (``builtin-baseline``) and build GDAL and its
   dependencies as static libraries with the overlay triplets in ``packaging/vcpkg/triplets``.
2. Build ``cratermaker-gui`` with GDAL linked statically, found only through vcpkg's pkg-config files.
3. Stage the Python package (``packaging/gui_wheel``) with the executable, GDAL's data files, the hfield model, a CA
   certificate bundle (Linux and macOS) and licence files, then build the wheel.
4. Check the wheel with the platform's standard tool: auditwheel (manylinux policy), delocate (no non-system
   libraries, macOS version), or a PE import check (Windows: system DLLs only, no Visual C++ runtime).
5. Install the wheel into a fresh virtual environment and run ``cratermaker-gui --self-test``.

All build output goes under ``target/`` (vcpkg checkout, installed libraries, Cargo build, staging area).
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import sysconfig
import venv
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PACKAGE_SRC = ROOT / "packaging" / "gui_wheel"
VCPKG_MANIFEST_DIR = ROOT / "packaging" / "vcpkg"
TARGET = ROOT / "target"
HFIELD_MODEL = ROOT / "cratermaker" / "components" / "morphology" / "hfield_model.nc"

# Keep in step with VCPKG_OSX_DEPLOYMENT_TARGET in packaging/vcpkg/triplets/arm64-osx-cratermaker.cmake.
MACOSX_DEPLOYMENT_TARGET = "14.0"

# vcpkg installs GDAL's CMake package files into the same folder as its data files; these are not data.
GDAL_SHARE_NOT_DATA = ("*.cmake", "usage", "copyright", "vcpkg.spdx.json", "vcpkg_abi_info.txt")


@dataclass(frozen=True)
class Platform:
    triplet: str  # overlay triplet in packaging/vcpkg/triplets
    wheel_tag: str  # platform tag hatchling writes
    manylinux_tag: str | None = None  # Linux: tag auditwheel checks against and applies

    @property
    def is_windows(self) -> bool:
        return self.triplet.endswith("-windows-cratermaker")

    @property
    def is_macos(self) -> bool:
        return self.triplet.endswith("-osx-cratermaker")


PLATFORMS = {
    ("Linux", "x86_64"): Platform("x64-linux-cratermaker", "linux_x86_64", "manylinux_2_28_x86_64"),
    ("Linux", "aarch64"): Platform("arm64-linux-cratermaker", "linux_aarch64", "manylinux_2_28_aarch64"),
    ("Darwin", "arm64"): Platform("arm64-osx-cratermaker", f"macosx_{MACOSX_DEPLOYMENT_TARGET.replace('.', '_')}_arm64"),
    ("Windows", "AMD64"): Platform("x64-windows-cratermaker", "win_amd64"),
}


def log(message: str) -> None:
    print(f"\n==> {message}", flush=True)


def run(cmd: list[str | Path], **kwargs) -> subprocess.CompletedProcess:
    print("$ " + " ".join(str(c) for c in cmd), flush=True)
    return subprocess.run([str(c) for c in cmd], check=True, **kwargs)  # noqa: S603


def tool(name: str) -> str:
    """Path of a command-line tool installed alongside this Python (works without an activated environment)."""
    suffix = ".exe" if os.name == "nt" else ""
    candidate = Path(sysconfig.get_path("scripts")) / f"{name}{suffix}"
    if candidate.is_file():
        return str(candidate)
    found = shutil.which(name)
    if found is None:
        raise SystemExit(f"{name} not found. Install the build requirements: packaging/gui_wheel/requirements.txt")
    return found


def current_platform() -> Platform:
    key = (platform.system(), platform.machine())
    if key not in PLATFORMS:
        raise SystemExit(f"Unsupported build platform {key}. Supported: {sorted(PLATFORMS)}")
    return PLATFORMS[key]


def package_version() -> str:
    version_file = ROOT / "cratermaker" / "_version.py"
    if not version_file.is_file():
        raise SystemExit(f"{version_file} is missing. Run `python buildscripts/set_version.py` first.")
    match = re.search(r'version\s*=\s*"([^"]+)"', version_file.read_text(encoding="utf-8"))
    if not match:
        raise SystemExit(f"Could not read the version from {version_file}")
    return match.group(1)


# ---------------------------------------------------------------------------------------------------------------------
# 1. vcpkg: GDAL and dependencies
# ---------------------------------------------------------------------------------------------------------------------


def pinned_vcpkg_commit() -> str:
    manifest = json.loads((VCPKG_MANIFEST_DIR / "vcpkg.json").read_text(encoding="utf-8"))
    return manifest["builtin-baseline"]


def ensure_vcpkg(vcpkg_root: Path, commit: str) -> Path:
    """Check out vcpkg at ``commit`` in ``vcpkg_root`` (shallow) and bootstrap its tool. Returns the vcpkg executable."""
    exe = vcpkg_root / ("vcpkg.exe" if os.name == "nt" else "vcpkg")
    marker = vcpkg_root / ".cratermaker-bootstrapped"
    if not (vcpkg_root / ".git").is_dir():
        log(f"Fetching vcpkg {commit[:12]} into {vcpkg_root}")
        vcpkg_root.mkdir(parents=True, exist_ok=True)
        run(["git", "init", "-q", vcpkg_root])
        run(["git", "-C", vcpkg_root, "remote", "add", "origin", "https://github.com/microsoft/vcpkg.git"])
    head = subprocess.run(  # noqa: S603
        ["git", "-C", str(vcpkg_root), "rev-parse", "--verify", "-q", "HEAD"], capture_output=True, text=True
    ).stdout.strip()
    if head != commit:
        log(f"Checking out vcpkg {commit[:12]}")
        run(["git", "-C", vcpkg_root, "fetch", "-q", "--depth", "1", "origin", commit])
        run(["git", "-C", vcpkg_root, "checkout", "-q", "--force", "FETCH_HEAD"])
    if not exe.is_file() or not marker.is_file() or marker.read_text().strip() != commit:
        log("Bootstrapping the vcpkg tool")
        if os.name == "nt":
            run([vcpkg_root / "bootstrap-vcpkg.bat", "-disableMetrics"])
        else:
            run([vcpkg_root / "bootstrap-vcpkg.sh", "-disableMetrics"])
        marker.write_text(commit)
    return exe


def vcpkg_install(vcpkg_exe: Path, plat: Platform, install_root: Path) -> Path:
    """Build and install the manifest's libraries. Returns the installed tree for ``plat.triplet``."""
    log(f"Building GDAL and its dependencies ({plat.triplet})")
    # The host triplet is the target triplet: build tools (pkgconf, sqlite3 for PROJ) are built once, statically.
    run(
        [
            vcpkg_exe,
            "install",
            f"--x-manifest-root={VCPKG_MANIFEST_DIR}",
            f"--overlay-triplets={VCPKG_MANIFEST_DIR / 'triplets'}",
            f"--triplet={plat.triplet}",
            f"--host-triplet={plat.triplet}",
            f"--x-install-root={install_root}",
            "--clean-after-build",
            "--disable-metrics",
        ]
    )
    installed = install_root / plat.triplet
    fix_gdal_pkgconfig(installed / "lib" / "pkgconfig" / "gdal.pc")
    return installed


def fix_gdal_pkgconfig(pc_file: Path) -> None:
    """Rewrite the link flags GDAL's CMake build writes into gdal.pc into the form pkg-config consumers expect.

    GDAL generates them from CMake's own link-flag syntax, which pkg-config consumers (here gdal-sys, through the
    ``pkg-config`` crate) do not understand on two platforms:

    * macOS: frameworks are written as ``"-l-framework SystemConfiguration"``, a library literally named
      ``-framework``. They become ``-framework SystemConfiguration``.
    * Windows (MSVC): the search path is written as ``-LIBPATH:<dir>`` and libraries found by name, GDAL itself and
      system libraries such as ws2_32, as bare names (``gdal``), because CMake's MSVC link-library flag is empty. The
      ``pkg-config`` crate ignores both, so gdal.lib would never be linked. They become ``-L<dir>`` and ``-lgdal``.

    Every other entry, such as ``-lproj`` or the full path of a dependency's .lib file, is kept as it is. Rewriting an
    already rewritten file changes nothing.
    """
    text = pc_file.read_text(encoding="utf-8")
    lines = [
        _normalize_pkgconfig_libs(line) if line.startswith(("CONFIG_INST_LIBS=", "Libs:", "Libs.private:")) else line
        for line in text.splitlines(keepends=True)
    ]
    fixed = "".join(lines)
    if fixed != text:
        pc_file.write_text(fixed, encoding="utf-8")
        print(f"Rewrote the link flags in {pc_file}")


def _normalize_pkgconfig_libs(line: str) -> str:
    body = line.rstrip("\r\n")
    ending = line[len(body) :]
    key, sep, value = body.partition("=") if body.startswith("CONFIG_INST_LIBS=") else body.partition(":")
    tokens: list[str] = []
    for raw in re.findall(r'"[^"]*"|\S+', value):
        token = raw.strip('"')
        if token.startswith("-l-framework "):
            token = "-framework " + token.removeprefix("-l-framework ").strip()
        elif token.upper().startswith(("-LIBPATH:", "/LIBPATH:")):
            token = "-L" + token[len("-LIBPATH:") :]
        elif tokens and tokens[-1] == "-framework":
            pass  # the framework's name
        elif not token.startswith("-") and not any(c in token for c in "/\\$"):
            # A library given by name only: the MSVC form of -l<name>.
            token = "-l" + token.removesuffix(".lib")
        tokens.append(f'"{token}"' if " " in token and not token.startswith("-framework ") else token)
    return f"{key}{sep}{' ' if tokens and sep == ':' else ''}{' '.join(tokens)}{ending}"


def pkgconf_executable(installed: Path) -> Path:
    name = "pkgconf.exe" if os.name == "nt" else "pkgconf"
    exe = installed / "tools" / "pkgconf" / name
    if not exe.is_file():
        raise SystemExit(f"vcpkg's pkgconf was not found at {exe}")
    return exe


# ---------------------------------------------------------------------------------------------------------------------
# 2. Cargo: cratermaker-gui with static GDAL
# ---------------------------------------------------------------------------------------------------------------------


def cargo_build(plat: Platform, installed: Path, target_dir: Path) -> Path:
    log("Building cratermaker-gui with GDAL linked statically")
    env = os.environ.copy()
    # Find GDAL only through vcpkg's pkg-config files. Clearing the search path and setting PKG_CONFIG_LIBDIR stops
    # pkg-config from also seeing a system, Homebrew or conda GDAL.
    for var in ("GDAL_HOME", "GDAL_LIB_DIR", "GDAL_INCLUDE_DIR", "GDAL_VERSION", "GDAL_DYNAMIC", "PKG_CONFIG_SYSROOT_DIR"):
        env.pop(var, None)
    env.update(
        {
            "GDAL_STATIC": "1",
            "PKG_CONFIG": str(pkgconf_executable(installed)),
            "PKG_CONFIG_PATH": "",
            "PKG_CONFIG_LIBDIR": str(installed / "lib" / "pkgconfig"),
            # Compiled into the executable: tells the in-app update notice to suggest pip (see updater.rs).
            "CRATERMAKER_PACKAGE_FORMAT": "wheel",
        }
    )
    if plat.is_macos:
        env["MACOSX_DEPLOYMENT_TARGET"] = MACOSX_DEPLOYMENT_TARGET
    if plat.is_windows:
        # Static C runtime, matching the vcpkg triplet (see x64-windows-cratermaker.cmake).
        env["RUSTFLAGS"] = (env.get("RUSTFLAGS", "") + " -C target-feature=+crt-static").strip()
    # gdal-sys reads its link flags from gdal.pc in its build script, and Cargo does not rerun that script when the
    # file's contents change. Rebuilding it every time guarantees the flags match the libraries just installed.
    run(["cargo", "clean", "--release", "-p", "gdal-sys", "--target-dir", target_dir], cwd=ROOT, env=env)
    # The flags gdal-sys will read, in the log for when linking fails.
    run([env["PKG_CONFIG"], "--static", "--libs", "gdal"], env=env)
    run(
        ["cargo", "build", "--release", "--locked", "-p", "cratermaker-gui", "--target-dir", target_dir],
        cwd=ROOT,
        env=env,
    )
    exe = target_dir / "release" / ("cratermaker-gui.exe" if plat.is_windows else "cratermaker-gui")
    if not exe.is_file():
        raise SystemExit(f"Cargo finished but {exe} does not exist")
    return exe


# ---------------------------------------------------------------------------------------------------------------------
# 3. Stage and build the wheel
# ---------------------------------------------------------------------------------------------------------------------


def check_hfield_model() -> None:
    """Fail early if the model is a Git LFS pointer instead of the real NetCDF-4/HDF5 file."""
    with HFIELD_MODEL.open("rb") as f:
        magic = f.read(8)
    if magic != b"\x89HDF\r\n\x1a\n":
        raise SystemExit(f"{HFIELD_MODEL} is not an HDF5 file (a Git LFS pointer?). Run `git lfs pull` first.")


def stage_package(plat: Platform, exe: Path, installed: Path, stage: Path, version: str) -> None:
    log(f"Staging the wheel contents in {stage}")
    if stage.exists():
        shutil.rmtree(stage)
    shutil.copytree(PACKAGE_SRC, stage, ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "build_gui_wheel.py"))
    pkg = stage / "src" / "cratermaker_gui"
    (pkg / "_version.py").write_text(f'__version__ = "{version}"\n', encoding="utf-8")

    bin_dir = pkg / "bin"
    bin_dir.mkdir()
    shutil.copy2(exe, bin_dir / exe.name)
    (bin_dir / exe.name).chmod(0o755)

    share = pkg / "share"
    shutil.copytree(installed / "share" / "gdal", share / "gdal", ignore=shutil.ignore_patterns(*GDAL_SHARE_NOT_DATA))
    (share / "cratermaker").mkdir(parents=True)
    shutil.copy2(HFIELD_MODEL, share / "cratermaker" / HFIELD_MODEL.name)

    licenses = stage / "licenses"
    licenses.mkdir()
    shutil.copy2(ROOT / "LICENSE", stage / "LICENSE")
    shutil.copy2(ROOT / "THIRD_PARTY_NOTICES.md", stage / "THIRD_PARTY_NOTICES.md")
    # One copyright file per native library linked into the executable, as installed by vcpkg.
    for copyright_file in sorted((installed / "share").glob("*/copyright")):
        port = copyright_file.parent.name
        (licenses / port).mkdir()
        shutil.copy2(copyright_file, licenses / port / "copyright")

    if not plat.is_windows:
        # curl uses OpenSSL here, which has no access to the system certificate store, and the CA bundle path
        # compiled into it is the build machine's (AlmaLinux in the manylinux container; Debian and Ubuntu keep
        # theirs elsewhere). Ship Mozilla's bundle from certifi instead. On Windows curl uses the system store.
        import certifi

        (share / "certs").mkdir()
        shutil.copy2(certifi.where(), share / "certs" / "cacert.pem")
        certifi_license = next(
            (Path(str(f.locate())) for f in _distribution_files("certifi") if f.name.upper().startswith("LICENSE")),
            None,
        )
        if certifi_license is not None:
            (licenses / "certifi").mkdir()
            shutil.copy2(certifi_license, licenses / "certifi" / "LICENSE")


def _distribution_files(name: str) -> list:
    from importlib.metadata import distribution

    return list(distribution(name).files or [])


def build_wheel(plat: Platform, stage: Path, out_dir: Path) -> Path:
    log("Building the wheel")
    raw_dir = stage.parent / "raw-wheel"
    if raw_dir.exists():
        shutil.rmtree(raw_dir)
    env = os.environ.copy()
    env["CRATERMAKER_GUI_WHEEL_PLATFORM"] = plat.wheel_tag
    run([sys.executable, "-m", "pip", "wheel", "--no-deps", "--wheel-dir", raw_dir, stage], env=env)
    wheels = list(raw_dir.glob("cratermaker_gui-*.whl"))
    if len(wheels) != 1:
        raise SystemExit(f"Expected one wheel in {raw_dir}, found {wheels}")
    check_wheel_contents(stage, wheels[0])
    return repair_and_check(plat, wheels[0], out_dir)


def check_wheel_contents(stage: Path, wheel: Path) -> None:
    """Fail if any staged package or licence file is missing from the wheel."""
    import zipfile

    with zipfile.ZipFile(wheel) as zf:
        names = set(zf.namelist())
    src = stage / "src"
    expected = {p.relative_to(src).as_posix() for p in src.rglob("*") if p.is_file()}
    dist_info = next(n.split("/")[0] for n in names if n.split("/")[0].endswith(".dist-info"))
    licence_files = [p for p in (stage / "licenses").rglob("*") if p.is_file()]
    expected |= {f"{dist_info}/licenses/{p.relative_to(stage).as_posix()}" for p in licence_files}
    missing = sorted(expected - names)
    if missing:
        raise SystemExit(f"{len(missing)} staged file(s) are missing from {wheel.name}, e.g. {missing[:5]}")
    print(f"All {len(expected)} staged files are in the wheel.")


# ---------------------------------------------------------------------------------------------------------------------
# 4. Check the wheel
# ---------------------------------------------------------------------------------------------------------------------


def repair_and_check(plat: Platform, wheel: Path, out_dir: Path) -> Path:
    out_dir.mkdir(parents=True, exist_ok=True)
    for old in out_dir.glob("cratermaker_gui-*.whl"):
        old.unlink()
    if plat.manylinux_tag:
        log(f"Checking the wheel against the {plat.manylinux_tag} policy (auditwheel)")
        run([sys.executable, "-m", "auditwheel", "show", wheel])
        # Fails if the executable needs a library or symbol version outside the policy; otherwise retags the wheel.
        run([sys.executable, "-m", "auditwheel", "repair", "--plat", plat.manylinux_tag, "--only-plat", "-w", out_dir, wheel])
    elif plat.is_macos:
        log("Checking the wheel's dependencies and macOS version (delocate)")
        # Fails if any binary needs a newer macOS than the wheel's tag or the wrong architecture.
        run([tool("delocate-wheel"), "--require-archs", "arm64", "-w", out_dir, wheel])
        repaired = next(out_dir.glob("cratermaker_gui-*.whl"))
        listed = run([tool("delocate-listdeps"), repaired], capture_output=True, text=True).stdout.strip()
        if listed:
            raise SystemExit(f"The executable depends on non-system libraries:\n{listed}")
    else:
        log("Checking the executable's DLL imports")
        check_windows_imports(wheel)
        shutil.copy2(wheel, out_dir / wheel.name)
    wheels = list(out_dir.glob("cratermaker_gui-*.whl"))
    if len(wheels) != 1:
        raise SystemExit(f"Expected one wheel in {out_dir}, found {wheels}")
    print(f"Built {wheels[0]}")
    return wheels[0]


# The Visual C++ runtime is not part of Windows and not shipped by Python (python.exe brings vcruntime140.dll but not
# msvcp140.dll), so the executable must link it statically.
FORBIDDEN_WINDOWS_DLLS = re.compile(r"^(vcruntime|msvcp|concrt|vccorlib|ucrtbase|api-ms-win-crt-)", re.IGNORECASE)


def check_windows_imports(wheel: Path) -> None:
    import zipfile

    import pefile

    system32 = Path(os.environ.get("SYSTEMROOT", r"C:\Windows")) / "System32"
    with zipfile.ZipFile(wheel) as zf:
        data = zf.read("cratermaker_gui/bin/cratermaker-gui.exe")
    pe = pefile.PE(data=data, fast_load=True)
    pe.parse_data_directories(directories=[pefile.DIRECTORY_ENTRY["IMAGE_DIRECTORY_ENTRY_IMPORT"]])
    dlls = sorted({entry.dll.decode() for entry in getattr(pe, "DIRECTORY_ENTRY_IMPORT", [])})
    print("Imports: " + ", ".join(dlls))
    bad = [d for d in dlls if FORBIDDEN_WINDOWS_DLLS.match(d)]
    missing = [d for d in dlls if not d.lower().startswith("api-ms-win-") and not (system32 / d).is_file()]
    if bad or missing:
        raise SystemExit(f"Unexpected DLL imports. C runtime: {bad}; not in {system32}: {missing}")


# ---------------------------------------------------------------------------------------------------------------------
# 5. Test the installed wheel
# ---------------------------------------------------------------------------------------------------------------------


def test_installed_wheel(wheel: Path, env_dir: Path, url: str | None) -> None:
    log(f"Installing the wheel into a fresh environment ({env_dir}) and running the self-test")
    if env_dir.exists():
        shutil.rmtree(env_dir)
    venv.EnvBuilder(with_pip=True, clear=True).create(env_dir)
    scripts = env_dir / ("Scripts" if os.name == "nt" else "bin")
    python = scripts / ("python.exe" if os.name == "nt" else "python")
    run([python, "-m", "pip", "install", "--no-deps", "--no-index", wheel])
    # Hostile environment: data variables pointing at nothing must not matter, because the executable uses only
    # the copies bundled with it.
    env = os.environ.copy()
    env.update({"GDAL_DATA": str(env_dir / "nonexistent"), "PROJ_DATA": str(env_dir / "nonexistent")})
    env.pop("PROJ_LIB", None)
    cmd = [scripts / ("cratermaker-gui.exe" if os.name == "nt" else "cratermaker-gui"), "--self-test"]
    if url:
        cmd += ["--url", url]
    run(cmd, env=env)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--vcpkg-root",
        type=Path,
        default=Path(os.environ.get("CRATERMAKER_VCPKG_ROOT", TARGET / "vcpkg")),
        help="vcpkg checkout to use or create (default: $CRATERMAKER_VCPKG_ROOT or target/vcpkg).",
    )
    parser.add_argument("--out-dir", type=Path, default=ROOT / "dist", help="Where to write the wheel (default: dist).")
    parser.add_argument("--skip-test", action="store_true", help="Do not install the wheel and run its self-test.")
    parser.add_argument("--test-url", default=None, help="Remote raster for the self-test's network read (optional).")
    args = parser.parse_args(argv)

    plat = current_platform()
    version = package_version()
    check_hfield_model()
    log(f"cratermaker-gui {version} for {plat.triplet}")

    vcpkg_exe = ensure_vcpkg(args.vcpkg_root.resolve(), pinned_vcpkg_commit())
    installed = vcpkg_install(vcpkg_exe, plat, TARGET / "vcpkg_installed")
    exe = cargo_build(plat, installed, TARGET / "gui-wheel")
    stage = TARGET / "gui-wheel" / "stage"
    stage_package(plat, exe, installed, stage, version)
    wheel = build_wheel(plat, stage, args.out_dir.resolve())
    if not args.skip_test:
        test_installed_wheel(wheel, TARGET / "gui-wheel" / "test-env", args.test_url)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
