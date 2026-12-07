# Packaging

This folder holds everything used to package Cratermaker beyond the main `cratermaker` wheel, which maturin builds
directly from the repository root.

| Folder | Produces |
|---|---|
| `gui_wheel/` | the `cratermaker-gui` wheel on PyPI (`pip install "cratermaker[gui]"`) |
| `vcpkg/` | the static GDAL build linked into the `cratermaker-gui` wheel's executable |
| `macos/`, `windows/`, `linux/` | the desktop installers (`.pkg`, `.msi`, `.deb`, `.rpm`) |
| `icons/` | application icons shared by the GUI and the installers |

## The `cratermaker-gui` wheel

### What it contains

```
cratermaker_gui/
    __init__.py                     executable(), main() (the `cratermaker-gui` command)
    bin/cratermaker-gui[.exe]       GUI executable with GDAL, PROJ and all their dependencies linked statically
    share/gdal/                     GDAL data files
    share/cratermaker/hfield_model.nc
    share/certs/cacert.pem          Mozilla CA bundle from certifi (Linux and macOS only)
```

The wheel is tagged `py3-none-<platform>`: it contains no Python extension, so one wheel per platform serves every
Python version. Its version always equals `cratermaker`'s, and `cratermaker`'s `gui` extra pins it exactly
(`buildscripts/set_version.py --cargo` writes the pin at build time), so the GUI and the Python package always read
and write the same simulation files.

### Design decisions

These follow [pyogrio](https://github.com/geopandas/pyogrio)'s wheel builds (GDAL from vcpkg, pinned to one vcpkg
commit, built in manylinux containers, checked with the standard wheel tools), with changes that suit a standalone
executable:

- **Everything is linked statically** into the executable, including GDAL itself. pyogrio needs a shared `libgdal`
  because several Python extension modules share it; one executable does not. Static linking leaves no library
  search paths, install names or bundled `.dylib`/`.so`/`.dll` files to get wrong.
- **Windows uses the static C runtime** (`/MT`). The executable runs outside `python.exe`, and Python does not provide
  the Visual C++ runtime (`msvcp140.dll`), so it must not depend on it.
- **PROJ's database is compiled into the executable** and PROJ is told to ignore outside copies
  (`USE_ONLY_EMBEDDED_RESOURCE_FILES`). A `PROJ_DATA` or `PROJ_LIB` variable left over from conda or another GDAL
  can never be picked up.
- **Bundled GDAL data always wins over `GDAL_DATA`** in the environment (`crates/cratermaker-gui/src/bundle.rs`),
  for the same reason. A user's own `SSL_CERT_FILE` or `CURL_CA_BUNDLE` is still respected, because organizations
  behind TLS-inspecting proxies depend on their own certificate bundle. These locations are passed to GDAL and
  PROJ through their APIs (`CPLSetConfigOption`, `OSRSetPROJSearchPaths`), not by setting environment variables at
  startup: on Windows, GDAL's `getenv` reads the C runtime's copy of the environment, taken when the process
  started, and never sees variables set later.
- **Only the GDAL features the GUI needs are built** (`vcpkg/vcpkg.json`): curl for remote reads (`/vsicurl/`, as
  rasterio does on the Python side), NetCDF-4/HDF5 for the hfield model, SQLite for GeoPackage, and the image codecs
  common in planetary data products (JPEG, JPEG 2000, PNG, WebP, LERC, ZSTD). PROJ's network grid downloads are off.
- **One build script for CI and local builds** (`gui_wheel/build_gui_wheel.py`), so a CI failure can be reproduced
  on a developer machine with the same command.
- **Every wheel is checked before it is uploaded:** all staged files must be in the wheel; auditwheel (Linux),
  delocate (macOS) or a DLL import check (Windows) must pass; and the wheel is installed into a fresh environment where
  `cratermaker-gui --self-test` must pass with `GDAL_DATA` and `PROJ_DATA` pointing at nonexistent folders. The
  workflow then repeats the self-test through `cratermaker gui` on clean runners, including the oldest OS versions
  GitHub offers (Ubuntu 22.04, macOS 15, Windows Server 2022). The macOS wheel targets macOS 14, which GitHub no
  longer provides runners for.

### Building it locally

macOS (Apple Silicon) or Windows (x64), from the repository root:

```console
python buildscripts/set_version.py
python -m pip install -r packaging/gui_wheel/requirements.txt
python packaging/gui_wheel/build_gui_wheel.py
```

Linux, in the same manylinux container CI uses (use the `_aarch64` image on ARM machines, including Apple Silicon
Macs running Docker):

```console
docker run --rm -it -v "$PWD":/io -w /io quay.io/pypa/manylinux_2_28_x86_64:2026.11.14-1 bash
packaging/gui_wheel/manylinux_setup.sh
export PATH="$HOME/.cargo/bin:$PATH"
/opt/python/cp313-cp313/bin/python packaging/gui_wheel/build_gui_wheel.py
```

The wheel is written to `dist/`. Build products go under `target/`: the vcpkg checkout (`target/vcpkg`, or
`$CRATERMAKER_VCPKG_ROOT`), the installed libraries (`target/vcpkg_installed`) and the Cargo build and staging area
(`target/gui-wheel`). The first build compiles GDAL and its dependencies, which takes several minutes; vcpkg caches
the results (by default in `~/.cache/vcpkg/archives`), so later builds take seconds for that step.

Add `--test-url <URL>` to also test a remote read in the self-test, or `--skip-test` to skip the self-test.

### Upgrading GDAL (or any other bundled library)

All library versions are fixed by one vcpkg commit, the `builtin-baseline` in `vcpkg/vcpkg.json`.

1. Pick a newer commit of https://github.com/microsoft/vcpkg and set it as `builtin-baseline`.
2. Check that the GDAL version at that commit has prebuilt bindings in the `gdal-sys` revision named in the workspace
   `Cargo.toml` (`gdal-sys/prebuilt-bindings/<major>_<minor>`). If not, update that revision first.
3. Build the wheel locally (see above), then let CI build and test all four platforms.

Changes to `vcpkg/vcpkg.json` or `vcpkg/triplets/` change the CI cache key, so CI rebuilds the libraries.

### The triplets

`vcpkg/triplets/*-cratermaker.cmake` are vcpkg triplets for the four supported platforms (Linux x86_64 and
aarch64, macOS arm64, Windows x64): static, release-only libraries plus the per-library options described above. The
per-library block is repeated in each file on purpose. vcpkg decides whether a cached library build is still valid
by hashing the triplet file itself, so moving shared settings into an included file would let stale cached builds
survive a change.

### Publishing

`deploy_wheels.yml` uploads every `cibw-*` artifact from `build_wheels.yml`, so `cratermaker-gui` wheels are
published together with `cratermaker`'s in the same release. PyPI trusted publishing must be set up for the
`cratermaker-gui` project as well as for `cratermaker`: before the first release, add a pending publisher for
`cratermaker-gui` on PyPI with the same repository, workflow (`deploy_wheels.yml`) and environment (`pypi`).
