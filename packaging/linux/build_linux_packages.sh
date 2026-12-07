#!/usr/bin/env bash
# Build native `.deb` (`amd64` / `arm64`) or `.rpm` (`x86_64` / `aarch64`) Linux desktop packages
# for `cratermaker-gui`.
#
# Usage:
#   packaging/linux/build_linux_packages.sh --format deb
#   packaging/linux/build_linux_packages.sh --format rpm

set -euo pipefail

FORMAT=""
RAW_VERSION="${CRATERMAKER_VERSION:-}"
OUT_DIR=""
SKIP_CARGO_BUILD="${SKIP_CARGO_BUILD:-0}"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --format)
      FORMAT="$2"
      shift 2
      ;;
    --version)
      RAW_VERSION="$2"
      shift 2
      ;;
    --out-dir)
      OUT_DIR="$2"
      shift 2
      ;;
    --skip-cargo-build)
      SKIP_CARGO_BUILD="1"
      shift 1
      ;;
    *)
      echo "Unknown argument: $1" >&2
      exit 1
      ;;
  esac
done

if [[ "${FORMAT}" != "deb" && "${FORMAT}" != "rpm" ]]; then
  echo "ERROR: --format must be 'deb' or 'rpm' (got '${FORMAT}')" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
OUT_DIR="${OUT_DIR:-${REPO_ROOT}/dist}"

UNAME_M="$(uname -m)"
case "${UNAME_M}" in
  x86_64|amd64)
    DEB_ARCH="amd64"
    RPM_ARCH="x86_64"
    ;;
  aarch64|arm64)
    DEB_ARCH="arm64"
    RPM_ARCH="aarch64"
    ;;
  *)
    echo "ERROR: Unsupported Linux architecture '${UNAME_M}'" >&2
    exit 1
    ;;
esac

VER_ARGS=()
if [[ -n "${RAW_VERSION}" ]]; then
  VER_ARGS=(--version "${RAW_VERSION}")
fi

DISPLAY_VERSION="$("${PYTHON_BIN}" "${REPO_ROOT}/packaging/normalize_version.py" ${VER_ARGS[@]+"${VER_ARGS[@]}"} --field display)"
DEB_VERSION="$("${PYTHON_BIN}" "${REPO_ROOT}/packaging/normalize_version.py" ${VER_ARGS[@]+"${VER_ARGS[@]}"} --field deb)"
RPM_VERSION="$("${PYTHON_BIN}" "${REPO_ROOT}/packaging/normalize_version.py" ${VER_ARGS[@]+"${VER_ARGS[@]}"} --field rpm)"

echo "=== Building Cratermaker Linux (${FORMAT}, ${UNAME_M}) ==="
echo "  Display version : ${DISPLAY_VERSION}"
echo "  DEB version     : ${DEB_VERSION}"
echo "  RPM version     : ${RPM_VERSION}"

if [[ "${SKIP_CARGO_BUILD}" != "1" ]]; then
  CRATERMAKER_PACKAGE_FORMAT="${FORMAT}" \
    cargo build --release -p cratermaker-gui
fi

BIN_PATH="${REPO_ROOT}/target/release/cratermaker-gui"
if [[ ! -f "${BIN_PATH}" ]]; then
  echo "ERROR: Built binary not found at ${BIN_PATH}" >&2
  exit 1
fi

WORK_DIR="$(mktemp -d "${TMPDIR:-/tmp}/cratermaker-linux-${FORMAT}.XXXXXX")"
trap 'rm -rf "${WORK_DIR}"' EXIT

ROOT_DIR="${WORK_DIR}/pkgroot"
APP_LIB_DIR="${ROOT_DIR}/usr/lib/cratermaker"
SHARE_PRIVATE="${APP_LIB_DIR}/share"

mkdir -p \
  "${ROOT_DIR}/usr/bin" \
  "${APP_LIB_DIR}/lib" \
  "${SHARE_PRIVATE}/cratermaker" \
  "${SHARE_PRIVATE}/certs" \
  "${ROOT_DIR}/usr/share/applications" \
  "${ROOT_DIR}/usr/share/icons/hicolor/512x512/apps" \
  "${ROOT_DIR}/usr/share/icons/hicolor/scalable/apps" \
  "${ROOT_DIR}/usr/share/mime/packages"

cp "${BIN_PATH}" "${APP_LIB_DIR}/cratermaker-gui"
chmod 0755 "${APP_LIB_DIR}/cratermaker-gui"
ln -s "../lib/cratermaker/cratermaker-gui" "${ROOT_DIR}/usr/bin/cratermaker-gui"

# Copy Cratermaker data, PROJ_DATA, GDAL_DATA, and CA bundle
cp "${REPO_ROOT}/cratermaker/components/morphology/hfield_model.nc" "${SHARE_PRIVATE}/cratermaker/hfield_model.nc"

DATA_PREFIX=""
if [[ -n "${GDAL_HOME:-}" && -d "${GDAL_HOME}/share" ]]; then
  DATA_PREFIX="${GDAL_HOME}"
elif [[ -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/share" ]]; then
  DATA_PREFIX="${CONDA_PREFIX}"
elif command -v gdal-config >/dev/null 2>&1; then
  DATA_PREFIX="$(gdal-config --prefix)"
fi

if [[ -n "${PROJ_DATA:-}" && -d "${PROJ_DATA}" ]]; then
  cp -R "${PROJ_DATA}" "${SHARE_PRIVATE}/proj"
elif [[ -n "${DATA_PREFIX}" && -d "${DATA_PREFIX}/share/proj" ]]; then
  cp -R "${DATA_PREFIX}/share/proj" "${SHARE_PRIVATE}/proj"
fi

if [[ -n "${GDAL_DATA:-}" && -d "${GDAL_DATA}" ]]; then
  cp -R "${GDAL_DATA}" "${SHARE_PRIVATE}/gdal"
elif command -v gdal-config >/dev/null 2>&1 && [[ -d "$(gdal-config --datadir)" ]]; then
  cp -R "$(gdal-config --datadir)" "${SHARE_PRIVATE}/gdal"
elif [[ -n "${DATA_PREFIX}" && -d "${DATA_PREFIX}/share/gdal" ]]; then
  cp -R "${DATA_PREFIX}/share/gdal" "${SHARE_PRIVATE}/gdal"
fi

if [[ -n "${CONDA_PREFIX:-}" && -f "${CONDA_PREFIX}/ssl/cert.pem" ]]; then
  cp "${CONDA_PREFIX}/ssl/cert.pem" "${SHARE_PRIVATE}/certs/cacert.pem"
elif [[ -f "/etc/ssl/certs/ca-certificates.crt" ]]; then
  cp "/etc/ssl/certs/ca-certificates.crt" "${SHARE_PRIVATE}/certs/cacert.pem"
elif [[ -f "/etc/pki/tls/certs/ca-bundle.crt" ]]; then
  cp "/etc/pki/tls/certs/ca-bundle.crt" "${SHARE_PRIVATE}/certs/cacert.pem"
fi

# Bundle transitive ELF shared libraries and rewrite DT_RUNPATH to $ORIGIN/lib
SEARCH_ARGS=()
if [[ -n "${DATA_PREFIX}" && -d "${DATA_PREFIX}/lib" ]]; then
  SEARCH_ARGS+=(--search-dir "${DATA_PREFIX}/lib")
fi
"${PYTHON_BIN}" "${SCRIPT_DIR}/bundle_elf_libs.py" \
  --exe "${APP_LIB_DIR}/cratermaker-gui" \
  --lib-dir "${APP_LIB_DIR}/lib" \
  ${SEARCH_ARGS[@]+"${SEARCH_ARGS[@]}"}

# Install XDG desktop entry, icons, and `.vtksz` MIME registration
cp "${SCRIPT_DIR}/org.mintongroup.cratermaker.desktop" \
  "${ROOT_DIR}/usr/share/applications/org.mintongroup.cratermaker.desktop"
cp "${REPO_ROOT}/packaging/icons/cratermaker.png" \
  "${ROOT_DIR}/usr/share/icons/hicolor/512x512/apps/org.mintongroup.cratermaker.png"
cp "${REPO_ROOT}/packaging/icons/cratermaker.svg" \
  "${ROOT_DIR}/usr/share/icons/hicolor/scalable/apps/org.mintongroup.cratermaker.svg"
cp "${SCRIPT_DIR}/org.mintongroup.cratermaker.xml" \
  "${ROOT_DIR}/usr/share/mime/packages/org.mintongroup.cratermaker.xml"

# Smoke-test the staged ELF binary with clean environment to prove `$ORIGIN/lib` and bundle share resolution work
SMOKE_OUT="$(env -u LD_LIBRARY_PATH -u PROJ_DATA -u GDAL_DATA -u CRATERMAKER_DATA_DIR "${ROOT_DIR}/usr/bin/cratermaker-gui" --version)"
echo "Staged ELF smoke test (--version): ${SMOKE_OUT}"
env -u LD_LIBRARY_PATH -u PROJ_DATA -u GDAL_DATA -u CRATERMAKER_DATA_DIR "${ROOT_DIR}/usr/bin/cratermaker-gui" --list >/dev/null

mkdir -p "${OUT_DIR}"

if [[ "${FORMAT}" == "deb" ]]; then
  mkdir -p "${ROOT_DIR}/DEBIAN"
  INSTALLED_KB="$(du -sk "${ROOT_DIR}/usr" | awk '{print $1}')"
  cat > "${ROOT_DIR}/DEBIAN/control" <<EOF
Package: cratermaker
Version: ${DEB_VERSION}
Section: science
Priority: optional
Architecture: ${DEB_ARCH}
Installed-Size: ${INSTALLED_KB}
Maintainer: David A. Minton <daminton@purdue.edu>
Homepage: https://cratermaker.readthedocs.io
Depends: libc6 (>= 2.35), libvulkan1, libxkbcommon0, libx11-6 | libwayland-client0, hicolor-icon-theme, shared-mime-info
Description: Cratermaker 3D Planetary Surface & Cratering Simulation Workbench
 Interactive 3D desktop workbench for planetary impact cratering, regolith
 stratigraphy, crater counting, and digital elevation model exploration.
EOF

  FINAL_DEB="${OUT_DIR}/cratermaker_${DEB_ARCH}.deb"
  dpkg-deb --build --root-owner-group "${ROOT_DIR}" "${FINAL_DEB}"
  echo "Built Debian package: ${FINAL_DEB}"
else
  RPM_TOP="${WORK_DIR}/rpmbuild"
  mkdir -p "${RPM_TOP}/BUILD" "${RPM_TOP}/RPMS" "${RPM_TOP}/SOURCES" "${RPM_TOP}/SPECS" "${RPM_TOP}/SRPMS"
  SPEC_FILE="${RPM_TOP}/SPECS/cratermaker.spec"

  cat > "${SPEC_FILE}" <<EOF
%global debug_package %{nil}
%global _build_id_links none
%global __os_install_post %{nil}
AutoReqProv:    no

Name:           cratermaker
Version:        ${RPM_VERSION}
Release:        1%{?dist}
Summary:        Cratermaker 3D Planetary Surface and Cratering Simulation Workbench
License:        GPL-3.0-or-later
URL:            https://cratermaker.readthedocs.io
Requires:       glibc >= 2.34
Requires:       vulkan-loader
Requires:       libxkbcommon
Requires:       hicolor-icon-theme
Requires:       shared-mime-info

%description
Interactive 3D desktop workbench for planetary impact cratering, regolith
stratigraphy, crater counting, and digital elevation model exploration.

%install
mkdir -p %{buildroot}
cp -a "${ROOT_DIR}/usr" %{buildroot}/usr

%files
/usr/bin/cratermaker-gui
/usr/lib/cratermaker
/usr/share/applications/org.mintongroup.cratermaker.desktop
/usr/share/icons/hicolor/512x512/apps/org.mintongroup.cratermaker.png
/usr/share/icons/hicolor/scalable/apps/org.mintongroup.cratermaker.svg
/usr/share/mime/packages/org.mintongroup.cratermaker.xml
EOF

  rpmbuild -bb --define "_topdir ${RPM_TOP}" --target "${RPM_ARCH}" "${SPEC_FILE}"
  BUILT_RPM="$(find "${RPM_TOP}/RPMS" -name "*.rpm" -type f | head -n 1)"
  FINAL_RPM="${OUT_DIR}/cratermaker.${RPM_ARCH}.rpm"
  cp "${BUILT_RPM}" "${FINAL_RPM}"
  echo "Built RPM package: ${FINAL_RPM}"
fi
