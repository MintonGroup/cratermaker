#!/usr/bin/env bash
# Build `Cratermaker.app` and `Cratermaker-macos-arm64.pkg` for Apple Silicon (`arm64`).
#
# Supports two signing modes automatically:
# 1. Unsigned / Default (no secrets required): applies mandatory Apple Silicon ad-hoc signatures
#    (`codesign --force --sign -`) on every bundled `.dylib` and `Cratermaker.app`, producing a
#    working `Cratermaker-macos-arm64.pkg` immediately.
# 2. Signed + Notarized: when `APPLE_SIGNING_IDENTITY` (Developer ID Application) is set, signs with
#    hardened runtime + secure timestamp; if `APPLE_INSTALLER_IDENTITY` and `APPLE_ID` /
#    `APPLE_TEAM_ID` / `APPLE_APP_PASSWORD` are also set, signs the `.pkg`, submits to `notarytool`,
#    and staples the notarization ticket.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
PYTHON_BIN="${PYTHON_BIN:-python3}"
OUT_DIR="${OUT_DIR:-${REPO_ROOT}/dist}"
SKIP_CARGO_BUILD="${SKIP_CARGO_BUILD:-0}"
TARGET_TRIPLE="${TARGET_TRIPLE:-aarch64-apple-darwin}"

RAW_VERSION="${CRATERMAKER_VERSION:-}"
VER_ARGS=()
if [[ -n "${RAW_VERSION}" ]]; then
  VER_ARGS=(--version "${RAW_VERSION}")
fi

DISPLAY_VERSION="$("${PYTHON_BIN}" "${REPO_ROOT}/packaging/normalize_version.py" ${VER_ARGS[@]+"${VER_ARGS[@]}"} --field display)"
CARGO_VERSION="$("${PYTHON_BIN}" "${REPO_ROOT}/packaging/normalize_version.py" ${VER_ARGS[@]+"${VER_ARGS[@]}"} --field cargo)"
PKG_VERSION="$("${PYTHON_BIN}" "${REPO_ROOT}/packaging/normalize_version.py" ${VER_ARGS[@]+"${VER_ARGS[@]}"} --field macos_pkg)"

echo "=== Building Cratermaker macOS arm64 installer ==="
echo "  Display version : ${DISPLAY_VERSION}"
echo "  Cargo version   : ${CARGO_VERSION}"
echo "  PKG version     : ${PKG_VERSION}"

if [[ "${SKIP_CARGO_BUILD}" != "1" ]]; then
  CRATERMAKER_PACKAGE_FORMAT=pkg \
    MACOSX_DEPLOYMENT_TARGET="${MACOSX_DEPLOYMENT_TARGET:-14.0}" \
    cargo build --release --target "${TARGET_TRIPLE}" -p cratermaker-gui
  BIN_PATH="${REPO_ROOT}/target/${TARGET_TRIPLE}/release/cratermaker-gui"
else
  if [[ -f "${REPO_ROOT}/target/${TARGET_TRIPLE}/release/cratermaker-gui" ]]; then
    BIN_PATH="${REPO_ROOT}/target/${TARGET_TRIPLE}/release/cratermaker-gui"
  else
    BIN_PATH="${REPO_ROOT}/target/release/cratermaker-gui"
  fi
fi

if [[ ! -f "${BIN_PATH}" ]]; then
  echo "ERROR: Built binary not found at ${BIN_PATH}" >&2
  exit 1
fi

STAGE_DIR="$(mktemp -d "/tmp/cratermaker-macos-pkg.XXXXXX")"
trap 'rm -rf "${STAGE_DIR}"' EXIT

APP_ROOT="${STAGE_DIR}/root/Applications"
APP_BUNDLE="${APP_ROOT}/Cratermaker.app"
CONTENTS_DIR="${APP_BUNDLE}/Contents"
MACOS_DIR="${CONTENTS_DIR}/MacOS"
RESOURCES_DIR="${CONTENTS_DIR}/Resources"
SHARE_DIR="${RESOURCES_DIR}/share"

mkdir -p "${MACOS_DIR}" "${CONTENTS_DIR}/Frameworks" "${SHARE_DIR}/cratermaker" "${SHARE_DIR}/certs"

cp "${BIN_PATH}" "${MACOS_DIR}/cratermaker-gui"
chmod 0755 "${MACOS_DIR}/cratermaker-gui"

sed \
  -e "s/@DISPLAY_VERSION@/${DISPLAY_VERSION}/g" \
  -e "s/@PKG_VERSION@/${PKG_VERSION}/g" \
  "${SCRIPT_DIR}/Info.plist.in" > "${CONTENTS_DIR}/Info.plist"

cp "${REPO_ROOT}/packaging/icons/Cratermaker.icns" "${RESOURCES_DIR}/Cratermaker.icns"
cp "${REPO_ROOT}/cratermaker/components/morphology/hfield_model.nc" "${SHARE_DIR}/cratermaker/hfield_model.nc"

# Locate PROJ_DATA, GDAL_DATA, and CA bundle from active prefix (conda-forge/micromamba or Homebrew)
DATA_PREFIX=""
if [[ -n "${GDAL_HOME:-}" && -d "${GDAL_HOME}/share" ]]; then
  DATA_PREFIX="${GDAL_HOME}"
elif [[ -n "${CONDA_PREFIX:-}" && -d "${CONDA_PREFIX}/share/proj" ]]; then
  DATA_PREFIX="${CONDA_PREFIX}"
elif command -v gdal-config >/dev/null 2>&1; then
  GDAL_CFG_PREFIX="$(gdal-config --prefix)"
  if [[ -d "${GDAL_CFG_PREFIX}/share" ]]; then
    DATA_PREFIX="${GDAL_CFG_PREFIX}"
  fi
fi

if [[ -n "${PROJ_DATA:-}" && -d "${PROJ_DATA}" ]]; then
  cp -R "${PROJ_DATA}" "${SHARE_DIR}/proj"
elif [[ -n "${DATA_PREFIX}" && -d "${DATA_PREFIX}/share/proj" ]]; then
  cp -R "${DATA_PREFIX}/share/proj" "${SHARE_DIR}/proj"
elif [[ -d "/opt/homebrew/share/proj" ]]; then
  cp -R "/opt/homebrew/share/proj" "${SHARE_DIR}/proj"
fi

if [[ -n "${GDAL_DATA:-}" && -d "${GDAL_DATA}" ]]; then
  cp -R "${GDAL_DATA}" "${SHARE_DIR}/gdal"
elif command -v gdal-config >/dev/null 2>&1 && [[ -d "$(gdal-config --datadir)" ]]; then
  cp -R "$(gdal-config --datadir)" "${SHARE_DIR}/gdal"
elif [[ -n "${DATA_PREFIX}" && -d "${DATA_PREFIX}/share/gdal" ]]; then
  cp -R "${DATA_PREFIX}/share/gdal" "${SHARE_DIR}/gdal"
fi

if [[ -n "${CONDA_PREFIX:-}" && -f "${CONDA_PREFIX}/ssl/cert.pem" ]]; then
  cp "${CONDA_PREFIX}/ssl/cert.pem" "${SHARE_DIR}/certs/cacert.pem"
elif [[ -f "/etc/ssl/cert.pem" ]]; then
  cp "/etc/ssl/cert.pem" "${SHARE_DIR}/certs/cacert.pem"
fi

# Bundle transitive Mach-O dylibs (`libgdal` + dependencies)
SEARCH_ARGS=()
if [[ -n "${DATA_PREFIX}" && -d "${DATA_PREFIX}/lib" ]]; then
  SEARCH_ARGS+=(--search-dir "${DATA_PREFIX}/lib")
fi
if [[ -d "/opt/homebrew/lib" ]]; then
  SEARCH_ARGS+=(--search-dir "/opt/homebrew/lib")
fi
"${PYTHON_BIN}" "${SCRIPT_DIR}/bundle_dylibs.py" --app "${APP_BUNDLE}" ${SEARCH_ARGS[@]+"${SEARCH_ARGS[@]}"}

# Sign every bundled dylib and the `.app` bundle (Developer ID if configured, else mandatory arm64 ad-hoc `-`)
if [[ -n "${APPLE_SIGNING_IDENTITY:-}" ]]; then
  echo "Signing Cratermaker.app with Developer ID: ${APPLE_SIGNING_IDENTITY}"
  for dylib in "${CONTENTS_DIR}/Frameworks/"*.dylib; do
    [[ -e "${dylib}" ]] || continue
    codesign --force --options runtime --timestamp --sign "${APPLE_SIGNING_IDENTITY}" "${dylib}"
  done
  codesign --force --options runtime --timestamp --sign "${APPLE_SIGNING_IDENTITY}" "${APP_BUNDLE}"
else
  echo "Signing Cratermaker.app with ad-hoc signature (unsigned build mode)"
  for dylib in "${CONTENTS_DIR}/Frameworks/"*.dylib; do
    [[ -e "${dylib}" ]] || continue
    codesign --force --sign - "${dylib}"
  done
  codesign --force --sign - "${APP_BUNDLE}"
fi

mkdir -p "${OUT_DIR}"
rm -rf "${OUT_DIR}/Cratermaker.app"
cp -R "${APP_BUNDLE}" "${OUT_DIR}/Cratermaker.app"

COMPONENT_PKG="${STAGE_DIR}/Cratermaker-component.pkg"
DIST_XML="${STAGE_DIR}/distribution.xml"
sed \
  -e "s/@DISPLAY_VERSION@/${DISPLAY_VERSION}/g" \
  -e "s/@PKG_VERSION@/${PKG_VERSION}/g" \
  "${SCRIPT_DIR}/distribution.xml.in" > "${DIST_XML}"

pkgbuild \
  --root "${STAGE_DIR}/root" \
  --identifier "org.mintongroup.cratermaker.app" \
  --version "${PKG_VERSION}" \
  --install-location "/" \
  "${COMPONENT_PKG}"

UNSIGNED_PKG="${STAGE_DIR}/Cratermaker-unsigned.pkg"
FINAL_PKG="${OUT_DIR}/Cratermaker-macos-arm64.pkg"

productbuild \
  --distribution "${DIST_XML}" \
  --package-path "${STAGE_DIR}" \
  "${UNSIGNED_PKG}"

if [[ -n "${APPLE_INSTALLER_IDENTITY:-}" ]]; then
  echo "Signing installer package with Developer ID Installer: ${APPLE_INSTALLER_IDENTITY}"
  productsign --sign "${APPLE_INSTALLER_IDENTITY}" "${UNSIGNED_PKG}" "${FINAL_PKG}"
  if [[ -n "${APPLE_ID:-}" && -n "${APPLE_TEAM_ID:-}" && -n "${APPLE_APP_PASSWORD:-}" ]]; then
    echo "Submitting ${FINAL_PKG} for Apple notarization..."
    xcrun notarytool submit "${FINAL_PKG}" \
      --apple-id "${APPLE_ID}" \
      --team-id "${APPLE_TEAM_ID}" \
      --password "${APPLE_APP_PASSWORD}" \
      --wait
    xcrun stapler staple "${FINAL_PKG}"
  fi
else
  cp "${UNSIGNED_PKG}" "${FINAL_PKG}"
fi

echo "Built macOS installer: ${FINAL_PKG}"
