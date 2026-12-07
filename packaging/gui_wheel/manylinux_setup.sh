#!/usr/bin/env bash
# Prepare a pypa manylinux_2_28 container for build_gui_wheel.py: system tools vcpkg needs, Rust, and the
# Python build requirements. Used by the CI wheel job and for local builds:
#
#   docker run --rm -it -v "$PWD":/io -w /io quay.io/pypa/manylinux_2_28_x86_64:<tag> bash
#   packaging/gui_wheel/manylinux_setup.sh && /opt/python/cp313-cp313/bin/python packaging/gui_wheel/build_gui_wheel.py
set -euo pipefail

# vcpkg needs curl zip unzip tar git ninja (git-lfs: the hfield model is stored in LFS); OpenSSL's build needs perl-IPC-Cmd and perl-core
# (https://github.com/microsoft/vcpkg/issues/24988); some autotools-based ports need autoconf/automake/libtool.
dnf -y install --setopt=install_weak_deps=False \
    curl zip unzip tar git git-lfs ninja-build perl-core perl-IPC-Cmd autoconf automake libtool
dnf clean all

if ! command -v cargo >/dev/null 2>&1; then
    # The toolchain version itself comes from rust-toolchain.toml in the repository.
    curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain none
fi

git config --global --add safe.directory '*'
/opt/python/cp313-cp313/bin/python -m pip install --root-user-action=ignore -r "$(dirname "$0")/requirements.txt"
