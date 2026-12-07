set(VCPKG_TARGET_ARCHITECTURE arm64)
set(VCPKG_CRT_LINKAGE dynamic)
set(VCPKG_LIBRARY_LINKAGE static)
set(VCPKG_CMAKE_SYSTEM_NAME Darwin)
set(VCPKG_OSX_ARCHITECTURES arm64)
# Keep in step with MACOSX_DEPLOYMENT_TARGET in packaging/gui_wheel/build_gui_wheel.py and the installers.
set(VCPKG_OSX_DEPLOYMENT_TARGET "14.0")
set(VCPKG_BUILD_TYPE release)

# Everything is built as static, release-only libraries and linked into the single cratermaker-gui executable.
#
# Per-port options. These are repeated in every triplet file on purpose: vcpkg hashes only the triplet file
# itself when deciding whether a cached binary package is still valid, so moving them into an included
# file would let stale cached builds survive a change.
#   proj: build proj.db into the library and never read an outside copy, so a PROJ_DATA or PROJ_LIB
#         variable pointing at another PROJ installation can never be picked up.
#   gdal: always ship GDAL's data files as files (share/gdal). Embedding them needs C23 #embed, which only
#         some of our compilers support; turning it off everywhere keeps every platform identical.
if(PORT STREQUAL "proj")
    set(VCPKG_CMAKE_CONFIGURE_OPTIONS -DEMBED_RESOURCE_FILES=ON -DUSE_ONLY_EMBEDDED_RESOURCE_FILES=ON)
elseif(PORT STREQUAL "gdal")
    set(VCPKG_CMAKE_CONFIGURE_OPTIONS -DEMBED_RESOURCE_FILES=OFF)
endif()
