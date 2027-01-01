#!/usr/bin/env bash
# Install zlib and zstd for a Windows build on GitHub Actions, and expose VCPKG_ROOT for CMake.
# The libraries are static, such that the wheel does not depend on any DLL.

set -euo pipefail

triplet="x64-windows-static-md"

"$VCPKG_INSTALLATION_ROOT/vcpkg" install zlib zstd --triplet "$triplet"

# CMakeLists.txt uses the toolchain of VCPKG_ROOT. CMAKE_ARGS is read by
# scikit-build-core, but has to be passed to CMake if calling it directly.
{
  echo "VCPKG_ROOT=$VCPKG_INSTALLATION_ROOT"
  echo "CMAKE_ARGS=-DVCPKG_TARGET_TRIPLET=$triplet"
} >> "$GITHUB_ENV"
