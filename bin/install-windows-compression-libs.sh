#!/usr/bin/env bash
# Install zlib and zstd for a Windows build on GitHub Actions, and make setup.py use them.
# The libraries are static, such that the wheel does not depend on any DLL.

set -euo pipefail

triplet="x64-windows-static-md"

"$VCPKG_INSTALLATION_ROOT/vcpkg" install zlib zstd --triplet "$triplet"

# setup.py uses the toolchain of VCPKG_ROOT
{
  echo "VCPKG_ROOT=$VCPKG_INSTALLATION_ROOT"
  echo "CMAKE_ARGS=-DVCPKG_TARGET_TRIPLET=$triplet"
} >> "$GITHUB_ENV"
