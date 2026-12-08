#!/usr/bin/env bash
# ==============================================================================
# Pylimer Tools - Improved Build Script
# ==============================================================================
# This script provides a fast, efficient way to build the project with
# proper dependency caching and parallel compilation.
# 
# Usage:
#   ./bin/build-fast.sh [preset] [clean]
# 
# Presets:
#   default       - Release build (recommended for most use)
#   debug         - Debug build for development
#   high-performance - Release with aggressive optimizations
#   testing       - Debug with coverage and leak analysis
#
# Options:
#   clean         - Clean build directory before building
# ==============================================================================

set -euo pipefail  # Exit on error, undefined vars, pipe failures

# Get script directory and project root
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$ROOT_DIR"

# Configuration
PRESET="${1:-default}"
CLEAN="${2:-}"

# Colors for output
RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
NC='\033[0m' # No Color

# Helper functions
log_info() {
    echo -e "${BLUE}[INFO]${NC} $1"
}

log_success() {
    echo -e "${GREEN}[SUCCESS]${NC} $1"
}

log_warning() {
    echo -e "${YELLOW}[WARNING]${NC} $1"
}

log_error() {
    echo -e "${RED}[ERROR]${NC} $1"
}

# Check if cmake is available
if ! command -v cmake &> /dev/null; then
    log_error "CMake is not installed or not in PATH"
    exit 1
fi

# Validate preset
VALID_PRESETS=("default" "debug" "high-performance" "testing")
if [[ ! " ${VALID_PRESETS[*]} " =~ " ${PRESET} " ]]; then
    log_error "Invalid preset: $PRESET"
    echo "Valid presets: ${VALID_PRESETS[*]}"
    exit 1
fi

log_info "Building pylimer-tools with preset: $PRESET"

# Determine build directory based on preset
case $PRESET in
    "default")
        BUILD_DIR="$ROOT_DIR/build"
        ;;
    "debug")
        BUILD_DIR="$ROOT_DIR/build-debug"
        ;;
    "high-performance")
        BUILD_DIR="$ROOT_DIR/build-release"
        ;;
    "testing")
        BUILD_DIR="$ROOT_DIR/build-testing"
        ;;
esac

# Clean if requested
if [[ "$CLEAN" == "clean" ]]; then
    log_info "Cleaning build directory: $BUILD_DIR"
    rm -rf "$BUILD_DIR"
fi

# Create build directory
mkdir -p "$BUILD_DIR"

# Configure with CMake preset
log_info "Configuring project with CMake..."
if ! cmake --preset "$PRESET" 2>&1; then
    log_error "CMake configuration failed"
    exit 1
fi

# Build with optimal parallel jobs
log_info "Building project..."
NUM_JOBS=$(getconf _NPROCESSORS_ONLN 2>/dev/null || echo 4)
log_info "Using $NUM_JOBS parallel jobs"

if ! cmake --build "$BUILD_DIR" --parallel "$NUM_JOBS" 2>&1; then
    log_error "Build failed"
    exit 1
fi

log_success "Build completed successfully!"
log_info "Build artifacts are in: $BUILD_DIR"

# Show build summary
if [[ -f "$BUILD_DIR/compile_commands.json" ]]; then
    log_info "Compile commands database generated for IDE support"
fi

# Run tests if in testing mode
if [[ "$PRESET" == "testing" ]]; then
    log_info "Running tests..."
    if cmake --build "$BUILD_DIR" --target test; then
        log_success "All tests passed!"
    else
        log_warning "Some tests failed - check output above"
    fi
fi

log_success "Build process completed!"
echo
echo "Next steps:"
echo "  - Install Python package: python -m pip install ."
echo "  - Run tests: cmake --build $BUILD_DIR --target test"
echo "  - Clean: $0 $PRESET clean"
