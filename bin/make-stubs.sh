#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

PYTHON="${PYTHON:-python}"
STUBS_DIR="src/pylimer_tools_cpp-stubs"

# The editable install picks up the generated stubs from the source directory,
# i.e., there is no need to install again afterwards.
"$PYTHON" bin/dev_install.py || {
    echo "Failed to install the package. Please check the output for errors." >&2
    exit 1
}

"$PYTHON" -m pybind11_stubgen pylimer_tools_cpp -o "$STUBS_DIR" --numpy-array-remove-parameters

if [ ! -f "$STUBS_DIR/pylimer_tools_cpp.pyi" ]; then
    echo "Expected generated stub file $STUBS_DIR/pylimer_tools_cpp.pyi was not found." >&2
    exit 1
fi
mv "$STUBS_DIR/pylimer_tools_cpp.pyi" "$STUBS_DIR/__init__.pyi"
