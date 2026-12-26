#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

STUBS_DIR="src/pylimer_tools_cpp-stubs"

# The editable install picks up the generated stubs from the source directory,
# i.e., there is no need to install again afterwards.
python bin/dev_install.py || {
    echo "Failed to install the package. Please check the output for errors."
    exit 1
}
pybind11-stubgen pylimer_tools_cpp -o "$STUBS_DIR" --numpy-array-remove-parameters
mv "$STUBS_DIR/pylimer_tools_cpp.pyi" "$STUBS_DIR/__init__.pyi"
