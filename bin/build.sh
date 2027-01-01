#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

# Make sure you have the latest version of PyPA's build installed:
# python3 -m pip install --upgrade build
# python3 -m pip install --upgrade twine

rm -rf dist/

# The package contains the stubs, i.e., they have to be up to date beforehand
./bin/make-stubs.sh

python -m build
