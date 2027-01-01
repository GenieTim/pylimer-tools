#!/usr/bin/env bash

set -euo pipefail

cd "$(dirname "$0")/.."

# Make sure you have the latest version of PyPA's build installed:
# python3 -m pip install --upgrade build
# python3 -m pip install --upgrade twine

rm -rf dist/

python bin/get_version.py --ensure-file

python -m build --sdist
