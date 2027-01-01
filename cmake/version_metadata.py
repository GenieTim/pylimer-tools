"""Provides the version to scikit-build-core, see ``pyproject.toml``.

Like ``CMakeLists.txt``, this takes the version from ``bin/get_version.py``, which
also writes the ``_version.txt`` that replaces git in the source distribution.
"""

import subprocess
import sys
from collections.abc import Mapping
from pathlib import Path
from typing import Any


def dynamic_metadata(
    settings: Mapping[str, Any], project: Mapping[str, Any]
) -> dict[str, str]:
    """Return the fields that are listed as dynamic in ``[project]``."""
    script = Path(__file__).resolve().parents[1] / "bin" / "get_version.py"
    result = subprocess.run(
        [sys.executable, str(script), "--ensure-file"],
        check=True,
        stdout=subprocess.PIPE,
        text=True,
    )
    return {"version": result.stdout.strip()}
