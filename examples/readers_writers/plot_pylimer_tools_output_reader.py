#!/usr/bin/env python
"""
pylimer-tools Output Reader
===========================

Read output from pylimer-tools' own simulators.

Relevant documentation: :func:`~pylimer_tools.io.read_pylimer_tools_output_file.read_avg_file`

"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.read_pylimer_tools_output_file import read_avg_file  # noqa: E402

example_file = str(find_fixtures_dir() / "example_pylimer_avg.out")

# Read pylimer-tools averages file
pylimer_data = read_avg_file(example_file)

# Data is automatically grouped by OutputStep
print(f"Simulation steps: {pylimer_data['Step'].nunique()}")

# Access specific measurements
plt.plot(pylimer_data["Step"], pylimer_data["Temperature"])
plt.xlabel("Output Step")
plt.ylabel("Temperature")
plt.show()
