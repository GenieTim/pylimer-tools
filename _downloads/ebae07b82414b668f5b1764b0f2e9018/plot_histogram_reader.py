#!/usr/bin/env python
"""
Histogram Reader
================

Process histogram data from ``fix ave/hist`` commands.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.read_lammps_output_file import read_histogram_file  # noqa: E402

file_path = str(find_fixtures_dir() / "example_vec_avg_file.out.vec-avg.txt")

# Read histogram data
histogram_data = read_histogram_file(file_path)

# Plot histogram for specific timestep
final_timestep = histogram_data["TimeStep"].max()
final_hist = histogram_data[histogram_data["TimeStep"] == final_timestep]

plt.bar(final_hist["value1"], final_hist["value2"])
plt.xlabel("Density")
plt.ylabel("Frequency")
plt.title(f"Density Distribution at Step {final_timestep}")
plt.show()
