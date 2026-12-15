#!/usr/bin/env python
"""
Correlated Averages Reader
==========================

Read correlation functions from ``fix ave/correlate`` and ``fix ave/correlate/long`` commands.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.read_lammps_output_file import read_correlation_file  # noqa: E402

correlation_file = str(find_fixtures_dir() / "example_correlation_file.out.corr.txt")

# Read correlation data
correlation_data = read_correlation_file(correlation_file)

# Access correlation data by timestep
last_timestep = correlation_data["Timestep"].max()
last_correlation = correlation_data[correlation_data["Timestep"] == last_timestep]

ax = last_correlation.plot(
    x="Time",
    y=["c_pA1*c_pA1", "c_pA2*c_pA2", "c_pA3*c_pA3"],
    title=f"Correlation Functions at Step {last_timestep}",
    grid=True,
)
ax.set_xlabel("Correlation Time")
ax.set_ylabel("Correlation Value")
plt.tight_layout()
plt.show()
