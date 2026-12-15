#!/usr/bin/env python
"""
Time-Averaged Data Reader
=========================

Read output from LAMMPS ``fix ave/time`` commands.

Relevant documentation: :func:`~pylimer_tools.io.read_lammps_output_file.read_averages_file`
and :func:`~pylimer_tools.io.read_lammps_output_file.read_sectioned_averages_file`

**Supported averaging formats:**

- Scalar quantities (single values per output timestep)
- Vector quantities (multiple values per output timestep)
- Multi-section files with varying column structures
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.read_lammps_output_file import read_averages_file  # noqa: E402

_fixtures_dir = find_fixtures_dir()
averages_file = str(_fixtures_dir / "example_avg_file.out.avg.txt")

# Read simple averages file
averages = read_averages_file(averages_file)

# Plot "TimeStep" vs "something"
averages.plot(
    x="TimeStep",
    y="something",
    xlabel="Time Step",
    ylabel="Something",
    title="Averaged Data Plot",
    grid=True,
)
plt.tight_layout()
plt.show()

vec_averages_file = str(_fixtures_dir / "example_vec_avg_file.out.vec-avg.txt")

# Read sectioned averages
# (e.g., from vector quantities from e.g. ``fix ave/time ... vector``)
sectioned_data = read_averages_file(vec_averages_file)

# Group by timestep for sectioned data
for timestep, group in sectioned_data.groupby("TimeStep"):
    print(f"Timestep {timestep}: {len(group)} data points")
