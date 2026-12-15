#!/usr/bin/env python
"""
End-to-End Distribution
=======================

This example demonstrates how to analyze the end-to-end distribution of polymer chains
using pylimer-tools. It reads a structure file, computes the end-to-end distances,
and plots the distribution of these distances.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.read_lammps_output_file import read_data_file  # noqa: E402
from pylimer_tools_cpp import Universe  # noqa: E402

# Replace with your crosslinker type
crosslinker_type = 2

# Load your network (replace path accordingly)
_fixtures_dir = find_fixtures_dir()
universe = read_data_file(
    str(_fixtures_dir / "structure/network_100_a_46.structure.out")
)
assert isinstance(universe, Universe)

# Compute end-to-end distances for all chains,
# including crosslinkers.
# Two options are available:
end_to_end_distances_derived = [
    m.compute_end_to_end_distance_with_derived_image_flags()
    for m in universe.get_chains_with_crosslinker(crosslinker_type)
]
end_to_end_distances = [
    m.compute_end_to_end_distance()
    for m in universe.get_chains_with_crosslinker(crosslinker_type)
]

# Plot the end-to-end distance distribution
plt.figure()
plt.hist(
    end_to_end_distances_derived,
    bins=50,
    alpha=0.5,
    label="End-to-End Distances (Derived Image Flags)",
)
plt.hist(
    end_to_end_distances,
    bins=50,
    alpha=0.5,
    label="End-to-End Distances (Original Image Flags)",
)
plt.xlabel("End-to-End Distance")
plt.ylabel("Frequency")
plt.legend()
plt.show()
