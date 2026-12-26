#!/usr/bin/env python
"""
Extract Synthesis Parameters
============================

This example demonstrates how to analyze the structure of a crosslinked polymer network
to get the stoichiometric imbalance :math:`r`,
the crosslinker conversion :math:`p_A` or
the functionality of the crosslinker :math:`f`.
"""

from collections import Counter
from pathlib import Path
import sys

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.calc.structure_analysis import (  # noqa: E402
    compute_crosslinker_conversion,
    compute_effective_crosslinker_functionalities,
    compute_stoichiometric_imbalance,
)
from pylimer_tools.io.read_lammps_output_file import read_data_file  # noqa: E402

# Replace with your crosslinker type
crosslinker_type = 2

# Load your network (replace path accordingly)
_fixtures_dir = find_fixtures_dir()
universe = read_data_file(
    str(_fixtures_dir / "structure/network_100_a_46.structure.out")
)

# 1. Compute stoichiometric imbalance
r = compute_stoichiometric_imbalance(universe, crosslinker_type)
print(f"Stoichiometric imbalance (r): {r}")

# 2. Compute crosslinker conversion
p_a = compute_crosslinker_conversion(universe, crosslinker_type)
print(f"Crosslinker conversion (p_A): {p_a}")

# 3. Compute functionality of the crosslinker
f = universe.determine_functionality_per_type()[crosslinker_type]
print(f"Functionality of the crosslinker (f): {f}")

# Count functionalities (a bond of a crosslinker with itself does not count)
functionality_counts = Counter(
    compute_effective_crosslinker_functionalities(universe, crosslinker_type)
)

# Plot the functionality counts
functionalities, counts = zip(*sorted(functionality_counts.items()))
plt.figure()
plt.bar([f"{k} ({v})" for k, v in zip(functionalities, counts)], counts)
plt.xlabel("Functionality")
plt.ylabel("Count")
plt.show()
