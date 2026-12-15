"""
Loop Finding and Analysis
=========================

This example demonstrates how to find and analyze loops in polymer networks using pylimer-tools.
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

# Load your network (replace path with your structure file)
_fixtures_dir = find_fixtures_dir()
universe = read_data_file(
    str(_fixtures_dir / "structure/network_100_a_46.structure.out")
)
assert isinstance(universe, Universe)

# 1. Find loops in the network
loops = universe.find_loops(
    crosslinker_type, skip_self_loops=True, max_length=2 * (46 + 1)
)  # restrict for large networks

print(f"Number of loops found (max length 2*(46+1)): {len(loops)}")

# 2. Count loop lengths
loop_length_counts = universe.count_loop_lengths(max_length=7 * (46 + 1))
print(f"Loop length counts: {loop_length_counts}")

# plot the loop length counts
plt.bar(list(loop_length_counts.keys()), list(loop_length_counts.values()))
plt.xlabel("Loop Length")
plt.ylabel("Count")
plt.show()

# 3. Find shortest loop starting from atom 1 along one of its bonds
start_atom = universe.get_atom(1)
neighbors = universe.get_atoms_connected_to(start_atom)
shortest_loop = universe.find_minimal_order_loop_from(
    loop_start=start_atom.get_id(),
    loop_step1=neighbors[0].get_id(),
)
print(
    f"Shortest loop involving atom {start_atom.get_id()} "
    f"(first step -> atom {neighbors[0].get_id()}): {len(shortest_loop)} atoms"
)
