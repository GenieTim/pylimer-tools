#!/usr/bin/env python
"""
Extract Trajectory Frame
========================

Take a later entry from a LAMMPS trajectory and save it as a data file.
"""

from pathlib import Path
import sys
import tempfile

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools_cpp import DataFileWriter, UniverseSequence  # noqa: E402

# %%
# For large trajectories, frames are loaded on-demand
# Load a LAMMPS dump trajectory file (replace with your file)
fixtures_dir = find_fixtures_dir()
sequence = UniverseSequence()
sequence.initialize_from_dump_file(
    initial_data_file=str(fixtures_dir / "big_dump_file_data.out"),
    dump_file=str(fixtures_dir / "big_dump_file.lammpstrj"),
)
# Get the last frame, for example
final_universe = sequence.at_index(len(sequence) - 1)

# Write as a temporary LAMMPS data file
with tempfile.TemporaryDirectory() as tmpdir:
    output_path = Path(tmpdir) / "final_configuration.data"
    writer = DataFileWriter(final_universe)
    writer.config_include_angles(True)
    writer.write_to_file(str(output_path))
    print(f"Saved final configuration to temporary file: {output_path.name}")

# %%
# Visualizing Extracted Frame Structure
# -------------------------------------
# We analyze and plot the bond length distribution in the extracted final
# frame:

bond_lengths = [np.linalg.norm(vec) for vec in final_universe.compute_bond_vectors()]
timestep = final_universe.get_timestep()

plt.figure(figsize=(6, 4))
plt.hist(bond_lengths, bins=25, color="#4C72B0", edgecolor="white", alpha=0.8)
plt.xlabel(r"Bond Length [$\sigma$]", fontsize=11)
plt.ylabel("Count", fontsize=11)
plt.title(
    f"Bond Length Distribution in Extracted Frame (Step {timestep})",
    fontsize=12,
)
plt.grid(True, linestyle=":", alpha=0.5)
plt.tight_layout()
plt.show()
