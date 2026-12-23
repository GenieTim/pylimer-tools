#!/usr/bin/env python
"""
Trajectory Analysis
===================

This example demonstrates how to analyze a polymer trajectory using pylimer-tools,
including mean square displacement (MSD) and radius of gyration calculation.
"""

from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools_cpp import UniverseSequence  # noqa: E402

# Load a LAMMPS dump trajectory file (replace with your file)
fixtures_dir = find_fixtures_dir()
sequence = UniverseSequence()
sequence.initialize_from_dump_file(
    initial_data_file=str(fixtures_dir / "big_dump_file_data.out"),
    dump_file=str(fixtures_dir / "big_dump_file.lammpstrj"),
)

# Compute the mean square displacement for all atoms
msd = sequence.compute_msd_for_atoms(
    atom_ids=[a.get_id() for a in sequence[0].get_atoms()],
    nr_of_origins=50,  # Number of origins to use for MSD calculation
)

# %%
# You can also compute other properties like radius of gyration, end-to-end distance, etc.
# by using the "lazy" iterator over the sequence.
# This allows you to process large trajectories without loading everything
# into memory at once.

# Compute radius of gyration over time
rgs = []
timesteps = []
for universe in sequence:
    rgs.append(
        np.mean(
            [
                np.sqrt(m.compute_squared_radius_of_gyration())
                for m in universe.get_molecules(
                    -1
                )  # -1 because we don't have any crosslinks to filter out
            ]
        )
    )
    timesteps.append(universe.get_timestep())

# Plot 1: Mean Square Displacement (primary single-panel figure)
# compute_msd_for_atoms returns an unordered mapping from lag time tau to MSD;
# sort by lag time before plotting.
sorted_taus = sorted(msd.keys())
sorted_msd = [msd[tau] for tau in sorted_taus]

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(
    sorted_taus,
    sorted_msd,
    label="Mean Square Displacement",
)
ax.set_xlabel(r"$\tau$")
ax.set_ylabel("MSD")
ax.set_title("Mean Square Displacement")
ax.set(xscale="log", yscale="log")
ax.legend()
plt.tight_layout()
plt.show()

# Plot 2: Radius of Gyration
t0 = timesteps[0]
shifted_time = np.asarray(timesteps, dtype=float) - float(t0)

fig, ax = plt.subplots(figsize=(7, 4.5))
ax.plot(shifted_time, rgs, label="Radius of Gyration", color="orange", alpha=0.8)
ax.axhline(np.mean(rgs), color="black", linestyle="--", label="Mean")
ax.plot(
    shifted_time,
    np.cumsum(rgs) / np.arange(1, len(rgs) + 1),
    label="Cumulative Mean",
    color="red",
)
ax.set_xlabel(rf"Shifted Timestep $t - t_0$ ($t_0 = {t0:,}$)")
ax.set_ylabel("Radius of Gyration")
ax.set_title("Radius of Gyration Over Time")
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend()
plt.tight_layout()
plt.show()

# %%
# Please beware that the MSD is computed in an :math:`N^2` manner, which can be slow for large systems,
# many origins and long trajectories.
#
# If you want more origins or otherwise better performance,
# consider using the ``tidynamics`` package instead like so:
#
# .. code-block:: python
#
#    import tidynamics
#
#    # Use sorted atom IDs so ordering is consistent across all timesteps,
#    # and unwrap coordinates using the box of each frame.
#    sorted_atom_ids = sorted(a.get_id() for a in sequence[0].get_atoms())
#    positions = np.array(
#        [
#            [
#                u.get_atom(aid).get_unwrapped_coordinates(u.get_box())
#                for aid in sorted_atom_ids
#            ]
#            for u in sequence
#        ]
#    )  # shape: (n_frames, n_atoms, 3)
#    msd_result = np.mean(
#        [tidynamics.msd(positions[:, i, :]) for i in range(len(sorted_atom_ids))],
#        axis=0,
#    )
#
