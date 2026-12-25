#!/usr/bin/env python
"""
Strand Vector Autocorrelation & Pair Distances
==============================================

This example demonstrates the pair-vector trajectory methods of
:class:`~pylimer_tools_cpp.UniverseSequence`:

- :meth:`~pylimer_tools_cpp.UniverseSequence.compute_distance_from_to_atoms`
- :meth:`~pylimer_tools_cpp.UniverseSequence.compute_vector_from_to_atoms`
- :meth:`~pylimer_tools_cpp.UniverseSequence.compute_distance_autocorrelation_from_to`

In a crosslinked polymer network, each strand vector :math:`\\mathbf{R}_s(t)`
fluctuates around a non-zero time-averaged equilibrium vector
:math:`\\langle \\mathbf{R}_s \\rangle`, so the vector autocorrelation
:math:`C(\\tau) = \\langle \\mathbf{R}_s(t_0) \\cdot \\mathbf{R}_s(t_0 + \\tau) \\rangle`
decays toward a finite elastic plateau :math:`\\langle |\\langle \\mathbf{R}_s \\rangle|^2 \\rangle > 0`
rather than zero.

We also show why separating interior atom pairs from periodic-boundary-crossing
pairs is essential when a trajectory stores wrapped coordinates without complete
image flags.
"""

from pathlib import Path
import sys
from typing import List

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools_cpp import UniverseSequence  # noqa: E402

# %%
# Load Trajectory & Separate Interior vs. PBC-Wrapping Pairs
# ----------------------------------------------------------
# We load the coarse-grained network trajectory (32 crosslinkers connected by
# 48 phantom strands) and classify every bonded pair on frame 0 by comparing its
# minimum-image distance (``distance_to``) with its unwrapped coordinate
# distance (``distance_to_unwrapped``). Because ``UniverseSequence`` pair-vector
# methods evaluate unwrapped coordinates ``r_w + H n``, pairs that wrap across
# the periodic box without matching image flags must be excluded from raw
# unwrapped statistics.

fixtures_dir = find_fixtures_dir()
sequence = UniverseSequence()
sequence.initialize_from_dump_file(
    initial_data_file=str(fixtures_dir / "big_dump_file_data.out"),
    dump_file=str(fixtures_dir / "big_dump_file.lammpstrj"),
)

frame0 = sequence[0]
box0 = frame0.get_box()
bonds = frame0.get_bonds()

interior_from: List[int] = []
interior_to: List[int] = []
pbc_from: List[int] = []
pbc_to: List[int] = []

for a_from, a_to in zip(bonds["bond_from"], bonds["bond_to"]):
    atom_from = frame0.get_atom(a_from)
    atom_to = frame0.get_atom(a_to)
    d_unwrapped = atom_from.distance_to_unwrapped(atom_to, box0)
    d_mic = atom_from.distance_to(atom_to, box0)
    if abs(d_unwrapped - d_mic) < 1e-6:
        interior_from.append(a_from)
        interior_to.append(a_to)
    else:
        pbc_from.append(a_from)
        pbc_to.append(a_to)

print(
    f"Loaded {len(sequence):,} frames ({frame0.get_nr_of_atoms()} crosslinkers, "
    f"{len(bonds['bond_from'])} bonded pairs): "
    f"{len(interior_from)} interior pairs, {len(pbc_from)} PBC-wrapping pairs on frame 0"
)

# %%
# Compute Vector Autocorrelation, Vectors, and Pair Distances
# -----------------------------------------------------------
# We use ``reduce_memory=True`` to stream through the trajectory without retaining
# every frame in RAM.

acf_raw = sequence.compute_distance_autocorrelation_from_to(
    interior_from,
    interior_to,
    nr_of_origins=10,
    reduce_memory=True,
)
taus = np.array(sorted(acf_raw.keys()), dtype=float)
c_tau = np.array([acf_raw[int(t)] for t in taus], dtype=float)

# Compute unwrapped vectors (frame-major order: n_frames * n_pairs entries)
# to obtain the time-averaged equilibrium plateau <|⟨R⟩|^2>.
interior_vecs = np.asarray(
    sequence.compute_vector_from_to_atoms(
        interior_from, interior_to, reduce_memory=True
    ),
    dtype=float,
).reshape(len(sequence), len(interior_from), 3)
mean_vec_per_pair = np.mean(interior_vecs, axis=0)
plateau_sq = float(np.mean(np.sum(mean_vec_per_pair**2, axis=1)))

# Normalized fluctuation autocorrelation phi(tau) = (C(tau) - plateau) / (C(0) - plateau)
denom = max(c_tau[0] - plateau_sq, 1e-12)
phi_tau = (c_tau - plateau_sq) / denom

# Pair distances across the entire trajectory for both subsets
interior_dists = np.asarray(
    sequence.compute_distance_from_to_atoms(
        interior_from, interior_to, reduce_memory=True
    ),
    dtype=float,
)
pbc_dists = np.asarray(
    sequence.compute_distance_from_to_atoms(pbc_from, pbc_to, reduce_memory=True),
    dtype=float,
)

print(
    f"C(0) = {c_tau[0]:.2f}, plateau <|<R>|^2> = {plateau_sq:.2f}, "
    f"tail mean C(tau >= 1e5) = {np.mean(c_tau[taus >= 1e5]):.2f}"
)
print(
    f"Interior bond length: mean = {np.mean(interior_dists):.3f}, "
    f"std = {np.std(interior_dists):.3f} | "
    f"PBC-wrapping unwrapped mean = {np.mean(pbc_dists):.3f}"
)

# %%
# Visualize Autocorrelation Decay & Bond Length Distribution
# ----------------------------------------------------------
# Panel (a) shows :math:`C(\tau)` decaying from :math:`\langle |\mathbf{R}|^2 \rangle`
# toward the network plateau :math:`\langle |\langle \mathbf{R} \rangle|^2 \rangle`,
# together with the normalized fluctuation decay :math:`\phi(\tau)` on the secondary axis.
# Panel (b) compares the true interior strand length distribution against the
# artificially shifted unwrapped lengths of the 8 PBC-wrapping pairs.

fig, (ax_acf, ax_hist) = plt.subplots(1, 2, figsize=(12.2, 4.6))

# Panel (a): Vector autocorrelation vs lag time (skip tau=0 on log-x axis)
pos_mask = taus > 0
ax_acf.plot(
    taus[pos_mask],
    c_tau[pos_mask],
    color="#4C72B0",
    linewidth=1.5,
    label=r"$C(\tau) = \langle \mathbf{R}(t_0)\cdot\mathbf{R}(t_0+\tau)\rangle$",
)
ax_acf.axhline(
    c_tau[0],
    color="0.45",
    linestyle=":",
    linewidth=1.2,
    label=rf"$C(0) = {c_tau[0]:.2f}$",
)
ax_acf.axhline(
    plateau_sq,
    color="#DD8452",
    linestyle="--",
    linewidth=1.5,
    label=rf"Plateau $\langle |\langle \mathbf{{R}} \rangle|^2 \rangle = {plateau_sq:.2f}$",
)
ax_acf.set_xscale("log")
ax_acf.set_xlabel(r"Lag Time $\tau$ [timesteps]")
ax_acf.set_ylabel(r"Vector Autocorrelation $C(\tau)$ [$\sigma^2$]", color="#4C72B0")
ax_acf.tick_params(axis="y", labelcolor="#4C72B0")
ax_acf.set_title("(a) Strand Vector Autocorrelation & Plateau")
ax_acf.grid(True, which="both", linestyle=":", alpha=0.4)

ax_phi = ax_acf.twinx()
ax_phi.plot(
    taus[pos_mask],
    phi_tau[pos_mask],
    color="#55A868",
    linewidth=1.2,
    alpha=0.75,
    linestyle="-.",
    label=r"Normalized $\phi(\tau)$",
)
ax_phi.axhline(0.0, color="#55A868", linestyle=":", linewidth=0.9, alpha=0.5)
ax_phi.set_ylabel(r"Normalized Fluctuation $\phi(\tau)$", color="#55A868")
ax_phi.tick_params(axis="y", labelcolor="#55A868")
ax_phi.set_ylim(-0.3, 1.05)

lines_1, labels_1 = ax_acf.get_legend_handles_labels()
lines_2, labels_2 = ax_phi.get_legend_handles_labels()
ax_acf.legend(
    lines_1 + lines_2,
    labels_1 + labels_2,
    fontsize=8.2,
    loc="upper right",
)

# Panel (b): Bond length distribution across the trajectory
ax_hist.hist(
    interior_dists,
    bins=45,
    density=True,
    color="#4C72B0",
    alpha=0.75,
    edgecolor="white",
    label=f"Interior pairs (n={len(interior_from)}, mean={np.mean(interior_dists):.2f})",
)
ax_hist.hist(
    pbc_dists,
    bins=35,
    density=True,
    color="#C44E52",
    alpha=0.45,
    edgecolor="white",
    label=f"PBC-wrapping unwrapped (n={len(pbc_from)})",
)
ax_hist.axvline(
    float(np.mean(interior_dists)),
    color="#1f3b6f",
    linestyle="--",
    linewidth=1.4,
)
ax_hist.set_xlabel(r"Pair Distance $|\mathbf{R}|$ [$\sigma$]")
ax_hist.set_ylabel("Probability Density")
ax_hist.set_title("(b) Trajectory Pair Distance Distribution")
ax_hist.legend(fontsize=8.5, loc="upper right")
ax_hist.grid(True, linestyle=":", alpha=0.4)

fig.suptitle(
    f"Pair-Vector Analysis ({len(sequence):,} Frames, {len(interior_from)} Interior Strands)",
    fontsize=12.5,
    fontweight="bold",
)
fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.94))
plt.show()
