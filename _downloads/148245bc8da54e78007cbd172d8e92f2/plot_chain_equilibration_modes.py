#!/usr/bin/env python
"""
Sampling Beads: Metropolis vs. Exact Gaussian Chains
====================================================

:class:`~pylimer_tools_cpp.MCUniverseGenerator` places the cross-linkers and
links the strands first. The beads in between are only sampled when they are
needed, e.g., in :meth:`~pylimer_tools_cpp.MCUniverseGenerator.get_universe`.
:meth:`~pylimer_tools_cpp.MCUniverseGenerator.config_chain_equilibration_mode`
selects how:

- ``ChainEquilibrationMode.METROPOLIS_MC`` (default): a random walk between the
  cross-linkers, followed by as many Metropolis Monte Carlo steps as set with
  :meth:`~pylimer_tools_cpp.MCUniverseGenerator.config_nr_of_mc_steps`
  (default: 0). In one step, a move is attempted for every bead.
- ``ChainEquilibrationMode.EXACT_GAUSSIAN``: every bond vector is drawn from the
  normal distribution of a Gaussian chain, under the constraint that the strand
  ends at its cross-linkers (a Brownian bridge). There is nothing left to
  equilibrate, so the number of Monte Carlo steps is not used.

The random walk has the requested :math:`\\langle b \\rangle` and
:math:`\\langle b^2 \\rangle`, but its bond *lengths* are normally distributed.
In a Gaussian chain, the *components* of the bond vectors are, and the lengths
follow the Maxwell--Boltzmann distribution. This example shows how many Metropolis
steps it takes to get from one to the other.
"""

import time
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np

from pylimer_tools_cpp import ChainEquilibrationMode, MCUniverseGenerator

# %%
# One Network, Different Bead Positions
# -------------------------------------
# We link the network once, and then only change how the beads are sampled.
# Connectivity and cross-linker positions stay the same throughout.

n_strands = 4000
n_beads_per_strand = 100
b2 = 1.0
bead_density = 0.85
box_l = (n_strands * n_beads_per_strand / bead_density) ** (1.0 / 3.0)

generator = MCUniverseGenerator(box_l, box_l, box_l)
generator.set_seed(5)
generator.set_mean_squared_bead_distance(b2)
generator.use_zscore_max_distance(3.0, b2)
generator.add_crosslinkers(n_strands // 2, 4)
generator.add_strands(n_strands, [n_beads_per_strand] * n_strands)
generator.link_strands_to_conversion(crosslinker_conversion=0.95)


def sample_bond_lengths(
    mode: ChainEquilibrationMode, n_mc_steps: int = 0
) -> Tuple[np.ndarray, float]:
    """Sample all beads and return (bond lengths, wall time in ms)."""
    generator.config_chain_equilibration_mode(mode)
    generator.config_nr_of_mc_steps(n_mc_steps)
    t0 = time.perf_counter()
    universe = generator.get_universe()
    elapsed_ms = (time.perf_counter() - t0) * 1e3
    return np.asarray(universe.compute_bond_lengths()), elapsed_ms


def compute_moment_ratio(bond_lengths: np.ndarray) -> float:
    """Return <b^4> / <b^2>^2, which is 5/3 for a Gaussian chain."""
    return float(np.mean(bond_lengths**4) / np.mean(bond_lengths**2) ** 2)


# %%
# The second moment :math:`\langle b^2 \rangle`, and with it the size of the
# strands, is right in all cases. The ratio
# :math:`\langle b^4 \rangle / \langle b^2 \rangle^2` tells the distributions
# apart: it is :math:`5/3` for a Gaussian chain.

mc_steps: List[int] = [0, 1, 2, 5, 10, 20, 50, 100, 200, 500]
settings: List[Tuple[str, ChainEquilibrationMode, int]] = [
    (f"Metropolis, {n} steps", ChainEquilibrationMode.METROPOLIS_MC, n)
    for n in mc_steps
] + [("Exact Gaussian", ChainEquilibrationMode.EXACT_GAUSSIAN, 0)]

bond_lengths: Dict[str, np.ndarray] = {}
ratios: List[float] = []
times_ms: List[float] = []

print(f"{'mode':>21s} {'<b^2>':>8s} {'<b^4>/<b^2>^2':>14s} {'time [ms]':>10s}")
for label, mode, n_steps in settings:
    lengths, elapsed_ms = sample_bond_lengths(mode, n_steps)
    bond_lengths[label] = lengths
    ratios.append(compute_moment_ratio(lengths))
    times_ms.append(elapsed_ms)
    print(
        f"{label:>21s} {np.mean(lengths**2):8.4f} {ratios[-1]:14.4f} {elapsed_ms:10.1f}"
    )

# %%
# Results
# -------

fig, (ax_dist, ax_ratio, ax_time) = plt.subplots(1, 3, figsize=(14.0, 4.4))

# Panel (a): bond length distributions
bins = np.linspace(0.0, 2.5, 60)
b_grid = np.linspace(0.0, 2.5, 300)
maxwell = (
    4.0
    * np.pi
    * b_grid**2
    * (3.0 / (2.0 * np.pi * b2)) ** 1.5
    * np.exp(-3.0 * b_grid**2 / (2.0 * b2))
)
color_mc, color_exact = "#4C72B0", "#55A868"
for label, color in [
    ("Metropolis, 0 steps", "#DD8452"),
    ("Metropolis, 100 steps", color_mc),
    ("Exact Gaussian", color_exact),
]:
    ax_dist.hist(
        bond_lengths[label],
        bins=bins,
        density=True,
        histtype="step",
        lw=1.6,
        color=color,
        label=label,
    )
ax_dist.plot(b_grid, maxwell, "k--", lw=1.0, label="Maxwell-Boltzmann")
ax_dist.set_xlabel(r"Bond length $b$")
ax_dist.set_ylabel(r"$P(b)$")
ax_dist.set_title("(a) Bond Length Distribution")
ax_dist.legend(fontsize=8)

# Panels (b) and (c): convergence of the moment ratio, and run time.
# The last entry is the exact mode, which has no number of steps.
for ax, values in [(ax_ratio, ratios), (ax_time, times_ms)]:
    ax.plot(mc_steps, values[:-1], "o-", color=color_mc, label="Metropolis")
    ax.axhline(values[-1], color=color_exact, label="Exact Gaussian")
ax_ratio.axhline(5.0 / 3.0, color="black", ls="--", lw=1.0, label="Theory (5/3)")
ax_ratio.set_ylabel(r"$\langle b^4 \rangle / \langle b^2 \rangle^2$")
ax_ratio.set_title("(b) Convergence")
ax_time.set_yscale("log")
ax_time.set_ylabel("Wall time of get_universe() [ms]")
ax_time.set_title("(c) Run Time")

for ax in (ax_ratio, ax_time):
    ax.set_xscale("symlog", linthresh=1.0)
    ax.set_xlim(left=0.0)
    ax.set_xlabel("Metropolis steps")
    ax.legend(fontsize=8)
for ax in (ax_dist, ax_ratio, ax_time):
    ax.grid(True, linestyle=":", alpha=0.6)

fig.tight_layout()
plt.show()

# %%
# Which Mode to Use
# -----------------
# - ``EXACT_GAUSSIAN`` is the better choice if you want Gaussian chains: it takes
#   about as long as the random walk alone, and needs no number of steps to be chosen.
# - It uses :math:`\langle b^2 \rangle` only. If the bond lengths have to stay close
#   to a certain :math:`\langle b \rangle`, for example to start a simulation with
#   stiff bonds, keep the default random walk with 0 steps. The Metropolis steps
#   lead to Gaussian bonds, too.
# - Neither mode knows about excluded volume: beads can overlap in both.
# - Quantities that depend on the cross-linkers and the connectivity only,
#   such as the phantom modulus, do not depend on this choice.
