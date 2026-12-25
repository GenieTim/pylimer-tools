#!/usr/bin/env python
"""
Monte Carlo Configuration
=========================

Fine-tune the Monte Carlo network generation process in
:class:`~pylimer_tools_cpp.MCUniverseGenerator`:

- **Loop suppression**: :meth:`~pylimer_tools_cpp.MCUniverseGenerator.config_primary_loop_probability`
  and :meth:`~pylimer_tools_cpp.MCUniverseGenerator.config_secondary_loop_probability`
  weight or forbid primary (self-) and secondary (parallel) loops during end-linking.
- **Spatial linking cutoffs**: :meth:`~pylimer_tools_cpp.MCUniverseGenerator.use_zscore_max_distance`,
  :meth:`~pylimer_tools_cpp.MCUniverseGenerator.use_linear_max_distance`, and
  :meth:`~pylimer_tools_cpp.MCUniverseGenerator.disable_max_distance` trade exactness
  against linking speed. Passing ``in_sqrt_multiplier=<b^2>`` scales the cutoff
  radius :math:`r_{\\max} = z \\sqrt{N_{\\text{bonds}} \\langle b^2 \\rangle}` to the
  RMS strand end-to-end distance (for 3D Maxwell--Boltzmann strands, :math:`z=3.0`
  retains :math:`\\approx 99.9994\\%` of equilibrium conformations).
- **Bead equilibration**: :meth:`~pylimer_tools_cpp.MCUniverseGenerator.config_nr_of_mc_steps`
  adjusts optional Monte Carlo bead relaxation steps beyond the Brownian bridge.
  See :doc:`plot_chain_equilibration_modes` for how to sample Gaussian chains without them.
"""

from collections import Counter
import time
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np

from pylimer_tools.io.bead_spring_parameter_provider import (
    ParameterType,
    get_parameters_for_polymer,
)
from pylimer_tools_cpp import MCUniverseGenerator, MoleculeType


def _measure_mc_configuration(
    n_strands: int,
    n_beads: int,
    b: float,
    b2: float,
    box_l: float,
    *,
    use_zscore: bool,
    loop_prob: float,
    mc_steps: int = 0,
    seed: int = 12345,
) -> Tuple[float, float, float]:
    """Build and link a PDMS network and return (time_ms, prim_pct, sec_pct)."""
    generator = MCUniverseGenerator(box_l, box_l, box_l)
    generator.set_seed(seed)
    generator.set_bead_distance(b)
    generator.set_mean_squared_bead_distance(b2, update_mean=False)
    generator.config_nr_of_mc_steps(mc_steps)
    generator.config_primary_loop_probability(loop_prob)
    generator.config_secondary_loop_probability(loop_prob)

    if use_zscore:
        # Calibrate r_max = z * sqrt(N_bonds * <b^2>); z=3.0 covers ~99.9994% of conformations
        generator.use_zscore_max_distance(3.0, b2)
    else:
        generator.disable_max_distance()

    generator.add_crosslinkers(n_strands // 2, 4)
    generator.add_strands(n_strands, [n_beads] * n_strands)

    t0 = time.perf_counter()
    generator.link_strands_to_conversion(crosslinker_conversion=0.925)
    elapsed_ms = (time.perf_counter() - t0) * 1e3

    universe = generator.get_universe()
    chains = universe.get_chains_with_crosslinker(2)
    n_prim = sum(1 for c in chains if c.get_strand_type() == MoleculeType.PRIMARY_LOOP)
    pair_counts: Dict[Tuple[int, int], int] = Counter()
    for c in chains:
        if c.get_strand_type() == MoleculeType.NETWORK_STRAND:
            atoms = c.get_atoms()
            pair = (
                min(atoms[0].get_id(), atoms[-1].get_id()),
                max(atoms[0].get_id(), atoms[-1].get_id()),
            )
            pair_counts[pair] += 1
    n_sec_strands = sum(cnt for cnt in pair_counts.values() if cnt > 1)

    return elapsed_ms, 100.0 * n_prim / n_strands, 100.0 * n_sec_strands / n_strands


# %%
# Runtime & Loop Fraction Comparison on a Melt PDMS Network
# ---------------------------------------------------------
# We compare ``disable_max_distance()`` against ``use_zscore_max_distance(3.0, <b^2>)``
# and loop-probability weighting across 1,500 short PDMS strands (:math:`N = 15`).
# For a full multi-seed study on large networks, see
# :doc:`plot_mc_cutoff_and_pbc_artifacts`.

params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.GAUSSIAN)
distance_units = params.get("distance_units")
b_pdms = float(params.get("<b>").to(distance_units).magnitude)
b2_pdms = float(params.get("<b^2>").to(distance_units**2).magnitude)
rho_pdms = float(params.get_bead_density())

n_strands = 1500
n_atoms_per_strand = 15
volume = (n_strands * n_atoms_per_strand + n_strands // 2) / rho_pdms
box_l = volume ** (1.0 / 3.0)

configs: List[Tuple[str, bool, float]] = [
    ("No cutoff\n(loops=1.0)", False, 1.0),
    ("z=3.0\n(loops=1.0)", True, 1.0),
    ("z=3.0\n(loops=0.2)", True, 0.2),
    ("z=3.0\n(loops=0.0)", True, 0.0),
]

times_ms: List[float] = []
prim_pcts: List[float] = []
sec_pcts: List[float] = []

for label, z_on, p_loop in configs:
    t_ms, prim, sec = _measure_mc_configuration(
        n_strands=n_strands,
        n_beads=n_atoms_per_strand,
        b=b_pdms,
        b2=b2_pdms,
        box_l=box_l,
        use_zscore=z_on,
        loop_prob=p_loop,
    )
    times_ms.append(t_ms)
    prim_pcts.append(prim)
    sec_pcts.append(sec)
    clean_lbl = label.replace("\n", " ")
    print(
        f"{clean_lbl:22s}: time = {t_ms:6.2f} ms | "
        f"primary loops = {prim:5.2f}% | secondary loops = {sec:5.2f}%"
    )

labels = [c[0] for c in configs]
x = np.arange(len(configs))

fig, (ax_time, ax_loops) = plt.subplots(1, 2, figsize=(11.5, 4.4))

# Panel (a): Linking wall time
colors_time = ["#4C72B0", "#55A868", "#DD8452", "#C44E52"]
bars_t = ax_time.bar(x, times_ms, color=colors_time, edgecolor="black", width=0.55)
for bar in bars_t:
    h = bar.get_height()
    ax_time.text(
        bar.get_x() + bar.get_width() / 2.0,
        h + 0.02 * max(times_ms),
        f"{h:.1f} ms",
        ha="center",
        va="bottom",
        fontsize=9,
    )
ax_time.set_xticks(x)
ax_time.set_xticklabels(labels, fontsize=9)
ax_time.set_ylabel("Linking Wall Time [ms]")
ax_time.set_title("(a) Cutoff Acceleration")
ax_time.set_ylim(0, 1.15 * max(times_ms))
ax_time.grid(True, axis="y", linestyle=":", alpha=0.6)

# Panel (b): Resulting primary & secondary loop fractions
width = 0.36
bars_p = ax_loops.bar(
    x - width / 2,
    prim_pcts,
    width,
    label="Primary loops",
    color="#4C72B0",
    edgecolor="black",
)
bars_s = ax_loops.bar(
    x + width / 2,
    sec_pcts,
    width,
    label="Secondary loop strands",
    color="#DD8452",
    edgecolor="black",
)
max_loop = max(max(prim_pcts), max(sec_pcts), 1.0)
for bar in list(bars_p) + list(bars_s):
    h = bar.get_height()
    ax_loops.text(
        bar.get_x() + bar.get_width() / 2.0,
        h + 0.02 * max_loop,
        f"{h:.1f}%",
        ha="center",
        va="bottom",
        fontsize=8,
    )
ax_loops.set_xticks(x)
ax_loops.set_xticklabels(labels, fontsize=9)
ax_loops.set_ylabel("Fraction of Strands [%]")
ax_loops.set_title("(b) Loop Suppression via Probability Weighting")
ax_loops.set_ylim(0, 1.18 * max_loop)
ax_loops.legend(fontsize=9)
ax_loops.grid(True, axis="y", linestyle=":", alpha=0.6)

fig.suptitle(
    f"MC Configuration Trade-offs (PDMS Melt, {n_strands:,} strands, N={n_atoms_per_strand})",
    fontsize=12,
    fontweight="bold",
)
fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.94))
plt.show()
