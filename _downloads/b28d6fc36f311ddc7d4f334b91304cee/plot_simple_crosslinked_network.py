#!/usr/bin/env python
"""
Simple Crosslinked Network
==========================

Here's a minimal example of creating a crosslinked polymer network:
"""

from pathlib import Path
import tempfile

from pylimer_tools_cpp import (
    AtomStyle,
    ChainEquilibrationMode,
    DataFileWriter,
    MCUniverseGenerator,
)

# Create generator for a 50x50x50 simulation box
generator = MCUniverseGenerator(50.0, 50.0, 50.0)

# Set random seed for reproducibility
generator.set_seed(12345)

# Set mean bead-to-bead distance
generator.set_bead_distance(1.0)

# Chain bead equilibration mode:
# - ChainEquilibrationMode.METROPOLIS_MC (default) uses Metropolis MC steps
#   controlled by config_nr_of_mc_steps(...).
# - ChainEquilibrationMode.EXACT_GAUSSIAN draws exact Gaussian bridge
#   conformations directly (ignoring config_nr_of_mc_steps).
generator.config_chain_equilibration_mode(ChainEquilibrationMode.EXACT_GAUSSIAN)

# Add crosslinking sites
generator.add_crosslinkers(100, 4)  # 100 crosslinkers of functionality 4

# Add polymer chains
generator.add_strands(
    nr_of_strands=200,  # 200 polymer chains
    strand_lengths=[20 for _ in range(200)],  # 20 beads per chain
)

# Crosslink polymer strands
generator.link_strands_to_conversion(
    crosslinker_conversion=0.925,  # 92.5% of crosslinker sites used
)

# Get the generated network
universe = generator.get_universe()

# Set masses, e.g. for LAMMPS
universe.set_masses({1: 1.0, 2: 2.0})

print(
    f"Generated network with {universe.get_nr_of_atoms()} atoms "
    f"and {universe.get_nr_of_bonds()} bonds"
)

# Save the universe to a temporary LAMMPS data file (bond-only topology -> AtomStyle.BOND)
with tempfile.TemporaryDirectory() as tmpdir:
    output_file = Path(tmpdir) / "simple_crosslinked_network.data"
    writer = DataFileWriter(universe)
    writer.config_reindex_atoms(True)
    writer.config_atom_style(AtomStyle.BOND)
    writer.write_to_file(str(output_file))
    print(f"Network saved to temporary file: {output_file.name}")

# %%
# Crosslinker Raw Bond Degree Distribution
# ----------------------------------------
# :meth:`~pylimer_tools_cpp.Universe.get_functionalities_of_type` returns each
# crosslinker's **raw bond degree** (number of incident bonds; self-bonds are
# excluded and parallel bonds are counted individually).
#
# Note that raw bond degree is distinct from **elastically effective
# functionality**: dangling chains and local unentangled loops still contribute
# to a crosslinker's raw degree, whereas determining elastically effective
# functionality requires topological pruning (e.g., ``peel_topological_leaves``)
# or PBC-aware force relaxation (:class:`~pylimer_tools_cpp.MEHPSimulator`).

from collections import Counter
import matplotlib.pyplot as plt

degree_counts = Counter(universe.get_functionalities_of_type(2).tolist())

plt.figure(figsize=(6, 4))
labels = [f"deg {k}" for k in sorted(degree_counts.keys())]
values = [degree_counts[k] for k in sorted(degree_counts.keys())]
bars = plt.bar(
    labels, values, color="#4C72B0", edgecolor="black", linewidth=0.8, width=0.5
)

for bar in bars:
    yval = bar.get_height()
    plt.text(
        bar.get_x() + bar.get_width() / 2.0,
        yval + 1,
        f"{yval}",
        ha="center",
        va="bottom",
        fontsize=10,
    )

plt.xlabel("Raw Crosslinker Bond Degree (not elastically effective)", fontsize=11)
plt.ylabel("Number of Crosslinkers", fontsize=11)
plt.title("Crosslinker Raw Bond Degree Distribution", fontsize=12)
plt.grid(True, axis="y", linestyle=":", alpha=0.6)
plt.tight_layout()
plt.show()
