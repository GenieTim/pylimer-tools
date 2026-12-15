#!/usr/bin/env python
"""
Convert for Bond Swapping
=========================

LAMMPS bond swapping can significantly speed up equilibration for polymer networks.
However, to preserve the strand lengths, you need to ensure that the molecule indices are set correctly.
Here's how you could re-set the molecule indices for bond swapping with constant chain lengths.
"""

from pathlib import Path
import sys
import tempfile

import matplotlib.pyplot as plt

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)
from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools_cpp import AtomStyle, DataFileWriter, UniverseSequence  # noqa: E402

# Load original system
input_path = find_fixtures_dir() / "structure" / "melt_83_a_100.structure.out"
sequence = UniverseSequence()
sequence.set_data_file_atom_style([AtomStyle.HYBRID, AtomStyle.BOND, AtomStyle.EDPD])
sequence.initialize_from_data_sequence([str(input_path)])
universe = sequence.at_index(0)

# Configure for optimal chain length distribution and write to a temporary file
with tempfile.TemporaryDirectory() as tmpdir:
    output_file = Path(tmpdir) / f"for_swap_{input_path.name}"
    writer = DataFileWriter(universe)
    writer.config_include_angles(True)
    writer.config_crosslinker_type(2)  # Needed for decomposition to chains
    writer.config_molecule_idx_for_swap(True)  # Key setting
    writer.write_to_file(str(output_file))
    print(f"Optimized system capable of bond swapping written to: {output_file.name}")

# %%
# Chain Length Distribution Verification
# --------------------------------------
# We verify the molecule size distribution across the prepared melt system:

chain_lengths = [m.get_nr_of_atoms() for m in universe.get_molecules(2)]

plt.figure(figsize=(6, 4))
plt.hist(chain_lengths, bins=20, color="#4C72B0", edgecolor="white", alpha=0.8)
plt.xlabel("Beads per Chain", fontsize=11)
plt.ylabel("Number of Chains", fontsize=11)
plt.title(
    f"Chain Length Distribution (Total: {len(chain_lengths)} chains)",
    fontsize=12,
)
plt.grid(True, linestyle=":", alpha=0.5)
plt.tight_layout()
plt.show()

# %%
# To convert it back to the molecule index relating to their current connectivity,
# simply repeat the process with ``config_molecule_idx_for_swap(False)``
