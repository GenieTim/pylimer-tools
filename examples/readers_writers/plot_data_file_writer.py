#!/usr/bin/env python
"""
Data File Writer
================

The :class:`~pylimer_tools_cpp.DataFileWriter` generates LAMMPS-compatible data files.
"""

from pathlib import Path
import random
import tempfile

import matplotlib.pyplot as plt

from pylimer_tools.io.read_lammps_output_file import read_data_file
from pylimer_tools_cpp import AtomStyle, CompressionFormat, DataFileWriter, Universe

random.seed(42)

# Generate a universe with 1-based atom IDs and masses
universe = Universe(10.0, 10.0, 10.0)
universe.add_atoms(
    list(range(1, 101)),
    [1 for _ in range(100)],
    [random.random() * 10.0 for _ in range(100)],
    [random.random() * 10.0 for _ in range(100)],
    [random.random() * 10.0 for _ in range(100)],
    [0 for _ in range(100)],
    [0 for _ in range(100)],
    [0 for _ in range(100)],
)
universe.set_masses({1: 1.0})

# Optional per-vertex property (used below by the custom atom format for AtomStyle.FULL)
for vertex_idx in range(universe.get_nr_of_atoms()):
    universe.set_vertex_property(vertex_idx, "charge", 0.0)

with tempfile.TemporaryDirectory() as tmpdir:
    out_dir = Path(tmpdir)

    # Basic output matching the atom/bond-only topology
    writer = DataFileWriter(universe)
    writer.config_include_angles(False)
    writer.config_include_dihedral_angles(False)
    writer.config_include_velocities(False)
    writer.write_to_file(str(out_dir / "output.structure.dat"))

    # %%
    # Advanced Configuration
    # ----------------------
    # Configure numbering, PBC handling, and topology inclusion flags to match
    # the universe before writing to disk.

    configured_writer = DataFileWriter(universe)
    configured_writer.config_include_angles(False)
    configured_writer.config_include_dihedral_angles(False)
    configured_writer.config_include_velocities(False)
    configured_writer.config_reindex_atoms(True)
    configured_writer.config_crosslinker_type(2)
    configured_writer.config_move_into_box(True)
    configured_writer.config_attempt_image_reset(True)
    configured_path = out_dir / "configured_output.data"
    configured_writer.write_to_file(str(configured_path))
    print(f"Wrote configured data file: {configured_path.name}")

    # %%
    # Native ``hybrid``, ``tdpd``, and Custom Atom Styles
    # ---------------------------------------------------
    # ``DataFileWriter`` natively supports composite ``hybrid`` styles via
    # ``config_atom_styles(...)`` and ``tdpd`` species concentrations via
    # ``config_tdpd_species_count(...)`` (values ``<= 0`` auto-detect
    # consecutive ``cc1``, ``cc2``, ... vertex properties). Custom format
    # strings remain available when you need a non-standard column layout.

    hybrid_writer = DataFileWriter(universe)
    hybrid_writer.config_include_angles(False)
    hybrid_writer.config_include_dihedral_angles(False)
    hybrid_writer.config_include_velocities(False)
    hybrid_writer.config_atom_styles(
        [AtomStyle.HYBRID, AtomStyle.BOND, AtomStyle.CHARGE]
    )
    hybrid_path = out_dir / "hybrid_style_output.data"
    hybrid_writer.write_to_file(str(hybrid_path))
    print(f"Wrote native HYBRID data file: {hybrid_path.name}")

    for vertex_idx in range(universe.get_nr_of_atoms()):
        universe.set_vertex_property(vertex_idx, "cc1", 0.1)
        universe.set_vertex_property(vertex_idx, "cc2", 0.2)

    tdpd_writer = DataFileWriter(universe)
    tdpd_writer.config_include_angles(False)
    tdpd_writer.config_include_dihedral_angles(False)
    tdpd_writer.config_include_velocities(False)
    tdpd_writer.config_atom_style(AtomStyle.TDPD)
    tdpd_writer.config_tdpd_species_count(2)
    tdpd_path = out_dir / "tdpd_style_output.data"
    tdpd_writer.write_to_file(str(tdpd_path))
    print(f"Wrote native TDPD data file: {tdpd_path.name}")

    full_writer = DataFileWriter(universe)
    full_writer.config_include_angles(False)
    full_writer.config_include_dihedral_angles(False)
    full_writer.config_include_velocities(False)
    full_writer.config_atom_style(AtomStyle.FULL)
    full_writer.set_custom_atom_format(
        "\t$atomId\t$moleculeId\t$atomType\t$charge\t$x\t$y\t$z"
    )
    full_path = out_dir / "full_style_output.data"
    full_writer.write_to_file(str(full_path))
    print(f"Wrote custom-format FULL data file: {full_path.name}")

    # %%
    # Compressed Output & Round-Trip Reading
    # --------------------------------------
    # With ``CompressionFormat.AUTO`` (the default), ``DataFileWriter`` infers
    # gzip (``.gz``) or zstd (``.zst``) compression from the output extension,
    # and ``read_data_file`` auto-detects the format on read.

    comp_writer = DataFileWriter(universe)
    comp_writer.config_include_angles(False)
    comp_writer.config_include_dihedral_angles(False)
    comp_writer.config_include_velocities(False)
    comp_writer.config_atom_style(AtomStyle.BOND)
    comp_writer.config_compression(CompressionFormat.AUTO)
    for ext in (".gz", ".zst"):
        comp_path = out_dir / f"roundtrip_output.data{ext}"
        try:
            comp_writer.write_to_file(str(comp_path))
        except RuntimeError as exc:
            print(f"Skipping {ext} compression round-trip ({exc})")
            continue
        reloaded = read_data_file(str(comp_path))
        print(
            f"Round-tripped {comp_path.name}: {reloaded.get_nr_of_atoms()} atoms "
            f"({comp_path.stat().st_size} bytes)"
        )

    # %%
    # Molecule Indexing Control
    # -------------------------
    # Control how molecules are numbered in the output:
    #
    # - ``config_molecule_idx_for_swap(False)``: standard indexing by connected
    #   strands between crosslinkers.
    # - ``config_molecule_idx_for_swap(True)``: indexing by distance from the
    #   nearest crosslinker for LAMMPS ``fix bond/swap``.

    swap_writer = DataFileWriter(universe)
    swap_writer.config_include_angles(False)
    swap_writer.config_include_dihedral_angles(False)
    swap_writer.config_include_velocities(False)
    swap_writer.config_crosslinker_type(2)
    swap_writer.config_molecule_idx_for_swap(True)
    swap_path = out_dir / "bond_swap_output.data"
    swap_writer.write_to_file(str(swap_path))
    print(f"Wrote bond-swap indexed data file: {swap_path.name}")

# %%
# Visualizing Generated Atom Coordinates
# --------------------------------------
# We display the 3D coordinates of the generated atoms:

coords = [a.get_coordinates() for a in universe.get_atoms()]
xs = [p[0] for p in coords]
ys = [p[1] for p in coords]
zs = [p[2] for p in coords]

fig = plt.figure(figsize=(7, 5))
ax = fig.add_subplot(111, projection="3d")
sc = ax.scatter(xs, ys, zs, c=zs, cmap="viridis", s=30, edgecolor="k", alpha=0.8)
ax.set_xlabel("X")
ax.set_ylabel("Y")
ax.set_zlabel("Z")
ax.set_title("Generated Atom Coordinates for Data File Export")
fig.colorbar(sc, ax=ax, label="Z coordinate", pad=0.1)
plt.tight_layout()
plt.show()
