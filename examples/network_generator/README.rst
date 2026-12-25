Network Generation
------------------

pylimer-tools includes a powerful Monte Carlo-based network generator for creating realistic polymer systems. 
This tool is particularly useful for generating quick initial configurations for molecular dynamics simulations,
or for doing fast predictions of the viscoelasticity using the :class:`~pylimer_tools_cpp.NormalModeAnalyzer` or the 
:class:`~pylimer_tools_cpp.MEHPSimulator` and its solver strategies.

For more options, examples and advanced usage, see the `test suite <https://github.com/GenieTim/pylimer-tools/tree/main/tests>`_ 
and the :doc:`/modules` API reference, particularly of the :class:`~pylimer_tools_cpp.MCUniverseGenerator` class.

The network generation system allows you to:

- Create end-linked, tetra-PEG, polydisperse, and vulcanized polymer networks with controllable topology
- Generate solvent chains, monofunctional dangling ends, and multi-component mixtures
- Control crosslinking conversion, loop formation weights, and spatial cutoff providers
- Set realistic bead distances, masses, and box sizes for LAMMPS export

The :class:`~pylimer_tools_cpp.MCUniverseGenerator` class is the main interface for network generation.
The initial method was introduced in :cite:t:`gusev_numerical_2019`;
the current implementation is more powerful, as needed for :cite:t:`bernhard_phantom_2025`.

Examples in This Section
^^^^^^^^^^^^^^^^^^^^^^^^

- **Simple Crosslinked Network** (``plot_simple_crosslinked_network.py``): Minimal end-linked polymer network generation, mass assignment, LAMMPS data export, and crosslinker functionality analysis.
- **Adding Topology Information** (``plot_add_angles.py``): Automatic detection and addition of bond angles and dihedral angles prior to LAMMPS export.
- **Multi-Component System** (``plot_multi_component_system.py``): Combining bifunctional strands, crosslinkers, solvent chains, and monofunctional chains in a single network.
- **Polydisperse Network** (``plot_polydisperse_system.py``): Sampling log-normal strand lengths and verifying the realized polydispersity index.
- **Tetra-PEG Network Generation** (``plot_tetra_peg_network.py``): Building star-polymer precursors and linking strand ends to form a tetra-PEG hydrogel/elastomer model.
- **Generate Vulcanized Networks** (``plot_vulcanized_network.py``): Sampling random crosslinks on a polymer melt and contracting crosslink bonds to form vulcanized junctions.
- **Custom Crosslinking Callbacks** (``plot_custom_crosslinking_callback.py``): Using ``link_strands_callback`` to stop crosslinking dynamically based on conversion or soluble fraction.
- **Monte Carlo Configuration** (``plot_monte_carlo_configuration.py``): Comparing spatial z-score cutoffs and primary/secondary loop probability weights on runtime and loop fractions.
- **Sampling Beads** (``plot_chain_equilibration_modes.py``): Bond length distribution and runtime of Metropolis steps compared with exact sampling of Gaussian chains.
- **Algorithmic & PBC Failure Modes** (``plot_mc_cutoff_and_pbc_artifacts.py``): Multi-seed ensemble study quantifying ``MaxDistanceProvider`` tail truncation and ``assume_box_large_enough`` minimum-image collapse.
