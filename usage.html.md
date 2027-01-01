# Getting Started Guide

This guide will help you get started with pylimer-tools, covering basic usage patterns and common workflows.

## Basic Usage

After [installing](installation.html.md) pylimer-tools, you can import the modules in Python:

```python
import pylimer_tools
import pylimer_tools_cpp
```

The main functionality is split between two modules:

- **pylimer_tools**: Pure Python utilities and high-level analysis functions
- **pylimer_tools_cpp**: High-performance C++ backend with Python bindings

## Core Concepts

Understanding the key data structures is essential for working with pylimer-tools:

### Universe

The [`Universe`](api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) class represents a collection of atoms and their interactions at a specific time point.

```python
from pylimer_tools_cpp import Universe

# Create an empty universe with a box of 10 x 10 x 10
# (typically, universes are loaded from files instead)
universe = Universe(10.0, 10.0, 10.0)

# Basic properties
print(f"Number of atoms: {universe.get_nr_of_atoms()}")
print(f"Simulation box volume: {universe.get_volume()}")
```

### UniverseSequence

The [`UniverseSequence`](api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) class manages multiple universes (e.g., trajectory data) efficiently:

```python
from pylimer_tools_cpp import UniverseSequence

# Load trajectory data
sequence = UniverseSequence()
sequence.initialize_from_data_sequence(["frame1.structure.dat", "frame2.structure.dat"])

# Access individual frames
first_frame = sequence.at_index(0)
last_frame = sequence.at_index(sequence.get_length() - 1)
```

## Choosing a Simulator or Analyzer

The table below summarizes the main simulation and spectral/topological analysis classes in `pylimer_tools_cpp`:

| Class / Solver                                                                                                                                                                                                              | Physics                                                            | PBC Mode                                                                                                                            | Speed / GPU                                                                                                                         | Primary Use Case                        |
|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|--------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------|-------------------------------------------------------------------------------------------------------------------------------------|-----------------------------------------|
| [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) ([`LinearSystemMEHPSolver`](api/pylimer_tools_cpp.LinearSystemMEHPSolver.html.md#pylimer_tools_cpp.LinearSystemMEHPSolver))           | Gaussian / Hookean force balance (fixed contours)                  | Tracked offsets by default (`assume_box_large_enough=False`); optional MIC                                                          | Fast CPU (LDLT / CG / AMG)                                                                                                          | Equilibrium modulus, active fractions   |
| [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) ([`NonlinearOptimizationSolver`](api/pylimer_tools_cpp.NonlinearOptimizationSolver.html.md#pylimer_tools_cpp.NonlinearOptimizationSolver)) | Non-Gaussian / finite-extensibility force balance (fixed contours) | Tracked offsets by default (`assume_box_large_enough=False`); optional MIC                                                          | CPU (NLopt)                                                                                                                         | Large-strain, nonlinear elasticity      |
| [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) ([`SlipLinkRelaxationSolver`](api/pylimer_tools_cpp.SlipLinkRelaxationSolver.html.md#pylimer_tools_cpp.SlipLinkRelaxationSolver))       | Force balance with sliding slip-links                              | Tracked offsets by default (`assume_box_large_enough=False`); optional MIC                                                          | CPU (iterative relaxation)                                                                                                          | Mobile entanglement relaxation          |
| [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) ([`SLESolver.METAL_CG`](api/pylimer_tools_cpp.SLESolver.html.md#pylimer_tools_cpp.SLESolver.METAL_CG))                   | Gaussian / Hookean force balance (float32 PCG + float64 polish)    | Tracked offsets by default (`assume_box_large_enough=False`); optional MIC                                                          | Metal GPU (Apple Silicon)                                                                                                           | Large 3D networks (`N_links >= 15,000`) |
| [`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator)                                                                                                                                | Explicit DPD with optional slip-springs                            | Tracked offsets by default (`assume_box_large_enough=False`); optional MIC                                                          | CPU (OpenMP) or Metal GPU ([`DPDBackend`](api/pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend))                | Mesoscopic dynamics, equilibration      |
| [`RouseBrownianSimulator`](api/pylimer_tools_cpp.RouseBrownianSimulator.html.md#pylimer_tools_cpp.RouseBrownianSimulator)                                                                                                            | Implicit Backward-Euler Rouse / Brownian dynamics                  | Free space (no PBC; unwraps via [`RouseUnwrapMode`](api/pylimer_tools_cpp.RouseUnwrapMode.html.md#pylimer_tools_cpp.RouseUnwrapMode)) | Fast CPU (LDLT / LLT / CG)                                                                                                          | Chain & network dynamics, MSD, ACF      |
| [`NormalModeAnalyzer`](api/pylimer_tools_cpp.NormalModeAnalyzer.html.md#pylimer_tools_cpp.NormalModeAnalyzer)                                                                                                                    | Linearized Langevin / Laplacian normal modes (exact, KPM, SLQ)     | Graph topology (no PBC)                                                                                                             | CPU, optional CUDA, or Metal GPU ([`ComputeBackend`](api/pylimer_tools_cpp.ComputeBackend.html.md#pylimer_tools_cpp.ComputeBackend)) | `G(t)`, `G'(ω)`, `G''(ω)` spectra       |
| [`ResistanceDistanceAnalysis`](api/pylimer_tools_cpp.ResistanceDistanceAnalysis.html.md#pylimer_tools_cpp.ResistanceDistanceAnalysis)                                                                                                    | Effective resistance, Kirchhoff index, commute times               | Graph topology (no PBC)                                                                                                             | Fast CPU (sparse LDLT)                                                                                                              | Connectivity & topological distance     |

#### NOTE
Constructors of [`MEHPSimulator`](api/pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) and [`DPDSimulator`](api/pylimer_tools_cpp.DPDSimulator.html.md#pylimer_tools_cpp.DPDSimulator) default to `assume_box_large_enough=False` (tracked periodic offsets, safe for strands exceeding half the box length). Calling `config_assume_box_large_enough()` without arguments defaults its parameter to `True` (minimum-image convention). See [Assumptions](assumptions.html.md) for details.

## Common Workflows

### 1. Loading and Analyzing LAMMPS Data

```python
import numpy as np
from pylimer_tools.io.read_lammps_output_file import read_data_file

# Load LAMMPS data file (also supports compressed .gz and .zst files)
universe = read_data_file("your_system.data")

# Basic system information
print(f"System contains {universe.get_nr_of_atoms()} atoms")
print(f"Simulation box: {universe.get_box().get_lx():.2f} x " +
      f"{universe.get_box().get_ly():.2f} x " +
      f"{universe.get_box().get_lz():.2f}")

# Analyze molecules
molecules = universe.get_molecules(atom_type_to_omit=2)  # Omit type 2 atoms
print(f"Number of molecules: {len(molecules)}")

# Calculate properties for each molecule
for i, molecule in enumerate(molecules[:5]):  # First 5 molecules
    bond_lengths = molecule.compute_bond_lengths()  # NumPy array
    print(f"Molecule {i}: {len(bond_lengths)} bonds, "
          f"mean length = {bond_lengths.mean():.3f}")
```

### 2. Polymer Analysis

```python
# Calculate polymer-specific properties of the chains between crosslinkers
radii_of_gyration = [
    np.sqrt(molecule.compute_squared_radius_of_gyration())
    for molecule in universe.get_molecules(atom_type_to_omit=2)
    if molecule.get_nr_of_atoms() > 2  # Skip single atoms/dimers
]
e2e_stats = universe.compute_end_to_end_stats(crosslinker_type=2)

# Statistics
print(f"Mean radius of gyration: {np.mean(radii_of_gyration):.3f}")
print(
    f"Mean end-to-end distance: {e2e_stats.mean_end_to_end_distance:.3f} "
    f"(n={e2e_stats.nr_of_strands}, zero-length={e2e_stats.nr_of_zero_length})"
)
```

### 3. Loading Trajectory Data

```python
# Load multiple frames from dump files
sequence = UniverseSequence()
sequence.initialize_from_dump_file(
   initial_data_file="initial_complete_frame.data",
   dump_file="trajectory.lammpstrj")

print(f"Trajectory contains {len(sequence)} frames")

# Analyze time evolution
times = []
total_energies = []

for universe in sequence:
    # Process each frame
    pass

# Mean squared displacement: maps the lag time, in timesteps, to the MSD
atom_ids = [atom.get_id() for atom in sequence[0].get_atoms()]
msd = sequence.compute_msd_for_atoms(atom_ids)
```

If the timestep was reset during the simulation, pass
`timestep_reset_policy=TimestepResetPolicy.USE_AFTER_LAST_RESET`
([`TimestepResetPolicy`](api/pylimer_tools_cpp.TimestepResetPolicy.html.md#pylimer_tools_cpp.TimestepResetPolicy)) to use the frames after the last reset only.
By default, decreasing timesteps raise an error.

### 4. Writing Modified Systems

```python
from pylimer_tools_cpp import DataFileWriter
from pylimer_tools.io.read_lammps_output_file import read_data_file

# Load system
universe = read_data_file("input.data")

# Create writer and configure output
writer = DataFileWriter(universe)
writer.config_include_angles(True)
writer.config_include_velocities(False)
writer.config_reindex_atoms(True)

# Write to file
writer.write_to_file("modified_system.data")
```

## Performance Tips

1. **Use C++ functions when possible**: The `pylimer_tools_cpp` module is optimized for performance
2. **Batch operations**: Process multiple properties in a single loop over molecules
3. **Memory efficiency**: For large systems, avoid storing all results in memory simultaneously
4. **Vectorized operations**: Use NumPy operations on the results from pylimer-tools functions

## Next Steps

- Dive into the [Assumptions](assumptions.html.md) and [Nomenclature](nomenclature.html.md) for understanding the underlying concepts and terminology used in pylimer-tools
- Explore the [Readers & Writers](auto_examples/readers_writers/index.html.md) guide for detailed file I/O operations
- Check out [Network Generation](auto_examples/network_generator/index.html.md) for creating custom polymer networks
- See [Examples](auto_examples/index.html.md) for running simulations and computations with pylimer-tools
- Review the [Python API Reference](modules.html.md) for complete API reference
- Look at the [test suite](https://github.com/GenieTim/pylimer-tools/tree/main/tests) for more examples

For help and support, visit the [GitHub repository](https://github.com/GenieTim/pylimer-tools) or check the [Assumptions](assumptions.html.md) and [Nomenclature](nomenclature.html.md) pages for important implementation details.
