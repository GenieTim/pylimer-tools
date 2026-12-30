Getting Started Guide
=====================

This guide will help you get started with pylimer-tools, covering basic usage patterns and common workflows.

Basic Usage
-----------

After :doc:`installing <installation>` pylimer-tools, you can import the modules in Python:

.. code-block:: python

   import pylimer_tools
   import pylimer_tools_cpp

The main functionality is split between two modules:

- **pylimer_tools**: Pure Python utilities and high-level analysis functions
- **pylimer_tools_cpp**: High-performance C++ backend with Python bindings

Core Concepts
-------------

Understanding the key data structures is essential for working with pylimer-tools:

Universe
~~~~~~~~

The :class:`~pylimer_tools_cpp.Universe` class represents a collection of atoms and their interactions at a specific time point.

.. code-block:: python

   from pylimer_tools_cpp import Universe
   
   # Create an empty universe with a box of 10 x 10 x 10
   # (typically, universes are loaded from files instead)
   universe = Universe(10.0, 10.0, 10.0)
   
   # Basic properties
   print(f"Number of atoms: {universe.get_nr_of_atoms()}")
   print(f"Simulation box volume: {universe.get_volume()}")

UniverseSequence
~~~~~~~~~~~~~~~~

The :class:`~pylimer_tools_cpp.UniverseSequence` class manages multiple universes (e.g., trajectory data) efficiently:

.. code-block:: python

   from pylimer_tools_cpp import UniverseSequence
   
   # Load trajectory data
   sequence = UniverseSequence()
   sequence.initialize_from_data_sequence(["frame1.structure.dat", "frame2.structure.dat"])
   
   # Access individual frames
   first_frame = sequence.at_index(0)
   last_frame = sequence.at_index(sequence.get_length() - 1)

Common Workflows
----------------

1. Loading and Analyzing LAMMPS Data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   import numpy as np
   from pylimer_tools_cpp import UniverseSequence
   
   # Load LAMMPS data file
   sequence = UniverseSequence()
   sequence.initialize_from_data_sequence(["your_system.data"])
   universe = sequence.at_index(0)
   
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

2. Polymer Analysis
~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   # Calculate polymer-specific properties of the chains between crosslinkers
   radii_of_gyration = []
   end_to_end_distances = []
   
   for molecule in universe.get_molecules(atom_type_to_omit=2):
       if molecule.get_nr_of_atoms() > 2:  # Skip single atoms/dimers
           # note: the squared radius of gyration is returned
           rg = np.sqrt(molecule.compute_squared_radius_of_gyration())
           ree = molecule.compute_end_to_end_distance()
           
           radii_of_gyration.append(rg)
           end_to_end_distances.append(ree)
   
   # Statistics
   print(f"Mean radius of gyration: {np.mean(radii_of_gyration):.3f}")
   print(f"Mean end-to-end distance: {np.mean(end_to_end_distances):.3f}")

3. Loading Trajectory Data
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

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

If the timestep was reset during the simulation, pass
``timestep_reset_policy=TimestepResetPolicy.USE_AFTER_LAST_RESET``
(:class:`~pylimer_tools_cpp.TimestepResetPolicy`) to use the frames after the last reset only.
By default, decreasing timesteps raise an error.

4. Writing Modified Systems
~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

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

Performance Tips
----------------

1. **Use C++ functions when possible**: The ``pylimer_tools_cpp`` module is optimized for performance
2. **Batch operations**: Process multiple properties in a single loop over molecules
3. **Memory efficiency**: For large systems, avoid storing all results in memory simultaneously
4. **Vectorized operations**: Use NumPy operations on the results from pylimer-tools functions

Next Steps
----------

- Dive into the :doc:`assumptions` and :doc:`nomenclature` for understanding the underlying concepts and terminology used in pylimer-tools
- Explore the :doc:`auto_examples/readers_writers/index` guide for detailed file I/O operations
- Check out :doc:`auto_examples/network_generator/index` for creating custom polymer networks
- See :doc:`auto_examples/index` for running simulations and computations with pylimer-tools
- Review the :doc:`modules` for complete API reference
- Look at the `test suite <https://github.com/GenieTim/pylimer-tools/tree/main/tests>`_ for more examples

For help and support, visit the `GitHub repository <https://github.com/GenieTim/pylimer-tools>`_ or check the :doc:`assumptions` and :doc:`nomenclature` pages for important implementation details.
