Trajectory Analysis
-------------------

``pylimer-tools`` provides streaming tools for analyzing molecular dynamics trajectories of polymer networks and melts via :class:`~pylimer_tools_cpp.UniverseSequence` and :class:`~pylimer_tools_cpp.Universe`.

Examples in This Section
^^^^^^^^^^^^^^^^^^^^^^^^

- **Trajectory Analysis** (``plot_trajectory_analysis.py``): Compute mean-square displacement (MSD) with ``compute_msd_for_atoms`` and track radius of gyration :math:`R_g(t)` via lazy frame iteration (including a corrected ``tidynamics`` reference snippet).
- **Strand Vector Autocorrelation & Pair Distances** (``plot_bond_vector_autocorrelation.py``): Separate interior from PBC-wrapping bonded pairs and compute vector autocorrelations, unwrapped end-to-end vectors, and bond-length distributions with ``compute_distance_autocorrelation_from_to``, ``compute_vector_from_to_atoms``, and ``compute_distance_from_to_atoms``.
- **Multi-Tau Autocorrelation** (``plot_multi_tau_correlator.py``): Accumulate the autocorrelation of a scalar signal on the fly with :class:`~pylimer_tools_cpp.Correlator`.
