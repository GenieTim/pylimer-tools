<a id="sphx-glr-auto-examples-trajectory-analysis"></a>

# Trajectory Analysis

`pylimer-tools` provides streaming tools for analyzing molecular dynamics trajectories of polymer networks and melts via [`UniverseSequence`](../../api/pylimer_tools_cpp.UniverseSequence.html.md#pylimer_tools_cpp.UniverseSequence) and [`Universe`](../../api/pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe).

## Examples in This Section

- **Trajectory Analysis** (`plot_trajectory_analysis.py`): Compute mean-square displacement (MSD) with `compute_msd_for_atoms` and track radius of gyration $R_g(t)$ via lazy frame iteration (including a corrected `tidynamics` reference snippet).
- **Strand Vector Autocorrelation & Pair Distances** (`plot_bond_vector_autocorrelation.py`): Separate interior from PBC-wrapping bonded pairs and compute vector autocorrelations, unwrapped end-to-end vectors, and bond-length distributions with `compute_distance_autocorrelation_from_to`, `compute_vector_from_to_atoms`, and `compute_distance_from_to_atoms`.
- **Multi-Tau Autocorrelation** (`plot_multi_tau_correlator.py`): Accumulate the autocorrelation of a scalar signal on the fly with [`Correlator`](../../api/pylimer_tools_cpp.Correlator.html.md#pylimer_tools_cpp.Correlator).

<!-- thumbnail-parent-div-open -->
<!-- thumbnail-parent-div-close -->
