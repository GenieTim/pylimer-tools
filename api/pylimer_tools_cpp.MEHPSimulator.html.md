# MEHPSimulator

### *class* pylimer_tools_cpp.MEHPSimulator(\*args, \*\*kwargs)

Bases: `pybind11_object`

Unified Mechanical Equilibrium of Heterogeneous Polymers (MEHP) simulator
coordinating a canonical MEHPNetwork, a stateless MEHPForceEvaluator,
and an interchangeable MEHPSolver strategy.

Overloaded function.

1. \_\_init_\_(self: pylimer_tools_cpp.MEHPSimulator, network: pylimer_tools_cpp.MEHPNetwork, force_evaluator: pylimer_tools_cpp.MEHPForceEvaluator | None = None, 

   ```
   *
   ```

   , is_2d: bool = False, crosslinker_type: typing.SupportsInt | typing.SupportsIndex = 2) -> None

Instantiate MEHPSimulator from an existing MEHPNetwork.

1. \_\_init_\_(self: pylimer_tools_cpp.MEHPSimulator, universe: pylimer_tools_cpp.Universe, entanglements: pylimer_tools_cpp.AtomPairEntanglements = AtomPairEntanglements(), crosslinker_type: typing.SupportsInt | typing.SupportsIndex = 2, entanglement_mode: pylimer_tools_cpp.EntanglementMode = EntanglementMode.MERGED_LINKS, force_evaluator: pylimer_tools_cpp.MEHPForceEvaluator | None = None, 

   ```
   *
   ```

   , is_2d: bool = False, keep_2functional_crosslinkers: bool = False, remove_primary_loops: bool = False, assume_box_large_enough: bool = False) -> None

Instantiate MEHPSimulator from an atomistic Universe.

1. \_\_init_\_(self: pylimer_tools_cpp.MEHPSimulator, box: pylimer_tools_cpp.Box, crosslinker_universe: pylimer_tools_cpp.CrosslinkerUniverse, entanglements: pylimer_tools_cpp.StrandPairEntanglements = StrandPairEntanglements(), crosslinker_type: typing.SupportsInt | typing.SupportsIndex = 2, entanglement_mode: pylimer_tools_cpp.EntanglementMode = EntanglementMode.MERGED_LINKS, force_evaluator: pylimer_tools_cpp.MEHPForceEvaluator | None = None, 

   ```
   *
   ```

   , is_2d: bool = False, remove_dangling_chains: bool = False, include_free_chains: bool = False, remove_primary_loops: bool = False, assume_box_large_enough: bool = False) -> None

Instantiate MEHPSimulator from a Box and a CrosslinkerUniverse.

### Attributes Summary

| [`force_evaluator`](#pylimer_tools_cpp.MEHPSimulator.force_evaluator)   | Active constitutive force evaluator.           |
|--------------------------------------------------------------------|------------------------------------------------|
| [`is_2d`](#pylimer_tools_cpp.MEHPSimulator.is_2d)             | Whether the simulator operates in 2D mode.     |
| [`last_solve_result`](#pylimer_tools_cpp.MEHPSimulator.last_solve_result) | Diagnostic summary from the most recent solve. |
| [`network`](#pylimer_tools_cpp.MEHPSimulator.network)           | Copy of the underlying canonical MEHPNetwork.  |

### Methods Summary

| [`add_slip_links`](#pylimer_tools_cpp.MEHPSimulator.add_slip_links)(\*args, \*\*kwargs)                | Overloaded function.                                                                                         |
|----------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------|
| [`add_sliplinks`](#pylimer_tools_cpp.MEHPSimulator.add_sliplinks)(\*args, \*\*kwargs)                 | Overloaded function.                                                                                         |
| [`break_too_long_strands`](#pylimer_tools_cpp.MEHPSimulator.break_too_long_strands)(self, breaking_length)     | Break and remove strands exceeding breaking_length.                                                          |
| [`config_assume_box_large_enough`](#pylimer_tools_cpp.MEHPSimulator.config_assume_box_large_enough)(self[, assume])    | Configure minimum-image PBC evaluation (`assume_box_large_enough`).                                          |
| [`config_assume_network_is_complete`](#pylimer_tools_cpp.MEHPSimulator.config_assume_network_is_complete)(self[, assume]) | Configure whether the network represents the complete polymer system.                                        |
| [`config_auto_correlator_output`](#pylimer_tools_cpp.MEHPSimulator.config_auto_correlator_output)(self, values)       | Configure multi-tau autocorrelator outputs.                                                                  |
| [`config_average_output`](#pylimer_tools_cpp.MEHPSimulator.config_average_output)(self, values)               | Configure block-averaged output columns and destinations.                                                    |
| [`config_mean_bond_length`](#pylimer_tools_cpp.MEHPSimulator.config_mean_bond_length)(self, mean_bond_length)   | Set the default bond length b0 (> 0) and update default_r02 = b0^2.                                          |
| [`config_mean_squared_bond_length`](#pylimer_tools_cpp.MEHPSimulator.config_mean_squared_bond_length)(self, r02)        | Set the default mean-squared bond length r02 (> 0) and update default_bond_length.                           |
| [`config_restart_output`](#pylimer_tools_cpp.MEHPSimulator.config_restart_output)(self, file[, output_every]) | Configure periodic restart file writing.                                                                     |
| [`config_step_output`](#pylimer_tools_cpp.MEHPSimulator.config_step_output)(self, output_configuration)    | Configure per-step output columns and destinations.                                                          |
| [`construct_from_string`](#pylimer_tools_cpp.MEHPSimulator.construct_from_string)(s)                          | Restore an MEHPSimulator from a serialized bytes buffer.                                                     |
| [`construct_with_random_entanglements`](#pylimer_tools_cpp.MEHPSimulator.construct_with_random_entanglements)(...[, ...])   | Construct MEHPSimulator from a Universe with randomly sampled entanglements.                                 |
| [`count_active_clustered_atoms`](#pylimer_tools_cpp.MEHPSimulator.count_active_clustered_atoms)(self[, tolerance])   | Count total atoms in clusters connected to at least one active strand.                                       |
| [`deform_to`](#pylimer_tools_cpp.MEHPSimulator.deform_to)(self, target_box)                       | Affinely deform the network and current displacements to target_box.                                         |
| [`get_active_weight_fraction`](#pylimer_tools_cpp.MEHPSimulator.get_active_weight_fraction)(self[, tolerance])     | Compute the elastically active weight fraction.                                                              |
| [`get_average_contour_length`](#pylimer_tools_cpp.MEHPSimulator.get_average_contour_length)(self)                  | Return the mean spring contour length.                                                                       |
| [`get_average_spring_length`](#pylimer_tools_cpp.MEHPSimulator.get_average_spring_length)(self)                   | Return the mean Euclidean spring length.                                                                     |
| [`get_bond_lengths`](#pylimer_tools_cpp.MEHPSimulator.get_bond_lengths)(self)                            | Return Euclidean lengths of all springs.                                                                     |
| [`get_coordinates`](#pylimer_tools_cpp.MEHPSimulator.get_coordinates)(self)                             | Return current deformed link coordinates (initial + displacements).                                          |
| [`get_crosslinker_universe`](#pylimer_tools_cpp.MEHPSimulator.get_crosslinker_universe)(self)                    | Reconstruct a coarse-grained Universe of crosslinker nodes.                                                  |
| [`get_crosslinker_verse`](#pylimer_tools_cpp.MEHPSimulator.get_crosslinker_verse)(self)                       | Alias for get_crosslinker_universe.                                                                          |
| [`get_current_displacements`](#pylimer_tools_cpp.MEHPSimulator.get_current_displacements)(self)                   | Return the current link displacement vector (size 3 \* nr_of_links).                                         |
| [`get_current_time`](#pylimer_tools_cpp.MEHPSimulator.get_current_time)(self[, current_step])            | Return simulation time (current_step if >= 0, else iteration count).                                         |
| [`get_dangling_weight_fraction`](#pylimer_tools_cpp.MEHPSimulator.get_dangling_weight_fraction)(self[, tolerance])   | Compute the dangling weight fraction.                                                                        |
| [`get_default_bond_length`](#pylimer_tools_cpp.MEHPSimulator.get_default_bond_length)(self)                     | Return the default bond length b0.                                                                           |
| [`get_default_r0_square`](#pylimer_tools_cpp.MEHPSimulator.get_default_r0_square)(self)                       | Return the default mean-squared bond length b0^2.                                                            |
| [`get_effective_functionality_of_atoms`](#pylimer_tools_cpp.MEHPSimulator.get_effective_functionality_of_atoms)(self[, ...]) | Compute effective active functionality keyed by original atom ID.                                            |
| [`get_energy`](#pylimer_tools_cpp.MEHPSimulator.get_energy)(self)                                  | Evaluate total network elastic energy (applies solver partition clamp for HookeanForceEvaluator).            |
| [`get_exit_reason`](#pylimer_tools_cpp.MEHPSimulator.get_exit_reason)(self)                             | Return the exit reason from the most recent solve.                                                           |
| [`get_force_evaluator`](#pylimer_tools_cpp.MEHPSimulator.get_force_evaluator)(self)                         | Return the active constitutive force evaluator.                                                              |
| [`get_gamma`](#pylimer_tools_cpp.MEHPSimulator.get_gamma)(self)                                   | Return mean Gamma factor using the network's configured b0^2.                                                |
| [`get_gamma_factor`](#pylimer_tools_cpp.MEHPSimulator.get_gamma_factor)(self[, b02, nr_of_chains])       | Compute the average topological Gamma factor `sum(gamma_factors) / denom`.                                   |
| [`get_gamma_factors`](#pylimer_tools_cpp.MEHPSimulator.get_gamma_factors)(self[, b02])                    | Compute the per-spring topological Gamma factors $\Gamma_i = \mathbf{r}_i^2 / (N_i b_0^2)$.                  |
| [`get_gamma_factors_in_dir`](#pylimer_tools_cpp.MEHPSimulator.get_gamma_factors_in_dir)(self, dir[, b02])        | Compute the per-spring directional Gamma factors $\Gamma_{i,\alpha} = r_{i,\alpha}^2 / (N_i b_0^2)$.         |
| [`get_indices_of_active_nodes`](#pylimer_tools_cpp.MEHPSimulator.get_indices_of_active_nodes)(self[, tolerance])    | Return link indices of active non-entanglement nodes.                                                        |
| [`get_initial_coordinates`](#pylimer_tools_cpp.MEHPSimulator.get_initial_coordinates)(self)                     | Return the initial link coordinates vector (size 3 \* nr_of_links).                                          |
| [`get_is_2d`](#pylimer_tools_cpp.MEHPSimulator.get_is_2d)(self)                                   | Return whether the simulator operates in 2D mode.                                                            |
| [`get_last_solve_result`](#pylimer_tools_cpp.MEHPSimulator.get_last_solve_result)(self)                       | Return diagnostic summary from the most recent solve.                                                        |
| [`get_network`](#pylimer_tools_cpp.MEHPSimulator.get_network)(self)                                 | Return a copy of the underlying MEHPNetwork.                                                                 |
| [`get_nr_of_active_nodes`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_active_nodes)(self[, tolerance])         | Count elastically active non-entanglement nodes.                                                             |
| [`get_nr_of_active_springs`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_active_springs)(self[, tolerance])       | Count elastically active springs.                                                                            |
| [`get_nr_of_active_strands`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_active_strands)(self[, tolerance])       | Count elastically active strands.                                                                            |
| [`get_nr_of_atoms`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_atoms)(self)                             | Return number of non-entanglement nodes.                                                                     |
| [`get_nr_of_bonds`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_bonds)(self)                             | Return number of strands.                                                                                    |
| [`get_nr_of_extra_atoms`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_extra_atoms)(self)                       | Return number of interior entanglement links.                                                                |
| [`get_nr_of_extra_bonds`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_extra_bonds)(self)                       | Return number of entanglement coupling springs.                                                              |
| [`get_nr_of_intra_chain_sliplinks`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_intra_chain_sliplinks)(self)             | Alias for get_num_intra_chain_slip_links.                                                                    |
| [`get_nr_of_iterations`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_iterations)(self)                        | Return iteration count from the most recent solve.                                                           |
| [`get_nr_of_links`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_links)(self)                             | Return total number of links (nodes plus interior entanglements).                                            |
| [`get_nr_of_nodes`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_nodes)(self)                             | Return number of non-entanglement nodes.                                                                     |
| [`get_nr_of_particles`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_particles)(self)                         | Return number of non-entanglement nodes.                                                                     |
| [`get_nr_of_springs`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_springs)(self)                           | Return number of constitutive springs.                                                                       |
| [`get_nr_of_strands`](#pylimer_tools_cpp.MEHPSimulator.get_nr_of_strands)(self)                           | Return number of polymer and coupling strands.                                                               |
| [`get_num_bonds_to_form`](#pylimer_tools_cpp.MEHPSimulator.get_num_bonds_to_form)(self)                       | Return number of pending bonds to form (always 0 for MEHP).                                                  |
| [`get_num_intra_chain_slip_links`](#pylimer_tools_cpp.MEHPSimulator.get_num_intra_chain_slip_links)(self)              | Count interior entanglement links appearing multiple times on a single strand.                               |
| [`get_num_intra_chain_sliplinks`](#pylimer_tools_cpp.MEHPSimulator.get_num_intra_chain_sliplinks)(self)               | Alias for get_num_intra_chain_slip_links.                                                                    |
| [`get_num_relocations`](#pylimer_tools_cpp.MEHPSimulator.get_num_relocations)(self)                         | Return number of crosslink branch hops from the last solve.                                                  |
| [`get_num_shifts`](#pylimer_tools_cpp.MEHPSimulator.get_num_shifts)(self)                              | Return number of slip-link shifts/swaps from the last solve.                                                 |
| [`get_pressure`](#pylimer_tools_cpp.MEHPSimulator.get_pressure)(self)                                | Evaluate hydrostatic pressure trace(stress) / 3 (applies solver partition clamp for HookeanForceEvaluator).  |
| [`get_residual`](#pylimer_tools_cpp.MEHPSimulator.get_residual)(self)                                | Return Euclidean norm of nodal force residuals.                                                              |
| [`get_residual_norm`](#pylimer_tools_cpp.MEHPSimulator.get_residual_norm)(self)                           | Evaluate Euclidean norm of nodal force residuals (applies solver partition clamp for HookeanForceEvaluator). |
| [`get_residuals`](#pylimer_tools_cpp.MEHPSimulator.get_residuals)(self)                               | Evaluate nodal force residuals (applies solver partition clamp for HookeanForceEvaluator).                   |
| [`get_simulation_has_run`](#pylimer_tools_cpp.MEHPSimulator.get_simulation_has_run)(self)                      | Return whether at least one solver run has completed.                                                        |
| [`get_soluble_weight_fraction`](#pylimer_tools_cpp.MEHPSimulator.get_soluble_weight_fraction)(self[, tolerance])    | Compute the soluble weight fraction.                                                                         |
| [`get_spring_contour_length`](#pylimer_tools_cpp.MEHPSimulator.get_spring_contour_length)(self)                   | Return per-spring contour lengths.                                                                           |
| [`get_spring_lengths`](#pylimer_tools_cpp.MEHPSimulator.get_spring_lengths)(self)                          | Evaluate Euclidean lengths of all springs.                                                                   |
| [`get_spring_partitions`](#pylimer_tools_cpp.MEHPSimulator.get_spring_partitions)(self)                       | Return per-spring contour partitions.                                                                        |
| [`get_spring_vectors`](#pylimer_tools_cpp.MEHPSimulator.get_spring_vectors)(self)                          | Evaluate flattened spring end-to-end vectors (size 3 \* nr_of_springs).                                      |
| [`get_strand_contour_length`](#pylimer_tools_cpp.MEHPSimulator.get_strand_contour_length)(self)                   | Return per-strand total contour lengths.                                                                     |
| [`get_stress_tensor`](#pylimer_tools_cpp.MEHPSimulator.get_stress_tensor)(self)                           | Evaluate the 3x3 virial stress tensor (applies solver partition clamp for HookeanForceEvaluator).            |
| [`get_temperature`](#pylimer_tools_cpp.MEHPSimulator.get_temperature)(self)                             | Return temperature (0.0 for static MEHP equilibrium).                                                        |
| [`get_timestep`](#pylimer_tools_cpp.MEHPSimulator.get_timestep)(self)                                | Return unit pseudo-timestep (1.0).                                                                           |
| [`get_volume`](#pylimer_tools_cpp.MEHPSimulator.get_volume)(self)                                  | Return simulation box volume.                                                                                |
| [`has_outputs`](#pylimer_tools_cpp.MEHPSimulator.has_outputs)(self)                                 | Return whether any step, average, or correlator outputs are configured.                                      |
| [`randomly_add_slip_links`](#pylimer_tools_cpp.MEHPSimulator.randomly_add_slip_links)(self, ...[, cutoff, ...]) | Randomly sample and insert slip-links on the current network.                                                |
| [`randomly_add_sliplinks`](#pylimer_tools_cpp.MEHPSimulator.randomly_add_sliplinks)(self, ...[, cutoff, ...])  | Randomly sample and insert slip-links on the current network.                                                |
| [`read_restart_file`](#pylimer_tools_cpp.MEHPSimulator.read_restart_file)(file)                           | Restore an MEHPSimulator from a restart file.                                                                |
| [`remove_inactive_links`](#pylimer_tools_cpp.MEHPSimulator.remove_inactive_links)(self[, tolerance])          | Remove inactive springs, unlink bifunctional links, and prune zero-functional links.                         |
| [`run`](#pylimer_tools_cpp.MEHPSimulator.run)(\*args, \*\*kwargs)                           | Overloaded function.                                                                                         |
| [`serialize_to_string`](#pylimer_tools_cpp.MEHPSimulator.serialize_to_string)(self)                         | Serialize simulator state to a binary bytes buffer.                                                          |
| [`set_current_displacements`](#pylimer_tools_cpp.MEHPSimulator.set_current_displacements)(self, ...)              | Replace the current link displacement vector.                                                                |
| [`set_force_evaluator`](#pylimer_tools_cpp.MEHPSimulator.set_force_evaluator)(self, force_evaluator)        | Replace the constitutive force evaluator.                                                                    |
| [`set_is_2d`](#pylimer_tools_cpp.MEHPSimulator.set_is_2d)(self, is_2d)                            | Enable or disable 2D mode (zeros z-coordinates and displacements when enabled).                              |
| [`simplify_network`](#pylimer_tools_cpp.MEHPSimulator.simplify_network)(self, mode[, tolerance, ...])    | Run iterative topology simplification until convergence.                                                     |
| [`unlink_bifunctional_links`](#pylimer_tools_cpp.MEHPSimulator.unlink_bifunctional_links)(self[, ...])            | Merge consecutive springs passing through bifunctional links.                                                |
| [`validate_network`](#pylimer_tools_cpp.MEHPSimulator.validate_network)(self)                            | Validate network dimensions, index mappings, and invariants.                                                 |
| [`write_restart_file`](#pylimer_tools_cpp.MEHPSimulator.write_restart_file)(self, file)                    | Serialize simulator state to a restart file.                                                                 |

### Attributes Documentation

#### force_evaluator

Active constitutive force evaluator.

#### is_2d

Whether the simulator operates in 2D mode.

#### last_solve_result

Diagnostic summary from the most recent solve.

#### network

Copy of the underlying canonical MEHPNetwork.

### Methods Documentation

#### add_slip_links(\*args, \*\*kwargs)

Overloaded function.

1. add_slip_links(self: pylimer_tools_cpp.MEHPSimulator, entanglements: pylimer_tools_cpp.StrandPairEntanglements, clamp_alpha: bool = False) -> int

Insert merged slip-links from StrandPairEntanglements.

1. add_slip_links(self: pylimer_tools_cpp.MEHPSimulator, strand_idx_1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], strand_idx_2: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], y: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], z: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], alpha_1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], alpha_2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], clamp_alpha: bool = False) -> int

Insert merged slip-links at explicit fractional contour positions.

1. add_slip_links(self: pylimer_tools_cpp.MEHPSimulator, strand_idx_1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], strand_idx_2: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], y: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], z: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], clamp_alpha: bool = False) -> int

Insert merged slip-links at strand midpoints (alpha = 0.5).

#### add_sliplinks(\*args, \*\*kwargs)

Overloaded function.

1. add_sliplinks(self: pylimer_tools_cpp.MEHPSimulator, entanglements: pylimer_tools_cpp.StrandPairEntanglements, clamp_alpha: bool = False) -> int

Insert merged slip-links from StrandPairEntanglements.

1. add_sliplinks(self: pylimer_tools_cpp.MEHPSimulator, strand_idx_1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], strand_idx_2: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], y: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], z: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], alpha_1: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], alpha_2: collections.abc.Sequence[typing.SupportsFloat | typing.SupportsIndex], clamp_alpha: bool = False) -> int

Insert merged slip-links at explicit fractional contour positions.

1. add_sliplinks(self: pylimer_tools_cpp.MEHPSimulator, strand_idx_1: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], strand_idx_2: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], x: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], y: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], z: typing.Annotated[numpy.typing.ArrayLike, numpy.float64, “[m, 1]”], clamp_alpha: bool = False) -> int

Insert merged slip-links at strand midpoints (alpha = 0.5).

#### break_too_long_strands(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), breaking_length: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Break and remove strands exceeding breaking_length.

#### config_assume_box_large_enough(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), assume: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure minimum-image PBC evaluation (`assume_box_large_enough`).

#### WARNING
Calling this method with no arguments defaults `assume=True`
(the opposite of constructors, which default to
`assume_box_large_enough=False`). When `assume=True`,
minimum-image PBC is applied directly to endpoint coordinate
differences on every evaluation; any strand exceeding half the
box length ($L / 2$) flips direction across the boundary,
causing box-spanning strands and PBC-wrapping self-loops to
silently collapse.

#### config_assume_network_is_complete(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), assume: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether the network represents the complete polymer system.

#### config_auto_correlator_output(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), values: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[pylimer_tools_cpp.OutputConfiguration](pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration)], num_corr_in: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 32, p: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 16, m: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure multi-tau autocorrelator outputs.

#### config_average_output(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), values: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[pylimer_tools_cpp.OutputConfiguration](pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure block-averaged output columns and destinations.

#### config_mean_bond_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), mean_bond_length: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the default bond length b0 (> 0) and update default_r02 = b0^2.

#### config_mean_squared_bond_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), r02: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the default mean-squared bond length r02 (> 0) and update default_bond_length.

#### config_restart_output(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), file: [str](https://docs.python.org/3/builtins/stdtypes.html#str), output_every: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 50000) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure periodic restart file writing.

#### config_step_output(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), output_configuration: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[pylimer_tools_cpp.OutputConfiguration](pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure per-step output columns and destinations.

#### *static* construct_from_string(s: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)

Restore an MEHPSimulator from a serialized bytes buffer.

#### *static* construct_with_random_entanglements(universe: [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), nr_of_entanglements_to_sample: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), upper_sampling_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), `*`, lower_sampling_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.0, min_nr_of_entanglements: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0, same_strand_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3.0, seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, entanglement_mode: [pylimer_tools_cpp.EntanglementMode](pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode) = EntanglementMode.MERGED_LINKS, ignore_crosslinks: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True, filtering_mode: [pylimer_tools_cpp.EntanglementFilteringMode](pylimer_tools_cpp.EntanglementFilteringMode.html.md#pylimer_tools_cpp.EntanglementFilteringMode) = EntanglementFilteringMode.NONE, force_evaluator: [pylimer_tools_cpp.MEHPForceEvaluator](pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, is_2d: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, keep_2functional_crosslinkers: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, remove_primary_loops: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, assume_box_large_enough: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)

Construct MEHPSimulator from a Universe with randomly sampled entanglements.

#### count_active_clustered_atoms(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [float](https://docs.python.org/3/builtins/functions.html#float)

Count total atoms in clusters connected to at least one active strand.

#### deform_to(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), target_box: [pylimer_tools_cpp.Box](pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Affinely deform the network and current displacements to target_box.

#### get_active_weight_fraction(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the elastically active weight fraction.

#### get_average_contour_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return the mean spring contour length.

#### get_average_spring_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return the mean Euclidean spring length.

#### get_bond_lengths(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return Euclidean lengths of all springs.

#### get_coordinates(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return current deformed link coordinates (initial + displacements).

#### get_crosslinker_universe(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)

Reconstruct a coarse-grained Universe of crosslinker nodes.

#### get_crosslinker_verse(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)

Alias for get_crosslinker_universe.

#### get_current_displacements(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return the current link displacement vector (size 3 \* nr_of_links).

#### get_current_time(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), current_step: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return simulation time (current_step if >= 0, else iteration count).

#### get_dangling_weight_fraction(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the dangling weight fraction.

#### get_default_bond_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return the default bond length b0.

#### get_default_r0_square(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return the default mean-squared bond length b0^2.

#### get_effective_functionality_of_atoms(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Compute effective active functionality keyed by original atom ID.

#### get_energy(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Evaluate total network elastic energy (applies solver partition clamp for HookeanForceEvaluator).

#### get_exit_reason(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [pylimer_tools_cpp.ExitReason](pylimer_tools_cpp.ExitReason.html.md#pylimer_tools_cpp.ExitReason)

Return the exit reason from the most recent solve.

#### get_force_evaluator(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [pylimer_tools_cpp.MEHPForceEvaluator](pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator)

Return the active constitutive force evaluator.

#### get_gamma(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return mean Gamma factor using the network’s configured b0^2.

#### get_gamma_factor(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), b02: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1.0, nr_of_chains: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the average topological Gamma factor `sum(gamma_factors) / denom`.

* **Parameters:**
  * **b02** – Mean-squared bond length $b_0^2$ (defaults to network bond length squared).
  * **nr_of_chains** – Denominator for averaging. When `< 1` (default `-1`), divides by
    `network.nr_of_strands` — note that in `EntanglementMode.SPRING`,
    `nr_of_strands` includes entanglement coupling springs, so comparing
    `MERGED_LINKS` vs. `SPRING` with the default `-1` is not apples-to-apples.
    Pass `1` or use `np.sum(get_gamma_factors(b02))` when computing shear modulus.

#### get_gamma_factors(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), b02: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1.0) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Compute the per-spring topological Gamma factors $\Gamma_i = \mathbf{r}_i^2 / (N_i b_0^2)$.

Summing this vector (`np.sum(sim.get_gamma_factors(b02))`) gives the unnormalized total
needed to compute the shear modulus $G = (k_B T / V) \sum_i \Gamma_i$.

* **Parameters:**
  **b02** – Mean-squared bond length $b_0^2$ (defaults to network bond length squared).

#### get_gamma_factors_in_dir(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), dir: [pylimer_tools_cpp.Axis](pylimer_tools_cpp.Axis.html.md#pylimer_tools_cpp.Axis), b02: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1.0) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Compute the per-spring directional Gamma factors $\Gamma_{i,\alpha} = r_{i,\alpha}^2 / (N_i b_0^2)$.

* **Parameters:**
  * **dir** – Cartesian axis (`Axis.X`, `Axis.Y`, or `Axis.Z`).
  * **b02** – Mean-squared bond length $b_0^2$ (defaults to network bond length squared).

#### get_indices_of_active_nodes(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

Return link indices of active non-entanglement nodes.

#### get_initial_coordinates(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return the initial link coordinates vector (size 3 \* nr_of_links).

#### get_is_2d(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Return whether the simulator operates in 2D mode.

#### get_last_solve_result(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [pylimer_tools_cpp.MEHPSolveResult](pylimer_tools_cpp.MEHPSolveResult.html.md#pylimer_tools_cpp.MEHPSolveResult)

Return diagnostic summary from the most recent solve.

#### get_network(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [pylimer_tools_cpp.MEHPNetwork](pylimer_tools_cpp.MEHPNetwork.html.md#pylimer_tools_cpp.MEHPNetwork)

Return a copy of the underlying MEHPNetwork.

#### get_nr_of_active_nodes(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count elastically active non-entanglement nodes.

#### get_nr_of_active_springs(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count elastically active springs.

#### get_nr_of_active_strands(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count elastically active strands.

#### get_nr_of_atoms(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of non-entanglement nodes.

#### get_nr_of_bonds(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of strands.

#### get_nr_of_extra_atoms(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of interior entanglement links.

#### get_nr_of_extra_bonds(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of entanglement coupling springs.

#### get_nr_of_intra_chain_sliplinks(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Alias for get_num_intra_chain_slip_links.

#### get_nr_of_iterations(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return iteration count from the most recent solve.

#### get_nr_of_links(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return total number of links (nodes plus interior entanglements).

#### get_nr_of_nodes(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of non-entanglement nodes.

#### get_nr_of_particles(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of non-entanglement nodes.

#### get_nr_of_springs(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of constitutive springs.

#### get_nr_of_strands(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of polymer and coupling strands.

#### get_num_bonds_to_form(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of pending bonds to form (always 0 for MEHP).

#### get_num_intra_chain_slip_links(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count interior entanglement links appearing multiple times on a single strand.

#### get_num_intra_chain_sliplinks(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Alias for get_num_intra_chain_slip_links.

#### get_num_relocations(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of crosslink branch hops from the last solve.

#### get_num_shifts(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Return number of slip-link shifts/swaps from the last solve.

#### get_pressure(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Evaluate hydrostatic pressure trace(stress) / 3 (applies solver partition clamp for HookeanForceEvaluator).

#### get_residual(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return Euclidean norm of nodal force residuals.

#### get_residual_norm(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Evaluate Euclidean norm of nodal force residuals (applies solver partition clamp for HookeanForceEvaluator).

#### get_residuals(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Evaluate nodal force residuals (applies solver partition clamp for HookeanForceEvaluator).

#### get_simulation_has_run(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Return whether at least one solver run has completed.

#### get_soluble_weight_fraction(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.001) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the soluble weight fraction.

#### get_spring_contour_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return per-spring contour lengths.

#### get_spring_lengths(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Evaluate Euclidean lengths of all springs.

#### get_spring_partitions(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return per-spring contour partitions.

#### get_spring_vectors(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Evaluate flattened spring end-to-end vectors (size 3 \* nr_of_springs).

#### get_strand_contour_length(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Return per-strand total contour lengths.

#### get_stress_tensor(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Evaluate the 3x3 virial stress tensor (applies solver partition clamp for HookeanForceEvaluator).

#### get_temperature(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return temperature (0.0 for static MEHP equilibrium).

#### get_timestep(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return unit pseudo-timestep (1.0).

#### get_volume(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Return simulation box volume.

#### has_outputs(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Return whether any step, average, or correlator outputs are configured.

#### randomly_add_slip_links(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), nr_of_entanglements_to_sample: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2.0, min_nr_of_entanglements: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0, same_strand_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3.0, seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', clamp_alpha: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [int](https://docs.python.org/3/builtins/functions.html#int)

Randomly sample and insert slip-links on the current network.

#### randomly_add_sliplinks(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), nr_of_entanglements_to_sample: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2.0, min_nr_of_entanglements: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0, same_strand_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3.0, seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', clamp_alpha: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [int](https://docs.python.org/3/builtins/functions.html#int)

Randomly sample and insert slip-links on the current network.

#### *static* read_restart_file(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)

Restore an MEHPSimulator from a restart file.

#### remove_inactive_links(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1e-06) → [int](https://docs.python.org/3/builtins/functions.html#int)

Remove inactive springs, unlink bifunctional links, and prune zero-functional links.

#### run(\*args, \*\*kwargs)

Overloaded function.

1. run(self: pylimer_tools_cpp.MEHPSimulator) -> pylimer_tools_cpp.MEHPSolveResult

Auto-select and run the default linear or nonlinear solver.

1. run(self: pylimer_tools_cpp.MEHPSimulator, solver: pylimer_tools_cpp.MEHPSolver) -> pylimer_tools_cpp.MEHPSolveResult

Execute mechanical equilibrium solving using the provided MEHPSolver.

1. run(self: pylimer_tools_cpp.MEHPSimulator, config: pylimer_tools_cpp.MEHPLinearSolverConfig) -> pylimer_tools_cpp.MEHPSolveResult

Execute LinearSystemMEHPSolver with the given configuration.

1. run(self: pylimer_tools_cpp.MEHPSimulator, config: pylimer_tools_cpp.MEHPSlipLinkSolverConfig) -> pylimer_tools_cpp.MEHPSolveResult

Execute SlipLinkRelaxationSolver with the given configuration.

1. run(self: pylimer_tools_cpp.MEHPSimulator, config: pylimer_tools_cpp.MEHPNonlinearSolverConfig) -> pylimer_tools_cpp.MEHPSolveResult

Execute NonlinearOptimizationSolver with the given configuration.

#### serialize_to_string(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [bytes](https://docs.python.org/3/builtins/stdtypes.html#bytes)

Serialize simulator state to a binary bytes buffer.

#### set_current_displacements(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), new_displacements: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[m, 1]']) → [None](https://docs.python.org/3/builtins/constants.html#None)

Replace the current link displacement vector.

#### set_force_evaluator(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), force_evaluator: [pylimer_tools_cpp.MEHPForceEvaluator](pylimer_tools_cpp.MEHPForceEvaluator.html.md#pylimer_tools_cpp.MEHPForceEvaluator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Replace the constitutive force evaluator.

#### set_is_2d(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), is_2d: [bool](https://docs.python.org/3/builtins/functions.html#bool)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Enable or disable 2D mode (zeros z-coordinates and displacements when enabled).

#### simplify_network(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), mode: [pylimer_tools_cpp.StructureSimplificationMode](pylimer_tools_cpp.StructureSimplificationMode.html.md#pylimer_tools_cpp.StructureSimplificationMode), tolerance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1e-06, breaking_length: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1.0) → [int](https://docs.python.org/3/builtins/functions.html#int)

Run iterative topology simplification until convergence.

#### unlink_bifunctional_links(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), entanglements_only: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [int](https://docs.python.org/3/builtins/functions.html#int)

Merge consecutive springs passing through bifunctional links.

#### validate_network(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Validate network dimensions, index mappings, and invariants.

#### write_restart_file(self: [pylimer_tools_cpp.MEHPSimulator](#pylimer_tools_cpp.MEHPSimulator), file: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Serialize simulator state to a restart file.
