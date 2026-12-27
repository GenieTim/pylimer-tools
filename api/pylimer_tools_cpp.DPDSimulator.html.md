# DPDSimulator

### *class* pylimer_tools_cpp.DPDSimulator(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), universe: [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, slipspring_bond_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 9, is_2d: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', assume_box_large_enough: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False)

Bases: `pybind11_object`

Dissipative particle dynamics (DPD, Groot and Warren [[GW97](../acknowledgements.html.md#id26)]) with optional
slip-springs as presented by Langeloth *et al.* [[LMBohmMullerPlathe13](../acknowledgements.html.md#id11)]
and Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)].

See [Reproducing Published DPD Procedures](../dpd_reference_procedures.html.md#dpd-reference-procedures) for how to configure it for the procedures
of these and other reference papers.

Get an instance of this class

### Methods Summary

| [`assume_box_large_enough`](#pylimer_tools_cpp.DPDSimulator.assume_box_large_enough)(self[, assume])           | Configure whether to assume minimum-image PBC is sufficient for all bonds.                                                                                                                                                   |
|----------------------------------------------------------------------------------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| [`assumes_box_large_enough`](#pylimer_tools_cpp.DPDSimulator.assumes_box_large_enough)(self)                    | Return `True` if minimum-image PBC is assumed sufficient for bonds, `False` if per-bond periodic box offsets are tracked.                                                                                                    |
| [`clear_pair_a`](#pylimer_tools_cpp.DPDSimulator.clear_pair_a)(self)                                | Remove all per-type repulsion overrides, so that A applies to all pairs again.                                                                                                                                               |
| [`config_a`](#pylimer_tools_cpp.DPDSimulator.config_a)(self[, A])                               | Configure the force-field (pair-style) parameter A.                                                                                                                                                                          |
| [`config_allow_relocation_in_network`](#pylimer_tools_cpp.DPDSimulator.config_allow_relocation_in_network)(self[, ...])   | Configure whether a relocation step may happen when a slip-spring has ended at a crosslink.                                                                                                                                  |
| [`config_assume_box_large_enough`](#pylimer_tools_cpp.DPDSimulator.config_assume_box_large_enough)(self[, assume])    | Configure whether to assume minimum-image PBC is sufficient for all bonds.                                                                                                                                                   |
| [`config_auto_correlator_output`](#pylimer_tools_cpp.DPDSimulator.config_auto_correlator_output)(self, values)       | Set which values to compute multiple-tau autocorrelation for.                                                                                                                                                                |
| [`config_average_output`](#pylimer_tools_cpp.DPDSimulator.config_average_output)(self, values)               | Set which values to compute averages for.                                                                                                                                                                                    |
| [`config_backend`](#pylimer_tools_cpp.DPDSimulator.config_backend)(self, backend)                     | Configure the compute backend for DPD force evaluation and integration.                                                                                                                                                      |
| [`config_bond_formation`](#pylimer_tools_cpp.DPDSimulator.config_bond_formation)(self, ...[, ...])           | Configure how to do bond formation during the run.                                                                                                                                                                           |
| [`config_bond_rest_length`](#pylimer_tools_cpp.DPDSimulator.config_bond_rest_length)(self[, rest_length])      | Configure the rest length $r_0$ of the covalent bond springs, $U = \frac{k}{2} (|\mathbf{r}| - r_0)^2$.                                                                                                                      |
| [`config_box_deformation`](#pylimer_tools_cpp.DPDSimulator.config_box_deformation)(self, target_box)          | Configure where to (incrementally) deform the box to during the next simulation run.                                                                                                                                         |
| [`config_gamma`](#pylimer_tools_cpp.DPDSimulator.config_gamma)(self[, gamma])                       | Configure the DPD dissipative friction parameter gamma independently of sigma.                                                                                                                                               |
| [`config_integrator`](#pylimer_tools_cpp.DPDSimulator.config_integrator)(self, integrator)               | Configure the time integration scheme.                                                                                                                                                                                       |
| [`config_lambda`](#pylimer_tools_cpp.DPDSimulator.config_lambda)(self[, l])                          | Configure the modified velocity verlet integration parameter lambda.                                                                                                                                                         |
| [`config_num_steps_dpd`](#pylimer_tools_cpp.DPDSimulator.config_num_steps_dpd)(self[, num_steps])           | Configure the number of steps to do in one DPD sequence.                                                                                                                                                                     |
| [`config_num_steps_mc`](#pylimer_tools_cpp.DPDSimulator.config_num_steps_mc)(self[, num_steps])            | Configure the number of steps to do in one MC sequence.                                                                                                                                                                      |
| [`config_pair_a`](#pylimer_tools_cpp.DPDSimulator.config_pair_a)(self, type_i, type_j, a_ij)         | Configure the repulsion $a_{ij}$ between two atom types.                                                                                                                                                                     |
| [`config_pair_virial_contribution`](#pylimer_tools_cpp.DPDSimulator.config_pair_virial_contribution)(self, ...)        | Configure which pair forces enter the virial stress tensor and pressure.                                                                                                                                                     |
| [`config_print_timings`](#pylimer_tools_cpp.DPDSimulator.config_print_timings)(self[, enable])              | Configure whether [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation) prints how much time was spent in each part of the simulation to the standard output (off by default).                                   |
| [`config_random_force_distribution`](#pylimer_tools_cpp.DPDSimulator.config_random_force_distribution)(self, ...)       | Configure the distribution of the random pair forces.                                                                                                                                                                        |
| [`config_restart_output`](#pylimer_tools_cpp.DPDSimulator.config_restart_output)(self, file[, output_every]) | Set when to output a restart file.                                                                                                                                                                                           |
| [`config_shift_one_at_a_time`](#pylimer_tools_cpp.DPDSimulator.config_shift_one_at_a_time)(self[, ...])           | Configure whether the two ends of a slip-spring are shifted in two separate moves (`True`) or in one combined move (`False`).                                                                                                |
| [`config_shift_possibility_empty`](#pylimer_tools_cpp.DPDSimulator.config_shift_possibility_empty)(self[, ...])       | Configure whether a slip-spring end on a chain end may be proposed to hop off the chain, i.e., to stay where it is.                                                                                                          |
| [`config_sigma`](#pylimer_tools_cpp.DPDSimulator.config_sigma)(self[, sigma])                       | Configure the force-field (pair-style) parameter sigma (and set gamma = 0.5 sigma^2).                                                                                                                                        |
| [`config_slip_spring_collapse_handling`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_collapse_handling)(self, ...)   | Configure how a shift move that would place both ends of a slip-spring on the same bead is treated.                                                                                                                          |
| [`config_slip_spring_crosslink_handling`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_crosslink_handling)(self, ...)  | Configure which beads of a network slip-springs stay away from.                                                                                                                                                              |
| [`config_slip_spring_ensemble`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_ensemble)(self, ensemble)       | Configure whether the number of slip-springs is fixed or fluctuates.                                                                                                                                                         |
| [`config_slip_spring_fugacity`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_fugacity)(self, fugacity)       | Configure the fugacity $z = e^{\nu / k_B T}$ of the slip-springs in the grand-canonical ensemble, with the chemical potential $\nu$.                                                                                         |
| [`config_slip_spring_hop_probability`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_hop_probability)(self[, ...])   | Configure the mobility $p_0 = k_B T \Delta t / (\zeta_s r_c^2)$ of the slip-springs in the grand-canonical ensemble.                                                                                                         |
| [`config_slip_spring_redundancy_handling`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_redundancy_handling)(self, ...) | Configure whether a slip-spring parallel to a covalent bond or to another slip-spring exerts a force.                                                                                                                        |
| [`config_slip_spring_relocation_acceptance`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_relocation_acceptance)(...)     | Configure the acceptance rule of the slip-spring relocation move.                                                                                                                                                            |
| [`config_slipspring_high_cutoff`](#pylimer_tools_cpp.DPDSimulator.config_slipspring_high_cutoff)(self[, cutoff])     | Configure the higher cut-off of how far a pair may be distanced for a slip-spring to be created.                                                                                                                             |
| [`config_slipspring_low_cutoff`](#pylimer_tools_cpp.DPDSimulator.config_slipspring_low_cutoff)(self[, cutoff])      | Configure the lower cut-off of how far a pair may be distanced for a slip-spring to be created.                                                                                                                              |
| [`config_spring_constant`](#pylimer_tools_cpp.DPDSimulator.config_spring_constant)(self[, k])                 | Configure the force-field (bond-style) parameter k, the spring constant.                                                                                                                                                     |
| [`config_step_output`](#pylimer_tools_cpp.DPDSimulator.config_step_output)(self, values)                  | Set which values to log.                                                                                                                                                                                                     |
| [`config_time_step`](#pylimer_tools_cpp.DPDSimulator.config_time_step)(self[, dt])                      | Configure the integration time step `dt` (must be finite and positive).                                                                                                                                                      |
| [`config_timestep`](#pylimer_tools_cpp.DPDSimulator.config_timestep)(self[, dt])                       | Configure the integration time step `dt` (must be finite and positive).                                                                                                                                                      |
| [`config_verlet_skin`](#pylimer_tools_cpp.DPDSimulator.config_verlet_skin)(self[, skin])                  | Configure the Verlet skin distance added to the pair cutoff.                                                                                                                                                                 |
| [`config_verlet_skin_mode`](#pylimer_tools_cpp.DPDSimulator.config_verlet_skin_mode)(self, mode)               | Configure whether the Verlet skin is chosen from the time step.                                                                                                                                                              |
| [`create_slip_springs`](#pylimer_tools_cpp.DPDSimulator.create_slip_springs)(self, num[, bond_type])       | Randomly add up to the specified number of slip-springs to eligible neighbours within the configured cut-offs.                                                                                                               |
| [`deform_box_immediately`](#pylimer_tools_cpp.DPDSimulator.deform_box_immediately)(self, new_box)             | Affinely deform the box and all coordinates at once, and re-evaluate the forces and the stress tensor.                                                                                                                       |
| [`get_a`](#pylimer_tools_cpp.DPDSimulator.get_a)(self)                                       | Get the repulsion parameter A used for atom-type pairs without an override.                                                                                                                                                  |
| [`get_backend`](#pylimer_tools_cpp.DPDSimulator.get_backend)(self)                                 | Get the configured compute backend.                                                                                                                                                                                          |
| [`get_bond_lengths`](#pylimer_tools_cpp.DPDSimulator.get_bond_lengths)(self)                            | Get the lengths of all bonds in the system.                                                                                                                                                                                  |
| [`get_bond_rest_length`](#pylimer_tools_cpp.DPDSimulator.get_bond_rest_length)(self)                        | Get the rest length of the covalent bond springs.                                                                                                                                                                            |
| [`get_coordinates`](#pylimer_tools_cpp.DPDSimulator.get_coordinates)(self)                             | Get the current particle coordinates.                                                                                                                                                                                        |
| [`get_current_time`](#pylimer_tools_cpp.DPDSimulator.get_current_time)(self[, current_step])            | Get the current accumulated simulation time.                                                                                                                                                                                 |
| [`get_current_timestep`](#pylimer_tools_cpp.DPDSimulator.get_current_timestep)(self)                        | Get the current timestep number.                                                                                                                                                                                             |
| [`get_dpd_gamma`](#pylimer_tools_cpp.DPDSimulator.get_dpd_gamma)(self)                               | Get the configured DPD dissipative friction coefficient gamma.                                                                                                                                                               |
| [`get_effective_backend`](#pylimer_tools_cpp.DPDSimulator.get_effective_backend)(self)                       | Get the effective compute backend after resolving `DPDBackend.AUTO`.                                                                                                                                                         |
| [`get_integrator`](#pylimer_tools_cpp.DPDSimulator.get_integrator)(self)                              | Get the time integration scheme.                                                                                                                                                                                             |
| [`get_metal_gpu_kernel_ms`](#pylimer_tools_cpp.DPDSimulator.get_metal_gpu_kernel_ms)(self)                     | Get accumulated Metal GPU kernel execution time in milliseconds.                                                                                                                                                             |
| [`get_metal_host_sync_ms`](#pylimer_tools_cpp.DPDSimulator.get_metal_host_sync_ms)(self)                      | Get accumulated Metal host synchronization time in milliseconds.                                                                                                                                                             |
| [`get_nr_of_atoms`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_atoms)(self)                             | Get the total number of atoms in the system.                                                                                                                                                                                 |
| [`get_nr_of_bonds`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_bonds)(self)                             | Get the number of regular bonds (excluding slip-springs).                                                                                                                                                                    |
| [`get_nr_of_bonds_to_form`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_bonds_to_form)(self)                     | Get the number of bonds that are configured to have to be formed.                                                                                                                                                            |
| [`get_nr_of_extra_atoms`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_extra_atoms)(self)                       | Get the number of extra atoms (always 0 for DPD simulations).                                                                                                                                                                |
| [`get_nr_of_extra_bonds`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_extra_bonds)(self)                       | Get the number of extra bonds (slip-springs).                                                                                                                                                                                |
| [`get_nr_of_slip_springs`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_slip_springs)(self)                      | Get the current number of slip-springs in the system.                                                                                                                                                                        |
| [`get_nr_of_steps_dpd`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_steps_dpd)(self)                         | Get the configured number of DPD steps per sequence.                                                                                                                                                                         |
| [`get_nr_of_steps_mc`](#pylimer_tools_cpp.DPDSimulator.get_nr_of_steps_mc)(self)                          | Get the configured number of Monte Carlo steps per sequence.                                                                                                                                                                 |
| [`get_num_omp_threads`](#pylimer_tools_cpp.DPDSimulator.get_num_omp_threads)(self)                         | Get the number of OpenMP threads used by the CPU backend.                                                                                                                                                                    |
| [`get_num_relocations`](#pylimer_tools_cpp.DPDSimulator.get_num_relocations)(self)                         | Get the number of accepted slip-spring relocation moves in the most recent MC sequence.                                                                                                                                      |
| [`get_num_shifts`](#pylimer_tools_cpp.DPDSimulator.get_num_shifts)(self)                              | Get the number of accepted slip-spring shift moves in the most recent MC sequence.                                                                                                                                           |
| [`get_pair_a`](#pylimer_tools_cpp.DPDSimulator.get_pair_a)(self, type_i, type_j)                  | Get the repulsion $a_{ij}$ between two atom types.                                                                                                                                                                           |
| [`get_pair_virial_contribution`](#pylimer_tools_cpp.DPDSimulator.get_pair_virial_contribution)(self)                | Get which pair forces enter the virial stress tensor and pressure.                                                                                                                                                           |
| [`get_print_timings`](#pylimer_tools_cpp.DPDSimulator.get_print_timings)(self)                           | Get whether [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation) prints timings.                                                                                                                                |
| [`get_random_force_distribution`](#pylimer_tools_cpp.DPDSimulator.get_random_force_distribution)(self)               | Get the distribution of the random pair forces.                                                                                                                                                                              |
| [`get_shift_one_at_a_time`](#pylimer_tools_cpp.DPDSimulator.get_shift_one_at_a_time)(self)                     | Get whether slip-springs are shifted one at a time.                                                                                                                                                                          |
| [`get_shift_possibility_empty`](#pylimer_tools_cpp.DPDSimulator.get_shift_possibility_empty)(self)                 | Get whether shifting to empty positions is allowed.                                                                                                                                                                          |
| [`get_sigma`](#pylimer_tools_cpp.DPDSimulator.get_sigma)(self)                                   | Get the configured DPD random force noise amplitude sigma.                                                                                                                                                                   |
| [`get_slip_spring_bond_type`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_bond_type)(self)                   | Get the bond type identifier used for slip-springs.                                                                                                                                                                          |
| [`get_slip_spring_collapse_handling`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_collapse_handling)(self)           | Get how collapsing slip-spring shift moves are treated.                                                                                                                                                                      |
| [`get_slip_spring_crosslink_handling`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_crosslink_handling)(self)          | Get which beads of a network slip-springs stay away from.                                                                                                                                                                    |
| [`get_slip_spring_ensemble`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_ensemble)(self)                    | Get whether the number of slip-springs is fixed or fluctuates.                                                                                                                                                               |
| [`get_slip_spring_fugacity`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_fugacity)(self)                    | Get the fugacity of the slip-springs in the grand-canonical ensemble.                                                                                                                                                        |
| [`get_slip_spring_hop_probability`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_hop_probability)(self)             | Get the mobility of the slip-springs in the grand-canonical ensemble.                                                                                                                                                        |
| [`get_slip_spring_redundancy_handling`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_redundancy_handling)(self)         | Get whether redundant slip-springs exert a force.                                                                                                                                                                            |
| [`get_slip_spring_relocation_acceptance`](#pylimer_tools_cpp.DPDSimulator.get_slip_spring_relocation_acceptance)(self)       | Get the acceptance rule of the slip-spring relocation move.                                                                                                                                                                  |
| [`get_spring_constant`](#pylimer_tools_cpp.DPDSimulator.get_spring_constant)(self)                         | Get the current spring constant value.                                                                                                                                                                                       |
| [`get_stress_tensor`](#pylimer_tools_cpp.DPDSimulator.get_stress_tensor)(self)                           | Get the current stress tensor, as pressure tensor $\mathbf{P} = -\boldsymbol{\sigma}$.                                                                                                                                       |
| [`get_target_kbt`](#pylimer_tools_cpp.DPDSimulator.get_target_kbt)(self)                              | Get the target thermal energy $k_B T = \sigma^2 / (2 \gamma)$ configured on the DPD thermostat, at which the slip-spring Monte Carlo moves are sampled in [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation). |
| [`get_temperature`](#pylimer_tools_cpp.DPDSimulator.get_temperature)(self)                             | Get the current system temperature.                                                                                                                                                                                          |
| [`get_timestep`](#pylimer_tools_cpp.DPDSimulator.get_timestep)(self)                                | Get the timestep used in the simulation.                                                                                                                                                                                     |
| [`get_universe`](#pylimer_tools_cpp.DPDSimulator.get_universe)(self[, with_slipsprings])            | Get a universe instance from the current coordinates (and connectivity).                                                                                                                                                     |
| [`get_velocities`](#pylimer_tools_cpp.DPDSimulator.get_velocities)(self)                              | Get the current particle velocities.                                                                                                                                                                                         |
| [`get_verlet_rebuild_count`](#pylimer_tools_cpp.DPDSimulator.get_verlet_rebuild_count)(self)                    | Get the number of Verlet neighbour list rebuilds performed so far.                                                                                                                                                           |
| [`get_verlet_skin`](#pylimer_tools_cpp.DPDSimulator.get_verlet_skin)(self)                             | Get the configured Verlet skin distance.                                                                                                                                                                                     |
| [`get_verlet_skin_mode`](#pylimer_tools_cpp.DPDSimulator.get_verlet_skin_mode)(self)                        | Get how the Verlet skin distance is chosen.                                                                                                                                                                                  |
| [`get_volume`](#pylimer_tools_cpp.DPDSimulator.get_volume)(self)                                  | Get the current system volume.                                                                                                                                                                                               |
| [`is_metal_available`](#pylimer_tools_cpp.DPDSimulator.is_metal_available)()                              | Check whether the Metal GPU DPD backend is available on this system.                                                                                                                                                         |
| [`read_restart_file`](#pylimer_tools_cpp.DPDSimulator.read_restart_file)(file)                           | Read a restart file in order to continue a simulation.                                                                                                                                                                       |
| [`refresh_current_state`](#pylimer_tools_cpp.DPDSimulator.refresh_current_state)(self)                       | Re-evaluate the forces and the stress tensor for the current coordinates.                                                                                                                                                    |
| [`relocate_slip_springs`](#pylimer_tools_cpp.DPDSimulator.relocate_slip_springs)(self[, kbt])                | Perform one sweep of Monte Carlo slip-spring chain-end relocation moves.                                                                                                                                                     |
| [`reseed_randomness`](#pylimer_tools_cpp.DPDSimulator.reseed_randomness)(self, seed)                     | Restart all random number generators from a new seed.                                                                                                                                                                        |
| [`reset_metal_profile_timings`](#pylimer_tools_cpp.DPDSimulator.reset_metal_profile_timings)(self)                 | Reset accumulated Metal GPU profiling timings.                                                                                                                                                                               |
| [`run_simulation`](#pylimer_tools_cpp.DPDSimulator.run_simulation)(self, n_steps[, dt, with_MC])      | Run the simulation for a number of steps.                                                                                                                                                                                    |
| [`run_slip_spring_kinetics`](#pylimer_tools_cpp.DPDSimulator.run_slip_spring_kinetics)(self[, num_steps, kbt])  | Perform steps of the grand-canonical slip-spring kinetics at fixed bead positions: hops of all ends, then destruction, then creation of slip-springs at the chain ends.                                                      |
| [`set_num_omp_threads`](#pylimer_tools_cpp.DPDSimulator.set_num_omp_threads)(self, num_threads)            | Set the number of OpenMP threads for the CPU backend.                                                                                                                                                                        |
| [`shift_slip_springs`](#pylimer_tools_cpp.DPDSimulator.shift_slip_springs)(self[, kbt])                   | Perform one sweep of Monte Carlo slip-spring shift moves along polymer chains.                                                                                                                                               |
| [`start_measuring_msd_for_atoms`](#pylimer_tools_cpp.DPDSimulator.start_measuring_msd_for_atoms)(self, atom_ids)     | Set a new origin for measuring the mean square displacement for a specified set of atoms                                                                                                                                     |
| [`validate_neighbour_list`](#pylimer_tools_cpp.DPDSimulator.validate_neighbour_list)(self, cutoff)             | Validate the neighbor list consistency for debugging purposes.                                                                                                                                                               |
| [`validate_state`](#pylimer_tools_cpp.DPDSimulator.validate_state)(self)                              | Validate the current simulation state for debugging purposes.                                                                                                                                                                |
| [`write_restart_file`](#pylimer_tools_cpp.DPDSimulator.write_restart_file)(self, file)                    | Explicitly force the writing of a restart file, now!                                                                                                                                                                         |

### Methods Documentation

#### assume_box_large_enough(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), assume: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether to assume minimum-image PBC is sufficient for all bonds.

If your bonds could exceed half the box length, keep this `False` (default) so per-bond periodic box offsets are tracked.
Set to `True` to apply minimum-image PBC on every bond evaluation.

#### assumes_box_large_enough(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Return `True` if minimum-image PBC is assumed sufficient for bonds, `False` if per-bond periodic box offsets are tracked.

#### clear_pair_a(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove all per-type repulsion overrides, so that A applies to all pairs again.

#### config_a(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), A: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 25.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the force-field (pair-style) parameter A.

This is the repulsion between all atom-type pairs without an override
from [`config_pair_a()`](#pylimer_tools_cpp.DPDSimulator.config_pair_a).

#### config_allow_relocation_in_network(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), allow_relocation_in_network: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether a relocation step may happen when a slip-spring has ended at a crosslink.

If enabled, beads next to a crosslink act like chain ends: slip-springs on them may
relocate, and may be relocated to them. Crosslinks are all beads that slip-springs
cannot move to, see [`config_slip_spring_crosslink_handling()`](#pylimer_tools_cpp.DPDSimulator.config_slip_spring_crosslink_handling).

* **Parameters:**
  **allow_relocation_in_network** – Whether to allow relocation in the network or not.

#### config_assume_box_large_enough(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), assume: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether to assume minimum-image PBC is sufficient for all bonds.

If your bonds could exceed half the box length, keep this `False` (default) so per-bond periodic box offsets are tracked.
Set to `True` to apply minimum-image PBC on every bond evaluation.

#### config_auto_correlator_output(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), values: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[pylimer_tools_cpp.OutputConfiguration](pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration)], num_corr_in: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 32, p: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 16, m: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set which values to compute multiple-tau autocorrelation for.
If you use this, you should cite Ramírez *et al.* [[RamirezSVL10](../acknowledgements.html.md#id4)].

* **Parameters:**
  * **values** – a list of OutputConfiguration structs
  * **num_corr_in** – Maximum number of correlation levels (cascaded coarse-graining blocks)
  * **p** – Number of storage slots per correlation level
  * **m** – Coarse-graining / decimation factor between consecutive levels

#### config_average_output(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), values: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[pylimer_tools_cpp.OutputConfiguration](pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set which values to compute averages for.

* **Parameters:**
  **values** – A list of OutputConfiguration structs specifying what to average

#### config_backend(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), backend: [pylimer_tools_cpp.DPDBackend](pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the compute backend for DPD force evaluation and integration.

* **Parameters:**
  **backend** – Compute backend (`DPDBackend.CPU`, `DPDBackend.METAL`, or `DPDBackend.AUTO`)

#### config_bond_formation(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), num_bonds_to_form: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), max_bonds_per_atom_type: [collections.abc.Mapping](https://docs.python.org/3/library/collections.abc.html#collections.abc.Mapping)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], bond_formation_dist: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.1, attempt_bond_formation_every: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 10, atom_type_form_from: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, atom_type_form_to: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, allow_intramolecular: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure how to do bond formation during the run.

* **Parameters:**
  * **num_bonds_to_form** – The nr of bonds to form in total. Use 0 to stop bond formation.
  * **max_bonds_per_atom_type** – The nr of bonds each atom type may have at most (e.g., 2 for strand atoms, 4 for a tertiary crosslinker).
    Must not be below the current nr of bonds, unless `num_bonds_to_form` is 0.
  * **bond_formation_dist** – The maximum distance allowed to form bonds
  * **attempt_bond_formation_every** – attempt to form bonds every this many steps during the simulation run
  * **atom_type_form_from** – The atom type to start forming bonds from.
  * **atom_type_form_to** – The atom type to start forming bonds to.
  * **allow_intramolecular** – Whether bonds may form between two atoms that
    belonged to the same molecule (connected component of the bonds) when
    the simulator was constructed. Set to `False` to only link different
    chains, as in Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)].

#### config_bond_rest_length(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), rest_length: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the rest length $r_0$ of the covalent bond springs,
$U = \frac{k}{2} (|\mathbf{r}| - r_0)^2$.

A finite rest length together with stiff bonds and a strong repulsion
prevents chain crossing (Nikunen *et al.* [[NVK07](../acknowledgements.html.md#id27)]).
Slip-springs always keep a zero rest length.

* **Parameters:**
  **rest_length** – Rest length (`0` by default)

#### config_box_deformation(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), target_box: [pylimer_tools_cpp.Box](pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure where to (incrementally) deform the box to during the next simulation run.

#### config_gamma(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), gamma: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4.5) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the DPD dissipative friction parameter gamma independently of sigma.

#### config_integrator(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), integrator: [pylimer_tools_cpp.DPDIntegrator](pylimer_tools_cpp.DPDIntegrator.html.md#pylimer_tools_cpp.DPDIntegrator) = <DPDIntegrator.GROOT_WARREN: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the time integration scheme.

[`DPDIntegrator.DPD_VV`](pylimer_tools_cpp.DPDIntegrator.html.md#pylimer_tools_cpp.DPDIntegrator.DPD_VV) updates positions and velocities like
[`DPDIntegrator.GROOT_WARREN`](pylimer_tools_cpp.DPDIntegrator.html.md#pylimer_tools_cpp.DPDIntegrator.GROOT_WARREN) with $\lambda = 1/2$, and then evaluates the
dissipative forces again, with the new velocities. This costs a second pass over all
pairs, without random numbers. [`config_lambda()`](#pylimer_tools_cpp.DPDSimulator.config_lambda) has no effect on it. It is not
available on the Metal backend; [`DPDBackend.AUTO`](pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend.AUTO) selects the CPU instead.

* **Parameters:**
  **integrator** – [`DPDIntegrator.GROOT_WARREN`](pylimer_tools_cpp.DPDIntegrator.html.md#pylimer_tools_cpp.DPDIntegrator.GROOT_WARREN) (default) or
  [`DPDIntegrator.DPD_VV`](pylimer_tools_cpp.DPDIntegrator.html.md#pylimer_tools_cpp.DPDIntegrator.DPD_VV) (Nikunen *et al.* [[NVK07](../acknowledgements.html.md#id27)])

#### config_lambda(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), l: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.65) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the modified velocity verlet integration parameter lambda.

* **Parameters:**
  **l** – Fraction of the time step for which the velocities entering the
  dissipative forces are extrapolated, within `[0, 1]`

#### config_num_steps_dpd(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), num_steps: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 500) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the number of steps to do in one DPD sequence.

With `with_MC=True`, an MC sequence runs whenever the global step
([`get_current_timestep()`](#pylimer_tools_cpp.DPDSimulator.get_current_timestep)) is a multiple of this number, so that
splitting a run into several [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation) calls keeps the ratio.

* **Parameters:**
  **num_steps** – Number of DPD steps per sequence

#### config_num_steps_mc(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), num_steps: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 500) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the number of steps to do in one MC sequence.

* **Parameters:**
  **num_steps** – Number of Monte Carlo steps per sequence

#### config_pair_a(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), type_i: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), type_j: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), a_ij: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the repulsion $a_{ij}$ between two atom types.

The value is symmetric in the two types and overrides A for this pair,
e.g. to map a Flory–Huggins parameter at $\rho = 3$ via
$a_{ij} \approx a_{ii} + 3.50 \chi_{ij}$ for single beads, or
$a_{ij} \approx a_{ii} + 3.27 \chi_{ij}$ for chains
(Groot and Warren [[GW97](../acknowledgements.html.md#id26)]).

* **Parameters:**
  * **type_i** – First atom type
  * **type_j** – Second atom type
  * **a_ij** – Repulsion strength between the two types

#### config_pair_virial_contribution(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), contribution: [pylimer_tools_cpp.PairVirialContribution](pylimer_tools_cpp.PairVirialContribution.html.md#pylimer_tools_cpp.PairVirialContribution) = <PairVirialContribution.ALL_PAIR_FORCES: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure which pair forces enter the virial stress tensor and pressure.

* **Parameters:**
  **contribution** – [`PairVirialContribution.ALL_PAIR_FORCES`](pylimer_tools_cpp.PairVirialContribution.html.md#pylimer_tools_cpp.PairVirialContribution.ALL_PAIR_FORCES) (default) or
  [`PairVirialContribution.CONSERVATIVE_ONLY`](pylimer_tools_cpp.PairVirialContribution.html.md#pylimer_tools_cpp.PairVirialContribution.CONSERVATIVE_ONLY), as used for the
  equation of state by Groot and Warren [[GW97](../acknowledgements.html.md#id26)]

#### config_print_timings(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), enable: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation) prints how much time was spent in
each part of the simulation to the standard output (off by default).

* **Parameters:**
  **enable** – Whether to print the timings

#### config_random_force_distribution(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), distribution: [pylimer_tools_cpp.RandomForceDistribution](pylimer_tools_cpp.RandomForceDistribution.html.md#pylimer_tools_cpp.RandomForceDistribution) = <RandomForceDistribution.UNIFORM: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the distribution of the random pair forces.

Gaussian random numbers are not available on the Metal backend.

* **Parameters:**
  **distribution** – [`RandomForceDistribution.UNIFORM`](pylimer_tools_cpp.RandomForceDistribution.html.md#pylimer_tools_cpp.RandomForceDistribution.UNIFORM) (default,
  Groot and Warren [[GW97](../acknowledgements.html.md#id26)]) or [`RandomForceDistribution.GAUSSIAN`](pylimer_tools_cpp.RandomForceDistribution.html.md#pylimer_tools_cpp.RandomForceDistribution.GAUSSIAN)
  (Nikunen *et al.* [[NVK07](../acknowledgements.html.md#id27)])

#### config_restart_output(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), file: [str](https://docs.python.org/3/builtins/stdtypes.html#str), output_every: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 50000) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set when to output a restart file.

#### NOTE
The filename determines the type of serialization:
.json, .xml are supported; other file endings will lead to binary serialization (fastest!).

#### CAUTION
This method may not be backwards- nor forward-compatible.
Use the same version of pylimer-tools if you want to be sure that things work.

* **Parameters:**
  * **file** – The file path to the restart file to write
  * **output_every** – How often to write the restart file (default: 50000). Use 0 to stop writing it.

#### config_shift_one_at_a_time(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), shift_one_at_a_time: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether the two ends of a slip-spring are shifted in two
separate moves (`True`) or in one combined move (`False`).

A combined move changes the sum of the two bead indices by 0 or 2, i.e., shifts
alone never change whether it is even or odd.

#### config_shift_possibility_empty(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), shift_possibility_empty: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether a slip-spring end on a chain end may be proposed to
hop off the chain, i.e., to stay where it is.

With `True`, a hop to a given neighbour is proposed with probability 1/2 from every
bead. With `False`, an end on a chain end is always proposed to move inwards; the
acceptance is corrected for the resulting asymmetry.

#### config_sigma(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), sigma: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the force-field (pair-style) parameter sigma (and set gamma = 0.5 sigma^2).

`0` switches the thermostat off, see [`get_target_kbt()`](#pylimer_tools_cpp.DPDSimulator.get_target_kbt).

#### config_slip_spring_collapse_handling(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), handling: [pylimer_tools_cpp.SlipSpringCollapseHandling](pylimer_tools_cpp.SlipSpringCollapseHandling.html.md#pylimer_tools_cpp.SlipSpringCollapseHandling) = <SlipSpringCollapseHandling.RELOCATE_RANDOMLY: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure how a shift move that would place both ends of a slip-spring
on the same bead is treated.

* **Parameters:**
  **handling** – [`SlipSpringCollapseHandling.RELOCATE_RANDOMLY`](pylimer_tools_cpp.SlipSpringCollapseHandling.html.md#pylimer_tools_cpp.SlipSpringCollapseHandling.RELOCATE_RANDOMLY) (default,
  Langeloth *et al.* [[LMBohmMullerPlathe13](../acknowledgements.html.md#id11)]) or [`SlipSpringCollapseHandling.REJECT`](pylimer_tools_cpp.SlipSpringCollapseHandling.html.md#pylimer_tools_cpp.SlipSpringCollapseHandling.REJECT)
  (Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)])

#### config_slip_spring_crosslink_handling(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), handling: [pylimer_tools_cpp.SlipSpringCrosslinkHandling](pylimer_tools_cpp.SlipSpringCrosslinkHandling.html.md#pylimer_tools_cpp.SlipSpringCrosslinkHandling) = <SlipSpringCrosslinkHandling.EXCLUDE_BRANCH_POINTS: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure which beads of a network slip-springs stay away from.

By default, these are beads of the crosslinker type and beads with more than two
bonds. A chain end that was linked to another chain has two bonds only, i.e.,
slip-springs may sit on it, and even pass to the other chain.
`EXCLUDE_CROSSLINKED_BEADS` prevents both for all bonds formed since the
simulator was constructed. A slip-spring that is on a bead when it is crosslinked
can leave along the original chain, but not return.

* **Parameters:**
  **handling** – [`SlipSpringCrosslinkHandling.EXCLUDE_BRANCH_POINTS`](pylimer_tools_cpp.SlipSpringCrosslinkHandling.html.md#pylimer_tools_cpp.SlipSpringCrosslinkHandling.EXCLUDE_BRANCH_POINTS) (default)
  or [`SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS`](pylimer_tools_cpp.SlipSpringCrosslinkHandling.html.md#pylimer_tools_cpp.SlipSpringCrosslinkHandling.EXCLUDE_CROSSLINKED_BEADS)
  (Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)])

#### config_slip_spring_ensemble(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), ensemble: [pylimer_tools_cpp.SlipSpringEnsemble](pylimer_tools_cpp.SlipSpringEnsemble.html.md#pylimer_tools_cpp.SlipSpringEnsemble) = <SlipSpringEnsemble.CANONICAL: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether the number of slip-springs is fixed or fluctuates.

In the grand-canonical ensemble (Masubuchi *et al.* [[MLBohm+16](../acknowledgements.html.md#id28)]), an MC sequence of
`run_simulation(..., with_MC=True)` consists of [`config_num_steps_mc()`](#pylimer_tools_cpp.DPDSimulator.config_num_steps_mc) steps of
[`run_slip_spring_kinetics()`](#pylimer_tools_cpp.DPDSimulator.run_slip_spring_kinetics). Use `config_num_steps_dpd(1)` and
`config_num_steps_mc(1)` for one step of the kinetics per DPD step.
Slip-springs are created up to a length of [`config_slipspring_high_cutoff()`](#pylimer_tools_cpp.DPDSimulator.config_slipspring_high_cutoff).
The low cut-off and the options for relocation, shifts and collapse are not used.
[`get_num_shifts()`](#pylimer_tools_cpp.DPDSimulator.get_num_shifts) then counts the hops, and [`get_num_relocations()`](#pylimer_tools_cpp.DPDSimulator.get_num_relocations) the
created slip-springs of the last MC sequence.

* **Parameters:**
  **ensemble** – [`SlipSpringEnsemble.CANONICAL`](pylimer_tools_cpp.SlipSpringEnsemble.html.md#pylimer_tools_cpp.SlipSpringEnsemble.CANONICAL) (default) or
  [`SlipSpringEnsemble.GRAND_CANONICAL`](pylimer_tools_cpp.SlipSpringEnsemble.html.md#pylimer_tools_cpp.SlipSpringEnsemble.GRAND_CANONICAL)

#### config_slip_spring_fugacity(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), fugacity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the fugacity $z = e^{\nu / k_B T}$ of the slip-springs in the
grand-canonical ensemble, with the chemical potential $\nu$.

The mean number of slip-springs is proportional to it, if their effect on the
bead positions is negligible. The default `0` creates none.

* **Parameters:**
  **fugacity** – The fugacity (must be `>= 0`)

#### config_slip_spring_hop_probability(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), probability: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.06) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the mobility $p_0 = k_B T \Delta t / (\zeta_s r_c^2)$ of the
slip-springs in the grand-canonical ensemble.

Within one step of the kinetics, an end hops to a given neighbour with the probability
$p_0 (1 - \tanh(\Delta U / 2 k_B T))$, i.e., $p_0$ if the energy does not
change. Creation and destruction at the chain ends scale with $p_0$, too, so that
it does not affect the equilibrium.

* **Parameters:**
  **probability** – The probability $p_0$, within `(0, 0.25]`

#### config_slip_spring_redundancy_handling(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), handling: [pylimer_tools_cpp.SlipSpringRedundancyHandling](pylimer_tools_cpp.SlipSpringRedundancyHandling.html.md#pylimer_tools_cpp.SlipSpringRedundancyHandling) = <SlipSpringRedundancyHandling.NO_FORCE: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether a slip-spring parallel to a covalent bond or to another
slip-spring exerts a force.

The Monte Carlo moves use the energy of the slip-spring in either case, i.e.,
only with `FULL_FORCE` do beads and slip-springs sample the same energy.

* **Parameters:**
  **handling** – [`SlipSpringRedundancyHandling.NO_FORCE`](pylimer_tools_cpp.SlipSpringRedundancyHandling.html.md#pylimer_tools_cpp.SlipSpringRedundancyHandling.NO_FORCE) (default,
  Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)]) or
  [`SlipSpringRedundancyHandling.FULL_FORCE`](pylimer_tools_cpp.SlipSpringRedundancyHandling.html.md#pylimer_tools_cpp.SlipSpringRedundancyHandling.FULL_FORCE)
  (Langeloth *et al.* [[LMBohmMullerPlathe13](../acknowledgements.html.md#id11)], Masubuchi *et al.* [[MLBohm+16](../acknowledgements.html.md#id28)])

#### config_slip_spring_relocation_acceptance(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), acceptance: [pylimer_tools_cpp.SlipSpringRelocationAcceptance](pylimer_tools_cpp.SlipSpringRelocationAcceptance.html.md#pylimer_tools_cpp.SlipSpringRelocationAcceptance) = <SlipSpringRelocationAcceptance.METROPOLIS_HASTINGS: 0>) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the acceptance rule of the slip-spring relocation move.

See [Reproducing Published DPD Procedures](../dpd_reference_procedures.html.md#dpd-reference-procedures) for its derivation.

* **Parameters:**
  **acceptance** – [`SlipSpringRelocationAcceptance.METROPOLIS_HASTINGS`](pylimer_tools_cpp.SlipSpringRelocationAcceptance.html.md#pylimer_tools_cpp.SlipSpringRelocationAcceptance.METROPOLIS_HASTINGS) (default),
  or [`SlipSpringRelocationAcceptance.METROPOLIS`](pylimer_tools_cpp.SlipSpringRelocationAcceptance.html.md#pylimer_tools_cpp.SlipSpringRelocationAcceptance.METROPOLIS) to follow
  Langeloth *et al.* [[LMBohmMullerPlathe13](../acknowledgements.html.md#id11)] and Schneider *et al.* [[SFKarimiVarzanehMullerPlathe21](../acknowledgements.html.md#id10)] literally

#### config_slipspring_high_cutoff(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the higher cut-off of how far a pair may be distanced for a slip-spring to be created.

#### config_slipspring_low_cutoff(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.5) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the lower cut-off of how far a pair may be distanced for a slip-spring to be created.

#### config_spring_constant(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), k: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the force-field (bond-style) parameter k, the spring constant.

* **Parameters:**
  **k** – Spring constant (must be finite and non-negative)

#### config_step_output(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), values: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[pylimer_tools_cpp.OutputConfiguration](pylimer_tools_cpp.OutputConfiguration.html.md#pylimer_tools_cpp.OutputConfiguration)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set which values to log.

* **Parameters:**
  **values** – a list of OutputConfiguration structs

#### config_time_step(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), dt: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.06) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the integration time step `dt` (must be finite and positive).

* **Parameters:**
  **dt** – Simulation time step

#### config_timestep(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), dt: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.06) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the integration time step `dt` (must be finite and positive).

* **Parameters:**
  **dt** – Simulation time step

#### config_verlet_skin(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), skin: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.4) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure the Verlet skin distance added to the pair cutoff.

Set to `0.0` to disable Verlet pair caching and evaluate the
half-shell directly every step. Use [`config_verlet_skin_mode()`](#pylimer_tools_cpp.DPDSimulator.config_verlet_skin_mode)
to return to the automatic choice.

* **Parameters:**
  **skin** – Non-negative finite skin distance (default: `0.4`)

#### config_verlet_skin_mode(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), mode: [pylimer_tools_cpp.VerletSkinMode](pylimer_tools_cpp.VerletSkinMode.html.md#pylimer_tools_cpp.VerletSkinMode)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure whether the Verlet skin is chosen from the time step.

* **Parameters:**
  **mode** – [`VerletSkinMode.AUTO`](pylimer_tools_cpp.VerletSkinMode.html.md#pylimer_tools_cpp.VerletSkinMode.AUTO) (the default of the simulator), or
  [`VerletSkinMode.FIXED`](pylimer_tools_cpp.VerletSkinMode.html.md#pylimer_tools_cpp.VerletSkinMode.FIXED) for the last skin passed to [`config_verlet_skin()`](#pylimer_tools_cpp.DPDSimulator.config_verlet_skin)

#### create_slip_springs(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), num: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), bond_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0) → [int](https://docs.python.org/3/builtins/functions.html#int)

Randomly add up to the specified number of slip-springs to eligible neighbours within the configured cut-offs.

* **Parameters:**
  * **num** – Maximum number of slip-springs to create
  * **bond_type** – Bond type for created slip-springs (`0` inherits `slipspring_bond_type`)
* **Returns:**
  Number of slip-springs actually created

#### deform_box_immediately(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), new_box: [pylimer_tools_cpp.Box](pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Affinely deform the box and all coordinates at once, and re-evaluate the forces and the stress tensor.

* **Parameters:**
  **new_box** – The box to deform to

#### get_a(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the repulsion parameter A used for atom-type pairs without an override.

#### get_backend(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.DPDBackend](pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend)

Get the configured compute backend.

* **Returns:**
  Configured [`DPDBackend`](pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend)

#### get_bond_lengths(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Get the lengths of all bonds in the system.

* **Returns:**
  Vector containing the length of each bond

#### get_bond_rest_length(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the rest length of the covalent bond springs.

#### get_coordinates(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Get the current particle coordinates.

* **Returns:**
  Vector of particle coordinates (x1,y1,z1,x2,y2,z2,…)

#### get_current_time(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), current_step: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the current accumulated simulation time.

* **Parameters:**
  **current_step** – Unused step parameter (for OutputSupportingSimulation interface compatibility)
* **Returns:**
  Current simulation time

#### get_current_timestep(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the current timestep number.

* **Returns:**
  The current timestep index

#### get_dpd_gamma(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the configured DPD dissipative friction coefficient gamma.

#### get_effective_backend(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.DPDBackend](pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend)

Get the effective compute backend after resolving `DPDBackend.AUTO`.

* **Returns:**
  Resolved [`DPDBackend`](pylimer_tools_cpp.DPDBackend.html.md#pylimer_tools_cpp.DPDBackend) (`CPU` or `METAL`)

#### get_integrator(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.DPDIntegrator](pylimer_tools_cpp.DPDIntegrator.html.md#pylimer_tools_cpp.DPDIntegrator)

Get the time integration scheme.

#### get_metal_gpu_kernel_ms(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get accumulated Metal GPU kernel execution time in milliseconds.

#### get_metal_host_sync_ms(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get accumulated Metal host synchronization time in milliseconds.

#### get_nr_of_atoms(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the total number of atoms in the system.

* **Returns:**
  Total number of atoms

#### get_nr_of_bonds(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of regular bonds (excluding slip-springs).

* **Returns:**
  Number of regular bonds

#### get_nr_of_bonds_to_form(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of bonds that are configured to have to be formed.

#### get_nr_of_extra_atoms(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of extra atoms (always 0 for DPD simulations).

* **Returns:**
  Number of extra atoms

#### get_nr_of_extra_bonds(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of extra bonds (slip-springs).

* **Returns:**
  Number of slip-springs

#### get_nr_of_slip_springs(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the current number of slip-springs in the system.

* **Returns:**
  Number of slip-springs

#### get_nr_of_steps_dpd(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the configured number of DPD steps per sequence.

* **Returns:**
  Number of DPD steps

#### get_nr_of_steps_mc(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the configured number of Monte Carlo steps per sequence.

* **Returns:**
  Number of MC steps

#### get_num_omp_threads(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of OpenMP threads used by the CPU backend.

#### get_num_relocations(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of accepted slip-spring relocation moves in the most recent MC sequence.

#### get_num_shifts(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of accepted slip-spring shift moves in the most recent MC sequence.

#### get_pair_a(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), type_i: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), type_j: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the repulsion $a_{ij}$ between two atom types.

#### get_pair_virial_contribution(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.PairVirialContribution](pylimer_tools_cpp.PairVirialContribution.html.md#pylimer_tools_cpp.PairVirialContribution)

Get which pair forces enter the virial stress tensor and pressure.

#### get_print_timings(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Get whether [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation) prints timings.

#### get_random_force_distribution(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.RandomForceDistribution](pylimer_tools_cpp.RandomForceDistribution.html.md#pylimer_tools_cpp.RandomForceDistribution)

Get the distribution of the random pair forces.

#### get_shift_one_at_a_time(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Get whether slip-springs are shifted one at a time.

* **Returns:**
  True if shifting one at a time, False otherwise

#### get_shift_possibility_empty(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Get whether shifting to empty positions is allowed.

* **Returns:**
  True if shifting to empty positions is allowed

#### get_sigma(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the configured DPD random force noise amplitude sigma.

#### get_slip_spring_bond_type(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the bond type identifier used for slip-springs.

* **Returns:**
  Bond type for slip-springs

#### get_slip_spring_collapse_handling(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.SlipSpringCollapseHandling](pylimer_tools_cpp.SlipSpringCollapseHandling.html.md#pylimer_tools_cpp.SlipSpringCollapseHandling)

Get how collapsing slip-spring shift moves are treated.

#### get_slip_spring_crosslink_handling(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.SlipSpringCrosslinkHandling](pylimer_tools_cpp.SlipSpringCrosslinkHandling.html.md#pylimer_tools_cpp.SlipSpringCrosslinkHandling)

Get which beads of a network slip-springs stay away from.

#### get_slip_spring_ensemble(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.SlipSpringEnsemble](pylimer_tools_cpp.SlipSpringEnsemble.html.md#pylimer_tools_cpp.SlipSpringEnsemble)

Get whether the number of slip-springs is fixed or fluctuates.

#### get_slip_spring_fugacity(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the fugacity of the slip-springs in the grand-canonical ensemble.

#### get_slip_spring_hop_probability(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the mobility of the slip-springs in the grand-canonical ensemble.

#### get_slip_spring_redundancy_handling(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.SlipSpringRedundancyHandling](pylimer_tools_cpp.SlipSpringRedundancyHandling.html.md#pylimer_tools_cpp.SlipSpringRedundancyHandling)

Get whether redundant slip-springs exert a force.

#### get_slip_spring_relocation_acceptance(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.SlipSpringRelocationAcceptance](pylimer_tools_cpp.SlipSpringRelocationAcceptance.html.md#pylimer_tools_cpp.SlipSpringRelocationAcceptance)

Get the acceptance rule of the slip-spring relocation move.

#### get_spring_constant(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the current spring constant value.

* **Returns:**
  The current spring constant for bond interactions

#### get_stress_tensor(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 3]']

Get the current stress tensor, as pressure tensor
$\mathbf{P} = -\boldsymbol{\sigma}$.

It is positive in compression, i.e., has the opposite sign of the Cauchy stress
returned by [`MEHPSimulator`](pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator). The pressure is a third of its trace.

* **Returns:**
  3x3 pressure tensor matrix

#### get_target_kbt(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the target thermal energy $k_B T = \sigma^2 / (2 \gamma)$ configured on the DPD thermostat,
at which the slip-spring Monte Carlo moves are sampled in [`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation).

Without thermostat ($\sigma = \gamma = 0$), this is the current kinetic temperature.

* **Returns:**
  Target thermal energy $k_B T$

#### get_temperature(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the current system temperature.

* **Returns:**
  The current temperature of the system

#### get_timestep(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the timestep used in the simulation.

* **Returns:**
  The simulation timestep value

#### get_universe(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), with_slipsprings: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)

Get a universe instance from the current coordinates (and connectivity).

* **Parameters:**
  **with_slipsprings** – Whether to include slip-springs in the returned universe (default: True)

#### get_velocities(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 1]']

Get the current particle velocities.

* **Returns:**
  Vector of particle velocities (vx1,vy1,vz1,vx2,vy2,vz2,…)

#### get_verlet_rebuild_count(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of Verlet neighbour list rebuilds performed so far.

#### get_verlet_skin(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the configured Verlet skin distance.

#### get_verlet_skin_mode(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [pylimer_tools_cpp.VerletSkinMode](pylimer_tools_cpp.VerletSkinMode.html.md#pylimer_tools_cpp.VerletSkinMode)

Get how the Verlet skin distance is chosen.

#### get_volume(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the current system volume.

* **Returns:**
  Current simulation box volume

#### *static* is_metal_available() → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether the Metal GPU DPD backend is available on this system.

* **Returns:**
  `True` if Metal GPU acceleration is available

#### *static* read_restart_file(file: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)

Read a restart file in order to continue a simulation.

* **Parameters:**
  **file** – The file path to the restart file to read

#### refresh_current_state(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Re-evaluate the forces and the stress tensor for the current coordinates.

[`run_simulation()`](#pylimer_tools_cpp.DPDSimulator.run_simulation) does this by itself if force-field parameters changed.
Call it to read the stress tensor with the new parameters before running.

#### relocate_slip_springs(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), kbt: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [int](https://docs.python.org/3/builtins/functions.html#int)

Perform one sweep of Monte Carlo slip-spring chain-end relocation moves.

* **Parameters:**
  **kbt** – Thermal energy scale $k_B T$ for Metropolis acceptance (must be `>= 0`)
* **Returns:**
  Number of accepted relocation moves

#### reseed_randomness(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Restart all random number generators from a new seed.

* **Parameters:**
  **seed** – The seed (an empty string for a random one)

#### reset_metal_profile_timings(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Reset accumulated Metal GPU profiling timings.

#### run_simulation(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), n_steps: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), dt: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) | [None](https://docs.python.org/3/builtins/constants.html#None) = None, with_MC: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Run the simulation for a number of steps.

The run continues from the current state. Unless a box deformation is pending,
splitting it into several calls does not change its result. The forces are re-evaluated first if
force-field parameters changed since the last evaluation.

Other Python threads can run in the meantime, but must not use this simulator.
Signals, e.g. Ctrl+C, interrupt the run after the current step; the simulator
is left in a valid state, from which the run can be continued.

* **Parameters:**
  * **n_steps** – Number of DPD time steps to do
  * **dt** – Time step, as in [`config_time_step()`](#pylimer_tools_cpp.DPDSimulator.config_time_step) (`None`: keep the configured one)
  * **with_MC** – Whether to do a Monte Carlo sequence of slip-spring moves every
    [`config_num_steps_dpd()`](#pylimer_tools_cpp.DPDSimulator.config_num_steps_dpd) steps

#### run_slip_spring_kinetics(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), num_steps: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, kbt: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [int](https://docs.python.org/3/builtins/functions.html#int)

Perform steps of the grand-canonical slip-spring kinetics at fixed bead positions:
hops of all ends, then destruction, then creation of slip-springs at the chain ends.

* **Parameters:**
  * **num_steps** – Number of steps
  * **kbt** – Thermal energy scale $k_B T$ (must be `>= 0`)
* **Returns:**
  Number of hops

#### set_num_omp_threads(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), num_threads: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the number of OpenMP threads for the CPU backend.

Each thread has its own random number stream. Runs with the same seed are
reproducible for a fixed number of threads, but differ between numbers of threads.

* **Parameters:**
  **num_threads** – Number of threads (by default, OpenMP decides)

#### shift_slip_springs(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), kbt: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [int](https://docs.python.org/3/builtins/functions.html#int)

Perform one sweep of Monte Carlo slip-spring shift moves along polymer chains.

* **Parameters:**
  **kbt** – Thermal energy scale $k_B T$ for Metropolis acceptance (must be `>= 0`)
* **Returns:**
  Number of accepted shift moves

#### start_measuring_msd_for_atoms(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), atom_ids: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set a new origin for measuring the mean square displacement for a specified set of atoms

* **Parameters:**
  **atom_ids** – The IDs of the atoms to average over (at least one)

#### validate_neighbour_list(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Validate the neighbor list consistency for debugging purposes.

* **Parameters:**
  **cutoff** – Cutoff distance for validation

#### validate_state(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Validate the current simulation state for debugging purposes.

Checks internal data structure consistency and throws exceptions if issues are found.

#### write_restart_file(self: [pylimer_tools_cpp.DPDSimulator](#pylimer_tools_cpp.DPDSimulator), file: [str](https://docs.python.org/3/builtins/stdtypes.html#str)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Explicitly force the writing of a restart file, now!

* **Parameters:**
  **file** – The file path and name of the restart file to be written.
  Can end in .xml, .json or anything else (-> binary)
