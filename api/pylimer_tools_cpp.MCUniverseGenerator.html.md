# MCUniverseGenerator

### *class* pylimer_tools_cpp.MCUniverseGenerator(\*args, \*\*kwargs)

Bases: `pybind11_object`

A [`pylimer_tools_cpp.Universe`](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe) generator using a Monte-Carlo procedure.
This generator creates phantom bead-spring polymer networks with crosslinkers and Gaussian chain and bond statistics.

#### NOTE
A note on the characteristic ratio $C_{\infty}$ and the bead distance $b$:
If you use parameters from [`pylimer_tools.io.bead_spring_parameter_provider`](../pylimer_tools.io.html.md#module-pylimer_tools.io.bead_spring_parameter_provider) with
type [`pylimer_tools.io.bead_spring_parameter_provider.ParameterType.GAUSSIAN`](../pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.ParameterType.GAUSSIAN),
there is no need to set $C_{\infty}$ in the MCUniverseGenerator methods,
as the bead distance $b$ you set via [`set_bead_distance()`](#pylimer_tools_cpp.MCUniverseGenerator.set_bead_distance)
from [`pylimer_tools.io.bead_spring_parameter_provider.Parameters.get()`](../pylimer_tools.io.html.md#pylimer_tools.io.bead_spring_parameter_provider.Parameters.get) (`get("<b>")`)
already incorporates the characteristic ratio.

This is the recommended way to use the MCUniverseGenerator, since using e.g.
Kuhn segment parameters conflicts with the generator producing Gaussian bond statistics.
How closely the bond lengths follow them depends on
[`config_chain_equilibration_mode()`](#pylimer_tools_cpp.MCUniverseGenerator.config_chain_equilibration_mode).

Please cite Gusev and Bernhard [[GB24](../acknowledgements.html.md#id7)] and/or Bernhard and Gusev [[BG25](../acknowledgements.html.md#id12)] if you use this method in your work.

Overloaded function.

1. \_\_init_\_(self: pylimer_tools_cpp.MCUniverseGenerator, lx: typing.SupportsFloat | typing.SupportsIndex = 10.0, ly: typing.SupportsFloat | typing.SupportsIndex = 10.0, lz: typing.SupportsFloat | typing.SupportsIndex = 10.0) -> None
   > Initialize a new MCUniverseGenerator with specified box dimensions.
   > * **param lx:**
   >   Box length in x-direction (default: 10.0).
   > * **param ly:**
   >   Box length in y-direction (default: 10.0).
   > * **param lz:**
   >   Box length in z-direction (default: 10.0).
2. \_\_init_\_(self: pylimer_tools_cpp.MCUniverseGenerator, box: pylimer_tools_cpp.Box) -> None
   > Initialize a new MCUniverseGenerator with a given (possibly triclinic) box.
   > * **param box:**
   >   The simulation box.

### Methods Summary

| [`add_crosslinkers`](#pylimer_tools_cpp.MCUniverseGenerator.add_crosslinkers)(self, nr_of_crosslinkers[, ...])   | Add crosslinkers at random positions.                                                                                                                                                      |
|------------------------------------------------------------------------------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| [`add_crosslinkers_at`](#pylimer_tools_cpp.MCUniverseGenerator.add_crosslinkers_at)(self, coordinates[, ...])       | Add crosslinkers at specific coordinates.                                                                                                                                                  |
| [`add_end_functionalized_strands`](#pylimer_tools_cpp.MCUniverseGenerator.add_end_functionalized_strands)(self, ...[, ...])    | Add strands with crosslinkers at the ends.                                                                                                                                                 |
| [`add_functionalized_strands`](#pylimer_tools_cpp.MCUniverseGenerator.add_functionalized_strands)(self, ...[, ...])        | Add strands with custom crosslink placement using a selector function.                                                                                                                     |
| [`add_monofunctional_strands`](#pylimer_tools_cpp.MCUniverseGenerator.add_monofunctional_strands)(self, ...[, ...])        | Add multiple monofunctional strands with specified bead types.                                                                                                                             |
| [`add_randomly_functionalized_strands`](#pylimer_tools_cpp.MCUniverseGenerator.add_randomly_functionalized_strands)(self, ...)      | Add strands with randomly distributed crosslinkers in between.                                                                                                                             |
| [`add_regularly_spaced_functionalized_strands`](#pylimer_tools_cpp.MCUniverseGenerator.add_regularly_spaced_functionalized_strands)(...)    | Add strands with regularly spaced crosslinkers in between.                                                                                                                                 |
| [`add_solvent_chains`](#pylimer_tools_cpp.MCUniverseGenerator.add_solvent_chains)(self, ...[, ...])                | Randomly distribute additional, free chains.                                                                                                                                               |
| [`add_star_crosslinkers`](#pylimer_tools_cpp.MCUniverseGenerator.add_star_crosslinkers)(self, nr_of_stars, ...)       | Add star-like crosslinkers with pre-connected strands (useful e.g. for tetra-PEG networks).                                                                                                |
| [`add_strands`](#pylimer_tools_cpp.MCUniverseGenerator.add_strands)(self, nr_of_strands, strand_lengths)    | Add strands.                                                                                                                                                                               |
| [`compute_bond_length_stats`](#pylimer_tools_cpp.MCUniverseGenerator.compute_bond_length_stats)(self)                     | Stream over strands in O(1) strand memory to compute realized bond length statistics without constructing a Universe.                                                                      |
| [`compute_end_to_end_stats`](#pylimer_tools_cpp.MCUniverseGenerator.compute_end_to_end_stats)(self[, category])          | Stream over strands matching category to compute end-to-end distance statistics without constructing a Universe.                                                                           |
| [`compute_strand_bond_counts`](#pylimer_tools_cpp.MCUniverseGenerator.compute_strand_bond_counts)(self[, category])        | Return the number of bonds for each strand matching category.                                                                                                                              |
| [`config_chain_equilibration_mode`](#pylimer_tools_cpp.MCUniverseGenerator.config_chain_equilibration_mode)(self, mode)         | Set the algorithm used to sample or equilibrate internal bead positions of chains.                                                                                                         |
| [`config_max_distance_provider`](#pylimer_tools_cpp.MCUniverseGenerator.config_max_distance_provider)(self, provider)        | Set the provider of the maximum distance within which partners are searched.                                                                                                               |
| [`config_nr_of_mc_steps`](#pylimer_tools_cpp.MCUniverseGenerator.config_nr_of_mc_steps)(self[, n_steps])              | Set the number of Monte-Carlo steps during bond length equilibration.                                                                                                                      |
| [`config_primary_loop_probability`](#pylimer_tools_cpp.MCUniverseGenerator.config_primary_loop_probability)(self[, ...])        | Configure an additional weight reduction for the primary loop formation.                                                                                                                   |
| [`config_secondary_loop_probability`](#pylimer_tools_cpp.MCUniverseGenerator.config_secondary_loop_probability)(self[, ...])      | Configure an additional weight reduction for the secondary loop formation.                                                                                                                 |
| [`count_atom_types`](#pylimer_tools_cpp.MCUniverseGenerator.count_atom_types)(self)                              | Count atoms per atom type without constructing a Universe.                                                                                                                                 |
| [`count_atoms_by_degree`](#pylimer_tools_cpp.MCUniverseGenerator.count_atoms_by_degree)(self)                         | Count atoms per bond degree without constructing a Universe.                                                                                                                               |
| [`determine_effective_functionality_per_type`](#pylimer_tools_cpp.MCUniverseGenerator.determine_effective_functionality_per_type)(self)    | Compute effective functionality (mean degree) per atom type without constructing a Universe.                                                                                               |
| [`disable_max_distance`](#pylimer_tools_cpp.MCUniverseGenerator.disable_max_distance)(self)                          | Disable the maximum distance provider to allow unlimited distance sampling.                                                                                                                |
| [`get_box`](#pylimer_tools_cpp.MCUniverseGenerator.get_box)(self)                                       | Get the simulation box of the generator.                                                                                                                                                   |
| [`get_chain_equilibration_mode`](#pylimer_tools_cpp.MCUniverseGenerator.get_chain_equilibration_mode)(self)                  | Get the configured chain equilibration mode.                                                                                                                                               |
| [`get_crosslinker_universe`](#pylimer_tools_cpp.MCUniverseGenerator.get_crosslinker_universe)(self)                      | Get a copy of the internal CrosslinkerUniverse (crosslinker coordinates and strand topology) without instantiating individual strand beads or constructing a Universe.                     |
| [`get_current_crosslinker_conversion`](#pylimer_tools_cpp.MCUniverseGenerator.get_current_crosslinker_conversion)(self)            | Get the current conversion of crosslinkers, i.e., the fraction of crosslinkers that have been linked to strands.                                                                           |
| [`get_current_strand_conversion`](#pylimer_tools_cpp.MCUniverseGenerator.get_current_strand_conversion)(self)                 | Get the current conversion of strands, i.e., the fraction of the connectable strand ends that have been consumed.                                                                          |
| [`get_mean_bead_distance`](#pylimer_tools_cpp.MCUniverseGenerator.get_mean_bead_distance)(self)                        | Get the currently configured mean bead distance.                                                                                                                                           |
| [`get_mean_squared_bead_distance`](#pylimer_tools_cpp.MCUniverseGenerator.get_mean_squared_bead_distance)(self)                | Get the currently configured mean squared bead distance.                                                                                                                                   |
| [`get_mehp_network`](#pylimer_tools_cpp.MCUniverseGenerator.get_mehp_network)(self[, entanglements, ...])        | Build a canonical MEHPNetwork from the current simplified universe and optional sampled entanglements.                                                                                     |
| [`get_mehp_simulator`](#pylimer_tools_cpp.MCUniverseGenerator.get_mehp_simulator)(\*args, \*\*kwargs)              | Overloaded function.                                                                                                                                                                       |
| [`get_nr_of_atoms`](#pylimer_tools_cpp.MCUniverseGenerator.get_nr_of_atoms)(self)                               | Get the current number of atoms that the universe would/will have.                                                                                                                         |
| [`get_nr_of_bonds`](#pylimer_tools_cpp.MCUniverseGenerator.get_nr_of_bonds)(self)                               | Get the current number of bonds that the universe would/will have.                                                                                                                         |
| [`get_universe`](#pylimer_tools_cpp.MCUniverseGenerator.get_universe)(self)                                  | Fetch the current (or final) state of the universe.                                                                                                                                        |
| [`link_strand`](#pylimer_tools_cpp.MCUniverseGenerator.link_strand)(self, strand_idx[, c_infinity])         | Link one particular strand to a crosslinker.                                                                                                                                               |
| [`link_strand_to`](#pylimer_tools_cpp.MCUniverseGenerator.link_strand_to)(self, strand_idx, link_idx)          | Link a strand to a specific crosslinker.                                                                                                                                                   |
| [`link_strand_to_strand`](#pylimer_tools_cpp.MCUniverseGenerator.link_strand_to_strand)(self[, c_infinity])           | Link two free strand ends together directly.                                                                                                                                               |
| [`link_strands_callback`](#pylimer_tools_cpp.MCUniverseGenerator.link_strands_callback)(self, linking_controller)     | Link strands to crosslinkers using a custom callback function to control when to stop.                                                                                                     |
| [`link_strands_to_conversion`](#pylimer_tools_cpp.MCUniverseGenerator.link_strands_to_conversion)(self, ...[, ...])        | Actually link the previously added strands to the previously added crosslinkers, until a certain crosslink conversion is reached.                                                          |
| [`link_strands_to_soluble_fraction`](#pylimer_tools_cpp.MCUniverseGenerator.link_strands_to_soluble_fraction)(self, ...)         | Actually link the previously added strands to the previously added crosslinkers, until a certain soluble fraction is reached.                                                              |
| [`link_strands_to_strands_to_conversion`](#pylimer_tools_cpp.MCUniverseGenerator.link_strands_to_strands_to_conversion)(self, ...)    | Link free strand ends to each other until target conversion is reached.                                                                                                                    |
| [`relax_crosslinks`](#pylimer_tools_cpp.MCUniverseGenerator.relax_crosslinks)(self[, assume_box_large_enough])   | Run force relaxation with the crosslinkers and their strands, to have the crosslinks in their statistically most probable position.                                                        |
| [`remove_soluble_fraction`](#pylimer_tools_cpp.MCUniverseGenerator.remove_soluble_fraction)(self[, rescale_box])        | Remove soluble fraction (as determined by phantom force relaxation) of the strands and crosslinks.                                                                                         |
| [`sample_entanglements`](#pylimer_tools_cpp.MCUniverseGenerator.sample_entanglements)(self, ...[, ...])              | Sample entanglements directly from the generator's CrosslinkerUniverse using per-strand bounding boxes and on-demand Brownian bridge bead resampling without constructing a full Universe. |
| [`set_bead_distance`](#pylimer_tools_cpp.MCUniverseGenerator.set_bead_distance)(self, distance[, ...])            | Set the mean distance between beads when doing MC stepping.                                                                                                                                |
| [`set_mean_squared_bead_distance`](#pylimer_tools_cpp.MCUniverseGenerator.set_mean_squared_bead_distance)(self, ...[, ...])    | Set the mean squared distance between beads.                                                                                                                                               |
| [`set_seed`](#pylimer_tools_cpp.MCUniverseGenerator.set_seed)(self, seed)                                | Set the seed for the random generator.                                                                                                                                                     |
| [`use_linear_max_distance`](#pylimer_tools_cpp.MCUniverseGenerator.use_linear_max_distance)(self, multiplier)           | Converts the $N$ to a maximum distance within which to sample.                                                                                                                             |
| [`use_zscore_max_distance`](#pylimer_tools_cpp.MCUniverseGenerator.use_zscore_max_distance)(self, std_multiplier)       | Converts the $N$ to a maximum distance within which to sample.                                                                                                                             |
| [`validate`](#pylimer_tools_cpp.MCUniverseGenerator.validate)(self)                                      | Check whether the internal state of the generator is valid.                                                                                                                                |

### Methods Documentation

#### add_crosslinkers(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_crosslinkers: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), crosslinker_functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4, crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, position_distribution: [pylimer_tools_cpp.PositionDistribution](pylimer_tools_cpp.PositionDistribution.html.md#pylimer_tools_cpp.PositionDistribution) = PositionDistribution.WHITE_NOISE) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add crosslinkers at random positions.

* **Parameters:**
  * **nr_of_crosslinkers** – Number of crosslinkers to add.
  * **crosslinker_functionality** – Functionality of the crosslinkers (default: 4).
  * **crosslinker_type** – Atom type of the crosslinkers (default: 2).
  * **position_distribution** – How to place the crosslinkers (default: PositionDistribution.WHITE_NOISE).

#### add_crosslinkers_at(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), coordinates: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.ArrayLike, numpy.float64, '[m, 1]'], crosslinker_functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4, crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add crosslinkers at specific coordinates.

* **Parameters:**
  * **coordinates** – Coordinates of the crosslinkers as a flat array [x1, y1, z1, x2, y2, z2, …].
  * **crosslinker_functionality** – Functionality of the crosslinkers (default: 4).
  * **crosslinker_type** – Atom type of the crosslinkers (default: 2).

#### add_end_functionalized_strands(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_strands: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), strand_length: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], crosslinker_functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4, crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, position_distribution: [pylimer_tools_cpp.PositionDistribution](pylimer_tools_cpp.PositionDistribution.html.md#pylimer_tools_cpp.PositionDistribution) = PositionDistribution.WHITE_NOISE) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add strands with crosslinkers at the ends.

* **Parameters:**
  * **nr_of_strands** – Number of strands to add.
  * **strand_length** – Length of each strand.
  * **crosslinker_functionality** – Functionality of the crosslinkers (default: 4).
  * **crosslinker_type** – Atom type of the crosslinkers (default: 2).
  * **strand_atom_type** – Atom type of the beads that are not at the ends (default: 1).
  * **position_distribution** – How to place the crosslinkers (default: PositionDistribution.WHITE_NOISE).

#### add_functionalized_strands(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_strands: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), strand_length: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], crosslink_selector: [collections.abc.Callable](https://docs.python.org/3/library/collections.abc.html#collections.abc.Callable)[[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)], [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[bool](https://docs.python.org/3/builtins/functions.html#bool), [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]], default_crosslinker_functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, position_distribution: [pylimer_tools_cpp.PositionDistribution](pylimer_tools_cpp.PositionDistribution.html.md#pylimer_tools_cpp.PositionDistribution) = PositionDistribution.WHITE_NOISE) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add strands with custom crosslink placement using a selector function.

This is a general implementation that allows for flexible crosslink placement patterns.
The crosslink_selector function is called for each bead position and should return
a tuple (should_convert, functionality) indicating whether that bead should be
converted to a crosslink and what functionality it should have.

#### TIP
This method provides the most flexibility for creating custom crosslink patterns.
For common patterns, consider using the more specific methods like
[`add_randomly_functionalized_strands()`](#pylimer_tools_cpp.MCUniverseGenerator.add_randomly_functionalized_strands) or
[`add_regularly_spaced_functionalized_strands()`](#pylimer_tools_cpp.MCUniverseGenerator.add_regularly_spaced_functionalized_strands).

Example usage:

```default
# Create a custom pattern with crosslinks every 5 beads starting at position 2
def my_selector(strand_index, bead_index, total_beads):
    if bead_index >= 2 and (bead_index - 2) % 5 == 0:
        return (True, 4)  # Convert to crosslink with functionality 4
    return (False, 0)     # Don't convert

generator.add_functionalized_strands(
    nr_of_strands=10,
    strand_length=[20] * 10,
    crosslink_selector=my_selector,
    default_crosslinker_functionality=4
)
```

* **Parameters:**
  * **nr_of_strands** – Number of strands to add.
  * **strand_length** – Length of each strand (list of integers).
  * **crosslink_selector** – Function that takes (strand_index, bead_index, total_beads) and returns (should_convert, functionality).
  * **default_crosslinker_functionality** – Default functionality for crosslinks (used for positioning).
  * **crosslinker_type** – Atom type of the crosslinkers (default: 2).
  * **strand_atom_type** – Atom type of the beads that stay (default: 1).
  * **position_distribution** – How to place the crosslinkers (default: PositionDistribution.WHITE_NOISE).

#### add_monofunctional_strands(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_monofunctional_strands: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), monofunctional_strand_length: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], monofunctional_strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add multiple monofunctional strands with specified bead types.

* **Parameters:**
  * **nr_of_monofunctional_strands** – Number of monofunctional strands to add.
  * **monofunctional_strand_length** – Vector specifying the length of each strand in beads.
  * **monofunctional_strand_atom_type** – Atom type for the strand beads (default: 4).

#### add_randomly_functionalized_strands(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_strands: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), strand_length: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], functionalization_probability: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), crosslinker_functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4, crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, position_distribution: [pylimer_tools_cpp.PositionDistribution](pylimer_tools_cpp.PositionDistribution.html.md#pylimer_tools_cpp.PositionDistribution) = PositionDistribution.WHITE_NOISE) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add strands with randomly distributed crosslinkers in between.

* **Parameters:**
  * **nr_of_strands** – Number of strands to add.
  * **strand_length** – Length of each strand.
  * **functionalization_probability** – Proportion of beads that are made crosslink.
  * **crosslinker_functionality** – Functionality of the crosslinkers (default: 4).
  * **crosslinker_type** – Atom type of the crosslinkers (default: 2).
  * **strand_atom_type** – Atom type of the beads that stay (default: 1).
  * **position_distribution** – How to place the crosslinkers (default: PositionDistribution.WHITE_NOISE).

#### add_regularly_spaced_functionalized_strands(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_strands: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), strand_length: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], spacing_between_crosslinks: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), offset_to_first_crosslink: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0, crosslinker_functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 4, crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, position_distribution: [pylimer_tools_cpp.PositionDistribution](pylimer_tools_cpp.PositionDistribution.html.md#pylimer_tools_cpp.PositionDistribution) = PositionDistribution.WHITE_NOISE) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add strands with regularly spaced crosslinkers in between.

* **Parameters:**
  * **nr_of_strands** – Number of strands to add.
  * **strand_length** – Length of each strand.
  * **spacing_between_crosslinks** – Number of beads between crosslinks.
  * **offset_to_first_crosslink** – Offset from start of strand to first crosslink (0-based, default: 0).
  * **crosslinker_functionality** – Functionality of the crosslinkers (default: 4).
  * **crosslinker_type** – Atom type of the crosslinkers (default: 2).
  * **strand_atom_type** – Atom type of the beads that stay (default: 1).
  * **position_distribution** – How to place the crosslinkers (default: PositionDistribution.WHITE_NOISE).

#### add_solvent_chains(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_solvent_chains: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), solvent_chain_length: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), solvent_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3) → [None](https://docs.python.org/3/builtins/constants.html#None)

Randomly distribute additional, free chains.

* **Parameters:**
  * **nr_of_solvent_chains** – Number of solvent chains to add.
  * **solvent_chain_length** – Length of each solvent chain in beads.
  * **solvent_atom_type** – Atom type for solvent chain beads (default: 3).

#### add_star_crosslinkers(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_stars: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), beads_per_strand: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), crosslinker_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1, position_distribution: [pylimer_tools_cpp.PositionDistribution](pylimer_tools_cpp.PositionDistribution.html.md#pylimer_tools_cpp.PositionDistribution) = PositionDistribution.WHITE_NOISE) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add star-like crosslinkers with pre-connected strands (useful e.g. for tetra-PEG networks).
Each star crosslinker will have the specified functionality with strands already attached.

#### TIP
To have a certain polydispersity in the arms of \_\_one_\_ star crosslinker,
the stars can alternatively be created using [`add_crosslinkers()`](#pylimer_tools_cpp.MCUniverseGenerator.add_crosslinkers),
[`add_strands()`](#pylimer_tools_cpp.MCUniverseGenerator.add_strands) and [`link_strand_to()`](#pylimer_tools_cpp.MCUniverseGenerator.link_strand_to).

* **Parameters:**
  * **nr_of_stars** – Number of star crosslinkers to add
  * **functionality** – Functionality of each star crosslinker (number of strands)
  * **beads_per_strand** – Number of beads in each strand
  * **crosslinker_atom_type** – Atom type for the crosslinker
  * **strand_atom_type** – Atom type for the strand beads
  * **position_distribution** – How to place the star centres (default: PositionDistribution.WHITE_NOISE).

#### add_strands(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_strands: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), strand_lengths: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], strand_atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add strands.
Adds them unconnected at first.
To link them to crosslinkers, use some of the `link_strand_` methods.

* **Parameters:**
  * **nr_of_strands** – Number of strands to add.
  * **strand_lengths** – A list of integers representing the number of beads of each of the strands.
  * **strand_atom_type** – Type of atoms for the strands (default: 1).

#### compute_bond_length_stats(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [pylimer_tools_cpp.BondLengthStats](pylimer_tools_cpp.BondLengthStats.html.md#pylimer_tools_cpp.BondLengthStats)

Stream over strands in O(1) strand memory to compute realized bond length statistics
without constructing a Universe.

* **Returns:**
  BondLengthStats object.

#### compute_end_to_end_stats(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), category: [pylimer_tools_cpp.StrandCategory](pylimer_tools_cpp.StrandCategory.html.md#pylimer_tools_cpp.StrandCategory) = StrandCategory.NETWORK_STRAND) → [pylimer_tools_cpp.EndToEndStats](pylimer_tools_cpp.EndToEndStats.html.md#pylimer_tools_cpp.EndToEndStats)

Stream over strands matching category to compute end-to-end distance statistics
without constructing a Universe.

* **Parameters:**
  **category** – StrandCategory filter (default: NETWORK_STRAND).
* **Returns:**
  EndToEndStats object.

#### compute_strand_bond_counts(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), category: [pylimer_tools_cpp.StrandCategory](pylimer_tools_cpp.StrandCategory.html.md#pylimer_tools_cpp.StrandCategory) = StrandCategory.ALL) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

Return the number of bonds for each strand matching category.

* **Parameters:**
  **category** – StrandCategory filter (default: ALL).
* **Returns:**
  List of bond counts per matching strand.

#### config_chain_equilibration_mode(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), mode: [pylimer_tools_cpp.ChainEquilibrationMode](pylimer_tools_cpp.ChainEquilibrationMode.html.md#pylimer_tools_cpp.ChainEquilibrationMode)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the algorithm used to sample or equilibrate internal bead positions of chains.

* **Parameters:**
  **mode** – How to sample the beads, see [`ChainEquilibrationMode`](pylimer_tools_cpp.ChainEquilibrationMode.html.md#pylimer_tools_cpp.ChainEquilibrationMode).

#### config_max_distance_provider(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), provider: [pylimer_tools_cpp.MaxDistanceProvider](pylimer_tools_cpp.MaxDistanceProvider.html.md#pylimer_tools_cpp.MaxDistanceProvider)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the provider of the maximum distance within which partners are searched.
The generator keeps a copy.

For larger systems, set this to something other than the
[`NoMaxDistanceProvider`](pylimer_tools_cpp.NoMaxDistanceProvider.html.md#pylimer_tools_cpp.NoMaxDistanceProvider) (the default) to avoid
quadratic scaling of the linking.

* **Parameters:**
  **provider** – A [`MaxDistanceProvider`](pylimer_tools_cpp.MaxDistanceProvider.html.md#pylimer_tools_cpp.MaxDistanceProvider).

#### config_nr_of_mc_steps(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), n_steps: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the number of Monte-Carlo steps during bond length equilibration.
With 0 steps, the strands have the right size, but their bond lengths are not
distributed as in a Gaussian chain.
Not used with [`EXACT_GAUSSIAN`](pylimer_tools_cpp.ChainEquilibrationMode.html.md#pylimer_tools_cpp.ChainEquilibrationMode.EXACT_GAUSSIAN).

* **Parameters:**
  **n_steps** – Number of MC steps to perform (default: 0)

#### config_primary_loop_probability(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), probability: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure an additional weight reduction for the primary loop formation.

Defaults to 1., which means the general $P(\vec{R})$ is used without any bias.
This results in more primary loops for shorter chains than for longer ones.

Set to 0. to disable the formation of primary loops.

#### config_secondary_loop_probability(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), probability: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Configure an additional weight reduction for the secondary loop formation.

Defaults to 1., which means the general $P(\vec{R})$ is used without any bias.
This results in more secondary loops for shorter chains than for longer ones.

Set to 0. to disable the formation of secondary loops.

#### count_atom_types(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Count atoms per atom type without constructing a Universe.

* **Returns:**
  Dict mapping atom type to count.

#### count_atoms_by_degree(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Count atoms per bond degree without constructing a Universe.

* **Returns:**
  Dict mapping degree to atom count.

#### determine_effective_functionality_per_type(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [float](https://docs.python.org/3/builtins/functions.html#float)]

Compute effective functionality (mean degree) per atom type without constructing a Universe.

* **Returns:**
  Dict mapping atom type to mean degree.

#### disable_max_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Disable the maximum distance provider to allow unlimited distance sampling.
This may slow down performance for large systems but ensures complete sampling.

#### get_box(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [pylimer_tools_cpp.Box](pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box)

Get the simulation box of the generator.

* **Returns:**
  The Box object.

#### get_chain_equilibration_mode(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [pylimer_tools_cpp.ChainEquilibrationMode](pylimer_tools_cpp.ChainEquilibrationMode.html.md#pylimer_tools_cpp.ChainEquilibrationMode)

Get the configured chain equilibration mode.

* **Returns:**
  Current ChainEquilibrationMode.

#### get_crosslinker_universe(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [pylimer_tools_cpp.CrosslinkerUniverse](pylimer_tools_cpp.CrosslinkerUniverse.html.md#pylimer_tools_cpp.CrosslinkerUniverse)

Get a copy of the internal CrosslinkerUniverse (crosslinker coordinates and strand topology)
without instantiating individual strand beads or constructing a Universe.

* **Returns:**
  The CrosslinkerUniverse struct.

#### get_current_crosslinker_conversion(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the current conversion of crosslinkers, i.e., the fraction of crosslinkers
that have been linked to strands. 0 if there is no crosslink site.

* **Returns:**
  Crosslinker conversion as a fraction between 0 and 1.

#### get_current_strand_conversion(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the current conversion of strands, i.e., the fraction of the connectable strand ends
that have been consumed. Ends which are never connected are not counted.
0 if there is no connectable end.

* **Returns:**
  Strand conversion as a fraction between 0 and 1.

#### get_mean_bead_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the currently configured mean bead distance.

* **Returns:**
  The currently configured mean distance between beads

#### get_mean_squared_bead_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Get the currently configured mean squared bead distance.

* **Returns:**
  The currently configured mean squared distance between beads

#### get_mehp_network(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), entanglements: [pylimer_tools_cpp.StrandPairEntanglements](pylimer_tools_cpp.StrandPairEntanglements.html.md#pylimer_tools_cpp.StrandPairEntanglements) = StrandPairEntanglements(), entanglement_mode: [pylimer_tools_cpp.EntanglementMode](pylimer_tools_cpp.EntanglementMode.html.md#pylimer_tools_cpp.EntanglementMode) = EntanglementMode.MERGED_LINKS, `*`, remove_dangling_chains: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, include_free_chains: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [pylimer_tools_cpp.MEHPNetwork](pylimer_tools_cpp.MEHPNetwork.html.md#pylimer_tools_cpp.MEHPNetwork)

Build a canonical MEHPNetwork from the current simplified universe and optional sampled entanglements.

* **Parameters:**
  * **entanglements** – Optional pre-sampled strand-pair entanglements.
  * **entanglement_mode** – Entanglement representation mode (default: EntanglementMode.MERGED_LINKS).
  * **remove_dangling_chains** – Omit dangling chains when True (default: False).
  * **include_free_chains** – Include free chains also with EntanglementMode.NONE (they are always included with the other modes).
* **Returns:**
  Configured MEHPNetwork instance.

#### get_mehp_simulator(\*args, \*\*kwargs)

Overloaded function.

1. get_mehp_simulator(self: pylimer_tools_cpp.MCUniverseGenerator, entanglements: pylimer_tools_cpp.StrandPairEntanglements = StrandPairEntanglements(), entanglement_mode: pylimer_tools_cpp.EntanglementMode = EntanglementMode.MERGED_LINKS, force_evaluator: pylimer_tools_cpp.MEHPForceEvaluator | None = None, 

   ```
   *
   ```

   , is_2d: bool = False, crosslinker_type: typing.SupportsInt | typing.SupportsIndex = 2, remove_dangling_chains: bool = False, include_free_chains: bool = False) -> pylimer_tools_cpp.MEHPSimulator
   > Construct a unified MEHPSimulator from the current simplified universe and optional pre-sampled entanglements,
   > bypassing the creation of a Universe.
   > * **param entanglements:**
   >   Optional pre-sampled strand-pair entanglements.
   > * **param entanglement_mode:**
   >   Entanglement representation mode (default: EntanglementMode.MERGED_LINKS).
   > * **param force_evaluator:**
   >   Optional constitutive force evaluator (defaults to HookeanForceEvaluator(1.0) when None).
   > * **param is_2d:**
   >   Treat system as 2D when True (default: False).
   > * **param crosslinker_type:**
   >   Atom type identifying crosslinkers (default: 2).
   > * **param remove_dangling_chains:**
   >   Omit dangling chains when True (default: False).
   > * **param include_free_chains:**
   >   Include free chains also with EntanglementMode.NONE (they are always included with the other modes).
   > * **return:**
   >   Configured MEHPSimulator instance.
2. get_mehp_simulator(self: pylimer_tools_cpp.MCUniverseGenerator, nr_of_entanglements_to_sample: typing.SupportsInt | typing.SupportsIndex, upper_cutoff: typing.SupportsFloat | typing.SupportsIndex, 

   ```
   *
   ```

   , lower_cutoff: typing.SupportsFloat | typing.SupportsIndex = 0.0, minimum_nr_of_entanglements: typing.SupportsInt | typing.SupportsIndex = 0, same_strand_cutoff: typing.SupportsFloat | typing.SupportsIndex = 3.0, seed: str = ‘’, filtering_mode: pylimer_tools_cpp.EntanglementFilteringMode = EntanglementFilteringMode.OMIT_INACTIVE, entanglement_mode: pylimer_tools_cpp.EntanglementMode = EntanglementMode.MERGED_LINKS, force_evaluator: pylimer_tools_cpp.MEHPForceEvaluator | None = None, is_2d: bool = False, crosslinker_type: typing.SupportsInt | typing.SupportsIndex = 2) -> pylimer_tools_cpp.MEHPSimulator
   > Sample random entanglements from the simplified universe and construct a unified MEHPSimulator,
   > bypassing the creation of a Universe.
   > * **param nr_of_entanglements_to_sample:**
   >   Target number of entanglements to sample.
   > * **param upper_cutoff:**
   >   Upper pair sampling cutoff.
   > * **param lower_cutoff:**
   >   Lower pair sampling cutoff (default: 0.0).
   > * **param minimum_nr_of_entanglements:**
   >   Minimum entanglements required; raises if fewer are found (default: 0).
   > * **param same_strand_cutoff:**
   >   Minimum chemical distance for same-strand pairs (default: 3.0).
   > * **param seed:**
   >   PRNG seed string (empty uses generator seed).
   > * **param filtering_mode:**
   >   Filtering mode for entanglements (default: EntanglementFilteringMode.OMIT_INACTIVE).
   > * **param entanglement_mode:**
   >   Entanglement representation mode (default: EntanglementMode.MERGED_LINKS).
   > * **param force_evaluator:**
   >   Optional constitutive force evaluator (defaults to HookeanForceEvaluator(1.0) when None).
   > * **param is_2d:**
   >   Treat system as 2D when True (default: False).
   > * **param crosslinker_type:**
   >   Atom type identifying crosslinkers (default: 2).
   > * **return:**
   >   Configured MEHPSimulator instance.

#### get_nr_of_atoms(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the current number of atoms that the universe would/will have.

* **Returns:**
  Number of atoms in the generated universe

#### get_nr_of_bonds(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the current number of bonds that the universe would/will have.

* **Returns:**
  Number of bonds in the generated universe

#### get_universe(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe)

Fetch the current (or final) state of the universe.

Use this method to actually (MC) place beads between the crosslinks and retrieve the generated structure.

The atom coordinates are wrapped into the box, with image flags such that the unwrapped
coordinates are the generated ones.

* **Returns:**
  The generated Universe object containing all atoms, bonds, and their coordinates.

#### link_strand(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), strand_idx: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Link one particular strand to a crosslinker.
This strand will have one bond made, to an appropriate crosslinker,
as chosen by the parameters associated with the strand.

* **Parameters:**
  * **strand_idx** – Index of the strand to be linked.
  * **c_infinity** – As needed for the end-to-end distribution, given by $\langle R^2\rangle_0 = C_{\infty} N b^2$ (default: 1.0).

#### link_strand_to(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), strand_idx: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), link_idx: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Link a strand to a specific crosslinker.
This assumes that you keep track of the order in which you added the crosslinkers and strands,
as those will determine the indices.

#### CAUTION
Be aware that some few methods may change the cross-link or strand indices.

* **Parameters:**
  * **strand_idx** – Index of the strand to be linked.
  * **link_idx** – Index of the crosslinker to be linked.

#### link_strand_to_strand(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Link two free strand ends together directly.
This method finds free strand ends and combines them into a single strand based on
end-to-end distance probability distributions:
the weight of two ends is the Gaussian weight of the distance between the crosslinks
at the other ends of the two strands, for a chain of the combined length,
times the primary and secondary loop probabilities.
Pairs further apart than the maximum distance are not considered.

#### CAUTION
- The strand indices will change after this method is called.
- The probability of linking to the end of a strand without crosslink is the same as
  linking to an end with a distance 0.

* **Parameters:**
  **c_infinity** – Statistical parameter for end-to-end distance calculation
* **Returns:**
  True if a successful link was made, False if no suitable pair was found

#### link_strands_callback(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), linking_controller: [collections.abc.Callable](https://docs.python.org/3/library/collections.abc.html#collections.abc.Callable)[[[pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), [int](https://docs.python.org/3/builtins/functions.html#int)], [pylimer_tools_cpp.BackTrackStatus](pylimer_tools_cpp.BackTrackStatus.html.md#pylimer_tools_cpp.BackTrackStatus)], c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Link strands to crosslinkers using a custom callback function to control when to stop.

The callback function is called before every step with the current MCUniverseGenerator
and the number of remaining steps, and should return a BackTrackStatus value:

- STOP: Stop the linking process
- TRACK_FORWARD: Continue linking, i.e., connect the next free strand end.
  The end stays free if no partner is available.
- TRACK_BACKWARD: Undo the latest step of this call (including one that found no partner).
  Raises a ValueError if there is no step to undo.

* **Parameters:**
  * **linking_controller** – Callback function that controls the linking process.
    Function signature: (MCUniverseGenerator, int) -> BackTrackStatus
  * **c_infinity** – As needed for the end-to-end distribution, given by $\langle R^2\rangle_0 = C_{\infty} N b^2$.

#### link_strands_to_conversion(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), crosslinker_conversion: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Actually link the previously added strands to the previously added crosslinkers,
until a certain crosslink conversion is reached.

* **Parameters:**
  * **crosslinker_conversion** – Target conversion of crosslinkers (0: no connections to crosslinks; 1: all crosslinkers fully connected).
  * **c_infinity** – As needed for the end-to-end distribution, given by $\langle R^2\rangle_0 = C_{\infty} N b^2$.

#### link_strands_to_soluble_fraction(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), soluble_fraction: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Actually link the previously added strands to the previously added crosslinkers,
until a certain soluble fraction is reached.

The decision to stop is based on a force relaxation of the phantom network,
i.e., without entanglements. The result is at or below the target, unless
there are no more strand ends to link.

* **Parameters:**
  * **soluble_fraction** – Target soluble weight fraction (0: no material is soluble; 1: all material is soluble).
  * **c_infinity** – As needed for the end-to-end distribution, given by $\langle R^2\rangle_0 = C_{\infty} N b^2$ (default: 1.0).

#### link_strands_to_strands_to_conversion(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), target_strand_conversion: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), c_infinity: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [None](https://docs.python.org/3/builtins/constants.html#None)

Link free strand ends to each other until target conversion is reached.
Partners are chosen like in [`link_strand_to_strand()`](#pylimer_tools_cpp.MCUniverseGenerator.link_strand_to_strand).
With a maximum distance configured, the run time scales about linearly with the number
of strands, without, quadratically.

The conversion is the fraction of connectable strand ends that are not free,
i.e., ends which are never connected (of solvent or dangling chains) are not counted.

#### WARNING
The strands are merged during this process, i.e., from two strands results one strand.
Consequently, calling [`get_current_strand_conversion()`](#pylimer_tools_cpp.MCUniverseGenerator.get_current_strand_conversion) after this method will not return
the requested target_strand_conversion, since that one is taken relative to the number of strands when calling this method.

#### CAUTION
Beware of the notes on [`link_strand_to_strand()`](#pylimer_tools_cpp.MCUniverseGenerator.link_strand_to_strand).

* **Parameters:**
  * **target_strand_conversion** – Target conversion of the strand ends (0.0 to 1.0)
  * **c_infinity** – Statistical parameter for end-to-end distance calculation

#### relax_crosslinks(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), assume_box_large_enough: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Run force relaxation with the crosslinkers and their strands,
to have the crosslinks in their statistically most probable position.

Only the crosslink positions are stored, not the periodic image each strand is relaxed in:
[`get_universe()`](#pylimer_tools_cpp.MCUniverseGenerator.get_universe) and
[`get_mehp_network()`](#pylimer_tools_cpp.MCUniverseGenerator.get_mehp_network) connect the crosslinks by the
minimum image. Strands whose relaxed end-to-end vector does not fit into half the box are
therefore realised differently from how they were relaxed.

* **Parameters:**
  **assume_box_large_enough** – Use the minimum image during the relaxation too, which is
  consistent with the realisation afterwards, but lets strands spanning the box collapse
  (default: False).

#### remove_soluble_fraction(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), rescale_box: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove soluble fraction (as determined by phantom force relaxation) of the strands and crosslinks.

* **Parameters:**
  **rescale_box** – Whether to rescale the box dimensions to maintain constant density (default: true).

#### sample_entanglements(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), nr_of_entanglements_to_sample: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), upper_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), lower_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.0, minimum_nr_of_entanglements: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0, same_strand_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3.0, seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', filtering_mode: [pylimer_tools_cpp.EntanglementFilteringMode](pylimer_tools_cpp.EntanglementFilteringMode.html.md#pylimer_tools_cpp.EntanglementFilteringMode) = EntanglementFilteringMode.OMIT_INACTIVE) → [pylimer_tools_cpp.StrandPairEntanglements](pylimer_tools_cpp.StrandPairEntanglements.html.md#pylimer_tools_cpp.StrandPairEntanglements)

Sample entanglements directly from the generator’s CrosslinkerUniverse
using per-strand bounding boxes and on-demand Brownian bridge bead
resampling without constructing a full Universe.

* **Parameters:**
  * **nr_of_entanglements_to_sample** – Target number of entanglements to sample.
  * **upper_cutoff** – Upper cutoff distance between entangled beads.
  * **lower_cutoff** – Lower cutoff distance between entangled beads (default: 0.0).
  * **minimum_nr_of_entanglements** – Minimum number of entanglements required; raises if fewer are found (default: 0).
  * **same_strand_cutoff** – Minimum contour separation on the same strand (default: 3.0).
  * **seed** – Optional random seed (uses generator RNG if empty).
  * **filtering_mode** – Filtering mode for entanglements (default: EntanglementFilteringMode.OMIT_INACTIVE).
* **Returns:**
  Sampled StrandPairEntanglements.

#### set_bead_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), distance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), update_mean_squared: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the mean distance between beads when doing MC stepping.
Also used for the target crosslinker partner sampling.

NOTE: Mainly the mean squared bead distance is effectively used in the Monte-Carlo simulation.

* **Parameters:**
  * **distance** – Mean distance between beads.
  * **update_mean_squared** – Whether to update the mean squared distance as well, deduced from the assumed gaussian distribution in 3D (default: true).

#### set_mean_squared_bead_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), mean_squared_distance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), update_mean: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the mean squared distance between beads.

* **Parameters:**
  * **mean_squared_distance** – Mean squared distance between beads
  * **update_mean** – Whether to update the mean bead distance as well, deduced from the assumed gaussian distribution in 3D (default: true)

#### set_seed(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), seed: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the seed for the random generator.

* **Parameters:**
  **seed** – Random seed value for reproducible results.

#### use_linear_max_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), multiplier: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Converts the $N$ to a maximum distance within which to sample.
The distance will be calculated as $N \times \text{multiplier}$.
For example, commonly, a maximum distance is $N \times <b>$,
in which case the multiplier is $<b>$.

Useful only for performance improvements in large systems.

#### use_zscore_max_distance(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator), std_multiplier: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), in_sqrt_multiplier: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [None](https://docs.python.org/3/builtins/constants.html#None)

Converts the $N$ to a maximum distance within which to sample.
The distance will be calculated as $\text{std_multiplier} \times \sqrt{N \times \text{in_sqrt_multiplier}}$.
Useful only for performance improvements in large systems.

* **Parameters:**
  * **std_multiplier** – The Z-Score, the multiplier of the standard deviation of the end-to-end distribution.
    E.g., 3. for 99.9994% of all conformations.
  * **in_sqrt_multiplier** – The multiplier with the $N$ in the square root.
    Defaults to the mean squared bead distance $<b^2>$ of this generator at the time of this call.

#### validate(self: [pylimer_tools_cpp.MCUniverseGenerator](#pylimer_tools_cpp.MCUniverseGenerator)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Check whether the internal state of the generator is valid.
Throws errors if not.
Should in principle always be valid when called from Python; if not, there is a bug in the code.
