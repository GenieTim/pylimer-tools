# Universe

### *class* pylimer_tools_cpp.Universe(\*args, \*\*kwargs)

Bases: `pybind11_object`

Represents a full Polymer Network structure, a collection of molecules.

This is the main class for representing molecular systems, containing
atoms, bonds, angles, and the simulation box.

Overloaded function.

1. \_\_init_\_(self: pylimer_tools_cpp.Universe, box: pylimer_tools_cpp.Box) -> None
   > Instantiate this Universe with a simulation Box (orthogonal or triclinic).
   > * **param box:**
   >   Simulation Box
2. \_\_init_\_(self: pylimer_tools_cpp.Universe, Lx: typing.SupportsFloat | typing.SupportsIndex, Ly: typing.SupportsFloat | typing.SupportsIndex, Lz: typing.SupportsFloat | typing.SupportsIndex) -> None
   > Instantiate this Universe (Collection of Molecules) providing the box lengths.
   > * **param Lx:**
   >   Box length in x direction
   > * **param Ly:**
   >   Box length in y direction
   > * **param Lz:**
   >   Box length in z direction

### Methods Summary

| [`add_angles`](#pylimer_tools_cpp.Universe.add_angles)(self, angles_from, angles_via, ...)     | Add angles to the Universe.                                                                                                                                                                                      |
|-----------------------------------------------------------------------------------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| [`add_atoms`](#pylimer_tools_cpp.Universe.add_atoms)(self, ids, types, x, y, z, nx, ny, nz)   | Add atoms to the Universe, vertices to the underlying graph.                                                                                                                                                     |
| [`add_bonds`](#pylimer_tools_cpp.Universe.add_bonds)(\*args, \*\*kwargs)                      | Overloaded function.                                                                                                                                                                                             |
| [`add_bonds_with_types`](#pylimer_tools_cpp.Universe.add_bonds_with_types)(self, bonds_from, ...)        | Add bonds to the underlying atoms, edges to the underlying graph.                                                                                                                                                |
| [`add_dihedral_angles`](#pylimer_tools_cpp.Universe.add_dihedral_angles)(self, angles_from, ...)        | Add dihedral angles to the Universe.                                                                                                                                                                             |
| [`clear_caches`](#pylimer_tools_cpp.Universe.clear_caches)(self)                                 | Clear internal caches of decomposed molecules and chains with crosslinkers to reclaim memory.                                                                                                                    |
| [`compute_angles`](#pylimer_tools_cpp.Universe.compute_angles)(self)                               | Compute the value of each angle returned by [`get_angles()`](#pylimer_tools_cpp.Universe.get_angles), respecting periodic boundaries.                                                                       |
| [`compute_backbone_weight_fraction`](#pylimer_tools_cpp.Universe.compute_backbone_weight_fraction)(self[, ...])      | Compute the weight fraction of the atoms that are neither part of a primary dangling chain nor of a soluble cluster.                                                                                             |
| [`compute_bond_displacements`](#pylimer_tools_cpp.Universe.compute_bond_displacements)(self, ...)              | Compute the minimum-image vectors from one set of atoms to another.                                                                                                                                              |
| [`compute_bond_length_stats`](#pylimer_tools_cpp.Universe.compute_bond_length_stats)(self)                    | Compute summary bond length statistics (count, mean, mean squared, min, max) from the Universe's actual bond coordinates.                                                                                        |
| [`compute_bond_lengths`](#pylimer_tools_cpp.Universe.compute_bond_lengths)(self)                         | Compute the length of each bond in the universe, respecting periodic boundaries.                                                                                                                                 |
| [`compute_bond_vectors`](#pylimer_tools_cpp.Universe.compute_bond_vectors)(self)                         | Compute the vector of each bond (from its first to its second atom), using the minimum image convention of the periodic box.                                                                                     |
| [`compute_dangling_chain_weight_fraction`](#pylimer_tools_cpp.Universe.compute_dangling_chain_weight_fraction)(self)       | Compute the weight fraction and number fraction of primary dangling chains in the network.                                                                                                                       |
| [`compute_dihedral_angles`](#pylimer_tools_cpp.Universe.compute_dihedral_angles)(self)                      | Compute the value of each dihedral angle returned by [`get_dihedral_angles()`](#pylimer_tools_cpp.Universe.get_dihedral_angles), respecting periodic boundaries.                                                     |
| [`compute_dxs`](#pylimer_tools_cpp.Universe.compute_dxs)(self, atom_ids_from, atom_ids_to)      | Compute the minimum-image x-component of `position(to) - position(from)`.                                                                                                                                        |
| [`compute_dys`](#pylimer_tools_cpp.Universe.compute_dys)(self, atom_ids_from, atom_ids_to)      | Compute the minimum-image y-component of `position(to) - position(from)`.                                                                                                                                        |
| [`compute_dzs`](#pylimer_tools_cpp.Universe.compute_dzs)(self, atom_ids_from, atom_ids_to)      | Compute the minimum-image z-component of `position(to) - position(from)`.                                                                                                                                        |
| [`compute_end_to_end_distances`](#pylimer_tools_cpp.Universe.compute_end_to_end_distances)(self[, ...])          | Compute the end-to-end distance of each strand in the network.                                                                                                                                                   |
| [`compute_end_to_end_stats`](#pylimer_tools_cpp.Universe.compute_end_to_end_stats)(self[, ...])              | Compute summary end-to-end distance statistics (count, count of zero-length strands, mean, mean squared) for strands matching `category` from the Universe's actual coordinates.                                 |
| [`compute_end_to_end_vectors`](#pylimer_tools_cpp.Universe.compute_end_to_end_vectors)(self[, ...])            | Compute the end-to-end vector of each strand matching `category`.                                                                                                                                                |
| [`compute_end_to_end_vectors_by_key`](#pylimer_tools_cpp.Universe.compute_end_to_end_vectors_by_key)(self[, ...])     | Compute the end-to-end vector of every strand between two crosslinkers, including primary loops, by a key which is unique for each strand and the same in all frames of a sequence.                              |
| [`compute_lower_bound_soluble_weight_fraction`](#pylimer_tools_cpp.Universe.compute_lower_bound_soluble_weight_fraction)(self)  | Compute a lower bound on the weight fraction of soluble material by summing the masses of cycle-free connected components below the mass threshold.                                                              |
| [`compute_mean_end_to_end_distance`](#pylimer_tools_cpp.Universe.compute_mean_end_to_end_distance)(self[, ...])      | Compute the mean of the end-to-end distances of all strands in the network.                                                                                                                                      |
| [`compute_mean_squared_end_to_end_distance`](#pylimer_tools_cpp.Universe.compute_mean_squared_end_to_end_distance)(self)     | Compute the mean square of the end-to-end distances of the strands (incl.                                                                                                                                        |
| [`compute_mean_strand_length`](#pylimer_tools_cpp.Universe.compute_mean_strand_length)(self, ...)              | Compute the mean number of beads per strand, i.e. the mean number of atoms of the molecules obtained when omitting the crosslinkers.                                                                             |
| [`compute_number_average_molecular_weight`](#pylimer_tools_cpp.Universe.compute_number_average_molecular_weight)(...)       | Compute the number average molecular weight.                                                                                                                                                                     |
| [`compute_polydispersity_index`](#pylimer_tools_cpp.Universe.compute_polydispersity_index)(self, ...)            | Compute the polydispersity index: the weight average molecular weight over the number average molecular weight.                                                                                                  |
| [`compute_temperature`](#pylimer_tools_cpp.Universe.compute_temperature)(self[, dimensions, k_b])       | Use the velocities per atom to compute the temperature from the kinetic energy of the system.                                                                                                                    |
| [`compute_total_mass`](#pylimer_tools_cpp.Universe.compute_total_mass)(self)                           | Compute the total mass of this network/universe in whatever mass unit was used when [`set_masses()`](#pylimer_tools_cpp.Universe.set_masses) was called.                                                    |
| [`compute_weight_average_molecular_weight`](#pylimer_tools_cpp.Universe.compute_weight_average_molecular_weight)(...)       | Compute the weight average molecular weight.                                                                                                                                                                     |
| [`compute_weight_fractions`](#pylimer_tools_cpp.Universe.compute_weight_fractions)(self)                     | Compute the weight fractions of each atom type in the network.                                                                                                                                                   |
| [`contract_vertices_along_bond_type`](#pylimer_tools_cpp.Universe.contract_vertices_along_bond_type)(self, ...)       | Merge vertices along a specific bond type.                                                                                                                                                                       |
| [`count_atom_types`](#pylimer_tools_cpp.Universe.count_atom_types)(self)                             | Count how often each atom type is present.                                                                                                                                                                       |
| [`count_atoms_in_skin_distance`](#pylimer_tools_cpp.Universe.count_atoms_in_skin_distance)(self, distances)      | This is a function that may help you to compute the radial distribution function.                                                                                                                                |
| [`count_bonds_between_crosslinkers_and_strands`](#pylimer_tools_cpp.Universe.count_bonds_between_crosslinkers_and_strands)(self) | Count the bonds between a crosslinker and an atom of another type.                                                                                                                                               |
| [`count_loop_lengths`](#pylimer_tools_cpp.Universe.count_loop_lengths)(self[, max_length])             | Find all loops (below a specific length) and count the number of atoms involved in them.                                                                                                                         |
| [`count_strands_by_functionality`](#pylimer_tools_cpp.Universe.count_strands_by_functionality)(self, ...[, ...])   | Count the strands left after omitting the crosslinkers by their number of reactive sites.                                                                                                                        |
| [`detect_angles`](#pylimer_tools_cpp.Universe.detect_angles)(self)                                | Detect angles in the network based on the current bonds.                                                                                                                                                         |
| [`detect_dihedral_angles`](#pylimer_tools_cpp.Universe.detect_dihedral_angles)(self)                       | Detect dihedral angles in the network based on the current bonds.                                                                                                                                                |
| [`determine_chain_functionality_per_type`](#pylimer_tools_cpp.Universe.determine_chain_functionality_per_type)(self)       | Infer the functionality of the chains made up of each atom type from their bonds to crosslinkers.                                                                                                                |
| [`determine_effective_functionality_per_type`](#pylimer_tools_cpp.Universe.determine_effective_functionality_per_type)(self)   | Find the average functionality of each atom type in the network.                                                                                                                                                 |
| [`determine_functionality_per_type`](#pylimer_tools_cpp.Universe.determine_functionality_per_type)(self)             | Find the maximum functionality of each atom type in the network.                                                                                                                                                 |
| [`displace_atoms`](#pylimer_tools_cpp.Universe.displace_atoms)(self, displacements)                | Add a displacement to the (wrapped) coordinates of every atom.                                                                                                                                                   |
| [`find_loop_entanglements`](#pylimer_tools_cpp.Universe.find_loop_entanglements)(self, ...[, ...])          | Detect net topological intersections between two closed loops under PBC.                                                                                                                                         |
| [`find_loops`](#pylimer_tools_cpp.Universe.find_loops)(self, crosslinker_type[, ...])          | Decompose the Universe into loops.                                                                                                                                                                               |
| [`find_minimal_order_loop_from`](#pylimer_tools_cpp.Universe.find_minimal_order_loop_from)(self, ...[, ...])     | Find the loops in the network starting with one connection.                                                                                                                                                      |
| [`get_angles`](#pylimer_tools_cpp.Universe.get_angles)(self)                                   | Get all angles added to this network.                                                                                                                                                                            |
| [`get_atom`](#pylimer_tools_cpp.Universe.get_atom)(self, atom_id)                            | Find an atom by its ID.                                                                                                                                                                                          |
| [`get_atom_by_vertex_id`](#pylimer_tools_cpp.Universe.get_atom_by_vertex_id)(self, vertex_id)             | Find an atom by the ID of the vertex of the underlying graph.                                                                                                                                                    |
| [`get_atom_id_by_vertex_idx`](#pylimer_tools_cpp.Universe.get_atom_id_by_vertex_idx)(self, vertex_id)         | Get the ID of the atom by the vertex ID of the underlying graph.                                                                                                                                                 |
| [`get_atom_types`](#pylimer_tools_cpp.Universe.get_atom_types)(self)                               | Get all types (each one for each atom) ordered by atom vertex ID.                                                                                                                                                |
| [`get_atoms`](#pylimer_tools_cpp.Universe.get_atoms)(self)                                    | Get all atoms in the universe.                                                                                                                                                                                   |
| [`get_atoms_by_degree`](#pylimer_tools_cpp.Universe.get_atoms_by_degree)(self, functionality)           | Get the atoms that have the specified number of bonds.                                                                                                                                                           |
| [`get_atoms_by_type`](#pylimer_tools_cpp.Universe.get_atoms_by_type)(self, atom_type)                 | Query all atoms by their type.                                                                                                                                                                                   |
| [`get_atoms_connected_to`](#pylimer_tools_cpp.Universe.get_atoms_connected_to)(self, atom)                 | Get the atoms connected to a specified atom.                                                                                                                                                                     |
| [`get_atoms_connected_to_vertex`](#pylimer_tools_cpp.Universe.get_atoms_connected_to_vertex)(self, vertex_idx)    | Get the atoms connected to a specified vertex ID.                                                                                                                                                                |
| [`get_bonds`](#pylimer_tools_cpp.Universe.get_bonds)(self)                                    | Get all bonds.                                                                                                                                                                                                   |
| [`get_box`](#pylimer_tools_cpp.Universe.get_box)(self)                                      | Get the underlying bounding box object.                                                                                                                                                                          |
| [`get_chains_with_crosslinker`](#pylimer_tools_cpp.Universe.get_chains_with_crosslinker)(self, ...)             | Decompose the Universe into strands (molecules, which could be either chains, or even lonely atoms), without omitting the crosslinkers (as in [`get_molecules()`](#pylimer_tools_cpp.Universe.get_molecules)). |
| [`get_cluster_masses`](#pylimer_tools_cpp.Universe.get_cluster_masses)(self)                           | Get the total mass of each connected component (cluster) of the universe, in the order of [`get_cluster_sizes()`](#pylimer_tools_cpp.Universe.get_cluster_sizes).                                                  |
| [`get_cluster_sizes`](#pylimer_tools_cpp.Universe.get_cluster_sizes)(self)                            | Get the number of atoms in each connected component (cluster) of the universe.                                                                                                                                   |
| [`get_clusters`](#pylimer_tools_cpp.Universe.get_clusters)(self)                                 | Get the components of the universe that are not connected to each other.                                                                                                                                         |
| [`get_dihedral_angles`](#pylimer_tools_cpp.Universe.get_dihedral_angles)(self)                          | Get all dihedral angles added to this network.                                                                                                                                                                   |
| [`get_edge_ids_from`](#pylimer_tools_cpp.Universe.get_edge_ids_from)(self, vertex_id)                 | Get the edge IDs incident to a specific vertex.                                                                                                                                                                  |
| [`get_edge_ids_from_to`](#pylimer_tools_cpp.Universe.get_edge_ids_from_to)(self, vertex_id_from, ...)    | Get the edge IDs of all edges between two specific vertices.                                                                                                                                                     |
| [`get_edges`](#pylimer_tools_cpp.Universe.get_edges)(self)                                    | Get all edges.                                                                                                                                                                                                   |
| [`get_functionalities_of_type`](#pylimer_tools_cpp.Universe.get_functionalities_of_type)(self, atom_type)       | Get the functionality of each atom of one type, in the order of [`get_atoms_by_type()`](#pylimer_tools_cpp.Universe.get_atoms_by_type).                                                                            |
| [`get_masses`](#pylimer_tools_cpp.Universe.get_masses)(self)                                   | Get the mass of one atom per type.                                                                                                                                                                               |
| [`get_molecules`](#pylimer_tools_cpp.Universe.get_molecules)(\*args, \*\*kwargs)                  | Overloaded function.                                                                                                                                                                                             |
| [`get_network_of_crosslinker`](#pylimer_tools_cpp.Universe.get_network_of_crosslinker)(self, ...)              | Reduce the network to contain only crosslinkers, replacing all the strands with a single bond.                                                                                                                   |
| [`get_nr_of_angles`](#pylimer_tools_cpp.Universe.get_nr_of_angles)(self)                             | Query the number of angles that have been added to this universe.                                                                                                                                                |
| [`get_nr_of_atoms`](#pylimer_tools_cpp.Universe.get_nr_of_atoms)(self)                              | Query the number of atoms in this universe.                                                                                                                                                                      |
| [`get_nr_of_bonds`](#pylimer_tools_cpp.Universe.get_nr_of_bonds)(self)                              | Query the number of bonds associated with this universe.                                                                                                                                                         |
| [`get_nr_of_bonds_of_atom`](#pylimer_tools_cpp.Universe.get_nr_of_bonds_of_atom)(self, atom_id)             | Count the number of immediate neighbors of an atom, specified by its ID.                                                                                                                                         |
| [`get_nr_of_bonds_of_vertex`](#pylimer_tools_cpp.Universe.get_nr_of_bonds_of_vertex)(self, vertex_id)         | Count the number of immediate neighbors of an atom, specified by its vertex ID.                                                                                                                                  |
| [`get_nr_of_clusters`](#pylimer_tools_cpp.Universe.get_nr_of_clusters)(self)                           | Count the number of disconnected components (clusters) in the universe without constructing sub-Universe objects.                                                                                                |
| [`get_nr_of_dihedral_angles`](#pylimer_tools_cpp.Universe.get_nr_of_dihedral_angles)(self)                    | Query the number of dihedral angles that have been added to this universe.                                                                                                                                       |
| [`get_nr_of_edges_from_to`](#pylimer_tools_cpp.Universe.get_nr_of_edges_from_to)(self, ...[, max_length])   | Get the number of edges in the shortest path between two specific vertices.                                                                                                                                      |
| [`get_nr_of_molecules`](#pylimer_tools_cpp.Universe.get_nr_of_molecules)(self[, atom_type_to_omit])     | Count the number of molecules obtained when omitting `atom_type_to_omit`, without materializing Molecule objects unless already cached.                                                                          |
| [`get_timestep`](#pylimer_tools_cpp.Universe.get_timestep)(self)                                 | Query the timestep when this universe was captured.                                                                                                                                                              |
| [`get_vertex_degrees`](#pylimer_tools_cpp.Universe.get_vertex_degrees)(self)                           | Get the degree (functionality) of each vertex.                                                                                                                                                                   |
| [`get_vertex_idx_by_atom_id`](#pylimer_tools_cpp.Universe.get_vertex_idx_by_atom_id)(self, atom_id)           | Get the vertex ID of the underlying graph for an atom with a specified ID.                                                                                                                                       |
| [`get_volume`](#pylimer_tools_cpp.Universe.get_volume)(self)                                   | Query the volume of the underlying bounding box.                                                                                                                                                                 |
| [`has_atom_with_id`](#pylimer_tools_cpp.Universe.has_atom_with_id)(self, atom_id)                    | Check whether this universe contains an atom with the specified ID.                                                                                                                                              |
| [`has_infinite_strand`](#pylimer_tools_cpp.Universe.has_infinite_strand)(self, crosslinker_type)        | Check whether there is a strand (with crosslinker) in the universe that loops through periodic images without coming back.                                                                                       |
| [`hash_angle_type`](#pylimer_tools_cpp.Universe.hash_angle_type)(self, angle_from, angle_via, ...)  | Convert the three integers to one long number/hash.                                                                                                                                                              |
| [`hash_dihedral_angle_type`](#pylimer_tools_cpp.Universe.hash_dihedral_angle_type)(self, angle_from, ...)    | Convert the four integers to one long number/hash.                                                                                                                                                               |
| [`identify_active_atoms`](#pylimer_tools_cpp.Universe.identify_active_atoms)(self[, crosslinker_type])    | Identify which atoms belong to the topologically active 2-core of the network.                                                                                                                                   |
| [`interpolate_edges`](#pylimer_tools_cpp.Universe.interpolate_edges)(self, crosslinker_type, ...)     | Get more or less edges than currently present, interpolating between junctions.                                                                                                                                  |
| [`peel_topological_leaves`](#pylimer_tools_cpp.Universe.peel_topological_leaves)(self[, crosslinker_type])  | Peel 1-core dangling trees and subgraphs from the network topology.                                                                                                                                              |
| [`remove_all_angles`](#pylimer_tools_cpp.Universe.remove_all_angles)(self)                            | Remove all angles from the Universe.                                                                                                                                                                             |
| [`remove_all_dihedral_angles`](#pylimer_tools_cpp.Universe.remove_all_dihedral_angles)(self)                   | Remove all dihedral angles from the Universe.                                                                                                                                                                    |
| [`remove_atoms`](#pylimer_tools_cpp.Universe.remove_atoms)(self, atom_ids)                       | Remove atoms and all associated bonds by their atom IDs.                                                                                                                                                         |
| [`remove_bonds`](#pylimer_tools_cpp.Universe.remove_bonds)(self, bonds_from, bonds_to)           | Remove bonds by their connected atom IDs.                                                                                                                                                                        |
| [`remove_bonds_by_type`](#pylimer_tools_cpp.Universe.remove_bonds_by_type)(self, bond_type)              | Remove bonds with a specific type.                                                                                                                                                                               |
| [`replace_atom`](#pylimer_tools_cpp.Universe.replace_atom)(self, atom_id, replacement_atom)      | Replace the properties of an atom with the properties of another given atom.                                                                                                                                     |
| [`replace_atom_type`](#pylimer_tools_cpp.Universe.replace_atom_type)(self, atom_id, new_type)         | Replace the type of an atom with another type.                                                                                                                                                                   |
| [`resample_velocities`](#pylimer_tools_cpp.Universe.resample_velocities)(self, mean, variance[, ...])   | Resample velocities for atoms in the universe.                                                                                                                                                                   |
| [`set_box`](#pylimer_tools_cpp.Universe.set_box)(self, box[, rescale_atoms])                | Override the currently assigned box with the one specified.                                                                                                                                                      |
| [`set_box_lengths`](#pylimer_tools_cpp.Universe.set_box_lengths)(self, lx, ly, lz[, ...])           | Override the currently assigned box with one with the side lengths specified.                                                                                                                                    |
| [`set_mass`](#pylimer_tools_cpp.Universe.set_mass)(self, atom_type, mass)                    | Set the mass for a specific atom type.                                                                                                                                                                           |
| [`set_masses`](#pylimer_tools_cpp.Universe.set_masses)(self, mass_per_type)                    | Set the mass per type of atom.                                                                                                                                                                                   |
| [`set_timestep`](#pylimer_tools_cpp.Universe.set_timestep)(self, timestep)                       | Set the timestep when this Universe was captured.                                                                                                                                                                |
| [`set_vertex_property`](#pylimer_tools_cpp.Universe.set_vertex_property)(self, vertex_id, ...)          | Set a specific property for a specific vertex.                                                                                                                                                                   |
| [`simplify`](#pylimer_tools_cpp.Universe.simplify)(self)                                     | Remove self links and double bonds.                                                                                                                                                                              |
| [`to_crosslinker_universe`](#pylimer_tools_cpp.Universe.to_crosslinker_universe)(self[, crosslinker_type])  | Convert this Universe into a CrosslinkerUniverse representation.                                                                                                                                                 |

### Methods Documentation

#### add_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), angles_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angles_via: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angles_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angle_types: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add angles to the Universe. No relation to the underlying graph,
just a method to preserve read & write capabilities.

* **Parameters:**
  * **angles_from** – Vector of atom IDs for angle start points
  * **angles_via** – Vector of atom IDs for angle middle points
  * **angles_to** – Vector of atom IDs for angle end points
  * **angle_types** – Vector of angle types

#### add_atoms(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), ids: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], types: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], x: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], y: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], z: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], nx: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], ny: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], nz: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add atoms to the Universe, vertices to the underlying graph.

* **Parameters:**
  * **ids** – Vector of atom IDs
  * **types** – Vector of atom types
  * **x** – Vector of x coordinates
  * **y** – Vector of y coordinates
  * **z** – Vector of z coordinates
  * **nx** – Vector of periodic image flags in x direction
  * **ny** – Vector of periodic image flags in y direction
  * **nz** – Vector of periodic image flags in z direction

#### add_bonds(\*args, \*\*kwargs)

Overloaded function.

1. add_bonds(self: pylimer_tools_cpp.Universe, bonds_from: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], bonds_to: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> None
   > Add bonds to the underlying atoms, edges to the underlying graph.
   > If the connected atoms are not found, the bonds are silently skipped.
   > * **param bonds_from:**
   >   Vector of atom IDs for bond start points
   > * **param bonds_to:**
   >   Vector of atom IDs for bond end points
2. add_bonds(self: pylimer_tools_cpp.Universe, nr_of_bonds: typing.SupportsInt | typing.SupportsIndex, bonds_from: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], bonds_to: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], bond_types: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex], ignore_non_existent_atoms: bool = False, simplify_universe: bool = True) -> None
   > Add bonds to the underlying atoms, edges to the underlying graph.
   > * **param nr_of_bonds:**
   >   Number of bonds to add
   > * **param bonds_from:**
   >   Vector of atom IDs for bond start points
   > * **param bonds_to:**
   >   Vector of atom IDs for bond end points
   > * **param bond_types:**
   >   Vector of bond types
   > * **param ignore_non_existent_atoms:**
   >   Whether to skip bonds to non-existent atoms
   > * **param simplify_universe:**
   >   Whether to simplify the universe after adding bonds

#### add_bonds_with_types(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), bonds_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], bonds_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], bond_types: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add bonds to the underlying atoms, edges to the underlying graph.
If the connected atoms are not found, the bonds are silently skipped.

* **Parameters:**
  * **bonds_from** – Vector of atom IDs for bond start points
  * **bonds_to** – Vector of atom IDs for bond end points
  * **bond_types** – Vector of bond types

#### add_dihedral_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), angles_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angles_via1: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angles_via2: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angles_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], angle_types: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add dihedral angles to the Universe. No relation to the underlying graph,
just a method to preserve read & write capabilities.

* **Parameters:**
  * **angles_from** – Vector of atom IDs for dihedral start points
  * **angles_via1** – Vector of atom IDs for first middle points
  * **angles_via2** – Vector of atom IDs for second middle points
  * **angles_to** – Vector of atom IDs for dihedral end points
  * **angle_types** – Vector of dihedral angle types

#### clear_caches(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Clear internal caches of decomposed molecules and chains with crosslinkers to reclaim memory.

#### compute_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → numpy.typing.NDArray[numpy.float64]

Compute the value of each angle returned by [`get_angles()`](#pylimer_tools_cpp.Universe.get_angles), respecting periodic boundaries.

* **Returns:**
  Array of angles in radians, in [0, pi]

#### compute_backbone_weight_fraction(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, soluble_rel_tol: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.5, soluble_abs_tol: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight fraction of the atoms that are neither part of a
primary dangling chain nor of a soluble cluster.

* **Parameters:**
  * **crosslinker_type** – Atom type used to split strands (default: 2)
  * **soluble_rel_tol** – Clusters lighter than this fraction of the heaviest cluster
    are soluble. Ignored if `soluble_abs_tol` is specified
  * **soluble_abs_tol** – Clusters lighter than this mass are soluble
* **Returns:**
  Weight fraction (0.0 if empty, 1.0 if the total mass is 0)

#### compute_bond_displacements(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_ids_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], atom_ids_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 3]']

Compute the minimum-image vectors from one set of atoms to another.

* **Parameters:**
  * **atom_ids_from** – IDs of the start atoms
  * **atom_ids_to** – IDs of the end atoms
* **Returns:**
  Array of shape (len(atom_ids_from), 3) with
  `position(to) - position(from)`

#### compute_bond_length_stats(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [pylimer_tools_cpp.BondLengthStats](pylimer_tools_cpp.BondLengthStats.html.md#pylimer_tools_cpp.BondLengthStats)

Compute summary bond length statistics (count, mean, mean squared, min, max)
from the Universe’s actual bond coordinates.

* **Returns:**
  BondLengthStats object.

#### compute_bond_lengths(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → numpy.typing.NDArray[numpy.float64]

Compute the length of each bond in the universe, respecting periodic boundaries.

* **Returns:**
  Array of bond lengths, in the order of [`get_edges()`](#pylimer_tools_cpp.Universe.get_edges)

#### compute_bond_vectors(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 3]']

Compute the vector of each bond (from its first to its second atom),
using the minimum image convention of the periodic box.

* **Returns:**
  Array of shape (number of bonds, 3), in the order of [`get_edges()`](#pylimer_tools_cpp.Universe.get_edges)

#### compute_dangling_chain_weight_fraction(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[float](https://docs.python.org/3/builtins/functions.html#float), [float](https://docs.python.org/3/builtins/functions.html#float)]

Compute the weight fraction and number fraction of primary dangling
chains in the network.

Missing atom-type masses default to `1.0`.
The crosslinker of a dangling chain counts as dangling. Every atom is counted once,
also if a crosslinker has several dangling chains.

* **Parameters:**
  **crosslinker_type** – Atom type used to split strands (default: 2)
* **Returns:**
  Tuple `(weight_fraction, number_fraction)`

#### compute_dihedral_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → numpy.typing.NDArray[numpy.float64]

Compute the value of each dihedral angle returned by
[`get_dihedral_angles()`](#pylimer_tools_cpp.Universe.get_dihedral_angles), respecting periodic boundaries.

Sign convention (IUPAC, as used by LAMMPS): 0 is cis, pi is trans, and
the angle is positive if, looking along via1 -> via2, the bond to
from has to be rotated clockwise to eclipse the bond to to.
The value is NaN where the angle is undefined (three of the atoms are
collinear or coincide).

* **Returns:**
  Array of angles in radians, in (-pi, pi]

#### compute_dxs(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_ids_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], atom_ids_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → numpy.typing.NDArray[numpy.float64]

Compute the minimum-image x-component of `position(to) - position(from)`.

* **Parameters:**
  * **atom_ids_from** – IDs of the start atoms
  * **atom_ids_to** – IDs of the end atoms
* **Returns:**
  Array of signed x-components

#### compute_dys(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_ids_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], atom_ids_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → numpy.typing.NDArray[numpy.float64]

Compute the minimum-image y-component of `position(to) - position(from)`.

* **Parameters:**
  * **atom_ids_from** – IDs of the start atoms
  * **atom_ids_to** – IDs of the end atoms
* **Returns:**
  Array of signed y-components

#### compute_dzs(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_ids_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], atom_ids_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → numpy.typing.NDArray[numpy.float64]

Compute the minimum-image z-component of `position(to) - position(from)`.

* **Parameters:**
  * **atom_ids_from** – IDs of the start atoms
  * **atom_ids_to** – IDs of the end atoms
* **Returns:**
  Array of signed z-components

#### compute_end_to_end_distances(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, derive_image_flags: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → numpy.typing.NDArray[numpy.float64]

Compute the end-to-end distance of each strand in the network.

Every strand of the decomposition counts, including those of zero
length (primary loops which do not wind around the periodic box, and
single-bead chains). Strands are obtained as in
[`get_chains_with_crosslinker()`](#pylimer_tools_cpp.Universe.get_chains_with_crosslinker).

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms (default: 2)
  * **derive_image_flags** – If True (default), ignore the atoms’ image flags
    and derive them along each strand, which requires all bonds to be
    shorter than half the box. If False, use the stored image flags.
* **Returns:**
  Array of end-to-end distances, one per strand

#### compute_end_to_end_stats(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, category: [pylimer_tools_cpp.StrandCategory](pylimer_tools_cpp.StrandCategory.html.md#pylimer_tools_cpp.StrandCategory) = StrandCategory.NETWORK_STRAND, derive_image_flags: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [pylimer_tools_cpp.EndToEndStats](pylimer_tools_cpp.EndToEndStats.html.md#pylimer_tools_cpp.EndToEndStats)

Compute summary end-to-end distance statistics (count, count of zero-length strands,
mean, mean squared) for strands matching `category` from the Universe’s actual coordinates.
Zero-length strands are included in the count and in the means.

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms (default: 2)
  * **category** – StrandCategory filter (default: NETWORK_STRAND)
  * **derive_image_flags** – If True (default), derive image flags along each strand
    (requires bonds shorter than half the box) instead of using the stored ones
* **Returns:**
  EndToEndStats object.

#### compute_end_to_end_vectors(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, category: [pylimer_tools_cpp.StrandCategory](pylimer_tools_cpp.StrandCategory.html.md#pylimer_tools_cpp.StrandCategory) = StrandCategory.ALL, derive_image_flags: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 3]']

Compute the end-to-end vector of each strand matching `category`.

Every strand of the category counts, including those of zero length
(primary loops which do not wind around the periodic box, and
single-bead chains). Strands are obtained as in
[`get_chains_with_crosslinker()`](#pylimer_tools_cpp.Universe.get_chains_with_crosslinker).

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms (default: 2)
  * **category** – StrandCategory filter (default: ALL)
  * **derive_image_flags** – If True (default), ignore the atoms’ image flags
    and derive them along each strand, which requires all bonds to be
    shorter than half the box. If False, use the stored image flags.
* **Returns:**
  Array of shape (number of matching strands, 3)

#### compute_end_to_end_vectors_by_key(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, derive_image_flags: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[3, 1]']]

Compute the end-to-end vector of every strand between two crosslinkers,
including primary loops, by a key which is unique for each strand and
the same in all frames of a sequence.

Dangling chains, and strands ending at an atom of another type, are skipped.

The vectors point from the crosslinker with the lower atom ID to the one with the higher atom ID.
Primary loops are walked starting with the neighbour of the crosslinker that has the lower atom ID;
their vector is zero, unless they wind around the periodic box.
Thus, the vectors can be averaged over frames.

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms (default: 2)
  * **derive_image_flags** – If True (default), ignore the atoms’ image flags
    and derive them along each strand, which requires all bonds to be
    shorter than half the box. If False, use the stored image flags,
    which gives a zero vector for all primary loops.
* **Returns:**
  Dictionary of molecule key (see [`get_key()`](pylimer_tools_cpp.Molecule.html.md#pylimer_tools_cpp.Molecule.get_key)) to the vector.
  Further parallel strands without beads, i.e., with the same atoms,
  are distinguished by the suffixes `#2`, `#3`, …

#### compute_lower_bound_soluble_weight_fraction(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), rel_tol: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 0.75, abs_tol: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) | [None](https://docs.python.org/3/builtins/constants.html#None) = None) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute a lower bound on the weight fraction of soluble material by
summing the masses of cycle-free connected components below the mass
threshold.

* **Parameters:**
  * **rel_tol** – Fraction of the largest component mass used as
    threshold when `abs_tol` is None (default: 0.75)
  * **abs_tol** – Optional absolute mass threshold overriding `rel_tol`
* **Returns:**
  Lower-bound soluble weight fraction (0.0 if empty or zero mass)

#### compute_mean_end_to_end_distance(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, derive_image_flags: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the mean of the end-to-end distances of all strands in the network.

Every strand of the decomposition counts, including those of zero
length (primary loops which do not wind around the periodic box, and
single-bead chains). Strands are obtained as in
[`get_chains_with_crosslinker()`](#pylimer_tools_cpp.Universe.get_chains_with_crosslinker).

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms (default: 2)
  * **derive_image_flags** – If True (default), ignore the atoms’ image flags
    and derive them along each strand, which requires all bonds to be
    shorter than half the box. If False, use the stored image flags.
* **Returns:**
  Mean end-to-end distance (0.0 if there are no strands)

#### compute_mean_squared_end_to_end_distance(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, only_those_with_two_crosslinkers: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False, derive_image_flags: [bool](https://docs.python.org/3/builtins/functions.html#bool) = True) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the mean square of the end-to-end distances of the strands (incl. crosslinks) in the network.

Every strand of the decomposition counts, including those of zero
length (primary loops which do not wind around the periodic box, and
single-bead chains). Strands are obtained as in
[`get_chains_with_crosslinker()`](#pylimer_tools_cpp.Universe.get_chains_with_crosslinker).

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms (default: 2)
  * **only_those_with_two_crosslinkers** – Whether to only consider strands connecting two distinct crosslinkers
  * **derive_image_flags** – If True (default), ignore the atoms’ image flags
    and derive them along each strand, which requires all bonds to be
    shorter than half the box. If False, use the stored image flags.
* **Returns:**
  Mean squared end-to-end distance (0.0 if there are no strands)

#### compute_mean_strand_length(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the mean number of beads per strand, i.e. the mean number of
atoms of the molecules obtained when omitting the crosslinkers.

* **Parameters:**
  **crosslinker_type** – The type of crosslinker atoms
* **Returns:**
  Mean strand length

#### compute_number_average_molecular_weight(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the number average molecular weight.

#### NOTE
Crosslinkers are ignored completely.

* **Parameters:**
  **crosslinker_type** – The type of crosslinker atoms
* **Returns:**
  Number average molecular weight

#### compute_polydispersity_index(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the polydispersity index:
the weight average molecular weight over the number average molecular weight.

#### compute_temperature(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), dimensions: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3, k_b: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 1.0) → [float](https://docs.python.org/3/builtins/functions.html#float)

Use the velocities per atom to compute the temperature from the kinetic energy of the system.

* **Parameters:**
  * **dimensions** – Number of dimensions (typically 3)
  * **k_b** – Boltzmann constant value
* **Returns:**
  Computed temperature

#### compute_total_mass(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the total mass of this network/universe in whatever mass unit was used when
[`set_masses()`](#pylimer_tools_cpp.Universe.set_masses) was called.

* **Returns:**
  Total mass of the universe

#### compute_weight_average_molecular_weight(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Compute the weight average molecular weight.

#### NOTE
Crosslinkers are ignored completely.

* **Parameters:**
  **crosslinker_type** – The type of crosslinker atoms
* **Returns:**
  Weight average molecular weight

#### compute_weight_fractions(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [float](https://docs.python.org/3/builtins/functions.html#float)]

Compute the weight fractions of each atom type in the network.

If no masses are stored at all, assumes a mass of 1 for each atom.

If the total mass is 0, the fraction of every type is 0.

* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If masses are set, but not for all atom types present.

#### contract_vertices_along_bond_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), bond_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)

Merge vertices along a specific bond type.

May result in new self-loops; use [`simplify()`](#pylimer_tools_cpp.Universe.simplify) to remove them.

* **Parameters:**
  **bond_type** – The bond type to contract along

#### count_atom_types(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Count how often each atom type is present.

* **Returns:**
  Dictionary mapping atom types to their counts

#### count_atoms_in_skin_distance(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), distances: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], unwrapped: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

This is a function that may help you to compute the radial distribution function.
It loops through all atoms and counts neighbors within specified distance ranges.

* **Parameters:**
  * **distances** – The edges of the bins for distance counting
  * **unwrapped** – Whether to measure the distance in unwrapped coordinates or as PBC-corrected distance
* **Returns:**
  Array of counts for each distance bin

#### count_bonds_between_crosslinkers_and_strands(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, ignore_types: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)] = []) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count the bonds between a crosslinker and an atom of another type.
Parallel bonds are counted individually.

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms
  * **ignore_types** – Atom types whose bonds are not counted
* **Returns:**
  Number of bonds

#### count_loop_lengths(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), max_length: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Find all loops (below a specific length) and count the number of atoms involved in them.
Returns the count, how many loops per length are found.

#### count_strands_by_functionality(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), functionality_per_type: [collections.abc.Mapping](https://docs.python.org/3/library/collections.abc.html#collections.abc.Mapping)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], ignore_types: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)] = []) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Count the strands left after omitting the crosslinkers by their number of reactive sites.

The functionality of a strand is the minimum over its atom types,
0 if it consists of `ignore_types` only, and 2 if none of its types is listed.

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms
  * **functionality_per_type** – Dictionary mapping atom types to the functionality of their chains,
    see [`determine_chain_functionality_per_type()`](#pylimer_tools_cpp.Universe.determine_chain_functionality_per_type)
  * **ignore_types** – Atom types without reactive sites
* **Returns:**
  Dictionary mapping the functionality to the number of strands

#### detect_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

Detect angles in the network based on the current bonds.
Return the result in the same format as [`get_angles()`](#pylimer_tools_cpp.Universe.get_angles),
but all angles that are detected in the network, rather than the ones already set.
Note that the angle types are determined by
[`hash_angle_type()`](#pylimer_tools_cpp.Universe.hash_angle_type),
which serves angle types that should be mapped by you back to smaller numbers,
before serving them again to [`add_angles()`](#pylimer_tools_cpp.Universe.add_angles),
if you want to have them written e.g. for LAMMPS.
The type is -1 for angles involving an atom type outside [0, 1000].

* **Returns:**
  Dictionary with detected angle information

#### detect_dihedral_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

Detect dihedral angles in the network based on the current bonds.
Returns all dihedral angles that are detected in the network, rather than the ones already set,
as a dictionary with the keys `dihedral_angle_from`, `dihedral_angle_via1`,
`dihedral_angle_via2`, `dihedral_angle_to` and `dihedral_angle_type`.
Note that the angle types are determined by
[`hash_dihedral_angle_type()`](#pylimer_tools_cpp.Universe.hash_dihedral_angle_type),
which serves angle types that should be mapped by you back to smaller numbers,
before serving them to [`add_dihedral_angles()`](#pylimer_tools_cpp.Universe.add_dihedral_angles),
if you want to have them written e.g. for LAMMPS.
The type is -1 for dihedrals involving an atom type outside [0, 1000].

* **Returns:**
  Dictionary with detected dihedral angle information

#### determine_chain_functionality_per_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Infer the functionality of the chains made up of each atom type
from their bonds to crosslinkers.

* **Parameters:**
  **crosslinker_type** – The type of crosslinker atoms
* **Returns:**
  Dictionary mapping the crosslinker type to the maximum functionality of its atoms,
  and each other type to the maximum number of bonds to crosslinkers over all strands containing the type
  (2 if there are no bonds between crosslinkers and strands at all)

#### determine_effective_functionality_per_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [float](https://docs.python.org/3/builtins/functions.html#float)]

Find the average functionality of each atom type in the network.
Bonds of an atom with itself are not counted.

* **Returns:**
  Dictionary mapping atom types to average functionality

#### determine_functionality_per_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]

Find the maximum functionality of each atom type in the network.
Bonds of an atom with itself are not counted.

* **Returns:**
  Dictionary mapping atom types to maximum functionality

#### displace_atoms(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), displacements: [Annotated](https://docs.python.org/3/library/typing.html#typing.Annotated)[numpy.typing.NDArray[numpy.float64], '[m, 3]', 'flags.f_contiguous']) → [None](https://docs.python.org/3/builtins/constants.html#None)

Add a displacement to the (wrapped) coordinates of every atom.
Image flags are not updated.

* **Parameters:**
  **displacements** – Array of shape (number of atoms, 3), in the order of [`get_atoms()`](#pylimer_tools_cpp.Universe.get_atoms)

#### find_loop_entanglements(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_indices_loop1: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], vertex_indices_loop2: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], edge_indices_loop1: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)] = [], edge_indices_loop2: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)] = []) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.LoopIntersectionInfo](pylimer_tools_cpp.LoopIntersectionInfo.html.md#pylimer_tools_cpp.LoopIntersectionInfo)]

Detect net topological intersections between two closed loops under PBC.

Cancels reverse-wrapping piercings whose net signed linking number is zero.

* **Parameters:**
  * **vertex_indices_loop1** – Ordered vertex indices of loop 1
  * **vertex_indices_loop2** – Ordered vertex indices of loop 2
  * **edge_indices_loop1** – Optional ordered edge indices of loop 1
  * **edge_indices_loop2** – Optional ordered edge indices of loop 2
* **Returns:**
  List of LoopIntersectionInfo entries

#### find_loops(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), max_length: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1, skip_self_loops: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]]]

Decompose the Universe into loops.
The primary index specifies the degree of the loop.

#### CAUTION
There are exponentially many paths between two crosslinkers of a network,
and you may run out of memory when using this function, if your Universe/Network is lattice-like.
You can use the max_length parameter to restrict the algorithm to only search for loops up to a certain length.
Use a negative value to find all loops and paths.

#### find_minimal_order_loop_from(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), loop_start: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), loop_step1: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), max_length: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1, skip_self_loops: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]

Find the loops in the network starting with one connection.

#### WARNING
There are exponentially many paths between two crosslinkers of a network,
and you may run out of memory when using this function, if your Universe/Network is lattice-like.
You can use the max_length parameter to restrict the algorithm to only search for loops up to a certain length.
Use a negative value to find all loops and paths.

* **Parameters:**
  * **loop_start** – The atom ID to start the search from
  * **loop_step1** – The first step to take, i.e., the first bond to follow
  * **max_length** – The maximum length of the loop to find, or -1 for no limit
  * **skip_self_loops** – Whether to skip self-loops (i.e., loops that start and end at the same atom; only relevant if loop_start is equal to loop_step1)
* **Returns:**
  List of loops found

#### get_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

Get all angles added to this network.

Returns a dict of integer arrays: ‘angle_from’, ‘angle_via’, ‘angle_to’
and ‘angle_type’.

#### NOTE
The integer values returned refer to the atom IDs, not the vertex IDs.
Use [`get_vertex_idx_by_atom_id()`](#pylimer_tools_cpp.Universe.get_vertex_idx_by_atom_id) to translate them to vertex IDs.

* **Returns:**
  Dictionary with angle information

#### get_atom(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)

Find an atom by its ID.

* **Parameters:**
  **atom_id** – The ID of the atom to find
* **Returns:**
  The atom with the specified ID

#### get_atom_by_vertex_id(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)

Find an atom by the ID of the vertex of the underlying graph.

* **Parameters:**
  **vertex_id** – The vertex ID to query
* **Returns:**
  The atom at the specified vertex

#### get_atom_id_by_vertex_idx(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the ID of the atom by the vertex ID of the underlying graph.

* **Parameters:**
  **vertex_id** – The vertex index in the underlying graph
* **Returns:**
  The atom ID corresponding to the vertex

#### get_atom_types(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → numpy.typing.NDArray[numpy.int32]

Get all types (each one for each atom) ordered by atom vertex ID.

* **Returns:**
  NumPy array of atom types in vertex order

#### get_atoms(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]

Get all atoms in the universe.

* **Returns:**
  List of all atoms

#### get_atoms_by_degree(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), functionality: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]

Get the atoms that have the specified number of bonds.

#### get_atoms_by_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]

Query all atoms by their type.

#### get_atoms_connected_to(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom: [pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]

Get the atoms connected to a specified atom.

Internally uses [`get_atoms_connected_to()`](#pylimer_tools_cpp.Universe.get_atoms_connected_to).

* **Parameters:**
  **atom** – The atom to query connections for
* **Returns:**
  List of connected atoms

#### get_atoms_connected_to_vertex(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_idx: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)]

Get the atoms connected to a specified vertex ID.

* **Parameters:**
  **vertex_idx** – The vertex index to query
* **Returns:**
  List of connected atoms

#### get_bonds(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

Get all bonds. Returns a dict of integer arrays: ‘bond_from’, ‘bond_to’ and ‘bond_type’.
The order is not necessarily related to any structural characteristic.

* **Returns:**
  Dictionary with bond information

#### get_box(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [pylimer_tools_cpp.Box](pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box)

Get the underlying bounding box object.

* **Returns:**
  The simulation box

#### get_chains_with_crosslinker(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Molecule](pylimer_tools_cpp.Molecule.html.md#pylimer_tools_cpp.Molecule)]

Decompose the Universe into strands (molecules, which could be either chains, or even lonely atoms), without omitting the crosslinkers
(as in [`get_molecules()`](#pylimer_tools_cpp.Universe.get_molecules)).
In turn, e.g. for a tetrafunctional crosslinker, it will be 4 times in the resulting molecules.

#### NOTE
Crosslinkers without bonds to non-crosslinkers are not returned
(i.e., single crosslinkers, are not counted as strands).

* **Parameters:**
  **crosslinker_type** – The type of crosslinker atoms
* **Returns:**
  List of chains including crosslinkers

#### get_cluster_masses(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → numpy.typing.NDArray[numpy.float64]

Get the total mass of each connected component (cluster) of the universe,
in the order of [`get_cluster_sizes()`](#pylimer_tools_cpp.Universe.get_cluster_sizes).

* **Returns:**
  Array of masses

#### get_cluster_sizes(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

Get the number of atoms in each connected component (cluster) of the universe.

* **Returns:**
  List of atom counts per connected component

#### get_clusters(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)]

Get the components of the universe that are not connected to each other.
Returns a list of [`Universe`](#pylimer_tools_cpp.Universe) objects.
Unconnected, free atoms/beads become their own [`Universe`](#pylimer_tools_cpp.Universe).

* **Returns:**
  List of disconnected Universe components

#### get_dihedral_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

Get all dihedral angles added to this network.

Returns a dict of integer arrays: ‘dihedral_angle_from’,
‘dihedral_angle_via1’, ‘dihedral_angle_via2’, ‘dihedral_angle_to’
(all atom IDs) and ‘dihedral_angle_type’.

* **Returns:**
  Dictionary with dihedral angle information

#### get_edge_ids_from(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

Get the edge IDs incident to a specific vertex.

* **Parameters:**
  **vertex_id** – The ID of the vertex to query
* **Returns:**
  List of edge IDs connected to the vertex

#### get_edge_ids_from_to(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id_from: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), vertex_id_to: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[int](https://docs.python.org/3/builtins/functions.html#int)]

Get the edge IDs of all edges between two specific vertices.

* **Parameters:**
  * **vertex_id_from** – The starting vertex ID
  * **vertex_id_to** – The ending vertex ID
* **Returns:**
  List of edge IDs connecting the two vertices

#### get_edges(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[str](https://docs.python.org/3/builtins/stdtypes.html#str), [numpy.ndarray](https://numpy.org/doc/stable/reference/generated/numpy.ndarray.html#numpy.ndarray)]

Get all edges. Returns a dict of integer arrays: ‘edge_from’, ‘edge_to’ and ‘edge_type’.
The order is not necessarily related to any structural characteristic.

#### NOTE
The integer values returned refer to the vertex IDs, not the atom IDs.
Use [`get_atom_id_by_vertex_idx()`](#pylimer_tools_cpp.Universe.get_atom_id_by_vertex_idx) to translate them to atom IDs, or
[`get_bonds()`](#pylimer_tools_cpp.Universe.get_bonds) to have that done for you.

#### NOTE
‘edge_from’ and ‘edge_to’ are unsigned 32-bit integers. Convert them, e.g., with
`.astype(np.int64)`, before computing differences or products, which wrap around otherwise.

* **Returns:**
  Dictionary with edge information

#### get_functionalities_of_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → numpy.typing.NDArray[numpy.int32]

Get the functionality of each atom of one type, in the order of
[`get_atoms_by_type()`](#pylimer_tools_cpp.Universe.get_atoms_by_type).
Bonds of an atom with itself are not counted, parallel bonds are counted individually.

* **Parameters:**
  **atom_type** – The type of the atoms
* **Returns:**
  Array of functionalities

#### get_masses(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [dict](https://docs.python.org/3/builtins/stdtypes.html#dict)[[int](https://docs.python.org/3/builtins/functions.html#int), [float](https://docs.python.org/3/builtins/functions.html#float)]

Get the mass of one atom per type.

* **Returns:**
  Dictionary mapping atom types to masses

#### get_molecules(\*args, \*\*kwargs)

Overloaded function.

1. get_molecules(self: pylimer_tools_cpp.Universe, atom_type_to_omit: typing.SupportsInt | typing.SupportsIndex = -1) -> list[pylimer_tools_cpp.Molecule]
   > Decompose the Universe into molecules, which could be either chains, networks, or even lonely atoms.

   > Reduces the Universe to a list of molecules.
   > Specify the atom_type_to_omit to an existing type ID,
   > then those atoms will be omitted, and this function returns chains instead.
   > * **param atom_type_to_omit:**
   >   The type of atom to omit from the universe to end up with the desired molecules (e.g., the type of the crosslinkers).
   > * **return:**
   >   List of molecules
2. get_molecules(self: pylimer_tools_cpp.Universe, atom_types_to_omit: collections.abc.Sequence[typing.SupportsInt | typing.SupportsIndex]) -> list[pylimer_tools_cpp.Molecule]
   > Decompose the Universe into molecules by omitting all atoms whose type is in `atom_types_to_omit`.
   > * **param atom_types_to_omit:**
   >   List of atom types to omit (e.g., multiple crosslinker types).
   > * **return:**
   >   List of molecules

#### get_network_of_crosslinker(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)

Reduce the network to contain only crosslinkers, replacing all the strands with a single bond.
Useful e.g. to reduce the memory usage and runtime of
[`find_loops()`](#pylimer_tools_cpp.Universe.find_loops) or
[`has_infinite_strand()`](#pylimer_tools_cpp.Universe.has_infinite_strand).

Further use [`simplify()`](#pylimer_tools_cpp.Universe.simplify) to remove primary loops.

* **Parameters:**
  **crosslinker_type** – The type of crosslinker atoms
* **Returns:**
  Reduced network containing only crosslinkers

#### get_nr_of_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Query the number of angles that have been added to this universe.

#### get_nr_of_atoms(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Query the number of atoms in this universe.

* **Returns:**
  Number of atoms

#### get_nr_of_bonds(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Query the number of bonds associated with this universe.

#### get_nr_of_bonds_of_atom(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count the number of immediate neighbors of an atom, specified by its ID.

* **Parameters:**
  **atom_id** – The ID of the atom to query
* **Returns:**
  Number of bonds connected to the atom

#### get_nr_of_bonds_of_vertex(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count the number of immediate neighbors of an atom, specified by its vertex ID.

* **Parameters:**
  **vertex_id** – The vertex ID of the atom to query
* **Returns:**
  Number of bonds connected to the vertex

#### get_nr_of_clusters(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count the number of disconnected components (clusters) in the universe
without constructing sub-Universe objects.

* **Returns:**
  Number of connected components

#### get_nr_of_dihedral_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Query the number of dihedral angles that have been added to this universe.

#### get_nr_of_edges_from_to(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id_from: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), vertex_id_to: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), max_length: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the number of edges in the shortest path between two specific vertices.

If max_length is provided and positive, it will only consider paths up to that length.

* **Parameters:**
  * **vertex_id_from** – The starting vertex ID
  * **vertex_id_to** – The ending vertex ID
  * **max_length** – Maximum path length to consider (default: -1 for no limit)
* **Returns:**
  Number of edges in shortest path, or -1 if no path exists

#### get_nr_of_molecules(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_type_to_omit: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1) → [int](https://docs.python.org/3/builtins/functions.html#int)

Count the number of molecules obtained when omitting `atom_type_to_omit`,
without materializing Molecule objects unless already cached.

* **Parameters:**
  **atom_type_to_omit** – The atom type to omit (default: -1, omit none).
* **Returns:**
  Number of molecules

#### get_timestep(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Query the timestep when this universe was captured.

#### get_vertex_degrees(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → numpy.typing.NDArray[numpy.int32]

Get the degree (functionality) of each vertex.

* **Returns:**
  NumPy array of vertex degrees

#### get_vertex_idx_by_atom_id(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Get the vertex ID of the underlying graph for an atom with a specified ID.

* **Parameters:**
  **atom_id** – The atom ID to look up
* **Returns:**
  The vertex index corresponding to the atom

#### get_volume(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [float](https://docs.python.org/3/builtins/functions.html#float)

Query the volume of the underlying bounding box.

* **Returns:**
  The volume of the simulation box

#### has_atom_with_id(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether this universe contains an atom with the specified ID.

* **Parameters:**
  **atom_id** – The atom ID to check
* **Returns:**
  True if the atom exists in this universe, False otherwise

#### has_infinite_strand(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), max_length: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1) → [bool](https://docs.python.org/3/builtins/functions.html#bool)

Check whether there is a strand (with crosslinker) in the universe that loops through periodic images without coming back.

> #### WARNING
> There are exponentially many paths between two crosslinkers of a network,
> and you may run out of memory when using this function, if your Universe/Network is lattice-like.
* **Parameters:**
  * **crosslinker_type** – Atom type considered a crosslinker (kept for API compatibility)
  * **max_length** – Maximum cycle length to consider (-1 for no limit)
* **Returns:**
  True if infinite strands are detected, False otherwise

#### hash_angle_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), angle_from: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), angle_via: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), angle_to: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Convert the three integers to one long number/hash.
Used internally for duplicate detection.

* **Parameters:**
  * **angle_from** – Atom type (not ID) of the first atom in the angle
  * **angle_via** – Atom type of the middle atom
  * **angle_to** – Atom type of the last atom
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a type is outside [0, 1000]
* **Returns:**
  Hash value for the angle type

#### hash_dihedral_angle_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), angle_from: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), angle_via1: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), angle_via2: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), angle_to: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [int](https://docs.python.org/3/builtins/functions.html#int)

Convert the four integers to one long number/hash.
Used internally for duplicate detection.

* **Parameters:**
  * **angle_from** – Atom type (not ID) of the first atom in the dihedral
  * **angle_via1** – Atom type of the second atom
  * **angle_via2** – Atom type of the third atom
  * **angle_to** – Atom type of the fourth atom
* **Raises:**
  [**ValueError**](https://docs.python.org/3/builtins/exceptions.html#ValueError) – If a type is outside [0, 1000]
* **Returns:**
  Hash value for the dihedral angle type

#### identify_active_atoms(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[bool](https://docs.python.org/3/builtins/functions.html#bool)]

Identify which atoms belong to the topologically active 2-core of the network.

Atoms on pruned leaves, dangling branches, and soluble components will have false.

#### NOTE
Uses [`peel_topological_leaves()`](pylimer_tools_cpp.peel_topological_leaves.html.md#pylimer_tools_cpp.peel_topological_leaves) and is therefore purely topological
(ignores coordinates and PBC). Local (non-PBC) primary loops and isolated
multi-crosslinker cycles are still marked `True`, while crosslinker-less
PBC-spanning rings are marked `False`.

* **Parameters:**
  **crosslinker_type** – Type ID of crosslinker atoms (default: 2)
* **Returns:**
  Boolean vector of length get_nr_of_atoms() (indexed by vertex index)

#### interpolate_edges(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), interpolation_factor: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[tuple](https://docs.python.org/3/builtins/stdtypes.html#tuple)[[int](https://docs.python.org/3/builtins/functions.html#int), [int](https://docs.python.org/3/builtins/functions.html#int)]]

Get more or less edges than currently present, interpolating between junctions.

* **Parameters:**
  * **crosslinker_type** – The type of crosslinker atoms
  * **interpolation_factor** – Factor for edge interpolation
* **Returns:**
  Interpolated edge structure

#### peel_topological_leaves(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [list](https://docs.python.org/3/builtins/stdtypes.html#list)[[bool](https://docs.python.org/3/builtins/functions.html#bool)]

Peel 1-core dangling trees and subgraphs from the network topology.

Returns a boolean vector indicating for each strand whether it is ignored (pruned).

#### NOTE
Purely topological (2-core peeling on crosslinker connectivity); it does not
inspect coordinates or periodic boundary conditions (PBC). Crosslinker-less
solvent rings are always pruned (even if PBC-spanning), whereas primary loops
and multi-crosslinker cycles are always kept (even if local / non-PBC, since
a primary loop can still become elastically active when an entanglement or
slip-link is associated with it).
Use [`MEHPSimulator`](pylimer_tools_cpp.MEHPSimulator.html.md#pylimer_tools_cpp.MEHPSimulator) with
`assume_box_large_enough=False` to separate PBC-spanning (or entangled)
active loops from local zero-tension loops.

* **Parameters:**
  **crosslinker_type** – Type ID of crosslinker atoms (default: 2)
* **Returns:**
  Vector of booleans where true means the strand is pruned/ignored

#### remove_all_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove all angles from the Universe.
This will not remove the atoms or bonds, just the angles.

#### WARNING
This will not remove dihedral angles, use [`remove_all_dihedral_angles()`](#pylimer_tools_cpp.Universe.remove_all_dihedral_angles) for that.

#### remove_all_dihedral_angles(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove all dihedral angles from the Universe.
This will not remove the atoms or bonds, just the stored dihedral angles.

#### remove_atoms(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_ids: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove atoms and all associated bonds by their atom IDs.

* **Parameters:**
  **atom_ids** – Vector of atom IDs to remove

#### remove_bonds(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), bonds_from: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)], bonds_to: [collections.abc.Sequence](https://docs.python.org/3/library/collections.abc.html#collections.abc.Sequence)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove bonds by their connected atom IDs.

* **Parameters:**
  * **bonds_from** – Vector of starting atom IDs
  * **bonds_to** – Vector of ending atom IDs

#### remove_bonds_by_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), bond_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove bonds with a specific type.

* **Parameters:**
  **bond_type** – The bond type to remove

#### replace_atom(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), replacement_atom: [pylimer_tools_cpp.Atom](pylimer_tools_cpp.Atom.html.md#pylimer_tools_cpp.Atom)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Replace the properties of an atom with the properties of another given atom.

* **Parameters:**
  * **atom_id** – ID of the atom to replace
  * **replacement_atom** – The atom with new properties

#### replace_atom_type(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), new_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Replace the type of an atom with another type.

* **Parameters:**
  * **atom_id** – ID of the atom to modify
  * **new_type** – The new atom type

#### resample_velocities(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), mean: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), variance: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), seed: [str](https://docs.python.org/3/builtins/stdtypes.html#str) = '', is_2d: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Resample velocities for atoms in the universe.

* **Parameters:**
  * **mean** – Mean velocity
  * **variance** – Velocity variance
  * **seed** – Random seed for velocity generation
  * **is_2d** – Whether to omit sampling the z direction

#### set_box(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), box: [pylimer_tools_cpp.Box](pylimer_tools_cpp.Box.html.md#pylimer_tools_cpp.Box), rescale_atoms: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Override the currently assigned box with the one specified.

* **Parameters:**
  * **box** – The new box to assign
  * **rescale_atoms** – Whether to rescale atom positions

#### set_box_lengths(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), lx: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), ly: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), lz: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), rescale_atoms: [bool](https://docs.python.org/3/builtins/functions.html#bool) = False) → [None](https://docs.python.org/3/builtins/constants.html#None)

Override the currently assigned box with one with the side lengths specified.

* **Parameters:**
  * **lx** – Length in x direction
  * **ly** – Length in y direction
  * **lz** – Length in z direction
  * **rescale_atoms** – Whether to rescale atom positions

#### set_mass(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), atom_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), mass: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the mass for a specific atom type.

* **Parameters:**
  * **atom_type** – The atom type to set mass for
  * **mass** – The mass value to assign

#### set_masses(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), mass_per_type: [collections.abc.Mapping](https://docs.python.org/3/library/collections.abc.html#collections.abc.Mapping)[[SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)]) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the mass per type of atom.

* **Parameters:**
  **mass_per_type** – Map of atom types to their masses

#### set_timestep(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), timestep: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set the timestep when this Universe was captured.

* **Parameters:**
  **timestep** – The timestep value

#### set_vertex_property(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), vertex_id: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex), property_name: [str](https://docs.python.org/3/builtins/stdtypes.html#str), value: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Set a specific property for a specific vertex.

* **Parameters:**
  * **vertex_id** – The vertex ID to modify
  * **property_name** – Name of the property to set
  * **value** – Value to assign to the property

#### simplify(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe)) → [None](https://docs.python.org/3/builtins/constants.html#None)

Remove self links and double bonds. This function is called
automatically after adding bonds.

This operation cleans up the graph structure by removing
redundant connections.

#### to_crosslinker_universe(self: [pylimer_tools_cpp.Universe](#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2) → [pylimer_tools_cpp.CrosslinkerUniverse](pylimer_tools_cpp.CrosslinkerUniverse.html.md#pylimer_tools_cpp.CrosslinkerUniverse)

Convert this Universe into a CrosslinkerUniverse representation.

Extracts all crosslinkers and strands, lining up beads deterministically.

#### WARNING
Only wrapped crosslinker coordinates are kept: the periodic
winding of the strands (image flags, or the path along the bead
contour) is lost. All distances computed on the result use the
minimum image of the crosslinker positions, so strands longer
than half the box are folded back, and primary loops that wind
around the box have zero length.

* **Parameters:**
  **crosslinker_type** – Type ID of crosslinker atoms (default: 2)
* **Returns:**
  CrosslinkerUniverse struct
