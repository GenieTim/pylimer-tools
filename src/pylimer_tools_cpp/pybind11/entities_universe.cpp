#include "../calc/InternalCoordinates.h"
#include "../calc/UniverseStats.h"
#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/EntityTypes.h"
#include "../entities/Molecule.h"
#include "../entities/Universe.h"
#include "../entities/UniverseSerialization.h"
#include "../sim/MEHPUtilityStructures.h"
#include "../topo/ActiveNetwork.h"
#include "../topo/Decomposition.h"
#include "../topo/LoopAnalysis.h"
#include "../utils/CerealUtils.h"
#include "../utils/CrosslinkerUniverseStats.h"
#include "ArrayConversions.h"
#include "GilRelease.h"

#include <map>
#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <string>
#include <vector>

namespace py = pybind11;
using namespace pylimer_tools::entities;
using pylimer_tools::bindings::bondListToDict;
using pylimer_tools::bindings::edgeListToDict;
using pylimer_tools::bindings::IntArrayDict;
using pylimer_tools::bindings::ReleaseGil;
using pylimer_tools::bindings::toArray;
using pylimer_tools::bindings::toIntArray;

namespace {

[[nodiscard]] IntArrayDict
angleListToDict(AngleList angles)
{
  IntArrayDict result;
  result["angle_from"] = toIntArray(std::move(angles.from));
  result["angle_via"] = toIntArray(std::move(angles.via));
  result["angle_to"] = toIntArray(std::move(angles.to));
  result["angle_type"] = toIntArray(std::move(angles.type));
  return result;
}

[[nodiscard]] IntArrayDict
dihedralListToDict(DihedralList dihedrals)
{
  IntArrayDict result;
  result["dihedral_angle_from"] = toIntArray(std::move(dihedrals.from));
  result["dihedral_angle_via1"] = toIntArray(std::move(dihedrals.via1));
  result["dihedral_angle_via2"] = toIntArray(std::move(dihedrals.via2));
  result["dihedral_angle_to"] = toIntArray(std::move(dihedrals.to));
  result["dihedral_angle_type"] = toIntArray(std::move(dihedrals.type));
  return result;
}

} // namespace

void
init_pylimer_bound_universe(py::module_& m)
{
  py::class_<Universe, py::smart_holder>(m,
                                         "Universe",
                                         R"pbdoc(
    Represents a full Polymer Network structure, a collection of molecules.
    
    This is the main class for representing molecular systems, containing
    atoms, bonds, angles, and the simulation box.
    )pbdoc",
                                         py::module_local())
    .def(py::init<const Box&>(),
         R"pbdoc(
         Instantiate this Universe with a simulation Box (orthogonal or triclinic).

         :param box: Simulation Box
         )pbdoc",
         py::arg("box"))
    .def(py::init<const double, const double, const double>(),
         R"pbdoc(
         Instantiate this Universe (Collection of Molecules) providing the box lengths.
         
         :param Lx: Box length in x direction
         :param Ly: Box length in y direction
         :param Lz: Box length in z direction
         )pbdoc",
         py::arg("Lx"),
         py::arg("Ly"),
         py::arg("Lz"))
    // setters
    .def("add_atoms",
         py::overload_cast<const std::vector<AtomId>&,
                           const std::vector<int>&,
                           const std::vector<double>&,
                           const std::vector<double>&,
                           const std::vector<double>&,
                           const std::vector<int>&,
                           const std::vector<int>&,
                           const std::vector<int>&>(&Universe::addAtoms),
         R"pbdoc(
         Add atoms to the Universe, vertices to the underlying graph.
         
         :param ids: Vector of atom IDs
         :param types: Vector of atom types
         :param x: Vector of x coordinates
         :param y: Vector of y coordinates
         :param z: Vector of z coordinates
         :param nx: Vector of periodic image flags in x direction
         :param ny: Vector of periodic image flags in y direction
         :param nz: Vector of periodic image flags in z direction
         )pbdoc",
         py::arg("ids"),
         py::arg("types"),
         py::arg("x"),
         py::arg("y"),
         py::arg("z"),
         py::arg("nx"),
         py::arg("ny"),
         py::arg("nz"),
         ReleaseGil())
    .def("remove_atoms",
         &Universe::removeAtoms,
         R"pbdoc(
          Remove atoms and all associated bonds by their atom IDs. 
          
          :param atom_ids: Vector of atom IDs to remove
          )pbdoc",
         py::arg("atom_ids"),
         ReleaseGil())
    .def("replace_atom",
         &Universe::replaceAtom,
         R"pbdoc(
          Replace the properties of an atom with the properties of another given atom.
          
          :param atom_id: ID of the atom to replace
          :param replacement_atom: The atom with new properties
          )pbdoc",
         py::arg("atom_id"),
         py::arg("replacement_atom"))
    .def("displace_atoms",
         &Universe::displaceAtoms,
         R"pbdoc(
          Add a displacement to the (wrapped) coordinates of every atom.
          Image flags are not updated.

          :param displacements: Array of shape (number of atoms, 3), in the order of :meth:`get_atoms`
          )pbdoc",
         py::arg("displacements"))
    .def("replace_atom_type",
         &Universe::replaceAtomType,
         R"pbdoc(
          Replace the type of an atom with another type.
          
          :param atom_id: ID of the atom to modify
          :param new_type: The new atom type
          )pbdoc",
         py::arg("atom_id"),
         py::arg("new_type"))
    .def("resample_velocities",
         &Universe::resampleVelocities,
         R"pbdoc(
         Resample velocities for atoms in the universe.
         
         :param mean: Mean velocity
         :param variance: Velocity variance
         :param seed: Random seed for velocity generation
         :param is_2d: Whether to omit sampling the z direction
         )pbdoc",
         py::arg("mean"),
         py::arg("variance"),
         py::arg("seed") = "",
         py::arg("is_2d") = false)
    .def("clear_caches",
         &Universe::clearCaches,
         R"pbdoc(
         Clear internal caches of decomposed molecules and chains with crosslinkers to reclaim memory.
         )pbdoc")
    .def(
      "add_bonds",
      py::overload_cast<const std::vector<AtomId>&, const std::vector<AtomId>&>(
        &Universe::addBonds),
      R"pbdoc(
         Add bonds to the underlying atoms, edges to the underlying graph. 
         If the connected atoms are not found, the bonds are silently skipped.
         
         :param bonds_from: Vector of atom IDs for bond start points
         :param bonds_to: Vector of atom IDs for bond end points
         )pbdoc",
      py::arg("bonds_from"),
      py::arg("bonds_to"),
      ReleaseGil())
    .def("add_bonds",
         py::overload_cast<const size_t,
                           const std::vector<AtomId>&,
                           const std::vector<AtomId>&,
                           const std::vector<int>&,
                           const bool,
                           const bool>(&Universe::addBonds),
         R"pbdoc(
         Add bonds to the underlying atoms, edges to the underlying graph.
         
         :param nr_of_bonds: Number of bonds to add
         :param bonds_from: Vector of atom IDs for bond start points
         :param bonds_to: Vector of atom IDs for bond end points
         :param bond_types: Vector of bond types
         :param ignore_non_existent_atoms: Whether to skip bonds to non-existent atoms
         :param simplify_universe: Whether to simplify the universe after adding bonds
         )pbdoc",
         py::arg("nr_of_bonds"),
         py::arg("bonds_from"),
         py::arg("bonds_to"),
         py::arg("bond_types"),
         py::arg("ignore_non_existent_atoms") = false,
         py::arg("simplify_universe") = true,
         ReleaseGil())
    .def("add_bonds_with_types",
         py::overload_cast<const std::vector<AtomId>&,
                           const std::vector<AtomId>&,
                           const std::vector<int>&>(&Universe::addBonds),
         R"pbdoc(
         Add bonds to the underlying atoms, edges to the underlying graph. 
         If the connected atoms are not found, the bonds are silently skipped.
         
         :param bonds_from: Vector of atom IDs for bond start points
         :param bonds_to: Vector of atom IDs for bond end points
         :param bond_types: Vector of bond types
         )pbdoc",
         py::arg("bonds_from"),
         py::arg("bonds_to"),
         py::arg("bond_types"),
         ReleaseGil())
    .def("remove_bonds",
         &Universe::removeBonds,
         R"pbdoc(
          Remove bonds by their connected atom IDs. 
          
          :param bonds_from: Vector of starting atom IDs
          :param bonds_to: Vector of ending atom IDs
          )pbdoc",
         py::arg("bonds_from"),
         py::arg("bonds_to"),
         ReleaseGil())
    .def("remove_bonds_by_type",
         &Universe::removeBondsOfType,
         R"pbdoc(
          Remove bonds with a specific type. 
          
          :param bond_type: The bond type to remove
          )pbdoc",
         py::arg("bond_type"),
         ReleaseGil())
    .def("add_angles",
         &Universe::addAngles,
         R"pbdoc(
         Add angles to the Universe. No relation to the underlying graph, 
         just a method to preserve read & write capabilities.
         
         :param angles_from: Vector of atom IDs for angle start points
         :param angles_via: Vector of atom IDs for angle middle points
         :param angles_to: Vector of atom IDs for angle end points
         :param angle_types: Vector of angle types
         )pbdoc",
         py::arg("angles_from"),
         py::arg("angles_via"),
         py::arg("angles_to"),
         py::arg("angle_types"))
    .def("add_dihedral_angles",
         &Universe::addDihedralAngles,
         R"pbdoc(
         Add dihedral angles to the Universe. No relation to the underlying graph, 
         just a method to preserve read & write capabilities.
         
         :param angles_from: Vector of atom IDs for dihedral start points
         :param angles_via1: Vector of atom IDs for first middle points
         :param angles_via2: Vector of atom IDs for second middle points
         :param angles_to: Vector of atom IDs for dihedral end points
         :param angle_types: Vector of dihedral angle types
         )pbdoc",
         py::arg("angles_from"),
         py::arg("angles_via1"),
         py::arg("angles_via2"),
         py::arg("angles_to"),
         py::arg("angle_types"))
    .def("remove_all_angles", &Universe::removeAllAngles, R"pbdoc(
          Remove all angles from the Universe. 
          This will not remove the atoms or bonds, just the angles.
          
          .. warning::
            This will not remove dihedral angles, use :meth:`~pylimer_tools_cpp.Universe.remove_all_dihedral_angles` for that.
     )pbdoc")
    .def(
      "remove_all_dihedral_angles", &Universe::removeAllDihedralAngles, R"pbdoc(
          Remove all dihedral angles from the Universe. 
          This will not remove the atoms or bonds, just the stored dihedral angles.
     )pbdoc")
    .def(
      "hash_angle_type",
      [](const Universe&,
         const int angleFrom,
         const int angleVia,
         const int angleTo) {
        return Universe::hashAngleType(angleFrom, angleVia, angleTo);
      },
      R"pbdoc(
          Convert the three integers to one long number/hash.
          Used internally for duplicate detection.
          
          :param angle_from: Atom type (not ID) of the first atom in the angle
          :param angle_via: Atom type of the middle atom
          :param angle_to: Atom type of the last atom
          :raises ValueError: If a type is outside [0, 1000]
          :return: Hash value for the angle type
     )pbdoc",
      py::arg("angle_from"),
      py::arg("angle_via"),
      py::arg("angle_to"))
    .def(
      "hash_dihedral_angle_type",
      [](const Universe&,
         const int angleFrom,
         const int angleVia1,
         const int angleVia2,
         const int angleTo) {
        return Universe::hashDihedralAngleType(
          angleFrom, angleVia1, angleVia2, angleTo);
      },
      R"pbdoc(
          Convert the four integers to one long number/hash.
          Used internally for duplicate detection.
          
          :param angle_from: Atom type (not ID) of the first atom in the dihedral
          :param angle_via1: Atom type of the second atom
          :param angle_via2: Atom type of the third atom
          :param angle_to: Atom type of the fourth atom
          :raises ValueError: If a type is outside [0, 1000]
          :return: Hash value for the dihedral angle type
     )pbdoc",
      py::arg("angle_from"),
      py::arg("angle_via1"),
      py::arg("angle_via2"),
      py::arg("angle_to"))
    .def("set_masses",
         &Universe::setMasses,
         R"pbdoc(
         Set the mass per type of atom.
         
         :param mass_per_type: Map of atom types to their masses
         )pbdoc",
         py::arg("mass_per_type"))
    .def("set_mass",
         &Universe::setMassForType,
         R"pbdoc(
         Set the mass for a specific atom type.
         
         :param atom_type: The atom type to set mass for
         :param mass: The mass value to assign
         )pbdoc",
         py::arg("atom_type"),
         py::arg("mass"))
    .def("set_timestep",
         &Universe::setTimestep,
         R"pbdoc(
         Set the timestep when this Universe was captured.
         
         :param timestep: The timestep value
         )pbdoc",
         py::arg("timestep"))
    .def("set_box_lengths",
         &Universe::setBoxLengths,
         R"pbdoc(
          Override the currently assigned box with one with the side lengths specified.
          
          :param lx: Length in x direction
          :param ly: Length in y direction
          :param lz: Length in z direction
          :param rescale_atoms: Whether to rescale atom positions
          )pbdoc",
         py::arg("lx"),
         py::arg("ly"),
         py::arg("lz"),
         py::arg("rescale_atoms") = false)
    .def("set_box",
         &Universe::setBox,
         R"pbdoc(
          Override the currently assigned box with the one specified.
          
          :param box: The new box to assign
          :param rescale_atoms: Whether to rescale atom positions
          )pbdoc",
         py::arg("box"),
         py::arg("rescale_atoms") = false)
    .def("set_vertex_property",
         &Universe::setPropertyValue,
         R"pbdoc(
          Set a specific property for a specific vertex.
          
          :param vertex_id: The vertex ID to modify
          :param property_name: Name of the property to set
          :param value: Value to assign to the property
          )pbdoc",
         py::arg("vertex_id"),
         py::arg("property_name"),
         py::arg("value"))
    // getters
    .def("get_clusters",
         &pylimer_tools::topo::getClusters,
         R"pbdoc(
          Get the components of the universe that are not connected to each other.
          Returns a list of :class:`~pylimer_tools_cpp.Universe` objects.
          Unconnected, free atoms/beads become their own :class:`~pylimer_tools_cpp.Universe`.
          
          :return: List of disconnected Universe components
          )pbdoc",
         ReleaseGil())
    .def("get_nr_of_clusters",
         &pylimer_tools::topo::getNrOfClusters,
         R"pbdoc(
          Count the number of disconnected components (clusters) in the universe
          without constructing sub-Universe objects.

          :return: Number of connected components
          )pbdoc",
         ReleaseGil())
    .def("get_cluster_sizes",
         &pylimer_tools::topo::getClusterSizes,
         R"pbdoc(
          Get the number of atoms in each connected component (cluster) of the universe.

          :return: List of atom counts per connected component
          )pbdoc",
         ReleaseGil())
    .def("get_molecules",
         py::overload_cast<int>(&Universe::getMolecules, py::const_),
         R"pbdoc(
          Decompose the Universe into molecules, which could be either chains, networks, or even lonely atoms.
          
          Reduces the Universe to a list of molecules. 
          Specify the atom_type_to_omit to an existing type ID, 
          then those atoms will be omitted, and this function returns chains instead.

          :param atom_type_to_omit: The type of atom to omit from the universe to end up with the desired molecules (e.g., the type of the crosslinkers).
          :return: List of molecules
          )pbdoc",
         py::arg("atom_type_to_omit") = -1,
         ReleaseGil())
    .def("get_molecules",
         py::overload_cast<const std::vector<int>&>(&Universe::getMolecules,
                                                    py::const_),
         R"pbdoc(
          Decompose the Universe into molecules by omitting all atoms whose type is in ``atom_types_to_omit``.

          :param atom_types_to_omit: List of atom types to omit (e.g., multiple crosslinker types).
          :return: List of molecules
          )pbdoc",
         py::arg("atom_types_to_omit"),
         ReleaseGil())
    .def("get_nr_of_molecules",
         &pylimer_tools::topo::getNrOfMolecules,
         R"pbdoc(
          Count the number of molecules obtained when omitting ``atom_type_to_omit``,
          without materializing Molecule objects unless already cached.

          :param atom_type_to_omit: The atom type to omit (default: -1, omit none).
          :return: Number of molecules
          )pbdoc",
         py::arg("atom_type_to_omit") = -1,
         ReleaseGil())
    .def(
      "get_atoms_connected_to_vertex",
      [](const Universe& u, const VertexIdx vertexIdx) {
        return u.getAtomsConnectedTo(u.getAtomIdByIdx(vertexIdx));
      },
      R"pbdoc(
            Get the atoms connected to a specified vertex ID.
            
            :param vertex_idx: The vertex index to query
            :return: List of connected atoms
            )pbdoc",
      py::arg("vertex_idx"))
    .def("get_atoms_connected_to",
         &Universe::getConnectedAtoms,
         R"pbdoc(
            Get the atoms connected to a specified atom.

            Internally uses :meth:`~pylimer_tools_cpp.Universe.get_atoms_connected_to`.
            
            :param atom: The atom to query connections for
            :return: List of connected atoms
            )pbdoc",
         py::arg("atom"))
    .def("get_atoms_by_degree",
         &Universe::getAtomsOfDegree,
         R"pbdoc(
            Get the atoms that have the specified number of bonds.
            )pbdoc",
         py::arg("functionality"))
    .def(
      "get_vertex_degrees",
      [](const Universe& u) { return toIntArray(u.getVertexDegrees()); },
      R"pbdoc(
          Get the degree (functionality) of each vertex.

          :return: NumPy array of vertex degrees
     )pbdoc")
    .def("count_loop_lengths",
         &pylimer_tools::topo::countLoopLengths,
         R"pbdoc(
          Find all loops (below a specific length) and count the number of atoms involved in them.
          Returns the count, how many loops per length are found.
         )pbdoc",
         py::arg("max_length") = -1,
         ReleaseGil())
    .def("find_loops",
         &pylimer_tools::topo::findLoopsOfAtoms,
         R"pbdoc(
            Decompose the Universe into loops.
            The primary index specifies the degree of the loop.

            CAUTION:
               There are exponentially many paths between two crosslinkers of a network,
               and you may run out of memory when using this function, if your Universe/Network is lattice-like. 
               You can use the `max_length` parameter to restrict the algorithm to only search for loops up to a certain length.
               Use a negative value to find all loops and paths.
            )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("max_length") = -1,
         py::arg("skip_self_loops") = false,
         ReleaseGil())
    .def("find_minimal_order_loop_from",
         &pylimer_tools::topo::findMinimalOrderLoopFrom,
         R"pbdoc(
            Find the loops in the network starting with one connection.

            .. warning::
               There are exponentially many paths between two crosslinkers of a network,
               and you may run out of memory when using this function, if your Universe/Network is lattice-like. 
               You can use the `max_length` parameter to restrict the algorithm to only search for loops up to a certain length.
               Use a negative value to find all loops and paths.

            :param loop_start: The atom ID to start the search from
            :param loop_step1: The first step to take, i.e., the first bond to follow
            :param max_length: The maximum length of the loop to find, or -1 for no limit
            :param skip_self_loops: Whether to skip self-loops (i.e., loops that start and end at the same atom; only relevant if `loop_start` is equal to `loop_step1`)
            :return: List of loops found
            )pbdoc",
         py::arg("loop_start"),
         py::arg("loop_step1"),
         py::arg("max_length") = -1,
         py::arg("skip_self_loops") = false,
         ReleaseGil())
    .def("count_atom_types",
         &pylimer_tools::calc::countAtomTypes,
         R"pbdoc(
          Count how often each atom type is present.
          
          :return: Dictionary mapping atom types to their counts
     )pbdoc",
         ReleaseGil())
    .def("count_atoms_in_skin_distance",
         &pylimer_tools::calc::countAtomsInSkinDistance,
         R"pbdoc(
          This is a function that may help you to compute the radial distribution function.
          It loops through all atoms and counts neighbors within specified distance ranges.

          :param distances: The edges of the bins for distance counting
          :param unwrapped: Whether to measure the distance in unwrapped coordinates or as PBC-corrected distance
          :return: Array of counts for each distance bin
     )pbdoc",
         py::arg("distances"),
         py::arg("unwrapped") = false,
         ReleaseGil())
    .def("get_chains_with_crosslinker",
         &Universe::getChainsWithCrosslinker,
         R"pbdoc(
            Decompose the Universe into strands (molecules, which could be either chains, or even lonely atoms), without omitting the crosslinkers
            (as in :meth:`~pylimer_tools_cpp.Universe.get_molecules`).
            In turn, e.g. for a tetrafunctional crosslinker, it will be 4 times in the resulting molecules.
            
            .. note::
               Crosslinkers without bonds to non-crosslinkers are not returned 
               (i.e., single crosslinkers, are not counted as strands).
               
            :param crosslinker_type: The type of crosslinker atoms
            :return: List of chains including crosslinkers
           )pbdoc",
         py::arg("crosslinker_type"),
         ReleaseGil())
    .def("get_network_of_crosslinker",
         &pylimer_tools::topo::getNetworkOfCrosslinker,
         R"pbdoc(
            Reduce the network to contain only crosslinkers, replacing all the strands with a single bond.
            Useful e.g. to reduce the memory usage and runtime of 
            :meth:`~pylimer_tools_cpp.Universe.find_loops` or 
            :meth:`~pylimer_tools_cpp.Universe.has_infinite_strand`.
            
            Further use :meth:`~pylimer_tools_cpp.Universe.simplify` to remove primary loops.
            
            :param crosslinker_type: The type of crosslinker atoms
            :return: Reduced network containing only crosslinkers
          )pbdoc",
         py::arg("crosslinker_type"),
         ReleaseGil())
    .def("to_crosslinker_universe",
         &pylimer_tools::topo::toCrosslinkerUniverse,
         R"pbdoc(
            Convert this Universe into a CrosslinkerUniverse representation.

            Extracts all crosslinkers and strands, lining up beads deterministically.

            .. warning::
               Only wrapped crosslinker coordinates are kept: the periodic
               winding of the strands (image flags, or the path along the bead
               contour) is lost. All distances computed on the result use the
               minimum image of the crosslinker positions, so strands longer
               than half the box are folded back, and primary loops that wind
               around the box have zero length.

            :param crosslinker_type: Type ID of crosslinker atoms (default: 2)
            :return: CrosslinkerUniverse struct
         )pbdoc",
         py::arg("crosslinker_type") = 2,
         ReleaseGil())
    .def("peel_topological_leaves",
         &pylimer_tools::topo::peelTopologicalLeaves,
         R"pbdoc(
            Peel 1-core dangling trees and subgraphs from the network topology.

            Returns a boolean vector indicating for each strand whether it is ignored (pruned).

            .. note::
               Purely topological (2-core peeling on crosslinker connectivity); it does not
               inspect coordinates or periodic boundary conditions (PBC). Crosslinker-less
               solvent rings are always pruned (even if PBC-spanning), whereas primary loops
               and multi-crosslinker cycles are always kept (even if local / non-PBC, since
               a primary loop can still become elastically active when an entanglement or
               slip-link is associated with it).
               Use :class:`~pylimer_tools_cpp.MEHPSimulator` with
               ``assume_box_large_enough=False`` to separate PBC-spanning (or entangled)
               active loops from local zero-tension loops.

            :param crosslinker_type: Type ID of crosslinker atoms (default: 2)
            :return: Vector of booleans where true means the strand is pruned/ignored
         )pbdoc",
         py::arg("crosslinker_type") = 2,
         ReleaseGil())
    .def("identify_active_atoms",
         &pylimer_tools::topo::identifyActiveAtoms,
         R"pbdoc(
            Identify which atoms belong to the topologically active 2-core of the network.

            Atoms on pruned leaves, dangling branches, and soluble components will have false.

            .. note::
               Uses :func:`peel_topological_leaves` and is therefore purely topological
               (ignores coordinates and PBC). Local (non-PBC) primary loops and isolated
               multi-crosslinker cycles are still marked ``True``, while crosslinker-less
               PBC-spanning rings are marked ``False``.

            :param crosslinker_type: Type ID of crosslinker atoms (default: 2)
            :return: Boolean vector of length get_nr_of_atoms() (indexed by vertex index)
         )pbdoc",
         py::arg("crosslinker_type") = 2,
         ReleaseGil())
    .def("contract_vertices_along_bond_type",
         &pylimer_tools::topo::contractVerticesAlongBondType,
         R"pbdoc(
          Merge vertices along a specific bond type.

          May result in new self-loops; use :meth:`~pylimer_tools_cpp.Universe.simplify` to remove them.
          
          :param bond_type: The bond type to contract along
         )pbdoc",
         py::arg("bond_type"),
         ReleaseGil())
    .def(
      "get_atom_types",
      [](const Universe& u) { return toIntArray(u.getAtomTypes()); },
      R"pbdoc(
          Get all types (each one for each atom) ordered by atom vertex ID.
          
          :return: NumPy array of atom types in vertex order
          )pbdoc")
    .def("get_atom",
         &Universe::getAtom,
         R"pbdoc(
         Find an atom by its ID.
         
         :param atom_id: The ID of the atom to find
         :return: The atom with the specified ID
         )pbdoc",
         py::arg("atom_id"))
    .def("get_atom_by_vertex_id",
         &Universe::getAtomByVertexIdx,
         R"pbdoc(
      Find an atom by the ID of the vertex of the underlying graph.
      
      :param vertex_id: The vertex ID to query
      :return: The atom at the specified vertex
      )pbdoc",
         py::arg("vertex_id"))
    .def("get_atoms", &Universe::getAtoms, R"pbdoc(
            Get all atoms in the universe.
            
            :return: List of all atoms
            )pbdoc")
    .def("get_atoms_by_type",
         &Universe::getAtomsOfType,
         R"pbdoc(
            Query all atoms by their type.
            )pbdoc",
         py::arg("atom_type"))
    .def("get_atom_id_by_vertex_idx",
         &Universe::getAtomIdByIdx,
         R"pbdoc(
         Get the ID of the atom by the vertex ID of the underlying graph.
         
         :param vertex_id: The vertex index in the underlying graph
         :return: The atom ID corresponding to the vertex
         )pbdoc",
         py::arg("vertex_id"))
    .def("get_vertex_idx_by_atom_id",
         &Universe::getIdxByAtomId,
         R"pbdoc(
         Get the vertex ID of the underlying graph for an atom with a specified ID.
         
         :param atom_id: The atom ID to look up
         :return: The vertex index corresponding to the atom
         )pbdoc",
         py::arg("atom_id"))
    .def(
      "get_edges",
      [](const Universe& u) { return edgeListToDict(u.getEdges()); },
      R"pbdoc(
            Get all edges. Returns a dict of integer arrays: 'edge_from', 'edge_to' and 'edge_type'.
            The order is not necessarily related to any structural characteristic.
            
            .. note::
               The integer values returned refer to the vertex IDs, not the atom IDs.
               Use :meth:`~pylimer_tools_cpp.Universe.get_atom_id_by_vertex_idx` to translate them to atom IDs, or
               :meth:`~pylimer_tools_cpp.Universe.get_bonds` to have that done for you.
               
            .. note::
               'edge_from' and 'edge_to' are unsigned 32-bit integers. Convert them, e.g., with
               ``.astype(np.int64)``, before computing differences or products, which wrap around otherwise.

            :return: Dictionary with edge information
            )pbdoc")
    .def("interpolate_edges",
         &pylimer_tools::calc::interpolateEdges,
         R"pbdoc(
          Get more or less edges than currently present, interpolating between junctions.
          
          :param crosslinker_type: The type of crosslinker atoms
          :param interpolation_factor: Factor for edge interpolation
          :return: Interpolated edge structure
         )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("interpolation_factor"),
         ReleaseGil())
    .def(
      "get_bonds",
      [](const Universe& u) { return bondListToDict(u.getBonds()); },
      R"pbdoc(
            Get all bonds. Returns a dict of integer arrays: 'bond_from', 'bond_to' and 'bond_type'.
            The order is not necessarily related to any structural characteristic.
            
            :return: Dictionary with bond information
            )pbdoc")
    .def(
      "get_angles",
      [](const Universe& u) { return angleListToDict(u.getAngles()); },
      R"pbdoc(
           Get all angles added to this network.

           Returns a dict of integer arrays: 'angle_from', 'angle_via', 'angle_to'
           and 'angle_type'.

           .. note::
               The integer values returned refer to the atom IDs, not the vertex IDs.
               Use :meth:`~pylimer_tools_cpp.Universe.get_vertex_idx_by_atom_id` to translate them to vertex IDs.
               
           :return: Dictionary with angle information
           )pbdoc")
    .def(
      "get_dihedral_angles",
      [](const Universe& u) {
        return dihedralListToDict(u.getDihedralAngles());
      },
      R"pbdoc(
           Get all dihedral angles added to this network.

           Returns a dict of integer arrays: 'dihedral_angle_from',
           'dihedral_angle_via1', 'dihedral_angle_via2', 'dihedral_angle_to'
           (all atom IDs) and 'dihedral_angle_type'.

           :return: Dictionary with dihedral angle information
           )pbdoc")
    .def("get_box", &Universe::getBox, R"pbdoc(
            Get the underlying bounding box object.
            
            :return: The simulation box
            )pbdoc")
    .def("get_masses", &Universe::getMasses, R"pbdoc(
            Get the mass of one atom per type.
            
            :return: Dictionary mapping atom types to masses
            )pbdoc")
    .def("get_volume", &Universe::getVolume, R"pbdoc(
            Query the volume of the underlying bounding box.
            
            :return: The volume of the simulation box
            )pbdoc")
    .def("get_nr_of_atoms", &Universe::getNrOfAtoms, R"pbdoc(
            Query the number of atoms in this universe.
            
            :return: Number of atoms
            )pbdoc")
    .def("get_nr_of_bonds", &Universe::getNrOfBonds, R"pbdoc(
            Query the number of bonds associated with this universe.
            )pbdoc")
    .def("get_nr_of_angles", &Universe::getNrOfAngles, R"pbdoc(
            Query the number of angles that have been added to this universe.
            )pbdoc")
    .def("get_nr_of_dihedral_angles", &Universe::getNrOfDihedralAngles, R"pbdoc(
            Query the number of dihedral angles that have been added to this universe.
            )pbdoc")
    .def("get_timestep", &Universe::getTimestep, R"pbdoc(
            Query the timestep when this universe was captured.
            )pbdoc")
    .def("get_nr_of_bonds_of_atom",
         &Universe::computeFunctionalityForAtom,
         R"pbdoc(
       Count the number of immediate neighbors of an atom, specified by its ID.

       :param atom_id: The ID of the atom to query
       :return: Number of bonds connected to the atom
      )pbdoc",
         py::arg("atom_id"))
    .def("get_nr_of_bonds_of_vertex",
         &Universe::computeFunctionalityForVertex,
         R"pbdoc(
       Count the number of immediate neighbors of an atom, specified by its vertex ID.

       :param vertex_id: The vertex ID of the atom to query
       :return: Number of bonds connected to the vertex
      )pbdoc",
         py::arg("vertex_id"))
    .def("get_edge_ids_from",
         &Universe::getIncidentEdgeIds,
         R"pbdoc(
          Get the edge IDs incident to a specific vertex.

          :param vertex_id: The ID of the vertex to query
          :return: List of edge IDs connected to the vertex
         )pbdoc",
         py::arg("vertex_id"))
    .def("get_edge_ids_from_to",
         &Universe::getEdgeIdsFromTo,
         R"pbdoc(
          Get the edge IDs of all edges between two specific vertices.

          :param vertex_id_from: The starting vertex ID
          :param vertex_id_to: The ending vertex ID
          :return: List of edge IDs connecting the two vertices
         )pbdoc",
         py::arg("vertex_id_from"),
         py::arg("vertex_id_to"))
    .def("get_nr_of_edges_from_to",
         &Universe::getPathLength,
         R"pbdoc(
          Get the number of edges in the shortest path between two specific vertices.

          If `max_length` is provided and positive, it will only consider paths up to that length.

          :param vertex_id_from: The starting vertex ID
          :param vertex_id_to: The ending vertex ID  
          :param max_length: Maximum path length to consider (default: -1 for no limit)
          :return: Number of edges in shortest path, or -1 if no path exists
         )pbdoc",
         py::arg("vertex_id_from"),
         py::arg("vertex_id_to"),
         py::arg("max_length") = -1)
    // computations
    .def("compute_bond_vectors",
         &pylimer_tools::calc::computeBondVectors,
         R"pbdoc(
         Compute the vector of each bond (from its first to its second atom),
         using the minimum image convention of the periodic box.

         :return: Array of shape (number of bonds, 3), in the order of :meth:`get_edges`
         )pbdoc",
         ReleaseGil())
    .def(
      "compute_bond_lengths",
      [](const Universe& u) {
        std::vector<double> lengths;
        {
          py::gil_scoped_release release;
          lengths = pylimer_tools::calc::computeBondLengths(u);
        }
        return toArray(std::move(lengths));
      },
      R"pbdoc(
         Compute the length of each bond in the universe, respecting periodic boundaries.

         :return: Array of bond lengths, in the order of :meth:`get_edges`
         )pbdoc")
    .def(
      "compute_bond_displacements",
      [](const Universe& u,
         const std::vector<AtomId>& atomIdsFrom,
         const std::vector<AtomId>& atomIdsTo) {
        return pylimer_tools::calc::computeBondDisplacements(
          u, atomIdsFrom, atomIdsTo);
      },
      R"pbdoc(
         Compute the minimum-image vectors from one set of atoms to another.

         :param atom_ids_from: IDs of the start atoms
         :param atom_ids_to: IDs of the end atoms
         :return: Array of shape (len(atom_ids_from), 3) with
             ``position(to) - position(from)``
         )pbdoc",
      py::arg("atom_ids_from"),
      py::arg("atom_ids_to"),
      ReleaseGil())
    .def(
      "compute_angles",
      [](const Universe& u) {
        std::vector<double> angles;
        {
          py::gil_scoped_release release;
          angles = pylimer_tools::calc::computeAngles(u);
        }
        return toArray(std::move(angles));
      },
      R"pbdoc(
         Compute the value of each angle returned by :meth:`get_angles`, respecting periodic boundaries.

         :return: Array of angles in radians, in [0, pi]
         )pbdoc")
    .def(
      "compute_dihedral_angles",
      [](const Universe& u) {
        std::vector<double> dihedrals;
        {
          py::gil_scoped_release release;
          dihedrals = pylimer_tools::calc::computeDihedralAngles(u);
        }
        return toArray(std::move(dihedrals));
      },
      R"pbdoc(
         Compute the value of each dihedral angle returned by
         :meth:`get_dihedral_angles`, respecting periodic boundaries.

         Sign convention (IUPAC, as used by LAMMPS): 0 is cis, pi is trans, and
         the angle is positive if, looking along via1 -> via2, the bond to
         `from` has to be rotated clockwise to eclipse the bond to `to`.
         The value is NaN where the angle is undefined (three of the atoms are
         collinear or coincide).

         :return: Array of angles in radians, in (-pi, pi]
         )pbdoc")
    .def(
      "detect_angles",
      [](const Universe& u) {
        AngleList detected;
        {
          py::gil_scoped_release release;
          detected = pylimer_tools::calc::detectAngles(u);
        }
        return angleListToDict(std::move(detected));
      },
      R"pbdoc(
          Detect angles in the network based on the current bonds.
          Return the result in the same format as :meth:`~pylimer_tools_cpp.Universe.get_angles`, 
          but all angles that are detected in the network, rather than the ones already set.
          Note that the angle types are determined by 
          :meth:`~pylimer_tools_cpp.Universe.hash_angle_type`,
          which serves angle types that should be mapped by you back to smaller numbers, 
          before serving them again to :meth:`~pylimer_tools_cpp.Universe.add_angles`,
          if you want to have them written e.g. for LAMMPS.
          The type is -1 for angles involving an atom type outside [0, 1000].

          :return: Dictionary with detected angle information
         )pbdoc")
    .def(
      "detect_dihedral_angles",
      [](const Universe& u) {
        DihedralList detected;
        {
          py::gil_scoped_release release;
          detected = pylimer_tools::calc::detectDihedralAngles(u);
        }
        return dihedralListToDict(std::move(detected));
      },
      R"pbdoc(
          Detect dihedral angles in the network based on the current bonds.
          Returns all dihedral angles that are detected in the network, rather than the ones already set,
          as a dictionary with the keys ``dihedral_angle_from``, ``dihedral_angle_via1``,
          ``dihedral_angle_via2``, ``dihedral_angle_to`` and ``dihedral_angle_type``.
          Note that the angle types are determined by 
          :meth:`~pylimer_tools_cpp.Universe.hash_dihedral_angle_type`,
          which serves angle types that should be mapped by you back to smaller numbers, 
          before serving them to :meth:`~pylimer_tools_cpp.Universe.add_dihedral_angles`,
          if you want to have them written e.g. for LAMMPS.
          The type is -1 for dihedrals involving an atom type outside [0, 1000].

          :return: Dictionary with detected dihedral angle information
         )pbdoc")
    .def("has_infinite_strand",
         &pylimer_tools::topo::hasInfiniteStrand,
         R"pbdoc(
           Check whether there is a strand (with crosslinker) in the universe that loops through periodic images without coming back.
           
            .. warning::
               There are exponentially many paths between two crosslinkers of a network,
               and you may run out of memory when using this function, if your Universe/Network is lattice-like. 
               
           :param crosslinker_type: Atom type considered a crosslinker (kept for API compatibility)
           :param max_length: Maximum cycle length to consider (-1 for no limit)
           :return: True if infinite strands are detected, False otherwise
           )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("max_length") = -1,
         ReleaseGil())
    .def("determine_functionality_per_type",
         &pylimer_tools::calc::determineFunctionalityPerType,
         R"pbdoc(
            Find the maximum functionality of each atom type in the network.
            Bonds of an atom with itself are not counted.
            
            :return: Dictionary mapping atom types to maximum functionality
            )pbdoc",
         ReleaseGil())
    .def("determine_effective_functionality_per_type",
         &pylimer_tools::calc::determineEffectiveFunctionalityPerType,
         R"pbdoc(
            Find the average functionality of each atom type in the network.
            Bonds of an atom with itself are not counted.
            
            :return: Dictionary mapping atom types to average functionality
            )pbdoc",
         ReleaseGil())
    .def(
      "get_functionalities_of_type",
      [](const Universe& u, const int atomType) {
        return toIntArray(
          pylimer_tools::calc::getFunctionalitiesOfAtomsOfType(u, atomType));
      },
      R"pbdoc(
            Get the functionality of each atom of one type, in the order of
            :meth:`get_atoms_by_type`.
            Bonds of an atom with itself are not counted, parallel bonds are counted individually.

            :param atom_type: The type of the atoms
            :return: Array of functionalities
            )pbdoc",
      py::arg("atom_type"))
    .def("determine_chain_functionality_per_type",
         &pylimer_tools::calc::determineChainFunctionalityPerType,
         R"pbdoc(
            Infer the functionality of the chains made up of each atom type
            from their bonds to crosslinkers.

            :param crosslinker_type: The type of crosslinker atoms
            :return: Dictionary mapping the crosslinker type to the maximum functionality of its atoms,
                and each other type to the maximum number of bonds to crosslinkers over all strands containing the type
                (2 if there are no bonds between crosslinkers and strands at all)
            )pbdoc",
         py::arg("crosslinker_type") = 2,
         ReleaseGil())
    .def("count_strands_by_functionality",
         &pylimer_tools::calc::countStrandsByFunctionality,
         R"pbdoc(
            Count the strands left after omitting the crosslinkers by their number of reactive sites.

            The functionality of a strand is the minimum over its atom types,
            0 if it consists of ``ignore_types`` only, and 2 if none of its types is listed.

            :param crosslinker_type: The type of crosslinker atoms
            :param functionality_per_type: Dictionary mapping atom types to the functionality of their chains,
                see :meth:`determine_chain_functionality_per_type`
            :param ignore_types: Atom types without reactive sites
            :return: Dictionary mapping the functionality to the number of strands
            )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("functionality_per_type"),
         py::arg("ignore_types") = std::vector<int>(),
         ReleaseGil())
    .def("count_bonds_between_crosslinkers_and_strands",
         &pylimer_tools::calc::countBondsBetweenCrosslinkersAndStrands,
         R"pbdoc(
            Count the bonds between a crosslinker and an atom of another type.
            Parallel bonds are counted individually.

            :param crosslinker_type: The type of crosslinker atoms
            :param ignore_types: Atom types whose bonds are not counted
            :return: Number of bonds
            )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("ignore_types") = std::vector<int>(),
         ReleaseGil())
    .def("compute_mean_strand_length",
         &pylimer_tools::calc::getMeanStrandLength,
         R"pbdoc(
              Compute the mean number of beads per strand, i.e. the mean number of
              atoms of the molecules obtained when omitting the crosslinkers.
              
              :param crosslinker_type: The type of crosslinker atoms
              :return: Mean strand length
              )pbdoc",
         py::arg("crosslinker_type"),
         ReleaseGil())
    .def("compute_total_mass",
         &pylimer_tools::calc::computeTotalMass,
         R"pbdoc(
          Compute the total mass of this network/universe in whatever mass unit was used when 
          :meth:`~pylimer_tools_cpp.Universe.set_masses` was called.
          
          :return: Total mass of the universe
     )pbdoc",
         ReleaseGil())
    .def("compute_number_average_molecular_weight",
         &pylimer_tools::calc::computeNumberAverageMolecularWeight,
         R"pbdoc(
              Compute the number average molecular weight.

              .. note:: 
                    Crosslinkers are ignored completely.
                    
              :param crosslinker_type: The type of crosslinker atoms
              :return: Number average molecular weight
              )pbdoc",
         py::arg("crosslinker_type"),
         ReleaseGil())
    .def("compute_weight_average_molecular_weight",
         &pylimer_tools::calc::computeWeightAverageMolecularWeight,
         R"pbdoc(
              Compute the weight average molecular weight.

              .. note:: 
                    Crosslinkers are ignored completely.
                    
              :param crosslinker_type: The type of crosslinker atoms
              :return: Weight average molecular weight
              )pbdoc",
         py::arg("crosslinker_type"),
         ReleaseGil())
    .def("compute_polydispersity_index",
         &pylimer_tools::calc::computePolydispersityIndex,
         R"pbdoc(
              Compute the polydispersity index: 
              the weight average molecular weight over the number average molecular weight.
              )pbdoc",
         py::arg("crosslinker_type"),
         ReleaseGil())
    .def("compute_weight_fractions",
         &pylimer_tools::calc::computeWeightFractions,
         R"pbdoc(
            Compute the weight fractions of each atom type in the network.

            If no masses are stored at all, assumes a mass of 1 for each atom.

            If the total mass is 0, the fraction of every type is 0.

            :raises ValueError: If masses are set, but not for all atom types present.
            )pbdoc",
         ReleaseGil())
    .def("compute_dangling_chain_weight_fraction",
         &pylimer_tools::calc::computeDanglingChainWeightFraction,
         R"pbdoc(
            Compute the weight fraction and number fraction of primary dangling
            chains in the network.

            Missing atom-type masses default to ``1.0``.
            The crosslinker of a dangling chain counts as dangling. Every atom is counted once,
            also if a crosslinker has several dangling chains.

            :param crosslinker_type: Atom type used to split strands (default: 2)
            :return: Tuple ``(weight_fraction, number_fraction)``
            )pbdoc",
         py::arg("crosslinker_type") = 2,
         ReleaseGil())
    .def("compute_backbone_weight_fraction",
         &pylimer_tools::calc::computeBackboneWeightFraction,
         R"pbdoc(
            Compute the weight fraction of the atoms that are neither part of a
            primary dangling chain nor of a soluble cluster.

            :param crosslinker_type: Atom type used to split strands (default: 2)
            :param soluble_rel_tol: Clusters lighter than this fraction of the heaviest cluster
                are soluble. Ignored if ``soluble_abs_tol`` is specified
            :param soluble_abs_tol: Clusters lighter than this mass are soluble
            :return: Weight fraction (0.0 if empty, 1.0 if the total mass is 0)
            )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("soluble_rel_tol") = 0.5,
         py::arg("soluble_abs_tol") = std::nullopt,
         ReleaseGil())
    .def("compute_lower_bound_soluble_weight_fraction",
         &pylimer_tools::calc::computeLowerBoundSolubleWeightFraction,
         R"pbdoc(
            Compute a lower bound on the weight fraction of soluble material by
            summing the masses of cycle-free connected components below the mass
            threshold.

            :param rel_tol: Fraction of the largest component mass used as
                threshold when ``abs_tol`` is None (default: 0.75)
            :param abs_tol: Optional absolute mass threshold overriding ``rel_tol``
            :return: Lower-bound soluble weight fraction (0.0 if empty or zero mass)
            )pbdoc",
         py::arg("rel_tol") = 0.75,
         py::arg("abs_tol") = std::nullopt,
         ReleaseGil())
    .def(
      "get_cluster_masses",
      [](const Universe& u) {
        std::vector<double> masses;
        {
          const py::gil_scoped_release release;
          masses = pylimer_tools::calc::computeClusterMasses(u);
        }
        return toArray(std::move(masses));
      },
      R"pbdoc(
          Get the total mass of each connected component (cluster) of the universe,
          in the order of :meth:`get_cluster_sizes`.

          :return: Array of masses
          )pbdoc")
    .def(
      "compute_end_to_end_vectors_by_key",
      [](const pylimer_tools::entities::Universe& u,
         const int crosslinkerType,
         const bool deriveImageFlags) {
        std::vector<std::pair<std::string, Eigen::Vector3d>> vectors;
        {
          const py::gil_scoped_release release;
          vectors = pylimer_tools::calc::computeEndToEndVectorsByMoleculeKey(
            u, crosslinkerType, deriveImageFlags);
        }
        py::typing::Dict<py::str, Eigen::Vector3d> result;
        for (const std::pair<std::string, Eigen::Vector3d>& entry : vectors) {
          result[py::str(entry.first)] = py::cast(entry.second);
        }
        return result;
      },
      R"pbdoc(
          Compute the end-to-end vector of every strand between two crosslinkers,
          including primary loops, by a key which is unique for each strand and
          the same in all frames of a sequence.

          Dangling chains, and strands ending at an atom of another type, are skipped.

          The vectors point from the crosslinker with the lower atom ID to the one with the higher atom ID.
          Primary loops are walked starting with the neighbour of the crosslinker that has the lower atom ID;
          their vector is zero, unless they wind around the periodic box.
          Thus, the vectors can be averaged over frames.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param derive_image_flags: If True (default), ignore the atoms' image flags
              and derive them along each strand, which requires all bonds to be
              shorter than half the box. If False, use the stored image flags,
              which gives a zero vector for all primary loops.
          :return: Dictionary of molecule key (see :meth:`~pylimer_tools_cpp.Molecule.get_key`) to the vector.
              Further parallel strands without beads, i.e., with the same atoms,
              are distinguished by the suffixes ``#2``, ``#3``, ...
     )pbdoc",
      py::arg("crosslinker_type") = 2,
      py::arg("derive_image_flags") = true)
    .def("compute_end_to_end_vectors",
         &pylimer_tools::calc::computeEndToEndVectors,
         R"pbdoc(
          Compute the end-to-end vector of each strand matching ``category``.

          Every strand of the category counts, including those of zero length
          (primary loops which do not wind around the periodic box, and
          single-bead chains). Strands are obtained as in
          :meth:`get_chains_with_crosslinker`.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param category: StrandCategory filter (default: ALL)
          :param derive_image_flags: If True (default), ignore the atoms' image flags
              and derive them along each strand, which requires all bonds to be
              shorter than half the box. If False, use the stored image flags.
          :return: Array of shape (number of matching strands, 3)
     )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg_v("category",
                   pylimer_tools::utils::StrandCategory::ALL,
                   "StrandCategory.ALL"),
         py::arg("derive_image_flags") = true,
         ReleaseGil())
    .def(
      "compute_end_to_end_distances",
      [](const Universe& u,
         const int crosslinkerType,
         const bool deriveImageFlags) {
        std::vector<double> distances;
        {
          const py::gil_scoped_release release;
          distances = pylimer_tools::calc::computeEndToEndDistances(
            u, crosslinkerType, deriveImageFlags);
        }
        return toArray(std::move(distances));
      },
      R"pbdoc(
          Compute the end-to-end distance of each strand in the network.

          Every strand of the decomposition counts, including those of zero
          length (primary loops which do not wind around the periodic box, and
          single-bead chains). Strands are obtained as in
          :meth:`get_chains_with_crosslinker`.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param derive_image_flags: If True (default), ignore the atoms' image flags
              and derive them along each strand, which requires all bonds to be
              shorter than half the box. If False, use the stored image flags.
          :return: Array of end-to-end distances, one per strand
     )pbdoc",
      py::arg("crosslinker_type") = 2,
      py::arg("derive_image_flags") = true)
    .def("compute_mean_end_to_end_distance",
         &pylimer_tools::calc::computeMeanEndToEndDistance,
         R"pbdoc(
          Compute the mean of the end-to-end distances of all strands in the network.

          Every strand of the decomposition counts, including those of zero
          length (primary loops which do not wind around the periodic box, and
          single-bead chains). Strands are obtained as in
          :meth:`get_chains_with_crosslinker`.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param derive_image_flags: If True (default), ignore the atoms' image flags
              and derive them along each strand, which requires all bonds to be
              shorter than half the box. If False, use the stored image flags.
          :return: Mean end-to-end distance (0.0 if there are no strands)
     )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("derive_image_flags") = true,
         ReleaseGil())
    .def("compute_mean_squared_end_to_end_distance",
         &pylimer_tools::calc::computeMeanSquareEndToEndDistance,
         R"pbdoc(
          Compute the mean square of the end-to-end distances of the strands (incl. crosslinks) in the network.

          Every strand of the decomposition counts, including those of zero
          length (primary loops which do not wind around the periodic box, and
          single-bead chains). Strands are obtained as in
          :meth:`get_chains_with_crosslinker`.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param only_those_with_two_crosslinkers: Whether to only consider strands connecting two distinct crosslinkers
          :param derive_image_flags: If True (default), ignore the atoms' image flags
              and derive them along each strand, which requires all bonds to be
              shorter than half the box. If False, use the stored image flags.
          :return: Mean squared end-to-end distance (0.0 if there are no strands)
     )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("only_those_with_two_crosslinkers") = false,
         py::arg("derive_image_flags") = true,
         ReleaseGil())
    .def("compute_bond_length_stats",
         &pylimer_tools::calc::computeBondLengthStats,
         R"pbdoc(
          Compute summary bond length statistics (count, mean, mean squared, min, max)
          from the Universe's actual bond coordinates.

          :return: BondLengthStats object.
     )pbdoc",
         ReleaseGil())
    .def("compute_end_to_end_stats",
         &pylimer_tools::calc::computeEndToEndStats,
         R"pbdoc(
          Compute summary end-to-end distance statistics (count, count of zero-length strands,
          mean, mean squared) for strands matching ``category`` from the Universe's actual coordinates.
          Zero-length strands are included in the count and in the means.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param category: StrandCategory filter (default: NETWORK_STRAND)
          :param derive_image_flags: If True (default), derive image flags along each strand
              (requires bonds shorter than half the box) instead of using the stored ones
          :return: EndToEndStats object.
     )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg_v("category",
                   pylimer_tools::utils::StrandCategory::NETWORK_STRAND,
                   "StrandCategory.NETWORK_STRAND"),
         py::arg("derive_image_flags") = true,
         ReleaseGil())
    .def(
      "compute_dxs",
      [](const Universe& u,
         const std::vector<AtomId>& atomIdsFrom,
         const std::vector<AtomId>& atomIdsTo) {
        return toArray(
          pylimer_tools::calc::computeDxs(u, atomIdsFrom, atomIdsTo));
      },
      R"pbdoc(
         Compute the minimum-image x-component of ``position(to) - position(from)``.

         :param atom_ids_from: IDs of the start atoms
         :param atom_ids_to: IDs of the end atoms
         :return: Array of signed x-components
         )pbdoc",
      py::arg("atom_ids_from"),
      py::arg("atom_ids_to"))
    .def(
      "compute_dys",
      [](const Universe& u,
         const std::vector<AtomId>& atomIdsFrom,
         const std::vector<AtomId>& atomIdsTo) {
        return toArray(
          pylimer_tools::calc::computeDys(u, atomIdsFrom, atomIdsTo));
      },
      R"pbdoc(
         Compute the minimum-image y-component of ``position(to) - position(from)``.

         :param atom_ids_from: IDs of the start atoms
         :param atom_ids_to: IDs of the end atoms
         :return: Array of signed y-components
         )pbdoc",
      py::arg("atom_ids_from"),
      py::arg("atom_ids_to"))
    .def(
      "compute_dzs",
      [](const Universe& u,
         const std::vector<AtomId>& atomIdsFrom,
         const std::vector<AtomId>& atomIdsTo) {
        return toArray(
          pylimer_tools::calc::computeDzs(u, atomIdsFrom, atomIdsTo));
      },
      R"pbdoc(
         Compute the minimum-image z-component of ``position(to) - position(from)``.

         :param atom_ids_from: IDs of the start atoms
         :param atom_ids_to: IDs of the end atoms
         :return: Array of signed z-components
         )pbdoc",
      py::arg("atom_ids_from"),
      py::arg("atom_ids_to"))
    .def("compute_temperature",
         &pylimer_tools::calc::computeTemperature,
         R"pbdoc(
      Use the velocities per atom to compute the temperature from the kinetic energy of the system.
      
      :param dimensions: Number of dimensions (typically 3)
      :param k_b: Boltzmann constant value
      :return: Computed temperature
      )pbdoc",
         py::arg("dimensions") = 3,
         py::arg("k_b") = 1.,
         ReleaseGil())
    .def("simplify",
         &Universe::simplify,
         R"pbdoc(
         Remove self links and double bonds. This function is called 
         automatically after adding bonds.
         
         This operation cleans up the graph structure by removing
         redundant connections.
         )pbdoc",
         ReleaseGil())
    //
    .def("has_atom_with_id",
         &Universe::containsAtomWithId,
         R"pbdoc(
         Check whether this universe contains an atom with the specified ID.

         :param atom_id: The atom ID to check
         :return: True if the atom exists in this universe, False otherwise
         )pbdoc",
         py::arg("atom_id"))
    // operators
    .def(
      "__getitem__",
      [](const Universe& u, py::ssize_t index) {
        const py::ssize_t len = static_cast<py::ssize_t>(u.getNrOfAtoms());
        if (index < 0) {
          index += len;
        }
        if (index < 0 || index >= len) {
          throw py::index_error();
        }
        return u.getAtomByVertexIdx(static_cast<VertexIdx>(index));
      },
      R"pbdoc(
       Access an atom by its vertex index (supports negative indexing).
  )pbdoc",
      py::arg("index"))
    .def(
      "find_loop_entanglements",
      [](const Universe& u,
         const std::vector<VertexIdx>& vertexIndicesLoop1,
         const std::vector<VertexIdx>& vertexIndicesLoop2,
         const std::vector<EdgeIdx>& edgeIndicesLoop1,
         const std::vector<EdgeIdx>& edgeIndicesLoop2) {
        return pylimer_tools::topo::findLoopEntanglements(u,
                                                          vertexIndicesLoop1,
                                                          vertexIndicesLoop2,
                                                          edgeIndicesLoop1,
                                                          edgeIndicesLoop2);
      },
      R"pbdoc(
           Detect net topological intersections between two closed loops under PBC.

           Cancels reverse-wrapping piercings whose net signed linking number is zero.

           :param vertex_indices_loop1: Ordered vertex indices of loop 1
           :param vertex_indices_loop2: Ordered vertex indices of loop 2
           :param edge_indices_loop1: Optional ordered edge indices of loop 1
           :param edge_indices_loop2: Optional ordered edge indices of loop 2
           :return: List of LoopIntersectionInfo entries
         )pbdoc",
      py::arg("vertex_indices_loop1"),
      py::arg("vertex_indices_loop2"),
      py::arg("edge_indices_loop1") = std::vector<EdgeIdx>{},
      py::arg("edge_indices_loop2") = std::vector<EdgeIdx>{},
      ReleaseGil())
    .def("__repr__",
         [](const Universe& u) {
           std::ostringstream oss;
           oss << "Universe(nr_of_atoms=" << u.getNrOfAtoms()
               << ", nr_of_bonds=" << u.getNrOfBonds()
               << ", nr_of_angles=" << u.getNrOfAngles()
               << ", nr_of_dihedral_angles=" << u.getNrOfDihedralAngles()
               << ")";
           return oss.str();
         })
    .def("__contains__", &Universe::containsAtom, R"pbdoc(
          Check whether a particular atom is contained in this universe.
     )pbdoc")
    .def("__len__", &Universe::getNrOfAtoms, R"pbdoc(
       Get the number of atoms in this universe.
  )pbdoc")
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const Universe& u) {
        return py::make_tuple(
          py::bytes(pylimer_tools::utils::serializeToString(u)));
      },
      [](const py::tuple& t) {
        if (t.size() != 1) {
          throw std::runtime_error("Invalid pickle state for Universe.");
        }
        const std::string in = t[0].cast<std::string>();
        Universe u;
        pylimer_tools::utils::deserializeFromString(u, in);
        return u;
      }))
#endif
    .def(
      "__copy__",
      [](const Universe& universe) { return Universe(universe); },
      R"pbdoc(
         Create a copy of this universe.
         
         :return: A new Universe instance that is a copy of this one
         )pbdoc");
}
