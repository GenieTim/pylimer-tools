#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/EntityTypes.h"
#include "../entities/Molecule.h"
#include "../sim/MEHPUtilityStructures.h"
#include "../topo/LoopAnalysis.h"
#include "../utils/CrosslinkerUniverseStats.h"

#include <map>
#include <pybind11/eigen.h>
#include <pybind11/native_enum.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <string>
#include <vector>

namespace py = pybind11;
using namespace pylimer_tools::entities;

namespace {

struct MoleculeIterator
{
  MoleculeIterator(const Molecule& molecule, py::object ref)
    : molecule(molecule)
    , ref(ref)
  {
  }

  Atom next()
  {
    if (index == static_cast<size_t>(molecule.getLength())) {
      throw py::stop_iteration();
    }
    return molecule[index++];
  }

  const Molecule& molecule;
  py::object ref;   // keep a reference
  size_t index = 0; // the index to access
};

[[nodiscard]] std::map<std::string, std::vector<long int>>
edgeListToDict(const EdgeList& edges)
{
  std::map<std::string, std::vector<long int>> result;
  const size_t n = edges.size();
  std::vector<long int>& edgeFrom = result["edge_from"];
  std::vector<long int>& edgeTo = result["edge_to"];
  std::vector<long int>& edgeType = result["edge_type"];
  edgeFrom.reserve(n);
  edgeTo.reserve(n);
  edgeType.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    edgeFrom.push_back(static_cast<long int>(edges.from[i]));
    edgeTo.push_back(static_cast<long int>(edges.to[i]));
    edgeType.push_back(static_cast<long int>(edges.type[i]));
  }
  return result;
}

[[nodiscard]] std::map<std::string, std::vector<long int>>
bondListToDict(const BondList& bonds)
{
  std::map<std::string, std::vector<long int>> result;
  const size_t n = bonds.size();
  std::vector<long int>& bondFrom = result["bond_from"];
  std::vector<long int>& bondTo = result["bond_to"];
  std::vector<long int>& bondType = result["bond_type"];
  bondFrom.reserve(n);
  bondTo.reserve(n);
  bondType.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    bondFrom.push_back(static_cast<long int>(bonds.from[i]));
    bondTo.push_back(static_cast<long int>(bonds.to[i]));
    bondType.push_back(static_cast<long int>(bonds.type[i]));
  }
  return result;
}

} // namespace

void
init_pylimer_bound_molecule(py::module_& m)
{
  py::class_<MoleculeIterator, py::smart_holder>(m,
                                                 "MoleculeIterator",
                                                 R"pbdoc(
       An iterator to iterate through the atoms in :class:`~pylimer_tools_cpp.Molecule`.
  )pbdoc",
                                                 py::module_local())
    .def("__iter__",
         [](MoleculeIterator& it) -> MoleculeIterator& { return it; })
    .def("__next__", &MoleculeIterator::next);

  py::native_enum<MoleculeType>(
    m,
    "MoleculeType",
    "enum.Enum",
    "An enum representing the type of molecule/chain/strand.")
    .value("UNDEFINED",
           MoleculeType::UNDEFINED,
           "This value indicates that either the property was not set or not "
           "discovered.")
    .value("NETWORK_STRAND", MoleculeType::NETWORK_STRAND, R"pbdoc(
           A network strand is a strand in a network.
      )pbdoc")
    .value("PRIMARY_LOOP", MoleculeType::PRIMARY_LOOP, R"pbdoc(
           A primary loop is a network strand looping from and to the same crosslinker.
      )pbdoc")
    .value("DANGLING_CHAIN", MoleculeType::DANGLING_CHAIN, R"pbdoc(
           A dangling chain is a network strand where only one end is attached to a crosslinker.
      )pbdoc")
    .value("FREE_CHAIN", MoleculeType::FREE_CHAIN, R"pbdoc(
           A free chain is a strand not connected to any crosslinker.
      )pbdoc")
    .finalize();

  py::class_<Molecule, py::smart_holder>(m,
                                         "Molecule",
                                         R"pbdoc(
       An (ideally) connected series of atoms/beads.
  )pbdoc",
                                         py::module_local())
    .def(py::init<const Molecule&>(),
         R"pbdoc(
         Construct a copy of a molecule.

         :param other: The molecule to copy
         )pbdoc",
         py::arg("other"))
    // getters
    .def("get_nr_of_bonds",
         &Molecule::getNrOfBonds,
         R"pbdoc(
         Count and return the number of bonds associated with this molecule.
         
         :return: The number of bonds in this molecule
         )pbdoc")
    .def("get_nr_of_atoms",
         &Molecule::getNrOfAtoms,
         R"pbdoc(
         Count and return the number of atoms associated with this molecule.
         
         :return: The number of atoms in this molecule
         )pbdoc")
    .def("get_strand_type", &Molecule::getType, R"pbdoc(
           Get the type of this molecule (see :class:`~pylimer_tools_cpp.MoleculeType` enum).

           .. note:: 
              This type might be unset; currently, only 
              :meth:`~pylimer_tools_cpp.Universe.get_chains_with_crosslinker` assigns them automatically.
      )pbdoc")
    .def("get_strand_ends",
         &Molecule::getChainEnds,
         R"pbdoc(
          Get the ends of the given strand (= molecule).
          In case of a primary loop, the crosslink is returned, if there is one.
          Use the argument `close_loop` to decide, whether this should be returned once or twice.

          .. note:: 
               Currently only works for linear strands.
               
          :param crosslinker_type: The type of crosslinker atoms
          :param close_loop: Whether to return the crosslinker twice for loops
          :return: List of end atoms
     )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("close_loop") = false)
    .def("get_atoms", &Molecule::getAtoms, R"pbdoc(
            Return all atom objects enclosed in this molecule, ordered by vertex id.
            
            :return: List of atoms in vertex order
            )pbdoc")
    .def("get_atoms_lined_up",
         &Molecule::getAtomsLinedUp,
         R"pbdoc(
            Return all atom objects enclosed in this molecule based on the connectivity.

            This method works only for lone chains, atoms and loops, 
            as it throws an error if the molecule does not allow such a "line-up", 
            for example because of crosslinkers.

            Use the `crosslinker_type` parameter to force the atoms in a primary loop 
            to start with the crosslink.
            
            :param crosslinker_type: The type of crosslinker atoms
            :param assumed_coordinates: Whether to assume coordinates are valid
            :param close_loop: Whether to close loops
            :return: List of atoms in connected order
            )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("assumed_coordinates") = false,
         py::arg("close_loop") = false)
    .def("get_atoms_by_type",
         &Molecule::getAtomsOfType,
         R"pbdoc(
            Get the atoms with the specified type.
            
            :param type: The atom type to search for
            :return: List of atoms with the specified type
            )pbdoc",
         py::arg("type"))
    .def("get_atoms_by_degree",
         &Molecule::getAtomsOfDegree,
         R"pbdoc(
            Get the atoms that have the specified number of bonds.
            
            :param degree: The number of bonds (degree/functionality)
            :return: List of atoms with the specified degree
            )pbdoc",
         py::arg("degree"))
    .def(
      "get_atoms_connected_to_vertex",
      [](const Molecule& mol, const VertexIdx vertexIdx) {
        return mol.getAtomsConnectedTo(mol.getAtomIdByIdx(vertexIdx));
      },
      R"pbdoc(
            Get the atoms connected to a specified vertex id.
            
            :param vertex_idx: The vertex index to query
            :return: List of connected atoms
            )pbdoc",
      py::arg("vertex_idx"))
    .def("get_atoms_connected_to",
         &Molecule::getConnectedAtoms,
         R"pbdoc(
            Get the atoms connected to a specified atom.

            Internally uses :meth:`~pylimer_tools_cpp.Molecule.get_atoms_connected_to`.
            
            :param atom: The atom to query connections for
            :return: List of connected atoms
            )pbdoc",
         py::arg("atom"))
    .def(
      "get_edges",
      [](const Molecule& mol) { return edgeListToDict(mol.getEdges()); },
      R"pbdoc(
            Get all bonds. Returns a dict with three properties: 'edge_from', 'edge_to' and 'edge_type'.
            The order is not necessarily related to any structural property.
            
            .. note::
               The integer values returned refer to the vertex ids, not the atom ids.
               Use :meth:`~pylimer_tools_cpp.Molecule.get_atom_id_by_vertex_idx` to translate them to atom ids, or 
               :meth:`~pylimer_tools_cpp.Molecule.get_bonds` to have that done for you.
               
            :return: Dictionary with edge information
            )pbdoc")
    .def(
      "get_bonds",
      [](const Molecule& mol) { return bondListToDict(mol.getBonds()); },
      R"pbdoc(
            Get all bonds. Returns a dict with three properties: 'bond_from', 'bond_to' and 'bond_type'.
            
            :return: Dictionary with bond information
            )pbdoc")
    .def("get_atom_types",
         &Molecule::getAtomTypes,
         R"pbdoc(
         Query all types (each one for each atom) ordered by atom vertex id.
         
         :return: A vector of atom types in vertex order
         )pbdoc")
    .def("get_atom_by_vertex_idx",
         &Molecule::getAtomByVertexIdx,
         R"pbdoc(
            Get an atom for a specific vertex.
            
            :param vertex_idx: The vertex index to query
            :return: The atom at the specified vertex
            )pbdoc",
         py::arg("vertex_idx"))
    .def(
      "get_atom_by_id",
      [](const Molecule& molecule, const AtomId id) {
        return molecule.getAtomByVertexIdx(molecule.getIdxByAtomId(id));
      },
      R"pbdoc(
            Get an atom by its id.
            
            :param atom_id: The atom ID to search for
            :return: The atom with the specified ID
            )pbdoc",
      py::arg("atom_id"))
    .def("get_atom_id_by_vertex_idx",
         &Molecule::getAtomIdByIdx,
         R"pbdoc(
         Get the ID of the atom by the vertex ID of the underlying graph.
         
         :param vertex_id: The vertex index in the underlying graph
         :return: The atom ID corresponding to the vertex
         )pbdoc",
         py::arg("vertex_id"))
    .def("get_vertex_idx_by_atom_id",
         &Molecule::getIdxByAtomId,
         R"pbdoc(
         Get the vertex ID of the underlying graph for an atom with a specified ID.
         
         :param atom_id: The atom ID to look up
         :return: The vertex index corresponding to the atom
         )pbdoc",
         py::arg("atom_id"))
    .def("get_key", &Molecule::getKey, R"pbdoc(
            Get a unique identifier for this molecule.
            
            :return: A unique string identifier for this molecule
            )pbdoc")
    // computations
    .def("compute_total_mass", &Molecule::computeTotalMass, R"pbdoc(
            Compute the total mass of this molecule.
            
            :return: The total mass of all atoms in this molecule
            )pbdoc")
    .def(
      "compute_bond_lengths",
      [](const Molecule& molecule) {
        const std::vector<double> lengths = molecule.computeBondLengths();
        return Eigen::VectorXd(Eigen::Map<const Eigen::VectorXd>(
          lengths.data(), static_cast<Eigen::Index>(lengths.size())));
      },
      R"pbdoc(
         Compute the length of each bond in the molecule, respecting periodic boundaries.

         :return: Array of bond lengths
         )pbdoc")
    .def("compute_squared_radius_of_gyration",
         &Molecule::computeSquaredRadiusOfGyration,
         R"pbdoc(
            Compute the squared radius of gyration, :math:`R_g^2`, of this molecule.
            
            :math:`{R_g}^2 = \\frac{1}{M} \sum_i m_i (r_i - r_{cm})^2`,
            where :math:`M` is the total mass of the molecule, :math:`r_{cm}`
            are the coordinates of the center of mass of the molecule and the
            sum is over all contained atoms.
            
            :return: The radius of gyration squared
            )pbdoc")
    .def("compute_squared_radius_of_gyration_with_derived_image_flags",
         &Molecule::computeSquaredRadiusOfGyrationWithDerivedImageFlags,
         R"pbdoc(
            Compute the squared radius of gyration, :math:`R_g^2`, of this molecule,
            but ignoring the image flags attached to the atoms.
            This only works for Molecules that can be lined up with 
            :meth:`~pylimer_tools_cpp.Molecule.get_atoms_lined_up`,
            as it needs the atoms sorted such that the periodic box can still be respected somewhat.
            In other words, this function computes the radius of gyration 
            assuming the distance between two lined-up beads 
            is smaller than half the periodic box in each direction.
            
            See also: :meth:`~pylimer_tools_cpp.Molecule.compute_squared_radius_of_gyration`.
            
            :return: The radius of gyration squared with derived image flags
            )pbdoc")
    .def("compute_end_to_end_vector",
         &Molecule::computeEndToEndVector,
         R"pbdoc(
            Compute the end-to-end vector (:math:`\overrightarrow{R}_{ee}`) of this molecule. 

            .. warning::
               Returns 0.0 if the molecule does not have two or more atoms.
               
            :return: The end-to-end vector
            )pbdoc")
    .def("compute_end_to_end_distance",
         &Molecule::computeEndToEndDistance,
         R"pbdoc(
            Compute the end-to-end distance (:math:`R_{ee}`) of this molecule. 

            .. warning::
               Returns 0.0 if the molecule does not have two or more atoms.
               
            :return: The end-to-end distance
            )pbdoc")
    .def("compute_end_to_end_vector_with_derived_image_flags",
         &Molecule::computeEndToEndVectorWithDerivedImageFlags,
         py::arg("crosslinker_type") = 2,
         R"pbdoc(
            Compute the end-to-end vector (:math:`\overrightarrow{R}_{ee}`) of this molecule,
            but ignoring the image flags attached to the atoms. 
            This only works for Molecules that can be lined up with 
            :meth:`~pylimer_tools_cpp.Molecule.get_atoms_lined_up`,
            as it needs the atoms sorted such that the periodic box can still be respected somewhat.

            .. warning::
               Returns 0.0 if the molecule does not have two or more atoms.
               Requires bonds to be shorter than half the box length.
               
            :return: The end-to-end vector with derived image flags
            )pbdoc")
    .def("compute_end_to_end_distance_with_derived_image_flags",
         &Molecule::computeEndToEndDistanceWithDerivedImageFlags,
         py::arg("crosslinker_type") = 2,
         R"pbdoc(
            Compute the end-to-end distance (:math:`R_{ee}`) of this molecule,
            but ignoring the image flags attached to the atoms. 
            This only works for Molecules that can be lined up with 
            :meth:`~pylimer_tools_cpp.Molecule.get_atoms_lined_up`,
            as it needs the atoms sorted such that the periodic box can still be respected somewhat.

            .. warning::
               Returns 0.0 if the molecule does not have two or more atoms.
               Requires bonds to be shorter than half the box length.
               
            :return: The end-to-end distance with derived image flags
            )pbdoc")
    .def("compute_total_vector",
         &Molecule::getOverallBondSum,
         R"pbdoc(
               Compute the sum of all bond vectors.
               
               :param crosslinker_type: The type of crosslinker atoms
               :param close_loop: Whether to close the loop for calculations
               :return: The vector sum of all bonds
            )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg("close_loop") = true)
    .def("compute_vector_from_to",
         &Molecule::getOverallBondSumFromTo,
         R"pbdoc(
               Compute the sum of all bond vectors between two specified atoms.
               
               :param atom_id_from: ID of the starting atom
               :param atom_id_to: ID of the ending atom
               :param crosslinker_type: The type of crosslinker atoms
               :param require_order: Whether to require specific ordering
               :return: The vector sum from start to end atom
            )pbdoc",
         py::arg("atom_id_from"),
         py::arg("atom_id_to"),
         py::arg("crosslinker_type") = 2,
         py::arg("require_order") = true)
    .def("compute_total_length", &Molecule::computeTotalLength, R"pbdoc(
         Compute the sum of the lengths of all bonds.
         In most cases, this is equal to the contour length.
         
         :return: The total contour length of the molecule
         )pbdoc")
    .def("get_edge_ids_from",
         &Molecule::getIncidentEdgeIds,
         R"pbdoc(
         Get the edge IDs incident to a specific vertex.
         
         :param vertex_id: The vertex to query
         :return: A vector of edge IDs connected to the vertex
         )pbdoc",
         py::arg("vertex_id"))
    .def("get_edge_ids_from_to",
         &Molecule::getEdgeIdsFromTo,
         R"pbdoc(
         Get the edge IDs of the edges between two specific vertices.
         
         :param vertex_id_from: Starting vertex ID
         :param vertex_id_to: Ending vertex ID
         :return: Vector of edge IDs between the specified vertices
         )pbdoc",
         py::arg("vertex_id_from"),
         py::arg("vertex_id_to"))
    .def("get_nr_of_edges_from_to",
         &Molecule::getPathLength,
         R"pbdoc(
         Get the number of edges in the shortest path between two specific vertices.

         If `max_length` is provided and positive, it will only consider paths up to that length.
         
         :param vertex_id_from: Starting vertex ID
         :param vertex_id_to: Ending vertex ID  
         :param max_length: Maximum path length to consider (-1 for no limit)
         :return: Number of edges in the shortest path, or -1 if no path exists
         )pbdoc",
         py::arg("vertex_id_from"),
         py::arg("vertex_id_to"),
         py::arg("max_length") = -1)
    // operators
    .def(pybind11::self == pybind11::self)
    .def(
      "__getitem__",
      [](const Molecule& molecule, const size_t index) {
        if (index >= static_cast<size_t>(molecule.getLength())) {
          throw py::index_error();
        }
        return molecule[index];
      },
      R"pbdoc(
       Access an atom by its vertex index.
  )pbdoc")
    .def("__contains__", &Molecule::containsAtom, R"pbdoc(
          Check whether a particular atom is contained in this molecule.
     )pbdoc")
    .def("__len__", &Molecule::getLength, R"pbdoc(
       Get the number of atoms in this molecule.
  )pbdoc")
    .def(
      "__iter__",
      [](py::object mol) {
        return MoleculeIterator(mol.cast<const Molecule&>(), mol);
      },
      R"pbdoc(
       Iterate through the atoms in this molecule.
       No specific order is guaranteed.
  )pbdoc")
    .def(
      "__copy__",
      [](const Molecule& molecule) { return Molecule(molecule); },
      R"pbdoc(
         Create a copy of this molecule.
         
         :return: A new Molecule instance that is a copy of this one
         )pbdoc");

  using pylimer_tools::utils::BondLengthStats;
  using pylimer_tools::utils::EndToEndStats;
  using pylimer_tools::utils::StrandCategory;

  py::native_enum<StrandCategory>(
    m,
    "StrandCategory",
    "enum.Enum",
    "Topological category of a strand in a CrosslinkerUniverse.")
    .value("ALL", StrandCategory::ALL, "All strands")
    .value("NETWORK_STRAND",
           StrandCategory::NETWORK_STRAND,
           "Strands connected to two distinct crosslinkers")
    .value("TWO_CROSSLINKERS_INCLUDING_LOOPS",
           StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS,
           "Strands connected to two crosslinkers (including primary loops)")
    .value("DANGLING_CHAIN",
           StrandCategory::DANGLING_CHAIN,
           "Strands connected to exactly one crosslinker")
    .value("FREE_CHAIN",
           StrandCategory::FREE_CHAIN,
           "Unconnected solvent/free chains")
    .value("PRIMARY_LOOP",
           StrandCategory::PRIMARY_LOOP,
           "Strands with both ends connected to the same crosslinker")
    .finalize();

  py::class_<BondLengthStats>(m, "BondLengthStats", R"pbdoc(
    Summary statistics for realized bond lengths.
  )pbdoc")
    .def(py::init<>())
    .def_readonly("nr_of_bonds", &BondLengthStats::nrOfBonds)
    .def_readonly("mean_bond_length", &BondLengthStats::meanBondLength)
    .def_readonly("mean_squared_bond_length",
                  &BondLengthStats::meanSquaredBondLength)
    .def_readonly("min_bond_length", &BondLengthStats::minBondLength)
    .def_readonly("max_bond_length", &BondLengthStats::maxBondLength)
    .def(py::self == py::self)
    .def("__repr__",
         [](const BondLengthStats& s) {
           return py::str("BondLengthStats(nr_of_bonds={}, "
                          "mean_bond_length={}, mean_squared_bond_length={}, "
                          "min_bond_length={}, max_bond_length={})")
             .format(s.nrOfBonds,
                     s.meanBondLength,
                     s.meanSquaredBondLength,
                     s.minBondLength,
                     s.maxBondLength);
         })
    .def(py::pickle(
      [](const BondLengthStats& s) {
        return py::make_tuple(s.nrOfBonds,
                              s.meanBondLength,
                              s.meanSquaredBondLength,
                              s.minBondLength,
                              s.maxBondLength);
      },
      [](const py::tuple& t) {
        return BondLengthStats{ t[0].cast<size_t>(),
                                t[1].cast<double>(),
                                t[2].cast<double>(),
                                t[3].cast<double>(),
                                t[4].cast<double>() };
      }));

  py::class_<EndToEndStats>(m, "EndToEndStats", R"pbdoc(
    Summary statistics for realized end-to-end distances.
  )pbdoc")
    .def(py::init<>())
    .def_readonly("nr_of_strands", &EndToEndStats::nrOfStrands)
    .def_readonly("nr_of_zero_length",
                  &EndToEndStats::nrOfZeroLength,
                  "Number of strands of zero length; these are included in "
                  "nr_of_strands and in the means.")
    .def_readonly("mean_end_to_end_distance",
                  &EndToEndStats::meanEndToEndDistance)
    .def_readonly("mean_squared_end_to_end_distance",
                  &EndToEndStats::meanSquaredEndToEndDistance)
    .def(py::self == py::self)
    .def("__repr__",
         [](const EndToEndStats& s) {
           return py::str("EndToEndStats(nr_of_strands={}, "
                          "nr_of_zero_length={}, mean_end_to_end_distance={}, "
                          "mean_squared_end_to_end_distance={})")
             .format(s.nrOfStrands,
                     s.nrOfZeroLength,
                     s.meanEndToEndDistance,
                     s.meanSquaredEndToEndDistance);
         })
    .def(py::pickle(
      [](const EndToEndStats& s) {
        return py::make_tuple(s.nrOfStrands,
                              s.nrOfZeroLength,
                              s.meanEndToEndDistance,
                              s.meanSquaredEndToEndDistance);
      },
      [](const py::tuple& t) {
        return EndToEndStats{ t[0].cast<size_t>(),
                              t[1].cast<size_t>(),
                              t[2].cast<double>(),
                              t[3].cast<double>() };
      }));

  py::class_<pylimer_tools::sim::mehp::CrosslinkerUniverse, py::smart_holder>(
    m, "CrosslinkerUniverse", py::module_local(), R"pbdoc(
      A struct representing the topological and spatial state of crosslinkers and strands
      without explicitly instantiating all individual strand beads.
    )pbdoc")
    .def(py::init<>(), "Get an instance of this struct")
    .def_readwrite("xlink_types",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::xlinkTypes)
    .def_readwrite("xlink_x",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::xlinkX)
    .def_readwrite("xlink_y",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::xlinkY)
    .def_readwrite("xlink_z",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::xlinkZ)
    .def_readwrite(
      "strands_of_xlink",
      &pylimer_tools::sim::mehp::CrosslinkerUniverse::strandsOfXlink)
    .def_readwrite("xlink_chain_id",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::xlinkChainId)
    .def_readwrite("strand_from",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::strandFrom)
    .def_readwrite("strand_to",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::strandTo)
    .def_readwrite(
      "beads_in_strand",
      &pylimer_tools::sim::mehp::CrosslinkerUniverse::beadsInStrand)
    .def_readwrite(
      "strand_bead_type",
      &pylimer_tools::sim::mehp::CrosslinkerUniverse::strandBeadType)
    .def_readwrite(
      "bead_distance_in_strand",
      &pylimer_tools::sim::mehp::CrosslinkerUniverse::beadDistanceInStrand)
    .def_readwrite("mean_squared_bead_distance_in_strand",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::
                     meanSquaredBeadDistanceInStrand)
    .def_readwrite("strand_seeds",
                   &pylimer_tools::sim::mehp::CrosslinkerUniverse::strandSeeds)
    .def(
      "classify_strand",
      [](const pylimer_tools::sim::mehp::CrosslinkerUniverse& self,
         const size_t strandIdx) {
        return pylimer_tools::utils::classifyStrand(self, strandIdx);
      },
      py::arg("strand_idx"),
      R"pbdoc(
      Classify a strand into its topological StrandCategory.

      :param strand_idx: Index of the strand.
      :return: StrandCategory of the strand.
    )pbdoc")
    .def(
      "compute_bond_length_stats",
      [](const pylimer_tools::sim::mehp::CrosslinkerUniverse& self,
         const Box& box,
         const int nMcSteps) {
        return pylimer_tools::utils::computeBondLengthStats(
          box, self, nMcSteps);
      },
      py::arg("box"),
      py::arg("n_mc_steps") = 0,
      R"pbdoc(
      Stream over all strands in O(1) strand memory to compute realized bond length statistics.

      :param box: Simulation box.
      :param n_mc_steps: Number of MC equilibration steps per strand (default: 0).
      :return: BondLengthStats object.
    )pbdoc")
    .def(
      "compute_end_to_end_stats",
      [](const pylimer_tools::sim::mehp::CrosslinkerUniverse& self,
         const Box& box,
         const StrandCategory category,
         const int nMcSteps) {
        return pylimer_tools::utils::computeEndToEndStats(
          box, self, category, nMcSteps);
      },
      py::arg("box"),
      py::arg_v("category",
                StrandCategory::NETWORK_STRAND,
                "StrandCategory.NETWORK_STRAND"),
      py::arg("n_mc_steps") = 0,
      R"pbdoc(
      Stream over strands matching `category` to compute realized end-to-end distance statistics.
      Zero-length strands are included in the count and in the means.

      .. warning::
         A CrosslinkerUniverse stores no periodic winding: the distance between
         two crosslinkers is the minimum image of their positions. Strands
         longer than half the box are folded back, and primary loops have zero
         length, even if they wound around the box in the Universe this was
         created from. Use
         :meth:`~pylimer_tools_cpp.Universe.compute_end_to_end_stats` there.

      :param box: Simulation box.
      :param category: StrandCategory filter (default: NETWORK_STRAND).
      :param n_mc_steps: Number of MC equilibration steps per strand (default: 0).
      :return: EndToEndStats object.
    )pbdoc")
    .def("count_atom_types",
         &pylimer_tools::utils::countAtomTypes,
         R"pbdoc(
      Count atoms per atom type in O(N_xlinks + N_strands).

      :return: Dict mapping atom type to count.
    )pbdoc")
    .def("count_atoms_by_degree",
         &pylimer_tools::utils::countAtomsByDegree,
         R"pbdoc(
      Count atoms per bond degree in O(N_xlinks + N_strands).

      :return: Dict mapping degree to atom count.
    )pbdoc")
    .def("determine_effective_functionality_per_type",
         &pylimer_tools::utils::determineEffectiveFunctionalityPerType,
         R"pbdoc(
      Compute effective functionality (mean degree) per atom type in O(N_xlinks + N_strands).

      :return: Dict mapping atom type to mean degree.
    )pbdoc")
    .def("compute_strand_bond_counts",
         &pylimer_tools::utils::computeStrandBondCounts,
         py::arg_v("category", StrandCategory::ALL, "StrandCategory.ALL"),
         R"pbdoc(
      Return the number of bonds for each strand matching `category`.

      :param category: StrandCategory filter (default: ALL).
      :return: List of bond counts per matching strand.
    )pbdoc");

  using pylimer_tools::topo::LoopIntersectionInfo;

  py::class_<LoopIntersectionInfo, py::smart_holder>(m,
                                                     "LoopIntersectionInfo",
                                                     R"pbdoc(
      Information about a topologically signed loop-loop intersection detected by
      :meth:`~pylimer_tools_cpp.Universe.find_loop_entanglements`.
    )pbdoc",
                                                     py::module_local())
    .def_readonly("involved_atoms", &LoopIntersectionInfo::involvedAtoms)
    .def_readonly("edge_1", &LoopIntersectionInfo::edge1)
    .def_readonly("edge_2", &LoopIntersectionInfo::edge2)
    .def_readonly("intersection_point",
                  &LoopIntersectionInfo::intersectionPoint)
    .def_readonly("direction", &LoopIntersectionInfo::direction);
}
