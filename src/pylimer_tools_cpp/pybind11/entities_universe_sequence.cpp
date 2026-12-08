#include "../entities/Universe.h"
#include "../entities/UniverseSequence.h"
#include "../utils/LammpsAtomStyle.h"

#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

namespace py = pybind11;
using namespace pylimer_tools::entities;

namespace {

struct LazyUniverseSequenceIterator
{
  LazyUniverseSequenceIterator(UniverseSequence& us, py::object ref)
    : us(us)
    , ref(ref)
  {
  }

  Universe next()
  {
    if (index == us.getLength()) {
      throw py::stop_iteration();
    }
    Universe toReturn = us.atIndex(index);
    us.forgetAtIndex(index);
    index += 1;
    return toReturn;
  }

  UniverseSequence& us;
  py::object ref;   // keep a reference
  size_t index = 0; // the index to access
};

} // namespace

void
init_pylimer_bound_universe_sequence(py::module_& m)
{
  py::class_<LazyUniverseSequenceIterator, py::smart_holder>(
    m,
    "LazyUniverseSequenceIterator",
    R"pbdoc(
       An iterator to iterate throught the universes in :obj:`~pylimer_tools_cpp.UniverseSequence`.
  )pbdoc",
    py::module_local())
    .def("__iter__",
         [](const LazyUniverseSequenceIterator& it)
           -> const LazyUniverseSequenceIterator& { return it; })
    .def("__next__", &LazyUniverseSequenceIterator::next);

  py::class_<UniverseSequence, py::smart_holder>(m,
                                                 "UniverseSequence",
                                                 R"pbdoc(
     This class represents a sequence of Universes, with the Universe's data
     only being read on request. Dump files are read at once in order
     to know how many timesteps/universes are available in total 
     (but the universes' data is not read on first look through the file).
     This, while it can lead to two (or more) reads of the whole file, 
     is a measure in order to enable low memory useage if needed (i.e. for large dump files).
     Use Python's iterator to have this UniverseSequence only ever retain one universe in memory.
     Alternatively, use :meth:`~pylimer_tools_cpp.UniverseSequence.forget_at_index`
     to have the UniverseSequence forget about already read universes.
     )pbdoc",
                                                 py::module_local())
    .def(py::init<>(),
         R"pbdoc(
         Construct an empty UniverseSequence.
         
         Use initialization methods to populate it with data.
         )pbdoc")
    .def("initialize_from_dump_file",
         &UniverseSequence::initializeFromDumpFile,
         R"pbdoc(
          Reset and initialize the Universes from a Lammps :code:`dump` output. 
        
          NOTE:
               If you have not output the id of the atoms in the dump file, they will be assigned sequentially. 
               If you have not output the type of the atoms in the dump file, they will be set to -1 if they cannot be infered from the data file.
        )pbdoc",
         py::arg("initial_data_file"),
         py::arg("dump_file"))
    .def("initialize_from_data_sequence",
         &UniverseSequence::initializeFromDataSequence,
         "Reset and initialize the Universes from an ordered list of Lammps "
         "data (:code:`write_data`) files.",
         py::arg("data_files"))
    .def("set_data_file_atom_style",
         &UniverseSequence::setDataFileAtomStyle,
         R"pbdoc(
          Set the format of the data files to be read. See :obj:`~pylimer_tools_cpp.AtomStyle`.
     )pbdoc",
         py::arg("atom_styles"))
    .def("next",
         &UniverseSequence::next,
         R"pbdoc(
         Get the Universe that's next in the sequence.
         
         :return: The next Universe in the sequence
         )pbdoc")
    .def("at_index",
         &UniverseSequence::atIndex,
         R"pbdoc(
         Get the Universe at the given index (as of in the sequence given 
         by the dump file).
         
         :param index: The index of the universe to retrieve
         :return: The Universe at the specified index
         )pbdoc",
         py::arg("index"))
    .def("forget_at_index",
         &UniverseSequence::forgetAtIndex,
         R"pbdoc(
      Clear the memory of the Universe at the given index (as of in the
      sequence given by the dump file).
     )pbdoc",
         py::arg("index"))
    .def("reset_iterator",
         &UniverseSequence::resetIterator,
         R"pbdoc(
          Reset the internal iterator, such that a subsequent call to 
          :meth:`~pylimer_tools_cpp.UniverseSequence.next` returns the first one again.
          )pbdoc")
    .def("get_length", &UniverseSequence::getLength, R"pbdoc(
            Get the number of universes in this sequence.
            )pbdoc")
    .def("get_all", &UniverseSequence::getAll, R"pbdoc(
            Get all universes initialized back in a list.
            For big dump files or lots of data files, this might lead to memory issues.
            Use :meth:`~pylimer_tools_cpp.UniverseSequence.__iter__`
            or :meth:`~pylimer_tools_cpp.UniverseSequence.at_index`
            and :meth:`~pylimer_tools_cpp.UniverseSequence.forget_at_index`
            to craft a more memory-efficient retrieval mechanism.
            
            Returns:
                A list of all Universe objects in the sequence
            )pbdoc")
    // computations
    .def("compute_msd_for_atoms",
         &UniverseSequence::computeMsdForAtoms,
         R"pbdoc(
          Compute the mean square displacement for atoms with the specified IDs.
          
          :param atom_ids: List of atom IDs for which to compute the MSD
          :param nr_of_origins: Number of time origins to use for averaging. Higher values provide better statistics but increase computation time (default: 25)
          :param reduce_memory: If True, reduces memory usage by forgetting universes after processing them (default: False)
          :param max_tau: Maximum time lag (tau) to compute. If -1, computes for all possible tau values. For better statistics, consider setting this to approximately half the sequence length (default: -1)
          :return: Dictionary mapping time lag (tau) to mean square displacement values
     )pbdoc",
         py::arg("atom_ids"),
         py::arg("nr_of_origins") = 25,
         py::arg("reduce_memory") = false,
         py::arg("max_tau") = -1)
    .def("compute_msd_for_atom_properties",
         &UniverseSequence::computeMsdForAtomProperties,
         R"pbdoc(
          Compute the mean square displacement for atoms using specified property names.
          
          :param atom_ids: List of atom IDs for which to compute the MSD
          :param x_property: Name of the x-coordinate property in the dump file (e.g., "x", "xu", "xs")
          :param y_property: Name of the y-coordinate property in the dump file (e.g., "y", "yu", "ys")
          :param z_property: Name of the z-coordinate property in the dump file (e.g., "z", "zu", "zs")
          :param nr_of_origins: Number of time origins to use for averaging. Higher values provide better statistics but increase computation time (default: 25)
          :param reduce_memory: If True, reduces memory usage by forgetting universes after processing them (default: False)
          :param max_tau: Maximum time lag (tau) to compute. If -1, computes for all possible tau values. For better statistics, consider setting this to approximately half the sequence length (default: -1)
          :return: Dictionary mapping time lag (tau) to mean square displacement values
     )pbdoc",
         py::arg("atom_ids"),
         py::arg("x_property"),
         py::arg("y_property"),
         py::arg("z_property"),
         py::arg("nr_of_origins") = 25,
         py::arg("reduce_memory") = false,
         py::arg("max_tau") = -1)
    .def("compute_distance_autocorrelation_from_to",
         &UniverseSequence::computeDistanceAutocorrelationFromToAtoms,
         R"pbdoc(
          Compute the autocorrelation of the dot product of the distance vector from certain to other atoms.

          For example, this can be used to compute Eq. 4.51 from Masao Doi, Introduction to Polymer Physics, p. 74.
         )pbdoc",
         py::arg("atom_ids_from"),
         py::arg("atom_ids_to"),
         py::arg("nr_of_origins") = 25,
         py::arg("reduce_memory") = false)
    .def("compute_distance_from_to_atoms",
         &UniverseSequence::computeDistanceFromToAtoms,
         R"pbdoc(
          Compute the root square norm of all the (unwrapped!) distances for the given pair of atoms.
          
          Can be used to somewhat faster compute e.g. all the end-to-end or bond distances.
          Pay attention that the image flags are correct, otherwise, this data may not be useable.
         )pbdoc",
         py::arg("atom_ids_from"),
         py::arg("atom_ids_to"),
         py::arg("reduce_memory") = false)
    .def("compute_vector_from_to_atoms",
         &UniverseSequence::computeVectorFromToAtoms,
         R"pbdoc(
          Compute the (unwrapped!) distances for the given pair of atoms.
          
          Can be used to somewhat faster compute e.g. all the end-to-end or bond vectors.
          Pay attention that the image flags are correct, otherwise, this data may not be useable.
         )pbdoc",
         py::arg("atom_ids_from"),
         py::arg("atom_ids_to"),
         py::arg("reduce_memory") = false)
    // operators
    .def(
      "__getitem__",
      [](UniverseSequence& us, const size_t index) {
        if (index >= us.getLength()) {
          throw py::index_error();
        }
        return us.atIndex(index);
      },
      R"pbdoc(
      Get a universe by its index.
      
      :param index: The index of the universe to retrieve
      :return: The Universe at the specified index
      )pbdoc")
    .def("__len__", &UniverseSequence::getLength, R"pbdoc(
         Get the number of universes in this sequence.
         
         :return: The total number of universes available
         )pbdoc")
    .def(
      "__iter__",
      [](py::object us) {
        return LazyUniverseSequenceIterator(us.cast<UniverseSequence&>(), us);
      },
      R"pbdoc(
           Lazily (memory-efficiently) iterate through all the universes in this sequence.
           This is the standard Python iteration way. 
           
           Example:

           .. code::
           
               for (universe in universeSequence):
                    # do something with the universe
                    pass
           

           Note: 
               this iterator is supposed to be memory-efficient. Therefore, no cache is kept;
               iterating twice will lead to the file(s) being read twice 
               (plus, for dump files, a third time initially to determine the number of universes in the file).
      )pbdoc");
}
