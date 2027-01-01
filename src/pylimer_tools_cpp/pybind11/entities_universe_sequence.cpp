#include "../entities/Universe.h"
#include "../entities/UniverseSequence.h"
#include "../utils/LammpsAtomStyle.h"
#include "ArrayConversions.h"
#include "GilRelease.h"

#include <memory>
#include <pybind11/eigen.h>
#include <pybind11/native_enum.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <utility>
#include <vector>

namespace py = pybind11;
using namespace pylimer_tools::entities;
using pylimer_tools::bindings::ReleaseGil;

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
    Universe toReturn;
    {
      py::gil_scoped_release release;
      toReturn = us.atIndex(index);
      us.forgetAtIndex(index);
    }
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
  py::native_enum<TimestepResetPolicy>(
    m,
    "TimestepResetPolicy",
    "enum.Enum",
    "Policy for handling non-monotonic (decreasing) timesteps in trajectory "
    "lag-time calculations.")
    .value("THROW",
           TimestepResetPolicy::THROW,
           "Raise a RuntimeError if a frame's timestep is smaller than the "
           "previous frame's timestep.")
    .value("USE_AFTER_LAST_RESET",
           TimestepResetPolicy::USE_AFTER_LAST_RESET,
           "Use only frames starting after the last decreasing timestep.")
    .finalize();

  py::class_<LazyUniverseSequenceIterator, py::smart_holder>(
    m,
    "LazyUniverseSequenceIterator",
    R"pbdoc(
       An iterator to iterate through the universes in :obj:`~pylimer_tools_cpp.UniverseSequence`.
  )pbdoc",
    py::module_local())
    .def("__iter__", [](py::object self) -> py::object { return self; })
    .def("__next__", &LazyUniverseSequenceIterator::next);

  py::class_<UniverseSequence, py::smart_holder>(m,
                                                 "UniverseSequence",
                                                 R"pbdoc(
     This class represents a sequence of Universes, with the Universe's data
     only being read on request. Dump files are read at once in order
     to know how many timesteps/universes are available in total 
     (but the universes' data is not read on first look through the file).
     This, while it can lead to two (or more) reads of the whole file, 
     is a measure in order to enable low memory usage if needed (i.e. for large dump files).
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
          Reset and initialize the Universes from a LAMMPS :code:`dump` output. 
        
          NOTE:
               Dump files must include both the ``id`` column and positional
               columns (``x``/``y``/``z``, ``xu``/``yu``/``zu``,
               ``xs``/``ys``/``zs``, or ``xsu``/``ysu``/``zsu``); missing either
               raises ``RuntimeError``.
               If the ``type`` column is absent, types are looked up from the
               initial data file by atom ID.
        )pbdoc",
         py::arg("initial_data_file"),
         py::arg("dump_file"),
         ReleaseGil())
    .def("initialize_from_data_sequence",
         &UniverseSequence::initializeFromDataSequence,
         "Reset and initialize the Universes from an ordered list of LAMMPS "
         "data (:code:`write_data`) files.",
         py::arg("data_files"),
         ReleaseGil())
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
         )pbdoc",
         ReleaseGil())
    .def("at_index",
         &UniverseSequence::atIndex,
         R"pbdoc(
         Get the Universe at the given index (as of in the sequence given 
         by the dump file).
         
         :param index: The index of the universe to retrieve
         :return: The Universe at the specified index
         )pbdoc",
         py::arg("index"),
         ReleaseGil())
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
    .def("get_all",
         &UniverseSequence::getAll,
         R"pbdoc(
            Get all universes initialized back in a list.
            For big dump files or lots of data files, this might lead to memory issues.
            Iterate over the sequence (``for universe in sequence``)
            or :meth:`~pylimer_tools_cpp.UniverseSequence.at_index`
            and :meth:`~pylimer_tools_cpp.UniverseSequence.forget_at_index`
            to craft a more memory-efficient retrieval mechanism.
            
            Returns:
                A list of all Universe objects in the sequence
            )pbdoc",
         ReleaseGil())
    // computations
    .def("compute_msd_for_atoms",
         &UniverseSequence::computeMsdForAtoms,
         R"pbdoc(
          Compute the mean square displacement for atoms with the specified IDs.
          
          :param atom_ids: List of atom IDs for which to compute the MSD
          :param nr_of_origins: Number of time origins to use for averaging. A value ``<= 0`` (default: ``-1``) uses all origins via FFT when timesteps are uniformly spaced with ``>= 32`` frames and ``reduce_memory=False``, or defaults to 25 evenly spaced origins when streaming (``reduce_memory=True``) or with non-uniform timesteps.
          :param reduce_memory: If True, streams sequentially keeping only active origin frames in memory (default: False)
          :param max_tau: Maximum time lag (tau) in **simulation timesteps** (e.g., ``(last_ts - first_ts) // 2``), NOT frame count. If ``-1``, computes for all possible tau values (default: ``-1``).
          :param timestep_reset_policy: Policy for handling decreasing timesteps (default: ``TimestepResetPolicy.THROW``).
          For a sequence of data files, whose timesteps are not read, the time lags are differences of the
          indices in the sequence.

          :return: Dictionary mapping time lag (tau, in simulation timesteps) to mean square displacement values
     )pbdoc",
         py::arg("atom_ids"),
         py::arg("nr_of_origins") = -1,
         py::arg("reduce_memory") = false,
         py::arg("max_tau") = -1L,
         py::arg("timestep_reset_policy") = TimestepResetPolicy::THROW,
         ReleaseGil())
    .def("compute_msd_for_atom_properties",
         &UniverseSequence::computeMsdForAtomProperties,
         R"pbdoc(
          Compute the mean square displacement for atoms using specified property names.
          
          :param atom_ids: List of atom IDs for which to compute the MSD
          :param x_property: Name of the x-coordinate property in the dump file (e.g., "x", "xu", "xs", "xsu")
          :param y_property: Name of the y-coordinate property in the dump file (e.g., "y", "yu", "ys", "ysu")
          :param z_property: Name of the z-coordinate property in the dump file (e.g., "z", "zu", "zs", "zsu")
          :param nr_of_origins: Number of time origins to use for averaging. A value ``<= 0`` (default: ``-1``) uses all origins via FFT when timesteps are uniformly spaced with ``>= 32`` frames and ``reduce_memory=False``, or defaults to 25 evenly spaced origins when streaming (``reduce_memory=True``) or with non-uniform timesteps.
          :param reduce_memory: If True, streams sequentially keeping only active origin frames in memory (default: False)
          :param max_tau: Maximum time lag (tau) in **simulation timesteps** (e.g., ``(last_ts - first_ts) // 2``), NOT frame count. If ``-1``, computes for all possible tau values (default: ``-1``).
          :param timestep_reset_policy: Policy for handling decreasing timesteps (default: ``TimestepResetPolicy.THROW``).
          :return: Dictionary mapping time lag (tau, in simulation timesteps) to mean square displacement values
     )pbdoc",
         py::arg("atom_ids"),
         py::arg("x_property"),
         py::arg("y_property"),
         py::arg("z_property"),
         py::arg("nr_of_origins") = -1,
         py::arg("reduce_memory") = false,
         py::arg("max_tau") = -1L,
         py::arg("timestep_reset_policy") = TimestepResetPolicy::THROW,
         ReleaseGil())
    .def("compute_distance_autocorrelation_from_to",
         &UniverseSequence::computeDistanceAutocorrelationFromToAtoms,
         R"pbdoc(
          Compute the autocorrelation of the dot product of the distance vector from certain to other atoms.

          For example, this can be used to compute Eq. 4.51 from Masao Doi, Introduction to Polymer Physics, p. 74.

          :param atom_ids_from: List of starting atom IDs
          :param atom_ids_to: List of ending atom IDs
          :param nr_of_origins: Number of time origins to use for averaging. A value ``<= 0`` (default: ``-1``) uses all origins via FFT when timesteps are uniformly spaced with ``>= 32`` frames and ``reduce_memory=False``, or defaults to 25 evenly spaced origins when streaming (``reduce_memory=True``) or with non-uniform timesteps.
          :param reduce_memory: If True, streams sequentially keeping only active origin frames in memory (default: False)
          :param max_tau: Maximum time lag (tau) in **simulation timesteps** (e.g., ``(last_ts - first_ts) // 2``), NOT frame count. If ``-1``, computes for all possible tau values (default: ``-1``).
          :param timestep_reset_policy: Policy for handling decreasing timesteps (default: ``TimestepResetPolicy.THROW``).
          :return: Dictionary mapping time lag (tau, in simulation timesteps) to autocorrelation values
         )pbdoc",
         py::arg("atom_ids_from"),
         py::arg("atom_ids_to"),
         py::arg("nr_of_origins") = -1,
         py::arg("reduce_memory") = false,
         py::arg("max_tau") = -1L,
         py::arg("timestep_reset_policy") = TimestepResetPolicy::THROW,
         ReleaseGil())
    .def(
      "compute_distance_from_to_atoms",
      [](UniverseSequence& us,
         const std::vector<AtomId>& atomIdsFrom,
         const std::vector<AtomId>& atomIdsTo,
         const bool reduceMemory) -> py::array_t<double> {
        std::vector<double> raw;
        {
          py::gil_scoped_release release;
          raw =
            us.computeDistanceFromToAtoms(atomIdsFrom, atomIdsTo, reduceMemory);
        }
        return pylimer_tools::bindings::toArray(
          std::move(raw),
          { static_cast<py::ssize_t>(us.getLength()),
            static_cast<py::ssize_t>(atomIdsFrom.size()) });
      },
      R"pbdoc(
          Compute the Euclidean norm of all the (unwrapped!) distances for the given pairs of atoms.

          Returns a 2D NumPy array of shape ``(n_frames, n_pairs)`` and dtype ``float64``.
          Pay attention that the image flags are correct, otherwise this data may not be usable.
         )pbdoc",
      py::arg("atom_ids_from"),
      py::arg("atom_ids_to"),
      py::arg("reduce_memory") = false)
    .def(
      "compute_vector_from_to_atoms",
      [](UniverseSequence& us,
         const std::vector<AtomId>& atomIdsFrom,
         const std::vector<AtomId>& atomIdsTo,
         const bool reduceMemory) -> py::array_t<double> {
        std::vector<Eigen::Vector3d> raw;
        {
          py::gil_scoped_release release;
          raw =
            us.computeVectorFromToAtoms(atomIdsFrom, atomIdsTo, reduceMemory);
        }
        return pylimer_tools::bindings::toArray<Eigen::Vector3d, double>(
          std::move(raw),
          { static_cast<py::ssize_t>(us.getLength()),
            static_cast<py::ssize_t>(atomIdsFrom.size()),
            static_cast<py::ssize_t>(3) });
      },
      R"pbdoc(
          Compute the (unwrapped!) distance vectors for the given pairs of atoms.

          Returns a 3D NumPy array of shape ``(n_frames, n_pairs, 3)`` and dtype ``float64``.
          Pay attention that the image flags are correct, otherwise this data may not be usable.
         )pbdoc",
      py::arg("atom_ids_from"),
      py::arg("atom_ids_to"),
      py::arg("reduce_memory") = false)
    // operators
    .def(
      "__getitem__",
      [](UniverseSequence& us, py::ssize_t index) {
        const py::ssize_t len = static_cast<py::ssize_t>(us.getLength());
        if (index < 0) {
          index += len;
        }
        if (index < 0 || index >= len) {
          throw py::index_error();
        }
        py::gil_scoped_release release;
        return us.atIndex(static_cast<size_t>(index));
      },
      R"pbdoc(
      Get a universe by its index (supports negative indexing).

      :param index: The index of the universe to retrieve
      :return: The Universe at the specified index
      )pbdoc",
      py::arg("index"))
    .def(
      "__getitem__",
      [](UniverseSequence& us, const py::slice& slice) {
        py::ssize_t start = 0;
        py::ssize_t stop = 0;
        py::ssize_t step = 0;
        py::ssize_t sliceLength = 0;
        if (!slice.compute(static_cast<py::ssize_t>(us.getLength()),
                           &start,
                           &stop,
                           &step,
                           &sliceLength)) {
          throw py::error_already_set();
        }
        std::vector<Universe> result;
        result.reserve(static_cast<size_t>(sliceLength));
        {
          py::gil_scoped_release release;
          for (py::ssize_t i = 0; i < sliceLength; ++i) {
            result.push_back(us.atIndex(static_cast<size_t>(start + i * step)));
          }
        }
        return result;
      },
      R"pbdoc(
      Get a list of universes by slice.

      :param slice: Python slice object selecting frames
      :return: A list of Universe objects for the selected frames
      )pbdoc",
      py::arg("slice"))
    .def("__len__", &UniverseSequence::getLength, R"pbdoc(
         Get the number of universes in this sequence.
         
         :return: The total number of universes available
         )pbdoc")
    .def("__repr__",
         [](const UniverseSequence& us) {
           std::ostringstream oss;
           oss << "UniverseSequence(length=" << us.getLength() << ")";
           return oss.str();
         })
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
