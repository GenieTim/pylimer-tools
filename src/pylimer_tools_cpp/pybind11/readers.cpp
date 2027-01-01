#ifndef PYBIND_READERS_H
#define PYBIND_READERS_H

#include "../io/AveFileReader.h"
#include "../io/CSVSplitter.h"
#include "../io/CompressedStream.h"
#include "../io/DataFileParser.h"
#include "../io/DumpFileParser.h"
#include "ArrayConversions.h"
#include "GilRelease.h"

#include <pybind11/native_enum.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <sstream>

namespace py = pybind11;
namespace pe = pylimer_tools::entities;
using namespace pylimer_tools::utils;
using pylimer_tools::bindings::copyToArray;
using pylimer_tools::bindings::ReleaseGil;

// struct LazyDumpFileIterator {
//     LazyDumpFileIterator(const DumpFileParser &fileParser, py::object ref) :
//     fileParser(fileParser), ref(ref) {}

//     pe::Universe next()
//     {
//         if (fileParser.isFinishedReading())
//         {
//             throw py::stop_iteration();
//         }
//         return molecule[index++];
//     }

//     const DumpFileParser &fileParser;
//     py::object ref;
//     size_t index;
// };

void
init_pylimer_bound_readers(py::module_& m)
{
  py::native_enum<CompressionFormat>(m,
                                     "CompressionFormat",
                                     "enum.Enum",
                                     "Compression format for LAMMPS data and "
                                     "dump file I/O.")
    .value("AUTO",
           CompressionFormat::AUTO,
           "Auto-detect compression format from file extension or magic bytes.")
    .value("NONE", CompressionFormat::NONE, "Uncompressed plain file.")
    .value("GZIP", CompressionFormat::GZIP, "Gzip (.gz) compression via zlib.")
    .value("ZSTD",
           CompressionFormat::ZSTD,
           "Zstandard (.zst) compression via libzstd.")
    .finalize();

  py::class_<AveFileReader, py::smart_holder>(m, "AveFileReader", R"pbdoc(
          Alternative implementation of the data file reader implemented in 
          :func:`pylimer_tools.io.read_lammps_output_file.read_averages_file`.

          This implementation is better for certain use cases, worse for others.
          In the end, only performance and memory usage are different.
          For moderately sized and small files, we recommend to use the Python interface instead.
     )pbdoc")
    .def(py::init<const std::string&>(),
         R"pbdoc(
         Initialize the AveFileReader with a file path.
         
         :param file_path: Path to the averages file to read
         )pbdoc",
         py::arg("file_path"),
         ReleaseGil())
    .def("get_column_names", &AveFileReader::getColumnNames, R"pbdoc(
         Get the names of all columns in the file.
         
         :return: List of column names
         )pbdoc")
    .def("get_nr_of_rows", &AveFileReader::getNrOfRows, R"pbdoc(
         Get the number of data rows in the file.
         
         :return: Number of rows
         )pbdoc")
    .def("get_nr_of_columns", &AveFileReader::getNrOfColumns, R"pbdoc(
         Get the number of columns in the file.
         
         :return: Number of columns
         )pbdoc")
    .def("get_data",
         &AveFileReader::getData,
         R"pbdoc(
         Get all data from the file.
         
         :return: 2D array containing all the numerical data
         )pbdoc",
         ReleaseGil())
    .def("autocorrelate_column",
         &AveFileReader::autocorrelateColumn,
         R"pbdoc(
          Do autocorrelation on one particular column for a specified set of delta indices.

          Assumes the data is equally spaced.
          
          :param column_index: Index of the column to autocorrelate
          :param delta_indices: List of delta indices for the autocorrelation
          :return: Autocorrelation values for the specified deltas
     )pbdoc",
         py::arg("column_index"),
         py::arg("delta_indices"),
         ReleaseGil())
    .def("autocorrelate_column_difference",
         &AveFileReader::autocorrelateColumnDifference,
         R"pbdoc(
          Do autocorrelation on the difference between two particular columns for a specified set of delta indices.

          Assumes the data is equally spaced.
          
          :param column_index1: Index of the first column
          :param column_index2: Index of the second column  
          :param delta_indices: List of delta indices for the autocorrelation
          :return: Autocorrelation values for the column differences at specified deltas
     )pbdoc",
         py::arg("column_index1"),
         py::arg("column_index2"),
         py::arg("delta_indices"),
         ReleaseGil())
    .def(
      "__repr__",
      [](const AveFileReader& reader) {
        std::ostringstream oss;
        oss << "AveFileReader(file_path=\"" << reader.getFilePath() << "\")";
        return oss.str();
      },
      R"pbdoc(
         Return a string representation of the AveFileReader.
         
         :return: String representation showing file_path
         )pbdoc");

  py::class_<DumpFileParser, py::smart_holder>(m, "DumpFileReader", R"pbdoc(
       A reader for LAMMPS's `dump` files.
  )pbdoc")
    .def(py::init<const std::string&>(),
         R"pbdoc(
         Initialize the dump file reader.
         
         :param path_of_file_to_read: Path to the dump file to read
         )pbdoc",
         py::arg("path_of_file_to_read"),
         ReleaseGil())
    .def("read",
         &DumpFileParser::read,
         R"pbdoc(
         Read the whole file.
                  )pbdoc",
         ReleaseGil())
    .def("forget_at",
         &DumpFileParser::forgetAt,
         R"pbdoc(
         Evict cached parsed data for the specified frame to free memory.

         :param frame_index: Zero-based index of the frame to evict
         )pbdoc",
         py::arg("frame_index"))
    .def("get_length",
         &DumpFileParser::getLength,
         R"pbdoc(
         Get the number of sections (time-steps) in the file.
         
         :return: Number of timesteps/sections in the dump file
         )pbdoc")
    .def("get_string_values_for_at",
         py::overload_cast<size_t, const std::string&, const std::string&>(
           &DumpFileParser::getStringValuesForAt),
         R"pbdoc(
         Get string values for a named column in a section of the specified frame.
         
         :param frame_index: Zero-based index of the frame/timestep to query
         :param header_key: Normalized name of the header section to query (e.g., "ATOMS")
         :param column_name: Name of the column within the header (e.g., "id", "KE")
         :return: List of string values for the specified frame, header, and column
         )pbdoc",
         py::arg("frame_index"),
         py::arg("header_key"),
         py::arg("column_name"),
         ReleaseGil())
    .def("get_string_values_for_at",
         py::overload_cast<size_t, const std::string&, size_t>(
           &DumpFileParser::getStringValuesForAt),
         R"pbdoc(
         Get string values for a zero-based column index in a section of the specified frame
         (for example, column ``0`` of ``"TIMESTEP"``, ``"NUMBER OF ATOMS"``, or ``"BOX BOUNDS"``).
         
         :param frame_index: Zero-based index of the frame/timestep to query
         :param header_key: Normalized name of the header section to query
         :param column_index: Zero-based token index within each row of the section
         :return: List of string values for the specified frame, header, and column index
         )pbdoc",
         py::arg("frame_index"),
         py::arg("header_key"),
         py::arg("column_index"),
         ReleaseGil())
    .def("get_numeric_values_for_at",
         py::overload_cast<size_t, const std::string&, const std::string&>(
           &DumpFileParser::getNumericValuesForAt),
         R"pbdoc(
         Get numeric values for a named column in a section of the specified frame.
         
         :param frame_index: Zero-based index of the frame/timestep to query
         :param header_key: Normalized name of the header section to query (e.g., "ATOMS")
         :param column_name: Name of the column within the header (e.g., "x", "KE")
         :return: List of floating-point values for the specified frame, header, and column
         )pbdoc",
         py::arg("frame_index"),
         py::arg("header_key"),
         py::arg("column_name"),
         ReleaseGil())
    .def("get_numeric_values_for_at",
         py::overload_cast<size_t, const std::string&, size_t>(
           &DumpFileParser::getNumericValuesForAt),
         R"pbdoc(
         Get numeric values for a zero-based column index in a section of the specified frame
         (for example, column ``0`` of ``"TIMESTEP"``, ``"NUMBER OF ATOMS"``, or ``"BOX BOUNDS"``).
         
         :param frame_index: Zero-based index of the frame/timestep to query
         :param header_key: Normalized name of the header section to query
         :param column_index: Zero-based token index within each row of the section
         :return: List of floating-point values for the specified frame, header, and column index
         )pbdoc",
         py::arg("frame_index"),
         py::arg("header_key"),
         py::arg("column_index"),
         ReleaseGil())
    .def("is_compressed_file",
         &DumpFileParser::isCompressedFile,
         R"pbdoc(
         Check whether the opened dump file is compressed (.gz or .zst).

         :return: True if the dump file uses gzip or zstd compression
         )pbdoc")
    .def("has_key",
         &DumpFileParser::hasKey,
         R"pbdoc(
         Check whether the read section metadata contains the specified header.
         
         :param header_key: Normalized name of the header to check for
         :return: True if the header exists
         )pbdoc",
         py::arg("header_key"))
    .def("key_has_column",
         &DumpFileParser::keyHasColumn,
         R"pbdoc(
         Check whether the specified header defines the given column name.
         
         :param header_key: Normalized name of the header section to check
         :param column_name: Name of the column to look for
         :return: True if the column exists in the specified header
         )pbdoc",
         py::arg("header_key"),
         py::arg("column_name"))
    .def("key_has_directional_column",
         &DumpFileParser::keyHasDirectionalColumn,
         R"pbdoc(
         Check whether the header of the first section has all the three columns {dir_prefix}{x|y|z}{dir_suffix}.
         
         :param header_key: Name of the header section to check
         :param dir_prefix: Prefix for the directional columns (default: "")
         :param dir_suffix: Suffix for the directional columns (default: "")
         :return: True if all three directional columns (x, y, z) exist
         )pbdoc",
         py::arg("header_key"),
         py::arg("dir_prefix") = "",
         py::arg("dir_suffix") = "")
    .def(
      "__repr__",
      [](const DumpFileParser& parser) {
        std::ostringstream oss;
        oss << "DumpFileReader(file_path=\"" << parser.getFilePath() << "\")";
        return oss.str();
      },
      R"pbdoc(
         Return a string representation of the DumpFileReader.
         
         :return: String representation showing file_path
         )pbdoc");

  py::class_<DataFileParser, py::smart_holder>(m, "DataFileReader", R"pbdoc(
       A reader for LAMMPS's `write_data` files.
  )pbdoc")
    .def(py::init<>(), R"pbdoc(
         Initialize a new data file parser.
         )pbdoc")
    .def(
      "read",
      py::
        overload_cast<const std::string&, AtomStyle, AtomStyle, AtomStyle, int>(
          &DataFileParser::read),
      R"pbdoc(
       Actually read a LAMMPS's `write_data` file.

       :param path_of_file_to_read: The path to the file to read
       :param atom_style: The format of the "Atoms" section, see https://docs.lammps.org/read_data.html
       :param atom_style_2: The first sub-style if atom_style is AtomStyle.HYBRID
       :param atom_style_3: The second sub-style if atom_style is AtomStyle.HYBRID
       :param tdpd_species_count: Default number of tdpd species concentrations when not specified in the Atoms header (default: 2)
  )pbdoc",
      py::arg("path_of_file_to_read"),
      py::arg_v("atom_style", AtomStyle::ANGLE, "AtomStyle.ANGLE"),
      py::arg_v("atom_style_2", AtomStyle::NONE, "AtomStyle.NONE"),
      py::arg_v("atom_style_3", AtomStyle::NONE, "AtomStyle.NONE"),
      py::arg("tdpd_species_count") = 2,
      ReleaseGil())
    .def(
      "read",
      py::overload_cast<const std::string&, const std::vector<AtomStyle>&, int>(
        &DataFileParser::read),
      R"pbdoc(
       Actually read a LAMMPS's `write_data` file with an arbitrary list of atom styles (e.g., hybrid with any number of sub-styles).

       :param path_of_file_to_read: The path to the file to read
       :param atom_styles: List of AtomStyle values, e.g. [AtomStyle.HYBRID, AtomStyle.BOND, AtomStyle.CHARGE, AtomStyle.SPHERE]
       :param tdpd_species_count: Default number of tdpd species concentrations when not specified in the Atoms header (default: 2)
  )pbdoc",
      py::arg("path_of_file_to_read"),
      py::arg("atom_styles"),
      py::arg("tdpd_species_count") = 2,
      ReleaseGil())
    .def("get_additional_atom_data",
         &DataFileParser::getAdditionalAtomData,
         R"pbdoc(
         Get additional per-atom properties parsed from the data file (e.g., charge, diameter, density, vx, vy, vz).

         :return: Dictionary mapping property names to lists of values
         )pbdoc")
    .def("get_nr_of_atoms", &DataFileParser::getNrOfAtoms, R"pbdoc(
         Get the number of atoms in the data file.
         
         :return: Number of atoms
         )pbdoc")
    .def("get_nr_of_atom_types", &DataFileParser::getNrOfAtomTypes, R"pbdoc(
         Get the number of atom types in the data file.
         
         :return: Number of atom types
         )pbdoc")
    .def(
      "get_atom_ids",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomIds());
      },
      R"pbdoc(
         Get all atom IDs from the data file.
         
         :return: NumPy array of atom IDs
         )pbdoc")
    .def(
      "get_molecule_ids",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getMoleculeIds());
      },
      R"pbdoc(
         Get all molecule IDs from the data file.
         
         :return: NumPy array of molecule IDs
         )pbdoc")
    .def(
      "get_atom_types",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomTypes());
      },
      R"pbdoc(
         Get all atom types from the data file.
         
         :return: NumPy array of atom types
         )pbdoc")
    .def(
      "get_atom_x",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomX());
      },
      R"pbdoc(
         Get x coordinates of all atoms.
         
         :return: NumPy array of x coordinates
         )pbdoc")
    .def(
      "get_atom_y",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomY());
      },
      R"pbdoc(
         Get y coordinates of all atoms.
         
         :return: NumPy array of y coordinates
         )pbdoc")
    .def(
      "get_atom_z",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomZ());
      },
      R"pbdoc(
         Get z coordinates of all atoms.
         
         :return: NumPy array of z coordinates
         )pbdoc")
    .def(
      "get_atom_nx",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomNx());
      },
      R"pbdoc(
         Get periodic image flags in x direction for all atoms.
         
         :return: NumPy array of nx values (image flags)
         )pbdoc")
    .def(
      "get_atom_ny",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomNy());
      },
      R"pbdoc(
         Get periodic image flags in y direction for all atoms.
         
         :return: NumPy array of ny values (image flags)
         )pbdoc")
    .def(
      "get_atom_nz",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAtomNz());
      },
      R"pbdoc(
         Get periodic image flags in z direction for all atoms.
         
         :return: NumPy array of nz values (image flags)
         )pbdoc")
    .def("get_masses", &DataFileParser::getMasses, R"pbdoc(
         Get the mass values for each atom type.
         
         :return: Map of atom types to their masses
         )pbdoc")
    .def("get_nr_of_bonds", &DataFileParser::getNrOfBonds, R"pbdoc(
         Get the number of bonds in the data file.
         
         :return: Number of bonds
         )pbdoc")
    .def("get_nr_of_bond_types", &DataFileParser::getNrOfBondTypes, R"pbdoc(
         Get the number of bond types in the data file.
         
         :return: Number of bond types
         )pbdoc")
    .def(
      "get_bond_ids",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getBondIds());
      },
      R"pbdoc(
         Get all bond IDs from the data file.
         
         :return: NumPy array of bond IDs
         )pbdoc")
    .def(
      "get_bond_types",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getBondTypes());
      },
      R"pbdoc(
         Get all bond types from the data file.
         
         :return: NumPy array of bond types
         )pbdoc")
    .def(
      "get_bond_from",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getBondFrom());
      },
      R"pbdoc(
         Get starting atom IDs for all bonds.
         
         :return: NumPy array of starting atom IDs for bonds
         )pbdoc")
    .def(
      "get_bond_to",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getBondTo());
      },
      R"pbdoc(
         Get ending atom IDs for all bonds.
         
         :return: NumPy array of ending atom IDs for bonds
         )pbdoc")
    .def("get_nr_of_angles", &DataFileParser::getNrOfAngles, R"pbdoc(
         Get the number of angles in the data file.
         
         :return: Number of angles
         )pbdoc")
    .def("get_nr_of_angle_types", &DataFileParser::getNrOfAngleTypes, R"pbdoc(
         Get the number of angle types in the data file.
         
         :return: Number of angle types
         )pbdoc")
    .def(
      "get_angle_ids",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAngleIds());
      },
      R"pbdoc(
         Get all angle IDs from the data file.
         
         :return: NumPy array of angle IDs
         )pbdoc")
    .def(
      "get_angle_types",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAngleTypes());
      },
      R"pbdoc(
         Get all angle types from the data file.
         
         :return: NumPy array of angle types
         )pbdoc")
    .def(
      "get_angle_from",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAngleFrom());
      },
      R"pbdoc(
         Get starting atom IDs for all angles.
         
         :return: NumPy array of starting atom IDs for angles
         )pbdoc")
    .def(
      "get_angle_via",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAngleVia());
      },
      R"pbdoc(
         Get central atom IDs for all angles.
         
         :return: NumPy array of central atom IDs for angles
         )pbdoc")
    .def(
      "get_angle_to",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getAngleTo());
      },
      R"pbdoc(
         Get ending atom IDs for all angles.
         
         :return: NumPy array of ending atom IDs for angles
         )pbdoc")
    .def("get_nr_of_dihedral_angles",
         &DataFileParser::getNrOfDihedralAngles,
         R"pbdoc(
         Get the number of dihedral angles in the data file.
         
         :return: Number of dihedral angles
         )pbdoc")
    .def("get_nr_of_dihedral_angle_types",
         &DataFileParser::getNrOfDihedralAngleTypes,
         R"pbdoc(
         Get the number of dihedral angle types in the data file.
         
         :return: Number of dihedral angle types
         )pbdoc")
    .def(
      "get_dihedral_angle_ids",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getDihedralAngleIds());
      },
      R"pbdoc(
         Get all dihedral angle IDs from the data file.
         
         :return: NumPy array of dihedral angle IDs
         )pbdoc")
    .def(
      "get_dihedral_angle_types",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getDihedralAngleTypes());
      },
      R"pbdoc(
         Get all dihedral angle types from the data file.
         
         :return: NumPy array of dihedral angle types
         )pbdoc")
    .def(
      "get_dihedral_angle_from",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getDihedralAngleFrom());
      },
      R"pbdoc(
         Get first atom IDs for all dihedral angles.
         
         :return: NumPy array of first atom IDs for dihedral angles
         )pbdoc")
    .def(
      "get_dihedral_angle_via1",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getDihedralAngleVia1());
      },
      R"pbdoc(
         Get second atom IDs for all dihedral angles.
         
         :return: NumPy array of second atom IDs for dihedral angles
         )pbdoc")
    .def(
      "get_dihedral_angle_via2",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getDihedralAngleVia2());
      },
      R"pbdoc(
         Get third atom IDs for all dihedral angles.
         
         :return: NumPy array of third atom IDs for dihedral angles
         )pbdoc")
    .def(
      "get_dihedral_angle_to",
      [](const DataFileParser& parser) {
        return copyToArray(parser.getDihedralAngleTo());
      },
      R"pbdoc(
         Get fourth atom IDs for all dihedral angles.
         
         :return: NumPy array of fourth atom IDs for dihedral angles
         )pbdoc")
    .def("get_lx", &DataFileParser::getLx, R"pbdoc(
         Get the box length in x direction.
         
         :return: Box length in x direction
         )pbdoc")
    .def("get_low_x", &DataFileParser::getLowX, R"pbdoc(
         Get the lower bound of the box in x direction.
         
         :return: Lower x boundary
         )pbdoc")
    .def("get_high_x", &DataFileParser::getHighX, R"pbdoc(
         Get the upper bound of the box in x direction.
         
         :return: Upper x boundary
         )pbdoc")
    .def("get_ly", &DataFileParser::getLy, R"pbdoc(
         Get the box length in y direction.
         
         :return: Box length in y direction
         )pbdoc")
    .def("get_low_y", &DataFileParser::getLowY, R"pbdoc(
         Get the lower bound of the box in y direction.
         
         :return: Lower y boundary
         )pbdoc")
    .def("get_high_y", &DataFileParser::getHighY, R"pbdoc(
         Get the upper bound of the box in y direction.
         
         :return: Upper y boundary
         )pbdoc")
    .def("get_lz", &DataFileParser::getLz, R"pbdoc(
         Get the box length in z direction.
         
         :return: Box length in z direction
         )pbdoc")
    .def("get_low_z", &DataFileParser::getLowZ, R"pbdoc(
         Get the lower bound of the box in z direction.
         
         :return: Lower z boundary
         )pbdoc")
    .def("get_high_z", &DataFileParser::getHighZ, R"pbdoc(
         Get the upper bound of the box in z direction.
         
         :return: Upper z boundary
         )pbdoc")
    .def("get_tilt_xy", &DataFileParser::getTiltXY, R"pbdoc(
         Get the triclinic xy tilt factor.
         )pbdoc")
    .def("get_tilt_xz", &DataFileParser::getTiltXZ, R"pbdoc(
         Get the triclinic xz tilt factor.
         )pbdoc")
    .def("get_tilt_yz", &DataFileParser::getTiltYZ, R"pbdoc(
         Get the triclinic yz tilt factor.
         )pbdoc")
    .def("is_triclinic", &DataFileParser::isTriclinic, R"pbdoc(
         Check whether any triclinic tilt factor is non-zero.
         )pbdoc")
    .def("get_box", &DataFileParser::getBox, R"pbdoc(
         Construct a Box matching the parsed orthogonal or triclinic bounds.
         )pbdoc")
    .def("__repr__", [](const DataFileParser& parser) {
      std::ostringstream oss;
      oss << "DataFileReader(nr_of_atoms=" << parser.getNrOfAtoms()
          << ", nr_of_bonds=" << parser.getNrOfBonds()
          << ", nr_of_angles=" << parser.getNrOfAngles()
          << ", nr_of_dihedral_angles=" << parser.getNrOfDihedralAngles()
          << ")";
      return oss.str();
    });

  m.def("split_csv",
        &splitCSV,
        R"pbdoc(
        Read a file containing a number of CSVs. Returns them split up.
        
        :param file_path: Path to the file containing CSV data
        :param delimiter: Delimiter used in the CSV file (default: ',')
        :return: Split CSV data structures
        )pbdoc",
        py::arg("file_path"),
        py::arg("delimiter") = ',',
        ReleaseGil());
}

#endif
