#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/EntityTypes.h"

#include <pybind11/eigen.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace py = pybind11;
using namespace pylimer_tools::entities;

void
init_pylimer_bound_atom(py::module_& m)
{
  py::class_<Atom, py::smart_holder>(m,
                                     "Atom",
                                     R"pbdoc(
       A single bead or atom.
  )pbdoc",
                                     py::module_local())
    .def(py::init<const AtomId,
                  const int,
                  const double,
                  const double,
                  const double,
                  const int,
                  const int,
                  const int>(),
         R"pbdoc(
         Construct this atom.

         :param id: Unique identifier for the atom
         :param type: Type classification of the atom
         :param x: X coordinate position
         :param y: Y coordinate position  
         :param z: Z coordinate position
         :param nx: Periodic image flag in x direction
         :param ny: Periodic image flag in y direction
         :param nz: Periodic image flag in z direction
         )pbdoc",
         py::arg("id"),
         py::arg("type"),
         py::arg("x"),
         py::arg("y"),
         py::arg("z"),
         py::arg("nx"),
         py::arg("ny"),
         py::arg("nz"))
    .def(py::init<const std::unordered_map<std::string, double>&>(),
         R"pbdoc(
         Construct this atom from a properties dictionary.

         The dictionary should contain at least the following keys:
         - "id": Unique identifier for the atom
         - "type": Type classification of the atom  
         - "x", "y", "z": Coordinate positions
         - "nx", "ny", "nz": Periodic image flags
         
         Any additional properties will be stored as extra data.

         :param properties: Dictionary containing atom properties
         )pbdoc",
         py::arg("properties"))
    .def("compute_vector_to",
         &Atom::vectorTo,
         R"pbdoc(
            Compute the vector to another atom.
            
            :param to_atom: The target atom
            :param pbc_box: The periodic boundary conditions box
            :return: Vector pointing from this atom to the target atom
            )pbdoc",
         py::arg("to_atom"),
         py::arg("pbc_box"))
    .def("distance_to",
         &Atom::distanceTo,
         R"pbdoc(
            Compute the distance to another atom.
            
            :param to_atom: The target atom
            :param pbc_box: The periodic boundary conditions box
            :return: Euclidean distance between the atoms
         )pbdoc",
         py::arg("to_atom"),
         py::arg("pbc_box"))
    .def("vector_to_unwrapped",
         &Atom::vectorToUnwrapped,
         R"pbdoc(
         Compute the vector to another atom respecting the periodic image flags.
         
         :param to_atom: The target atom
         :return: Unwrapped vector to the target atom
         )pbdoc")
    .def("distance_to_unwrapped",
         &Atom::distanceToUnwrapped,
         R"pbdoc(
         Compute the distance to another atom respecting the periodic image flags.
         
         :param to_atom: The target atom
         :return: Unwrapped distance to the target atom
         )pbdoc")
    .def("mean_position_with",
         &Atom::meanPositionWith,
         R"pbdoc(
         Compute the mean position between this atom and another atom, considering periodic boundaries.
         
         :param other_atom: The other atom
         :param pbc_box: The periodic boundary conditions box
         :return: Vector representing the mean position
         )pbdoc",
         py::arg("other_atom"),
         py::arg("pbc_box"))
    .def("mean_position_with_unwrapped",
         &Atom::meanPositionWithUnwrapped,
         R"pbdoc(
         Compute the mean position between this atom and another atom using unwrapped coordinates.
         
         :param other_atom: The other atom
         :param pbc_box: The periodic boundary conditions box  
         :return: Vector representing the mean position (unwrapped)
         )pbdoc",
         py::arg("other_atom"),
         py::arg("pbc_box"))
    .def("get_id", &Atom::getId, R"pbdoc(
            Get the ID of the atom.
            
            :return: The atom's unique identifier
            )pbdoc")
    .def("get_type", &Atom::getType, R"pbdoc(
            Get the type of the atom.
            
            :return: The atom's type classification
            )pbdoc")
    .def("get_x", &Atom::getX, R"pbdoc(
            Get the x coordinate of the atom.
            
            :return: The x coordinate
            )pbdoc")
    .def("get_y", &Atom::getY, R"pbdoc(
            Get the y coordinate of the atom.
            
            :return: The y coordinate
            )pbdoc")
    .def("get_z", &Atom::getZ, R"pbdoc(
            Get the z coordinate of the atom.
            
            :return: The z coordinate
            )pbdoc")
    .def("get_nx",
         &Atom::getNX,
         R"pbdoc(
         Get the box image that the atom is in in x direction (also known as `ix` or `nx`).
         
         :return: The periodic image flag in x direction
         )pbdoc")
    .def("get_ny",
         &Atom::getNY,
         R"pbdoc(
         Get the box image that the atom is in in y direction (also known as `iy` or `ny`).
         
         :return: The periodic image flag in y direction
         )pbdoc")
    .def("get_nz",
         &Atom::getNZ,
         R"pbdoc(
         Get the box image that the atom is in in z direction (also known as `iz` or `nz`).
         
         :return: The periodic image flag in z direction
         )pbdoc")
    .def("get_unwrapped_x",
         &Atom::getUnwrappedX,
         R"pbdoc(
         Get the unwrapped x coordinate of the atom.
         
         :param box: The simulation box to use for unwrapping
         :return: The unwrapped x coordinate
         )pbdoc",
         py::arg("box"))
    .def("get_unwrapped_y",
         &Atom::getUnwrappedY,
         R"pbdoc(
         Get the unwrapped y coordinate of the atom.
         
         :param box: The simulation box to use for unwrapping
         :return: The unwrapped y coordinate
         )pbdoc",
         py::arg("box"))
    .def("get_unwrapped_z",
         &Atom::getUnwrappedZ,
         R"pbdoc(
         Get the unwrapped z coordinate of the atom.
         
         :param box: The simulation box to use for unwrapping
         :return: The unwrapped z coordinate
         )pbdoc",
         py::arg("box"))
    .def(
      "get_coordinates",
      [](const Atom& a) { return a.getCoordinates(); },
      R"pbdoc(
         Get the coordinates of this atom as a vector.
         
         :return: A vector containing the x, y, z coordinates
         )pbdoc")
    .def(
      "get_unwrapped_coordinates",
      [](const Atom& a, const Box& box) {
        return a.getUnwrappedCoordinates(box);
      },
      R"pbdoc(
         Get the unwrapped coordinates of this atom.
         
         :param box: The simulation box to use for unwrapping
         :return: A vector containing the unwrapped x, y, z coordinates
         )pbdoc")
    .def("get_extra_data",
         &Atom::getExtraData,
         R"pbdoc(
         Get all extra data properties stored with this atom (e.g., charge, dipole, etc.).
         
         :return: Dictionary containing all extra properties
         )pbdoc")
    .def("get_property",
         &Atom::getProperty,
         R"pbdoc(
         Get a specific property value from the extra data.
         
         :param property: The name of the property to retrieve
         :return: The value of the specified property
         :raises: std::out_of_range if the property doesn't exist
         )pbdoc",
         py::arg("property"))
    .def(
      "__repr__",
      [](const Atom& a) {
        std::ostringstream oss;
        oss << "Atom(id=" << a.getId() << ", type=" << a.getType()
            << ", x=" << a.getX() << ", y=" << a.getY() << ", z=" << a.getZ()
            << ", nx=" << a.getNX() << ", ny=" << a.getNY()
            << ", nz=" << a.getNZ();
        const std::unordered_map<std::string, double>& extra = a.getExtraData();
        if (!extra.empty()) {
          oss << ", extra_properties=" << extra.size();
        }
        oss << ")";
        return oss.str();
      },
      R"pbdoc(
         Return a string representation of the Atom.
         
         :return: String representation showing atom properties
         )pbdoc")
    .def(py::pickle(
           [](const Atom& b) { // __getstate__
             /* Return a tuple that fully encodes the state of the object */
             return py::make_tuple(b.getId(),
                                   b.getType(),
                                   b.getX(),
                                   b.getY(),
                                   b.getZ(),
                                   b.getNX(),
                                   b.getNY(),
                                   b.getNZ(),
                                   b.getExtraData());
           },
           [](py::tuple t) { // __setstate__
             if (t.size() != 9 && t.size() != 8) {
               throw std::runtime_error("Invalid state! Expected 9 elements.");
             }

             /* If there's extra data, create atom with properties instead */
             if (t.size() == 9) {
               std::unordered_map<std::string, double> extra_data =
                 t[8].cast<std::unordered_map<std::string, double>>();
               if (!extra_data.empty()) {
                 // Add standard properties to extra data
                 extra_data["id"] = static_cast<double>(t[0].cast<AtomId>());
                 extra_data["type"] = static_cast<double>(t[1].cast<int>());
                 extra_data["x"] = t[2].cast<double>();
                 extra_data["y"] = t[3].cast<double>();
                 extra_data["z"] = t[4].cast<double>();
                 extra_data["nx"] = static_cast<double>(t[5].cast<int>());
                 extra_data["ny"] = static_cast<double>(t[6].cast<int>());
                 extra_data["nz"] = static_cast<double>(t[7].cast<int>());

                 return Atom(extra_data);
               }
             }

             return Atom(t[0].cast<AtomId>(),
                         t[1].cast<int>(),
                         t[2].cast<double>(),
                         t[3].cast<double>(),
                         t[4].cast<double>(),
                         t[5].cast<int>(),
                         t[6].cast<int>(),
                         t[7].cast<int>());
           }),
         "Provides support for pickling")
    .def(pybind11::self == pybind11::self);
}
