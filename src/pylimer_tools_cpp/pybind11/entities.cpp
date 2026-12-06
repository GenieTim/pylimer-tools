#ifndef PYBIND_ENTITIES_H
#define PYBIND_ENTITIES_H

#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/Molecule.h"
#include "../entities/Universe.h"
#include "../entities/UniverseSequence.h"
#include "../sim/MEHPUtilityStructures.h"

#include "../utils/CerealUtils.h"

#include <pybind11/eigen.h>
#include <pybind11/native_enum.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>

namespace py = pybind11;
using namespace pylimer_tools::entities;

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

void
init_pylimer_bound_entities(py::module_& m)
{
  py::native_enum<pylimer_tools::utils::AtomStyle>(
    m, "AtomStyle", "enum.Enum", "An enumeration of the LAMMPS atom styles.")
#define X(e, n)                                                                \
  .value(#e, pylimer_tools::utils::AtomStyle::e, "LAMMPS atom style '" n "'")
    LAMMPS_ATOM_STYLES
#undef X
      .finalize();

  py::native_enum<ShearPlane>(
    m,
    "ShearPlane",
    "enum.Enum",
    "Simple shear planes specifying displaced axis followed by gradient axis.")
    .value(
      "XY", ShearPlane::XY, "x displaced along y (LAMMPS xy, legacy dir=0)")
    .value(
      "YZ", ShearPlane::YZ, "y displaced along z (LAMMPS yz, legacy dir=1)")
    .value("ZX", ShearPlane::ZX, "z displaced along x (legacy dir=2)")
    .value("XZ", ShearPlane::XZ, "x displaced along z (LAMMPS xz)")
    .value("YX", ShearPlane::YX, "y displaced along x")
    .value("ZY", ShearPlane::ZY, "z displaced along y")
    .finalize();

  py::native_enum<Axis>(m, "Axis", "enum.Enum", "Cartesian coordinate axis.")
    .value("X", Axis::X, "X axis (index 0)")
    .value("Y", Axis::Y, "Y axis (index 1)")
    .value("Z", Axis::Z, "Z axis (index 2)")
    .finalize();

  py::class_<Box, py::smart_holder>(m,
                                    "Box",
                                    R"pbdoc(
        Periodic simulation box supporting orthorhombic, LAMMPS triclinic,
        and general 3D parallelepiped cell matrices with exact Voronoi
        minimum-image periodic boundary conditions.
        )pbdoc",
                                    py::module_local())
    .def(py::init<const double, const double, const double>(),
         py::arg("lx"),
         py::arg("ly"),
         py::arg("lz"))
    .def(py::init<const double,
                  const double,
                  const double,
                  const double,
                  const double,
                  const double>(),
         py::arg("x_lo"),
         py::arg("x_hi"),
         py::arg("y_lo"),
         py::arg("y_hi"),
         py::arg("z_lo"),
         py::arg("z_hi"))
    .def(py::init<const double,
                  const double,
                  const double,
                  const double,
                  const double,
                  const double,
                  const double,
                  const double,
                  const double>(),
         py::arg("x_lo"),
         py::arg("x_hi"),
         py::arg("y_lo"),
         py::arg("y_hi"),
         py::arg("z_lo"),
         py::arg("z_hi"),
         py::arg("xy"),
         py::arg("xz"),
         py::arg("yz"))
    .def(py::init<const Eigen::Matrix3d&, const Eigen::Vector3d&>(),
         py::arg("cell_matrix"),
         py::arg("origin") = Eigen::Vector3d::Zero())
    .def_static("from_cell_matrix",
                &Box::fromCellMatrix,
                R"pbdoc(
          Construct a Box from a 3x3 column-major cell matrix H = [a, b, c]
          and an optional origin.

          :param cell_matrix: Right-handed 3x3 cell matrix with positive determinant
          :param origin: Box origin vector (default: [0, 0, 0])
          :return: Constructed Box
         )pbdoc",
                py::arg("cell_matrix"),
                py::arg("origin") = Eigen::Vector3d::Zero())
    .def_static("from_lattice_vectors",
                &Box::fromLatticeVectors,
                R"pbdoc(
          Construct a Box from three lattice vectors a, b, c and an optional origin.

          :param a: First lattice vector
          :param b: Second lattice vector
          :param c: Third lattice vector
          :param origin: Box origin vector (default: [0, 0, 0])
          :return: Constructed Box
         )pbdoc",
                py::arg("a"),
                py::arg("b"),
                py::arg("c"),
                py::arg("origin") = Eigen::Vector3d::Zero())
    .def_static("simple_shear_deformation_gradient",
                &Box::simpleShearDeformationGradient,
                R"pbdoc(
          Build the 3x3 deformation gradient F = I + gamma * e_disp * e_grad^T
          for simple shear.

          :param shear_magnitude: Engineering shear strain gamma
          :param plane: Shear plane (default: ShearPlane.XY)
          :return: 3x3 deformation gradient matrix F
         )pbdoc",
                py::arg("shear_magnitude"),
                py::arg_v("plane", ShearPlane::XY, "ShearPlane.XY"))
    .def("apply_simple_shear",
         py::overload_cast<const double, const int>(&Box::applySimpleShear),
         R"pbdoc(
          Apply a simple shear to the box.

          For shear magnitude, you specify the shear strain :math:`\gamma`.

          :param shear_magnitude: The shear magnitude (:math:`\gamma`)
          :param shear_direction: Direction of shear: 0 for xy, 1 for yz, 2 for zx.
                                 Use any other integer to disable shear.
         )pbdoc",
         py::arg("shear_magnitude"),
         py::arg("shear_direction") = 0)
    .def(
      "apply_simple_shear",
      py::overload_cast<const double, const ShearPlane>(&Box::applySimpleShear),
      R"pbdoc(
          Apply a simple shear to the box along a specified ShearPlane.

          :param shear_magnitude: The shear magnitude (:math:`\gamma`)
          :param plane: Shear plane enum value
         )pbdoc",
      py::arg("shear_magnitude"),
      py::arg("plane"))
    .def("apply_deformation_gradient",
         &Box::applyDeformationGradient,
         R"pbdoc(
          Deform this box in-place by a 3x3 deformation gradient F (det(F) > 0).

          Updates H -> F @ H and origin -> F @ origin.

          :param F: 3x3 deformation gradient matrix with positive determinant
         )pbdoc",
         py::arg("F"))
    .def("deformed_by",
         &Box::deformedBy,
         R"pbdoc(
          Return a new Box deformed by the 3x3 deformation gradient F (det(F) > 0).

          :param F: 3x3 deformation gradient matrix with positive determinant
          :return: Deformed Box
         )pbdoc",
         py::arg("F"))
    .def("with_simple_shear",
         &Box::withSimpleShear,
         R"pbdoc(
          Return a new Box obtained by composing simple shear onto this box.

          :param shear_magnitude: Shear strain gamma
          :param plane: Shear plane (default: ShearPlane.XY)
          :return: Sheared Box
         )pbdoc",
         py::arg("shear_magnitude"),
         py::arg_v("plane", ShearPlane::XY, "ShearPlane.XY"))
    .def("get_deformation_gradient_to",
         &Box::getDeformationGradientTo,
         R"pbdoc(
          Compute the 3x3 deformation gradient F = H_new @ H_old^{-1} mapping this box to new_box.

          :param new_box: Target Box
          :return: 3x3 deformation gradient matrix F
         )pbdoc",
         py::arg("new_box"))
    .def("get_lammps_tilt_reduced_box",
         &Box::getLammpsTiltReducedBox,
         R"pbdoc(
          Return a lattice-equivalent LAMMPS triclinic Box with reduced tilts
          (|xy| <= Lx/2, |xz| <= Lx/2, |yz| <= Ly/2).

          :return: Tilt-reduced Box
         )pbdoc")
    .def("interpolate",
         &Box::interpolate,
         R"pbdoc(
          Interpolate smoothly (with linear volume evolution) between this box and another box.

          :param other: Target Box
          :param f: Interpolation factor in [0, 1]
          :return: Interpolated Box
         )pbdoc",
         py::arg("other"),
         py::arg("f"))
    .def("get_volume", &Box::getVolume, R"pbdoc(
            Compute the volume of the box.

            :math:`V = \det(H)`

            :return: The volume of the box
            )pbdoc")
    .def(
      "get_l", [](const Box& box) { return box.getL(); }, R"pbdoc(
          Get the three characteristic lengths of the box in an array/list.

          :return: Array containing [Lx, Ly, Lz] box dimensions
      )pbdoc")
    .def("get_lx", &Box::getLx, R"pbdoc(
            Get the length of the box in x direction.

            :return: The x-dimension length of the box
            )pbdoc")
    .def("get_low_x", &Box::getLowX, R"pbdoc(
            Get the lower bound of the box in x direction.

            :return: The lower x-coordinate boundary
            )pbdoc")
    .def("get_high_x", &Box::getHighX, R"pbdoc(
            Get the upper bound of the box in x direction.

            :return: The upper x-coordinate boundary
            )pbdoc")
    .def("get_ly", &Box::getLy, R"pbdoc(
            Get the length of the box in y direction.

            :return: The y-dimension length of the box
            )pbdoc")
    .def("get_low_y", &Box::getLowY, R"pbdoc(
            Get the lower bound of the box in y direction.

            :return: The lower y-coordinate boundary
            )pbdoc")
    .def("get_high_y", &Box::getHighY, R"pbdoc(
            Get the upper bound of the box in y direction.

            :return: The upper y-coordinate boundary
            )pbdoc")
    .def("get_lz", &Box::getLz, R"pbdoc(
            Get the length of the box in z direction.

            :return: The z-dimension length of the box
            )pbdoc")
    .def("get_low_z", &Box::getLowZ, R"pbdoc(
            Get the lower bound of the box in z direction.

            :return: The lower z-coordinate boundary
            )pbdoc")
    .def("get_high_z", &Box::getHighZ, R"pbdoc(
            Get the upper bound of the box in z direction.

            :return: The upper z-coordinate boundary
            )pbdoc")
    .def("get_tilt_xy", &Box::getTiltXY, R"pbdoc(
            Get the xy triclinic tilt entry H[0, 1].
            )pbdoc")
    .def("get_tilt_xz", &Box::getTiltXZ, R"pbdoc(
            Get the xz triclinic tilt entry H[0, 2].
            )pbdoc")
    .def("get_tilt_yz", &Box::getTiltYZ, R"pbdoc(
            Get the yz triclinic tilt entry H[1, 2].
            )pbdoc")
    .def("get_cell_matrix", &Box::getCellMatrix, R"pbdoc(
            Get the 3x3 cell matrix H = [a, b, c].
            )pbdoc")
    .def("get_inverse_cell_matrix", &Box::getInverseCellMatrix, R"pbdoc(
            Get the inverse 3x3 cell matrix H^{-1}.
            )pbdoc")
    .def("get_reduced_cell_matrix", &Box::getReducedCellMatrix, R"pbdoc(
            Get the LLL/Minkowski-reduced 3x3 lattice basis matrix.
            )pbdoc")
    .def("get_origin", &Box::getOrigin, R"pbdoc(
            Get the origin vector r0 of the box.
            )pbdoc")
    .def("get_lattice_vector",
         &Box::getLatticeVector,
         R"pbdoc(
            Get lattice vector i (0, 1, or 2) as a 3D vector.
            )pbdoc",
         py::arg("i"))
    .def("get_edge_lengths", &Box::getEdgeLengths, R"pbdoc(
            Get Euclidean norms [||a||, ||b||, ||c||] of the three lattice vectors.
            )pbdoc")
    .def("get_perpendicular_thicknesses",
         &Box::getPerpendicularThicknesses,
         R"pbdoc(
            Get perpendicular thicknesses between opposite parallel faces of H.
            )pbdoc")
    .def("get_min_perpendicular_thickness",
         &Box::getMinPerpendicularThickness,
         R"pbdoc(
            Get minimum perpendicular thickness of the LLL/Minkowski-reduced cell.
            )pbdoc")
    .def("is_orthogonal", &Box::isOrthogonal, R"pbdoc(
            Check whether the box is purely orthorhombic (zero off-diagonal entries).
            )pbdoc")
    .def("is_triclinic", &Box::isTriclinic, R"pbdoc(
            Check whether the box has non-zero off-diagonal triclinic entries.
            )pbdoc")
    .def("is_lammps_triclinic", &Box::isLammpsTriclinic, R"pbdoc(
            Check whether the cell matrix is upper-triangular with positive diagonal (LAMMPS convention).
            )pbdoc")
    .def("is_sheared", &Box::isSheared, R"pbdoc(
            Check whether the box is non-orthogonal (sheared or triclinic).
            )pbdoc")
    .def("get_shear_magnitude", &Box::getShearMagnitude, R"pbdoc(
            Get legacy single-axis cyclic simple shear magnitude, or 0.0 otherwise.
            )pbdoc")
    .def("get_shear_direction", &Box::getShearDirection, R"pbdoc(
            Get legacy single-axis cyclic shear direction (0, 1, or 2), or -1 otherwise.
            )pbdoc")
    .def("to_fractional",
         &Box::toFractional,
         R"pbdoc(
            Convert a Cartesian point to fractional box coordinates H^{-1} (r - r0).
            )pbdoc",
         py::arg("point"))
    .def("from_fractional",
         &Box::fromFractional,
         R"pbdoc(
            Convert fractional box coordinates to a Cartesian point r0 + H * s.
            )pbdoc",
         py::arg("frac"))
    .def("get_image_offset",
         &Box::getImageOffset,
         R"pbdoc(
            Compute periodic lattice displacement H * [nx, ny, nz].
            )pbdoc",
         py::arg("nx"),
         py::arg("ny"),
         py::arg("nz"))
    .def("get_bounding_box", &Box::getBoundingBox, R"pbdoc(
     Get an orthogonal box that encloses all 8 corners of this box.
     
     For orthogonal boxes, the resulting box is identical to the current box.

     :return: A new Box object representing the bounding box
    )pbdoc")
    .def(
      "adjust_positions_to",
      [](const Box& box,
         const Eigen::Ref<const Eigen::VectorXd>& positions,
         const Box& newBox) {
        Eigen::VectorXd out = positions;
        box.adjustPositionsTo(out, newBox);
        return out;
      },
      R"pbdoc(
      Affinely map flattened 3N point positions from this box to new_box.

      :param positions: Flattened 3N point positions
      :param new_box: Target Box
      :return: Affinely transformed positions
      )pbdoc",
      py::arg("positions"),
      py::arg("new_box"))
    .def(
      "adjust_vectors_to",
      [](const Box& box,
         const Eigen::Ref<const Eigen::VectorXd>& vectors,
         const Box& newBox) {
        Eigen::VectorXd out = vectors;
        box.adjustVectorsTo(out, newBox);
        return out;
      },
      R"pbdoc(
      Linearly map flattened 3N displacement/offset vectors from this box to new_box.

      :param vectors: Flattened 3N displacement or offset vectors
      :param new_box: Target Box
      :return: Linearly transformed vectors
      )pbdoc",
      py::arg("vectors"),
      py::arg("new_box"))
    .def(
      "apply_pbc",
      [](const Box& box, const Eigen::Ref<const Eigen::VectorXd>& distances) {
        Eigen::VectorXd dist = distances;
        box.handlePBC(dist);
        return dist;
      },
      R"pbdoc(
      Apply periodic boundary conditions (PBC): wrap distances into the Voronoi minimum-image cell.
      
      :param distances: The distances to adjust
      :return: The adjusted distances
      )pbdoc",
      py::arg("distances"))
    .def("get_offset",
         &Box::getOffset,
         R"pbdoc(
     Compute the offset required to compensate for periodic boundary conditions.

     Useful e.g. if you are using absolute coordinates for distances, but 
     still need an infinite network, 
     e.g., if the bonds need to be able to get longer than half the box.
     
     :param distances: The distances to compute offset for
     :return: The computed offset
    )pbdoc",
         py::arg("distances"))
    .def("is_valid_offset",
         &Box::isValidOffset,
         R"pbdoc(
          Check whether the passed offset is a valid lattice offset in this box.
          
          :param potential_offset: The offset to validate
          :param abs_precision: Absolute precision for the validation
          :return: True if the offset is valid, False otherwise
     )pbdoc",
         py::arg("potential_offset"),
         py::arg("abs_precision") = 1e-5)
    .def(
      "__repr__",
      [](const Box& b) {
        std::ostringstream oss;
        if (b.isOrthogonal()) {
          oss << "Box(lx=" << b.getLx() << ", ly=" << b.getLy()
              << ", lz=" << b.getLz() << ")";
        } else if (b.isLammpsTriclinic()) {
          oss << "Box(lx=" << b.getLx() << ", ly=" << b.getLy()
              << ", lz=" << b.getLz() << ", xy=" << b.getTiltXY()
              << ", xz=" << b.getTiltXZ() << ", yz=" << b.getTiltYZ() << ")";
        } else {
          const Eigen::Matrix3d& H = b.getCellMatrix();
          oss << "Box(cell_matrix=[[" << H(0, 0) << ", " << H(0, 1) << ", "
              << H(0, 2) << "], [" << H(1, 0) << ", " << H(1, 1) << ", "
              << H(1, 2) << "], [" << H(2, 0) << ", " << H(2, 1) << ", "
              << H(2, 2) << "]])";
        }
        return oss.str();
      },
      R"pbdoc(
         Return a string representation of the Box.
         
         :return: String representation showing box dimensions and triclinic parameters
         )pbdoc")
    .def(pybind11::self == pybind11::self)
    .def(pybind11::self != pybind11::self)
    .def(py::pickle(
           [](const Box& b) { // __getstate__
             const Eigen::Vector3d origin = b.getOrigin();
             const Eigen::Matrix3d& H = b.getCellMatrix();
             return py::make_tuple(origin[0],
                                   origin[1],
                                   origin[2],
                                   H(0, 0),
                                   H(0, 1),
                                   H(0, 2),
                                   H(1, 0),
                                   H(1, 1),
                                   H(1, 2),
                                   H(2, 0),
                                   H(2, 1),
                                   H(2, 2));
           },
           [](py::tuple t) { // __setstate__
             if (t.size() == 12) {
               const Eigen::Vector3d origin(
                 t[0].cast<double>(), t[1].cast<double>(), t[2].cast<double>());
               Eigen::Matrix3d H;
               H << t[3].cast<double>(), t[4].cast<double>(),
                 t[5].cast<double>(), t[6].cast<double>(), t[7].cast<double>(),
                 t[8].cast<double>(), t[9].cast<double>(), t[10].cast<double>(),
                 t[11].cast<double>();
               return Box(H, origin);
             }
             if (t.size() == 6 || t.size() == 8) {
               Box b(t[0].cast<double>(),
                     t[1].cast<double>(),
                     t[2].cast<double>(),
                     t[3].cast<double>(),
                     t[4].cast<double>(),
                     t[5].cast<double>());
               if (t.size() == 8) {
                 b.applySimpleShear(t[6].cast<double>(), t[7].cast<int>());
               }
               return b;
             }
             throw std::runtime_error(
               "Invalid pickled Box state tuple size: expected 6, 8, or 12.");
           }),
         "Provides support for pickling.");

  py::class_<Atom, py::smart_holder>(m,
                                     "Atom",
                                     R"pbdoc(
       A single bead or atom.
  )pbdoc",
                                     py::module_local())
    .def(py::init<const long int,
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
    .def(py::init<std::unordered_map<std::string, double>&>(),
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
               auto extra_data =
                 t[8].cast<std::unordered_map<std::string, double>>();
               if (!extra_data.empty()) {
                 // Add standard properties to extra data
                 extra_data["id"] = static_cast<double>(t[0].cast<long int>());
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

             return Atom(t[0].cast<long int>(),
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
    .def("get_atoms_connected_to_vertex",
         &Molecule::getAtomsConnectedTo,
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
    .def("get_edges", &Molecule::getEdges, R"pbdoc(
            Get all bonds. Returns a dict with three properties: 'edge_from', 'edge_to' and 'edge_type'.
            The order is not necessarily related to any structural property.
            
            .. note::
               The integer values returned refer to the vertex ids, not the atom ids.
               Use :meth:`~pylimer_tools_cpp.Molecule.get_atom_id_by_idx` to translate them to atom ids, or 
               :meth:`~pylimer_tools_cpp.Molecule.get_bonds` to have that done for you.
               
            :return: Dictionary with edge information
            )pbdoc")
    .def("get_bonds", &Molecule::getBonds, R"pbdoc(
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
      [](const Molecule& molecule, const size_t id) {
        return molecule.getAtomByVertexIdx(
          molecule.getIdxByAtomId(static_cast<long>(id)));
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
    .def("compute_bond_lengths",
         &Molecule::computeBondLengths,
         R"pbdoc(
         Compute the length of each bond in the molecule, respecting periodic boundaries.
         
         :return: A vector of bond lengths
         )pbdoc")
    .def("compute_radius_of_gyration",
         &Molecule::computeRadiusOfGyration,
         R"pbdoc(
            Compute the radius of gyration, :math:`R_g^2` of this molecule.
            
            :math:`{R_g}^2 = \\frac{1}{M} \sum_i m_i (r_i - r_{cm})^2`,
            where :math:`M` is the total mass of the molecule, :math:`r_{cm}`
            are the coordinates of the center of mass of the molecule and the
            sum is over all contained atoms.
            
            :return: The radius of gyration squared
            )pbdoc")
    .def("compute_radius_of_gyration_with_derived_image_flags",
         &Molecule::computeRadiusOfGyrationWithDerivedImageFlags,
         R"pbdoc(
            Compute the radius of gyration, :math:`R_g^2` of this molecule,
            but ignoring the image flags attached to the atoms.
            This only works for Molecules that can be lined up with 
            :meth:`~pylimer_tools_cpp.Molecule.get_atoms_lined_up`,
            as it needs the atoms sorted such that the periodic box can still be respected somewhat.
            In other words, this function computes the radius of gyration 
            assuming the distance between two lined-up beads 
            is smaller than half the periodic box in each direction.
            
            See also: :meth:`~pylimer_tools_cpp.Molecule.compute_radius_of_gyration`.
            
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
        if (index > static_cast<size_t>(molecule.getLength())) {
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
    // .def(py::pickle(
    //      [](const Molecule &molecule) { // __getstate__
    //        /* Return a tuple that fully encodes the state of the object */
    //           return py::make_tuple(molecule.)
    //      }
    // ))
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
    "enum.IntEnum",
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
    .def_readonly("max_bond_length", &BondLengthStats::maxBondLength);

  py::class_<EndToEndStats>(m, "EndToEndStats", R"pbdoc(
    Summary statistics for realized end-to-end distances.
  )pbdoc")
    .def(py::init<>())
    .def_readonly("nr_of_strands", &EndToEndStats::nrOfStrands)
    .def_readonly("nr_of_excluded_zero_length",
                  &EndToEndStats::nrOfExcludedZeroLength)
    .def_readonly("mean_end_to_end_distance",
                  &EndToEndStats::meanEndToEndDistance)
    .def_readonly("mean_squared_end_to_end_distance",
                  &EndToEndStats::meanSquaredEndToEndDistance);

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
         py::overload_cast<const std::vector<long int>&,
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
         py::arg("nz"))
    .def("remove_atoms",
         &Universe::removeAtoms,
         R"pbdoc(
          Remove atoms and all associated bonds by their atom IDs. 
          
          :param atom_ids: Vector of atom IDs to remove
          )pbdoc",
         py::arg("atom_ids"))
    .def("replace_atom",
         &Universe::replaceAtom,
         R"pbdoc(
          Replace the properties of an atom with the properties of another given atom.
          
          :param atom_id: ID of the atom to replace
          :param replacement_atom: The atom with new properties
          )pbdoc",
         py::arg("atom_id"),
         py::arg("replacement_atom"))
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
    .def("add_bonds",
         py::overload_cast<const std::vector<long int>&,
                           const std::vector<long int>&>(&Universe::addBonds),
         R"pbdoc(
         Add bonds to the underlying atoms, edges to the underlying graph. 
         If the connected atoms are not found, the bonds are silently skipped.
         
         :param bonds_from: Vector of atom IDs for bond start points
         :param bonds_to: Vector of atom IDs for bond end points
         )pbdoc",
         py::arg("bonds_from"),
         py::arg("bonds_to"))
    .def("add_bonds",
         py::overload_cast<const size_t,
                           const std::vector<long int>&,
                           const std::vector<long int>&,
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
         py::arg("simplify_universe") = true)
    .def("add_bonds_with_types",
         py::overload_cast<const std::vector<long int>&,
                           const std::vector<long int>&,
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
         py::arg("bond_types"))
    .def("remove_bonds",
         &Universe::removeBonds,
         R"pbdoc(
          Remove bonds by their connected atom IDs. 
          
          :param bonds_from: Vector of starting atom IDs
          :param bonds_to: Vector of ending atom IDs
          )pbdoc",
         py::arg("bonds_from"),
         py::arg("bonds_to"))
    .def("remove_bonds_by_type",
         &Universe::removeBondsOfType,
         R"pbdoc(
          Remove bonds with a specific type. 
          
          :param bond_type: The bond type to remove
          )pbdoc",
         py::arg("bond_type"))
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
    .def("hash_angle_type",
         &Universe::hashAngleType,
         R"pbdoc(
          Convert the three integers to one long number/hash.
          Used internally for duplicate detection.
          
          :param angle_from: First atom ID in the angle
          :param angle_via: Middle atom ID in the angle
          :param angle_to: Last atom ID in the angle
          :return: Hash value for the angle type
     )pbdoc",
         py::arg("angle_from"),
         py::arg("angle_via"),
         py::arg("angle_to"))
    .def("hash_dihedral_angle_type",
         &Universe::hashDihedralAngleType,
         R"pbdoc(
          Convert the four integers to one long number/hash.
          Used internally for duplicate detection.
          
          :param angle_from: First atom ID in the dihedral
          :param angle_via1: Second atom ID in the dihedral
          :param angle_via2: Third atom ID in the dihedral
          :param angle_to: Fourth atom ID in the dihedral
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
         &Universe::setPropertyValue<double>,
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
    .def("get_clusters", &Universe::getClusters, R"pbdoc(
          Get the components of the universe that are not connected to each other.
          Returns a list of :class:`~pylimer_tools_cpp.Universe` objects.
          Unconnected, free atoms/beads become their own :class:`~pylimer_tools_cpp.Universe`.
          
          :return: List of disconnected Universe components
          )pbdoc")
    .def("get_nr_of_clusters",
         &Universe::getNrOfClusters,
         R"pbdoc(
          Count the number of disconnected components (clusters) in the universe
          without constructing sub-Universe objects.

          :return: Number of connected components
          )pbdoc")
    .def("get_cluster_sizes",
         &Universe::getClusterSizes,
         R"pbdoc(
          Get the number of atoms in each connected component (cluster) of the universe.

          :return: List of atom counts per connected component
          )pbdoc")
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
         py::arg("atom_type_to_omit") = -1)
    .def("get_molecules",
         py::overload_cast<const std::vector<int>&>(&Universe::getMolecules,
                                                    py::const_),
         R"pbdoc(
          Decompose the Universe into molecules by omitting all atoms whose type is in ``atom_types_to_omit``.

          :param atom_types_to_omit: List of atom types to omit (e.g., multiple crosslinker types).
          :return: List of molecules
          )pbdoc",
         py::arg("atom_types_to_omit"))
    .def("get_nr_of_molecules",
         &Universe::getNrOfMolecules,
         R"pbdoc(
          Count the number of molecules obtained when omitting ``atom_type_to_omit``,
          without materializing Molecule objects unless already cached.

          :param atom_type_to_omit: The atom type to omit (default: -1, omit none).
          :return: Number of molecules
          )pbdoc",
         py::arg("atom_type_to_omit") = -1)
    .def("get_atoms_connected_to_vertex",
         &Universe::getAtomsConnectedTo,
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
    .def("get_vertex_degrees", &Universe::getVertexDegrees, R"pbdoc(
          Get the degree (functionality) of each vertex.
     )pbdoc")
    .def("count_loop_lengths",
         &Universe::countLoopLengths,
         R"pbdoc(
          Find all loops (below a specific length) and count the number of atoms involved in them.
          Returns the count, how many loops per length are found.
         )pbdoc",
         py::arg("max_length") = -1)
    .def("find_loops",
         &Universe::findLoopsOfAtoms,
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
         py::arg("skip_self_loops") = false)
    .def("find_minimal_order_loop_from",
         &Universe::findMinimalOrderLoopFrom,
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
         py::arg("skip_self_loops") = false)
    .def("count_atom_types",
         &Universe::countAtomTypes,
         R"pbdoc(
          Count how often each atom type is present.
          
          :return: Dictionary mapping atom types to their counts
     )pbdoc")
    .def("count_atoms_in_skin_distance",
         &Universe::countAtomsInSkinDistance,
         R"pbdoc(
          This is a function that may help you to compute the radial distribution function.
          It loops through all atoms and counts neighbors within specified distance ranges.

          :param distances: The edges of the bins for distance counting
          :param unwrapped: Whether to measure the distance in unwrapped coordinates or as PBC-corrected distance
          :return: Array of counts for each distance bin
     )pbdoc",
         py::arg("distances"),
         py::arg("unwrapped") = false)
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
         py::arg("crosslinker_type"))
    .def("get_network_of_crosslinker",
         &Universe::getNetworkOfCrosslinker,
         R"pbdoc(
            Reduce the network to contain only crosslinkers, replacing all the strands with a single bond.
            Useful e.g. to reduce the memory usage and runtime of 
            :meth:`~pylimer_tools_cpp.Universe.find_loops` or 
            :meth:`~pylimer_tools_cpp.Universe.has_infinite_strand`.
            
            Further use :meth:`~pylimer_tools_cpp.Universe.simplify` to remove primary loops.
            
            :param crosslinker_type: The type of crosslinker atoms
            :return: Reduced network containing only crosslinkers
          )pbdoc",
         py::arg("crosslinker_type"))
    .def("to_crosslinker_universe",
         &Universe::toCrosslinkerUniverse,
         R"pbdoc(
            Convert this Universe into a CrosslinkerUniverse representation.

            Extracts all crosslinkers and strands, lining up beads deterministically.

            :param crosslinker_type: Type ID of crosslinker atoms (default: 2)
            :return: CrosslinkerUniverse struct
         )pbdoc",
         py::arg("crosslinker_type") = 2)
    .def("peel_topological_leaves",
         &Universe::peelTopologicalLeaves,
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
         py::arg("crosslinker_type") = 2)
    .def("identify_active_atoms",
         &Universe::identifyActiveAtoms,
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
         py::arg("crosslinker_type") = 2)
    .def("contract_vertices_along_bond_type",
         &Universe::contractVerticesAlongBondType,
         R"pbdoc(
          Merge vertices along a specific bond type.

          May result in new self-loops; use :meth:`~pylimer_tools_cpp.Universe.simplify` to remove them.
          
          :param bond_type: The bond type to contract along
         )pbdoc",
         py::arg("bond_type"))
    .def("get_atom_types",
         &Universe::getAtomTypes,
         R"pbdoc(
          Get all types (each one for each atom) ordered by atom vertex ID.
          
          :return: Vector of atom types in vertex order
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
         &Molecule::getAtomByVertexIdx,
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
    .def("get_edges", &Universe::getEdges, R"pbdoc(
            Get all edges. Returns a dict with three properties: 'edge_from', 'edge_to' and 'edge_type'.
            The order is not necessarily related to any structural characteristic.
            
            .. note::
               The integer values returned refer to the vertex IDs, not the atom IDs.
               Use :meth:`~pylimer_tools_cpp.Universe.get_atom_id_by_idx` to translate them to atom IDs, or
               :meth:`~pylimer_tools_cpp.Universe.get_bonds` to have that done for you.
               
            :return: Dictionary with edge information
            )pbdoc")
    .def("interpolate_edges",
         &Universe::interpolateEdges,
         R"pbdoc(
          Get more or less edges than currently present, interpolating between junctions.
          
          :param crosslinker_type: The type of crosslinker atoms
          :param interpolation_factor: Factor for edge interpolation
          :return: Interpolated edge structure
         )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("interpolation_factor"))
    .def("get_bonds", &Universe::getBonds, R"pbdoc(
            Get all bonds. Returns a dict with three properties: 'bond_from', 'bond_to' and 'bond_type'.
            The order is not necessarily related to any structural characteristic.
            
            :return: Dictionary with bond information
            )pbdoc")
    .def("get_angles", &Universe::getAngles, R"pbdoc(
           Get all angles added to this network.

           Returns a dict with three properties: 'angle_from', 'angle_via' and 'angle_to'.

           .. note::
               The integer values returned refer to the atom IDs, not the vertex IDs.
               Use :meth:`~pylimer_tools_cpp.Universe.get_idx_by_atom_id` to translate them to vertex IDs.
               
           :return: Dictionary with angle information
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
      )pbdoc")
    .def("get_nr_of_bonds_of_vertex",
         &Universe::computeFunctionalityForVertex,
         R"pbdoc(
       Count the number of immediate neighbors of an atom, specified by its vertex ID.

       :param vertex_id: The vertex ID of the atom to query
       :return: Number of bonds connected to the vertex
      )pbdoc")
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
         &Universe::computeBondVectors,
         R"pbdoc(
         Compute the vectors of each bond in the molecule, respecting periodic boundaries.
         
         :return: A list of bond vectors
         )pbdoc")
    .def("compute_bond_lengths",
         &Universe::computeBondLengths,
         R"pbdoc(
         Compute the length of each bond in the molecule, respecting periodic boundaries.
         
         :return: A list of bond lengths
         )pbdoc")
    .def("compute_angles",
         &Universe::computeAngles,
         R"pbdoc(
         Compute the angle of each angle in the molecule, respecting periodic boundaries.
         
         :return: A list of angle values in radians
         )pbdoc")
    .def("detect_angles",
         &Universe::detectAngles,
         R"pbdoc(
          Detect angles in the network based on the current bonds.
          Return the result in the same format as :meth:`~pylimer_tools_cpp.Universe.get_angles`, 
          but all angles that are detected in the network, rather than the ones already set.
          Note that the angle types are determined by 
          :meth:`~pylimer_tools_cpp.Universe.hash_angle_type`,
          which serves angle types that should be mapped by you back to smaller numbers, 
          before serving them again to :meth:`~pylimer_tools_cpp.Universe.add_angles`,
          if you want to have them written e.g. for LAMMPS.
          
          :return: Dictionary with detected angle information
         )pbdoc")
    .def("detect_dihedral_angles",
         &Universe::detectDihedralAngles,
         R"pbdoc(
          Detect dihedral angles in the network based on the current bonds.
          Return the result in the same format as :meth:`~pylimer_tools_cpp.Universe.get_dihedral_angles`, 
          but all dihedral angles that are detected in the network, rather than the ones already set.
          Note that the angle types are determined by 
          :meth:`~pylimer_tools_cpp.Universe.hash_dihedral_angle_type`,
          which serves angle types that should be mapped by you back to smaller numbers, 
          before serving them to :meth:`~pylimer_tools_cpp.Universe.add_dihedral_angles`,
          if you want to have them written e.g. for LAMMPS.

          :return: Dictionary with detected dihedral angle information
         )pbdoc")
    .def("has_infinite_strand",
         &Universe::hasInfiniteStrand,
         R"pbdoc(
           Check whether there is a strand (with crosslinker) in the universe that loops through periodic images without coming back.
           
            .. warning::
               There are exponentially many paths between two crosslinkers of a network,
               and you may run out of memory when using this function, if your Universe/Network is lattice-like. 
               
           :return: True if infinite strands are detected, False otherwise
           )pbdoc")
    .def("determine_functionality_per_type",
         &Universe::determineFunctionalityPerType,
         R"pbdoc(
            Find the maximum functionality of each atom type in the network.
            
            :return: Dictionary mapping atom types to maximum functionality
            )pbdoc")
    .def("determine_effective_functionality_per_type",
         &Universe::determineEffectiveFunctionalityPerType,
         R"pbdoc(
            Find the average functionality of each atom type in the network.
            
            :return: Dictionary mapping atom types to average functionality
            )pbdoc")
    .def("compute_mean_strand_length",
         &Universe::getMeanStrandLength,
         R"pbdoc(
              Compute the mean number of beads per strand.
              
              :param crosslinker_type: The type of crosslinker atoms
              :return: Mean strand length
              )pbdoc",
         py::arg("crosslinker_type"))
    .def("compute_total_mass", &Universe::computeTotalMass, R"pbdoc(
          Compute the total mass of this network/universe in whatever mass unit was used when 
          :meth:`~pylimer_tools_cpp.Universe.set_masses` was called.
          
          :return: Total mass of the universe
     )pbdoc")
    .def("compute_number_average_molecular_weight",
         &Universe::computeNumberAverageMolecularWeight,
         R"pbdoc(
              Compute the number average molecular weight.

              .. note:: 
                    Crosslinkers are ignored completely.
                    
              :param crosslinker_type: The type of crosslinker atoms
              :return: Number average molecular weight
              )pbdoc",
         py::arg("crosslinker_type"))
    .def("compute_weight_average_molecular_weight",
         &Universe::computeWeightAverageMolecularWeight,
         R"pbdoc(
              Compute the weight average molecular weight.

              .. note:: 
                    Crosslinkers are ignored completely.
                    
              :param crosslinker_type: The type of crosslinker atoms
              :return: Weight average molecular weight
              )pbdoc",
         py::arg("crosslinker_type"))
    .def("compute_polydispersity_index",
         &Universe::computePolydispersityIndex,
         R"pbdoc(
              Compute the polydispersity index: 
              the weight average molecular weight over the number average molecular weight.
              )pbdoc",
         py::arg("crosslinker_type"))
    .def("compute_weight_fractions", &Universe::computeWeightFractions, R"pbdoc(
            Compute the weight fractions of each atom type in the network.

            If no masses are stored, assumes a mass of 1 for each atom.

            If the total mass is 0., returns the total mass per atom type.
            )pbdoc")
    .def("compute_end_to_end_distances",
         &Universe::computeEndToEndDistances,
         R"pbdoc(
          Compute the end-to-end distance of each strand in the network.

          .. note::
               Internally, this uses either :meth:`~pylimer_tools_cpp.Molecule.compute_end_to_end_distance` 
               or :meth:`~pylimer_tools_cpp.Molecule.compute_end_to_end_distance_with_derived_image_flags`, 
               depending on `derive_image_flags`.
               Invalid strands (where said function returns 0.0 or -1.0) are ignored.
               
          :param crosslinker_type: The type of crosslinker atoms
          :param derive_image_flags: Whether to derive image flags from connectivity
          :return: List of end-to-end distances
     )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("derive_image_flags") = false)
    .def("compute_mean_end_to_end_distance",
         &Universe::computeMeanEndToEndDistance,
         R"pbdoc(
          Compute the mean of the end-to-end distances of each strand in the network.

          .. note::
               Internally, this uses either :meth:`~pylimer_tools_cpp.Molecule.compute_end_to_end_distance` 
               or :meth:`~pylimer_tools_cpp.Molecule.compute_end_to_end_distance_with_derived_image_flags`, 
               depending on `derive_image_flags`.
               Invalid strands (where said function returns 0.0 or -1.0) are ignored.
               
          :param crosslinker_type: The type of crosslinker atoms
          :param derive_image_flags: Whether to derive image flags from connectivity
          :return: Mean end-to-end distance
     )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("derive_image_flags") = false)
    .def("compute_mean_squared_end_to_end_distance",
         &Universe::computeMeanSquareEndToEndDistance,
         R"pbdoc(
          Compute the mean square of the end-to-end distances of each strand (incl. crosslinks) in the network.

          .. note::
               Internally, this uses either :meth:`~pylimer_tools_cpp.Molecule.compute_end_to_end_distance` 
               or :meth:`~pylimer_tools_cpp.Molecule.compute_end_to_end_distance_with_derived_image_flags`, 
               depending on `derive_image_flags`.
               Invalid strands (where said function returns 0.0 or -1.0) are ignored.
               
          :param crosslinker_type: The type of crosslinker atoms
          :param only_those_with_two_crosslinkers: Whether to only consider strands with two crosslinkers
          :param derive_image_flags: Whether to derive image flags from connectivity
          :return: Mean squared end-to-end distance
     )pbdoc",
         py::arg("crosslinker_type"),
         py::arg("only_those_with_two_crosslinkers") = false,
         py::arg("derive_image_flags") = false)
    .def("compute_bond_length_stats",
         &Universe::computeBondLengthStats,
         R"pbdoc(
          Compute summary bond length statistics (count, mean, mean squared, min, max)
          from the Universe's actual bond coordinates.

          :return: BondLengthStats object.
     )pbdoc")
    .def("compute_end_to_end_stats",
         &Universe::computeEndToEndStats,
         R"pbdoc(
          Compute summary end-to-end distance statistics (count, excluded zero-length count,
          mean, mean squared) for strands matching ``category`` from the Universe's actual coordinates.

          :param crosslinker_type: The type of crosslinker atoms (default: 2)
          :param category: StrandCategory filter (default: NETWORK_STRAND)
          :param derive_image_flags: Whether to derive image flags from connectivity (default: True)
          :return: EndToEndStats object.
     )pbdoc",
         py::arg("crosslinker_type") = 2,
         py::arg_v("category",
                   pylimer_tools::utils::StrandCategory::NETWORK_STRAND,
                   "StrandCategory.NETWORK_STRAND"),
         py::arg("derive_image_flags") = true)
    .def("compute_dxs",
         &Universe::computeDxs,
         R"pbdoc(
         Compute the dx distance for certain bonds (length in x direction).
         
         :param atom_ids_to: Vector of destination atom IDs
         :param atom_ids_from: Vector of source atom IDs
         :return: Vector of x-direction distances
         )pbdoc",
         py::arg("atom_ids_to"),
         py::arg("atom_ids_from"))
    .def("compute_dys",
         &Universe::computeDys,
         R"pbdoc(
         Compute the dy distance for certain bonds (length in y direction).
         
         :param atom_ids_to: Vector of destination atom IDs
         :param atom_ids_from: Vector of source atom IDs
         :return: Vector of y-direction distances
         )pbdoc",
         py::arg("atom_ids_to"),
         py::arg("atom_ids_from"))
    .def("compute_dzs",
         &Universe::computeDzs,
         R"pbdoc(
         Compute the dz distance for certain bonds (length in z direction).
         
         :param atom_ids_to: Vector of destination atom IDs
         :param atom_ids_from: Vector of source atom IDs
         :return: Vector of z-direction distances
         )pbdoc",
         py::arg("atom_ids_to"),
         py::arg("atom_ids_from"))
    .def("compute_temperature",
         &Universe::computeTemperature,
         R"pbdoc(
      Use the velocities per atom to compute the temperature from the kinetic energy of the system.
      
      :param dimensions: Number of dimensions (typically 3)
      :param k_b: Boltzmann constant value
      :return: Computed temperature
      )pbdoc",
         py::arg("dimensions") = 3,
         py::arg("k_b") = 1.)
    .def("simplify",
         &Universe::simplify,
         R"pbdoc(
         Remove self links and double bonds. This function is called 
         automatically after adding bonds.
         
         This operation cleans up the graph structure by removing
         redundant connections.
         )pbdoc")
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
    //     .def(pybind11::self == pybind11::self)
    .def(
      "__getitem__",
      [](const Universe& u, const size_t index) {
        if (index > u.getNrOfAtoms()) {
          throw py::index_error();
        }
        return u.getAtom(static_cast<int>(
          u.getAtomIdByIdx(static_cast<igraph_integer_t>(index))));
      },
      R"pbdoc(
       Access an atom by its vertex index.
  )pbdoc")
    .def("find_loop_entanglements",
         &Universe::findLoopEntanglements,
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
         py::arg("edge_indices_loop1") = std::vector<igraph_integer_t>{},
         py::arg("edge_indices_loop2") = std::vector<igraph_integer_t>{})
    .def("__contains__", &Universe::containsAtom, R"pbdoc(
          Check whether a particular atom is contained in this universe.
     )pbdoc")
    .def("__len__", &Universe::getNrOfAtoms, R"pbdoc(
       Get the number of atoms in this universe.
  )pbdoc")
#ifdef CEREALIZABLE
    .def(py::pickle(
      [](const Universe& u) {
        return py::make_tuple(pylimer_tools::utils::serializeToString(u));
      },
      [](py::tuple t) {
        std::string in = t[0].cast<std::string>();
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
        if (index > us.getLength()) {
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

#endif
