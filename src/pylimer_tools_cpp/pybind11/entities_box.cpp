#include "../entities/Box.h"
#include "../utils/LammpsAtomStyle.h"

#include <pybind11/eigen.h>
#include <pybind11/native_enum.h>
#include <pybind11/operators.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <sstream>
#include <stdexcept>

namespace py = pybind11;
using namespace pylimer_tools::entities;

void
init_pylimer_bound_box(py::module_& m)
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
          (``|xy| <= Lx/2``, ``|xz| <= Lx/2``, ``|yz| <= Ly/2``).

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
            Get Euclidean norms ``[||a||, ||b||, ||c||]`` of the three lattice vectors.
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
    .def(
      "get_offset",
      [](const Box& box, const Eigen::Ref<const Eigen::VectorXd>& distances) {
        return box.getOffset(distances);
      },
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
}
