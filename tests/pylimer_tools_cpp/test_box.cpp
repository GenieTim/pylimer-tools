#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/utils/CerealUtils.h"

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <iostream>
#include <string>
extern "C"
{
#include <igraph/igraph.h>
}

namespace pe = pylimer_tools::entities;

TEST_CASE("Box can do PBC computations", "[entity][Box][header_tests]")
{
  std::cout << "Running test \"Box can do PBC computations\"" << std::endl;
  SECTION("Positive Box")
  {
    pe::Box testBox = pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
    REQUIRE(testBox.getVolume() == Catch::Approx(10. * 10. * 10.));

    Eigen::Vector3d distances;
    distances << 10.2, 10.2, 10.2;
    REQUIRE_NOTHROW(testBox.handlePBC(distances));
    CHECK(distances[0] == Catch::Approx(10.2 - 10.));
    CHECK(distances[1] == Catch::Approx(10.2 - 10.));
    CHECK(distances[2] == Catch::Approx(10.2 - 10.));

    Eigen::VectorXd distances3(12);
    distances3 << 10.2, 10.2, 10.2, -10.2, -10.2, -10.2, 1.0, 1.0, 1.0, -4.,
      -4., -4.;
    REQUIRE_NOTHROW(testBox.handlePBC(distances3));
    for (Eigen::Index i = 0; i < 3; ++i) {
      CHECK(distances3[i] == Catch::Approx(10.2 - 10.));
      CHECK(distances3[3 + i] == Catch::Approx(-10.2 + 10.));
      CHECK(distances3[6 + i] == Catch::Approx(1.));
      CHECK(distances3[9 + i] == Catch::Approx(-4.));
    }

    std::vector<double> distances2;
    REQUIRE_NOTHROW(testBox.handlePBC(distances2));
    distances2.reserve(3);
    distances2.push_back(10.2);
    distances2.push_back(10.2);
    distances2.push_back(10.2);
    REQUIRE_NOTHROW(testBox.handlePBC(distances2));
    CHECK(distances2[0] == Catch::Approx(10.2 - 10.));
    CHECK(distances2[1] == Catch::Approx(10.2 - 10.));
    CHECK(distances2[2] == Catch::Approx(10.2 - 10.));

    // Eigen::Vector3d distances4;
    // distances4 << 1e100, 0., 0.;
    // REQUIRE_THROWS(testBox.handlePBC(distances4));

    // Eigen::Vector3d distances5;
    // distances5 << -1e100, 0., 0.;
    // REQUIRE_THROWS(testBox.handlePBC(distances5));

    Eigen::Vector3d distances6;
    distances6 << 5.0, 5.0, 5.0;
    REQUIRE_NOTHROW(testBox.handlePBC(distances6));
    CHECK(distances6[0] == Catch::Approx(5.));
    CHECK(distances6[1] == Catch::Approx(5.));
    CHECK(distances6[2] == Catch::Approx(5.));
    testBox.applySimpleShear(0.1, 2);
    REQUIRE_NOTHROW(testBox.handlePBC(distances6));
    // Under exact Voronoi minimum-image PBC, (5,5,5) wraps to (-5, +-5, 4) with
    // squared norm 66 < 75.
    CHECK(distances6.squaredNorm() == Catch::Approx(66.));
    CHECK(distances6[0] == Catch::Approx(-5.));
    CHECK(std::abs(distances6[1]) == Catch::Approx(5.));
    CHECK(distances6[2] == Catch::Approx(4.));
    REQUIRE(testBox.getVolume() == Catch::Approx(10. * 10. * 10.));

    Eigen::Vector3d distances7;
    distances7 << 73.7435, 0.0657623, -5.26946;
    pe::Box testBox2 = pe::Box(75.8649, 75.8649, 75.8649);
    testBox2.applySimpleShear(-0.1, 2);
    REQUIRE_NOTHROW(testBox2.handlePBC(distances7));
    CHECK(distances7[0] == Catch::Approx(-2.12143).epsilon(0.001));
    CHECK_THAT(distances7[1], Catch::Matchers::WithinRel(0.0657623, 0.001));
    CHECK_THAT(distances7[2], Catch::Matchers::WithinRel(2.31703, 0.001));
  }

  SECTION("Mixed Box")
  {
    pe::Box testBox = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
    REQUIRE(testBox.getVolume() == Catch::Approx(20. * 20. * 20.));

    Eigen::Vector3d distances;
    distances << 10.2, 10.2, 10.2;
    REQUIRE_NOTHROW(testBox.handlePBC(distances));
    CHECK(distances[0] == Catch::Approx(10.2 - 20.));
    CHECK(distances[1] == Catch::Approx(10.2 - 20.));
    CHECK(distances[2] == Catch::Approx(10.2 - 20.));
    REQUIRE_NOTHROW(testBox.minImageDistances(distances));
    CHECK(distances[0] == Catch::Approx(10.2 - 20.));
    CHECK(distances[1] == Catch::Approx(10.2 - 20.));
    CHECK(distances[2] == Catch::Approx(10.2 - 20.));

    Eigen::VectorXd distances3(12);
    distances3 << 10.2, 10.2, 10.2, -10.2, -10.2, -10.2, 1.0, 1.0, 1.0, -4.,
      -4., -4.;
    SECTION("PBC")
    {
      REQUIRE_NOTHROW(testBox.handlePBC(distances3));
      for (Eigen::Index i = 0; i < 3; ++i) {
        CHECK(distances3[i] == Catch::Approx(10.2 - 20.));
        CHECK(distances3[3 + i] == Catch::Approx(-10.2 + 20.));
        CHECK(distances3[6 + i] == Catch::Approx(1.));
        CHECK(distances3[9 + i] == Catch::Approx(-4.));
      }
    }

    SECTION("Box placement")
    {
      REQUIRE_NOTHROW(testBox.minImageDistances(distances3));
      for (Eigen::Index i = 0; i < 3; ++i) {
        CHECK(distances3[i] == Catch::Approx(10.2 - 20.));
        CHECK(distances3[3 + i] == Catch::Approx(-10.2 + 20.));
        CHECK(distances3[6 + i] == Catch::Approx(1.));
        CHECK(distances3[9 + i] == Catch::Approx(-4.));
      }
    }

    SECTION("PBC, smaller box")
    {
      pe::Box testBox2 = pe::Box(-5.0, 5.0, -5.0, 5.0, -5.0, 5.0);
      REQUIRE_NOTHROW(testBox2.handlePBC(distances3));
      for (Eigen::Index i = 0; i < 3; ++i) {
        CHECK(distances3[i] == Catch::Approx(10.2 - 10.));
        CHECK(distances3[3 + i] == Catch::Approx(-10.2 + 10.));
        CHECK(distances3[6 + i] == Catch::Approx(1.));
        CHECK(distances3[9 + i] == Catch::Approx(-4.));
      }
    }
  }
}

TEST_CASE("Atoms compute distances PBC correctly",
          "[entity][Atoms][Box][header_tests]")
{
  // related to test "Universe can be used" > "Local Density Computation"
  std::cout << "Running test \"Atoms compute distances PBC correctly\""
            << std::endl;
  pe::Box testBox = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);

  pe::Atom atom1 = pe::Atom(1, 1, 9., 9., 9., 1, 1, 1);
  pe::Atom atom2 = pe::Atom(1, 1, -10., -10., -10., 2, 2, 2);

  double distance = atom1.distanceTo(atom2, testBox);
  CHECK(distance < 2.0);
  CHECK(distance > 1.0);
}

TEST_CASE("Box can adjust coordinates", "[entity][Box]")
{
  std::cout << "Running test \"Box can adjust coordinates\"" << std::endl;
  pe::Box testBox = pe::Box(10.0, 10.0, 10.0);
  REQUIRE(testBox.getVolume() == Catch::Approx(10. * 10. * 10.));

  pe::Box testBox2 = pe::Box(20., 5., 5.);

  Eigen::Vector3d distances;
  distances << 1., 1., 1.;

  testBox.adjustCoordinatesTo(distances, testBox2);
  REQUIRE(distances[0] == Catch::Approx(2.));
  REQUIRE(distances[1] == Catch::Approx(0.5));
  REQUIRE(distances[2] == Catch::Approx(0.5));
}

TEST_CASE("Box works also after simple shear", "[entity][Box]")
{
  std::cout << "Running test \"Box works also after simple shear\""
            << std::endl;
  pe::Box testBox = pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  REQUIRE(testBox == testBox);
  REQUIRE(testBox.getVolume() == Catch::Approx(10. * 10. * 10.));
  testBox.applySimpleShear(0.1, 0);
  REQUIRE(testBox.getVolume() == Catch::Approx(10. * 10. * 10.));

  pe::Box undeformedBox = pe::Box(10.0, 10.0, 10.0);

  Eigen::VectorXd testCoords(12);
  testCoords << 10.2, 10.2, 10.2, -10.2, -10.2, -10.2, 1.0, 1.0, 1.0, -4., -4.,
    -4.;
  Eigen::VectorXd testCoordCopy = testCoords;
  Eigen::VectorXd testCoordCopy2 = testCoords;

  undeformedBox.adjustCoordinatesTo(testCoords, testBox);

  REQUIRE(testCoords[1] == Catch::Approx(10.2));
  REQUIRE(testCoords[0] == Catch::Approx(10.2 + 0.1 * 10.2));

  // deform back
  testBox.adjustCoordinatesTo(testCoords, undeformedBox);

  pe::Box deformedBox2 = pe::Box(10.0, 10.0, 10.0);
  pe::Box largeBox = pe::Box(40., 40., 40.);
  for (int dir = 0; dir < 3; ++dir) {
    deformedBox2.applySimpleShear(0.2, dir);
    // deform
    undeformedBox.adjustCoordinatesTo(testCoords, deformedBox2);
    CHECK(testCoords[(dir + 1) % 3] == Catch::Approx(10.2));
    CHECK(testCoords[dir] == Catch::Approx(10.2 + 0.2 * 10.2));
    // deform back
    deformedBox2.adjustCoordinatesTo(testCoords, undeformedBox);
    for (Eigen::Index i = 0; i < testCoords.size(); ++i) {
      CHECK(testCoords[i] == Catch::Approx(testCoordCopy[i]));
    }
    largeBox.applySimpleShear(0.0, dir);
    largeBox.handlePBC(testCoordCopy2);
    for (Eigen::Index i = 0; i < testCoordCopy.size(); ++i) {
      CHECK(testCoordCopy[i] == Catch::Approx(testCoordCopy2[i]));
    }
  }
}

TEST_CASE("Box's offset corresponds to PBC", "[entity][Box][header_tests]")
{
  pe::Box box = pe::Box(10., 10., 10.);
  Eigen::Vector3d diff = Eigen::Vector3d::Constant(15.);
  CHECK(box.getOffset(diff).isApprox(Eigen::Vector3d::Constant(-20.)));
  Eigen::Vector3d diff2 = diff;
  box.handlePBC(diff2);
  CHECK(box.getOffset(diff2).isApprox(Eigen::Vector3d::Zero()));
  CHECK(diff2.isApprox(Eigen::Vector3d::Constant(-5.)));
  CHECK((diff + box.getOffset(diff)).isApprox(diff2));
  CHECK(box.isValidOffset(box.getOffset(diff)));
  CHECK_FALSE(box.isValidOffset(Eigen::Vector3d::Constant(3.2)));

  // Negative offset validation
  Eigen::Vector3d negValid;
  negValid << -1.0 * box.getLx(), 0.0, 0.0;
  CHECK(box.isValidOffset(negValid));
  Eigen::Vector3d negInvalid;
  negInvalid << -1.5 * box.getLx(), 0.0, 0.0;
  CHECK_FALSE(box.isValidOffset(negInvalid));

  pe::Box box2 = pe::Box(97.383096, 97.383096, 97.383096);
  Eigen::Vector3d offset;
  offset << 97.3831, 2 * 97.3831, -3 * 97.3831;
  CHECK(box2.isValidOffset(offset, 1e-3));
}

TEST_CASE("Box throws", "[entity][Box][header_tests]")
{
  std::cout << "Running test \"Box throws\"" << std::endl;
  REQUIRE_THROWS(pe::Box(0.0, -1.0, 0.0, -1.0, 0.0, -1.0));
}

TEST_CASE("Box can interpolate", "[entity][Box][header_tests]")
{
  std::cout << "Running test \"Box can interpolate\"" << std::endl;
  pe::Box box = pe::Box(10., 10., 10.);
  pe::Box target = pe::Box(20., 5., 10.);
  CHECK(box.getVolume() == Catch::Approx(target.getVolume()));

  pe::Box result = box.interpolate(target, 0.5);
  CHECK(result.getLx() == Catch::Approx(15.));
  CHECK(result.getLy() == Catch::Approx(20. / 3.));
  CHECK(result.getLz() == Catch::Approx(10.));
  CHECK(result.getVolume() == Catch::Approx(box.getVolume()));
  CHECK(result.getShearDirection() == -1);

  result = box.interpolate(target, 1.0);
  CHECK((result.getL().isApprox(target.getL())));
  CHECK(result.getShearDirection() == -1);
  result = box.interpolate(target, 0.0);
  CHECK((result.getL().isApprox(box.getL())));
  CHECK(result.getShearDirection() == -1);

  Eigen::Array3d ls = target.getL();
  CHECK(ls[0] == Catch::Approx(20.));
  CHECK(ls[1] == Catch::Approx(5.));
  CHECK(ls[2] == Catch::Approx(10.));
  Eigen::ArrayXd lsLong = ls.replicate(3, 1);
  for (Eigen::Index i = 0; i < 3; ++i) {
    for (Eigen::Index dir = 0; dir < 3; ++dir) {
      CHECK(lsLong[i * 3 + dir] == Catch::Approx(ls[dir]));
    }
  }
}

TEST_CASE("Box can compute bounding box", "[entity][Box][header_tests]")
{
  std::cout << "Running test \"Box can compute bounding box\"" << std::endl;
  pe::Box box = pe::Box(10., 10., 10.);
  pe::Box boundingBox = box.getBoundingBox();
  CHECK(box == boundingBox);
  box.applySimpleShear(0.1, 0);
  boundingBox = box.getBoundingBox();
  CHECK(box.getLy() == boundingBox.getLy());
  CHECK(box.getLz() == boundingBox.getLz());
  CHECK(box.getLx() * 1.1 == Catch::Approx(boundingBox.getLx()));

  // Negative shear, non-cubic, non-zero origin, and general triclinic
  pe::Box negShearBox(-2.0, 8.0, 1.0, 6.0, 0.0, 4.0, -3.5, 1.2, -0.8);
  const pe::Box negBBox = negShearBox.getBoundingBox();
  const Eigen::Matrix3d& H = negShearBox.getCellMatrix();
  const Eigen::Vector3d orig = negShearBox.getOrigin();
  for (int ix = 0; ix <= 1; ++ix) {
    for (int iy = 0; iy <= 1; ++iy) {
      for (int iz = 0; iz <= 1; ++iz) {
        const Eigen::Vector3d corner = orig + H * Eigen::Vector3d(ix, iy, iz);
        CHECK(corner[0] >= negBBox.getLowX() - 1e-12);
        CHECK(corner[0] <= negBBox.getHighX() + 1e-12);
        CHECK(corner[1] >= negBBox.getLowY() - 1e-12);
        CHECK(corner[1] <= negBBox.getHighY() + 1e-12);
        CHECK(corner[2] >= negBBox.getLowZ() - 1e-12);
        CHECK(corner[2] <= negBBox.getHighZ() + 1e-12);
      }
    }
  }
}

TEST_CASE("Box general triclinic, Voronoi PBC, and deformations",
          "[entity][Box][header_tests]")
{
  auto verifyBruteForceVoronoi = [](const pe::Box& box,
                                    const Eigen::Vector3d& diff) {
    Eigen::Vector3d pbcDiff = diff;
    box.handlePBC(pbcDiff);
    const Eigen::Vector3d offset = box.getOffset(diff);
    CHECK((diff + offset).isApprox(pbcDiff, 1e-10));
    CHECK(box.isValidOffset(offset));
    Eigen::Vector3d pbcTwice = pbcDiff;
    box.handlePBC(pbcTwice);
    CHECK(pbcTwice.isApprox(pbcDiff, 1e-10));

    const Eigen::Matrix3d& Hred = box.getReducedCellMatrix();
    double minSq = std::numeric_limits<double>::infinity();
    for (int i = -4; i <= 4; ++i) {
      for (int j = -4; j <= 4; ++j) {
        for (int k = -4; k <= 4; ++k) {
          const Eigen::Vector3d cand = diff + Hred * Eigen::Vector3d(i, j, k);
          minSq = std::min(minSq, cand.squaredNorm());
        }
      }
    }
    CHECK(pbcDiff.squaredNorm() <= minSq + 1e-9);
  };

  SECTION("Exact Voronoi PBC across large shears, 6 ShearPlanes, and general H")
  {
    const std::vector<Eigen::Vector3d> probes = {
      Eigen::Vector3d(5.0, 5.0, 5.0),
      Eigen::Vector3d(0.2, 9.9, 0.1),
      Eigen::Vector3d(-13.4, 24.7, -8.3),
      Eigen::Vector3d(41.2, -17.9, 31.6)
    };

    for (const pe::ShearPlane plane : { pe::ShearPlane::XY,
                                        pe::ShearPlane::YZ,
                                        pe::ShearPlane::ZX,
                                        pe::ShearPlane::XZ,
                                        pe::ShearPlane::YX,
                                        pe::ShearPlane::ZY }) {
      for (const double gamma : { -3.7, -1.0, 0.5, 2.5, 10.0 }) {
        const pe::Box sheared =
          pe::Box(8.0, 10.0, 12.0).withSimpleShear(gamma, plane);
        CHECK(sheared.getVolume() == Catch::Approx(960.0));
        for (const Eigen::Vector3d& p : probes) {
          verifyBruteForceVoronoi(sheared, p);
        }
      }
    }

    // LAMMPS triclinic box
    const pe::Box triclinic(0.0, 9.0, 0.0, 11.0, 0.0, 8.0, 6.2, -4.1, 5.3);
    CHECK(triclinic.isTriclinic());
    CHECK(triclinic.isLammpsTriclinic());
    for (const Eigen::Vector3d& p : probes) {
      verifyBruteForceVoronoi(triclinic, p);
    }

    // Rotated + stretched + sheared general 3x3 cell matrix
    const Eigen::Matrix3d rot =
      (Eigen::AngleAxisd(0.45, Eigen::Vector3d(1.0, 2.0, -1.0).normalized()))
        .toRotationMatrix();
    Eigen::Matrix3d symStretch;
    symStretch << 1.3, 0.25, -0.15, 0.25, 0.9, 0.18, -0.15, 0.18, 1.1;
    const pe::Box generalBox =
      pe::Box(10.0, 10.0, 10.0).deformedBy(rot * symStretch);
    CHECK(generalBox.isTriclinic());
    CHECK_FALSE(generalBox.isLammpsTriclinic());
    for (const Eigen::Vector3d& p : probes) {
      verifyBruteForceVoronoi(generalBox, p);
    }
  }

  SECTION("isValidOffset rejects non-lattice orthogonal vectors under shear")
  {
    pe::Box box(10.0, 10.0, 10.0);
    box.applySimpleShear(0.5, 0); // b = (5, 10, 0)
    CHECK(box.isValidOffset(Eigen::Vector3d(5.0, 10.0, 0.0)));
    CHECK_FALSE(box.isValidOffset(Eigen::Vector3d(0.0, 10.0, 0.0)));
    CHECK_FALSE(box.isValidOffset(Eigen::Vector3d(1e-9, 10.0, 0.0)));
  }

  SECTION("Operator==, tilt reduction, and interpolation")
  {
    pe::Box bOrtho(10.0, 10.0, 10.0);
    pe::Box bZeroShear(10.0, 10.0, 10.0);
    bZeroShear.applySimpleShear(0.0, 0);
    CHECK(bOrtho == bZeroShear);

    const pe::Box bigTilt(-1.0, 9.0, 2.0, 10.0, 0.0, 12.0, 23.0, -19.0, 11.0);
    const pe::Box reduced = bigTilt.getLammpsTiltReducedBox();
    CHECK(reduced.getVolume() == Catch::Approx(bigTilt.getVolume()));
    CHECK(std::abs(reduced.getTiltXY()) <= 0.5 * reduced.getLx() + 1e-12);
    CHECK(std::abs(reduced.getTiltXZ()) <= 0.5 * reduced.getLx() + 1e-12);
    CHECK(std::abs(reduced.getTiltYZ()) <= 0.5 * reduced.getLy() + 1e-12);
    // Lattice equivalence: columns of reduced must be valid offsets of bigTilt
    for (int c = 0; c < 3; ++c) {
      CHECK(bigTilt.isValidOffset(reduced.getLatticeVector(c)));
    }

    // Interpolation across shifted origins, triclinic tilts, and rotated boxes
    const pe::Box originA(1.0, 11.0, -2.0, 8.0, 0.5, 10.5, 0.0, 0.0, 0.0);
    const pe::Box originB(-3.0, 17.0, 4.0, 9.0, 1.0, 11.0, 2.0, -1.5, 0.8);
    CHECK(originA.interpolate(originB, 0.0) == originA);
    CHECK(originA.interpolate(originB, 1.0) == originB);
    const pe::Box midTri = originA.interpolate(originB, 0.4);
    CHECK(midTri.getVolume() ==
          Catch::Approx(0.6 * originA.getVolume() + 0.4 * originB.getVolume()));

    const Eigen::Matrix3d rot90 =
      Eigen::AngleAxisd(0.6, Eigen::Vector3d(0.0, 0.0, 1.0)).toRotationMatrix();
    const pe::Box rotTarget = originA.deformedBy(rot90);
    const pe::Box midRot = originA.interpolate(rotTarget, 0.5);
    CHECK(midRot.getVolume() == Catch::Approx(0.5 * originA.getVolume() +
                                              0.5 * rotTarget.getVolume()));
  }

  SECTION("Positions vs vectors, wrapping, Atom/Universe consistency, Cereal")
  {
    const pe::Box boxA(1.0, 11.0, 2.0, 12.0, -1.0, 9.0);
    const pe::Box boxB(-2.0, 10.0, 1.0, 11.0, 0.0, 10.0, 3.0, -2.0, 1.5);
    Eigen::VectorXd pos(6);
    pos << 3.0, 4.0, 1.0, 9.0, 10.0, 7.0;
    Eigen::VectorXd vec = pos.tail<3>() - pos.head<3>();
    boxA.adjustPositionsTo(pos, boxB);
    boxA.adjustVectorsTo(vec, boxB);
    CHECK((pos.tail<3>() - pos.head<3>()).isApprox(vec, 1e-12));

    // Wrap <-> unwrap round-trip with non-zero origin + general cell matrix
    const Eigen::Vector3d uPt(17.3, -11.8, 22.4);
    double wx = 0.0, wy = 0.0, wz = 0.0;
    int nx = 0, ny = 0, nz = 0;
    boxB.wrapCoordinatesWithImageFlags(
      uPt[0], uPt[1], uPt[2], wx, wy, wz, nx, ny, nz);
    const Eigen::Vector3d frac = boxB.toFractional(Eigen::Vector3d(wx, wy, wz));
    CHECK(frac[0] >= -1e-12);
    CHECK(frac[0] < 1.0 + 1e-12);
    CHECK(frac[1] >= -1e-12);
    CHECK(frac[1] < 1.0 + 1e-12);
    CHECK(frac[2] >= -1e-12);
    CHECK(frac[2] < 1.0 + 1e-12);

    const pe::Atom atom(1, 1, wx, wy, wz, nx, ny, nz);
    CHECK(atom.getUnwrappedCoordinates(boxB).isApprox(uPt, 1e-12));

    pe::Universe u(boxB);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { wx, wx + 0.5 },
               { wy, wy + 0.2 },
               { wz, wz - 0.3 },
               { nx, nx },
               { ny, ny },
               { nz, nz });
    u.addBonds({ 1 }, { 2 });
    CHECK(u.getUnwrappedPositionVectorForVertex(0, boxB).isApprox(uPt, 1e-12));
    CHECK(u.getUnwrappedVertexCoordinates(boxB).head<3>().isApprox(uPt, 1e-12));

    // Universe::setBox rescale, computeDxs/Dys/Dzs, hasInfiniteStrand
    const pe::Box rotBox = boxB.deformedBy(
      Eigen::AngleAxisd(0.3, Eigen::Vector3d::UnitZ()).toRotationMatrix());
    u.setBox(rotBox, true);
    CHECK(u.getBox() == rotBox);
    const std::vector<double> dxs = u.computeDxs({ 1 }, { 2 });
    const std::vector<double> dys = u.computeDys({ 1 }, { 2 });
    const std::vector<double> dzs = u.computeDzs({ 1 }, { 2 });
    const Eigen::Vector3d bondVec =
      u.getAtom(1).vectorTo(u.getAtom(2), u.getBox());
    CHECK(dxs[0] == Catch::Approx(bondVec[0]));
    CHECK(dys[0] == Catch::Approx(bondVec[1]));
    CHECK(dzs[0] == Catch::Approx(bondVec[2]));
    CHECK_FALSE(u.hasInfiniteStrand(2, 10));

    // PBC-spanning cycle detected in sheared box
    pe::Box shearedRingBox(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 5.0, 0.0, 0.0);
    pe::Universe uLoop(shearedRingBox);
    uLoop.addAtoms({ 1, 2, 3 },
                   { 1, 1, 1 },
                   { 1.0, 4.5, 8.0 },
                   { 1.0, 4.0, 7.5 },
                   { 5.0, 5.0, 5.0 },
                   { 0, 0, 0 },
                   { 0, 0, 0 },
                   { 0, 0, 0 });
    uLoop.addBonds({ 1, 2, 3 }, { 2, 3, 1 });
    CHECK(uLoop.hasInfiniteStrand(2, 5));

    // Cereal round-trip
    const std::string serialized =
      pylimer_tools::utils::serializeToString(rotBox);
    pe::Box deserialized;
    pylimer_tools::utils::deserializeFromString(deserialized, serialized);
    CHECK(deserialized == rotBox);
    CHECK(deserialized.getVolume() == Catch::Approx(rotBox.getVolume()));

    // Non-finite offsets, non-positive precision, and negative dimension index
    const Eigen::Vector3d nanOffset(
      std::numeric_limits<double>::quiet_NaN(), 0.0, 0.0);
    const Eigen::Vector3d infOffset(
      std::numeric_limits<double>::infinity(), 0.0, 0.0);
    for (const pe::Box& bCheck : { pe::Box(10.0, 10.0, 10.0), boxB, rotBox }) {
      CHECK_FALSE(bCheck.isValidOffset(nanOffset));
      CHECK_FALSE(bCheck.isValidOffset(infOffset));
      CHECK_FALSE(bCheck.isValidOffset(Eigen::Vector3d::Zero(), 0.0));
      CHECK_FALSE(bCheck.isValidOffset(Eigen::Vector3d::Zero(), -1e-5));
      CHECK_FALSE(bCheck.isValidOffset(
        Eigen::Vector3d::Zero(), std::numeric_limits<double>::quiet_NaN()));
    }
    CHECK_THROWS_AS(boxB.getL(-1), std::invalid_argument);
    CHECK_THROWS_AS(boxB.getLowL(-1), std::invalid_argument);
    CHECK_THROWS_AS(boxB.getHighL(-1), std::invalid_argument);

    // Exact IEEE-754 boundary wrapping for L = 49.0 (where 49.0 * (1.0 / 49.0)
    // < 1.0)
    const pe::Box box49(0.0, 49.0, 0.0, 49.0, 0.0, 49.0);
    double wx49 = 0.0, wy49 = 0.0, wz49 = 0.0;
    int nx49 = 0, ny49 = 0, nz49 = 0;
    box49.wrapCoordinatesWithImageFlags(
      49.0, 98.0, -49.0, wx49, wy49, wz49, nx49, ny49, nz49);
    CHECK(wx49 == Catch::Approx(0.0).margin(1e-15));
    CHECK(wy49 == Catch::Approx(0.0).margin(1e-15));
    CHECK(wz49 == Catch::Approx(0.0).margin(1e-15));
    CHECK(nx49 == 1);
    CHECK(ny49 == 2);
    CHECK(nz49 == -1);

    // Universe::setBoxLengths forwards rescaleAtomCoordinates
    pe::Universe uRescale(10.0, 10.0, 10.0);
    uRescale.addAtoms(
      { 1 }, { 1 }, { 2.5 }, { 5.0 }, { 7.5 }, { 0 }, { 0 }, { 0 });
    uRescale.setBoxLengths(20.0, 30.0, 40.0, true);
    CHECK(uRescale.getAtom(1).getX() == Catch::Approx(5.0));
    CHECK(uRescale.getAtom(1).getY() == Catch::Approx(15.0));
    CHECK(uRescale.getAtom(1).getZ() == Catch::Approx(30.0));
  }
}
