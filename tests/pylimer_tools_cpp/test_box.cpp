#include "../../src/pylimer_tools_cpp/calc/InternalCoordinates.h"
#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSerialization.h"
#include "../../src/pylimer_tools_cpp/topo/LoopAnalysis.h"
#include "../../src/pylimer_tools_cpp/utils/CerealUtils.h"

#include <catch2/catch_template_test_macros.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <string>

namespace pe = pylimer_tools::entities;

TEST_CASE("Box can do PBC computations", "[entity][Box][header_tests]")
{
  SECTION("Positive Box")
  {
    pe::Box testBox = pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
    REQUIRE_THAT(testBox.getVolume(),
                 Catch::Matchers::WithinRel(10. * 10. * 10., 1e-5));

    Eigen::Vector3d distances;
    distances << 10.2, 10.2, 10.2;
    REQUIRE_NOTHROW(testBox.handlePBC(distances));
    CHECK_THAT(distances[0], Catch::Matchers::WithinRel(10.2 - 10., 1e-5));
    CHECK_THAT(distances[1], Catch::Matchers::WithinRel(10.2 - 10., 1e-5));
    CHECK_THAT(distances[2], Catch::Matchers::WithinRel(10.2 - 10., 1e-5));

    Eigen::VectorXd distances3(12);
    distances3 << 10.2, 10.2, 10.2, -10.2, -10.2, -10.2, 1.0, 1.0, 1.0, -4.,
      -4., -4.;
    REQUIRE_NOTHROW(testBox.handlePBC(distances3));
    for (Eigen::Index i = 0; i < 3; ++i) {
      CHECK_THAT(distances3[i], Catch::Matchers::WithinRel(10.2 - 10., 1e-5));
      CHECK_THAT(distances3[3 + i],
                 Catch::Matchers::WithinRel(-10.2 + 10., 1e-5));
      CHECK_THAT(distances3[6 + i], Catch::Matchers::WithinRel(1., 1e-5));
      CHECK_THAT(distances3[9 + i], Catch::Matchers::WithinRel(-4., 1e-5));
    }

    std::vector<double> emptyVec;
    REQUIRE_NOTHROW(testBox.handlePBC(emptyVec));

    // Eigen::Vector3d distances4;
    // distances4 << 1e100, 0., 0.;
    // REQUIRE_THROWS(testBox.handlePBC(distances4));

    // Eigen::Vector3d distances5;
    // distances5 << -1e100, 0., 0.;
    // REQUIRE_THROWS(testBox.handlePBC(distances5));

    Eigen::Vector3d distances6;
    distances6 << 5.0, 5.0, 5.0;
    REQUIRE_NOTHROW(testBox.handlePBC(distances6));
    CHECK_THAT(distances6[0], Catch::Matchers::WithinRel(5., 1e-5));
    CHECK_THAT(distances6[1], Catch::Matchers::WithinRel(5., 1e-5));
    CHECK_THAT(distances6[2], Catch::Matchers::WithinRel(5., 1e-5));
    testBox.applySimpleShear(0.1, 2);
    REQUIRE_NOTHROW(testBox.handlePBC(distances6));
    // Under exact Voronoi minimum-image PBC, (5,5,5) wraps to (-5, +-5, 4) with
    // squared norm 66 < 75.
    CHECK_THAT(distances6.squaredNorm(), Catch::Matchers::WithinRel(66., 1e-5));
    CHECK_THAT(distances6[0], Catch::Matchers::WithinRel(-5., 1e-5));
    CHECK_THAT(std::abs(distances6[1]), Catch::Matchers::WithinRel(5., 1e-5));
    CHECK_THAT(distances6[2], Catch::Matchers::WithinRel(4., 1e-5));
    REQUIRE_THAT(testBox.getVolume(),
                 Catch::Matchers::WithinRel(10. * 10. * 10., 1e-5));

    Eigen::Vector3d distances7;
    distances7 << 73.7435, 0.0657623, -5.26946;
    pe::Box testBox2 = pe::Box(75.8649, 75.8649, 75.8649);
    testBox2.applySimpleShear(-0.1, 2);
    REQUIRE_NOTHROW(testBox2.handlePBC(distances7));
    CHECK_THAT(distances7[0], Catch::Matchers::WithinRel(-2.12143, 0.001));
    CHECK_THAT(distances7[1], Catch::Matchers::WithinRel(0.0657623, 0.001));
    CHECK_THAT(distances7[2], Catch::Matchers::WithinRel(2.31703, 0.001));
  }

  SECTION("Mixed Box")
  {
    pe::Box testBox = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
    REQUIRE_THAT(testBox.getVolume(),
                 Catch::Matchers::WithinRel(20. * 20. * 20., 1e-5));

    Eigen::Vector3d distances;
    distances << 10.2, 10.2, 10.2;
    REQUIRE_NOTHROW(testBox.handlePBC(distances));
    CHECK_THAT(distances[0], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
    CHECK_THAT(distances[1], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
    CHECK_THAT(distances[2], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
    REQUIRE_NOTHROW(testBox.handlePBC(distances));
    CHECK_THAT(distances[0], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
    CHECK_THAT(distances[1], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
    CHECK_THAT(distances[2], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));

    Eigen::VectorXd distances3(12);
    distances3 << 10.2, 10.2, 10.2, -10.2, -10.2, -10.2, 1.0, 1.0, 1.0, -4.,
      -4., -4.;
    SECTION("PBC")
    {
      REQUIRE_NOTHROW(testBox.handlePBC(distances3));
      for (Eigen::Index i = 0; i < 3; ++i) {
        CHECK_THAT(distances3[i], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
        CHECK_THAT(distances3[3 + i],
                   Catch::Matchers::WithinRel(-10.2 + 20., 1e-5));
        CHECK_THAT(distances3[6 + i], Catch::Matchers::WithinRel(1., 1e-5));
        CHECK_THAT(distances3[9 + i], Catch::Matchers::WithinRel(-4., 1e-5));
      }
    }

    SECTION("Box placement")
    {
      REQUIRE_NOTHROW(testBox.handlePBC(distances3));
      for (Eigen::Index i = 0; i < 3; ++i) {
        CHECK_THAT(distances3[i], Catch::Matchers::WithinRel(10.2 - 20., 1e-5));
        CHECK_THAT(distances3[3 + i],
                   Catch::Matchers::WithinRel(-10.2 + 20., 1e-5));
        CHECK_THAT(distances3[6 + i], Catch::Matchers::WithinRel(1., 1e-5));
        CHECK_THAT(distances3[9 + i], Catch::Matchers::WithinRel(-4., 1e-5));
      }
    }

    SECTION("PBC, smaller box")
    {
      pe::Box testBox2 = pe::Box(-5.0, 5.0, -5.0, 5.0, -5.0, 5.0);
      REQUIRE_NOTHROW(testBox2.handlePBC(distances3));
      for (Eigen::Index i = 0; i < 3; ++i) {
        CHECK_THAT(distances3[i], Catch::Matchers::WithinRel(10.2 - 10., 1e-5));
        CHECK_THAT(distances3[3 + i],
                   Catch::Matchers::WithinRel(-10.2 + 10., 1e-5));
        CHECK_THAT(distances3[6 + i], Catch::Matchers::WithinRel(1., 1e-5));
        CHECK_THAT(distances3[9 + i], Catch::Matchers::WithinRel(-4., 1e-5));
      }
    }
  }
}

TEMPLATE_TEST_CASE(
  "Box::handlePBC wraps 3D coordinates consistently across container types",
  "[entity][Box][header_tests]",
  Eigen::Vector3d,
  Eigen::VectorXd,
  std::vector<double>)
{
  const pe::Box testBox = pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);

  SECTION("Boundary values")
  {
    const auto [x, y, z, ex, ey, ez] =
      GENERATE(table<double, double, double, double, double, double>(
        { { 10.2, 10.2, 10.2, 0.2, 0.2, 0.2 },
          { -10.2, -10.2, -10.2, -0.2, -0.2, -0.2 },
          { 0.0, 5.0, -5.0, 0.0, 5.0, -5.0 } }));
    CAPTURE(x, y, z);

    TestType vec;
    vec.resize(3);
    vec[0] = x;
    vec[1] = y;
    vec[2] = z;

    REQUIRE_NOTHROW(testBox.handlePBC(vec));
    CHECK_THAT(vec[0],
               Catch::Matchers::WithinRel(ex, 1e-5) ||
                 Catch::Matchers::WithinAbs(ex, 1e-12));
    CHECK_THAT(vec[1],
               Catch::Matchers::WithinRel(ey, 1e-5) ||
                 Catch::Matchers::WithinAbs(ey, 1e-12));
    CHECK_THAT(vec[2],
               Catch::Matchers::WithinRel(ez, 1e-5) ||
                 Catch::Matchers::WithinAbs(ez, 1e-12));
  }

  SECTION("Random 3D coordinates")
  {
    const std::vector<double> coords =
      GENERATE(take(10, chunk(3, random(-30.0, 30.0))));
    CAPTURE(coords[0], coords[1], coords[2]);

    TestType vec;
    vec.resize(3);
    vec[0] = coords[0];
    vec[1] = coords[1];
    vec[2] = coords[2];

    REQUIRE_NOTHROW(testBox.handlePBC(vec));
    for (int d = 0; d < 3; ++d) {
      CHECK(vec[d] >= -5.0 - 1e-12);
      CHECK(vec[d] <= 5.0 + 1e-12);
    }
    const Eigen::Vector3d shift(
      vec[0] - coords[0], vec[1] - coords[1], vec[2] - coords[2]);
    CHECK(testBox.isValidOffset(shift));

    TestType vecTwice = vec;
    REQUIRE_NOTHROW(testBox.handlePBC(vecTwice));
    for (int d = 0; d < 3; ++d) {
      CHECK_THAT(vecTwice[d], Catch::Matchers::WithinAbs(vec[d], 1e-12));
    }
  }
}

TEST_CASE("Atoms compute distances PBC correctly",
          "[entity][Atoms][Box][header_tests]")
{
  // related to test "Universe can be used" > "Local Density Computation"
  pe::Box testBox = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);

  pe::Atom atom1 = pe::Atom(1, 1, 9., 9., 9., 1, 1, 1);
  pe::Atom atom2 = pe::Atom(1, 1, -10., -10., -10., 2, 2, 2);

  double distance = atom1.distanceTo(atom2, testBox);
  CHECK(distance < 2.0);
  CHECK(distance > 1.0);
}

TEST_CASE("Box can adjust coordinates", "[entity][Box]")
{
  pe::Box testBox = pe::Box(10.0, 10.0, 10.0);
  REQUIRE_THAT(testBox.getVolume(),
               Catch::Matchers::WithinRel(10. * 10. * 10., 1e-5));

  pe::Box testBox2 = pe::Box(20., 5., 5.);

  SECTION("Unit vector rescaling")
  {
    Eigen::Vector3d distances;
    distances << 1., 1., 1.;

    testBox.adjustCoordinatesTo(distances, testBox2);
    REQUIRE_THAT(distances[0], Catch::Matchers::WithinRel(2., 1e-5));
    REQUIRE_THAT(distances[1], Catch::Matchers::WithinRel(0.5, 1e-5));
    REQUIRE_THAT(distances[2], Catch::Matchers::WithinRel(0.5, 1e-5));
  }

  SECTION("Round-trip invertibility with random coordinates")
  {
    const std::vector<double> coords =
      GENERATE(take(10, chunk(3, random(-20.0, 20.0))));
    const Eigen::Vector3d orig(coords[0], coords[1], coords[2]);
    Eigen::Vector3d adjusted = orig;

    testBox.adjustCoordinatesTo(adjusted, testBox2);
    testBox2.adjustCoordinatesTo(adjusted, testBox);
    CHECK(adjusted.isApprox(orig, 1e-12));
  }
}

TEST_CASE("Box works also after simple shear", "[entity][Box]")
{
  pe::Box testBox = pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  REQUIRE(testBox == testBox);
  REQUIRE_THAT(testBox.getVolume(),
               Catch::Matchers::WithinRel(10. * 10. * 10., 1e-5));
  testBox.applySimpleShear(0.1, 0);
  REQUIRE_THAT(testBox.getVolume(),
               Catch::Matchers::WithinRel(10. * 10. * 10., 1e-5));

  pe::Box undeformedBox = pe::Box(10.0, 10.0, 10.0);

  Eigen::VectorXd testCoords(12);
  testCoords << 10.2, 10.2, 10.2, -10.2, -10.2, -10.2, 1.0, 1.0, 1.0, -4., -4.,
    -4.;
  Eigen::VectorXd testCoordCopy = testCoords;
  Eigen::VectorXd testCoordCopy2 = testCoords;

  undeformedBox.adjustCoordinatesTo(testCoords, testBox);

  REQUIRE_THAT(testCoords[1], Catch::Matchers::WithinRel(10.2, 1e-5));
  REQUIRE_THAT(testCoords[0],
               Catch::Matchers::WithinRel(10.2 + 0.1 * 10.2, 1e-5));

  // deform back
  testBox.adjustCoordinatesTo(testCoords, undeformedBox);

  pe::Box deformedBox2 = pe::Box(10.0, 10.0, 10.0);
  pe::Box largeBox = pe::Box(40., 40., 40.);
  const int dir = GENERATE(0, 1, 2);
  CAPTURE(dir);
  deformedBox2.applySimpleShear(0.2, dir);
  // deform
  undeformedBox.adjustCoordinatesTo(testCoords, deformedBox2);
  CHECK_THAT(testCoords[(dir + 1) % 3], Catch::Matchers::WithinRel(10.2, 1e-5));
  CHECK_THAT(testCoords[dir],
             Catch::Matchers::WithinRel(10.2 + 0.2 * 10.2, 1e-5));
  // deform back
  deformedBox2.adjustCoordinatesTo(testCoords, undeformedBox);
  for (Eigen::Index i = 0; i < testCoords.size(); ++i) {
    CHECK_THAT(testCoords[i],
               Catch::Matchers::WithinRel(testCoordCopy[i], 1e-5));
  }
  largeBox.applySimpleShear(0.0, dir);
  largeBox.handlePBC(testCoordCopy2);
  for (Eigen::Index i = 0; i < testCoordCopy.size(); ++i) {
    CHECK_THAT(testCoordCopy[i],
               Catch::Matchers::WithinRel(testCoordCopy2[i], 1e-5));
  }
}

TEST_CASE("Box::handlePBC is consistent for any number of vectors",
          "[entity][Box][header_tests]")
{
  // anisotropic, such that mixed-up dimensions are noticed; the numbers of
  // vectors cover empty, partial, exact and multiple internal blocks
  const double xy = GENERATE(0.0, 2.0);
  const pe::Box box(0.0, 7.0, 0.0, 11.0, 0.0, 17.0, xy, 0.0, 0.0);
  const Eigen::Index nVectors = GENERATE(0, 1, 2, 3, 4, 5, 7, 8, 9, 101);
  CAPTURE(xy, nVectors);

  const Eigen::VectorXd original =
    Eigen::VectorXd::LinSpaced(3 * nVectors, -93.7, 88.1);
  Eigen::VectorXd wrapped = original;
  box.handlePBC(wrapped);
  std::vector<double> wrappedStd(original.begin(), original.end());
  box.handlePBC(wrappedStd);
  const Eigen::VectorXd offsets = box.getOffset(original);

  for (Eigen::Index i = 0; i < nVectors; ++i) {
    CAPTURE(i);
    const Eigen::Vector3d single = original.segment<3>(3 * i);
    Eigen::Vector3d expected = single;
    box.handlePBC(expected);
    const Eigen::Vector3d singleOffset = box.getOffset(single);
    CHECK(box.isValidOffset(expected - single));
    CHECK((single + singleOffset - expected).norm() < 1e-12);
    CHECK((offsets.segment<3>(3 * i) - singleOffset).norm() < 1e-12);
    CHECK((wrapped.segment<3>(3 * i) - expected).norm() < 1e-12);
    for (Eigen::Index dim = 0; dim < 3; ++dim) {
      CHECK_THAT(wrappedStd[static_cast<size_t>(3 * i + dim)],
                 Catch::Matchers::WithinAbs(expected[dim], 1e-12));
    }
    if (xy == 0.0) {
      CHECK((expected.array().abs() <= 0.5 * box.getL() + 1e-12).all());
    }
  }

  static_assert(std::is_same_v<decltype(box.getOffset(original.segment<3>(0))),
                               Eigen::Vector3d>);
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
  REQUIRE_THROWS(pe::Box(0.0, -1.0, 0.0, -1.0, 0.0, -1.0));
}

TEST_CASE("Box can interpolate", "[entity][Box][header_tests]")
{
  pe::Box box = pe::Box(10., 10., 10.);
  pe::Box target = pe::Box(20., 5., 10.);
  CHECK_THAT(box.getVolume(),
             Catch::Matchers::WithinRel(target.getVolume(), 1e-5));

  pe::Box result = box.interpolate(target, 0.5);
  CHECK_THAT(result.getLx(), Catch::Matchers::WithinRel(15., 1e-5));
  CHECK_THAT(result.getLy(), Catch::Matchers::WithinRel(20. / 3., 1e-5));
  CHECK_THAT(result.getLz(), Catch::Matchers::WithinRel(10., 1e-5));
  CHECK_THAT(result.getVolume(),
             Catch::Matchers::WithinRel(box.getVolume(), 1e-5));
  CHECK(result.getShearDirection() == -1);

  result = box.interpolate(target, 1.0);
  CHECK((result.getL().isApprox(target.getL())));
  CHECK(result.getShearDirection() == -1);
  result = box.interpolate(target, 0.0);
  CHECK((result.getL().isApprox(box.getL())));
  CHECK(result.getShearDirection() == -1);

  Eigen::Array3d ls = target.getL();
  CHECK_THAT(ls[0], Catch::Matchers::WithinRel(20., 1e-5));
  CHECK_THAT(ls[1], Catch::Matchers::WithinRel(5., 1e-5));
  CHECK_THAT(ls[2], Catch::Matchers::WithinRel(10., 1e-5));
  Eigen::ArrayXd lsLong = ls.replicate(3, 1);
  for (Eigen::Index i = 0; i < 3; ++i) {
    for (Eigen::Index dir = 0; dir < 3; ++dir) {
      CHECK_THAT(lsLong[i * 3 + dir],
                 Catch::Matchers::WithinRel(ls[dir], 1e-5));
    }
  }

  SECTION("Parametrized interpolation")
  {
    const double t = GENERATE(0.0, 0.4, 0.5, 1.0, take(5, random(0.0, 1.0)));
    CAPTURE(t);
    const pe::Box interp = box.interpolate(target, t);
    CHECK_THAT(interp.getVolume(),
               Catch::Matchers::WithinRel(
                 (1.0 - t) * box.getVolume() + t * target.getVolume(), 1e-5));
    CHECK(interp.getShearDirection() == -1);
  }
}

TEST_CASE("Box can compute bounding box", "[entity][Box][header_tests]")
{
  pe::Box box = pe::Box(10., 10., 10.);
  pe::Box boundingBox = box.getBoundingBox();
  CHECK(box == boundingBox);
  box.applySimpleShear(0.1, 0);
  boundingBox = box.getBoundingBox();
  CHECK(box.getLy() == boundingBox.getLy());
  CHECK(box.getLz() == boundingBox.getLz());
  CHECK_THAT(box.getLx() * 1.1,
             Catch::Matchers::WithinRel(boundingBox.getLx(), 1e-5));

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

    SECTION("Sheared boxes across 6 ShearPlanes and large shears")
    {
      const pe::ShearPlane plane = GENERATE(pe::ShearPlane::XY,
                                            pe::ShearPlane::YZ,
                                            pe::ShearPlane::ZX,
                                            pe::ShearPlane::XZ,
                                            pe::ShearPlane::YX,
                                            pe::ShearPlane::ZY);
      const double gamma = GENERATE(-3.7, -1.0, 0.5, 2.5, 10.0);
      CAPTURE(gamma);
      const pe::Box sheared =
        pe::Box(8.0, 10.0, 12.0).withSimpleShear(gamma, plane);
      CHECK_THAT(sheared.getVolume(), Catch::Matchers::WithinRel(960.0, 1e-5));
      for (const Eigen::Vector3d& p : probes) {
        verifyBruteForceVoronoi(sheared, p);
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

    SECTION("Randomized Voronoi PBC probes")
    {
      const std::vector<double> probeCoords =
        GENERATE(take(10, chunk(3, random(-50.0, 50.0))));
      const Eigen::Vector3d p(probeCoords[0], probeCoords[1], probeCoords[2]);
      CAPTURE(p[0], p[1], p[2]);
      const pe::Box sheared =
        pe::Box(8.0, 10.0, 12.0).withSimpleShear(2.5, pe::ShearPlane::XY);
      verifyBruteForceVoronoi(sheared, p);
      verifyBruteForceVoronoi(triclinic, p);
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
    CHECK_THAT(reduced.getVolume(),
               Catch::Matchers::WithinRel(bigTilt.getVolume(), 1e-5));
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
    CHECK_THAT(midTri.getVolume(),
               Catch::Matchers::WithinRel(
                 0.6 * originA.getVolume() + 0.4 * originB.getVolume(), 1e-5));

    const Eigen::Matrix3d rot90 =
      Eigen::AngleAxisd(0.6, Eigen::Vector3d(0.0, 0.0, 1.0)).toRotationMatrix();
    const pe::Box rotTarget = originA.deformedBy(rot90);
    const pe::Box midRot = originA.interpolate(rotTarget, 0.5);
    CHECK_THAT(midRot.getVolume(),
               Catch::Matchers::WithinRel(0.5 * originA.getVolume() +
                                            0.5 * rotTarget.getVolume(),
                                          1e-5));

    SECTION("Parametrized triclinic and rotated interpolation")
    {
      const double t = GENERATE(0.0, 0.4, 0.5, 1.0, take(5, random(0.0, 1.0)));
      CAPTURE(t);
      const pe::Box interpTri = originA.interpolate(originB, t);
      CHECK_THAT(interpTri.getVolume(),
                 Catch::Matchers::WithinRel((1.0 - t) * originA.getVolume() +
                                              t * originB.getVolume(),
                                            1e-5));
      const pe::Box interpRot = originA.interpolate(rotTarget, t);
      CHECK_THAT(interpRot.getVolume(),
                 Catch::Matchers::WithinRel((1.0 - t) * originA.getVolume() +
                                              t * rotTarget.getVolume(),
                                            1e-5));
    }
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
    const std::array<pe::AtomId, 1> fromIds = { 1 };
    const std::array<pe::AtomId, 1> toIds = { 2 };
    const std::vector<double> dxs =
      pylimer_tools::calc::computeDxs(u, fromIds, toIds);
    const std::vector<double> dys =
      pylimer_tools::calc::computeDys(u, fromIds, toIds);
    const std::vector<double> dzs =
      pylimer_tools::calc::computeDzs(u, fromIds, toIds);
    const Eigen::Vector3d bondVec =
      u.getAtom(1).vectorTo(u.getAtom(2), u.getBox());
    CHECK_THAT(dxs[0],
               Catch::Matchers::WithinRel(bondVec[0], 1e-5) ||
                 Catch::Matchers::WithinAbs(bondVec[0], 1e-12));
    CHECK_THAT(dys[0],
               Catch::Matchers::WithinRel(bondVec[1], 1e-5) ||
                 Catch::Matchers::WithinAbs(bondVec[1], 1e-12));
    CHECK_THAT(dzs[0],
               Catch::Matchers::WithinRel(bondVec[2], 1e-5) ||
                 Catch::Matchers::WithinAbs(bondVec[2], 1e-12));
    CHECK_FALSE(pylimer_tools::topo::hasInfiniteStrand(u, 2, 10));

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
    CHECK(pylimer_tools::topo::hasInfiniteStrand(uLoop, 2, 5));

    // Cereal round-trip
    const std::string serialized =
      pylimer_tools::utils::serializeToString(rotBox);
    pe::Box deserialized;
    pylimer_tools::utils::deserializeFromString(deserialized, serialized);
    CHECK(deserialized == rotBox);
    CHECK_THAT(deserialized.getVolume(),
               Catch::Matchers::WithinRel(rotBox.getVolume(), 1e-5));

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
    CHECK_THAT(wx49, Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(wy49, Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(wz49, Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK(nx49 == 1);
    CHECK(ny49 == 2);
    CHECK(nz49 == -1);

    // Universe::setBoxLengths forwards rescaleAtomCoordinates
    pe::Universe uRescale(10.0, 10.0, 10.0);
    uRescale.addAtoms(
      { 1 }, { 1 }, { 2.5 }, { 5.0 }, { 7.5 }, { 0 }, { 0 }, { 0 });
    uRescale.setBoxLengths(20.0, 30.0, 40.0, true);
    CHECK_THAT(uRescale.getAtom(1).getX(),
               Catch::Matchers::WithinRel(5.0, 1e-5));
    CHECK_THAT(uRescale.getAtom(1).getY(),
               Catch::Matchers::WithinRel(15.0, 1e-5));
    CHECK_THAT(uRescale.getAtom(1).getZ(),
               Catch::Matchers::WithinRel(30.0, 1e-5));

    SECTION("Randomized wrapCoordinatesWithImageFlags <-> "
            "getUnwrappedCoordinates round-trip")
    {
      const std::vector<double> coords =
        GENERATE(take(10, chunk(3, random(-50.0, 50.0))));
      const Eigen::Vector3d randPt(coords[0], coords[1], coords[2]);
      CAPTURE(randPt[0], randPt[1], randPt[2]);
      double rwx = 0.0, rwy = 0.0, rwz = 0.0;
      int rnx = 0, rny = 0, rnz = 0;
      boxB.wrapCoordinatesWithImageFlags(
        randPt[0], randPt[1], randPt[2], rwx, rwy, rwz, rnx, rny, rnz);
      const Eigen::Vector3d rFrac =
        boxB.toFractional(Eigen::Vector3d(rwx, rwy, rwz));
      CHECK(rFrac[0] >= -1e-12);
      CHECK(rFrac[0] < 1.0 + 1e-12);
      CHECK(rFrac[1] >= -1e-12);
      CHECK(rFrac[1] < 1.0 + 1e-12);
      CHECK(rFrac[2] >= -1e-12);
      CHECK(rFrac[2] < 1.0 + 1e-12);

      const pe::Atom rAtom(1, 1, rwx, rwy, rwz, rnx, rny, rnz);
      CHECK(rAtom.getUnwrappedCoordinates(boxB).isApprox(randPt, 1e-12));
    }
  }
}

TEST_CASE("Box geometry matches the lattice vectors of general cells",
          "[entity][Box][header_tests]")
{
  Eigen::Matrix3d H;
  H << 8.0, 1.5, -2.0, 0.5, 6.0, 1.0, -1.0, 0.7, 5.0;
  const pe::Box box(H, Eigen::Vector3d(1.0, -2.0, 3.0));

  const Eigen::Array3d edges = box.getEdgeLengths();
  const Eigen::Array3d thicknesses = box.getPerpendicularThicknesses();
  for (Eigen::Index i = 0; i < 3; ++i) {
    CHECK_THAT(edges[i], Catch::Matchers::WithinRel(H.col(i).norm(), 1e-14));
    const Eigen::Vector3d a = H.col((i + 1) % 3);
    const Eigen::Vector3d b = H.col((i + 2) % 3);
    CHECK_THAT(
      thicknesses[i],
      Catch::Matchers::WithinRel(H.determinant() / a.cross(b).norm(), 1e-12));
  }

  // tight bounds: the origin plus the negative/positive entries of each row
  const pe::Box bounds = box.getBoundingBox();
  CHECK_THAT(bounds.getLowX(), Catch::Matchers::WithinRel(-1.0, 1e-14));
  CHECK_THAT(bounds.getHighX(), Catch::Matchers::WithinRel(10.5, 1e-14));
  CHECK_THAT(bounds.getLowY(), Catch::Matchers::WithinRel(-2.0, 1e-14));
  CHECK_THAT(bounds.getHighY(), Catch::Matchers::WithinRel(5.5, 1e-14));
  CHECK_THAT(bounds.getLowZ(), Catch::Matchers::WithinRel(2.0, 1e-14));
  CHECK_THAT(bounds.getHighZ(), Catch::Matchers::WithinRel(8.7, 1e-14));

  Eigen::VectorXd offsets(9);
  offsets << box.getImageOffset(1, -2, 3), Eigen::Vector3d::Zero(),
    box.getImageOffset(0, 1, -1);
  CHECK(box.isValidOffset(offsets));
  offsets[7] += 0.1;
  CHECK_FALSE(box.isValidOffset(offsets));
}

TEST_CASE("Box::wrapPosition wraps points into the primary cell",
          "[entity][Box][header_tests]")
{
  SECTION("Orthogonal [0, L]^3 including exact boundaries")
  {
    const pe::Box box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
    Eigen::Vector3d p1(10.0, 20.0, -10.0);
    box.wrapPosition(p1);
    CHECK_THAT(p1[0], Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(p1[1], Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(p1[2], Catch::Matchers::WithinAbs(0.0, 1e-15));

    Eigen::Vector3d p2(-1e-17, -0.25, 10.75);
    box.wrapPosition(p2);
    CHECK(p2[0] >= 0.0);
    CHECK(p2[0] < 10.0);
    CHECK_THAT(p2[0], Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(p2[1], Catch::Matchers::WithinAbs(9.75, 1e-12));
    CHECK_THAT(p2[2], Catch::Matchers::WithinAbs(0.75, 1e-12));

    const pe::Box box49(0.0, 49.0, 0.0, 49.0, 0.0, 49.0);
    Eigen::Vector3d p49(49.0, 98.0, -49.0);
    box49.wrapPosition(p49);
    CHECK_THAT(p49[0], Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(p49[1], Catch::Matchers::WithinAbs(0.0, 1e-15));
    CHECK_THAT(p49[2], Catch::Matchers::WithinAbs(0.0, 1e-15));
  }

  SECTION("Shifted orthogonal [10, 20]^3")
  {
    const pe::Box box(10.0, 20.0, 10.0, 20.0, 10.0, 20.0);
    Eigen::Vector3d p(9.5, 20.0, 32.5);
    box.wrapPosition(p);
    CHECK_THAT(p[0], Catch::Matchers::WithinAbs(19.5, 1e-12));
    CHECK_THAT(p[1], Catch::Matchers::WithinAbs(10.0, 1e-12));
    CHECK_THAT(p[2], Catch::Matchers::WithinAbs(12.5, 1e-12));

    Eigen::Vector3d pAgain = p;
    box.wrapPosition(pAgain);
    CHECK(pAgain.isApprox(p, 1e-15));

    // Orthogonal fast path in adjustPositionsTo matches affine mapping
    const pe::Box box2(2.0, 22.0, -5.0, 15.0, 0.0, 30.0);
    Eigen::VectorXd coords(6);
    coords << 10.0, 15.0, 20.0, 12.5, 10.0, 17.5;
    Eigen::VectorXd expected = coords;
    const Eigen::Matrix3d F = box.getDeformationGradientTo(box2);
    const Eigen::Vector3d originShift =
      box2.getOrigin() - (F * box.getOrigin());
    for (Eigen::Index i = 0; i < 2; ++i) {
      expected.segment<3>(3 * i) = F * expected.segment<3>(3 * i) + originShift;
    }
    box.adjustPositionsTo(coords, box2);
    CHECK(coords.isApprox(expected, 1e-12));
  }

  SECTION("Triclinic box with non-zero origin")
  {
    const pe::Box triBox(-2.0, 8.0, 1.0, 11.0, 3.0, 13.0, 3.0, -2.0, 1.5);
    const Eigen::Vector3d origPt(17.3, -11.8, 22.4);
    Eigen::Vector3d wrapped = origPt;
    triBox.wrapPosition(wrapped);
    const Eigen::Vector3d frac = triBox.toFractional(wrapped);
    for (int d = 0; d < 3; ++d) {
      CHECK(frac[d] >= -1e-12);
      CHECK(frac[d] < 1.0 + 1e-12);
    }
    CHECK(triBox.isValidOffset(wrapped - origPt));
    Eigen::Vector3d wrappedTwice = wrapped;
    triBox.wrapPosition(wrappedTwice);
    CHECK(wrappedTwice.isApprox(wrapped, 1e-12));
  }

  SECTION("Points next to the faces stay strictly within [0, 1)")
  {
    const pe::Box unitLike(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 3.0, -2.0, 1.5);
    const pe::Box box(0.1, 0.8, -0.3, 0.4, 7.7, 8.4);
    const pe::Box triBox(0.1, 0.8, -0.3, 0.4, 7.7, 8.4, 0.2, -0.1, 0.15);
    const pe::Box farBox(
      1000.1, 1000.8, -300.3, -299.6, 77.7, 78.4, 0.2, -0.1, 0.15);
    for (int cell = -3; cell <= 3; ++cell) {
      for (const double eps : { -1e-13, -1e-15, -1e-17, 0.0, 1e-17, 1e-15 }) {
        for (int axis = 0; axis < 4; ++axis) {
          // next to one face, or to the corner
          Eigen::Vector3d frac(0.3, 0.6, 0.9);
          if (axis < 3) {
            frac[axis] = cell + eps;
          } else {
            frac.setConstant(cell + eps);
          }
          CAPTURE(cell, eps, axis);
          Eigen::Vector3d p = box.fromFractional(frac);
          box.wrapPosition(p);
          CHECK((p.array() >= box.getLowL()).all());
          CHECK((p.array() < box.getHighL()).all());

          for (const pe::Box& triclinic : { unitLike, triBox, farBox }) {
            const Eigen::Vector3d original = triclinic.fromFractional(frac);
            Eigen::Vector3d wrapped = original;
            triclinic.wrapPosition(wrapped);
            const Eigen::Vector3d wrappedFrac = triclinic.toFractional(wrapped);
            CHECK(wrappedFrac.minCoeff() >= 0.0);
            CHECK(wrappedFrac.maxCoeff() < 1.0);
            CHECK(triclinic.isValidOffset(wrapped - original, 1e-9));
          }
        }
      }
    }
  }

  SECTION("Points inside of the cell are not changed")
  {
    const pe::Box triBox(0.1, 0.8, -0.3, 0.4, 7.7, 8.4, 0.2, -0.1, 0.15);
    const Eigen::Vector3d inside =
      triBox.fromFractional(Eigen::Vector3d(0.1, 0.5, 0.999));
    Eigen::Vector3d wrapped = inside;
    triBox.wrapPosition(wrapped);
    CHECK(wrapped == inside);
  }
}
