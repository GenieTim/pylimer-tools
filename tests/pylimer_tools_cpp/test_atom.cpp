#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/utils/LammpsAtomStyle.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <string>

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;

TEST_CASE("Atoms persist state", "[entity][Atom][header_tests]")
{
  pe::Atom atom1 = pe::Atom(0, 0, 0.0, 0.0, 0.0, 0, 0, 0);
  pe::Atom atom2 = pe::Atom(0, 0, 0.0, 0.0, 0.0, 0, 0, 0);
  REQUIRE(atom1 == atom2);

  pe::Atom atom3 = pe::Atom(1, 2, 1.0, 2.0, 3.0, 1, 2, 3);
  REQUIRE_FALSE(atom2 == atom3);
  REQUIRE(atom3.getId() == 1);
  REQUIRE(atom3.getType() == 2);
  REQUIRE(atom3.getX() == 1.0);
  REQUIRE(atom3.getY() == 2.0);
  REQUIRE(atom3.getZ() == 3.0);
  REQUIRE(atom3.getNX() == 1);
  REQUIRE(atom3.getNY() == 2);
  REQUIRE(atom3.getNZ() == 3);
  REQUIRE(atom3.getType() == 2);
}

TEST_CASE("Atoms can calculate distances", "[entity][Atom][header_tests]")
{
  pe::Atom atom1 = pe::Atom(0, 0, 0.0, 0.0, 0.0, 0, 0, 0);
  pe::Box unitBox = pe::Box(1.0, 1.0, 1.0);

  SECTION("Box does not change internal state")
  {
    REQUIRE(unitBox.getLowX() == 0.0);
    REQUIRE(unitBox.getLowY() == 0.0);
    REQUIRE(unitBox.getLowZ() == 0.0);
    REQUIRE(unitBox.getHighX() == 1.0);
    REQUIRE(unitBox.getHighY() == 1.0);
    REQUIRE(unitBox.getHighZ() == 1.0);
    REQUIRE(unitBox.getLx() == 1.0);
    REQUIRE(unitBox.getLy() == 1.0);
    REQUIRE(unitBox.getLz() == 1.0);
  }

  SECTION("Same box image distance")
  {
    pe::Atom atom1_2 = pe::Atom(0, 0, 0.0, 0.0, 0.0, 0, 0, 0);
    CHECK(atom1.distanceTo(atom1_2, unitBox) == 0.0);
    CHECK(atom1_2.distanceTo(atom1, unitBox) == 0.0);
  }

  SECTION("Different box image distance")
  {
    SECTION("Known zero-distance periodic images")
    {
      const auto [x, y, z, nx, ny, nz] =
        GENERATE(table<double, double, double, int, int, int>(
          { { -1.0, 0.0, 0.0, 1, 0, 0 },
            { 0.0, -1.0, 0.0, 0, 1, 0 },
            { 0.0, 0.0, -1.0, 0, 0, 1 },
            { 1.0, 1.0, 1.0, -1, -1, -1 } }));
      CAPTURE(x, y, z, nx, ny, nz);

      const pe::Atom other = pe::Atom(0, 0, x, y, z, nx, ny, nz);
      CHECK(atom1.distanceTo(other, unitBox) == 0.0);
      CHECK(other.distanceTo(atom1, unitBox) == 0.0);
    }

    SECTION("Randomized periodic-image invariance")
    {
      const std::vector<double> coords =
        GENERATE(take(10, chunk(3, random(-5.0, 5.0))));
      const std::vector<int> imgs = GENERATE(take(10, chunk(3, random(-3, 3))));
      const double x = coords[0];
      const double y = coords[1];
      const double z = coords[2];
      const int nx = imgs[0];
      const int ny = imgs[1];
      const int nz = imgs[2];
      CAPTURE(x, y, z, nx, ny, nz);

      const pe::Atom a = pe::Atom(0, 0, x, y, z, 0, 0, 0);
      const pe::Atom aShifted = pe::Atom(0, 0, x, y, z, nx, ny, nz);
      CHECK(atom1.distanceTo(a, unitBox) ==
            atom1.distanceTo(aShifted, unitBox));

      const pe::Atom aImage = pe::Atom(0,
                                       0,
                                       x - static_cast<double>(nx),
                                       y - static_cast<double>(ny),
                                       z - static_cast<double>(nz),
                                       nx,
                                       ny,
                                       nz);
      CHECK_THAT(a.distanceTo(aImage, unitBox),
                 Catch::Matchers::WithinAbs(0.0, 1e-12));
    }
  }

  SECTION("Move to the mean position in box")
  {
    SECTION("Known mean positions")
    {
      const auto [boxLow, boxHigh, x1, y1, z1, x2, y2, z2, ex, ey, ez] =
        GENERATE(table<double,
                       double,
                       double,
                       double,
                       double,
                       double,
                       double,
                       double,
                       double,
                       double,
                       double>(
          { { 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0 },
            { 0.0, 1.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25 },
            { -10.0, 10.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25 },
            { -10.0, 10.0, 1.0, 1.0, 1.0, -2.0, 0.0, 0.0, -0.5, 0.5, 0.5 } }));
      CAPTURE(boxLow, boxHigh, x1, y1, z1, x2, y2, z2);

      const pe::Box box =
        pe::Box(boxLow, boxHigh, boxLow, boxHigh, boxLow, boxHigh);
      const pe::Atom a1 = pe::Atom(0, 0, x1, y1, z1, 0, 0, 0);
      const pe::Atom a2 = pe::Atom(0, 0, x2, y2, z2, 0, 0, 0);
      const Eigen::Vector3d meanPos = a1.meanPositionWith(a2, box);
      CHECK(meanPos[0] == ex);
      CHECK(meanPos[1] == ey);
      CHECK(meanPos[2] == ez);
    }

    SECTION("Unwrapped mean position")
    {
      const pe::Atom a2 = pe::Atom(0, 0, 1.0, 1.0, 1.0, 0, 0, 0);
      const pe::Box unitNegBox = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
      const pe::Atom negAtom5 = pe::Atom(0, 0, -2.0, -5.0, 1.0, 1, 1, 1);
      const Eigen::Vector3d meanPosition_25 =
        a2.meanPositionWithUnwrapped(negAtom5, unitNegBox);
      CHECK(meanPosition_25[0] == ((20. - 2.) + 1.) / 2.);
      CHECK(meanPosition_25[1] == ((20. - 5.) + 1.) / 2.);
      CHECK(meanPosition_25[2] == (((20. + 1.) + 1.) / 2.) - 20.);
    }

    SECTION("Randomized in-box and equidistant property")
    {
      const pe::Box unitNegBox = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
      const std::vector<double> coords =
        GENERATE(take(10, chunk(6, random(-9.0, 9.0))));
      const pe::Atom a =
        pe::Atom(0, 0, coords[0], coords[1], coords[2], 0, 0, 0);
      const pe::Atom b =
        pe::Atom(0, 0, coords[3], coords[4], coords[5], 0, 0, 0);
      const Eigen::Vector3d meanPos = a.meanPositionWith(b, unitNegBox);
      for (int d = 0; d < 3; ++d) {
        CHECK(meanPos[d] >= -10.0 - 1e-12);
        CHECK(meanPos[d] <= 10.0 + 1e-12);
      }
      const pe::Atom meanAtom =
        pe::Atom(0, 0, meanPos[0], meanPos[1], meanPos[2], 0, 0, 0);
      CHECK_THAT(
        meanAtom.distanceTo(a, unitNegBox),
        Catch::Matchers::WithinAbs(meanAtom.distanceTo(b, unitNegBox), 1e-12));
    }

    SECTION(
      "Mean position wraps into [0, L]^3, [10, 20]^3, and triclinic boxes")
    {
      const pe::Box zeroToTen(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
      const pe::Atom a0(1, 1, 9.0, 9.5, 0.5, 0, 0, 0);
      const pe::Atom b0(2, 1, 1.0, 0.5, 9.5, 0, 0, 0);
      const Eigen::Vector3d mid0 = a0.meanPositionWith(b0, zeroToTen);
      CHECK_THAT(mid0[0], Catch::Matchers::WithinAbs(0.0, 1e-12));
      CHECK_THAT(mid0[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
      CHECK_THAT(mid0[2], Catch::Matchers::WithinAbs(0.0, 1e-12));

      const pe::Box shiftedBox(10.0, 20.0, 10.0, 20.0, 10.0, 20.0);
      const pe::Atom a1(1, 1, 19.0, 12.0, 18.0, 0, 0, 0);
      const pe::Atom b1(2, 1, 12.0, 19.0, 11.0, 0, 0, 0);
      const Eigen::Vector3d mid1 = a1.meanPositionWith(b1, shiftedBox);
      for (int d = 0; d < 3; ++d) {
        CHECK(mid1[d] >= 10.0 - 1e-12);
        CHECK(mid1[d] < 20.0 + 1e-12);
      }
      CHECK_THAT(mid1[0], Catch::Matchers::WithinAbs(10.5, 1e-12));
      CHECK_THAT(mid1[1], Catch::Matchers::WithinAbs(10.5, 1e-12));
      CHECK_THAT(mid1[2], Catch::Matchers::WithinAbs(19.5, 1e-12));
      const pe::Atom midAtom1(3, 1, mid1[0], mid1[1], mid1[2], 0, 0, 0);
      CHECK_THAT(
        midAtom1.distanceTo(a1, shiftedBox),
        Catch::Matchers::WithinAbs(midAtom1.distanceTo(b1, shiftedBox), 1e-12));

      const pe::Atom b1Unwrapped(2, 1, 12.0, 19.0, 11.0, 1, 0, 0);
      const Eigen::Vector3d mid1Unwrapped =
        a1.meanPositionWithUnwrapped(b1Unwrapped, shiftedBox);
      for (int d = 0; d < 3; ++d) {
        CHECK(mid1Unwrapped[d] >= 10.0 - 1e-12);
        CHECK(mid1Unwrapped[d] < 20.0 + 1e-12);
      }

      const pe::Box triBox(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 3.0, -2.0, 1.5);
      const pe::Atom ta(1, 1, 9.2, 8.8, 0.4, 0, 0, 0);
      const pe::Atom tb(2, 1, 1.4, 1.1, 9.6, 0, 0, 0);
      const Eigen::Vector3d tMid = ta.meanPositionWith(tb, triBox);
      const Eigen::Vector3d tFrac = triBox.toFractional(tMid);
      for (int d = 0; d < 3; ++d) {
        CHECK(tFrac[d] >= -1e-12);
        CHECK(tFrac[d] < 1.0 + 1e-12);
      }
      const pe::Atom tMidAtom(3, 1, tMid[0], tMid[1], tMid[2], 0, 0, 0);
      CHECK_THAT(
        tMidAtom.distanceTo(ta, triBox),
        Catch::Matchers::WithinAbs(tMidAtom.distanceTo(tb, triBox), 1e-12));
    }
  }
}

TEST_CASE("LAMMPS Atom styles resolve to correct name",
          "[entity][Atom][header_tests]")
{
#define X(e, n)                                                                \
  CHECK(pu::getAtomStyleString(pu::AtomStyle::e) == std::string(n));
  LAMMPS_ATOM_STYLES
#undef X

  CHECK_THROWS(
    pu::getAtomStyleString(static_cast<pylimer_tools::utils::AtomStyle>(100)));
}

TEST_CASE("LAMMPS Atom styles resolve correctly from name", "[entity][Atom]")
{
#define X(e, n)                                                                \
  CHECK(pu::getAtomStyleFromString(std::string(n)) == pu::AtomStyle::e);
  LAMMPS_ATOM_STYLES
#undef X

  CHECK_THROWS(pu::getAtomStyleFromString("UnknownAtomStyle"));
}
