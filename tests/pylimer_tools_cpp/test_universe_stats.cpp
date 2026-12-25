#include "../../src/pylimer_tools_cpp/calc/InternalCoordinates.h"
#include "../../src/pylimer_tools_cpp/calc/UniverseStats.h"
#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/EntityTypes.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/utils/CrosslinkerUniverseStats.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <random>
#include <set>
#include <stdexcept>
#include <tuple>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pc = pylimer_tools::calc;
namespace pu = pylimer_tools::utils;

namespace {

void
verifyBondDisplacementsMatchAtomVectorTo(
  const pe::Box& box,
  const std::vector<pe::AtomId>& ids,
  const std::vector<double>& x,
  const std::vector<double>& y,
  const std::vector<double>& z,
  const std::vector<pe::AtomId>& bondFrom,
  const std::vector<pe::AtomId>& bondTo)
{
  pe::Universe u(box);
  const std::vector<int> types(ids.size(), 1);
  const std::vector<int> zeros(ids.size(), 0);
  u.addAtoms(ids, types, x, y, z, zeros, zeros, zeros);
  u.addBonds(bondFrom, bondTo);

  const Eigen::MatrixX3d disp =
    pc::computeBondDisplacements(u, bondFrom, bondTo);
  REQUIRE(disp.rows() == static_cast<Eigen::Index>(bondFrom.size()));
  REQUIRE(disp.cols() == 3);

  const std::vector<double> dxs = pc::computeDxs(u, bondFrom, bondTo);
  const std::vector<double> dys = pc::computeDys(u, bondFrom, bondTo);
  const std::vector<double> dzs = pc::computeDzs(u, bondFrom, bondTo);
  REQUIRE(dxs.size() == bondFrom.size());
  REQUIRE(dys.size() == bondFrom.size());
  REQUIRE(dzs.size() == bondFrom.size());

  for (size_t i = 0; i < bondFrom.size(); ++i) {
    const pe::Atom aFrom = u.getAtom(bondFrom[i]);
    const pe::Atom aTo = u.getAtom(bondTo[i]);
    const Eigen::Vector3d expected = aFrom.vectorTo(aTo, box);
    const Eigen::Index row = static_cast<Eigen::Index>(i);
    CHECK_THAT(disp(row, 0), Catch::Matchers::WithinAbs(expected[0], 1e-12));
    CHECK_THAT(disp(row, 1), Catch::Matchers::WithinAbs(expected[1], 1e-12));
    CHECK_THAT(disp(row, 2), Catch::Matchers::WithinAbs(expected[2], 1e-12));
    CHECK_THAT(dxs[i], Catch::Matchers::WithinAbs(expected[0], 1e-12));
    CHECK_THAT(dys[i], Catch::Matchers::WithinAbs(expected[1], 1e-12));
    CHECK_THAT(dzs[i], Catch::Matchers::WithinAbs(expected[2], 1e-12));
  }
}

using UnorderedAngleKey = std::tuple<pe::AtomId, pe::AtomId, pe::AtomId>;

UnorderedAngleKey
makeUnorderedAngleKey(const pe::AtomId from,
                      const pe::AtomId via,
                      const pe::AtomId to)
{
  return { std::min(from, to), via, std::max(from, to) };
}

using CanonicalDihedralKey =
  std::tuple<pe::AtomId, pe::AtomId, pe::AtomId, pe::AtomId>;

CanonicalDihedralKey
makeCanonicalDihedralKey(const pe::AtomId a,
                         const pe::AtomId b,
                         const pe::AtomId c,
                         const pe::AtomId d)
{
  if (a <= d) {
    return { a, b, c, d };
  }
  return { d, c, b, a };
}

} // namespace

TEST_CASE("computeBondDisplacements matches Atom::vectorTo across box types",
          "[calc][UniverseStats][InternalCoordinates]")
{
  const std::vector<pe::AtomId> ids = { 1, 2, 3, 4, 5, 6 };
  const std::vector<double> x = { 0.5, 9.6, 1.2, 8.9, -2.0, 14.3 };
  const std::vector<double> y = { 0.8, 11.4, 2.3, 10.7, 13.5, -1.2 };
  const std::vector<double> z = { 1.1, 14.2, 0.4, 13.8, -0.5, 16.9 };
  const std::vector<pe::AtomId> bondFrom = { 1, 2, 3, 4, 5, 1 };
  const std::vector<pe::AtomId> bondTo = { 2, 3, 4, 5, 6, 6 };

  SECTION("Orthorhombic box")
  {
    const pe::Box orthoBox(0.0, 10.0, 0.0, 12.0, 0.0, 15.0);
    verifyBondDisplacementsMatchAtomVectorTo(
      orthoBox, ids, x, y, z, bondFrom, bondTo);
  }

  SECTION("Sheared LAMMPS triclinic box")
  {
    const pe::Box triclinicBox(
      0.0, 10.0, 0.0, 12.0, 0.0, 15.0, 2.5, -1.75, 3.0);
    REQUIRE(triclinicBox.isLammpsTriclinic());
    verifyBondDisplacementsMatchAtomVectorTo(
      triclinicBox, ids, x, y, z, bondFrom, bondTo);
  }

  SECTION("General non-upper-triangular cell matrix box")
  {
    Eigen::Matrix3d cellMatrix;
    cellMatrix << 10.0, 1.5, 0.8, 1.2, 11.0, -0.7, -0.5, 1.1, 12.0;
    REQUIRE(cellMatrix.determinant() > 0.0);
    const pe::Box generalBox =
      pe::Box::fromCellMatrix(cellMatrix, Eigen::Vector3d(-1.0, 0.5, 0.25));
    REQUIRE_FALSE(generalBox.isLammpsTriclinic());
    verifyBondDisplacementsMatchAtomVectorTo(
      generalBox, ids, x, y, z, bondFrom, bondTo);
  }

  SECTION("Empty and mismatched bond lists")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 0.0, 1.0 },
               { 0.0, 0.0 },
               { 0.0, 0.0 },
               { 0, 0 },
               { 0, 0 },
               { 0, 0 });
    const std::vector<pe::AtomId> emptyFrom;
    const std::vector<pe::AtomId> emptyTo;
    const Eigen::MatrixX3d emptyDisp =
      pc::computeBondDisplacements(u, emptyFrom, emptyTo);
    CHECK(emptyDisp.rows() == 0);
    CHECK(emptyDisp.cols() == 3);
    CHECK(pc::computeDxs(u, emptyFrom, emptyTo).empty());
    CHECK(pc::computeDys(u, emptyFrom, emptyTo).empty());
    CHECK(pc::computeDzs(u, emptyFrom, emptyTo).empty());

    const std::vector<pe::AtomId> oneFrom = { 1 };
    CHECK_THROWS_AS(pc::computeBondDisplacements(u, oneFrom, emptyTo),
                    std::invalid_argument);
  }
}

TEST_CASE("detectAngles handles linear, branched, self-loops, and multi-edges",
          "[calc][UniverseStats][InternalCoordinates]")
{
  SECTION("Linear chain of 4 beads yields 2 angles")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 2, 3, 1 },
               { 0.0, 1.0, 2.0, 3.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

    const pe::AngleList angles = pc::detectAngles(u);
    REQUIRE(angles.size() == 2);
    std::set<UnorderedAngleKey> keys;
    for (size_t i = 0; i < angles.size(); ++i) {
      CHECK(angles.from[i] != angles.to[i]);
      CHECK(angles.from[i] != angles.via[i]);
      CHECK(angles.to[i] != angles.via[i]);
      keys.insert(
        makeUnorderedAngleKey(angles.from[i], angles.via[i], angles.to[i]));
      CHECK(angles.type[i] ==
            pe::Universe::hashAngleType(u.getAtom(angles.from[i]).getType(),
                                        u.getAtom(angles.via[i]).getType(),
                                        u.getAtom(angles.to[i]).getType()));
    }
    CHECK(keys == std::set<UnorderedAngleKey>{ { 1, 2, 3 }, { 2, 3, 4 } });
  }

  SECTION("Branched 4-functional hub yields 6 unique angles")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4, 5 },
               { 2, 1, 1, 1, 1 },
               { 0.0, 1.0, -1.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 1.0, -1.0 },
               { 0.0, 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 1, 1, 1 }, { 2, 3, 4, 5 });

    const pe::AngleList angles = pc::detectAngles(u);
    REQUIRE(angles.size() == 6);
    std::set<UnorderedAngleKey> keys;
    for (size_t i = 0; i < angles.size(); ++i) {
      CHECK(angles.via[i] == 1);
      keys.insert(
        makeUnorderedAngleKey(angles.from[i], angles.via[i], angles.to[i]));
    }
    CHECK(keys.size() == 6);
  }

  SECTION("Self-loops and parallel multi-edges produce no degenerate or "
          "duplicate angles")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3 },
               { 1, 1, 1 },
               { 0.0, 1.0, 0.0 },
               { 0.0, 0.0, 1.0 },
               { 0.0, 0.0, 0.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    // Self-loop on 1, triple bond 1-2, double bond 1-3, self-loop on 2
    u.addBonds({ 1, 1, 1, 1, 1, 1, 2 }, { 1, 2, 2, 2, 3, 3, 2 });

    const pe::AngleList angles = pc::detectAngles(u);
    REQUIRE(angles.size() == 1);
    CHECK(angles.via[0] == 1);
    CHECK(makeUnorderedAngleKey(angles.from[0], angles.via[0], angles.to[0]) ==
          UnorderedAngleKey{ 2, 1, 3 });

    // Vertex with only a self-loop and one neighbor has 0 angles
    pe::Universe u2(10.0, 10.0, 10.0);
    u2.addAtoms({ 1, 2 },
                { 1, 1 },
                { 0.0, 1.0 },
                { 0.0, 0.0 },
                { 0.0, 0.0 },
                { 0, 0 },
                { 0, 0 },
                { 0, 0 });
    u2.addBonds({ 1, 1, 1 }, { 1, 2, 2 });
    CHECK(pc::detectAngles(u2).empty());
  }
}

TEST_CASE("detectDihedralAngles handles chains, hubs, rings, self-loops, and "
          "multi-edges",
          "[calc][UniverseStats][InternalCoordinates]")
{
  SECTION("Linear 4-bead and 5-bead chains")
  {
    pe::Universe u4(10.0, 10.0, 10.0);
    u4.addAtoms({ 1, 2, 3, 4 },
                { 1, 2, 3, 4 },
                { 0.0, 1.0, 2.0, 3.0 },
                { 0.0, 1.0, 0.0, 1.0 },
                { 0.0, 0.0, 1.0, 1.0 },
                { 0, 0, 0, 0 },
                { 0, 0, 0, 0 },
                { 0, 0, 0, 0 });
    u4.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

    const pe::DihedralList d4 = pc::detectDihedralAngles(u4);
    REQUIRE(d4.size() == 1);
    CHECK(
      makeCanonicalDihedralKey(d4.from[0], d4.via1[0], d4.via2[0], d4.to[0]) ==
      CanonicalDihedralKey{ 1, 2, 3, 4 });
    CHECK(d4.type[0] == pe::Universe::hashDihedralAngleType(1, 2, 3, 4));

    pe::Universe u5(10.0, 10.0, 10.0);
    u5.addAtoms({ 1, 2, 3, 4, 5 },
                { 1, 1, 1, 1, 1 },
                { 0.0, 1.0, 2.0, 3.0, 4.0 },
                { 0.0, 1.0, 0.0, 1.0, 0.0 },
                { 0.0, 0.0, 1.0, 1.0, 0.0 },
                { 0, 0, 0, 0, 0 },
                { 0, 0, 0, 0, 0 },
                { 0, 0, 0, 0, 0 });
    u5.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 5 });

    const pe::DihedralList d5 = pc::detectDihedralAngles(u5);
    REQUIRE(d5.size() == 2);
    const std::set<CanonicalDihedralKey> keys5 = {
      makeCanonicalDihedralKey(d5.from[0], d5.via1[0], d5.via2[0], d5.to[0]),
      makeCanonicalDihedralKey(d5.from[1], d5.via1[1], d5.via2[1], d5.to[1])
    };
    CHECK(keys5 ==
          std::set<CanonicalDihedralKey>{ { 1, 2, 3, 4 }, { 2, 3, 4, 5 } });
  }

  SECTION("Branched hub across central bond")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4, 5, 6 },
               { 1, 2, 2, 1, 1, 1 },
               { 0.0, 1.0, 2.0, 1.0, 3.0, 2.0 },
               { 0.0, 0.0, 0.0, 1.0, 0.0, -1.0 },
               { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 });
    // Central bond 2-3, leaves {1, 4} on 2 and {5, 6} on 3 => 2 * 2 = 4
    u.addBonds({ 1, 4, 2, 3, 3 }, { 2, 2, 3, 5, 6 });

    const pe::DihedralList dihedrals = pc::detectDihedralAngles(u);
    REQUIRE(dihedrals.size() == 4);
    std::set<CanonicalDihedralKey> keys;
    for (size_t i = 0; i < dihedrals.size(); ++i) {
      keys.insert(makeCanonicalDihedralKey(dihedrals.from[i],
                                           dihedrals.via1[i],
                                           dihedrals.via2[i],
                                           dihedrals.to[i]));
    }
    CHECK(keys ==
          std::set<CanonicalDihedralKey>{
            { 1, 2, 3, 5 }, { 1, 2, 3, 6 }, { 4, 2, 3, 5 }, { 4, 2, 3, 6 } });
  }

  SECTION("Triangle yields 0 dihedrals")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3 },
               { 1, 1, 1 },
               { 0.0, 1.0, 0.5 },
               { 0.0, 0.0, 1.0 },
               { 0.0, 0.0, 0.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 1 });
    CHECK(pc::detectDihedralAngles(u).empty());
  }

  SECTION("4-ring yields 4 unique dihedrals without reversed duplicates")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 0.0, 1.0, 1.0, 0.0 },
               { 0.0, 0.0, 1.0, 1.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 1 });

    const pe::DihedralList dihedrals = pc::detectDihedralAngles(u);
    REQUIRE(dihedrals.size() == 4);
    std::set<CanonicalDihedralKey> keys;
    for (size_t i = 0; i < dihedrals.size(); ++i) {
      CHECK(dihedrals.from[i] < dihedrals.to[i]);
      keys.insert(makeCanonicalDihedralKey(dihedrals.from[i],
                                           dihedrals.via1[i],
                                           dihedrals.via2[i],
                                           dihedrals.to[i]));
    }
    CHECK(keys ==
          std::set<CanonicalDihedralKey>{
            { 1, 2, 3, 4 }, { 1, 4, 3, 2 }, { 2, 1, 4, 3 }, { 3, 2, 1, 4 } });
  }

  SECTION("Parallel multi-edges and self-loops produce no extra dihedrals")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 0.0, 1.0, 2.0, 3.0 },
               { 0.0, 0.0, 1.0, 1.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    // Duplicate edges and self-loops on central vertices 2 and 3
    u.addBonds({ 1, 1, 2, 2, 3, 3, 2, 3 }, { 2, 2, 3, 3, 4, 4, 2, 3 });

    const pe::DihedralList dihedrals = pc::detectDihedralAngles(u);
    REQUIRE(dihedrals.size() == 1);
    CHECK(makeCanonicalDihedralKey(dihedrals.from[0],
                                   dihedrals.via1[0],
                                   dihedrals.via2[0],
                                   dihedrals.to[0]) ==
          CanonicalDihedralKey{ 1, 2, 3, 4 });
  }
}

TEST_CASE("computeAngles handles right, 60-degree, collinear, PBC, and "
          "degenerate angles",
          "[calc][UniverseStats][InternalCoordinates]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  const double sqrt3 = std::sqrt(3.0);
  // 1: origin (0,0,0)
  // 2: (1,0,0) -> 90 deg with 3
  // 3: (0,1,0)
  // 4: (0.5, sqrt(3)/2, 0) -> 60 deg with 2 around 1
  // 5: collinear same direction as 2 from 1, non-axis-aligned via 6 & 7
  // 6: (1/3, 2/3, 3/3)
  // 7: (5/6, 5/3, 2.5) -> 0 deg around 1 with 6 (within PBC box)
  // 8: (-2/3, -4/3, -2) -> 180 deg around 1 with 6
  // 9: across PBC from 10: (9.5, 0.5, 0.5)
  // 10: central at (0.5, 0.5, 0.5)
  // 11: at (0.5, 9.5, 0.5) for PBC 90 deg at 10
  // 12: coincident with 1 for zero-length fallback
  u.addAtoms({ 1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12 },
             { 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 },
             { 0.0,
               1.0,
               0.0,
               0.5,
               1.0 / 3.0,
               5.0 / 6.0 + 1e-16,
               -2.0 / 3.0 - 1e-16,
               9.5,
               0.5,
               0.5,
               0.0 },
             { 0.0,
               0.0,
               1.0,
               0.5 * sqrt3,
               2.0 / 3.0,
               5.0 / 3.0,
               -4.0 / 3.0,
               0.5,
               0.5,
               9.5,
               0.0 },
             { 0.0, 0.0, 0.0, 0.0, 1.0, 2.5, -2.0, 0.5, 0.5, 0.5, 0.0 },
             { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 });

  u.addAngles({ 2, 2, 6, 6, 9, 12 },
              { 1, 1, 1, 1, 10, 1 },
              { 3, 4, 7, 8, 11, 2 },
              { 1, 1, 1, 1, 1, 1 });

  const std::vector<double> angles = pc::computeAngles(u);
  REQUIRE(angles.size() == 6);
  for (const double angle : angles) {
    CHECK_FALSE(std::isnan(angle));
    CHECK(std::isfinite(angle));
  }

  CHECK_THAT(angles[0],
             Catch::Matchers::WithinAbs(std::numbers::pi / 2.0, 1e-12));
  CHECK_THAT(angles[1],
             Catch::Matchers::WithinAbs(std::numbers::pi / 3.0, 1e-12));
  CHECK_THAT(angles[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
  CHECK_THAT(angles[3], Catch::Matchers::WithinAbs(std::numbers::pi, 1e-12));
  CHECK_THAT(angles[4],
             Catch::Matchers::WithinAbs(std::numbers::pi / 2.0, 1e-12));
  CHECK_THAT(angles[5], Catch::Matchers::WithinAbs(0.0, 1e-12));
}

TEST_CASE("computeEndToEndVectors and computeEndToEndStats cover all "
          "StrandCategories and PBC image modes",
          "[calc][UniverseStats][InternalCoordinates]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  // Crosslinkers (type 2):
  //   1 at (1, 0, 0)
  //   2 at (0, 0, 0) with nx=0 (so vectorToUnwrapped from 1 is (-1, 0, 0),
  //     while contour step-by-step across PBC 1 -> 3(4,0,0) -> 4(7,0,0) -> 2
  //     has unwrapped end-to-end (+9, 0, 0)!)
  // Strand 1 (NETWORK_STRAND): 1 - 3 - 4 - 2
  // Strand 2 (local PRIMARY_LOOP on 1): 1 - 5(2,0,0) - 6(2,1,0) - 1
  // Strand 3 (PBC-spanning PRIMARY_LOOP on 2): 2(0,0,0) - 7(0,3.5,0) -
  //   8(0,7.0,0) - 2(0,0,0), net contour step (0, 10, 0)
  // Strand 4 (DANGLING_CHAIN from 1): 1(1,0,0) - 9(1,0,3) - 10(1,0,6)
  // Strand 5 (FREE_CHAIN): 11(0,0,1) - 12(0,4,1)
  u.addAtoms({ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 },
             { 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 },
             { 1.0, 0.0, 4.0, 7.0, 2.0, 2.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0 },
             { 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 3.5, 7.0, 0.0, 0.0, 0.0, 4.0 },
             { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 6.0, 1.0, 1.0 },
             { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 });
  u.addBonds({ 1, 3, 4, 1, 5, 6, 2, 7, 8, 1, 9, 11 },
             { 3, 4, 2, 5, 6, 1, 7, 8, 2, 9, 10, 12 });

  SECTION("NETWORK_STRAND")
  {
    const Eigen::MatrixX3d vecFalse = pc::computeEndToEndVectors(
      u, 2, pu::StrandCategory::NETWORK_STRAND, false);
    REQUIRE(vecFalse.rows() == 1);
    CHECK_THAT(vecFalse(0, 0), Catch::Matchers::WithinAbs(-1.0, 1e-12));
    CHECK_THAT(vecFalse(0, 1), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(vecFalse(0, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));

    const Eigen::MatrixX3d vecTrue = pc::computeEndToEndVectors(
      u, 2, pu::StrandCategory::NETWORK_STRAND, true);
    REQUIRE(vecTrue.rows() == 1);
    CHECK_THAT(vecTrue(0, 0), Catch::Matchers::WithinAbs(9.0, 1e-12));
    CHECK_THAT(vecTrue(0, 1), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(vecTrue(0, 2), Catch::Matchers::WithinAbs(0.0, 1e-12));

    const pu::EndToEndStats statsFalse =
      pc::computeEndToEndStats(u, 2, pu::StrandCategory::NETWORK_STRAND, false);
    CHECK(statsFalse.nrOfStrands == 1);
    CHECK(statsFalse.nrOfZeroLength == 0);
    CHECK_THAT(statsFalse.meanEndToEndDistance,
               Catch::Matchers::WithinAbs(1.0, 1e-12));
    CHECK_THAT(statsFalse.meanSquaredEndToEndDistance,
               Catch::Matchers::WithinAbs(1.0, 1e-12));

    const pu::EndToEndStats statsTrue =
      pc::computeEndToEndStats(u, 2, pu::StrandCategory::NETWORK_STRAND, true);
    CHECK(statsTrue.nrOfStrands == 1);
    CHECK(statsTrue.nrOfZeroLength == 0);
    CHECK_THAT(statsTrue.meanEndToEndDistance,
               Catch::Matchers::WithinAbs(9.0, 1e-12));
    CHECK_THAT(statsTrue.meanSquaredEndToEndDistance,
               Catch::Matchers::WithinAbs(81.0, 1e-12));
  }

  SECTION("PRIMARY_LOOP distinguishes local zero-length vs PBC-spanning loop")
  {
    const Eigen::MatrixX3d vecFalse =
      pc::computeEndToEndVectors(u, 2, pu::StrandCategory::PRIMARY_LOOP, false);
    REQUIRE(vecFalse.rows() == 2);
    CHECK_THAT(vecFalse.row(0).norm(), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(vecFalse.row(1).norm(), Catch::Matchers::WithinAbs(0.0, 1e-12));

    const pu::EndToEndStats statsFalse =
      pc::computeEndToEndStats(u, 2, pu::StrandCategory::PRIMARY_LOOP, false);
    CHECK(statsFalse.nrOfStrands == 2);
    CHECK(statsFalse.nrOfZeroLength == 2);
    CHECK_THAT(statsFalse.meanEndToEndDistance,
               Catch::Matchers::WithinAbs(0.0, 1e-12));

    const Eigen::MatrixX3d vecTrue =
      pc::computeEndToEndVectors(u, 2, pu::StrandCategory::PRIMARY_LOOP, true);
    REQUIRE(vecTrue.rows() == 2);
    const pu::EndToEndStats statsTrue =
      pc::computeEndToEndStats(u, 2, pu::StrandCategory::PRIMARY_LOOP, true);
    CHECK(statsTrue.nrOfStrands == 2);
    CHECK(statsTrue.nrOfZeroLength == 1);
    CHECK_THAT(statsTrue.meanEndToEndDistance,
               Catch::Matchers::WithinAbs(10.0 / 2.0, 1e-12));
    CHECK_THAT(statsTrue.meanSquaredEndToEndDistance,
               Catch::Matchers::WithinAbs(100.0 / 2.0, 1e-12));
  }

  SECTION("TWO_CROSSLINKERS_INCLUDING_LOOPS")
  {
    const pu::EndToEndStats statsFalse = pc::computeEndToEndStats(
      u, 2, pu::StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS, false);
    CHECK(statsFalse.nrOfStrands == 3);
    CHECK(statsFalse.nrOfZeroLength == 2);
    CHECK_THAT(statsFalse.meanEndToEndDistance,
               Catch::Matchers::WithinAbs(1.0 / 3.0, 1e-12));

    const pu::EndToEndStats statsTrue = pc::computeEndToEndStats(
      u, 2, pu::StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS, true);
    CHECK(statsTrue.nrOfStrands == 3);
    CHECK(statsTrue.nrOfZeroLength == 1);
    CHECK_THAT(statsTrue.meanEndToEndDistance,
               Catch::Matchers::WithinAbs((9.0 + 10.0) / 3.0, 1e-12));
    CHECK_THAT(statsTrue.meanSquaredEndToEndDistance,
               Catch::Matchers::WithinAbs((81.0 + 100.0) / 3.0, 1e-12));
  }

  SECTION("DANGLING_CHAIN and FREE_CHAIN")
  {
    for (const bool implyFlags : { false, true }) {
      const Eigen::MatrixX3d danglingVecs = pc::computeEndToEndVectors(
        u, 2, pu::StrandCategory::DANGLING_CHAIN, implyFlags);
      REQUIRE(danglingVecs.rows() == 1);
      CHECK_THAT(danglingVecs.row(0).norm(),
                 Catch::Matchers::WithinAbs(6.0, 1e-12));

      const pu::EndToEndStats danglingStats = pc::computeEndToEndStats(
        u, 2, pu::StrandCategory::DANGLING_CHAIN, implyFlags);
      CHECK(danglingStats.nrOfStrands == 1);
      CHECK(danglingStats.nrOfZeroLength == 0);
      CHECK_THAT(danglingStats.meanEndToEndDistance,
                 Catch::Matchers::WithinAbs(6.0, 1e-12));

      const Eigen::MatrixX3d freeVecs = pc::computeEndToEndVectors(
        u, 2, pu::StrandCategory::FREE_CHAIN, implyFlags);
      REQUIRE(freeVecs.rows() == 1);
      CHECK_THAT(freeVecs.row(0).norm(),
                 Catch::Matchers::WithinAbs(4.0, 1e-12));

      const pu::EndToEndStats freeStats = pc::computeEndToEndStats(
        u, 2, pu::StrandCategory::FREE_CHAIN, implyFlags);
      CHECK(freeStats.nrOfStrands == 1);
      CHECK(freeStats.nrOfZeroLength == 0);
      CHECK_THAT(freeStats.meanEndToEndDistance,
                 Catch::Matchers::WithinAbs(4.0, 1e-12));
    }
  }

  SECTION("ALL")
  {
    const Eigen::MatrixX3d allVecs =
      pc::computeEndToEndVectors(u, 2, pu::StrandCategory::ALL, true);
    CHECK(allVecs.rows() == 5);

    const pu::EndToEndStats allFalse =
      pc::computeEndToEndStats(u, 2, pu::StrandCategory::ALL, false);
    CHECK(allFalse.nrOfStrands == 5);
    CHECK(allFalse.nrOfZeroLength == 2);
    CHECK_THAT(allFalse.meanEndToEndDistance,
               Catch::Matchers::WithinAbs((1.0 + 6.0 + 4.0) / 5.0, 1e-12));

    const pu::EndToEndStats allTrue =
      pc::computeEndToEndStats(u, 2, pu::StrandCategory::ALL, true);
    CHECK(allTrue.nrOfStrands == 5);
    CHECK(allTrue.nrOfZeroLength == 1);
    CHECK_THAT(
      allTrue.meanEndToEndDistance,
      Catch::Matchers::WithinAbs((9.0 + 10.0 + 6.0 + 4.0) / 5.0, 1e-12));
    CHECK_THAT(
      allTrue.meanSquaredEndToEndDistance,
      Catch::Matchers::WithinAbs((81.0 + 100.0 + 36.0 + 16.0) / 5.0, 1e-12));
  }
}

TEST_CASE("computeTemperature covers 2D, 3D, empty universe, and invalid "
          "dimensions",
          "[calc][UniverseStats][InternalCoordinates]")
{
  SECTION("Empty universe returns 0.0 and validates dimensions")
  {
    const pe::Universe empty(5.0, 5.0, 5.0);
    CHECK(pc::computeTemperature(empty, 2) == 0.0);
    CHECK(pc::computeTemperature(empty, 3) == 0.0);
    CHECK_THROWS_AS(pc::computeTemperature(empty, 1), std::invalid_argument);
    CHECK_THROWS_AS(pc::computeTemperature(empty, 4), std::invalid_argument);
  }

  SECTION("2D velocities without vz")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 2, 2 },
               { 0.0, 1.0, 2.0, 3.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.setMasses({ { 1, 1.5 }, { 2, 2.5 } });
    u.resampleVelocities(0.0, 1.5, "seed2d", true);
    REQUIRE_FALSE(u.vertexPropertyExists("vz"));
    CHECK_THROWS_AS(pc::computeTemperature(u, 3), std::invalid_argument);

    const std::vector<double> vx = u.getPropertyValues<double>("vx");
    const std::vector<double> vy = u.getPropertyValues<double>("vy");
    const std::vector<int> types = u.getPropertyValues<int>("type");
    const std::map<int, double>& masses = u.getMasses();
    double ke = 0.0;
    for (size_t i = 0; i < 4; ++i) {
      ke += 0.5 * masses.at(types[i]) * (vx[i] * vx[i] + vy[i] * vy[i]);
    }
    const double kb = 0.5;
    const double expectedT = ke / (1.0 * 4.0 * kb);
    CHECK_THAT(pc::computeTemperature(u, 2, kb),
               Catch::Matchers::WithinAbs(expectedT, 1e-12));
  }

  SECTION("3D velocities")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3 },
               { 1, 2, 1 },
               { 0.0, 1.0, 2.0 },
               { 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    u.setMasses({ { 1, 1.0 }, { 2, 3.0 } });
    u.resampleVelocities(0.0, 2.0, "seed3d", false);
    REQUIRE(u.vertexPropertyExists("vz"));

    const std::vector<double> vx = u.getPropertyValues<double>("vx");
    const std::vector<double> vy = u.getPropertyValues<double>("vy");
    const std::vector<double> vz = u.getPropertyValues<double>("vz");
    const std::vector<int> types = u.getPropertyValues<int>("type");
    const std::map<int, double>& masses = u.getMasses();
    double ke = 0.0;
    for (size_t i = 0; i < 3; ++i) {
      ke += 0.5 * masses.at(types[i]) *
            (vx[i] * vx[i] + vy[i] * vy[i] + vz[i] * vz[i]);
    }
    const double kb = 1.38;
    const double expectedT = ke / (1.5 * 3.0 * kb);
    CHECK_THAT(pc::computeTemperature(u, 3, kb),
               Catch::Matchers::WithinAbs(expectedT, 1e-12));
  }
}

TEST_CASE("determineFunctionalityPerType vs "
          "determineEffectiveFunctionalityPerType",
          "[calc][UniverseStats][InternalCoordinates]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  // Present types: 1 (beads), 2 (crosslinkers). Extra mass-only type: 99.
  u.addAtoms({ 1, 2, 3, 4, 5 },
             { 2, 2, 1, 1, 1 },
             { 0.0, 1.0, 2.0, 3.0, 4.0 },
             { 0.0, 0.0, 0.0, 0.0, 0.0 },
             { 0.0, 0.0, 0.0, 0.0, 0.0 },
             { 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0 });
  u.setMasses({ { 1, 1.0 }, { 2, 2.0 }, { 99, 5.0 } });
  // Atom 1 (type 2): 3 non-loop neighbors (3, 4, 5) + 1 self-loop (1-1) ->
  // degreeNoLoops = 3
  // Atom 2 (type 2): 1 non-loop neighbor (3) -> degreeNoLoops = 1
  // Atoms 3, 4, 5 (type 1): degrees 2, 1, 1 -> mean 4/3, max 2
  u.addBonds({ 1, 1, 1, 1, 2 }, { 1, 3, 4, 5, 3 });

  const std::map<int, int> maxFunc = pc::determineFunctionalityPerType(u);
  REQUIRE(maxFunc.size() == 3);
  CHECK(maxFunc.at(1) == 2);
  CHECK(maxFunc.at(2) == 3);
  CHECK(maxFunc.at(99) == 0);

  const std::map<int, double> effFunc =
    pc::determineEffectiveFunctionalityPerType(u);
  REQUIRE(effFunc.size() == 2);
  CHECK(effFunc.find(99) == effFunc.end());
  CHECK_THAT(effFunc.at(1), Catch::Matchers::WithinAbs(4.0 / 3.0, 1e-12));
  CHECK_THAT(effFunc.at(2), Catch::Matchers::WithinAbs(2.0, 1e-12));
}

TEST_CASE("inferCoordinates and interpolateEdges",
          "[calc][UniverseStats][InternalCoordinates]")
{
  SECTION("inferCoordinates unwraps PBC-split strand beads")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // Crosslinker 1 at (6.5, 1.0, 1.0), strand beads 2..5 split across x=10
    u.addAtoms({ 1, 2, 3, 4, 5 },
               { 2, 1, 1, 1, 1 },
               { 6.5, 8.0, 9.5, 1.0, 2.5 },
               { 1.0, 1.0, 1.0, 1.0, 1.0 },
               { 1.0, 1.0, 1.0, 1.0, 1.0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 5 });

    pc::inferCoordinates(u, 2);

    const std::vector<pe::AtomId> strandIds = { 2, 3, 4, 5 };
    for (size_t i = 0; i + 1 < strandIds.size(); ++i) {
      const pe::Atom a = u.getAtom(strandIds[i]);
      const pe::Atom b = u.getAtom(strandIds[i + 1]);
      const Eigen::Vector3d rawDiff = b.getCoordinates() - a.getCoordinates();
      CHECK_THAT(rawDiff[0], Catch::Matchers::WithinAbs(1.5, 1e-12));
      CHECK_THAT(rawDiff[1], Catch::Matchers::WithinAbs(0.0, 1e-12));
      CHECK_THAT(rawDiff[2], Catch::Matchers::WithinAbs(0.0, 1e-12));
    }
    CHECK_THAT(u.getAtom(5).getX() - u.getAtom(2).getX(),
               Catch::Matchers::WithinAbs(4.5, 1e-12));
  }

  SECTION("interpolateEdges subdivides strands and throws on invalid inputs")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // Network strand with 4 bonds: 1(xl) - 2 - 3 - 4 - 5(xl)
    u.addAtoms({ 1, 2, 3, 4, 5 },
               { 2, 1, 1, 1, 2 },
               { 0.0, 1.0, 2.0, 3.0, 4.0 },
               { 0.0, 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 5 });

    CHECK(pc::interpolateEdges(u, 2, 1.0).size() == 4);
    CHECK(pc::interpolateEdges(u, 2, 2.5).size() == 10);
    CHECK(pc::interpolateEdges(u, 2, 0.5).size() == 2);
    CHECK_THROWS_AS(pc::interpolateEdges(u, 2, -0.5), std::invalid_argument);

    // Pure crosslinker-less loop has 0 chain ends -> throws
    pe::Universe pureRing(10.0, 10.0, 10.0);
    pureRing.addAtoms({ 1, 2, 3, 4 },
                      { 1, 1, 1, 1 },
                      { 0.0, 1.0, 1.0, 0.0 },
                      { 0.0, 0.0, 1.0, 1.0 },
                      { 0.0, 0.0, 0.0, 0.0 },
                      { 0, 0, 0, 0 },
                      { 0, 0, 0, 0 },
                      { 0, 0, 0, 0 });
    pureRing.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 1 });
    CHECK_THROWS_AS(pc::interpolateEdges(pureRing, 2, 1.0), std::runtime_error);

    // 1-bead isolated chain has 1 chain end -> throws
    pe::Universe singleBead(10.0, 10.0, 10.0);
    singleBead.addAtoms(
      { 1 }, { 1 }, { 0.0 }, { 0.0 }, { 0.0 }, { 0 }, { 0 }, { 0 });
    CHECK_THROWS_AS(pc::interpolateEdges(singleBead, 2, 1.0),
                    std::runtime_error);
  }
}

TEST_CASE("computeBondVectors applies the minimum image convention",
          "[calc][InternalCoordinates]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2 },
             { 1, 1 },
             { 0.5, 9.5 },
             { 0.0, 0.0 },
             { 0.0, 0.0 },
             { 0, 0 },
             { 0, 0 },
             { 0, 0 });
  u.addBonds({ 1 }, { 2 });

  const Eigen::MatrixX3d vectors = pc::computeBondVectors(u);
  REQUIRE(vectors.rows() == 1);
  CHECK_THAT(vectors(0, 0), Catch::Matchers::WithinAbs(-1.0, 1e-12));
}

TEST_CASE("computeDihedralAngles follows the IUPAC sign convention",
          "[calc][InternalCoordinates]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  // central bond 2 (0,0,0) -> 3 (0,0,1); atom 1 along +x; atom 4 is stored in a
  // periodic image
  u.addAtoms({ 1, 2, 3, 4, 5, 6 },
             { 1, 1, 1, 1, 1, 1 },
             { 1.0, 0.0, 0.0, 0.0, -1.0, 0.0 },
             { 0.0, 0.0, 0.0, -9.0, 0.0, 0.0 },
             { 0.0, 0.0, 1.0, 1.0, 1.0, 2.0 },
             { 0, 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0, 0 });
  u.addDihedralAngles({ 1, 4, 1, 1 },
                      { 2, 3, 2, 2 },
                      { 3, 2, 3, 3 },
                      { 4, 1, 5, 6 },
                      { 1, 1, 1, 1 });

  const std::vector<double> angles = pc::computeDihedralAngles(u);
  REQUIRE(angles.size() == 4);
  CHECK_THAT(angles[0],
             Catch::Matchers::WithinAbs(std::numbers::pi / 2.0, 1e-12));
  // reading the same dihedral backwards gives the same value
  CHECK_THAT(angles[1], Catch::Matchers::WithinAbs(angles[0], 1e-12));
  CHECK_THAT(std::abs(angles[2]),
             Catch::Matchers::WithinAbs(std::numbers::pi, 1e-12));
  // atoms 2, 3 and 6 are collinear
  CHECK(std::isnan(angles[3]));
}

TEST_CASE(
  "angle and dihedral detection accepts atom types beyond the hash range",
  "[calc][InternalCoordinates]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 1, 1001 },
             { 0.0, 1.0, 2.0, 3.0 },
             { 0.0, 0.0, 0.0, 0.0 },
             { 0.0, 0.0, 0.0, 0.0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 });
  u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

  const pe::AngleList angles = pc::detectAngles(u);
  REQUIRE(angles.size() == 2);
  CHECK(angles.type[0] == pe::Universe::hashAngleType(1, 1, 1));
  CHECK(angles.type[1] == -1);
  const pe::DihedralList dihedrals = pc::detectDihedralAngles(u);
  REQUIRE(dihedrals.size() == 1);
  CHECK(dihedrals.type[0] == -1);
}

TEST_CASE("CrosslinkerUniverse statistics reject inconsistent input",
          "[utils][CrosslinkerUniverseStats]")
{
  pylimer_tools::sim::mehp::CrosslinkerUniverse valid;
  valid.xlinkTypes = { 2, 2 };
  valid.xlinkX = { 0.0, 1.0 };
  valid.xlinkY = { 0.0, 0.0 };
  valid.xlinkZ = { 0.0, 0.0 };
  valid.strandFrom = { 0 };
  valid.strandTo = { 1 };
  valid.beadsInStrand = { 0 };
  valid.strandBeadType = { 1 };
  const pe::Box box(10.0, 10.0, 10.0);
  CHECK(pu::computeEndToEndStats(box, valid).nrOfStrands == 1);

  pylimer_tools::sim::mehp::CrosslinkerUniverse missingCoordinate = valid;
  missingCoordinate.xlinkZ.pop_back();
  pylimer_tools::sim::mehp::CrosslinkerUniverse badIndex = valid;
  badIndex.strandTo = { 2 };
  pylimer_tools::sim::mehp::CrosslinkerUniverse missingBeads = valid;
  missingBeads.beadsInStrand.clear();

  for (const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu :
       { missingCoordinate, badIndex, missingBeads }) {
    CHECK_THROWS_AS(pu::computeEndToEndStats(box, cu), std::invalid_argument);
    CHECK_THROWS_AS(pu::computeBondLengthStats(box, cu), std::invalid_argument);
    CHECK_THROWS_AS(pu::countAtomTypes(cu), std::invalid_argument);
    CHECK_THROWS_AS(pu::countAtomsByDegree(cu), std::invalid_argument);
    CHECK_THROWS_AS(pu::determineEffectiveFunctionalityPerType(cu),
                    std::invalid_argument);
    CHECK_THROWS_AS(pu::computeStrandBondCounts(cu), std::invalid_argument);
  }
}

TEST_CASE("Missing masses are reported as invalid arguments",
          "[calc][UniverseStats]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2 },
             { 1, 2 },
             { 0.0, 1.0 },
             { 0.0, 0.0 },
             { 0.0, 0.0 },
             { 0, 0 },
             { 0, 0 },
             { 0, 0 });
  u.setMasses({ { 1, 1.0 } });

  CHECK_THROWS_AS(pc::computeTotalMass(u), std::invalid_argument);
  CHECK_THROWS_AS(pc::computeWeightFractions(u), std::invalid_argument);
  CHECK_THROWS_AS(pc::computeClusterMasses(u), std::invalid_argument);

  u.setMasses({ { 1, 1.0 }, { 2, 3.0 } });
  CHECK(pc::computeClusterMasses(u) == std::vector<double>{ 1.0, 3.0 });
}

TEST_CASE("computeDanglingChainWeightFraction handles empty, zero, unset, "
          "partial, and full masses",
          "[calc][UniverseStats]")
{
  SECTION("Empty universe")
  {
    const pe::Universe empty(10.0, 10.0, 10.0);
    const std::pair<double, double> wf =
      pc::computeDanglingChainWeightFraction(empty, 2);
    CHECK(wf.first == 0.0);
    CHECK(wf.second == 0.0);
  }

  SECTION("Network with dangling chain, network strand, and loop")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // Network strand: 1(xl) - 2(1) - 3(xl)
    // Dangling chain: 1(xl) - 4(1) - 5(1)  (3 atoms: ids 1, 4, 5)
    // Primary loop:   3(xl) - 6(1) - 3(xl)
    u.addAtoms({ 1, 2, 3, 4, 5, 6 },
               { 2, 1, 2, 1, 1, 1 },
               { 0.0, 1.0, 2.0, 0.0, 0.0, 3.0 },
               { 0.0, 0.0, 0.0, 1.0, 2.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 },
               { 0, 0, 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 1, 4, 3, 6 }, { 2, 3, 4, 5, 6, 3 });

    // Unset masses: default 1.0 per atom => dangling = 3/6 = 0.5
    const std::pair<double, double> wfUnset =
      pc::computeDanglingChainWeightFraction(u, 2);
    CHECK_THAT(wfUnset.first, Catch::Matchers::WithinAbs(0.5, 1e-12));
    CHECK_THAT(wfUnset.second, Catch::Matchers::WithinAbs(0.5, 1e-12));

    // Partial masses: type 2 = 3.0, type 1 defaults to 1.0
    // total = 2*3.0 + 4*1.0 = 10.0, dangling = 3.0 + 2*1.0 = 5.0
    u.setMasses({ { 2, 3.0 } });
    const std::pair<double, double> wfPartial =
      pc::computeDanglingChainWeightFraction(u, 2);
    CHECK_THAT(wfPartial.first, Catch::Matchers::WithinAbs(0.5, 1e-12));
    CHECK_THAT(wfPartial.second, Catch::Matchers::WithinAbs(0.5, 1e-12));

    // Full masses: type 1 = 2.0, type 2 = 0.0
    // total = 4*2.0 = 8.0, dangling = 2*2.0 = 4.0
    u.setMasses({ { 1, 2.0 }, { 2, 0.0 } });
    const std::pair<double, double> wfFull =
      pc::computeDanglingChainWeightFraction(u, 2);
    CHECK_THAT(wfFull.first, Catch::Matchers::WithinAbs(0.5, 1e-12));
    CHECK_THAT(wfFull.second, Catch::Matchers::WithinAbs(0.5, 1e-12));

    // All zero masses: weight fraction = 0.0, number fraction still 0.5
    u.setMasses({ { 1, 0.0 }, { 2, 0.0 } });
    const std::pair<double, double> wfZero =
      pc::computeDanglingChainWeightFraction(u, 2);
    CHECK(wfZero.first == 0.0);
    CHECK_THAT(wfZero.second, Catch::Matchers::WithinAbs(0.5, 1e-12));
  }
}

TEST_CASE("computeLowerBoundSolubleWeightFraction matches exact cycle-free "
          "cluster criterion",
          "[calc][UniverseStats]")
{
  SECTION("Empty and zero-mass universes")
  {
    const pe::Universe empty(10.0, 10.0, 10.0);
    CHECK(pc::computeLowerBoundSolubleWeightFraction(empty) == 0.0);

    pe::Universe zeroMass(10.0, 10.0, 10.0);
    zeroMass.addAtoms({ 1, 2 },
                      { 1, 1 },
                      { 0.0, 1.0 },
                      { 0.0, 0.0 },
                      { 0.0, 0.0 },
                      { 0, 0 },
                      { 0, 0 },
                      { 0, 0 });
    zeroMass.setMasses({ { 1, 0.0 } });
    CHECK(pc::computeLowerBoundSolubleWeightFraction(zeroMass) == 0.0);
  }

  SECTION("Trees, self-loops, parallel edges, rings, and thresholds")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    // Component 0 (backbone, mass 5): 1 - 2 - 3 - 4 - 5 (linear tree of 5)
    // Component 1 (tree, mass 2): 6 - 7 -> soluble
    // Component 2 (isolated bead, mass 1): 8 -> soluble
    // Component 3 (self-loop, mass 1): 9 - 9 -> NOT soluble (E=1 != V-1=0)
    // Component 4 (parallel edge, mass 2): 10 == 11 -> NOT soluble (E=2 != 1)
    // Component 5 (3-ring, mass 3): 12 - 13 - 14 - 12 -> NOT soluble (E=3 != 2)
    // Total mass = 5 + 2 + 1 + 1 + 2 + 3 = 14, maxMass = 5
    const std::vector<pe::AtomId> ids = { 1, 2, 3,  4,  5,  6,  7,
                                          8, 9, 10, 11, 12, 13, 14 };
    const std::vector<int> types(ids.size(), 1);
    const std::vector<double> xs(ids.size(), 0.0);
    const std::vector<double> zeros(ids.size(), 0.0);
    const std::vector<int> zerosI(ids.size(), 0);
    u.addAtoms(ids, types, xs, zeros, zeros, zerosI, zerosI, zerosI);
    u.setMasses({ { 1, 1.0 } });

    // Use addBonds(..., ignoreNonExistent=false, simplifyUniverse=false) to
    // preserve the self-loop and parallel edge.
    const std::vector<pe::AtomId> bf = { 1, 2, 3, 4, 6, 9, 10, 10, 12, 13, 14 };
    const std::vector<pe::AtomId> bt = { 2, 3, 4, 5, 7, 9, 11, 11, 13, 14, 12 };
    const std::vector<int> btype(bf.size(), 1);
    u.addBonds(bf.size(), bf, bt, btype, false, false);

    // relTol = 0.75 => threshold = 3.75 => soluble: comp 1 (2) + comp 2 (1) = 3
    CHECK_THAT(pc::computeLowerBoundSolubleWeightFraction(u, 0.75),
               Catch::Matchers::WithinAbs(3.0 / 14.0, 1e-12));

    // absTol = 1.5 => soluble: only comp 2 (1)
    CHECK_THAT(pc::computeLowerBoundSolubleWeightFraction(u, 0.75, 1.5),
               Catch::Matchers::WithinAbs(1.0 / 14.0, 1e-12));

    // absTol = 20.0 => all tree components soluble: comp 0 (5) + 1 (2) + 2 (1)
    CHECK_THAT(pc::computeLowerBoundSolubleWeightFraction(u, 0.75, 20.0),
               Catch::Matchers::WithinAbs(8.0 / 14.0, 1e-12));
  }
}

TEST_CASE("countAtomsInSkinDistance matches brute-force reference across bins, "
          "edges, and box geometries",
          "[calc][UniverseStats]")
{
  auto bruteForceCount = [](const pe::Universe& u,
                            const std::vector<double>& distances,
                            const bool unwrapped) -> std::vector<size_t> {
    const size_t nBins = distances.size() - 1;
    std::vector<size_t> counts(nBins, 0);
    const size_t nAtoms = u.getNrOfAtoms();
    const pe::Box& box = u.getBox();
    const Eigen::VectorXd coords = unwrapped
                                     ? u.getUnwrappedVertexCoordinates(box)
                                     : u.getVertexCoordinates();
    for (size_t a = 0; a < nAtoms; ++a) {
      for (size_t b = 0; b < nAtoms; ++b) {
        if (a == b) {
          continue;
        }
        Eigen::Vector3d d =
          coords.segment<3>(static_cast<Eigen::Index>(3 * b)) -
          coords.segment<3>(static_cast<Eigen::Index>(3 * a));
        if (!unwrapped) {
          box.handlePBC(d);
        }
        const double d2 = d.squaredNorm();
        for (size_t i = 0; i < nBins; ++i) {
          const double lo2 = distances[i] * distances[i];
          const double hi2 = distances[i + 1] * distances[i + 1];
          if (d2 >= lo2 && d2 <= hi2) {
            counts[i] += 1;
          }
        }
      }
    }
    return counts;
  };

  SECTION("Validation rejects non-finite, negative, or non-increasing bounds")
  {
    const pe::Universe empty(10.0, 10.0, 10.0);
    CHECK_THROWS_AS(pc::countAtomsInSkinDistance(
                      empty, { std::numeric_limits<double>::quiet_NaN(), 1.0 }),
                    std::invalid_argument);
    CHECK_THROWS_AS(pc::countAtomsInSkinDistance(
                      empty, { 0.0, std::numeric_limits<double>::infinity() }),
                    std::invalid_argument);
    CHECK_THROWS_AS(pc::countAtomsInSkinDistance(empty, { -1.0, 1.0 }),
                    std::invalid_argument);
    CHECK_THROWS_AS(pc::countAtomsInSkinDistance(empty, { 0.0, 1.0, 1.0 }),
                    std::invalid_argument);
    CHECK(pc::countAtomsInSkinDistance(empty, { 1.0 }).empty());
  }

  SECTION("Exact inner and outer bin edges count ordered pairs properly")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // Pairs from atom 1 at (0,0,0):
    //   atom 2 at (0,0,0) -> d = 0.0 (outer edge distances[0])
    //   atom 3 at (1,0,0) -> d = 1.0 (inner edge distances[1])
    //   atom 4 at (2,0,0) -> d = 2.0 (outer edge distances[2])
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 0.0, 0.0, 1.0, 2.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });

    const std::vector<double> bins = { 0.0, 1.0, 2.0 };
    CHECK(pc::countAtomsInSkinDistance(u, bins, false) ==
          bruteForceCount(u, bins, false));

    // Also test single bin
    const std::vector<double> singleBin = { 0.0, 2.0 };
    CHECK(pc::countAtomsInSkinDistance(u, singleBin, false) ==
          bruteForceCount(u, singleBin, false));
  }

  SECTION("Uniform (>8 bins) and non-uniform bins on orthorhombic & triclinic "
          "boxes")
  {
    std::mt19937 rng(2026);
    std::uniform_real_distribution<double> coordDist(0.0, 10.0);
    std::uniform_int_distribution<int> imgDist(-1, 1);

    constexpr size_t nAtoms = 80;
    std::vector<pe::AtomId> ids(nAtoms);
    std::vector<int> types(nAtoms, 1);
    std::vector<double> xs(nAtoms), ys(nAtoms), zs(nAtoms);
    std::vector<int> nxs(nAtoms), nys(nAtoms), nzs(nAtoms);
    for (size_t i = 0; i < nAtoms; ++i) {
      ids[i] = static_cast<pe::AtomId>(i + 1);
      xs[i] = coordDist(rng);
      ys[i] = coordDist(rng);
      zs[i] = coordDist(rng);
      nxs[i] = imgDist(rng);
      nys[i] = imgDist(rng);
      nzs[i] = imgDist(rng);
    }

    pe::Universe ortho(10.0, 10.0, 10.0);
    ortho.addAtoms(ids, types, xs, ys, zs, nxs, nys, nzs);

    pe::Universe triclinic(
      pe::Box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 1.5, 0.8, -0.5));
    triclinic.addAtoms(ids, types, xs, ys, zs, nxs, nys, nzs);

    // Uniform > 8 bins (12 bins from 0.0 to 4.8)
    std::vector<double> uniformBins;
    for (int i = 0; i <= 12; ++i) {
      uniformBins.push_back(0.4 * static_cast<double>(i));
    }
    const std::vector<double> nonUniformBins = { 0.0, 0.5, 1.1, 1.8,
                                                 2.7, 3.5, 4.9 };

    for (const bool unwrapped : { false, true }) {
      CHECK(pc::countAtomsInSkinDistance(ortho, uniformBins, unwrapped) ==
            bruteForceCount(ortho, uniformBins, unwrapped));
      CHECK(pc::countAtomsInSkinDistance(ortho, nonUniformBins, unwrapped) ==
            bruteForceCount(ortho, nonUniformBins, unwrapped));
      CHECK(pc::countAtomsInSkinDistance(triclinic, uniformBins, unwrapped) ==
            bruteForceCount(triclinic, uniformBins, unwrapped));
      CHECK(
        pc::countAtomsInSkinDistance(triclinic, nonUniformBins, unwrapped) ==
        bruteForceCount(triclinic, nonUniformBins, unwrapped));
    }
  }
}
