#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSimulator.h"
#include "../../src/pylimer_tools_cpp/topo/ActiveNetwork.h"
#include "../../src/pylimer_tools_cpp/topo/Decomposition.h"
#include "../../src/pylimer_tools_cpp/topo/EntanglementDetector.h"
#include "../../src/pylimer_tools_cpp/utils/FastRng.h"
#include "../../src/pylimer_tools_cpp/utils/MCUniverseGenerator.h"
#include "../../src/pylimer_tools_cpp/utils/RandomWalker.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <iostream>
#include <numbers>
#include <random>
#include <set>
#include <tuple>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;
namespace pt = pylimer_tools::topo::entanglement_detection;

TEST_CASE("Entanglement Detector can ignore soluble chains",
          "[analysis][EntanglementDetector]")
{
  size_t nrOfBeads = 100;
  size_t nrOfBeadsPerChain = 5;
  pe::Universe universe = pe::Universe(15.0, 15.0, 15.0);
  std::vector<double> xPositions;
  xPositions.reserve(nrOfBeads);
  std::vector<double> yPositions;
  yPositions.reserve(nrOfBeads);
  std::vector<double> zPositions;
  zPositions.reserve(nrOfBeads);
  std::vector<pe::AtomId> atomIds;
  atomIds.reserve(nrOfBeads);
  std::vector<int> atomTypes;
  atomTypes.reserve(nrOfBeads);
  std::vector<int> zeroInts;
  zeroInts.reserve(nrOfBeads);
  std::vector<pe::AtomId> bondFrom;
  bondFrom.reserve(nrOfBeads - 1);
  std::vector<pe::AtomId> bondTo;
  bondTo.reserve(nrOfBeads - 1);
  double offset = 10.0;
  for (int i = 0; i < static_cast<int>(nrOfBeads); ++i) {
    xPositions.push_back(i * 1.0 + offset);
    yPositions.push_back(0.1 * static_cast<double>(i % 4 - i % 3) +
                         offset); // /!\ i needs to be int, not unsigned!
    zPositions.push_back(0.1 * static_cast<double>(i % 5 - i % 7) + offset); //
    atomIds.push_back(i + 1);
    atomTypes.push_back(static_cast<size_t>(i) % nrOfBeadsPerChain == 0 ? 2
                                                                        : 1);
    zeroInts.push_back(0);
    if (i > 0 && !(static_cast<size_t>(i) % nrOfBeadsPerChain == 0)) {
      bondFrom.push_back(i);
      bondTo.push_back(i + 1);
    }
  }
  universe.addAtoms(atomIds,
                    atomTypes,
                    xPositions,
                    yPositions,
                    zPositions,
                    zeroInts,
                    zeroInts,
                    zeroInts);
  universe.addBonds(bondFrom, bondTo);
  CHECK(universe.getNrOfAtoms() == nrOfBeads);

  bool ignoreSoluble = true;
  size_t expectedCount = 0;
  std::tie(ignoreSoluble, expectedCount) =
    GENERATE(table<bool, size_t>({ { true, 0 }, { false, 10 } }));
  CAPTURE(ignoreSoluble);

  const pt::AtomPairEntanglements es = pt::randomlyFindEntanglements(
    universe, 10, 10.0, 0., 0, 0, "seed123987", 2, true, ignoreSoluble);
  CHECK(es.pairsOfAtoms.size() == expectedCount);
}

TEST_CASE("Entanglement Detector throws", "[analysis][EntanglementDetector]")
{
  pe::Universe universe = pe::Universe(15.0, 15.0, 15.0);
  CHECK_THROWS(pt::randomlyFindEntanglements(universe, 10, 1., 2.));

  pylimer_tools::sim::mehp::CrosslinkerUniverse crosslinkerUniverse;
  pe::Box box(15.0, 15.0, 15.0);
  size_t nrOfEntanglements = 0;
  double upperCutoff = 0.0;
  double lowerCutoff = 0.0;
  size_t minNrOfEntanglements = 0;
  std::tie(nrOfEntanglements, upperCutoff, lowerCutoff, minNrOfEntanglements) =
    GENERATE(table<size_t, double, double, size_t>({
      { 10, 1.0, 2.0, 0 },
      { 5, 2.0, 0.0, 10 },
    }));
  CAPTURE(nrOfEntanglements, upperCutoff, lowerCutoff, minNrOfEntanglements);
  CHECK_THROWS(pt::randomlyFindEntanglementsOnDemand(box,
                                                     crosslinkerUniverse,
                                                     nrOfEntanglements,
                                                     upperCutoff,
                                                     lowerCutoff,
                                                     minNrOfEntanglements));
}

TEST_CASE("Entanglement Detector enforces sameStrandCutoff on rings and "
          "crosslinker-adjacent beads",
          "[analysis][EntanglementDetector]")
{
  SECTION("Isolated cyclic ring of 6 beads")
  {
    pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
    std::vector<pe::AtomId> ids = { 1, 2, 3, 4, 5, 6 };
    std::vector<int> types(6, 1);
    std::vector<double> coords(6, 1.0);
    std::vector<int> zeros(6, 0);
    universe.addAtoms(ids, types, coords, coords, coords, zeros, zeros, zeros);
    universe.addBonds({ 1, 2, 3, 4, 5, 6 }, { 2, 3, 4, 5, 6, 1 });

    size_t minNrOfEntanglements = 0;
    double sameStrandCutoff = 0.0;
    size_t expectedCount = 0;
    // Max distance on a 6-ring is 3 bonds; no pair has distance >= 4
    std::tie(minNrOfEntanglements, sameStrandCutoff, expectedCount) =
      GENERATE(table<size_t, double, size_t>({
        { 1, 3.0, 1 },
        { 0, 4.0, 0 },
      }));
    CAPTURE(minNrOfEntanglements, sameStrandCutoff);

    const pt::AtomPairEntanglements es =
      pt::randomlyFindEntanglements(universe,
                                    1,
                                    5.0,
                                    0.0,
                                    minNrOfEntanglements,
                                    sameStrandCutoff,
                                    "ring_seed",
                                    2,
                                    true,
                                    false);
    REQUIRE(es.pairsOfAtoms.size() == expectedCount);
    if (expectedCount > 0) {
      const pe::VertexIdx v1 = universe.getIdxByAtomId(
        static_cast<pe::AtomId>(es.pairsOfAtoms[0].first));
      const pe::VertexIdx v2 = universe.getIdxByAtomId(
        static_cast<pe::AtomId>(es.pairsOfAtoms[0].second));
      CHECK(universe.getPathLength(v1, v2) >= 3);
    }
  }

  SECTION("Crosslinker-adjacent beads across a primary loop / junction")
  {
    // Atom 1 is a degree-4 crosslinker with two 2-bead primary loops:
    // 1 - 2 - 3 - 1 and 1 - 4 - 5 - 1
    // Every bead (2, 3, 4, 5) has distToEnd == 1, so distToEnd[u] +
    // distToEnd[v] == 2 < 3, forcing the bounded BFS check for
    // sameStrandCutoff=3.
    pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
    std::vector<pe::AtomId> ids = { 1, 2, 3, 4, 5 };
    std::vector<int> types = { 2, 1, 1, 1, 1 };
    std::vector<double> coords(5, 1.0);
    std::vector<int> zeros(5, 0);
    universe.addAtoms(ids, types, coords, coords, coords, zeros, zeros, zeros);
    universe.addBonds({ 1, 2, 3, 1, 4, 5 }, { 2, 3, 1, 4, 5, 1 });

    // All pairs among {2, 3, 4, 5} have path length <= 2 through atom 1.
    // With sameStrandCutoff = 2.0, pairs across different loops (e.g. 2 and 4)
    // have path length 2 >= 2.0 and can pair, while same-loop pairs (2 and 3)
    // have path length 1 < 2.0 and cannot.
    size_t minNrOfEntanglements = 0;
    double sameStrandCutoff = 0.0;
    size_t expectedCount = 0;
    std::tie(minNrOfEntanglements, sameStrandCutoff, expectedCount) =
      GENERATE(table<size_t, double, size_t>({
        { 0, 3.0, 0 },
        { 1, 2.0, 1 },
      }));
    CAPTURE(minNrOfEntanglements, sameStrandCutoff);

    const pt::AtomPairEntanglements es =
      pt::randomlyFindEntanglements(universe,
                                    1,
                                    5.0,
                                    0.0,
                                    minNrOfEntanglements,
                                    sameStrandCutoff,
                                    "loop_seed",
                                    2,
                                    true,
                                    false);
    REQUIRE(es.pairsOfAtoms.size() == expectedCount);
    for (const std::pair<size_t, size_t>& pair : es.pairsOfAtoms) {
      const pe::VertexIdx v1 =
        universe.getIdxByAtomId(static_cast<pe::AtomId>(pair.first));
      const pe::VertexIdx v2 =
        universe.getIdxByAtomId(static_cast<pe::AtomId>(pair.second));
      CHECK(universe.getPathLength(v1, v2) >= 2);
    }
  }
}

TEST_CASE("On-Demand Entanglement Detector samples valid entanglements on "
          "CrosslinkerUniverse",
          "[analysis][EntanglementDetector][on_demand]")
{
  pe::Box box(20.0, 20.0, 20.0);
  pylimer_tools::sim::mehp::CrosslinkerUniverse cu;

  // Create 8 crosslinkers in a cube and connect them with active strands,
  // plus some dangling and soluble strands to test topological leaf peeling
  cu.xlinkTypes = {
    2, 2, 2, 2, 2, 2, 2, 2, 2
  }; // 8 active + 1 leaf crosslinker
  cu.xlinkX = { 5., 15., 5., 15., 5., 15., 5., 15., 10. };
  cu.xlinkY = { 5., 5., 15., 15., 5., 5., 15., 15., 10. };
  cu.xlinkZ = { 5., 5., 5., 5., 15., 15., 15., 15., 10. };
  cu.xlinkChainId = { -1, -1, -1, -1, -1, -1, -1, -1, -1 };
  cu.strandsOfXlink.resize(9);

  auto addStrand = [&](long int from, long int to, int nBeads) {
    size_t sIdx = cu.strandFrom.size();
    cu.strandFrom.push_back(from);
    cu.strandTo.push_back(to);
    cu.beadsInStrand.push_back(nBeads);
    cu.strandBeadType.push_back(1);
    cu.beadDistanceInStrand.push_back(0.96);
    cu.meanSquaredBeadDistanceInStrand.push_back(1.0);
    if (from >= 0) {
      cu.strandsOfXlink[static_cast<size_t>(from)].push_back(
        static_cast<long int>(sIdx));
    }
    if (to >= 0 && to != from) {
      cu.strandsOfXlink[static_cast<size_t>(to)].push_back(
        static_cast<long int>(sIdx));
    }
  };

  // 12 edges of the cube (each crosslinker 0..7 has degree 3 -> active!)
  addStrand(0, 1, 25);
  addStrand(2, 3, 25);
  addStrand(4, 5, 25);
  addStrand(6, 7, 25);
  addStrand(0, 2, 25);
  addStrand(1, 3, 25);
  addStrand(4, 6, 25);
  addStrand(5, 7, 25);
  addStrand(0, 4, 25);
  addStrand(1, 5, 25);
  addStrand(2, 6, 25);
  addStrand(3, 7, 25);

  // Strand 12: bridge to leaf crosslinker 8 (degree 1 -> peeled away by leaf
  // peeling!)
  addStrand(0, 8, 25);
  // Strand 13: dangling strand attached to crosslinker 1
  addStrand(1, -1, 25);
  // Strand 14: free soluble strand
  addStrand(-1, -1, 25);

  SECTION("Respects topological filtering, cutoffs, and determinism")
  {
    const double lowerCutoff = GENERATE(take(3, random(0.0, 1.0)));
    const double upperCutoff = GENERATE(1.5, 2.5, 4.0);
    const double sameStrandCutoff = 4.0;
    CAPTURE(lowerCutoff, upperCutoff, sameStrandCutoff);

    pt::StrandPairEntanglements es1 =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            40,
                                            upperCutoff,
                                            lowerCutoff,
                                            10,
                                            sameStrandCutoff,
                                            "on_demand_seed_42",
                                            true);
    pt::StrandPairEntanglements es2 =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            40,
                                            upperCutoff,
                                            lowerCutoff,
                                            10,
                                            sameStrandCutoff,
                                            "on_demand_seed_42",
                                            true);

    REQUIRE(es1.size() >= 10);
    CHECK(es1.size() <= 40);
    // Determinism check
    REQUIRE(es1.size() == es2.size());
    CHECK(es1.strandIdx1 == es2.strandIdx1);
    CHECK(es1.strandIdx2 == es2.strandIdx2);
    CHECK(es1.beadIdx1 == es2.beadIdx1);
    CHECK(es1.beadIdx2 == es2.beadIdx2);
    CHECK(es1.x.isApprox(es2.x));
    CHECK(es1.y.isApprox(es2.y));
    CHECK(es1.z.isApprox(es2.z));

    for (size_t e = 0; e < es1.size(); ++e) {
      // Strands 12, 13, 14 are topologically inactive and must be filtered out
      CHECK(es1.strandIdx1[e] < 12);
      CHECK(es1.strandIdx2[e] < 12);
      CHECK(es1.alpha1[e] > 0.0);
      CHECK(es1.alpha1[e] < 1.0);
      CHECK(es1.alpha2[e] > 0.0);
      CHECK(es1.alpha2[e] < 1.0);
      if (es1.strandIdx1[e] == es1.strandIdx2[e]) {
        const double contourDiff =
          std::abs(static_cast<double>(es1.beadIdx1[e]) -
                   static_cast<double>(es1.beadIdx2[e]));
        CHECK(contourDiff >= sameStrandCutoff);
      }

      Eigen::Vector3d p1 =
        es1.position1.segment<3>(3 * static_cast<Eigen::Index>(e));
      Eigen::Vector3d p2 =
        es1.position2.segment<3>(3 * static_cast<Eigen::Index>(e));
      Eigen::Vector3d diff = p2 - p1;
      box.handlePBC(diff);
      CHECK(diff.norm() >= lowerCutoff - 1e-9);
      CHECK(diff.norm() <= upperCutoff + 1e-9);
    }

    // Conversion to AtomPairEntanglements
    pt::AtomPairEntanglements atomPairs = es1.toAtomPairEntanglements(cu);
    CHECK(atomPairs.pairsOfAtoms.size() == es1.size());
    for (const std::pair<size_t, size_t>& pair : atomPairs.pairsOfAtoms) {
      CHECK(pair.first != pair.second);
      CHECK(atomPairs.pairOfAtom[pair.first - 1] >= 0);
      CHECK(atomPairs.pairOfAtom[pair.second - 1] >= 0);
      CHECK(atomPairs.pairOfAtom[pair.first - 1] ==
            atomPairs.pairOfAtom[pair.second - 1]);
    }
  }

  SECTION(
    "Purely soluble/dangling network yields 0 entanglements when filtered")
  {
    pylimer_tools::sim::mehp::CrosslinkerUniverse solubleCu;
    solubleCu.xlinkTypes = { 2, 2 };
    solubleCu.xlinkX = { 5., 7. };
    solubleCu.xlinkY = { 5., 7. };
    solubleCu.xlinkZ = { 5., 7. };
    solubleCu.xlinkChainId = { -1, -1 };
    solubleCu.strandsOfXlink = { { 0, 1 }, { 0 } };
    solubleCu.strandFrom = { 0, 0, -1 };
    solubleCu.strandTo = { 1, -1, -1 };
    solubleCu.beadsInStrand = { 20, 20, 20 };
    solubleCu.strandBeadType = { 1, 1, 1 };
    solubleCu.beadDistanceInStrand = { 1., 1., 1. };
    solubleCu.meanSquaredBeadDistanceInStrand = { 1., 1., 1. };

    pt::StrandPairEntanglements filtered =
      pt::randomlyFindEntanglementsOnDemand(
        box, solubleCu, 15, 4.0, 0.0, 0, 2.0, "seed_sol", true);
    CHECK(filtered.size() == 0);

    pt::StrandPairEntanglements unfiltered =
      pt::randomlyFindEntanglementsOnDemand(
        box, solubleCu, 15, 4.0, 0.0, 5, 2.0, "seed_sol", false);
    CHECK(unfiltered.size() >= 5);
    for (size_t e = 0; e < unfiltered.size(); ++e) {
      for (const int side : { 0, 1 }) {
        const size_t s =
          (side == 0) ? unfiltered.strandIdx1[e] : unfiltered.strandIdx2[e];
        const size_t k =
          (side == 0) ? unfiltered.beadIdx1[e] : unfiltered.beadIdx2[e];
        const double alpha =
          (side == 0) ? unfiltered.alpha1[e] : unfiltered.alpha2[e];
        const int nBeads = solubleCu.beadsInStrand[s];
        if (s == 0) {
          // Crosslinked strand: all nBeads beads are internal, nBonds = nBeads
          // + 1
          CHECK(k < static_cast<size_t>(nBeads));
          CHECK_THAT(
            alpha,
            Catch::Matchers::WithinAbs(static_cast<double>(k + 1) /
                                         static_cast<double>(nBeads + 1),
                                       1e-12));
        } else if (s == 1) {
          // Dangling strand: last bead (nBeads - 1) is degree-1 end, nBonds =
          // nBeads
          CHECK(k + 1 < static_cast<size_t>(nBeads));
          CHECK_THAT(alpha,
                     Catch::Matchers::WithinAbs(static_cast<double>(k + 1) /
                                                  static_cast<double>(nBeads),
                                                1e-12));
        } else {
          // Free strand: beads 0 and nBeads - 1 are degree-1 ends, nBonds =
          // nBeads - 1
          CHECK(k >= 1);
          CHECK(k + 1 < static_cast<size_t>(nBeads));
          CHECK_THAT(
            alpha,
            Catch::Matchers::WithinAbs(
              static_cast<double>(k) / static_cast<double>(nBeads - 1), 1e-12));
        }
      }
    }
  }
}

TEST_CASE("Universe toCrosslinkerUniverse and topological leaf peeling",
          "[analysis][Universe][CrosslinkerUniverse][leaf_peeling]")
{
  pe::Universe universe(30.0, 30.0, 30.0);
  std::vector<double> xPos;
  std::vector<double> yPos;
  std::vector<double> zPos;
  std::vector<pe::AtomId> atomIds;
  std::vector<int> atomTypes;
  std::vector<int> zeroInts;
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;

  auto addAtom = [&](double x, double y, double z, int type) -> pe::AtomId {
    pe::AtomId id = static_cast<pe::AtomId>(atomIds.size() + 1);
    atomIds.push_back(id);
    atomTypes.push_back(type);
    xPos.push_back(x);
    yPos.push_back(y);
    zPos.push_back(z);
    zeroInts.push_back(0);
    return id;
  };

  auto addStrand = [&](pe::AtomId idFrom,
                       pe::AtomId idTo,
                       int nBeads,
                       const Eigen::Vector3d& pFrom,
                       const Eigen::Vector3d& pTo) {
    pe::AtomId prevId = idFrom;
    for (int b = 1; b <= nBeads; ++b) {
      const double frac =
        static_cast<double>(b) / static_cast<double>(nBeads + 1);
      Eigen::Vector3d p = pFrom + frac * (pTo - pFrom);
      pe::AtomId bId = addAtom(p.x(), p.y(), p.z(), 1);
      if (prevId > 0) {
        bondFrom.push_back(prevId);
        bondTo.push_back(bId);
      }
      prevId = bId;
    }
    if (idTo > 0 && prevId > 0) {
      bondFrom.push_back(prevId);
      bondTo.push_back(idTo);
    }
  };

  // 4 active crosslinkers (c0..c3) forming a tetrahedron (degree 3 each)
  Eigen::Vector3d p0(5., 5., 5.);
  Eigen::Vector3d p1(15., 5., 5.);
  Eigen::Vector3d p2(5., 15., 5.);
  Eigen::Vector3d p3(5., 5., 15.);

  pe::AtomId c0 = addAtom(p0.x(), p0.y(), p0.z(), 2);
  pe::AtomId c1 = addAtom(p1.x(), p1.y(), p1.z(), 2);
  pe::AtomId c2 = addAtom(p2.x(), p2.y(), p2.z(), 2);
  pe::AtomId c3 = addAtom(p3.x(), p3.y(), p3.z(), 2);

  // 6 active strands connecting c0..c3 (each with 3 intermediate beads)
  addStrand(c0, c1, 3, p0, p1);
  addStrand(c0, c2, 3, p0, p2);
  addStrand(c0, c3, 3, p0, p3);
  addStrand(c1, c2, 3, p1, p2);
  addStrand(c1, c3, 3, p1, p3);
  addStrand(c2, c3, 3, p2, p3);

  // 1 leaf crosslinker c4 (degree 1) connected only to c1
  Eigen::Vector3d p4(25., 5., 5.);
  pe::AtomId c4 = addAtom(p4.x(), p4.y(), p4.z(), 2);
  addStrand(c1, c4, 3, p1, p4);

  // 1 dangling strand connected to c2 (free end)
  Eigen::Vector3d pDangEnd(5., 25., 5.);
  addStrand(c2, -1, 3, p2, pDangEnd);

  // 1 soluble chain (both ends free)
  Eigen::Vector3d pSolStart(20., 20., 20.);
  Eigen::Vector3d pSolEnd(25., 25., 25.);
  addStrand(-1, -1, 4, pSolStart, pSolEnd);

  universe.addAtoms(
    atomIds, atomTypes, xPos, yPos, zPos, zeroInts, zeroInts, zeroInts);
  universe.addBonds(bondFrom, bondTo);

  SECTION("toCrosslinkerUniverse converts accurately")
  {
    pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      pylimer_tools::topo::toCrosslinkerUniverse(universe, 2);
    CHECK(cu.xlinkTypes.size() == 5); // c0, c1, c2, c3, c4
    CHECK(cu.strandFrom.size() >=
          8); // 6 core + 1 leaf + 1 dangling (+ soluble)
  }

  SECTION(
    "peelTopologicalLeaves and identifyActiveAtoms correctly identify 2-core")
  {
    std::vector<bool> activeAtoms =
      pylimer_tools::topo::identifyActiveAtoms(universe, 2);
    REQUIRE(activeAtoms.size() == universe.getNrOfAtoms());

    // c0..c3 are active
    CHECK(activeAtoms[static_cast<size_t>(universe.getIdxByAtomId(c0))] ==
          true);
    CHECK(activeAtoms[static_cast<size_t>(universe.getIdxByAtomId(c1))] ==
          true);
    CHECK(activeAtoms[static_cast<size_t>(universe.getIdxByAtomId(c2))] ==
          true);
    CHECK(activeAtoms[static_cast<size_t>(universe.getIdxByAtomId(c3))] ==
          true);

    // c4 is a leaf crosslinker (degree 1) -> must be inactive
    CHECK(activeAtoms[static_cast<size_t>(universe.getIdxByAtomId(c4))] ==
          false);

    // Soluble chain atoms must be inactive
    pe::AtomId solEndId = atomIds.back();
    CHECK(activeAtoms[static_cast<size_t>(universe.getIdxByAtomId(solEndId))] ==
          false);
  }

  SECTION("EntanglementFilteringMode behavior in randomlyFindEntanglements")
  {
    std::vector<bool> activeAtoms =
      pylimer_tools::topo::identifyActiveAtoms(universe, 2);

    // PRUNE_UPFRONT: all sampled atoms must be active
    pt::AtomPairEntanglements upfront = pt::randomlyFindEntanglements(
      universe,
      10,
      8.0,
      0.0,
      0,
      1.0,
      "seed_upfront",
      2,
      true,
      pt::EntanglementFilteringMode::PRUNE_UPFRONT);

    for (const std::pair<size_t, size_t>& pair : upfront.pairsOfAtoms) {
      size_t v1 = static_cast<size_t>(
        universe.getIdxByAtomId(static_cast<pe::AtomId>(pair.first)));
      size_t v2 = static_cast<size_t>(
        universe.getIdxByAtomId(static_cast<pe::AtomId>(pair.second)));
      CHECK(activeAtoms[v1] == true);
      CHECK(activeAtoms[v2] == true);
    }

    SECTION("parseEntanglementFilteringMode parses valid modes")
    {
      std::string modeStr;
      pt::EntanglementFilteringMode expectedMode =
        pt::EntanglementFilteringMode::NONE;
      std::tie(modeStr, expectedMode) =
        GENERATE(table<std::string, pt::EntanglementFilteringMode>({
          { "NONE", pt::EntanglementFilteringMode::NONE },
          { "Omit_Inactive", pt::EntanglementFilteringMode::OMIT_INACTIVE },
          { "PRUNE_UPFRONT", pt::EntanglementFilteringMode::PRUNE_UPFRONT },
        }));
      CAPTURE(modeStr);
      CHECK(pt::parseEntanglementFilteringMode(modeStr) == expectedMode);
    }
    CHECK_THROWS_AS(pt::parseEntanglementFilteringMode("invalid_mode"),
                    std::invalid_argument);
    CHECK_THROWS_AS(pt::parseEntanglementFilteringMode("n\xC3\xB6ne"),
                    std::invalid_argument);

    // NONE: allows inactive/dangling atoms to be sampled
    pt::AtomPairEntanglements none =
      pt::randomlyFindEntanglements(universe,
                                    15,
                                    8.0,
                                    0.0,
                                    0,
                                    1.0,
                                    "seed_none",
                                    2,
                                    true,
                                    pt::EntanglementFilteringMode::NONE);
    CHECK(none.pairsOfAtoms.size() > 0);
  }
}

TEST_CASE("Entanglement Detector respects distance cut-off",
          "[analysis][EntanglementDetector][long]")
{
  const std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  const std::string file =
    GENERATE("3d-diamond-lattice_10x10x10_a_3_d_0.85_imperfect.structure.out",
             "crosslinked_M10000_N39_p_0.9.out",
             "crosslinked_p_0.98_melt_100_a_38_50_xlinks_v_22.structure.out-"
             "equilibration_do_crosslink.structure.out",
             "xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out");

  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  const std::string inputFile = suspectedPath + "/structure/" + file;
  if (!std::filesystem::exists(inputFile)) {
    WARN("File not found: " << inputFile);
    return;
  }

  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  const bool filtered = GENERATE(true, false);
  const double lowerCutoff = GENERATE(0., 1.);
  const double upperCutoff = GENERATE(2., 5.);
  const double sameStrandCutoff = GENERATE(-1., 2., 5.);
  CAPTURE(file, filtered, lowerCutoff, upperCutoff, sameStrandCutoff);

  const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglementsV2(
        universe,
        0.1 * universe.getNrOfAtoms(),
        upperCutoff,
        lowerCutoff,
        0,
        sameStrandCutoff,
        "",
        2,
        true,
        filtered);

  CHECK(entanglements.pairsOfAtoms.size() >= 0.05 * universe.getNrOfAtoms());
  CHECK(entanglements.pairsOfAtoms.size() <= 0.11 * universe.getNrOfAtoms());

  for (const std::pair<size_t, size_t>& pair : entanglements.pairsOfAtoms) {
    pe::Atom a1 = universe.getAtom(pair.first);
    pe::Atom a2 = universe.getAtom(pair.second);
    CHECK(a1.distanceTo(a2, universe.getBox()) <= upperCutoff);
    CHECK(a1.distanceTo(a2, universe.getBox()) >= lowerCutoff);
  }
}

TEST_CASE("randomlyFindEntanglementsV2 works in fast test",
          "[EntanglementDetector][topo]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/melt_83_a_100.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  pe::UniverseSequence universeSequence;
  universeSequence.setDataFileAtomStyle(
    { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
  universeSequence.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSequence.atIndex(0);

  const bool filter = GENERATE(false, true);
  const double upperCutoff = GENERATE(2.0, 3.0, 5.0);
  const double sameStrandCutoff = GENERATE(-1.0, 2.0);
  CAPTURE(filter, upperCutoff, sameStrandCutoff);

  const pt::AtomPairEntanglements ents =
    pt::randomlyFindEntanglementsV2(universe,
                                    10,
                                    upperCutoff,
                                    0.0,
                                    0,
                                    sameStrandCutoff,
                                    "v2_seed",
                                    2,
                                    true,
                                    filter);
  CHECK(ents.pairsOfAtoms.size() <= 10);
  for (const std::pair<size_t, size_t>& pair : ents.pairsOfAtoms) {
    const double dist =
      universe.getAtom(pair.first)
        .distanceTo(universe.getAtom(pair.second), universe.getBox());
    CHECK(dist <= upperCutoff);
  }
}

namespace {
pe::Universe
buildLoopTestUniverse(
  const pe::Box& box,
  const std::vector<std::tuple<int, double, double, double>>& atoms,
  const std::vector<std::pair<pe::AtomId, pe::AtomId>>& bonds)
{
  pe::Universe u(box);
  const size_t n = atoms.size();
  std::vector<pe::AtomId> ids;
  std::vector<int> types;
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<double> zs;
  std::vector<int> zeros(n, 0);
  ids.reserve(n);
  types.reserve(n);
  xs.reserve(n);
  ys.reserve(n);
  zs.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    ids.push_back(static_cast<pe::AtomId>(i + 1));
    types.push_back(std::get<0>(atoms[i]));
    xs.push_back(std::get<1>(atoms[i]));
    ys.push_back(std::get<2>(atoms[i]));
    zs.push_back(std::get<3>(atoms[i]));
  }
  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
  std::vector<pe::AtomId> fromIds;
  std::vector<pe::AtomId> toIds;
  fromIds.reserve(bonds.size());
  toIds.reserve(bonds.size());
  for (const std::pair<pe::AtomId, pe::AtomId>& b : bonds) {
    fromIds.push_back(b.first);
    toIds.push_back(b.second);
  }
  u.addBonds(fromIds, toIds);
  return u;
}

void
addClosedPolygonLoop(
  std::vector<std::tuple<int, double, double, double>>& atoms,
  std::vector<std::pair<pe::AtomId, pe::AtomId>>& bonds,
  const int firstAtomType,
  const std::vector<Eigen::Vector3d>& pts)
{
  const pe::AtomId baseId = static_cast<pe::AtomId>(atoms.size() + 1);
  for (size_t i = 0; i < pts.size(); ++i) {
    const int t = (i == 0) ? firstAtomType : 1;
    atoms.emplace_back(t, pts[i].x(), pts[i].y(), pts[i].z());
    const pe::AtomId curId = baseId + static_cast<pe::AtomId>(i);
    const pe::AtomId nextId =
      baseId + static_cast<pe::AtomId>((i + 1) % pts.size());
    bonds.emplace_back(curId, nextId);
  }
}
} // namespace

TEST_CASE("detectLoopEntanglements handles edge cases and topological links",
          "[analysis][EntanglementDetector][LoopEntanglements]")
{
  SECTION("Validation throws and LoopCycleMode string conversion")
  {
    const pe::Universe emptyU(10.0, 10.0, 10.0);
    CHECK_THROWS_AS(pt::detectLoopEntanglements(emptyU, 2, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(pt::detectLoopEntanglements(emptyU, 2, 4, 0.0),
                    std::invalid_argument);
    CHECK_THROWS_AS(pt::detectLoopEntanglements(
                      emptyU, 2, 4, std::numeric_limits<double>::quiet_NaN()),
                    std::invalid_argument);
    CHECK_THROWS_AS(pt::detectLoopEntanglements(emptyU, 2, 4, -1.0, -0.5),
                    std::invalid_argument);

    CHECK(pt::parseLoopCycleMode("minimum_cycle_basis") ==
          pt::LoopCycleMode::MINIMUM_CYCLE_BASIS);
    CHECK(pt::parseLoopCycleMode("MCB") ==
          pt::LoopCycleMode::MINIMUM_CYCLE_BASIS);
    CHECK(pt::parseLoopCycleMode("minimal_per_strand") ==
          pt::LoopCycleMode::MINIMAL_PER_STRAND);
    CHECK(pt::parseLoopCycleMode("per_strand") ==
          pt::LoopCycleMode::MINIMAL_PER_STRAND);
    CHECK_THROWS_AS(pt::parseLoopCycleMode("unknown"), std::invalid_argument);
    CHECK(pt::to_string(pt::LoopCycleMode::MINIMUM_CYCLE_BASIS) ==
          "minimum_cycle_basis");
    CHECK(pt::to_string(pt::LoopCycleMode::MINIMAL_PER_STRAND) ==
          "minimal_per_strand");
  }

  SECTION("Empty, crosslinker-only, dangling, and free linear chains give 0")
  {
    const pe::Universe emptyU(10.0, 10.0, 10.0);
    const pt::LoopEntanglementResult rEmpty =
      pt::detectLoopEntanglements(emptyU);
    CHECK(rEmpty.size() == 0);
    CHECK(rEmpty.nrOfCycles == 0);

    // Dangling star + free linear chain (no cycles at all)
    const pe::Universe treeU = buildLoopTestUniverse(
      pe::Box(20.0, 20.0, 20.0),
      { { 2, 5.0, 5.0, 5.0 },
        { 1, 6.0, 5.0, 5.0 },
        { 1, 7.0, 5.0, 5.0 },
        { 1, 5.0, 6.0, 5.0 },
        { 1, 10.0, 10.0, 10.0 },
        { 1, 11.0, 10.0, 10.0 },
        { 1, 12.0, 10.0, 10.0 } },
      { { 1, 2 }, { 2, 3 }, { 1, 4 }, { 5, 6 }, { 6, 7 } });
    const pt::LoopEntanglementResult rTree = pt::detectLoopEntanglements(treeU);
    CHECK(rTree.size() == 0);
    CHECK(rTree.nrOfCycles == 0);
  }

  SECTION("Hopf-linked primary loops are detected cleanly")
  {
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    // Loop A in z = 10 plane: crosslinker at (8,10,10)
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(8.0, 10.0, 10.0),
                           Eigen::Vector3d(10.0, 8.0, 10.0),
                           Eigen::Vector3d(12.0, 10.0, 10.0),
                           Eigen::Vector3d(10.0, 12.0, 10.0) });
    // Loop B in y = 10 plane linked through Loop A at x = 10
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(14.0, 10.0, 10.0),
                           Eigen::Vector3d(12.0, 10.0, 12.0),
                           Eigen::Vector3d(10.0, 10.0, 12.0),
                           Eigen::Vector3d(10.0, 10.0, 8.0),
                           Eigen::Vector3d(12.0, 10.0, 8.0) });
    const pe::Universe u =
      buildLoopTestUniverse(pe::Box(25.0, 25.0, 25.0), atoms, bonds);

    const pt::LoopEntanglementResult res = pt::detectLoopEntanglements(u, 2, 6);
    CHECK(res.nrOfCycles == 2);
    CHECK(res.nrOfLinkedCyclePairs == 1);
    REQUIRE(res.size() == 1);
    CHECK(std::abs(res.linkingNumbers[0]) == 1);
    const std::pair<size_t, size_t> pair =
      res.atomPairEntanglements.pairsOfAtoms[0];
    CHECK(pair.first != pair.second);
    // Must pick interior degree-2 beads, not the crosslinkers (1 and 5)
    CHECK(pair.first != 1);
    CHECK(pair.first != 5);
    CHECK(pair.second != 1);
    CHECK(pair.second != 5);
    const size_t v1 = static_cast<size_t>(
      u.getIdxByAtomId(static_cast<pe::AtomId>(pair.first)));
    const size_t v2 = static_cast<size_t>(
      u.getIdxByAtomId(static_cast<pe::AtomId>(pair.second)));
    CHECK(res.atomPairEntanglements.pairOfAtom[v1] == 0);
    CHECK(res.atomPairEntanglements.pairOfAtom[v2] == 0);
  }

  SECTION("Reverse-wrapped poke with zero net linking number yields 0")
  {
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    // Loop A in z = 10 plane centered at (10, 10, 10)
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(7.0, 10.0, 10.0),
                           Eigen::Vector3d(10.0, 7.0, 10.0),
                           Eigen::Vector3d(13.0, 10.0, 10.0),
                           Eigen::Vector3d(10.0, 13.0, 10.0) });
    // Loop B passes through z = 10 twice inside Loop A (once upward at x=9.5,
    // once downward at x=10.5), closing strictly inside the z > 10 halfspace
    // below -> net Lk = 0
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(10.0, 10.0, 14.0),
                           Eigen::Vector3d(10.5, 10.0, 11.5),
                           Eigen::Vector3d(10.5, 10.0, 8.5),
                           Eigen::Vector3d(9.5, 10.0, 8.5),
                           Eigen::Vector3d(9.5, 10.0, 11.5) });
    const pe::Universe u =
      buildLoopTestUniverse(pe::Box(25.0, 25.0, 25.0), atoms, bonds);

    const pt::LoopEntanglementResult res = pt::detectLoopEntanglements(u, 2, 6);
    CHECK(res.nrOfCycles == 2);
    CHECK(res.nrOfUnsignedIntersections >= 2);
    CHECK(res.nrOfLinkedCyclePairs == 0);
    CHECK(res.size() == 0);
  }

  SECTION("Double-wound (2,4) torus link yields |Lk| = 2 and two distinct "
          "entanglement pairs")
  {
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    // Loop A in z = 12 plane, centered at (12, 12, 12), radius 3.5
    std::vector<Eigen::Vector3d> ptsA;
    for (int k = 0; k < 8; ++k) {
      const double ang = 2.0 * std::numbers::pi * static_cast<double>(k) / 8.0;
      ptsA.emplace_back(
        12.0 + 3.5 * std::cos(ang), 12.0 + 3.5 * std::sin(ang), 12.0);
    }
    addClosedPolygonLoop(atoms, bonds, 2, ptsA);

    // Loop B winds twice around Loop A torus cross-section (major R=3.5, minor
    // r=1.5)
    std::vector<Eigen::Vector3d> ptsB;
    const int nB = 24;
    for (int k = 0; k < nB; ++k) {
      const double t = 2.0 * std::numbers::pi * static_cast<double>(k) /
                       static_cast<double>(nB); // 1 toroidal turn
      const double p = 2.0 * t;                 // 2 poloidal turns -> Lk = +-2
      const double r = 3.5 + 1.5 * std::cos(p);
      ptsB.emplace_back(12.0 + r * std::cos(t),
                        12.0 + r * std::sin(t),
                        12.0 + 1.5 * std::sin(p));
    }
    addClosedPolygonLoop(atoms, bonds, 2, ptsB);

    const pe::Universe u =
      buildLoopTestUniverse(pe::Box(25.0, 25.0, 25.0), atoms, bonds);
    const pt::LoopEntanglementResult res = pt::detectLoopEntanglements(u, 2, 6);
    CHECK(res.nrOfCycles == 2);
    CHECK(res.nrOfLinkedCyclePairs == 1);
    REQUIRE(res.size() == 2);
    CHECK(std::abs(res.linkingNumbers[0]) == 2);
    CHECK(std::abs(res.linkingNumbers[1]) == 2);
    std::set<size_t> usedAtoms;
    for (const std::pair<size_t, size_t>& p :
         res.atomPairEntanglements.pairsOfAtoms) {
      usedAtoms.insert(p.first);
      usedAtoms.insert(p.second);
    }
    CHECK(usedAtoms.size() == 4);
  }

  SECTION("Multi-cycle duplicate suppression across shared strand crossings")
  {
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    // Two crosslinkers c1=(10, 10, 12) [id 1], c2=(14, 10, 12) [id 2]
    // joined by 3 parallel 2-bead strands forming 3 distinct 2-cycles!
    // Strand 0 passes along y=10 (top/middle arc); strands 1 and 2 bow toward
    // -y and +y in z=12 so Strand 0 + Strand 1 and Strand 0 + Strand 2 BOTH
    // enclose x=12, y=10, z=12.
    atoms.emplace_back(2, 10.0, 10.0, 12.0); // id 1 (c1)
    atoms.emplace_back(2, 14.0, 10.0, 12.0); // id 2 (c2)
    auto add2BeadStrand = [&](const std::vector<Eigen::Vector3d>& midPts) {
      pe::AtomId prev = 1;
      for (const Eigen::Vector3d& p : midPts) {
        const pe::AtomId bid = static_cast<pe::AtomId>(atoms.size() + 1);
        atoms.emplace_back(1, p.x(), p.y(), p.z());
        bonds.emplace_back(prev, bid);
        prev = bid;
      }
      bonds.emplace_back(prev, 2);
    };
    // Strand A (upper arc along z=14, y=10)
    add2BeadStrand(
      { Eigen::Vector3d(11.3, 10.0, 14.0), Eigen::Vector3d(12.7, 10.0, 14.0) });
    // Strand B (lower-left arc along z=10, y=9)
    add2BeadStrand(
      { Eigen::Vector3d(11.3, 9.0, 10.0), Eigen::Vector3d(12.7, 9.0, 10.0) });
    // Strand C (lower-right arc along z=10, y=11)
    add2BeadStrand(
      { Eigen::Vector3d(11.3, 11.0, 10.0), Eigen::Vector3d(12.7, 11.0, 10.0) });

    // Primary loop linked ONLY around Strand A at (12.0, 10.0, 14.0)
    // Inside loop spans y in [9.5, 10.5] and z in [13.0, 15.0] -> does NOT
    // touch B or C!
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(12.0, 10.0, 16.0),
                           Eigen::Vector3d(12.0, 9.5, 14.5),
                           Eigen::Vector3d(12.0, 9.5, 12.8),
                           Eigen::Vector3d(12.0, 10.5, 12.8),
                           Eigen::Vector3d(12.0, 10.5, 14.5) });

    const pe::Universe u =
      buildLoopTestUniverse(pe::Box(25.0, 25.0, 25.0), atoms, bonds);

    const pt::LoopEntanglementResult resPerStrand = pt::detectLoopEntanglements(
      u, 2, 6, -1.0, 3.0, pt::LoopCycleMode::MINIMAL_PER_STRAND);
    // Both cycle {A, B} and {A, C} link with the primary loop (so >= 2 linked
    // cycle pairs before deduplication), yet they represent ONE physical hook!
    CHECK(resPerStrand.nrOfLinkedCyclePairs >= 2);
    CHECK(resPerStrand.size() == 1);

    const pt::LoopEntanglementResult resMcb = pt::detectLoopEntanglements(
      u, 2, 6, -1.0, 3.0, pt::LoopCycleMode::MINIMUM_CYCLE_BASIS);
    CHECK(resMcb.size() == 1);
  }

  SECTION("A cycle found from each of its strands is counted once")
  {
    // three crosslinkers, joined by three one-bead strands to one triangle
    const pe::Universe triangle = buildLoopTestUniverse(
      pe::Box(25.0, 25.0, 25.0),
      { { 2, 10.0, 10.0, 10.0 },
        { 2, 12.0, 10.0, 10.0 },
        { 2, 11.0, 12.0, 10.0 },
        { 1, 11.0, 9.9, 10.0 },
        { 1, 11.6, 11.1, 10.0 },
        { 1, 10.4, 11.1, 10.0 } },
      { { 1, 4 }, { 4, 2 }, { 2, 5 }, { 5, 3 }, { 3, 6 }, { 6, 1 } });
    const pt::LoopCycleMode mode =
      GENERATE(pt::LoopCycleMode::MINIMAL_PER_STRAND,
               pt::LoopCycleMode::MINIMUM_CYCLE_BASIS);
    CAPTURE(pt::to_string(mode));
    CHECK(
      pt::detectLoopEntanglements(triangle, 2, 6, -1.0, 3.0, mode).nrOfCycles ==
      1);
  }

  SECTION("PBC-straddling Hopf link (orthorhombic & triclinic) and upperCutoff")
  {
    // Loop A straddles x=10 boundary (at x=8.5, 10.0->0.0, 1.5), centered near
    // (0, 5, 5) Loop B straddles x=10 / y=5 in a perpendicular plane linking
    // Loop A
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(8.5, 5.0, 5.0),
                           Eigen::Vector3d(0.0, 3.5, 5.0),
                           Eigen::Vector3d(1.5, 5.0, 5.0),
                           Eigen::Vector3d(0.0, 6.5, 5.0) });
    addClosedPolygonLoop(atoms,
                         bonds,
                         2,
                         { Eigen::Vector3d(3.0, 5.0, 5.0),
                           Eigen::Vector3d(1.5, 5.0, 6.5),
                           Eigen::Vector3d(0.0, 5.0, 6.5),
                           Eigen::Vector3d(0.0, 5.0, 3.5),
                           Eigen::Vector3d(1.5, 5.0, 3.5) });

    const pe::Universe uOrtho =
      buildLoopTestUniverse(pe::Box(10.0, 10.0, 10.0), atoms, bonds);
    const pt::LoopEntanglementResult rOrtho =
      pt::detectLoopEntanglements(uOrtho, 2, 6);
    CHECK(rOrtho.nrOfCycles == 2);
    CHECK(rOrtho.size() == 1);
    CHECK(std::abs(rOrtho.linkingNumbers[0]) == 1);

    // Distance cutoff smaller than closest bead pair distance -> 0, larger -> 1
    const pt::LoopEntanglementResult rTight =
      pt::detectLoopEntanglements(uOrtho, 2, 6, 0.25);
    CHECK(rTight.size() == 0);
    const pt::LoopEntanglementResult rLoose =
      pt::detectLoopEntanglements(uOrtho, 2, 6, 5.0);
    CHECK(rLoose.size() == 1);

    // Triclinic sheared box
    const pe::Box triclinic(0.0, 12.0, 0.0, 12.0, 0.0, 12.0, 2.0, 1.0, -1.5);
    const pe::Universe uTri = buildLoopTestUniverse(triclinic, atoms, bonds);
    const pt::LoopEntanglementResult rTri =
      pt::detectLoopEntanglements(uTri, 2, 6);
    CHECK(rTri.size() == 1);
  }

  SECTION("Crosslinker-less solvent rings respect EntanglementFilteringMode")
  {
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    // Two pure atom-type-1 Hopf-linked rings (no crosslinkers)
    addClosedPolygonLoop(atoms,
                         bonds,
                         1,
                         { Eigen::Vector3d(8.0, 10.0, 10.0),
                           Eigen::Vector3d(10.0, 8.0, 10.0),
                           Eigen::Vector3d(12.0, 10.0, 10.0),
                           Eigen::Vector3d(10.0, 12.0, 10.0) });
    addClosedPolygonLoop(atoms,
                         bonds,
                         1,
                         { Eigen::Vector3d(14.0, 10.0, 10.0),
                           Eigen::Vector3d(12.0, 10.0, 12.0),
                           Eigen::Vector3d(10.0, 10.0, 12.0),
                           Eigen::Vector3d(10.0, 10.0, 8.0),
                           Eigen::Vector3d(12.0, 10.0, 8.0) });
    const pe::Universe uRings =
      buildLoopTestUniverse(pe::Box(25.0, 25.0, 25.0), atoms, bonds);

    const pt::LoopEntanglementResult rOmit =
      pt::detectLoopEntanglements(uRings,
                                  2,
                                  6,
                                  -1.0,
                                  3.0,
                                  pt::LoopCycleMode::MINIMUM_CYCLE_BASIS,
                                  pt::EntanglementFilteringMode::OMIT_INACTIVE);
    CHECK(rOmit.size() == 0);

    const pt::LoopEntanglementResult rKeep =
      pt::detectLoopEntanglements(uRings,
                                  2,
                                  6,
                                  -1.0,
                                  3.0,
                                  pt::LoopCycleMode::MINIMUM_CYCLE_BASIS,
                                  pt::EntanglementFilteringMode::NONE);
    CHECK(rKeep.nrOfCycles == 2);
    CHECK(rKeep.size() == 1);
  }

  SECTION("MEHPSimulator integration activates Hopf-linked primary loops")
  {
    // Build a PBC-spanning 2-crosslinker backbone along x:
    // c1 at x=2.5, c2 at x=7.5 in L=10 box, joined by two backbone chains:
    // (2.5 -> 5.0 -> 7.5) and (7.5 -> 0.0 -> 2.5).
    // Plus c1 has a local primary loop extending to x=6.0 in z=5 plane,
    // and c2 has a local primary loop extending to x=4.0 in y=5 plane,
    // Hopf-linked around x=5.0!
    std::vector<std::tuple<int, double, double, double>> atoms;
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    // Crosslinkers 1 and 2
    atoms.emplace_back(2, 2.5, 5.0, 5.0); // id 1 (c1)
    atoms.emplace_back(2, 7.5, 5.0, 5.0); // id 2 (c2)

    // Backbone strand 1: 1 - 3 - 2
    atoms.emplace_back(1, 5.0, 5.0, 7.5); // id 3
    bonds.emplace_back(1, 3);
    bonds.emplace_back(3, 2);

    // Backbone strand 2 wrapping PBC x=10->0: 2 - 4 - 1
    atoms.emplace_back(1, 0.0, 5.0, 5.0); // id 4
    bonds.emplace_back(2, 4);
    bonds.emplace_back(4, 1);

    // Primary loop on c1 in z=5 plane: 1 -> 5 -> 6 -> 7 -> 1
    atoms.emplace_back(1, 4.5, 4.0, 5.0); // id 5
    atoms.emplace_back(1, 6.0, 5.0, 5.0); // id 6
    atoms.emplace_back(1, 4.5, 6.0, 5.0); // id 7
    bonds.emplace_back(1, 5);
    bonds.emplace_back(5, 6);
    bonds.emplace_back(6, 7);
    bonds.emplace_back(7, 1);

    // Primary loop on c2 in y=5 plane (linked through c1 loop at x=5..6):
    // 2 -> 8 -> 9 -> 10 -> 2
    atoms.emplace_back(1, 5.5, 5.0, 6.0); // id 8
    atoms.emplace_back(1, 4.0, 5.0, 5.0); // id 9
    atoms.emplace_back(1, 5.5, 5.0, 4.0); // id 10
    bonds.emplace_back(2, 8);
    bonds.emplace_back(8, 9);
    bonds.emplace_back(9, 10);
    bonds.emplace_back(10, 2);

    const pe::Universe u =
      buildLoopTestUniverse(pe::Box(10.0, 10.0, 10.0), atoms, bonds);
    const pt::LoopEntanglementResult ents =
      pt::detectLoopEntanglements(u, 2, 6);
    REQUIRE(ents.size() >= 1);

    // Without entanglements: only the 2 backbone strands remain active after
    // relaxation; local primary loops collapse to 0 length.
    pylimer_tools::sim::mehp::MEHPSimulator simPhantom(
      u,
      {},
      2,
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
      nullptr,
      false,
      false,
      false,
      false);
    simPhantom.run();
    const size_t phantomActiveSprings = simPhantom.getNrOfActiveSprings(1e-4);
    CHECK(phantomActiveSprings == 2);

    // With MERGED_LINKS from detectLoopEntanglements: linked primary loops
    // carry load!
    pylimer_tools::sim::mehp::MEHPSimulator simMerged(
      u,
      ents.atomPairEntanglements,
      2,
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
      nullptr,
      false,
      false,
      false,
      false);
    REQUIRE_NOTHROW(simMerged.validateNetwork());
    simMerged.run();
    CHECK(simMerged.getNrOfActiveSprings(1e-4) > phantomActiveSprings);

    // Also verify EntanglementMode::SPRING works seamlessly
    pylimer_tools::sim::mehp::MEHPSimulator simSpring(
      u,
      ents.atomPairEntanglements,
      2,
      pylimer_tools::sim::mehp::EntanglementMode::SPRING,
      nullptr,
      false,
      false,
      false,
      false);
    REQUIRE_NOTHROW(simSpring.validateNetwork());
    simSpring.run();
    CHECK(simSpring.getNrOfActiveSprings(1e-4) > phantomActiveSprings);
  }
}

namespace {
pylimer_tools::sim::mehp::CrosslinkerUniverse
buildSyntheticCrosslinkerUniverse(const pe::Box& box,
                                  const size_t nCrosslinks,
                                  const size_t nCrosslinkedStrands,
                                  const int beadsPerStrand,
                                  const size_t nPrimaryLoops = 0,
                                  const size_t nDangling = 0,
                                  const size_t nFree = 0)
{
  pylimer_tools::sim::mehp::CrosslinkerUniverse cu;
  cu.xlinkTypes.assign(nCrosslinks, 2);
  cu.xlinkChainId.assign(nCrosslinks, -1);
  cu.strandsOfXlink.resize(nCrosslinks);

  for (size_t c = 0; c < nCrosslinks; ++c) {
    const double fx = static_cast<double>((c * 37 + 5) % 100) / 100.0;
    const double fy = static_cast<double>((c * 53 + 11) % 100) / 100.0;
    const double fz = static_cast<double>((c * 71 + 19) % 100) / 100.0;
    const Eigen::Vector3d pos = box.fromFractional(Eigen::Vector3d(fx, fy, fz));
    cu.xlinkX.push_back(pos.x());
    cu.xlinkY.push_back(pos.y());
    cu.xlinkZ.push_back(pos.z());
  }

  const auto appendStrand = [&](const long int from, const long int to) {
    const size_t sIdx = cu.strandFrom.size();
    cu.strandFrom.push_back(from);
    cu.strandTo.push_back(to);
    cu.beadsInStrand.push_back(beadsPerStrand);
    cu.strandBeadType.push_back(1);
    cu.beadDistanceInStrand.push_back(0.96);
    cu.meanSquaredBeadDistanceInStrand.push_back(1.0);
    cu.strandSeeds.push_back(10000ULL + static_cast<uint64_t>(sIdx) * 7919ULL);
    if (from >= 0) {
      cu.strandsOfXlink[static_cast<size_t>(from)].push_back(
        static_cast<long int>(sIdx));
    }
    if (to >= 0 && to != from) {
      cu.strandsOfXlink[static_cast<size_t>(to)].push_back(
        static_cast<long int>(sIdx));
    }
  };

  for (size_t s = 0; s < nCrosslinkedStrands; ++s) {
    const long int from = static_cast<long int>(s % nCrosslinks);
    const long int to =
      static_cast<long int>((s + 1 + (s / nCrosslinks)) % nCrosslinks);
    appendStrand(from, (to == from) ? ((from + 1) % nCrosslinks) : to);
  }
  for (size_t s = 0; s < nPrimaryLoops; ++s) {
    const long int x = static_cast<long int>(s % nCrosslinks);
    appendStrand(x, x);
  }
  for (size_t s = 0; s < nDangling; ++s) {
    const long int x = static_cast<long int>(s % nCrosslinks);
    appendStrand(x, -1);
  }
  for (size_t s = 0; s < nFree; ++s) {
    appendStrand(-1, -1);
  }
  return cu;
}

void
verifyEntanglementInvariants(
  const pe::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
  const pt::StrandPairEntanglements& es,
  const double lowerCutoff,
  const double upperCutoff,
  const double sameStrandCutoff)
{
  std::set<std::pair<size_t, size_t>> usedBeads;
  for (size_t e = 0; e < es.size(); ++e) {
    const size_t s1 = es.strandIdx1[e];
    const size_t s2 = es.strandIdx2[e];
    const size_t k1 = es.beadIdx1[e];
    const size_t k2 = es.beadIdx2[e];

    CHECK(usedBeads.insert({ s1, k1 }).second);
    CHECK(usedBeads.insert({ s2, k2 }).second);

    if (s1 == s2 && sameStrandCutoff > 0.0) {
      double bondDist =
        std::abs(static_cast<double>(k1) - static_cast<double>(k2));
      const long int from = cu.strandFrom[s1];
      const long int to = cu.strandTo[s1];
      if (from >= 0 && from == to) {
        const int nBonds = std::max(1, cu.beadsInStrand[s1] + 1);
        bondDist = std::min(bondDist, static_cast<double>(nBonds) - bondDist);
      }
      CHECK(bondDist >= sameStrandCutoff);
    }

    const Eigen::Vector3d p1 =
      es.position1.segment<3>(3 * static_cast<Eigen::Index>(e));
    const Eigen::Vector3d p2 =
      es.position2.segment<3>(3 * static_cast<Eigen::Index>(e));
    const Eigen::Vector3d rawDelta = p2 - p1;
    Eigen::Vector3d pbcDelta = rawDelta;
    box.handlePBC(pbcDelta);
    CHECK((rawDelta - pbcDelta).norm() < 1e-10);
    const double dist = pbcDelta.norm();
    CHECK(dist >= lowerCutoff - 1e-12);
    CHECK(dist <= upperCutoff + 1e-12);

    Eigen::Vector3d expectedMid = p1 + 0.5 * pbcDelta;
    box.wrapPosition(expectedMid);
    const Eigen::Vector3d actualMid(es.x[static_cast<Eigen::Index>(e)],
                                    es.y[static_cast<Eigen::Index>(e)],
                                    es.z[static_cast<Eigen::Index>(e)]);
    CHECK((actualMid - expectedMid).norm() < 1e-12);
  }
}

template<typename Container>
double
computeChiSquared(const Container& counts, const double expected)
{
  double chi2 = 0.0;
  for (const size_t c : counts) {
    const double diff = static_cast<double>(c) - expected;
    chi2 += (diff * diff) / expected;
  }
  return chi2;
}

double
computeTwoSampleChiSquared(const std::vector<size_t>& countsA,
                           const std::vector<size_t>& countsB)
{
  REQUIRE(countsA.size() == countsB.size());
  double chi2 = 0.0;
  for (size_t i = 0; i < countsA.size(); ++i) {
    const double sum = static_cast<double>(countsA[i] + countsB[i]);
    if (sum > 0.0) {
      const double diff =
        static_cast<double>(countsA[i]) - static_cast<double>(countsB[i]);
      chi2 += (diff * diff) / sum;
    }
  }
  return chi2;
}

pylimer_tools::sim::mehp::CrosslinkerUniverse
buildLatticeCrosslinkerUniverse(const pe::Box& box,
                                const size_t gridSize,
                                const int beadsPerStrand,
                                const uint64_t seed)
{
  const size_t nCrosslinks = gridSize * gridSize * gridSize;
  pylimer_tools::sim::mehp::CrosslinkerUniverse cu;
  cu.xlinkTypes.assign(nCrosslinks, 2);
  cu.xlinkChainId.assign(nCrosslinks, -1);
  cu.strandsOfXlink.resize(nCrosslinks);

  const auto nodeIdx =
    [gridSize](const size_t ix, const size_t iy, const size_t iz) -> size_t {
    return (ix * gridSize + iy) * gridSize + iz;
  };

  for (size_t ix = 0; ix < gridSize; ++ix) {
    for (size_t iy = 0; iy < gridSize; ++iy) {
      for (size_t iz = 0; iz < gridSize; ++iz) {
        const Eigen::Vector3d frac(
          (static_cast<double>(ix) + 0.5) / static_cast<double>(gridSize),
          (static_cast<double>(iy) + 0.5) / static_cast<double>(gridSize),
          (static_cast<double>(iz) + 0.5) / static_cast<double>(gridSize));
        const Eigen::Vector3d pos = box.fromFractional(frac);
        cu.xlinkX.push_back(pos.x());
        cu.xlinkY.push_back(pos.y());
        cu.xlinkZ.push_back(pos.z());
      }
    }
  }

  pu::Xoshiro256StarStar rng(seed);
  const auto addLatticeStrand = [&](const size_t fromIdx, const size_t toIdx) {
    const size_t sIdx = cu.strandFrom.size();
    const long int from = static_cast<long int>(fromIdx);
    const long int to = static_cast<long int>(toIdx);
    cu.strandFrom.push_back(from);
    cu.strandTo.push_back(to);
    cu.beadsInStrand.push_back(beadsPerStrand);
    cu.strandBeadType.push_back(1);
    cu.beadDistanceInStrand.push_back(0.96);
    cu.meanSquaredBeadDistanceInStrand.push_back(1.0);
    cu.strandSeeds.push_back(rng.next());
    cu.strandsOfXlink[fromIdx].push_back(static_cast<long int>(sIdx));
    if (toIdx != fromIdx) {
      cu.strandsOfXlink[toIdx].push_back(static_cast<long int>(sIdx));
    }
  };

  for (size_t ix = 0; ix < gridSize; ++ix) {
    for (size_t iy = 0; iy < gridSize; ++iy) {
      for (size_t iz = 0; iz < gridSize; ++iz) {
        const size_t fromIdx = nodeIdx(ix, iy, iz);
        addLatticeStrand(fromIdx, nodeIdx((ix + 1) % gridSize, iy, iz));
        addLatticeStrand(fromIdx, nodeIdx(ix, (iy + 1) % gridSize, iz));
        addLatticeStrand(fromIdx, nodeIdx(ix, iy, (iz + 1) % gridSize));
      }
    }
  }
  return cu;
}

void
assertExhaustedMatchesBruteForce(
  const pe::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
  const double upperCutoff,
  const double lowerCutoff,
  const double sameStrandCutoff)
{
  size_t totalAtoms = cu.xlinkX.size();
  for (const int nBeads : cu.beadsInStrand) {
    totalAtoms += static_cast<size_t>(std::max(0, nBeads));
  }
  const size_t maxRequest = (totalAtoms / 2) - 1;

  // Empty seed uses cu.strandSeeds deterministically so we can match exact
  // bead coordinates via sampleStrandBeadsOnDemand.
  const pt::StrandPairEntanglements es =
    pt::randomlyFindEntanglementsOnDemand(box,
                                          cu,
                                          maxRequest,
                                          upperCutoff,
                                          lowerCutoff,
                                          0,
                                          sameStrandCutoff,
                                          "",
                                          pt::EntanglementFilteringMode::NONE,
                                          0);
  REQUIRE(es.size() > 0);
  verifyEntanglementInvariants(
    box, cu, es, lowerCutoff, upperCutoff, sameStrandCutoff);

  // Generate all bead coordinates and compare against brute force
  const size_t nStrands = cu.beadsInStrand.size();
  std::vector<Eigen::VectorXd> allCoords(nStrands);
  std::vector<std::vector<bool>> isPaired(nStrands);
  for (size_t s = 0; s < nStrands; ++s) {
    allCoords[s] =
      pt::sampleStrandBeadsOnDemand(box, cu, s, cu.strandSeeds[s], 0);
    isPaired[s].assign(static_cast<size_t>(cu.beadsInStrand[s]), false);
  }

  for (size_t e = 0; e < es.size(); ++e) {
    const size_t s1 = es.strandIdx1[e];
    const size_t s2 = es.strandIdx2[e];
    const size_t k1 = es.beadIdx1[e];
    const size_t k2 = es.beadIdx2[e];
    isPaired[s1][k1] = true;
    isPaired[s2][k2] = true;

    const Eigen::Vector3d expectedPos1 =
      allCoords[s1].segment<3>(3 * static_cast<Eigen::Index>(k1));
    const Eigen::Vector3d actualPos1 =
      es.position1.segment<3>(3 * static_cast<Eigen::Index>(e));
    CHECK((actualPos1 - expectedPos1).norm() < 1e-12);

    Eigen::Vector3d expectedDelta =
      allCoords[s2].segment<3>(3 * static_cast<Eigen::Index>(k2)) -
      expectedPos1;
    box.handlePBC(expectedDelta);
    const Eigen::Vector3d actualPos2 =
      es.position2.segment<3>(3 * static_cast<Eigen::Index>(e));
    CHECK((actualPos2 - (expectedPos1 + expectedDelta)).norm() < 1e-12);
  }

  if (es.size() < maxRequest) {
    struct InternalBead
    {
      size_t s;
      size_t k;
      int nBonds;
      bool isPrimaryLoop;
      Eigen::Vector3d pos;
    };
    std::vector<InternalBead> unpairedInternal;
    for (size_t s = 0; s < nStrands; ++s) {
      const int nBeads = cu.beadsInStrand[s];
      const long int from = cu.strandFrom[s];
      const long int to = cu.strandTo[s];
      const size_t firstOff = (from < 0 && to < 0) ? 1 : 0;
      const size_t endOff = (from >= 0 && to >= 0)
                              ? static_cast<size_t>(nBeads)
                              : static_cast<size_t>(std::max(0, nBeads - 1));
      const int nBonds = (from >= 0 && to >= 0)
                           ? std::max(1, nBeads + 1)
                           : ((from >= 0 || to >= 0) ? std::max(1, nBeads)
                                                     : std::max(1, nBeads - 1));
      const bool isLoop = (from >= 0 && from == to);
      for (size_t k = firstOff; k < endOff; ++k) {
        if (!isPaired[s][k]) {
          unpairedInternal.push_back(InternalBead{
            s,
            k,
            nBonds,
            isLoop,
            allCoords[s].segment<3>(3 * static_cast<Eigen::Index>(k)) });
        }
      }
    }

    // No valid pair should remain among unpaired internal beads
    for (size_t i = 0; i < unpairedInternal.size(); ++i) {
      for (size_t j = i + 1; j < unpairedInternal.size(); ++j) {
        const InternalBead& a = unpairedInternal[i];
        const InternalBead& b = unpairedInternal[j];
        if (a.s == b.s && sameStrandCutoff > 0.0) {
          double bondDist =
            std::abs(static_cast<double>(a.k) - static_cast<double>(b.k));
          if (a.isPrimaryLoop) {
            bondDist =
              std::min(bondDist, static_cast<double>(a.nBonds) - bondDist);
          }
          if (bondDist < sameStrandCutoff) {
            continue;
          }
        }
        Eigen::Vector3d d = b.pos - a.pos;
        box.handlePBC(d);
        const double dist = d.norm();
        const bool validPair = (dist <= upperCutoff && dist >= lowerCutoff);
        CHECK_FALSE(validPair);
      }
    }
  }
}
} // namespace

#ifdef OPENMP_FOUND
TEST_CASE("On-demand entanglement detector is invariant to OpenMP thread count",
          "[analysis][EntanglementDetector][on_demand][openmp]")
{
  const pe::Box box(22.0, 22.0, 22.0);
  const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
    buildSyntheticCrosslinkerUniverse(box, 60, 280, 30, 10, 10, 10);

  omp_set_num_threads(1);
  const pt::StrandPairEntanglements es1 = pt::randomlyFindEntanglementsOnDemand(
    box,
    cu,
    600,
    2.8,
    0.2,
    50,
    3.0,
    "omp_invariance_seed",
    pt::EntanglementFilteringMode::OMIT_INACTIVE,
    0);

  omp_set_num_threads(4);
  const pt::StrandPairEntanglements es4 = pt::randomlyFindEntanglementsOnDemand(
    box,
    cu,
    600,
    2.8,
    0.2,
    50,
    3.0,
    "omp_invariance_seed",
    pt::EntanglementFilteringMode::OMIT_INACTIVE,
    0);

  REQUIRE(es1.size() >= 50);
  REQUIRE(es1.size() == es4.size());
  CHECK(es1.strandIdx1 == es4.strandIdx1);
  CHECK(es1.strandIdx2 == es4.strandIdx2);
  CHECK(es1.beadIdx1 == es4.beadIdx1);
  CHECK(es1.beadIdx2 == es4.beadIdx2);
  CHECK(es1.alpha1 == es4.alpha1);
  CHECK(es1.alpha2 == es4.alpha2);
  CHECK(es1.x == es4.x);
  CHECK(es1.y == es4.y);
  CHECK(es1.z == es4.z);
  CHECK(es1.position1 == es4.position1);
  CHECK(es1.position2 == es4.position2);
}
#endif

TEST_CASE("On-demand entanglement detector handles sheared and general "
          "triclinic boxes exactly",
          "[analysis][EntanglementDetector][on_demand][triclinic]")
{
  const double lowerCutoff = 0.4;
  const double upperCutoff = 3.2;
  const double sameStrandCutoff = 3.0;

  SECTION("Simple shear box with loops, dangling, and free strands")
  {
    const pe::Box shearedBox = pe::Box(12.0, 12.0, 12.0).withSimpleShear(0.45);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildSyntheticCrosslinkerUniverse(shearedBox, 24, 40, 20, 6, 4, 4);

    const pt::StrandPairEntanglements es =
      pt::randomlyFindEntanglementsOnDemand(shearedBox,
                                            cu,
                                            150,
                                            upperCutoff,
                                            lowerCutoff,
                                            20,
                                            sameStrandCutoff,
                                            "sheared_seed_1",
                                            pt::EntanglementFilteringMode::NONE,
                                            0);
    REQUIRE(es.size() >= 20);
    verifyEntanglementInvariants(
      shearedBox, cu, es, lowerCutoff, upperCutoff, sameStrandCutoff);
  }

  SECTION("General triclinic box with negative origin and brute-force "
          "cross-check")
  {
    Eigen::Matrix3d H;
    H << 11.0, 2.2, 1.1, 0.5, 10.5, -1.8, -0.3, 0.7, 11.5;
    const pe::Box generalBox =
      pe::Box::fromCellMatrix(H, Eigen::Vector3d(-4.5, -3.0, -6.0));

    // Small system: 20 strands x 15 beads (crosslinked + loops + dangling +
    // free)
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildSyntheticCrosslinkerUniverse(generalBox, 8, 12, 15, 3, 3, 2);

    assertExhaustedMatchesBruteForce(
      generalBox, cu, upperCutoff, lowerCutoff, sameStrandCutoff);
  }
}

TEST_CASE("On-demand entanglement detector supports multi-batch near capacity "
          "and MC equilibration",
          "[analysis][EntanglementDetector][on_demand]")
{
  SECTION("Multi-batch sampling close to capacity")
  {
    const pe::Box denseBox(8.0, 8.0, 8.0);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildSyntheticCrosslinkerUniverse(denseBox, 16, 40, 20);
    // 40 * 20 = 800 internal beads + 16 crosslinks = 816 totalAtoms (< 408)
    const size_t targetNr = 390;
    const double lowerCutoff = 0.2;
    const double upperCutoff = 3.5;
    const double sameStrandCutoff = 3.0;

    const pt::StrandPairEntanglements es1 =
      pt::randomlyFindEntanglementsOnDemand(
        denseBox,
        cu,
        targetNr,
        upperCutoff,
        lowerCutoff,
        300,
        sameStrandCutoff,
        "multi_batch_seed",
        pt::EntanglementFilteringMode::PRUNE_UPFRONT,
        0);
    const pt::StrandPairEntanglements es2 =
      pt::randomlyFindEntanglementsOnDemand(
        denseBox,
        cu,
        targetNr,
        upperCutoff,
        lowerCutoff,
        300,
        sameStrandCutoff,
        "multi_batch_seed",
        pt::EntanglementFilteringMode::PRUNE_UPFRONT,
        0);

    REQUIRE(es1.size() >= 300);
    CHECK(es1.size() <= targetNr);
    REQUIRE(es1.size() == es2.size());
    CHECK(es1.strandIdx1 == es2.strandIdx1);
    CHECK(es1.strandIdx2 == es2.strandIdx2);
    CHECK(es1.beadIdx1 == es2.beadIdx1);
    CHECK(es1.beadIdx2 == es2.beadIdx2);
    CHECK(es1.position1 == es2.position1);
    CHECK(es1.position2 == es2.position2);
    verifyEntanglementInvariants(
      denseBox, cu, es1, lowerCutoff, upperCutoff, sameStrandCutoff);
  }

  SECTION("nMcSteps > 0 produces deterministic and exact bead positions")
  {
    const pe::Box box(14.0, 14.0, 14.0);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildSyntheticCrosslinkerUniverse(box, 12, 24, 18, 4, 4, 4);
    const int nMcSteps = 10;
    const double lowerCutoff = 0.1;
    const double upperCutoff = 3.5;
    const double sameStrandCutoff = 3.0;

    const pt::StrandPairEntanglements esA =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            50,
                                            upperCutoff,
                                            lowerCutoff,
                                            10,
                                            sameStrandCutoff,
                                            "mc_seed_10",
                                            pt::EntanglementFilteringMode::NONE,
                                            nMcSteps);
    const pt::StrandPairEntanglements esB =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            50,
                                            upperCutoff,
                                            lowerCutoff,
                                            10,
                                            sameStrandCutoff,
                                            "mc_seed_10",
                                            pt::EntanglementFilteringMode::NONE,
                                            nMcSteps);
    REQUIRE(esA.size() >= 10);
    REQUIRE(esA.size() == esB.size());
    CHECK(esA.strandIdx1 == esB.strandIdx1);
    CHECK(esA.strandIdx2 == esB.strandIdx2);
    CHECK(esA.beadIdx1 == esB.beadIdx1);
    CHECK(esA.beadIdx2 == esB.beadIdx2);
    CHECK(esA.position1 == esB.position1);
    CHECK(esA.position2 == esB.position2);

    // Empty seed uses cu.strandSeeds so position1 matches
    // sampleStrandBeadsOnDemand
    const pt::StrandPairEntanglements esDirect =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            50,
                                            upperCutoff,
                                            lowerCutoff,
                                            10,
                                            sameStrandCutoff,
                                            "",
                                            pt::EntanglementFilteringMode::NONE,
                                            nMcSteps);
    REQUIRE(esDirect.size() >= 10);
    verifyEntanglementInvariants(
      box, cu, esDirect, lowerCutoff, upperCutoff, sameStrandCutoff);

    for (size_t e = 0; e < esDirect.size(); ++e) {
      const size_t s1 = esDirect.strandIdx1[e];
      const size_t s2 = esDirect.strandIdx2[e];
      const size_t k1 = esDirect.beadIdx1[e];
      const size_t k2 = esDirect.beadIdx2[e];
      const Eigen::VectorXd coords1 = pt::sampleStrandBeadsOnDemand(
        box, cu, s1, cu.strandSeeds[s1], nMcSteps);
      const Eigen::VectorXd coords2 = pt::sampleStrandBeadsOnDemand(
        box, cu, s2, cu.strandSeeds[s2], nMcSteps);
      const Eigen::Vector3d expectedPos1 =
        coords1.segment<3>(3 * static_cast<Eigen::Index>(k1));
      const Eigen::Vector3d actualPos1 =
        esDirect.position1.segment<3>(3 * static_cast<Eigen::Index>(e));
      CHECK((actualPos1 - expectedPos1).norm() < 1e-12);

      Eigen::Vector3d expectedDelta =
        coords2.segment<3>(3 * static_cast<Eigen::Index>(k2)) - expectedPos1;
      box.handlePBC(expectedDelta);
      const Eigen::Vector3d actualPos2 =
        esDirect.position2.segment<3>(3 * static_cast<Eigen::Index>(e));
      CHECK((actualPos2 - (expectedPos1 + expectedDelta)).norm() < 1e-12);
    }
  }
}

TEST_CASE("On-demand entanglement sampling is spatially, contour-, and "
          "distance-homogeneous",
          "[analysis][EntanglementDetector][on_demand][homogeneity]")
{
  const auto wrapReducedFractional = [](const pe::Box& box,
                                        const Eigen::Vector3d& point) {
    const Eigen::Matrix3d& invReduced = box.getReducedInverseCellMatrix();
    const Eigen::Vector3d origin = box.getOrigin();
    Eigen::Vector3d f = invReduced * (point - origin);
    f -= f.array().floor().matrix();
    for (int d = 0; d < 3; ++d) {
      if (f[d] >= 1.0 || f[d] < 0.0) {
        f[d] = 0.0;
      }
    }
    return f;
  };

  SECTION("Cubic melt homogeneity (spatial, boundary-vs-interior, alpha, and "
          "r^3)")
  {
    pu::MCUniverseGenerator gen(28.31, 28.31, 28.31);
    gen.configNrOfMCSteps(0);
    gen.setSeed(2026);
    gen.setBeadDistance(0.969);
    gen.setMeanSquaredBeadDistance(0.969 * 0.969);
    gen.addStrands(1000, std::vector<int>(1000, 50));
    gen.addCrosslinkers(500, 4);
    gen.linkStrandsToConversion(1.0);

    const size_t nTarget = 4000;
    const double upperCutoff = 2.59;
    const double lowerCutoff = 0.5;
    const double sameStrandCutoff = 3.0;
    const pt::StrandPairEntanglements es =
      gen.sampleEntanglements(nTarget,
                              upperCutoff,
                              lowerCutoff,
                              0,
                              sameStrandCutoff,
                              "homogeneity_cubic",
                              pt::EntanglementFilteringMode::NONE);
    REQUIRE(es.size() == nTarget);
    const pe::Box& box = gen.getBox();
    verifyEntanglementInvariants(box,
                                 gen.getCrosslinkerUniverse(),
                                 es,
                                 lowerCutoff,
                                 upperCutoff,
                                 sameStrandCutoff);

    std::vector<size_t> cellCounts(27, 0);
    std::array<size_t, 3> boundaryCounts{ 0, 0, 0 };
    std::array<std::vector<size_t>, 3> axisBins{ std::vector<size_t>(10, 0),
                                                 std::vector<size_t>(10, 0),
                                                 std::vector<size_t>(10, 0) };
    std::vector<size_t> alpha1Bins(10, 0);
    std::vector<size_t> alpha2Bins(10, 0);
    std::vector<size_t> uBins(10, 0);
    double sumAlpha1 = 0.0;
    double sumAlpha2 = 0.0;
    double sumU = 0.0;
    double sumR = 0.0;

    const double rMin3 = lowerCutoff * lowerCutoff * lowerCutoff;
    const double rMax3 = upperCutoff * upperCutoff * upperCutoff;
    const double r3Span = rMax3 - rMin3;

    for (size_t e = 0; e < es.size(); ++e) {
      const Eigen::Vector3d mid(es.x[static_cast<Eigen::Index>(e)],
                                es.y[static_cast<Eigen::Index>(e)],
                                es.z[static_cast<Eigen::Index>(e)]);
      const Eigen::Vector3d f = wrapReducedFractional(box, mid);

      const size_t ix = std::min<size_t>(2, static_cast<size_t>(f[0] * 3.0));
      const size_t iy = std::min<size_t>(2, static_cast<size_t>(f[1] * 3.0));
      const size_t iz = std::min<size_t>(2, static_cast<size_t>(f[2] * 3.0));
      cellCounts[ix * 9 + iy * 3 + iz] += 1;

      for (int d = 0; d < 3; ++d) {
        if (f[d] < 0.15 || f[d] > 0.85) {
          boundaryCounts[static_cast<size_t>(d)] += 1;
        }
        const size_t bin =
          std::min<size_t>(9, static_cast<size_t>(f[d] * 10.0));
        axisBins[static_cast<size_t>(d)][bin] += 1;
      }

      const double a1 = es.alpha1[e];
      const double a2 = es.alpha2[e];
      sumAlpha1 += a1;
      sumAlpha2 += a2;
      alpha1Bins[std::min<size_t>(
        9, static_cast<size_t>(std::max(0.0, a1) * 10.0))] += 1;
      alpha2Bins[std::min<size_t>(
        9, static_cast<size_t>(std::max(0.0, a2) * 10.0))] += 1;

      Eigen::Vector3d delta =
        es.position2.segment<3>(3 * static_cast<Eigen::Index>(e)) -
        es.position1.segment<3>(3 * static_cast<Eigen::Index>(e));
      box.handlePBC(delta);
      const double r = delta.norm();
      sumR += r;
      const double u = std::clamp((r * r * r - rMin3) / r3Span, 0.0, 1.0);
      sumU += u;
      uBins[std::min<size_t>(9, static_cast<size_t>(u * 10.0))] += 1;
    }

    for (size_t d = 0; d < 3; ++d) {
      const double boundaryFrac =
        static_cast<double>(boundaryCounts[d]) / static_cast<double>(nTarget);
      CHECK_THAT(boundaryFrac, Catch::Matchers::WithinAbs(0.30, 0.05));
    }

    CHECK(computeChiSquared(alpha1Bins, static_cast<double>(nTarget) / 10.0) <
          28.0);
    CHECK(computeChiSquared(alpha2Bins, static_cast<double>(nTarget) / 10.0) <
          28.0);
    const double meanAlpha1 = sumAlpha1 / static_cast<double>(nTarget);
    const double meanAlpha2 = sumAlpha2 / static_cast<double>(nTarget);
    CHECK(meanAlpha1 >= 0.47);
    CHECK(meanAlpha1 <= 0.53);
    CHECK(meanAlpha2 >= 0.47);
    CHECK(meanAlpha2 <= 0.53);

    CHECK(uBins[9] > 300);
    const double meanU = sumU / static_cast<double>(nTarget);
    CHECK(meanU >= 0.46);
    CHECK(meanU <= 0.54);

    const double meanR = sumR / static_cast<double>(nTarget);
    const pe::Universe universe = gen.getUniverse();
    const pt::AtomPairEntanglements disc =
      pt::randomlyFindEntanglements(universe,
                                    nTarget,
                                    upperCutoff,
                                    lowerCutoff,
                                    0,
                                    sameStrandCutoff,
                                    "homogeneity_cubic_disc",
                                    2,
                                    true,
                                    pt::EntanglementFilteringMode::NONE);
    REQUIRE(disc.pairsOfAtoms.size() > 0);
    std::vector<size_t> discCellCounts(27, 0);
    std::array<std::vector<size_t>, 3> discAxisBins{ std::vector<size_t>(10, 0),
                                                     std::vector<size_t>(10, 0),
                                                     std::vector<size_t>(10,
                                                                         0) };
    double sumRDisc = 0.0;
    for (const std::pair<size_t, size_t>& pair : disc.pairsOfAtoms) {
      const Eigen::Vector3d p1 = universe.getAtom(pair.first).getCoordinates();
      Eigen::Vector3d delta =
        universe.getAtom(pair.second).getCoordinates() - p1;
      box.handlePBC(delta);
      sumRDisc += delta.norm();
      Eigen::Vector3d midDisc = p1 + 0.5 * delta;
      box.handlePBC(midDisc);
      const Eigen::Vector3d fDisc = wrapReducedFractional(box, midDisc);
      const size_t ixD =
        std::min<size_t>(2, static_cast<size_t>(fDisc[0] * 3.0));
      const size_t iyD =
        std::min<size_t>(2, static_cast<size_t>(fDisc[1] * 3.0));
      const size_t izD =
        std::min<size_t>(2, static_cast<size_t>(fDisc[2] * 3.0));
      discCellCounts[ixD * 9 + iyD * 3 + izD] += 1;
      for (int d = 0; d < 3; ++d) {
        const size_t binD =
          std::min<size_t>(9, static_cast<size_t>(fDisc[d] * 10.0));
        discAxisBins[static_cast<size_t>(d)][binD] += 1;
      }
    }
    const double meanRDisc =
      sumRDisc / static_cast<double>(disc.pairsOfAtoms.size());
    CHECK_THAT(meanR, Catch::Matchers::WithinRel(meanRDisc, 0.02));
    CHECK(computeTwoSampleChiSquared(cellCounts, discCellCounts) < 65.0);
    for (size_t d = 0; d < 3; ++d) {
      CHECK(computeTwoSampleChiSquared(axisBins[d], discAxisBins[d]) < 30.0);
    }

    // Flat-expectation spatial homogeneity on a regular 8x8x8 crosslinker
    // lattice (512 crosslinkers, 1536 strands x 30 beads)
    const pe::Box latBox(28.0, 28.0, 28.0);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse latCu =
      buildLatticeCrosslinkerUniverse(latBox, 8, 30, 202601ULL);
    const double latUpperCutoff = 2.6;
    const pt::StrandPairEntanglements esLat =
      pt::randomlyFindEntanglementsOnDemand(latBox,
                                            latCu,
                                            nTarget,
                                            latUpperCutoff,
                                            0.0,
                                            0,
                                            sameStrandCutoff,
                                            "homogeneity_cubic_lattice",
                                            pt::EntanglementFilteringMode::NONE,
                                            0);
    REQUIRE(esLat.size() == nTarget);
    verifyEntanglementInvariants(
      latBox, latCu, esLat, 0.0, latUpperCutoff, sameStrandCutoff);

    std::vector<size_t> latCellCounts(27, 0);
    std::array<std::vector<size_t>, 3> latAxisBins{ std::vector<size_t>(10, 0),
                                                    std::vector<size_t>(10, 0),
                                                    std::vector<size_t>(10,
                                                                        0) };
    for (size_t e = 0; e < esLat.size(); ++e) {
      const Eigen::Vector3d mid(esLat.x[static_cast<Eigen::Index>(e)],
                                esLat.y[static_cast<Eigen::Index>(e)],
                                esLat.z[static_cast<Eigen::Index>(e)]);
      const Eigen::Vector3d f = wrapReducedFractional(latBox, mid);
      const size_t ix = std::min<size_t>(2, static_cast<size_t>(f[0] * 3.0));
      const size_t iy = std::min<size_t>(2, static_cast<size_t>(f[1] * 3.0));
      const size_t iz = std::min<size_t>(2, static_cast<size_t>(f[2] * 3.0));
      latCellCounts[ix * 9 + iy * 3 + iz] += 1;
      for (int d = 0; d < 3; ++d) {
        const size_t bin =
          std::min<size_t>(9, static_cast<size_t>(f[d] * 10.0));
        latAxisBins[static_cast<size_t>(d)][bin] += 1;
      }
    }
    CHECK(computeChiSquared(latCellCounts,
                            static_cast<double>(nTarget) / 27.0) < 55.0);
    for (size_t d = 0; d < 3; ++d) {
      CHECK(computeChiSquared(latAxisBins[d],
                              static_cast<double>(nTarget) / 10.0) < 28.0);
    }
  }

  SECTION("Shifted-origin & sheared triclinic spatial homogeneity")
  {
    const bool useSheared = GENERATE(false, true);
    CAPTURE(useSheared);
    const pe::Box box = useSheared
                          ? pe::Box(28.0, 28.0, 28.0).withSimpleShear(0.35)
                          : pe::Box(-12.0, 16.0, -7.0, 21.0, 5.0, 33.0);

    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildLatticeCrosslinkerUniverse(box, 6, 30, 7777ULL);

    const size_t nTarget = 2500;
    const double upperCutoff = 2.8;
    const double lowerCutoff = 0.0;
    const double sameStrandCutoff = 3.0;
    const pt::StrandPairEntanglements es =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            nTarget,
                                            upperCutoff,
                                            lowerCutoff,
                                            0,
                                            sameStrandCutoff,
                                            "homogeneity_shifted_tri",
                                            pt::EntanglementFilteringMode::NONE,
                                            0);
    REQUIRE(es.size() == nTarget);
    verifyEntanglementInvariants(
      box, cu, es, lowerCutoff, upperCutoff, sameStrandCutoff);

    std::vector<size_t> octantCounts(8, 0);
    std::array<size_t, 3> boundaryCounts{ 0, 0, 0 };
    for (size_t e = 0; e < es.size(); ++e) {
      const Eigen::Vector3d mid(es.x[static_cast<Eigen::Index>(e)],
                                es.y[static_cast<Eigen::Index>(e)],
                                es.z[static_cast<Eigen::Index>(e)]);
      const Eigen::Vector3d f = wrapReducedFractional(box, mid);

      const size_t ix = (f[0] >= 0.5) ? 1 : 0;
      const size_t iy = (f[1] >= 0.5) ? 1 : 0;
      const size_t iz = (f[2] >= 0.5) ? 1 : 0;
      octantCounts[ix * 4 + iy * 2 + iz] += 1;

      for (int d = 0; d < 3; ++d) {
        if (f[d] < 0.15 || f[d] > 0.85) {
          boundaryCounts[static_cast<size_t>(d)] += 1;
        }
      }
    }

    CHECK(computeChiSquared(octantCounts, static_cast<double>(nTarget) / 8.0) <
          25.0);
    for (size_t d = 0; d < 3; ++d) {
      const double boundaryFrac =
        static_cast<double>(boundaryCounts[d]) / static_cast<double>(nTarget);
      CHECK_THAT(boundaryFrac, Catch::Matchers::WithinAbs(0.30, 0.04));
    }
  }
}

TEST_CASE("On-demand entanglement sampling respects polydisperse strand-length "
          "proportionality and zero-bead strands",
          "[analysis][EntanglementDetector][on_demand][homogeneity]")
{
  const pe::Box box(26.0, 26.0, 26.0);
  const size_t nCrosslinks = 150;
  pylimer_tools::sim::mehp::CrosslinkerUniverse cu;
  cu.xlinkTypes.assign(nCrosslinks, 2);
  cu.xlinkChainId.assign(nCrosslinks, -1);
  cu.strandsOfXlink.resize(nCrosslinks);

  pu::Xoshiro256StarStar rng(8888ULL);
  for (size_t c = 0; c < nCrosslinks; ++c) {
    const Eigen::Vector3d frac(
      rng.uniform01(), rng.uniform01(), rng.uniform01());
    const Eigen::Vector3d pos = box.fromFractional(frac);
    cu.xlinkX.push_back(pos.x());
    cu.xlinkY.push_back(pos.y());
    cu.xlinkZ.push_back(pos.z());
  }

  const auto appendStrands = [&](const size_t count, const int nBeads) {
    for (size_t i = 0; i < count; ++i) {
      const size_t sIdx = cu.strandFrom.size();
      const long int from = static_cast<long int>(sIdx % nCrosslinks);
      long int to =
        static_cast<long int>((sIdx + 1 + (sIdx / nCrosslinks)) % nCrosslinks);
      if (to == from) {
        to =
          static_cast<long int>((static_cast<size_t>(from) + 1) % nCrosslinks);
      }
      cu.strandFrom.push_back(from);
      cu.strandTo.push_back(to);
      cu.beadsInStrand.push_back(nBeads);
      cu.strandBeadType.push_back(1);
      cu.beadDistanceInStrand.push_back(0.96);
      cu.meanSquaredBeadDistanceInStrand.push_back(1.0);
      cu.strandSeeds.push_back(rng.next());
      cu.strandsOfXlink[static_cast<size_t>(from)].push_back(
        static_cast<long int>(sIdx));
      cu.strandsOfXlink[static_cast<size_t>(to)].push_back(
        static_cast<long int>(sIdx));
    }
  };

  appendStrands(200, 20);
  appendStrands(200, 80);
  appendStrands(20, 0);

  const size_t nTarget = 2000;
  const pt::StrandPairEntanglements es =
    pt::randomlyFindEntanglementsOnDemand(box,
                                          cu,
                                          nTarget,
                                          3.0,
                                          0.0,
                                          0,
                                          3.0,
                                          "polydisperse_seed",
                                          pt::EntanglementFilteringMode::NONE,
                                          0);
  REQUIRE(es.size() == nTarget);
  verifyEntanglementInvariants(box, cu, es, 0.0, 3.0, 3.0);

  size_t zeroBeadEndpoints = 0;
  size_t longStrandEndpoints = 0;
  for (size_t e = 0; e < es.size(); ++e) {
    for (const size_t s : { es.strandIdx1[e], es.strandIdx2[e] }) {
      if (s >= 400) {
        zeroBeadEndpoints += 1;
      } else if (s >= 200) {
        longStrandEndpoints += 1;
      }
    }
  }

  CHECK(zeroBeadEndpoints == 0);
  const double longFrac = static_cast<double>(longStrandEndpoints) /
                          static_cast<double>(2 * es.size());
  CHECK(longFrac >= 0.76);
  CHECK(longFrac <= 0.84);
}

TEST_CASE("On-demand bottom-K reservoir selects partners uniformly across "
          ">kTopK candidates and PBC corners",
          "[analysis][EntanglementDetector][on_demand][homogeneity]")
{
  const bool useSheared = GENERATE(false, true);
  CAPTURE(useSheared);
  const pe::Box box = useSheared
                        ? pe::Box(20.0, 20.0, 20.0).withSimpleShear(0.4)
                        : pe::Box(20.0, 20.0, 20.0);

  const double phi = (1.0 + std::sqrt(5.0)) / 2.0;
  const double scale = 1.95 / std::sqrt(1.0 + phi * phi);
  const std::array<Eigen::Vector3d, 12> vertices{
    Eigen::Vector3d(0.0, 1.0, phi) * scale,
    Eigen::Vector3d(0.0, -1.0, phi) * scale,
    Eigen::Vector3d(0.0, 1.0, -phi) * scale,
    Eigen::Vector3d(0.0, -1.0, -phi) * scale,
    Eigen::Vector3d(1.0, phi, 0.0) * scale,
    Eigen::Vector3d(-1.0, phi, 0.0) * scale,
    Eigen::Vector3d(1.0, -phi, 0.0) * scale,
    Eigen::Vector3d(-1.0, -phi, 0.0) * scale,
    Eigen::Vector3d(phi, 0.0, 1.0) * scale,
    Eigen::Vector3d(-phi, 0.0, 1.0) * scale,
    Eigen::Vector3d(phi, 0.0, -1.0) * scale,
    Eigen::Vector3d(-phi, 0.0, -1.0) * scale
  };

  constexpr size_t nStrands = 13;
  pylimer_tools::sim::mehp::CrosslinkerUniverse cu;
  cu.xlinkTypes.assign(nStrands, 2);
  cu.xlinkChainId.assign(nStrands, -1);
  cu.strandsOfXlink.resize(nStrands);

  cu.xlinkX.push_back(0.0);
  cu.xlinkY.push_back(0.0);
  cu.xlinkZ.push_back(0.0);
  for (const Eigen::Vector3d& v : vertices) {
    cu.xlinkX.push_back(v.x());
    cu.xlinkY.push_back(v.y());
    cu.xlinkZ.push_back(v.z());
  }

  for (size_t s = 0; s < nStrands; ++s) {
    const long int x = static_cast<long int>(s);
    cu.strandFrom.push_back(x);
    cu.strandTo.push_back(x);
    cu.beadsInStrand.push_back(1);
    cu.strandBeadType.push_back(1);
    cu.beadDistanceInStrand.push_back(1e-7);
    cu.meanSquaredBeadDistanceInStrand.push_back(1e-14);
    cu.strandSeeds.push_back(1000ULL + static_cast<uint64_t>(s));
    cu.strandsOfXlink[s].push_back(x);
  }

  std::vector<size_t> counts(12, 0);
  constexpr size_t nTrials = 2400;
  for (size_t trial = 0; trial < nTrials; ++trial) {
    const pt::StrandPairEntanglements es =
      pt::randomlyFindEntanglementsOnDemand(box,
                                            cu,
                                            1,
                                            2.0,
                                            0.0,
                                            1,
                                            0.0,
                                            "ico_" + std::to_string(trial),
                                            pt::EntanglementFilteringMode::NONE,
                                            0);
    REQUIRE(es.size() == 1);
    const size_t s1 = es.strandIdx1[0];
    const size_t s2 = es.strandIdx2[0];
    REQUIRE(
      ((s1 == 0 && s2 >= 1 && s2 <= 12) || (s2 == 0 && s1 >= 1 && s1 <= 12)));
    const size_t partner = (s1 == 0) ? s2 : s1;
    counts[partner - 1] += 1;
  }

  CHECK(computeChiSquared(counts, 200.0) < 32.0);
}

TEST_CASE("On-demand entanglement detector matches brute-force completeness on "
          "fast-path and small-box orthogonal regimes and all filtering modes",
          "[analysis][EntanglementDetector][on_demand]")
{
  SECTION("Orthogonal noPbcFastPath_ == true brute-force exhaustion")
  {
    const pe::Box fastBox(12.0, 12.0, 12.0);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildSyntheticCrosslinkerUniverse(fastBox, 8, 12, 15, 3, 3, 2);
    assertExhaustedMatchesBruteForce(fastBox, cu, 2.8, 0.4, 3.0);
  }

  SECTION("Small orthogonal box noPbcFastPath_ == false brute-force "
          "exhaustion & OpenMP invariance")
  {
    const pe::Box smallBox(5.5, 5.5, 5.5);
    const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
      buildSyntheticCrosslinkerUniverse(smallBox, 8, 12, 15, 3, 3, 2);
    assertExhaustedMatchesBruteForce(smallBox, cu, 2.8, 0.4, 3.0);

#ifdef OPENMP_FOUND
    omp_set_num_threads(1);
    const pt::StrandPairEntanglements es1 =
      pt::randomlyFindEntanglementsOnDemand(smallBox,
                                            cu,
                                            100,
                                            2.8,
                                            0.4,
                                            0,
                                            3.0,
                                            "small_omp_seed",
                                            pt::EntanglementFilteringMode::NONE,
                                            0);
    omp_set_num_threads(4);
    const pt::StrandPairEntanglements es4 =
      pt::randomlyFindEntanglementsOnDemand(smallBox,
                                            cu,
                                            100,
                                            2.8,
                                            0.4,
                                            0,
                                            3.0,
                                            "small_omp_seed",
                                            pt::EntanglementFilteringMode::NONE,
                                            0);
    REQUIRE(es1.size() > 0);
    REQUIRE(es1.size() == es4.size());
    CHECK(es1.strandIdx1 == es4.strandIdx1);
    CHECK(es1.strandIdx2 == es4.strandIdx2);
    CHECK(es1.beadIdx1 == es4.beadIdx1);
    CHECK(es1.beadIdx2 == es4.beadIdx2);
    CHECK(es1.alpha1 == es4.alpha1);
    CHECK(es1.alpha2 == es4.alpha2);
    CHECK(es1.x == es4.x);
    CHECK(es1.y == es4.y);
    CHECK(es1.z == es4.z);
    CHECK(es1.position1 == es4.position1);
    CHECK(es1.position2 == es4.position2);
#endif
  }

  SECTION(
    "All 3 EntanglementFilteringModes (NONE, OMIT_INACTIVE, PRUNE_UPFRONT)")
  {
    pu::MCUniverseGenerator gen(16.0, 16.0, 16.0);
    gen.configNrOfMCSteps(0);
    gen.setSeed(3033);
    gen.addStrands(300, 30);
    gen.addCrosslinkers(150, 4);
    gen.linkStrandsToConversion(0.85);
    gen.addSolventChains(20, 20);

    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
      gen.getCrosslinkerUniverse();
    const std::vector<bool> strandIsIgnored = pt::peelTopologicalLeaves(cu);

    const size_t targetNr = 400;
    const double upperCutoff = 2.6;
    const pt::StrandPairEntanglements esPrune =
      gen.sampleEntanglements(targetNr,
                              upperCutoff,
                              0.0,
                              0,
                              3.0,
                              "filt_modes",
                              pt::EntanglementFilteringMode::PRUNE_UPFRONT);
    const pt::StrandPairEntanglements esOmit =
      gen.sampleEntanglements(targetNr,
                              upperCutoff,
                              0.0,
                              0,
                              3.0,
                              "filt_modes",
                              pt::EntanglementFilteringMode::OMIT_INACTIVE);
    const pt::StrandPairEntanglements esNone =
      gen.sampleEntanglements(targetNr,
                              upperCutoff,
                              0.0,
                              0,
                              3.0,
                              "filt_modes",
                              pt::EntanglementFilteringMode::NONE);

    const auto countIgnoredEndpoints =
      [&strandIsIgnored](const pt::StrandPairEntanglements& es) {
        size_t ignored = 0;
        for (size_t e = 0; e < es.size(); ++e) {
          if (strandIsIgnored[es.strandIdx1[e]]) {
            ignored += 1;
          }
          if (strandIsIgnored[es.strandIdx2[e]]) {
            ignored += 1;
          }
        }
        return ignored;
      };

    CHECK(esPrune.size() == targetNr);
    CHECK(countIgnoredEndpoints(esPrune) == 0);
    verifyEntanglementInvariants(
      gen.getBox(), cu, esPrune, 0.0, upperCutoff, 3.0);

    CHECK(esOmit.size() > 0);
    CHECK(esOmit.size() < targetNr);
    CHECK(countIgnoredEndpoints(esOmit) == 0);
    verifyEntanglementInvariants(
      gen.getBox(), cu, esOmit, 0.0, upperCutoff, 3.0);

    CHECK(esNone.size() == targetNr);
    CHECK(countIgnoredEndpoints(esNone) > 0);
    verifyEntanglementInvariants(
      gen.getBox(), cu, esNone, 0.0, upperCutoff, 3.0);
  }
}

TEST_CASE("detectLoopEntanglements picks true inter-image beads on periodic "
          "self-linked cycle",
          "[analysis][EntanglementDetector][regression]")
{
  const double L = 20.0;
  pe::Universe u(L, L, L);

  // Build one contractible ring whose unwrapped copy spans x in [4, 24.5],
  // linking with its own periodic image shifted by (-L, 0, 0) at (4.5, 10, 10)
  // vs (4.0, 10, 10) (inter-image distance 0.5). Include a short covalent bond
  // of length 0.3 far from the crossing so ignoring shift1To2 would falsely
  // pick those adjacent beads.
  const std::vector<std::array<double, 3>> rawCoords = {
    // Left vertical edge of A (z=10, x=4)
    { 4.0, 4.0, 10.0 },
    { 4.0, 6.0, 10.0 },
    { 4.0, 8.0, 10.0 },
    { 4.0, 10.0, 10.0 }, // vA (index 3, atom ID 4)
    { 4.0, 12.0, 10.0 },
    { 4.0, 14.0, 10.0 },
    { 4.0, 16.0, 10.0 },
    // Top edge of A (y=16, z=10)
    { 6.0, 16.0, 10.0 },
    { 8.0, 16.0, 10.0 },
    { 10.0, 16.0, 10.0 },
    { 12.0, 16.0, 10.0 },
    { 14.0, 16.0, 10.0 },
    { 16.0, 16.0, 10.0 },
    // Upper-right edge of A down to upper tether
    { 16.0, 14.0, 10.0 },
    { 16.0, 11.0, 10.0 },
    // Upper tether out to B (y=11, z=10)
    { 18.0, 11.0, 10.0 },
    { 20.0, 11.0, 10.0 },
    { 22.0, 11.0, 10.0 },
    // Loop B in y=10 plane, piercing A's image at x=24.5 -> 4.5
    { 22.0, 10.0, 13.0 },
    { 24.5, 10.0, 13.0 },
    { 24.5, 10.0, 10.0 }, // vB (index 20, atom ID 21)
    { 24.5, 10.0, 7.0 },
    { 22.0, 10.0, 7.0 },
    // Lower tether back to A (y=9, z=10)
    { 22.0, 9.0, 10.0 },
    { 20.0, 9.0, 10.0 },
    { 18.0, 9.0, 10.0 },
    { 16.0, 9.0, 10.0 },
    // Lower-right edge of A down to bottom edge
    { 16.0, 6.0, 10.0 },
    { 16.0, 4.0, 10.0 },
    // Bottom edge of A (y=4, z=10) with a decoy 0.3 covalent bond
    { 14.0, 4.0, 10.0 },
    { 12.0, 4.0, 10.0 },
    { 10.3, 4.0, 10.0 }, // decoy adjacent pair (IDs 32, 33)
    { 10.0, 4.0, 10.0 },
    { 8.0, 4.0, 10.0 },
    { 6.0, 4.0, 10.0 }
  };

  const size_t n = rawCoords.size();
  std::vector<pe::AtomId> ids(n);
  std::vector<int> types(n, 1);
  std::vector<double> xs(n);
  std::vector<double> ys(n);
  std::vector<double> zs(n);
  std::vector<int> zeros(n, 0);
  std::vector<pe::AtomId> bondFrom(n);
  std::vector<pe::AtomId> bondTo(n);
  for (size_t i = 0; i < n; ++i) {
    ids[i] = static_cast<pe::AtomId>(i + 1);
    double x = rawCoords[i][0];
    while (x >= L) {
      x -= L;
    }
    xs[i] = x;
    ys[i] = rawCoords[i][1];
    zs[i] = rawCoords[i][2];
    bondFrom[i] = static_cast<pe::AtomId>(i + 1);
    bondTo[i] = static_cast<pe::AtomId>(((i + 1) % n) + 1);
  }
  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
  u.addBonds(bondFrom, bondTo);

  const pt::LoopEntanglementResult res =
    pt::detectLoopEntanglements(u,
                                2,
                                4,
                                2.0,
                                0.0,
                                pt::LoopCycleMode::MINIMUM_CYCLE_BASIS,
                                pt::EntanglementFilteringMode::NONE);
  REQUIRE(res.nrOfCycles == 1);
  REQUIRE(res.atomPairEntanglements.pairsOfAtoms.size() == 1);
  REQUIRE(res.minPairDistances.size() == 1);
  CHECK_THAT(res.minPairDistances[0], Catch::Matchers::WithinAbs(0.5, 1e-6));

  const std::pair<size_t, size_t> pair =
    res.atomPairEntanglements.pairsOfAtoms[0];
  const bool matchedCrossing = (pair.first == 4 && pair.second == 21) ||
                               (pair.first == 21 && pair.second == 4);
  CHECK(matchedCrossing);
}

TEST_CASE("detectLoopEntanglements is invariant under periodic translations",
          "[analysis][EntanglementDetector][regression]")
{
  // Two interpenetrating, noisy cubic networks. Many cycles share strands and
  // straddle the boundary, i.e., are unwrapped from different periodic images.
  constexpr int kCells = 4;
  constexpr int kBeadsPerStrand = 5;
  constexpr double kSpacing = 5.0;
  constexpr double L = kCells * kSpacing;
  std::mt19937 rng(20260131);
  std::uniform_real_distribution<double> noise(-1.1, 1.1);

  std::vector<Eigen::Vector3d> positions;
  std::vector<int> types;
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;
  for (int net = 0; net < 2; ++net) {
    const size_t firstXlink = positions.size();
    for (int c = 0; c < kCells * kCells * kCells; ++c) {
      const Eigen::Vector3d cell(
        c % kCells, (c / kCells) % kCells, c / (kCells * kCells));
      const Eigen::Vector3d jitter(noise(rng), noise(rng), noise(rng));
      positions.push_back(kSpacing * cell + 0.3 * jitter +
                          Eigen::Vector3d::Constant(0.5 * kSpacing * net));
      types.push_back(2);
    }
    for (int c = 0; c < kCells * kCells * kCells; ++c) {
      const std::array<int, 3> cell = { c % kCells,
                                        (c / kCells) % kCells,
                                        c / (kCells * kCells) };
      const Eigen::Vector3d start =
        positions[firstXlink + static_cast<size_t>(c)];
      for (size_t axis = 0; axis < 3; ++axis) {
        std::array<int, 3> target = cell;
        target[axis] = (cell[axis] + 1) % kCells;
        const size_t targetIdx =
          firstXlink + static_cast<size_t>(
                         target[0] + kCells * (target[1] + kCells * target[2]));
        Eigen::Vector3d step = positions[targetIdx] - start;
        step -= L * (step / L).array().round().matrix();
        pe::AtomId previous =
          static_cast<pe::AtomId>(firstXlink + static_cast<size_t>(c) + 1);
        for (int b = 1; b <= kBeadsPerStrand; ++b) {
          const Eigen::Vector3d jitter(noise(rng), noise(rng), noise(rng));
          positions.push_back(
            start + step * static_cast<double>(b) / (kBeadsPerStrand + 1) +
            jitter);
          types.push_back(1);
          const pe::AtomId current = static_cast<pe::AtomId>(positions.size());
          bondFrom.push_back(previous);
          bondTo.push_back(current);
          previous = current;
        }
        bondFrom.push_back(previous);
        bondTo.push_back(static_cast<pe::AtomId>(targetIdx + 1));
      }
    }
  }

  const pe::Box box(L, L, L);
  auto detect = [&](const Eigen::Vector3d& translation) {
    std::vector<std::tuple<int, double, double, double>> atoms;
    atoms.reserve(positions.size());
    for (size_t i = 0; i < positions.size(); ++i) {
      Eigen::Vector3d p = positions[i] + translation;
      box.wrapPosition(p);
      atoms.emplace_back(types[i], p.x(), p.y(), p.z());
    }
    std::vector<std::pair<pe::AtomId, pe::AtomId>> bonds;
    bonds.reserve(bondFrom.size());
    for (size_t i = 0; i < bondFrom.size(); ++i) {
      bonds.emplace_back(bondFrom[i], bondTo[i]);
    }
    return pt::detectLoopEntanglements(
      buildLoopTestUniverse(box, atoms, bonds), 2, 4);
  };
  auto sortedPairs = [](const pt::LoopEntanglementResult& res) {
    std::set<std::pair<size_t, size_t>> pairs;
    for (const std::pair<size_t, size_t>& pair :
         res.atomPairEntanglements.pairsOfAtoms) {
      pairs.insert(std::minmax(pair.first, pair.second));
    }
    return pairs;
  };

  const pt::LoopEntanglementResult reference = detect(Eigen::Vector3d::Zero());
  REQUIRE(reference.size() > 10);
  for (const Eigen::Vector3d& translation :
       { Eigen::Vector3d(7.3, 0.0, 0.0),
         Eigen::Vector3d(3.1, 12.7, 5.9),
         Eigen::Vector3d(11.2, 9.4, 16.8) }) {
    const pt::LoopEntanglementResult shifted = detect(translation);
    CHECK(shifted.nrOfCycles == reference.nrOfCycles);
    CHECK(shifted.nrOfLinkedCyclePairs == reference.nrOfLinkedCyclePairs);
    CHECK(shifted.size() == reference.size());
    const bool samePairs = sortedPairs(shifted) == sortedPairs(reference);
    CHECK(samePairs);
  }
}

TEST_CASE("Networks do not depend on the periodic images of the entanglements",
          "[analysis][EntanglementDetector][MEHPNetwork][regression]")
{
  namespace mehp = pylimer_tools::sim::mehp;
  Eigen::Matrix3d cell = Eigen::Vector3d(14.0, 15.0, 16.0).asDiagonal();
  const bool triclinic = GENERATE(false, true);
  if (triclinic) {
    cell(0, 1) = 4.0;
    cell(0, 2) = -3.0;
    cell(1, 2) = 2.0;
  }
  const mehp::EntanglementMode mode = GENERATE(
    mehp::EntanglementMode::MERGED_LINKS, mehp::EntanglementMode::SPRING);
  CAPTURE(triclinic, static_cast<int>(mode));

  const pe::Box box(cell);
  mehp::CrosslinkerUniverse cu =
    buildSyntheticCrosslinkerUniverse(box, 40, 80, 20);
  for (size_t i = 0; i < cu.xlinkX.size(); ++i) {
    // avoid strands of exactly half a box length, whose image is ambiguous
    cu.xlinkX[i] += 1.1e-3 * static_cast<double>(i);
    cu.xlinkY[i] += 1.3e-3 * static_cast<double>(i);
    cu.xlinkZ[i] += 1.7e-3 * static_cast<double>(i);
  }
  const pt::StrandPairEntanglements sampled =
    pt::randomlyFindEntanglementsOnDemand(
      box, cu, 60, 2.0, 0.0, 30, 3.0, "image_invariance", false);
  REQUIRE(sampled.size() >= 30);

  const auto isInside = [](const pe::Box& b, const Eigen::Vector3d& position) {
    const Eigen::Vector3d frac = b.toFractional(position);
    return frac.minCoeff() >= -1e-12 && frac.maxCoeff() <= 1.0 + 1e-12;
  };
  const auto build = [&](const pe::Box& targetBox,
                         const pt::StrandPairEntanglements& entanglements) {
    mehp::CrosslinkerUniverse translated = cu;
    const Eigen::Vector3d origin = targetBox.getOrigin();
    for (size_t i = 0; i < translated.xlinkX.size(); ++i) {
      translated.xlinkX[i] += origin.x();
      translated.xlinkY[i] += origin.y();
      translated.xlinkZ[i] += origin.z();
    }
    const mehp::MEHPNetwork net = mehp::MEHPNetwork::fromCrosslinkerUniverse(
      targetBox, translated, entanglements, mode);
    bool allInside = true;
    for (Eigen::Index i = 0; i < net.coordinates.size(); i += 3) {
      allInside =
        allInside && isInside(targetBox, net.coordinates.segment<3>(i));
    }
    CHECK(allInside);
    CHECK(targetBox.isValidOffset(net.springBoxOffset));
    return net;
  };
  const auto springVectors = [](const mehp::MEHPNetwork& net) {
    return net.evaluateSpringVectors(
      Eigen::VectorXd::Zero(net.coordinates.size()));
  };
  // move each entanglement to another image, and all to another origin
  const auto displace = [&](const Eigen::Vector3d& origin) {
    pt::StrandPairEntanglements result = sampled;
    for (Eigen::Index e = 0; e < result.x.size(); ++e) {
      const Eigen::Vector3d shift =
        origin + box.getImageOffset(static_cast<int>(e % 5) - 2,
                                    static_cast<int>(e % 3) - 1,
                                    static_cast<int>(e % 7) - 3);
      result.x[e] += shift.x();
      result.y[e] += shift.y();
      result.z[e] += shift.z();
      result.position1.segment<3>(3 * e) += shift;
      result.position2.segment<3>(3 * e) += shift;
    }
    return result;
  };

  bool sampledInside = true;
  for (Eigen::Index e = 0; e < sampled.x.size(); ++e) {
    sampledInside =
      sampledInside &&
      isInside(box, Eigen::Vector3d(sampled.x[e], sampled.y[e], sampled.z[e]));
  }
  CHECK(sampledInside);

  mehp::MEHPNetwork reference = build(box, sampled);
  const Eigen::VectorXd expected = springVectors(reference);
  const pe::Box shiftedBox(cell, Eigen::Vector3d(103.0, -41.0, 7.5));
  mehp::MEHPNetwork shifted =
    build(shiftedBox, displace(shiftedBox.getOrigin()));
  CHECK(springVectors(build(box, displace(Eigen::Vector3d::Zero())))
          .isApprox(expected, 1e-10));
  CHECK(springVectors(shifted).isApprox(expected, 1e-10));

  // the same for slip-links added to an existing network
  reference = mehp::MEHPNetwork::fromCrosslinkerUniverse(box, cu);
  mehp::MEHPNetwork other = reference;
  reference.addSlipLinks(sampled);
  other.addSlipLinks(displace(Eigen::Vector3d::Zero()));
  CHECK(springVectors(other).isApprox(springVectors(reference), 1e-10));
  CHECK(other.box.isValidOffset(other.springBoxOffset));
}
