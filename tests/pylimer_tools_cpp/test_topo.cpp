#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSimulator.h"
#include "../../src/pylimer_tools_cpp/topo/ActiveNetwork.h"
#include "../../src/pylimer_tools_cpp/topo/Decomposition.h"
#include "../../src/pylimer_tools_cpp/topo/EntanglementDetector.h"
#include "../../src/pylimer_tools_cpp/utils/RandomWalker.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <iostream>
#include <tuple>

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
      const double ang = 2.0 * M_PI * static_cast<double>(k) / 8.0;
      ptsA.emplace_back(
        12.0 + 3.5 * std::cos(ang), 12.0 + 3.5 * std::sin(ang), 12.0);
    }
    addClosedPolygonLoop(atoms, bonds, 2, ptsA);

    // Loop B winds twice around Loop A torus cross-section (major R=3.5, minor
    // r=1.5)
    std::vector<Eigen::Vector3d> ptsB;
    const int nB = 24;
    for (int k = 0; k < nB; ++k) {
      const double t = 2.0 * M_PI * static_cast<double>(k) /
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
