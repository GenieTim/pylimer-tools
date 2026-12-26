#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/EntityTypes.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSerialization.h"
#ifdef CEREALIZABLE
#include "../../src/pylimer_tools_cpp/utils/CerealUtils.h"
#endif

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pe = pylimer_tools::entities;

TEST_CASE("Universe atom ID lookup handles contiguous, gapped, negative, "
          "reordered, and 64-bit IDs",
          "[entity][Universe][storage]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 2, 2 },
             { 0.1, 0.2, 0.3, 0.4 },
             { 1.1, 1.2, 1.3, 1.4 },
             { 2.1, 2.2, 2.3, 2.4 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 });

  CHECK(u.containsAtomWithId(1));
  CHECK(u.containsAtomWithId(4));
  CHECK_FALSE(u.containsAtomWithId(0));
  CHECK_FALSE(u.containsAtomWithId(5));
  CHECK(u.getIdxByAtomId(1) == pe::VertexIdx{ 0 });
  CHECK(u.getIdxByAtomId(4) == pe::VertexIdx{ 3 });
  CHECK(u.tryGetIdxByAtomId(1) == pe::VertexIdx{ 0 });
  CHECK(u.tryGetIdxByAtomId(4) == pe::VertexIdx{ 3 });
  CHECK_FALSE(u.tryGetIdxByAtomId(0).has_value());
  CHECK_FALSE(u.tryGetIdxByAtomId(5).has_value());
  CHECK_THROWS_AS(static_cast<void>(u.getIdxByAtomId(0)), std::out_of_range);
  CHECK(u.getAtom(3).getType() == 2);
  CHECK(u.getPropertyValues<double>("x") ==
        std::vector<double>({ 0.1, 0.2, 0.3, 0.4 }));

  SECTION("Gapped ID works and removal restores contiguous lookup")
  {
    u.addAtoms({ 10 }, { 3 }, { 0.5 }, { 1.5 }, { 2.5 }, { 1 }, { 0 }, { 0 });
    CHECK(u.containsAtomWithId(10));
    CHECK_FALSE(u.containsAtomWithId(5));
    CHECK(u.getIdxByAtomId(10) == pe::VertexIdx{ 4 });
    CHECK(u.getIdxByAtomId(2) == pe::VertexIdx{ 1 });
    CHECK_FALSE(u.tryGetIdxByAtomId(5).has_value());
    CHECK(u.getAtom(10).getType() == 3);

    u.removeAtoms({ 10 });
    CHECK_FALSE(u.containsAtomWithId(10));
    CHECK(u.getNrOfAtoms() == 4);
    CHECK(u.getIdxByAtomId(4) == pe::VertexIdx{ 3 });
    CHECK_FALSE(u.tryGetIdxByAtomId(10).has_value());
  }

  SECTION("Negative ID works and removal preserves remaining lookups")
  {
    u.addAtoms({ -5 }, { 4 }, { 0.5 }, { 1.5 }, { 2.5 }, { 0 }, { 1 }, { 0 });
    CHECK(u.containsAtomWithId(-5));
    CHECK(u.getIdxByAtomId(-5) == pe::VertexIdx{ 4 });
    CHECK(u.getAtom(-5).getType() == 4);
    CHECK_FALSE(u.containsAtomWithId(0));

    u.removeAtoms({ -5 });
    CHECK_FALSE(u.containsAtomWithId(-5));
    CHECK(u.getIdxByAtomId(1) == pe::VertexIdx{ 0 });
  }

  SECTION("64-bit ID (> 2^31) works and removal preserves remaining lookups")
  {
    const pe::AtomId bigId = 5000000000LL;
    u.addAtoms(
      { bigId }, { 7 }, { 9.0 }, { 8.0 }, { 7.0 }, { 2 }, { -1 }, { 3 });
    CHECK(u.containsAtomWithId(bigId));
    CHECK(u.getIdxByAtomId(bigId) == pe::VertexIdx{ 4 });
    const pe::Atom bigAtom = u.getAtom(bigId);
    CHECK(bigAtom.getId() == bigId);
    CHECK(bigAtom.getType() == 7);
    CHECK(bigAtom.getX() == 9.0);
    CHECK(bigAtom.getNZ() == 3);

    u.removeAtoms({ bigId });
    CHECK_FALSE(u.containsAtomWithId(bigId));
    CHECK_FALSE(u.tryGetIdxByAtomId(bigId).has_value());
    CHECK(u.getIdxByAtomId(3) == pe::VertexIdx{ 2 });
  }

  SECTION("Reordered non-1-based IDs work identically")
  {
    pe::Universe reordered(10.0, 10.0, 10.0);
    reordered.addAtoms({ 40, -2, 15, 7 },
                       { 1, 2, 3, 4 },
                       { 1.0, 2.0, 3.0, 4.0 },
                       { 0.0, 0.0, 0.0, 0.0 },
                       { 0.0, 0.0, 0.0, 0.0 },
                       { 0, 0, 0, 0 },
                       { 0, 0, 0, 0 },
                       { 0, 0, 0, 0 });
    CHECK(reordered.containsAtomWithId(40));
    CHECK(reordered.containsAtomWithId(-2));
    CHECK_FALSE(reordered.containsAtomWithId(1));
    CHECK(reordered.getIdxByAtomId(40) == pe::VertexIdx{ 0 });
    CHECK(reordered.getIdxByAtomId(-2) == pe::VertexIdx{ 1 });
    CHECK(reordered.getAtom(15).getType() == 3);
    reordered.setPropertyValue(reordered.getIdxByAtomId(-2), "x", 9.25);
    CHECK(reordered.getAtom(-2).getX() == 9.25);
    CHECK(reordered.getPropertyValues<double>("x")[1] == 9.25);
  }
}

TEST_CASE("Universe addAtoms partial-failure atomicity",
          "[entity][Universe][UniverseState][storage]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2 },
             { 1, 2 },
             { 1.0, 2.0 },
             { 3.0, 4.0 },
             { 5.0, 6.0 },
             { 0, 1 },
             { 0, 0 },
             { 0, -1 });

  const size_t initialAtoms = u.getNrOfAtoms();
  const size_t initialBonds = u.getNrOfBonds();
  const pe::Atom initialAtom1 = u.getAtom(1);
  const pe::Atom initialAtom2 = u.getAtom(2);
  const std::vector<double> initialX = u.getPropertyValues<double>("x");

  auto checkUnchanged = [&]() {
    CHECK(u.getNrOfAtoms() == initialAtoms);
    CHECK(u.getNrOfBonds() == initialBonds);
    CHECK(u.containsAtomWithId(1));
    CHECK(u.containsAtomWithId(2));
    CHECK_FALSE(u.containsAtomWithId(3));
    CHECK(u.getAtom(1) == initialAtom1);
    CHECK(u.getAtom(2) == initialAtom2);
    CHECK(u.getPropertyValues<double>("x") == initialX);
  };

  SECTION("Duplicate ID against existing atoms throws atomically")
  {
    CHECK_THROWS_AS(u.addAtoms({ 3, 2 },
                               { 1, 1 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0, 0 },
                               { 0, 0 },
                               { 0, 0 }),
                    std::invalid_argument);
    checkUnchanged();
  }

  SECTION("Duplicate IDs within incoming small batch throw atomically")
  {
    CHECK_THROWS_AS(u.addAtoms({ 3, 4, 3 },
                               { 1, 1, 1 },
                               { 0.0, 0.0, 0.0 },
                               { 0.0, 0.0, 0.0 },
                               { 0.0, 0.0, 0.0 },
                               { 0, 0, 0 },
                               { 0, 0, 0 },
                               { 0, 0, 0 }),
                    std::invalid_argument);
    checkUnchanged();
  }

  SECTION("Duplicate IDs within incoming large batch (> 16) throw atomically")
  {
    std::vector<pe::AtomId> ids;
    std::vector<int> zeros(18, 0);
    std::vector<double> dzeros(18, 0.0);
    for (int i = 0; i < 17; ++i) {
      ids.push_back(100 + i);
    }
    ids.push_back(105);

    CHECK_THROWS_AS(
      u.addAtoms(ids, zeros, dzeros, dzeros, dzeros, zeros, zeros, zeros),
      std::invalid_argument);
    checkUnchanged();
  }

  SECTION("Mismatched standard vector lengths throw atomically")
  {
    CHECK_THROWS_AS(u.addAtoms({ 3, 4 },
                               { 1 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0, 0 },
                               { 0, 0 },
                               { 0, 0 }),
                    std::invalid_argument);
    checkUnchanged();

    CHECK_THROWS_AS(u.addAtoms({ 3, 4 },
                               { 1, 1 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0, 0 },
                               { 0, 0 },
                               { 0 }),
                    std::invalid_argument);
    checkUnchanged();
  }

  SECTION("Mismatched additionalData column length throws atomically")
  {
    const std::unordered_map<std::string, std::vector<double>> badExtra = {
      { "charge", { 0.5 } }
    };
    CHECK_THROWS_AS(u.addAtoms({ 3, 4 },
                               { 1, 1 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0.0, 0.0 },
                               { 0, 0 },
                               { 0, 0 },
                               { 0, 0 },
                               badExtra),
                    std::invalid_argument);
    checkUnchanged();
    CHECK_FALSE(u.vertexPropertyExists("charge"));
  }
}

TEST_CASE("Universe extraProps NaN-padding and setPropertyValue",
          "[entity][Universe][storage]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2 },
             { 1, 1 },
             { 0.0, 1.0 },
             { 0.0, 1.0 },
             { 0.0, 1.0 },
             { 0, 0 },
             { 0, 0 },
             { 0, 0 });
  CHECK_FALSE(u.vertexPropertyExists("charge"));

  const std::unordered_map<std::string, std::vector<double>> withCharge = {
    { "charge", { -0.5, 0.75 } }
  };
  u.addAtoms({ 3, 4 },
             { 2, 2 },
             { 2.0, 3.0 },
             { 2.0, 3.0 },
             { 2.0, 3.0 },
             { 0, 0 },
             { 0, 0 },
             { 0, 0 },
             withCharge);

  REQUIRE(u.vertexPropertyExists("charge"));
  std::vector<double> charges = u.getPropertyValues<double>("charge");
  REQUIRE(charges.size() == u.getNrOfAtoms());
  REQUIRE(charges.size() == 4);
  CHECK(std::isnan(charges[0]));
  CHECK(std::isnan(charges[1]));
  CHECK(charges[2] == -0.5);
  CHECK(charges[3] == 0.75);

  u.addAtoms({ 5 }, { 1 }, { 4.0 }, { 4.0 }, { 4.0 }, { 0 }, { 0 }, { 0 });
  charges = u.getPropertyValues<double>("charge");
  REQUIRE(charges.size() == u.getNrOfAtoms());
  REQUIRE(charges.size() == 5);
  CHECK(std::isnan(charges[0]));
  CHECK(std::isnan(charges[1]));
  CHECK(charges[2] == -0.5);
  CHECK(charges[3] == 0.75);
  CHECK(std::isnan(charges[4]));

  SECTION("setPropertyValue updates standard attributes and custom properties")
  {
    u.setPropertyValue(0, "x", 9.5);
    CHECK(u.getAtomByVertexIdx(0).getX() == 9.5);

    u.setPropertyValue(1, "type", 8.0);
    CHECK(u.getAtomByVertexIdx(1).getType() == 8);

    u.setPropertyValue(0, "id", 100.0);
    CHECK(u.getAtomIdByIdx(0) == 100);
    CHECK(u.tryGetIdxByAtomId(100) == pe::VertexIdx{ 0 });
    CHECK(u.containsAtomWithId(100));
    CHECK_FALSE(u.containsAtomWithId(1));
    CHECK_FALSE(u.tryGetIdxByAtomId(1).has_value());

    u.setPropertyValue(0, "id", 1.0);
    CHECK(u.getAtomIdByIdx(0) == 1);
    CHECK(u.tryGetIdxByAtomId(1) == pe::VertexIdx{ 0 });
    CHECK(u.containsAtomWithId(1));
    CHECK_FALSE(u.containsAtomWithId(100));

    u.setPropertyValue(2, "mass_custom", 42.25);
    REQUIRE(u.vertexPropertyExists("mass_custom"));
    const std::vector<double> customVals =
      u.getPropertyValues<double>("mass_custom");
    REQUIRE(customVals.size() == u.getNrOfAtoms());
    CHECK(std::isnan(customVals[0]));
    CHECK(std::isnan(customVals[1]));
    CHECK(customVals[2] == 42.25);
    CHECK(std::isnan(customVals[3]));
    CHECK(std::isnan(customVals[4]));
  }
}

TEST_CASE("Universe topology queries, mutations, self-loops, and "
          "multi-thread reads",
          "[entity][Universe][storage]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2, 3, 4 },
             { 1, 1, 1, 1 },
             { 0.0, 1.0, 2.0, 3.0 },
             { 0.0, 0.0, 0.0, 0.0 },
             { 0.0, 0.0, 0.0, 0.0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 },
             { 0, 0, 0, 0 });

  SECTION("Topology updates consistently across bond mutations")
  {
    u.addBonds({ 1, 1, 1, 1 }, { 4, 2, 4, 3 }, { 2, 1, 2, 3 });
    CHECK(u.getNrOfBonds() == 4);
    CHECK(u.getVertexDegree(0) == 4);
    const std::vector<pe::VertexIdx> nbs0 = u.getVertexIdxsConnectedTo(0);
    REQUIRE(nbs0.size() == 4);
    const std::vector<pe::Atom> bonded1 = u.getAtomsConnectedTo(1);
    REQUIRE(bonded1.size() == 4);

    std::vector<pe::AtomId> bondedIds;
    bondedIds.reserve(bonded1.size());
    for (const pe::Atom& atom : bonded1) {
      bondedIds.push_back(atom.getId());
    }
    std::ranges::sort(bondedIds);
    CHECK(bondedIds == std::vector<pe::AtomId>({ 2, 3, 4, 4 }));

    u.addBonds(std::vector<pe::AtomId>{ 2 },
               std::vector<pe::AtomId>{ 3 },
               std::vector<int>{ 1 });
    CHECK(u.getNrOfBonds() == 5);
    CHECK(u.getAtomsConnectedTo(2).size() == 2);

    u.removeBonds({ 1 }, { 4 });
    CHECK(u.getNrOfBonds() == 3);
    CHECK(u.getAtomsConnectedTo(1).size() == 2);

    u.removeBondsOfType(3);
    CHECK(u.getNrOfBonds() == 2);
    CHECK(u.getAtomsConnectedTo(1).size() == 1);

    u.addBonds({ 1, 1 }, { 2, 1 }, { 1, 5 });
    CHECK(u.getNrOfBonds() == 4);
    u.simplify();
    CHECK(u.getNrOfBonds() == 2);
    CHECK(u.getAtomsConnectedTo(1).size() == 1);
  }

  SECTION("Self-loop + normal edges invariants")
  {
    // Atom 1 (vertex 0): 1 self-loop + 2 normal edges
    u.addBonds({ 1, 1, 1 }, { 1, 2, 3 }, { 1, 1, 1 });
    const std::vector<pe::EdgeIdx> inc0 = u.getIncidentEdgeIds(0);
    REQUIRE(inc0.size() == 3);
    const std::set<pe::EdgeIdx> uniqueEdgeIds(inc0.begin(), inc0.end());
    CHECK(uniqueEdgeIds.size() == 3);
    CHECK(u.getVertexDegree(0) == 4);
    CHECK(u.getAtomsConnectedTo(1).size() == 3);
  }

  SECTION("Two self-loops invariants")
  {
    // Atom 1 (vertex 0): 2 self-loops
    u.addBonds({ 1, 1 }, { 1, 1 }, { 1, 2 });
    const std::vector<pe::EdgeIdx> inc0 = u.getIncidentEdgeIds(0);
    REQUIRE(inc0.size() == 2);
    CHECK(inc0[0] != inc0[1]);
    CHECK(u.getVertexDegree(0) == 4);
  }

  SECTION("Multi-thread concurrent topology reads")
  {
    u.addBonds({ 1, 2, 3, 1 }, { 2, 3, 4, 1 }, { 1, 1, 1, 1 });
    const pe::Universe uCopy = u;

    constexpr int kNumQueries = 64;
    std::vector<size_t> observedDegrees(kNumQueries, 0);
    std::vector<size_t> observedNeighborCounts(kNumQueries, 0);
    std::vector<size_t> observedBondCounts(kNumQueries, 0);
    std::vector<pe::VertexIdx> observedVertexIdxs(kNumQueries, 0);

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static)
    for (int i = 0; i < kNumQueries; ++i) {
      const pe::AtomId atomId = static_cast<pe::AtomId>((i % 4) + 1);
      const pe::VertexIdx v = uCopy.getIdxByAtomId(atomId);
      observedVertexIdxs[static_cast<size_t>(i)] = v;
      observedNeighborCounts[static_cast<size_t>(i)] =
        uCopy.getAtomsConnectedTo(atomId).size();
      observedDegrees[static_cast<size_t>(i)] = uCopy.getVertexDegree(v);
      observedBondCounts[static_cast<size_t>(i)] = uCopy.getNrOfBonds();
    }
#else
    for (int i = 0; i < kNumQueries; ++i) {
      const pe::AtomId atomId = static_cast<pe::AtomId>((i % 4) + 1);
      const pe::VertexIdx v = uCopy.getIdxByAtomId(atomId);
      observedVertexIdxs[static_cast<size_t>(i)] = v;
      observedNeighborCounts[static_cast<size_t>(i)] =
        uCopy.getAtomsConnectedTo(atomId).size();
      observedDegrees[static_cast<size_t>(i)] = uCopy.getVertexDegree(v);
      observedBondCounts[static_cast<size_t>(i)] = uCopy.getNrOfBonds();
    }
#endif

    const std::vector<size_t> expectedDegrees = { 3, 2, 2, 1 };
    const std::vector<size_t> expectedNbCounts = { 2, 2, 2, 1 };
    for (size_t i = 0; i < static_cast<size_t>(kNumQueries); ++i) {
      const size_t v = i % 4;
      CHECK(observedVertexIdxs[i] == static_cast<pe::VertexIdx>(v));
      CHECK(observedDegrees[i] == expectedDegrees[v]);
      CHECK(observedNeighborCounts[i] == expectedNbCounts[v]);
      CHECK(observedBondCounts[i] == 4);
    }
  }
}

TEST_CASE("Universe and Molecule value-semantics isolation",
          "[entity][Universe][Molecule][storage]")
{
  pe::Universe u1(10.0, 10.0, 10.0);
  u1.addAtoms({ 1, 2 },
              { 1, 1 },
              { 0.0, 1.0 },
              { 0.0, 0.0 },
              { 0.0, 0.0 },
              { 0, 0 },
              { 0, 0 },
              { 0, 0 });
  u1.addBonds(std::vector<pe::AtomId>{ 1 },
              std::vector<pe::AtomId>{ 2 },
              std::vector<int>{ 1 });

  SECTION("Copying Universe isolates mutations between copies")
  {
    pe::Universe u2 = u1;
    CHECK(u2 == u1);

    u2.addAtoms({ 3 }, { 2 }, { 2.0 }, { 0.0 }, { 0.0 }, { 0 }, { 0 }, { 0 });
    u2.addBonds(std::vector<pe::AtomId>{ 2 },
                std::vector<pe::AtomId>{ 3 },
                std::vector<int>{ 1 });
    u2.setPropertyValue(0, "x", 7.5);

    CHECK(u1.getNrOfAtoms() == 2);
    CHECK(u1.getNrOfBonds() == 1);
    CHECK_FALSE(u1.containsAtomWithId(3));
    CHECK(u1.getAtom(1).getX() == 0.0);

    CHECK(u2.getNrOfAtoms() == 3);
    CHECK(u2.getNrOfBonds() == 2);
    CHECK(u2.containsAtomWithId(3));
    CHECK(u2.getAtom(1).getX() == 7.5);

    u2.removeAtoms({ 1 });
    CHECK(u1.getNrOfAtoms() == 2);
    CHECK(u1.containsAtomWithId(1));
  }

  SECTION("External Molecule snapshot remains immutable on Universe mutation")
  {
    const std::vector<pe::Molecule> mols = u1.getMolecules();
    REQUIRE(mols.size() == 1);
    CHECK(mols[0].getAtoms()[0].getType() == 1);

    u1.replaceAtomType(1, 9);
    u1.setTimestep(99);
    u1.setPropertyValue(0, "x", 5.5);

    CHECK(u1.getAtom(1).getType() == 9);
    CHECK(u1.getTimestep() == 99);
    CHECK(u1.getAtom(1).getX() == 5.5);
    CHECK(mols[0].getAtoms()[0].getType() == 1);
    CHECK(mols[0].getAtoms()[0].getX() == 0.0);
  }

  SECTION("Cached Molecule decomposition updates after Universe mutation")
  {
    REQUIRE(u1.getMolecules().size() == 1);
    CHECK(u1.getMolecules()[0].getAtoms()[0].getType() == 1);

    u1.setTimestep(99);
    CHECK(u1.getTimestep() == 99);

    u1.replaceAtomType(1, 5);
    CHECK(u1.getAtom(1).getType() == 5);
    REQUIRE(u1.getMolecules().size() == 1);
    CHECK(u1.getMolecules()[0].getAtoms()[0].getType() == 5);
  }
}

TEST_CASE("Atom symmetric equality and property access",
          "[entity][Atom][Universe][storage]")
{
  const pe::Atom a1(1, 1, 0.0, 0.0, 0.0);
  const pe::Atom a2({ { "id", 1.0 },
                      { "type", 1.0 },
                      { "x", 0.0 },
                      { "y", 0.0 },
                      { "z", 0.0 },
                      { "charge", 0.5 } });

  CHECK(a1 != a2);
  CHECK(a2 != a1);
  CHECK_FALSE(a1 == a2);
  CHECK_FALSE(a2 == a1);

  const pe::Atom aStd({ { "id", 7.0 },
                        { "type", 2.0 },
                        { "x", 1.5 },
                        { "y", -2.5 },
                        { "z", 3.5 },
                        { "nx", 1.0 },
                        { "ny", 0.0 },
                        { "nz", -1.0 } });

  CHECK(aStd.getExtraData().empty());
  CHECK(aStd.getProperty("id") == 7.0);
  CHECK(aStd.getProperty("x") == 1.5);
  CHECK(aStd.getProperty("nz") == -1.0);
  CHECK_THROWS_AS(static_cast<void>(aStd.getProperty("nonexistent")),
                  std::out_of_range);
}

TEST_CASE("Universe simplify removes self-loops and averages parallel edge "
          "types",
          "[entity][Universe][UniverseState][storage]")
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
  u.addBonds({ 1, 1, 1 }, { 2, 2, 1 }, { 1, 3, 5 });

  u.simplify();

  CHECK(u.getNrOfBonds() == 1);
  const pe::BondList bonds = u.getBonds();
  REQUIRE(bonds.size() == 1);
  CHECK(bonds.from[0] == 1);
  CHECK(bonds.to[0] == 2);
  CHECK(bonds.type[0] == 2);
}

TEST_CASE("Universe writeGraphToFile exports valid GML content",
          "[entity][Universe][UniverseState][storage]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 10, 20 },
             { 1, 2 },
             { 1.0, 4.0 },
             { 2.0, 5.0 },
             { 3.0, 6.0 },
             { 0, 1 },
             { 0, 0 },
             { 0, -1 });
  u.addBonds(std::vector<pe::AtomId>{ 10 },
             std::vector<pe::AtomId>{ 20 },
             std::vector<int>{ 3 });

  const long long stamp =
    std::chrono::steady_clock::now().time_since_epoch().count();
  const std::filesystem::path tempPath =
    std::filesystem::temp_directory_path() /
    ("pylimer_storage_test_" + std::to_string(stamp) + ".gml");

  struct FileCleanup
  {
    std::filesystem::path path;
    ~FileCleanup()
    {
      std::error_code ec;
      std::filesystem::remove(this->path, ec);
    }
  } cleanup{ tempPath };

  u.writeGraphToFile(tempPath.string());
  REQUIRE(std::filesystem::exists(tempPath));

  std::ifstream in(tempPath);
  REQUIRE(in.is_open());
  std::ostringstream buffer;
  buffer << in.rdbuf();
  const std::string content = buffer.str();

  CHECK(content.find("node [") != std::string::npos);
  CHECK(content.find("edge [") != std::string::npos);
  CHECK(content.find("atom_id 10") != std::string::npos);
  CHECK(content.find("atom_id 20") != std::string::npos);
  CHECK(content.find("source 0") != std::string::npos);
  CHECK(content.find("target 1") != std::string::npos);
  CHECK(content.find("type 3") != std::string::npos);
}

#ifdef CEREALIZABLE
TEST_CASE("Universe Cereal round-trip preserves triclinic box, 64-bit IDs, "
          "NaN extraProps, and topology",
          "[entity][Universe][UniverseState][storage][serialization]")
{
  const pe::Box triclinicBox(
    -1.0, 9.0, -2.0, 10.0, 0.0, 12.0, 1.25, -0.5, 0.75);
  pe::Universe original(triclinicBox);

  const pe::AtomId idA = 5000000001LL;
  const pe::AtomId idB = 5000000010LL;
  const pe::AtomId idC = -42;
  const pe::AtomId idD = 9000000009LL;

  const std::unordered_map<std::string, std::vector<double>> extraProps = {
    { "charge",
      { 0.25, std::numeric_limits<double>::quiet_NaN(), -0.75, 1.5 } },
    { "weight", { 10.0, 20.0, 30.0, std::numeric_limits<double>::quiet_NaN() } }
  };

  original.addAtoms({ idA, idB, idC, idD },
                    { 1, 2, 1, 3 },
                    { 0.5, 2.5, 4.5, 6.5 },
                    { 1.5, 3.5, 5.5, 7.5 },
                    { 2.5, 4.5, 6.5, 8.5 },
                    { 0, 1, -1, 2 },
                    { 1, 0, 2, -1 },
                    { -1, 1, 0, 0 },
                    extraProps);

  original.addBonds({ idA, idB, idC }, { idB, idC, idD }, { 4, 5, 6 });
  original.addAngles({ idA, idB }, { idB, idC }, { idC, idD }, { 11, 12 });
  original.addDihedralAngles({ idA }, { idB }, { idC }, { idD }, { 21 });
  original.setMasses({ { 1, 12.01 }, { 2, 15.99 }, { 3, 1.008 } });
  original.setTimestep(123456789LL);

  const std::string serialized =
    pylimer_tools::utils::serializeToString(original);
  pe::Universe restored;
  pylimer_tools::utils::deserializeFromString(restored, serialized);

  CHECK(restored == original);
  CHECK(restored.getBox() == original.getBox());
  CHECK(restored.getTimestep() == 123456789LL);
  CHECK(restored.getMasses() == original.getMasses());
  CHECK(restored.getNrOfAngles() == 2);
  CHECK(restored.getNrOfDihedralAngles() == 1);

  const pe::Atom restoredA = restored.getAtom(idA);
  CHECK(restoredA.getId() == idA);
  CHECK(restoredA.getType() == 1);
  CHECK(restoredA.getProperty("charge") == 0.25);

  const pe::Atom restoredB = restored.getAtom(idB);
  CHECK(std::isnan(restoredB.getProperty("charge")));
  CHECK(restoredB.getProperty("weight") == 20.0);

  const pe::Atom restoredD = restored.getAtom(idD);
  CHECK(restoredD.getId() == idD);
  CHECK(std::isnan(restoredD.getProperty("weight")));
}
#endif

TEST_CASE("Universe equality handles non-finite and mismatching values",
          "[entity][Universe]")
{
  const double inf = std::numeric_limits<double>::infinity();
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const auto makeUniverse = [](const std::vector<pe::AtomId>& ids,
                               const std::vector<double>& x,
                               const std::vector<double>& charge) {
    const std::vector<int> ones(ids.size(), 1);
    pe::Universe universe(10.0, 10.0, 10.0);
    universe.addAtoms(
      ids, ones, x, x, x, ones, ones, ones, { { "q", charge } });
    return universe;
  };

  for (const std::vector<pe::AtomId>& otherIds :
       { std::vector<pe::AtomId>{ 1, 2 }, std::vector<pe::AtomId>{ 2, 1 } }) {
    // with the ids reordered, the values belong to other atoms
    const bool swapped = otherIds.front() != 1;
    const auto pick = [swapped](const double first, const double second) {
      return swapped ? std::vector<double>{ second, first }
                     : std::vector<double>{ first, second };
    };
    const pe::Universe reference =
      makeUniverse({ 1, 2 }, { 1., inf }, { nan, 2. });
    CHECK(reference == makeUniverse(otherIds, pick(1., inf), pick(nan, 2.)));
    CHECK(reference ==
          makeUniverse(otherIds, pick(1. + 1e-13, inf), pick(nan, 2.)));
    CHECK(reference !=
          makeUniverse(otherIds, pick(1. + 1e-9, inf), pick(nan, 2.)));
    CHECK(reference != makeUniverse(otherIds, pick(1., -inf), pick(nan, 2.)));
    CHECK(reference != makeUniverse(otherIds, pick(1., inf), pick(0., 2.)));

    // unlike missing properties, NaN coordinates are never equal
    const pe::Universe invalid =
      makeUniverse({ 1, 2 }, { 1., nan }, { 1., 2. });
    CHECK(invalid != makeUniverse(otherIds, pick(1., nan), pick(1., 2.)));
  }
  CHECK(makeUniverse({ 1, 2 }, { 1., 2. }, { 1., 2. }) !=
        makeUniverse({ 1 }, { 1. }, { 1. }));
}

TEST_CASE("Universe bulk coordinate operations match those per atom",
          "[entity][Universe]")
{
  const pe::Box box(0.0, 10.0, 0.0, 8.0, 0.0, 6.0, 1.5, -2.0, 0.5);
  pe::Universe universe(box);
  universe.addAtoms({ 3, 1, 7 },
                    { 1, 2, 3 },
                    { 1., 2., 3. },
                    { 4., 5., 6. },
                    { 0.5, 1.5, 2.5 },
                    { 0, -1, 2 },
                    { 3, 0, -2 },
                    { 1, -4, 0 });

  Eigen::MatrixX3d displacements(3, 3);
  displacements << 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9;
  universe.displaceAtoms(displacements);
  CHECK(universe.getPropertyValues<double>("x") ==
        std::vector<double>{ 1. + 0.1, 2. + 0.4, 3. + 0.7 });
  CHECK(universe.getPropertyValues<double>("y") ==
        std::vector<double>{ 4. + 0.2, 5. + 0.5, 6. + 0.8 });
  CHECK(universe.getPropertyValues<double>("z") ==
        std::vector<double>{ 0.5 + 0.3, 1.5 + 0.6, 2.5 + 0.9 });
  CHECK(universe.getPropertyValues<int>("ny") == std::vector<int>{ 3, 0, -2 });
  CHECK(universe.getPropertyValues<double>("id") ==
        std::vector<double>{ 3., 1., 7. });

  const Eigen::VectorXd unwrapped = universe.getUnwrappedVertexCoordinates(box);
  REQUIRE(unwrapped.size() == 9);
  for (pe::VertexIdx v = 0; v < 3; ++v) {
    CHECK(unwrapped.segment<3>(3 * static_cast<Eigen::Index>(v)) ==
          universe.getUnwrappedPositionVectorForVertex(v, box));
  }
}
