#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include <algorithm>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_vector.hpp>
#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <tuple>
#include <vector>
#ifdef CEREALIZABLE
#include "../../src/pylimer_tools_cpp/utils/CerealUtils.h"
#endif

extern "C"
{
#include <igraph/igraph.h>
}

namespace pe = pylimer_tools::entities;

// void
// outputLoops(std::map<int, std::vector<std::vector<pe::Atom>>> loops)
// {
//   for (const auto& myPair : loops) {
//     std::cout << myPair.first << std::endl;
//     for (const std::vector<pe::Atom>& as : myPair.second) {
//       for (const pe::Atom& a : as) {
//         std::cout << "\t" << a.getId() << std::endl;
//       }
//     }
//   }
// }

template<typename T>
std::vector<T>
getVectorWithOne(T val)
{
  std::vector<T> vec;
  vec.push_back(val);
  return vec;
}

TEST_CASE("Universe can be created", "[entity][Universe]")
{
  std::cout << "Running test \"Universe can be created\"" << std::endl;

  pe::Universe universe(1.0, 1.0, 1.0);

  SECTION("atoms can be added")
  {
    universe.addAtoms({ { 0, 1 } },
                      { { 1, 1 } },
                      { { 0.0, 1.0 } },
                      { { 0.0, 1.0 } },
                      { { 0.0, 1.0 } },
                      { { 0, 0 } },
                      { { 0, 0 } },
                      { { 0, 0 } });
    CHECK(universe.getNrOfAtoms() == 2);
    universe.addAtoms({ { 3, 4 } },
                      { { 1, 1 } },
                      { { 0.0, 1.0 } },
                      { { 0.0, 1.0 } },
                      { { 0.0, 1.0 } },
                      { { 0, 0 } },
                      { { 0, 0 } },
                      { { 0, 0 } });
    CHECK(universe.getNrOfAtoms() == 4);
    CHECK(universe.getAtomsOfType(1).size() == 4);
    CHECK(universe.getNrOfBonds() == 0);
    REQUIRE_THROWS(universe.getIdxByAtomId(1000));

    SECTION("Atom coordinates can be rescaled")
    {
      CHECK(universe.getVolume() == 1.0);
      CHECK(universe.getAtom(0).getX() == 0.0);
      CHECK(universe.getAtom(1).getX() == 1.0);
      universe.setBox(pe::Box(2.0, 2.0, 2.0), true);
      CHECK(universe.getAtom(0).getX() == 0.0);
      CHECK(universe.getAtom(0).getY() == 0.0);
      CHECK(universe.getAtom(0).getZ() == 0.0);
      CHECK(universe.getAtom(1).getX() == 2.0);
      CHECK(universe.getAtom(1).getY() == 2.0);
      CHECK(universe.getAtom(1).getZ() == 2.0);
      universe.setBox(pe::Box(1.0, 2.0, 1.0, 2.0, 1.0, 2.0), true);
      CHECK(universe.getAtom(0).getX() == 1.0);
      CHECK(universe.getAtom(0).getY() == 1.0);
      CHECK(universe.getAtom(0).getZ() == 1.0);
      CHECK(universe.getAtom(1).getX() == 2.0);
      CHECK(universe.getAtom(1).getY() == 2.0);
      CHECK(universe.getAtom(1).getZ() == 2.0);
    }

    SECTION("Atoms can be removed")
    {
      universe.addBonds({ { 0, 1, 3, 4 } }, { { 1, 3, 4, 0 } });
      pe::Universe universeCopy = pe::Universe(universe);
      CHECK_NOTHROW(universeCopy.getAtom(3));
      CHECK(universeCopy.getNrOfAtoms() == 4);
      CHECK(universeCopy.getNrOfBonds() == 4);
      universeCopy.removeAtoms({ { 1, 3 } });
      CHECK(universeCopy.getAtom(4) == universe.getAtom(4));
      CHECK_THROWS(universeCopy.getAtom(3));
      CHECK(universeCopy.validate());
      CHECK(universeCopy.getNrOfAtoms() == 2);
      CHECK(universeCopy.getNrOfBonds() == 1);
    }

    SECTION("molecules are found")
    {
      CHECK(universe.getNrOfAtoms() == 4);
      CHECK(universe.getMolecules(2).size() == 4);
      // works twice: make sure there is no removal of anything happening
      CHECK(universe.getMolecules(2).size() == 4);
      universe.addBonds(2, { { 0, 3 } }, { { 3, 4 } });
      CHECK(universe.getNrOfAtoms() == 4);
      CHECK(universe.getNrOfBonds() == 2);
      CHECK(universe.getMolecules(1).size() == 0);
      std::vector<pe::Molecule> molecules = universe.getMolecules(2);
      CHECK(molecules.size() == 2);
      // works twice: make sure there is no removal of anything happening
      CHECK(universe.getMolecules(2).size() == 2);
    }

    SECTION("bond types remain valid when added late")
    {
      universe.addBonds({ 0, 1 }, { 1, 3 });
      universe.addBonds({ 3, 4 }, { 4, 0 }, { 7, 7 });

      std::map<std::string, std::vector<long int>> bonds = universe.getBonds();
      CHECK(bonds.at("bond_type").size() == 4);
      CHECK(std::count(bonds.at("bond_type").begin(),
                       bonds.at("bond_type").end(),
                       7) == 2);
      CHECK(std::count(bonds.at("bond_type").begin(),
                       bonds.at("bond_type").end(),
                       -1) == 2);
    }

    SECTION("Special constructors work")
    {
      pe::Universe universe2 = universe;
      CHECK(universe2.getNrOfAtoms() == 4);
      CHECK(universe2.getMolecules(2).size() == 4);
    }
  }

  SECTION("Disallowed mutations are detected")
  {
    std::vector<int> threeZeros = { { 0, 0, 0 } };
    std::vector<long int> oneTwoThree = { { 1, 2, 3 } };
    std::vector<long int> threeLongZeros = { { 0, 0, 0 } };
    std::vector<double> threeDoubleZeros = { { 0, 0, 0 } };
    // atom not yet added
    REQUIRE_THROWS(universe.addBonds(
      3, oneTwoThree, threeLongZeros, threeZeros, false, true));
    // same, but ignore the error
    REQUIRE_NOTHROW(universe.addBonds(
      3, oneTwoThree, threeLongZeros, threeZeros, true, true));
    // all fine
    REQUIRE_NOTHROW(universe.addAtoms(oneTwoThree,
                                      threeZeros,
                                      threeDoubleZeros,
                                      threeDoubleZeros,
                                      threeDoubleZeros,
                                      threeZeros,
                                      threeZeros,
                                      threeZeros));
    // id already exists
    REQUIRE_THROWS(universe.addAtoms(threeLongZeros,
                                     threeZeros,
                                     threeDoubleZeros,
                                     threeDoubleZeros,
                                     threeDoubleZeros,
                                     threeZeros,
                                     threeZeros,
                                     threeZeros));
    std::vector<long int> fourLongZeros = { { 0, 0, 0, 0 } };
    // different lengths
    REQUIRE_THROWS(universe.addAtoms(fourLongZeros,
                                     threeZeros,
                                     threeDoubleZeros,
                                     threeDoubleZeros,
                                     threeDoubleZeros,
                                     threeZeros,
                                     threeZeros,
                                     threeZeros));
    // different lengths
    REQUIRE_THROWS(
      universe.addAngles(oneTwoThree, fourLongZeros, oneTwoThree, threeZeros));
    // different lengths
    REQUIRE_THROWS(
      universe.addBonds(3, oneTwoThree, fourLongZeros, threeZeros));
    REQUIRE_THROWS(universe.computeDxs(threeLongZeros, fourLongZeros));
  }
}

TEST_CASE("Universe can be resized", "[entity][Universe]")
{
  std::cout << "Running test \"Universe can be resized\"" << std::endl;

  pe::Universe universe = pe::Universe(1.0, 1.0, 1.0);
  REQUIRE(universe.getVolume() == 1.0);

  SECTION("resizing smaller changes volume")
  {
    REQUIRE_THROWS(pe::Box(0.0, 1.0, 2.0));
    universe.setBox(pe::Box(0.25, 1.0, 2.0));
    REQUIRE(universe.getVolume() == 0.5);
    // check empty stuff
    REQUIRE(universe.getClusters().size() == 0);
    REQUIRE(universe.getMolecules(2).size() == 0);
    REQUIRE(universe.getChainsWithCrosslinker(2).size() == 0);
    REQUIRE(universe.determineEffectiveFunctionalityPerType().size() == 0);
    REQUIRE(universe.computeWeightFractions().size() == 0);
    REQUIRE(universe.computeMeanBondLength() == 0.0);
    REQUIRE(universe.computeBondLengths().size() == 0);
    REQUIRE(universe.computeMeanEndToEndDistance(2) == 0.0);
    REQUIRE(universe.computeMeanSquareEndToEndDistance(2) == 0.0);
    REQUIRE(universe.computeEndToEndDistances(2).size() == 0);
    std::vector<std::vector<igraph_integer_t>> edgesOfLoops;
    REQUIRE(universe.findLoops(2, -1, false, &edgesOfLoops).size() == 0);
  }

  SECTION("resizing bigger changes volume")
  {
    universe.setBoxLengths(1.0, 1.0, 1.0);
    REQUIRE(universe.getVolume() == 1.0);
    universe.setBox(pe::Box(2.0, 1.0, 2.0));
    REQUIRE(universe.getVolume() == 4.0);
    universe.setBox(pe::Box(-1.0, 1.0, 0.0, 1.0, 0.0, 2.0));
    REQUIRE(universe.getVolume() == 4.0);
  }

  SECTION("resizing to random box lengths updates volume")
  {
    const double scale = GENERATE(take(5, random(0.5, 10.0)));
    CAPTURE(scale);
    universe.setBox(pe::Box(scale, 2.0 * scale, 0.5 * scale));
    REQUIRE(universe.getVolume() ==
            Catch::Approx(scale * (2.0 * scale) * (0.5 * scale)));
  }
}

TEST_CASE("Universe can be used", "[entity][Universe]")
{
  std::cout << "Running test \"Universe can be used\"" << std::endl;

  pe::Universe universe = pe::Universe(1.0, 1.0, 1.0);

  SECTION("Loop Entanglements are detected")
  {
    /**
     * The system looks like this (in terms of bonds, not 3D placement):
     *
     * 1-2
     * | |
     * 4-3
     *
     * 5-6
     * | |
     * 8-7
     */
    universe.setBox(pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0));
    universe.addAtoms({ { 1, 2, 3, 4, 5, 6, 7, 8 } },
                      // id
                      { { 1, 1, 1, 2, 1, 2, 2, 1 } },
                      // type
                      { { -5, 5, 5, -5, 7, 1, 1, 7 } },
                      // x
                      { { -5, -5, 5, 5, 0, 0, 0, 0 } },
                      // y
                      { { 1, 1, 1, 1, -5, -5, 5, 5 } },
                      // z
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } },
                      // nx
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } },
                      // ny
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } } // nz
    );
    universe.addBonds(8,
                      { { 1, 2, 3, 4, 5, 6, 7, 8 } },
                      { { 2, 3, 4, 1, 6, 7, 8, 5 } },
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } },
                      false,
                      false);
    REQUIRE(universe.getNrOfBonds() == 8);
    const std::vector<igraph_integer_t> empty;
    std::vector<igraph_integer_t> loop1;
    std::vector<igraph_integer_t> loop2;
    size_t expectedSize = 0;
    bool exactMatch = true;
    std::tie(loop1, loop2, expectedSize, exactMatch) =
      GENERATE(table<std::vector<igraph_integer_t>,
                     std::vector<igraph_integer_t>,
                     size_t,
                     bool>({
        { {}, {}, 0, true },
        { { 1, 2, 7 }, { 0, 3, 6 }, 0, true },
        { { 0, 1, 2 }, { 5, 7, 6 }, 0, true },
        { { 0, 1, 2, 3 }, { 4, 5, 6, 7 }, 1, true },
        { { 4, 5, 6, 7 }, { 0, 1, 2, 3 }, 1, true },
      }));
    const std::vector<pe::LoopIntersectionInfo> entanglements =
      universe.findLoopEntanglements(loop1, loop2, empty, empty);
    if (exactMatch) {
      CHECK(entanglements.size() == expectedSize);
    } else {
      CHECK(entanglements.size() > expectedSize);
    }

    SECTION("Validation, PBC-straddling, and reverse-wrapping cancellation")
    {
      CHECK_THROWS_AS(universe.findLoopEntanglements(
                        { 0, 1, 2, 3 }, { 4, 5, 6, 7 }, { 0, 1 }, empty),
                      std::invalid_argument);
      CHECK(
        universe.findLoopEntanglements({ 0, 1 }, { 4, 5, 6, 7 }, empty, empty)
          .empty());

      // Shifted periodic copy of loop2 straddles the box boundary and still
      // links loop1
      pe::Universe pbcU(10.0, 10.0, 10.0);
      pbcU.addAtoms({ 10, 11, 12, 13, 14, 15, 16, 17 },
                    std::vector<int>(8, 1),
                    { -2.0, 2.0, 2.0, -2.0, 0.0, 4.0, 4.0, 0.0 },
                    { -2.0, -2.0, 2.0, 2.0, 0.0, 0.0, 0.0, 0.0 },
                    { 0.0, 0.0, 0.0, 0.0, -2.0, -2.0, 2.0, 2.0 },
                    std::vector<int>(8, 0),
                    std::vector<int>(8, 0),
                    std::vector<int>(8, 0));
      pbcU.addBonds({ 10, 11, 12, 13, 14, 15, 16, 17 },
                    { 11, 12, 13, 10, 15, 16, 17, 14 });
      const std::vector<pe::LoopIntersectionInfo> pbcHits =
        pbcU.findLoopEntanglements(
          { 0, 1, 2, 3 }, { 4, 5, 6, 7 }, empty, empty);
      REQUIRE(pbcHits.size() == 1);
      CHECK(pbcHits[0].involvedAtoms.size() == 4);
    }
  }

  SECTION("Molecules with crossLinkers are found")
  {
    universe.setBox(pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0));
    /**
    # The system looks like this (in terms of bonds, not 3D placement):
    # 1-2-3-*6
    # |      |
    # *7-5---|
    # 8
    #
    # *4
    */
    universe.addAtoms({ { 1, 2, 3, 4, 5, 6, 7, 8 } },
                      // id
                      { { 1, 1, 1, 2, 1, 2, 2, 1 } },
                      // type
                      { { 1.25, 2, 3, 1.01, 2, 4, 1, 1 } },
                      // x
                      { { 1, 1, 1, 4.01, 2, 1, 2, 3 } },
                      // y
                      { { 1, 1, 1, 1.01, 1, 1, 1, 1 } },
                      // z
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } },
                      // nx
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } },
                      // ny
                      { { 1, 1, 1, 1, 1, 1, 1, 1 } } // nz
    );
    universe.addBonds(7,
                      { { 1, 2, 3, 6, 5, 7, 7 } },
                      { { 2, 3, 6, 5, 7, 1, 8 } },
                      { { 1, 1, 1, 1, 1, 1, 11 } });

    SECTION("Graph copy can be accessed")
    {
      igraph_t graph = universe.getCopyOfGraph();
      CHECK(static_cast<size_t>(igraph_vcount(&graph)) ==
            universe.getNrOfAtoms());
      CHECK(static_cast<size_t>(igraph_ecount(&graph)) ==
            universe.getNrOfBonds());
      igraph_integer_t degree;
      igraph_degree_1(&graph, &degree, 0, IGRAPH_ALL, IGRAPH_LOOPS_TWICE);
      CHECK(degree == 2);
      igraph_destroy(&graph);
    }

    SECTION("Atoms can be replaced")
    {
      REQUIRE_THROWS(universe.replaceAtom(2, universe.getAtom(3)));
      pe::Atom replacementAtom = pe::Atom(2, 2, 1.23, 1.23, 1.23, 0, 0, 0);
      universe.replaceAtom(2, replacementAtom);
      pe::Atom replacedAtom = universe.getAtom(2);
      REQUIRE(replacedAtom == replacementAtom);
    }

    SECTION("Atom types are counted")
    {
      std::map<int, int> atomCounts = universe.countAtomTypes();
      REQUIRE(atomCounts.size() == 2);
      REQUIRE(atomCounts[1] == 5);
      REQUIRE(atomCounts[2] == 3);
    }

    SECTION("Shortest paths are found")
    {
      std::vector<pe::Atom> path = universe.getShortestPath(0, 2);
      REQUIRE(path.size() == 3);
    }

    SECTION("Masses are persisted in session")
    {
      std::map<int, double> weightFractions = universe.computeWeightFractions();
      CHECK(!weightFractions.empty());
      CHECK(weightFractions[2] ==
            (3. / 8.)); // without masses, the default is 1.0 per type
      std::map<int, double> masses = universe.getMasses();
      REQUIRE(masses.size() == 0);
      masses[1] = 1.0;
      masses[2] = 2.0;
      universe.setMasses(masses);
      std::map<int, double> newMasses = universe.getMasses();
      CHECK(newMasses[1] == 1.0);
      CHECK(newMasses[2] == 2.0);
      weightFractions = universe.computeWeightFractions();
      CHECK(weightFractions[1] == (5.0 * 1.0) / (3.0 * 2.0 + 5.0 * 1.0));
      CHECK(weightFractions[2] == (2.0 * 3.0) / (3.0 * 2.0 + 5.0 * 1.0));
      CHECK(universe.computeTotalMass() == Catch::Approx(5 * 1.0 + 3 * 2.0));
      std::map<int, double> otherMasses(masses);
      otherMasses[2] = 0.0;
      CHECK(otherMasses[2] == 0.0);
      CHECK(universe.computeTotalMassWithMasses(otherMasses) ==
            Catch::Approx(5 * 1.0));
    }

    SECTION("Bonds can be removed")
    {
      int bondsBefore = universe.getNrOfBonds();
      REQUIRE(bondsBefore == 7);
      universe.writeGraphToFile("test-graph.gml");
      REQUIRE_THROWS(universe.removeBonds({ {} }, { { 1, 2, 3 } }));
      universe.removeBonds({ { 1, 2, 3 } }, { { 2, 3, 6 } });
      CHECK(universe.getNrOfBonds() == static_cast<size_t>(bondsBefore - 3));
    }

    SECTION("Get bonds returns")
    {
      std::map<std::string, std::vector<long int>> edges = universe.getEdges();
      CHECK(edges["edge_from"][0] == 1 - 1);
      CHECK(edges["edge_to"][0] == 2 - 1);
      std::map<std::string, std::vector<long int>> bonds = universe.getBonds();
      CHECK(bonds.at("bond_from")[0] == 1);
      CHECK(bonds.at("bond_to")[0] == 2);
      CHECK(bonds["bond_from"].size() == bonds["bond_to"].size());
      CHECK(bonds["bond_from"].size() == edges["edge_to"].size());
      CHECK(bonds["bond_from"].size() == edges["edge_from"].size());
      CHECK(bonds["bond_from"].size() == 7);
      CHECK(bonds["bond_from"][3] ==
            universe.getAtomIdByIdx(edges["edge_from"][3]));
      CHECK(bonds["bond_to"][3] ==
            universe.getAtomIdByIdx(edges["edge_to"][3]));
      CHECK(universe.getIdxByAtomId(bonds["bond_from"][2]) ==
            edges["edge_from"][2]);
      CHECK(universe.getIdxByAtomId(bonds["bond_to"][2]) ==
            edges["edge_to"][2]);
      CHECK(bonds["bond_type"][5] == 1);
      CHECK(universe.getEdgePropertyValue<int>("type", 5) == 1);
      CHECK(bonds["bond_type"][6] == 11);
      // get atoms with type returns
      SECTION("getAtomsOfType returns expected counts")
      {
        int atomType = 0;
        size_t expectedCount = 0;
        std::tie(atomType, expectedCount) =
          GENERATE(table<int, size_t>({ { 2, 3 }, { 1, 5 }, { 0, 0 } }));
        CAPTURE(atomType);
        CHECK(universe.getAtomsOfType(atomType).size() == expectedCount);
      }
    }

    SECTION("internal lengths are computed correctly")
    {
      REQUIRE(universe.computeMeanBondLength() == Catch::Approx(1.1452634834));
      std::vector<double> lengths = universe.computeBondLengths();
      std::vector<Eigen::Vector3d> vecs = universe.computeBondVectors();
      REQUIRE(lengths.size() == vecs.size());
      for (size_t i = 0; i < lengths.size(); i++) {
        CHECK(lengths[i] == Catch::Approx(vecs[i].norm()));
      }

      const std::vector<pe::Molecule>& chains =
        universe.getChainsWithCrosslinker(2);
      REQUIRE(chains.size() == 3);
      REQUIRE(chains[0].computeEndToEndDistance() == Catch::Approx(sqrt(10.0)));
      REQUIRE(
        universe.computeMeanEndToEndDistance(2) ==
        Catch::Approx((2.0 / 3.0) * sqrt(9.0 + 1.0) + (1.0 / 3.0) * sqrt(1.0)));
      REQUIRE(universe.computeDxs({ { 7, 6 } }, { { 6, 7 } }).size() == 2);
      std::vector<double> zeros;
      zeros.push_back(0.0);
      zeros.push_back(0.0);
      REQUIRE(universe.computeDzs({ { 7, 6 } }, { { 6, 7 } }) == zeros);
      std::vector<double> dys;
      dys.push_back(-1.0);
      dys.push_back(1.0);
      REQUIRE(universe.computeDys({ { 7, 6 } }, { { 6, 7 } }) == dys);
    }

    SECTION("get angles returns")
    {
      REQUIRE(universe.getAngles()["angle_from"].size() == 0);
      std::map<std::string, std::vector<long int>> detectedAngles =
        universe.detectAngles();
      REQUIRE(detectedAngles["angle_from"].size() == 8);
      std::vector<int> angleTypes;
      angleTypes.reserve(detectedAngles["angle_from"].size());
      for (size_t i = 0; i < detectedAngles["angle_from"].size(); i++) {
        angleTypes.push_back(1);
      }
      universe.addAngles(detectedAngles["angle_from"],
                         detectedAngles["angle_via"],
                         detectedAngles["angle_to"],
                         angleTypes);
      CHECK(detectedAngles["angle_from"][0] == 2);
      CHECK(detectedAngles["angle_to"][0] == 7);
      CHECK(detectedAngles["angle_via"][0] == 1);
      REQUIRE(universe.getAngles()["angle_from"].size() == 8);

      // angles can be computed correctly
      std::vector<double> angles = universe.computeAngles();
      REQUIRE(angles.size() == 8);
      CHECK(Catch::Approx(angles[0]) == 1.815770741);
    }

    SECTION("get dihedral angles returns")
    {
      REQUIRE(universe.getDihedralAngles()["dihedral_angle_from"].size() == 0);
      std::map<std::string, std::vector<long int>> detectedAngles =
        universe.detectDihedralAngles();
      REQUIRE(detectedAngles["dihedral_angle_from"].size() == 8);
      std::vector<int> angleTypes;
      angleTypes.reserve(detectedAngles["dihedral_angle_from"].size());
      for (size_t i = 0; i < detectedAngles["dihedral_angle_from"].size();
           i++) {
        angleTypes.push_back(1);
      }
      universe.addDihedralAngles(detectedAngles["dihedral_angle_from"],
                                 detectedAngles["dihedral_angle_via1"],
                                 detectedAngles["dihedral_angle_via2"],
                                 detectedAngles["dihedral_angle_to"],
                                 angleTypes);
      REQUIRE(universe.getDihedralAngles()["dihedral_angle_from"].size() == 8);
    }

    SECTION("get atoms returns")
    {
      // get atoms with type returns atoms with properties
      std::vector<pe::Molecule> molecules = universe.getMolecules(2);
      REQUIRE(molecules[0].getAtomsOfType(1).size() == 3);
      REQUIRE(molecules[1].getAtomsOfType(1)[0].getId() == 5);
      REQUIRE(molecules[2].getAtomsOfType(1)[0].getType() == 1);
      // get molecules allows to fetch atoms with degree
      SECTION("getAtomsOfDegree returns expected counts")
      {
        int degree = 0;
        size_t expectedCount = 0;
        std::tie(degree, expectedCount) =
          GENERATE(table<int, size_t>({ { 2, 1 }, { 1, 2 }, { 0, 0 } }));
        CAPTURE(degree);
        REQUIRE(molecules[0].getAtomsOfDegree(degree).size() == expectedCount);
      }
      //
      REQUIRE_THROWS(universe.getAtomByVertexIdx(999));
    }

    SECTION("get atoms with crossLinkers returns")
    {
      // get atoms with crossLinkers returns
      const std::vector<pe::Molecule>& chains =
        universe.getChainsWithCrosslinker(2);
      REQUIRE(chains.size() == 3);
      REQUIRE(chains[0].getAtoms()[0].getId() == 1);
      REQUIRE(chains[0].getAtoms()[0].getX() == 1.25);
      REQUIRE(chains[0].getNrOfAtoms() == 5);
      REQUIRE(chains[0].getKey() == "1-2-3-6-7");
      REQUIRE(chains[0].getAtomsOfType(2).size() == 2);
      //
      std::map<int, int> functionalityPerType =
        universe.determineFunctionalityPerType();
      REQUIRE(functionalityPerType[1] == 2);
      REQUIRE(functionalityPerType[2] == 3);
      REQUIRE(functionalityPerType.size() == 2);
      //
      SECTION("chains[0] getAtomsOfDegree returns expected counts")
      {
        int degree = 0;
        size_t expectedCount = 0;
        std::tie(degree, expectedCount) =
          GENERATE(table<int, size_t>({ { 2, 3 }, { 1, 2 }, { 0, 0 } }));
        CAPTURE(degree);
        REQUIRE(chains[0].getAtomsOfDegree(degree).size() == expectedCount);
      }
    }

    SECTION("Loops are found")
    {
      std::map<int, std::vector<std::vector<pe::Atom>>> loops =
        universe.findLoopsOfAtoms(2, -1, true);
      REQUIRE(pylimer_tools::utils::map_has_key(loops, 2));
      REQUIRE(loops.size() == 1);

      std::map<std::string, std::vector<long int>> allBonds =
        universe.getBonds();
      std::vector<long int> bondsOf1;
      std::vector<long int> bondsOf2;
      for (size_t i = 0; i < allBonds["bond_from"].size(); ++i) {
        if (allBonds["bond_from"][i] == 1) {
          bondsOf1.push_back(allBonds["bond_to"][i]);
        }
        if (allBonds["bond_from"][i] == 2) {
          bondsOf2.push_back(allBonds["bond_to"][i]);
        }
      }
      REQUIRE(bondsOf1.size() == 2);
      REQUIRE_THAT(
        bondsOf1,
        Catch::Matchers::UnorderedEquals(std::vector<long int>{ 2, 7 }));
      REQUIRE(bondsOf2.size() == 1);
      REQUIRE(bondsOf2[0] == 3);
      REQUIRE(universe
                .getEdgeIdsFromTo(universe.getIdxByAtomId(1),
                                  universe.getIdxByAtomId(2))
                .size() == 1);
      std::vector<pe::Atom> minimalLoop1 =
        universe.findMinimalOrderLoopFrom(1, 2, -1, false);
      REQUIRE(minimalLoop1.size() == 6);
      // translate to ids for simpler matching
      std::vector<int> minimalLoopIds;
      minimalLoopIds.reserve(minimalLoop1.size());
      for (pe::Atom a : minimalLoop1) {
        minimalLoopIds.push_back(a.getId());
      }
      REQUIRE(*std::max_element(minimalLoopIds.begin(), minimalLoopIds.end()) ==
              7);
      REQUIRE(*std::min_element(minimalLoopIds.begin(), minimalLoopIds.end()) ==
              1);
      REQUIRE_THAT(minimalLoopIds, Catch::Matchers::VectorContains(2));
    }

    SECTION("Clusters are found")
    {
      std::vector<pe::Universe> clusters = universe.getClusters();
      REQUIRE(clusters.size() == 2);
      REQUIRE(clusters[1].getAtoms()[0].getId() == 4);
      REQUIRE_THROWS(clusters[0].getMolecules(-1)[0].getAtomsLinedUp());
    }

    SECTION("Loops are found in reduced universe")
    {
      /**
       * @brief increase system size, reduce to x-linkers, test
       *
       * The system looks like this (in terms of bonds, not 3D placement):
       *
       * 1-2-3-*6
       * |      |
       * *7-5---|
       * 8
       *
       * *4=9
       *
       * 10
       */
      universe.addAtoms({ { 9, 10 } },
                        { { 1, 1 } },
                        { { 0.0, 0.0 } },
                        { { 1.0, 0.0 } },
                        { { 1.0, 0.0 } },
                        { { 0, 1 } },
                        { { 0, 1 } },
                        { { 0, 1 } });
      universe.addBonds(
        2, { { 4, 9 } }, { { 9, 4 } }, { { 1, 1 } }, false, false);
      REQUIRE(universe.getNrOfBonds() == 2 + 7);
      pe::Universe reducedUniverse = universe.getNetworkOfCrosslinker(2);
      REQUIRE(reducedUniverse.getNrOfAtoms() == 3);
      std::map<int, std::vector<std::vector<pe::Atom>>> loops =
        reducedUniverse.findLoopsOfAtoms(2, -1);
      REQUIRE(loops.size() == 2);
      REQUIRE(reducedUniverse.getPropertyValues<int>("id").size() == 3);
      REQUIRE(reducedUniverse.getAtomTypes().size() == 3);
      for (const std::pair<const int, std::vector<std::vector<pe::Atom>>>&
             myPair : loops) {
        for (const std::vector<pe::Atom>& loop : myPair.second) {
          REQUIRE(loop.size() == static_cast<size_t>(myPair.first));
        }
      }
      REQUIRE(loops[1][0][0].getId() == 4);
      REQUIRE(loops[1].size() == 1);
      REQUIRE(loops[2].size() == 1);
      REQUIRE_THAT(loops[2][0],
                   Catch::Matchers::UnorderedEquals(std::vector<pe::Atom>{
                     reducedUniverse.getAtom(6), reducedUniverse.getAtom(7) }));
      std::map<std::string, std::vector<long int>> bonds =
        reducedUniverse.getBonds();
      REQUIRE_THAT(
        bonds["bond_from"],
        Catch::Matchers::UnorderedEquals(std::vector<long int>{ 4, 6, 6 }));
      REQUIRE_THAT(
        bonds["bond_to"],
        Catch::Matchers::UnorderedEquals(std::vector<long int>{ 4, 7, 7 }));
      REQUIRE(reducedUniverse.getNrOfBonds() == 3);

      // second-order loop (in reduced universe)
      REQUIRE(reducedUniverse
                .getEdgeIdsFromTo(reducedUniverse.getIdxByAtomId(6),
                                  reducedUniverse.getIdxByAtomId(7))
                .size() == 2);
      // second-order loop in full universe
      REQUIRE(universe
                .getEdgeIdsFromTo(universe.getIdxByAtomId(4),
                                  universe.getIdxByAtomId(9))
                .size() == 2);
      REQUIRE_THROWS(reducedUniverse.findMinimalOrderLoopFrom(4, 9, -1, false));

      SECTION("findMinimalOrderLoopFrom finds minimal loops")
      {
        bool useReduced = true;
        long int fromId = 0;
        long int toId = 0;
        size_t expectedLoopSize = 0;
        std::tie(useReduced, fromId, toId, expectedLoopSize) =
          GENERATE(table<bool, long int, long int, size_t>({
            { true, 6, 7, 2 },
            { false, 6, 5, 6 },
            { true, 4, 4, 1 },
            { false, 4, 9, 2 },
          }));
        CAPTURE(useReduced, fromId, toId);
        const pe::Universe& targetUniverse =
          useReduced ? reducedUniverse : universe;
        const std::vector<pe::Atom> minimalLoop =
          targetUniverse.findMinimalOrderLoopFrom(fromId, toId, -1, false);
        REQUIRE(minimalLoop.size() == expectedLoopSize);
      }
    }

    SECTION("Infinite Strands are found")
    {
      universe.setBoxLengths(4.0, 4.0, 2.0);
      REQUIRE(universe.hasInfiniteStrand(2, -1) == false);
      universe.addBonds(2, { { 8, 4 } }, { { 4, 1 } });
      std::map<int, std::vector<std::vector<pe::Atom>>> loops =
        universe.findLoopsOfAtoms(2, -1);
      CHECK(loops.size() == 2);
      CHECK(universe.hasInfiniteStrand(2, -1) == true);
      CHECK(universe.getMeanStrandLength(2) ==
            Catch::Approx(static_cast<double>(3 + 1 + 1) / 3.0));
    }

    SECTION("Reduction to Crosslinker-verse works")
    {
      pe::Universe reducedUniverse = universe.getNetworkOfCrosslinker(2);
      REQUIRE(reducedUniverse.getNrOfAtoms() == 3);
      REQUIRE(reducedUniverse.getAtomsOfType(2).size() == 3);

      std::map<std::string, std::vector<long int>> edges =
        reducedUniverse.getEdges();

      REQUIRE(reducedUniverse.getNrOfBonds() == 2);
      REQUIRE(edges.at("edge_from").size() == 2);
      REQUIRE(edges.at("edge_to").size() == 2);
      REQUIRE(edges.at("edge_from")[0] == 1);
      REQUIRE(edges.at("edge_to")[0] == 2);
      REQUIRE(edges.at("edge_from")[1] == 1);
      REQUIRE(edges.at("edge_to")[1] == 2);

      pe::Atom atom = reducedUniverse.getAtom(4);
      REQUIRE(atom.getX() == 1.01);
      REQUIRE(atom.getY() == 4.01);
      REQUIRE(atom.getZ() == 1.01);

      SECTION("Copy constructors/assignment work")
      {
        pe::Universe newUniverse = pe::Universe(universe);
        newUniverse = reducedUniverse;
        REQUIRE(newUniverse.getNrOfBonds() == 2);
        REQUIRE(reducedUniverse.getNrOfAtoms() == 3);
        REQUIRE(newUniverse.getNrOfAtoms() == 3);
      }
    }

    SECTION("Computations work")
    {
      universe.setBoxLengths(10.0, 10.0, 10.0);

      // To understand where the following computations are coming from
      const std::vector<pe::Molecule>& chains =
        universe.getChainsWithCrosslinker(2);
      REQUIRE(chains.size() == 3);
      REQUIRE(chains[0].getKey() == "1-2-3-6-7");
      REQUIRE(chains[1].getKey() == "5-6-7");
      REQUIRE(chains[2].getKey() == "7-8");

      std::vector<double> endToEndDistances =
        universe.computeEndToEndDistances(2);
      CHECK(endToEndDistances.size() == 3);
      CHECK(endToEndDistances[0] == chains[0].computeEndToEndDistance());
      CHECK(endToEndDistances[0] == Catch::Approx(sqrt(3.0 * 3.0 + 1.0 * 1.0)));
      CHECK(endToEndDistances[1] == chains[1].computeEndToEndDistance());
      CHECK(endToEndDistances[1] == Catch::Approx(sqrt(3.0 * 3.0 + 1.0 * 1.0)));
      CHECK(endToEndDistances[2] == chains[2].computeEndToEndDistance());
      CHECK(endToEndDistances[2] == 1.0);
      CHECK(universe.computeMeanEndToEndDistance(2) ==
            Catch::Approx((2.0 * sqrt(3.0 * 3.0 + 1.0 * 1.0) + 1.0) / 3.0));
      CHECK(universe.computeMeanSquareEndToEndDistance(2) ==
            Catch::Approx((2.0 * (3.0 * 3.0 + 1.0 * 1.0) + 1.0) / 3.0));
    }
  }

  SECTION("Molecule Types are determined correctly")
  {
    /**
    # The system looks like this (in terms of bonds, not 3D placement):
    # 1-2-3
    #
    # *7-*6-5
    */
    universe.addAtoms({ { 1, 2, 3, 5, 6, 7 } },
                      // id
                      { { 1, 1, 1, 1, 2, 2 } },
                      // type
                      { { 3, 2, 2, 2, 2, 2 } },
                      // x
                      { { 1, 1, 1, 1, 1, 1 } },
                      // y
                      { { 1, 1, 1, 1, 1, 1 } },
                      // z
                      { { 1, 1, 1, 1, 1, 1 } },
                      // nx
                      { { 1, 1, 1, 1, 1, 1 } },
                      // ny
                      { { 1, 1, 1, 1, 1, 1 } } // nz
    );
    universe.addBonds(4, { { 1, 2, 5, 6 } }, { { 2, 3, 6, 7 } });
    CHECK(universe.getNrOfBonds() == 4);
    CHECK(universe.getMolecules(2).size() == 2);
    CHECK(universe.getChainsWithCrosslinker(2).size() == 3);
    CHECK(universe.computeFunctionalityForVertex(universe.getIdxByAtomId(1)) ==
          1);
    CHECK(universe.computeFunctionalityForAtom(1) == 1);
    CHECK(universe.getAtomsConnectedTo(universe.getIdxByAtomId(1)).size() == 1);
    // Copy by value intentionally: setBoxLengths() below invalidates the
    // cached Molecule vector.
    const std::vector<pe::Molecule> chains =
      universe.getChainsWithCrosslinker(2);
    CHECK(chains.size() == 3);
    CHECK(chains[0].getNrOfAtoms() == 3);
    CHECK(chains[0].getType() == pe::MoleculeType::FREE_CHAIN);
    CHECK(chains[1].getNrOfAtoms() == 2);
    CHECK(chains[1].getType() == pe::MoleculeType::DANGLING_CHAIN);
    CHECK(chains[2].getNrOfAtoms() == 2);
    // other checks
    CHECK(chains[0].getKey() == "1-2-3");
    CHECK(chains[1].getKey() == "5-6");
    CHECK(chains[2].getKey() == "6-7");
    universe.setBoxLengths(3.0, 3.0, 3.0);
    CHECK(universe.determineEffectiveFunctionalityPerType()[2] ==
          (1. + 2.) / 2.);
    CHECK(chains[0].computeEndToEndDistance() == 1.0);
    CHECK(chains[1].computeEndToEndDistance() == 0.0);
    CHECK(universe.computeMeanEndToEndDistance(2) == 1.0);
    CHECK(universe.computeMeanSquareEndToEndDistance(2) == 1.0);

    SECTION("Primary loops too")
    {
      // instead of rewriting above tests,
      // let's just add new atoms & bonds.
      // the resulting new structure will look like this (in terms of bonds, not
      // 3D placement):
      // 1-2-3
      //
      // 9-8
      // | |
      // ↳-*7-*6-5
      universe.addAtoms({ { 8, 9 } },
                        // id
                        { { 1, 1 } },
                        // type
                        { { 0, 1 } },
                        // x
                        { { 2, 3 } },
                        // y
                        { { 0, 0 } },
                        // z
                        { { 1, 1 } },
                        // nx
                        { { 1, 1 } },
                        // ny
                        { { 1, 1 } } // nz
      );
      universe.addBonds(3, { { 7, 8, 9 } }, { { 8, 9, 7 } });
      CHECK(universe.getNrOfBonds() == 7);
      const std::vector<pe::Molecule>& newChains =
        universe.getChainsWithCrosslinker(2);
      CHECK(newChains.size() == 4);
      CHECK(newChains[2].getType() == pe::MoleculeType::PRIMARY_LOOP);
      CHECK(newChains[2].getKey() == "7-8-9");
    }
  }

  SECTION("PolyDispersity Calculation")
  {
    SECTION("Literature system")
    {
      // as taken from https://www.pslc.ws/macrog/average.htm
      std::vector<int> nrOfMolecules = {
        { 1, 3, 5, 8, 10, 13, 20, 13, 10, 8, 5, 3, 1 }
      };
      std::vector<double> massOfMolecules = {
        { 8, 7.5, 7, 6.5, 6, 5.5, 5, 4.5, 4, 3.5, 3., 2.5, 2 }
      };

      std::map<int, double> weights;
      int currentId = 0;

      std::vector<double> oneZeroDouble = getVectorWithOne<double>(0.0);
      std::vector<int> oneZeroInt = getVectorWithOne(0);

      // first, add these molecules as single atoms to the universe
      for (size_t i = 0; i < nrOfMolecules.size(); ++i) {
        std::vector<int> type;
        type.push_back(i);
        // this is slow and could easily be optimized, but whatever
        for (int j = 0; j < nrOfMolecules[i]; ++j) {
          std::vector<long int> atomId;
          atomId.push_back(currentId);
          universe.addAtoms(atomId,
                            type,
                            oneZeroDouble,
                            oneZeroDouble,
                            oneZeroDouble,
                            oneZeroInt,
                            oneZeroInt,
                            oneZeroInt);
          currentId += 1;
        }
        weights.emplace(i, massOfMolecules[i] * 100000.);
      }
      universe.setMasses(weights);
      // some asserts that everything has been correcly set by the test
      CHECK(universe.getMolecules(-1).size() == 100);
      CHECK(currentId == 100);
      // then, do the calculation
      CHECK(universe.computeTotalMass() == Catch::Approx(50000000));
      CHECK(universe.computeNumberAverageMolecularWeight(-1) ==
            Catch::Approx(500000));
      CHECK(universe.computeWeightAverageMolecularWeight(-1) ==
            Catch::Approx(531600));
      CHECK(universe.computePolydispersityIndex(-1) == Catch::Approx(1.0632));
    }

    SECTION("System to zero out")
    {
      // other system
      std::vector<double> oneZeroDouble = getVectorWithOne<double>(0.0);
      std::vector<int> oneZeroInt = getVectorWithOne(0);

      pe::Universe universe2 = pe::Universe(10., 10., 10.);
      std::map<int, double> weights2;
      weights2.emplace(1, 1.0);
      weights2.emplace(2, 3.0);
      universe2.setMasses(weights2);
      std::vector<int> type;
      type.push_back(1);
      long int currentId = 0;
      for (size_t i = 0; i < 10; ++i) {
        for (size_t j = 0; j < 10; ++j) {
          currentId += 1;
          universe2.addAtoms(getVectorWithOne<long int>(currentId),
                             type,
                             oneZeroDouble,
                             oneZeroDouble,
                             oneZeroDouble,
                             oneZeroInt,
                             oneZeroInt,
                             oneZeroInt);
          if (j > 0) {
            universe2.addBonds(getVectorWithOne<long int>(currentId),
                               getVectorWithOne<long int>(currentId - 1));
          }
        }
        CHECK(universe2.computePolydispersityIndex(-1) == Catch::Approx(1.0));
      }
      // add crosslinkers
      SECTION("With crosslinkers")
      {
        std::vector<int> type2 = getVectorWithOne(2);
        for (size_t i = 0; i < 10; ++i) {
          currentId += 1;
          universe2.addAtoms(getVectorWithOne<long int>(currentId),
                             type2,
                             oneZeroDouble,
                             oneZeroDouble,
                             oneZeroDouble,
                             oneZeroInt,
                             oneZeroInt,
                             oneZeroInt);
        }
        CHECK(universe2.computePolydispersityIndex(2) == Catch::Approx(1.0));
      }
    }
  }

  SECTION("Local Density Computation")
  {
    const pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
    universe.setBox(box);
    universe.addAtoms({ { 1, 2, 3, 4, 5, 6, 7, 8 } },
                      // id
                      { { 2, 1, 1, 1, 2, 1, 1, 1 } },
                      // type
                      { { 1., 2., 3., 4., 9., -10., -9., -8. } },
                      // x
                      { { 1., 2., 3., 4., 9., -10., -9., -8. } },
                      // y
                      { { 1., 2., 3., 4., 9., -10., -9., -8. } },
                      // z
                      { { 0, 0, 0, 0, 1, 2, 2, 2 } },
                      // nx
                      { { 0, 0, 0, 0, 1, 2, 2, 2 } },
                      // ny
                      { { 0, 0, 0, 0, 1, 2, 2, 2 } } // nz
    );

    std::vector<double> distances = { 0., 1., 2., 3. };
    std::vector<size_t> result = universe.countAtomsInSkinDistance(distances);
    CHECK(result.size() == distances.size() - 1);
    CHECK(result.size() == 3);
    CHECK(result[0] == 0);
    // num neighbours between 1. and 2. (sqrt(3))
    CHECK(result[1] == 12);
    CHECK(result[2] == 0);
  }
}

TEST_CASE("Universe can be decomposed", "[Universe][entity]")
{
  std::cout << "Running test \"Universe can be decomposed\"" << std::endl;
  size_t nrOfBeads = 30;
  size_t nrOfBeadsPerChain = 3;
  pe::Universe universe =
    pe::Universe(nrOfBeads * 10.0, nrOfBeads * 10.0, nrOfBeads * 10.0);
  std::vector<double> xPositions, yPositions, zPositions;
  std::vector<int> atomTypes, zeroInts;
  std::vector<long int> atomIds;
  std::vector<long int> bondFrom, bondTo;
  double offset = 10.0;
  for (int i = 0; i < static_cast<int>(nrOfBeads); ++i) {
    xPositions.push_back(i * 1.0 + offset);
    yPositions.push_back(0.1 * static_cast<double>(i % 4 - i % 3) +
                         offset); // /!\ i needs to be int, not unsigned!
    zPositions.push_back(0.1 * static_cast<double>(i % 5 - i % 7) + offset); //
    atomIds.push_back(i);
    atomTypes.push_back(static_cast<size_t>(i) % nrOfBeadsPerChain == 0 ? 2
                                                                        : 1);
    zeroInts.push_back(0);
    if (i > 0) {
      bondFrom.push_back(i - 1);
      bondTo.push_back(i);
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
  REQUIRE(universe.getNrOfAtoms() == nrOfBeads);
  REQUIRE(universe.getNrOfBonds() == nrOfBeads - 1);
  //

  CHECK(universe.getChainsWithCrosslinker(2).size() == 10);

  SECTION("Also with secondary, primary, or multiple loops")
  {
    std::vector<long int> extraFrom;
    std::vector<long int> extraTo;
    size_t expectedChains = 0;
    std::tie(extraFrom, extraTo, expectedChains) =
      GENERATE(table<std::vector<long int>, std::vector<long int>, size_t>({
        { { 0 }, { 3 }, 11 },
        { { 0 }, { 0 }, 11 },
        { { 0, 0 }, { 3, 0 }, 12 },
      }));
    CAPTURE(extraFrom, extraTo);
    universe.addBonds(extraFrom, extraTo);
    CHECK(universe.getChainsWithCrosslinker(2).size() == expectedChains);
  }
}

TEST_CASE("Coordinates work")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);

  SECTION("with molecules and lined up")
  {
    /**
     * @brief A grid of two rows, each one bead between the two crosslinkers
     *
     */
    universe.addAtoms(
      { { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 } },
      { { 2, 1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1 } },
      { { 0., 2.5, 5, 7.5, 0.1, 2.5, 5, 7.5, -0.1, 5., 0., 5. } },
      // x with slight (0.1) deviation, so we don't start perfect
      { { 0.1, 0., -0.1, 0., 5., 5., 5., 5., 2.5, 2.5, 7.5, 7.5 } },
      // y
      { { 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. } },
      // z
      { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } },
      { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } },
      { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } });
    universe.addBonds(
      { { 1, 1, 1, 1, 3, 3, 3, 3, 5, 5, 5, 5, 7, 7, 7, 7 } },
      { { 2, 9, 4, 11, 2, 4, 10, 12, 9, 11, 6, 8, 6, 8, 10, 12 } });
    std::vector<pe::Molecule> molecules = universe.getChainsWithCrosslinker(2);

    for (const pe::Molecule& molecule : molecules) {
      CHECK(molecule.getLength() == 3);
      std::vector<pe::Atom> atoms = molecule.getAtomsLinedUp();
      std::vector<igraph_integer_t> alignedVertices =
        molecule.getVerticesLinedUp(2);
      CHECK(alignedVertices.size() ==
            static_cast<size_t>(molecule.getLength()));
      CHECK(atoms.size() == static_cast<size_t>(molecule.getLength()));
      for (size_t i = 0; i < 3; ++i) {
        CHECK(molecule.getIdxByAtomId(atoms[i].getId()) == alignedVertices[i]);
      }
      CHECK(atoms[0].getType() == 2);
      CHECK(atoms[1].getType() == 1);
      CHECK(atoms[2].getType() == 2);
      Eigen::Vector3d tmpDist = molecule.getOverallBondSum(2);
      CHECK(tmpDist[2] == 0.0);
    }

    std::vector<pe::Atom> atomsLinedUp = molecules[0].getAtomsLinedUp();
    CHECK(atomsLinedUp[0].getId() == 1);
    CHECK(atomsLinedUp[1].getId() == 2);
    CHECK(atomsLinedUp[2].getId() == 3);
    Eigen::Vector3d dist = molecules[0].getOverallBondSum(2);
    CHECK(dist[0] == 5.);
    CHECK(dist[1] == -0.2);

    std::vector<igraph_integer_t> alignedVertices =
      molecules[0].getVerticesLinedUp(2);
    Eigen::VectorXd alignedCoordinates = Eigen::VectorXd::Zero(
      3 * static_cast<Eigen::Index>(alignedVertices.size()));
    pe::Box box = universe.getBox();
    Eigen::VectorXd vertexCoordinates =
      molecules[0].getUnwrappedVertexCoordinates(alignedVertices, box);
    molecules[0].getAssumedVertexCoordinates(
      alignedCoordinates, box, alignedVertices);
    CHECK(vertexCoordinates[0] == 0.);
    CHECK(vertexCoordinates[1] == 0.1);
    CHECK(alignedCoordinates[0] == 0.);
    CHECK(alignedCoordinates[1] == 0.1);
    for (size_t i = 0; i < 3; ++i) {
      const Eigen::Index idx = static_cast<Eigen::Index>(3 * i);
      CHECK(alignedCoordinates[idx + 0] == atomsLinedUp[i].getX());
      CHECK(alignedCoordinates[idx + 1] == atomsLinedUp[i].getY());
      CHECK(alignedCoordinates[idx + 2] == atomsLinedUp[i].getZ());
      //
      CHECK(alignedCoordinates[idx + 0] == vertexCoordinates[idx + 0]);
      CHECK(alignedCoordinates[idx + 1] == vertexCoordinates[idx + 1]);
      CHECK(alignedCoordinates[idx + 2] == vertexCoordinates[idx + 2]);
    }
  }

  SECTION("Coordinates are fetched appropriately")
  {
    const pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
    universe.setBox(box);
    universe.addAtoms({ { 1, 2, 3, 4, 5, 6, 7, 8 } },
                      // id
                      { { 2, 1, 1, 1, 2, 1, 1, 1 } },
                      // type
                      { { 1, 2, 3, 4, 9, -10, -9, -8 } },
                      // x
                      { { 1, 2, 3, 4, 9, -10, -9, -8 } },
                      // y
                      { { 1, 2, 3, 4, 9, -10, -9, -8 } },
                      // z
                      { { 0, 0, 0, 0, 1, 2, 2, 2 } },
                      // nx
                      { { 0, 0, 0, 0, 1, 2, 2, 2 } },
                      // ny
                      { { 0, 0, 0, 0, 1, 2, 2, 2 } } // nz
    );
    CHECK(universe.getConnectedAtoms(universe.getAtom(1)).size() == 0);
    std::vector<igraph_integer_t> indices = { { 1, 2, 3 } };
    Eigen::VectorXd coordinates =
      universe.getUnwrappedVertexCoordinates(indices, box);
    CHECK(coordinates.size() == 9);
    for (Eigen::Index i = 0; i < 3; ++i) {
      for (Eigen::Index dir = 0; dir < 3; ++dir) {
        CHECK(coordinates[i * 3 + dir] == i + 2);
      }
    }
    CHECK(universe.getPathLength(0, 3, 0) == 0);
    CHECK(universe.getPathLength(0, 3, 12) == 0);
    CHECK(universe.getUnwrappedPositionVectorForVertex(0, universe.getBox())
            .isApprox(universe.getPositionVectorForVertex(0)));
    CHECK_FALSE(universe.getPositionVectorForVertex(1).isApprox(
      universe.getPositionVectorForVertex(0)));
    CHECK_FALSE(
      universe.getUnwrappedPositionVectorForVertex(5, universe.getBox())
        .isApprox(universe.getPositionVectorForVertex(5)));
  }
}

TEST_CASE("Large universe can be used", "[Universe][entity]")
{
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  const std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  universeSeq.initializeFromDataSequence(
    { { suspectedPath + "/lammps_data_file.out" } });
  CHECK(universeSeq.getLength() == 1);

  pe::Universe universe = universeSeq.atIndex(0);

  SECTION("Edges can be interpolated")
  {
    std::map<std::string, std::vector<long int>> edges = universe.getEdges();
    const std::vector<std::pair<size_t, size_t>> interpolatedEdges1 =
      universe.interpolateEdges(2, 1);
    CHECK(interpolatedEdges1.size() == edges["edge_from"].size());

    const double factor = GENERATE(take(4, random(1.0, 5.0)));
    CAPTURE(factor);
    const std::vector<std::pair<size_t, size_t>> interpolatedEdges =
      universe.interpolateEdges(2, factor);
    size_t expectedSize = 0;
    for (const pe::Molecule& chain : universe.getChainsWithCrosslinker(2)) {
      expectedSize += static_cast<size_t>(
        std::round(static_cast<double>(chain.getNrOfBonds()) * factor));
    }
    CHECK(interpolatedEdges.size() == expectedSize);
  }

  SECTION("Dangling structures can be inferred")
  {
    std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);

    std::vector<pe::MoleculeType> moleculeTypes =
      universe.identifyObviouslyDanglingAtoms();

    for (pe::Molecule m : chains) {
      for (long int atomId : m.getPropertyValues<long int>("id")) {
        igraph_integer_t vertexId = universe.getIdxByAtomId(atomId);
        if (m.getType() == pe::MoleculeType::DANGLING_CHAIN) {
          CHECK(moleculeTypes[static_cast<size_t>(vertexId)] == m.getType());
        } else if (m.getType() == pe::MoleculeType::PRIMARY_LOOP) {
          CHECK(moleculeTypes[static_cast<size_t>(vertexId)] ==
                pe::MoleculeType::UNDEFINED);
        }
      }
    }
  }
}

TEST_CASE("Free & Dangling Chains are identified", "[Universe][entity]")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  std::vector<double> coord =
    pylimer_tools::utils::initializeWithValue(12, 0.0);
  std::vector<long int> ids = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 };
  universe.addAtoms(ids,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    coord,
                    coord,
                    coord,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1));
  // make a four-end-star structure
  // 0-2, 2-5, 6-2, 9-11
  universe.addBonds(
    {
      0,
      1,
      2, // 2
      3,
      4,
      6, // 5
      7,
      8,
      2, // 8
      9,
      10,
    },
    {
      1,
      2,
      3, // 2
      4,
      5,
      7, // 5
      8,
      2,
      9, // 8
      10,
      11,
    });

  SECTION("Free chains are identified with or without dangling-chain fallback")
  {
    bool distinguishFree = true;
    pe::MoleculeType expectedType = pe::MoleculeType::FREE_CHAIN;
    std::tie(distinguishFree, expectedType) =
      GENERATE(table<bool, pe::MoleculeType>({
        { true, pe::MoleculeType::FREE_CHAIN },
        { false, pe::MoleculeType::DANGLING_CHAIN },
      }));
    CAPTURE(distinguishFree);
    const std::vector<pe::MoleculeType> mTypes =
      universe.identifyObviouslyDanglingAtoms(distinguishFree);
    for (const pe::MoleculeType type : mTypes) {
      CHECK(type == expectedType);
    }
  }

  SECTION("Dangling chains are identified")
  {
    // add a (primary) loop to turn the so-far free into a possibly catenated
    // structure
    universe.addBonds({ 2 }, { 2 });

    std::vector<pe::MoleculeType> mTypes =
      universe.identifyObviouslyDanglingAtoms(true);
    for (size_t i = 0; i < mTypes.size(); ++i) {
      if (i == 2) {
        CHECK(mTypes[i] == pe::MoleculeType::UNDEFINED);
      } else {
        CHECK(mTypes[i] == pe::MoleculeType::DANGLING_CHAIN);
      }
    }
  }

  SECTION("Non-dangling chains are not identified")
  {
    // close two of the "arms"
    universe.addBonds({ 0 }, { 5 });

    std::vector<pe::MoleculeType> mTypes =
      universe.identifyObviouslyDanglingAtoms(true);

    for (size_t i = 0; i < mTypes.size(); ++i) {
      if (i < 6) {
        CHECK(mTypes[i] == pe::MoleculeType::UNDEFINED);
      } else {
        CHECK(mTypes[i] == pe::MoleculeType::DANGLING_CHAIN);
      }
    }
  }

  SECTION("Functionality and number of connected atoms are consistent")
  {
    std::vector<int> degrees = universe.getVertexDegrees();
    CHECK(degrees.size() == universe.getNrOfAtoms());
    for (size_t i = 0; i < degrees.size(); ++i) {
      CHECK(static_cast<size_t>(degrees[i]) ==
            universe
              .getConnectedAtoms(
                universe.getAtomByVertexIdx(static_cast<igraph_integer_t>(i)))
              .size());
    }
  }
}

TEST_CASE("Vertex coordinates are assumed for tree-like structures",
          "[Universe][entity]")
{
  std::cout << "Running test \"Vertex coordinates are assumed for tree-like "
               "structures\""
            << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  // CHECK(universe.getIndicesWithAttribute<int>("type", 0).size() == 0);
  std::vector<double> coords = { 0.0, 1.0, 10.0, 21.0, 22.0, 3.0, 2.0, 3.0 };
  std::vector<long int> ids = { 0, 1, 2, 3, 4, 5, 6, 7 };
  universe.addAtoms(ids,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    coords,
                    coords,
                    coords,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0));
  std::vector<long int> bondFrom = { 0, 1, 2, 3, 3, 4, 6 };
  std::vector<long int> bondTo = { 1, 2, 3, 4, 6, 5, 7 };
  universe.addBonds(bondFrom, bondTo);

  CHECK(universe.getNrOfBonds() == bondFrom.size());
  CHECK(universe.getNrOfAtoms() == ids.size());

  Eigen::VectorXd assumedCoordinates =
    universe.getAssumedVertexCoordinates(universe.getBox());
  // for each bond, check that the bond-length is shorter than the half box,
  // even without PBC
  for (size_t i = 0; i < bondFrom.size(); ++i) {
    Eigen::Vector3d bondVector =
      (assumedCoordinates.segment(3 * bondTo[i], 3) -
       assumedCoordinates.segment(3 * bondFrom[i], 3));
    CHECK(bondVector.norm() < 5.);
  }

  std::vector<double> assumedCoords2;
  CHECK_NOTHROW(universe.getAssumedVertexCoordinates(
    assumedCoords2, universe.getBox(), {}));
  CHECK(assumedCoords2.size() == 0);
  CHECK_THROWS(universe.getAssumedVertexCoordinates(
    assumedCoords2, universe.getBox(), { 0, 1, 2 }));
}

TEST_CASE("Parts can be removed and added to the universe",
          "[Universe][entity]")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  REQUIRE_NOTHROW(universe.simplify());
  std::vector<double> coords = { 0.0, 1.0, 2.0, 3.0, 4.0,
                                 5.0, 6.0, 7.0, 8.0, 9.0 };
  std::vector<long int> ids = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
  universe.addAtoms(ids,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    coords,
                    coords,
                    coords,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0));
  universe.addBonds({ 0, 1, 2 }, { 1, 2, 3 }, { 1, 1, 1 });

  CHECK(universe.getNrOfAtoms() == ids.size());
  CHECK(universe.getNrOfBonds() == 3);

  SECTION("Atoms")
  {
    CHECK(universe.getAtomsOfType(2).size() == 0);
    universe.replaceAtomType(0, 2);
    CHECK(universe.getAtom(0).getType() == 2);
    CHECK(universe.getAtomsOfType(2).size() == 1);
    CHECK(universe.getNrOfBonds() == 3);

    CHECK_NOTHROW(universe.removeAtoms({ 0 }));
    CHECK(universe.getAtomsOfType(2).size() == 0);
    CHECK(universe.getNrOfBonds() == 2);

    CHECK(universe.getMasses().size() == 0);
    universe.setMassForType(1, 1.0);
    universe.setMassForType(2, 2.0);
    CHECK(universe.getMasses().size() == 2);

    CHECK(universe.computeWeightFractionOfClustersAssociatedWith({ 0 }) == 0.);
    CHECK(universe.computeWeightFractionOfClustersAssociatedWith({ 1 }) ==
          3. / 9.);
  }

  SECTION("Bonds")
  {
    CHECK(universe.getNrOfBonds() == 3);
    CHECK_NOTHROW(universe.removeBondsOfType(1));
    CHECK(universe.getNrOfBonds() == 0);

    universe.addBonds({ 1, 2 }, { 2, 3 }, { 1, 1 });
    CHECK(universe.getNrOfBonds() == 2);
    universe.removeBonds({ 2, 3 }, { 1, 2 });
    CHECK(universe.getNrOfBonds() == 0);
  }

  SECTION("Angles")
  {
    CHECK(universe.getNrOfAngles() == 0);
    std::map<std::string, std::vector<long int>> angles =
      universe.detectAngles();
    REQUIRE(angles["angle_from"].size() == 2);
    std::vector<int> angleTypes = { 1, 1 };
    universe.addAngles(angles["angle_from"],
                       angles["angle_to"],
                       angles["angle_via"],
                       angleTypes);
    CHECK(universe.getNrOfAngles() == 2);
    CHECK_NOTHROW(universe.removeAllAngles());
    CHECK(universe.getNrOfAngles() == 0);
  }

  SECTION("Dihedrals")
  {
    CHECK(universe.getNrOfDihedralAngles() == 0);
    std::map<std::string, std::vector<long int>> dihedrals =
      universe.detectDihedralAngles();
    REQUIRE(dihedrals["dihedral_angle_from"].size() == 1);
    std::vector<int> dihedralAngleTypes = { 1 };
    universe.addDihedralAngles(dihedrals["dihedral_angle_from"],
                               dihedrals["dihedral_angle_via1"],
                               dihedrals["dihedral_angle_via2"],
                               dihedrals["dihedral_angle_to"],
                               dihedralAngleTypes);
    CHECK(universe.getNrOfDihedralAngles() == 1);
    CHECK_NOTHROW(universe.removeAllDihedralAngles());
    CHECK(universe.getNrOfDihedralAngles() == 0);
  }
}

TEST_CASE("Querying the universe", "[Universe][entity]")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  std::vector<double> coords = { 0.0, 1.0, 2.0, 3.0, 4.0,
                                 5.0, 6.0, 7.0, 8.0, 9.0 };
  std::vector<long int> ids = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
  universe.addAtoms(ids,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    coords,
                    coords,
                    coords,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0));
  universe.addBonds({ 0, 1, 2 }, { 1, 2, 3 }, { 1, 1, 1 });
  CHECK_NOTHROW(universe.simplify());
  CHECK(universe.getAtomIdByIdx(0) == 0);
  CHECK(universe.containsAtomWithId(0));
  CHECK_FALSE(universe.containsAtomWithId(10));
  pe::Atom atom = universe.getAtom(0);
  CHECK(universe.containsAtom(atom));
  pe::Atom wrongAtom = pe::Atom(0, 1, 0., 0., 0., 1, 1, 1);
  CHECK_FALSE(universe.containsAtom(wrongAtom));
  CHECK_THAT(universe.getVolume(), Catch::Matchers::WithinRel(10. * 10. * 10.));
}

#ifdef CEREALIZABLE
TEST_CASE("Universe can be serialized and deserialized",
          "[Universe][entity][serialization]")
{
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  REQUIRE(std::filesystem::exists(suspectedPath));
  universeSeq.initializeFromDataSequence(
    { { suspectedPath + "/lammps_data_file_small_wangles.out" } });
  REQUIRE(universeSeq.getLength() == 1);
  pe::Universe universe = universeSeq.next();
  REQUIRE(universe.getNrOfAngles() == 1);

  std::string universeSerizalized =
    pylimer_tools::utils::serializeToString(universe);
  pe::Universe deserializedUniverse;
  pylimer_tools::utils::deserializeFromString(deserializedUniverse,
                                              universeSerizalized);
  CHECK(deserializedUniverse == universe);
}
#endif

TEST_CASE("Universe can contract vertices", "[Universe][entity]")
{
  std::cout << "Running test \"Universe can contract vertices\"" << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);

  std::vector<double> coords = { 0.0, 1.0, 2.0, 3.0, 4.0,
                                 5.0, 6.0, 7.0, 8.0, 9.0 };
  std::vector<long int> ids = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
  universe.addAtoms(ids,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 1),
                    coords,
                    coords,
                    coords,
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0),
                    pylimer_tools::utils::initializeWithValue(ids.size(), 0));
  /**
   * Coordinates don't mattter.
   * Connectivity:
   *
   * 0-1-2-3-4-5-6-7-8-9
   * where the first and last bond are of type 5, the rest of type 1.
   */

  universe.addBonds({ 0, 1, 2, 3, 4, 5, 6, 7, 8 },
                    { 1, 2, 3, 4, 5, 6, 7, 8, 9 },
                    { 5, 1, 1, 1, 1, 1, 1, 1, 5 });

  pe::StrandAffiliationInfo strandAffiliationInfo =
    universe.getStrandAffiliation(2);
  CHECK(strandAffiliationInfo.strandIdOfVertex.size() == 10);
  CHECK(strandAffiliationInfo.strandIdOfVertex[0] > 0);
  for (size_t vIdx = 0; vIdx < 10; ++vIdx) {
    CHECK(strandAffiliationInfo.strandIdOfVertex[vIdx] ==
          strandAffiliationInfo.strandIdOfVertex[0]);
    CHECK(strandAffiliationInfo.indexOfVertexInStrand[vIdx] ==
          static_cast<long int>(vIdx));
  }
  pe::Universe contractedUniverse = universe.contractVerticesAlongBondType(1);
  CHECK(contractedUniverse.getNrOfAtoms() == 3);
  // should be left with the bonds 0-(1,2,3,4,5,6,7,8)-9
  CHECK(contractedUniverse.getNrOfBonds() == 2);
  // we definitely have the first and last atom
  CHECK_NOTHROW(contractedUniverse.getAtom(0));
  CHECK_NOTHROW(contractedUniverse.getAtom(9));
  // plus a third one whose ID is not guaranteed

  CHECK(contractedUniverse.validate());

  // validate that all edges have now only type 5
  std::map<std::string, std::vector<long int>> edges =
    contractedUniverse.getEdges();
  for (size_t i = 0; i < edges["edge_from"].size(); ++i) {
    CHECK(edges["edge_type"][i] == 5);
  }

  strandAffiliationInfo = contractedUniverse.getStrandAffiliation(2);
  CHECK(strandAffiliationInfo.strandIdOfVertex.size() == 3);
  CHECK(strandAffiliationInfo.strandIdOfVertex[0] > 0);
  for (long int strandId : strandAffiliationInfo.strandIdOfVertex) {
    CHECK(strandId == strandAffiliationInfo.strandIdOfVertex[0]);
  }
}

TEST_CASE("Universe BondLengthStats, EndToEndStats, and PRIMARY_LOOP handling",
          "[entity][Universe][CrosslinkerUniverseStats]")
{
  pe::Universe universe(10.0, 10.0, 10.0);

  SECTION("Empty universe returns zeroed stats")
  {
    const pylimer_tools::utils::BondLengthStats bStats =
      universe.computeBondLengthStats();
    CHECK(bStats.nrOfBonds == 0);
    CHECK(bStats.meanBondLength == 0.0);
    CHECK(bStats.meanSquaredBondLength == 0.0);
    CHECK(bStats.minBondLength == 0.0);
    CHECK(bStats.maxBondLength == 0.0);

    const pylimer_tools::utils::EndToEndStats eStats =
      universe.computeEndToEndStats(2,
                                    pylimer_tools::utils::StrandCategory::ALL);
    CHECK(eStats.nrOfStrands == 0);
    CHECK(eStats.nrOfExcludedZeroLength == 0);
    CHECK(eStats.meanEndToEndDistance == 0.0);
    CHECK(eStats.meanSquaredEndToEndDistance == 0.0);
  }

  SECTION("Non-winding and box-winding primary loops")
  {
    // Crosslinkers 1 (at 1,1,1) and 2 (at 4,1,1): network strand 1-3-2
    // Non-winding primary loop on 1: 1-4-5-1
    // Box-winding primary loop on 2: 2-6-7-2 wrapping across x = 10
    // Dangling chain on 1: 1-8
    // 1-bead free chain: 9
    universe.addAtoms({ 1, 2, 3, 4, 5, 6, 7, 8, 9 },
                      { 2, 2, 1, 1, 1, 1, 1, 1, 1 },
                      { 1.0, 4.0, 2.5, 1.5, 0.5, 7.5, 0.5, 1.0, 8.0 },
                      { 1.0, 1.0, 1.0, 2.0, 2.0, 1.0, 1.0, 2.0, 8.0 },
                      { 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 8.0 },
                      { 0, 0, 0, 0, 0, 0, 0, 0, 0 },
                      { 0, 0, 0, 0, 0, 0, 0, 0, 0 },
                      { 0, 0, 0, 0, 0, 0, 0, 0, 0 });
    universe.addBonds({ 1, 3, 1, 4, 5, 2, 6, 7, 1 },
                      { 3, 2, 4, 5, 1, 6, 7, 2, 8 });

    // Check BondLengthStats matches computeBondLengths()
    const pylimer_tools::utils::BondLengthStats bStats =
      universe.computeBondLengthStats();
    const std::vector<double> bondLens = universe.computeBondLengths();
    REQUIRE(bStats.nrOfBonds == bondLens.size());
    CHECK(bStats.minBondLength ==
          Catch::Approx(*std::min_element(bondLens.begin(), bondLens.end())));
    CHECK(bStats.maxBondLength ==
          Catch::Approx(*std::max_element(bondLens.begin(), bondLens.end())));

    // Check Molecule::computeEndToEndDistanceWithDerivedImageFlags on primary
    // loops
    const std::vector<pe::Molecule> chains =
      universe.getChainsWithCrosslinker(2);
    size_t nNonWindingLoop = 0;
    size_t nWindingLoop = 0;
    for (const pe::Molecule& mol : chains) {
      if (mol.getType() == pe::MoleculeType::PRIMARY_LOOP) {
        const double d = mol.computeEndToEndDistanceWithDerivedImageFlags(2);
        if (d == 0.0) {
          nNonWindingLoop += 1;
        } else {
          CHECK(d == Catch::Approx(10.0).margin(1e-12));
          nWindingLoop += 1;
        }
      }
    }
    CHECK(nNonWindingLoop == 1);
    CHECK(nWindingLoop == 1);

    // NETWORK_STRAND: only 1-3-2 (distance 3.0)
    // PRIMARY_LOOP: 1 non-winding (excluded), 1 box-winding (distance 10.0)
    // ALL: network (3.0), winding loop (10.0), dangling (1.0);
    // excluded: non-winding loop (0.0) and 1-bead free chain (0.0)
    SECTION("EndToEndStats per StrandCategory")
    {
      pylimer_tools::utils::StrandCategory category =
        pylimer_tools::utils::StrandCategory::ALL;
      size_t expectedStrands = 0;
      size_t expectedExcluded = 0;
      double expectedMean = 0.0;
      double expectedMeanSq = 0.0;
      std::tie(category,
               expectedStrands,
               expectedExcluded,
               expectedMean,
               expectedMeanSq) =
        GENERATE(table<pylimer_tools::utils::StrandCategory,
                       size_t,
                       size_t,
                       double,
                       double>({
          { pylimer_tools::utils::StrandCategory::NETWORK_STRAND,
            1,
            0,
            3.0,
            9.0 },
          { pylimer_tools::utils::StrandCategory::PRIMARY_LOOP,
            1,
            1,
            10.0,
            100.0 },
          { pylimer_tools::utils::StrandCategory::ALL,
            3,
            2,
            (3.0 + 10.0 + 1.0) / 3.0,
            (9.0 + 100.0 + 1.0) / 3.0 },
        }));

      const pylimer_tools::utils::EndToEndStats stats =
        universe.computeEndToEndStats(2, category);
      CHECK(stats.nrOfStrands == expectedStrands);
      CHECK(stats.nrOfExcludedZeroLength == expectedExcluded);
      CHECK(stats.meanEndToEndDistance == Catch::Approx(expectedMean));
      CHECK(stats.meanSquaredEndToEndDistance == Catch::Approx(expectedMeanSq));
    }

    const pylimer_tools::utils::EndToEndStats allStats =
      universe.computeEndToEndStats(2,
                                    pylimer_tools::utils::StrandCategory::ALL);
    CHECK(universe.computeMeanSquareEndToEndDistance(2, false, true) ==
          Catch::Approx(allStats.meanSquaredEndToEndDistance));
  }
}

TEST_CASE("Universe operator== compares bond types, order, and multiplicity",
          "[entity][Universe]")
{
  const std::vector<long int> ids = { 1, 2, 3, 4 };
  const std::vector<int> types = { 1, 1, 1, 1 };
  const std::vector<double> coords = { 0.0, 1.0, 2.0, 3.0 };
  const std::vector<double> dZeros = { 0.0, 0.0, 0.0, 0.0 };
  const std::vector<int> zeros = { 0, 0, 0, 0 };

  pe::Universe u1(10.0, 10.0, 10.0);
  u1.addAtoms(ids, types, coords, dZeros, dZeros, zeros, zeros, zeros);

  pe::Universe u2(10.0, 10.0, 10.0);
  u2.addAtoms(ids, types, coords, dZeros, dZeros, zeros, zeros, zeros);

  SECTION("Same topology with different bond types compares unequal")
  {
    u1.addBonds({ 1, 2, 3 }, { 2, 3, 4 }, { 1, 1, 1 });
    u2.addBonds({ 1, 2, 3 }, { 2, 3, 4 }, { 1, 2, 1 });

    CHECK(u1 != u2);
    CHECK_FALSE(u1 == u2);
  }

  SECTION("Same bond types with different insertion order and direction "
          "compare equal")
  {
    u1.addBonds({ 1, 2, 3 }, { 2, 3, 4 }, { 1, 2, 3 });
    u2.addBonds({ 4, 2, 3 }, { 3, 1, 2 }, { 3, 1, 2 });

    CHECK(u1 == u2);
    CHECK_FALSE(u1 != u2);
  }

  SECTION("Multigraph multiplicity differences compare unequal")
  {
    u1.addBonds({ 1, 1, 3 }, { 2, 2, 4 }, { 1, 1, 1 });
    u2.addBonds({ 1, 3, 3 }, { 2, 4, 4 }, { 1, 1, 1 });

    CHECK(u1 != u2);
    CHECK_FALSE(u1 == u2);
  }
}

TEST_CASE(
  "Universe::getClusters preserves timestep, angles, and dihedral angles",
  "[entity][Universe]")
{
  pe::Universe universe(10.0, 10.0, 10.0);
  universe.setTimestep(42);
  universe.setMasses({ { 1, 1.5 }, { 2, 3.0 } });

  const std::vector<long int> ids = { 1, 2, 3, 4, 10, 11, 12, 20 };
  const std::vector<int> types = { 1, 1, 1, 1, 2, 1, 2, 1 };
  const std::vector<double> xs = { 0.0, 1.0, 2.0, 3.0, 5.0, 6.0, 7.0, 9.0 };
  const std::vector<double> ys(ids.size(), 0.0);
  const std::vector<double> zs(ids.size(), 0.0);
  const std::vector<int> zeros(ids.size(), 0);

  universe.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
  // Cluster A: 1-2-3-4; Cluster B: 10-11-12; Cluster C: isolated 20
  universe.addBonds({ 1, 2, 3, 10, 11 }, { 2, 3, 4, 11, 12 });
  // Include an invalid cross-cluster angle (4, 10, 11) to verify filtering
  universe.addAngles(
    { 1, 2, 10, 4 }, { 2, 3, 11, 10 }, { 3, 4, 12, 11 }, { 10, 11, 12, 99 });
  universe.addDihedralAngles({ 1 }, { 2 }, { 3 }, { 4 }, { 20 });

  const std::vector<pe::Universe> clusters = universe.getClusters();
  REQUIRE(clusters.size() == 3);

  const pe::Universe* clusterA = nullptr;
  const pe::Universe* clusterB = nullptr;
  const pe::Universe* clusterC = nullptr;
  for (const pe::Universe& cluster : clusters) {
    CHECK(cluster.getTimestep() == 42);
    if (cluster.containsAtomWithId(1)) {
      clusterA = &cluster;
    } else if (cluster.containsAtomWithId(10)) {
      clusterB = &cluster;
    } else if (cluster.containsAtomWithId(20)) {
      clusterC = &cluster;
    }
  }

  REQUIRE(clusterA != nullptr);
  REQUIRE(clusterB != nullptr);
  REQUIRE(clusterC != nullptr);

  CHECK(clusterA->getNrOfAngles() == 2);
  const std::map<std::string, std::vector<long int>> anglesA =
    clusterA->getAngles();
  CHECK(anglesA.at("angle_from") == std::vector<long int>{ 1, 2 });
  CHECK(anglesA.at("angle_via") == std::vector<long int>{ 2, 3 });
  CHECK(anglesA.at("angle_to") == std::vector<long int>{ 3, 4 });
  CHECK(anglesA.at("angle_type") == std::vector<long int>{ 10, 11 });

  CHECK(clusterA->getNrOfDihedralAngles() == 1);
  const std::map<std::string, std::vector<long int>> dihedralsA =
    clusterA->getDihedralAngles();
  CHECK(dihedralsA.at("dihedral_angle_from") == std::vector<long int>{ 1 });
  CHECK(dihedralsA.at("dihedral_angle_via1") == std::vector<long int>{ 2 });
  CHECK(dihedralsA.at("dihedral_angle_via2") == std::vector<long int>{ 3 });
  CHECK(dihedralsA.at("dihedral_angle_to") == std::vector<long int>{ 4 });
  CHECK(dihedralsA.at("dihedral_angle_type") == std::vector<long int>{ 20 });

  CHECK(clusterB->getNrOfAngles() == 1);
  const std::map<std::string, std::vector<long int>> anglesB =
    clusterB->getAngles();
  CHECK(anglesB.at("angle_from") == std::vector<long int>{ 10 });
  CHECK(anglesB.at("angle_via") == std::vector<long int>{ 11 });
  CHECK(anglesB.at("angle_to") == std::vector<long int>{ 12 });
  CHECK(anglesB.at("angle_type") == std::vector<long int>{ 12 });
  CHECK(clusterB->getNrOfDihedralAngles() == 0);

  CHECK(clusterC->getNrOfAngles() == 0);
  CHECK(clusterC->getNrOfDihedralAngles() == 0);
}

TEST_CASE(
  "Universe::getStrandAffiliation handles primary ends and complex networks",
  "[entity][Universe]")
{
  SECTION("Empty universe")
  {
    const pe::Universe empty(10.0, 10.0, 10.0);
    const pe::StrandAffiliationInfo info = empty.getStrandAffiliation(2);
    CHECK(info.strandIdOfVertex.empty());
    CHECK(info.indexOfVertexInStrand.empty());
  }

  SECTION("Linear chain with two primary ends and isolated bead")
  {
    pe::Universe universe(10.0, 10.0, 10.0);
    const std::vector<long int> ids = { 1, 2, 3, 4, 5, 6 };
    const std::vector<int> types(ids.size(), 1);
    const std::vector<double> coords = { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0 };
    const std::vector<double> dZeros(ids.size(), 0.0);
    const std::vector<int> zeros(ids.size(), 0);
    universe.addAtoms(ids, types, coords, dZeros, dZeros, zeros, zeros, zeros);
    universe.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 5 });

    const pe::StrandAffiliationInfo info = universe.getStrandAffiliation(2);
    REQUIRE(info.strandIdOfVertex.size() == 6);
    CHECK(info.strandIdOfVertex[0] > 0);
    for (size_t v = 0; v < 5; ++v) {
      CHECK(info.strandIdOfVertex[v] == info.strandIdOfVertex[0]);
      CHECK(info.indexOfVertexInStrand[v] == static_cast<long int>(v));
    }
    CHECK(info.strandIdOfVertex[5] > 0);
    CHECK(info.strandIdOfVertex[5] != info.strandIdOfVertex[0]);
    CHECK(info.indexOfVertexInStrand[5] == 0);
  }

  SECTION("Dangling strands attached to a crosslinker")
  {
    pe::Universe universe(10.0, 10.0, 10.0);
    // Atom 1 is crosslinker (type 2); strands: 1-2-3, 1-4-5, 1-6
    const std::vector<long int> ids = { 1, 2, 3, 4, 5, 6 };
    const std::vector<int> types = { 2, 1, 1, 1, 1, 1 };
    const std::vector<double> coords = { 0.0, 1.0, 2.0, 3.0, 4.0, 5.0 };
    const std::vector<double> dZeros(ids.size(), 0.0);
    const std::vector<int> zeros(ids.size(), 0);
    universe.addAtoms(ids, types, coords, dZeros, dZeros, zeros, zeros, zeros);
    universe.addBonds({ 1, 2, 1, 4, 1 }, { 2, 3, 4, 5, 6 });

    const pe::StrandAffiliationInfo info = universe.getStrandAffiliation(2);
    REQUIRE(info.strandIdOfVertex.size() == 6);
    CHECK(info.strandIdOfVertex[0] == -1);
    CHECK(info.indexOfVertexInStrand[0] == -1);

    CHECK(info.strandIdOfVertex[1] > 0);
    CHECK(info.strandIdOfVertex[1] == info.strandIdOfVertex[2]);
    CHECK(info.indexOfVertexInStrand[1] == 0);
    CHECK(info.indexOfVertexInStrand[2] == 1);

    CHECK(info.strandIdOfVertex[3] > 0);
    CHECK(info.strandIdOfVertex[3] == info.strandIdOfVertex[4]);
    CHECK(info.indexOfVertexInStrand[3] == 0);
    CHECK(info.indexOfVertexInStrand[4] == 1);

    CHECK(info.strandIdOfVertex[5] > 0);
    CHECK(info.indexOfVertexInStrand[5] == 0);

    const std::set<long int> distinctStrands = { info.strandIdOfVertex[1],
                                                 info.strandIdOfVertex[3],
                                                 info.strandIdOfVertex[5] };
    CHECK(distinctStrands.size() == 3);
  }

  SECTION(
    "Network strands, primary loop, secondary loop, dangling, and free chain")
  {
    pe::Universe universe(10.0, 10.0, 10.0);
    // Crosslinkers: 1 (v0), 2 (v1)
    // Network strand: 1-3-4-2 (v2, v3)
    // Secondary loop: 1-5-2 (v4)
    // Dangling strand: 1-6-7 (v5, v6)
    // Primary loop: 2-8-9-2 (v7, v8)
    // Free linear chain: 10-11-12 (v9, v10, v11)
    const std::vector<long int> ids = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 };
    const std::vector<int> types = { 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1 };
    const std::vector<double> coords(ids.size(), 0.0);
    const std::vector<int> zeros(ids.size(), 0);
    universe.addAtoms(ids, types, coords, coords, coords, zeros, zeros, zeros);
    universe.addBonds({ 1, 3, 4, 1, 5, 1, 6, 2, 8, 9, 10, 11 },
                      { 3, 4, 2, 5, 2, 6, 7, 8, 9, 2, 11, 12 });

    const pe::StrandAffiliationInfo info = universe.getStrandAffiliation(2);
    REQUIRE(info.strandIdOfVertex.size() == 12);

    // Crosslinkers do not belong to any strand
    CHECK(info.strandIdOfVertex[0] == -1);
    CHECK(info.indexOfVertexInStrand[0] == -1);
    CHECK(info.strandIdOfVertex[1] == -1);
    CHECK(info.indexOfVertexInStrand[1] == -1);

    // Each strand shares a positive ID and has sequential indices
    CHECK(info.strandIdOfVertex[2] == info.strandIdOfVertex[3]);
    CHECK(info.indexOfVertexInStrand[2] == 0);
    CHECK(info.indexOfVertexInStrand[3] == 1);

    CHECK(info.indexOfVertexInStrand[4] == 0);

    CHECK(info.strandIdOfVertex[5] == info.strandIdOfVertex[6]);
    CHECK(info.indexOfVertexInStrand[5] == 0);
    CHECK(info.indexOfVertexInStrand[6] == 1);

    CHECK(info.strandIdOfVertex[7] == info.strandIdOfVertex[8]);
    CHECK(info.indexOfVertexInStrand[7] == 0);
    CHECK(info.indexOfVertexInStrand[8] == 1);

    CHECK(info.strandIdOfVertex[9] == info.strandIdOfVertex[10]);
    CHECK(info.strandIdOfVertex[9] == info.strandIdOfVertex[11]);
    CHECK(info.indexOfVertexInStrand[9] == 0);
    CHECK(info.indexOfVertexInStrand[10] == 1);
    CHECK(info.indexOfVertexInStrand[11] == 2);

    const std::set<long int> distinctStrands = { info.strandIdOfVertex[2],
                                                 info.strandIdOfVertex[4],
                                                 info.strandIdOfVertex[5],
                                                 info.strandIdOfVertex[7],
                                                 info.strandIdOfVertex[9] };
    CHECK(distinctStrands.size() == 5);
    for (const long int sid : distinctStrands) {
      CHECK(sid > 0);
    }
  }

  SECTION("Non-crosslinker degree > 2 hub and crosslinker-less ring")
  {
    pe::Universe universe(10.0, 10.0, 10.0);
    // Atom 1 (v0) is type 1 with degree 3: arms 1-2-3, 1-4-5, 1-6
    // Atoms 7-8-9-10-7 (v6..v9) form a crosslinker-less ring (all degree 2)
    const std::vector<long int> ids = { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 };
    const std::vector<int> types(ids.size(), 1);
    const std::vector<double> coords(ids.size(), 0.0);
    const std::vector<int> zeros(ids.size(), 0);
    universe.addAtoms(ids, types, coords, coords, coords, zeros, zeros, zeros);
    universe.addBonds({ 1, 2, 1, 4, 1, 7, 8, 9, 10 },
                      { 2, 3, 4, 5, 6, 8, 9, 10, 7 });

    const pe::StrandAffiliationInfo info = universe.getStrandAffiliation(2);
    REQUIRE(info.strandIdOfVertex.size() == 10);

    // Degree > 2 hub is treated as a junction (no strand affiliation)
    CHECK(info.strandIdOfVertex[0] == -1);
    CHECK(info.indexOfVertexInStrand[0] == -1);

    CHECK(info.strandIdOfVertex[1] == info.strandIdOfVertex[2]);
    CHECK(info.indexOfVertexInStrand[1] == 0);
    CHECK(info.indexOfVertexInStrand[2] == 1);

    CHECK(info.strandIdOfVertex[3] == info.strandIdOfVertex[4]);
    CHECK(info.indexOfVertexInStrand[3] == 0);
    CHECK(info.indexOfVertexInStrand[4] == 1);

    CHECK(info.indexOfVertexInStrand[5] == 0);

    const std::set<long int> armStrands = { info.strandIdOfVertex[1],
                                            info.strandIdOfVertex[3],
                                            info.strandIdOfVertex[5] };
    CHECK(armStrands.size() == 3);
    for (const long int sid : armStrands) {
      CHECK(sid > 0);
    }

    // Crosslinker-less ring has no starting points, so remains -1
    for (size_t v = 6; v < 10; ++v) {
      CHECK(info.strandIdOfVertex[v] == -1);
      CHECK(info.indexOfVertexInStrand[v] == -1);
    }
  }
}

TEST_CASE("Universe::getClusters and getMolecules edge cases and new APIs",
          "[entity][Universe][Molecule]")
{
  SECTION("Empty universe")
  {
    const pe::Universe empty(10.0, 10.0, 10.0);
    CHECK(empty.getNrOfClusters() == 0);
    CHECK(empty.getClusterSizes().empty());
    CHECK(empty.getClusters().empty());
    CHECK(empty.getNrOfMolecules(-1) == 0);
    CHECK(empty.getNrOfMolecules(2) == 0);
    CHECK(empty.getMolecules(-1).empty());
    CHECK(empty.getMolecules(std::vector<int>{ 2, 3 }).empty());
    CHECK(empty.computeWeightFractionOfClustersAssociatedWith({ 1 }) == 0.0);
  }

  SECTION("Single cluster fast path vs stale angles/dihedrals after removal")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.setTimestep(7);
    u.setMasses({ { 1, 2.0 } });
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 0.0, 1.0, 2.0, 3.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

    CHECK(u.getNrOfClusters() == 1);
    CHECK(u.getClusterSizes() == std::vector<size_t>{ 4 });
    const std::vector<pe::Universe> singleFast = u.getClusters();
    REQUIRE(singleFast.size() == 1);
    CHECK(singleFast[0] == u);

    // Add angles/dihedrals and remove one atom so one angle/dihedral becomes
    // stale
    u.addAngles({ 1, 2 }, { 2, 3 }, { 3, 4 }, { 1, 1 });
    u.addDihedralAngles({ 1 }, { 2 }, { 3 }, { 4 }, { 5 });
    u.removeAtoms({ 4 });
    CHECK(u.getNrOfClusters() == 1);
    const std::vector<pe::Universe> filteredClusters = u.getClusters();
    REQUIRE(filteredClusters.size() == 1);
    CHECK(filteredClusters[0].getNrOfAngles() == 1);
    CHECK(filteredClusters[0].getNrOfDihedralAngles() == 0);
  }

  SECTION("Self-loops, multi-edges, isolated atoms, custom attributes, and "
          "multi-type omission")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    u.setMasses({ { 1, 1.0 }, { 2, 5.0 }, { 3, 7.0 } });
    // Non-contiguous / negative atom IDs and custom vertex attribute "charge"
    const std::vector<long int> ids = { -5, 100, 101, 200, 300, 400 };
    const std::vector<int> types = { 2, 1, 1, 3, 1, 1 };
    const std::vector<double> xs = { 1.0, 2.0, 3.0, 4.0, 5.0, 9.0 };
    const std::vector<double> zerosD(ids.size(), 0.0);
    const std::vector<int> zerosI(ids.size(), 0);
    const std::unordered_map<std::string, std::vector<double>> extra = {
      { "charge", { 0.5, -0.1, -0.2, 1.5, 0.3, 0.0 } }
    };
    u.addAtoms(ids, types, xs, zerosD, zerosD, zerosI, zerosI, zerosI, extra);
    // Cluster 0: -5 == 100 -- 101 -- 200 -- 300, plus self-loop on 300
    // Cluster 1: isolated atom 400
    u.addBonds(7,
               { -5, -5, 100, 101, 200, 300, 400 },
               { 100, 100, 101, 200, 300, 300, 400 },
               { 1, 2, 1, 1, 1, 3, 4 });
    // Actually atom 400 has a direct self-loop edge (400-400)
    CHECK(u.getNrOfClusters() == 2);
    CHECK(u.getClusterSizes() == std::vector<size_t>{ 5, 1 });

    const std::vector<pe::Universe> clusters = u.getClusters();
    REQUIRE(clusters.size() == 2);
    CHECK(clusters[0].getNrOfAtoms() == 5);
    CHECK(clusters[0].getNrOfBonds() == 6);
    CHECK(clusters[0].getAtom(100).getProperty("charge") ==
          Catch::Approx(-0.1));
    CHECK(clusters[1].getNrOfAtoms() == 1);
    CHECK(clusters[1].getNrOfBonds() == 1);
    CHECK(clusters[1].getAtom(400).getProperty("charge") == Catch::Approx(0.0));

    // Weight fraction of clusters associated with atom IDs
    const double wfIsolated =
      u.computeWeightFractionOfClustersAssociatedWith({ 400, 999999 });
    CHECK(wfIsolated ==
          Catch::Approx(1.0 / (5.0 + 1.0 + 1.0 + 7.0 + 1.0 + 1.0)));
    CHECK(u.computeWeightFractionOfClustersAssociatedWith({ 999999 }) == 0.0);

    // Omitting non-existent type matches getClusters count
    CHECK(u.getNrOfMolecules(-1) == 2);
    CHECK(u.getNrOfMolecules(99) == 2);
    CHECK(u.getMolecules(-1).size() == 2);

    // Omitting single type 2 splits off -5, leaving {100,101,200,300} and {400}
    CHECK(u.getNrOfMolecules(2) == 2);
    const std::vector<pe::Molecule>& molsNo2 = u.getMolecules(2);
    REQUIRE(molsNo2.size() == 2);
    CHECK(molsNo2[0].getNrOfAtoms() == 4);
    CHECK(molsNo2[0].getNrOfBonds() == 4); // includes 300-300 self-loop
    CHECK(molsNo2[0].getKey() == "100-101-200-300");
    // Lazy key works after copy & move too
    pe::Molecule copiedMol = molsNo2[0];
    CHECK(copiedMol.getKey() == "100-101-200-300");
    pe::Molecule movedMol = std::move(copiedMol);
    CHECK(movedMol.getKey() == "100-101-200-300");

    // Multi-type omission {2, 3} removes both crosslinker types -5 and 200
    const std::vector<pe::Molecule> molsNo23 =
      u.getMolecules(std::vector<int>{ 2, 3 });
    REQUIRE(molsNo23.size() == 3);
    CHECK(molsNo23[0].getKey() == "100-101");
    CHECK(molsNo23[1].getKey() == "300");
    CHECK(molsNo23[2].getKey() == "400");

    // Omitting all present types yields empty
    CHECK(u.getMolecules(std::vector<int>{ 1, 2, 3 }).empty());
  }

  SECTION("Cache invalidation for getMolecules and getNrOfMolecules")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.setMasses({ { 1, 1.0 }, { 2, 1.0 } });
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 2, 1, 1 },
               { 0.0, 1.0, 2.0, 3.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 2 }, { 2, 3 });

    // Populate cache for -1 and 2
    CHECK(u.getMolecules(-1).size() == 2);
    CHECK(u.getNrOfMolecules(-1) == 2);
    CHECK(u.getMolecules(2).size() == 3);

    // Mutate via addBonds -> cache invalidated
    u.addBonds({ 3 }, { 4 });
    CHECK(u.getNrOfMolecules(-1) == 1);
    CHECK(u.getMolecules(-1).size() == 1);
    CHECK(u.getMolecules(2).size() == 2);

    // Mutate via replaceAtomType -> cache invalidated
    u.replaceAtomType(2, 1);
    CHECK(u.getNrOfMolecules(2) == 1);
    CHECK(u.getMolecules(2).size() == 1);

    // Mutate via removeBonds -> cache invalidated
    u.removeBonds({ 2 }, { 3 });
    CHECK(u.getNrOfMolecules(-1) == 2);
    CHECK(u.getMolecules(-1).size() == 2);
  }
}
