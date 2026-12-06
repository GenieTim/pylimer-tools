#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <iostream>
#include <string>
#include <tuple>
#include <vector>
extern "C"
{
#include <igraph/igraph.h>
}

namespace pe = pylimer_tools::entities;

TEST_CASE("Molecules work as intended", "[entity][Molecule]")
{
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  REQUIRE(std::filesystem::exists(suspectedPath));

  universeSeq.initializeFromDataSequence(
    { { suspectedPath + "/lammps_data_file_small.out" } });
  REQUIRE(universeSeq.getLength() == 1);
  REQUIRE(universeSeq.atIndex(0).getNrOfAtoms() == 12);
  REQUIRE(universeSeq.atIndex(0).getNrOfBonds() == 5);

  pe::Universe universe = universeSeq.atIndex(0);
  std::vector<pe::Molecule> molecules = universe.getMolecules(0);

  SECTION("Special constructors work")
  {
    pe::Molecule molecule1 = molecules[0];
    pe::Molecule molecule2 = molecules[1];
    molecule2 = molecule1;
    REQUIRE(molecule2.getNrOfAtoms() == molecule1.getNrOfAtoms());
    REQUIRE(molecule2.getKey() == molecule1.getKey());
    REQUIRE(molecule2.getNrOfBonds() == molecule1.getNrOfBonds());
  }

  SECTION("Molecules can calculate")
  {
    REQUIRE(universe.getNrOfBonds() == 5);
    REQUIRE(universe.validate());
    REQUIRE_THAT(universe.getVolume(),
                 Catch::Matchers::WithinRel(64.3659 * 64.3659 * 64.3659, 1e-5));
    REQUIRE(molecules.size() == 7);

    // thankfully deterministic thanks to order of vertex ids
    REQUIRE(molecules.size() == 7);
    CHECK(molecules[0].getAtomsOfDegree(2).size() == 1);
    CHECK(molecules[0].getAtomsOfDegree(1).size() == 2);

    SECTION("Each molecule has expected properties")
    {
      size_t idx = 0;
      int expectedLength = 0;
      std::string expectedKey;
      double expectedEndToEndDistance = 0.0;
      std::tie(idx, expectedLength, expectedKey, expectedEndToEndDistance) =
        GENERATE(table<size_t, int, std::string, double>({
          { 0, 3, "10000-20000-90000", 6.7651120738 },
          { 1, 2, "30000-40000", 0.0324414569 },
          { 2, 1, "50360", 0.0 },
          { 3, 2, "50000-60000", 0.0213056989 },
          { 4, 1, "50908", 0.0 },
          { 5, 2, "70000-80000", 6.721720793 },
          { 6, 1, "74363", 0.0 },
        }));
      CAPTURE(idx, expectedKey);

      const pe::Molecule& molecule = molecules[idx];
      CHECK(molecule.getKey() == expectedKey);
      REQUIRE(molecule.getLength() == expectedLength);
      REQUIRE_THAT(molecule.getBox().getLx(),
                   Catch::Matchers::WithinRel(32.182950030000001 * 2, 1e-5));
      REQUIRE_THAT(molecule.getBox().getLy(),
                   Catch::Matchers::WithinRel(32.182950030000001 * 2, 1e-5));
      REQUIRE_THAT(molecule.getBox().getLz(),
                   Catch::Matchers::WithinRel(32.182950030000001 * 2, 1e-5));
      CHECK_THAT(molecule.computeEndToEndDistance(),
                 Catch::Matchers::WithinRel(expectedEndToEndDistance, 1e-5) ||
                   Catch::Matchers::WithinAbs(expectedEndToEndDistance, 1e-12));
    }

    pe::Molecule molecule1 = molecules[0];
    std::vector<double> bondLengths = molecule1.computeBondLengths();
    REQUIRE_THAT(bondLengths[0], Catch::Matchers::WithinRel(0.021513, 1e-5));
    REQUIRE_THAT(bondLengths[1], Catch::Matchers::WithinRel(6.74369, 1e-5));
    REQUIRE(molecule1.getNrOfAtoms() == 3);
    REQUIRE_THAT(molecule1.computeTotalMass(),
                 Catch::Matchers::WithinRel(3.0, 1e-5));
    REQUIRE(molecule1.getType() == pe::MoleculeType::UNDEFINED);
    // REQUIRE(molecule1.computeRadiusOfGyration() == Catch::Approx(0.0));
    REQUIRE_THROWS(molecule1.getIdxByAtomId(19234121));

    std::vector<pe::Atom> atomsInLine = molecule1.getAtomsLinedUp();
    REQUIRE(atomsInLine.size() ==
            static_cast<size_t>(molecule1.getNrOfAtoms()));
    REQUIRE(molecule1.getAtomsOfDegree(2).size() == 1);
    REQUIRE(molecule1.getAtomsOfDegree(1).size() == 2);
    REQUIRE(atomsInLine[0].getId() == 20000);
    REQUIRE(atomsInLine[2].getId() == 90000);

    Eigen::Vector3d boxDistance = molecule1.getOverallBondSum(2);
    // TODO: check
    CHECK_THAT(boxDistance[0], Catch::Matchers::WithinRel(2.106517, 1e-5));
    CHECK_THAT(boxDistance[1], Catch::Matchers::WithinRel(5.01925855, 1e-5));
    CHECK_THAT(boxDistance[2], Catch::Matchers::WithinRel(4.01701022, 1e-5));

    pe::Atom firstAtom = molecule1.getAtomByVertexIdx(0);
    REQUIRE(firstAtom.getId() == molecule1.getAtomIdByIdx(0));
    REQUIRE(0 == molecule1.getIdxByAtomId(firstAtom.getId()));
  }
}

TEST_CASE("Molecules sum the bonds correctly", "[entity][Molecule]")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);

  /**
   * This Universe contains one single chain of 5 atoms,
   *   1 - 2 - 3 - 4 - 5
   */
  universe.addAtoms({ { 1, 2, 3, 4, 5 } },        // id
                    { { 2, 1, 1, 1, 2 } },        // type
                    { { 5., 7., 9., 11., 13. } }, // x
                    { { 0., 0., 0., 0., 0 } },    // y
                    { { 0., 0., 0., 0., 0 } },    // z
                    { { 0, 0, 0, 0, 0 } },
                    { { 0, 0, 0, 0, 0 } },
                    { { 0, 0, 0, 0, 0 } });
  universe.addBonds({ { 1, 2, 3, 4 } }, { { 2, 3, 4, 5 } });

  std::vector<pe::Molecule> molecules = universe.getMolecules();
  REQUIRE(molecules.size() == 1);

  Eigen::Vector3d overallSum = molecules[0].getOverallBondSum(2);
  CHECK(overallSum[0] == 13. - 5.);
  CHECK(overallSum[1] == 0.);
  CHECK(overallSum[2] == 0.);

  Eigen::Vector3d partialSum = molecules[0].getOverallBondSumFromTo(1, 2);
  CHECK(partialSum[0] == 2.);
  CHECK(partialSum[1] == 0.);
  CHECK(partialSum[2] == 0.);
  CHECK(molecules[0].getNrOfBondsFromTo(1, 2) == 1);

  // reverse order of indices
  CHECK_THROWS(molecules[0].getOverallBondSumFromTo(2, 1));
  CHECK_THROWS(molecules[0].getNrOfBondsFromTo(2, 1));
  partialSum = molecules[0].getOverallBondSumFromTo(2, 1, 2, false);
  CHECK(partialSum[0] == -2.);
  CHECK(partialSum[1] == 0.);
  CHECK(partialSum[2] == 0.);

  SECTION("getNrOfBondsFromTo counts bonds along sub-paths")
  {
    long int fromId = 0;
    long int toId = 0;
    int crosslinkerType = 0;
    bool throwIfNotFound = true;
    size_t expectedNrOfBonds = 0;
    std::tie(
      fromId, toId, crosslinkerType, throwIfNotFound, expectedNrOfBonds) =
      GENERATE(table<long int, long int, int, bool, size_t>({
        { 1, 2, 2, false, 1 },
        { 2, 4, 2, true, 2 },
        { 2, 4, 2, false, 2 },
        { 4, 2, 2, false, 2 },
        { 1, 5, 2, true, 4 },
      }));
    CAPTURE(fromId, toId, crosslinkerType, throwIfNotFound);
    CHECK(molecules[0].getNrOfBondsFromTo(
            fromId, toId, crosslinkerType, throwIfNotFound) ==
          expectedNrOfBonds);
  }

  SECTION("getPathLength returns shortest path lengths")
  {
    long int fromIdx = 0;
    long int toIdx = 0;
    int maxLength = -1;
    int expectedLength = 0;
    std::tie(fromIdx, toIdx, maxLength, expectedLength) =
      GENERATE(table<long int, long int, int, int>({
        { 0, 1, -1, 1 },
        { 1, 3, 1, 0 },
        { 1, 3, -1, 2 },
        { 3, 1, -1, 2 },
        { 0, 4, -1, 4 },
      }));
    CAPTURE(fromIdx, toIdx, maxLength);
    CHECK(molecules[0].getPathLength(fromIdx, toIdx, maxLength) ==
          expectedLength);
  }
}

TEST_CASE("Molecules compute radius of gyration", "[entity][Molecule]")
{
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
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
  const pe::Box box = pe::Box(-10.0, 10.0, -10.0, 10.0, -10.0, 10.0);
  universe.setBox(box);
  universe.addAtoms({ { 1, 2, 3, 4, 5, 6, 7, 8 } },     // id
                    { { 2, 1, 1, 1, 2, 1, 1, 1 } },     // type
                    { { 1, 2, 3, 4, 9, -10, -9, -8 } }, // x
                    { { 1, 2, 3, 4, 9, -10, -9, -8 } }, // y
                    { { 1, 2, 3, 4, 9, -10, -9, -8 } }, // z
                    { { 0, 0, 0, 0, 1, 2, 2, 2 } },     // nx
                    { { 0, 0, 0, 0, 1, 2, 2, 2 } },     // ny
                    { { 0, 0, 0, 0, 1, 2, 2, 2 } }      // nz
  );

  std::map<int, double> masses;
  masses[1] = 1.0;
  masses[2] = 1.0;
  universe.addBonds(8,
                    { { 1, 2, 3, 4, 5, 6, 7, 8 } },
                    { { 2, 3, 4, 1, 6, 7, 8, 5 } },
                    { { 1, 1, 1, 1, 1, 1, 1, 1 } },
                    false,
                    false);

  std::vector<pe::Molecule> molecules = universe.getMolecules();
  SECTION("Coordinates are computed appropriately")
  {
    igraph_vector_int_t all_vertices;
    igraph_vector_int_init(&all_vertices,
                           static_cast<igraph_int_t>(universe.getNrOfAtoms()));
    for (igraph_int_t i = 1;
         i <= static_cast<igraph_int_t>(universe.getNrOfAtoms());
         ++i) {
      igraph_vector_int_set(&all_vertices, i - 1, universe.getIdxByAtomId(i));
    }
    CHECK(static_cast<size_t>(igraph_vector_int_size(&all_vertices)) ==
          universe.getNrOfAtoms());
    Eigen::VectorXd coordinates =
      universe.getUnwrappedVertexCoordinates(all_vertices, box);
    CHECK(coordinates.size() ==
          static_cast<Eigen::Index>(universe.getNrOfAtoms() * 3));
    igraph_vector_int_destroy(&all_vertices);

    for (Eigen::Index i = 0; i < 4; ++i) {
      pe::Atom atomI = universe.getAtom(5 + i);
      const double expectedCoord = 29. + static_cast<double>(i);
      CHECK_THAT(atomI.getUnwrappedX(box),
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(atomI.getUnwrappedY(box),
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(atomI.getUnwrappedZ(box),
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(coordinates[(4 + i) * 3],
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(coordinates[(4 + i) * 3 + 1],
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(coordinates[(4 + i) * 3 + 2],
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
    }
  }
  CHECK_THROWS(molecules[0].computeRadiusOfGyration());
  CHECK_THROWS(molecules[0].computeRadiusOfGyrationWithDerivedImageFlags());
  universe.setMasses(masses);
  molecules = universe.getMolecules();
  CHECK(molecules.size() == 2);

  SECTION("Coordinates are derived correctly")
  {
    std::vector<igraph_integer_t> vertices;
    for (int i = 0; i < molecules[1].getNrOfAtoms(); i++) {
      vertices.push_back(i);
    }
    Eigen::VectorXd assumedCoordinates =
      Eigen::VectorXd::Zero(molecules[1].getNrOfAtoms() * 3);
    assumedCoordinates =
      molecules[1].getAssumedVertexCoordinates<Eigen::VectorXd>(
        assumedCoordinates, box, vertices);
    for (int i = 0; i < 4; ++i) {
      const double expectedCoord = 9. + static_cast<double>(i);
      CHECK_THAT(assumedCoordinates[(i) * 3],
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(assumedCoordinates[(i) * 3 + 1],
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
      CHECK_THAT(assumedCoordinates[(i) * 3 + 2],
                 Catch::Matchers::WithinRel(expectedCoord, 1e-5));
    }
  }

  SECTION("R_g can be computed in both ways")
  {
    const size_t molIdx = GENERATE(0, 1);
    CAPTURE(molIdx);
    // first method
    CHECK_THAT(molecules[molIdx].computeRadiusOfGyration(),
               Catch::Matchers::WithinRel(15. / 4., 1e-5));
    // second method
    CHECK_THAT(molecules[molIdx].computeRadiusOfGyrationWithDerivedImageFlags(),
               Catch::Matchers::WithinRel(15. / 4., 1e-5));
  }

  SECTION("R_g is invariant under uniform translation and image-flag shifts")
  {
    const double shift = GENERATE(take(4, random(-50.0, 50.0)));
    const int imgShift = GENERATE(take(4, random(-5, 5)));
    CAPTURE(shift, imgShift);

    for (const pe::Atom& atom : universe.getAtoms()) {
      const pe::Atom shiftedAtom(atom.getId(),
                                 atom.getType(),
                                 atom.getX() + shift,
                                 atom.getY() - 0.5 * shift,
                                 atom.getZ() + 0.25 * shift,
                                 atom.getNX() + imgShift,
                                 atom.getNY() - imgShift,
                                 atom.getNZ() + imgShift);
      universe.replaceAtom(atom.getId(), shiftedAtom);
    }
    const std::vector<pe::Molecule> shiftedMolecules = universe.getMolecules();
    REQUIRE(shiftedMolecules.size() == 2);
    for (size_t molIdx = 0; molIdx < shiftedMolecules.size(); ++molIdx) {
      CHECK_THAT(shiftedMolecules[molIdx].computeRadiusOfGyration(),
                 Catch::Matchers::WithinRel(15. / 4., 1e-5));
      CHECK_THAT(
        shiftedMolecules[molIdx].computeRadiusOfGyrationWithDerivedImageFlags(),
        Catch::Matchers::WithinRel(15. / 4., 1e-5));
    }
  }
}

TEST_CASE("Strand Ends are found", "[entity][Molecule]")
{
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  std::string suspectedPath =
    "../pylimer_tools/fixtures/structure/crosslinked_M10000_N39_p_0.9.out";
  if (std::filesystem::exists(suspectedPath)) {
    universeSeq.initializeFromDataSequence({ { suspectedPath } });
    REQUIRE(universeSeq.getLength() == 1);

    pe::Universe universe = universeSeq.atIndex(0);
    std::vector<pe::Molecule> molecules = universe.getChainsWithCrosslinker(2);

    for (pe::Molecule chain : molecules) {
      std::vector<pe::Atom> chainEnds = chain.getChainEnds(2, true);
      CHECK(chainEnds.size() == 2);
      if (chain.getType() == pe::MoleculeType::PRIMARY_LOOP) {
        CHECK(chainEnds[0] == chainEnds[1]);
        CHECK(chain.getChainEnds(2, false).size() == 1);
      }
    }
  } else {
    std::cout << "Skipping test: file " << suspectedPath << " not found."
              << std::endl;
  }
}

TEST_CASE("Molecule equality works", "[entity][Molecule]")
{
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  std::string suspectedPath =
    std::string(PYLIMER_TEST_FIXTURES_DIR) + "/structure/";

  std::string inputFile =
    suspectedPath + "square_lattice_2x2_a_5.2d.structure.out";
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);
  pe::Molecule chain0 = chains[0];

  CHECK(chain0 == chains[0]);
  CHECK(chain0 != chains[1]);

  CHECK(chain0.containsAtom(chain0.getAtomByVertexIdx(1)));
}
