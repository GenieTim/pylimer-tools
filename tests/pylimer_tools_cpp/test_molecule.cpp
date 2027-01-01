#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include <algorithm>
#include <array>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <iostream>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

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
    // REQUIRE(molecule1.computeSquaredRadiusOfGyration() ==
    // Catch::Approx(0.0));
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
    pe::AtomId fromId = 0;
    pe::AtomId toId = 0;
    int crosslinkerType = 0;
    bool throwIfNotFound = true;
    size_t expectedNrOfBonds = 0;
    std::tie(
      fromId, toId, crosslinkerType, throwIfNotFound, expectedNrOfBonds) =
      GENERATE(table<pe::AtomId, pe::AtomId, int, bool, size_t>({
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
    pe::VertexIdx fromIdx = 0;
    pe::VertexIdx toIdx = 0;
    int maxLength = -1;
    int expectedLength = 0;
    std::tie(fromIdx, toIdx, maxLength, expectedLength) =
      GENERATE(table<pe::VertexIdx, pe::VertexIdx, int, int>({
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
    std::vector<pe::VertexIdx> allVertices;
    allVertices.reserve(universe.getNrOfAtoms());
    for (pe::AtomId i = 1;
         i <= static_cast<pe::AtomId>(universe.getNrOfAtoms());
         ++i) {
      allVertices.push_back(universe.getIdxByAtomId(i));
    }
    CHECK(allVertices.size() == universe.getNrOfAtoms());
    Eigen::VectorXd coordinates =
      universe.getUnwrappedVertexCoordinates(allVertices, box);
    CHECK(coordinates.size() ==
          static_cast<Eigen::Index>(universe.getNrOfAtoms() * 3));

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
  CHECK_THROWS(molecules[0].computeSquaredRadiusOfGyration());
  CHECK_THROWS(
    molecules[0].computeSquaredRadiusOfGyrationWithDerivedImageFlags());
  universe.setMasses(masses);
  molecules = universe.getMolecules();
  CHECK(molecules.size() == 2);

  SECTION("Coordinates are derived correctly")
  {
    std::vector<pe::VertexIdx> vertices;
    for (int i = 0; i < molecules[1].getNrOfAtoms(); i++) {
      vertices.push_back(static_cast<pe::VertexIdx>(i));
    }
    const Eigen::VectorXd assumedCoordinates =
      molecules[1].getAssumedVertexCoordinates(box, vertices);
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
    CHECK_THAT(molecules[molIdx].computeSquaredRadiusOfGyration(),
               Catch::Matchers::WithinRel(15. / 4., 1e-5));
    // second method
    CHECK_THAT(
      molecules[molIdx].computeSquaredRadiusOfGyrationWithDerivedImageFlags(),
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
      CHECK_THAT(shiftedMolecules[molIdx].computeSquaredRadiusOfGyration(),
                 Catch::Matchers::WithinRel(15. / 4., 1e-5));
      CHECK_THAT(shiftedMolecules[molIdx]
                   .computeSquaredRadiusOfGyrationWithDerivedImageFlags(),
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

TEST_CASE("Molecules compute mass-weighted radius of gyration with unequal "
          "masses",
          "[entity][Molecule]")
{
  // Box [0, 10]^3 with a 3-atom chain crossing the x boundary:
  // Unwrapped positions:
  //   atom 1 (type 1, m = 1.0): (9.0, 0.0, 0.0) -> wrapped (9.0, 0.0, 0.0),
  //   nx=0 atom 2 (type 2, m = 2.0): (11.0, 2.0, 0.0) -> wrapped (1.0, 2.0,
  //   0.0), nx=1 atom 3 (type 3, m = 5.0): (13.0, 2.0, 4.0) -> wrapped
  //   (3.0, 2.0, 4.0), nx=1
  // Total mass M = 8.0
  // COM = (1*(9,0,0) + 2*(11,2,0) + 5*(13,2,4)) / 8 = (12.0, 1.75, 2.5)
  // Rg^2 = (1*|(9,0,0)-COM|^2 + 2*|(11,2,0)-COM|^2 + 5*|(13,2,4)-COM|^2) / 8
  //      = (1*(9 + 3.0625 + 6.25) + 2*(1 + 0.0625 + 6.25) + 5*(1 + 0.0625
  //      + 2.25)) / 8 = (18.3125 + 14.625 + 16.5625) / 8 = 49.5 / 8 = 6.1875
  const pe::Box box(0.0, 10.0, 0.0, 10.0, 0.0, 10.0);
  pe::Universe universe(box);
  universe.addAtoms({ 1, 2, 3 },
                    { 1, 2, 3 },
                    { 9.0, 1.0, 3.0 },
                    { 0.0, 2.0, 2.0 },
                    { 0.0, 0.0, 4.0 },
                    { 0, 1, 1 },
                    { 0, 0, 0 },
                    { 0, 0, 0 });
  universe.addBonds({ 1, 2 }, { 2, 3 });
  universe.setMasses({ { 1, 1.0 }, { 2, 2.0 }, { 3, 5.0 } });

  const std::vector<pe::Molecule> molecules = universe.getMolecules();
  REQUIRE(molecules.size() == 1);
  const pe::Molecule& mol = molecules[0];

  const double m1 = 1.0;
  const double m2 = 2.0;
  const double m3 = 5.0;
  const double totalMass = m1 + m2 + m3;
  const Eigen::Vector3d r1(9.0, 0.0, 0.0);
  const Eigen::Vector3d r2(11.0, 2.0, 0.0);
  const Eigen::Vector3d r3(13.0, 2.0, 4.0);
  const Eigen::Vector3d com = (m1 * r1 + m2 * r2 + m3 * r3) / totalMass;
  CHECK_THAT(com[0], Catch::Matchers::WithinRel(12.0, 1e-12));
  CHECK_THAT(com[1], Catch::Matchers::WithinRel(1.75, 1e-12));
  CHECK_THAT(com[2], Catch::Matchers::WithinRel(2.5, 1e-12));

  const double expectedRg2 =
    (m1 * (r1 - com).squaredNorm() + m2 * (r2 - com).squaredNorm() +
     m3 * (r3 - com).squaredNorm()) /
    totalMass;
  CHECK_THAT(expectedRg2, Catch::Matchers::WithinRel(6.1875, 1e-12));

  CHECK_THAT(mol.computeTotalMass(),
             Catch::Matchers::WithinRel(totalMass, 1e-12));
  CHECK_THAT(mol.computeSquaredRadiusOfGyration(),
             Catch::Matchers::WithinRel(expectedRg2, 1e-12));
  CHECK_THAT(mol.computeSquaredRadiusOfGyrationWithDerivedImageFlags(),
             Catch::Matchers::WithinRel(expectedRg2, 1e-12));
}

TEST_CASE("Molecule::operator== is symmetric with strict edge superset",
          "[entity][Molecule]")
{
  SECTION("Different Universes on identical atoms with subset vs superset "
          "edges")
  {
    pe::Universe u1(10.0, 10.0, 10.0);
    u1.addAtoms({ 1, 2, 3 },
                { 1, 1, 1 },
                { 0.0, 1.0, 2.0 },
                { 0.0, 0.0, 0.0 },
                { 0.0, 0.0, 0.0 },
                { 0, 0, 0 },
                { 0, 0, 0 },
                { 0, 0, 0 });
    u1.addBonds({ 1, 2 }, { 2, 3 });

    pe::Universe u2(10.0, 10.0, 10.0);
    u2.addAtoms({ 1, 2, 3 },
                { 1, 1, 1 },
                { 0.0, 1.0, 2.0 },
                { 0.0, 0.0, 0.0 },
                { 0.0, 0.0, 0.0 },
                { 0, 0, 0 },
                { 0, 0, 0 },
                { 0, 0, 0 });
    u2.addBonds({ 1, 2, 1 }, { 2, 3, 3 });

    const pe::Molecule m1 = u1.getMolecules().at(0);
    const pe::Molecule m2 = u2.getMolecules().at(0);
    REQUIRE(m1.getNrOfAtoms() == 3);
    REQUIRE(m2.getNrOfAtoms() == 3);
    REQUIRE(m1.getNrOfBonds() == 2);
    REQUIRE(m2.getNrOfBonds() == 3);

    CHECK(m1 != m2);
    CHECK(m2 != m1);
    CHECK_FALSE(m1 == m2);
    CHECK_FALSE(m2 == m1);
  }
}

TEST_CASE("Molecule snapshot remains immutable after parent Universe mutation "
          "and destruction",
          "[entity][Molecule]")
{
  pe::Molecule snapshot;
  std::vector<pe::Atom> expectedAtoms;
  const pe::Box expectedBox(20.0, 20.0, 20.0);
  double expectedEndToEndDistance = 0.0;

  {
    pe::Universe universe(expectedBox);
    universe.addAtoms({ 1, 2, 3 },
                      { 2, 1, 2 },
                      { 1.0, 2.5, 5.0 },
                      { 0.0, 0.0, 0.0 },
                      { 0.0, 0.0, 0.0 },
                      { 0, 0, 0 },
                      { 0, 0, 0 },
                      { 0, 0, 0 });
    universe.addBonds({ 1, 2 }, { 2, 3 });

    const std::vector<pe::Molecule> chains =
      universe.getChainsWithCrosslinker(2);
    REQUIRE(chains.size() == 1);
    snapshot = chains[0];
    expectedAtoms = snapshot.getAtoms();
    expectedEndToEndDistance = snapshot.computeEndToEndDistance();
    REQUIRE_THAT(expectedEndToEndDistance,
                 Catch::Matchers::WithinRel(4.0, 1e-12));

    // Mutate the parent Universe in-place after snapshot creation
    universe.replaceAtom(3, pe::Atom(3, 2, 9.0, 4.0, 0.0, 1, 0, 0));
    universe.addAtoms(
      { 4 }, { 1 }, { 6.0 }, { 6.0 }, { 6.0 }, { 0 }, { 0 }, { 0 });
    universe.removeAtoms({ 2 });
    universe.setBox(pe::Box(50.0, 60.0, 70.0), false);

    CHECK(snapshot.getAtoms() == expectedAtoms);
    CHECK(snapshot.getBox() == expectedBox);
    CHECK_THAT(snapshot.computeEndToEndDistance(),
               Catch::Matchers::WithinRel(expectedEndToEndDistance, 1e-12));
  }

  // Parent Universe is now destroyed
  CHECK(snapshot.getNrOfAtoms() == 3);
  CHECK(snapshot.getNrOfBonds() == 2);
  CHECK(snapshot.getAtoms() == expectedAtoms);
  CHECK(snapshot.getBox() == expectedBox);
  CHECK_THAT(snapshot.computeEndToEndDistance(),
             Catch::Matchers::WithinRel(expectedEndToEndDistance, 1e-12));
}

TEST_CASE("Molecule::getOverallBondSumFromTo and getNrOfBondsFromTo handle "
          "primary loops and 1-atom molecules",
          "[entity][Molecule]")
{
  SECTION("Closed PBC-spanning primary loop preserves positive bond sum sign")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.setMasses({ { 1, 1.0 }, { 2, 1.0 } });
    // Crosslinker 1 at x=0, beads 2 at x=4, 3 at x=8 -> steps +4, +4, +2 = +10
    u.addAtoms({ 1, 2, 3 },
               { 2, 1, 1 },
               { 0.0, 4.0, 8.0 },
               { 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0 },
               { 0, 0, 0 },
               { 0, 0, 0 },
               { 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 1 });

    const std::vector<pe::Molecule> chains = u.getChainsWithCrosslinker(2);
    REQUIRE(chains.size() == 1);
    const Eigen::Vector3d loopSum = chains[0].getOverallBondSum(2, true);
    const Eigen::Vector3d fromToSum =
      chains[0].getOverallBondSumFromTo(1, 1, 2, true);
    CHECK(fromToSum.isApprox(loopSum, 1e-12));
    CHECK_THAT(std::abs(fromToSum[0]), Catch::Matchers::WithinAbs(10.0, 1e-12));
  }

  SECTION("1-atom molecule getNrOfBondsFromTo returns 0 for same atom")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    u.setMasses({ { 1, 1.0 } });
    u.addAtoms({ 1 }, { 1 }, { 1.0 }, { 2.0 }, { 3.0 }, { 0 }, { 0 }, { 0 });

    const std::vector<pe::Molecule> mols = u.getMolecules(-1);
    REQUIRE(mols.size() == 1);
    CHECK(mols[0].getNrOfBondsFromTo(1, 1, -1, true) == 0);
    CHECK(mols[0]
            .getOverallBondSumFromTo(1, 1, -1, true)
            .isApprox(Eigen::Vector3d::Zero(), 1e-12));
  }
}

TEST_CASE("Molecules sum minimum-image bonds in triclinic boxes",
          "[entity][Molecule]")
{
  const pe::Box box(0.0, 6.0, 0.0, 5.0, 0.0, 4.0, 1.5, -1.0, 0.8);
  pe::Universe universe(box);
  // a chain spanning the box several times, given in wrapped coordinates
  const Eigen::Vector3d bond(1.1, 0.7, -0.9);
  std::vector<pe::AtomId> ids;
  std::array<std::vector<double>, 3> wrapped;
  std::array<std::vector<int>, 3> images;
  for (int i = 0; i < 20; ++i) {
    const Eigen::Vector3d position = i * bond;
    Eigen::Vector3d w = Eigen::Vector3d::Zero();
    Eigen::Vector3i n = Eigen::Vector3i::Zero();
    box.wrapCoordinatesWithImageFlags(position[0],
                                      position[1],
                                      position[2],
                                      w[0],
                                      w[1],
                                      w[2],
                                      n[0],
                                      n[1],
                                      n[2]);
    ids.push_back(i + 1);
    for (size_t d = 0; d < 3; ++d) {
      wrapped[d].push_back(w[static_cast<Eigen::Index>(d)]);
      images[d].push_back(n[static_cast<Eigen::Index>(d)]);
    }
  }
  std::vector<int> types(20);
  for (size_t i = 0; i < types.size(); ++i) {
    types[i] = static_cast<int>(i % 2) + 1;
  }
  universe.addAtoms(ids,
                    types,
                    wrapped[0],
                    wrapped[1],
                    wrapped[2],
                    images[0],
                    images[1],
                    images[2]);
  universe.addBonds(std::vector<pe::AtomId>(ids.begin(), ids.end() - 1),
                    std::vector<pe::AtomId>(ids.begin() + 1, ids.end()));
  universe.setMasses({ { 1, 1.5 }, { 2, 0.5 } });

  const std::vector<pe::Molecule> molecules = universe.getMolecules();
  REQUIRE(molecules.size() == 1);
  CHECK((molecules[0].getOverallBondSum() - 19.0 * bond).norm() < 1e-12);

  double massSum = 0.0;
  double firstMoment = 0.0;
  double secondMoment = 0.0;
  for (int i = 0; i < 20; ++i) {
    const double mass = i % 2 == 0 ? 1.5 : 0.5;
    massSum += mass;
    firstMoment += mass * i;
    secondMoment += mass * i * i;
  }
  const double mean = firstMoment / massSum;
  const double expected =
    (secondMoment / massSum - mean * mean) * bond.squaredNorm();
  CHECK_THAT(molecules[0].computeSquaredRadiusOfGyration(),
             Catch::Matchers::WithinRel(expected, 1e-12));
  CHECK_THAT(molecules[0].computeSquaredRadiusOfGyrationWithDerivedImageFlags(),
             Catch::Matchers::WithinRel(expected, 1e-12));
}

TEST_CASE("Molecule cache access is thread-safe and preserves self-loop "
          "semantics",
          "[entity][Molecule]")
{
  SECTION("Self-loop appears once in adjacency and edge queries")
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
    // Edge 0: self-loop on vertex 0; edge 1: 0-1
    u.addBonds({ 1, 1 }, { 1, 2 });

    const std::vector<pe::Molecule> mols = u.getMolecules(-1);
    REQUIRE(mols.size() == 1);
    const pe::Molecule& mol = mols[0];
    const pe::VertexIdx idx1 = mol.getIdxByAtomId(1);
    const pe::VertexIdx idx2 = mol.getIdxByAtomId(2);

    const std::vector<pe::VertexIdx> nbs1 = mol.getVertexIdxsConnectedTo(idx1);
    REQUIRE(nbs1.size() == 2);
    CHECK(std::count(nbs1.begin(), nbs1.end(), idx1) == 1);
    CHECK(std::count(nbs1.begin(), nbs1.end(), idx2) == 1);

    const std::vector<pe::EdgeIdx> inc1 = mol.getIncidentEdgeIds(idx1);
    REQUIRE(inc1.size() == 2);

    const std::vector<pe::EdgeIdx> selfEdges = mol.getEdgeIdsFromTo(idx1, idx1);
    REQUIRE(selfEdges.size() == 1);
    const std::vector<pe::EdgeIdx> betweenEdges =
      mol.getEdgeIdsFromTo(idx1, idx2);
    REQUIRE(betweenEdges.size() == 1);
  }

  SECTION("Concurrent getKey, mapGlobalToLocal, and CSR adjacency queries")
  {
    constexpr size_t kChainLen = 40; // > kLinearLookupThreshold (32)
    pe::Universe u(100.0, 100.0, 100.0);
    std::vector<pe::AtomId> ids;
    std::vector<int> types(kChainLen, 1);
    std::vector<double> xs(kChainLen, 0.0);
    std::vector<double> ys(kChainLen, 0.0);
    std::vector<double> zs(kChainLen, 0.0);
    std::vector<int> zeros(kChainLen, 0);
    ids.reserve(kChainLen);
    for (size_t i = 0; i < kChainLen; ++i) {
      ids.push_back(static_cast<pe::AtomId>(i + 1));
      xs[i] = static_cast<double>(i);
    }
    u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
    u.addBonds(std::vector<pe::AtomId>(ids.begin(), ids.end() - 1),
               std::vector<pe::AtomId>(ids.begin() + 1, ids.end()));

    const std::vector<pe::Molecule> mols = u.getMolecules(-1);
    REQUIRE(mols.size() == 1);
    const pe::Molecule& mol = mols[0];

    constexpr size_t kNumThreads = 8;
    std::vector<std::string> keys(kNumThreads);
    std::vector<std::vector<pe::VertexIdx>> midNeighbors(kNumThreads);
    std::vector<std::vector<pe::EdgeIdx>> midIncEdges(kNumThreads);
    std::vector<std::string> copyKeys(kNumThreads);
    std::vector<std::thread> threads;
    threads.reserve(kNumThreads);

    for (size_t t = 0; t < kNumThreads; ++t) {
      // Catch2 assertion macros are not thread-safe: only collect here
      threads.emplace_back([&, t]() {
        keys[t] = mol.getKey();
        const pe::VertexIdx mid = mol.getIdxByAtomId(20);
        midNeighbors[t] = mol.getVertexIdxsConnectedTo(mid);
        midIncEdges[t] = mol.getIncidentEdgeIds(mid);
        const pe::Molecule copy(mol);
        copyKeys[t] = copy.getKey();
      });
    }
    for (std::thread& th : threads) {
      th.join();
    }

    for (size_t t = 0; t < kNumThreads; ++t) {
      CHECK(copyKeys[t] == keys[0]);
      CHECK(keys[t] == keys[0]);
      CHECK(midNeighbors[t] == midNeighbors[0]);
      CHECK(midIncEdges[t] == midIncEdges[0]);
    }
    CHECK(midNeighbors[0].size() == 2);
    CHECK(midIncEdges[0].size() == 2);
  }
}
