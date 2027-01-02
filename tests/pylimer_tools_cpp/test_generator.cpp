#include "../../src/pylimer_tools_cpp/calc/InternalCoordinates.h"
#include "../../src/pylimer_tools_cpp/calc/UniverseStats.h"
#include "../../src/pylimer_tools_cpp/entities/Atom.h"
#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Molecule.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/io/DataFileWriter.h"
#include "../../src/pylimer_tools_cpp/sim/MCSimulator.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSimulator.h"
#include "../../src/pylimer_tools_cpp/topo/ActiveNetwork.h"
#include "../../src/pylimer_tools_cpp/topo/Decomposition.h"
#include "../../src/pylimer_tools_cpp/topo/EntanglementDetector.h"
#include "../../src/pylimer_tools_cpp/topo/LoopAnalysis.h"
#include "../../src/pylimer_tools_cpp/utils/FastRng.h"
#include "../../src/pylimer_tools_cpp/utils/MCUniverseGenerator.h"
#include <algorithm>
#include <array>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <numbers>
#include <set>
#include <sstream>
#include <type_traits>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;
namespace pc = pylimer_tools::calc;
namespace pt = pylimer_tools::topo;
using pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode;

/**
 * Utility functions to validate the resulting distributions
 */

double
normalCDF(double x) // Phi(-∞, x) aka N(x)
{
  return std::erfc(-x / std::sqrt(2)) / 2;
}

/**
 * @brief Performs the Anderson-Darling test to check if observations follow a
 * normal distribution
 *
 * This function implements the Anderson-Darling test to determine whether a
 * given set of observations follows a normal distribution with specified mean
 * and variance. The test is performed at a 10% significance level.
 *
 * Sources:
 * - https://www.itl.nist.gov/div898/handbook/eda/section3/eda35e.htm
 * - https://en.wikipedia.org/wiki/Anderson%E2%80%93Darling_test
 *
 * @param observations Vector of observed values to be tested
 * @param expectedMean The expected mean of the normal distribution
 * @param expectedVariance The expected variance of the normal distribution
 * @return bool Returns true if the observations follow the specified normal
 * distribution (null hypothesis cannot be rejected at 10% significance level),
 *              false otherwise
 */
bool
andersonDarlingNormalDistributionTest(Eigen::VectorXd observations,
                                      const double expectedMean,
                                      const double expectedVariance)
{
  std::ranges::sort(observations);
  const double n = observations.size();

  // if (std::abs(sampleMean) < 1e-4 || std::abs(expectedMean) < 1e-4) {
  //   CHECK_THAT(sampleMean, Catch::Matchers::WithinAbs(expectedMean, 10. /
  //   n));
  // } else {
  //   CHECK_THAT(sampleMean, Catch::Matchers::WithinRel(expectedMean, 0.1));
  // }
  // CHECK_THAT(sampleVariance, Catch::Matchers::WithinRel(expectedVariance,
  // 0.1)); Eigen::VectorXd normalizedObservations =
  //   (observations.array() - sampleMean).matrix() / std::sqrt(sampleVariance);
  Eigen::VectorXd normalizedObservations =
    (observations.array() - expectedMean).matrix() /
    std::sqrt(expectedVariance);

  double A2 = -n;
  for (double i = 0; i < n; ++i) {
    A2 -= ((2. * (i + 1) - 1.) / n) *
          (std::log(
             normalCDF(normalizedObservations(static_cast<Eigen::Index>(i)))) +
           std::log(1. - normalCDF(normalizedObservations(
                           static_cast<Eigen::Index>(n - (i + 1))))));
  }

  // Case 0, 10 % significance level,
  // according to Marsaglia & Marsaglia
  return A2 < 1.933;
}

/**
 * Actual test cases
 */
TEST_CASE("Certain configurations do not lead to memory corruption",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"Certain configurations do not lead to memory "
               "corruption\""
            << std::endl;
  // the following parameters have led to a `double free or corruption` error?!?
  constexpr int nrOfCrosslinkers = static_cast<int>(5e4 * 2 * 0.7 / 7);
  const double sideLength = std::cbrt((10 * 5e4 * nrOfCrosslinkers) / 0.85);
  pu::MCUniverseGenerator generator =
    pu::MCUniverseGenerator(sideLength, sideLength, sideLength);
  REQUIRE_NOTHROW(generator.setSeed(68419));
  REQUIRE_NOTHROW(generator.setBeadDistance(0.965));

  pe::Universe universe = generator.getUniverse();
  REQUIRE(universe.getNrOfAtoms() == 0);

  generator.addCrosslinkers(nrOfCrosslinkers);
  REQUIRE_THROWS(generator.linkStrandsToConversion(0.2));
  universe = generator.getUniverse();
  REQUIRE(universe.getNrOfAtoms() == nrOfCrosslinkers);
}

TEST_CASE("Universe can be generated", "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"Universe can be generated\"" << std::endl;
  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.964);
  generator.addCrosslinkers(100, 4, 2);
  generator.addSolventChains(100, 16, 3);
  generator.addStrands((4 / 2) * 100, 16);
  generator.configNrOfMCSteps(10);
  generator.useLinearMaxDistance(1.);
  generator.linkStrandsToConversion(0.8);

  pe::Universe universe = generator.getUniverse();
  std::map<int, double> weights;
  weights[1] = 1.0;
  weights[2] = 1.0;
  weights[3] = 1.0;
  universe.setMasses(weights);
  REQUIRE(universe.getVolume() == 10.0 * 10.0 * 10.0);

  const pe::AngleList angles = pc::detectAngles(universe);
  std::vector<int> angleTypes;
  angleTypes.reserve(angles.size());
  for (size_t i = 0; i < angles.size(); i++) {
    angleTypes.push_back(1);
  }
  universe.addAngles(angles.from, angles.via, angles.to, angleTypes);
  REQUIRE(universe.getNrOfAngles() > 0);

  SECTION("Nrs of chains is correct")
  {
    REQUIRE(universe.getAtomsOfType(2).size() == 100);
    REQUIRE(universe.getAtomsOfType(1).size() == (4 / 2) * 100 * 16);
    REQUIRE(universe.getMolecules(2).size() == (4 / 2) * 100 + 100);
  }

  SECTION("Universe is generated deterministically")
  {
    pu::MCUniverseGenerator generator2 =
      pu::MCUniverseGenerator(10.0, 10.0, 10.0);
    generator2.setSeed(8804);
    generator2.setBeadDistance(0.964);
    generator2.addCrosslinkers(100, 4, 2);
    generator2.addSolventChains(100, 16, 3);
    generator2.addStrands((4 / 2) * 100, 16);
    generator2.configNrOfMCSteps(10);
    generator.useLinearMaxDistance(1.);
    generator2.linkStrandsToConversion(0.8);

    pe::Universe universe2 = generator2.getUniverse();

    REQUIRE(universe.getNrOfAtoms() == universe2.getNrOfAtoms());
    REQUIRE(universe.getNrOfBonds() == universe2.getNrOfBonds());
    REQUIRE(universe.getAtom(3) == universe2.getAtom(3));

    const std::vector<pe::Molecule>& molecules = universe.getMolecules(2);
    CHECK(molecules.size() == (4 / 2) * 100 + 100);
    for (const pe::Molecule& molecule : molecules) {
      CHECK(molecule.getNrOfAtoms() == 16);
    }

    std::vector<double> bondLengths = pc::computeBondLengths(universe);
    for (const double bondLength : bondLengths) {
      CHECK(bondLength > 0.0);
      CHECK(bondLength < 3.5);
    }
  }

  SECTION("Errors are thrown")
  {
    // nr of strands and strand lengths must be same:
    REQUIRE_THROWS(generator.addStrands(3, { { 10, 100 } }, 1));
    // not enough strands to reach conversion:
    generator.addStrands(2, 10, 1);
    REQUIRE_THROWS(generator.linkStrandsToConversion(2.0));
    REQUIRE_THROWS(generator.addRandomlyFunctionalizedStrands(
      2,
      { 10, 10 },
      7,
      3,
      2,
      2,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE));
    CHECK_THROWS(generator.addRandomlyFunctionalizedStrands(0, {}, 2));
    CHECK_THROWS(generator.addRandomlyFunctionalizedStrands(1, {}, 2));
    CHECK_THROWS(generator.addMonofunctionalStrands(1, std::vector<int>{}, -1));
    CHECK_THROWS(generator.addCrosslinkersAt(Eigen::VectorXd::Zero(2)));
    CHECK_THROWS(generator.addCrosslinkersAt(Eigen::VectorXd::Zero(6), -1));
  }

  // SECTION("Universe can be written and read again") {
  //   pu::DataFileWriter writer = pu::DataFileWriter(universe);
  //   writer.configIncludeAngles(true);
  //   std::string file = "tmp_data_file_with_mc.structure.out";
  //   writer.writeToFile(file);
  //   pe::UniverseSequence seq = pe::UniverseSequence();
  //   seq.initializeFromDataSequence({{file}});
  //   pe::Universe readUniverse = seq.atIndex(0);

  //   REQUIRE(universe.getNrOfAtoms() == readUniverse.getNrOfAtoms());
  //   REQUIRE(universe.getNrOfBonds() == readUniverse.getNrOfBonds());
  //   REQUIRE(universe.getNrOfAngles() == readUniverse.getNrOfAngles());
  // }
}

TEST_CASE("Large Universe can be generated", "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"Large Universe can be generated\"" << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.964);
  generator.addCrosslinkers(1200, 2);

  const pe::Universe universe = generator.getUniverse();
  REQUIRE(universe.getVolume() == 10.0 * 10.0 * 10.0);
  REQUIRE(universe.getAtomsOfType(2).size() == 1200);
}

TEST_CASE("MCUniverseGenerator knows about <b> vs. <b^2>",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"MCUniverseGenerator knows about <b> vs. <b^2>\""
            << std::endl;
  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);

  SECTION("Valid bead distances")
  {
    const double val = GENERATE(take(5, random(0.1, 10.0)));
    CAPTURE(val);

    generator.setBeadDistance(val);
    CHECK(generator.getConfiguredBeadDistance() == Catch::Approx(val));
    CHECK(generator.getConfiguredMeanSquaredBeadDistance() ==
          Catch::Approx((val * val) * (3. * std::numbers::pi / 8.)));

    generator.setMeanSquaredBeadDistance(val);
    CHECK(generator.getConfiguredMeanSquaredBeadDistance() ==
          Catch::Approx(val));
    CHECK(generator.getConfiguredBeadDistance() ==
          Catch::Approx(std::sqrt(val / ((3. * std::numbers::pi) / 8.))));

    generator.setBeadDistance(0.5, false);
    CHECK(generator.getConfiguredMeanSquaredBeadDistance() ==
          Catch::Approx(val));
    CHECK(generator.getConfiguredBeadDistance() == Catch::Approx(0.5));

    generator.setMeanSquaredBeadDistance(0.25, false);
    CHECK(generator.getConfiguredMeanSquaredBeadDistance() ==
          Catch::Approx(0.25));
    CHECK(generator.getConfiguredBeadDistance() == Catch::Approx(0.5));
  }

  SECTION("Invalid bead distances throw")
  {
    const double badVal =
      GENERATE(-1.0, std::numeric_limits<double>::infinity());
    CAPTURE(badVal);

    CHECK_THROWS(generator.setMeanSquaredBeadDistance(badVal));
    CHECK_THROWS(generator.setBeadDistance(badVal));
  }
}

TEST_CASE("MCUniverseGenerator can generate without primary loops",
          "[generator][MCUniverseGenerator]")
{
  std::cout
    << "Running test \"MCUniverseGenerator can generate without primary loops\""
    << std::endl;
  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.964);
  generator.addCrosslinkers(100, 4, 2);
  generator.configPrimaryLoopProbability(0.);
  generator.configSecondaryLoopProbability(0.5);
  generator.addStrands(200, 10, 1);
  CHECK(generator.getCurrentCrosslinkerConversion() == 0.0);
  CHECK(generator.getCurrentStrandsConversion() == 0.0);

  const bool useMaxDistance = GENERATE(false, true);
  CAPTURE(useMaxDistance);

  if (useMaxDistance) {
    generator.useLinearMaxDistance(3.);
  }
  generator.linkStrandsToConversion(0.9, 1.);
  if (!useMaxDistance) {
    CHECK_THAT(generator.getCurrentCrosslinkerConversion(),
               Catch::Matchers::WithinAbs(0.9, 1e-3));
    CHECK_THAT(generator.getCurrentStrandsConversion(),
               Catch::Matchers::WithinAbs(0.9, 1e-3));
  }

  pe::Universe universe = generator.getUniverse();
  CHECK(universe.getAtomsOfType(2).size() == 100);
  CHECK(universe.getMolecules(2).size() == 200);

  // verify that no primary loops are present
  // method 1: detection of molecules
  const std::vector<pe::Molecule>& chains =
    universe.getChainsWithCrosslinker(2);
  for (const pe::Molecule& chain : chains) {
    CHECK(chain.getType() != pe::MoleculeType::PRIMARY_LOOP);
  }

  // method 2: detection of loops
  std::unordered_map<int, int> loops = pt::countLoopLengths(universe, 14);
  CHECK(loops.size() == 0);
}

TEST_CASE("Universe can crosslink up to w_sol",
          "[generator][MCUniverseGenerator][MEHPSimulator][long]")
{
  std::cout << "Running test \"Universe can crosslink up to w_sol\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.964);
  generator.addCrosslinkers(100, 4, 2);

  generator.addStrands(200, 19, 1);
  generator.linkStrandsToSolubleFraction(0.1, 1.);

  pe::Universe universe = generator.getUniverse();
  std::map<int, double> weights;
  weights[1] = 1.0;
  weights[2] = 1.0;
  universe.setMasses(weights);
  REQUIRE(universe.getVolume() == 10.0 * 10.0 * 10.0);
  REQUIRE(universe.getAtomsOfType(2).size() == 100);
  REQUIRE(universe.getAtomsOfType(1).size() == 200 * 19);

  size_t nFreeStrands = 0;
  for (const pe::Molecule& mol : universe.getChainsWithCrosslinker(2)) {
    nFreeStrands += mol.getType() == pe::MoleculeType::FREE_CHAIN;
  }

  std::vector<pe::Universe> clusters = pt::getClusters(universe);
  CHECK(clusters.size() < 20);

  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer =
    pylimer_tools::sim::mehp::MEHPSimulator(
      universe,
      {},
      2,
      pylimer_tools::sim::mehp::EntanglementMode::NONE,
      nullptr,
      false,
      true, // keep 2-functional crosslinkers, like the generator does
      false,
      false); // strands are too long for the minimum image convention

  forceRelaxer.run(pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig{});

  CHECK_THAT(
    0.1,
    Catch::Matchers::WithinAbs(forceRelaxer.getSolubleWeightFraction(), 0.05));

  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer2 =
    generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  forceRelaxer2.configAssumeBoxLargeEnough(true);

  pylimer_tools::sim::mehp::MEHPSimulator forceBalance =
    generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  forceBalance.configAssumeBoxLargeEnough(true);

  // compare structures before running optimization procedures
  CHECK(static_cast<size_t>(forceBalance.getNrOfSprings()) ==
        forceRelaxer2.getNrOfSprings());
  CHECK(static_cast<size_t>(forceBalance.getNrOfSprings()) ==
        forceRelaxer.getNrOfSprings());
  Eigen::VectorXd fbVecs = forceBalance.getSpringVectors();
  Eigen::VectorXd frVecs = forceRelaxer2.getSpringVectors();
  REQUIRE(fbVecs.size() == 3 * forceBalance.getNrOfSprings());
  CHECK(frVecs.isApprox(fbVecs));
  CHECK_THAT(
    forceBalance.getNrOfActiveSprings(1e-2),
    Catch::Matchers::WithinAbs(forceRelaxer2.getNrOfActiveSprings(1e-2), 1));
  CHECK_THAT(
    forceBalance.getGammaFactor(1.),
    Catch::Matchers::WithinRel(forceRelaxer2.getGammaFactor(1.), 0.01));

  // run force relaxation
  forceRelaxer2.run(pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig{});

  CHECK_THAT(
    forceRelaxer2.countActiveClusteredAtoms(),
    Catch::Matchers::WithinAbs(forceRelaxer.countActiveClusteredAtoms(), 1));

  // also run slip-link balance
  forceBalance.run(pylimer_tools::sim::mehp::MEHPSlipLinkSolverConfig{});

  CHECK_NOTHROW(forceBalance.validateNetwork());
  CHECK(static_cast<size_t>(forceBalance.getNrOfSprings()) ==
        forceRelaxer.getNrOfSprings());
  CHECK_THAT(forceBalance.getGammaFactor(1.),
             Catch::Matchers::WithinRel(forceRelaxer.getGammaFactor(1.), 0.05));
  CHECK_THAT(
    forceBalance.getNrOfActiveSprings(1e-2),
    Catch::Matchers::WithinAbs(forceRelaxer.getNrOfActiveSprings(1e-2), 1));

  // and finally linear system solver
  pylimer_tools::sim::mehp::MEHPSimulator forceBalance2 =
    pylimer_tools::sim::mehp::MEHPSimulator(universe);
  forceBalance2.run();
  CHECK_THAT(forceBalance2.getSolubleWeightFraction(),
             Catch::Matchers::WithinAbs(0.1, 0.05));
  double activeClusteredAtomsFromUniverse =
    forceBalance2.countActiveClusteredAtoms();
  forceBalance2.configAssumeNetworkIsComplete(true);
  CHECK_THAT(forceBalance2.getSolubleWeightFraction(),
             Catch::Matchers::WithinAbs(0.1, 0.05));
  double activeClusteredAtomsFromNetwork =
    forceBalance2.countActiveClusteredAtoms();
  CHECK_THAT(activeClusteredAtomsFromUniverse,
             Catch::Matchers::WithinRel(activeClusteredAtomsFromNetwork, 0.01));

  // including the free chains, to compare the clusters with the universe
  pylimer_tools::sim::mehp::MEHPSimulator forceBalance2Generator =
    generator.getMEHPSimulator({},
                               pylimer_tools::sim::mehp::EntanglementMode::NONE,
                               nullptr,
                               false, // is2D
                               2,     // crossLinkerType
                               false, // removeDanglingChains
                               true); // includeFreeChains
  forceBalance2Generator.run();
  CHECK_THAT(forceBalance2Generator.getSolubleWeightFraction(),
             Catch::Matchers::WithinRel(
               forceBalance2.getSolubleWeightFraction(), 0.005));
  double activeClusteredAtomsFromGenerator =
    forceBalance2Generator.countActiveClusteredAtoms();
  CHECK_THAT(
    activeClusteredAtomsFromNetwork,
    Catch::Matchers::WithinRel(activeClusteredAtomsFromGenerator, 0.01));

  Eigen::ArrayXi clusterIndicesPerLink =
    Eigen::ArrayXi::Constant(forceBalance2Generator.getNrOfLinks(), -1);
  Eigen::ArrayXi clusterIndicesPerStrand =
    Eigen::ArrayXi::Constant(forceBalance2Generator.getNrOfStrands(), -1);
  Eigen::Index minIndexWithoutCluster = 0;
  int currentClusterIdx = 0;
  pylimer_tools::sim::mehp::MEHPNetwork net2 =
    forceBalance2Generator.getNetwork();
  while ((clusterIndicesPerLink < 0).any()) {
    while (clusterIndicesPerLink[minIndexWithoutCluster] >= 0) {
      minIndexWithoutCluster++;
    }
    // find clusters
    clusterIndicesPerLink[minIndexWithoutCluster] = currentClusterIdx;
    bool didChange = true;
    while (didChange) {
      didChange = false;
      for (Eigen::Index linkIdx = 0;
           linkIdx < static_cast<Eigen::Index>(net2.nrOfLinks);
           ++linkIdx) {
        if (clusterIndicesPerLink[linkIdx] != currentClusterIdx) {
          continue;
        }

        for (const int strandIdx :
             net2.strandIndicesOfLink[static_cast<size_t>(linkIdx)]) {
          clusterIndicesPerStrand[strandIdx] = currentClusterIdx;
          for (const int strandsLinkIdx :
               net2.linkIndicesOfStrand[static_cast<size_t>(strandIdx)]) {
            if (clusterIndicesPerLink[strandsLinkIdx] < 0) {
              didChange = true;
              clusterIndicesPerLink[strandsLinkIdx] = currentClusterIdx;
            }
          }
        }
      }
    }
    currentClusterIdx += 1;
  }

  CHECK(static_cast<size_t>(clusterIndicesPerLink.maxCoeff() + 1) ==
        pt::getClusters(universe).size());
  CHECK(clusterIndicesPerLink.maxCoeff() + 1 == currentClusterIdx);
  // output cluster sizes
  std::map<int, int> clusterSizes;
  for (const int clusterIdx : clusterIndicesPerLink) {
    if (!clusterSizes.contains(clusterIdx)) {
      clusterSizes[clusterIdx] = 0;
    }
    clusterSizes[clusterIdx] += 1;
  }
  for (size_t strandIdx = 0; strandIdx < net2.nrOfStrands; ++strandIdx) {
    double strandNAtoms = 0;
    for (size_t springIdx : net2.springIndicesOfStrand[strandIdx]) {
      strandNAtoms +=
        net2.springContourLength[static_cast<Eigen::Index>(springIdx)] - 1;
    }
    clusterSizes[clusterIndicesPerStrand[static_cast<Eigen::Index>(
      strandIdx)]] += strandNAtoms;
  }

  std::cout << "Cluster sizes: ";
  for (const auto& [clusterIdx, size] : clusterSizes) {
    std::cout << clusterIdx << ": " << size << ", ";
  }
  std::cout << std::endl;
}

TEST_CASE("Generator can return force balance and relaxation",
          "[generator][MCUniverseGenerator][long]")
{
  std::cout
    << "Running test \"Generator can return force balance and relaxation\""
    << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.964);
  generator.addCrosslinkers(100, 4, 2);

  generator.addStrands(200, 19, 1);
  generator.linkStrandsToConversion(0.925, 1.);

  pe::Universe universe = generator.getUniverse();
  REQUIRE(universe.getVolume() == 10.0 * 10.0 * 10.0);
  REQUIRE(universe.getAtomsOfType(2).size() == 100);
  REQUIRE(universe.getAtomsOfType(1).size() == 200 * 19);

  const pylimer_tools::sim::mehp::MEHPNetwork fbNet = generator.getMEHPNetwork(
    {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  const pylimer_tools::sim::mehp::MEHPNetwork frNet = generator.getMEHPNetwork(
    {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);

  REQUIRE(fbNet.nrOfSprings == frNet.nrOfSprings);
  REQUIRE(fbNet.coordinates.isApprox(frNet.coordinates));
  REQUIRE(fbNet.springIndexA.isApprox(frNet.springIndexA));
  REQUIRE(fbNet.springIndexB.isApprox(frNet.springIndexB));
  REQUIRE(fbNet.springBoxOffset.isApprox(frNet.springBoxOffset));
  REQUIRE(fbNet.vol == frNet.vol);
  for (size_t dir = 0; dir < 3; dir++) {
    REQUIRE(fbNet.L[dir] == frNet.L[dir]);
  }

  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer2 =
    generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  forceRelaxer2.configAssumeBoxLargeEnough(true);

  pylimer_tools::sim::mehp::MEHPSimulator forceBalance =
    generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  forceBalance.configAssumeBoxLargeEnough(true);
  // compare structures before running optimization procedures
  CHECK(static_cast<size_t>(forceBalance.getNrOfSprings()) ==
        forceRelaxer2.getNrOfSprings());
  Eigen::VectorXd fbVecs = forceBalance.getSpringVectors();
  Eigen::VectorXd frVecs = forceRelaxer2.getSpringVectors();
  REQUIRE(fbVecs.size() == 3 * forceBalance.getNrOfSprings());
  REQUIRE(frVecs.size() == 3 * forceBalance.getNrOfSprings());
  CHECK(frVecs.isApprox(fbVecs));
  CHECK_THAT(
    forceBalance.getNrOfActiveSprings(1e-2),
    Catch::Matchers::WithinAbs(forceRelaxer2.getNrOfActiveSprings(1e-2), 1));
  CHECK_THAT(
    forceBalance.getGammaFactor(1.),
    Catch::Matchers::WithinRel(forceRelaxer2.getGammaFactor(1.), 0.01));

  // run force relaxation
  forceRelaxer2.run(pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig{});

  // also run slip-link balance
  forceBalance.run(pylimer_tools::sim::mehp::MEHPSlipLinkSolverConfig{});

  CHECK_NOTHROW(forceBalance.validateNetwork());
  CHECK(static_cast<size_t>(forceBalance.getNrOfSprings()) ==
        forceRelaxer2.getNrOfSprings());
  CHECK_THAT(
    forceBalance.getGammaFactor(1.),
    Catch::Matchers::WithinRel(forceRelaxer2.getGammaFactor(1.), 0.025));
  CHECK_THAT(
    forceBalance.getNrOfActiveSprings(1e-2),
    Catch::Matchers::WithinAbs(forceRelaxer2.getNrOfActiveSprings(1e-2), 1));
}

TEST_CASE("MCUniverseGenerator can remove w_sol",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"MCUniverseGenerator can remove w_sol\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.75);
  generator.addCrosslinkers(400, 4, 2);
  generator.configNrOfMCSteps(0);

  generator.addStrands(800, 10, 1);
  generator.linkStrandsToConversion(0.85, 1.);

  pe::Universe universeBeforeRemoval = generator.getUniverse();
  CHECK(universeBeforeRemoval.getAtomsOfType(2).size() == 400);
  CHECK(universeBeforeRemoval.getAtomsOfType(1).size() == 800 * 10);

  const bool rescale = GENERATE(false, true);
  CAPTURE(rescale);

  generator.removeSolubleFraction(rescale);

  pe::Universe universeAfterRemoval = generator.getUniverse();
  if (rescale) {
    CHECK(universeAfterRemoval.getVolume() < universeBeforeRemoval.getVolume());
    double densityAfter =
      universeAfterRemoval.getNrOfAtoms() / universeAfterRemoval.getVolume();
    double densityBefore =
      universeBeforeRemoval.getNrOfAtoms() / universeBeforeRemoval.getVolume();
    CHECK(densityAfter == Catch::Approx(densityBefore));
  } else {
    CHECK(universeAfterRemoval.getVolume() ==
          universeBeforeRemoval.getVolume());
  }

  CHECK(universeAfterRemoval.getAtomsOfType(2).size() < 400);
  CHECK(universeAfterRemoval.getAtomsOfType(1).size() < 800 * 10);
}

TEST_CASE("MCUniverseGenerator uses correct force relaxation network",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"MCUniverseGenerator uses correct force "
               "relaxation network\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.75);
  generator.addCrosslinkers(400, 4, 2);
  generator.configNrOfMCSteps(0);

  generator.addStrands(800, 10, 1);
  generator.useZScoreMaxDistance(3.29, 1.);
  generator.linkStrandsToConversion(0.925, 1.);

  pe::Universe universe = generator.getUniverse();
  CHECK(universe.getNrOfAtoms() == 400 + 800 * 10);
  CHECK(generator.getCurrentNrOfAtoms() == universe.getNrOfAtoms());
  CHECK(generator.getCurrentNrOfBonds() == universe.getNrOfBonds());

  pylimer_tools::sim::mehp::MEHPSimulator relaxer =
    pylimer_tools::sim::mehp::MEHPSimulator(
      universe,
      {},
      2,
      pylimer_tools::sim::mehp::EntanglementMode::NONE,
      nullptr,
      false,
      true,
      false,
      true);

  pylimer_tools::sim::mehp::MEHPSimulator relaxerFromGenerator =
    generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  relaxerFromGenerator.configAssumeBoxLargeEnough(true);

  // comparison only after running force relaxation,
  // since the box offsets, single nodes and stuff is relevant before that
  CHECK(relaxer.getNrOfSprings() == relaxerFromGenerator.getNrOfSprings());

  relaxer.run(pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig{});
  relaxerFromGenerator.run(
    pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig{});

  CHECK(relaxer.countActiveClusteredAtoms() ==
        Catch::Approx(relaxerFromGenerator.countActiveClusteredAtoms()));
  // cannot compare, since each strand end becomes a node in the from-universe
  // generation
  // CHECK(relaxer.getNrOfNodes() == relaxerFromGenerator.getNrOfNodes());
  CHECK(relaxer.getNrOfSprings() == relaxerFromGenerator.getNrOfSprings());
}

TEST_CASE("MUniverseGenerator can generate with crosslink chains",
          "[generator][MCUniverseGenerator]")
{
  std::cout
    << "Running test \"MUniverseGenerator can generate with crosslink chains\""
    << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.75);
  generator.configNrOfMCSteps(0);

  generator.addCrosslinkStrands(
    10, { 10, 10, 10, 10, 10, 10, 10, 10, 10, 10 }, 2, 2, 1);

  pe::Universe universe = generator.getUniverse();
  CHECK(generator.getCurrentNrOfAtoms() == universe.getNrOfAtoms());
  CHECK(generator.getCurrentNrOfBonds() == universe.getNrOfBonds());
  CHECK(universe.getAtomsOfType(2).size() == 2 * 10);
  CHECK(universe.getAtomsOfType(1).size() == 10 * 10);

  std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);
  CHECK(chains.size() == 10);
  for (pe::Molecule& chain : chains) {
    CHECK(chain.getNrOfAtoms() == 12);
  }

  generator.configPrimaryLoopProbability(0.);
  generator.configSecondaryLoopProbability(0.);
  generator.addStrands(20, std::vector<int>(20, 10), 3);
  generator.linkStrandsToConversion(0.5);
  universe = generator.getUniverse();

  CHECK(universe.getAtomsOfType(2).size() == 2 * 10);
  CHECK(universe.getAtomsOfType(1).size() == 10 * 10);
  CHECK(universe.getAtomsOfType(3).size() == 20 * 10);
}

TEST_CASE(
  "MCUniverseGenerator can generate with randomly functionalized chains",
  "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"MCUniverseGenerator can generate with randomly "
               "functionalized chains\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.75);
  generator.configNrOfMCSteps(0);

  SECTION("Without functionalization")
  {
    generator.addRandomlyFunctionalizedStrands(
      10, { 10, 10, 10, 10, 10, 10, 10, 10, 10, 10 }, 0., 2, 1, 1);

    pe::Universe universe = generator.getUniverse();
    CHECK(universe.getAtomsOfType(2).size() == 0);
    CHECK(universe.getAtomsOfType(1).size() == 10 * 10);

    std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);
    CHECK(chains.size() == 10);
    for (pe::Molecule& chain : chains) {
      CHECK(chain.getNrOfAtoms() == 10);
    }
  }

  SECTION("With functionalization")
  {
    std::vector<int> chainLengths(1000, 100);
    generator.addRandomlyFunctionalizedStrands(
      1000,
      chainLengths,
      0.2,
      3,
      2,
      1,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE);

    pe::Universe universe = generator.getUniverse();
    double nCrosslinks = static_cast<double>(universe.getAtomsOfType(2).size());
    CHECK_THAT(nCrosslinks, Catch::Matchers::WithinRel(1000 * 100 * 0.2, 0.01));
    CHECK(universe.getNrOfAtoms() == 1000 * 100);
    std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);
    CHECK(chains.size() > 5000);
  }

  SECTION("With functionalization probability > 1")
  {
    std::vector<int> chainLengths(1000, 100);
    generator.addRandomlyFunctionalizedStrands(
      1000,
      chainLengths,
      3.2,
      1,
      2,
      1,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
    CHECK_THAT(generator.getCurrentNrOfAvailableCrosslinkSites(),
               Catch::Matchers::WithinRel(1000 * 100 * 3.2, 0.01));

    pe::Universe universe = generator.getUniverse();
    double nCrosslinks = static_cast<double>(universe.getAtomsOfType(2).size());
    CHECK_THAT(nCrosslinks, Catch::Matchers::WithinRel(1000 * 100, 0.05));
    CHECK(universe.getNrOfAtoms() == 1000 * 100);
    std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);
    CHECK(chains.size() > 5000);
    chains = universe.getChainsWithCrosslinker(6);
    CHECK(chains.size() == 1000);
  }
}

TEST_CASE("MCUniverseGenerator can generate with monofunctional chains",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"MCUniverseGenerator can generate with "
               "monofunctional chains\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(457564875U);
  generator.setBeadDistance(0.75);
  generator.configNrOfMCSteps(0);

  generator.addMonofunctionalStrands(100, 100, 5);
  CHECK(generator.getCurrentNrOfAtoms() == 100 * 100);
  generator.addCrosslinkers(
    25, 4, 2, pylimer_tools::utils::PositionDistribution::BLUE_NOISE);
  CHECK(generator.getCurrentCrosslinkerConversion() == 0.);
  CHECK(generator.getCurrentNrOfAtoms() == 100 * 100 + 25);
  CHECK_NOTHROW(generator.linkStrandsToConversion(1.));
  CHECK_THROWS(generator.linkStrandsToConversion(0.));
  pe::Universe universe = generator.getUniverse();
  std::vector<pe::MoleculeType> moleculeTypes =
    pt::identifyObviouslyDanglingAtoms(universe, true);
  CHECK(std::ranges::all_of(moleculeTypes, [](pe::MoleculeType type) {
    return type == pe::MoleculeType::FREE_CHAIN;
  }));

  generator.relaxCrosslinks();

  pylimer_tools::sim::mehp::MEHPSimulator fb2 = generator.getMEHPSimulator(
    {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  fb2.run();
  CHECK(fb2.getNrOfActiveSprings() == 0);
  CHECK(fb2.getNrOfActiveStrands() == 0);

  pylimer_tools::sim::mehp::MEHPSimulator fb = generator.getMEHPSimulator(
    {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  fb.run(pylimer_tools::sim::mehp::MEHPSlipLinkSolverConfig{});
  CHECK(fb.getNrOfActiveSprings() == 0);
}

TEST_CASE("Randomly functionalized chains collapse",
          "[generator][MCUniverseGenerator][long]")
{
  std::cout << "Running test \"Randomly functionalized chains collapse\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(457564875U);
  generator.setBeadDistance(0.75);
  generator.configNrOfMCSteps(0);

  std::vector<int> chainLengths(20, 100);
  generator.addRandomlyFunctionalizedStrands(
    20,
    chainLengths,
    7.2,
    1,
    2,
    1,
    pylimer_tools::utils::PositionDistribution::WHITE_NOISE);

  CHECK_THAT(generator.getCurrentNrOfAvailableCrosslinkSites(),
             Catch::Matchers::WithinRel(20 * 100 * 7.2, 0.01));
  CHECK_THAT(generator.getCurrentCrosslinkerConversion(),
             Catch::Matchers::WithinAbs(0.0, 1e-10));

  pe::Universe universe = generator.getUniverse();
  double nCrosslinks = static_cast<double>(universe.getAtomsOfType(2).size());
  CHECK_THAT(nCrosslinks, Catch::Matchers::WithinRel(20 * 100, 0.01));
  CHECK(universe.getNrOfAtoms() == 20 * 100);

  std::vector<pe::Molecule> chains = universe.getMolecules(6);
  CHECK(chains.size() == 20);
  for (pe::Molecule& chain : chains) {
    CHECK(chain.getNrOfAtoms() == 100);
    CHECK_THAT(chain.getAtomsOfType(2).size(),
               Catch::Matchers::WithinAbs(100., 2));
  }

  // first with "incorrect" spring type
  pylimer_tools::sim::mehp::MEHPSimulator forceBalanceEasy =
    pylimer_tools::sim::mehp::MEHPSimulator(universe, {}, 6);
  // without crosslinkers, each chain remains as one free strand, as it could
  // still get entangled
  CHECK(forceBalanceEasy.getNrOfSprings() == 20);

  forceBalanceEasy.run(pylimer_tools::sim::mehp::MEHPSlipLinkSolverConfig{});

  CHECK_THAT(forceBalanceEasy.getSolubleWeightFraction(),
             Catch::Matchers::WithinAbs(1.0, 0.001));

  // then, with many short springs
  pylimer_tools::sim::mehp::MEHPSimulator forceBalance =
    pylimer_tools::sim::mehp::MEHPSimulator(
      universe,
      {},
      2,
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
      nullptr,
      false,
      true);

  pylimer_tools::sim::OutputConfiguration outputConfig;
  outputConfig.intValues = { pylimer_tools::sim::ComputedIntValues::STEP };
  outputConfig.doubleValues = {
    pylimer_tools::sim::ComputedDoubleValues::RESIDUAL,
    pylimer_tools::sim::ComputedDoubleValues::GAMMA
  };
  outputConfig.outputEvery = 100;
  std::vector<pylimer_tools::sim::OutputConfiguration> outputConfigs = {
    outputConfig
  };
  forceBalance.configStepOutput(outputConfigs);

  const bool assumeBoxLargeEnough = GENERATE(false, true);
  CAPTURE(assumeBoxLargeEnough);

  forceBalance.configAssumeBoxLargeEnough(assumeBoxLargeEnough);
  CHECK(forceBalance.getResidual() > 0.);
  pylimer_tools::sim::mehp::MEHPSlipLinkSolverConfig config;
  config.maxNrOfSteps = 50000;
  config.xtol = 1e-12;
  forceBalance.run(config);

  CHECK_THAT(forceBalance.getSolubleWeightFraction(),
             Catch::Matchers::WithinAbs(1.0, 0.001));
  CHECK(forceBalance.getNrOfNodes() <= 20 * 100);
}

TEST_CASE(
  "Single randomly functionalized chain can be prevented from building loops",
  "[generator][MCUniverseGenerator][long]")
{

  std::cout << "Running test \"Single randomly functionalized chain can be "
               "prevented from building loops\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.75);
  generator.configNrOfMCSteps(0);

  const bool noSecondaryLoops = GENERATE(false, true);
  const bool toSolubleFraction = GENERATE(false, true);
  CAPTURE(noSecondaryLoops, toSolubleFraction);

  const int nChains = noSecondaryLoops ? 2 : 1;
  const std::vector<int> chainLengths =
    noSecondaryLoops ? std::vector<int>{ 100, 100 } : std::vector<int>{ 100 };
  generator.addRandomlyFunctionalizedStrands(
    nChains,
    chainLengths,
    0.8,
    4,
    2,
    1,
    pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  double nCrosslinkSites =
    static_cast<double>(generator.getCurrentNrOfAvailableCrosslinkSites());
  CHECK_THAT(nCrosslinkSites,
             Catch::Matchers::WithinRel(100 * 0.8 * 4 * nChains, 0.05));
  CHECK_THAT(generator.getCurrentCrosslinkerConversion(),
             Catch::Matchers::WithinAbs(0.0, 1e-10));

  generator.addStrands(5, { 10, 10, 10, 10, 10 }, 1);
  generator.configPrimaryLoopProbability(0.0);
  if (noSecondaryLoops) {
    generator.configSecondaryLoopProbability(0.0);
  }
  CHECK_THAT(generator.getCurrentCrosslinkerConversion(),
             Catch::Matchers::WithinAbs(0.0, 1e-10));

  if (toSolubleFraction) {
    generator.linkStrandsToSolubleFraction(0.);
  } else {
    const double targetConversion =
      (noSecondaryLoops ? 9.1 : 9.) / nCrosslinkSites;
    generator.linkStrandsToConversion(targetConversion);
  }

  const double expectedLinked = noSecondaryLoops ? 6. : 5.;
  CHECK(generator.getCurrentNrOfAvailableCrosslinkSites() ==
        nCrosslinkSites - expectedLinked);
  CHECK_THAT(
    generator.getCurrentCrosslinkerConversion(),
    Catch::Matchers::WithinRel(expectedLinked / nCrosslinkSites, 0.05));

  std::vector<pe::Molecule> chains =
    generator.getUniverse().getChainsWithCrosslinker(6);
  if (!noSecondaryLoops) {
    CHECK(chains.size() == 11);
  }
  for (pe::Molecule& chain : chains) {
    CHECK(chain.getType() != pe::MoleculeType::PRIMARY_LOOP);
  }
}

TEST_CASE("Regularly spaced functionalized strands can be generated",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"Regularly spaced functionalized strands can be "
               "generated\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(8804);
  generator.setBeadDistance(0.964);
  generator.configNrOfMCSteps(10);

  SECTION("Valid configurations")
  {
    const std::tuple<int,
                     std::vector<int>,
                     int,
                     int,
                     int,
                     size_t,
                     int,
                     int,
                     int,
                     int>
      cfg = GENERATE(
        table<int, std::vector<int>, int, int, int, size_t, int, int, int, int>(
          { { 3, { 20, 25, 30 }, 5, 2, 4, 15, 3, 5 + 6 + 7, 75, 4 * 15 },
            { 1, { 10 }, 3, 0, 5, 4, 1, 3, 10, 5 * 4 },
            { 1, { 10 }, 20, 0, 4, 1, -1, -1, 10, -1 },
            { 1, { 10 }, 3, 15, 4, 0, -1, -1, 10, -1 } }));

    const int nrOfStrands = std::get<0>(cfg);
    const std::vector<int> strandLengths = std::get<1>(cfg);
    const int spacing = std::get<2>(cfg);
    const int offset = std::get<3>(cfg);
    const int functionality = std::get<4>(cfg);
    const size_t expectedCrosslinks = std::get<5>(cfg);
    const int expectedMols3 = std::get<6>(cfg);
    const int expectedMols2 = std::get<7>(cfg);
    const int expectedTotalAtoms = std::get<8>(cfg);
    const int expectedSites = std::get<9>(cfg);
    CAPTURE(nrOfStrands, spacing, offset, functionality);

    generator.addRegularlySpacedFunctionalizedStrands(
      nrOfStrands,
      strandLengths,
      spacing,
      offset,
      functionality,
      2,
      1,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE);

    pe::Universe universe = generator.getUniverse();
    CHECK(universe.getAtomsOfType(2).size() == expectedCrosslinks);
    CHECK(universe.getNrOfAtoms() == expectedTotalAtoms);
    if (expectedMols3 >= 0) {
      CHECK(universe.getMolecules(3).size() ==
            static_cast<size_t>(expectedMols3));
    }
    if (expectedMols2 >= 0) {
      CHECK(universe.getMolecules(2).size() ==
            static_cast<size_t>(expectedMols2));
      if (spacing == 3 && offset == 0) {
        std::vector<pe::Molecule> chains = universe.getChainsWithCrosslinker(2);
        REQUIRE(chains.size() == 3);
        CHECK(chains[0].getNrOfAtoms() == 4);
        CHECK(chains[1].getNrOfAtoms() == 4);
        CHECK(chains[2].getNrOfAtoms() == 4);
      }
    }
    if (expectedSites >= 0) {
      CHECK(generator.getCurrentNrOfAvailableCrosslinkSites() == expectedSites);
    }
  }

  SECTION("Error handling")
  {
    const std::tuple<int, std::vector<int>, int, int> badCfg = GENERATE(
      table<int, std::vector<int>, int, int>({ { 2, { 10, 10 }, -1, 0 },
                                               { 2, { 10, 10 }, 3, -1 },
                                               { 2, { 10, 10 }, 0, 0 },
                                               { 3, { 10, 10 }, 3, 0 },
                                               { 0, {}, 3, 0 } }));
    const int nrOfStrands = std::get<0>(badCfg);
    const std::vector<int> strandLengths = std::get<1>(badCfg);
    const int spacing = std::get<2>(badCfg);
    const int offset = std::get<3>(badCfg);
    CAPTURE(nrOfStrands, spacing, offset);

    CHECK_THROWS(generator.addRegularlySpacedFunctionalizedStrands(
      nrOfStrands,
      strandLengths,
      spacing,
      offset,
      4,
      2,
      1,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE));
  }
}

TEST_CASE(
  "Universe generator with randomly functionalized chains reach correct w_sol",
  "[generator][MCUniverseGenerator][long]")
{
  std::cout << "Running test \"Universe generator with randomly functionalized "
               "chains reach correct w_sol\""
            << std::endl;

  pu::MCUniverseGenerator generator =
    pu::MCUniverseGenerator(35.375493, 35.375493, 35.375493);
  generator.setSeed(8804);
  generator.setMeanSquaredBeadDistance(1.107008);
  generator.configNrOfMCSteps(0);

  std::vector<int> chainLengths(202, 210);
  generator.addRandomlyFunctionalizedStrands(
    202,
    chainLengths,
    0.023809523,
    1,
    2,
    1,
    pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  generator.addStrands(212, 107, 3);
  generator.addMonofunctionalStrands(586, 57, 4);

  generator.useZScoreMaxDistance(3.29, 1.107008);
  generator.linkStrandsToSolubleFraction(0.31);

  pe::Universe universe = generator.getUniverse();

  CHECK(generator.getCurrentNrOfAtoms() == universe.getNrOfAtoms());
  CHECK(generator.getCurrentNrOfBonds() == universe.getNrOfBonds());

  CHECK(universe.getAtomsOfType(3).size() == 107 * 212);
  CHECK(universe.getAtomsOfType(4).size() == 57 * 586);

  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer =
    pylimer_tools::sim::mehp::MEHPSimulator(
      universe,
      {},
      2,
      pylimer_tools::sim::mehp::EntanglementMode::NONE,
      nullptr,
      false, // is2D
      true,  // keep2FunctionalCrosslinkers, as the generator does
      false, // removePrimaryLoops
      true); // assumeBoxLargeEnough

  pylimer_tools::sim::mehp::MEHPSimulator relaxerFromGenerator =
    generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  relaxerFromGenerator.configAssumeBoxLargeEnough(true);

  // both omit the free strands
  CHECK(forceRelaxer.getNrOfSprings() == relaxerFromGenerator.getNrOfSprings());

  // too few steps for LD_MMA: it must not return a result off equilibrium
  pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig mmaConfig;
  mmaConfig.algorithm =
    pylimer_tools::sim::mehp::NonlinearSolverAlgorithm::LD_MMA;
  mmaConfig.maxNrOfSteps = 50;
  pylimer_tools::sim::mehp::MEHPSimulator mmaRelaxer = forceRelaxer;
  CHECK_THROWS_AS(mmaRelaxer.run(mmaConfig), std::runtime_error);
  mmaConfig.nonConvergenceBehaviour =
    pylimer_tools::sim::mehp::NonConvergenceBehaviour::RETURN;
  CHECK(mmaRelaxer.run(mmaConfig).exitReason ==
        pylimer_tools::sim::mehp::ExitReason::MAX_STEPS);

  const pylimer_tools::sim::mehp::MEHPLinearSolverConfig linCfg;
  forceRelaxer.run(linCfg);
  relaxerFromGenerator.run(linCfg);

  CHECK_THAT(
    0.31,
    Catch::Matchers::WithinRel(forceRelaxer.getSolubleWeightFraction(), 0.05));
  CHECK_THAT(0.31,
             Catch::Matchers::WithinRel(
               relaxerFromGenerator.getSolubleWeightFraction(), 0.05));

  CHECK(forceRelaxer.countActiveClusteredAtoms() ==
        Catch::Approx(relaxerFromGenerator.countActiveClusteredAtoms()));

  // then, check that soluble fraction is removed correctly
  generator.removeSolubleFraction(true);
  pe::Universe universe2 = generator.getUniverse();

  CHECK(universe2.getNrOfAtoms() < universe.getNrOfAtoms());
  CHECK(generator.getCurrentNrOfAtoms() == universe2.getNrOfAtoms());

  pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer2 =
    pylimer_tools::sim::mehp::MEHPSimulator(universe2);
  forceRelaxer2.run(linCfg);

  CHECK_THAT(
    0.,
    Catch::Matchers::WithinAbs(forceRelaxer2.getSolubleWeightFraction(), 0.05));
}

TEST_CASE("Universe generator with randomly functionalized chains use "
          "appropriate bond lengths",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"Universe generator with randomly functionalized "
               "chains use appropriate bond lengths\""
            << std::endl;

  pu::MCUniverseGenerator generator =
    pu::MCUniverseGenerator(35.375493, 35.375493, 35.375493);
  generator.setSeed(8804);
  constexpr double meanSquaredB = 1.107008;
  generator.setMeanSquaredBeadDistance(meanSquaredB);
  generator.configNrOfMCSteps(0);

  const std::vector<int> chainLengths(50, 50);

  SECTION("Randomly functionalized chains")
  {
    generator.addRandomlyFunctionalizedStrands(
      chainLengths.size(),
      chainLengths,
      0.7,
      8,
      2,
      1,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
    REQUIRE_NOTHROW(generator.validateInternalState());

    const pe::Universe universe = generator.getUniverse();
    std::vector<double> bondLengths = pc::computeBondLengths(universe);
    const double maxBondLength = *std::ranges::max_element(bondLengths);
    CHECK(maxBondLength < 5. * meanSquaredB);
  }

  SECTION("End-functionalized chains")
  {
    generator.addCrosslinkStrands(
      chainLengths.size(),
      chainLengths,
      8,
      2,
      1,
      pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
    REQUIRE_NOTHROW(generator.validateInternalState());

    const pe::Universe universe = generator.getUniverse();
    std::vector<double> bondLengths = pc::computeBondLengths(universe);
    const double maxBondLength = *std::ranges::max_element(bondLengths);
    CHECK(maxBondLength < 5. * meanSquaredB);
  }
}

TEST_CASE("Universe generator uses correct w_sol even for strange structures",
          "[generator][MCUniverseGenerator][long]")
{
  std::cout
    << "Running test \"Universe generator uses correct w_sol even for strange "
       "structures\""
    << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(
    76.21419834207877, 76.21419834207877, 76.21419834207877);
  generator.setSeed(8804);
  generator.setMeanSquaredBeadDistance(1.107008);
  generator.configNrOfMCSteps(0);

  const std::vector<int> randomFchainLengths(2020, 210);
  generator.addRandomlyFunctionalizedStrands(
    randomFchainLengths.size(),
    randomFchainLengths,
    0.024285714285714285,
    1,
    2,
    1,
    pylimer_tools::utils::PositionDistribution::WHITE_NOISE);

  const std::vector<int> chainLengths(2121, 107);
  generator.addStrands(chainLengths.size(), chainLengths, 1);

  {
    pylimer_tools::sim::mehp::MEHPSimulator fb2_initial =
      generator.getMEHPSimulator(
        {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
    fb2_initial.run();
    CHECK_THAT(fb2_initial.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(1.0, 0.05));
  }

  generator.useZScoreMaxDistance(3., 1.107008);
  generator.linkStrandsToSolubleFraction(0.31);

  const pylimer_tools::sim::mehp::MEHPNetwork net1 = generator.getMEHPNetwork(
    {},
    pylimer_tools::sim::mehp::EntanglementMode::NONE,
    false, // removeDanglingChains
    true); // includeFreeChains, to compare the counts with the universe

  const pe::Universe universe = generator.getUniverse();

  double nBondsInStrands = net1.springContourLength.sum();
  double nStrands = net1.springContourLength.size();
  CHECK(nStrands == net1.nrOfSprings);
  CHECK(nBondsInStrands - nStrands + net1.nrOfLinks == universe.getNrOfAtoms());
  CHECK(nBondsInStrands == universe.getNrOfBonds());
  CHECK(generator.getCurrentNrOfAtoms() == universe.getNrOfAtoms());
  CHECK(generator.getCurrentNrOfBonds() == universe.getNrOfBonds());

  {
    // SCOPE 1:
    INFO("Linear solver based on Universe");
    pylimer_tools::sim::mehp::MEHPSimulator forceBalance(universe);

    forceBalance.run();
    CHECK(forceBalance.getNetwork().inferNrOfAtomsFromNetwork() ==
          universe.getNrOfAtoms());

    CHECK_THAT(forceBalance.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(0.31, 0.05));
    const pylimer_tools::sim::mehp::MEHPNetwork& net2 =
      forceBalance.getNetwork();
    CHECK(net2.springContourLength.sum() - net2.nrOfSprings + net2.nrOfLinks ==
          universe.getNrOfAtoms());
    CHECK(net2.inferNrOfAtomsFromNetwork() == universe.getNrOfAtoms());
    forceBalance.configAssumeNetworkIsComplete(true);
    CHECK_THAT(forceBalance.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(0.31, 0.05));
  }

  {
    // SCOPE 2:
    INFO("Linear solver based on network from generator");

    pylimer_tools::sim::mehp::MEHPSimulator forceBalance(net1);
    forceBalance.configAssumeNetworkIsComplete(true);

    forceBalance.run();
    CHECK_THAT(forceBalance.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(0.31, 0.05));
  }

  {
    // SCOPE 3:
    INFO("Nonlinear solver based on network from generator");

    pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer =
      generator.getMEHPSimulator(
        {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
    forceRelaxer.configAssumeBoxLargeEnough(false);
    forceRelaxer.configAssumeNetworkIsComplete(true);

    pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig nlConfig;
    nlConfig.algorithm =
      pylimer_tools::sim::mehp::NonlinearSolverAlgorithm::NEWTON_CG;
    forceRelaxer.run(nlConfig);

    CHECK_THAT(forceRelaxer.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(0.31, 0.05));

    INFO("Now with assuming box large enough");
    forceRelaxer.configAssumeBoxLargeEnough(true);
    forceRelaxer.run(nlConfig);

    CHECK_THAT(forceRelaxer.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(0.31, 0.05));
  }

  {
    // SCOPE 4:
    INFO("Nonlinear solver based on Universe");

    pylimer_tools::sim::mehp::MEHPSimulator forceRelaxer(universe);
    forceRelaxer.configAssumeBoxLargeEnough(false);

    forceRelaxer.run(pylimer_tools::sim::mehp::MEHPNonlinearSolverConfig{});

    CHECK_THAT(forceRelaxer.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(0.31, 0.05));
  }
}

TEST_CASE("Universe generator handles structures without crosslinks",
          "[generator][MCUniverseGenerator]")
{
  std::cout << "Running test \"Universe generator handles structures without "
               "crosslinks\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(
    76.21419834207877, 76.21419834207877, 76.21419834207877);
  generator.setSeed(8804);
  generator.setMeanSquaredBeadDistance(1.107008);
  generator.configNrOfMCSteps(0);

  const std::vector<int> chainLengths(50, 50);
  generator.addStrands(chainLengths.size(), chainLengths, 1);

  CHECK_NOTHROW(generator.validateInternalState());
  CHECK_NOTHROW(generator.linkStrandsToSolubleFraction(1.));
  CHECK_THROWS(generator.linkStrandsToConversion(0.));
  CHECK_THROWS(generator.linkStrandsToConversion(1.));
}

TEST_CASE("Linear walk chain can be generated", "[topo][RandomWalker]")
{
  std::cout << "Running test \"Linear walk chain can be generated\""
            << std::endl;
  pe::Box box = pe::Box(10., 10., 10.);

  const bool includeEnds = GENERATE(false, true);
  CAPTURE(includeEnds);

  const Eigen::VectorXd coordinates =
    pu::doLinearWalkChainFromTo(box,
                                Eigen::Vector3d(0., 0., 0.),
                                Eigen::Vector3d(5., 5., 5.),
                                10,
                                includeEnds);
  CHECK(coordinates.size() == (includeEnds ? 12 : 10) * 3);
  if (includeEnds) {
    CHECK(coordinates.segment(0, 3) == Eigen::Vector3d(0., 0., 0.));
    CHECK(coordinates.segment(3 * (10 + 1), 3) == Eigen::Vector3d(5., 5., 5.));
  }
  const Eigen::Vector3d prevDistance =
    coordinates.segment(0, 3) - coordinates.segment(3, 3);
  for (Eigen::Index i = 3; i < coordinates.size(); i += 3) {
    const Eigen::Vector3d currentDistance =
      coordinates.segment(i, 3) - coordinates.segment(i - 3, 3);
    CHECK(currentDistance.norm() == Catch::Approx(prevDistance.norm()));
  }
}

TEST_CASE("randomWalkChain generates valid chains", "[topo][RandomWalker]")
{
  std::cout << "Running test \"randomWalkChain generates valid chains\"";

  // Create a box
  pylimer_tools::entities::Box box(10.0, 10.0, 10.0);

  // Parameters for the random walk
  int chainLen = 30;
  double beadDistance = 1.0;
  double meanSquaredBeadDistance = (3. * std::numbers::pi / 8.) * beadDistance;
  std::string seed = "test_seed";

  Eigen::VectorXd coordinates = pylimer_tools::utils::doRandomWalkChain(
    chainLen, beadDistance, meanSquaredBeadDistance, seed);

  // Check the size of the returned vector (should be 3 * chainLen)
  REQUIRE(coordinates.size() == 3 * chainLen);

  // Check that bond lengths are reasonable
  Eigen::VectorXd bondLengths =
    coordinates.tail((chainLen - 1) * 3) - coordinates.head((chainLen - 1) * 3);
  box.handlePBC(bondLengths);
  CHECK(andersonDarlingNormalDistributionTest(
    bondLengths, 0., std::numbers::pi / 8.));
}

TEST_CASE("doRandomWalkChainFromToMC generates valid chains",
          "[topo][RandomWalker][mc]")
{
  std::cout
    << "Running test \"doRandomWalkChainFromToMC generates valid chains\""
    << std::endl;
  // Create a box
  pylimer_tools::entities::Box box(10.0, 10.0, 10.0);

  // Define start and end points
  Eigen::Vector3d from(1.0, 1.0, 1.0);
  Eigen::Vector3d to(1.0, 1.0, 1.0);

  // Parameters for the random walk
  int chainLen = 30;
  double beadDistance = 1.0;
  double meanSquaredBeadDistance = (3. * std::numbers::pi / 8.) * beadDistance;
  std::string seed = "let_s_use_this_seed";
  // Parameters for MC
  int numIterations = 500;

  // Generate the chain
  Eigen::VectorXd coordinatesNoMC =
    pylimer_tools::utils::doRandomWalkChainFromTo(
      box, from, to, chainLen, beadDistance, meanSquaredBeadDistance, seed);
  Eigen::VectorXd coordinates =
    pylimer_tools::utils::doRandomWalkChainFromToMC(box,
                                                    from,
                                                    to,
                                                    chainLen,
                                                    beadDistance,
                                                    meanSquaredBeadDistance,
                                                    seed,
                                                    numIterations);

  // Check the size of the returned vector (should be 3 * chainLen)
  REQUIRE(coordinatesNoMC.size() == 3 * chainLen);
  REQUIRE(coordinates.size() == 3 * chainLen);

  // Check that bond lengths are reasonable
  Eigen::VectorXd bondLengthsNoMC = coordinatesNoMC.tail((chainLen - 1) * 3) -
                                    coordinatesNoMC.head((chainLen - 1) * 3);
  box.handlePBC(bondLengthsNoMC);
  CHECK(andersonDarlingNormalDistributionTest(
    bondLengthsNoMC, 0., std::numbers::pi / 8.));
  Eigen::VectorXd bondLengths =
    coordinates.tail((chainLen - 1) * 3) - coordinates.head((chainLen - 1) * 3);
  box.handlePBC(bondLengths);
  CHECK(andersonDarlingNormalDistributionTest(
    bondLengths, 0., std::numbers::pi / 8.));
}

TEST_CASE("doRandomWalkChain generates very long chains",
          "[topo][RandomWalker][mc]")
{
  // Create a box
  pylimer_tools::entities::Box box(100.0, 100.0, 100.0);

  // Define start and end points
  Eigen::Vector3d from(1.0, 1.0, 1.0);

  // Parameters for the random walk
  constexpr int chainLen = 32;
  constexpr double beadDistance = 1.0;
  constexpr double meanSquaredBeadDistance =
    (3. * std::numbers::pi / 8.) * beadDistance;
  const std::string seed = "some_other_seed";

  // Generate the chain
  Eigen::VectorXd coordinates = pylimer_tools::utils::doRandomWalkChain(
    chainLen, beadDistance, meanSquaredBeadDistance, seed);

  // Check the size of the returned vector (should be 3 * chainLen)
  REQUIRE(coordinates.size() == 3 * chainLen);

  // Check that bond lengths are reasonable
  const Eigen::VectorXd bondLengths =
    coordinates.tail((chainLen - 1) * 3) - coordinates.head((chainLen - 1) * 3);
  CHECK(andersonDarlingNormalDistributionTest(
    bondLengths, 0., std::numbers::pi / 8.));
}

/**
 * Tests for new tetra-PEG network generation methods
 */

TEST_CASE("addStarCrosslinkers generates star-like crosslinkers with "
          "pre-connected strands",
          "[generator][MCUniverseGenerator][tetra-peg]")
{
  std::cout << "Running test \"addStarCrosslinkers generates star-like "
               "crosslinkers with pre-connected strands\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(10.0, 10.0, 10.0);
  generator.setSeed(12345);
  generator.setBeadDistance(0.964);
  generator.configNrOfMCSteps(0);

  SECTION("Valid star crosslinker generation")
  {
    const std::tuple<int, int, int, int, int> cfg =
      GENERATE(table<int, int, int, int, int>(
        { { 50, 6, 10, 2, 1 }, { 25, 8, 15, 3, 2 } }));
    const int nrOfStars = std::get<0>(cfg);
    const int functionality = std::get<1>(cfg);
    const int strandLength = std::get<2>(cfg);
    const int crosslinkerType = std::get<3>(cfg);
    const int strandType = std::get<4>(cfg);
    CAPTURE(
      nrOfStars, functionality, strandLength, crosslinkerType, strandType);

    generator.addStarCrosslinkers(
      nrOfStars, functionality, strandLength, crosslinkerType, strandType);

    pe::Universe universe = generator.getUniverse();

    CHECK(universe.getNrOfAtoms() ==
          nrOfStars + nrOfStars * functionality * strandLength);
    CHECK(universe.getAtomsOfType(crosslinkerType).size() ==
          static_cast<size_t>(nrOfStars));
    CHECK(universe.getAtomsOfType(strandType).size() ==
          static_cast<size_t>(nrOfStars * functionality * strandLength));
    CHECK(universe.getNrOfBonds() == nrOfStars * functionality * strandLength);

    const std::vector<pe::Molecule>& molecules =
      universe.getMolecules(crosslinkerType);
    CHECK(molecules.size() == static_cast<size_t>(nrOfStars * functionality));
    for (const pe::Molecule& molecule : molecules) {
      CHECK(molecule.getNrOfAtoms() == strandLength);
    }

    const std::vector<pe::Molecule>& chains =
      universe.getChainsWithCrosslinker(crosslinkerType);
    CHECK(chains.size() == static_cast<size_t>(nrOfStars * functionality));
    for (const pe::Molecule& chain : chains) {
      CHECK(chain.getNrOfAtoms() == strandLength + 1);
    }
  }

  SECTION("Error handling for invalid parameters")
  {
    const std::tuple<int, int, int> badCfg = GENERATE(
      table<int, int, int>({ { -1, 4, 10 }, { 10, 1, 10 }, { 10, 4, 0 } }));
    const int nrOfStars = std::get<0>(badCfg);
    const int functionality = std::get<1>(badCfg);
    const int strandLength = std::get<2>(badCfg);
    CAPTURE(nrOfStars, functionality, strandLength);

    CHECK_THROWS(generator.addStarCrosslinkers(
      nrOfStars, functionality, strandLength, 2, 1));
  }
}

TEST_CASE(
  "linkStrandToStrand connects strand ends based on distance probability",
  "[generator][MCUniverseGenerator][tetra-peg]")
{
  std::cout << "Running test \"linkStrandToStrand connects strand ends based "
               "on distance probability\""
            << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(15.0, 15.0, 15.0);
  generator.setSeed(54321);
  generator.setBeadDistance(0.964);
  generator.configNrOfMCSteps(0);

  SECTION("Basic strand end linking")
  {
    // First add 20 star crosslinkers to have free strand ends
    generator.addStarCrosslinkers(20, 4, 8, 2, 1);

    pe::Universe universeBefore = generator.getUniverse();
    size_t bondsBefore = universeBefore.getNrOfBonds();

    // Link strand ends - should create some new bonds
    generator.linkStrandToStrand();

    pe::Universe universeAfter = generator.getUniverse();
    size_t bondsAfter = universeAfter.getNrOfBonds();

    // Check that a link was potentially made
    CHECK(bondsAfter == bondsBefore + 1);
    CHECK(universeAfter.getNrOfAtoms() ==
          universeBefore.getNrOfAtoms()); // no new atoms created
  }

  SECTION("Linking with custom cInfinity parameter")
  {
    // Add strands with free ends
    generator.addStarCrosslinkers(15, 6, 12, 2, 1);

    size_t bondsBefore = generator.getUniverse().getNrOfBonds();
    generator.linkStrandToStrand(2.0); // custom cInfinity parameter
    size_t bondsAfter = generator.getUniverse().getNrOfBonds();

    CHECK(bondsAfter == bondsBefore + 1);
  }

  SECTION("No linking when no free strand ends exist")
  {
    // Add regular crosslinkers without free strand ends
    generator.addCrosslinkers(10, 4, 2);

    size_t bondsBefore = generator.getUniverse().getNrOfBonds();
    bool linkMade = generator.linkStrandToStrand();
    size_t bondsAfter = generator.getUniverse().getNrOfBonds();

    // Should not create any new bonds since there are no free strand ends
    CHECK_FALSE(linkMade);
    CHECK(bondsAfter == bondsBefore);
  }
}

TEST_CASE("linkStrandsToStrandsToConversion achieves target conversion through "
          "iterative linking",
          "[generator][MCUniverseGenerator][tetra-peg]")
{
  std::cout
    << "Running test \"linkStrandsToStrandsToConversion achieves target "
       "conversion through iterative linking\""
    << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(98765);
  generator.setBeadDistance(0.964);
  generator.configNrOfMCSteps(0);

  SECTION("Achieving target conversion")
  {
    // Add 30 star crosslinkers to create many free strand ends
    generator.addStarCrosslinkers(30, 6, 10, 2, 1);

    pe::Universe universeBefore = generator.getUniverse();
    size_t bondsBefore = universeBefore.getNrOfBonds();
    CHECK(bondsBefore == 30 * (6 * 10));

    // Check that the current conversion rate is accurate
    CHECK_THAT(generator.getCurrentStrandsConversion(),
               Catch::Matchers::WithinRel(0.5, 1e-4));
    // since this is the current conversion, no extra linking should occur
    generator.linkStrandsToStrandsToConversion(0.5);
    CHECK(generator.getUniverse().getNrOfBonds() == bondsBefore);

    // Target 50% conversion of free strand ends,
    // while 50% is already converted by being connected to the crosslinkers
    double targetConversion = 0.5 + 0.25;
    generator.linkStrandsToStrandsToConversion(targetConversion);

    pe::Universe universeAfter = generator.getUniverse();
    size_t bondsAfter = universeAfter.getNrOfBonds();

    double nStrands = 30 * 6;
    CHECK(universeBefore.getMolecules(2).size() == nStrands);

    // With 30 stars * 6 strands = 180 strands, total 360 strand ends
    // Starting conversion: 0.5 (180 ends connected to crosslinkers, 180 free)
    // Target conversion: 0.75 (270 ends connected, 90 free)
    // Need to connect 90 more ends, which means 45 strand-to-strand bonds
    CHECK(bondsAfter == bondsBefore + 45);
    CHECK(universeAfter.getMolecules(2).size() == nStrands * targetConversion);
    CHECK(generator.findFreeStrandEnds().size() ==
          (1. - targetConversion) * 30 * 6 * 2);
  }

  SECTION("High conversion rate")
  {
    // Test with higher conversion rate
    generator.addStarCrosslinkers(20, 4, 8, 2, 1);

    size_t bondsBefore = generator.getUniverse().getNrOfBonds();
    CHECK(bondsBefore == 20 * (4 * 8));

    // Target 80% conversion.
    // Again, 50% is already converted by being connected to the crosslinkers
    double targetConversion = 0.8 * 0.5 + 0.5;
    generator.linkStrandsToStrandsToConversion(targetConversion);

    size_t bondsAfter = generator.getUniverse().getNrOfBonds();

    CHECK_THAT(bondsAfter - bondsBefore,
               Catch::Matchers::WithinRel(20 * 4 * 0.8 / 2., 1e-4));
    CHECK_THAT(
      generator.findFreeStrandEnds().size(),
      Catch::Matchers::WithinRel((1. - targetConversion) * 20 * 4 * 2, 1e-4));
  }

  SECTION("Custom cInfinity parameter")
  {
    generator.addStarCrosslinkers(25, 4, 6, 2, 1);

    size_t bondsBefore = generator.getUniverse().getNrOfBonds();
    generator.linkStrandsToStrandsToConversion(0.6, 2.0); // custom cInfinity
    size_t bondsAfter = generator.getUniverse().getNrOfBonds();

    CHECK(bondsAfter >= bondsBefore);
  }

  SECTION("Error handling")
  {
    generator.addStarCrosslinkers(10, 4, 5, 2, 1);

    // Test invalid conversion values
    CHECK_THROWS(
      generator.linkStrandsToStrandsToConversion(-0.1)); // negative conversion
    CHECK_THROWS(
      generator.linkStrandsToStrandsToConversion(1.1)); // conversion > 1
  }
}

TEST_CASE("linkStrandsToStrandsToConversion also works with free strands",
          "[generator][MCUniverseGenerator][tetra-peg]")
{
  std::cout << "Running test \"linkStrandsToStrandsToConversion also works "
               "with free strands\""
            << std::endl;

  const bool starCrosslinkersFirst = GENERATE(false, true);
  CAPTURE(starCrosslinkersFirst);

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(80.0, 80.0, 80.0);
  generator.setSeed(12345);
  generator.setBeadDistance(1.0);
  generator.configNrOfMCSteps(0);
  if (starCrosslinkersFirst) {
    generator.addStarCrosslinkers(150, 4, 20, 2, 1);
    generator.addStrands(50, 15, 1);
  } else {
    generator.addStrands(50, 15, 1);
    generator.addStarCrosslinkers(150, 4, 20, 2, 1);
  }

  CHECK_NOTHROW(generator.linkStrandsToStrandsToConversion(0.9));
  CHECK_NOTHROW(generator.validateInternalState());
  CHECK(generator.getCurrentNrOfAvailableCrosslinkSites() == 0);
}

TEST_CASE(
  "MCUniverseGenerator on-demand entanglements bypass Universe to "
  "MEHPSimulator",
  "[generator][MCUniverseGenerator][EntanglementDetector][MEHPSimulator]")
{
  pu::MCUniverseGenerator generator(25.0, 25.0, 25.0);
  generator.setSeed(424242);
  generator.setMeanSquaredBeadDistance(1.0);
  generator.configNrOfMCSteps(0);

  generator.addCrosslinkers(
    80, 4, 2, pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  generator.addStrands(150, std::vector<int>(150, 30), 1);
  generator.addMonofunctionalStrands(15, std::vector<int>(15, 20), 4);
  generator.addStrands(10, std::vector<int>(10, 25), 3); // stays partially free
  generator.linkStrandsToConversion(0.88);

  const size_t expectedAtoms = generator.getCurrentNrOfAtoms();

  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    entanglements = generator.sampleEntanglements(
      60, 2.5, 0.2, 20, 3.0, "ent_seed_123", true);
  REQUIRE(entanglements.size() >= 20);
  CHECK(entanglements.size() <= 60);

  SECTION(
    "MEHPSimulator slip-link solver direct from generator with entanglements")
  {
    pylimer_tools::sim::mehp::MEHPSimulator fb = generator.getMEHPSimulator(
      entanglements, pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS);
    CHECK_NOTHROW(fb.validateNetwork());
    CHECK(fb.getNrOfStrands() == 150 + 15 + 10);
    CHECK(fb.getNrOfSprings() ==
          fb.getNrOfStrands() + 2 * entanglements.size());

    pylimer_tools::sim::mehp::MEHPSlipLinkSolverConfig slConfig;
    slConfig.maxNrOfSteps = 100000;
    slConfig.xtol = 1e-9;
    fb.run(slConfig);
    CHECK_NOTHROW(fb.validateNetwork());
    CHECK(fb.getGammaFactor(1.0) > 0.0);
    CHECK(fb.getActiveWeightFraction() > 0.0);
    CHECK(fb.getSolubleWeightFraction() > 0.0);
  }

  SECTION("MEHPSimulator::randomlyAddSlipLinks without Universe")
  {
    pylimer_tools::sim::mehp::MEHPSimulator fb = generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
    const size_t added = fb.randomlyAddSlipLinks(30, 2.5, 10, 3.0, "42");
    CHECK(added >= 10);
    CHECK_NOTHROW(fb.validateNetwork());
  }

  SECTION("MEHPSimulator with entanglements as merged links (no Universe)")
  {
    pylimer_tools::sim::mehp::MEHPSimulator fb2 = generator.getMEHPSimulator(
      entanglements, pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS);
    CHECK_NOTHROW(fb2.validateNetwork());
    CHECK(fb2.getNetwork().inferNrOfAtomsFromNetwork() == expectedAtoms);
    CHECK(fb2.getNumExtraAtoms() == entanglements.size());
    CHECK(fb2.getNumExtraBonds() == 0);

    // Compare weight fractions and gamma with Universe-constructed
    // MEHPSimulator
    const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
      atomPairs = entanglements.toAtomPairEntanglements(
        generator.getCrosslinkerUniverse());
    pe::Universe universe = generator.getUniverse();
    CHECK(universe.getNrOfAtoms() == expectedAtoms);

    pylimer_tools::sim::mehp::MEHPSimulator fb2Univ(
      universe,
      atomPairs,
      2,
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS);
    CHECK_NOTHROW(fb2Univ.validateNetwork());

    // Run both with INACTIVE_THEN_X2F simplification
    pylimer_tools::sim::mehp::MEHPLinearSolverConfig linearConfig;
    linearConfig.simplificationMode =
      pylimer_tools::sim::mehp::StructureSimplificationMode::INACTIVE_THEN_X2F;
    linearConfig.inactiveRemovalCutoff = 1e-7;
    linearConfig.residualReduction = 1e-12;
    fb2.run(linearConfig);
    fb2Univ.run(linearConfig);

    CHECK_NOTHROW(fb2.validateNetwork());
    CHECK_THAT(
      fb2.getSolubleWeightFraction(),
      Catch::Matchers::WithinAbs(fb2Univ.getSolubleWeightFraction(), 1e-6));
    CHECK_THAT(
      fb2.getActiveWeightFraction(),
      Catch::Matchers::WithinAbs(fb2Univ.getActiveWeightFraction(), 1e-6));
    CHECK_THAT(
      fb2.getDanglingWeightFraction(),
      Catch::Matchers::WithinAbs(fb2Univ.getDanglingWeightFraction(), 1e-6));
    CHECK_THAT(
      fb2.getGammaFactors(1.0).sum(),
      Catch::Matchers::WithinRel(fb2Univ.getGammaFactors(1.0).sum(), 1e-4));
  }

  SECTION("MEHPSimulator with entanglements as springs (no Universe)")
  {
    pylimer_tools::sim::mehp::MEHPSimulator fb2Springs =
      generator.getMEHPSimulator(
        entanglements, pylimer_tools::sim::mehp::EntanglementMode::SPRING);
    CHECK_NOTHROW(fb2Springs.validateNetwork());
    CHECK(fb2Springs.getNetwork().inferNrOfAtomsFromNetwork() == expectedAtoms);
    CHECK(fb2Springs.getNumExtraAtoms() == 2 * entanglements.size());
    CHECK(fb2Springs.getNumExtraBonds() == entanglements.size());

    const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
      atomPairs = entanglements.toAtomPairEntanglements(
        generator.getCrosslinkerUniverse());
    pe::Universe universe = generator.getUniverse();
    pylimer_tools::sim::mehp::MEHPSimulator fb2UnivSprings(
      universe,
      atomPairs,
      2,
      pylimer_tools::sim::mehp::EntanglementMode::SPRING);

    pylimer_tools::sim::mehp::MEHPLinearSolverConfig linearConfig;
    linearConfig.simplificationMode =
      pylimer_tools::sim::mehp::StructureSimplificationMode::INACTIVE_THEN_X2F;
    linearConfig.inactiveRemovalCutoff = 1e-7;
    linearConfig.residualReduction = 1e-12;
    fb2Springs.run(linearConfig);
    fb2UnivSprings.run(linearConfig);

    CHECK_NOTHROW(fb2Springs.validateNetwork());
    CHECK_THAT(fb2Springs.getSolubleWeightFraction(),
               Catch::Matchers::WithinAbs(
                 fb2UnivSprings.getSolubleWeightFraction(), 1e-6));
    CHECK_THAT(fb2Springs.getActiveWeightFraction(),
               Catch::Matchers::WithinAbs(
                 fb2UnivSprings.getActiveWeightFraction(), 1e-6));
    CHECK_THAT(fb2Springs.getDanglingWeightFraction(),
               Catch::Matchers::WithinAbs(
                 fb2UnivSprings.getDanglingWeightFraction(), 1e-6));
  }
}

TEST_CASE(
  "MCUniverseGenerator on-demand entanglement sampling with bounding boxes",
  "[generator][MCUniverseGenerator][EntanglementDetector][on_demand]")
{
  pu::MCUniverseGenerator generator(25.0, 25.0, 25.0);
  generator.setSeed(424242);
  generator.setMeanSquaredBeadDistance(1.0);
  generator.configNrOfMCSteps(0);

  generator.addCrosslinkers(
    80, 4, 2, pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  generator.addStrands(150, std::vector<int>(150, 30), 1);
  generator.addMonofunctionalStrands(15, std::vector<int>(15, 20), 4);
  generator.addStrands(10, std::vector<int>(10, 25), 3); // stays partially free
  generator.linkStrandsToConversion(0.88);

  const size_t expectedAtoms = generator.getCurrentNrOfAtoms();

  // Test on-demand sampling directly
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    entanglements =
      generator.sampleEntanglements(60, 2.5, 0.2, 20, 3.0, "od_seed_123", true);
  REQUIRE(entanglements.size() >= 20);
  CHECK(entanglements.size() <= 60);

  // Check distances of sampled entanglements under PBC
  const pylimer_tools::entities::Box box = generator.getBox();
  for (size_t i = 0; i < entanglements.size(); ++i) {
    const auto idx = static_cast<Eigen::Index>(i);
    Eigen::Vector3d p1 = entanglements.position1.segment<3>(3 * idx);
    Eigen::Vector3d p2 = entanglements.position2.segment<3>(3 * idx);
    Eigen::Vector3d diff = p2 - p1;
    box.handlePBC(diff);
    double dist = diff.norm();
    CHECK(dist <= 2.5 + 1e-6);
    CHECK(dist >= 0.2 - 1e-6);
    CHECK(entanglements.alpha1[i] > 0.0);
    CHECK(entanglements.alpha1[i] < 1.0);
    CHECK(entanglements.alpha2[i] > 0.0);
    CHECK(entanglements.alpha2[i] < 1.0);
  }

  SECTION("sampleEntanglements with EntanglementFilteringMode")
  {
    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
      entMode =
        generator.sampleEntanglements(40,
                                      2.5,
                                      0.0,
                                      10,
                                      3.0,
                                      "test_seed",
                                      EntanglementFilteringMode::OMIT_INACTIVE);
    CHECK(entMode.size() >= 10);

    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
      entBool =
        generator.sampleEntanglements(40, 2.5, 0.0, 10, 3.0, "test_seed", true);
    CHECK(entBool.size() == entMode.size());
  }

  SECTION("MEHPSimulator with on-demand entanglements")
  {
    pylimer_tools::sim::mehp::MEHPSimulator fb2 = generator.getMEHPSimulator(
      60,
      2.5,
      0.2,
      20,
      3.0,
      "od_seed_123",
      EntanglementFilteringMode::OMIT_INACTIVE,
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
      nullptr,
      false,
      2);
    CHECK_NOTHROW(fb2.validateNetwork());
    CHECK(fb2.getNetwork().inferNrOfAtomsFromNetwork() == expectedAtoms);
    CHECK(fb2.getNumExtraAtoms() >= 20);

    pylimer_tools::sim::mehp::MEHPLinearSolverConfig linearConfig;
    linearConfig.simplificationMode =
      pylimer_tools::sim::mehp::StructureSimplificationMode::INACTIVE_THEN_X2F;
    linearConfig.inactiveRemovalCutoff = 1e-7;
    linearConfig.residualReduction = 1e-12;
    fb2.run(linearConfig);
    CHECK_NOTHROW(fb2.validateNetwork());
    CHECK(fb2.getGammaFactor(1.0) > 0.0);
    CHECK(fb2.getActiveWeightFraction() > 0.0);
    CHECK(fb2.getSolubleWeightFraction() > 0.0);
  }

  SECTION("Consistency with toAtomPairEntanglements")
  {
    const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
      atomPairs = entanglements.toAtomPairEntanglements(
        generator.getCrosslinkerUniverse());
    CHECK(atomPairs.pairsOfAtoms.size() == entanglements.size());
    for (const std::pair<size_t, size_t>& pair : atomPairs.pairsOfAtoms) {
      CHECK(pair.first >= 1);
      CHECK(pair.second >= 1);
      CHECK(pair.first <= expectedAtoms);
      CHECK(pair.second <= expectedAtoms);
      CHECK(pair.first != pair.second);
    }
  }
}

#ifdef CEREALIZABLE
TEST_CASE(
  "MaxDistanceProvider implementations can be serialized and deserialized",
  "[generator][MaxDistanceProvider][serialization]")
{
  std::cout << "Running test \"MaxDistanceProvider implementations can be "
               "serialized and deserialized\""
            << std::endl;

  SECTION("LinearMaxDistanceProvider")
  {
    const double factor = GENERATE(take(3, random(0.5, 5.0)));
    CAPTURE(factor);

    pu::LinearMaxDistanceProvider original =
      pu::LinearMaxDistanceProvider(factor);
    CHECK(original.getMaxDistance(10.0) == Catch::Approx(10.0 * factor));

    std::string serialized = pu::serializeToString(original);
    pu::LinearMaxDistanceProvider deserialized;
    pu::deserializeFromString(deserialized, serialized);

    CHECK(deserialized.getMaxDistance(10.0) == Catch::Approx(10.0 * factor));
  }

  SECTION("ZScoreMaxDistanceProvider")
  {
    const double stdMult = GENERATE(take(3, random(0.5, 5.0)));
    const double innerMult = GENERATE(take(3, random(0.5, 5.0)));
    CAPTURE(stdMult, innerMult);

    pu::ZScoreMaxDistanceProvider original =
      pu::ZScoreMaxDistanceProvider(stdMult, innerMult);
    CHECK(original.getStdMultiplier() == Catch::Approx(stdMult));
    CHECK(original.getInnerMultiplier() == Catch::Approx(innerMult));
    CHECK(original.getMaxDistance(16.0) ==
          Catch::Approx(stdMult * std::sqrt(16.0 * innerMult)));

    std::string serialized = pu::serializeToString(original);
    pu::ZScoreMaxDistanceProvider deserialized;
    pu::deserializeFromString(deserialized, serialized);

    CHECK(deserialized.getMaxDistance(16.0) ==
          Catch::Approx(stdMult * std::sqrt(16.0 * innerMult)));
  }

  SECTION("NoMaxDistanceProvider")
  {
    pu::NoMaxDistanceProvider original = pu::NoMaxDistanceProvider();
    CHECK(original.getMaxDistance(10.0) == Catch::Approx(-1.0));

    std::string serialized = pu::serializeToString(original);
    pu::NoMaxDistanceProvider deserialized;
    pu::deserializeFromString(deserialized, serialized);

    CHECK(deserialized.getMaxDistance(10.0) == Catch::Approx(-1.0));
  }

  // SECTION("Polymorphic serialization")
  // {
  //   pu::ZScoreMaxDistanceProvider original =
  //   pu::ZScoreMaxDistanceProvider(2.0, 0.8);
  //   CHECK(original.getMaxDistance(25.0) == Catch::Approx(2.0 * std::sqrt(25.0
  //   * 0.8)));
  //
  //   std::string serialized = pu::serializeToString(original);
  //   std::unique_ptr<pu::MaxDistanceProvider> deserialized;
  //   pu::deserializeFromString(deserialized, serialized);
  //
  //   CHECK(deserialized->getMaxDistance(25.0) == Catch::Approx(2.0 *
  //   std::sqrt(25.0 * 0.8)));
  // }
}
#endif

TEST_CASE("MCUniverseGenerator streaming stats match Universe and "
          "sampleEntanglementsOnDemand",
          "[generator][MCUniverseGenerator][CrosslinkerUniverseStats]")
{
  pu::MCUniverseGenerator gen(20.0, 20.0, 20.0);
  gen.setSeed(12345);
  gen.configNrOfMCSteps(5);
  gen.configPrimaryLoopProbability(0.0);
  gen.configSecondaryLoopProbability(1.0);

  gen.addCrosslinkers(25, 4, 2);
  gen.addStrands(50, std::vector<int>(50, 8), 1);
  gen.linkStrandsToConversion(0.9);
  gen.addSolventChains(5, 6, 1);
  gen.addSolventChains(2, 1, 1);

  const pe::Universe u = gen.getUniverse();
  // Calling getUniverse() a second time should produce the exact same atoms
  const pe::Universe u2 = gen.getUniverse();
  REQUIRE(u.getNrOfAtoms() == u2.getNrOfAtoms());

  // 1. Bond length stats
  const pu::BondLengthStats bondStats = gen.computeBondLengthStats();
  const pu::BondLengthStats uBondStats = pc::computeBondLengthStats(u);
  CHECK(bondStats.nrOfBonds == uBondStats.nrOfBonds);
  CHECK_THAT(bondStats.meanBondLength,
             Catch::Matchers::WithinRel(uBondStats.meanBondLength, 1e-12));
  CHECK_THAT(
    bondStats.meanSquaredBondLength,
    Catch::Matchers::WithinRel(uBondStats.meanSquaredBondLength, 1e-12));
  CHECK_THAT(bondStats.minBondLength,
             Catch::Matchers::WithinRel(uBondStats.minBondLength, 1e-12));
  CHECK_THAT(bondStats.maxBondLength,
             Catch::Matchers::WithinRel(uBondStats.maxBondLength, 1e-12));
  const std::vector<double> uBondLens = pc::computeBondLengths(u);
  REQUIRE(bondStats.nrOfBonds == uBondLens.size());
  double uSumB = 0.0;
  double uSumB2 = 0.0;
  for (const double b : uBondLens) {
    uSumB += b;
    uSumB2 += b * b;
  }
  CHECK_THAT(bondStats.meanBondLength,
             Catch::Matchers::WithinRel(
               uSumB / static_cast<double>(uBondLens.size()), 1e-12));
  CHECK_THAT(bondStats.meanSquaredBondLength,
             Catch::Matchers::WithinRel(
               uSumB2 / static_cast<double>(uBondLens.size()), 1e-12));

  // 2. Atom type counts, degree counts, effective functionality
  CHECK(gen.countAtomTypes() == pc::countAtomTypes(u));

  const std::map<int, size_t> degCounts = gen.countAtomsByDegree();
  for (const auto& [deg, count] : degCounts) {
    CHECK(u.getAtomsOfDegree(deg).size() == count);
  }

  const std::map<int, double> effFunc =
    gen.determineEffectiveFunctionalityPerType();
  const std::map<int, double> uEffFunc =
    pc::determineEffectiveFunctionalityPerType(u);
  REQUIRE(effFunc.size() == uEffFunc.size());
  for (const auto& [type, val] : uEffFunc) {
    CHECK_THAT(effFunc.at(type), Catch::Matchers::WithinRel(val, 1e-12));
  }

  // 3. End-to-end stats across all strand categories match Universe
  for (const pu::StrandCategory cat :
       { pu::StrandCategory::ALL,
         pu::StrandCategory::NETWORK_STRAND,
         pu::StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS,
         pu::StrandCategory::DANGLING_CHAIN,
         pu::StrandCategory::FREE_CHAIN,
         pu::StrandCategory::PRIMARY_LOOP }) {
    const pu::EndToEndStats genCatStats = gen.computeEndToEndStats(cat);
    const pu::EndToEndStats uCatStats = pc::computeEndToEndStats(u, 2, cat);
    CHECK(genCatStats.nrOfStrands == uCatStats.nrOfStrands);
    CHECK(genCatStats.nrOfZeroLength == uCatStats.nrOfZeroLength);
    if (genCatStats.nrOfStrands > 0) {
      CHECK_THAT(
        genCatStats.meanEndToEndDistance,
        Catch::Matchers::WithinRel(uCatStats.meanEndToEndDistance, 1e-12));
      CHECK_THAT(genCatStats.meanSquaredEndToEndDistance,
                 Catch::Matchers::WithinRel(
                   uCatStats.meanSquaredEndToEndDistance, 1e-12));
    } else {
      CHECK(uCatStats.meanEndToEndDistance == 0.0);
      CHECK(uCatStats.meanSquaredEndToEndDistance == 0.0);
    }
  }

  const pu::EndToEndStats netStats =
    gen.computeEndToEndStats(pu::StrandCategory::NETWORK_STRAND);
  const double uR2TwoXlinks =
    pc::computeMeanSquareEndToEndDistance(u, 2, true, true);
  CHECK_THAT(netStats.meanSquaredEndToEndDistance,
             Catch::Matchers::WithinRel(uR2TwoXlinks, 1e-12));

  const pu::EndToEndStats twoXlinkStats = gen.computeEndToEndStats(
    pu::StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS);
  CHECK_THAT(twoXlinkStats.meanSquaredEndToEndDistance,
             Catch::Matchers::WithinRel(uR2TwoXlinks, 1e-12));

  const pu::EndToEndStats allStats =
    gen.computeEndToEndStats(pu::StrandCategory::ALL);
  const double uR2All =
    pc::computeMeanSquareEndToEndDistance(u, 2, false, true);
  CHECK_THAT(allStats.meanSquaredEndToEndDistance,
             Catch::Matchers::WithinRel(uR2All, 1e-12));

  // 4. Strand bond counts match Molecule::getNrOfBonds()
  const std::vector<int> allBondCounts =
    gen.computeStrandBondCounts(pu::StrandCategory::ALL);
  const std::vector<pe::Molecule> uChains = u.getChainsWithCrosslinker(2);
  CHECK(allBondCounts.size() == uChains.size());
  long long sumGenBonds = 0;
  for (const int c : allBondCounts) {
    sumGenBonds += c;
  }
  long long sumUBonds = 0;
  for (const pe::Molecule& mol : uChains) {
    sumUBonds += mol.getNrOfBonds();
  }
  CHECK(sumGenBonds == sumUBonds);
  CHECK(sumGenBonds == static_cast<long long>(uBondLens.size()));

  // 5. sampleEntanglements sees the exact same bead coordinates as
  // getUniverse()
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    ents = gen.sampleEntanglements(10, 3.0, 0.0, 0, 3.0, "", false);
  const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
    gen.getCrosslinkerUniverse();
  const size_t nXlinks = cu.xlinkTypes.size();
  std::vector<size_t> strandStartAtomIdx(cu.strandFrom.size(), 0);
  size_t runningAtomIdx = nXlinks;
  for (size_t s = 0; s < cu.strandFrom.size(); ++s) {
    strandStartAtomIdx[s] = runningAtomIdx;
    runningAtomIdx += static_cast<size_t>(std::max(0, cu.beadsInStrand[s]));
  }
  for (size_t e = 0; e < ents.strandIdx1.size(); ++e) {
    const long int atomId1 = static_cast<long int>(
      strandStartAtomIdx[ents.strandIdx1[e]] + ents.beadIdx1[e] + 1);
    const pe::Atom a1 = u.getAtom(atomId1);
    Eigen::Vector3d diff1 =
      Eigen::Vector3d(a1.getX(), a1.getY(), a1.getZ()) -
      ents.position1.segment<3>(static_cast<Eigen::Index>(3 * e));
    u.getBox().handlePBC(diff1);
    CHECK(diff1.norm() < 1e-12);
  }

  // 6. After removeSolubleFraction(), streaming stats still match Universe
  gen.removeSolubleFraction(true);
  const pe::Universe uActive = gen.getUniverse();
  const pu::BondLengthStats activeBondStats = gen.computeBondLengthStats();
  const std::vector<double> uActiveBonds = pc::computeBondLengths(uActive);
  CHECK(activeBondStats.nrOfBonds == uActiveBonds.size());
  CHECK_THAT(
    gen.computeEndToEndStats(pu::StrandCategory::NETWORK_STRAND)
      .meanSquaredEndToEndDistance,
    Catch::Matchers::WithinRel(
      pc::computeMeanSquareEndToEndDistance(uActive, 2, true, true), 1e-12));

  // 7. CrosslinkerUniverse-based MEHP constructors match generator builders
  const pylimer_tools::sim::mehp::CrosslinkerUniverse uCu =
    pt::toCrosslinkerUniverse(u, 2);
  CHECK(uCu.strandFrom.size() == cu.strandFrom.size());
  const pylimer_tools::sim::mehp::CrosslinkerUniverse cuActive =
    gen.getCrosslinkerUniverse();
  pylimer_tools::sim::mehp::MEHPSimulator simFromCu(uActive.getBox(), cuActive);
  pylimer_tools::sim::mehp::MEHPSimulator simFromGen =
    gen.getMEHPSimulator({}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  CHECK(simFromCu.getNrOfSprings() == simFromGen.getNrOfSprings());
  CHECK(simFromCu.getNrOfLinks() == simFromGen.getNrOfLinks());
  CHECK(simFromCu.getNrOfNodes() == simFromGen.getNrOfNodes());
}

TEST_CASE("On-demand entanglement sampling is spatially uniform across cells",
          "[generator][MCUniverseGenerator][EntanglementDetector][on_demand]")
{
  const double L = 28.31;
  const size_t nStrands = 1000;
  const int strandLen = 50;
  const size_t nEnt = 1379;
  const double cutoff = 2.59;
  const double b = 0.969;

  pu::MCUniverseGenerator gen(L, L, L);
  gen.configNrOfMCSteps(0);
  gen.setSeed(777);
  gen.setBeadDistance(b);
  gen.setMeanSquaredBeadDistance(b * b);
  gen.addStrands(nStrands, std::vector<int>(nStrands, strandLen));
  gen.addCrosslinkers(nStrands / 2, 4);
  gen.linkStrandsToConversion(1.0);

  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    ents = gen.sampleEntanglements(nEnt,
                                   cutoff,
                                   0.0,
                                   0,
                                   3.0,
                                   "uniform_test_seed",
                                   pylimer_tools::topo::entanglement_detection::
                                     EntanglementFilteringMode::OMIT_INACTIVE);
  REQUIRE(ents.size() == nEnt);

  // Verify strands are sampled across the network rather than clustered in
  // 1-2 spatial cells (Poisson expectation ~ 1 - exp(-2*1379/1000) ~ 93.7%).
  std::vector<bool> strandInvolved(nStrands, false);
  std::array<size_t, 8> octantCounts = {};
  for (size_t e = 0; e < ents.size(); ++e) {
    strandInvolved[ents.strandIdx1[e]] = true;
    strandInvolved[ents.strandIdx2[e]] = true;
    const Eigen::Index eIdx = static_cast<Eigen::Index>(e);
    Eigen::Vector3d position(ents.x[eIdx], ents.y[eIdx], ents.z[eIdx]);
    gen.getBox().wrapPosition(position);
    const size_t oct = (position.x() >= 0.5 * L ? 1 : 0) |
                       (position.y() >= 0.5 * L ? 2 : 0) |
                       (position.z() >= 0.5 * L ? 4 : 0);
    octantCounts[oct] += 1;
  }
  const size_t numUniqueStrands = static_cast<size_t>(
    std::count(strandInvolved.begin(), strandInvolved.end(), true));
  CHECK(numUniqueStrands > 800);
  for (const size_t c : octantCounts) {
    CHECK(c > 100);
  }

  // Verify modulus matches discrete Universe-based MEHPSimulator
  pylimer_tools::sim::mehp::MEHPSimulator fbOd = gen.getMEHPSimulator(
    ents, pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS);
  pylimer_tools::sim::mehp::MEHPLinearSolverConfig odConfig;
  odConfig.simplificationMode =
    pylimer_tools::sim::mehp::StructureSimplificationMode::INACTIVE_THEN_X2F;
  fbOd.run(odConfig);

  const pe::Universe u = gen.getUniverse();
  pylimer_tools::sim::mehp::MEHPSimulator fbDisc =
    pylimer_tools::sim::mehp::MEHPSimulator::constructWithRandomEntanglements(
      u,
      nEnt,
      cutoff,
      0.0,
      0,
      3.0,
      "disc_test_seed",
      2,
      pylimer_tools::sim::mehp::EntanglementMode::MERGED_LINKS,
      true,
      EntanglementFilteringMode::OMIT_INACTIVE);
  fbDisc.run(odConfig);

  const double sumGammaOd = fbOd.getGammaFactors(b * b).sum();
  const double sumGammaDisc = fbDisc.getGammaFactors(b * b).sum();
  CHECK_THAT(sumGammaOd, Catch::Matchers::WithinRel(sumGammaDisc, 0.1));
}

TEST_CASE("MCSimulator equilibrateChainWithMC works with fixFirst=false",
          "[generator][MCSimulator]")
{
  Eigen::VectorXd coords = Eigen::VectorXd::Zero(3 * 5);
  for (Eigen::Index i = 0; i < 5; ++i) {
    coords[3 * i] = static_cast<double>(i);
  }
  const Eigen::VectorXd origCoords = coords;
  std::mt19937 rng(42);
  pylimer_tools::sim::equilibrateChainWithMC(
    coords, 1.0, rng, false, false, 10);
  CHECK(coords.size() == 15);
  CHECK_FALSE(coords.isApprox(origCoords));
}

TEST_CASE("MCUniverseGenerator supports triclinic/shifted boxes, blue noise, "
          "and custom crosslinkerType",
          "[generator][MCUniverseGenerator][Box]")
{
  const pe::Box triBox(-3.0, 3.0, -3.0, 3.0, -3.0, 3.0, 1.8, -0.9, 1.2);
  pu::MCUniverseGenerator gen(triBox);
  gen.setSeed(12345);
  gen.configNrOfMCSteps(0);
  gen.configPrimaryLoopProbability(0.0);
  // Exercise both white-noise and blue-noise placement inside triclinic shifted
  // box
  gen.addCrosslinkers(12, 4, 7, pu::PositionDistribution::WHITE_NOISE);
  gen.addCrosslinkers(12, 4, 7, pu::PositionDistribution::BLUE_NOISE);
  gen.addStrands(48, 12, 1);
  gen.addSolventChains(4, 6, 1);
  gen.linkStrandsToConversion(0.95);

  const pe::Universe uBefore = gen.getUniverse();
  CHECK(uBefore.getBox() == triBox);
  for (const pe::Atom& xl : uBefore.getAtomsOfType(7)) {
    const Eigen::Vector3d frac = triBox.toFractional(xl.getCoordinates());
    CHECK(frac[0] >= -1e-12);
    CHECK(frac[0] <= 1.0 + 1e-12);
    CHECK(frac[1] >= -1e-12);
    CHECK(frac[1] <= 1.0 + 1e-12);
    CHECK(frac[2] >= -1e-12);
    CHECK(frac[2] <= 1.0 + 1e-12);
  }

  // getMEHPSimulator preserves custom crossLinkerType (7) for slip-link
  // sampling
  pylimer_tools::sim::mehp::MEHPSimulator sim =
    gen.getMEHPSimulator({},
                         pylimer_tools::sim::mehp::EntanglementMode::NONE,
                         nullptr,
                         false,
                         /*crossLinkerType=*/7);
  CHECK(sim.randomlyAddSlipLinks(3, 5.0, 0, 1.0, "custom_xl_seed") > 0);

  // removeSolubleFraction(true) preserves triclinic aspect/shears & non-zero
  // origin scaling
  gen.removeSolubleFraction(true);
  const pe::Box rescaledBox = gen.getUniverse().getBox();
  CHECK(rescaledBox.isTriclinic());
  CHECK(rescaledBox.getVolume() < triBox.getVolume());
  const double cbrtRatio =
    std::cbrt(rescaledBox.getVolume() / triBox.getVolume());
  CHECK(rescaledBox.getCellMatrix().isApprox(cbrtRatio * triBox.getCellMatrix(),
                                             1e-10));
  CHECK(
    rescaledBox.getOrigin().isApprox(cbrtRatio * triBox.getOrigin(), 1e-10));
}

TEST_CASE("Random walk bond directions are isotropic",
          "[topo][RandomWalker][regression]")
{
  const double meanSquaredBeadDistance = GENERATE(1.0, 1.5);
  CAPTURE(meanSquaredBeadDistance);
  constexpr int chainLen = 200000;
  std::mt19937 rng(1234);
  const Eigen::VectorXd coordinates =
    pu::doRandomWalkChain(chainLen, 1.0, meanSquaredBeadDistance, rng);

  const Eigen::Matrix3Xd positions = coordinates.reshaped(3, chainLen);
  const Eigen::Matrix3Xd bonds =
    positions.rightCols(chainLen - 1) - positions.leftCols(chainLen - 1);
  const Eigen::Matrix3d secondMoments =
    bonds * bonds.transpose() / static_cast<double>(chainLen - 1);

  for (int i = 0; i < 3; ++i) {
    CHECK(bonds.row(i).mean() == Catch::Approx(0.).margin(0.01));
    for (int j = 0; j < 3; ++j) {
      CHECK(
        secondMoments(i, j) ==
        Catch::Approx(i == j ? meanSquaredBeadDistance / 3. : 0.).margin(0.01));
    }
  }
}

TEST_CASE("Bridged random walks have statistically identical bonds",
          "[topo][RandomWalker][regression]")
{
  const pe::Box box(100.0, 100.0, 100.0);
  const Eigen::Vector3d from(1.0, 2.0, 3.0);
  constexpr int chainLen = 4;
  constexpr int nrOfBonds = chainLen + 1;
  constexpr int nrOfSamples = 100000;
  std::mt19937 rng(4321);

  Eigen::VectorXd meanSquaredLengths = Eigen::VectorXd::Zero(nrOfBonds);
  for (int sample = 0; sample < nrOfSamples; ++sample) {
    const Eigen::VectorXd coordinates = pu::doRandomWalkChainFromTo(
      box, from, from, chainLen, 1.0, 1.0, rng, true);
    const Eigen::Matrix3Xd positions = coordinates.reshaped(3, chainLen + 2);
    REQUIRE((positions.col(0) - from).norm() < 1e-10);
    REQUIRE((positions.col(chainLen + 1) - from).norm() < 1e-10);
    meanSquaredLengths +=
      (positions.rightCols(nrOfBonds) - positions.leftCols(nrOfBonds))
        .colwise()
        .squaredNorm()
        .transpose();
  }
  meanSquaredLengths /= static_cast<double>(nrOfSamples);

  // closing the bridge removes 1/nrOfBonds of the variance of every bond
  for (int i = 0; i < nrOfBonds; ++i) {
    CAPTURE(i);
    CHECK(meanSquaredLengths(i) ==
          Catch::Approx(1. - 1. / nrOfBonds).epsilon(0.02));
  }
}

TEST_CASE("Cross-linker sites are picked uniformly",
          "[generator][MCUniverseGenerator][regression]")
{
  constexpr int nrOfCrosslinkers = 5000;
  constexpr int functionality = 4;
  const double conversion = 0.5;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(60.0, 60.0, 60.0);
  generator.setSeed(8804);
  generator.configNrOfMCSteps(0);
  // all cross-linkers at the same spot: distance plays no role in which one is
  // chosen, so only the sampling of the sites determines the degrees
  generator.addCrosslinkersAt(
    Eigen::VectorXd::Constant(3 * nrOfCrosslinkers, 1.0), functionality, 2);
  generator.addStrands(2 * nrOfCrosslinkers, 10, 1);
  generator.linkStrandsToConversion(conversion);

  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse =
    generator.getCrosslinkerUniverse();
  std::vector<double> fractionWithDegree(functionality + 1, 0.);
  for (const std::vector<long int>& strands :
       crosslinkerUniverse.strandsOfXlink) {
    REQUIRE(strands.size() <= functionality);
    fractionWithDegree[strands.size()] += 1. / nrOfCrosslinkers;
  }

  // binomial distribution of the degrees if all sites are equally likely
  const double binomialCoefficients[] = { 1., 4., 6., 4., 1. };
  // about 3.5 standard deviations each, as measured over many seeds
  const double margins[] = { 0.008, 0.016, 0.022, 0.016, 0.011 };
  for (int degree = 0; degree <= functionality; ++degree) {
    CAPTURE(degree);
    CHECK(fractionWithDegree[degree] ==
          Catch::Approx(binomialCoefficients[degree] *
                        std::pow(conversion, degree) *
                        std::pow(1. - conversion, functionality - degree))
            .margin(margins[degree]));
  }
}

TEST_CASE("Full conversion uses every cross-linker site",
          "[generator][MCUniverseGenerator][regression]")
{
  const int seed = GENERATE(Catch::Generators::range(1, 21));
  CAPTURE(seed);

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(seed);
  generator.addCrosslinkers(20, 4, 2);
  generator.addStrands(40, 10, 1);
  generator.linkStrandsToConversion(1.);

  CHECK(generator.getCurrentNrOfAvailableCrosslinkSites() == 0);
}

TEST_CASE("Batch removal matches removing strands one by one",
          "[generator][MCUniverseGenerator][regression]")
{
  auto makeGenerator = []() {
    pu::MCUniverseGenerator generator =
      pu::MCUniverseGenerator(20.0, 20.0, 20.0);
    generator.setSeed(8804);
    generator.configNrOfMCSteps(0);
    generator.addCrosslinkers(200, 4, 2);
    generator.addStrands(400, 10, 1);
    generator.linkStrandsToConversion(0.8);
    return generator;
  };
  pu::MCUniverseGenerator batch = makeGenerator();
  pu::MCUniverseGenerator sequential = makeGenerator();

  std::vector<bool> toRemove(400, false);
  for (size_t i = 0; i < toRemove.size(); ++i) {
    toRemove[i] = i % 3 == 0;
  }
  batch.removeStrands(toRemove);
  for (size_t i = toRemove.size(); i > 0; --i) {
    if (toRemove[i - 1]) {
      sequential.removeStrand(i - 1);
    }
  }

  const pylimer_tools::sim::mehp::CrosslinkerUniverse& a =
    batch.getCrosslinkerUniverse();
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& b =
    sequential.getCrosslinkerUniverse();
  CHECK(a.strandFrom == b.strandFrom);
  CHECK(a.strandTo == b.strandTo);
  CHECK(a.strandSeeds == b.strandSeeds);
  CHECK(a.strandsOfXlink == b.strandsOfXlink);
  CHECK(batch.getCurrentNrOfAvailableCrosslinkSites() ==
        sequential.getCurrentNrOfAvailableCrosslinkSites());
  // debug builds validate the internal state here
  CHECK_NOTHROW(batch.getUniverse());
}

TEST_CASE("Default linear solver settings resolve inactive strands",
          "[generator][MCUniverseGenerator][mehp][regression]")
{
  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(62.0, 62.0, 62.0);
  generator.setSeed(8804);
  generator.configNrOfMCSteps(0);
  generator.addCrosslinkers(5000, 4, 2);
  generator.addStrands(10000, 20, 1);
  generator.useZScoreMaxDistance(3., 1.);
  generator.linkStrandsToConversion(0.9);

  auto countActiveStrands = [&generator](const double residualReduction) {
    pylimer_tools::sim::mehp::MEHPSimulator sim = generator.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
    pylimer_tools::sim::mehp::MEHPLinearSolverConfig config;
    if (residualReduction > 0.) {
      config.residualReduction = residualReduction;
    }
    config.simplificationMode =
      pylimer_tools::sim::mehp::StructureSimplificationMode::INACTIVE_THEN_X2F;
    (void)sim.run(config);
    return sim.getNetwork().nrOfStrands;
  };

  const size_t nrOfActiveStrands = countActiveStrands(1e-13);
  REQUIRE(nrOfActiveStrands > 0);
  CHECK(countActiveStrands(-1.) == nrOfActiveStrands);
}

namespace {
void
checkPartnerSampling(const int nrOfSamples, const bool triclinic)
{
  // the generator samples the partners from neighbour list cells; their
  // frequencies must be those of the weights of all candidates
  CAPTURE(nrOfSamples, triclinic);

  constexpr int nrOfCrosslinks = 600;
  // large enough that the used sites do not change the distribution
  constexpr int functionality = 5000000;
  const double side = 40.;
  pylimer_tools::entities::Box box(side, side, side);
  if (triclinic) {
    Eigen::Matrix3d cell;
    cell << side, 12., -7., 0., side, 9., 0., 0., side;
    box = pylimer_tools::entities::Box(cell);
  }

  std::mt19937 positionRng(3);
  std::uniform_real_distribution<double> unitDist(0., 1.);
  Eigen::VectorXd coordinates(3 * nrOfCrosslinks);
  for (Eigen::Index i = 0; i < nrOfCrosslinks; ++i) {
    const double fx = unitDist(positionRng);
    const double fy = unitDist(positionRng);
    const double fz = unitDist(positionRng);
    coordinates.segment<3>(3 * i) =
      box.fromFractional(Eigen::Vector3d(fx, fy, fz));
  }

  pylimer_tools::utils::MCUniverseGenerator generator(box);
  generator.setSeed(5);
  // strands without beads are single bonds, with R02 = b^2
  generator.setMeanSquaredBeadDistance(16.);
  generator.configPrimaryLoopProbability(0.);
  generator.useZScoreMaxDistance(3., 16.);
  const double maxDistance = 3. * std::sqrt(16.);
  generator.addCrosslinkersAt(coordinates, functionality);
  generator.addStrands(nrOfSamples, 0);
  for (size_t strand = 0; strand < static_cast<size_t>(nrOfSamples); ++strand) {
    generator.linkStrandTo(strand, 0);
    generator.linkStrand(strand);
  }

  const pylimer_tools::entities::Universe universe = generator.getUniverse();
  std::map<long int, long int> nrOfLinksTo;
  const auto bonds = universe.getBonds();
  REQUIRE(bonds.from.size() == static_cast<size_t>(nrOfSamples));
  for (size_t i = 0; i < bonds.from.size(); ++i) {
    const size_t a = universe.getIdxByAtomId(bonds.from[i]);
    const size_t b = universe.getIdxByAtomId(bonds.to[i]);
    nrOfLinksTo[static_cast<long int>(std::max(a, b))] += 1;
  }

  std::vector<double> weights(nrOfCrosslinks, 0.);
  double totalWeight = 0.;
  for (Eigen::Index i = 1; i < nrOfCrosslinks; ++i) {
    Eigen::Vector3d distance =
      coordinates.segment<3>(3 * i) - coordinates.segment<3>(0);
    box.handlePBC(distance);
    if (distance.norm() < maxDistance) {
      weights[i] = std::exp(-1.5 * distance.squaredNorm() / 16.);
      totalWeight += weights[i];
    }
  }

  // chi-squared statistic, with the rare partners pooled into one class
  double chiSquared = 0.;
  double rareExpected = 0.;
  double rareObserved = 0.;
  int nrOfClasses = 0;
  for (long int i = 1; i < nrOfCrosslinks; ++i) {
    const double expected = nrOfSamples * weights[i] / totalWeight;
    const double observed =
      nrOfLinksTo.count(i) ? static_cast<double>(nrOfLinksTo.at(i)) : 0.;
    if (weights[i] == 0.) {
      CHECK(observed == 0.);
    } else if (expected < 10.) {
      rareExpected += expected;
      rareObserved += observed;
    } else {
      chiSquared += std::pow(observed - expected, 2) / expected;
      nrOfClasses += 1;
    }
  }
  if (rareExpected > 0.) {
    chiSquared += std::pow(rareObserved - rareExpected, 2) / rareExpected;
    nrOfClasses += 1;
  }
  const double degreesOfFreedom = nrOfClasses - 1;
  CAPTURE(degreesOfFreedom, chiSquared);
  REQUIRE(degreesOfFreedom >= 10);
  // five standard deviations above the mean
  CHECK(chiSquared < degreesOfFreedom + 5. * std::sqrt(2. * degreesOfFreedom));
}
} // namespace

TEST_CASE("Partners are sampled with their end-to-end probability",
          "[generator][MCUniverseGenerator]")
{
  checkPartnerSampling(20000, GENERATE(false, true));
}

TEST_CASE("Partners are sampled with their end-to-end probability, with high "
          "statistical power",
          "[generator][MCUniverseGenerator][long]")
{
  checkPartnerSampling(200000, GENERATE(false, true));
}

TEST_CASE("Weight fractions of simulators from the generator survive "
          "simplification",
          "[generator][MCUniverseGenerator][MEHPSimulator]")
{
  namespace pcm = pylimer_tools::sim::mehp;
  const pcm::EntanglementMode mode =
    GENERATE(pcm::EntanglementMode::NONE, pcm::EntanglementMode::MERGED_LINKS);
  CAPTURE(mode);

  pylimer_tools::utils::MCUniverseGenerator generator(10., 10., 10.);
  generator.setSeed(42);
  generator.setMeanSquaredBeadDistance(1.);
  generator.configNrOfMCSteps(0);
  generator.addCrosslinkers(100, 4);
  generator.addStrands(160, 20);
  generator.addMonofunctionalStrands(60, 10);
  generator.linkStrandsToConversion(0.75);
  generator.addStrands(20, 20); // never linked, i.e., free chains

  pcm::MEHPSimulator fromUniverse(generator.getUniverse());
  pcm::MEHPSimulator fromGenerator = generator.getMEHPSimulator({}, mode);
  for (pcm::MEHPSimulator* simulator : { &fromUniverse, &fromGenerator }) {
    simulator->run();
    simulator->simplifyNetwork(
      pcm::StructureSimplificationMode::INACTIVE_THEN_X2F);
  }

  // the network must be partially gelled for the comparison to be meaningful
  REQUIRE(fromUniverse.getSolubleWeightFraction() > 0.05);
  REQUIRE(fromUniverse.getDanglingWeightFraction() > 0.05);
  REQUIRE(fromUniverse.getActiveWeightFraction() > 0.05);

  CHECK_THAT(
    fromGenerator.getSolubleWeightFraction(),
    Catch::Matchers::WithinAbs(fromUniverse.getSolubleWeightFraction(), 1e-9));
  CHECK_THAT(
    fromGenerator.getDanglingWeightFraction(),
    Catch::Matchers::WithinAbs(fromUniverse.getDanglingWeightFraction(), 1e-9));
  CHECK_THAT(
    fromGenerator.getActiveWeightFraction(),
    Catch::Matchers::WithinAbs(fromUniverse.getActiveWeightFraction(), 1e-9));
}

TEST_CASE("configAssumeNetworkIsComplete enables the setting by default",
          "[generator][MEHPSimulator]")
{
  namespace pcm = pylimer_tools::sim::mehp;
  pylimer_tools::utils::MCUniverseGenerator generator(10., 10., 10.);
  generator.setSeed(42);
  generator.configNrOfMCSteps(0);
  generator.addCrosslinkers(20, 4);
  generator.addStrands(30, 10);
  generator.linkStrandsToConversion(0.7);

  pcm::MEHPSimulator simulator(generator.getUniverse());
  CHECK_FALSE(simulator.getNetwork().assumeComplete);
  simulator.configAssumeNetworkIsComplete();
  CHECK(simulator.getNetwork().assumeComplete);
  simulator.configAssumeNetworkIsComplete(false);
  CHECK_FALSE(simulator.getNetwork().assumeComplete);
}

TEST_CASE("FastRng Xoshiro256StarStar and FastNormalSampler produce valid "
          "uniform and normal distributions",
          "[topo][FastRng]")
{
  SECTION("Seed 0 produces non-zero, non-constant, deterministic output")
  {
    pu::Xoshiro256StarStar rngA(0ULL);
    pu::Xoshiro256StarStar rngB(0ULL);
    std::set<uint64_t> distinctValues;
    bool hasNonZero = false;
    for (int i = 0; i < 16; ++i) {
      const uint64_t a = rngA.next();
      const uint64_t b = rngB.next();
      CHECK(a == b);
      distinctValues.insert(a);
      if (a != 0ULL) {
        hasNonZero = true;
      }
    }
    CHECK(hasNonZero);
    CHECK(distinctValues.size() > 1);
  }

  SECTION("Uniform double samplers satisfy bounds, mean, and variance")
  {
    constexpr size_t nSamples = 100000;
    pu::Xoshiro256StarStar rng(1337ULL);

    const auto checkUniformMoments = [&](auto&& sampler,
                                         const double low,
                                         const double high,
                                         const double expectedMean,
                                         const double expectedVar) {
      double sum = 0.0;
      double sumSq = 0.0;
      for (size_t i = 0; i < nSamples; ++i) {
        const double v = sampler();
        REQUIRE(v >= low);
        REQUIRE(v < high);
        sum += v;
        sumSq += v * v;
      }
      const double mean = sum / static_cast<double>(nSamples);
      const double var = sumSq / static_cast<double>(nSamples) - mean * mean;
      CHECK_THAT(mean, Catch::Matchers::WithinAbs(expectedMean, 0.015));
      CHECK_THAT(var, Catch::Matchers::WithinAbs(expectedVar, 0.01));
    };

    checkUniformMoments(
      [&rng]() { return rng.uniform01(); }, 0.0, 1.0, 0.5, 1.0 / 12.0);
    checkUniformMoments([&rng]() { return rng.uniformMinusOneToOne(); },
                        -1.0,
                        1.0,
                        0.0,
                        1.0 / 3.0);
    checkUniformMoments([&rng]() { return rng.uniformMinusHalfToHalf(); },
                        -0.5,
                        0.5,
                        0.0,
                        1.0 / 12.0);
  }

  SECTION("uniformBounded handles edge bounds and passes chi-squared")
  {
    pu::Xoshiro256StarStar rng(2025ULL);
    CHECK(rng.uniformBounded(0ULL) == 0ULL);
    CHECK(rng.uniformBounded(1ULL) == 0ULL);

    const auto checkBoundedChi2 = [&](const uint64_t bound,
                                      const double maxChi2) {
      constexpr size_t nDraws = 100000;
      std::vector<size_t> counts(static_cast<size_t>(bound), 0);
      for (size_t i = 0; i < nDraws; ++i) {
        const uint64_t val = rng.uniformBounded(bound);
        REQUIRE(val < bound);
        counts[static_cast<size_t>(val)] += 1;
      }
      const double expected =
        static_cast<double>(nDraws) / static_cast<double>(bound);
      double chi2 = 0.0;
      for (const size_t c : counts) {
        const double diff = static_cast<double>(c) - expected;
        chi2 += (diff * diff) / expected;
      }
      CHECK(chi2 < maxChi2);
    };

    checkBoundedChi2(7ULL, 25.0);
    checkBoundedChi2(13ULL, 32.0);
  }

  SECTION("FastNormalSampler matches target normal moments and "
          "Anderson-Darling test")
  {
    constexpr size_t nSamples = 50000;
    constexpr size_t nSubSamples = 2000;
    const double targetMean = 2.5;
    const double targetStd = 1.3;

    pu::Xoshiro256StarStar rng(98765ULL);
    pu::FastNormalSampler normalSampler;

    Eigen::VectorXd subSamples(static_cast<Eigen::Index>(nSubSamples));
    double sum = 0.0;
    double sumSq = 0.0;
    for (size_t i = 0; i < nSamples; ++i) {
      const double x = normalSampler.sample(rng, targetMean, targetStd);
      if (i < nSubSamples) {
        subSamples[static_cast<Eigen::Index>(i)] = x;
      }
      sum += x;
      sumSq += x * x;
    }

    const double empMean = sum / static_cast<double>(nSamples);
    const double empVar =
      (sumSq - static_cast<double>(nSamples) * empMean * empMean) /
      static_cast<double>(nSamples - 1);
    const double empStd = std::sqrt(empVar);
    CHECK_THAT(empMean, Catch::Matchers::WithinAbs(targetMean, 0.03));
    CHECK_THAT(empStd, Catch::Matchers::WithinAbs(targetStd, 0.03));
    CHECK(andersonDarlingNormalDistributionTest(
      subSamples, targetMean, targetStd * targetStd));
  }
}

TEST_CASE(
  "RandomWalker in-place bridge and MCSimulator with Xoshiro256StarStar "
  "preserve exact geometry and equilibrium",
  "[topo][RandomWalker][MCSimulator]")
{
  SECTION("includeEnds=true interior slice matches includeEnds=false "
          "bit-for-bit and chainLen=0")
  {
    const pe::Box box(10.0, 10.0, 10.0);
    const Eigen::Vector3d from(1.0, 2.0, 3.0);
    const Eigen::Vector3d to(4.5, 5.5, 6.5);
    const int chainLen = 12;

    pu::Xoshiro256StarStar rngFalse(42ULL);
    const Eigen::VectorXd walkFalse = pu::doRandomWalkChainFromTo(
      box, from, to, chainLen, 0.96, 1.0, rngFalse, false);

    pu::Xoshiro256StarStar rngTrue(42ULL);
    const Eigen::VectorXd walkTrue = pu::doRandomWalkChainFromTo(
      box, from, to, chainLen, 0.96, 1.0, rngTrue, true);

    REQUIRE(walkFalse.size() == 3 * chainLen);
    REQUIRE(walkTrue.size() == 3 * (chainLen + 2));
    for (Eigen::Index i = 0; i < walkFalse.size(); ++i) {
      CHECK(walkTrue[3 + i] == walkFalse[i]);
    }

    pu::Xoshiro256StarStar rngZero(42ULL);
    const Eigen::VectorXd zeroFalse =
      pu::doRandomWalkChainFromTo(box, from, to, 0, 0.96, 1.0, rngZero, false);
    CHECK(zeroFalse.size() == 0);

    const Eigen::VectorXd zeroTrue =
      pu::doRandomWalkChainFromTo(box, from, to, 0, 0.96, 1.0, rngZero, true);
    REQUIRE(zeroTrue.size() == 6);
    Eigen::Vector3d expectedDelta = to - from;
    box.handlePBC(expectedDelta);
    CHECK((zeroTrue.segment<3>(0) - from).norm() < 1e-12);
    CHECK((zeroTrue.segment<3>(3) - (from + expectedDelta)).norm() < 1e-12);
  }

  SECTION("Periodic Brownian bridge preserves endpoints and mean bond vector "
          "on orthogonal and sheared boxes")
  {
    const bool useSheared = GENERATE(false, true);
    CAPTURE(useSheared);
    const pe::Box box = useSheared
                          ? pe::Box(10.0, 10.0, 10.0).withSimpleShear(0.4)
                          : pe::Box(10.0, 10.0, 10.0);

    const Eigen::Vector3d from(9.5, 9.2, 0.3);
    const Eigen::Vector3d to(0.8, 0.4, 9.6);
    const int chainLen = 6;
    const int nBonds = chainLen + 1;

    Eigen::Vector3d expectedDisp = to - from;
    box.handlePBC(expectedDisp);
    const Eigen::Vector3d expectedStep =
      expectedDisp / static_cast<double>(nBonds);

    pu::Xoshiro256StarStar rng(777ULL);
    constexpr size_t nBridges = 2000;
    std::vector<Eigen::Vector3d> bondSums(static_cast<size_t>(nBonds),
                                          Eigen::Vector3d::Zero());
    Eigen::VectorXd coords(3 * (chainLen + 2));

    for (size_t b = 0; b < nBridges; ++b) {
      pu::doRandomWalkChainFromToInto(
        coords.data(), box, from, to, chainLen, 0.6, 0.36, rng, true);

      CHECK((coords.segment<3>(0) - from).norm() < 1e-12);
      CHECK((coords.segment<3>(3 * nBonds) - (from + expectedDisp)).norm() <
            1e-12);

      for (int k = 0; k < nBonds; ++k) {
        const Eigen::Vector3d step =
          coords.segment<3>(3 * (k + 1)) - coords.segment<3>(3 * k);
        bondSums[static_cast<size_t>(k)] += step;
      }
    }

    Eigen::Vector3d totalMeanStep = Eigen::Vector3d::Zero();
    for (int k = 0; k < nBonds; ++k) {
      const Eigen::Vector3d meanStepK =
        bondSums[static_cast<size_t>(k)] / static_cast<double>(nBridges);
      CHECK((meanStepK - expectedStep).norm() < 0.03);
      totalMeanStep += meanStepK;
    }
    totalMeanStep /= static_cast<double>(nBonds);
    CHECK((totalMeanStep - expectedStep).norm() < 0.03);
  }

  SECTION("equilibrateChainWithMC with Xoshiro256StarStar equilibrates mean "
          "squared bond length")
  {
    const bool fixLast = GENERATE(false, true);
    CAPTURE(fixLast);

    constexpr size_t nChains = 120;
    constexpr size_t nBeads = 20;
    constexpr double targetB2 = 1.5;
    constexpr size_t nSteps = 200;

    const pe::Box eqBox(50.0, 50.0, 50.0);
    const Eigen::Vector3d fromPt = Eigen::Vector3d::Zero();
    const Eigen::Vector3d toPt(
      std::sqrt(static_cast<double>(nBeads - 1) * targetB2), 0.0, 0.0);

    pu::Xoshiro256StarStar rng(fixLast ? 5555ULL : 1234ULL);
    Eigen::VectorXd coords(3 * nBeads);
    double sumB2 = 0.0;
    size_t nTotalBonds = 0;

    for (size_t c = 0; c < nChains; ++c) {
      if (fixLast) {
        pu::doRandomWalkChainFromToInto(coords.data(),
                                        eqBox,
                                        fromPt,
                                        toPt,
                                        static_cast<int>(nBeads - 2),
                                        1.0,
                                        1.0,
                                        rng,
                                        true);
      } else {
        pu::doRandomWalkChainInto(
          coords.data(), static_cast<int>(nBeads), 1.0, 1.0, rng);
      }

      pylimer_tools::sim::equilibrateChainWithMC(
        coords, targetB2, rng, true, fixLast, nSteps);

      for (size_t i = 1; i < nBeads; ++i) {
        const Eigen::Vector3d bond =
          coords.segment<3>(3 * static_cast<Eigen::Index>(i)) -
          coords.segment<3>(3 * static_cast<Eigen::Index>(i - 1));
        sumB2 += bond.squaredNorm();
        nTotalBonds += 1;
      }
    }

    const double meanB2 = sumB2 / static_cast<double>(nTotalBonds);
    CHECK_THAT(meanB2, Catch::Matchers::WithinAbs(targetB2, 0.15));
  }
}

namespace {
/**
 * Generator with one crosslink per strand, the strand's first end connected to
 * it, and strand i consisting of 2^i beads (to identify merged strands)
 */
pu::MCUniverseGenerator
generatorWithArms(const Eigen::VectorXd& positions,
                  const int nrOfFreeStrands,
                  const double side)
{
  pu::MCUniverseGenerator generator(side, side, side);
  generator.setSeed(1);
  generator.setMeanSquaredBeadDistance(4.);
  const int nrOfArms = static_cast<int>(positions.size() / 3);
  generator.addCrosslinkersAt(positions, 4);
  std::vector<int> beads;
  for (int i = 0; i < nrOfArms + nrOfFreeStrands; ++i) {
    beads.push_back(1 << i);
  }
  generator.addStrands(nrOfArms + nrOfFreeStrands, beads, 1);
  for (int i = 0; i < nrOfArms; ++i) {
    generator.linkStrandTo(i, i);
  }
  return generator;
}

struct OracleStrand
{
  int beads;
  long int anchor;
  int nrOfFreeEnds;
};

/**
 * Exact probabilities of the sets of merged strands obtained by linking free
 * ends until no partner is left, written independently of the generator
 */
void
enumerateLinking(const std::vector<OracleStrand>& strands,
                 const Eigen::VectorXd& positions,
                 const double maxDistanceMultiplier,
                 const pe::Box& box,
                 const double probability,
                 std::map<std::vector<int>, double>& outcomes)
{
  const auto weight = [&](const OracleStrand& a, const OracleStrand& b) {
    if (a.anchor < 0 || b.anchor < 0) {
      return 1.;
    }
    Eigen::Vector3d distance =
      positions.segment<3>(3 * b.anchor) - positions.segment<3>(3 * a.anchor);
    box.handlePBC(distance);
    const double r02 = (a.beads + b.beads + 1) * 4.;
    if (maxDistanceMultiplier > 0. &&
        distance.norm() >= maxDistanceMultiplier * std::sqrt(r02)) {
      return 0.;
    }
    return std::exp(-1.5 * distance.squaredNorm() / r02);
  };

  std::vector<double> totalWeight(strands.size(), 0.);
  int nrOfStarts = 0;
  for (size_t i = 0; i < strands.size(); ++i) {
    for (size_t j = 0; j < strands.size(); ++j) {
      if (i != j) {
        totalWeight[i] +=
          strands[j].nrOfFreeEnds * weight(strands[i], strands[j]);
      }
    }
    if (totalWeight[i] > 0.) {
      nrOfStarts += strands[i].nrOfFreeEnds;
    }
  }
  if (nrOfStarts == 0) {
    std::vector<int> key;
    for (const OracleStrand& strand : strands) {
      key.push_back(strand.beads);
    }
    std::ranges::sort(key);
    outcomes[key] += probability;
    return;
  }

  for (size_t i = 0; i < strands.size(); ++i) {
    if (totalWeight[i] <= 0.) {
      continue;
    }
    for (size_t j = 0; j < strands.size(); ++j) {
      const double pairWeight =
        i == j ? 0. : strands[j].nrOfFreeEnds * weight(strands[i], strands[j]);
      if (pairWeight <= 0.) {
        continue;
      }
      std::vector<OracleStrand> next = strands;
      next[i] = { strands[i].beads + strands[j].beads,
                  strands[i].anchor >= 0 ? strands[i].anchor
                                         : strands[j].anchor,
                  strands[i].nrOfFreeEnds + strands[j].nrOfFreeEnds - 2 };
      next.erase(next.begin() + static_cast<std::ptrdiff_t>(j));
      enumerateLinking(next,
                       positions,
                       maxDistanceMultiplier,
                       box,
                       probability * strands[i].nrOfFreeEnds / nrOfStarts *
                         pairWeight / totalWeight[i],
                       outcomes);
    }
  }
}

std::vector<int>
sortedBeadCounts(const pu::MCUniverseGenerator& generator)
{
  std::vector<int> result = generator.getCrosslinkerUniverse().beadsInStrand;
  std::ranges::sort(result);
  return result;
}
}

TEST_CASE("Strand ends are linked according to their distance",
          "[generator][MCUniverseGenerator][tetra-peg]")
{
  Eigen::VectorXd positions(12);
  positions << 1., 1., 1., 3., 1., 1., 7., 1., 1., 13., 1., 1.;
  const pu::MCUniverseGenerator generator =
    generatorWithArms(positions, 0, 40.);

  constexpr int nrOfSamples = 40000;
  std::map<long int, int> nrOfLinks;
  for (int sample = 0; sample < nrOfSamples; ++sample) {
    pu::MCUniverseGenerator copy = generator;
    copy.setSeed(sample);
    nrOfLinks[copy.linkStrandToStrand(size_t{ 0 }, 1.)] += 1;
  }

  std::array<double, 4> weights = { 0., 0., 0., 0. };
  double totalWeight = 0.;
  for (int i = 1; i < 4; ++i) {
    const double distance = positions(3 * i) - positions(0);
    weights[i] =
      std::exp(-1.5 * distance * distance / ((1 + (1 << i) + 1) * 4.));
    totalWeight += weights[i];
  }
  for (int i = 1; i < 4; ++i) {
    CAPTURE(i);
    CHECK(nrOfLinks[i] / static_cast<double>(nrOfSamples) ==
          Catch::Approx(weights[i] / totalWeight).margin(0.012));
  }
}

TEST_CASE("Distant strand ends can be linked despite underflowing weights",
          "[generator][MCUniverseGenerator][tetra-peg]")
{
  Eigen::VectorXd positions(9);
  positions << 1., 1., 1., 30., 1., 1., 45., 1., 1.;
  pu::MCUniverseGenerator generator = generatorWithArms(positions, 0, 100.);
  generator.setMeanSquaredBeadDistance(1e-3);
  pu::MCUniverseGenerator other = generatorWithArms(positions, 0, 100.);

  // the weights are those of the strands' own <b^2>
  CHECK(other.linkStrandToStrand(size_t{ 0 }, 1e-3) == 1);
  generator.useLinearMaxDistance(1.);
  CHECK(generator.linkStrandToStrand(size_t{ 0 }, 1.) == -1);
}

TEST_CASE("The default z-score max distance uses the generator's <b^2>",
          "[generator][MCUniverseGenerator][MaxDistanceProvider]")
{
  Eigen::VectorXd positions(6);
  positions << 1., 1., 1., 9., 1., 1.;
  pu::MCUniverseGenerator generator = generatorWithArms(positions, 0, 40.);
  // max distance for the 4 bonds: 3 * sqrt(4 * 4) = 12, not 3 * sqrt(4) = 6
  generator.useZScoreMaxDistance(3.);
  CHECK(generator.linkStrandToStrand(size_t{ 0 }, 1.) == 1);
}

TEST_CASE("linkStrandsToStrandsToConversion samples the pairs like "
          "linkStrandToStrand",
          "[generator][MCUniverseGenerator][tetra-peg]")
{
  const double maxDistanceMultiplier = GENERATE(-1., 1.2);
  const int nrOfFreeStrands = GENERATE(0, 1);
  CAPTURE(maxDistanceMultiplier, nrOfFreeStrands);

  const pe::Box box(40., 40., 40.);
  Eigen::VectorXd positions(12);
  positions << 1., 1., 1., 39., 1., 1., 9., 1., 1., 14., 1., 1.;
  pu::MCUniverseGenerator generator =
    generatorWithArms(positions, nrOfFreeStrands, 40.);
  if (maxDistanceMultiplier > 0.) {
    generator.useZScoreMaxDistance(maxDistanceMultiplier);
  }

  std::vector<OracleStrand> strands;
  for (int i = 0; i < 4; ++i) {
    strands.push_back({ 1 << i, i, 1 });
  }
  if (nrOfFreeStrands > 0) {
    strands.push_back({ 1 << 4, -1, 2 });
  }
  std::map<std::vector<int>, double> expected;
  enumerateLinking(
    strands, positions, maxDistanceMultiplier, box, 1., expected);

  constexpr int nrOfSamples = 40000;
  std::map<std::vector<int>, int> observed;
  for (int sample = 0; sample < nrOfSamples; ++sample) {
    pu::MCUniverseGenerator copy = generator;
    copy.setSeed(sample);
    copy.linkStrandsToStrandsToConversion(1.);
    observed[sortedBeadCounts(copy)] += 1;
  }

  for (const auto& [outcome, count] : observed) {
    CAPTURE(outcome);
    CHECK(expected.count(outcome) == 1);
  }
  for (const auto& [outcome, probability] : expected) {
    CAPTURE(outcome, probability);
    CHECK(observed[outcome] / static_cast<double>(nrOfSamples) ==
          Catch::Approx(probability).margin(0.012));
  }
}

TEST_CASE("Strand ends can be linked to dangling and solvent chains",
          "[generator][MCUniverseGenerator]")
{
  pu::MCUniverseGenerator generator(20., 20., 20.);
  generator.setSeed(3);
  generator.addStarCrosslinkers(10, 4, 8, 2, 1);
  generator.addMonofunctionalStrands(20, 5, 1);
  generator.addSolventChains(3, 5, 1);
  const size_t nrOfAtoms = generator.getCurrentNrOfAtoms();

  // the never connected ends do not count
  CHECK(generator.getCurrentStrandsConversion() == Catch::Approx(40. / 100.));
  generator.linkStrandsToStrandsToConversion(1.);
  CHECK(generator.getCurrentStrandsConversion() == 1.);
  CHECK_NOTHROW(generator.validateInternalState());
  CHECK(generator.getCurrentNrOfAtoms() == nrOfAtoms);
  CHECK(generator.getUniverse().getNrOfAtoms() == nrOfAtoms);
}

TEST_CASE("Conversions of an empty generator are zero",
          "[generator][MCUniverseGenerator]")
{
  pu::MCUniverseGenerator generator(10., 10., 10.);
  CHECK(generator.getCurrentCrosslinkerConversion() == 0.);
  CHECK(generator.getCurrentStrandsConversion() == 0.);
  generator.addSolventChains(3, 5);
  CHECK(generator.getCurrentStrandsConversion() == 0.);
}

TEST_CASE("Box lengths are validated",
          "[generator][MCUniverseGenerator][regression]")
{
  CHECK_THROWS_AS(pu::MCUniverseGenerator(0., 1., 1.), std::invalid_argument);
  CHECK_THROWS_AS(pu::MCUniverseGenerator(1., -1., 1.), std::invalid_argument);
}

TEST_CASE("Cross-linker chain ids stay ordered when mixing add methods",
          "[generator][MCUniverseGenerator][regression]")
{
  pu::MCUniverseGenerator generator(20., 20., 20.);
  generator.setSeed(5);
  generator.addRandomlyFunctionalizedStrands(
    100, std::vector<int>(100, 10), 0.01);
  CHECK_NOTHROW(generator.addCrosslinkers(3));
  CHECK_NOTHROW(generator.addCrosslinkStrands(4, std::vector<int>(4, 5)));
  CHECK_NOTHROW(generator.addRandomlyFunctionalizedStrands(
    10, std::vector<int>(10, 10), 0.2));
  CHECK_NOTHROW(generator.validateInternalState());

  const std::vector<int>& ids = generator.getCrosslinkerUniverse().xlinkChainId;
  CHECK(std::ranges::is_sorted(ids));
}

TEST_CASE("Tracking backward without a step to undo throws",
          "[generator][MCUniverseGenerator][regression]")
{
  pu::MCUniverseGenerator generator(10., 10., 10.);
  generator.setSeed(5);
  generator.addCrosslinkers(5);
  generator.addStrands(5, 10);
  CHECK_THROWS_AS(
    generator.linkStrandsCallback([](const pu::MCUniverseGenerator&, long int) {
      return pu::BackTrackStatus::TRACK_BACKWARD;
    }),
    std::invalid_argument);
  CHECK_NOTHROW(generator.validateInternalState());
}

TEST_CASE("Backtracking restores the previous state",
          "[generator][MCUniverseGenerator][regression]")
{
  const int seed = GENERATE(range(1, 6));
  CAPTURE(seed);
  pu::MCUniverseGenerator generator(10., 10., 10.);
  generator.setSeed(seed);
  generator.configPrimaryLoopProbability(0.);
  // only two crosslinks and no primary loops: some steps find no partner
  generator.addCrosslinkers(2, 10);
  generator.addStrands(8, 10);

  using State = std::tuple<std::vector<long int>,
                           std::vector<long int>,
                           std::vector<std::vector<long int>>,
                           size_t>;
  std::map<long int, State> states;
  std::mt19937 rng(seed);
  long int nrOfCalls = 0;
  long int maxRemaining = 0;
  generator.linkStrandsCallback(
    [&](const pu::MCUniverseGenerator& gen, const long int remaining) {
      maxRemaining = std::max(maxRemaining, remaining);
      const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
        gen.getCrosslinkerUniverse();
      const State state(cu.strandFrom,
                        cu.strandTo,
                        cu.strandsOfXlink,
                        gen.getCurrentNrOfAvailableCrosslinkSites());
      const auto [it, isNew] = states.try_emplace(remaining, state);
      CHECK(it->second == state);
      CHECK_NOTHROW(gen.validateInternalState());

      nrOfCalls += 1;
      if (nrOfCalls > 200) {
        return pu::BackTrackStatus::STOP;
      }
      const bool backward = remaining < maxRemaining && rng() % 2 == 0;
      if (!backward) {
        // a new step: it may lead to a different state
        states.erase(remaining - 1);
      }
      return backward ? pu::BackTrackStatus::TRACK_BACKWARD
                      : pu::BackTrackStatus::TRACK_FORWARD;
    });
  CHECK_NOTHROW(generator.validateInternalState());
}

TEST_CASE("Generated universes are wrapped, with matching image flags",
          "[generator][MCUniverseGenerator][Box]")
{
  const bool triclinic = GENERATE(false, true);
  CAPTURE(triclinic);
  const pe::Box box = triclinic
                        ? pe::Box(-3., 3., -3., 3., -3., 3., 1.8, -0.9, 1.2)
                        : pe::Box(6., 6., 6.);
  pu::MCUniverseGenerator generator(box);
  generator.setSeed(12);
  generator.configNrOfMCSteps(0);
  generator.addCrosslinkers(12);
  generator.addCrosslinkStrands(4, std::vector<int>(4, 40));
  generator.addStrands(20, 30);
  generator.addSolventChains(4, 50);
  generator.linkStrandsToConversion(0.6);

  const pe::Universe universe = generator.getUniverse();
  for (const pe::Atom& atom : universe.getAtoms()) {
    const Eigen::Vector3d fractional = box.toFractional(atom.getCoordinates());
    CHECK(fractional.minCoeff() >= -1e-10);
    CHECK(fractional.maxCoeff() <= 1. + 1e-10);
  }

  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
    generator.getCrosslinkerUniverse();
  long int atomId = 1;
  for (size_t i = 0; i < cu.xlinkX.size(); ++i, ++atomId) {
    const Eigen::Vector3d generated(cu.xlinkX[i], cu.xlinkY[i], cu.xlinkZ[i]);
    CHECK((universe.getAtom(atomId).getUnwrappedCoordinates(box) - generated)
            .norm() < 1e-10);
  }
  for (size_t strand = 0; strand < cu.strandFrom.size(); ++strand) {
    const Eigen::VectorXd beads =
      pt::entanglement_detection::sampleStrandBeadsOnDemand(
        box, cu, strand, cu.strandSeeds[strand], 0);
    for (Eigen::Index i = 0; i < beads.size() / 3; ++i, ++atomId) {
      CHECK((universe.getAtom(atomId).getUnwrappedCoordinates(box) -
             beads.segment<3>(3 * i))
              .norm() < 1e-10);
    }
  }
}

TEST_CASE("relaxCrosslinks keeps strands longer than half the box stretched",
          "[generator][MCUniverseGenerator][regression]")
{
  const bool assumeBoxLargeEnough = GENERATE(false, true);
  CAPTURE(assumeBoxLargeEnough);
  pu::MCUniverseGenerator generator(10., 10., 10.);
  generator.setSeed(1);
  Eigen::VectorXd positions(9);
  positions << 0., 5., 5., 4., 5., 5., 7., 5., 5.;
  generator.addCrosslinkersAt(positions, 10);
  // a loop through the periodic box, with one soft and two stiff sections
  generator.addStrands(11, 10);
  size_t strand = 0;
  for (const auto& [from, to, count] : { std::tuple{ 0, 1, 1 },
                                         std::tuple{ 1, 2, 5 },
                                         std::tuple{ 2, 0, 5 } }) {
    for (int i = 0; i < count; ++i, ++strand) {
      generator.linkStrandTo(strand, from);
      generator.linkStrandTo(strand, to);
    }
  }
  if (assumeBoxLargeEnough) {
    generator.relaxCrosslinks(true);
  } else {
    generator.relaxCrosslinks();
  }

  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
    generator.getCrosslinkerUniverse();
  Eigen::Vector3d secondSection(cu.xlinkX[2] - cu.xlinkX[1],
                                cu.xlinkY[2] - cu.xlinkY[1],
                                cu.xlinkZ[2] - cu.xlinkZ[1]);
  generator.getBox().handlePBC(secondSection);
  // the loop's 10 units of length split 5 : 1 : 1, or collapse
  CHECK(secondSection.norm() ==
        Catch::Approx(assumeBoxLargeEnough ? 0. : 10. / 7.).margin(1e-4));
}

TEST_CASE("MCUniverseGenerator supports Rule-of-Five copy and move semantics",
          "[generator][MCUniverseGenerator][regression]")
{
  STATIC_REQUIRE(std::is_copy_constructible_v<pu::MCUniverseGenerator>);
  STATIC_REQUIRE(std::is_copy_assignable_v<pu::MCUniverseGenerator>);
  STATIC_REQUIRE(std::is_move_constructible_v<pu::MCUniverseGenerator>);
  STATIC_REQUIRE(std::is_move_assignable_v<pu::MCUniverseGenerator>);

  struct CountingMaxDistanceProvider : public pu::MaxDistanceProvider
  {
    int* cloneCount;
    double value;

    CountingMaxDistanceProvider(int* counter, const double val)
      : cloneCount(counter)
      , value(val)
    {
    }

    double getMaxDistance(const double /* N */,
                          const double /* cInfinity */) const override
    {
      return this->value;
    }

    [[nodiscard]] std::unique_ptr<pu::MaxDistanceProvider> clone()
      const override
    {
      ++(*this->cloneCount);
      return std::make_unique<CountingMaxDistanceProvider>(this->cloneCount,
                                                           this->value);
    }
  };

  int clones = 0;
  pu::MCUniverseGenerator orig(10., 10., 10.);
  orig.setSeed(7);
  orig.configMaxDistanceProvider(
    std::make_unique<CountingMaxDistanceProvider>(&clones, 5.0));
  Eigen::VectorXd positions(9);
  positions << 0., 5., 5., 4., 5., 5., 7., 5., 5.;
  orig.addCrosslinkersAt(positions, 10);
  orig.addStrands(11, 10);
  size_t strand = 0;
  for (const auto& [from, to, count] : { std::tuple{ 0, 1, 1 },
                                         std::tuple{ 1, 2, 5 },
                                         std::tuple{ 2, 0, 5 } }) {
    for (int i = 0; i < count; ++i, ++strand) {
      orig.linkStrandTo(strand, from);
      orig.linkStrandTo(strand, to);
    }
  }

  pu::MCUniverseGenerator copyCtor(orig);
  CHECK(clones == 1);
  copyCtor.useLinearMaxDistance(1.0);

  pu::MCUniverseGenerator copyAssign(20., 20., 20.);
  copyAssign = orig;
  CHECK(clones == 2);
  pu::MCUniverseGenerator& selfRef = copyAssign;
  copyAssign = selfRef;
  CHECK(clones == 2);

  pu::MCUniverseGenerator moveCtor(std::move(copyCtor));
  CHECK(clones == 2);

  pu::MCUniverseGenerator moveAssign(20., 20., 20.);
  moveAssign = std::move(copyAssign);
  CHECK(clones == 2);
  (void)moveCtor;

  moveAssign.relaxCrosslinks();
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
    moveAssign.getCrosslinkerUniverse();
  Eigen::Vector3d secondSection(cu.xlinkX[2] - cu.xlinkX[1],
                                cu.xlinkY[2] - cu.xlinkY[1],
                                cu.xlinkZ[2] - cu.xlinkZ[1]);
  moveAssign.getBox().handlePBC(secondSection);
  CHECK(secondSection.norm() == Catch::Approx(10. / 7.).margin(1e-4));
}

TEST_CASE("Random walks reject impossible parameters",
          "[topo][RandomWalker][regression]")
{
  const pe::Box box(10., 10., 10.);
  const Eigen::Vector3d origin = Eigen::Vector3d::Zero();
  const Eigen::Vector3d target = Eigen::Vector3d::Ones();
  std::mt19937 rng(1);
  CHECK_THROWS_AS(pu::doRandomWalkChain(5, 2., 1., rng), std::invalid_argument);
  CHECK_THROWS_AS(pu::doRandomWalkChain(-1, 1., 1., rng),
                  std::invalid_argument);
  CHECK_THROWS_AS(
    pu::doRandomWalkChainFromTo(box, origin, target, -1, 1., 1., rng),
    std::invalid_argument);
  CHECK_THROWS_AS(
    pu::doRandomWalkChainFromToMC(box, origin, target, 5, 2., 1., rng, 0),
    std::invalid_argument);
  CHECK_THROWS_AS(pu::doLinearWalkChainFromTo(box, origin, target, -1),
                  std::invalid_argument);
  // rounded parameters of a fixed step length are accepted
  CHECK_NOTHROW(pu::doRandomWalkChain(5, 1.542, 1.542 * 1.542 * 0.99, rng));
}

TEST_CASE("linkStrandToStrand skips strand ends without a partner in reach",
          "[generator][MCUniverseGenerator][regression]")
{
  Eigen::VectorXd positions(9);
  positions << 1., 1., 1., 3., 1., 1., 20., 20., 20.;
  const int seed = GENERATE(range(0, 20));
  pu::MCUniverseGenerator generator = generatorWithArms(positions, 0, 40.);
  generator.setSeed(seed);
  generator.useLinearMaxDistance(1.);
  CHECK(generator.linkStrandToStrand());
  CHECK_FALSE(generator.linkStrandToStrand());
}

TEST_CASE("Blue-noise spatial grid matches brute-force Mitchell sampling",
          "[generator][MCUniverseGenerator][Box]")
{
  const int caseIdx = GENERATE(0, 1, 2, 3);
  CAPTURE(caseIdx);
  pe::Box box(10.0, 10.0, 10.0);
  if (caseIdx == 1) {
    box = pe::Box(-4.0, 6.0, -3.0, 7.0, 2.0, 12.0);
  } else if (caseIdx == 2) {
    box = pe::Box(0.0, 10.0, 0.0, 9.5, 0.0, 11.0, 1.8, -1.1, 1.3);
  } else if (caseIdx == 3) {
    Eigen::Matrix3d cell;
    cell << 10.0, 1.5, -0.7, 0.4, 9.2, 1.1, -0.6, 0.3, 10.5;
    box = pe::Box::fromCellMatrix(cell, Eigen::Vector3d(-1.0, 2.0, -0.5));
  }

  constexpr int nSamples = 140;
  constexpr unsigned int seed = 4242U;

  pu::MCUniverseGenerator gen(box);
  gen.setSeed(seed);
  gen.addCrosslinkers(nSamples, 4, 2, pu::PositionDistribution::BLUE_NOISE);
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
    gen.getCrosslinkerUniverse();

  // Independent brute-force replay with identical RNG stream
  std::mt19937 rng(seed);
  const bool useBoxFractional =
    !box.isOrthogonal() || !box.getOrigin().isZero();
  std::uniform_real_distribution<double> unitDist(0.0, 1.0);
  std::uniform_real_distribution<double> distX(0.0, box.getLx());
  std::uniform_real_distribution<double> distY(0.0, box.getLy());
  std::uniform_real_distribution<double> distZ(0.0, box.getLz());
  auto drawSample = [&]() -> Eigen::Vector3d {
    if (useBoxFractional) {
      return box.fromFractional(
        Eigen::Vector3d(unitDist(rng), unitDist(rng), unitDist(rng)));
    }
    return Eigen::Vector3d(distX(rng), distY(rng), distZ(rng));
  };

  std::vector<Eigen::Vector3d> ref(static_cast<size_t>(nSamples));
  for (int i = 0; i < nSamples; ++i) {
    if (i == 0) {
      ref[0] = drawSample();
      continue;
    }
    const size_t numCandidates =
      std::min<size_t>(static_cast<size_t>(i) + 1, 500);
    std::vector<Eigen::Vector3d> candidates(numCandidates);
    for (size_t j = 0; j < numCandidates; ++j) {
      candidates[j] = drawSample();
    }
    double bestDistSq = -1.0;
    size_t bestIdx = 0;
    for (size_t j = 0; j < numCandidates; ++j) {
      double minDistSq = std::numeric_limits<double>::infinity();
      for (int k = 0; k < i; ++k) {
        Eigen::Vector3d diff = ref[static_cast<size_t>(k)] - candidates[j];
        box.handlePBC(diff);
        const double d2 = diff.squaredNorm();
        if (d2 < minDistSq) {
          minDistSq = d2;
        }
      }
      if (minDistSq > bestDistSq) {
        bestDistSq = minDistSq;
        bestIdx = j;
      }
    }
    ref[static_cast<size_t>(i)] = candidates[bestIdx];
  }

  double blueMinDistSq = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < static_cast<size_t>(nSamples); ++i) {
    const Eigen::Vector3d actual(cu.xlinkX[i], cu.xlinkY[i], cu.xlinkZ[i]);
    REQUIRE((actual - ref[i]).norm() < 1e-12);
    for (size_t k = i + 1; k < static_cast<size_t>(nSamples); ++k) {
      Eigen::Vector3d diff(cu.xlinkX[k] - cu.xlinkX[i],
                           cu.xlinkY[k] - cu.xlinkY[i],
                           cu.xlinkZ[k] - cu.xlinkZ[i]);
      box.handlePBC(diff);
      blueMinDistSq = std::min(blueMinDistSq, diff.squaredNorm());
    }
  }

  // Verify blue-noise achieves larger minimum pairwise spacing than white noise
  pu::MCUniverseGenerator whiteGen(box);
  whiteGen.setSeed(seed);
  whiteGen.addCrosslinkers(
    nSamples, 4, 2, pu::PositionDistribution::WHITE_NOISE);
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& whiteCu =
    whiteGen.getCrosslinkerUniverse();
  double whiteMinDistSq = std::numeric_limits<double>::infinity();
  for (size_t i = 0; i < static_cast<size_t>(nSamples); ++i) {
    for (size_t k = i + 1; k < static_cast<size_t>(nSamples); ++k) {
      Eigen::Vector3d diff(whiteCu.xlinkX[k] - whiteCu.xlinkX[i],
                           whiteCu.xlinkY[k] - whiteCu.xlinkY[i],
                           whiteCu.xlinkZ[k] - whiteCu.xlinkZ[i]);
      box.handlePBC(diff);
      whiteMinDistSq = std::min(whiteMinDistSq, diff.squaredNorm());
    }
  }
  CHECK(blueMinDistSq > whiteMinDistSq);
}

TEST_CASE("linkStrandsToSolubleFraction reaches target across edge cases",
          "[generator][MCUniverseGenerator][MEHPSimulator]")
{
  const double target = GENERATE(0.0, 0.2, 0.31, 0.5, 1.0);
  CAPTURE(target);
  pu::MCUniverseGenerator gen(10.0, 10.0, 10.0);
  gen.setSeed(12345);
  gen.setBeadDistance(0.965);
  gen.addCrosslinkers(40, 4, 2);
  gen.addStrands(80, 10, 1);
  gen.linkStrandsToSolubleFraction(target, 1.0);
  CHECK_NOTHROW(gen.validateInternalState());

  pylimer_tools::sim::mehp::MEHPSimulator sim =
    gen.getMEHPSimulator({}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
  (void)sim.run();
  const double actual = sim.getSolubleWeightFraction();
  if (target == 1.0) {
    CHECK(actual == Catch::Approx(1.0).margin(1e-12));
  } else if (target == 0.0) {
    CHECK(actual >= 0.0);
    CHECK(actual <= 1.0);
  } else {
    CHECK(actual <= target + 0.05);
  }
}

TEST_CASE("linkStrandsToSolubleFraction does not stop above the target",
          "[generator][MCUniverseGenerator][MEHPSimulator]")
{
  for (unsigned int seed = 1; seed <= 60; ++seed) {
    CAPTURE(seed);
    pu::MCUniverseGenerator gen(10.0, 10.0, 10.0);
    gen.setSeed(seed);
    gen.setBeadDistance(0.965);
    gen.addCrosslinkers(40, 4, 2);
    gen.addStrands(80, 10, 1);
    gen.linkStrandsToSolubleFraction(0.4, 1.0);

    pylimer_tools::sim::mehp::MEHPSimulator sim = gen.getMEHPSimulator(
      {}, pylimer_tools::sim::mehp::EntanglementMode::NONE);
    (void)sim.run();
    CHECK(sim.getSolubleWeightFraction() <= 0.4 + 1e-9);
  }
}

TEST_CASE("linkStrandsToSolubleFraction handles zero crosslinks and already "
          "below target",
          "[generator][MCUniverseGenerator][MEHPSimulator]")
{
  SECTION("Zero crosslinks")
  {
    pu::MCUniverseGenerator gen(10.0, 10.0, 10.0);
    gen.setSeed(7);
    gen.addStrands(10, 5, 1);
    CHECK_NOTHROW(gen.linkStrandsToSolubleFraction(0.5, 1.0));
    CHECK(gen.getCurrentStrandsConversion() == 0.0);
  }

  SECTION("Already below target")
  {
    pu::MCUniverseGenerator gen(10.0, 10.0, 10.0);
    gen.setSeed(12345);
    gen.setBeadDistance(0.965);
    gen.addCrosslinkers(40, 4, 2);
    gen.addStrands(80, 10, 1);
    gen.linkStrandsToSolubleFraction(0.2, 1.0);
    const double convBefore = gen.getCurrentCrosslinkerConversion();
    gen.linkStrandsToSolubleFraction(0.8, 1.0);
    CHECK(gen.getCurrentCrosslinkerConversion() ==
          Catch::Approx(convBefore).margin(1e-12));
  }
}

TEST_CASE("sampleExactGaussianChain preserves constraints and statistics",
          "[sim][MCSimulator]")
{
  std::mt19937 rng(9876);
  constexpr double targetB2 = 1.44;
  constexpr size_t nBeads = 25;
  constexpr size_t nChains = 4000;

  // Invalid variance throws
  Eigen::VectorXd dummy = Eigen::VectorXd::Zero(9);
  CHECK_THROWS_AS(pylimer_tools::sim::sampleExactGaussianChain(dummy, 0.0, rng),
                  std::invalid_argument);
  CHECK_THROWS_AS(
    pylimer_tools::sim::sampleExactGaussianChain(dummy, -1.0, rng),
    std::invalid_argument);
  CHECK_THROWS_AS(pylimer_tools::sim::sampleExactGaussianChain(
                    dummy, std::numeric_limits<double>::infinity(), rng),
                  std::invalid_argument);

  // (true, true): exact Brownian bridge preserves both endpoints
  Eigen::VectorXd bridge(3 * nBeads);
  bridge.setZero();
  const Eigen::Vector3d r0(1.2, -2.3, 0.7);
  const Eigen::Vector3d rM(4.5, 1.1, -3.2);
  bridge.segment<3>(0) = r0;
  bridge.segment<3>(3 * (nBeads - 1)) = rM;
  pylimer_tools::sim::sampleExactGaussianChain(
    bridge, targetB2, rng, true, true);
  CHECK((bridge.segment<3>(0) - r0).norm() == 0.0);
  CHECK((bridge.segment<3>(3 * (nBeads - 1)) - rM).norm() == 0.0);

  // (true, false): forward random walk preserves first bead & <b^2>, <R_ee^2>
  double sumB2 = 0.0;
  double sumRee2 = 0.0;
  Eigen::VectorXd chain(3 * nBeads);
  for (size_t c = 0; c < nChains; ++c) {
    chain.segment<3>(0) = r0;
    pylimer_tools::sim::sampleExactGaussianChain(
      chain, targetB2, rng, true, false);
    REQUIRE((chain.segment<3>(0) - r0).norm() == 0.0);
    for (size_t k = 1; k < nBeads; ++k) {
      sumB2 +=
        (chain.segment<3>(3 * k) - chain.segment<3>(3 * (k - 1))).squaredNorm();
    }
    sumRee2 +=
      (chain.segment<3>(3 * (nBeads - 1)) - chain.segment<3>(0)).squaredNorm();
  }
  CHECK_THAT(sumB2 / static_cast<double>(nChains * (nBeads - 1)),
             Catch::Matchers::WithinRel(targetB2, 0.02));
  CHECK_THAT(sumRee2 / static_cast<double>(nChains),
             Catch::Matchers::WithinRel(
               static_cast<double>(nBeads - 1) * targetB2, 0.05));

  // (false, true): backward random walk preserves last bead
  chain.segment<3>(3 * (nBeads - 1)) = rM;
  pylimer_tools::sim::sampleExactGaussianChain(
    chain, targetB2, rng, false, true);
  CHECK((chain.segment<3>(3 * (nBeads - 1)) - rM).norm() == 0.0);

  // (false, false): preserves center of mass
  chain.setLinSpaced(3 * nBeads, -1.0, 5.0);
  Eigen::Vector3d comBefore = Eigen::Vector3d::Zero();
  for (size_t k = 0; k < nBeads; ++k) {
    comBefore += chain.segment<3>(3 * k);
  }
  comBefore /= static_cast<double>(nBeads);
  pylimer_tools::sim::sampleExactGaussianChain(
    chain, targetB2, rng, false, false);
  Eigen::Vector3d comAfter = Eigen::Vector3d::Zero();
  for (size_t k = 0; k < nBeads; ++k) {
    comAfter += chain.segment<3>(3 * k);
  }
  comAfter /= static_cast<double>(nBeads);
  CHECK((comAfter - comBefore).norm() < 1e-12);
}

TEST_CASE("MCUniverseGenerator supports EXACT_GAUSSIAN equilibration mode",
          "[generator][MCUniverseGenerator][MCSimulator]")
{
  pu::MCUniverseGenerator gen(18.0, 18.0, 18.0);
  gen.setSeed(31415);
  gen.setMeanSquaredBeadDistance(1.2);
  gen.configChainEquilibrationMode(
    pylimer_tools::sim::ChainEquilibrationMode::EXACT_GAUSSIAN);
  REQUIRE(gen.getChainEquilibrationMode() ==
          pylimer_tools::sim::ChainEquilibrationMode::EXACT_GAUSSIAN);

  gen.addCrosslinkers(30, 4, 2);
  gen.addStrands(60, 20, 1);
  gen.addSolventChains(10, 15, 3);
  gen.linkStrandsToConversion(0.8);

  const pe::Universe universe = gen.getUniverse();
  const pu::BondLengthStats streamBondStats = gen.computeBondLengthStats();
  const pu::BondLengthStats univBondStats =
    pc::computeBondLengthStats(universe);
  CHECK(streamBondStats.nrOfBonds == univBondStats.nrOfBonds);
  CHECK(streamBondStats.meanBondLength ==
        Catch::Approx(univBondStats.meanBondLength).margin(1e-10));
  CHECK(streamBondStats.meanSquaredBondLength ==
        Catch::Approx(univBondStats.meanSquaredBondLength).margin(1e-10));

  const pu::EndToEndStats streamFreeRee =
    gen.computeEndToEndStats(pu::StrandCategory::FREE_CHAIN);
  const pu::EndToEndStats univFreeRee =
    pc::computeEndToEndStats(universe, 2, pu::StrandCategory::FREE_CHAIN);
  CHECK(streamFreeRee.nrOfStrands == univFreeRee.nrOfStrands);
  CHECK(streamFreeRee.nrOfStrands >= 10);

  // Copy preserves mode
  pu::MCUniverseGenerator copy(gen);
  CHECK(copy.getChainEquilibrationMode() ==
        pylimer_tools::sim::ChainEquilibrationMode::EXACT_GAUSSIAN);
}

TEST_CASE("Strands of a generated network have independent conformations",
          "[generator][MCUniverseGenerator][regression]")
{
  // a random number generator that is copied for each strand gives all strands
  // of equal length the same conformation, apart from their end-to-end vector
  constexpr int nrOfBeads = 50;
  using pylimer_tools::sim::ChainEquilibrationMode;
  const auto [mode, nrOfMCSteps] =
    GENERATE(table<ChainEquilibrationMode, size_t>(
      { { ChainEquilibrationMode::METROPOLIS_MC, 0 },
        { ChainEquilibrationMode::METROPOLIS_MC, 2000 },
        { ChainEquilibrationMode::EXACT_GAUSSIAN, 0 } }));
  CAPTURE(static_cast<int>(mode), nrOfMCSteps);

  pu::MCUniverseGenerator generator(30.0, 30.0, 30.0);
  generator.setSeed(20241014);
  generator.configChainEquilibrationMode(mode);
  generator.configNrOfMCSteps(nrOfMCSteps);
  generator.addCrosslinkers(40, 4, 2);
  generator.addStrands(80, nrOfBeads, 1);
  generator.addMonofunctionalStrands(20, nrOfBeads, 1);
  generator.addSolventChains(20, nrOfBeads, 3);
  // incomplete, to have bridging, dangling and free strands
  generator.linkStrandsToConversion(0.8);
  const pe::Universe universe = generator.getUniverse();

  // bond vectors of each strand, without the contribution of the end-to-end
  // vector, normalized such that their products are correlation coefficients
  const std::vector<pe::Molecule> strands = universe.getMolecules(2);
  REQUIRE(strands.size() == 80 + 20 + 20);
  std::vector<Eigen::Matrix3Xd> fluctuations;
  for (const pe::Molecule& strand : strands) {
    const std::vector<pe::Atom> beads = strand.getAtomsLinedUp(2);
    REQUIRE(beads.size() == nrOfBeads);
    Eigen::Matrix3Xd bonds(3, nrOfBeads - 1);
    for (int i = 0; i < nrOfBeads - 1; ++i) {
      bonds.col(i) = beads[i].vectorTo(beads[i + 1], universe.getBox());
    }
    const Eigen::Vector3d meanBond = bonds.rowwise().mean();
    bonds.colwise() -= meanBond;
    fluctuations.push_back(bonds.normalized());
  }

  double maxCorrelation = 0.;
  for (size_t i = 0; i < fluctuations.size(); ++i) {
    for (size_t j = 0; j < i; ++j) {
      maxCorrelation =
        std::max(maxCorrelation,
                 std::abs(fluctuations[i].cwiseProduct(fluctuations[j]).sum()));
    }
  }
  // the standard deviation for independent strands is 1 / sqrt(144) = 0.083
  CHECK(maxCorrelation < 0.5);
}

TEST_CASE("The number of beads may exceed the range of int",
          "[MCUniverseGenerator]")
{
  constexpr int maxInt = std::numeric_limits<int>::max();
  pu::MCUniverseGenerator generator(10., 10., 10.);
  // enough strands for std::reduce to add pairs of them (as int)
  generator.addStrands(9, maxInt);
  CHECK(generator.getCurrentNrOfAtoms() == 9 * static_cast<size_t>(maxInt));
}

TEST_CASE("Entanglements keep the periodic image of the strand contour",
          "[generator][MCUniverseGenerator][EntanglementDetector]"
          "[MEHPSimulator]")
{
  namespace mehp = pylimer_tools::sim::mehp;
  // strands of the size of the box, i.e., contours far off the straight line
  pu::MCUniverseGenerator generator(10.0, 11.0, 12.0);
  generator.setSeed(1234);
  generator.setMeanSquaredBeadDistance(1.0);
  generator.configNrOfMCSteps(0);
  generator.addCrosslinkers(
    24, 4, 2, pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  generator.addStrands(40, std::vector<int>(40, 99), 1);
  generator.addMonofunctionalStrands(5, std::vector<int>(5, 60), 4);
  generator.addStrands(5, std::vector<int>(5, 80), 3);
  generator.linkStrandsToConversion(0.88);

  const mehp::EntanglementMode mode = GENERATE(
    mehp::EntanglementMode::MERGED_LINKS, mehp::EntanglementMode::SPRING);
  // without a seed, the beads are those of the universe
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    entanglements = generator.sampleEntanglements(150, 1.5, 0.0, 100, 3.0);

  mehp::MEHPSimulator direct = generator.getMEHPSimulator(entanglements, mode);
  mehp::MEHPSimulator viaUniverse(
    generator.getUniverse(),
    entanglements.toAtomPairEntanglements(generator.getCrosslinkerUniverse()),
    2,
    mode);
  mehp::MEHPLinearSolverConfig config;
  config.residualReduction = 1e-12;
  direct.run(config);
  viaUniverse.run(config);
  const double expected = viaUniverse.getGammaFactors(1.0).sum();
  CHECK(expected > 0.0);
  CHECK_THAT(direct.getGammaFactors(1.0).sum(),
             Catch::Matchers::WithinRel(expected, 1e-6));

  // positions only: the image is guessed from the straight line
  pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    withoutContour = entanglements;
  withoutContour.contourVector1.resize(0);
  withoutContour.contourVector2.resize(0);
  CHECK_NOTHROW(
    generator.getMEHPSimulator(withoutContour, mode).validateNetwork());

  withoutContour.contourVector1.resize(3);
  CHECK_THROWS_AS(generator.getMEHPSimulator(withoutContour, mode),
                  std::invalid_argument);
}

TEST_CASE("Linear solver reaches equilibrium with the minimum-image convention",
          "[generator][MCUniverseGenerator][MEHPSimulator]")
{
  namespace mehp = pylimer_tools::sim::mehp;
  // many relaxed strands are longer than half the box
  pu::MCUniverseGenerator generator(8.0, 8.0, 8.0);
  generator.setSeed(GENERATE(1U, 2U, 3U));
  generator.setMeanSquaredBeadDistance(1.0);
  generator.addCrosslinkers(
    60, 3, 2, pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  generator.addStrands(90, std::vector<int>(90, 99), 1);
  generator.linkStrandsToConversion(0.9);

  mehp::MEHPSimulator simulator(
    generator.getUniverse(), {}, 2, mehp::EntanglementMode::MERGED_LINKS);
  simulator.configAssumeBoxLargeEnough(true);
  const double initialEnergy = simulator.getEnergy();
  const double initialResidual = simulator.getResidualNorm();

  mehp::MEHPLinearSolverConfig config;
  config.solver = GENERATE(mehp::SLESolver::DEFAULT,
                           mehp::SLESolver::SIMPLICIAL_LDLT,
                           mehp::SLESolver::AMG_PCG);
  config.simplificationMode =
    GENERATE(mehp::StructureSimplificationMode::NO_SIMPLIFICATION,
             mehp::StructureSimplificationMode::INACTIVE_THEN_X2F);
  const mehp::MEHPSolveResult result = simulator.run(config);

  CHECK(result.exitReason == mehp::ExitReason::X_TOLERANCE);
  CHECK(result.residual < 1e-6 * initialResidual);
  CHECK(simulator.getEnergy() < initialEnergy);
}

TEST_CASE("Updating the periodic images respects the iteration limit",
          "[generator][MCUniverseGenerator][MEHPSimulator]")
{
  namespace mehp = pylimer_tools::sim::mehp;
  pu::MCUniverseGenerator generator(8.0, 8.0, 8.0);
  generator.setSeed(1U);
  generator.setMeanSquaredBeadDistance(1.0);
  generator.addCrosslinkers(
    60, 3, 2, pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  generator.addStrands(90, std::vector<int>(90, 99), 1);
  generator.linkStrandsToConversion(0.9);

  mehp::MEHPSimulator simulator(
    generator.getUniverse(), {}, 2, mehp::EntanglementMode::MERGED_LINKS);
  simulator.configAssumeBoxLargeEnough(true);
  mehp::MEHPLinearSolverConfig config;
  config.solver = mehp::SLESolver::CONJUGATE_GRADIENT;
  config.cgFallbackMaxIterations = 0;
  config.residualReduction = 1e-12;
  config.maxIterations = 2;
  config.nonConvergenceBehaviour = mehp::NonConvergenceBehaviour::RETURN;
  const mehp::MEHPSolveResult result = simulator.run(config);
  CHECK(result.exitReason == mehp::ExitReason::MAX_STEPS);
  CHECK(result.nrOfIterations <= 3);
}

namespace {
void
checkForceEvaluationThreadIndependence(const int nrOfCrosslinks,
                                       const double boxLength)
{
  namespace mehp = pylimer_tools::sim::mehp;
  pu::MCUniverseGenerator generator(boxLength, boxLength, boxLength);
  generator.setSeed(1U);
  generator.setMeanSquaredBeadDistance(1.0);
  // without it, linking dominates the run time
  generator.useZScoreMaxDistance(3.);
  generator.addCrosslinkers(
    nrOfCrosslinks,
    4,
    2,
    pylimer_tools::utils::PositionDistribution::WHITE_NOISE);
  const int nrOfStrands = 2 * nrOfCrosslinks;
  generator.addStrands(nrOfStrands, 9, 1);
  generator.linkStrandsToConversion(0.95);
  const mehp::MEHPNetwork net = generator.getMEHPNetwork();
  REQUIRE(net.nrOfSprings > 8192);
  const Eigen::VectorXd u =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u);
  const mehp::HookeanForceEvaluator evaluator(1.0);

  // reference: summed spring by spring
  Eigen::VectorXd expected = Eigen::VectorXd::Zero(u.size());
  for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
       ++s) {
    const Eigen::Vector3d force =
      springVectors.segment<3>(3 * s) / net.springContourLength[s];
    expected.segment<3>(3 * net.springIndexA[s]) -= force;
    expected.segment<3>(3 * net.springIndexB[s]) += force;
  }

  Eigen::VectorXd gradient(u.size());
  // twice, since scratch memory is reused
  for (int repetition = 0; repetition < 2; ++repetition) {
    (void)evaluator.evaluateNetworkEnergyAndGradient(
      net, springVectors, false, gradient.data());
    CHECK((gradient - expected).cwiseAbs().maxCoeff() < 1e-10);
  }

  // nested regions only get a single thread each
  double maxError = 0.0;
#ifdef OPENMP_FOUND
#pragma omp parallel num_threads(2) reduction(max : maxError)
#endif
  {
    Eigen::VectorXd nested(u.size());
    for (int repetition = 0; repetition < 2; ++repetition) {
      (void)evaluator.evaluateNetworkEnergyAndGradient(
        net, springVectors, false, nested.data());
      maxError = std::max(maxError, (nested - expected).cwiseAbs().maxCoeff());
    }
  }
  CHECK(maxError < 1e-10);
}
} // namespace

TEST_CASE("Force evaluation does not depend on the available threads",
          "[MCUniverseGenerator][MEHPForceEvaluator]")
{
  // just enough springs for the parallel code path
  checkForceEvaluationThreadIndependence(5000, 40.0);
}

TEST_CASE("Force evaluation of a large network does not depend on the "
          "available threads",
          "[MCUniverseGenerator][MEHPForceEvaluator][long]")
{
  checkForceEvaluationThreadIndependence(50000, 86.0);
}

TEST_CASE("setSeed makes entanglement sampling reproducible and keeps strand "
          "positions matching getUniverse",
          "[generator][MCUniverseGenerator][EntanglementDetector][regression]")
{
  auto buildGenerator = [](const unsigned int seed) {
    pu::MCUniverseGenerator gen(20.0, 20.0, 20.0);
    gen.setSeed(seed);
    gen.setMeanSquaredBeadDistance(1.0);
    gen.configNrOfMCSteps(0);
    gen.addCrosslinkers(20, 4, 2);
    gen.addStrands(40, 20, 1);
    gen.linkStrandsToConversion(0.9);
    return gen;
  };

  const pu::MCUniverseGenerator genA = buildGenerator(4242U);
  const pu::MCUniverseGenerator genB = buildGenerator(4242U);

  const pt::entanglement_detection::StrandPairEntanglements entsA =
    genA.sampleEntanglements(30, 3.0, 0.0, 1, 3.0);
  const pt::entanglement_detection::StrandPairEntanglements entsB =
    genB.sampleEntanglements(30, 3.0, 0.0, 1, 3.0);

  REQUIRE(entsA.size() >= 1);
  REQUIRE(entsA.size() == entsB.size());
  CHECK(entsA.strandIdx1 == entsB.strandIdx1);
  CHECK(entsA.strandIdx2 == entsB.strandIdx2);
  CHECK(entsA.beadIdx1 == entsB.beadIdx1);
  CHECK(entsA.beadIdx2 == entsB.beadIdx2);
  CHECK(entsA.position1.isApprox(entsB.position1, 1e-12));
  CHECK(entsA.position2.isApprox(entsB.position2, 1e-12));

  // Verify getMEHPSimulator(nrOfEntanglements, ...) also matches
  const pylimer_tools::sim::mehp::MEHPSimulator simA =
    genA.getMEHPSimulator(30, 3.0, 0.0, 1, 3.0);
  const pylimer_tools::sim::mehp::MEHPSimulator simB =
    genB.getMEHPSimulator(30, 3.0, 0.0, 1, 3.0);
  CHECK(simA.getNrOfSprings() == simB.getNrOfSprings());
  CHECK(simA.getNrOfNodes() == simB.getNrOfNodes());

  // Both empty seed and explicit non-empty seed must keep strandSeeds and
  // match getUniverse() bead coordinates
  const pe::Universe univ = genA.getUniverse();
  const pe::Box box = genA.getBox();
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu =
    genA.getCrosslinkerUniverse();
  std::vector<pe::AtomId> strandStartId(cu.beadsInStrand.size(), 0);
  pe::AtomId nextId = static_cast<pe::AtomId>(cu.xlinkTypes.size()) + 1;
  for (size_t s = 0; s < cu.beadsInStrand.size(); ++s) {
    strandStartId[s] = nextId;
    nextId += static_cast<pe::AtomId>(cu.beadsInStrand[s]);
  }

  const pt::entanglement_detection::StrandPairEntanglements entsExplicitSeed =
    genA.sampleEntanglements(20, 3.0, 0.0, 1, 3.0, "explicit_seed_77");
  REQUIRE(entsExplicitSeed.size() >= 1);
  for (const pt::entanglement_detection::StrandPairEntanglements* ents :
       { &entsA, &entsExplicitSeed }) {
    for (size_t e = 0; e < ents->size(); ++e) {
      const Eigen::Index eIdx = static_cast<Eigen::Index>(e);
      const pe::AtomId id1 = strandStartId[ents->strandIdx1[e]] +
                             static_cast<pe::AtomId>(ents->beadIdx1[e]);
      const pe::AtomId id2 = strandStartId[ents->strandIdx2[e]] +
                             static_cast<pe::AtomId>(ents->beadIdx2[e]);
      Eigen::Vector3d d1 = univ.getAtom(id1).getUnwrappedCoordinates(box) -
                           ents->position1.segment<3>(3 * eIdx);
      box.handlePBC(d1);
      CHECK(d1.norm() < 1e-10);
      Eigen::Vector3d d2 = univ.getAtom(id2).getUnwrappedCoordinates(box) -
                           ents->position2.segment<3>(3 * eIdx);
      box.handlePBC(d2);
      CHECK(d2.norm() < 1e-10);
    }
  }
}

TEST_CASE("ZScoreMaxDistanceProvider scales by sqrt(cInfinity) and "
          "linkStrandsToConversion propagates cInfinity",
          "[generator][MCUniverseGenerator][regression]")
{
  const pu::ZScoreMaxDistanceProvider provider(3.0, 2.0);
  CHECK_THAT(provider.getMaxDistance(8.0, 1.0),
             Catch::Matchers::WithinRel(3.0 * std::sqrt(16.0), 1e-12));
  CHECK_THAT(
    provider.getMaxDistance(8.0, 9.0),
    Catch::Matchers::WithinRel(3.0 * provider.getMaxDistance(8.0, 1.0), 1e-12));
  CHECK_THROWS_AS(provider.getMaxDistance(8.0, 0.0), std::invalid_argument);
  CHECK_THROWS_AS(provider.getMaxDistance(8.0, -1.0), std::invalid_argument);
  CHECK_THROWS_AS(
    provider.getMaxDistance(8.0, std::numeric_limits<double>::quiet_NaN()),
    std::invalid_argument);
  CHECK_THROWS_AS(
    provider.getMaxDistance(8.0, std::numeric_limits<double>::infinity()),
    std::invalid_argument);

  const double b2 = 1.0;
  const double cInfinity = 9.0;
  pu::MCUniverseGenerator genA(40.0, 40.0, 40.0);
  genA.setSeed(99U);
  genA.setMeanSquaredBeadDistance(b2);
  genA.useZScoreMaxDistance(3.0, b2);
  genA.addCrosslinkers(30, 4, 2);
  genA.addStrands(60, 10, 1);
  genA.linkStrandsToConversion(0.85, cInfinity);

  pu::MCUniverseGenerator genB(40.0, 40.0, 40.0);
  genB.setSeed(99U);
  genB.setMeanSquaredBeadDistance(b2);
  // LinearMaxDistanceProvider ignores cInfinity; match
  // ZScoreMaxDistanceProvider(3.0, b2) evaluated at N = 10 + 1 = 11 bonds and
  // cInfinity = 9.0.
  genB.useLinearMaxDistance(3.0 * std::sqrt(cInfinity * b2 / 11.0));
  genB.addCrosslinkers(30, 4, 2);
  genB.addStrands(60, 10, 1);
  genB.linkStrandsToConversion(0.85, cInfinity);

  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cuA =
    genA.getCrosslinkerUniverse();
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cuB =
    genB.getCrosslinkerUniverse();
  CHECK(cuA.strandFrom == cuB.strandFrom);
  CHECK(cuA.strandTo == cuB.strandTo);

  CHECK_THROWS_AS(genA.linkStrandsToConversion(0.9, 0.0),
                  std::invalid_argument);
  CHECK_THROWS_AS(
    genA.linkStrandsToConversion(0.9, std::numeric_limits<double>::quiet_NaN()),
    std::invalid_argument);
  CHECK_THROWS_AS(genA.linkStrandsToSolubleFraction(0.5, -2.0),
                  std::invalid_argument);
}

TEST_CASE("linkStrandsToConversion reaches target conversion when r < 1 with "
          "loops disabled",
          "[generator][MCUniverseGenerator][regression]")
{
  pu::MCUniverseGenerator gen(30.0, 30.0, 30.0);
  gen.setSeed(7U);
  gen.configPrimaryLoopProbability(0.0);
  gen.configSecondaryLoopProbability(0.0);
  // 10 crosslinkers * 4 = 40 sites, 40 strands * 2 = 80 ends (r = 0.5)
  gen.addCrosslinkers(10, 4, 2);
  gen.addStrands(40, 10, 1);
  gen.linkStrandsToConversion(1.0);
  CHECK(gen.getCurrentNrOfAvailableCrosslinkSites() == 0);
  CHECK_THAT(gen.getCurrentCrosslinkerConversion(),
             Catch::Matchers::WithinAbs(1.0, 1e-12));
}

TEST_CASE("findAppropriateLink avoids exponential underflow for distant pairs",
          "[generator][MCUniverseGenerator][regression]")
{
  pu::MCUniverseGenerator gen(200.0, 200.0, 200.0);
  gen.setSeed(1U);
  gen.setMeanSquaredBeadDistance(1.0);
  Eigen::VectorXd coords(6);
  coords << 0.0, 0.0, 0.0, 100.0, 0.0, 0.0;
  gen.addCrosslinkersAt(coords, 4, 2);
  gen.addStrands(1, 1, 1);
  gen.linkStrandTo(0, 0);
  // distSq = 10000, desiredR02 = 2 -> -3 * 10000 / 4 = -7500 (underflows exp)
  CHECK_NOTHROW(gen.linkStrand(0, 1.0));
  CHECK(gen.getCrosslinkerUniverse().strandTo[0] >= 0);
}

TEST_CASE("add* methods reject invalid chain lengths without mutating state",
          "[generator][MCUniverseGenerator][validation]")
{
  pu::MCUniverseGenerator gen(20.0, 20.0, 20.0);
  gen.setSeed(1U);
  gen.addCrosslinkers(4, 4, 2);
  gen.addStrands(2, 5, 1);
  const size_t atomsBefore = gen.getCurrentNrOfAtoms();
  const size_t bondsBefore = gen.getCurrentNrOfBonds();
  const size_t strandsBefore = gen.getCrosslinkerUniverse().strandFrom.size();
  const size_t xlinksBefore = gen.getCrosslinkerUniverse().xlinkTypes.size();

  auto checkUnchanged = [&]() {
    CHECK(gen.getCurrentNrOfAtoms() == atomsBefore);
    CHECK(gen.getCurrentNrOfBonds() == bondsBefore);
    CHECK(gen.getCrosslinkerUniverse().strandFrom.size() == strandsBefore);
    CHECK(gen.getCrosslinkerUniverse().xlinkTypes.size() == xlinksBefore);
    CHECK_NOTHROW(gen.validateInternalState());
  };

  CHECK_THROWS_AS(gen.addCrosslinkers(-1), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addSolventChains(-1, 5), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addSolventChains(0, -1), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addSolventChains(2, 0), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addSolventChains(2, -3), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addMonofunctionalStrands(2, 0), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addMonofunctionalStrands(2, -1), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addMonofunctionalStrands(2, std::vector<int>{ 5, 0 }),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addMonofunctionalStrands(2, std::vector<int>{ 5, -2 }),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addStrands(2, -1), std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addStrands(2, std::vector<int>{ 5, -1 }),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addCrosslinkStrands(0, std::vector<int>{}),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addCrosslinkStrands(2, std::vector<int>{ 5, -1 }),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(
    gen.addRandomlyFunctionalizedStrands(2, std::vector<int>{ 5, 0 }, 0.5),
    std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(
    gen.addRandomlyFunctionalizedStrands(2, std::vector<int>{ 5, -3 }, 0.5),
    std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(
    gen.addRegularlySpacedFunctionalizedStrands(2, std::vector<int>{ 5, 0 }, 2),
    std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addRegularlySpacedFunctionalizedStrands(
                    2, std::vector<int>{ 5, -1 }, 2),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addFunctionalizedStrandsImpl(
                    2,
                    std::vector<int>{ 5, 0 },
                    [](int, int, int) { return std::pair{ false, 0 }; },
                    4,
                    2,
                    1,
                    pu::PositionDistribution::WHITE_NOISE),
                  std::invalid_argument);
  checkUnchanged();
  CHECK_THROWS_AS(gen.addFunctionalizedStrandsImpl(
                    2,
                    std::vector<int>{ 5, -2 },
                    [](int, int, int) { return std::pair{ false, 0 }; },
                    4,
                    2,
                    1,
                    pu::PositionDistribution::WHITE_NOISE),
                  std::invalid_argument);
  checkUnchanged();

  // Valid zero-count calls with non-negative lengths remain allowed
  CHECK_NOTHROW(gen.addCrosslinkers(0));
  CHECK_NOTHROW(gen.addSolventChains(0, 0));
  CHECK_NOTHROW(gen.addMonofunctionalStrands(0, 0));
  checkUnchanged();
}

TEST_CASE("removeSolubleFraction leaves state intact on failure",
          "[generator][MCUniverseGenerator][regression]")
{
  pu::MCUniverseGenerator gen(30.0, 30.0, 30.0);
  gen.setSeed(123U);
  gen.addCrosslinkers(4, 4, 2);
  // Only unconnected strands and solvent chains -> no active nodes
  gen.addStrands(2, 10, 1);
  gen.addSolventChains(3, 8, 3);
  gen.linkStrandTo(0, 0);
  gen.linkStrandTo(0, 1); // local non-percolating bridge

  const size_t atomsBefore = gen.getCurrentNrOfAtoms();
  const size_t bondsBefore = gen.getCurrentNrOfBonds();
  const size_t strandsBefore = gen.getCrosslinkerUniverse().strandFrom.size();
  const size_t xlinksBefore = gen.getCrosslinkerUniverse().xlinkTypes.size();

  CHECK_THROWS_AS(gen.removeSolubleFraction(true), std::runtime_error);
  CHECK(gen.getCurrentNrOfAtoms() == atomsBefore);
  CHECK(gen.getCurrentNrOfBonds() == bondsBefore);
  CHECK(gen.getCrosslinkerUniverse().strandFrom.size() == strandsBefore);
  CHECK(gen.getCrosslinkerUniverse().xlinkTypes.size() == xlinksBefore);
  CHECK_NOTHROW(gen.validateInternalState());
}

TEST_CASE("Linking warns when simulation box is small relative to R_rms",
          "[generator][MCUniverseGenerator]")
{
  struct CerrCapture
  {
    std::ostringstream buffer;
    std::streambuf* original;
    CerrCapture()
      : original(std::cerr.rdbuf(buffer.rdbuf()))
    {
    }
    ~CerrCapture() { std::cerr.rdbuf(original); }
  };

  {
    pu::MCUniverseGenerator smallBoxGen(5.0, 5.0, 5.0);
    smallBoxGen.setSeed(1U);
    smallBoxGen.setMeanSquaredBeadDistance(1.0);
    smallBoxGen.addCrosslinkers(4, 4, 2);
    smallBoxGen.addStrands(4, 99, 1); // R_rms = 10, 3 * R_rms = 30 > 5

    CerrCapture capture;
    smallBoxGen.linkStrandsToConversion(0.5);
    CHECK(capture.buffer.str().find(
            "WARNING: Simulation box minimum thickness") != std::string::npos);
  }

  {
    pu::MCUniverseGenerator largeBoxGen(40.0, 40.0, 40.0);
    largeBoxGen.setSeed(1U);
    largeBoxGen.setMeanSquaredBeadDistance(1.0);
    largeBoxGen.addCrosslinkers(4, 4, 2);
    largeBoxGen.addStrands(4, 99, 1); // R_rms = 10, 3 * R_rms = 30 <= 40

    CerrCapture capture;
    largeBoxGen.linkStrandsToConversion(0.5);
    CHECK(capture.buffer.str().find(
            "WARNING: Simulation box minimum thickness") == std::string::npos);
  }
}
