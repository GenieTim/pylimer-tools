#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPForceEvaluator.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPLinearSystemSolver.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPNetwork.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPNonlinearOptimizationSolver.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSimulator.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSlipLinkRelaxationSolver.h"
#include "../../src/pylimer_tools_cpp/topo/EntanglementDetector.h"
#include "../../src/pylimer_tools_cpp/utils/ExtraEigenTypes.h"
#include "../../src/pylimer_tools_cpp/utils/MCUniverseGenerator.h"
#ifdef USE_METAL
#include "../../src/pylimer_tools_cpp/sim/MetalForceBalanceSolver.h"
#include "MetalForceBalanceBenchmarks.h"
#endif
#include "mehp_helpers.h"
#include <algorithm>
#include <atomic>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_range_equals.hpp>
#include <catch2/matchers/catch_matchers_vector.hpp>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <numeric>
#include <random>
#include <ranges>
#include <stdexcept>
#include <thread>
#include <vector>

#include <unistd.h>

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;
namespace pcm = pylimer_tools::sim::mehp;
using pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode;

#ifndef PYLIMER_TEST_FIXTURES_DIR
#define PYLIMER_TEST_FIXTURES_DIR "../pylimer_tools/tests/fixtures"
#endif

static std::vector<long int>
getAtomIdsOfActiveNodes(const pcm::MEHPSimulator& sim)
{
  const pcm::MEHPNetwork& net = sim.getNetwork();
  std::vector<long int> atomIds;
  for (const int linkIdx : sim.getIndicesOfActiveNodes()) {
    const Eigen::Index idx = static_cast<Eigen::Index>(linkIdx);
    if (!net.linkIsEntanglement[idx]) {
      atomIds.push_back(net.oldAtomIds[idx]);
    }
  }
  return atomIds;
}

static size_t
countActiveStrandsInDir(const pcm::MEHPSimulator& sim, const pe::Axis dir)
{
  return static_cast<size_t>(
    sim.getNetwork()
      .findActiveStrandsInDir(
        sim.getCurrentDisplacements(), dir, 1e-3, sim.getIs2D())
      .count());
}

static Eigen::ArrayXi
countActiveSpringsConnected(const pcm::MEHPSimulator& sim)
{
  const pcm::MEHPNetwork& net = sim.getNetwork();
  const Eigen::ArrayXb active =
    net.findActiveSprings(sim.getCurrentDisplacements(), 1e-3, sim.getIs2D());
  Eigen::ArrayXi counts =
    Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(net.nrOfLinks));
  for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
       ++s) {
    if (active[s]) {
      counts[net.springIndexA[s]] += 1;
      counts[net.springIndexB[s]] += 1;
    }
  }
  return counts;
}

static Eigen::ArrayXi
countActiveStrandsConnected(const pcm::MEHPSimulator& sim)
{
  const pcm::MEHPNetwork& net = sim.getNetwork();
  const Eigen::ArrayXb activeStrands =
    net.findActiveStrands(sim.getCurrentDisplacements(), 1e-3, sim.getIs2D());
  Eigen::ArrayXi counts =
    Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(net.nrOfLinks));
  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    if (activeStrands[static_cast<Eigen::Index>(s)]) {
      counts[static_cast<Eigen::Index>(net.linkIndicesOfStrand[s].front())] +=
        1;
      counts[static_cast<Eigen::Index>(net.linkIndicesOfStrand[s].back())] += 1;
    }
  }
  return counts;
}

TEST_CASE("MEHP Force Balance2 runs", "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHP Force Balance2 runs\"" << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  SECTION("MEHP Force Balance2 3D case")
  {
    std::string largeInputFile =
      suspectedPath +
      "/structure/xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out";
    REQUIRE(std::filesystem::exists(largeInputFile));
    std::cout << "Reading file " << largeInputFile << std::endl;
    universeSeq.initializeFromDataSequence({ { largeInputFile } });
    pe::Universe universe2 = universeSeq.atIndex(0);
    std::cout << "Read file " << largeInputFile << std::endl;

    double nrOfChains = 1.e4;
    CHECK(static_cast<double>(universe2.getMolecules(2).size()) ==
          Catch::Approx(nrOfChains));
    pcm::MEHPSimulator forceBalancer2 =
      pcm::MEHPSimulator(universe2, {}, 2, pcm::EntanglementMode::MERGED_LINKS);
    size_t nStrandsFb = forceBalancer2.getNrOfStrands();
    CHECK(nStrandsFb <= nrOfChains);
    size_t nSpringsFb = forceBalancer2.getNrOfSprings();
    CHECK(nSpringsFb <= nrOfChains);

    Eigen::Matrix3d stressTensor1 = forceBalancer2.getStressTensor();
    std::vector<size_t> allLinks(forceBalancer2.getNrOfLinks());
    std::iota(allLinks.begin(), allLinks.end(), 0);
    Eigen::Matrix3d stressTensor2 =
      forceBalancer2.getNetwork().evaluateStressTensorForLinks(
        allLinks, forceBalancer2.getCurrentDisplacements(), 1.0, false, -1.0);
    for (Eigen::Index i = 0; i < 3; ++i) {
      for (Eigen::Index j = 0; j < 3; ++j) {
        CHECK(stressTensor1(i, j) == Catch::Approx(stressTensor2(i, j)));
      }
    }

    SECTION("Actual balance results in correct phantom results")
    {
      std::cout << "Doing phantom force balance" << std::endl;
      pcm::MEHPSimulator forceRelaxer =
        pcm::MEHPSimulator(universe2,
                           {},
                           2,
                           pcm::EntanglementMode::NONE,
                           nullptr,
                           false,
                           false, // merge 2-functional crosslinkers, as above
                           false,
                           false);

      CHECK(forceBalancer2.getExitReason() == pcm::ExitReason::UNSET);
      CHECK(forceBalancer2.getNrOfIterations() == 0);
      CHECK(forceBalancer2.getVolume() == Catch::Approx(universe2.getVolume()));
      CHECK(forceBalancer2.getVolume() ==
            Catch::Approx(97.383096 * 97.383096 * 97.383096));
      // initial system values
      CHECK_THAT(forceBalancer2.getPressure(),
                 Catch::Matchers::WithinRel(forceRelaxer.getPressure(), 3e-2));
      CHECK_THAT(forceBalancer2.getPressure(),
                 Catch::Matchers::WithinRel(0.0059272164, 3e-2));

      // run force relaxation
      pcm::MEHPLinearSolverConfig linCfg;
      linCfg.residualReduction = 1e-12; // the residual is checked absolutely
      CHECK_NOTHROW(forceBalancer2.run(linCfg));
      CHECK_NOTHROW(forceBalancer2.validateNetwork());
      CHECK(forceBalancer2.getNrOfStrands() == nStrandsFb);
      CHECK(forceBalancer2.getNrOfSprings() == nSpringsFb);
      CHECK(forceBalancer2.getNrOfIterations() > 1);
      CHECK(forceBalancer2.getResidual() < 1e-5);
      CHECK(forceBalancer2.getExitReason() == pcm::ExitReason::X_TOLERANCE);

      // conversion factors
      double kb = 1.381e-23; // Boltzmann, J/K
      double T = 300.;       // Temperature, K
      double sigmaToNm = 0.616;
      double sigmaToM = sigmaToNm * 1.e-9;
      double slope = 0.00393 / (sigmaToNm * sigmaToNm); // sigma^2/(g/mol)
      double beadMass = 161.;                           // g/mol
      double Nb = 80.; // nr of beads per strand
      double conversionFactor =
        (forceBalancer2.getNetwork().springContourLength.sum() / nrOfChains /
         Nb) *
        3. * kb * T / (slope * beadMass); // J/sigma^2
      CHECK_THAT(conversionFactor / (sigmaToM * sigmaToM * 79.),
                 Catch::Matchers::WithinRel(0.000245, 1e-3));
      double nu =
        nrOfChains / (forceBalancer2.getVolume() * sigmaToM * sigmaToM *
                      sigmaToM); // chain number density, m^-3
      CHECK(nu == Catch::Approx(4.63241e25));

      // final values
      CHECK(forceBalancer2.getPressure() ==
            Catch::Approx(0.153806 / 79.)); // LJ Units [?]
      CHECK_THAT(forceBalancer2.getPressure() * conversionFactor /
                   (sigmaToM * sigmaToM * sigmaToM),
                 Catch::Matchers::WithinRel(
                   61172.8878, 1e-3)); // shear modulus from the pressure, MPa
      double b02 = slope * beadMass;
      CHECK(forceBalancer2.getGammaFactor(1.) ==
            Catch::Approx(forceBalancer2.getGammaFactors(1.).mean()));
      CHECK(forceBalancer2.getGammaFactors(b02).mean() ==
            Catch::Approx(
              (forceBalancer2.getGammaFactorsInDir(pe::Axis::X, b02).mean() +
               forceBalancer2.getGammaFactorsInDir(pe::Axis::Y, b02).mean() +
               forceBalancer2.getGammaFactorsInDir(pe::Axis::Z, b02).mean())));
      CHECK(forceBalancer2.getGammaFactor(b02) ==
            Catch::Approx(forceBalancer2.getGammaFactors(b02).mean()));
      CHECK_THAT(
        forceBalancer2.getGammaFactors(b02).sum() / nrOfChains * kb * T * nu,
        Catch::Matchers::WithinRel(61308.3, 0.03)); // ANT shear modulus, Pa
      CHECK_THAT(
        forceBalancer2.getGammaFactor(b02, static_cast<int>(nrOfChains)),
        Catch::Matchers::WithinRel(
          forceBalancer2.getGammaFactor(b02, static_cast<int>(nrOfChains)),
          0.03));
      CHECK_THAT(
        forceBalancer2.getGammaFactor(b02, static_cast<int>(nrOfChains)),
        Catch::Matchers::WithinRel(
          0.319446, 0.03)); // "correct" gamma factor, see Mathematica script
      CHECK(forceBalancer2.getExitReason() == pcm::ExitReason::X_TOLERANCE);
      CHECK(forceBalancer2.getNrOfActiveNodes() > 1);
      CHECK(forceBalancer2.getNrOfActiveStrands() > 1);
      CHECK(forceBalancer2.getNrOfActiveStrands() <=
            (countActiveStrandsInDir(forceBalancer2, pe::Axis::X) +
             countActiveStrandsInDir(forceBalancer2, pe::Axis::Y) +
             countActiveStrandsInDir(forceBalancer2, pe::Axis::Z)));
      CHECK(forceBalancer2.getNetwork()
              .evaluateStrandLengths(forceBalancer2.getCurrentDisplacements(),
                                     forceBalancer2.getIs2D())
              .mean() > 1.0);
      CHECK(forceBalancer2.getEffectiveFunctionalityOfAtoms().size() ==
            forceBalancer2.getNrOfNodes());
    }
  }

  SECTION("MEHP Force Balance2 2D case")
  {
    CHECK(std::filesystem::exists(suspectedPath));
    universeSeq.initializeFromDataSequence(
      { { suspectedPath +
          "/structure/equil_phantom_hexa_lattice_60x60_25_bx_sqrtNbsqrt0."
          "333_2d_t_7500001.structure.out" } });
    CHECK(universeSeq.getLength() == 1);
    pe::Universe universe = universeSeq.atIndex(0);
    pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, true);
    CHECK(forceBalancer.getExitReason() == pcm::ExitReason::UNSET);
    CHECK(forceBalancer.getNrOfIterations() == 0);
    CHECK(forceBalancer.getVolume() == Catch::Approx(universe.getVolume()));
    forceBalancer.run(pcm::MEHPLinearSolverConfig{});
    CHECK(forceBalancer.getNrOfNodes() < universe.getNrOfAtoms());
    CHECK(forceBalancer.getNrOfIterations() >= 1);
    CHECK(universe.getAtomsOfType(2).size() == 7200);
    CHECK_NOTHROW(forceBalancer.validateNetwork());
    CHECK(forceBalancer.getGammaFactor(
            1., static_cast<int>(forceBalancer.getNrOfStrands())) ==
          Catch::Approx(1. / 3.).epsilon(0.001));
    Eigen::Matrix3d stressTensor = forceBalancer.getStressTensor();
    CHECK(forceBalancer.getPressure() ==
          Catch::Approx(
            (stressTensor(0, 0) + stressTensor(1, 1) + stressTensor(2, 2)) / 3.)
            .epsilon(0.02));
    CHECK_NOTHROW(forceBalancer.validateNetwork());
    CHECK(forceBalancer.getNrOfActiveNodes() > 1);
    CHECK(forceBalancer.getNrOfActiveStrands() > 1);
    CHECK(forceBalancer.getNetwork()
            .evaluateStrandLengths(forceBalancer.getCurrentDisplacements(),
                                   forceBalancer.getIs2D())
            .mean() > 1.0);
    CHECK(forceBalancer.getEffectiveFunctionalityOfAtoms().size() ==
          forceBalancer.getNrOfNodes());

    pe::Universe universe3 = forceBalancer.getCrosslinkerVerse();
    CHECK(universe3.getNrOfAtoms() == forceBalancer.getNrOfNodes());
    CHECK(universe3.getNrOfBonds() == forceBalancer.getNrOfStrands());
    CHECK(universe3.getAtomsOfType(2).size() == universe3.getNrOfAtoms());
  }
}

TEST_CASE(
  "MEHP Force Balance2 can randomly add entanglements ignoring crosslinkers",
  "[analysis][MEHPSimulator]")
{
  std::cout << "Running test \"MEHP Force Balance2 can randomly add slip-links "
               "ignoring crosslinkers\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath + "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  CHECK(std::filesystem::exists(suspectedPath));
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  CHECK(universeSeq.getLength() == 1);
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file. " << std::endl;
  pcm::MEHPSimulator forceBalancer =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe, 250, 2.0, 0.0, 100, 0.0);
  size_t nrOfAddedLinks =
    forceBalancer.getNrOfLinks() - forceBalancer.getNrOfNodes();
  CHECK(nrOfAddedLinks >= 50);
  CHECK_NOTHROW(forceBalancer.validateNetwork());
  std::cout << "Added " << nrOfAddedLinks << " slip-links" << std::endl;

  pcm::MEHPNetwork net = forceBalancer.getNetwork();
  Eigen::VectorXd displacements = forceBalancer.getCurrentDisplacements();
  CHECK(net.nrOfSprings > 0);
  CHECK_NOTHROW(net.validate(displacements));
  pe::Universe xlinkerVerse0 = forceBalancer.getCrosslinkerVerse();
  CHECK(xlinkerVerse0.getNrOfBonds() > 0);
  Eigen::VectorXd gammaFactorsX0 =
    forceBalancer.getGammaFactorsInDir(pe::Axis::X, 1.);
  CHECK(gammaFactorsX0.size() ==
        static_cast<Eigen::Index>(forceBalancer.getNrOfSprings()));
  CHECK(gammaFactorsX0.minCoeff() >= 0);
  CHECK(gammaFactorsX0.maxCoeff() > 0);

  // remove all springs...
  size_t numRemoved = forceBalancer.removeInactiveLinks(1e5);
  net = forceBalancer.getNetwork();
  CHECK(forceBalancer.getNrOfActiveSprings() == 0);
  CHECK(net.nrOfSprings == 0);
  CHECK(numRemoved > 0);

  pe::Universe xlinkerVerse = forceBalancer.getCrosslinkerVerse();
  CHECK(xlinkerVerse.getNrOfBonds() == 0);

  std::unordered_map<long int, int> effF =
    forceBalancer.getEffectiveFunctionalityOfAtoms();
  for (const std::pair<const long int, int>& pair : effF) {
    CHECK(pair.second == 0);
  }
  Eigen::VectorXd gammaFactorsX =
    forceBalancer.getGammaFactorsInDir(pe::Axis::X, 1.);
  CHECK(gammaFactorsX.isZero());
  CHECK(countActiveSpringsConnected(forceBalancer).isZero());
}

TEST_CASE("MEHP Force Balance2 can randomly add and remove entanglements",
          "[analysis][MEHPSimulator]")
{
  std::cout << "Running test \"MEHP Force Balance2 can randomly add and remove "
               "entanglements\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath + "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  CHECK(std::filesystem::exists(suspectedPath));
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  CHECK(universeSeq.getLength() == 1);
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file. " << std::endl;
  pcm::MEHPSimulator forceBalancer =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe, 1000, 2.0, 0.0, 100, 0.0);
  size_t nrOfAddedLinks =
    forceBalancer.getNrOfLinks() - forceBalancer.getNrOfNodes();
  CHECK(nrOfAddedLinks >= 100);

  size_t numRemoved = forceBalancer.unlinkBifunctionalLinks();
  CHECK_NOTHROW(forceBalancer.validateNetwork());
  // since we don't even consider f = 2 crosslinks,
  // none will be removed.
  CHECK(numRemoved == 0);

  // run a while to get inactive links
  forceBalancer.run(pcm::MEHPLinearSolverConfig{});
  size_t numInactiveRemoved = forceBalancer.removeInactiveLinks(0.1);
  CHECK_NOTHROW(forceBalancer.validateNetwork());
  CHECK(numInactiveRemoved > 0);

  ////////////////////////////////////////////////////////////////
  forceBalancer = pcm::MEHPSimulator::constructWithRandomEntanglements(
    universe, 1000, 2.0, 0.0, 100, 0.0);
  nrOfAddedLinks = forceBalancer.getNrOfLinks() - forceBalancer.getNrOfNodes();
  CHECK(nrOfAddedLinks >= 100);

  // run a while to get inactive links
  CHECK_NOTHROW(forceBalancer.run(pcm::MEHPLinearSolverConfig{}));
  numInactiveRemoved = forceBalancer.removeInactiveLinks(0.1);
  CHECK(numInactiveRemoved > 0);
  numInactiveRemoved = forceBalancer.unlinkBifunctionalLinks();
  // the `removeInactiveLinks` method already took care of these bifunctional
  // links
  CHECK(numInactiveRemoved == 0);
  CHECK_NOTHROW(forceBalancer.validateNetwork());
}

TEST_CASE("MEHP Force Balance2 runs with non-network",
          "[analysis][MEHPSimulator][NonGaussianSpringForceEvaluator][long]")
{
  std::cout << "Running test \"MEHP Force Balance2 runs with non-network\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  SECTION("MEHP Force Balance2 3D case")
  {
    std::string largeInputFile =
      suspectedPath +
      "structure/xlinked_1e4_a_28_f_3_p_0.151515151515152.structure.out";
    if (std::filesystem::exists(largeInputFile)) {
      universeSeq.initializeFromDataSequence({ { largeInputFile } });
      pe::Universe universe2 = universeSeq.atIndex(0);
      pcm::MEHPSimulator forceBalancer2 = pcm::MEHPSimulator(
        universe2, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
      CHECK(forceBalancer2.getExitReason() == pcm::ExitReason::UNSET);
      CHECK_NOTHROW(forceBalancer2.run(pcm::MEHPLinearSolverConfig{}));
      CHECK(forceBalancer2.getNrOfIterations() > 1);
      CHECK(forceBalancer2.getExitReason() == pcm::ExitReason::X_TOLERANCE);
      CHECK_THAT(forceBalancer2.getSolubleWeightFraction(),
                 Catch::Matchers::WithinAbs(1., 0.01));
    }
  }
}

TEST_CASE("MEHP Force Balance2 Free chains collapse",
          "[analysis][MEHPSimulator]")
{
  size_t nrOfBeads = 30;
  size_t nrOfBeadsPerChain = 3;
  pe::Universe universe =
    pe::Universe(nrOfBeads * 10.0, nrOfBeads * 10.0, nrOfBeads * 10.0);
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
  for (int i = 0; i < static_cast<int>(nrOfBeads); ++i) {
    const double offset = 10.0;
    xPositions.push_back(i * 1.0 + offset);
    yPositions.push_back(0.1 * static_cast<double>(i % 4 - i % 3) +
                         offset); // /!\ i needs to be int, not unsigned!
    zPositions.push_back(0.1 * static_cast<double>(i % 5 - i % 7) + offset); //
    atomIds.push_back(i + 1);
    atomTypes.push_back(static_cast<size_t>(i) % nrOfBeadsPerChain == 0 ? 2
                                                                        : 1);
    zeroInts.push_back(0);
    if (i > 0) {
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
  CHECK(universe.getNrOfBonds() == nrOfBeads - 1);

  // now, check for every force evaluator, that the maximum entropy is when all
  // these beads overlap first, the gaussian spring one
  pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
  CHECK(forceBalancer.getNrOfStrands() == forceBalancer.getNrOfSprings());
  CHECK(forceBalancer.getNrOfStrands() ==
        1); // we ignore crosslinks, so no "nrOfBeads / nrOfBeadsPerChain"

  CHECK_NOTHROW(forceBalancer.run(pcm::MEHPLinearSolverConfig{}));
  CHECK(forceBalancer.getNrOfIterations() > 0);
  CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
  CHECK(forceBalancer.getNrOfActiveStrands() == 0);
  CHECK(forceBalancer.getActiveWeightFraction() == 0.);
  CHECK_THAT(forceBalancer.getSolubleWeightFraction(),
             Catch::Matchers::WithinRel(1.));
  CHECK_THAT(forceBalancer.getDanglingWeightFraction(),
             Catch::Matchers::WithinAbs(0., 1e-9));
  double avgStrandLen =
    forceBalancer.getNetwork()
      .evaluateStrandLengths(forceBalancer.getCurrentDisplacements(), false)
      .mean();
  CHECK(avgStrandLen >= 0.0);
  CHECK(avgStrandLen <= 3e-6);
  CHECK_NOTHROW(forceBalancer.validateNetwork());
}

TEST_CASE("MEHP Force Balance2 Entanglement Beads Are Removed",
          "[analysis][MEHPSimulator]")
{
  // construct one long chain
  size_t nrOfBeads = 30;
  size_t nrOfBeadsPerChain = 3;
  pe::Universe universe =
    pe::Universe(nrOfBeads * 10.0, nrOfBeads * 10.0, nrOfBeads * 10.0);
  // compiler smart enough to reserve, can save some code
  std::vector<double> xPositions;
  std::vector<double> yPositions;
  std::vector<double> zPositions;
  std::vector<pe::AtomId> atomIds;
  std::vector<int> atomTypes;
  std::vector<int> zeroInts;
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;
  std::vector<int> bondTypes;
  for (int i = 0; i < static_cast<int>(nrOfBeads); ++i) {
    const double offset = 10.0;
    xPositions.push_back(i * 1.0 + offset);
    yPositions.push_back(0.1 * static_cast<double>(i % 4 - i % 3) +
                         offset); // /!\ i needs to be int, not unsigned!
    zPositions.push_back(0.1 * static_cast<double>(i % 5 - i % 7) + offset); //
    atomIds.push_back(i + 1);
    atomTypes.push_back(static_cast<size_t>(i) % nrOfBeadsPerChain == 0 ? 2
                                                                        : 1);
    zeroInts.push_back(0);
    if (i > 0) {
      bondFrom.push_back(i);
      bondTo.push_back(i + 1);
      bondTypes.push_back(1);
    }
  }
  // actually construct the universe
  universe.addAtoms(atomIds,
                    atomTypes,
                    xPositions,
                    yPositions,
                    zPositions,
                    zeroInts,
                    zeroInts,
                    zeroInts);
  universe.addBonds(bondFrom, bondTo, bondTypes);
  CHECK(universe.getNrOfAtoms() == nrOfBeads);
  CHECK(universe.getNrOfBonds() == bondTo.size());

  pcm::MEHPLinearSolverConfig simpCfg;
  simpCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;

  const pcm::EntanglementMode entMode = GENERATE(
    pcm::EntanglementMode::MERGED_LINKS, pcm::EntanglementMode::SPRING);
  CAPTURE(entMode);

  pcm::MEHPSimulator forceBalancer =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe,
      3,
      2.0,
      0.,
      0,
      0,
      "asdflseed",
      2,
      entMode,
      true,
      EntanglementFilteringMode::NONE,
      nullptr,
      false,
      false,
      false);

  CHECK((forceBalancer.getInitialCoordinates() +
         forceBalancer.getCurrentDisplacements())
          .isApprox(forceBalancer.getCoordinates()));

  CHECK(forceBalancer.getNrOfStrands() < forceBalancer.getNrOfSprings());
  if (entMode == pcm::EntanglementMode::MERGED_LINKS) {
    CHECK(forceBalancer.getNrOfStrands() == 1); // since we ignore crosslinks
    CHECK(forceBalancer.getNrOfSprings() == 1 + 3 * 2);
  } else {
    CHECK(forceBalancer.getNrOfStrands() ==
          1 + 3); // 1 for the strand, 3 per entanglement spring
  }

  CHECK_NOTHROW(forceBalancer.run(simpCfg));
  CHECK(forceBalancer.getNrOfIterations() > 0);
  CHECK(forceBalancer.getNrOfActiveStrands() == 0);
  CHECK(forceBalancer.getNrOfStrands() == 0);
  CHECK_NOTHROW(forceBalancer.validateNetwork());

  CHECK((forceBalancer.getInitialCoordinates() +
         forceBalancer.getCurrentDisplacements())
          .isApprox(forceBalancer.getCoordinates()));
}

TEST_CASE("MEHP Force Balance2 fully active chains are fully active",
          "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHP Force Balance2 fully active chains are "
               "fully active\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  SECTION("MEHP Force Balance2 3D case")
  {
    // perfect diamond network = fully connected =>
    // maximum is at perfect crystal structure -> must be all active.
    std::string inputFile =
      suspectedPath +
      "/structure/"
      "3d-diamond-lattice_10x10x10_a_3_d_0.85_v_0.V-fixed.structure.out";
    REQUIRE(std::filesystem::exists(inputFile));
    std::cout << "Reading file " << inputFile << std::endl;
    universeSeq.initializeFromDataSequence({ { inputFile } });
    pe::Universe universe = universeSeq.atIndex(0);
    std::cout << "Read file " << inputFile << std::endl;

    std::vector<pe::Molecule> molecules = universe.getChainsWithCrosslinker(2);
    for (pe::Molecule mol : molecules) {
      CHECK(mol.getType() == pe::MoleculeType::NETWORK_STRAND);
    }

    pcm::MEHPLinearSolverConfig simpCfg;
    simpCfg.simplificationMode =
      pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;

    SECTION("Without entanglements")
    {
      pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(
        universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
      size_t initialNSprings = forceBalancer.getNrOfStrands();

      CHECK(forceBalancer.getNrOfActiveStrands() ==
            forceBalancer.getNrOfStrands());
      double initialResidual = forceBalancer.getResidualNorm();
      CHECK(std::isfinite(initialResidual));
      REQUIRE_NOTHROW(forceBalancer.run(simpCfg));
      CHECK(forceBalancer.getNrOfIterations() > 0);
      CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
      CHECK(forceBalancer.getNrOfActiveStrands() ==
            forceBalancer.getNrOfStrands());
      CHECK(forceBalancer.getNrOfStrands() == initialNSprings);
      CHECK_THAT(forceBalancer.getActiveWeightFraction(),
                 Catch::Matchers::WithinRel(1.0));
      CHECK_THAT(forceBalancer.getSolubleWeightFraction(),
                 Catch::Matchers::WithinAbs(0.0, 1e-9));
      CHECK(initialResidual > forceBalancer.getResidualNorm());
    }

    SECTION("With entanglements")
    {
      const pcm::EntanglementMode entMode = GENERATE(
        pcm::EntanglementMode::MERGED_LINKS, pcm::EntanglementMode::SPRING);
      CAPTURE(entMode);

      pcm::MEHPSimulator forceBalancer =
        pcm::MEHPSimulator::constructWithRandomEntanglements(
          universe,
          400,
          2.0,
          0.0,
          100,
          0.0,
          "a533d",
          2,
          entMode,
          true,
          EntanglementFilteringMode::NONE,
          nullptr,
          false,
          false,
          false);

      CHECK(forceBalancer.getNrOfActiveStrands() ==
            forceBalancer.getNrOfStrands());
      double initialResidual = forceBalancer.getResidualNorm();
      CHECK(std::isfinite(initialResidual));
      REQUIRE_NOTHROW(forceBalancer.run(simpCfg));
      CHECK(forceBalancer.getNrOfIterations() > 0);
      CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
      CHECK(forceBalancer.getNrOfActiveStrands() ==
            forceBalancer.getNrOfStrands());
      CHECK_THAT(forceBalancer.getActiveWeightFraction(),
                 Catch::Matchers::WithinRel(1.0, 1e-6));
      CHECK_THAT(forceBalancer.getSolubleWeightFraction(),
                 Catch::Matchers::WithinAbs(0.0, 1e-6));
      CHECK(initialResidual > forceBalancer.getResidualNorm());
    }
  }
}

TEST_CASE("MEHPForceBalance2 gives approx. same results for entanglement links "
          "& springs in diamond network",
          "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHPForceBalance2 gives approx. same results "
               "for entanglement links & springs in diamond network\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/3d-diamond-lattice_5x5x5_a_3_d_0.85_imperfect.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file " << inputFile << std::endl;

  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglements(
        universe, 250, 2.5, 0., 10, 3, "a533d");

  pcm::MEHPSimulator forceBalanceLinks = pcm::MEHPSimulator(
    universe, entanglements, 2, pcm::EntanglementMode::MERGED_LINKS);

  pcm::MEHPSimulator forceBalanceSprings = pcm::MEHPSimulator(
    universe, entanglements, 2, pcm::EntanglementMode::SPRING);

  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 1e-1));

  pcm::MEHPLinearSolverConfig fullCfg;
  fullCfg.residualReduction = 1e-12;
  forceBalanceLinks.run(fullCfg);
  forceBalanceSprings.run(fullCfg);

  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 1e-1));
  CHECK_THAT(
    forceBalanceLinks.getResidualNorm(),
    Catch::Matchers::WithinAbs(forceBalanceSprings.getResidualNorm(), 1e-6));
  CHECK_THAT(forceBalanceLinks.getActiveWeightFraction(),
             Catch::Matchers::WithinAbs(
               forceBalanceSprings.getActiveWeightFraction(), 1e-3));
  CHECK(forceBalanceLinks.getNrOfSprings() <
        forceBalanceSprings.getNrOfSprings());

  pcm::MEHPLinearSolverConfig simpCfg;
  simpCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  simpCfg.inactiveRemovalCutoff = 0.01;
  simpCfg.residualReduction = 1e-12;
  forceBalanceLinks.run(simpCfg);
  forceBalanceSprings.run(simpCfg);

  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 0.1));
  CHECK_THAT(
    forceBalanceLinks.getResidualNorm(),
    Catch::Matchers::WithinAbs(forceBalanceSprings.getResidualNorm(), 1e-3));
  CHECK(forceBalanceLinks.getNrOfStrands() <
        forceBalanceSprings.getNrOfStrands());
  CHECK_THAT(forceBalanceLinks.getActiveWeightFraction(),
             Catch::Matchers::WithinAbs(
               forceBalanceSprings.getActiveWeightFraction(), 1e-3));
  CHECK(forceBalanceLinks.getNrOfSprings() <
        forceBalanceSprings.getNrOfSprings());

  forceBalanceLinks.run(simpCfg);
  forceBalanceSprings.run(simpCfg);

  CHECK(forceBalanceLinks.getNrOfSprings() <
        forceBalanceSprings.getNrOfSprings());
  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 1e-1));
  CHECK_THAT(
    forceBalanceLinks.getResidualNorm(),
    Catch::Matchers::WithinAbs(forceBalanceSprings.getResidualNorm(), 1e-6));
  CHECK_THAT(forceBalanceLinks.getActiveWeightFraction(),
             Catch::Matchers::WithinAbs(
               forceBalanceSprings.getActiveWeightFraction(), 1e-3));
}

TEST_CASE("MEHPForceBalance2 gives approx. same results for entanglement links "
          "& springs in p = 1 network",
          "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHPForceBalance2 gives approx. same results "
               "for entanglement links "
               "& springs in p = 1 network\""
            << std::endl;

  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/"
    "crosslinked_p_0.99145_0.99145_melt_10000_a_3_5000_xlinks_v_1.V-fixed."
    "structure.out-equilibration_do_crosslink.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file " << inputFile << std::endl;

  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglements(
        universe, 25, 2.5, 0., 5, 2, "*a533d");

  pcm::MEHPSimulator forceBalanceLinks = pcm::MEHPSimulator(
    universe, entanglements, 2, pcm::EntanglementMode::MERGED_LINKS);

  pcm::MEHPSimulator forceBalanceSprings = pcm::MEHPSimulator(
    universe, entanglements, 2, pcm::EntanglementMode::SPRING);

  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 3e-3));

  pcm::MEHPLinearSolverConfig fullCfg;
  fullCfg.residualReduction = 1e-12;
  forceBalanceLinks.run(fullCfg);
  forceBalanceSprings.run(fullCfg);

  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 3e-3));
  CHECK_THAT(
    forceBalanceLinks.getResidualNorm(),
    Catch::Matchers::WithinAbs(forceBalanceSprings.getResidualNorm(), 1e-2));
  CHECK_THAT(forceBalanceLinks.getActiveWeightFraction(),
             Catch::Matchers::WithinAbs(
               forceBalanceSprings.getActiveWeightFraction(), 1e-3));

  pcm::MEHPLinearSolverConfig simpCfg;
  simpCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  simpCfg.inactiveRemovalCutoff = 0.01;
  simpCfg.residualReduction = 1e-12;
  forceBalanceLinks.run(simpCfg);
  forceBalanceSprings.run(simpCfg);

  CHECK_THAT(forceBalanceLinks.getStressTensor().trace(),
             Catch::Matchers::WithinRel(
               forceBalanceSprings.getStressTensor().trace(), 3e-3));
  CHECK_THAT(
    forceBalanceLinks.getResidualNorm(),
    Catch::Matchers::WithinAbs(forceBalanceSprings.getResidualNorm(), 1e-3));
  CHECK_THAT(forceBalanceLinks.getActiveWeightFraction(),
             Catch::Matchers::WithinAbs(
               forceBalanceSprings.getActiveWeightFraction(), 1e-3));
}

TEST_CASE("MEHP Force Balance2 does not collapse", "[analysis][MEHPSimulator]")
{
  std::cout << "Running test \"MEHP Force Balance2 does not collapse\""
            << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  universe.addAtoms(
    { { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 } },
    { { 2, 1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1 } },
    { { 0.0, 2.5, 5.0, 7.5, 0.1, 2.5, 5.0, 7.5, -.1, 5.0, 0.0, 5.0 } },
    { { 0.1, 0.0, -.1, 0.0, 5.0, 5.0, 5.0, 5.0, 2.5, 2.5, 7.5, 7.5 } },
    { { 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. } },
    { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } },
    { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } },
    { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } });
  universe.addBonds({ { 1,
                        1,
                        1, //
                        1,
                        3,
                        3, //
                        3,
                        3,
                        5, //
                        5,
                        5,
                        5, //
                        7,
                        7,
                        7, //
                        7 } },
                    { { 2,
                        9,
                        4, //
                        11,
                        2,
                        4, //
                        10,
                        12,
                        9, //
                        11,
                        6,
                        8, //
                        6,
                        8,
                        10, //
                        12 } });

  pcm::MEHPSimulator forceBalanceNew = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, true);
  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  CHECK_NOTHROW(forceBalanceNew.run(cfg));
  CHECK(forceBalanceNew.getNrOfIterations() > 0);
  CHECK(forceBalanceNew.getExitReason() == pcm::ExitReason::X_TOLERANCE);
  CHECK(forceBalanceNew.getNrOfActiveStrands() ==
        forceBalanceNew.getNrOfStrands());
  CHECK(forceBalanceNew.getNrOfActiveStrands() == 8);
  CHECK((forceBalanceNew.getNetwork().springContourLength.array() == 2).all());
  CHECK((countActiveSpringsConnected(forceBalanceNew).array() == 4).all());
  CHECK((countActiveStrandsConnected(forceBalanceNew).array() == 4).all());

  CHECK(forceBalanceNew.getNrOfActiveStrands() <=
        (countActiveStrandsInDir(forceBalanceNew, pe::Axis::X) +
         countActiveStrandsInDir(forceBalanceNew, pe::Axis::Y) +
         countActiveStrandsInDir(forceBalanceNew, pe::Axis::Z)));
  CHECK(forceBalanceNew.getNrOfActiveNodes() == 4);
  CHECK(forceBalanceNew.getNetwork()
          .evaluateStrandLengths(forceBalanceNew.getCurrentDisplacements(),
                                 forceBalanceNew.getIs2D())
          .mean() == Catch::Approx(5.0));
  CHECK_THAT(forceBalanceNew.getGammaFactor(1., 100),
             Catch::Matchers::WithinAbs(1.0, 1e-2));
  CHECK_THAT(forceBalanceNew.getPressure(),
             Catch::Matchers::WithinAbs(1. / 30., 1e-3));
  CHECK_THAT(forceBalanceNew.getSolubleWeightFraction(),
             Catch::Matchers::WithinAbs(0.0, 1e-9));
};

TEST_CASE("MEHP Force Balance2 correctly collapses melts even with random "
          "entanglements",
          "[analysis][MEHPSimulator]")
{
  std::cout << "Running test \"MEHP Force Balance2 correctly collapses melts "
               "even with random entanglements\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath + "/structure/melt_83_a_100.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.setDataFileAtomStyle(
    { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file " << inputFile << std::endl;

  pcm::MEHPLinearSolverConfig simpCfg;
  simpCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;

  SECTION("Phantom")
  {
    pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(universe);
    pcm::MEHPNetwork net0 = forceBalancer.getNetwork();
    CHECK(net0.nrOfStrands == 83);
    CHECK(net0.nrOfNodes == 2 * 83);
    for (size_t i = 0; i < net0.nrOfLinks; ++i) {
      CHECK(!net0.linkIsEntanglement[static_cast<Eigen::Index>(i)]);
      CHECK(net0.strandIndicesOfLink[i].size() == 1);
    }

    CHECK_NOTHROW(forceBalancer.validateNetwork());
    double initialResidual = forceBalancer.getResidualNorm();
    CHECK(std::isfinite(initialResidual));
    CHECK(forceBalancer.getNumExtraAtoms() == 0);
    CHECK(forceBalancer.getNetwork().nrOfSprings ==
          forceBalancer.getNetwork().nrOfStrands);
    CHECK_NOTHROW(forceBalancer.run(simpCfg));
    pcm::MEHPNetwork net = forceBalancer.getNetwork();
    CHECK(forceBalancer.getNrOfIterations() > 0);
    CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
    CHECK(forceBalancer.getNrOfActiveStrands() == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::X) == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::Y) == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::Z) == 0);
    CHECK(net.nrOfSprings == 0);
    CHECK(net.nrOfStrands == 0);
    CHECK(initialResidual > forceBalancer.getResidualNorm());
  }

  SECTION("Entangled with links")
  {
    pcm::MEHPSimulator forceBalancer =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe,
        1000,
        2.0,
        0.0,
        100,
        5,
        "my_seed_fb12",
        2,
        pcm::EntanglementMode::MERGED_LINKS);
    pcm::MEHPNetwork net0 = forceBalancer.getNetwork();
    CHECK(net0.nrOfStrands == 83);
    CHECK(net0.nrOfNodes == 2 * 83);
    for (size_t i = 0; i < net0.nrOfLinks; ++i) {
      if (!net0.linkIsEntanglement[static_cast<Eigen::Index>(i)]) {
        CHECK(net0.strandIndicesOfLink[i].size() == 1);
        bool any =
          net0.linkIndicesOfStrand[net0.strandIndicesOfLink[i][0]][0] == i ||
          net0.linkIndicesOfStrand[net0.strandIndicesOfLink[i][0]].back() == i;
        CHECK(any);
      }
    }

    CHECK_NOTHROW(forceBalancer.validateNetwork());
    double initialResidual = forceBalancer.getResidualNorm();
    CHECK(std::isfinite(initialResidual));
    CHECK(forceBalancer.getNumExtraAtoms() > 100);
    CHECK(forceBalancer.getNetwork().nrOfSprings >
          forceBalancer.getNetwork().nrOfStrands);
    CHECK_NOTHROW(forceBalancer.run(simpCfg));
    pcm::MEHPNetwork net = forceBalancer.getNetwork();
    CHECK(forceBalancer.getNrOfIterations() > 0);
    CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
    CHECK(forceBalancer.getNrOfActiveStrands() == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::X) == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::Y) == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::Z) == 0);
    CHECK(net.nrOfSprings == 0);
    CHECK(net.nrOfStrands == 0);
    CHECK(initialResidual > forceBalancer.getResidualNorm());
  }

  SECTION("Entangled with springs")
  {
    pcm::MEHPSimulator forceBalancer =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe,
        1000,
        2.0,
        0.0,
        100,
        5,
        "my_seed_fb12",
        2,
        pcm::EntanglementMode::SPRING);
    pcm::MEHPNetwork net0 = forceBalancer.getNetwork();
    CHECK(net0.nrOfStrands ==
          83 + static_cast<size_t>(net0.springIsEntanglement.count()));
    CHECK(net0.nrOfNodes == 2 * 83);

    CHECK_NOTHROW(forceBalancer.validateNetwork());
    double initialResidual = forceBalancer.getResidualNorm();
    CHECK(std::isfinite(initialResidual));
    CHECK(forceBalancer.getNumExtraAtoms() > 100);
    CHECK(forceBalancer.getNetwork().nrOfSprings >
          forceBalancer.getNetwork().nrOfStrands);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
    cfg.inactiveRemovalCutoff = 1e-6;
    cfg.solver = pcm::SLESolver::DEFAULT;
    cfg.residualReduction = 1e-10;
    cfg.maxIterations = 50000;
    CHECK_NOTHROW(forceBalancer.run(cfg));
    pcm::MEHPNetwork net = forceBalancer.getNetwork();
    CHECK(forceBalancer.getNrOfIterations() > 0);
    CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
    CHECK(forceBalancer.getNrOfActiveStrands() == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::X) == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::Y) == 0);
    CHECK(countActiveStrandsInDir(forceBalancer, pe::Axis::Z) == 0);
    CHECK(net.nrOfSprings == 0);
    CHECK(net.nrOfStrands == 0);
    CHECK(initialResidual > forceBalancer.getResidualNorm());
  }
}

TEST_CASE("Particular MEHP Force Balance2 Example", "[analysis][MEHPSimulator]")
{
  std::cout << "Running test \"Particular MEHP Force Balance2 Example\""
            << std::endl;

  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/"
    "crosslinked_p_1_0.5_melt_100_a_158_100_xlinks_v_13.V-fixed.structure.out-"
    "equilibration_do_crosslink.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file " << inputFile << std::endl;

  pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(universe);
  double pressBefore = forceBalancer.getPressure();
  CHECK_NOTHROW(forceBalancer.run(pcm::MEHPLinearSolverConfig{}));
  CHECK(pressBefore > forceBalancer.getPressure());
}

TEST_CASE(
  "MEHPForceBalance2 Adding slip-links does not influence other springs",
  "[analysis][MEHPSimulator][long]")
{
  std::cout
    << "Running test \"Adding slip-links does not influence other springs\""
    << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/"
    "crosslinked_p_0.99145_0.99145_melt_10000_a_3_5000_xlinks_v_1.V-fixed."
    "structure.out-equilibration_do_crosslink.structure.out";
  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::cout << "Read file " << inputFile << std::endl;

  pcm::MEHPSimulator forceBalancerWithoutEntanglements =
    pcm::MEHPSimulator(universe);
  pcm::MEHPSimulator forceBalancerOldSamplingSmall =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe, 1000, 6.0, 0.0, 900, 0.0);
  Eigen::VectorXd springVectorsWithoutEntanglements =
    forceBalancerWithoutEntanglements.getNetwork().evaluateStrandVectors(
      forceBalancerWithoutEntanglements.getCurrentDisplacements());

  Eigen::VectorXd springVectorsWithEntanglements =
    forceBalancerOldSamplingSmall.getNetwork().evaluateStrandVectors(
      forceBalancerOldSamplingSmall.getCurrentDisplacements());

  CHECK(
    springVectorsWithoutEntanglements.isApprox(springVectorsWithEntanglements));

  pcm::MEHPSimulator forceBalancer2 =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe, 1000, 6.0, 0.0, 900, 3.0, "53467829");

  pcm::MEHPSimulator forceBalancer2Without =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe, 0, 6.0, 0.0, 0, 3.0, "53467829");

  CHECK(forceBalancer2.getNrOfSprings() >
        forceBalancer2Without.getNrOfSprings());

  CHECK(forceBalancer2.getNetwork()
          .evaluateStrandVectors(forceBalancer2.getCurrentDisplacements())
          .isApprox(forceBalancer2Without.getNetwork().evaluateStrandVectors(
            forceBalancer2Without.getCurrentDisplacements())));
}

TEST_CASE("MEHPForceBalance2 Bugfix Validations 1A.1 1A.2 1A.4",
          "[MEHPSimulator][bugfixes]")
{
  pe::UniverseSequence universeSeq;
  std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                          "/structure/network_100_a_46.structure.out";
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  // System with slip-links
  pcm::MEHPSimulator fb = pcm::MEHPSimulator::constructWithRandomEntanglements(
    universe, 50, 4.0, 0.0, 50, 3.0, "12345");
  REQUIRE(fb.getNetwork().nrOfLinks > fb.getNetwork().nrOfNodes);

  // 1A.1: evaluateStrandVectors vs individual evaluateStrandVector
  Eigen::VectorXd allStrandVectors =
    fb.getNetwork().evaluateStrandVectors(fb.getCurrentDisplacements());
  REQUIRE(allStrandVectors.size() ==
          static_cast<Eigen::Index>(3 * fb.getNrOfStrands()));
  for (size_t s = 0; s < fb.getNrOfStrands(); ++s) {
    Eigen::Vector3d single =
      fb.getNetwork().evaluateStrandVector(fb.getCurrentDisplacements(), s);
    Eigen::Vector3d fromAll =
      allStrandVectors.segment(3 * static_cast<Eigen::Index>(s), 3);
    CHECK(single.isApprox(fromAll));
  }

  // 1A.2: findSpringsAndLinksClusteredToActive size
  std::pair<Eigen::ArrayXb, Eigen::ArrayXb> clustered =
    fb.getNetwork().findSpringsAndLinksClusteredToActive(
      fb.getCurrentDisplacements());
  CHECK(static_cast<size_t>(clustered.second.size()) ==
        fb.getNetwork().nrOfLinks);

  // 1A.4: residual and stress scale consistently with kappa != 1.0
  const double resKappa1 = fb.getResidualNorm();
  const Eigen::Matrix3d stressKappa1 = fb.getStressTensor();
  fb.setForceEvaluator(std::make_shared<pcm::HookeanForceEvaluator>(2.5));
  CHECK_THAT(fb.getResidualNorm(),
             Catch::Matchers::WithinRel(2.5 * resKappa1, 1e-6));
  CHECK(fb.getStressTensor().isApprox(2.5 * stressKappa1, 1e-6));
}

TEST_CASE(
  "MEHP Force Balance2 Entanglement Links are just like Entanglement Springs",
  "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHP Force Balance2 Entanglement Links are just "
               "like Entanglement Springs\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/mc_own-si_pdms_crosslinked_melt_464_a_77_r_1.71_wsol_0."
    "0114_f_4_v_1.structure.out";

  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::map<int, double> masses = universe.getMasses();
  std::cout << "Read file " << inputFile << std::endl;

  // sample entanglements
  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglements(
        universe, 4368, 4., 0., 190, 0, "af1346lhkdsaöf123", 2, true);

  // initialize the two force balance
  pcm::MEHPSimulator forceBalancerEntanglementSprings =
    pcm::MEHPSimulator(universe,
                       entanglements,
                       2,
                       pcm::EntanglementMode::SPRING,
                       nullptr,
                       false,
                       true);

  pcm::MEHPSimulator forceBalancerEntanglementLinks =
    pcm::MEHPSimulator(universe,
                       entanglements,
                       2,
                       pcm::EntanglementMode::MERGED_LINKS,
                       nullptr,
                       false,
                       true);

  REQUIRE(forceBalancerEntanglementSprings.getNrOfStrands() >
          forceBalancerEntanglementLinks.getNrOfStrands());
  REQUIRE(forceBalancerEntanglementLinks.getNrOfStrands() == 464);
  REQUIRE(forceBalancerEntanglementSprings.getNrOfActiveSprings() >
          forceBalancerEntanglementLinks.getNrOfActiveSprings());

  std::vector<long int> activeNodes0_1 =
    getAtomIdsOfActiveNodes(forceBalancerEntanglementSprings);
  std::ranges::sort(activeNodes0_1);
  std::vector<long int> activeNodes0_2 =
    getAtomIdsOfActiveNodes(forceBalancerEntanglementLinks);
  std::ranges::sort(activeNodes0_2);
  REQUIRE(activeNodes0_1 == activeNodes0_2);

  const pcm::StructureSimplificationMode simplificationMode =
    GENERATE(pcm::StructureSimplificationMode::INACTIVE_THEN_X2F,
             pcm::StructureSimplificationMode::NO_SIMPLIFICATION);

  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = simplificationMode;
  // to not misclassify strands as active due to an incomplete solve
  cfg.residualReduction = 1e-12;
  const pcm::MEHPNetwork unsolvedSpringNet =
    forceBalancerEntanglementSprings.getNetwork();
  forceBalancerEntanglementSprings.run(cfg);
  forceBalancerEntanglementLinks.run(cfg);

  CHECK(forceBalancerEntanglementSprings.getNrOfStrands() >
        forceBalancerEntanglementLinks.getNrOfStrands());
  std::vector<long int> activeNodes1 =
    getAtomIdsOfActiveNodes(forceBalancerEntanglementSprings);
  std::ranges::sort(activeNodes1);
  std::vector<long int> activeNodes2 =
    getAtomIdsOfActiveNodes(forceBalancerEntanglementLinks);
  std::ranges::sort(activeNodes2);
  CHECK(activeNodes1 == activeNodes2);

  const double solTol =
    (simplificationMode == pcm::StructureSimplificationMode::INACTIVE_THEN_X2F)
      ? 0.005
      : 0.0025;
  CHECK_THAT(
    forceBalancerEntanglementSprings.getSolubleWeightFraction(),
    Catch::Matchers::WithinAbs(
      forceBalancerEntanglementLinks.getSolubleWeightFraction(), solTol));
  CHECK_THAT(
    forceBalancerEntanglementSprings.getActiveWeightFraction(),
    Catch::Matchers::WithinAbs(
      forceBalancerEntanglementLinks.getActiveWeightFraction(), 0.005));
  CHECK_THAT(
    forceBalancerEntanglementSprings.getDanglingWeightFraction(),
    Catch::Matchers::WithinAbs(
      forceBalancerEntanglementLinks.getDanglingWeightFraction(), 0.005));
  CHECK_THAT(getStiffEntanglementStressTrace(unsolvedSpringNet),
             Catch::Matchers::WithinRel(
               forceBalancerEntanglementLinks.getStressTensor().trace(), 1e-3));
  CHECK(forceBalancerEntanglementSprings.getStressTensor().trace() <
        forceBalancerEntanglementLinks.getStressTensor().trace());
  CHECK(forceBalancerEntanglementSprings.getGammaFactors(1.).sum() <
        forceBalancerEntanglementLinks.getGammaFactors(1.).sum());
}

TEST_CASE(
  "MEHP Force Balance2 adding Entanglements vs. Phantom behaves as expected",
  "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHP Force Balance2 adding Entanglements vs. "
               "Phantom behaves as expected\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/mc_own-si_pdms_crosslinked_melt_464_a_77_r_1.71_wsol_0."
    "0114_f_4_v_1.structure.out";

  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::map<int, double> masses = universe.getMasses();
  std::cout << "Read file " << inputFile << std::endl;

  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglements(
        universe, 4368, 4., 0., 190, 0, "af1346lhkdsaöf123", 2, true);

  pcm::MEHPSimulator forceBalancerEntanglements =
    pcm::MEHPSimulator(universe,
                       entanglements,
                       2,
                       pcm::EntanglementMode::MERGED_LINKS,
                       nullptr,
                       false);

  pcm::MEHPSimulator forceBalancerPhantom = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);

  CHECK(forceBalancerEntanglements.getNrOfSprings() >
        forceBalancerPhantom.getNrOfSprings());

  forceBalancerEntanglements.run(pcm::MEHPLinearSolverConfig{});
  forceBalancerPhantom.run(pcm::MEHPLinearSolverConfig{});

  CHECK(forceBalancerEntanglements.getNrOfSprings() >
        forceBalancerPhantom.getNrOfSprings());
  CHECK(forceBalancerEntanglements.getNrOfActiveStrands() >
        forceBalancerPhantom.getNrOfActiveStrands());
  CHECK(forceBalancerEntanglements.getSolubleWeightFraction() <=
        forceBalancerPhantom.getSolubleWeightFraction());
  CHECK(forceBalancerEntanglements.getActiveWeightFraction() >=
        forceBalancerPhantom.getActiveWeightFraction());

  pcm::MEHPLinearSolverConfig simpCfg;
  simpCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  forceBalancerEntanglements.run(simpCfg);
  forceBalancerPhantom.run(simpCfg);

  CHECK(forceBalancerEntanglements.getNrOfStrands() >
        forceBalancerPhantom.getNrOfStrands());
  CHECK(forceBalancerEntanglements.getNrOfActiveStrands() >
        forceBalancerPhantom.getNrOfActiveStrands());
  CHECK(forceBalancerEntanglements.getSolubleWeightFraction() <
        forceBalancerPhantom.getSolubleWeightFraction());
};

TEST_CASE("MEHPForceBalance2 phantom with and without removal is the same",
          "[analysis][MEHPSimulator]")
{
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/structure/mc_own-si_pdms_crosslinked_melt_464_a_77_r_1.71_wsol_0."
    "0114_f_4_v_1.structure.out";

  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::map<int, double> masses = universe.getMasses();
  std::cout << "Read file " << inputFile << std::endl;

  pcm::MEHPSimulator forceBalancerPhantom = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
  pcm::MEHPSimulator forceBalancerPhantomRem = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);

  CHECK(forceBalancerPhantom.getNrOfSprings() ==
        forceBalancerPhantomRem.getNrOfSprings());
  CHECK_THAT(
    forceBalancerPhantom.getResidual(),
    Catch::Matchers::WithinRel(forceBalancerPhantomRem.getResidual(), 0.001));
  CHECK_THAT(forceBalancerPhantom.getSolubleWeightFraction(),
             Catch::Matchers::WithinRel(
               forceBalancerPhantomRem.getSolubleWeightFraction(), 0.001));
  CHECK_THAT(
    forceBalancerPhantom.getGamma(),
    Catch::Matchers::WithinRel(forceBalancerPhantomRem.getGamma(), 0.001));
  CHECK_THAT(forceBalancerPhantom.getDanglingWeightFraction(),
             Catch::Matchers::WithinRel(
               forceBalancerPhantomRem.getDanglingWeightFraction(), 0.001));

  // run with and without simplification
  pcm::MEHPLinearSolverConfig cfgNoSimp;
  cfgNoSimp.simplificationMode =
    pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  cfgNoSimp.inactiveRemovalCutoff = 1e-9;
  cfgNoSimp.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
  forceBalancerPhantom.run(cfgNoSimp);

  pcm::MEHPLinearSolverConfig cfgSimp = cfgNoSimp;
  cfgSimp.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  forceBalancerPhantomRem.run(cfgSimp);

  // compare results
  CHECK(forceBalancerPhantom.getNrOfSprings() >
        forceBalancerPhantomRem.getNrOfSprings());
  CHECK_THAT(
    forceBalancerPhantom.getResidual(),
    Catch::Matchers::WithinAbs(forceBalancerPhantomRem.getResidual(), 1e-6));
  CHECK_THAT(forceBalancerPhantom.getSolubleWeightFraction(),
             Catch::Matchers::WithinRel(
               forceBalancerPhantomRem.getSolubleWeightFraction(), 1e-3));
  CHECK_THAT(forceBalancerPhantom.getActiveWeightFraction(),
             Catch::Matchers::WithinRel(
               forceBalancerPhantomRem.getActiveWeightFraction(), 1e-3));
  CHECK_THAT(forceBalancerPhantom.getDanglingWeightFraction(),
             Catch::Matchers::WithinRel(
               forceBalancerPhantomRem.getDanglingWeightFraction(), 1e-3));
  CHECK_THAT(forceBalancerPhantom.getGammaFactors(1.).sum(),
             Catch::Matchers::WithinRel(
               forceBalancerPhantomRem.getGammaFactors(1.).sum(), 1e-4));
}

TEST_CASE("Temporary force balance 2 test case",
          "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"Temporary force balance test case\""
            << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  CHECK(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;

  std::string inputFile =
    suspectedPath +
    "/tmp/mc_own-si_pdms_crosslinked_melt_2590_a_221_2410_monoa_271_"
    "r_1.44_wsol_0.278_f_4_v_1.structure.out";

  if (!std::filesystem::exists(inputFile)) {
    SKIP("Optional fixture file not found: " << inputFile);
  }

  std::cout << "Reading file " << inputFile << std::endl;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);
  std::map<int, double> masses = universe.getMasses();
  std::cout << "Read file " << inputFile << std::endl;

  pcm::MEHPSimulator forceBalancerEntanglements =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe,
      26832,
      3.25,
      0.,
      26000,
      0,
      "",
      2,
      pcm::EntanglementMode::MERGED_LINKS,
      true,
      EntanglementFilteringMode::NONE,
      nullptr,
      false);

  std::cout << "Sampled entanglements " << std::endl;

  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  CHECK_NOTHROW(forceBalancerEntanglements.run(cfg));
};

TEST_CASE("MEHPFB2 Basic conversion test",
          "[analysis][MEHPSimulator][StructureConversion]")
{
  std::cout << "Running test \"MEHPFB2 Basic conversion test\"" << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  std::vector<double> coordsX = {
    5.0,                  // 0
    7.,  9., 10., 1., 3., // 1-5: horizontal line
    5.,  5., -5., 5., 5., // 6-10: vertical line
    7.,  9., 10., 1., 3., // 11-15: diagonal line
  };
  std::vector<double> coordsY = {
    5.0,                   // 0
    5.,  5., 5.,  -5., 5., // 1-5: horizontal line in x-plane
    7.,  9., 10., 1.,  3., // 6-10: horizontal line,
    7.,  9., 10., 1.,  3., // 11-15: diagonal line
  };
  std::vector<double> coordsZ = {
    5.,                    // 0
    5., 15., 5.,  -5., 5., // 1-5: horizontal line in x-plane
    5., 5.,  5.,  15., 5., // 6-10: horizontal line in y-plane,
    7., 9.,  10., 1.,  3., // 11-15: diagonal line
  };
  REQUIRE(coordsX.size() == coordsY.size());
  REQUIRE(coordsZ.size() == coordsY.size());
  std::vector<pe::AtomId> ids = {};
  ids.reserve(coordsX.size());
  for (size_t i = 0; i < coordsX.size(); ++i) {
    ids.push_back(static_cast<pe::AtomId>(i));
  }
  std::vector<int> types(ids.size(), 1);
  types[0] = 2;
  types[2] = 2;
  universe.addAtoms(ids,
                    types,
                    coordsX,
                    coordsY,
                    coordsZ,
                    std::vector<int>(ids.size(), 0),
                    std::vector<int>(ids.size(), 0),
                    std::vector<int>(ids.size(), 0));
  std::vector<pe::AtomId> bondFrom = { 0, 1,  2, 3,  4,  5,  0,  6,  7, 8,
                                       9, 10, 0, 11, 12, 13, 14, 15, 2 };
  std::vector<pe::AtomId> bondTo = { 1,  2, 3,  4,  5,  0,  6,  7, 8, 9,
                                     10, 0, 11, 12, 13, 14, 15, 0, 2 };
  universe.addBonds(bondFrom, bondTo);

  CHECK(universe.getNrOfBonds() == bondFrom.size());
  CHECK(universe.getNrOfAtoms() == ids.size());

  pcm::MEHPSimulator fb1 = pcm::MEHPSimulator(universe);
  pcm::MEHPSimulator fb2 = pcm::MEHPSimulator(universe);

  pcm::MEHPNetwork net = fb2.getNetwork();

  CHECK(net.nrOfLinks == 2);
  CHECK(net.nrOfSprings == 5);
  CHECK(net.nrOfStrands == 5);
  CHECK(net.nrOfNodes == 2);
  CHECK_FALSE(net.springBoxOffset.isZero());
  CHECK_THROWS(net.getNeighbourLinkIndices(100));

  CHECK(fb1.getNrOfSprings() == 5);

  CHECK_THAT(fb1.getGammaFactors(1.0).mean(),
             Catch::Matchers::WithinAbs(fb2.getGammaFactors(1.0).mean(), 1e-6));
  CHECK_THAT(fb1.getResidual(),
             Catch::Matchers::WithinRel(fb2.getResidual(), 1e-6));

  pcm::MEHPSlipLinkSolverConfig slCfg;
  slCfg.maxNrOfSteps = 25000;
  slCfg.xtol = 1e-13;
  slCfg.simplificationMode =
    pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  slCfg.inactiveRemovalCutoff = 1e-12;
  slCfg.doInnerIterations = true;
  slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
  slCfg.oneOverSpringPartitionUpperLimit = -1.0;
  slCfg.slipMode = pcm::SlipMode::FIXED;
  fb1.run(slCfg);
  fb2.run(pcm::MEHPLinearSolverConfig{});

  CHECK_THAT(fb1.getResidual(),
             Catch::Matchers::WithinAbs(fb2.getResidual(), 1e-6));
  CHECK_THAT(fb1.getGammaFactors(1.0).mean(),
             Catch::Matchers::WithinAbs(fb2.getGammaFactors(1.0).mean(), 1e-6));

  CHECK(fb2.getSolubleWeightFraction() == 0.);
  CHECK(fb2.getNrOfActiveStrands() == 4); // the primary loop is collapsed
  CHECK(fb1.getSolubleWeightFraction() == 0.);
  CHECK(fb1.getNrOfActiveSprings() == 4); // the primary loop is collapsed

  // some other network validations
  REQUIRE(net.oldAtomIds.size() == 2);
  CHECK(net.oldAtomIds[0] == 0);
  CHECK(net.oldAtomIds[1] == 2);
  CHECK(net.oldAtomTypes[0] == 2);
  CHECK(net.oldAtomTypes[1] == 2);

  CHECK(net.coordinates.size() == 6);
  CHECK(net.coordinates.segment<3>(0, 3).isApprox(Eigen::Vector3d(5., 5., 5.)));
  CHECK(net.coordinates.segment<3>(3, 3).isApprox(Eigen::Vector3d(9., 5., 5.)));
  CHECK(net.springIndexA.size() == 5);
  // first horizontal line
  CHECK(net.springIndexA[0] == 0);
  CHECK(net.springIndexB[0] == 1);
  CHECK(net.springBoxOffset.segment<3>(0 * 3, 3).isZero());
  CHECK(net.springContourLength[0] == 2);
  // primary loop without offset
  CHECK(net.springIndexA[1] == 1);
  CHECK(net.springIndexB[1] == 1);
  CHECK(net.springBoxOffset.segment<3>(1 * 3, 3).isZero());
  CHECK(net.springContourLength[1] == 1);
  // closing first line
  CHECK(net.springIndexA[2] == 1);
  CHECK(net.springIndexB[2] == 0);
  CHECK(net.springBoxOffset.segment<3>(2 * 3, 3).isApprox(
    Eigen::Vector3d(10., 0., 0.)));
  CHECK(net.springContourLength[2] == 4);
  // second line
  CHECK(net.springIndexA[3] == 0);
  CHECK(net.springIndexB[3] == 0);
  CHECK(net.springBoxOffset.segment<3>(3 * 3, 3).isApprox(
    Eigen::Vector3d(0., 10., 0.)));
  CHECK(net.springContourLength[3] == 6);
  // third line
  CHECK(net.springIndexA[4] == 0);
  CHECK(net.springIndexB[4] == 0);
  CHECK(net.springBoxOffset.segment<3>(4 * 3, 3).isApprox(
    Eigen::Vector3d(10., 10., 10.)));
  CHECK(net.springContourLength[4] == 6);
}

TEST_CASE("MEHPFB2 Conversion test with PBC-breaking entanglements",
          "[analysis][MEHPSimulator][StructureConversion]")
{
  std::cout << "Running test \"MEHPFB2 Conversion test with PBC-breaking "
               "entanglements\""
            << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  std::vector<double> coords;
  std::vector<pe::AtomId> ids;
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;
  for (size_t i = 0; i < 40; ++i) {
    coords.push_back(i * 1.);
    ids.push_back(static_cast<pe::AtomId>(i));
    bondFrom.push_back(static_cast<pe::AtomId>(i));
    bondTo.push_back(static_cast<pe::AtomId>((i + 1) % 40));
  }
  std::vector<int> types(ids.size(), 1);
  types[2] = 0;
  types[2] = 2;
  universe.addAtoms(ids,
                    types,
                    coords,
                    coords,
                    coords,
                    std::vector<int>(ids.size(), 0),
                    std::vector<int>(ids.size(), 0),
                    std::vector<int>(ids.size(), 0));
  bondFrom.push_back(2);
  bondTo.push_back(0);
  bondFrom.push_back(0);
  bondTo.push_back(2);
  universe.addBonds(bondFrom, bondTo);

  CHECK(universe.getNrOfBonds() == bondFrom.size());
  CHECK(universe.getNrOfAtoms() == ids.size());

  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements;
  entanglements.pairOfAtom = std::vector<long int>(ids.size(), -1);

  SECTION("Phantom")
  {
    pcm::MEHPSimulator fb1_phantom =
      pcm::MEHPSimulator(universe, entanglements);
    pcm::MEHPSimulator fb2_phantom =
      pcm::MEHPSimulator(universe, entanglements);
    CHECK_THAT(fb1_phantom.getGammaFactors(1.0).mean(),
               Catch::Matchers::WithinAbs(
                 fb2_phantom.getGammaFactors(1.0).mean(), 1e-6));
    CHECK_THAT(fb1_phantom.getResidual(),
               Catch::Matchers::WithinRel(fb2_phantom.getResidual(), 1e-6));

    Eigen::Vector3d relevantStrandVector =
      fb2_phantom.getNetwork().evaluateStrandVector(
        fb2_phantom.getCurrentDisplacements(), 3);
    CHECK(relevantStrandVector.isApprox(
      Eigen::Vector3d(40. - 2., 40. - 2., 40. - 2.)));
  }

  SECTION("Entanglements through the box")
  {
    entanglements.pairsOfAtoms.push_back(std::make_pair(3, 24));
    entanglements.pairsOfAtoms.push_back(std::make_pair(5, 14));
    entanglements.pairOfAtom[3] = 0;
    entanglements.pairOfAtom[24] = 0;
    entanglements.pairOfAtom[5] = 1;
    entanglements.pairOfAtom[14] = 1;

    pcm::MEHPSimulator fb1 = pcm::MEHPSimulator(universe, entanglements);
    pcm::MEHPSimulator fb2 = pcm::MEHPSimulator(universe, entanglements);

    pcm::MEHPNetwork net2 = fb2.getNetwork();
    pcm::MEHPNetwork net1 = fb1.getNetwork();

    CHECK(fb2.getCurrentDisplacements().isZero());
    CHECK(fb1.getCurrentDisplacements().isZero());

    CHECK_FALSE(net1.springBoxOffset.isZero());
    CHECK_FALSE(net2.springBoxOffset.isZero());
    CHECK(net1.nrOfLinks == 4); // 2x crosslink (0, 2), 2x entanglement link
    CHECK(net1.nrOfNodes == 2);
    CHECK(net2.nrOfLinks == 4); // 2x junction-link (0, 2), 2x entanglement link
    CHECK(net2.nrOfNodes == 2);
    CHECK(net2.oldAtomIds[0] == 0);
    CHECK(net2.oldAtomIds[1] == 2);
    CHECK(net2.oldAtomIds[2] == -1);
    CHECK(net2.oldAtomIds[3] == -1);
    CHECK(net2.linkIsEntanglement[2]);
    CHECK(net2.linkIsEntanglement[3]);

    CHECK(net1.coordinates.segment(0, 3).isZero());
    CHECK(net2.coordinates.segment(0, 3).isZero());
    CHECK(net1.coordinates.segment(3 * 1, 3).isApprox(
      net2.coordinates.segment(3 * 1, 3)));
    REQUIRE(net1.nrOfLinks == net2.nrOfLinks);
    REQUIRE(net1.nrOfSprings == net2.nrOfSprings);
    CHECK(net2.nrOfSprings == 8);
    CHECK(net2.nrOfStrands == 4);

    CHECK_THAT(
      fb1.getResiduals().segment<3>(3 * 1).norm(),
      Catch::Matchers::WithinRel(fb2.getResiduals().segment<3>(3 * 1).norm()));

    Eigen::ArrayXi expectedA =
      Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(net2.nrOfSprings));
    expectedA << 0, 1, 1, 1, 2, 3, 3, 2;
    CHECK(net2.springIndexA.isApprox(expectedA));
    Eigen::ArrayXi expectedB =
      Eigen::ArrayXi::Zero(static_cast<Eigen::Index>(net2.nrOfSprings));
    expectedB << 1, 0, 0, 2, 3, 3, 2, 0;
    CHECK(net2.springIndexB.isApprox(expectedB));
    Eigen::VectorXd springVectors2 =
      net2.evaluateSpringVectors(fb2.getCurrentDisplacements());
    for (const Eigen::Index springIdx : { 0, 1, 2 }) {
      CHECK(springVectors2.segment(springIdx * 3, 3)
              .cwiseAbs()
              .isApproxToConstant(2. - 0.));
    }
    CHECK(springVectors2.segment(5 * 3, 3).isApproxToConstant(10.));
    CHECK(springVectors2.segment(6 * 3, 3).isApproxToConstant(23.5 - 14.5));
    CHECK(springVectors2.segment(7 * 3, 3).isApproxToConstant(40. - 23.5));
    Eigen::Vector3d relevantStrandVector =
      net2.evaluateStrandVector(fb2.getCurrentDisplacements(), 3);
    CHECK(relevantStrandVector.isApprox(
      Eigen::Vector3d(40. - 2., 40. - 2., 40. - 2.)));

    CHECK_THAT(
      fb1.getGammaFactors(1.0).mean(),
      Catch::Matchers::WithinRel(fb2.getGammaFactors(1.0).mean(), 1e-5));
    CHECK_THAT(fb1.getResidual(),
               Catch::Matchers::WithinRel(fb2.getResidual(), 1e-5));

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.maxNrOfSteps = 25000;
    slCfg.xtol = 1e-13;
    slCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    slCfg.inactiveRemovalCutoff = 1e-12;
    slCfg.doInnerIterations = true;
    slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
    slCfg.oneOverSpringPartitionUpperLimit = -1.0;
    slCfg.slipMode = pcm::SlipMode::FIXED;
    fb1.run(slCfg);
    fb2.run(pcm::MEHPLinearSolverConfig{});

    CHECK_THAT(fb1.getResidual(),
               Catch::Matchers::WithinAbs(fb2.getResidual(), 1e-6));
    Eigen::VectorXd g1 = fb1.getGammaFactors(1.0);
    Eigen::VectorXd g2 = fb2.getGammaFactors(1.0);
    CHECK_THAT(g1.mean(), Catch::Matchers::WithinRel(g2.mean(), 1e-3));

    Eigen::VectorXd finalPositions1 =
      net1.coordinates + fb1.getCurrentDisplacements();
    Eigen::VectorXd finalPositions2 =
      net2.coordinates + fb2.getCurrentDisplacements();
    Eigen::VectorXd springVectorsAfter1 =
      net1.evaluateSpringVectors(fb1.getCurrentDisplacements());
    Eigen::VectorXd springVectorsAfter2 =
      net2.evaluateSpringVectors(fb2.getCurrentDisplacements());
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(net2.nrOfLinks);
         ++i) {
      CHECK(finalPositions1.segment(3 * i, 3).isApproxToConstant(
        finalPositions1[3 * i]));
      CHECK(finalPositions2.segment(3 * i, 3).isApproxToConstant(
        finalPositions2[3 * i]));
      CHECK(springVectorsAfter1.segment(3 * i, 3).isApproxToConstant(
        springVectorsAfter1[3 * i]));
      CHECK(springVectorsAfter2.segment(3 * i, 3).isApproxToConstant(
        springVectorsAfter2[3 * i]));
    }

    CHECK(fb2.getSolubleWeightFraction() == 0.);
    CHECK(fb1.getSolubleWeightFraction() == 0.);

    CHECK(springVectorsAfter2.segment(0 * 3, 3).isApprox(
      -1. * springVectorsAfter2.segment(1 * 3, 3)));
    CHECK(springVectorsAfter2.segment(1 * 3, 3).isApprox(
      springVectorsAfter2.segment(2 * 3, 3)));

    // from Mathematica solution
    CHECK_THAT(finalPositions1[3 * 0] - finalPositions1[3 * 1],
               Catch::Matchers::WithinRel(-0.45977, 1e-3));
    CHECK_THAT(finalPositions1[3 * 1] - finalPositions1[3 * 2],
               Catch::Matchers::WithinRel(-1.14943, 1e-3));
    CHECK_THAT(finalPositions1[3 * 2] - finalPositions1[3 * 3],
               Catch::Matchers::WithinRel(-1.66667, 1e-3));

    CHECK_THAT(finalPositions2[3 * 0] - finalPositions2[3 * 1],
               Catch::Matchers::WithinRel(-0.45977, 1e-3));
    CHECK_THAT(finalPositions2[3 * 1] - finalPositions2[3 * 2],
               Catch::Matchers::WithinRel(-1.14943, 1e-3));
    CHECK_THAT(finalPositions2[3 * 2] - finalPositions2[3 * 3],
               Catch::Matchers::WithinRel(-1.66667, 1e-3));

    CHECK_NOTHROW(fb2.validateNetwork());
  }

  SECTION("Entanglements through the box, direct copy of network")
  {
    entanglements.pairsOfAtoms.push_back(std::make_pair(3, 24));
    entanglements.pairsOfAtoms.push_back(std::make_pair(5, 14));
    entanglements.pairOfAtom[3] = 0;
    entanglements.pairOfAtom[24] = 0;
    entanglements.pairOfAtom[5] = 1;
    entanglements.pairOfAtom[14] = 1;

    pcm::MEHPSimulator fb1 = pcm::MEHPSimulator(universe, entanglements);
    pcm::MEHPNetwork net1 = fb1.getNetwork();
    Eigen::VectorXd partitions = fb1.getSpringPartitions();

    pcm::MEHPSimulator fb2 = pcm::MEHPSimulator(net1);
    pcm::MEHPNetwork net2 = fb2.getNetwork();

    CHECK_THAT(
      fb1.getGammaFactors(1.0).mean(),
      Catch::Matchers::WithinRel(fb2.getGammaFactors(1.0).mean(), 1e-5));
    CHECK_THAT(fb1.getResidual(),
               Catch::Matchers::WithinRel(fb2.getResidual(), 1e-5));
    for (size_t i = 0; i < net2.nrOfLinks; ++i) {
      CHECK_THAT(
        fb1.getResiduals().segment<3>(3 * static_cast<Eigen::Index>(i)).norm(),
        Catch::Matchers::WithinRel(
          fb2.getResiduals()
            .segment<3>(3 * static_cast<Eigen::Index>(i))
            .norm(),
          1e-5));
    }
    for (size_t i = 0; i < net2.nrOfSprings; ++i) {
      Eigen::Vector3d springVec1 =
        net1.evaluateSpringVector(fb1.getCurrentDisplacements(), i);
      Eigen::Vector3d springVec2 =
        net2.evaluateSpringVector(fb2.getCurrentDisplacements(), i);
      for (Eigen::Index dir = 0; dir < 3; ++dir) {
        CHECK_THAT(springVec1[dir],
                   Catch::Matchers::WithinRel(springVec2[dir], 1e-5));
      }
    }

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.maxNrOfSteps = 25000;
    slCfg.xtol = 1e-13;
    slCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    slCfg.inactiveRemovalCutoff = 1e-12;
    slCfg.doInnerIterations = true;
    slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
    slCfg.oneOverSpringPartitionUpperLimit = -1.0;
    slCfg.slipMode = pcm::SlipMode::FIXED;
    fb1.run(slCfg);
    fb2.run(pcm::MEHPLinearSolverConfig{});

    CHECK_THAT(
      fb1.getGammaFactors(1.0).mean(),
      Catch::Matchers::WithinRel(fb2.getGammaFactors(1.0).mean(), 1e-5));
    CHECK_THAT(fb1.getResidualNorm(),
               Catch::Matchers::WithinAbs(fb2.getResidual(), 1e-5));
    for (size_t i = 0; i < net2.nrOfLinks; ++i) {
      CHECK_THAT(
        fb1.getResiduals().segment<3>(3 * static_cast<Eigen::Index>(i)).norm(),
        Catch::Matchers::WithinAbs(
          fb2.getResiduals()
            .segment<3>(3 * static_cast<Eigen::Index>(i))
            .norm(),
          1e-5));
    }
    for (size_t i = 0; i < net2.nrOfSprings; ++i) {
      Eigen::Vector3d springVec1 =
        net1.evaluateSpringVector(fb1.getCurrentDisplacements(), i);
      Eigen::Vector3d springVec2 =
        net2.evaluateSpringVector(fb2.getCurrentDisplacements(), i);
      for (Eigen::Index dir = 0; dir < 3; ++dir) {
        CHECK_THAT(springVec1[dir],
                   Catch::Matchers::WithinRel(springVec2[dir], 1e-5));
      }
    }
    fb2.setCurrentDisplacements(fb1.getCurrentDisplacements());
    CHECK(
      fb2.getCurrentDisplacements().isApprox(fb1.getCurrentDisplacements()));
    CHECK(fb1.getSpringPartitions().isApprox(partitions));
    CHECK(fb2.getNetwork().coordinates.isApprox(fb1.getNetwork().coordinates));
    CHECK(fb2.getNetwork().springBoxOffset.isApprox(
      fb1.getNetwork().springBoxOffset));
    CHECK(
      net2.evaluateSpringVectors(fb2.getCurrentDisplacements())
        .isApprox(net1.evaluateSpringVectors(fb1.getCurrentDisplacements())));
    CHECK_THAT(
      fb1.getGammaFactors(1.0).mean(),
      Catch::Matchers::WithinRel(fb2.getGammaFactors(1.0).mean(), 1e-5));
    CHECK_NOTHROW(fb2.validateNetwork());
  }
}

TEST_CASE("MEHPFB2 Conversion test of small grid",
          "[analysis][MEHPSimulator][StructureConversion]")
{
  std::cout << "Running test \"MEHPFB2 Conversion test of small grid\""
            << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  std::vector<double> coordsX;
  std::vector<double> coordsY;
  std::vector<pe::AtomId> ids;
  std::vector<pe::AtomId> bondFrom;
  std::vector<pe::AtomId> bondTo;

  for (size_t y = 0; y < 2; ++y) {
    for (size_t i = 0; i < 10; ++i) {
      coordsX.push_back(static_cast<double>(i));
      coordsY.push_back(static_cast<double>(y) * 5.);
      assert(ids.size() == y * 10 + i);
      ids.push_back(static_cast<pe::AtomId>(y * 10 + i));
      bondFrom.push_back(static_cast<pe::AtomId>(y * 10 + i));
      bondTo.push_back(static_cast<pe::AtomId>(y * 10 + ((i + 1) % 10)));
    }
  }
  for (size_t x = 0; x < 2; ++x) {
    for (size_t i = 1; i < 10; ++i) {
      if (i != 5) {
        coordsX.push_back(static_cast<double>(x) * 5.);
        coordsY.push_back(static_cast<double>(i));
        ids.push_back(static_cast<pe::AtomId>(ids.size()));
      }
    }
  }
  std::vector<size_t> additionalBonds = {
    0,  20, 20, 21, 21, 22, 22, 23, 23, 10,
    10, 24, 24, 25, 25, 26, 26, 27, 27, 0, // "lower" line
    5,  28, 28, 29, 29, 30, 30, 31, 31, 15,
    15, 32, 32, 33, 33, 34, 34, 35, 35, 5 // "upper" line
  };
  for (size_t i = 0; i < additionalBonds.size(); ++i) {
    if (i % 2 == 0) {
      bondFrom.push_back(static_cast<pe::AtomId>(additionalBonds[i]));
    } else {
      bondTo.push_back(static_cast<pe::AtomId>(additionalBonds[i]));
    }
  }
  std::vector<int> types(ids.size(), 1);
  types[0] = 2;
  types[5] = 2;
  types[10] = 2;
  types[15] = 2;
  coordsX[0] += 0.1;
  coordsX[5] -= 0.1;
  coordsX[10] += 0.2;
  coordsX[15] -= 0.05;

  universe.addAtoms(ids,
                    types,
                    coordsX,
                    coordsY,
                    std::vector<double>(coordsX.size(), 0.),
                    std::vector<int>(ids.size(), 0),
                    std::vector<int>(ids.size(), 0),
                    std::vector<int>(ids.size(), 0));

  universe.addBonds(bondFrom, bondTo);

  CHECK(universe.getNrOfBonds() == bondFrom.size());
  CHECK(universe.getNrOfAtoms() == ids.size());

  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements;
  entanglements.pairOfAtom = std::vector<long int>(ids.size(), -1);

  SECTION("Phantom")
  {
    pcm::MEHPSimulator fb1_phantom =
      pcm::MEHPSimulator(universe, entanglements);
    pcm::MEHPSimulator fb2_phantom =
      pcm::MEHPSimulator(universe, entanglements);
    CHECK_THAT(fb1_phantom.getGammaFactors(1.0).mean(),
               Catch::Matchers::WithinAbs(
                 fb2_phantom.getGammaFactors(1.0).mean(), 1e-6));
    CHECK_THAT(fb1_phantom.getResidual(),
               Catch::Matchers::WithinRel(fb2_phantom.getResidual(), 1e-6));

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.slipMode = pcm::SlipMode::FIXED;
    fb1_phantom.run(slCfg);
    fb2_phantom.run(pcm::MEHPLinearSolverConfig{});

    CHECK_THAT(fb1_phantom.getResidual(), Catch::Matchers::WithinAbs(0., 1e-6));
    CHECK_THAT(fb2_phantom.getResidual(), Catch::Matchers::WithinAbs(0., 1e-6));
    CHECK_THAT(fb1_phantom.getGammaFactors(1.0).mean(),
               Catch::Matchers::WithinAbs(
                 fb2_phantom.getGammaFactors(1.0).mean(), 1e-6));

    pcm::MEHPNetwork net2 = fb2_phantom.getNetwork();
    pcm::MEHPNetwork net1 = fb1_phantom.getNetwork();

    CHECK(net1.nrOfLinks == 4);
    CHECK(net2.nrOfLinks == 4);
    CHECK(net1.nrOfNodes == 4);
    CHECK(net2.nrOfNodes == 4);
    CHECK(net2.getNeighbourLinkIndices(0).size() == 4);
    CHECK(net2.getNeighbourLinkIndices(1).size() == 4);
    CHECK(net2.getNeighbourLinkIndices(2).size() == 4);
    CHECK(net2.getNeighbourLinkIndices(3).size() == 4);
    CHECK_FALSE(net1.springBoxOffset.isZero());
    CHECK_FALSE(net2.springBoxOffset.isZero());
    CHECK(net2.nrOfStrands == 8);
    CHECK(net2.nrOfSprings == net2.nrOfStrands);
    CHECK(net1.nrOfSprings == 8);
    CHECK(fb1_phantom.getNrOfActiveSprings() == net1.nrOfSprings);
    CHECK(fb2_phantom.getNrOfActiveSprings() == net2.nrOfSprings);
    CHECK(fb2_phantom.getNrOfActiveStrands() == net2.nrOfStrands);
    CHECK(fb2_phantom.getNrOfActiveNodes() == net2.nrOfNodes);
    CHECK(net2.springContourLength.isApproxToConstant(5.));

    Eigen::VectorXd displacements = fb2_phantom.getCurrentDisplacements();
    CHECK(net2.breakTooLongStrands(displacements, 100.) == 0);
    CHECK(net2.breakTooLongStrands(displacements, 1e-9) == 8);
    CHECK(net2.nrOfSprings == 0);
    CHECK_NOTHROW(net2.validate(displacements));
    CHECK_NOTHROW(net2.displaceToMeanPosition(displacements, size_t{ 0 }));
    CHECK_NOTHROW(net2.displaceToMeanPosition(displacements));
  }

  SECTION("Entangled")
  {
    entanglements.pairsOfAtoms.push_back(std::make_pair(3, 13));
    entanglements.pairsOfAtoms.push_back(std::make_pair(16, 32));
    entanglements.pairOfAtom[3] = 0;
    entanglements.pairOfAtom[13] = 0;
    entanglements.pairOfAtom[16] = 1;
    entanglements.pairOfAtom[32] = 1;

    pcm::MEHPSimulator fb1 = pcm::MEHPSimulator(universe, entanglements);
    pcm::MEHPSimulator fb2 = pcm::MEHPSimulator(universe, entanglements);

    pcm::MEHPNetwork net2 = fb2.getNetwork();
    pcm::MEHPNetwork net1 = fb1.getNetwork();

    CHECK(fb2.getCurrentDisplacements().isZero());
    CHECK(fb1.getCurrentDisplacements().isZero());
    CHECK(net1.nrOfNodes == 4);
    CHECK(net2.nrOfNodes == 4);
    CHECK(fb2.getNumParticles() == fb2.getNumAtoms());
    CHECK(fb2.getNumAtoms() == 4);
    CHECK(fb2.getNumParticles() == net1.nrOfNodes);
    CHECK(fb2.getNrOfActiveSprings() == net2.nrOfSprings);
    CHECK(fb1.getNrOfActiveSprings() == net1.nrOfSprings);

    CHECK_FALSE(net1.springBoxOffset.isZero());
    CHECK_FALSE(net2.springBoxOffset.isZero());
    REQUIRE(net1.nrOfSprings == net2.nrOfSprings);
    CHECK(net2.nrOfSprings == 12);
    CHECK(net2.nrOfStrands == 8);

    for (size_t strandIdx = 0; strandIdx < net2.nrOfStrands; ++strandIdx) {
      Eigen::Vector3d strandVector =
        net2.evaluateStrandVector(fb2.getCurrentDisplacements(), strandIdx);
      CHECK_THAT(strandVector.squaredNorm(),
                 Catch::Matchers::WithinAbs(5 * 5. + 0 + 0, 3));
    }
    CHECK_THAT(net2.springBoxOffset.cwiseAbs().maxCoeff(),
               Catch::Matchers::WithinRel(10., 1e-6));
    CHECK_THAT(
      fb1.getGammaFactors(1.0).mean(),
      Catch::Matchers::WithinRel(fb2.getGammaFactors(1.0).mean(), 1e-2));
    CHECK_THAT(fb1.getResidualNorm(),
               Catch::Matchers::WithinRel(fb2.getResidual(), 1e-1));

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.maxNrOfSteps = 25000;
    slCfg.xtol = 1e-13;
    slCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    slCfg.inactiveRemovalCutoff = 1e-12;
    slCfg.doInnerIterations = true;
    slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
    slCfg.oneOverSpringPartitionUpperLimit = -1.0;
    slCfg.slipMode = pcm::SlipMode::FIXED;
    fb1.run(slCfg);
    fb2.run(pcm::MEHPLinearSolverConfig{});

    CHECK_THAT(fb1.getResidualNorm(),
               Catch::Matchers::WithinAbs(fb2.getResidual(), 1e-6));
    Eigen::VectorXd g1 = fb1.getGammaFactors(1.0);
    Eigen::VectorXd g2 = fb2.getGammaFactors(1.0);
    CHECK_THAT(g1.mean(), Catch::Matchers::WithinRel(g2.mean(), 1e-3));
    CHECK(fb2.getNrOfActiveSprings() == net2.nrOfSprings);
    CHECK(fb1.getNrOfActiveSprings() == net1.nrOfSprings);

    CHECK(fb2.getSolubleWeightFraction() == 0.);
    CHECK(fb1.getSolubleWeightFraction() == 0.);
  }

  SECTION("Entangled, direct copy of network")
  {
    entanglements.pairsOfAtoms.push_back(std::make_pair(3, 13));
    entanglements.pairsOfAtoms.push_back(std::make_pair(16, 32));
    entanglements.pairOfAtom[3] = 0;
    entanglements.pairOfAtom[13] = 0;
    entanglements.pairOfAtom[16] = 1;
    entanglements.pairOfAtom[32] = 1;

    pcm::MEHPSimulator fb1 = pcm::MEHPSimulator(universe, entanglements);
    pcm::MEHPNetwork net1 = fb1.getNetwork();

    pcm::MEHPSimulator fb2 = pcm::MEHPSimulator(net1);

    CHECK(fb2.getResiduals().segment<3>(0).isApprox(
      fb1.getResiduals().segment<3>(0)));
    CHECK(fb2.getNetwork()
            .evaluateStressTensorForLinks(
              { 0 }, fb2.getCurrentDisplacements(), 1.0, false, -1.0)
            .isApprox(fb1.getNetwork().evaluateStressTensorForLinks(
              { 0 }, fb1.getCurrentDisplacements(), 1.0, false, -1.0)));
    std::vector<size_t> allLinks1(fb1.getNrOfLinks());
    std::iota(allLinks1.begin(), allLinks1.end(), 0);
    std::vector<size_t> allLinks2(fb2.getNrOfLinks());
    std::iota(allLinks2.begin(), allLinks2.end(), 0);
    CHECK(fb2.getNetwork()
            .evaluateStressTensorForLinks(
              allLinks2, fb2.getCurrentDisplacements(), 1.0, false, -1.0)
            .isApprox(fb1.getNetwork().evaluateStressTensorForLinks(
              allLinks1, fb1.getCurrentDisplacements(), 1.0, false, -1.0)));
    CHECK(fb2.getStressTensor().isApprox(fb1.getStressTensor()));
    CHECK_THAT(
      fb1.getGammaFactors(1.0).mean(),
      Catch::Matchers::WithinRel(fb2.getGammaFactors(1.0).mean(), 1e-3));
    CHECK_THAT(fb1.getResidualNorm(),
               Catch::Matchers::WithinRel(fb2.getResidual(), 1e-3));

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.maxNrOfSteps = 25000;
    slCfg.xtol = 1e-13;
    slCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    slCfg.inactiveRemovalCutoff = 1e-12;
    slCfg.doInnerIterations = true;
    slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
    slCfg.oneOverSpringPartitionUpperLimit = -1.0;
    slCfg.slipMode = pcm::SlipMode::FIXED;
    fb1.run(slCfg);
    fb2.run(pcm::MEHPLinearSolverConfig{});

    CHECK_THAT(fb1.getResidualNorm(),
               Catch::Matchers::WithinAbs(fb2.getResidual(), 1e-6));
    Eigen::VectorXd g1 = fb1.getGammaFactors(1.0);
    Eigen::VectorXd g2 = fb2.getGammaFactors(1.0);
    CHECK_THAT(g1.mean(), Catch::Matchers::WithinRel(g2.mean(), 1e-3));
  }
}

TEST_CASE("MEHPFB2 Basic deformation test", "[analysis][MEHPSimulator][Box]")
{
  std::cout << "Running test \"MEHPFB2 Basic deformation test\"" << std::endl;

  const std::string suspectedPath = std::string(PYLIMER_TEST_FIXTURES_DIR);
  REQUIRE(std::filesystem::exists(suspectedPath));

  SECTION("Non-empty universe")
  {
    std::string inputFile =
      suspectedPath +
      "/structure/3d-diamond-lattice_3x3x3_a_23_d_3_v_0.structure.out";
    REQUIRE(std::filesystem::exists(inputFile));
    pe::UniverseSequence universeSequence = pe::UniverseSequence();
    REQUIRE(universeSequence.getLength() == 0);
    universeSequence.initializeFromDataSequence({ { inputFile } });
    REQUIRE(universeSequence.getLength() == 1);
    pe::Universe universe = universeSequence.atIndex(0);

    pcm::MEHPSimulator fb2 = pcm::MEHPSimulator(universe);
    double residualBeforeDeformation = fb2.getResidual();
    pe::Box prevBox = universe.getBox();
    pe::Box newBox = pe::Box(prevBox.getLowX() * 0.9,
                             prevBox.getHighX() * 1.1,
                             prevBox.getLowY(),
                             prevBox.getHighY(),
                             prevBox.getLowZ(),
                             prevBox.getHighZ());
    fb2.deformTo(newBox);
    double residualAfterDeformation = fb2.getResidual();
    CHECK(residualBeforeDeformation < residualAfterDeformation);
  }
}

TEST_CASE("MEHPFB2 Basic conversion test with entanglements",
          "[analysis][MEHPSimulator][StructureConversion]")
{
  std::cout
    << "Running test \"MEHPFB2 Basic conversion test with entanglements\""
    << std::endl;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);

  std::vector<pe::AtomId> ids = { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 };
  std::vector<int> types(ids.size(), 1);
  std::vector<double> coordsX = { 0., 1., 2., 3., 4., 5., 6., 7., 8., 9. };
  std::vector<int> ns(ids.size(), 0);

  universe.addAtoms(ids, types, coordsX, coordsX, coordsX, ns, ns, ns);
  universe.addBonds({ 0, 1, 2, 3, 4, 5, 6, 7, 8 },
                    { 1, 2, 3, 4, 5, 6, 7, 8, 9 });

  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements;
  entanglements.pairOfAtom = std::vector<long int>(ids.size(), -1);
  entanglements.pairsOfAtoms.push_back(std::make_pair(1, 5));
  entanglements.pairOfAtom[1] = 0;
  entanglements.pairOfAtom[5] = 0;
  entanglements.pairsOfAtoms.push_back(std::make_pair(2, 4));
  entanglements.pairOfAtom[2] = 1;
  entanglements.pairOfAtom[4] = 1;

  const pcm::EntanglementMode entMode = GENERATE(
    pcm::EntanglementMode::MERGED_LINKS, pcm::EntanglementMode::SPRING);
  CAPTURE(entMode);

  pcm::MEHPSimulator fb2 =
    pcm::MEHPSimulator(universe, entanglements, 2, entMode);
  CHECK_NOTHROW(fb2.validateNetwork());

  pcm::MEHPNetwork net = fb2.getNetwork();
  if (entMode == pcm::EntanglementMode::MERGED_LINKS) {
    CHECK(net.nrOfLinks == 4);
    CHECK(net.nrOfNodes == 2);
    CHECK(net.nrOfStrands == 1);
    CHECK(net.nrOfSprings == 5);
    CHECK_THAT(net.oldAtomIds,
               Catch::Matchers::RangeEquals(std::vector<long>{ 0, -1, -1, 9 }));
    CHECK(net.linkIsEntanglement[1]);
    CHECK(net.linkIsEntanglement[2]);
    CHECK(fb2.getNumExtraAtoms() == entanglements.pairsOfAtoms.size());
  } else {
    CHECK(net.nrOfLinks == 6);
    CHECK(net.nrOfNodes == 2);
    CHECK(net.nrOfStrands == 3);
    CHECK(net.nrOfSprings == 7);
    CHECK_THAT(
      net.oldAtomIds,
      Catch::Matchers::RangeEquals(std::vector<long>{ 0, -1, -1, -1, -1, 9 }));
    CHECK(net.linkIsEntanglement[1]);
    CHECK(net.linkIsEntanglement[2]);
    CHECK(net.linkIsEntanglement[3]);
    CHECK(net.linkIsEntanglement[4]);
    CHECK(fb2.getNumExtraBonds() == entanglements.pairsOfAtoms.size());
    CHECK(fb2.getNumExtraAtoms() == entanglements.pairsOfAtoms.size() * 2);
  }
}

TEST_CASE("Selective MC Generated Structure Solves",
          "[MEHPSimulator][MCUniverseGenerator][long]")
{
  double scaleDownBy = 1. / 10.;

  pylimer_tools::utils::MCUniverseGenerator generator =
    pylimer_tools::utils::MCUniverseGenerator(
      21.118005279044613 / std::cbrt(scaleDownBy),
      21.118005279044613 / std::cbrt(scaleDownBy),
      21.118005279044613 / std::cbrt(scaleDownBy));
  generator.setMeanSquaredBeadDistance(1.0647);
  generator.addRandomlyFunctionalizedStrands(
    2,
    std::vector<int>(2, static_cast<int>(217 / scaleDownBy)),
    7 * 0.9407504937458855,
    1,
    2,
    1);
  int nStrands = static_cast<int>(886 / scaleDownBy);
  generator.addStrands(static_cast<size_t>(nStrands),
                       std::vector<int>(static_cast<size_t>(nStrands), 318),
                       1);
  generator.useZScoreMaxDistance(2.);
  CHECK_NOTHROW(generator.linkStrandsToConversion(0.12327785585899244));

  pcm::MEHPSimulator fb2 = generator.getMEHPSimulator();
  CHECK_NOTHROW(fb2.validateNetwork());
  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  cfg.inactiveRemovalCutoff = 1e-5;
  cfg.solver = pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG;
  fb2.run(cfg);
  CHECK(fb2.getPressure() < 1e-3);
}

TEST_CASE("All MEHP Force Balance2 vs. Force Relaxation Phantom Comparisons",
          "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"MEHP Force Balance2 vs. Force Relaxation "
               "Phantom Comparisons\""
            << std::endl;

  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::vector<std::string> files = {
    "3d-diamond-lattice_10x10x10_a_3_d_0.85_imperfect.structure.out",
    "3d-diamond-lattice_10x10x10_a_3_d_0.85_v_0.V-fixed.structure.out",
    "3d-diamond-lattice_3x3x3_a_23_d_3_v_0.structure.out",
    "3d-diamond-lattice_5x5x5_a_3_d_0.85_imperfect.structure.out",
    "3d-diamond-lattice_5x5x5_a_3_d_0.85_v_0.V-fixed.structure.out",
    "crosslinked_M10000_N39_p_0.9.out",
    "crosslinked_p_0.98_melt_100_a_3_50_xlinks_v_14.converted.structure.out-"
    "equilibration_do_crosslink.structure.out",
    "crosslinked_p_0.98_melt_100_a_38_50_xlinks_v_22.structure.out-"
    "equilibration_do_crosslink.structure.out",
    "crosslinked_p_0.99145_0.99145_melt_10000_a_3_5000_xlinks_v_1.V-fixed."
    "structure.out-equilibration_do_crosslink.structure.out",
    "crosslinked_p_1_0.5_melt_100_a_158_100_xlinks_v_13.V-fixed.structure."
    "out-"
    "equilibration_do_crosslink.structure.out",
    "crosslinked_p_1_1_melt_100_a_3_50_xlinks_v_1.V-fixed.structure.out-"
    "finish_"
    "crosslinking.structure.out",
    "equil_phantom_hexa_lattice_60x60_25_bx_sqrtNbsqrt0.333_2d_t_7500001."
    "structure.out",
    "mc_own-si_pdms_crosslinked_melt_464_a_77_r_1.71_wsol_0.0114_f_4_v_1."
    "structure.out",
    "melt_213_a_47_106_xlinks_v_1.structure.out",
    "melt_83_a_100.structure.out",
    "network_100_a_46.structure.out",
    "network_p_1_100_a_38_50_xlinks.structure.out",
    "square_lattice_2x2_a_5.2d.structure.out",
    "xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out",
    "xlinked_1e4_a_28_f_3_p_0.151515151515152.structure.out"
  };

#define CHECK_THAT_OR_ZERO(expr, otherExpr)                                    \
  if (std::abs(expr) < 1e-5) {                                                 \
    CHECK(std::abs(otherExpr) < 2e-5);                                         \
  } else {                                                                     \
    CHECK_THAT(                                                                \
      expr,                                                                    \
      Catch::Matchers::WithinRel(otherExpr, 1e-2)); /** allow 1% deviation */  \
  }

  const std::string file = GENERATE_COPY(from_range(files));
  INFO("Processing file: " << file);
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  const std::string inputFile = suspectedPath + "/structure/" + file;
  if (!std::filesystem::exists(inputFile)) {
    SKIP("Optional fixture file not found: " << inputFile);
  }

  std::cout << "Processing file: " << file << std::endl;

  if (file == "melt_83_a_100.structure.out") {
    universeSeq.setDataFileAtomStyle(
      { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
  }
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  pcm::MEHPSimulator forceBalance2 = pcm::MEHPSimulator(universe);

  pcm::MEHPSimulator forceRelaxation =
    pcm::MEHPSimulator(universe,
                       {},
                       2,
                       pcm::EntanglementMode::NONE,
                       nullptr,
                       false,
                       true,
                       false,
                       false);

  auto start_fb2 = std::chrono::high_resolution_clock::now();
  pcm::MEHPLinearSolverConfig linCfg;
  linCfg.residualReduction = 1e-12;
  forceBalance2.run(linCfg);
  auto end_fb2 = std::chrono::high_resolution_clock::now();
  auto duration_fb2 =
    std::chrono::duration_cast<std::chrono::microseconds>(end_fb2 - start_fb2);
  std::cout << "Time of Force Balance 2: "
            << std::format("{:.3f} ms",
                           static_cast<double>(duration_fb2.count()) / 1000.0)
            << " " << std::endl;

  pcm::MEHPNonlinearSolverConfig nlCfg;
  nlCfg.algorithm = pcm::NonlinearSolverAlgorithm::LD_MMA;
  nlCfg.maxNrOfSteps = 50000;
  nlCfg.xtol = 1e-17;
  nlCfg.ftol = 1e-17;
  auto start_fr = std::chrono::high_resolution_clock::now();
  forceRelaxation.run(nlCfg);
  for (int rerun = 0; rerun < 20 && forceRelaxation.getResidual() > 1e-5;
       ++rerun) {
    forceRelaxation.run(nlCfg);
  }
  auto end_fr = std::chrono::high_resolution_clock::now();
  auto duration_fr =
    std::chrono::duration_cast<std::chrono::microseconds>(end_fr - start_fr);
  std::cout << "Time of Force Relaxation: "
            << std::format("{:.3f} ms",
                           static_cast<double>(duration_fr.count()) / 1000.0)
            << " " << std::endl;

  CHECK_THAT_OR_ZERO(forceBalance2.getGammaFactors(1.).sum(),
                     forceRelaxation.getGammaFactors(1.).sum());
  CHECK_THAT_OR_ZERO(forceBalance2.getStressTensor().trace(),
                     forceRelaxation.getStressTensor().trace());
  CHECK_THAT_OR_ZERO(forceBalance2.getResidual(),
                     forceRelaxation.getResidual());
  CHECK_THAT_OR_ZERO(forceBalance2.getSolubleWeightFraction(),
                     forceRelaxation.getSolubleWeightFraction());
  CHECK_THAT_OR_ZERO(forceBalance2.getDanglingWeightFraction(),
                     forceRelaxation.getDanglingWeightFraction());

#undef CHECK_THAT_OR_ZERO
}

TEST_CASE("All MEHP Force Balance 1 vs. 2 Comparisons with Entanglements and "
          "Simplification",
          "[analysis][MEHPSimulator][long]")
{
  std::cout << "Running test \"All MEHP Force Balance 1 vs. 2 Comparisons with "
               "Entanglements and Simplification\""
            << std::endl;

  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::vector<std::string> files = {
    "3d-diamond-lattice_10x10x10_a_3_d_0.85_imperfect.structure.out",
    "3d-diamond-lattice_10x10x10_a_3_d_0.85_v_0.V-fixed.structure.out",
    "3d-diamond-lattice_3x3x3_a_23_d_3_v_0.structure.out",
    "3d-diamond-lattice_5x5x5_a_3_d_0.85_imperfect.structure.out",
    "3d-diamond-lattice_5x5x5_a_3_d_0.85_v_0.V-fixed.structure.out",
    "crosslinked_M10000_N39_p_0.9.out",
    "crosslinked_p_0.98_melt_100_a_3_50_xlinks_v_14.converted.structure.out-"
    "equilibration_do_crosslink.structure.out",
    "crosslinked_p_0.98_melt_100_a_38_50_xlinks_v_22.structure.out-"
    "equilibration_do_crosslink.structure.out",
    "crosslinked_p_0.99145_0.99145_melt_10000_a_3_5000_xlinks_v_1.V-fixed."
    "structure.out-equilibration_do_crosslink.structure.out",
    "crosslinked_p_1_0.5_melt_100_a_158_100_xlinks_v_13.V-fixed.structure."
    "out-"
    "equilibration_do_crosslink.structure.out",
    "crosslinked_p_1_1_melt_100_a_3_50_xlinks_v_1.V-fixed.structure.out-"
    "finish_"
    "crosslinking.structure.out",
    "equil_phantom_hexa_lattice_60x60_25_bx_sqrtNbsqrt0.333_2d_t_7500001."
    "structure.out",
    "mc_own-si_pdms_crosslinked_melt_464_a_77_r_1.71_wsol_0.0114_f_4_v_1."
    "structure.out",
    "melt_213_a_47_106_xlinks_v_1.structure.out",
    "melt_83_a_100.structure.out",
    "network_100_a_46.structure.out",
    "network_p_1_100_a_38_50_xlinks.structure.out",
    "square_lattice_2x2_a_5.2d.structure.out",
    "xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out",
    "xlinked_1e4_a_28_f_3_p_0.151515151515152.structure.out"
  };

  const std::string file = GENERATE_COPY(from_range(files));
  INFO("Processing file: " << file);
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  const std::string inputFile = suspectedPath + "/structure/" + file;
  if (!std::filesystem::exists(inputFile)) {
    SKIP("Optional fixture file not found: " << inputFile);
  }

  std::cout << "Processing file: " << inputFile << std::endl;

  if (file == "melt_83_a_100.structure.out") {
    universeSeq.setDataFileAtomStyle(
      { pu::AtomStyle::HYBRID, pu::AtomStyle::BOND, pu::AtomStyle::EDPD });
  }
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglements(
        universe,
        static_cast<size_t>(0.005 *
                            static_cast<double>(universe.getNrOfAtoms())),
        2.5,
        0.,
        0,
        2,
        "t35ts33d",
        2,
        true,
        true);

  pcm::MEHPSimulator forceBalance2 = pcm::MEHPSimulator(
    universe, entanglements, 2, pcm::EntanglementMode::MERGED_LINKS);

  pcm::MEHPSimulator forceBalance = pcm::MEHPSimulator(
    universe, entanglements, 2, pcm::EntanglementMode::MERGED_LINKS);

#define CHECK_THAT_OR_ZERO(expr, otherExpr)                                    \
  if (std::abs(expr) < 1e-6) {                                                 \
    CHECK(std::abs(otherExpr) < 1e-6);                                         \
  } else {                                                                     \
    CHECK_THAT(expr, Catch::Matchers::WithinRel(otherExpr, 1e-3));             \
  }

  // validate initial values
  CHECK_THAT_OR_ZERO(forceBalance2.getGammaFactors(1.).sum(),
                     forceBalance.getGammaFactors(1.).sum());
  CHECK_THAT_OR_ZERO(forceBalance2.getStressTensor().trace(),
                     forceBalance.getStressTensor().trace());
  CHECK_THAT_OR_ZERO(forceBalance2.getResidual(), forceBalance.getResidual());

  pcm::MEHPSlipLinkSolverConfig slCfg;
  slCfg.maxNrOfSteps = 5000;
  slCfg.nonConvergenceBehaviour = pcm::NonConvergenceBehaviour::RETURN;
  slCfg.xtol = 1e-9 / std::max(forceBalance.getResidual(), 1.0);
  slCfg.initialResidualToUse = -1.;
  slCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  slCfg.inactiveRemovalCutoff = 1e-5;
  slCfg.doInnerIterations = false;
  slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
  slCfg.oneOverSpringPartitionUpperLimit = 1.0;
  slCfg.slipMode = pcm::SlipMode::FIXED;

  auto start_fr = std::chrono::high_resolution_clock::now();
  forceBalance.run(slCfg);
  auto end_fr = std::chrono::high_resolution_clock::now();
  auto duration_fr =
    std::chrono::duration_cast<std::chrono::microseconds>(end_fr - start_fr);
  std::cout << "Time of Force Balance 1: "
            << std::format("{:.3f} ms",
                           static_cast<double>(duration_fr.count()) / 1000.0)
            << " " << std::endl;

  pcm::MEHPLinearSolverConfig linCfg;
  linCfg.residualReduction = 1e-12;
  linCfg.simplificationMode =
    pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
  auto start_fb2 = std::chrono::high_resolution_clock::now();
  forceBalance2.run(linCfg);
  auto end_fb2 = std::chrono::high_resolution_clock::now();
  auto duration_fb2 =
    std::chrono::duration_cast<std::chrono::microseconds>(end_fb2 - start_fb2);
  std::cout << "Time of Force Balance 2: "
            << std::format("{:.3f} ms",
                           static_cast<double>(duration_fb2.count()) / 1000.0)
            << " " << std::endl;

  if (forceBalance.getExitReason() != pcm::ExitReason::MAX_STEPS) {
    CHECK_THAT_OR_ZERO(forceBalance2.getGammaFactors(1.).sum(),
                       forceBalance.getGammaFactors(1.).sum());
    CHECK_THAT_OR_ZERO(forceBalance2.getStressTensor().trace(),
                       forceBalance.getStressTensor().trace());
    CHECK_THAT_OR_ZERO(forceBalance2.getResidual(), forceBalance.getResidual());
    CHECK_THAT_OR_ZERO(forceBalance2.getSolubleWeightFraction(),
                       forceBalance.getSolubleWeightFraction());
    CHECK_THAT_OR_ZERO(forceBalance2.getDanglingWeightFraction(),
                       forceBalance.getDanglingWeightFraction());
    CHECK_THAT_OR_ZERO(forceBalance2.getActiveWeightFraction(),
                       forceBalance.getActiveWeightFraction());
  } else {
    std::cerr << "Force Balance 1 did not converge for file: " << inputFile
              << std::endl;
  }

  pcm::MEHPSimulator forceBalance21(forceBalance.getNetwork());
  forceBalance21.run(linCfg);
  CHECK_THAT_OR_ZERO(forceBalance21.getGammaFactors(1.).sum(),
                     forceBalance2.getGammaFactors(1.).sum());

  forceBalance21 = pcm::MEHPSimulator(forceBalance.getNetwork());
  pcm::MEHPLinearSolverConfig noSimpLinCfg;
  noSimpLinCfg.residualReduction = 1e-12;
  noSimpLinCfg.simplificationMode =
    pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  forceBalance21.run(noSimpLinCfg);
  CHECK_THAT_OR_ZERO(forceBalance21.getGammaFactors(1.).sum(),
                     forceBalance2.getGammaFactors(1.).sum());

#undef CHECK_THAT_OR_ZERO
}

TEST_CASE("All MEHPSimulator solvers solve simple melt systems",
          "[MEHPSimulator]")
{
  std::cout << "Running test \"All MEHPSimulator solvers solve simple melt "
               "systems\""
            << std::endl;

  size_t nrOfBeads = 30;
  size_t nrOfChains = 5;
  pe::Universe universe =
    pe::Universe(nrOfBeads * 10.0, nrOfBeads * 10.0, nrOfBeads * 10.0);
  for (size_t i = 0; i < nrOfChains; ++i) {
    pe::AtomId beadOffset = static_cast<pe::AtomId>(i * nrOfBeads);
    std::vector<pe::AtomId> atomIds(nrOfBeads);
    std::iota(atomIds.begin(), atomIds.end(), 1 + beadOffset);
    std::vector<double> coords(nrOfBeads);
    std::iota(
      coords.begin(), coords.end(), 1. + static_cast<double>(beadOffset));
    universe.addAtoms(atomIds,
                      std::vector<int>(nrOfBeads, 1),
                      coords,
                      coords,
                      coords,
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0));
    std::vector<pe::AtomId> bondFrom(nrOfBeads - 1);
    std::vector<pe::AtomId> bondTo(nrOfBeads - 1);
    std::iota(bondFrom.begin(), bondFrom.end(), 1 + beadOffset);
    std::iota(bondTo.begin(), bondTo.end(), 2 + beadOffset);
    universe.addBonds(bondFrom, bondTo);
  }
  CHECK(universe.getNrOfAtoms() == nrOfBeads * nrOfChains);
  CHECK(universe.getNrOfBonds() == (nrOfBeads - 1) * nrOfChains);
  universe.addBonds(
    { 1, 2, 1 }, { 1, 1, static_cast<pe::AtomId>(nrOfChains * nrOfBeads - 1) });

  const std::vector<pcm::SLESolver> solvers = {
    pcm::SLESolver::DEFAULT,
    pcm::SLESolver::SIMPLICIAL_LLT,
    pcm::SLESolver::SIMPLICIAL_LDLT,
    pcm::SLESolver::SPARSE_LU,
    pcm::SLESolver::SPARSE_QR,
#ifdef __APPLE__
    pcm::SLESolver::ACCELERATE_LLT,
    pcm::SLESolver::ACCELERATE_LDLT,
#endif
    pcm::SLESolver::GRADIENT_DESCENT,
    pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT,
    pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG,
    pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM,
#ifdef USE_METAL
    pcm::SLESolver::METAL_CG,
#endif
  };
  const pcm::SLESolver solver = GENERATE_COPY(from_range(solvers));
#ifdef USE_METAL
  if (solver == pcm::SLESolver::METAL_CG && !pcm::isMetalAvailable()) {
    SKIP("Metal is not available on this host");
  }
#endif
  INFO("Testing solver: " << solver << " ("
                          << pcm::SLESolverNames[static_cast<int>(solver)]
                          << ")");
  pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
  CHECK(forceBalancer.getNrOfSprings() == nrOfChains + 5);
  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  cfg.inactiveRemovalCutoff = 1e-6;
  cfg.solver = solver;
  CHECK_NOTHROW(forceBalancer.run(cfg));
  CHECK(forceBalancer.getNrOfSprings() == nrOfChains + 5);
  CHECK(forceBalancer.getNrOfActiveSprings() == 0);
}

TEST_CASE("All MEHPSimulator solvers solve simple network systems",
          "[MEHPSimulator]")
{
  std::cout << "Running test \"All MEHPSimulator solvers solve simple network "
               "systems\""
            << std::endl;

  size_t nrOfBeads = 30;
  size_t nrOfChains = 5;
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  for (size_t i = 0; i < nrOfChains; ++i) {
    pe::AtomId beadOffset = static_cast<pe::AtomId>(i * nrOfBeads);
    std::vector<pe::AtomId> atomIds(nrOfBeads);
    std::iota(atomIds.begin(), atomIds.end(), 1 + beadOffset);
    std::vector<double> coords(nrOfBeads);
    std::iota(
      coords.begin(), coords.end(), 1. + static_cast<double>(beadOffset));
    universe.addAtoms(atomIds,
                      std::vector<int>(nrOfBeads, 1),
                      coords,
                      coords,
                      coords,
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0));
    std::vector<pe::AtomId> bondFrom(nrOfBeads - 1);
    std::vector<pe::AtomId> bondTo(nrOfBeads - 1);
    std::iota(bondFrom.begin(), bondFrom.end(), 1 + beadOffset);
    std::iota(bondTo.begin(), bondTo.end(), 2 + beadOffset);
    universe.addBonds(bondFrom, bondTo);
  }
  CHECK(universe.getNrOfAtoms() == nrOfBeads * nrOfChains);
  CHECK(universe.getNrOfBonds() == (nrOfBeads - 1) * nrOfChains);
  universe.addBonds(
    { 1, 2, 1, 4, 29 },
    { 1,
      1,
      static_cast<pe::AtomId>(nrOfChains * nrOfBeads - 1),
      14,
      static_cast<pe::AtomId>((nrOfChains - 1) * nrOfBeads + 1) });

  const std::vector<pcm::SLESolver> solvers = {
    pcm::SLESolver::DEFAULT,
    pcm::SLESolver::SPARSE_QR,
    pcm::SLESolver::CONJUGATE_GRADIENT,
    pcm::SLESolver::CONJUGATE_GRADIENT_IDENTITY,
    pcm::SLESolver::CONJUGATE_GRADIENT_DIAGONALIZED,
    pcm::SLESolver::LEAST_SQUARES_CONJUGATE_GRADIENT,
    pcm::SLESolver::LEAST_SQUARES_CONJUGATE_GRADIENT_DIAGONALIZED,
    pcm::SLESolver::LEAST_SQUARES_CONJUGATE_GRADIENT_IDENTITY,
    pcm::SLESolver::BICGSTAB,
    pcm::SLESolver::BICGSTAB_DIAGONALIZED,
    pcm::SLESolver::BICGSTAB_IDENTITY,
    pcm::SLESolver::BICGSTAB_INCOMPLETE_LU,
    pcm::SLESolver::GRADIENT_DESCENT,
    pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT,
    pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_LONG,
    pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_MOMENTUM,
#ifdef USE_METAL
    pcm::SLESolver::METAL_CG,
#endif
  };
  const pcm::SLESolver solver = GENERATE_COPY(from_range(solvers));
#ifdef USE_METAL
  if (solver == pcm::SLESolver::METAL_CG && !pcm::isMetalAvailable()) {
    SKIP("Metal is not available on this host");
  }
#endif
  INFO("Testing solver: " << solver);
  pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
  CHECK(forceBalancer.getNrOfSprings() == nrOfChains + 9);
  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  cfg.inactiveRemovalCutoff = 1e-6;
  cfg.residualReduction = 1e-8;
  cfg.solver = solver;
  CHECK_NOTHROW(forceBalancer.run(cfg));
  CHECK(forceBalancer.getNrOfSprings() == nrOfChains + 9);
  CHECK(forceBalancer.getNrOfActiveSprings() > 0);
  CHECK(forceBalancer.getExitReason() == pcm::ExitReason::X_TOLERANCE);
  CHECK(forceBalancer.getResidual() < 1e-5);

#ifdef USE_METAL
  if (solver == pcm::SLESolver::METAL_CG) {
    // out of reach for float64, irrespective of the iterations left
    cfg.residualReduction = 1e-30;
    pcm::MEHPSimulator unconverged = pcm::MEHPSimulator(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    CHECK_THROWS_AS(unconverged.run(cfg), std::runtime_error);
  }
#endif
}

TEST_CASE("All MEHP compute correct dangling and soluble fractions",
          "[MEHPSimulator]")
{
  std::cout << "Running test \"All MEHP compute correct dangling fractions\""
            << std::endl;

  size_t nSolventChains = 2;
  size_t nBeadsPerSolventChain = 5;

  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  universe.addAtoms(
    { { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 } },
    { { 2, 1, 2, 1, 2, 1, 2, 1, 1, 1, 1, 1 } },
    { { 0.0, 2.5, 5.0, 7.5, 0.1, 2.5, 5.0, 7.5, -.1, 5.0, 0.0, 5.0 } },
    { { 0.1, 0.0, -.1, 0.0, 5.0, 5.0, 5.0, 5.0, 2.5, 2.5, 7.5, 7.5 } },
    { { 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0. } },
    { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } },
    { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } },
    { { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 } });
  universe.addBonds({ { 1,
                        1,
                        1, //
                        1,
                        3,
                        3, //
                        3,
                        3,
                        5, //
                        5,
                        5,
                        5, //
                        7,
                        7,
                        7, //
                        7 } },
                    { { 2,
                        9,
                        4, //
                        11,
                        2,
                        4, //
                        10,
                        12,
                        9, //
                        11,
                        6,
                        8, //
                        6,
                        8,
                        10, //
                        12 } });
  CHECK(universe.getNrOfAtoms() == 12);
  size_t currentAtomId = 13;

  for (size_t solventChainI = 0; solventChainI < nSolventChains;
       ++solventChainI) {
    std::vector<pe::AtomId> ids(nBeadsPerSolventChain);
    std::vector<double> coords(nBeadsPerSolventChain, 0.);
    std::vector<pe::AtomId> bondFrom;
    std::vector<pe::AtomId> bondTo;
    for (size_t beadI = 0; beadI < nBeadsPerSolventChain; ++beadI) {
      ids[beadI] = static_cast<pe::AtomId>(currentAtomId);
      currentAtomId += 1;
      if (beadI > 0) {
        bondFrom.push_back(ids[beadI - 1]);
        bondTo.push_back(ids[beadI]);
      }
    }
    universe.addAtoms(ids,
                      std::vector<int>(ids.size(), 3),
                      coords,
                      coords,
                      coords,
                      std::vector<int>(ids.size(), 0),
                      std::vector<int>(ids.size(), 0),
                      std::vector<int>(ids.size(), 0));
    universe.addBonds(bondFrom, bondTo);
  }

  for (size_t nExtraChains :
       { size_t{ 0 }, size_t{ 1 }, size_t{ 3 }, size_t{ 5 } }) {
    for (size_t nDanglingAtoms : { size_t{ 1 },
                                   size_t{ 3 },
                                   size_t{ 5 },
                                   size_t{ 6 },
                                   size_t{ 9 },
                                   size_t{ 14 } }) {
      INFO("Testing with " << nExtraChains << " extra chains and "
                           << nDanglingAtoms << " dangling atoms each");
      pe::Universe u2 = pe::Universe(universe);
      std::vector<pe::AtomId> bondFrom;
      std::vector<pe::AtomId> bondTo;
      for (size_t extraChainI = 0; extraChainI < nExtraChains; ++extraChainI) {
        std::vector<pe::AtomId> ids(nDanglingAtoms);
        pe::AtomId attachedToId =
          static_cast<pe::AtomId>((extraChainI * nDanglingAtoms) % 12 + 1);
        std::vector<double> coordX(
          nDanglingAtoms,
          universe.getAtom(attachedToId).getUnwrappedX(universe.getBox()));
        std::vector<double> coordY(
          nDanglingAtoms,
          universe.getAtom(attachedToId).getUnwrappedY(universe.getBox()));
        std::vector<double> coordZ(
          nDanglingAtoms,
          universe.getAtom(attachedToId).getUnwrappedZ(universe.getBox()));
        for (size_t danglingAtomI = 0; danglingAtomI < nDanglingAtoms;
             ++danglingAtomI) {
          if (danglingAtomI == 0) {
            bondFrom.push_back(attachedToId);
          } else {
            bondFrom.push_back(static_cast<pe::AtomId>(currentAtomId - 1));
          }
          ids[danglingAtomI] = static_cast<pe::AtomId>(currentAtomId);
          bondTo.push_back(static_cast<pe::AtomId>(currentAtomId));
          currentAtomId += 1;
          coordX[danglingAtomI] += (std::rand() % 1000) / 1000.0 - 0.5;
          coordY[danglingAtomI] += (std::rand() % 1000) / 1000.0 - 0.5;
          coordZ[danglingAtomI] += (std::rand() % 1000) / 1000.0 - 0.5;
        }

        std::vector<int> atomTypes(nDanglingAtoms, 1);
        atomTypes.back() = 2;
        u2.addAtoms(ids,
                    atomTypes,
                    coordX,
                    coordY,
                    coordZ,
                    std::vector<int>(nDanglingAtoms, 0),
                    std::vector<int>(nDanglingAtoms, 0),
                    std::vector<int>(nDanglingAtoms, 0));
      }
      u2.addBonds(bondFrom, bondTo);

      size_t totalNDanglingAtoms = nDanglingAtoms * nExtraChains;
      size_t totalNSolventAtoms = nSolventChains * nBeadsPerSolventChain;
      size_t totalNAtoms = 12 + totalNDanglingAtoms + totalNSolventAtoms;
      CHECK(u2.getNrOfAtoms() == totalNAtoms);

      double expectedDanglingFraction =
        static_cast<double>(totalNDanglingAtoms) /
        static_cast<double>(totalNAtoms);
      double expectedSolventFraction = static_cast<double>(totalNSolventAtoms) /
                                       static_cast<double>(totalNAtoms);

      pcm::MEHPSimulator forceBalancer2 = pcm::MEHPSimulator(u2);
      pcm::MEHPLinearSolverConfig linCfg;
      linCfg.simplificationMode =
        pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
      forceBalancer2.run(linCfg);
      CHECK_THAT(forceBalancer2.getDanglingWeightFraction(),
                 Catch::Matchers::WithinRel(expectedDanglingFraction));
      CHECK_THAT(forceBalancer2.getSolubleWeightFraction(),
                 Catch::Matchers::WithinRel(expectedSolventFraction));

      pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(u2);
      pcm::MEHPSlipLinkSolverConfig slCfg;
      slCfg.maxNrOfSteps = 50000;
      slCfg.xtol = 1e-12;
      slCfg.initialResidualToUse = 0.;
      slCfg.simplificationMode =
        pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
      slCfg.inactiveRemovalCutoff = 0.;
      slCfg.doInnerIterations = false;
      slCfg.linkSwappingMode = pcm::LinkSwappingMode::NO_SWAPPING;
      slCfg.slipMode = pcm::SlipMode::FIXED;
      forceBalancer.run(slCfg);
      CHECK_THAT(forceBalancer.getDanglingWeightFraction(),
                 Catch::Matchers::WithinRel(expectedDanglingFraction));
      CHECK_THAT(forceBalancer.getSolubleWeightFraction(),
                 Catch::Matchers::WithinRel(expectedSolventFraction));

      pcm::MEHPSimulator forceRelaxation =
        pcm::MEHPSimulator(u2,
                           {},
                           2,
                           pcm::EntanglementMode::NONE,
                           nullptr,
                           false,
                           true,
                           false,
                           false);
      pcm::MEHPNonlinearSolverConfig nlCfg;
      nlCfg.simplificationMode =
        pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
      forceRelaxation.run(nlCfg);
      CHECK_THAT(forceRelaxation.getDanglingWeightFraction(),
                 Catch::Matchers::WithinRel(expectedDanglingFraction));
      CHECK_THAT(forceRelaxation.getSolubleWeightFraction(),
                 Catch::Matchers::WithinRel(expectedSolventFraction));
    }
  }
}

#ifdef USE_METAL
TEST_CASE("MEHPForceBalance2 Metal SLE Solvers Accuracy",
          "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal SLE Solvers Accuracy\""
            << std::endl;

  const int N = 6000;
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(N * 7);

  std::mt19937 rng(42);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);

  Eigen::VectorXd diag = Eigen::VectorXd::Zero(N);
  for (int i = 0; i < N; ++i) {
    int n1 = (i + 1) % N;
    int n2 = (i + 3) % N;
    int n3 = (i + 17) % N;
    triplets.push_back({ i, n1, 1.0 });
    triplets.push_back({ n1, i, 1.0 });
    triplets.push_back({ i, n2, 0.5 });
    triplets.push_back({ n2, i, 0.5 });
    triplets.push_back({ i, n3, 0.25 });
    triplets.push_back({ n3, i, 0.25 });
    diag[i] -= (1.0 + 0.5 + 0.25 + 0.05);
  }
  for (int i = 0; i < N; ++i) {
    triplets.push_back({ i, i, diag[i] });
  }

  Eigen::SparseMatrix<double> A(N, N);
  A.setFromTriplets(triplets.begin(), triplets.end());
  A.makeCompressed();

  Eigen::VectorXd x_exact(N);
  for (int i = 0; i < N; ++i)
    x_exact[i] = std::sin(0.01 * i);
  Eigen::VectorXd b = A * x_exact;

  int iters_cpu_cg = 0, iters_metal_cg = 0;

  Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                           Eigen::Lower | Eigen::Upper,
                           Eigen::IdentityPreconditioner>
    cpu_cg;
  cpu_cg.setTolerance(1e-5);
  cpu_cg.setMaxIterations(200);
  cpu_cg.compute(A);
  Eigen::VectorXd x_cpu_cg = cpu_cg.solve(b);
  iters_cpu_cg = static_cast<int>(cpu_cg.iterations());

  Eigen::VectorXd x_metal_cg =
    pcm::solveSLEMetalCG(A, b, 1e-5, 200, iters_metal_cg);

  const double rel_err_metal_cg =
    (x_metal_cg - x_exact).norm() / x_exact.norm();
  const double diff_cg = (x_metal_cg - x_cpu_cg).norm() / x_cpu_cg.norm();

  std::cout << "Metal CG relative error to exact: " << rel_err_metal_cg
            << ", diff to CPU CG: " << diff_cg << std::endl;
  std::cout << "Iterations: CPU CG=" << iters_cpu_cg
            << ", Metal CG=" << iters_metal_cg << std::endl;

  CHECK(rel_err_metal_cg < 1e-3);
  CHECK(diff_cg < 1e-3);
}

TEST_CASE("MEHPForceBalance2 Metal Buffer Pooling and Reallocation",
          "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal Buffer Pooling and "
               "Reallocation\""
            << std::endl;

  const int N1 = 3000;
  std::vector<Eigen::Triplet<double>> triplets1;
  triplets1.reserve(N1 * 3);
  for (int i = 0; i < N1; ++i) {
    triplets1.push_back({ i, i, 4.0 });
    triplets1.push_back({ i, (i + 1) % N1, -1.0 });
    triplets1.push_back({ (i + 1) % N1, i, -1.0 });
  }
  Eigen::SparseMatrix<double> A1(N1, N1);
  A1.setFromTriplets(triplets1.begin(), triplets1.end());
  A1.makeCompressed();
  Eigen::VectorXd b1 = Eigen::VectorXd::Ones(N1);

  int iters = 0;
  Eigen::VectorXd x1_cg = pcm::solveSLEMetalCG(A1, b1, 1e-4, 100, iters);
  CHECK(iters > 0);
  CHECK((A1 * x1_cg - b1).norm() / b1.norm() < 1e-3);

  const int N2 = 1500;
  std::vector<Eigen::Triplet<double>> triplets2;
  triplets2.reserve(N2 * 3);
  for (int i = 0; i < N2; ++i) {
    triplets2.push_back({ i, i, 4.0 });
    triplets2.push_back({ i, (i + 1) % N2, -1.0 });
    triplets2.push_back({ (i + 1) % N2, i, -1.0 });
  }
  Eigen::SparseMatrix<double> A2(N2, N2);
  A2.setFromTriplets(triplets2.begin(), triplets2.end());
  A2.makeCompressed();
  Eigen::VectorXd b2 = Eigen::VectorXd::Ones(N2);

  Eigen::VectorXd x2_cg = pcm::solveSLEMetalCG(A2, b2, 1e-4, 100, iters);
  CHECK(iters > 0);
  CHECK((A2 * x2_cg - b2).norm() / b2.norm() < 1e-3);

  const int N3 = 6000;
  std::vector<Eigen::Triplet<double>> triplets3;
  triplets3.reserve(N3 * 3);
  for (int i = 0; i < N3; ++i) {
    triplets3.push_back({ i, i, 4.0 });
    triplets3.push_back({ i, (i + 1) % N3, -1.0 });
    triplets3.push_back({ (i + 1) % N3, i, -1.0 });
  }
  Eigen::SparseMatrix<double> A3(N3, N3);
  A3.setFromTriplets(triplets3.begin(), triplets3.end());
  A3.makeCompressed();
  Eigen::VectorXd b3 = Eigen::VectorXd::Ones(N3);

  Eigen::VectorXd x3_cg = pcm::solveSLEMetalCG(A3, b3, 1e-4, 100, iters);
  CHECK(iters > 0);
  CHECK((A3 * x3_cg - b3).norm() / b3.norm() < 1e-3);
}

TEST_CASE("MEHPForceBalance2 Metal Center-of-Mass Zero-Mode Projection",
          "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal Center-of-Mass "
               "Zero-Mode Projection\""
            << std::endl;

  const int S = 8;
  const int numNodes = S * S * S;
  const int N = numNodes * 3;
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(N * 7);

  auto idx = [](int x, int y, int z) {
    return (x % S) * S * S + (y % S) * S + (z % S);
  };

  for (int x = 0; x < S; ++x) {
    for (int y = 0; y < S; ++y) {
      for (int z = 0; z < S; ++z) {
        int u = idx(x, y, z);
        int neighbors[6] = { idx(x + 1, y, z), idx(x - 1 + S, y, z),
                             idx(x, y + 1, z), idx(x, y - 1 + S, z),
                             idx(x, y, z + 1), idx(x, y, z - 1 + S) };
        for (int d = 0; d < 3; ++d) {
          triplets.push_back({ 3 * u + d, 3 * u + d, 6.0 });
          for (int v : neighbors) {
            triplets.push_back({ 3 * u + d, 3 * v + d, -1.0 });
          }
        }
      }
    }
  }

  Eigen::SparseMatrix<double> A(N, N);
  A.setFromTriplets(triplets.begin(), triplets.end());
  A.makeCompressed();

  Eigen::VectorXd ones = Eigen::VectorXd::Zero(N);
  for (int i = 0; i < numNodes; ++i)
    ones[3 * i] = 1.0;
  CHECK((A * ones).norm() < 1e-12);

  Eigen::VectorXd x_exact = Eigen::VectorXd::Zero(N);
  for (int x = 0; x < S; ++x) {
    for (int y = 0; y < S; ++y) {
      for (int z = 0; z < S; ++z) {
        int u = idx(x, y, z);
        x_exact[3 * u + 0] = std::sin(2.0 * std::numbers::pi * x / S);
        x_exact[3 * u + 1] = std::sin(2.0 * std::numbers::pi * y / S);
        x_exact[3 * u + 2] = std::sin(2.0 * std::numbers::pi * z / S);
      }
    }
  }
  Eigen::VectorXd b = A * x_exact;

  Eigen::VectorXd initialX = Eigen::VectorXd::Zero(N);
  for (int i = 0; i < numNodes; ++i) {
    initialX[3 * i + 0] = 15.0;
    initialX[3 * i + 1] = -25.0;
    initialX[3 * i + 2] = 40.0;
  }

  int itersWithout = 0;
  Eigen::VectorXd x_no_proj = pcm::solveSLEMetalCG(
    A, b, 1e-4, 150, itersWithout, initialX, /*projectZeroModes=*/false);

  int itersWith = 0;
  Eigen::VectorXd x_with_proj = pcm::solveSLEMetalCG(
    A, b, 1e-4, 150, itersWith, initialX, /*projectZeroModes=*/true);

  double meanX_no = 0, meanY_no = 0, meanZ_no = 0;
  for (int i = 0; i < numNodes; ++i) {
    meanX_no += x_no_proj[3 * i + 0];
    meanY_no += x_no_proj[3 * i + 1];
    meanZ_no += x_no_proj[3 * i + 2];
  }
  meanX_no /= numNodes;
  meanY_no /= numNodes;
  meanZ_no /= numNodes;

  double meanX_with = 0, meanY_with = 0, meanZ_with = 0;
  for (int i = 0; i < numNodes; ++i) {
    meanX_with += x_with_proj[3 * i + 0];
    meanY_with += x_with_proj[3 * i + 1];
    meanZ_with += x_with_proj[3 * i + 2];
  }
  meanX_with /= numNodes;
  meanY_with /= numNodes;
  meanZ_with /= numNodes;

  std::cout << "COM without projection: (" << meanX_no << ", " << meanY_no
            << ", " << meanZ_no << ")" << std::endl;
  std::cout << "COM with projection: (" << meanX_with << ", " << meanY_with
            << ", " << meanZ_with << ")" << std::endl;

  CHECK(std::abs(meanX_no) > 1.0);
  CHECK(std::abs(meanY_no) > 1.0);
  CHECK(std::abs(meanZ_no) > 1.0);

  CHECK(std::abs(meanX_with) < 1e-4);
  CHECK(std::abs(meanY_with) < 1e-4);
  CHECK(std::abs(meanZ_with) < 1e-4);

  CHECK((A * x_with_proj - b).norm() / b.norm() < 1e-3);
}

TEST_CASE("MEHPForceBalance2 Metal SIMDgroup-Cooperative SpMV Degree Variation",
          "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal SIMDgroup-Cooperative "
               "SpMV Degree Variation\""
            << std::endl;

  const int N = 9000;
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(N * 8);

  Eigen::VectorXd diag = Eigen::VectorXd::Zero(N);
  for (int i = 0; i < N; ++i) {
    int deg = (i % 11 == 0) ? 1 : ((i % 5 == 0) ? 6 : ((i % 2 == 0) ? 4 : 2));
    for (int d = 1; d <= deg; ++d) {
      int j = (i + d * 3) % N;
      double w = 0.5 / deg;
      triplets.push_back({ i, j, w });
      triplets.push_back({ j, i, w });
      diag[i] -= (w + 0.05);
      diag[j] -= (w + 0.05);
    }
  }
  for (int i = 0; i < N; ++i) {
    triplets.push_back({ i, i, diag[i] });
  }

  Eigen::SparseMatrix<double> A(N, N);
  A.setFromTriplets(triplets.begin(), triplets.end());
  A.makeCompressed();

  Eigen::VectorXd x_exact = Eigen::VectorXd::Random(N);
  Eigen::VectorXd b = A * x_exact;

  int iters_cg = 0;
  Eigen::VectorXd x_cg = pcm::solveSLEMetalCG(A, b, 1e-4, 200, iters_cg);

  const double rel_err_cg = (x_cg - x_exact).norm() / x_exact.norm();

  std::cout << "Degree variation CG rel err: " << rel_err_cg
            << ", iters: " << iters_cg << std::endl;

  CHECK(rel_err_cg < 1e-3);
}

TEST_CASE(
  "MEHPForceBalance2 Metal Multi-RHS 3D Block-SpMV Accuracy and Benchmark",
  "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal Multi-RHS 3D Block-SpMV "
               "Accuracy and Benchmark\""
            << std::endl;

  const int numNodes = 2000;
  const int N = numNodes * 3;

  std::vector<Eigen::Triplet<double>> scalarTriplets;
  scalarTriplets.reserve(numNodes * 8);
  Eigen::VectorXd scalarDiag = Eigen::VectorXd::Zero(numNodes);

  for (int i = 0; i < numNodes; ++i) {
    int n1 = (i + 1) % numNodes;
    int n2 = (i + 3) % numNodes;
    int n3 = (i + 17) % numNodes;
    scalarTriplets.push_back({ i, n1, 1.0 });
    scalarTriplets.push_back({ n1, i, 1.0 });
    scalarTriplets.push_back({ i, n2, 0.5 });
    scalarTriplets.push_back({ n2, i, 0.5 });
    scalarTriplets.push_back({ i, n3, 0.25 });
    scalarTriplets.push_back({ n3, i, 0.25 });
    scalarDiag[i] -= (1.0 + 0.5 + 0.25);
    scalarDiag[n1] -= 1.0;
    scalarDiag[n2] -= 0.5;
    scalarDiag[n3] -= 0.25;
  }
  for (int i = 0; i < numNodes; ++i) {
    scalarDiag[i] -= 0.5;
    scalarTriplets.push_back({ i, i, scalarDiag[i] });
  }

  Eigen::SparseMatrix<double> scalarL(numNodes, numNodes);
  scalarL.setFromTriplets(scalarTriplets.begin(), scalarTriplets.end());
  scalarL.makeCompressed();

  std::vector<Eigen::Triplet<double>> fullTriplets;
  fullTriplets.reserve(numNodes * 8 * 3);
  for (int k = 0; k < scalarL.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(scalarL, k); it; ++it) {
      int r = static_cast<int>(it.row());
      int c = static_cast<int>(it.col());
      double v = it.value();
      for (int d = 0; d < 3; ++d) {
        fullTriplets.push_back({ 3 * r + d, 3 * c + d, v });
      }
    }
  }
  Eigen::SparseMatrix<double> fullA(N, N);
  fullA.setFromTriplets(fullTriplets.begin(), fullTriplets.end());
  fullA.makeCompressed();

  CHECK(scalarL.nonZeros() * 3 == fullA.nonZeros());
  std::cout << "Scalar Laplacian NNZ: " << scalarL.nonZeros()
            << ", Full 3Nx3N NNZ: " << fullA.nonZeros()
            << " (exact 3x reduction in matrix nonzeros and storage)"
            << std::endl;

  Eigen::VectorXd x_exact(N);
  for (int i = 0; i < N; ++i) {
    x_exact[i] = std::sin(0.01 * i) + 0.2 * std::cos(0.05 * i);
  }

  Eigen::VectorXd y_metal_3d = pcm::spmvMetal3D(scalarL, x_exact);
  Eigen::VectorXd y_metal_full = pcm::spmvMetal(fullA, x_exact);
  Eigen::VectorXd y_cpu = fullA * x_exact;

  double spmv_err_3d = (y_metal_3d - y_cpu).norm() / y_cpu.norm();
  double spmv_err_full = (y_metal_full - y_cpu).norm() / y_cpu.norm();
  double spmv_diff_3d_full = (y_metal_3d - y_metal_full).norm() / y_cpu.norm();

  std::cout << "Pure SpMV relative error to CPU: 3D Block-SpMV = "
            << spmv_err_3d << ", Full SpMV = " << spmv_err_full
            << ", 3D vs Full diff = " << spmv_diff_3d_full << std::endl;
  CHECK(spmv_err_3d < 1e-5);
  CHECK(spmv_err_full < 1e-5);
  CHECK(spmv_diff_3d_full < 1e-5);

  Eigen::VectorXd b = y_cpu;

  int iters_3d = 0;
  int iters_full = 0;

  Eigen::VectorXd x_3d = pcm::solveSLEMetalCG3D(
    scalarL, b, 1e-5, 300, iters_3d, Eigen::VectorXd(), false, false);

  Eigen::VectorXd x_full = pcm::solveSLEMetalCG(
    fullA, b, 1e-5, 300, iters_full, Eigen::VectorXd(), false, false);

  double rel_err_3d = (x_3d - x_exact).norm() / x_exact.norm();
  double rel_err_full = (x_full - x_exact).norm() / x_exact.norm();
  double diff_3d_full = (x_3d - x_full).norm() / x_full.norm();

  std::cout << "3D Block-SpMV rel err: " << rel_err_3d
            << ", iters: " << iters_3d << std::endl;
  std::cout << "Full 3Nx3N SpMV rel err: " << rel_err_full
            << ", iters: " << iters_full << std::endl;
  std::cout << "Diff between 3D Block and Full solves: " << diff_3d_full
            << std::endl;

  CHECK(rel_err_3d < 1e-3);
  CHECK(rel_err_full < 1e-3);
  CHECK(diff_3d_full < 1e-4);

  int iters_auto = 0;
  Eigen::VectorXd x_auto = pcm::solveSLEMetalCG(
    scalarL, b, 1e-5, 300, iters_auto, Eigen::VectorXd(), false, false);
  CHECK((x_auto - x_3d).norm() / x_3d.norm() < 1e-5);
  CHECK(iters_auto == iters_3d);

  const int benchNodes = 10000;
  std::vector<Eigen::Triplet<double>> benchScalarTriplets;
  benchScalarTriplets.reserve(benchNodes * 7);
  for (int i = 0; i < benchNodes; ++i) {
    int n1 = (i + 1) % benchNodes;
    int n2 = (i + 5) % benchNodes;
    int n3 = (i + 23) % benchNodes;
    benchScalarTriplets.push_back({ i, n1, 1.0 });
    benchScalarTriplets.push_back({ i, n2, 0.5 });
    benchScalarTriplets.push_back({ i, n3, 0.25 });
    benchScalarTriplets.push_back({ i, i, -2.5 });
  }
  Eigen::SparseMatrix<double> benchScalarL(benchNodes, benchNodes);
  benchScalarL.setFromTriplets(benchScalarTriplets.begin(),
                               benchScalarTriplets.end());
  benchScalarL.makeCompressed();

  std::vector<Eigen::Triplet<double>> benchFullTriplets;
  benchFullTriplets.reserve(benchNodes * 7 * 3);
  for (int k = 0; k < benchScalarL.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(benchScalarL, k); it;
         ++it) {
      int r = static_cast<int>(it.row());
      int c = static_cast<int>(it.col());
      double v = it.value();
      for (int d = 0; d < 3; ++d) {
        benchFullTriplets.push_back({ 3 * r + d, 3 * c + d, v });
      }
    }
  }
  Eigen::SparseMatrix<double> benchFullA(benchNodes * 3, benchNodes * 3);
  benchFullA.setFromTriplets(benchFullTriplets.begin(),
                             benchFullTriplets.end());
  benchFullA.makeCompressed();

  pcm::SpmvBenchmarkResult benchResult =
    pcm::benchmarkSpMVMetal(benchScalarL, benchFullA, 100);

  std::cout << "Pure SpMV Benchmark (100 repetitions, N=" << benchNodes * 3
            << "): "
            << "Full SpMV time = " << benchResult.timeFull_ms << " ms, "
            << "3D Block-SpMV time = " << benchResult.time3D_ms << " ms, "
            << "Speedup = " << benchResult.speedup << "x, "
            << "Bandwidth reduction = " << benchResult.bandwidthReductionRatio
            << "x "
            << "(" << benchResult.memory3D_bytes / 1024 << " KB vs "
            << benchResult.memoryFull_bytes / 1024 << " KB)" << std::endl;

  CHECK(benchResult.bandwidthReductionRatio >= 2.9);
  CHECK(benchResult.speedup >= 1.35);
}

TEST_CASE(
  "MEHPForceBalance2 Metal GPU-Resident Jacobi Preconditioner Convergence",
  "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal GPU-Resident Jacobi "
               "Preconditioner Convergence\""
            << std::endl;

  const int numNodes = 3000;
  const int N = numNodes * 3;

  std::vector<Eigen::Triplet<double>> scalarTriplets;
  scalarTriplets.reserve(numNodes * 8);
  Eigen::VectorXd scalarDiag = Eigen::VectorXd::Zero(numNodes);

  for (int i = 0; i < numNodes; ++i) {
    int n1 = (i + 1) % numNodes;
    int n2 = (i + 7) % numNodes;
    double k1 = 0.2 + 3.0 * std::sin(0.1 * i) * std::sin(0.1 * i);
    double k2 = 0.1 + 2.0 * std::cos(0.05 * i) * std::cos(0.05 * i);
    scalarTriplets.push_back({ i, n1, k1 });
    scalarTriplets.push_back({ n1, i, k1 });
    scalarTriplets.push_back({ i, n2, k2 });
    scalarTriplets.push_back({ n2, i, k2 });
    scalarDiag[i] -= (k1 + k2);
    scalarDiag[n1] -= k1;
    scalarDiag[n2] -= k2;

    if (i % 12 == 0) {
      int x1 = (i + 31) % numNodes;
      int x2 = (i + 97) % numNodes;
      double kX = 4.0;
      scalarTriplets.push_back({ i, x1, kX });
      scalarTriplets.push_back({ x1, i, kX });
      scalarTriplets.push_back({ i, x2, kX });
      scalarTriplets.push_back({ x2, i, kX });
      scalarDiag[i] -= 2.0 * kX;
      scalarDiag[x1] -= kX;
      scalarDiag[x2] -= kX;
    }
  }

  for (int i = 0; i < numNodes; ++i) {
    scalarDiag[i] -= 0.05;
    scalarTriplets.push_back({ i, i, scalarDiag[i] });
  }

  Eigen::SparseMatrix<double> scalarL(numNodes, numNodes);
  scalarL.setFromTriplets(scalarTriplets.begin(), scalarTriplets.end());
  scalarL.makeCompressed();

  double minDiag = std::abs(scalarDiag.maxCoeff());
  double maxDiag = std::abs(scalarDiag.minCoeff());
  double condRatio = maxDiag / minDiag;
  std::cout << "Polymer network diagonal range: [" << minDiag << ", " << maxDiag
            << "], diagonal variation ratio = " << condRatio << std::endl;
  CHECK(condRatio > 4.0);

  Eigen::VectorXd x_exact(N);
  for (int i = 0; i < N; ++i) {
    x_exact[i] = std::sin(0.02 * i) + 0.5 * std::cos(0.01 * i);
  }

  Eigen::VectorXd b = Eigen::VectorXd::Zero(N);
  for (int k = 0; k < scalarL.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(scalarL, k); it; ++it) {
      int r = static_cast<int>(it.row());
      int c = static_cast<int>(it.col());
      double v = it.value();
      b.segment(3 * r, 3) += v * x_exact.segment(3 * c, 3);
    }
  }

  int iters_unpreconditioned = 0;
  int iters_jacobi = 0;

  Eigen::VectorXd x_unprec = pcm::solveSLEMetalCG3D(scalarL,
                                                    b,
                                                    1e-5,
                                                    400,
                                                    iters_unpreconditioned,
                                                    Eigen::VectorXd(),
                                                    false,
                                                    false);

  Eigen::VectorXd x_jacobi = pcm::solveSLEMetalCG3D(
    scalarL, b, 1e-5, 400, iters_jacobi, Eigen::VectorXd(), false, true);

  double rel_err_unprec = (x_unprec - x_exact).norm() / x_exact.norm();
  double rel_err_jacobi = (x_jacobi - x_exact).norm() / x_exact.norm();

  double iterReduction =
    100.0 * (1.0 - static_cast<double>(iters_jacobi) /
                     static_cast<double>(iters_unpreconditioned));

  std::cout << "Unpreconditioned CG iters: " << iters_unpreconditioned
            << ", rel err: " << rel_err_unprec << std::endl;
  std::cout << "Jacobi Preconditioned CG iters: " << iters_jacobi
            << ", rel err: " << rel_err_jacobi << std::endl;
  std::cout << "Iteration reduction from GPU-Resident Jacobi: " << iterReduction
            << "%" << std::endl;

  CHECK(rel_err_jacobi < 1e-3);
  CHECK(rel_err_unprec < 1e-3);
  CHECK(iterReduction >= 18.0);
  CHECK(iters_jacobi < iters_unpreconditioned);
}

TEST_CASE("MEHPForceBalance2 Metal End-to-End GPU Relaxation",
          "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "Running test \"MEHPForceBalance2 Metal End-to-End GPU "
               "Relaxation\""
            << std::endl;

  {
    const size_t numSprings = 4;

    Eigen::VectorXd coords(12);
    coords << 0, 0, 0, 1, 0, 0, 4, 0, 0, 0.05, 0, 0;

    std::vector<int> springA = { 0, 0, 0, 1 };
    std::vector<int> springB = { 1, 2, 3, 2 };
    std::vector<double> boxOffset = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 };
    std::vector<double> contourLength = { 1.0, 1.0, 1.0, 1.0 };

    pcm::SpringRelaxationData springData;
    springData.springIndexA = springA.data();
    springData.springIndexB = springB.data();
    springData.springBoxOffset = boxOffset.data();
    springData.springContourLength = contourLength.data();
    springData.numSprings = numSprings;
    springData.breakingThreshold = 2.5;
    springData.inactiveCutoff = 0.1;

    pcm::SpringEvaluationResult evalRes =
      pcm::evaluateSpringStrainAndInactivityMetal(coords, springData);

    std::cout << "GPU Spring Evaluation: numBroken = " << evalRes.numBroken
              << ", numInactive = " << evalRes.numInactive
              << ", totalFlagged = " << evalRes.totalFlagged << std::endl;

    CHECK(evalRes.numBroken >= 2);
    CHECK(evalRes.numInactive >= 1);
    CHECK(evalRes.totalFlagged >= 3);
    CHECK((evalRes.springFlags[0] & 1) == 0);
    CHECK((evalRes.springFlags[0] & 2) == 0);
    CHECK((evalRes.springFlags[1] & 1) != 0);
    CHECK((evalRes.springFlags[2] & 2) != 0);
  }

  {
    size_t nrOfBeads = 60;
    size_t nrOfChains = 20;
    pe::Universe universe = pe::Universe(20.0, 20.0, 20.0);
    for (size_t i = 0; i < nrOfChains; ++i) {
      pe::AtomId beadOffset = static_cast<pe::AtomId>(i * nrOfBeads);
      std::vector<pe::AtomId> atomIds(nrOfBeads);
      std::iota(atomIds.begin(), atomIds.end(), 1 + beadOffset);
      std::vector<double> coords(nrOfBeads);
      std::iota(coords.begin(),
                coords.end(),
                1. + static_cast<double>(beadOffset) * 0.5);
      universe.addAtoms(atomIds,
                        std::vector<int>(nrOfBeads, 1),
                        coords,
                        coords,
                        coords,
                        std::vector<int>(nrOfBeads, 0),
                        std::vector<int>(nrOfBeads, 0),
                        std::vector<int>(nrOfBeads, 0));
      std::vector<pe::AtomId> bondFrom(nrOfBeads - 1);
      std::vector<pe::AtomId> bondTo(nrOfBeads - 1);
      std::iota(bondFrom.begin(), bondFrom.end(), 1 + beadOffset);
      std::iota(bondTo.begin(), bondTo.end(), 2 + beadOffset);
      universe.addBonds(bondFrom, bondTo);
    }
    std::vector<pe::AtomId> crossFrom, crossTo;
    for (size_t i = 0; i < nrOfChains - 1; ++i) {
      crossFrom.push_back(static_cast<pe::AtomId>(i * nrOfBeads + 10));
      crossTo.push_back(static_cast<pe::AtomId>((i + 1) * nrOfBeads + 20));
      crossFrom.push_back(static_cast<pe::AtomId>(i * nrOfBeads + 40));
      crossTo.push_back(
        static_cast<pe::AtomId>(((i + 2) % nrOfChains) * nrOfBeads + 50));
    }
    universe.addBonds(crossFrom, crossTo);

    pcm::MEHPSimulator fb_cpu(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig cfgCpu;
    cfgCpu.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfgCpu.inactiveRemovalCutoff = 1e-4;
    cfgCpu.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
    fb_cpu.run(cfgCpu);
    double res_cpu = fb_cpu.getResidualNorm();
    size_t active_cpu = fb_cpu.getNrOfActiveSprings();

    pcm::MEHPSimulator fb_metal(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig cfgMetal = cfgCpu;
    cfgMetal.solver = pcm::SLESolver::METAL_CG;
    fb_metal.run(cfgMetal);
    double res_metal = fb_metal.getResidualNorm();
    size_t active_metal = fb_metal.getNrOfActiveSprings();

    std::cout << "CPU CG Final Residual: " << res_cpu
              << ", Active Springs: " << active_cpu << std::endl;
    std::cout << "Metal CG Final Residual: " << res_metal
              << ", Active Springs: " << active_metal << std::endl;

    CHECK(active_metal > 0);
    CHECK(active_metal == active_cpu);
    CHECK(res_metal < 1e-3);
    CHECK_NOTHROW(fb_metal.validateNetwork());
  }

  SECTION("Metal SIMD Cooperative Width Benchmark on Polymer Networks")
  {
    std::cout << "\n=== Benchmarking Metal SIMD Cooperative Widths (coop2 vs "
                 "coop4 vs coop8) ==="
              << std::endl;
    const size_t numNodes = 10000;
    std::vector<Eigen::Triplet<double>> trips;
    trips.reserve(numNodes * 3);
    for (size_t i = 0; i < numNodes - 1; ++i) {
      trips.emplace_back(i, i + 1, -1.0);
      trips.emplace_back(i + 1, i, -1.0);
    }
    for (size_t i = 0; i < numNodes / 20; ++i) {
      size_t a = (i * 17) % numNodes;
      size_t b = (i * 37 + 100) % numNodes;
      if (a != b) {
        trips.emplace_back(a, b, -1.0);
        trips.emplace_back(b, a, -1.0);
      }
    }
    Eigen::VectorXd diag =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numNodes));
    for (const Eigen::Triplet<double>& tr : trips) {
      diag[tr.row()] -= tr.value();
    }
    for (size_t i = 0; i < numNodes; ++i) {
      trips.emplace_back(i, i, diag[static_cast<Eigen::Index>(i)] + 0.1);
    }
    Eigen::SparseMatrix<double> scalarL(static_cast<Eigen::Index>(numNodes),
                                        static_cast<Eigen::Index>(numNodes));
    scalarL.setFromTriplets(trips.begin(), trips.end());
    scalarL.makeCompressed();

    pcm::CoopBenchmarkResult bench = pcm::benchmarkCoopWidthsMetal(scalarL, 50);
    std::cout << "Coop2 time: " << bench.timeCoop2_ms << " ms" << std::endl;
    std::cout << "Coop4 time: " << bench.timeCoop4_ms << " ms" << std::endl;
    std::cout << "Coop8 time: " << bench.timeCoop8_ms << " ms" << std::endl;
    std::cout << "Speedup Coop2 vs Coop8: " << bench.speedupCoop2Vs8 << "x"
              << std::endl;
    std::cout << "Speedup Coop4 vs Coop8: " << bench.speedupCoop4Vs8 << "x"
              << std::endl;

    CHECK(bench.timeCoop2_ms > 0.0);
    CHECK(bench.timeCoop8_ms > 0.0);
  }

  SECTION("CPU Direct Solvers: N x N scalar + 3 RHS vs 3N x 3N benchmark")
  {
    std::cout << "\n=== Benchmarking CPU Direct Solvers (Scalar N x N + 3 RHS "
                 "vs 3N x 3N) ==="
              << std::endl;
    const size_t N = 3000;
    std::vector<Eigen::Triplet<double>> tripsScalar;
    tripsScalar.reserve(N * 3);
    for (size_t i = 0; i < N - 1; ++i) {
      tripsScalar.emplace_back(i, i + 1, -1.0);
      tripsScalar.emplace_back(i + 1, i, -1.0);
    }
    for (size_t i = 0; i < N / 20; ++i) {
      size_t a = (i * 17) % N;
      size_t b = (i * 37 + 50) % N;
      if (a != b) {
        tripsScalar.emplace_back(a, b, -1.0);
        tripsScalar.emplace_back(b, a, -1.0);
      }
    }
    Eigen::VectorXd diag = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(N));
    for (const Eigen::Triplet<double>& tr : tripsScalar)
      diag[tr.row()] -= tr.value();
    for (size_t i = 0; i < N; ++i)
      tripsScalar.emplace_back(i, i, diag[static_cast<Eigen::Index>(i)] + 1.0);

    Eigen::SparseMatrix<double> L(static_cast<Eigen::Index>(N),
                                  static_cast<Eigen::Index>(N));
    L.setFromTriplets(tripsScalar.begin(), tripsScalar.end());
    L.makeCompressed();

    std::vector<Eigen::Triplet<double>> trips3N;
    trips3N.reserve(tripsScalar.size() * 3);
    for (const Eigen::Triplet<double>& tr : tripsScalar) {
      for (int d = 0; d < 3; ++d) {
        trips3N.emplace_back(tr.row() * 3 + d, tr.col() * 3 + d, tr.value());
      }
    }
    Eigen::SparseMatrix<double> K3N(3 * static_cast<Eigen::Index>(N),
                                    3 * static_cast<Eigen::Index>(N));
    K3N.setFromTriplets(trips3N.begin(), trips3N.end());
    K3N.makeCompressed();

    Eigen::VectorXd b3N =
      Eigen::VectorXd::Random(3 * static_cast<Eigen::Index>(N));
    Eigen::MatrixX3d B(static_cast<Eigen::Index>(N), 3);
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(N); ++i) {
      B.row(i) = b3N.segment<3>(3 * i);
    }

    auto t0 = std::chrono::high_resolution_clock::now();
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver3N;
    solver3N.compute(K3N);
    Eigen::VectorXd sol3N = solver3N.solve(b3N);
    auto t1 = std::chrono::high_resolution_clock::now();
    double time3N_ms =
      std::chrono::duration<double, std::milli>(t1 - t0).count();

    auto t2 = std::chrono::high_resolution_clock::now();
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solverScalar;
    solverScalar.compute(L);
    Eigen::MatrixX3d solScalar = solverScalar.solve(B);
    auto t3 = std::chrono::high_resolution_clock::now();
    double timeScalar_ms =
      std::chrono::duration<double, std::milli>(t3 - t2).count();

    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(N); ++i) {
      CHECK_THAT(sol3N[3 * i],
                 Catch::Matchers::WithinRel(solScalar(i, 0), 1e-10));
      CHECK_THAT(sol3N[3 * i + 1],
                 Catch::Matchers::WithinRel(solScalar(i, 1), 1e-10));
      CHECK_THAT(sol3N[3 * i + 2],
                 Catch::Matchers::WithinRel(solScalar(i, 2), 1e-10));
    }

    double speedup = time3N_ms / std::max(timeScalar_ms, 1e-6);
    std::cout << "3N x 3N LDLT solve time: " << time3N_ms << " ms" << std::endl;
    std::cout << "Scalar N x N + 3 RHS LDLT solve time: " << timeScalar_ms
              << " ms" << std::endl;
    std::cout << "Speedup of Scalar + 3 RHS vs 3N: " << speedup << "x"
              << std::endl;
    CHECK(speedup > 1.5);
  }
}

TEST_CASE("MEHPForceBalance2 Metal Single-Precision Solvers & Robust CPU "
          "Fallback on Ill-Conditioned Networks",
          "[MEHPSimulator][Metal][IllConditioned][Fallback]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "\n=== Testing Single-Precision GPU Solvers & CPU Fallback on "
               "Ill-Conditioned Networks ==="
            << std::endl;
  const size_t numNodes = 200;
  std::vector<Eigen::Triplet<double>> trips;
  trips.reserve(numNodes * 3);
  for (size_t i = 0; i < numNodes - 1; ++i) {
    double stiffness = (i % 10 == 0) ? 1e4 : 1.0;
    trips.emplace_back(i, i + 1, -stiffness);
    trips.emplace_back(i + 1, i, -stiffness);
  }
  trips.emplace_back(numNodes - 2, numNodes - 1, -1e-3);
  trips.emplace_back(numNodes - 1, numNodes - 2, -1e-3);

  Eigen::VectorXd diag =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numNodes));
  for (const Eigen::Triplet<double>& tr : trips) {
    diag[tr.row()] -= tr.value();
  }
  for (size_t i = 0; i < numNodes; ++i) {
    trips.emplace_back(i, i, diag[static_cast<Eigen::Index>(i)] + 0.01);
  }
  Eigen::SparseMatrix<double> scalarL(static_cast<Eigen::Index>(numNodes),
                                      static_cast<Eigen::Index>(numNodes));
  scalarL.setFromTriplets(trips.begin(), trips.end());
  scalarL.makeCompressed();

  Eigen::VectorXd b =
    Eigen::VectorXd::Random(static_cast<Eigen::Index>(numNodes * 3));
  double bNorm = b.norm();
  const double targetTol = 1e-8;

  SECTION(
    "Float32 GPU without fallback on ill-conditioned network hits float floor")
  {
    int itersNoFallback = 0;
    Eigen::VectorXd xNoFallback = pcm::solveSLEMetalCG3D(scalarL,
                                                         b,
                                                         targetTol,
                                                         1000,
                                                         itersNoFallback,
                                                         Eigen::VectorXd(),
                                                         false,
                                                         true,
                                                         -1,
                                                         false);
    Eigen::VectorXd AxNo = pcm::spmvMetal3D(scalarL, xNoFallback);
    double relResNo = (b - AxNo).norm() / bNorm;
    std::cout << "GPU Float32 (no fallback) Rel Residual: " << relResNo
              << ", Iterations: " << itersNoFallback << std::endl;
    CHECK(relResNo > targetTol);
  }

  SECTION("Robust CPU Double-Precision Fallback achieves tight tolerance")
  {
    int itersFallback = 0;
    Eigen::VectorXd xFallback = pcm::solveSLEMetalCG3D(scalarL,
                                                       b,
                                                       targetTol,
                                                       1000,
                                                       itersFallback,
                                                       Eigen::VectorXd(),
                                                       false,
                                                       true,
                                                       -1,
                                                       true);

    Eigen::MatrixXd xMat(static_cast<Eigen::Index>(numNodes), 3),
      bMat(static_cast<Eigen::Index>(numNodes), 3);
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(numNodes); ++i) {
      xMat(i, 0) = xFallback[3 * i + 0];
      xMat(i, 1) = xFallback[3 * i + 1];
      xMat(i, 2) = xFallback[3 * i + 2];
      bMat(i, 0) = b[3 * i + 0];
      bMat(i, 1) = b[3 * i + 1];
      bMat(i, 2) = b[3 * i + 2];
    }
    double relResFall = (bMat - scalarL * xMat).norm() / bMat.norm();
    std::cout
      << "GPU with CPU Double Fallback Rel Residual (double-precision): "
      << relResFall << ", Total Iterations: " << itersFallback << std::endl;
    CHECK(relResFall <= 1e-7);
  }
}

TEST_CASE(
  "MEHPForceBalance2 Metal Pinned Reference Node vs Center-of-Mass Projection",
  "[MEHPSimulator][Metal][PinnedNode][EliminationTree]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "\n=== Testing Elimination Tree / Pinned Reference Node vs "
               "Center-of-Mass Projection ==="
            << std::endl;
  const size_t numNodes = 400;
  std::vector<Eigen::Triplet<double>> trips;
  trips.reserve(numNodes * 4);
  for (size_t i = 0; i < numNodes - 1; ++i) {
    trips.emplace_back(i, i + 1, -1.0);
    trips.emplace_back(i + 1, i, -1.0);
  }
  trips.emplace_back(numNodes - 1, 0, -1.0);
  trips.emplace_back(0, numNodes - 1, -1.0);
  for (size_t i = 0; i < numNodes / 8; ++i) {
    size_t u = (i * 7) % numNodes;
    size_t v = (i * 13 + 50) % numNodes;
    if (u != v) {
      trips.emplace_back(u, v, -0.5);
      trips.emplace_back(v, u, -0.5);
    }
  }

  Eigen::VectorXd diag =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numNodes));
  for (const Eigen::Triplet<double>& tr : trips) {
    diag[tr.row()] -= tr.value();
  }
  for (size_t i = 0; i < numNodes; ++i) {
    trips.emplace_back(i, i, diag[static_cast<Eigen::Index>(i)]);
  }
  Eigen::SparseMatrix<double> L_periodic(static_cast<Eigen::Index>(numNodes),
                                         static_cast<Eigen::Index>(numNodes));
  L_periodic.setFromTriplets(trips.begin(), trips.end());
  L_periodic.makeCompressed();

  Eigen::VectorXd b =
    Eigen::VectorXd::Random(static_cast<Eigen::Index>(numNodes * 3));
  for (int d = 0; d < 3; ++d) {
    double mean = 0.0;
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(numNodes); ++i)
      mean += b[3 * i + d];
    mean /= static_cast<double>(numNodes);
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(numNodes); ++i)
      b[3 * i + d] -= mean;
  }

  auto t0 = std::chrono::high_resolution_clock::now();
  int itersCom = 0;
  Eigen::VectorXd xCom = pcm::solveSLEMetalCG3D(
    L_periodic, b, 1e-4, 500, itersCom, Eigen::VectorXd(), true, true, -1);
  auto t1 = std::chrono::high_resolution_clock::now();
  double timeCom_ms =
    std::chrono::duration<double, std::milli>(t1 - t0).count();

  auto t2 = std::chrono::high_resolution_clock::now();
  int itersPinned = 0;
  Eigen::VectorXd xPinned = pcm::solveSLEMetalCG3DPinned(
    L_periodic, b, 1e-4, 500, itersPinned, Eigen::VectorXd(), 0, true);
  auto t3 = std::chrono::high_resolution_clock::now();
  double timePinned_ms =
    std::chrono::duration<double, std::milli>(t3 - t2).count();

  std::cout << "COM Projection Method:   Iterations = " << itersCom
            << ", Time = " << timeCom_ms << " ms\n"
            << "Pinned Reference Node:   Iterations = " << itersPinned
            << ", Time = " << timePinned_ms << " ms\n"
            << "Iteration Reduction:     "
            << (100.0 * (itersCom - itersPinned) / std::max(itersCom, 1))
            << "%\n"
            << "==============================================================="
               "==========\n";

  Eigen::MatrixXd xComMat(static_cast<Eigen::Index>(numNodes), 3),
    xPinnedMat(static_cast<Eigen::Index>(numNodes), 3),
    bMat(static_cast<Eigen::Index>(numNodes), 3);
  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(numNodes); ++i) {
    xComMat(i, 0) = xCom[3 * i + 0];
    xComMat(i, 1) = xCom[3 * i + 1];
    xComMat(i, 2) = xCom[3 * i + 2];
    xPinnedMat(i, 0) = xPinned[3 * i + 0];
    xPinnedMat(i, 1) = xPinned[3 * i + 1];
    xPinnedMat(i, 2) = xPinned[3 * i + 2];
    bMat(i, 0) = b[3 * i + 0];
    bMat(i, 1) = b[3 * i + 1];
    bMat(i, 2) = b[3 * i + 2];
  }
  double relResCom = (bMat - L_periodic * xComMat).norm() / bMat.norm();
  double relResPinned = (bMat - L_periodic * xPinnedMat).norm() / bMat.norm();
  std::cout << "COM Actual Rel Residual:    " << relResCom << "\n"
            << "Pinned Actual Rel Residual: " << relResPinned << "\n";

  CHECK(std::abs(xPinned[0]) < 1e-6);
  CHECK(std::abs(xPinned[1]) < 1e-6);
  CHECK(std::abs(xPinned[2]) < 1e-6);
  CHECK(relResPinned <= 1e-3);
  CHECK(timePinned_ms > 0.0);
}

TEST_CASE(
  "MEHPForceBalance2 Metal Hybrid SIMDgroup SpMM Degree-Aware Work-Queue",
  "[MEHPSimulator][Metal][Hybrid][SpMM]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout
    << "\n=== Testing Hybrid SIMDgroup SpMM: Degree-Aware Work-Queue ==="
    << std::endl;
  const size_t numNodes = 4000;
  std::vector<Eigen::Triplet<double>> trips;
  trips.reserve(numNodes * 3);
  for (size_t i = 0; i < numNodes - 1; ++i) {
    trips.emplace_back(i, i + 1, -1.0);
    trips.emplace_back(i + 1, i, -1.0);
  }
  for (size_t i = 0; i < numNodes / 15; ++i) {
    size_t a = (i * 29) % numNodes;
    size_t b = (i * 47 + 100) % numNodes;
    if (a != b) {
      trips.emplace_back(a, b, -1.0);
      trips.emplace_back(b, a, -1.0);
    }
  }

  Eigen::VectorXd diag =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numNodes));
  for (const Eigen::Triplet<double>& tr : trips) {
    diag[tr.row()] -= tr.value();
  }
  for (size_t i = 0; i < numNodes; ++i) {
    trips.emplace_back(i, i, diag[static_cast<Eigen::Index>(i)] + 0.1);
  }
  Eigen::SparseMatrix<double> scalarL(static_cast<Eigen::Index>(numNodes),
                                      static_cast<Eigen::Index>(numNodes));
  scalarL.setFromTriplets(trips.begin(), trips.end());
  scalarL.makeCompressed();

  Eigen::VectorXd x =
    Eigen::VectorXd::Random(static_cast<Eigen::Index>(numNodes * 3));

  Eigen::VectorXd yUniform = pcm::spmvMetal3D(scalarL, x);
  Eigen::VectorXd yHybrid = pcm::spmvMetal3DHybrid(scalarL, x, 8);
  double diff = (yUniform - yHybrid).cwiseAbs().maxCoeff();
  std::cout << "Hybrid vs Uniform SpMV Max Diff: " << diff << std::endl;
  CHECK(diff < 1e-4);

  pcm::HybridBenchmarkResult bench = pcm::benchmarkHybridSpMVMetal(scalarL, 50);
  std::cout << "Polymer network beads: Low-degree (<4) = "
            << bench.numLowDegreeRows << " ("
            << (100.0 * bench.numLowDegreeRows / numNodes) << "%), "
            << "High-degree (>=4) = " << bench.numHighDegreeRows << "\n"
            << "Uniform Coop2 Time: " << bench.timeCoop2_ms << " ms\n"
            << "Uniform Coop8 Time: " << bench.timeCoop8_ms << " ms\n"
            << "Degree-Aware Hybrid Queue Time: " << bench.timeHybrid_ms
            << " ms\n"
            << "Speedup Hybrid vs Coop8: " << bench.speedupHybridVs8 << "x\n"
            << "==============================================================="
               "==========\n";

  CHECK(bench.numLowDegreeRows >=
        static_cast<uint32_t>(0.80 * static_cast<double>(numNodes)));
  CHECK(bench.timeHybrid_ms > 0.0);
}

TEST_CASE("MEHPForceBalance2 Metal Zero-Copy End-to-End Simulation Pipeline",
          "[MEHPSimulator][Metal][ZeroCopy]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  std::cout << "\n=== Testing Zero-Copy End-to-End Simulation Pipeline ==="
            << std::endl;
  const size_t numNodes = 6;
  Eigen::SparseMatrix<double> scalarA(static_cast<Eigen::Index>(numNodes),
                                      static_cast<Eigen::Index>(numNodes));
  std::vector<Eigen::Triplet<double>> trips;
  for (size_t i = 0; i < numNodes - 1; ++i) {
    trips.emplace_back(i, i + 1, -1.0);
    trips.emplace_back(i + 1, i, -1.0);
  }
  for (size_t i = 0; i < numNodes; ++i) {
    trips.emplace_back(i, i, 3.0);
  }
  scalarA.setFromTriplets(trips.begin(), trips.end());
  scalarA.makeCompressed();

  Eigen::VectorXd b =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numNodes * 3));
  b[0] = 1.0;
  b[3 * static_cast<Eigen::Index>(numNodes - 1)] = -1.0;

  std::vector<int> sA = { 0, 1, 2, 3, 4 };
  std::vector<int> sB = { 1, 2, 3, 4, 5 };
  std::vector<double> boxOffset(15, 0.0);
  std::vector<double> contour(5, 1.0);

  pcm::SpringRelaxationData springData;
  springData.springIndexA = sA.data();
  springData.springIndexB = sB.data();
  springData.springBoxOffset = boxOffset.data();
  springData.springContourLength = contour.data();
  springData.numSprings = 5;
  springData.breakingThreshold = 100.0;
  springData.inactiveCutoff = 0.0;

  pcm::GpuRelaxationStepResult result =
    pcm::runGpuRelaxationStep(scalarA,
                              b,
                              1e-4,
                              100,
                              springData,
                              Eigen::VectorXd(),
                              false,
                              true,
                              -1,
                              true);

  CHECK(result.converged);
  CHECK(result.numBroken == 0);
  CHECK(result.totalFlagged == 0);

  const Eigen::VectorXd& coords = result.solutionCoordinates;
  CHECK(coords.size() == static_cast<Eigen::Index>(numNodes * 3));
  CHECK(coords.norm() > 0.0);
}

#endif

TEST_CASE("MEHPForceBalance2 in-place CSR matrix update on strand breaking",
          "[MEHPSimulator]")
{
  std::cout << "\n=== Testing In-Place CSR Matrix Update on Strand Breaking ==="
            << std::endl;
  size_t nrOfBeads = 20;
  size_t nrOfChains = 4;
  pe::Universe universe = pe::Universe(10.0, 10.0, 10.0);
  for (size_t i = 0; i < nrOfChains; ++i) {
    pe::AtomId beadOffset = static_cast<pe::AtomId>(i * nrOfBeads);
    std::vector<pe::AtomId> atomIds(nrOfBeads);
    std::iota(atomIds.begin(), atomIds.end(), 1 + beadOffset);
    std::vector<double> coords(nrOfBeads);
    std::iota(
      coords.begin(), coords.end(), 1. + static_cast<double>(beadOffset));
    universe.addAtoms(atomIds,
                      std::vector<int>(nrOfBeads, 1),
                      coords,
                      coords,
                      coords,
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0));
    std::vector<pe::AtomId> bondFrom(nrOfBeads - 1);
    std::vector<pe::AtomId> bondTo(nrOfBeads - 1);
    std::iota(bondFrom.begin(), bondFrom.end(), 1 + beadOffset);
    std::iota(bondTo.begin(), bondTo.end(), 2 + beadOffset);
    universe.addBonds(bondFrom, bondTo);
  }
  universe.addBonds({ 1, 21, 41 }, { 21, 41, 1 });

  pcm::MEHPSimulator fb(
    universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
  pcm::MEHPLinearSolverConfig cfg;
  cfg.simplificationMode = pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
  cfg.inactiveRemovalCutoff = 1e-6;
  cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
  cfg.springBreakingLength = 5.0;

  size_t initSprings = fb.getNrOfSprings();
  CHECK_NOTHROW(fb.run(cfg));
  CHECK_NOTHROW(fb.validateNetwork());
  std::cout << "Initial springs: " << initSprings
            << ", Final active springs: " << fb.getNrOfActiveSprings()
            << std::endl;
}

TEST_CASE("MEHPForceBalance2 In-Place CSR Updates with Threshold Rebuild",
          "[MEHPSimulator][CSR][threshold]")
{
  pe::Universe universe(30.0, 30.0, 30.0);
  const size_t nrOfChains = 3;
  const size_t nrOfBeads = 20;

  for (size_t chainIdx = 0; chainIdx < nrOfChains; ++chainIdx) {
    pe::AtomId beadOffset = static_cast<pe::AtomId>(chainIdx * nrOfBeads);
    std::vector<pe::AtomId> atomIds(nrOfBeads);
    std::iota(atomIds.begin(), atomIds.end(), 1 + beadOffset);
    std::vector<double> coords(nrOfBeads);
    std::iota(
      coords.begin(), coords.end(), 1.0 + static_cast<double>(beadOffset));
    universe.addAtoms(atomIds,
                      std::vector<int>(nrOfBeads, 1),
                      coords,
                      coords,
                      coords,
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0),
                      std::vector<int>(nrOfBeads, 0));
    std::vector<pe::AtomId> bondFrom(nrOfBeads - 1);
    std::vector<pe::AtomId> bondTo(nrOfBeads - 1);
    std::iota(bondFrom.begin(), bondFrom.end(), 1 + beadOffset);
    std::iota(bondTo.begin(), bondTo.end(), 2 + beadOffset);
    universe.addBonds(bondFrom, bondTo);
  }
  universe.addBonds(std::vector<pe::AtomId>{ 1, 21, 41 },
                    std::vector<pe::AtomId>{ 21, 41, 1 });

  SECTION("Threshold configuration getter and setter")
  {
    pcm::MEHPLinearSolverConfig cfg;
    CHECK(cfg.inPlaceRebuildThreshold == Catch::Approx(0.15));
    pcm::LinearSystemMEHPSolver solver(cfg);
    CHECK(solver.getConfig().inPlaceRebuildThreshold == Catch::Approx(0.15));
    cfg.inPlaceRebuildThreshold = 0.20;
    solver.setConfig(cfg);
    CHECK(solver.getConfig().inPlaceRebuildThreshold == Catch::Approx(0.20));
  }

  SECTION("In-place update and threshold rebuild")
  {
    const double rebuildThreshold = GENERATE(0.90, 0.05);
    const pcm::SLESolver solver = GENERATE(pcm::SLESolver::CONJUGATE_GRADIENT,
                                           pcm::SLESolver::SIMPLICIAL_LDLT);
    pcm::MEHPSimulator fb(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-6;
    cfg.solver = solver;
    cfg.springBreakingLength = 5.0;
    cfg.inPlaceRebuildThreshold = rebuildThreshold;
    CHECK_NOTHROW(fb.run(cfg));
    CHECK_NOTHROW(fb.validateNetwork());
  }
}

#ifdef CEREALIZABLE
TEST_CASE("MEHPForceBalance2 Cereal Serialization (1A.10)",
          "[bugfixes][MEHPSimulator][cereal]")
{
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::string inputFile =
    suspectedPath + "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  SECTION("Default Hookean evaluator round-trip")
  {
    pcm::MEHPSimulator fb =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe, 250, 2.0, 0.0, 100, 0.0);
    REQUIRE(fb.getNrOfLinks() > fb.getNrOfNodes());
    fb.setForceEvaluator(std::make_shared<pcm::HookeanForceEvaluator>(2.5));
    pcm::MEHPLinearSolverConfig cfg;
    fb.run(cfg);

    std::string serialized = fb.serializeToString();
    CHECK(!serialized.empty());

    pcm::MEHPSimulator restored =
      pcm::MEHPSimulator::constructFromString(serialized);
    CHECK(restored.getNrOfNodes() == fb.getNrOfNodes());
    CHECK(restored.getNrOfLinks() == fb.getNrOfLinks());
    CHECK(restored.getNrOfStrands() == fb.getNrOfStrands());
    CHECK(restored.getNrOfSprings() == fb.getNrOfSprings());
    CHECK(restored.getCurrentDisplacements().size() ==
          fb.getCurrentDisplacements().size());
    CHECK((restored.getCurrentDisplacements() - fb.getCurrentDisplacements())
            .norm() < 1e-12);
    CHECK(restored.getForceEvaluator()->isLinear());
    CHECK(restored.getForceEvaluator()->getKappa() == Catch::Approx(2.5));
    CHECK(restored.getEnergy() == Catch::Approx(fb.getEnergy()));
    CHECK(restored.getStressTensor().isApprox(fb.getStressTensor(), 1e-12));
    CHECK(restored.getLastSolveResult().exitReason ==
          fb.getLastSolveResult().exitReason);
    CHECK_NOTHROW(restored.validateNetwork());
  }

  SECTION("NonGaussianSpringForceEvaluator round-trip with fixed entanglements")
  {
    pcm::MEHPSimulator fb =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe,
        30,
        2.5,
        0.0,
        5,
        2.0,
        "cereal_ng_seed",
        2,
        pcm::EntanglementMode::MERGED_LINKS,
        true,
        EntanglementFilteringMode::NONE,
        std::make_shared<pcm::NonGaussianSpringForceEvaluator>(1.7, 0.9));
    pcm::MEHPNonlinearSolverConfig nlCfg;
    nlCfg.maxNrOfSteps = 200;
    nlCfg.nonConvergenceBehaviour = pcm::NonConvergenceBehaviour::RETURN;
    fb.run(nlCfg);

    std::string serialized = fb.serializeToString();
    CHECK(!serialized.empty());

    pcm::MEHPSimulator restored =
      pcm::MEHPSimulator::constructFromString(serialized);
    CHECK_FALSE(restored.getForceEvaluator()->isLinear());
    CHECK(restored.getForceEvaluator()->getKappa() == Catch::Approx(1.7));
    CHECK(restored.getNrOfLinks() == fb.getNrOfLinks());
    CHECK(restored.getNrOfSprings() == fb.getNrOfSprings());
    CHECK(restored.getEnergy() == Catch::Approx(fb.getEnergy()));
    CHECK(restored.getStressTensor().isApprox(fb.getStressTensor(), 1e-12));
    CHECK(restored.getResidualNorm() == Catch::Approx(fb.getResidualNorm()));
    CHECK_NOTHROW(restored.validateNetwork());
  }
}
#endif

TEST_CASE("MEHPForceBalance2 2D Mode and Gamma Normalization (1A.5, 1A.8)",
          "[bugfixes][MEHPSimulator][2D]")
{
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::string inputFile =
    suspectedPath + "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  SECTION("2D simulation keeps z-displacements zero (1A.5)")
  {
    pcm::MEHPSimulator fb2D(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, true);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-6;
    cfg.solver = pcm::SLESolver::DEFAULT;
    fb2D.run(cfg);
    const Eigen::VectorXd u = fb2D.getCurrentDisplacements();
    for (Eigen::Index link = 0;
         link < static_cast<Eigen::Index>(fb2D.getNrOfLinks());
         ++link) {
      CHECK(std::abs(u[3 * link + 2]) < 1e-12);
    }
  }

  SECTION("Gamma factor normalization with slip-links (1A.8)")
  {
    pcm::MEHPSimulator fbWithLinks =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe, 250, 2.0, 0.0, 100, 0.0);
    REQUIRE(fbWithLinks.getNrOfSprings() >
            fbWithLinks.getNrOfStrands()); // partial springs > strands
    double gammaAuto = fbWithLinks.getGammaFactor(1.0, -1);
    Eigen::VectorXd gammaVec = fbWithLinks.getGammaFactors(1.0);
    double expectedGamma =
      gammaVec.sum() / static_cast<double>(fbWithLinks.getNrOfStrands());
    CHECK(gammaAuto == Catch::Approx(expectedGamma));
    CHECK(gammaAuto > gammaVec.mean());
  }
}

TEST_CASE("MEHPForceBalance2 Adaptive Solver Fallback (CG to BiCGSTAB)",
          "[MEHPSimulator][solver][fallback][CG][BiCGSTAB]")
{
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::string inputFile =
    suspectedPath +
    "/structure/"
    "crosslinked_p_1_0.5_melt_100_a_158_100_xlinks_v_13.V-fixed.structure.out-"
    "equilibration_do_crosslink.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  SECTION("Configuration getter and setter")
  {
    pcm::MEHPLinearSolverConfig cfg;
    CHECK(cfg.cgFallbackMaxIterations == 20000);
    pcm::LinearSystemMEHPSolver solver(cfg);
    CHECK(solver.getConfig().cgFallbackMaxIterations == 20000);
    cfg.cgFallbackMaxIterations = 15000;
    solver.setConfig(cfg);
    CHECK(solver.getConfig().cgFallbackMaxIterations == 15000);
    cfg.cgFallbackMaxIterations = 0;
    solver.setConfig(cfg);
    CHECK(solver.getConfig().cgFallbackMaxIterations == 0);
  }

  SECTION("CG fallback behavior with cgFallbackMaxIterations")
  {
    int cgFallbackMaxIter = 0;
    double residualReduction = 0.0;
    bool expectFallback = false;
    pcm::SLESolver expectedSolver = pcm::SLESolver::CONJUGATE_GRADIENT;
    bool checkExit = false;
    std::tie(cgFallbackMaxIter,
             residualReduction,
             expectFallback,
             expectedSolver,
             checkExit) =
      GENERATE(table<int, double, bool, pcm::SLESolver, bool>({
        { 20000, 1e-12, false, pcm::SLESolver::CONJUGATE_GRADIENT, true },
        { 10, 1e-8, true, pcm::SLESolver::BICGSTAB, true },
        { 0, 1e-12, false, pcm::SLESolver::CONJUGATE_GRADIENT, false },
      }));

    pcm::MEHPSimulator fb(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    REQUIRE(fb.getNrOfLinks() <= fb.getNrOfNodes());

    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-6;
    cfg.solver = pcm::SLESolver::DEFAULT;
    cfg.residualReduction = residualReduction;
    cfg.maxIterations = 50000;
    cfg.cgFallbackMaxIterations = cgFallbackMaxIter;
    fb.run(cfg);

    CHECK(fb.getLastSolveResult().cgFallbackTriggered == expectFallback);
    CHECK(fb.getLastSolveResult().effectiveSLESolver == expectedSolver);
    if (checkExit) {
      CHECK(fb.getExitReason() == pcm::ExitReason::X_TOLERANCE);
    }
  }

  SECTION("Default solver is ConjugateGradient even when links > nodes")
  {
    pcm::MEHPSimulator fb =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe, 50, 4.0, 0.0, 50, 3.0, "12345");
    REQUIRE(fb.getNetwork().nrOfLinks > fb.getNetwork().nrOfNodes);

    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-6;
    cfg.solver = pcm::SLESolver::DEFAULT;
    cfg.residualReduction = 1e-12;
    cfg.maxIterations = 50000;
    fb.run(cfg);

    CHECK((fb.getLastSolveResult().effectiveSLESolver ==
             pcm::SLESolver::CONJUGATE_GRADIENT ||
           (fb.getLastSolveResult().cgFallbackTriggered &&
            fb.getLastSolveResult().effectiveSLESolver ==
              pcm::SLESolver::BICGSTAB)));
    CHECK(fb.getExitReason() == pcm::ExitReason::X_TOLERANCE);
  }

  SECTION("Ill-conditioned network is rescued by BiCGSTAB instead of stalling")
  {
    pcm::MEHPSimulator fbStalled(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    REQUIRE(fbStalled.getNrOfLinks() <= fbStalled.getNrOfNodes());

    pcm::MEHPLinearSolverConfig stalledCfg;
    stalledCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    stalledCfg.inactiveRemovalCutoff = 1e-6;
    stalledCfg.solver = pcm::SLESolver::DEFAULT;
    stalledCfg.residualReduction = 1e-12;
    stalledCfg.maxIterations = 25;
    stalledCfg.cgFallbackMaxIterations = 0;
    // a separate simulator, since the failed run keeps its partial solution
    pcm::MEHPSimulator fbThrowing(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    CHECK_THROWS_AS(fbThrowing.run(stalledCfg), std::runtime_error);
    stalledCfg.nonConvergenceBehaviour = pcm::NonConvergenceBehaviour::RETURN;
    fbStalled.run(stalledCfg);
    CHECK(fbStalled.getExitReason() == pcm::ExitReason::MAX_STEPS);
    CHECK(!fbStalled.getLastSolveResult().cgFallbackTriggered);
    CHECK(fbStalled.getLastSolveResult().effectiveSLESolver ==
          pcm::SLESolver::CONJUGATE_GRADIENT);
    double stalledResidual = fbStalled.getResidualNorm();
    CHECK(stalledResidual > 1e-10);

    pcm::MEHPSimulator fbRescued(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig rescuedCfg;
    rescuedCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    rescuedCfg.inactiveRemovalCutoff = 1e-6;
    rescuedCfg.solver = pcm::SLESolver::DEFAULT;
    rescuedCfg.residualReduction = 1e-8;
    rescuedCfg.maxIterations = 50000;
    rescuedCfg.cgFallbackMaxIterations = 25;
    fbRescued.run(rescuedCfg);
    CHECK(fbRescued.getLastSolveResult().cgFallbackTriggered);
    CHECK(fbRescued.getLastSolveResult().effectiveSLESolver ==
          pcm::SLESolver::BICGSTAB);
    CHECK(fbRescued.getExitReason() == pcm::ExitReason::X_TOLERANCE);
    double rescuedResidual = fbRescued.getResidualNorm();
    CHECK(rescuedResidual < 1e-6);
    CHECK(rescuedResidual * 1000.0 < stalledResidual);
  }
}

TEST_CASE("MEHPSimulator cross-solver parity on phantom and fixed-entanglement "
          "networks",
          "[analysis][MEHPSimulator]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  auto checkParity = [](const pcm::MEHPNetwork& baseNet) {
    pcm::MEHPSimulator simLinear(baseNet);
    pcm::MEHPSimulator simSlipFixed(baseNet);
    pcm::MEHPSimulator simNonlinear(baseNet);

    pcm::MEHPLinearSolverConfig linCfg;
    linCfg.solver = pcm::SLESolver::DEFAULT;
    linCfg.residualReduction = 1e-10;
    linCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.slipMode = pcm::SlipMode::FIXED;
    slCfg.maxNrOfSteps = 25000;
    slCfg.xtol = 1e-13;
    slCfg.oneOverSpringPartitionUpperLimit = -1.0;
    slCfg.doInnerIterations = true;
    slCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;

    pcm::MEHPNonlinearSolverConfig nlCfg;
    nlCfg.algorithm = pcm::NonlinearSolverAlgorithm::LD_LBFGS;
    nlCfg.maxNrOfSteps = 50000;
    nlCfg.xtol = 1e-14;
    nlCfg.ftol = 1e-14;
    nlCfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;

    const pcm::MEHPSolveResult resLin = simLinear.run(linCfg);
    const pcm::MEHPSolveResult resSl = simSlipFixed.run(slCfg);
    const pcm::MEHPSolveResult resNl = simNonlinear.run(nlCfg);

    CHECK(resLin.residual < 1e-6);
    CHECK(resSl.residual < 1e-4);
    CHECK(resNl.residual < 1e-3);

    CHECK_THAT(simSlipFixed.getEnergy(),
               Catch::Matchers::WithinRel(simLinear.getEnergy(), 1e-3));
    CHECK_THAT(simNonlinear.getEnergy(),
               Catch::Matchers::WithinRel(simLinear.getEnergy(), 1e-3));
    CHECK_THAT(simSlipFixed.getGammaFactor(1.0),
               Catch::Matchers::WithinRel(simLinear.getGammaFactor(1.0), 1e-3));
    CHECK_THAT(simNonlinear.getGammaFactor(1.0),
               Catch::Matchers::WithinRel(simLinear.getGammaFactor(1.0), 1e-3));
    CHECK_THAT(simSlipFixed.getPressure(),
               Catch::Matchers::WithinRel(simLinear.getPressure(), 1e-3));
    CHECK_THAT(simNonlinear.getPressure(),
               Catch::Matchers::WithinRel(simLinear.getPressure(), 1e-3));
    CHECK(simSlipFixed.getStressTensor().isApprox(simLinear.getStressTensor(),
                                                  1e-2));
    CHECK(simNonlinear.getStressTensor().isApprox(simLinear.getStressTensor(),
                                                  1e-2));
  };

  SECTION("Phantom network")
  {
    const pcm::MEHPNetwork net = pcm::MEHPNetwork::fromUniverse(
      universe, {}, 2, pcm::EntanglementMode::NONE);
    checkParity(net);
  }

  SECTION("Fixed merged-link entanglement network")
  {
    const pcm::MEHPNetwork net =
      pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
        universe,
        30,
        2.5,
        0.0,
        10,
        2.0,
        "parity_seed",
        2,
        pcm::EntanglementMode::MERGED_LINKS);
    REQUIRE(net.nrOfLinks > net.nrOfNodes);
    REQUIRE(net.nrOfSprings > net.nrOfStrands);
    checkParity(net);
  }
}

TEST_CASE("MEHPForceEvaluator stiffness and NonGaussian fixed-entanglement "
          "solve",
          "[analysis][MEHPSimulator][NonGaussianSpringForceEvaluator]")
{
  SECTION("Analytical spring stiffness matches central finite differences")
  {
    const pcm::HookeanForceEvaluator hookean(2.3);
    const pcm::NonGaussianSpringForceEvaluator langevin(1.7, 0.8);
    const bool useHookean = GENERATE(true, false);
    const pcm::MEHPForceEvaluator* evalPtr =
      useHookean ? static_cast<const pcm::MEHPForceEvaluator*>(&hookean)
                 : static_cast<const pcm::MEHPForceEvaluator*>(&langevin);
    const double rx = GENERATE(take(5, random(-1.5, 1.5)));
    const double ry = GENERATE(take(5, random(-1.5, 1.5)));
    const double rz = GENERATE(take(5, random(-1.5, 1.5)));
    const Eigen::Vector3d r(rx, ry, rz);
    const double N = 4.0;
    const double h = 1e-6;

    const Eigen::Matrix3d K = evalPtr->evaluateSpringStiffness(r, N);
    Eigen::Matrix3d Kfd = Eigen::Matrix3d::Zero();
    for (Eigen::Index col = 0; col < 3; ++col) {
      Eigen::Vector3d dr = Eigen::Vector3d::Zero();
      dr[col] = h;
      const Eigen::Vector3d fPlus = evalPtr->evaluateSpringForce(r + dr, N);
      const Eigen::Vector3d fMinus = evalPtr->evaluateSpringForce(r - dr, N);
      Kfd.col(col) = (fPlus - fMinus) / (2.0 * h);
    }
    CHECK(K.isApprox(Kfd, 1e-6));
  }

  SECTION("NonGaussian force evaluator on fixed merged-link entanglements")
  {
    const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                  "/structure/network_100_a_46.structure.out";
    REQUIRE(std::filesystem::exists(inputFile));

    pe::UniverseSequence universeSeq;
    universeSeq.initializeFromDataSequence({ { inputFile } });
    const pe::Universe universe = universeSeq.atIndex(0);

    const auto evaluator =
      std::make_shared<pcm::NonGaussianSpringForceEvaluator>(1.0, 1.0);
    CHECK_FALSE(evaluator->isLinear());

    pcm::MEHPSimulator sim =
      pcm::MEHPSimulator::constructWithRandomEntanglements(
        universe,
        25,
        2.5,
        0.0,
        5,
        2.0,
        "nongauss_ent",
        2,
        pcm::EntanglementMode::MERGED_LINKS,
        true,
        EntanglementFilteringMode::NONE,
        evaluator);
    REQUIRE(sim.getNrOfLinks() > sim.getNrOfNodes());
    REQUIRE(sim.getNrOfSprings() > sim.getNrOfStrands());

    const double initialEnergy = sim.getEnergy();
    const double initialResidual = sim.getResidualNorm();

    pcm::MEHPNonlinearSolverConfig nlCfg;
    nlCfg.algorithm = pcm::NonlinearSolverAlgorithm::LD_MMA;
    nlCfg.maxNrOfSteps = 20000;
    nlCfg.xtol = 1e-10;
    nlCfg.ftol = 1e-10;

    const pcm::MEHPSolveResult res = sim.run(nlCfg);
    CHECK(res.nrOfIterations > 0);
    CHECK(sim.getEnergy() <= initialEnergy);
    CHECK(sim.getResidualNorm() < initialResidual);
    CHECK_NOTHROW(sim.validateNetwork());
  }
}

TEST_CASE("MEHPSolver precondition validation throws std::invalid_argument",
          "[analysis][MEHPSimulator][exceptions]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  const pcm::HookeanForceEvaluator hookeanEval(1.0);
  const pcm::NonGaussianSpringForceEvaluator nonLinearEval(1.0, 1.0);

  pcm::MEHPNetwork mergedNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      10,
      2.5,
      0.0,
      2,
      2.0,
      "precond_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);
  pcm::MEHPNetwork springNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      10,
      2.5,
      0.0,
      2,
      2.0,
      "precond_seed",
      2,
      pcm::EntanglementMode::SPRING);
  REQUIRE(springNet.springIsEntanglement.any());

  Eigen::VectorXd uMerged =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * mergedNet.nrOfLinks));
  Eigen::VectorXd uSpring =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * springNet.nrOfLinks));

  SECTION("LinearSystemMEHPSolver preconditions")
  {
    pcm::LinearSystemMEHPSolver linDefault;
    CHECK_THROWS_AS(linDefault.solve(mergedNet, uMerged, nonLinearEval, false),
                    std::invalid_argument);

    pcm::MEHPLinearSolverConfig slidingCfg;
    slidingCfg.slipMode = pcm::SlipMode::SLIDING;
    pcm::LinearSystemMEHPSolver linSliding(slidingCfg);
    CHECK_THROWS_AS(linSliding.solve(mergedNet, uMerged, hookeanEval, false),
                    std::invalid_argument);
  }

  SECTION("SlipLinkRelaxationSolver preconditions")
  {
    pcm::SlipLinkRelaxationSolver slSolver;
    CHECK_THROWS_AS(slSolver.solve(mergedNet, uMerged, nonLinearEval, false),
                    std::invalid_argument);
    CHECK_THROWS_AS(slSolver.solve(springNet, uSpring, hookeanEval, false),
                    std::invalid_argument);
  }

  SECTION("NonlinearOptimizationSolver preconditions")
  {
    pcm::MEHPNonlinearSolverConfig slidingCfg;
    slidingCfg.slipMode = pcm::SlipMode::SLIDING;
    pcm::NonlinearOptimizationSolver nlSolver(slidingCfg);
    CHECK_THROWS_AS(nlSolver.solve(mergedNet, uMerged, nonLinearEval, false),
                    std::invalid_argument);
  }
}

TEST_CASE("MEHPNetwork merges periodic primary-loop and PBC-wrapping springs",
          "[analysis][MEHPNetwork][simplify]")
{
  const pe::Box box(10.0, 10.0, 10.0);

  SECTION("Periodic primary loop from unlinkBifunctionalLinks")
  {
    const bool keptIsA = GENERATE(true, false);
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2, 2 };
    cu.xlinkX = { 1.0, 5.0, 1.0 };
    cu.xlinkY = { 5.0, 5.0, 1.0 };
    cu.xlinkZ = { 5.0, 5.0, 5.0 };
    if (keptIsA) {
      cu.strandFrom = { 0, 1, 0 };
      cu.strandTo = { 1, 0, 2 };
    } else {
      cu.strandFrom = { 1, 0, 0 };
      cu.strandTo = { 0, 1, 2 };
    }
    cu.beadsInStrand = { 10, 10, 10 };

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box,
      cu,
      {},
      pcm::EntanglementMode::MERGED_LINKS,
      false,
      true,
      false,
      false);
    const Eigen::Index offsetSpringIdx = keptIsA ? 1 : 0;
    net.springBoxOffset.segment<3>(3 * offsetSpringIdx) =
      Eigen::Vector3d(10.0, 0.0, 0.0);
    Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
    REQUIRE_NOTHROW(net.validate(u));

    size_t nRemoved = 0;
    REQUIRE_NOTHROW(nRemoved = net.unlinkBifunctionalLinks(u, false));
    CHECK(nRemoved == 1);
    REQUIRE_NOTHROW(net.validate(u));
    CHECK(net.nrOfSprings == 2);

    const Eigen::Vector3d loopVec = net.evaluateSpringVector(u, 0);
    CHECK_THAT(loopVec.norm(), Catch::Matchers::WithinAbs(10.0, 1e-9));
    CHECK_THAT(loopVec[0], Catch::Matchers::WithinAbs(10.0, 1e-9));
    CHECK_THAT(loopVec[1], Catch::Matchers::WithinAbs(0.0, 1e-9));
    CHECK_THAT(loopVec[2], Catch::Matchers::WithinAbs(0.0, 1e-9));
  }

  SECTION("PBC-wrapping spring merge with assumeBoxLargeEnough = true")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2, 2 };
    cu.xlinkX = { 1.0, 5.5, 0.0 };
    cu.xlinkY = { 5.0, 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0, 5.0 };
    cu.strandFrom = { 0, 1 };
    cu.strandTo = { 1, 2 };
    cu.beadsInStrand = { 10, 10 };

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box,
      cu,
      {},
      pcm::EntanglementMode::MERGED_LINKS,
      false,
      true,
      false,
      true);
    Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
    REQUIRE_NOTHROW(net.validate(u));

    bool merged = false;
    REQUIRE_NOTHROW(merged = net.mergeSpringsAtLink(1, u, true));
    CHECK(merged);
    REQUIRE_NOTHROW(net.validate(u));
    CHECK(net.nrOfSprings == 1);

    const Eigen::Vector3d mergedVec = net.evaluateSpringVector(u, 0);
    CHECK_THAT(mergedVec[0], Catch::Matchers::WithinAbs(-1.0, 1e-9));
    CHECK_THAT(mergedVec[1], Catch::Matchers::WithinAbs(0.0, 1e-9));
    CHECK_THAT(mergedVec[2], Catch::Matchers::WithinAbs(0.0, 1e-9));
  }
}

TEST_CASE("MEHPSimulator simple shear, general triclinic deformation, and "
          "frame objectivity",
          "[analysis][MEHPSimulator][Box]")
{
  const std::string inputFile =
    std::string(PYLIMER_TEST_FIXTURES_DIR) +
    "/structure/3d-diamond-lattice_5x5x5_a_3_d_0.85_v_0.V-fixed.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));
  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  pcm::MEHPSimulator simEq(universe);
  simEq.run(pcm::MEHPLinearSolverConfig());
  const double gEq = simEq.getGammaFactors(1.0).sum() / universe.getVolume();
  const double p0 = gEq / 3.0;
  const Eigen::Matrix3d stressEq = simEq.getStressTensor();
  CHECK(gEq > 0.0);
  CHECK_THAT(stressEq.trace() / 3.0, Catch::Matchers::WithinRel(p0, 1e-4));

  // 1. Large simple shear (gamma = 1.5 > 0.5) checks shear stress & N1
  const double gamma = 1.5;
  const pe::Box shearedBox =
    universe.getBox().withSimpleShear(gamma, pe::ShearPlane::XY);
  pcm::MEHPSimulator simShear(simEq);
  simShear.deformTo(shearedBox);
  simShear.run(pcm::MEHPLinearSolverConfig());
  const Eigen::Matrix3d stressShear = simShear.getStressTensor();
  CHECK_THAT(stressShear(0, 1) / gamma, Catch::Matchers::WithinRel(p0, 1e-4));
  const double n1 = stressShear(0, 0) - stressShear(1, 1);
  CHECK_THAT(n1, Catch::Matchers::WithinRel(p0 * gamma * gamma, 1e-4));

  // 2. General 3D triclinic deformation F (det F = 1) + frame objectivity Q*F
  Eigen::Matrix3d F;
  F << 1.15, 0.35, -0.20, 0.05, 0.92, 0.28, -0.10, 0.12, 1.0;
  F /= std::cbrt(F.determinant());
  const pe::Box triBox = universe.getBox().deformedBy(F);
  pcm::MEHPSimulator simTri(simEq);
  simTri.deformTo(triBox);
  simTri.run(pcm::MEHPLinearSolverConfig());
  const Eigen::Matrix3d stressTri = simTri.getStressTensor();
  const Eigen::Matrix3d exactHookean = F * stressEq * F.transpose();
  CHECK(stressTri.isApprox(exactHookean, 1e-6));
  const Eigen::Matrix3d neoHookean =
    stressEq + p0 * ((F * F.transpose()) - Eigen::Matrix3d::Identity());
  CHECK(stressTri.isApprox(neoHookean, 1e-4));

  const Eigen::Matrix3d Q =
    Eigen::AngleAxisd(0.73, Eigen::Vector3d(1.0, -2.0, 0.5).normalized())
      .toRotationMatrix();
  const pe::Box rotTriBox = universe.getBox().deformedBy(Q * F);
  pcm::MEHPSimulator simRot(simEq);
  simRot.deformTo(rotTriBox);
  simRot.run(pcm::MEHPLinearSolverConfig());
  const Eigen::Matrix3d stressRot = simRot.getStressTensor();
  CHECK(stressRot.isApprox(Q * stressTri * Q.transpose(), 1e-9));

  // 3. Sliding slip-links under triclinic deformation preserve valid box
  // offsets
  pcm::MEHPSimulator simSlip =
    pcm::MEHPSimulator::constructWithRandomEntanglements(
      universe,
      20,
      3.0,
      0.0,
      0,
      0.0,
      "triclinic_slip_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);
  simSlip.deformTo(triBox);
  pcm::MEHPSlipLinkSolverConfig slipCfg;
  slipCfg.slipMode = pcm::SlipMode::SLIDING;
  slipCfg.maxNrOfSteps = 200;
  REQUIRE_NOTHROW(simSlip.run(slipCfg));
  const pcm::MEHPNetwork& slipNet = simSlip.getNetwork();
  CHECK(slipNet.box.isValidOffset(slipNet.springBoxOffset));
}

TEST_CASE("MEHPNetwork slip-link rail moves, rotations, swaps, and validation",
          "[analysis][MEHPNetwork]")
{
  const pe::Box box(10.0, 10.0, 10.0);

  SECTION("moveSlipLinkFromRailToRail retains partner strand and intra-chain "
          "slip-links")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2, 2, 2, 2 };
    cu.xlinkX = { 2.0, 6.0, 2.0, 4.0, 4.0 };
    cu.xlinkY = { 5.0, 5.0, 9.0, 2.0, 8.0 };
    cu.xlinkZ = { 5.0, 5.0, 5.0, 5.0, 5.0 };
    cu.strandFrom = { 0, 0, 3 };
    cu.strandTo = { 1, 2, 4 };
    cu.beadsInStrand = { 9, 9, 9 };

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::MERGED_LINKS);
    Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));

    // Place one slip-link on (s0, s2)
    Eigen::VectorXd x(1);
    Eigen::VectorXd y(1);
    Eigen::VectorXd z(1);
    x << 4.0;
    y << 5.0;
    z << 5.0;
    const size_t added1 = net.addSlipLinks({ 0 }, { 2 }, x, y, z, &u);
    REQUIRE(added1 == 1);
    const size_t slipL = net.nrOfLinks - 1;
    REQUIRE_NOTHROW(net.validate(u));

    const size_t srcSpring = net.springIndicesOfStrand[0].front();
    const size_t tgtSpring = net.springIndicesOfStrand[1].front();
    const size_t springsBefore = net.nrOfSprings;
    const long int newSp =
      net.moveSlipLinkFromRailToRail(srcSpring, tgtSpring, u, 1.0, false);
    REQUIRE(newSp >= 0);
    CHECK(net.nrOfSprings == springsBefore);
    REQUIRE_NOTHROW(net.validate(u));
    CHECK(net.strandIndicesOfLink[slipL].size() == 2);
    CHECK(std::find(net.strandIndicesOfLink[slipL].begin(),
                    net.strandIndicesOfLink[slipL].end(),
                    1) != net.strandIndicesOfLink[slipL].end());
    CHECK(std::find(net.strandIndicesOfLink[slipL].begin(),
                    net.strandIndicesOfLink[slipL].end(),
                    2) != net.strandIndicesOfLink[slipL].end());
    CHECK(std::find(net.strandIndicesOfLink[slipL].begin(),
                    net.strandIndicesOfLink[slipL].end(),
                    0) == net.strandIndicesOfLink[slipL].end());

    // Now test intra-chain slip-link on strand 0 alongside another slip-link M
    // so strand 0 has [0, intraSlipL, M, intraSlipL, 1] (no self-loop spring).
    pcm::MEHPNetwork intraNet = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::MERGED_LINKS);
    Eigen::VectorXd intraU =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * intraNet.nrOfLinks));
    REQUIRE(intraNet.addSlipLinks(
              { 0 }, { 2 }, x, y, z, { 0.5 }, { 0.5 }, &intraU) == 1);
    const size_t addedIntra =
      intraNet.addSlipLinks({ 0 }, { 0 }, x, y, z, { 0.25 }, { 0.75 }, &intraU);
    REQUIRE(addedIntra == 1);
    const size_t intraSlipL = intraNet.nrOfLinks - 1;
    REQUIRE(intraNet.getNumIntraChainSlipLinks() == 1);
    REQUIRE_NOTHROW(intraNet.validate(intraU));

    const size_t intraSrcSpring = intraNet.springIndicesOfStrand[0].front();
    const size_t intraTgtSpring = intraNet.springIndicesOfStrand[1].front();
    const size_t intraSpringsBefore = intraNet.nrOfSprings;
    const long int intraNewSp = intraNet.moveSlipLinkFromRailToRail(
      intraSrcSpring, intraTgtSpring, intraU, 1.0, false);
    REQUIRE(intraNewSp >= 0);
    CHECK(intraNet.nrOfSprings == intraSpringsBefore);
    REQUIRE_NOTHROW(intraNet.validate(intraU));
    // One leg of intraSlipL moved to strand 1, the second leg remains on 0!
    CHECK(intraNet.linkIndicesOfStrand[0].size() == 4);
    CHECK(intraNet.linkIndicesOfStrand[0][2] == intraSlipL);
    CHECK(std::find(intraNet.strandIndicesOfLink[intraSlipL].begin(),
                    intraNet.strandIndicesOfLink[intraSlipL].end(),
                    0) != intraNet.strandIndicesOfLink[intraSlipL].end());
    CHECK(std::find(intraNet.strandIndicesOfLink[intraSlipL].begin(),
                    intraNet.strandIndicesOfLink[intraSlipL].end(),
                    1) != intraNet.strandIndicesOfLink[intraSlipL].end());

    // Adjacent intra-chain slip-link [0, L, L, 1]: hopping one leg away
    // merges [0->L] with [L->L] into [0->L] without throwing on XOR.
    pcm::MEHPNetwork adjIntraNet = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::MERGED_LINKS);
    Eigen::VectorXd adjU = Eigen::VectorXd::Zero(
      static_cast<Eigen::Index>(3 * adjIntraNet.nrOfLinks));
    Eigen::VectorXd ax(1);
    Eigen::VectorXd ay(1);
    Eigen::VectorXd az(1);
    ax << 5.0;
    ay << 5.0;
    az << 5.0;
    REQUIRE(adjIntraNet.addSlipLinks(
              { 0 }, { 0 }, ax, ay, az, { 0.3 }, { 0.6 }, &adjU) == 1);
    REQUIRE(adjIntraNet.linkIndicesOfStrand[0].size() == 4);
    REQUIRE(adjIntraNet.linkIndicesOfStrand[0][1] ==
            adjIntraNet.linkIndicesOfStrand[0][2]);
    const size_t adjSlipL = adjIntraNet.linkIndicesOfStrand[0][1];
    const long int adjNewSp = adjIntraNet.moveSlipLinkFromRailToRail(
      adjIntraNet.springIndicesOfStrand[0].front(),
      adjIntraNet.springIndicesOfStrand[1].front(),
      adjU,
      1.0,
      false);
    REQUIRE(adjNewSp >= 0);
    REQUIRE_NOTHROW(adjIntraNet.validate(adjU));
    CHECK(adjIntraNet.linkIndicesOfStrand[0].size() == 3);
    CHECK(adjIntraNet.linkIndicesOfStrand[0][1] == adjSlipL);
    CHECK(adjIntraNet.linkIndicesOfStrand[1].size() == 3);
    CHECK(adjIntraNet.linkIndicesOfStrand[1][1] == adjSlipL);
  }

  SECTION("rotateSlipLinkAroundCrosslink supports primary-loop back() hopping "
          "and minAlpha rejection")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2 };
    cu.xlinkX = { 3.0, 7.0 };
    cu.xlinkY = { 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0 };
    cu.strandFrom = { 0 };
    cu.strandTo = { 0 };
    cu.beadsInStrand = { 9 };

    pcm::MEHPNetwork loopNet = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::MERGED_LINKS);
    Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * loopNet.nrOfLinks));

    // Place two slip-links on the primary loop so front() != back()
    Eigen::VectorXd x(2);
    Eigen::VectorXd y(2);
    Eigen::VectorXd z(2);
    x << 3.5, 4.5;
    y << 5.0, 5.0;
    z << 5.0, 5.0;
    REQUIRE(loopNet.addSlipLinks(
              { 0, 0 }, { 0, 0 }, x, y, z, { 0.2, 0.4 }, { 0.6, 0.8 }, &u) ==
            2);
    REQUIRE_NOTHROW(loopNet.validate(u));

    const size_t frontSpring = loopNet.springIndicesOfStrand[0].front();
    const size_t movedSlipLink = loopNet.linkIndicesOfStrand[0][1];
    const long int hopped =
      loopNet.rotateSlipLinkAroundCrosslink(frontSpring, u, 1.0, false, false);
    REQUIRE(hopped >= 0);
    REQUIRE_NOTHROW(loopNet.validate(u));
    // movedSlipLink hopped from front() onto back() of the primary loop
    CHECK(loopNet.linkIndicesOfStrand[0][loopNet.linkIndicesOfStrand[0].size() -
                                         2] == movedSlipLink);

    // minAlpha rejection for N * u_max <= 1 and <= 2
    pcm::CrosslinkerUniverse cuShort;
    cuShort.xlinkTypes = { 2, 2, 2 };
    cuShort.xlinkX = { 2.0, 6.0, 2.0 };
    cuShort.xlinkY = { 5.0, 5.0, 7.0 };
    cuShort.xlinkZ = { 5.0, 5.0, 5.0 };
    cuShort.strandFrom = { 0, 0 };
    cuShort.strandTo = { 1, 2 };
    cuShort.beadsInStrand = { 9, 1 }; // strand 1 has totalBonds = 2

    pcm::MEHPNetwork shortNet = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cuShort, {}, pcm::EntanglementMode::MERGED_LINKS);
    Eigen::VectorXd shortU =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * shortNet.nrOfLinks));
    Eigen::VectorXd sx(1);
    Eigen::VectorXd sy(1);
    Eigen::VectorXd sz(1);
    sx << 4.0;
    sy << 5.0;
    sz << 5.0;
    REQUIRE(shortNet.addSlipLinks(
              { 0 }, { 0 }, sx, sy, sz, { 0.2 }, { 0.8 }, &shortU) == 1);
    const size_t sp0 = shortNet.springIndicesOfStrand[0].front();

    // Target strand has N=2: with u_max = 0.5 -> N * u_max = 1.0 -> minAlpha =
    // 1.0 -> rejected
    CHECK(shortNet.rotateSlipLinkAroundCrosslink(sp0, shortU, 0.5, false) ==
          -1);
    // Target strand has N=2: with u_max = 1.0 -> N * u_max = 2.0 -> minAlpha =
    // 0.5, 0.5 * 2 >= 1.0 -> rejected
    CHECK(shortNet.rotateSlipLinkAroundCrosslink(sp0, shortU, 1.0, false) ==
          -1);
    REQUIRE_NOTHROW(shortNet.validate(shortU));
  }

  SECTION(
    "swapSlipLinksOnSpring under assumeBoxLargeEnough = true and u_max < 1")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2 };
    cu.xlinkX = { 1.0, 9.0 };
    cu.xlinkY = { 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0 };
    cu.strandFrom = { 0 };
    cu.strandTo = { 1 };
    cu.beadsInStrand = { 19 }; // N = 20

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box,
      cu,
      {},
      pcm::EntanglementMode::MERGED_LINKS,
      false,
      true,
      false,
      true);
    Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
    Eigen::VectorXd x(2);
    Eigen::VectorXd y(2);
    Eigen::VectorXd z(2);
    x << 9.5, 0.5;
    y << 5.0, 5.0;
    z << 5.0, 5.0;
    REQUIRE(net.addSlipLinks(
              { 0, 0 }, { 0, 0 }, x, y, z, { 0.1, 0.2 }, { 0.6, 0.7 }, &u) ==
            2);
    REQUIRE_NOTHROW(net.validate(u));

    const size_t middleSpring = net.springIndicesOfStrand[0][1];
    REQUIRE_NOTHROW(net.swapSlipLinksOnSpring(middleSpring, u, false));
    REQUIRE_NOTHROW(net.validate(u));

    // Check swappableCutoff with u_max = 0.5 (< 1.0): N = 20, minAlpha = 0.1
    const size_t spCheck = net.springIndicesOfStrand[0][1];
    // Force partition to exact minAlpha (0.1) so it is eligible for swap
    const double nTot = net.strandContourLength[0];
    const size_t sp0 = net.springIndicesOfStrand[0][0];
    const double diffAlpha =
      net.springPartitions[static_cast<Eigen::Index>(spCheck)] - 0.1;
    net.springPartitions[static_cast<Eigen::Index>(spCheck)] = 0.1;
    net.springContourLength[static_cast<Eigen::Index>(spCheck)] = 0.1 * nTot;
    net.springPartitions[static_cast<Eigen::Index>(sp0)] += diffAlpha;
    net.springContourLength[static_cast<Eigen::Index>(sp0)] =
      net.springPartitions[static_cast<Eigen::Index>(sp0)] * nTot;
    REQUIRE_NOTHROW(net.validate(u));
    (void)net.moveSlipLinkAlongStrand(
      spCheck, u, pcm::LinkSwappingMode::SLIPLINKS_ONLY, 0.5, -1, false);
    REQUIRE_NOTHROW(net.validate(u));
  }
}

TEST_CASE("MEHPNetwork builders, observables, gamma, and link removal fixes",
          "[analysis][MEHPNetwork]")
{
  const pe::Box box(10.0, 10.0, 10.0);

  SECTION("findActiveLinks marks interior MERGED_LINKS entanglements active")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2, 2, 2 };
    cu.xlinkX = { 1.0, 5.0, 5.0, 5.0 };
    cu.xlinkY = { 5.0, 5.0, 2.0, 8.0 };
    cu.xlinkZ = { 5.0, 5.0, 5.0, 5.0 };
    // Parallel strands on 0<->1 and 2<->3 so endpoints have degree >= 2
    cu.strandFrom = { 0, 0, 2, 2 };
    cu.strandTo = { 1, 1, 3, 3 };
    cu.beadsInStrand = { 9, 9, 9, 9 };

    pylimer_tools::topo::entanglement_detection::StrandPairEntanglements ent;
    ent.strandIdx1 = { 0 };
    ent.strandIdx2 = { 2 };
    ent.alpha1 = { 0.5 };
    ent.alpha2 = { 0.5 };
    ent.x = Eigen::VectorXd::Constant(1, 3.0);
    ent.y = Eigen::VectorXd::Constant(1, 5.0);
    ent.z = Eigen::VectorXd::Constant(1, 5.0);

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, ent, pcm::EntanglementMode::MERGED_LINKS);
    const Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
    // Strand 0 has springs 0 (1->3) and 1 (3->5), both length 2.0 >> tol*10
    const Eigen::ArrayXb activeLinks = net.findActiveLinks(u, 1e-3, false);
    CHECK(activeLinks[0]);
    CHECK(activeLinks[1]);
    CHECK(activeLinks[4]); // interior MERGED_LINKS entanglement link
  }

  SECTION("fromCrosslinkerUniverse preserves crosslink-anchored ordering on "
          "dangling strands with multiple entanglements")
  {
    pcm::CrosslinkerUniverse cuFwd;
    cuFwd.xlinkTypes = { 2, 2 };
    cuFwd.xlinkX = { 2.0, 8.0 };
    cuFwd.xlinkY = { 5.0, 5.0 };
    cuFwd.xlinkZ = { 5.0, 5.0 };
    cuFwd.strandFrom = { 0, 0 };
    cuFwd.strandTo = { -1, 1 };
    cuFwd.beadsInStrand = { 10, 9 };

    pcm::CrosslinkerUniverse cuRev = cuFwd;
    cuRev.strandFrom = { -1, 0 };
    cuRev.strandTo = { 0, 1 };

    pylimer_tools::topo::entanglement_detection::StrandPairEntanglements ent;
    ent.strandIdx1 = { 0, 0 };
    ent.strandIdx2 = { 1, 1 };
    ent.alpha1 = { 0.2, 0.7 };
    ent.alpha2 = { 0.3, 0.8 };
    ent.x = (Eigen::VectorXd(2) << 4.0, 7.0).finished();
    ent.y = Eigen::VectorXd::Constant(2, 5.0);
    ent.z = Eigen::VectorXd::Constant(2, 5.0);

    const pcm::MEHPNetwork netFwd = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cuFwd, ent, pcm::EntanglementMode::MERGED_LINKS);
    const pcm::MEHPNetwork netRev = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cuRev, ent, pcm::EntanglementMode::MERGED_LINKS);
    REQUIRE_NOTHROW(netFwd.validate());
    REQUIRE_NOTHROW(netRev.validate());

    // EntanglementDetector already orders dangling strands from the attached
    // crosslink, so (from=-1, to=0) and (from=0, to=-1) produce identical
    // partitions.
    CHECK(netRev.springPartitions[0] == Catch::Approx(0.2));
    CHECK(netRev.springPartitions[1] == Catch::Approx(0.5));
    CHECK(netRev.springPartitions[2] == Catch::Approx(0.3));
    CHECK(netRev.springPartitions.isApprox(netFwd.springPartitions, 1e-12));
    CHECK(
      netRev.springContourLength.isApprox(netFwd.springContourLength, 1e-12));
  }

  SECTION("fromUniverse visits isolated all-entangled ring and validates pairs")
  {
    pe::Universe univ(box);
    const std::vector<pe::AtomId> ids = { 1, 2, 3, 4, 5, 6 };
    const std::vector<int> types(6, 1);
    const std::vector<double> xs = { 1.0, 2.0, 1.5, 4.0, 5.0, 4.5 };
    const std::vector<double> ys = { 1.0, 1.0, 2.0, 1.0, 1.0, 2.0 };
    const std::vector<double> zs(6, 1.0);
    const std::vector<int> zeros(6, 0);
    univ.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
    univ.addBonds({ 1, 2, 3, 4, 5, 6 }, { 2, 3, 1, 5, 6, 4 });

    pylimer_tools::topo::entanglement_detection::AtomPairEntanglements validEnt;
    validEnt.pairsOfAtoms = { { 1, 4 }, { 2, 5 }, { 3, 6 } };

    const pcm::MEHPNetwork mergedRingNet = pcm::MEHPNetwork::fromUniverse(
      univ, validEnt, 2, pcm::EntanglementMode::MERGED_LINKS);
    CHECK(mergedRingNet.nrOfStrands == 2);
    CHECK(mergedRingNet.nrOfSprings == 6);
    CHECK(mergedRingNet.nrOfLinks == 3);
    REQUIRE_NOTHROW(mergedRingNet.validate());

    const pcm::MEHPNetwork springRingNet = pcm::MEHPNetwork::fromUniverse(
      univ, validEnt, 2, pcm::EntanglementMode::SPRING);
    CHECK(springRingNet.nrOfStrands == 5);
    CHECK(springRingNet.nrOfSprings == 9);
    CHECK(springRingNet.nrOfLinks == 6);
    REQUIRE_NOTHROW(springRingNet.validate());

    pylimer_tools::topo::entanglement_detection::AtomPairEntanglements dupEnt;
    dupEnt.pairsOfAtoms = { { 1, 4 }, { 1, 5 } };
    CHECK_THROWS_AS(pcm::MEHPNetwork::fromUniverse(
                      univ, dupEnt, 2, pcm::EntanglementMode::MERGED_LINKS),
                    std::invalid_argument);

    pylimer_tools::topo::entanglement_detection::AtomPairEntanglements oobEnt;
    oobEnt.pairsOfAtoms = { { 1, 4 } };
    oobEnt.pairOfAtom = { 99, -1, -1, 0, -1, -1 };
    CHECK_THROWS_AS(pcm::MEHPNetwork::fromUniverse(
                      univ, oobEnt, 2, pcm::EntanglementMode::MERGED_LINKS),
                    std::out_of_range);
  }

  SECTION("computeActiveWeightFraction avoids double-counting half-active "
          "MERGED_LINKS entanglements")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2 };
    cu.xlinkX = { 2.0, 2.0 };
    cu.xlinkY = { 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0 };
    // Strand 0: active periodic primary loop (0->0, 9 interior beads, 10
    // bonds) Strand 1: inactive dangling chain (1->freeEnd, 10 beads = 9
    // interior + 1 dangling end node)
    cu.strandFrom = { 0, 1 };
    cu.strandTo = { 0, -1 };
    cu.beadsInStrand = { 9, 10 };

    pylimer_tools::topo::entanglement_detection::StrandPairEntanglements ent;
    ent.strandIdx1 = { 0 };
    ent.strandIdx2 = { 1 };
    ent.alpha1 = { 0.5 };
    ent.alpha2 = { 0.5 };
    ent.x = Eigen::VectorXd::Constant(1, 2.0);
    ent.y = Eigen::VectorXd::Constant(1, 5.0);
    ent.z = Eigen::VectorXd::Constant(1, 5.0);

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, ent, pcm::EntanglementMode::MERGED_LINKS);
    net.assumeComplete = true;
    // Give the primary loop a net periodic offset so both its sub-springs carry
    // tension while dangling strand 1 remains collapsed.
    net.springBoxOffset.segment<3>(3 * 0) = Eigen::Vector3d(5.0, 0.0, 0.0);
    net.springBoxOffset.segment<3>(3 * 1) = Eigen::Vector3d(5.0, 0.0, 0.0);

    const Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
    // Total atoms = 3 nodes (xlink0, xlink1, danglingEnd) + 9 (strand0) + 9
    // (strand1) = 21. Active atoms = xlink0 (1) + strand0 interior beads (9) =
    // 10 (entanglement bead on strand0 is already inside strand0's 9 interior
    // beads; strand1's entanglement bead is inactive and must NOT be counted).
    CHECK(net.inferNrOfAtomsFromNetwork() == Catch::Approx(21.0));
    CHECK(net.computeActiveWeightFraction(u, 1e-3, false) ==
          Catch::Approx(10.0 / 21.0));
  }

  SECTION("getGammaFactors prefers defaultR02 over defaultBondLength^2")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2 };
    cu.xlinkX = { 1.0, 4.0 };
    cu.xlinkY = { 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0 };
    cu.strandFrom = { 0 };
    cu.strandTo = { 1 };
    cu.beadsInStrand = { 9 }; // N = 10

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::NONE);
    net.defaultBondLength = 2.0; // b^2 = 4.0
    net.defaultR02 = 10.0;       // preferred
    const Eigen::VectorXd u =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));

    // r^2 = 9.0, N = 10, b02 = 10.0 -> gamma = 9 / 100 = 0.09
    const Eigen::VectorXd gamma = net.getGammaFactors(u);
    REQUIRE(gamma.size() == 1);
    CHECK(gamma[0] == Catch::Approx(0.09));

    const Eigen::VectorXd gammaX =
      net.getGammaFactorsInDir(u, -1.0, pe::Axis::X);
    REQUIRE(gammaX.size() == 1);
    CHECK(gammaX[0] == Catch::Approx(0.09));

    CHECK_THROWS_AS(net.getGammaFactors(u, 0.0), std::invalid_argument);
    net.defaultR02 = 0.0;
    net.defaultBondLength = 0.0;
    CHECK_THROWS_AS(net.getGammaFactors(u), std::invalid_argument);
  }

  SECTION(
    "removeLink, removeZeroFunctionalLinks, and evaluateSpringVectorsInto")
  {
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2, 2, 2 };
    cu.xlinkX = { 1.0, 3.0, 5.0, 7.0 };
    cu.xlinkY = { 5.0, 5.0, 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0, 5.0, 5.0 };
    cu.strandFrom = { 2 };
    cu.strandTo = { 3 };
    cu.beadsInStrand = { 4 }; // links 0 and 1 are 0-functional

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::NONE);
    Eigen::VectorXd u(3 * 4);
    u << 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2;

    // Connected link cannot be removed directly
    CHECK_THROWS_AS(net.removeLink(2, &u), std::invalid_argument);

    // Evaluate vectors into buffer (3D and 2D)
    Eigen::VectorXd vecBuf;
    net.evaluateSpringVectorsInto(u, false, vecBuf);
    CHECK(vecBuf.isApprox(net.evaluateSpringVectors(u, false)));
    net.evaluateSpringVectorsInto(u, true, vecBuf);
    CHECK(vecBuf.isApprox(net.evaluateSpringVectors(u, true)));
    CHECK(vecBuf[2] == Catch::Approx(0.0));

    // Remove single 0-functional link 0
    net.removeLink(0, u);
    CHECK(net.nrOfLinks == 3);
    CHECK(u.size() == 9);
    CHECK(net.springIndexA[0] == 1);
    CHECK(net.springIndexB[0] == 2);
    REQUIRE_NOTHROW(net.validate(u));

    // Remove remaining 0-functional link (now index 0)
    const size_t removedZero = net.removeZeroFunctionalLinks(u);
    CHECK(removedZero == 1);
    CHECK(net.nrOfLinks == 2);
    CHECK(u.size() == 6);
    CHECK(net.springIndexA[0] == 0);
    CHECK(net.springIndexB[0] == 1);
    REQUIRE_NOTHROW(net.validate(u));
  }
}

TEST_CASE("MEHPSimulator Stage 2 solve state, 2D invariants, gamma, and "
          "validation",
          "[analysis][MEHPSimulator]")
{
  const pe::Box box(10.0, 10.0, 10.0);
  pcm::CrosslinkerUniverse cu;
  cu.xlinkTypes = { 2, 2 };
  cu.xlinkX = { 1.0, 6.0 };
  cu.xlinkY = { 5.0, 5.0 };
  cu.xlinkZ = { 5.0, 5.0 };
  cu.strandFrom = { 0, 0, 0 };
  cu.strandTo = { 1, 1, 1 };
  cu.beadsInStrand = { 19, 19, 19 }; // N = 20

  pylimer_tools::topo::entanglement_detection::StrandPairEntanglements ent;
  ent.strandIdx1 = { 0 };
  ent.strandIdx2 = { 1 };
  ent.alpha1 = { 0.02 }; // N_part = 0.4 -> clamped when upper limit > 0
  ent.alpha2 = { 0.5 };
  ent.x = Eigen::VectorXd::Constant(1, 3.5);
  ent.y = Eigen::VectorXd::Constant(1, 5.0);
  ent.z = Eigen::VectorXd::Constant(1, 5.0);

  SECTION("lastSolveResult resets during run, matches final clamp mid-run, "
          "and rolls back on throw")
  {
    pcm::MEHPSimulator sim(box, cu, ent);

    pcm::MEHPSlipLinkSolverConfig slCfg;
    slCfg.slipMode = pcm::SlipMode::SLIDING;
    slCfg.oneOverSpringPartitionUpperLimit = 1.5;
    slCfg.maxNrOfSteps = 25;

    std::vector<double> midRunLimits;
    std::vector<double> midRunPressures;
    pcm::MEHPSolveCallbacks slCb;
    slCb.onStep = [&sim, &midRunLimits, &midRunPressures](const size_t step) {
      if (step == 0 || step == 1) {
        midRunLimits.push_back(
          sim.getLastSolveResult().oneOverSpringPartitionUpperLimitUsed);
        midRunPressures.push_back(sim.getPressure());
      }
    };

    const pcm::MEHPSolveResult slRes = sim.run(slCfg, slCb);
    REQUIRE(slRes.oneOverSpringPartitionUpperLimitUsed == Catch::Approx(1.5));
    REQUIRE_FALSE(midRunLimits.empty());
    CHECK(midRunLimits.front() == Catch::Approx(1.5));

    // Step output on subsequent linear run must not inherit stale 1.5 clamp
    const std::filesystem::path outPath =
      std::filesystem::temp_directory_path() /
      "pylimer_stage2_step_output_test.txt";
    std::filesystem::remove(outPath);

    pylimer_tools::sim::OutputConfiguration oc;
    oc.intValues = { pylimer_tools::sim::ComputedIntValues::STEP };
    oc.doubleValues = { pylimer_tools::sim::ComputedDoubleValues::TIME,
                        pylimer_tools::sim::ComputedDoubleValues::PRESSURE };
    oc.filename = outPath.string();
    oc.outputEvery = 1;
    sim.configStepOutput({ oc });

    std::vector<double> linearMidLimits;
    pcm::MEHPSolveCallbacks linCb;
    linCb.onStep = [&sim, &linearMidLimits](const size_t /* step */) {
      linearMidLimits.push_back(
        sim.getLastSolveResult().oneOverSpringPartitionUpperLimitUsed);
    };

    const pcm::MEHPSolveResult linRes =
      sim.run(pcm::MEHPLinearSolverConfig{}, linCb);
    CHECK(linRes.oneOverSpringPartitionUpperLimitUsed == Catch::Approx(-1.0));
    REQUIRE_FALSE(linearMidLimits.empty());
    for (const double limitUsed : linearMidLimits) {
      CHECK(limitUsed == Catch::Approx(-1.0));
    }
    CHECK(std::filesystem::exists(outPath));
    {
      std::ifstream in(outPath);
      std::string line;
      int lineCount = 0;
      while (std::getline(in, line)) {
        ++lineCount;
      }
      CHECK(lineCount >= 2);
    }
    std::filesystem::remove(outPath);

    // Exception rollback preserves previous lastSolveResult
    struct FailingSolver final : public pcm::MEHPSolver
    {
      pcm::MEHPSolveResult solve(
        pcm::MEHPNetwork& /* net */,
        Eigen::VectorXd& /* u */,
        const pcm::MEHPForceEvaluator& /* forceEvaluator */,
        const bool /* is2D */,
        const pcm::MEHPSolveCallbacks& callbacks) const override
      {
        if (callbacks.onStep) {
          callbacks.onStep(999);
        }
        throw std::runtime_error("Simulated solver failure");
      }
    };

    const pcm::MEHPSolveResult expectedPrev = sim.getLastSolveResult();
    CHECK_THROWS_AS(sim.run(FailingSolver{}), std::runtime_error);
    CHECK(sim.getLastSolveResult().exitReason == expectedPrev.exitReason);
    CHECK(sim.getLastSolveResult().nrOfIterations ==
          expectedPrev.nrOfIterations);
    CHECK(sim.getLastSolveResult().energy ==
          Catch::Approx(expectedPrev.energy));
    CHECK(sim.getLastSolveResult().oneOverSpringPartitionUpperLimitUsed ==
          Catch::Approx(expectedPrev.oneOverSpringPartitionUpperLimitUsed));
  }

  SECTION("getGamma respects configMeanBondLength")
  {
    pcm::MEHPSimulator sim(box, cu);
    const double gammaUnit = sim.getGammaFactor(1.0, -1);
    const double bondLength = GENERATE(take(5, random(0.2, 5.0)));
    sim.configMeanBondLength(bondLength);
    CHECK(sim.getDefaultBondLength() == Catch::Approx(bondLength));
    CHECK(sim.getDefaultR0Square() == Catch::Approx(bondLength * bondLength));
    CHECK(sim.getGamma() == Catch::Approx(sim.getGammaFactor(-1.0, -1)));
    CHECK(sim.getGamma() ==
          Catch::Approx(gammaUnit / (bondLength * bondLength)));
  }

  SECTION("2D invariant preserved in addSlipLinks and deformTo")
  {
    pcm::MEHPSimulator sim(
      box, cu, {}, 2, pcm::EntanglementMode::NONE, nullptr, true);
    REQUIRE(sim.getIs2D());

    const Eigen::VectorXd x = Eigen::VectorXd::Constant(1, 3.5);
    const Eigen::VectorXd y = Eigen::VectorXd::Constant(1, 5.0);
    const Eigen::VectorXd z = Eigen::VectorXd::Constant(1, 4.25);
    const size_t added = sim.addSlipLinks({ 0 }, { 1 }, x, y, z);
    CHECK(added == 1);
    for (size_t i = 0; i < sim.getNrOfLinks(); ++i) {
      const Eigen::Index zIdx = 3 * static_cast<Eigen::Index>(i) + 2;
      CHECK(sim.getInitialCoordinates()[zIdx] == Catch::Approx(0.0));
      CHECK(sim.getCurrentDisplacements()[zIdx] == Catch::Approx(0.0));
    }

    // Apply a 3D deformation matrix with non-zero z-coupling / z-stretch
    Eigen::Matrix3d F;
    F << 1.1, 0.0, 0.25, 0.0, 1.0, 0.15, 0.0, 0.0, 1.3;
    const pe::Box deformedBox = box.deformedBy(F);
    sim.deformTo(deformedBox);
    for (size_t i = 0; i < sim.getNrOfLinks(); ++i) {
      const Eigen::Index zIdx = 3 * static_cast<Eigen::Index>(i) + 2;
      CHECK(sim.getInitialCoordinates()[zIdx] == Catch::Approx(0.0));
      CHECK(sim.getCurrentDisplacements()[zIdx] == Catch::Approx(0.0));
    }
  }

  SECTION("Validation rejects non-positive/non-finite bond lengths and NaN "
          "displacements")
  {
    pcm::MEHPSimulator sim(box, cu);
    const double nanVal = std::numeric_limits<double>::quiet_NaN();
    const double infVal = std::numeric_limits<double>::infinity();

    const double badLength = GENERATE_COPY(0.0, -1.5, -2.0, nanVal, infVal);
    CHECK_THROWS_AS(sim.configMeanBondLength(badLength), std::invalid_argument);
    CHECK_THROWS_AS(sim.configMeanSquaredBondLength(badLength),
                    std::invalid_argument);

    const double badDisp = GENERATE_COPY(nanVal, infVal);
    Eigen::VectorXd badU = sim.getCurrentDisplacements();
    badU[0] = badDisp;
    CHECK_THROWS_AS(sim.setCurrentDisplacements(badU), std::invalid_argument);
  }
}

TEST_CASE("MEHP SLESolver::AUTO selects by size without moving links",
          "[analysis][MEHPSimulator][AMGSolver]")
{
  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence(
    { { std::string(PYLIMER_TEST_FIXTURES_DIR) +
        "/structure/network_100_a_46.structure.out" } });
  const pcm::MEHPNetwork baseNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universeSeq.atIndex(0),
      35,
      2.5,
      0.0,
      10,
      2.0,
      "auto_solver_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);
  const bool warmStart = GENERATE(false, true);
  CAPTURE(warmStart);

  Eigen::VectorXd initialDisplacements =
    Eigen::VectorXd::Zero(3 * static_cast<Eigen::Index>(baseNet.nrOfLinks));
  if (warmStart) {
    initialDisplacements.setRandom();
  }

  pcm::MEHPLinearSolverConfig cfg;
  cfg.residualReduction = 1e-10;

  pcm::MEHPSimulator cgSim(baseNet);
  cgSim.setCurrentDisplacements(initialDisplacements);
  const pcm::MEHPSolveResult cgRes = cgSim.run(cfg);
  CHECK(cgRes.effectiveSLESolver == pcm::SLESolver::CONJUGATE_GRADIENT);

  cfg.solver = pcm::SLESolver::AUTO;
  cfg.autoAmgMinNrOfLinks = baseNet.nrOfLinks;
  pcm::MEHPSimulator amgSim(baseNet);
  amgSim.setCurrentDisplacements(initialDisplacements);
  const pcm::MEHPSolveResult amgRes = amgSim.run(cfg);
  CHECK(amgRes.effectiveSLESolver == pcm::SLESolver::AMG_PCG);
  CHECK(amgRes.exitReason == pcm::ExitReason::X_TOLERANCE);

  const Eigen::VectorXd cgDisplacements = cgSim.getCurrentDisplacements();
  const Eigen::VectorXd amgDisplacements = amgSim.getCurrentDisplacements();
  CHECK((cgDisplacements - amgDisplacements).cwiseAbs().maxCoeff() < 1e-6);
}

TEST_CASE("MEHP AMG_PCG SLE solver", "[analysis][MEHPSimulator][AMGSolver]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  const pcm::MEHPNetwork baseNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      35,
      2.5,
      0.0,
      10,
      2.0,
      "amg_block_cg_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);

  pcm::MEHPSimulator refSim(baseNet);
  pcm::MEHPLinearSolverConfig refCfg;
  refCfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
  refCfg.residualReduction = 1e-10;
  refCfg.maxIterations = 50000;
  const pcm::MEHPSolveResult refRes = refSim.run(refCfg);
  REQUIRE(refRes.exitReason == pcm::ExitReason::X_TOLERANCE);
  REQUIRE(refRes.residual < 1e-7);

  const pcm::SLESolver testSolver = pcm::SLESolver::AMG_PCG;

  SECTION("3D entangled network parity and simplification")
  {
    pcm::MEHPSimulator sim(baseNet);
    pcm::MEHPLinearSolverConfig cfg = refCfg;
    cfg.solver = testSolver;
    const pcm::MEHPSolveResult res = sim.run(cfg);
    CHECK(res.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(res.effectiveSLESolver == testSolver);
    CHECK(res.residual < 1e-6);
    CHECK_THAT(sim.getEnergy(),
               Catch::Matchers::WithinRel(refSim.getEnergy(), 1e-6));
    CHECK_THAT(sim.getGammaFactor(1.0),
               Catch::Matchers::WithinRel(refSim.getGammaFactor(1.0), 1e-6));
    CHECK(sim.getStressTensor().isApprox(refSim.getStressTensor(), 1e-5));

    // Also verify simplification + strand breaking rebuild path
    pcm::MEHPSimulator simSimp(baseNet);
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
    cfg.inactiveRemovalCutoff = 1e-2;
    const pcm::MEHPSolveResult resSimp = simSimp.run(cfg);
    CHECK(resSimp.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK_NOTHROW(simSimp.validateNetwork());
  }

  SECTION("Disconnected components, isolated 0-row links, primary loops, and "
          "2D mode")
  {
    const pe::Box box(10.0, 10.0, 10.0);
    pcm::CrosslinkerUniverse cu;
    // Links 0-1: component 1 with PBC-wrapping strand & primary loop;
    // Link 2: isolated 0-row link;
    // Links 3-4: component 2.
    cu.xlinkTypes = { 2, 2, 2, 2, 2 };
    cu.xlinkX = { 1.0, 4.0, 7.0, 2.0, 8.0 };
    cu.xlinkY = { 2.0, 2.0, 7.0, 8.0, 8.0 };
    cu.xlinkZ = { 0.0, 0.0, 0.0, 0.0, 0.0 };
    cu.strandFrom = { 0, 0, 0, 3, 3 };
    cu.strandTo = { 1, 1, 0, 4, 4 };
    cu.beadsInStrand = { 9, 9, 9, 9, 9 };

    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, {}, pcm::EntanglementMode::NONE);
    // Force a PBC box offset on strand 1 and primary loop strand 2
    net.springBoxOffset.segment<3>(3) = Eigen::Vector3d(10.0, 0.0, 0.0);
    net.springBoxOffset.segment<3>(6) = Eigen::Vector3d(0.0, 10.0, 0.0);

    const bool is2DMode = GENERATE(false, true);
    CAPTURE(is2DMode);

    pcm::MEHPSimulator simRef(net, nullptr, is2DMode);
    pcm::MEHPSimulator simTest(net, nullptr, is2DMode);

    pcm::MEHPLinearSolverConfig cfg;
    cfg.residualReduction = 1e-10;
    cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
    simRef.run(cfg);

    cfg.solver = testSolver;
    const pcm::MEHPSolveResult res = simTest.run(cfg);
    CHECK(res.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(res.residual < 1e-8);
    CHECK_THAT(simTest.getEnergy(),
               Catch::Matchers::WithinRel(simRef.getEnergy(), 1e-6));
    CHECK(simTest.getStressTensor().isApprox(simRef.getStressTensor(), 1e-6));
    if (is2DMode) {
      for (size_t i = 0; i < simTest.getNrOfLinks(); ++i) {
        CHECK(simTest.getCurrentDisplacements()[static_cast<Eigen::Index>(
                3 * i + 2)] == Catch::Approx(0.0));
      }
    }
  }
}

TEST_CASE("MEHP direct solvers agree with the default on generated networks",
          "[MEHPSimulator][MCUniverseGenerator][direct-solvers]")
{
  struct GeneratedNetworkCase
  {
    int nrOfStrands = 0;
    // low conversions give many components, including isolated crosslinkers
    double crosslinkerConversion = 0.0;
    bool is2D = false;
    pcm::StructureSimplificationMode simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    double springBreakingLength = -1.0;
  };
  const GeneratedNetworkCase testCase = GENERATE(
    GeneratedNetworkCase{ .nrOfStrands = 100, .crosslinkerConversion = 0.95 },
    GeneratedNetworkCase{ .nrOfStrands = 100, .crosslinkerConversion = 0.3 },
    GeneratedNetworkCase{
      .nrOfStrands = 100, .crosslinkerConversion = 0.7, .is2D = true },
    GeneratedNetworkCase{
      .nrOfStrands = 100,
      .crosslinkerConversion = 0.8,
      .simplificationMode =
        pcm::StructureSimplificationMode::INACTIVE_THEN_X2F },
    GeneratedNetworkCase{ .nrOfStrands = 100,
                          .crosslinkerConversion = 0.95,
                          .springBreakingLength = 0.2 },
    GeneratedNetworkCase{ .nrOfStrands = 2000, .crosslinkerConversion = 0.9 });
  CAPTURE(testCase.nrOfStrands,
          testCase.crosslinkerConversion,
          testCase.is2D,
          testCase.simplificationMode,
          testCase.springBreakingLength);

  constexpr int beadsPerStrand = 20;
  constexpr double beadDensity = 0.85;
  const double boxLength =
    std::cbrt(testCase.nrOfStrands * (beadsPerStrand + 0.5) / beadDensity);
  pu::MCUniverseGenerator generator(boxLength, boxLength, boxLength);
  generator.setSeed(2024);
  generator.addCrosslinkers(testCase.nrOfStrands / 2, 4, 2);
  generator.addStrands(testCase.nrOfStrands, beadsPerStrand);
  generator.linkStrandsToConversion(testCase.crosslinkerConversion);
  const pcm::MEHPNetwork network = generator.getMEHPNetwork();
  REQUIRE_FALSE(network.assumeBoxLargeEnough);
  REQUIRE(network.springBoxOffset.cwiseAbs().maxCoeff() > 0.0);

  pcm::MEHPLinearSolverConfig cfg;
  cfg.residualReduction = 1e-12;
  cfg.simplificationMode = testCase.simplificationMode;
  cfg.springBreakingLength = testCase.springBreakingLength;

  const auto runWith = [&](const pcm::SLESolver solver) -> pcm::MEHPSimulator {
    cfg.solver = solver;
    pcm::MEHPSimulator sim(network, nullptr, testCase.is2D);
    const pcm::MEHPSolveResult result = sim.run(cfg);
    CHECK(result.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(result.residual < 1e-8);
    return sim;
  };
  const pcm::MEHPSimulator reference = runWith(pcm::SLESolver::DEFAULT);
  if (testCase.crosslinkerConversion > 0.5) {
    REQUIRE(reference.getStressTensor().trace() > 1e-4);
  }
  if (testCase.springBreakingLength > 0.0) {
    REQUIRE(reference.getNrOfSprings() < network.nrOfSprings);
  }

  for (const pcm::SLESolver solver : {
         pcm::SLESolver::SIMPLICIAL_LLT,
         pcm::SLESolver::SIMPLICIAL_LDLT,
         pcm::SLESolver::SPARSE_LU,
         pcm::SLESolver::SPARSE_QR,
#ifdef __APPLE__
         pcm::SLESolver::ACCELERATE_LLT,
         pcm::SLESolver::ACCELERATE_LDLT,
#endif
       }) {
    DYNAMIC_SECTION(pcm::SLESolverNames[solver])
    {
      const pcm::MEHPSimulator sim = runWith(solver);
      REQUIRE(sim.getNrOfSprings() == reference.getNrOfSprings());
      CHECK((sim.getStressTensor() - reference.getStressTensor())
              .cwiseAbs()
              .maxCoeff() < 1e-10);
      CHECK((sim.getGammaFactors(1.0) - reference.getGammaFactors(1.0))
              .cwiseAbs()
              .maxCoeff() < 1e-7);
      // the free translation of every component must not depend on the solver;
      // CG resets it along directions without any periodic offsets, which only
      // simplification leaves behind here
      if (testCase.simplificationMode ==
          pcm::StructureSimplificationMode::NO_SIMPLIFICATION) {
        CHECK(
          (sim.getCurrentDisplacements() - reference.getCurrentDisplacements())
            .cwiseAbs()
            .maxCoeff() < 1e-6);
      }
    }
  }
}

TEST_CASE("MEHP incomplete Cholesky preconditioner agrees with a direct solve",
          "[MEHPSimulator][MCUniverseGenerator]")
{
  // breaking springs updates the matrix and right-hand side in-place
  const double springBreakingLength = GENERATE(-1.0, 0.2);
  CAPTURE(springBreakingLength);

  constexpr int nrOfStrands = 2000;
  constexpr int beadsPerStrand = 20;
  const double boxLength =
    std::cbrt(nrOfStrands * (beadsPerStrand + 0.5) / 0.85);
  pu::MCUniverseGenerator generator(boxLength, boxLength, boxLength);
  generator.setSeed(2024);
  generator.addCrosslinkers(nrOfStrands / 2, 4, 2);
  generator.addStrands(nrOfStrands, beadsPerStrand);
  generator.linkStrandsToConversion(0.9);
  const pcm::MEHPNetwork network = generator.getMEHPNetwork();

  pcm::MEHPLinearSolverConfig cfg;
  cfg.residualReduction = 1e-12;
  cfg.springBreakingLength = springBreakingLength;
  cfg.inPlaceRebuildThreshold = -1.0;

  cfg.solver = pcm::SLESolver::SIMPLICIAL_LDLT;
  pcm::MEHPSimulator reference(network);
  reference.run(cfg);

  cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT_IDENTITY;
  pcm::MEHPSimulator unpreconditioned(network);
  const pcm::MEHPSolveResult unpreconditionedResult = unpreconditioned.run(cfg);

  cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT_INCOMPLETE_CHOLESKY;
  pcm::MEHPSimulator sim(network);
  const pcm::MEHPSolveResult result = sim.run(cfg);

  CHECK(result.exitReason == pcm::ExitReason::X_TOLERANCE);
  CHECK(result.residual < 1e-8);
  REQUIRE(sim.getNrOfSprings() == reference.getNrOfSprings());
  CHECK((sim.getStressTensor() - reference.getStressTensor())
          .cwiseAbs()
          .maxCoeff() < 1e-10);
  CHECK((sim.getGammaFactors(1.0) - reference.getGammaFactors(1.0))
          .cwiseAbs()
          .maxCoeff() < 1e-7);
  // the preconditioner has to actually approximate the inverse of the matrix
  CHECK(result.nrOfIterations < unpreconditionedResult.nrOfIterations / 2);
}

TEST_CASE("MEHPForceEvaluator Hessian-vector product and block diagonal",
          "[analysis][MEHPSimulator][NonGaussianSpringForceEvaluator]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  pcm::MEHPNetwork net = pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
    universe,
    20,
    2.5,
    0.0,
    5,
    2.0,
    "hessian_test_seed",
    2,
    pcm::EntanglementMode::MERGED_LINKS);
  REQUIRE(net.nrOfLinks > 0);
  REQUIRE(net.nrOfSprings > 0);

  const Eigen::Index nDofs = static_cast<Eigen::Index>(3 * net.nrOfLinks);
  std::mt19937_64 rng(77);
  std::normal_distribution<double> dist(0.0, 0.1);
  Eigen::VectorXd u(nDofs);
  Eigen::VectorXd v(nDofs);
  for (Eigen::Index i = 0; i < nDofs; ++i) {
    u[i] = dist(rng);
    v[i] = dist(rng);
  }

  const pcm::HookeanForceEvaluator hookeanEval(2.4);
  const pcm::NonGaussianSpringForceEvaluator fjcEval(1.5, 0.9);
  const bool useHookean = GENERATE(true, false);
  const bool is2DMode = GENERATE(false, true);
  CAPTURE(useHookean, is2DMode);

  if (is2DMode) {
    u.reshaped(3, static_cast<Eigen::Index>(net.nrOfLinks)).row(2).setZero();
    v.reshaped(3, static_cast<Eigen::Index>(net.nrOfLinks)).row(2).setZero();
  }

  const pcm::MEHPForceEvaluator& eval =
    useHookean ? static_cast<const pcm::MEHPForceEvaluator&>(hookeanEval)
               : static_cast<const pcm::MEHPForceEvaluator&>(fjcEval);

  const Eigen::VectorXd hv =
    eval.evaluateNetworkHessianVectorProduct(net, u, v, is2DMode);
  REQUIRE(hv.size() == nDofs);

  // Finite-difference directional derivative of gradient: (g(u + eps*v) -
  // g(u - eps*v)) / (2 * eps) == H(u) * v
  const double eps = 1e-6;
  Eigen::VectorXd gPlus(nDofs);
  Eigen::VectorXd gMinus(nDofs);
  const Eigen::VectorXd svPlus =
    net.evaluateSpringVectors(u + eps * v, is2DMode);
  const Eigen::VectorXd svMinus =
    net.evaluateSpringVectors(u - eps * v, is2DMode);
  (void)eval.evaluateNetworkEnergyAndGradient(
    net, svPlus, is2DMode, gPlus.data());
  (void)eval.evaluateNetworkEnergyAndGradient(
    net, svMinus, is2DMode, gMinus.data());
  const Eigen::VectorXd hvFd = (gPlus - gMinus) / (2.0 * eps);
  CHECK(hv.isApprox(hvFd, 1e-5));

  // Block diagonal matches applying H to canonical basis vectors for sampled
  // links
  const std::vector<Eigen::Matrix3d> blocks =
    eval.evaluateNetworkBlockDiagonal(net, u, is2DMode);
  REQUIRE(blocks.size() == net.nrOfLinks);
  for (size_t linkIdx = 0; linkIdx < std::min<size_t>(net.nrOfLinks, 10);
       ++linkIdx) {
    for (int d = 0; d < 3; ++d) {
      if (is2DMode && d == 2) {
        CHECK(blocks[linkIdx].row(2).isZero());
        CHECK(blocks[linkIdx].col(2).isZero());
        continue;
      }
      Eigen::VectorXd eVec = Eigen::VectorXd::Zero(nDofs);
      eVec[3 * static_cast<Eigen::Index>(linkIdx) + d] = 1.0;
      const Eigen::VectorXd he =
        eval.evaluateNetworkHessianVectorProduct(net, u, eVec, is2DMode);
      const Eigen::Vector3d colActual =
        he.segment<3>(3 * static_cast<Eigen::Index>(linkIdx));
      CHECK(blocks[linkIdx].col(d).isApprox(colActual, 1e-10));
    }
  }
}

TEST_CASE("NonlinearOptimizationSolver NEWTON_CG matches NLopt on FJC and "
          "Hookean networks",
          "[analysis][MEHPSimulator][NonGaussianSpringForceEvaluator]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  const pcm::MEHPNetwork baseNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      25,
      2.5,
      0.0,
      5,
      2.0,
      "newton_cg_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);

  const auto fjcEval =
    std::make_shared<pcm::NonGaussianSpringForceEvaluator>(1.0, 1.0);
  const bool is2DMode = GENERATE(false, true);
  CAPTURE(is2DMode);

  pcm::MEHPSimulator simNlopt(baseNet, fjcEval, is2DMode);
  pcm::MEHPNonlinearSolverConfig nloptCfg;
  nloptCfg.algorithm = pcm::NonlinearSolverAlgorithm::LD_MMA;
  nloptCfg.maxNrOfSteps = 50000;
  nloptCfg.xtol = 1e-12;
  nloptCfg.ftol = 1e-12;
  const pcm::MEHPSolveResult resNlopt = simNlopt.run(nloptCfg);
  REQUIRE(resNlopt.nrOfIterations > 0);

  pcm::MEHPSimulator simNewton(baseNet, fjcEval, is2DMode);
  pcm::MEHPNonlinearSolverConfig newtonCfg;
  newtonCfg.algorithm = pcm::NonlinearSolverAlgorithm::NEWTON_CG;
  newtonCfg.maxNrOfSteps = 50000;
  newtonCfg.xtol = 1e-10;
  newtonCfg.ftol = 1e-12;
  const pcm::MEHPSolveResult resNewton = simNewton.run(newtonCfg);

  CHECK(resNewton.nrOfIterations > 0);
  CHECK(resNewton.residual < 1e-7);
  CHECK_THAT(simNewton.getEnergy(),
             Catch::Matchers::WithinRel(simNlopt.getEnergy(), 1e-4));
  CHECK_THAT(simNewton.getGammaFactor(1.0),
             Catch::Matchers::WithinRel(simNlopt.getGammaFactor(1.0), 1e-3));
  CHECK(simNewton.getStressTensor().isApprox(simNlopt.getStressTensor(), 1e-3));
  CHECK(resNewton.energy <= simNlopt.getEnergy() + 1e-6);

  if (is2DMode) {
    for (size_t i = 0; i < simNewton.getNrOfLinks(); ++i) {
      CHECK(simNewton.getCurrentDisplacements()[static_cast<Eigen::Index>(
              3 * i + 2)] == Catch::Approx(0.0));
    }
  }
}

TEST_CASE("SlipLinkRelaxationSolver ANDERSON_ACCELERATED and ALTERNATING_AMG "
          "in FIXED and SLIDING modes",
          "[analysis][MEHPSimulator]")
{
  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  const pcm::MEHPNetwork baseNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      30,
      2.5,
      0.0,
      10,
      2.0,
      "sliplink_method_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);
  REQUIRE(baseNet.nrOfLinks > baseNet.nrOfNodes);

  const pcm::SlipMode slipMode =
    GENERATE(pcm::SlipMode::FIXED, pcm::SlipMode::SLIDING);
  const bool is2DMode = GENERATE(false, true);
  CAPTURE(slipMode, is2DMode);

  pcm::MEHPSimulator refSim(baseNet, nullptr, is2DMode);
  pcm::MEHPSlipLinkSolverConfig refCfg;
  refCfg.slipMode = slipMode;
  refCfg.method = pcm::SlipLinkRelaxationMethod::GAUSS_SEIDEL;
  // The random entanglements depend on the standard library; with those of
  // libstdc++, sliding in 2D takes more than 40000 steps.
  refCfg.maxNrOfSteps = 100000;
  refCfg.xtol = (slipMode == pcm::SlipMode::FIXED) ? 1e-9 : 1e-6;
  refCfg.doInnerIterations = (slipMode == pcm::SlipMode::FIXED);
  const pcm::MEHPSolveResult refRes = refSim.run(refCfg);
  REQUIRE(refRes.exitReason == pcm::ExitReason::X_TOLERANCE);

  const double relTol = (slipMode == pcm::SlipMode::FIXED) ? 1e-4 : 1.5e-2;
  for (const pcm::SlipLinkRelaxationMethod method :
       { pcm::SlipLinkRelaxationMethod::ANDERSON_ACCELERATED,
         pcm::SlipLinkRelaxationMethod::ALTERNATING_AMG }) {
    CAPTURE(method);

    pcm::MEHPSimulator sim(baseNet, nullptr, is2DMode);
    pcm::MEHPSlipLinkSolverConfig cfg = refCfg;
    cfg.method = method;
    const pcm::MEHPSolveResult res = sim.run(cfg);

    CHECK(res.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(res.residual < 1e-5);
    CHECK(sim.getEnergy() <= refSim.getEnergy() * 1.005);
    CHECK_THAT(sim.getEnergy(),
               Catch::Matchers::WithinRel(refSim.getEnergy(), relTol));
    CHECK_THAT(sim.getGammaFactor(1.0),
               Catch::Matchers::WithinRel(refSim.getGammaFactor(1.0), relTol));
    CHECK(sim.getStressTensor().isApprox(refSim.getStressTensor(), relTol));

    if (slipMode == pcm::SlipMode::SLIDING) {
      // Also test with slip-link swaps and simplification enabled (history
      // flush / AMG rebuild)
      pcm::MEHPSimulator swapSim(baseNet, nullptr, is2DMode);
      pcm::MEHPSlipLinkSolverConfig swapCfg = cfg;
      swapCfg.linkSwappingMode = pcm::LinkSwappingMode::SLIPLINKS_ONLY;
      swapCfg.swappingFrequency = 5;
      swapCfg.simplificationMode =
        pcm::StructureSimplificationMode::INACTIVE_THEN_X2F;
      swapCfg.inactiveRemovalCutoff = 1e-3;
      swapCfg.maxNrOfSteps = 10000;
      swapCfg.xtol = 1e-6;
      // swaps keep disturbing the equilibrium: convergence is not guaranteed
      swapCfg.nonConvergenceBehaviour = pcm::NonConvergenceBehaviour::RETURN;
      const pcm::MEHPSolveResult swapRes = swapSim.run(swapCfg);
      CHECK(swapRes.nrOfIterations > 0);
      CHECK(std::isfinite(swapRes.energy));
      CHECK(std::isfinite(swapRes.residual));
      CHECK_NOTHROW(swapSim.validateNetwork());
    }
  }
}

#ifdef USE_METAL
TEST_CASE("MEHPForceBalance2 Metal Tight-Tolerance Mixed-Precision Refinement "
          "and Matrix Cache",
          "[MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  const std::string inputFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                                "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  const pcm::MEHPNetwork net =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      30,
      2.5,
      0.0,
      10,
      2.0,
      "metal_tight_tol",
      2,
      pcm::EntanglementMode::MERGED_LINKS);

  // 1. Test solveSLEMetalCG3D directly with enableCpuFallback = false at 1e-9
  //    to prove mixed-precision GPU refinement reaches tight tolerance on GPU
  const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
  Eigen::SparseMatrix<double> scalarL(nLinks, nLinks);
  std::vector<Eigen::Triplet<double>> triplets;
  std::vector<double> diag(net.nrOfLinks, 0.0);
  Eigen::VectorXd rhs = Eigen::VectorXd::Zero(3 * nLinks);
  for (size_t s = 0; s < net.nrOfSprings; ++s) {
    const Eigen::Index sE = static_cast<Eigen::Index>(s);
    const int a = net.springIndexA[sE];
    const int b = net.springIndexB[sE];
    if (a < 0 || b < 0 || a == b) {
      continue;
    }
    const double w = 1.0 / net.springContourLength[sE];
    triplets.emplace_back(a, b, -w);
    triplets.emplace_back(b, a, -w);
    diag[static_cast<size_t>(a)] += w;
    diag[static_cast<size_t>(b)] += w;
    const Eigen::Vector3d offset = net.springBoxOffset.segment<3>(3 * sE);
    rhs.segment<3>(3 * a) += w * offset;
    rhs.segment<3>(3 * b) -= w * offset;
  }
  for (size_t i = 0; i < net.nrOfLinks; ++i) {
    triplets.emplace_back(static_cast<int>(i), static_cast<int>(i), diag[i]);
  }
  scalarL.setFromTriplets(triplets.begin(), triplets.end());
  scalarL.makeCompressed();

  int itersNoFallback = 0;
  const Eigen::VectorXd xTight =
    pcm::solveSLEMetalCG3D(scalarL,
                           rhs,
                           1e-9,
                           20000,
                           itersNoFallback,
                           Eigen::VectorXd(),
                           /*projectZeroModes=*/true,
                           /*useJacobi=*/true,
                           /*pinnedNode=*/-1,
                           /*enableCpuFallback=*/false);
  const Eigen::VectorXd axF64 =
    pcm::computeScalarMatrixVector3D_f64(scalarL, xTight);
  const double relResF64 = (rhs - axF64).norm() / std::max(rhs.norm(), 1.0);
  CHECK(relResF64 <= 1e-8);

  // Repeat same matrix solve to exercise GPU matrix cache hit
  int itersCached = 0;
  const Eigen::VectorXd xCached =
    pcm::solveSLEMetalCG3D(scalarL,
                           rhs,
                           1e-9,
                           20000,
                           itersCached,
                           Eigen::VectorXd(),
                           /*projectZeroModes=*/true,
                           /*useJacobi=*/true,
                           /*pinnedNode=*/-1,
                           /*enableCpuFallback=*/false);
  CHECK(xCached.isApprox(xTight, 1e-9));

  // Verify LinearSystemMEHPSolver with SLESolver::METAL_CG at 1e-9 matches
  // CPU CG
  pcm::MEHPSimulator simMetal(net);
  pcm::MEHPSimulator simCpu(net);
  pcm::MEHPLinearSolverConfig cfg;
  cfg.residualReduction = 1e-9;
  cfg.maxIterations = 50000;
  cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
  const pcm::MEHPSolveResult resCpu = simCpu.run(cfg);
  REQUIRE(resCpu.exitReason == pcm::ExitReason::X_TOLERANCE);

  cfg.solver = pcm::SLESolver::METAL_CG;
  const pcm::MEHPSolveResult resMetal = simMetal.run(cfg);
  CHECK(resMetal.exitReason == pcm::ExitReason::X_TOLERANCE);
  CHECK(resMetal.residual < 1e-7);
  CHECK_THAT(simMetal.getEnergy(),
             Catch::Matchers::WithinRel(simCpu.getEnergy(), 1e-7));
  CHECK(simMetal.getStressTensor().isApprox(simCpu.getStressTensor(), 1e-7));
}
#endif

TEST_CASE("All sliding slip-link methods find the same energy minimum",
          "[analysis][MEHPSimulator][SlipLink]")
{
  // The Hookean energy is convex in positions and contour partitions, hence the
  // minimum is unique for a fixed topology.
  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence(
    { { std::string(PYLIMER_TEST_FIXTURES_DIR) +
        "/structure/network_100_a_46.structure.out" } });
  const pcm::MEHPNetwork baseNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universeSeq.atIndex(0),
      50,
      2.5,
      0.0,
      20,
      2.0,
      "med_bench_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);

  pcm::MEHPSlipLinkSolverConfig cfg;
  cfg.xtol = 1e-8;
  // The random entanglements, and thus the energy, depend on the standard
  // library. That the reference is a minimum follows from the tensions below.
  cfg.method = pcm::SlipLinkRelaxationMethod::GAUSS_SEIDEL;
  const double expectedEnergy = pcm::MEHPSimulator(baseNet).run(cfg).energy;

  cfg.method = GENERATE(pcm::SlipLinkRelaxationMethod::GAUSS_SEIDEL,
                        pcm::SlipLinkRelaxationMethod::ANDERSON_ACCELERATED,
                        pcm::SlipLinkRelaxationMethod::ALTERNATING_AMG);
  CAPTURE(cfg.method);

  pcm::MEHPSimulator sim(baseNet);
  const pcm::MEHPSolveResult res = sim.run(cfg);
  CHECK(res.exitReason == pcm::ExitReason::X_TOLERANCE);
  CHECK_THAT(res.energy, Catch::Matchers::WithinRel(expectedEnergy, 1e-6));

  // along each strand, springs longer than the minimum must carry the highest
  // tension of the strand
  const pcm::MEHPNetwork& net = sim.getNetwork();
  const Eigen::VectorXd springVectors =
    net.evaluateSpringVectors(sim.getCurrentDisplacements(), false);
  double worstTensionGap = 0.0;
  for (const std::vector<size_t>& springs : net.springIndicesOfStrand) {
    double maxTension = 0.0;
    double minFreeTension = std::numeric_limits<double>::max();
    for (const size_t spring : springs) {
      const Eigen::Index s = static_cast<Eigen::Index>(spring);
      const double length = net.springContourLength[s];
      const double tension = springVectors.segment<3>(3 * s).norm() / length;
      maxTension = std::max(maxTension, tension);
      if (length > 1.0 + 1e-8) {
        minFreeTension = std::min(minFreeTension, tension);
      }
    }
    if (springs.size() > 1) {
      worstTensionGap = std::max(worstTensionGap, maxTension - minFreeTension);
    }
  }
  CHECK(worstTensionGap < 1e-6);
}

TEST_CASE(
  "PBC-spanning primary loop link stress sum equals evaluateStressTensor",
  "[analysis][MEHPSimulator][PrimaryLoop]")
{
  const pe::Box box(10.0, 10.0, 10.0);
  pcm::CrosslinkerUniverse cu;
  cu.xlinkTypes = { 2, 2 };
  cu.xlinkX = { 1.0, 6.0 };
  cu.xlinkY = { 5.0, 5.0 };
  cu.xlinkZ = { 5.0, 5.0 };
  cu.strandFrom = { 0, 0 };
  cu.strandTo = { 0, 1 };
  cu.beadsInStrand = { 10, 9 };

  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
    emptyEnt;
  pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
    box, cu, emptyEnt, pcm::EntanglementMode::NONE);
  REQUIRE(net.nrOfSprings == 2);
  REQUIRE(net.isLoopingSpring(0));

  // Make spring 0 a PBC-spanning self-loop wrapping +Lx across the box.
  net.springBoxOffset.segment<3>(0) = Eigen::Vector3d(10.0, 0.0, 0.0);
  net.assumeBoxLargeEnough = false;
  const Eigen::VectorXd u =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));

  const Eigen::Matrix3d totalStress =
    net.evaluateStressTensor(u, 1.0, false, -1.0);
  const Eigen::Matrix3d linkStress =
    net.evaluateStressTensorForLinks({ 0, 1 }, u, 1.0, false, -1.0);
  CHECK(totalStress(0, 0) > 0.0);
  CHECK(linkStress.isApprox(totalStress, 1e-12));
}

TEST_CASE("Small kappa preserves scale invariance across linear, Metal, and "
          "slip-link solvers",
          "[analysis][MEHPSimulator][ScaleInvariance]")
{
  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence(
    { { std::string(PYLIMER_TEST_FIXTURES_DIR) +
        "/structure/network_100_a_46.structure.out" } });
  const pcm::MEHPNetwork baseNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universeSeq.atIndex(0),
      20,
      2.5,
      0.0,
      10,
      2.0,
      "scale_inv_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);

  constexpr double kSmallKappa = 1e-12;
  const std::shared_ptr<pcm::HookeanForceEvaluator> refEvaluator =
    std::make_shared<pcm::HookeanForceEvaluator>(1.0);
  const std::shared_ptr<pcm::HookeanForceEvaluator> smallEvaluator =
    std::make_shared<pcm::HookeanForceEvaluator>(kSmallKappa);

  SECTION("Linear CG solver")
  {
    pcm::MEHPSimulator simRef(baseNet, refEvaluator);
    pcm::MEHPSimulator simSmall(baseNet, smallEvaluator);

    pcm::MEHPLinearSolverConfig cfg;
    cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT_DIAGONALIZED;
    cfg.residualReduction = 1e-10;
    const pcm::MEHPSolveResult resRef = simRef.run(cfg);
    const pcm::MEHPSolveResult resSmall = simSmall.run(cfg);

    CHECK(resRef.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(resSmall.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(simSmall.getCurrentDisplacements().isApprox(
      simRef.getCurrentDisplacements(), 1e-6));
    CHECK_THAT(resSmall.energy,
               Catch::Matchers::WithinRel(kSmallKappa * resRef.energy, 1e-5));
  }

  SECTION("Slip-link ALTERNATING_AMG solver and clamped energy parity")
  {
    pcm::MEHPSimulator simRef(baseNet, refEvaluator);
    pcm::MEHPSimulator simSmall(baseNet, smallEvaluator);

    pcm::MEHPSlipLinkSolverConfig cfg;
    cfg.method = pcm::SlipLinkRelaxationMethod::ALTERNATING_AMG;
    cfg.xtol = 1e-8;
    cfg.oneOverSpringPartitionUpperLimit = 1.0;
    const pcm::MEHPSolveResult resRef = simRef.run(cfg);
    const pcm::MEHPSolveResult resSmall = simSmall.run(cfg);

    CHECK(resRef.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(resSmall.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(simSmall.getCurrentDisplacements().isApprox(
      simRef.getCurrentDisplacements(), 1e-5));
    CHECK_THAT(simSmall.getEnergy(),
               Catch::Matchers::WithinRel(resSmall.energy, 1e-6));
    CHECK_THAT(simSmall.getResidualNorm(),
               Catch::Matchers::WithinRel(resSmall.residual, 1e-6));
    CHECK_THAT(simRef.getEnergy(),
               Catch::Matchers::WithinRel(resRef.energy, 1e-6));
    CHECK_THAT(simRef.getResidualNorm(),
               Catch::Matchers::WithinRel(resRef.residual, 1e-6));
    CHECK_THAT(resSmall.energy,
               Catch::Matchers::WithinRel(kSmallKappa * resRef.energy, 1e-5));
  }

#ifdef USE_METAL
  SECTION("Metal CG solver")
  {
    if (!pcm::isMetalAvailable()) {
      SKIP("Metal is unavailable on this machine");
    }
    pcm::MEHPSimulator simRef(baseNet, refEvaluator);
    pcm::MEHPSimulator simSmall(baseNet, smallEvaluator);

    pcm::MEHPLinearSolverConfig cfg;
    cfg.solver = pcm::SLESolver::METAL_CG;
    cfg.residualReduction = 1e-7;
    const pcm::MEHPSolveResult resRef = simRef.run(cfg);
    const pcm::MEHPSolveResult resSmall = simSmall.run(cfg);

    CHECK(resRef.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(resSmall.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(simSmall.getCurrentDisplacements().isApprox(
      simRef.getCurrentDisplacements(), 1e-4));
    CHECK_THAT(resSmall.energy,
               Catch::Matchers::WithinRel(kSmallKappa * resRef.energy, 1e-4));
  }

  SECTION("Metal CG does not skip spring breaking when assumeBoxLargeEnough")
  {
    if (!pcm::isMetalAvailable()) {
      SKIP("Metal is unavailable on this machine");
    }
    const pe::Box box(10.0, 10.0, 10.0);
    pcm::CrosslinkerUniverse cu;
    cu.xlinkTypes = { 2, 2, 2 };
    cu.xlinkX = { 1.0, 4.0, 7.0 };
    cu.xlinkY = { 5.0, 5.0, 5.0 };
    cu.xlinkZ = { 5.0, 5.0, 5.0 };
    cu.strandFrom = { 0, 1, 2 };
    cu.strandTo = { 1, 2, 0 };
    cu.beadsInStrand = { 1, 1, 1 };
    const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements
      emptyEnt;
    pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
      box, cu, emptyEnt, pcm::EntanglementMode::NONE);
    REQUIRE(net.nrOfSprings == 3);
    // Periodic 3-node ring spanning +Lx: under minimum-image convention each
    // spring relaxes to length 10/3 > 1.5, so Metal must not skip breaking.
    net.springBoxOffset.segment<3>(6) = Eigen::Vector3d(10.0, 0.0, 0.0);
    net.assumeBoxLargeEnough = true;
    net.springContourLength.setOnes();
    net.strandContourLength.setOnes();
    net.recomputeMeanContourLengths();

    pcm::MEHPSimulator sim(net, refEvaluator);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.solver = pcm::SLESolver::METAL_CG;
    cfg.springBreakingLength = 1.5;
    cfg.residualReduction = 1e-7;
    const pcm::MEHPSolveResult res = sim.run(cfg);
    CHECK(res.exitReason == pcm::ExitReason::X_TOLERANCE);
    CHECK(sim.getNetwork().nrOfSprings < 3);
  }
#endif
}

namespace {
/** @brief Custom evaluator, such as a Python one, for which only the thread
 * that starts the evaluation may call the per-spring methods. */
class SingleThreadedForceEvaluator : public pcm::MEHPForceEvaluator
{
public:
  static constexpr double THROWING_LENGTH = 100.0;

  [[nodiscard]] double evaluateSpringEnergy(
    const Eigen::Vector3d& springVec,
    const double contourLength) const override
  {
    this->recordCall();
    return 0.5 * springVec.squaredNorm() / contourLength;
  }

  [[nodiscard]] Eigen::Vector3d evaluateSpringForce(
    const Eigen::Vector3d& springVec,
    const double contourLength) const override
  {
    this->recordCall();
    if (springVec.norm() > THROWING_LENGTH) {
      throw std::runtime_error("Spring is too long.");
    }
    return springVec / contourLength;
  }

  [[nodiscard]] double getKappa() const override { return 1.0; }
  [[nodiscard]] bool isLinear() const override { return true; }

  std::atomic<size_t> nrOfForeignCalls{ 0 };

private:
  void recordCall() const
  {
    if (std::this_thread::get_id() != this->owner) {
      const_cast<std::atomic<size_t>&>(this->nrOfForeignCalls)++;
    }
  }

  std::thread::id owner = std::this_thread::get_id();
};

/** @brief Overrides the network-level evaluation only. */
class NetworkLevelForceEvaluator : public SingleThreadedForceEvaluator
{
public:
  [[nodiscard]] double evaluateNetworkEnergyAndGradientUnchecked(
    const pcm::MEHPNetwork& net,
    const Eigen::VectorXd& /* springVectors */,
    const bool /* is2D */,
    double* const grad) const override
  {
    if (grad != nullptr) {
      std::fill_n(grad, 3 * net.nrOfLinks, 7.0);
    }
    return 42.0;
  }
};

/** @brief Ring of cross-links, plus one primary loop on the first one. */
pcm::MEHPNetwork
makeRingNetwork(const size_t nrOfLinks)
{
  pcm::CrosslinkerUniverse cu;
  for (size_t i = 0; i < nrOfLinks; ++i) {
    cu.xlinkTypes.push_back(2);
    cu.xlinkX.push_back(static_cast<double>((7 * i) % 10));
    cu.xlinkY.push_back(static_cast<double>((3 * i) % 10));
    cu.xlinkZ.push_back(static_cast<double>((9 * i) % 10));
    cu.strandFrom.push_back(static_cast<long int>(i));
    cu.strandTo.push_back(static_cast<long int>((i + 1) % nrOfLinks));
    cu.beadsInStrand.push_back(static_cast<int>(1 + (i % 5)));
  }
  cu.strandFrom.push_back(0);
  cu.strandTo.push_back(0);
  cu.beadsInStrand.push_back(3);
  pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
    pe::Box(10.0, 10.0, 10.0),
    cu,
    pylimer_tools::topo::entanglement_detection::StrandPairEntanglements(),
    pcm::EntanglementMode::NONE);
  // the primary loop spans the box, and thus carries a force
  net.springBoxOffset.tail<3>() = Eigen::Vector3d(10.0, 0.0, 0.0);
  return net;
}
}

TEST_CASE("Custom force evaluators are called from the calling thread only",
          "[MEHPForceEvaluator]")
{
  // above all thresholds for evaluating the springs in parallel
  const pcm::MEHPNetwork net = makeRingNetwork(10000);
  const Eigen::VectorXd u =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, false);
  const SingleThreadedForceEvaluator custom;
  const pcm::HookeanForceEvaluator reference(1.0);

  Eigen::VectorXd grad(u.size());
  Eigen::VectorXd refGrad(u.size());
  const double energy =
    custom.evaluateNetworkEnergyAndGradient(net, springVectors, false, nullptr);
  const double energyWithGrad = custom.evaluateNetworkEnergyAndGradient(
    net, springVectors, false, grad.data());
  const double refEnergy = reference.evaluateNetworkEnergyAndGradient(
    net, springVectors, false, refGrad.data());
  CHECK_THAT(energy, Catch::Matchers::WithinRel(refEnergy, 1e-12));
  CHECK_THAT(energyWithGrad, Catch::Matchers::WithinRel(refEnergy, 1e-12));
  CHECK(grad.isApprox(refGrad, 1e-12));
  CHECK(custom.evaluateStressTensor(net, springVectors, net.vol, false)
          .isApprox(
            reference.evaluateStressTensor(net, springVectors, net.vol, false),
            1e-12));
  CHECK(custom.nrOfForeignCalls == 0);

  springVectors[3 * 5000] = 2.0 * SingleThreadedForceEvaluator::THROWING_LENGTH;
  CHECK_THROWS_AS(custom.evaluateNetworkEnergyAndGradient(
                    net, springVectors, false, grad.data()),
                  std::runtime_error);
  CHECK_THROWS_AS(
    custom.evaluateStressTensor(net, springVectors, net.vol, false),
    std::runtime_error);
}

TEST_CASE("Force evaluators sum the tension per link", "[MEHPForceEvaluator]")
{
  // evaluated sequentially and in parallel, respectively
  const size_t nrOfLinks = GENERATE(size_t{ 5 }, size_t{ 10000 });
  const bool is2D = GENERATE(false, true);
  CAPTURE(nrOfLinks, is2D);
  const pcm::MEHPNetwork net = makeRingNetwork(nrOfLinks);
  const Eigen::VectorXd u =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);

  const auto checkAgainstSprings =
    [&](const pcm::MEHPForceEvaluator& evaluator) {
      Eigen::VectorXd refGrad(u.size());
      const double refEnergy = evaluator.evaluateNetworkEnergyAndGradient(
        net, springVectors, is2D, refGrad.data());
      Eigen::VectorXd refTension =
        Eigen::VectorXd::Zero(static_cast<Eigen::Index>(net.nrOfLinks));
      for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
           ++s) {
        if (net.springIndexA[s] != net.springIndexB[s]) {
          const double magnitude =
            evaluator
              .evaluateSpringForce(springVectors.segment<3>(3 * s),
                                   net.springContourLength[s])
              .norm();
          refTension[net.springIndexA[s]] += magnitude;
          refTension[net.springIndexB[s]] += magnitude;
        }
      }

      Eigen::VectorXd grad(u.size());
      Eigen::VectorXd tension(refTension.size());
      CHECK_THAT(evaluator.evaluateNetworkEnergyGradientAndTension(
                   net, springVectors, is2D, grad.data(), tension.data()),
                 Catch::Matchers::WithinRel(refEnergy, 1e-12));
      CHECK((grad - refGrad).cwiseAbs().maxCoeff() < 1e-10);
      CHECK(tension.isApprox(refTension, 1e-12));
    };

  checkAgainstSprings(pcm::HookeanForceEvaluator(1.3));
  checkAgainstSprings(pcm::NonGaussianSpringForceEvaluator(1.3, 10.0));
  checkAgainstSprings(SingleThreadedForceEvaluator());
}

TEST_CASE("Tension evaluation respects overridden network-level evaluation",
          "[MEHPForceEvaluator]")
{
  const pcm::MEHPNetwork net = makeRingNetwork(5);
  const Eigen::VectorXd u =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, false);
  Eigen::VectorXd grad(u.size());
  Eigen::VectorXd tension(static_cast<Eigen::Index>(net.nrOfLinks));
  const NetworkLevelForceEvaluator evaluator;
  CHECK(evaluator.evaluateNetworkEnergyGradientAndTension(
          net, springVectors, false, grad.data(), tension.data()) == 42.0);
  CHECK((grad.array() == 7.0).all());
  CHECK(tension.minCoeff() > 0.0);
}

TEST_CASE("Observables and the slip-link solver clamp contour lengths alike",
          "[analysis][MEHPSimulator]")
{
  // the entanglement is one bond from the end, less than the clamp of 1 / 0.2
  pcm::CrosslinkerUniverse cu;
  cu.xlinkTypes = { 2, 2, 2, 2 };
  cu.xlinkX = { 1.0, 5.0, 3.0, 3.0 };
  cu.xlinkY = { 3.0, 3.0, 1.0, 5.0 };
  cu.xlinkZ = { 5.0, 5.0, 5.0, 5.0 };
  cu.strandFrom = { 0, 2 };
  cu.strandTo = { 1, 3 };
  cu.beadsInStrand = { 19, 19 };
  pylimer_tools::topo::entanglement_detection::StrandPairEntanglements ent;
  ent.strandIdx1 = { 0 };
  ent.strandIdx2 = { 1 };
  ent.alpha1 = { 0.05 };
  ent.alpha2 = { 0.5 };
  ent.x = Eigen::VectorXd::Constant(1, 3.5);
  ent.y = Eigen::VectorXd::Constant(1, 3.5);
  ent.z = Eigen::VectorXd::Constant(1, 5.0);
  const pcm::MEHPNetwork net = pcm::MEHPNetwork::fromCrosslinkerUniverse(
    pe::Box(10.0, 10.0, 10.0), cu, ent, pcm::EntanglementMode::MERGED_LINKS);

  pcm::MEHPSlipLinkSolverConfig cfg;
  cfg.oneOverSpringPartitionUpperLimit = 0.2;
  // evaluate the initial state, in which the clamp is active
  cfg.maxNrOfSteps = 0;
  cfg.nonConvergenceBehaviour = pcm::NonConvergenceBehaviour::RETURN;
  pcm::MEHPSimulator simulator(net,
                               std::make_shared<pcm::HookeanForceEvaluator>());
  const pcm::MEHPSolveResult result = simulator.run(cfg);

  const double unclampedEnergy =
    pcm::HookeanForceEvaluator().evaluateNetworkEnergyAndGradient(
      simulator.getNetwork(), simulator.getSpringVectors(), false, nullptr);
  CHECK(simulator.getEnergy() < 0.9 * unclampedEnergy);
  CHECK_THAT(result.energy,
             Catch::Matchers::WithinRel(simulator.getEnergy(), 1e-12));
  CHECK_THAT(result.residual,
             Catch::Matchers::WithinRel(simulator.getResidualNorm(), 1e-12));
  // of Hookean springs: E = V tr(stress) / 2
  CHECK_THAT(0.5 * simulator.getNetwork().vol *
               simulator.getStressTensor().trace(),
             Catch::Matchers::WithinRel(simulator.getEnergy(), 1e-12));
}
