#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseSequence.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPForceEvaluator.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPLinearSystemSolver.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPNetwork.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPNonlinearOptimizationSolver.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSimulator.h"
#include "../../src/pylimer_tools_cpp/sim/MEHPSlipLinkRelaxationSolver.h"
#include "../../src/pylimer_tools_cpp/utils/MCUniverseGenerator.h"
#include "../../src/pylimer_tools_cpp/utils/StringUtils.h"
#ifdef USE_METAL
#include "../../src/pylimer_tools_cpp/sim/MetalForceBalanceSolver.h"
#endif
#include "../../src/pylimer_tools_cpp/utils/ExtraEigenSolvers.h"
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <format>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pu = pylimer_tools::utils;
namespace pcm = pylimer_tools::sim::mehp;

#ifndef PYLIMER_TEST_FIXTURES_DIR
#define PYLIMER_TEST_FIXTURES_DIR "../pylimer_tools/tests/fixtures"
#endif

TEST_CASE("Force Balance Benchmarks",
          "[MEHPSimulator][benchmark][long][FBBenchmark]")
{
  std::cout << "Running test \"Force Balance Benchmarks\"" << std::endl;
  pe::UniverseSequence universeSeq = pe::UniverseSequence();
  REQUIRE(universeSeq.getLength() == 0);
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::string largeInputFile =
    suspectedPath +
    "/structure/xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out";
  REQUIRE(std::filesystem::exists(largeInputFile));
  universeSeq.initializeFromDataSequence({ { largeInputFile } });
  pe::Universe universe = universeSeq.atIndex(0);

  const pcm::MEHPNetwork referenceNetwork = pcm::MEHPNetwork::fromUniverse(
    universe, {}, 2, pcm::EntanglementMode::NONE, true, false, false);
  pcm::MEHPSimulator referenceForceBalancer =
    pcm::MEHPSimulator(referenceNetwork);
  pcm::MEHPSlipLinkSolverConfig refConfig;
  refConfig.slipMode = pcm::SlipMode::FIXED;

  const std::chrono::high_resolution_clock::time_point start_ref =
    std::chrono::high_resolution_clock::now();

  referenceForceBalancer.run(refConfig);
  const std::chrono::high_resolution_clock::time_point end_ref =
    std::chrono::high_resolution_clock::now();
  const std::chrono::microseconds duration_ref =
    std::chrono::duration_cast<std::chrono::microseconds>(end_ref - start_ref);
  std::cout << "Reference Time (SlipLink) to beat: "
            << std::format("{:.3f} ms",
                           static_cast<double>(duration_ref.count()) / 1000.0)
            << " " << std::endl;

  for (const pcm::SLESolver solverChoice :
       pylimer_tools::sim::mehp::allSLESolvers) {

    // need to exclude some very slow cases
    if (solverChoice == pcm::SLESolver::SPARSE_QR) {
      continue;
    }

    pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(referenceNetwork);
    pcm::MEHPLinearSolverConfig linearConfig;
    linearConfig.solver = solverChoice;
    linearConfig.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    linearConfig.inactiveRemovalCutoff = 1e-3;

    const std::chrono::high_resolution_clock::time_point start =
      std::chrono::high_resolution_clock::now();

    try {
      forceBalancer.run(linearConfig);
    } catch (const std::exception& e) {
      std::cerr << "Exception for solver " << pcm::SLESolverNames[solverChoice]
                << " (" << solverChoice << "): " << e.what() << std::endl;
      continue;
    }

    CHECK_THAT(
      forceBalancer.getGamma(),
      Catch::Matchers::WithinRel(referenceForceBalancer.getGamma(), 1e-4));
    const std::chrono::high_resolution_clock::time_point end =
      std::chrono::high_resolution_clock::now();
    const std::chrono::microseconds duration =
      std::chrono::duration_cast<std::chrono::microseconds>(end - start);

    std::cout << "Solver (Linear): " << pcm::SLESolverNames[solverChoice]
              << " (" << solverChoice << "), Time: "
              << std::format("{:.3f} ms",
                             static_cast<double>(duration.count()) / 1000.0)
              << std::endl;
  }
}

TEST_CASE("Force Balance Benchmarks randomly functionalized",
          "[MEHPSimulator][benchmark][long][FBBenchmark]")
{
  std::cout
    << "Running test \"Force Balance Benchmarks randomly functionalized\""
    << std::endl;

  pu::MCUniverseGenerator generator = pu::MCUniverseGenerator(20.0, 20.0, 20.0);
  generator.setSeed(457564875U);
  generator.setBeadDistance(0.75);
  generator.configNrOfMCSteps(0);

  std::vector<int> chainLengths(50, 100);
  generator.addRandomlyFunctionalizedStrands(
    50,
    chainLengths,
    7.2,
    1,
    2,
    1,
    pylimer_tools::utils::PositionDistribution::WHITE_NOISE);

  CHECK_THAT(generator.getCurrentNrOfAvailableCrosslinkSites(),
             Catch::Matchers::WithinRel(50 * 100 * 7.2, 0.01));
  CHECK_THAT(generator.getCurrentCrosslinkerConversion(),
             Catch::Matchers::WithinAbs(0.0, 1e-10));

  std::vector<int> monofunctionalChainLengths(200, 10);
  generator.addMonofunctionalStrands(200, monofunctionalChainLengths, 1);

  REQUIRE_NOTHROW(generator.linkStrandsToConversion(
    199. / generator.getCurrentNrOfAvailableCrosslinkSites()));

  pe::Universe universe = generator.getUniverse();

  const pcm::MEHPNetwork referenceNetwork = pcm::MEHPNetwork::fromUniverse(
    universe, {}, 2, pcm::EntanglementMode::NONE, true, false, false);
  pcm::MEHPSimulator referenceForceBalancer =
    pcm::MEHPSimulator(referenceNetwork);
  pcm::MEHPSlipLinkSolverConfig refConfig;
  refConfig.slipMode = pcm::SlipMode::FIXED;

  const std::chrono::high_resolution_clock::time_point start_ref =
    std::chrono::high_resolution_clock::now();

  referenceForceBalancer.run(refConfig);
  const std::chrono::high_resolution_clock::time_point end_ref =
    std::chrono::high_resolution_clock::now();
  const std::chrono::microseconds duration_ref =
    std::chrono::duration_cast<std::chrono::microseconds>(end_ref - start_ref);
  std::cout << "Reference Time (SlipLink) to beat: "
            << std::format("{:.3f} ms",
                           static_cast<double>(duration_ref.count()) / 1000.0)
            << " " << std::endl;
  CHECK(referenceForceBalancer.getNrOfActiveNodes(1e-1) == 0);

  for (const pcm::SLESolver solverChoice :
       pylimer_tools::sim::mehp::allSLESolvers) {

    // need to exclude some very slow cases
    if (solverChoice == pcm::SLESolver::SPARSE_QR) {
      continue;
    }

    pcm::MEHPSimulator forceBalancer = pcm::MEHPSimulator(referenceNetwork);
    pcm::MEHPLinearSolverConfig linearConfig;
    linearConfig.solver = solverChoice;
    linearConfig.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    linearConfig.inactiveRemovalCutoff = 1e-3;

    const std::chrono::high_resolution_clock::time_point start =
      std::chrono::high_resolution_clock::now();

    try {
      forceBalancer.run(linearConfig);
    } catch (const std::exception& e) {
      std::cerr << "Exception for solver " << pcm::SLESolverNames[solverChoice]
                << " (" << solverChoice << "): " << e.what() << std::endl;
      continue;
    }
    const std::chrono::high_resolution_clock::time_point end =
      std::chrono::high_resolution_clock::now();
    const std::chrono::microseconds duration =
      std::chrono::duration_cast<std::chrono::microseconds>(end - start);

    CHECK_THAT(
      forceBalancer.getGamma(),
      Catch::Matchers::WithinAbs(referenceForceBalancer.getGamma(), 1e-5));
    CHECK(forceBalancer.getNrOfActiveNodes() == 0);

    std::cout << "Solver (Linear): " << pcm::SLESolverNames[solverChoice]
              << " (" << solverChoice << "), Time: "
              << std::format("{:.3f} ms",
                             static_cast<double>(duration.count()) / 1000.0)
              << std::endl;
  }
}

TEST_CASE("Temporary entanglement sampling benchmark",
          "[EntanglementDetector][benchmark][long]")
{
  std::string suspectedPath = PYLIMER_TEST_FIXTURES_DIR;
  std::vector<std::string> files = {
    // "3d-diamond-lattice_10x10x10_a_3_d_0.85_imperfect.structure.out",
    // "3d-diamond-lattice_10x10x10_a_3_d_0.85_v_0.V-fixed.structure.out",
    // "3d-diamond-lattice_3x3x3_a_23_d_3_v_0.structure.out",
    // "3d-diamond-lattice_5x5x5_a_3_d_0.85_imperfect.structure.out",
    // "3d-diamond-lattice_5x5x5_a_3_d_0.85_v_0.V-fixed.structure.out",
    "crosslinked_M10000_N39_p_0.9.out",
    // "crosslinked_p_0.98_melt_100_a_3_50_xlinks_v_14.converted.structure.out-"
    // "equilibration_do_crosslink.structure.out",
    // "crosslinked_p_0.98_melt_100_a_38_50_xlinks_v_22.structure.out-"
    // "equilibration_do_crosslink.structure.out",
    // "crosslinked_p_0.99145_0.99145_melt_10000_a_3_5000_xlinks_v_1.V-fixed."
    // "structure.out-equilibration_do_crosslink.structure.out",
    // "crosslinked_p_1_0.5_melt_100_a_158_100_xlinks_v_13.V-fixed.structure."
    // "out-"
    // "equilibration_do_crosslink.structure.out",
    // "crosslinked_p_1_1_melt_100_a_3_50_xlinks_v_1.V-fixed.structure.out-"
    // "finish_"
    // "crosslinking.structure.out",
    // "equil_phantom_hexa_lattice_60x60_25_bx_sqrtNbsqrt0.333_2d_t_7500001."
    // "structure.out",
    // "mc_own-si_pdms_crosslinked_melt_464_a_77_r_1.71_wsol_0.0114_f_4_v_1."
    // "structure.out",
    // "melt_213_a_47_106_xlinks_v_1.structure.out",
    // "melt_83_a_100.structure.out",
    // "network_100_a_46.structure.out",
    // "network_p_1_100_a_38_50_xlinks.structure.out",
    // "square_lattice_2x2_a_5.2d.structure.out",
    // "xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out",
    // "xlinked_1e4_a_28_f_3_p_0.151515151515152.structure.out"
  };

  for (const std::string& file : files) {
    pe::UniverseSequence universeSeq = pe::UniverseSequence();
    REQUIRE(universeSeq.getLength() == 0);
    std::string inputFile = suspectedPath + "/structure/" + file;
    if (!std::filesystem::exists(inputFile)) {
      std::cerr << "File not found: " << inputFile << std::endl;
      continue;
    }

    std::cout << "Processing file: " << file << std::endl;

    universeSeq.initializeFromDataSequence({ { inputFile } });
    pe::Universe universe = universeSeq.atIndex(0);

    for (const bool filtered : { true, false }) {
      for (const double sameStrandCutoff : { -1., 2., 5. }) {
        auto start_ref = std::chrono::high_resolution_clock::now();

        pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
          entanglements = pylimer_tools::topo::entanglement_detection::
            randomlyFindEntanglements(universe,
                                      0.1 * universe.getNrOfAtoms(),
                                      2.0,
                                      0.,
                                      0,
                                      sameStrandCutoff,
                                      "",
                                      2,
                                      true,
                                      filtered);

        auto end_ref = std::chrono::high_resolution_clock::now();
        auto duration_ref =
          std::chrono::duration_cast<std::chrono::microseconds>(end_ref -
                                                                start_ref);
        std::cout << "Entanglements v1, " << (filtered ? "" : "un")
                  << "filtered, " << sameStrandCutoff << " same-strand cutoff: "
                  << std::format("{:.3f} ms",
                                 static_cast<double>(duration_ref.count()) /
                                   1000.0)
                  << " " << std::endl;
        CHECK(entanglements.pairsOfAtoms.size() >=
              0.05 * universe.getNrOfAtoms());
        CHECK(entanglements.pairsOfAtoms.size() <=
              0.11 * universe.getNrOfAtoms());

        auto start_v2 = std::chrono::high_resolution_clock::now();

        pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
          entanglements2 = pylimer_tools::topo::entanglement_detection::
            randomlyFindEntanglementsV2(universe,
                                        0.1 * universe.getNrOfAtoms(),
                                        2.0,
                                        0.,
                                        0,
                                        sameStrandCutoff,
                                        "",
                                        2,
                                        true,
                                        filtered);

        auto end_v2 = std::chrono::high_resolution_clock::now();
        auto duration_v2 =
          std::chrono::duration_cast<std::chrono::microseconds>(end_v2 -
                                                                start_v2);
        std::cout << "Entanglements v2, " << (filtered ? "" : "un")
                  << "filtered, " << sameStrandCutoff << " same-strand cutoff: "
                  << std::format("{:.3f} ms",
                                 static_cast<double>(duration_v2.count()) /
                                   1000.0)
                  << " " << std::endl;
        CHECK(entanglements2.pairsOfAtoms.size() >=
              0.05 * universe.getNrOfAtoms());
        CHECK(entanglements2.pairsOfAtoms.size() <=
              0.11 * universe.getNrOfAtoms());
      }
    }
  }
}

#ifdef USE_METAL
TEST_CASE("MEHPForceBalance2 Metal SLE Solvers Benchmark",
          "[!benchmark][MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  const int N = 6000;
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(N * 7);

  Eigen::VectorXd diag = Eigen::VectorXd::Zero(N);
  for (int i = 0; i < N; ++i) {
    const int n1 = (i + 1) % N;
    const int n2 = (i + 3) % N;
    const int n3 = (i + 17) % N;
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
  for (int i = 0; i < N; ++i) {
    x_exact[i] = std::sin(0.01 * i);
  }
  const Eigen::VectorXd b = A * x_exact;

  BENCHMARK("CPU Conjugate Gradient (N=6000)")
  {
    Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                             Eigen::Lower | Eigen::Upper,
                             Eigen::IdentityPreconditioner>
      solver;
    solver.setTolerance(1e-5);
    solver.setMaxIterations(200);
    solver.compute(A);
    return solver.solve(b);
  };

  BENCHMARK("Metal GPU Conjugate Gradient (N=6000)")
  {
    int iters = 0;
    return pcm::solveSLEMetalCG(A, b, 1e-5, 200, iters);
  };

  BENCHMARK("CPU Barzilai-Borwein (N=6000)")
  {
    int iters = 0;
    return pylimer_tools::utils::gradientDescentBarzilaiBorwein(
      A, b, 0.01, 1e-5, 500, iters, true);
  };
}

TEST_CASE("MEHPForceBalance2 Metal vs CPU Network Relaxation Benchmark",
          "[!benchmark][MEHPSimulator][Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
  const size_t nrOfBeads = 80;
  const size_t nrOfChains = 25;
  pe::Universe universe = pe::Universe(20.0, 20.0, 20.0);
  for (size_t i = 0; i < nrOfChains; ++i) {
    const pe::AtomId beadOffset = static_cast<pe::AtomId>(i * nrOfBeads);
    std::vector<pe::AtomId> atomIds(nrOfBeads);
    std::iota(atomIds.begin(), atomIds.end(), 1 + beadOffset);
    std::vector<double> coords(nrOfBeads);
    std::iota(
      coords.begin(), coords.end(), 1. + static_cast<double>(beadOffset) * 0.5);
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

  BENCHMARK("CPU Conjugate Gradient Network Relaxation")
  {
    pcm::MEHPSimulator fb(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-4;
    cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
    fb.run(cfg);
    return fb.getNrOfActiveSprings();
  };

  BENCHMARK("Metal GPU Conjugate Gradient Network Relaxation")
  {
    pcm::MEHPSimulator fb(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-4;
    cfg.solver = pcm::SLESolver::METAL_CG;
    fb.run(cfg);
    return fb.getNrOfActiveSprings();
  };

  BENCHMARK("CPU Barzilai-Borwein Network Relaxation")
  {
    pcm::MEHPSimulator fb(
      universe, {}, 2, pcm::EntanglementMode::MERGED_LINKS, nullptr, false);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.simplificationMode =
      pcm::StructureSimplificationMode::NO_SIMPLIFICATION;
    cfg.inactiveRemovalCutoff = 1e-4;
    cfg.solver = pcm::SLESolver::GRADIENT_DESCENT_BARZILAI_BORWEIN_SHORT;
    fb.run(cfg);
    return fb.getNrOfActiveSprings();
  };
}
#endif

TEST_CASE("MEHP Large Network Solver Benchmarks (AMG_PCG, Block-CG, CG, "
          "Newton-CG, Slip-Link)",
          "[!benchmark][MEHPSimulator][FBBenchmark]")
{
  const std::string inputFile =
    std::string(PYLIMER_TEST_FIXTURES_DIR) +
    "/structure/xlinked_0.90005_pdms_1e4_a_78_bs_t_775036.structure.out";
  REQUIRE(std::filesystem::exists(inputFile));

  pe::UniverseSequence universeSeq;
  universeSeq.initializeFromDataSequence({ { inputFile } });
  const pe::Universe universe = universeSeq.atIndex(0);

  // Sample entanglements so network has >= 20,000 links
  const pcm::MEHPNetwork largeNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      universe,
      20000,
      2.5,
      0.0,
      15000,
      3.0,
      "large_bench_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);
  REQUIRE(largeNet.nrOfLinks >= 20000);

  BENCHMARK("Linear SLE: CONJUGATE_GRADIENT (N >= 20k)")
  {
    pcm::MEHPSimulator sim(largeNet);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.solver = pcm::SLESolver::CONJUGATE_GRADIENT;
    cfg.residualReduction = 1e-6;
    sim.run(cfg);
    return sim.getEnergy();
  };

  BENCHMARK("Linear SLE: AMG_PCG (N >= 20k)")
  {
    pcm::MEHPSimulator sim(largeNet);
    pcm::MEHPLinearSolverConfig cfg;
    cfg.solver = pcm::SLESolver::AMG_PCG;
    cfg.residualReduction = 1e-6;
    sim.run(cfg);
    return sim.getEnergy();
  };

#ifdef USE_METAL
  if (pcm::isMetalAvailable()) {
    BENCHMARK("Linear SLE: METAL_CG (N >= 20k)")
    {
      pcm::MEHPSimulator sim(largeNet);
      pcm::MEHPLinearSolverConfig cfg;
      cfg.solver = pcm::SLESolver::METAL_CG;
      cfg.residualReduction = 1e-6;
      sim.run(cfg);
      return sim.getEnergy();
    };
  }
#endif

  // Medium network benchmarks for NonGaussian NEWTON_CG vs LD_MMA and
  // sliding SlipLinkRelaxationMethod comparisons
  const std::string medFile = std::string(PYLIMER_TEST_FIXTURES_DIR) +
                              "/structure/network_100_a_46.structure.out";
  REQUIRE(std::filesystem::exists(medFile));
  pe::UniverseSequence medSeq;
  medSeq.initializeFromDataSequence({ { medFile } });
  const pe::Universe medUniverse = medSeq.atIndex(0);
  const pcm::MEHPNetwork medNet =
    pcm::MEHPNetwork::fromUniverseWithRandomEntanglements(
      medUniverse,
      50,
      2.5,
      0.0,
      20,
      2.0,
      "med_bench_seed",
      2,
      pcm::EntanglementMode::MERGED_LINKS);

  const auto fjcEval =
    std::make_shared<pcm::NonGaussianSpringForceEvaluator>(1.0, 1.0);

  BENCHMARK("Nonlinear FJC: LD_MMA")
  {
    pcm::MEHPSimulator sim(medNet, fjcEval);
    pcm::MEHPNonlinearSolverConfig cfg;
    cfg.algorithm = pcm::NonlinearSolverAlgorithm::LD_MMA;
    cfg.xtol = 1e-8;
    cfg.ftol = 1e-8;
    sim.run(cfg);
    return sim.getEnergy();
  };

  BENCHMARK("Nonlinear FJC: NEWTON_CG")
  {
    pcm::MEHPSimulator sim(medNet, fjcEval);
    pcm::MEHPNonlinearSolverConfig cfg;
    cfg.algorithm = pcm::NonlinearSolverAlgorithm::NEWTON_CG;
    cfg.xtol = 1e-8;
    cfg.ftol = 1e-8;
    sim.run(cfg);
    return sim.getEnergy();
  };

  BENCHMARK("Sliding Slip-Link: GAUSS_SEIDEL")
  {
    pcm::MEHPSimulator sim(medNet);
    pcm::MEHPSlipLinkSolverConfig cfg;
    cfg.slipMode = pcm::SlipMode::SLIDING;
    cfg.method = pcm::SlipLinkRelaxationMethod::GAUSS_SEIDEL;
    cfg.xtol = 1e-5;
    sim.run(cfg);
    return sim.getEnergy();
  };

  BENCHMARK("Sliding Slip-Link: ANDERSON_ACCELERATED")
  {
    pcm::MEHPSimulator sim(medNet);
    pcm::MEHPSlipLinkSolverConfig cfg;
    cfg.slipMode = pcm::SlipMode::SLIDING;
    cfg.method = pcm::SlipLinkRelaxationMethod::ANDERSON_ACCELERATED;
    cfg.xtol = 1e-5;
    sim.run(cfg);
    return sim.getEnergy();
  };

  BENCHMARK("Sliding Slip-Link: ALTERNATING_AMG")
  {
    pcm::MEHPSimulator sim(medNet);
    pcm::MEHPSlipLinkSolverConfig cfg;
    cfg.slipMode = pcm::SlipMode::SLIDING;
    cfg.method = pcm::SlipLinkRelaxationMethod::ALTERNATING_AMG;
    cfg.xtol = 1e-5;
    sim.run(cfg);
    return sim.getEnergy();
  };
}
