#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/sim/RouseBrownianSimulator.h"
#include "../../src/pylimer_tools_cpp/topo/ResistanceDistanceAnalysis.h"

#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <numeric>
#include <type_traits>
#include <vector>

namespace ps = pylimer_tools::sim;
namespace pt = pylimer_tools::topo;

// ============================================================================
// PART 1: Topological & Resistance Distance Analysis Tests
// ============================================================================

struct LinearChainResistanceFixture
{
  const size_t N = 6;
  const pt::ResistanceDistanceAnalysis rda =
    pt::ResistanceDistanceAnalysis::createLinearChain(N);
  virtual ~LinearChainResistanceFixture() = default;
};

TEST_CASE_PERSISTENT_FIXTURE(
  LinearChainResistanceFixture,
  "ResistanceDistanceAnalysis linear chain properties",
  "[topo][ResistanceDistanceAnalysis]")
{
  SECTION("Basic graph properties")
  {
    CHECK(rda.getNrOfNodes() == N);
    CHECK(rda.getNrOfEdges() == N - 1);
    CHECK(rda.isConnected());
    CHECK(rda.getNrOfConnectedComponents() == 1);
  }

  SECTION("Adjacent nodes have unit effective resistance")
  {
    for (size_t i = 0; i < N - 1; ++i) {
      CHECK_THAT(rda.computeEffectiveResistance(i, i + 1),
                 Catch::Matchers::WithinAbs(1.0, 1e-9));
    }
  }

  SECTION("Series resistance between any pair is path distance |i - j|")
  {
    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < N; ++j) {
        double expected = static_cast<double>(i > j ? i - j : j - i);
        CHECK_THAT(rda.computeEffectiveResistance(i, j),
                   Catch::Matchers::WithinAbs(expected, 1e-9));
      }
    }
  }

  SECTION("Kirchhoff index matches analytical formula N(N^2 - 1) / 6")
  {
    double expectedK = static_cast<double>(N * (N * N - 1)) / 6.0;
    CHECK_THAT(rda.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
    CHECK_THAT(rda.computeKirchhoffIndexSpectral(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
  }

  SECTION("Batched Multi-RHS solve matches pairwise calculations")
  {
    std::vector<std::pair<size_t, size_t>> queryPairs = { { 0, 1 }, { 0, 5 },
                                                          { 2, 4 }, { 3, 3 },
                                                          { 4, 1 }, { 5, 0 } };
    Eigen::VectorXd batchedR =
      rda.computeEffectiveResistanceBatched(queryPairs);

    REQUIRE(batchedR.size() == static_cast<Eigen::Index>(queryPairs.size()));
    for (size_t b = 0; b < queryPairs.size(); ++b) {
      double singleR = rda.computeEffectiveResistance(queryPairs[b].first,
                                                      queryPairs[b].second);
      CHECK_THAT(batchedR(static_cast<Eigen::Index>(b)),
                 Catch::Matchers::WithinAbs(singleR, 1e-9));
    }
  }

  SECTION("All-pairs matrix matches single pair queries")
  {
    Eigen::MatrixXd allR = rda.computeAllPairsEffectiveResistance();
    REQUIRE(allR.rows() == static_cast<Eigen::Index>(N));
    REQUIRE(allR.cols() == static_cast<Eigen::Index>(N));

    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < N; ++j) {
        double singleR = rda.computeEffectiveResistance(i, j);
        CHECK_THAT(
          allR(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)),
          Catch::Matchers::WithinAbs(singleR, 1e-9));
      }
    }
  }

  SECTION("Commute times satisfy C_ij = 2 * M * R_ij")
  {
    double twoM = 2.0 * static_cast<double>(N - 1);
    Eigen::MatrixXd C = rda.computeAllPairsCommuteTime();

    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < N; ++j) {
        double expectedC = twoM * static_cast<double>(i > j ? i - j : j - i);
        CHECK_THAT(
          C(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)),
          Catch::Matchers::WithinAbs(expectedC, 1e-8));
        CHECK_THAT(rda.computeCommuteTime(i, j),
                   Catch::Matchers::WithinAbs(expectedC, 1e-8));
      }
    }
  }

  SECTION("Resistance centrality is symmetric and highest in the center")
  {
    Eigen::VectorXd centrality = rda.computeResistanceCentrality();
    REQUIRE(centrality.size() == static_cast<Eigen::Index>(N));

    // Middle nodes (2, 3) must have higher centrality than end nodes (0, 5)
    CHECK(centrality(2) > centrality(0));
    CHECK(centrality(3) > centrality(5));
    // Symmetric nodes must have identical centrality
    CHECK_THAT(centrality(0), Catch::Matchers::WithinAbs(centrality(5), 1e-9));
    CHECK_THAT(centrality(1), Catch::Matchers::WithinAbs(centrality(4), 1e-9));
    CHECK_THAT(centrality(2), Catch::Matchers::WithinAbs(centrality(3), 1e-9));
  }
}

struct RingGraphResistanceFixture
{
  const size_t N = 8;
  const pt::ResistanceDistanceAnalysis rda =
    pt::ResistanceDistanceAnalysis::createRing(N);
  virtual ~RingGraphResistanceFixture() = default;
};

TEST_CASE_PERSISTENT_FIXTURE(RingGraphResistanceFixture,
                             "ResistanceDistanceAnalysis ring graph properties",
                             "[topo][ResistanceDistanceAnalysis]")
{
  SECTION("Basic graph properties")
  {
    CHECK(rda.getNrOfNodes() == N);
    CHECK(rda.getNrOfEdges() == N);
    CHECK(rda.isConnected());
  }

  SECTION("Effective resistance matches parallel path formula d*(N-d)/N")
  {
    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < N; ++j) {
        size_t diff = (i > j) ? (i - j) : (j - i);
        size_t d = std::min(diff, N - diff);
        double expected =
          static_cast<double>(d * (N - d)) / static_cast<double>(N);
        CHECK_THAT(rda.computeEffectiveResistance(i, j),
                   Catch::Matchers::WithinAbs(expected, 1e-9));
      }
    }
  }

  SECTION("Kirchhoff index matches analytical formula (N^3 - N) / 12")
  {
    double expectedK = static_cast<double>(N * N * N - N) / 12.0;
    CHECK_THAT(rda.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
    CHECK_THAT(rda.computeKirchhoffIndexSpectral(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
  }

  SECTION("All nodes have identical resistance centrality due to symmetry")
  {
    Eigen::VectorXd centrality = rda.computeResistanceCentrality();
    for (size_t i = 1; i < N; ++i) {
      CHECK_THAT(centrality(static_cast<Eigen::Index>(i)),
                 Catch::Matchers::WithinAbs(centrality(0), 1e-9));
    }
  }
}

struct CompleteGraphResistanceFixture
{
  const size_t N = 5;
  const pt::ResistanceDistanceAnalysis rda =
    pt::ResistanceDistanceAnalysis::createComplete(N);
  virtual ~CompleteGraphResistanceFixture() = default;
};

TEST_CASE_PERSISTENT_FIXTURE(CompleteGraphResistanceFixture,
                             "ResistanceDistanceAnalysis complete graph K_N",
                             "[topo][ResistanceDistanceAnalysis]")
{
  SECTION("Basic graph properties")
  {
    CHECK(rda.getNrOfNodes() == N);
    CHECK(rda.getNrOfEdges() == (N * (N - 1)) / 2);
  }

  SECTION("Pairwise effective resistance is 2 / N for all distinct pairs")
  {
    double expectedR = 2.0 / static_cast<double>(N);
    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < N; ++j) {
        double expected = (i == j) ? 0.0 : expectedR;
        CHECK_THAT(rda.computeEffectiveResistance(i, j),
                   Catch::Matchers::WithinAbs(expected, 1e-9));
      }
    }
  }

  SECTION("Kirchhoff index is N - 1")
  {
    double expectedK = static_cast<double>(N - 1);
    CHECK_THAT(rda.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
    CHECK_THAT(rda.computeKirchhoffIndexSpectral(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
  }
}

struct StarGraphResistanceFixture
{
  const size_t numArms = 4;
  const pt::ResistanceDistanceAnalysis rda =
    pt::ResistanceDistanceAnalysis::createStar(numArms, 1);
  const size_t N = 1 + numArms; // Center node 0 + 4 leaves
  virtual ~StarGraphResistanceFixture() = default;
};

TEST_CASE_PERSISTENT_FIXTURE(StarGraphResistanceFixture,
                             "ResistanceDistanceAnalysis star graph properties",
                             "[topo][ResistanceDistanceAnalysis]")
{
  SECTION("Basic graph properties")
  {
    CHECK(rda.getNrOfNodes() == N);
  }

  SECTION("Center-to-leaf resistance is 1, leaf-to-leaf is 2")
  {
    for (size_t leaf = 1; leaf < N; ++leaf) {
      CHECK_THAT(rda.computeEffectiveResistance(0, leaf),
                 Catch::Matchers::WithinAbs(1.0, 1e-9));
    }
    for (size_t l1 = 1; l1 < N; ++l1) {
      for (size_t l2 = l1 + 1; l2 < N; ++l2) {
        CHECK_THAT(rda.computeEffectiveResistance(l1, l2),
                   Catch::Matchers::WithinAbs(2.0, 1e-9));
      }
    }
  }

  SECTION("Kirchhoff index matches (N - 1)^2")
  {
    double expectedK = static_cast<double>((N - 1) * (N - 1));
    CHECK_THAT(rda.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(expectedK, 1e-8));
  }

  SECTION("Center has strictly higher centrality than leaves")
  {
    Eigen::VectorXd centrality = rda.computeResistanceCentrality();
    for (size_t leaf = 1; leaf < N; ++leaf) {
      CHECK(centrality(0) > centrality(static_cast<Eigen::Index>(leaf)));
    }
  }
}

TEST_CASE("ResistanceDistanceAnalysis weighted edges and parallel springs",
          "[topo][ResistanceDistanceAnalysis]")
{
  // Graph with two parallel edges between 0 and 1 with weights 1.0 and 3.0
  // Equivalent resistance = 1 / (1 + 3) = 0.25
  std::vector<size_t> from = { 0, 0 };
  std::vector<size_t> to = { 1, 1 };
  std::vector<double> weights = { 1.0, 3.0 };

  pt::ResistanceDistanceAnalysis rda(from, to, weights, 2);
  CHECK_THAT(rda.computeEffectiveResistance(0, 1),
             Catch::Matchers::WithinAbs(0.25, 1e-9));
}

struct DisconnectedGraphResistanceFixture
{
  // Two disconnected components: (0-1) and (2-3-4)
  const std::vector<size_t> from = { 0, 2, 3 };
  const std::vector<size_t> to = { 1, 3, 4 };
  const pt::ResistanceDistanceAnalysis rda =
    pt::ResistanceDistanceAnalysis(from, to, {}, 5);
  virtual ~DisconnectedGraphResistanceFixture() = default;
};

TEST_CASE_PERSISTENT_FIXTURE(
  DisconnectedGraphResistanceFixture,
  "ResistanceDistanceAnalysis disconnected graph handling",
  "[topo][ResistanceDistanceAnalysis]")
{
  SECTION("Basic graph properties")
  {
    CHECK_FALSE(rda.isConnected());
    CHECK(rda.getNrOfConnectedComponents() == 2);
  }

  SECTION("Intra-component pairs have correct finite resistance")
  {
    CHECK_THAT(rda.computeEffectiveResistance(0, 1),
               Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(rda.computeEffectiveResistance(2, 4),
               Catch::Matchers::WithinAbs(2.0, 1e-9));
  }

  SECTION("Cross-component pairs have infinite resistance")
  {
    CHECK(std::isinf(rda.computeEffectiveResistance(0, 2)));
    CHECK(std::isinf(rda.computeEffectiveResistance(1, 4)));
    CHECK(std::isinf(rda.computeKirchhoffIndex()));
  }

  SECTION("Batched solve handles mixed finite and infinite queries")
  {
    std::vector<std::pair<size_t, size_t>> pairs = {
      { 0, 1 }, { 0, 3 }, { 2, 3 }, { 1, 2 }
    };
    Eigen::VectorXd res = rda.computeEffectiveResistanceBatched(pairs);

    CHECK_THAT(res(0), Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK(std::isinf(res(1)));
    CHECK_THAT(res(2), Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK(std::isinf(res(3)));
  }

  SECTION("Total resistance per node is infinite and centrality is zero")
  {
    Eigen::VectorXd tot = rda.computeTotalResistancePerNode();
    Eigen::VectorXd centrality = rda.computeResistanceCentrality();
    for (Eigen::Index i = 0; i < tot.size(); ++i) {
      CHECK(std::isinf(tot(i)));
      CHECK_THAT(centrality(i), Catch::Matchers::WithinAbs(0.0, 1e-12));
    }
  }
}

TEST_CASE("ResistanceDistanceAnalysis and RouseBrownianSimulator edge cases "
          "and input validation",
          "[topo][sim][ResistanceDistanceAnalysis][RouseBrownianSimulator]")
{
  SECTION("Self-loops are ignored in edge count and Laplacian assembly")
  {
    std::vector<size_t> from = { 0, 1, 1, 2 };
    std::vector<size_t> to = { 1, 1, 2, 2 };
    pt::ResistanceDistanceAnalysis rda(from, to, {}, 3);
    CHECK(rda.getNrOfNodes() == 3);
    CHECK(rda.getNrOfEdges() == 2);
    CHECK_THAT(rda.computeEffectiveResistance(0, 2),
               Catch::Matchers::WithinAbs(2.0, 1e-9));
  }

  SECTION("Empty graph is rejected in both classes")
  {
    CHECK_THROWS_AS(pt::ResistanceDistanceAnalysis({}, {}, {}, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(ps::RouseBrownianSimulator({}, {}, 1.0, 1.0, 1.0, 0.01, 0),
                    std::invalid_argument);
  }

  SECTION("Asymmetric and negative-diagonal Laplacians are rejected")
  {
    const std::tuple<double, double, double, double> entries =
      GENERATE(table<double, double, double, double>(
        { { 1.0, -1.0, 0.0, 1.0 }, { -1.0, 0.0, 0.0, 1.0 } }));

    Eigen::SparseMatrix<double> badL(2, 2);
    if (std::get<0>(entries) != 0.0) {
      badL.insert(0, 0) = std::get<0>(entries);
    }
    if (std::get<1>(entries) != 0.0) {
      badL.insert(0, 1) = std::get<1>(entries);
    }
    if (std::get<2>(entries) != 0.0) {
      badL.insert(1, 0) = std::get<2>(entries);
    }
    if (std::get<3>(entries) != 0.0) {
      badL.insert(1, 1) = std::get<3>(entries);
    }
    badL.makeCompressed();

    CHECK_THROWS_AS(pt::ResistanceDistanceAnalysis(badL),
                    std::invalid_argument);
    CHECK_THROWS_AS(ps::RouseBrownianSimulator(badL), std::invalid_argument);
  }
}

struct MoorePenrosePseudoInverseFixture
{
  const size_t N = 5;
  const pt::ResistanceDistanceAnalysis rda =
    pt::ResistanceDistanceAnalysis::createLinearChain(N);
  const Eigen::MatrixXd Lplus = rda.computeMoorePenrosePseudoInverse();
  const Eigen::MatrixXd L = Eigen::MatrixXd(rda.getLaplacian());
  virtual ~MoorePenrosePseudoInverseFixture() = default;
};

TEST_CASE_PERSISTENT_FIXTURE(
  MoorePenrosePseudoInverseFixture,
  "ResistanceDistanceAnalysis Moore-Penrose pseudo-inverse properties",
  "[topo][ResistanceDistanceAnalysis]")
{

  SECTION("Pseudo-inverse projects out the all-ones null mode: L^+ * 1 = 0")
  {
    Eigen::VectorXd ones = Eigen::VectorXd::Ones(N);
    Eigen::VectorXd Lplus_ones = Lplus * ones;
    CHECK_THAT(Lplus_ones.norm(), Catch::Matchers::WithinAbs(0.0, 1e-10));
  }

  SECTION("First Moore-Penrose condition: L * L^+ * L = L")
  {
    Eigen::MatrixXd cond1 = L * Lplus * L;
    CHECK((cond1 - L).norm() < 1e-9);
  }

  SECTION("Second Moore-Penrose condition: L^+ * L * L^+ = L^+")
  {
    Eigen::MatrixXd cond2 = Lplus * L * Lplus;
    CHECK((cond2 - Lplus).norm() < 1e-9);
  }

  SECTION("Resistance distance equals L^+_ii + L^+_jj - 2 * L^+_ij")
  {
    for (size_t i = 0; i < N; ++i) {
      for (size_t j = 0; j < N; ++j) {
        double expected =
          Lplus(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(i)) +
          Lplus(static_cast<Eigen::Index>(j), static_cast<Eigen::Index>(j)) -
          2.0 *
            Lplus(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
        CHECK_THAT(rda.computeEffectiveResistance(i, j),
                   Catch::Matchers::WithinAbs(expected, 1e-9));
      }
    }
  }

  SECTION("Kirchhoff index equals N * Tr(L^+)")
  {
    double traceK = static_cast<double>(N) * Lplus.trace();
    CHECK_THAT(rda.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(traceK, 1e-9));
  }
}

// ============================================================================
// PART 2: Polymer Brownian & Rouse Dynamics Tests
// ============================================================================

TEST_CASE("RouseBrownianSimulator deterministic relaxation",
          "[sim][RouseBrownianSimulator]")
{
  const size_t N = 8;
  double gamma = 2.0;
  double k = 1.5;
  double T = 0.0; // Deterministic (no thermal noise)
  double dt = 0.05;

  ps::RouseBrownianSimulator sim =
    ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);
  sim.initializeLinearPositions(
    1.0, pylimer_tools::entities::Axis::X); // Along x-axis: [0, 1, 2, ..., N-1]

  Eigen::Vector3d initialCM = sim.getCenterOfMass();
  double initialEnergy = sim.getPotentialEnergy();
  CHECK(initialEnergy > 0.0);

  SECTION("Center of mass remains invariant during deterministic relaxation")
  {
    sim.stepDeterministic(50);
    Eigen::Vector3d curCM = sim.getCenterOfMass();
    CHECK_THAT((curCM - initialCM).norm(),
               Catch::Matchers::WithinAbs(0.0, 1e-12));
  }

  SECTION("Potential energy decreases monotonically during relaxation")
  {
    double prevEnergy = initialEnergy;
    for (size_t s = 0; s < 20; ++s) {
      sim.stepDeterministic(1);
      double curEnergy = sim.getPotentialEnergy();
      CHECK(curEnergy <= prevEnergy + 1e-14);
      prevEnergy = curEnergy;
    }
  }

  SECTION("Normal mode relaxation rate matches exact theoretical eigenvalue")
  {
    // Find non-zero eigenvector of Laplacian L
    Eigen::MatrixXd denseL = Eigen::MatrixXd(sim.getLaplacian());
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(denseL);
    Eigen::VectorXd eigvals = es.eigenvalues();
    Eigen::MatrixXd eigvecs = es.eigenvectors();

    // Mode p = 1 (first non-zero mode)
    int modeIdx = 1;
    double lambda1 = eigvals(modeIdx);
    REQUIRE(lambda1 > 1e-6);

    Eigen::VectorXd mode1 = eigvecs.col(modeIdx);
    Eigen::MatrixXd pos = Eigen::MatrixXd::Zero(N, 3);
    pos.col(0) = mode1;
    sim.setPositions(pos);

    // After 1 step: r_{t+dt} = (1 + dt * (k / gamma) * lambda1)^{-1} * r_t
    double theoreticalDecayFactor = 1.0 / (1.0 + dt * (k / gamma) * lambda1);
    sim.stepDeterministic(1);

    Eigen::MatrixXd relaxedPos = sim.getPositions();
    double observedDecayFactor = relaxedPos.col(0).norm() / mode1.norm();

    CHECK_THAT(observedDecayFactor,
               Catch::Matchers::WithinAbs(theoreticalDecayFactor, 1e-10));
  }

  SECTION(
    "Direct LDLT, Direct LLT, and Conjugate Gradient yield identical steps")
  {
    const std::tuple<ps::RouseSolverType, double> solverCfg =
      GENERATE(table<ps::RouseSolverType, double>(
        { { ps::RouseSolverType::DIRECT_LLT, 1e-12 },
          { ps::RouseSolverType::CONJUGATE_GRADIENT, 1e-5 } }));
    const ps::RouseSolverType solverType = std::get<0>(solverCfg);
    const double tol = std::get<1>(solverCfg);
    CAPTURE(solverType, tol);

    ps::RouseBrownianSimulator simLDLT =
      ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);
    ps::RouseBrownianSimulator simOther =
      ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);

    simLDLT.setSolverType(ps::RouseSolverType::DIRECT_LDLT);
    simOther.setSolverType(solverType);

    simLDLT.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    simOther.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);

    simLDLT.stepDeterministic(10);
    simOther.stepDeterministic(10);

    CHECK((simLDLT.getPositions() - simOther.getPositions()).norm() < tol);
  }
}

TEST_CASE("RouseBrownianSimulator center-of-mass diffusion",
          "[sim][RouseBrownianSimulator]")
{
  const size_t N = 10;
  double gamma = 1.0;
  double k = 2.0;
  double T = 1.0;
  double dt = 0.01;

  ps::RouseBrownianSimulator sim =
    ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);
  sim.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
  sim.setSeed(12345);

  size_t totalSteps = 500;
  size_t sampleInterval = 10;
  ps::RouseSimulationResult result = sim.run(totalSteps, sampleInterval, true);

  REQUIRE(result.times.size() ==
          static_cast<Eigen::Index>(totalSteps / sampleInterval + 1));
  REQUIRE(result.msdCenterOfMass.size() == result.times.size());

  SECTION("Center of mass MSD increases with time")
  {
    CHECK(result.msdCenterOfMass(result.times.size() - 1) >
          result.msdCenterOfMass(0));
  }

  SECTION(
    "Post-processing computeMSD and computeCenterOfMassMSD match trajectory")
  {
    Eigen::VectorXd msd =
      ps::RouseBrownianSimulator::computeMSD(result.trajectory, false);
    Eigen::VectorXd cmMsd = ps::RouseBrownianSimulator::computeCenterOfMassMSD(
      result.trajectory, false);

    CHECK_THAT(msd(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(cmMsd(0), Catch::Matchers::WithinAbs(0.0, 1e-12));

    for (int i = 0; i < result.times.size(); ++i) {
      CHECK_THAT(msd(i), Catch::Matchers::WithinAbs(result.msd(i), 1e-10));
      CHECK_THAT(cmMsd(i),
                 Catch::Matchers::WithinAbs(result.msdCenterOfMass(i), 1e-10));
    }
  }

  SECTION("Time-averaged end-to-end autocorrelation decays from 1.0")
  {
    Eigen::VectorXd corr =
      ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
        result.trajectory, 0, N - 1, true);
    CHECK_THAT(corr(0), Catch::Matchers::WithinAbs(1.0, 1e-10));
  }
}

TEST_CASE("RouseBrownianSimulator external force drift",
          "[sim][RouseBrownianSimulator]")
{
  const size_t N = 5;
  double gamma = 2.0;
  double k = 1.0;
  double T = 0.0; // Deterministic
  double dt = 0.02;

  ps::RouseBrownianSimulator sim =
    ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);
  sim.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);

  // Apply a constant force along the x-axis on node 0: F = (10, 0, 0)
  Eigen::MatrixXd forces = Eigen::MatrixXd::Zero(N, 3);
  forces(0, 0) = 10.0;

  Eigen::Vector3d initialCM = sim.getCenterOfMass();
  size_t steps = 100;
  sim.stepDeterministicWithExternalForces(forces, steps);

  // Theoretical center of mass drift:
  // Total external force = 10.0. Total friction = N * gamma = 5 * 2 = 10.
  // Terminal drift velocity v_CM = F_tot / (N * gamma) = 10.0 / 10.0 = 1.0
  // Displacement in time t = steps * dt = 100 * 0.02 = 2.0 is Delta x = 2.0
  // * 1.0 = 2.0
  double totalTime = static_cast<double>(steps) * dt;
  double expectedDisplacement =
    (10.0 / (static_cast<double>(N) * gamma)) * totalTime;

  Eigen::Vector3d finalCM = sim.getCenterOfMass();
  double observedDisplacement = finalCM(0) - initialCM(0);

  CHECK_THAT(observedDisplacement,
             Catch::Matchers::WithinAbs(expectedDisplacement, 1e-8));
  // y and z should remain 0
  CHECK_THAT(finalCM(1) - initialCM(1), Catch::Matchers::WithinAbs(0.0, 1e-12));
  CHECK_THAT(finalCM(2) - initialCM(2), Catch::Matchers::WithinAbs(0.0, 1e-12));
}

TEST_CASE("RouseBrownianSimulator coordinates and parameter manipulation",
          "[sim][RouseBrownianSimulator]")
{
  const size_t N = 4;
  ps::RouseBrownianSimulator sim =
    ps::RouseBrownianSimulator::createLinearChain(N);

  SECTION("Flattened position conversion: interleaved vs non-interleaved")
  {
    Eigen::MatrixXd pos(N, 3);
    pos << 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0;

    sim.setPositions(pos);

    const bool interleaved = GENERATE(true, false);
    CAPTURE(interleaved);

    const Eigen::VectorXd flat = sim.getPositionsFlattened(interleaved);
    REQUIRE(flat.size() == 12);
    if (interleaved) {
      CHECK(flat(0) == 1.0);
      CHECK(flat(1) == 2.0);
      CHECK(flat(2) == 3.0);
      CHECK(flat(11) == 12.0);
    } else {
      CHECK(flat(0) == 1.0);
      CHECK(flat(4) == 2.0);
      CHECK(flat(8) == 3.0);
    }

    // Reconstruct via setPositionsFlattened
    sim.initializeLinearPositions();
    sim.setPositionsFlattened(flat, interleaved);
    CHECK((sim.getPositions() - pos).norm() < 1e-12);
  }

  SECTION("Dynamic parameter updates and validation")
  {
    CHECK_THROWS_AS(sim.setGamma(-1.0), std::invalid_argument);
    CHECK_THROWS_AS(sim.setK(0.0), std::invalid_argument);
    CHECK_THROWS_AS(sim.setDt(-0.1), std::invalid_argument);
    CHECK_THROWS_AS(sim.setTemperature(-1.0), std::invalid_argument);

    sim.setParameters(3.0, 4.0, 2.5, 0.05);
    CHECK(sim.getGamma() == 3.0);
    CHECK(sim.getK() == 4.0);
    CHECK(sim.getTemperature() == 2.5);
    CHECK(sim.getDt() == 0.05);

    // Diffusion coefficient D = kB * T / gamma = 1.0 * 2.5 / 3.0
    CHECK_THAT(sim.getDiffusionCoefficient(),
               Catch::Matchers::WithinAbs(2.5 / 3.0, 1e-10));
  }

  SECTION("Radius of gyration and end-to-end calculations")
  {
    sim.initializeLinearPositions(
      1.0, pylimer_tools::entities::Axis::X); // Beads at x = 0, 1, 2, 3
    CHECK_THAT(sim.getEndToEndDistance(0, 3),
               Catch::Matchers::WithinAbs(3.0, 1e-10));

    // CM is at (1.5, 0, 0)
    // Displacements from CM: -1.5, -0.5, 0.5, 1.5
    // Sum of squares = 2.25 + 0.25 + 0.25 + 2.25 = 5.0
    // Rg = sqrt(5.0 / 4) = sqrt(1.25)
    double expectedRg = std::sqrt(1.25);
    CHECK_THAT(sim.getRadiusOfGyration(),
               Catch::Matchers::WithinAbs(expectedRg, 1e-10));
  }
}

TEST_CASE("ResistanceDistanceAnalysis chunked solves for All-Pairs & "
          "Pseudo-Inverse",
          "[ResistanceDistanceAnalysis][topo]")
{
  const size_t N = 300;
  std::vector<size_t> from, to;
  std::vector<double> weights;
  for (size_t i = 0; i < N - 1; ++i) {
    from.push_back(i);
    to.push_back(i + 1);
    weights.push_back(1.0);
  }
  from.push_back(N - 1);
  to.push_back(0);
  weights.push_back(1.0);

  // Cross-links
  for (size_t i = 0; i < N / 4; ++i) {
    from.push_back(i * 3);
    to.push_back((i * 3 + N / 2) % N);
    weights.push_back(0.5);
  }

  pt::ResistanceDistanceAnalysis rda(from, to, weights, N);

  SECTION(
    "Chunked solves produce numerically identical results across chunk sizes")
  {
    const Eigen::MatrixXd R_chunk1 = rda.computeAllPairsEffectiveResistance(1);
    const size_t chunkSize =
      GENERATE(size_t{ 2 }, size_t{ 32 }, size_t{ 64 }, size_t{ 128 });
    CAPTURE(chunkSize);
    const Eigen::MatrixXd R_chunk =
      rda.computeAllPairsEffectiveResistance(chunkSize);
    CHECK((R_chunk1 - R_chunk).cwiseAbs().maxCoeff() < 1e-12);

    const Eigen::MatrixXd P_chunk1 = rda.computeMoorePenrosePseudoInverse(1);
    const Eigen::MatrixXd P_chunk =
      rda.computeMoorePenrosePseudoInverse(chunkSize);
    CHECK((P_chunk1 - P_chunk).cwiseAbs().maxCoeff() < 1e-12);
  }
}

TEST_CASE("ResistanceDistanceAnalysis and RouseBrownianSimulator Universe, "
          "fromMatrix, and validation extensions",
          "[topo][sim][ResistanceDistanceAnalysis][RouseBrownianSimulator]")
{
  SECTION("Construction from Universe and fromMatrix")
  {
    pylimer_tools::entities::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2, 3, 4 },
               { 1, 1, 1, 1 },
               { 0.0, 1.5, 3.0, 4.5 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0.0, 0.0, 0.0, 0.0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 },
               { 0, 0, 0, 0 });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 4 });

    pt::ResistanceDistanceAnalysis rdaU(u);
    pt::ResistanceDistanceAnalysis rdaFromU =
      pt::ResistanceDistanceAnalysis::fromUniverse(u);
    CHECK(rdaU.getNrOfNodes() == 4);
    CHECK(rdaU.getNrOfEdges() == 3);
    CHECK_THAT(rdaU.computeEffectiveResistance(0, 3),
               Catch::Matchers::WithinAbs(3.0, 1e-9));
    CHECK_THAT(rdaFromU.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(10.0, 1e-8));

    pt::ResistanceDistanceAnalysis rdaFromM =
      pt::ResistanceDistanceAnalysis::fromMatrix(rdaU.getLaplacian());
    CHECK_THAT(rdaFromM.computeEffectiveResistance(0, 3),
               Catch::Matchers::WithinAbs(3.0, 1e-9));

    ps::RouseBrownianSimulator simU(u, 1.0, 2.0, 0.5, 0.01);
    ps::RouseBrownianSimulator simFromU =
      ps::RouseBrownianSimulator::fromUniverse(u, 1.0, 2.0, 0.5, 0.01);
    CHECK(simU.getNrOfNodes() == 4);
    CHECK_THAT(simU.getEndToEndDistance(),
               Catch::Matchers::WithinAbs(4.5, 1e-12));
    CHECK((simU.getPositions() - simFromU.getPositions()).norm() < 1e-12);

    ps::RouseBrownianSimulator simFromM =
      ps::RouseBrownianSimulator::fromMatrix(simU.getLaplacian(), 1.0, 2.0);
    CHECK(simFromM.getNrOfNodes() == 4);
  }

  SECTION("Reject positive off-diagonals and non-zero row/column sums")
  {
    const std::tuple<double, double, double, double> entries =
      GENERATE(table<double, double, double, double>(
        { { 0.0, 1.0, 1.0, 0.0 }, { 2.0, -1.0, -1.0, 2.0 } }));

    Eigen::SparseMatrix<double> badL(2, 2);
    if (std::get<0>(entries) != 0.0) {
      badL.insert(0, 0) = std::get<0>(entries);
    }
    if (std::get<1>(entries) != 0.0) {
      badL.insert(0, 1) = std::get<1>(entries);
    }
    if (std::get<2>(entries) != 0.0) {
      badL.insert(1, 0) = std::get<2>(entries);
    }
    if (std::get<3>(entries) != 0.0) {
      badL.insert(1, 1) = std::get<3>(entries);
    }
    badL.makeCompressed();

    CHECK_THROWS_AS(pt::ResistanceDistanceAnalysis(badL),
                    std::invalid_argument);
    CHECK_THROWS_AS(ps::RouseBrownianSimulator(badL), std::invalid_argument);
  }

  SECTION("Explicit sparse zeros are not counted as edges")
  {
    Eigen::SparseMatrix<double> sparseWithZeros(3, 3);
    sparseWithZeros.insert(0, 0) = 1.0;
    sparseWithZeros.insert(0, 1) = -1.0;
    sparseWithZeros.insert(1, 0) = -1.0;
    sparseWithZeros.insert(1, 1) = 1.0;
    sparseWithZeros.insert(1, 2) = 0.0;
    sparseWithZeros.insert(2, 1) = 0.0;
    sparseWithZeros.insert(2, 2) = 0.0;
    sparseWithZeros.makeCompressed();

    pt::ResistanceDistanceAnalysis rda(sparseWithZeros);
    CHECK(rda.getNrOfNodes() == 3);
    CHECK(rda.getNrOfEdges() == 1);
    CHECK_FALSE(rda.isConnected());
    CHECK_THAT(rda.computeEffectiveResistance(0, 1),
               Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK(std::isinf(rda.computeEffectiveResistance(0, 2)));
  }

  SECTION("Disconnected Moore-Penrose pseudo-inverse properties")
  {
    std::vector<size_t> from = { 0, 1, 3, 4 };
    std::vector<size_t> to = { 1, 2, 4, 3 };
    pt::ResistanceDistanceAnalysis rda(from, to, {}, 6);
    Eigen::MatrixXd Lplus = rda.computeMoorePenrosePseudoInverse(2);
    Eigen::MatrixXd L = Eigen::MatrixXd(rda.getLaplacian());

    CHECK((L * Lplus * L - L).norm() < 1e-9);
    CHECK((Lplus * L * Lplus - Lplus).norm() < 1e-9);
    CHECK((Lplus * Eigen::VectorXd::Ones(6)).norm() < 1e-10);
    CHECK_THAT(Lplus(0, 0) + Lplus(2, 2) - 2.0 * Lplus(0, 2),
               Catch::Matchers::WithinAbs(2.0, 1e-9));
    CHECK_THAT(Lplus(5, 5), Catch::Matchers::WithinAbs(0.0, 1e-12));
  }

  SECTION("Total resistance per node matches row sums across chunk sizes")
  {
    const pt::ResistanceDistanceAnalysis rda =
      pt::ResistanceDistanceAnalysis::createLinearChain(20);
    const Eigen::MatrixXd allR = rda.computeAllPairsEffectiveResistance(5);
    const Eigen::VectorXd expectedRowSums = allR.rowwise().sum();
    const size_t chunkSize = GENERATE(size_t{ 1 }, size_t{ 7 });
    CAPTURE(chunkSize);
    const Eigen::VectorXd tot = rda.computeTotalResistancePerNode(chunkSize);
    CHECK((tot - expectedRowSums).cwiseAbs().maxCoeff() < 1e-9);
  }

  SECTION("RouseBrownianSimulator createComplete, weighted springs, and "
          "trajectory validation")
  {
    ps::RouseBrownianSimulator simComplete =
      ps::RouseBrownianSimulator::createComplete(4, 1.0, 2.0);
    CHECK(simComplete.getNrOfNodes() == 4);
    simComplete.initializeLinearPositions(1.0,
                                          pylimer_tools::entities::Axis::X);
    // All 6 pairs (0,1),(0,2),(0,3),(1,2),(1,3),(2,3) have dx = 1,2,3,1,2,1
    // sum dx^2 = 1 + 4 + 9 + 1 + 4 + 1 = 20 -> U = 0.5 * 2.0 * 20 = 20.0
    CHECK_THAT(simComplete.getPotentialEnergy(),
               Catch::Matchers::WithinAbs(20.0, 1e-10));

    const double w = GENERATE(take(4, random(0.1, 10.0)));
    CAPTURE(w);
    ps::RouseBrownianSimulator simWeighted(
      { 0 }, { 1 }, 1.0, 1.0, 0.0, 0.01, 2, { w });
    simWeighted.initializeLinearPositions(2.0,
                                          pylimer_tools::entities::Axis::X);
    // U = 0.5 * k * w * r^2 = 0.5 * 1.0 * w * 4.0 = 2.0 * w
    CHECK_THAT(simWeighted.getPotentialEnergy(),
               Catch::Matchers::WithinAbs(2.0 * w, 1e-10));

    std::vector<Eigen::MatrixXd> emptyTraj;
    CHECK_THROWS_AS(ps::RouseBrownianSimulator::computeMSD(emptyTraj),
                    std::invalid_argument);
    std::vector<Eigen::MatrixXd> badCols = { Eigen::MatrixXd::Zero(3, 2) };
    CHECK_THROWS_AS(ps::RouseBrownianSimulator::computeCenterOfMassMSD(badCols),
                    std::invalid_argument);
    std::vector<Eigen::MatrixXd> mismatchedFrames = {
      Eigen::MatrixXd::Zero(3, 3), Eigen::MatrixXd::Zero(4, 3)
    };
    CHECK_THROWS_AS(ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
                      mismatchedFrames),
                    std::invalid_argument);
  }

  SECTION("Disconnected graph commute times use per-component edge weights")
  {
    // Component 1: 3-node chain (0-1-2) with weight 1.0 -> M_1 = 2.0, 2*M_1 = 4
    // Component 2: 2-node edge (3-4) with weight 5.0 -> M_2 = 5.0, 2*M_2 = 10
    const std::vector<size_t> from = { 0, 1, 3 };
    const std::vector<size_t> to = { 1, 2, 4 };
    const std::vector<double> weights = { 1.0, 1.0, 5.0 };
    const pt::ResistanceDistanceAnalysis rda(from, to, weights, 5);

    REQUIRE_FALSE(rda.isConnected());
    REQUIRE(rda.getNrOfConnectedComponents() == 2);

    // Per-component commute times: C_ij = 2 * M_C * R_ij
    CHECK_THAT(rda.computeCommuteTime(0, 1),
               Catch::Matchers::WithinAbs(4.0, 1e-9));
    CHECK_THAT(rda.computeCommuteTime(0, 2),
               Catch::Matchers::WithinAbs(8.0, 1e-9));
    CHECK_THAT(rda.computeCommuteTime(1, 2),
               Catch::Matchers::WithinAbs(4.0, 1e-9));
    // R_34 = 1 / 5 = 0.2 -> C_34 = 2 * 5 * 0.2 = 2.0
    CHECK_THAT(rda.computeCommuteTime(3, 4),
               Catch::Matchers::WithinAbs(2.0, 1e-9));
    CHECK_THAT(rda.computeCommuteTime(0, 0),
               Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK(std::isinf(rda.computeCommuteTime(0, 3)));

    const Eigen::MatrixXd allC = rda.computeAllPairsCommuteTime(2);
    REQUIRE(allC.rows() == 5);
    REQUIRE(allC.cols() == 5);
    CHECK_THAT(allC(0, 1), Catch::Matchers::WithinAbs(4.0, 1e-9));
    CHECK_THAT(allC(0, 2), Catch::Matchers::WithinAbs(8.0, 1e-9));
    CHECK_THAT(allC(1, 2), Catch::Matchers::WithinAbs(4.0, 1e-9));
    CHECK_THAT(allC(3, 4), Catch::Matchers::WithinAbs(2.0, 1e-9));
    CHECK_THAT(allC(4, 3), Catch::Matchers::WithinAbs(2.0, 1e-9));
    CHECK(std::isinf(allC(0, 3)));
    CHECK(std::isinf(allC(2, 4)));
  }

  SECTION("Small-weight Laplacian preserves connectivity and resistance scale")
  {
    const double w = GENERATE(1e-15, 1e-10, 1e-5, 1.0, 1e5);
    CAPTURE(w);
    const double invW = 1.0 / w;
    const std::vector<size_t> from = { 0, 1, 2 };
    const std::vector<size_t> to = { 1, 2, 3 };
    const std::vector<double> weights = { w, w, w };
    const pt::ResistanceDistanceAnalysis rda(from, to, weights, 4);

    CHECK(rda.getNrOfNodes() == 4);
    CHECK(rda.getNrOfEdges() == 3);
    CHECK(rda.isConnected());
    CHECK(rda.getNrOfConnectedComponents() == 1);
    CHECK_THAT(rda.computeEffectiveResistance(0, 1),
               Catch::Matchers::WithinRel(invW, 1e-9));
    CHECK_THAT(rda.computeEffectiveResistance(0, 3),
               Catch::Matchers::WithinRel(3.0 * invW, 1e-9));

    const double kirchhoff = rda.computeKirchhoffIndex();
    const double kirchhoffSpectral = rda.computeKirchhoffIndexSpectral();
    CHECK_THAT(kirchhoff, Catch::Matchers::WithinRel(10.0 * invW, 1e-9));
    CHECK_THAT(kirchhoffSpectral, Catch::Matchers::WithinRel(kirchhoff, 1e-9));
  }

  SECTION("Chunk size handling and validation in ResistanceDistanceAnalysis")
  {
    const pt::ResistanceDistanceAnalysis rda =
      pt::ResistanceDistanceAnalysis::createLinearChain(6);
    const std::vector<std::pair<size_t, size_t>> pairs = {
      { 0, 1 }, { 0, 5 }, { 1, 4 }, { 2, 5 }, { 3, 3 }
    };
    const Eigen::VectorXd defaultBatched =
      rda.computeEffectiveResistanceBatched(pairs);
    const Eigen::VectorXd chunkedBatched =
      rda.computeEffectiveResistanceBatched(pairs, 2);
    CHECK((chunkedBatched - defaultBatched).cwiseAbs().maxCoeff() < 1e-9);

    CHECK_THROWS_AS(rda.computeEffectiveResistanceBatched(pairs, 0),
                    std::invalid_argument);
    CHECK_THROWS_AS(rda.computeResistanceCentrality(0), std::invalid_argument);
    CHECK_THROWS_AS(rda.computeAllPairsCommuteTime(0), std::invalid_argument);
  }

  SECTION("RouseBrownianSimulator setSeed is reproducible after odd normal "
          "draws")
  {
    // 3 nodes * 3 dimensions = 9 normal draws per step (odd)
    ps::RouseBrownianSimulator simA =
      ps::RouseBrownianSimulator::createLinearChain(3, 1.0, 1.0, 1.0, 0.01);
    simA.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    simA.setSeed(999);
    simA.step(1);

    simA.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    simA.setSeed(123);

    ps::RouseBrownianSimulator simB =
      ps::RouseBrownianSimulator::createLinearChain(3, 1.0, 1.0, 1.0, 0.01);
    simB.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    simB.setSeed(123);

    simA.step(5);
    simB.step(5);
    CHECK((simA.getPositions() - simB.getPositions()).norm() < 1e-12);
  }

  SECTION("RouseBrownianSimulator rejects non-finite inputs and invalid "
          "weights")
  {
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(3, 1.0, 1.0, 0.0, 0.01);
    const double badVal = GENERATE(std::numeric_limits<double>::quiet_NaN(),
                                   std::numeric_limits<double>::infinity());
    CAPTURE(badVal);

    Eigen::MatrixXd badPos = Eigen::MatrixXd::Zero(3, 3);
    badPos(1, 2) = badVal;
    CHECK_THROWS_AS(sim.setPositions(badPos), std::invalid_argument);

    Eigen::VectorXd badFlat = Eigen::VectorXd::Zero(9);
    badFlat(4) = badVal;
    CHECK_THROWS_AS(sim.setPositionsFlattened(badFlat), std::invalid_argument);

    Eigen::MatrixXd badForces = Eigen::MatrixXd::Zero(3, 3);
    badForces(0, 0) = badVal;
    CHECK_THROWS_AS(sim.stepWithExternalForces(badForces),
                    std::invalid_argument);
    CHECK_THROWS_AS(sim.stepDeterministicWithExternalForces(badForces),
                    std::invalid_argument);

    const std::vector<double> badWeights = GENERATE(values<std::vector<double>>(
      { { -1.0 },
        { 0.0 },
        { std::numeric_limits<double>::quiet_NaN() },
        { 1.0, 2.0 } }));
    CAPTURE(badWeights);
    CHECK_THROWS_AS(ps::RouseBrownianSimulator(
                      { 0 }, { 1 }, 1.0, 1.0, 0.0, 0.01, 2, badWeights),
                    std::invalid_argument);
  }
}

TEST_CASE("RouseBrownianSimulator quantitative fluctuation-dissipation and "
          "equipartition",
          "[sim][RouseBrownianSimulator]")
{
  SECTION("Center-of-mass MSD matches 6 * (D / N) * t across ensemble")
  {
    const size_t N = 10;
    const double gamma = 1.5;
    const double k = 2.0;
    const double T = 1.2;
    const double kB = 1.0;
    const double dt = 0.02;
    const size_t numSteps = 50;
    const size_t numReplicas = 400;

    const double D = (kB * T) / gamma;
    const double t = static_cast<double>(numSteps) * dt;
    const double expectedMsdCM = 6.0 * (D / static_cast<double>(N)) * t;

    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);
    sim.setSeed(2026);

    double sumSqDisp = 0.0;
    for (size_t rep = 0; rep < numReplicas; ++rep) {
      sim.setPositions(Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(N), 3));
      const Eigen::Vector3d cm0 = sim.getCenterOfMass();
      sim.step(numSteps);
      const Eigen::Vector3d cm1 = sim.getCenterOfMass();
      sumSqDisp += (cm1 - cm0).squaredNorm();
    }
    const double observedMsdCM = sumSqDisp / static_cast<double>(numReplicas);
    CHECK_THAT(observedMsdCM, Catch::Matchers::WithinRel(expectedMsdCM, 0.15));
  }

  SECTION("Stationary harmonic potential energy matches equipartition")
  {
    const size_t N = 6;
    const double gamma = 1.0;
    const double k = 1.0;
    const double T = 1.5;
    const double kB = 1.0;
    const double dt = 0.005; // Small dt keeps Backward Euler mode damping < 1%

    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(N, gamma, k, T, dt);
    sim.setSeed(777);

    // Equilibrate
    sim.step(2000);

    const size_t numSamples = 15000;
    double energySum = 0.0;
    for (size_t s = 0; s < numSamples; ++s) {
      sim.step(2);
      energySum += sim.getPotentialEnergy();
    }
    const double meanU = energySum / static_cast<double>(numSamples);
    const double expectedU = 1.5 * static_cast<double>(N - 1) * kB * T;
    CHECK_THAT(meanU, Catch::Matchers::WithinRel(expectedU, 0.08));
  }
}

TEST_CASE("RouseBrownianSimulator topologies, solvers, and observables",
          "[sim][RouseBrownianSimulator]")
{
  SECTION("createRing and createStar topologies and deterministic relaxation")
  {
    CHECK_THROWS_AS(ps::RouseBrownianSimulator::createRing(2),
                    std::invalid_argument);
    CHECK_THROWS_AS(ps::RouseBrownianSimulator::createStar(1, 2),
                    std::invalid_argument);
    CHECK_THROWS_AS(ps::RouseBrownianSimulator::createStar(3, 0),
                    std::invalid_argument);

    ps::RouseBrownianSimulator ring =
      ps::RouseBrownianSimulator::createRing(6, 1.0, 2.0, 0.0, 0.02);
    CHECK(ring.getNrOfNodes() == 6);
    const Eigen::MatrixXd ringL = Eigen::MatrixXd(ring.getLaplacian());
    for (Eigen::Index i = 0; i < 6; ++i) {
      CHECK_THAT(ringL(i, i), Catch::Matchers::WithinAbs(2.0, 1e-12));
      CHECK_THAT(ringL.row(i).sum(), Catch::Matchers::WithinAbs(0.0, 1e-12));
    }
    ring.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::Y);
    const Eigen::Vector3d ringCM0 = ring.getCenterOfMass();
    const double ringU0 = ring.getPotentialEnergy();
    ring.stepDeterministic(20);
    CHECK((ring.getCenterOfMass() - ringCM0).norm() < 1e-12);
    CHECK(ring.getPotentialEnergy() < ringU0);

    ps::RouseBrownianSimulator star =
      ps::RouseBrownianSimulator::createStar(3, 2, 1.0, 1.0, 0.0, 0.02);
    CHECK(star.getNrOfNodes() == 7);
    const Eigen::MatrixXd starL = Eigen::MatrixXd(star.getLaplacian());
    CHECK_THAT(starL(0, 0), Catch::Matchers::WithinAbs(3.0, 1e-12));
    CHECK_THAT(starL(2, 2), Catch::Matchers::WithinAbs(1.0, 1e-12));
    star.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::Z);
    const Eigen::Vector3d starCM0 = star.getCenterOfMass();
    star.stepDeterministic(20);
    CHECK((star.getCenterOfMass() - starCM0).norm() < 1e-12);
  }

  SECTION("getShiftedMatrix reflects parameters immediately without solve")
  {
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(4, 2.0, 3.0, 1.0, 0.04);
    const Eigen::SparseMatrix<double>& L = sim.getLaplacian();
    const Eigen::SparseMatrix<double>& A = sim.getShiftedMatrix();
    const double alpha1 = 0.04 * (3.0 / 2.0);
    Eigen::MatrixXd expectedA1 =
      Eigen::MatrixXd::Identity(4, 4) + alpha1 * Eigen::MatrixXd(L);
    CHECK((Eigen::MatrixXd(A) - expectedA1).norm() < 1e-12);

    sim.setParameters(4.0, 5.0, 1.0, 0.1);
    const double alpha2 = 0.1 * (5.0 / 4.0);
    Eigen::MatrixXd expectedA2 =
      Eigen::MatrixXd::Identity(4, 4) + alpha2 * Eigen::MatrixXd(L);
    CHECK((Eigen::MatrixXd(sim.getShiftedMatrix()) - expectedA2).norm() <
          1e-12);
  }

  SECTION("stepWithExternalForces combines thermal noise and drift")
  {
    const size_t N = 4;
    const double gamma = 2.0;
    const double dt = 0.01;
    ps::RouseBrownianSimulator simStoch =
      ps::RouseBrownianSimulator::createLinearChain(N, gamma, 1.0, 0.5, dt);
    ps::RouseBrownianSimulator simDet =
      ps::RouseBrownianSimulator::createLinearChain(N, gamma, 1.0, 0.5, dt);
    simStoch.setSeed(99);

    Eigen::MatrixXd forces = Eigen::MatrixXd::Zero(4, 3);
    forces(0, 0) = 8.0;
    simStoch.stepWithExternalForces(forces, 50);
    simDet.stepDeterministicWithExternalForces(forces, 50);

    // Stochastic trajectory differs from purely deterministic drift due to
    // thermal noise, while advancing center of mass forward along +x
    CHECK((simStoch.getPositions() - simDet.getPositions()).norm() > 1e-3);
    CHECK(simStoch.getCenterOfMass()(0) > 0.0);
  }

  SECTION("T = 0 stochastic stepping matches deterministic stepping")
  {
    ps::RouseBrownianSimulator simA =
      ps::RouseBrownianSimulator::createLinearChain(5, 1.0, 2.0, 0.0, 0.02);
    ps::RouseBrownianSimulator simB =
      ps::RouseBrownianSimulator::createLinearChain(5, 1.0, 2.0, 0.0, 0.02);
    simA.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    simB.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);

    simA.step(10);
    simB.stepDeterministic(10);
    CHECK((simA.getPositions() - simB.getPositions()).norm() < 1e-12);

    Eigen::MatrixXd forces = Eigen::MatrixXd::Ones(5, 3);
    simA.stepWithExternalForces(forces, 10);
    simB.stepDeterministicWithExternalForces(forces, 10);
    CHECK((simA.getPositions() - simB.getPositions()).norm() < 1e-12);
  }

  SECTION("setKB validation and diffusion coefficient scaling")
  {
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(3, 2.0, 1.0, 4.0, 0.01);
    CHECK_THAT(sim.getKB(), Catch::Matchers::WithinAbs(1.0, 1e-12));
    CHECK_THAT(sim.getDiffusionCoefficient(),
               Catch::Matchers::WithinAbs(2.0, 1e-12));

    const double kb = GENERATE(1.38e-23, take(4, random(1e-25, 10.0)));
    CAPTURE(kb);
    sim.setKB(kb);
    CHECK_THAT(sim.getKB(), Catch::Matchers::WithinRel(kb, 1e-12));
    CHECK_THAT(sim.getDiffusionCoefficient(),
               Catch::Matchers::WithinRel(2.0 * kb, 1e-12));

    const double badKB = GENERATE(0.0,
                                  -1.0,
                                  std::numeric_limits<double>::quiet_NaN(),
                                  std::numeric_limits<double>::infinity());
    CAPTURE(badKB);
    CHECK_THROWS_AS(sim.setKB(badKB), std::invalid_argument);
  }
}

TEST_CASE("RouseBrownianSimulator edge cases, CG config, and move semantics",
          "[sim][RouseBrownianSimulator]")
{
  SECTION("N = 1 single-bead system and disconnected components")
  {
    ps::RouseBrownianSimulator single =
      ps::RouseBrownianSimulator::createLinearChain(1, 2.0, 1.0, 1.0, 0.05);
    CHECK(single.getNrOfNodes() == 1);
    CHECK_THAT(single.getPotentialEnergy(),
               Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(single.getRadiusOfGyration(),
               Catch::Matchers::WithinAbs(0.0, 1e-12));
    single.setPositions(Eigen::MatrixXd::Constant(1, 3, 2.5));
    single.stepDeterministic(5);
    CHECK(
      (single.getPositions() - Eigen::MatrixXd::Constant(1, 3, 2.5)).norm() <
      1e-12);
    const ps::RouseSimulationResult resSingle = single.run(10, 2, true);
    CHECK(resSingle.trajectory.size() == 6);

    // Two disconnected components: (0-1) and (2-3)
    ps::RouseBrownianSimulator disconn(
      { 0, 2 }, { 1, 3 }, 1.0, 2.0, 0.0, 0.05, 4);
    Eigen::MatrixXd pos(4, 3);
    pos << 0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 10.0, 0.0, 0.0, 14.0, 0.0, 0.0;
    disconn.setPositions(pos);
    disconn.stepDeterministic(200);
    const Eigen::MatrixXd relaxed = disconn.getPositions();
    CHECK_THAT(relaxed(0, 0), Catch::Matchers::WithinAbs(1.0, 1e-6));
    CHECK_THAT(relaxed(1, 0), Catch::Matchers::WithinAbs(1.0, 1e-6));
    CHECK_THAT(relaxed(2, 0), Catch::Matchers::WithinAbs(12.0, 1e-6));
    CHECK_THAT(relaxed(3, 0), Catch::Matchers::WithinAbs(12.0, 1e-6));
  }

  SECTION("Universe with non-zero image flags uses unwrapped coordinates")
  {
    pylimer_tools::entities::Universe u(10.0, 10.0, 10.0);
    u.addAtoms({ 1, 2 },
               { 1, 1 },
               { 1.0, 2.0 },
               { 0.0, 0.0 },
               { 0.0, 0.0 },
               { 0, 2 },
               { 0, -1 },
               { 0, 1 });
    u.addBonds({ 1 }, { 2 });

    ps::RouseBrownianSimulator sim(u, 1.0, 1.0, 0.0, 0.01);
    const Eigen::Vector3d rEe = sim.getEndToEndVector(0, 1);
    // Atom 0: (1, 0, 0); Atom 1: (2 + 2*10, 0 - 1*10, 0 + 1*10) = (22, -10, 10)
    CHECK_THAT(rEe(0), Catch::Matchers::WithinAbs(21.0, 1e-12));
    CHECK_THAT(rEe(1), Catch::Matchers::WithinAbs(-10.0, 1e-12));
    CHECK_THAT(rEe(2), Catch::Matchers::WithinAbs(10.0, 1e-12));
  }

  SECTION("Small-scale (< 1e-6) and zero autocorrelation normalization")
  {
    ps::RouseBrownianSimulator simSmall =
      ps::RouseBrownianSimulator::createLinearChain(3, 1.0, 1.0, 0.0, 0.01);
    simSmall.initializeLinearPositions(1e-9, pylimer_tools::entities::Axis::X);
    const ps::RouseSimulationResult resSmall = simSmall.run(10, 2, true);
    CHECK_THAT(resSmall.endToEndCorrelation(0),
               Catch::Matchers::WithinAbs(1.0, 1e-12));

    const bool timeAveraged = GENERATE(false, true);
    CAPTURE(timeAveraged);
    const Eigen::VectorXd ac =
      ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
        resSmall.trajectory, 0, std::nullopt, timeAveraged);
    CHECK_THAT(ac(0), Catch::Matchers::WithinAbs(1.0, 1e-12));

    // Coincident endpoints (|R_ee| == 0) fall back to 0 without NaN
    std::vector<Eigen::MatrixXd> zeroTraj(3, Eigen::MatrixXd::Zero(2, 3));
    const Eigen::VectorXd acZero =
      ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
        zeroTraj, 0, 1, false);
    CHECK_THAT(acZero(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
  }

  SECTION("Time-averaged MSD, CM MSD, and autocorrelation with M > 64 frames")
  {
    // Exact check on small 4-frame trajectory
    std::vector<Eigen::MatrixXd> smallTraj(4, Eigen::MatrixXd::Zero(2, 3));
    smallTraj[1].col(0).setConstant(1.0);
    smallTraj[2].col(0).setConstant(3.0);
    smallTraj[3].col(0).setConstant(6.0);
    const Eigen::VectorXd msdSmall =
      ps::RouseBrownianSimulator::computeMSD(smallTraj, true);
    const Eigen::VectorXd cmMsdSmall =
      ps::RouseBrownianSimulator::computeCenterOfMassMSD(smallTraj, true);
    CHECK_THAT(msdSmall(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(cmMsdSmall(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
    // lag 1 displacements: 1, 2, 3 -> mean sq = (1 + 4 + 9) / 3 = 14 / 3
    CHECK_THAT(msdSmall(1), Catch::Matchers::WithinAbs(14.0 / 3.0, 1e-12));
    CHECK_THAT(cmMsdSmall(1), Catch::Matchers::WithinAbs(14.0 / 3.0, 1e-12));

    // M > 64 frames to exercise OpenMP parallel loops
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(5, 1.0, 1.0, 1.0, 0.01);
    sim.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    sim.setSeed(321);
    const ps::RouseSimulationResult res = sim.run(80, 1, true);
    REQUIRE(res.trajectory.size() == 81);

    const Eigen::VectorXd msdTA =
      ps::RouseBrownianSimulator::computeMSD(res.trajectory, true);
    const Eigen::VectorXd cmMsdTA =
      ps::RouseBrownianSimulator::computeCenterOfMassMSD(res.trajectory, true);
    const Eigen::VectorXd acTA =
      ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
        res.trajectory, 0, 4, true);

    CHECK(msdTA.size() == 81);
    CHECK(cmMsdTA.size() == 81);
    CHECK(acTA.size() == 81);
    CHECK_THAT(msdTA(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(cmMsdTA(0), Catch::Matchers::WithinAbs(0.0, 1e-12));
    CHECK_THAT(acTA(0), Catch::Matchers::WithinAbs(1.0, 1e-12));
    CHECK(cmMsdTA(40) > cmMsdTA(1));
  }

  SECTION("CG tolerance, CG max iterations, and solver switching")
  {
    const size_t N = 20;
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(N, 1.0, 50.0, 0.0, 0.5);
    sim.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    sim.setSolverType(ps::RouseSolverType::CONJUGATE_GRADIENT);

    CHECK_THAT(sim.getCGTolerance(), Catch::Matchers::WithinAbs(1e-10, 1e-15));
    CHECK(sim.getCGMaxIterations() == static_cast<Eigen::Index>(2 * N));

    const double badTol =
      GENERATE(0.0, -1e-5, std::numeric_limits<double>::quiet_NaN());
    CAPTURE(badTol);
    CHECK_THROWS_AS(sim.setCGTolerance(badTol), std::invalid_argument);
    const Eigen::Index badIter =
      GENERATE(Eigen::Index{ 0 }, Eigen::Index{ -1 });
    CAPTURE(badIter);
    CHECK_THROWS_AS(sim.setCGMaxIterations(badIter), std::invalid_argument);

    sim.setCGTolerance(1e-12);
    CHECK_THAT(sim.getCGTolerance(), Catch::Matchers::WithinAbs(1e-12, 1e-16));
    sim.setCGMaxIterations(1);
    CHECK(sim.getCGMaxIterations() == 1);
    CHECK_THROWS_AS(sim.stepDeterministic(1), std::runtime_error);

    sim.setCGMaxIterations(500);
    sim.stepDeterministic(2);
    const Eigen::MatrixXd posAfterCG = sim.getPositions();

    sim.setSolverType(ps::RouseSolverType::DIRECT_LLT);
    sim.stepDeterministic(2);
    sim.setSolverType(ps::RouseSolverType::DIRECT_LDLT);
    sim.stepDeterministic(2);
    sim.setSolverType(ps::RouseSolverType::CONJUGATE_GRADIENT);
    sim.stepDeterministic(2);
    CHECK(posAfterCG.allFinite());
    CHECK(sim.getPositions().allFinite());
  }

  SECTION("run() validates arguments before execution")
  {
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(4);
    CHECK_THROWS_AS(sim.run(10, 0), std::invalid_argument);
    CHECK_THROWS_AS(sim.run(10, 1, false, 4, std::nullopt), std::out_of_range);
    CHECK_THROWS_AS(sim.run(10, 1, false, 0, 4), std::out_of_range);
  }

  SECTION("Move semantics preserve state and allow continued stepping")
  {
    static_assert(std::is_move_constructible_v<ps::RouseBrownianSimulator>);
    static_assert(std::is_move_assignable_v<ps::RouseBrownianSimulator>);
    static_assert(!std::is_copy_constructible_v<ps::RouseBrownianSimulator>);
    static_assert(!std::is_copy_assignable_v<ps::RouseBrownianSimulator>);

    ps::RouseBrownianSimulator ref =
      ps::RouseBrownianSimulator::createLinearChain(6, 1.0, 2.0, 1.0, 0.02);
    ref.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    ref.setSeed(555);
    ref.step(5);

    ps::RouseBrownianSimulator src =
      ps::RouseBrownianSimulator::createLinearChain(6, 1.0, 2.0, 1.0, 0.02);
    src.initializeLinearPositions(1.0, pylimer_tools::entities::Axis::X);
    src.setSeed(555);
    src.step(5);

    ps::RouseBrownianSimulator movedConstructed(std::move(src));
    ref.step(5);
    movedConstructed.step(5);
    CHECK((ref.getPositions() - movedConstructed.getPositions()).norm() <
          1e-12);

    ps::RouseBrownianSimulator movedAssigned =
      ps::RouseBrownianSimulator::createLinearChain(2);
    movedAssigned = std::move(movedConstructed);
    ref.step(5);
    movedAssigned.step(5);
    CHECK((ref.getPositions() - movedAssigned.getPositions()).norm() < 1e-12);
  }
}

namespace {

void
verifyResistanceContractionAndTakahashi(
  const pt::ResistanceDistanceAnalysis& rda,
  const double tol = 1e-9)
{
  const size_t N = rda.getNrOfNodes();
  const Eigen::MatrixXd Rref = rda.computeAllPairsEffectiveResistance();
  REQUIRE(Rref.rows() == static_cast<Eigen::Index>(N));
  REQUIRE(Rref.cols() == static_cast<Eigen::Index>(N));

  std::vector<std::pair<size_t, size_t>> allPairs;
  allPairs.reserve(N * N);
  for (size_t i = 0; i < N; ++i) {
    for (size_t j = 0; j < N; ++j) {
      allPairs.emplace_back(i, j);
      const double rij = rda.computeEffectiveResistance(i, j);
      const double expected =
        Rref(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
      if (std::isinf(expected)) {
        CHECK(std::isinf(rij));
        CHECK(rij > 0.0);
      } else {
        CHECK_THAT(rij,
                   Catch::Matchers::WithinAbs(
                     expected, tol * std::max(1.0, std::abs(expected))));
      }
    }
  }

  for (const size_t chunkSize : std::vector<size_t>{ 1, 8 }) {
    const Eigen::VectorXd batched =
      rda.computeEffectiveResistanceBatched(allPairs, chunkSize);
    REQUIRE(batched.size() == static_cast<Eigen::Index>(allPairs.size()));
    for (size_t idx = 0; idx < allPairs.size(); ++idx) {
      const size_t i = allPairs[idx].first;
      const size_t j = allPairs[idx].second;
      const double expected =
        Rref(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j));
      const double got = batched(static_cast<Eigen::Index>(idx));
      if (std::isinf(expected)) {
        CHECK(std::isinf(got));
        CHECK(got > 0.0);
      } else {
        CHECK_THAT(got,
                   Catch::Matchers::WithinAbs(
                     expected, tol * std::max(1.0, std::abs(expected))));
      }
    }
  }

  const Eigen::VectorXd tot = rda.computeTotalResistancePerNode();
  const Eigen::VectorXd cent = rda.computeResistanceCentrality();
  REQUIRE(tot.size() == static_cast<Eigen::Index>(N));
  REQUIRE(cent.size() == static_cast<Eigen::Index>(N));

  if (rda.isConnected()) {
    const Eigen::VectorXd refTot = Rref.rowwise().sum();
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(N); ++i) {
      const double expTot = refTot(i);
      CHECK_THAT(tot(i),
                 Catch::Matchers::WithinAbs(
                   expTot, tol * std::max(1.0, std::abs(expTot))));
      const double expCent =
        (N > 1 && expTot > 0.0) ? static_cast<double>(N - 1) / expTot : 0.0;
      CHECK_THAT(cent(i),
                 Catch::Matchers::WithinAbs(
                   expCent, tol * std::max(1.0, std::abs(expCent))));
    }
    const double kFast = rda.computeKirchhoffIndex();
    const double kSpec = rda.computeKirchhoffIndexSpectral();
    CHECK_THAT(
      kFast,
      Catch::Matchers::WithinAbs(kSpec, tol * std::max(1.0, std::abs(kSpec))));
  } else {
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(N); ++i) {
      CHECK(std::isinf(tot(i)));
      CHECK(tot(i) > 0.0);
      CHECK_THAT(cent(i), Catch::Matchers::WithinAbs(0.0, 1e-12));
    }
    CHECK(std::isinf(rda.computeKirchhoffIndex()));
  }
}

void
addSubdividedChain(std::vector<size_t>& from,
                   std::vector<size_t>& to,
                   std::vector<double>& weights,
                   size_t& nextNode,
                   const size_t startNode,
                   const size_t endNode,
                   const size_t numEdges,
                   const std::vector<double>& edgeWeights)
{
  REQUIRE(numEdges >= 1);
  REQUIRE(edgeWeights.size() == numEdges);
  size_t prev = startNode;
  for (size_t e = 0; e + 1 < numEdges; ++e) {
    const size_t curr = nextNode++;
    from.push_back(prev);
    to.push_back(curr);
    weights.push_back(edgeWeights[e]);
    prev = curr;
  }
  from.push_back(prev);
  to.push_back(endNode);
  weights.push_back(edgeWeights[numEdges - 1]);
}

Eigen::VectorXd
bruteForceTimeAveragedMSD(const std::vector<Eigen::MatrixXd>& trajectory)
{
  const size_t M = trajectory.size();
  const Eigen::Index N = trajectory[0].rows();
  Eigen::VectorXd msd = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(M));
  for (size_t tau = 0; tau < M; ++tau) {
    const size_t count = M - tau;
    double sumSq = 0.0;
    for (size_t t = 0; t < count; ++t) {
      sumSq += (trajectory[t + tau] - trajectory[t]).squaredNorm();
    }
    msd(static_cast<Eigen::Index>(tau)) =
      sumSq / (static_cast<double>(count) * static_cast<double>(N));
  }
  return msd;
}

Eigen::VectorXd
bruteForceTimeAveragedComMSD(const std::vector<Eigen::MatrixXd>& trajectory)
{
  const size_t M = trajectory.size();
  std::vector<Eigen::Vector3d> cms(M);
  for (size_t t = 0; t < M; ++t) {
    cms[t] = trajectory[t].colwise().mean().transpose();
  }
  Eigen::VectorXd msd = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(M));
  for (size_t tau = 0; tau < M; ++tau) {
    const size_t count = M - tau;
    double sumSq = 0.0;
    for (size_t t = 0; t < count; ++t) {
      sumSq += (cms[t + tau] - cms[t]).squaredNorm();
    }
    msd(static_cast<Eigen::Index>(tau)) = sumSq / static_cast<double>(count);
  }
  return msd;
}

Eigen::VectorXd
bruteForceTimeAveragedEndToEndAutocorrelation(
  const std::vector<Eigen::MatrixXd>& trajectory,
  const size_t nodeA,
  const size_t nodeB)
{
  const size_t M = trajectory.size();
  std::vector<Eigen::Vector3d> rEe(M);
  double totalNormSq = 0.0;
  for (size_t t = 0; t < M; ++t) {
    rEe[t] = (trajectory[t].row(static_cast<Eigen::Index>(nodeB)) -
              trajectory[t].row(static_cast<Eigen::Index>(nodeA)))
               .transpose();
    totalNormSq += rEe[t].squaredNorm();
  }
  const double meanNormSq = totalNormSq / static_cast<double>(M);
  const double normFactor = (meanNormSq > 0.0) ? meanNormSq : 1.0;

  Eigen::VectorXd corr = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(M));
  for (size_t tau = 0; tau < M; ++tau) {
    const size_t count = M - tau;
    double sumDot = 0.0;
    for (size_t t = 0; t < count; ++t) {
      sumDot += rEe[t + tau].dot(rEe[t]);
    }
    corr(static_cast<Eigen::Index>(tau)) =
      (sumDot / static_cast<double>(count)) / normFactor;
  }
  return corr;
}

} // namespace

TEST_CASE("ResistanceDistanceAnalysis peeling, contraction, and Takahashi",
          "[topo][ResistanceDistanceAnalysis]")
{
  SECTION("Linear chain (unweighted and weighted, N = 20)")
  {
    const pt::ResistanceDistanceAnalysis chain =
      pt::ResistanceDistanceAnalysis::createLinearChain(20);
    verifyResistanceContractionAndTakahashi(chain);

    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    for (size_t i = 0; i < 19; ++i) {
      from.push_back(i);
      to.push_back(i + 1);
      weights.push_back(0.35 + 0.41 * static_cast<double>((i * 7) % 11));
    }
    const pt::ResistanceDistanceAnalysis weightedChain(from, to, weights, 20);
    verifyResistanceContractionAndTakahashi(weightedChain);
  }

  SECTION("Star with multi-bead arms (4 arms, length 6)")
  {
    const pt::ResistanceDistanceAnalysis star =
      pt::ResistanceDistanceAnalysis::createStar(4, 6);
    verifyResistanceContractionAndTakahashi(star);
  }

  SECTION("Pure ring (unweighted and weighted, N = 15)")
  {
    const pt::ResistanceDistanceAnalysis ring =
      pt::ResistanceDistanceAnalysis::createRing(15);
    verifyResistanceContractionAndTakahashi(ring);

    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    for (size_t i = 0; i < 15; ++i) {
      from.push_back(i);
      to.push_back((i + 1) % 15);
      weights.push_back(0.25 + 0.63 * static_cast<double>((i * 5 + 3) % 9));
    }
    const pt::ResistanceDistanceAnalysis weightedRing(from, to, weights, 15);
    verifyResistanceContractionAndTakahashi(weightedRing);
  }

  SECTION("Pure ring with dangling trees attached to interior ring beads")
  {
    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    const size_t ringSize = 12;
    size_t nextNode = ringSize;
    for (size_t i = 0; i < ringSize; ++i) {
      from.push_back(i);
      to.push_back((i + 1) % ringSize);
      weights.push_back(0.7 + 0.25 * static_cast<double>(i % 5));
    }
    // Attach branching trees to vertices 0, 3, 7, 10
    const size_t t0 = nextNode++;
    const size_t t1 = nextNode++;
    const size_t t2 = nextNode++;
    from.insert(from.end(), { 0, t0, t0 });
    to.insert(to.end(), { t0, t1, t2 });
    weights.insert(weights.end(), { 1.4, 0.8, 2.3 });

    const size_t t3 = nextNode++;
    const size_t t4 = nextNode++;
    from.insert(from.end(), { 3, t3 });
    to.insert(to.end(), { t3, t4 });
    weights.insert(weights.end(), { 0.5, 1.9 });

    const size_t t5 = nextNode++;
    const size_t t6 = nextNode++;
    const size_t t7 = nextNode++;
    from.insert(from.end(), { 7, t5, t5 });
    to.insert(to.end(), { t5, t6, t7 });
    weights.insert(weights.end(), { 3.1, 0.9, 1.2 });

    const size_t t8 = nextNode++;
    from.push_back(10);
    to.push_back(t8);
    weights.push_back(0.6);

    const pt::ResistanceDistanceAnalysis ringWithTrees(
      from, to, weights, nextNode);
    verifyResistanceContractionAndTakahashi(ringWithTrees);
  }

  SECTION("Subdivided K4 with parallel strands, self-loops, and dangling trees")
  {
    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    size_t nextNode = 4; // K4 junctions: 0, 1, 2, 3

    // Parallel strands of length 1, 3, 6 between 0 and 1
    addSubdividedChain(from, to, weights, nextNode, 0, 1, 1, { 1.5 });
    addSubdividedChain(from, to, weights, nextNode, 0, 1, 3, { 0.7, 2.2, 1.1 });
    addSubdividedChain(
      from, to, weights, nextNode, 0, 1, 6, { 0.4, 1.3, 0.9, 3.0, 0.8, 1.7 });
    const size_t interiorOn01 = nextNode - 3;

    // Remaining K4 edges with varied lengths and non-unit weights
    addSubdividedChain(from, to, weights, nextNode, 0, 2, 2, { 0.6, 1.8 });
    addSubdividedChain(
      from, to, weights, nextNode, 0, 3, 4, { 2.0, 0.5, 1.2, 0.9 });
    addSubdividedChain(from, to, weights, nextNode, 1, 2, 3, { 1.4, 0.8, 2.5 });
    addSubdividedChain(from, to, weights, nextNode, 1, 3, 1, { 3.2 });
    addSubdividedChain(
      from, to, weights, nextNode, 2, 3, 5, { 0.5, 1.1, 2.3, 0.7, 1.6 });

    // Primary self-loop strands attached to junctions:
    // - 1-edge self-loop (ignored by Laplacian)
    from.push_back(0);
    to.push_back(0);
    weights.push_back(2.0);
    // - 2-edge loop (interior node has identical neighbors)
    addSubdividedChain(from, to, weights, nextNode, 1, 1, 2, { 1.2, 0.9 });
    // - 3-edge and 5-edge self-loop chains (contracted isSelfLoop chains)
    addSubdividedChain(from, to, weights, nextNode, 2, 2, 3, { 0.8, 1.5, 2.1 });
    addSubdividedChain(
      from, to, weights, nextNode, 3, 3, 5, { 1.1, 0.4, 1.9, 2.6, 0.7 });
    const size_t interiorOnSelfLoop = nextNode - 2;

    // Multi-bead dangling chains attached to a junction, a chain interior, and
    // a self-loop interior
    const size_t dj0 = nextNode++;
    const size_t dj1 = nextNode++;
    const size_t dj2 = nextNode++;
    from.insert(from.end(), { 0, dj0, dj0 });
    to.insert(to.end(), { dj0, dj1, dj2 });
    weights.insert(weights.end(), { 0.9, 1.7, 2.4 });

    const size_t dc0 = nextNode++;
    const size_t dc1 = nextNode++;
    from.insert(from.end(), { interiorOn01, dc0 });
    to.insert(to.end(), { dc0, dc1 });
    weights.insert(weights.end(), { 1.3, 0.6 });

    const size_t dl0 = nextNode++;
    from.push_back(interiorOnSelfLoop);
    to.push_back(dl0);
    weights.push_back(2.2);

    const pt::ResistanceDistanceAnalysis multigraph(
      from, to, weights, nextNode);
    verifyResistanceContractionAndTakahashi(multigraph);
  }

  SECTION(
    "Disconnected mixture of isolated node, edge, tree, ring, and multigraph")
  {
    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;

    // Component 0: isolated node 0
    size_t nextNode = 1;

    // Component 1: 2-node weighted edge (1, 2)
    const size_t eA = nextNode++;
    const size_t eB = nextNode++;
    from.push_back(eA);
    to.push_back(eB);
    weights.push_back(2.5);

    // Component 2: 5-node branching tree
    const size_t tr0 = nextNode++;
    const size_t tr1 = nextNode++;
    const size_t tr2 = nextNode++;
    const size_t tr3 = nextNode++;
    const size_t tr4 = nextNode++;
    from.insert(from.end(), { tr0, tr0, tr1, tr1 });
    to.insert(to.end(), { tr1, tr2, tr3, tr4 });
    weights.insert(weights.end(), { 1.1, 0.7, 2.3, 0.5 });

    // Component 3: pure weighted 6-node ring
    const size_t ringStart = nextNode;
    nextNode += 6;
    for (size_t i = 0; i < 6; ++i) {
      from.push_back(ringStart + i);
      to.push_back(ringStart + ((i + 1) % 6));
      weights.push_back(0.6 + 0.35 * static_cast<double>(i));
    }

    // Component 4: subdivided multigraph with parallel chains, self-loop, and
    // dangling chain
    const size_t m0 = nextNode++;
    const size_t m1 = nextNode++;
    const size_t m2 = nextNode++;
    addSubdividedChain(from, to, weights, nextNode, m0, m1, 1, { 1.2 });
    addSubdividedChain(
      from, to, weights, nextNode, m0, m1, 3, { 0.8, 1.5, 0.4 });
    addSubdividedChain(from, to, weights, nextNode, m1, m2, 2, { 2.0, 0.9 });
    addSubdividedChain(
      from, to, weights, nextNode, m0, m2, 3, { 0.7, 1.3, 1.8 });
    addSubdividedChain(
      from, to, weights, nextNode, m2, m2, 3, { 0.9, 1.1, 2.2 });
    const size_t md0 = nextNode++;
    const size_t md1 = nextNode++;
    from.insert(from.end(), { m1, md0 });
    to.insert(to.end(), { md0, md1 });
    weights.insert(weights.end(), { 1.7, 0.5 });

    const pt::ResistanceDistanceAnalysis mixed(from, to, weights, nextNode);
    CHECK(mixed.getNrOfConnectedComponents() == 5);
    verifyResistanceContractionAndTakahashi(mixed);
  }

  SECTION("Copy safety shares immutable contraction data and factorizations")
  {
    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    size_t nextNode = 3;
    addSubdividedChain(from, to, weights, nextNode, 0, 1, 3, { 0.8, 1.5, 2.1 });
    addSubdividedChain(from, to, weights, nextNode, 1, 2, 2, { 1.2, 0.7 });
    addSubdividedChain(
      from, to, weights, nextNode, 0, 2, 4, { 0.5, 1.9, 0.9, 1.3 });
    addSubdividedChain(from, to, weights, nextNode, 2, 2, 3, { 1.1, 0.6, 2.4 });
    const size_t d0 = nextNode++;
    from.push_back(1);
    to.push_back(d0);
    weights.push_back(1.4);

    const pt::ResistanceDistanceAnalysis orig(from, to, weights, nextNode);
    const pt::ResistanceDistanceAnalysis copyBefore(orig);

    const double kOrig = orig.computeKirchhoffIndex();
    const double rOrig = orig.computeEffectiveResistance(0, d0);
    const pt::ResistanceDistanceAnalysis copyAfter(orig);

    verifyResistanceContractionAndTakahashi(orig);
    verifyResistanceContractionAndTakahashi(copyBefore);
    verifyResistanceContractionAndTakahashi(copyAfter);
    CHECK_THAT(copyBefore.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(kOrig, 1e-12));
    CHECK_THAT(copyAfter.computeKirchhoffIndex(),
               Catch::Matchers::WithinAbs(kOrig, 1e-12));
    CHECK_THAT(copyBefore.computeEffectiveResistance(0, d0),
               Catch::Matchers::WithinAbs(rOrig, 1e-12));
    CHECK_THAT(copyAfter.computeEffectiveResistance(0, d0),
               Catch::Matchers::WithinAbs(rOrig, 1e-12));
  }

  SECTION("Subdivided 2D 4x4 grid with varied weights and dangling trees")
  {
    const size_t side = 4;
    auto node2d = [](const size_t r, const size_t c) -> size_t {
      return r * side + c;
    };

    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    size_t nextNode = side * side;
    size_t edgeIdx = 0;
    size_t capturedInteriorA = 0;
    size_t capturedInteriorB = 0;

    for (size_t r = 0; r < side; ++r) {
      for (size_t c = 0; c < side; ++c) {
        if (c + 1 < side) {
          const size_t numEdges = 3 + (edgeIdx % 3); // 2-4 interior beads
          std::vector<double> eWeights;
          eWeights.reserve(numEdges);
          for (size_t e = 0; e < numEdges; ++e) {
            eWeights.push_back(
              0.4 + 0.37 * static_cast<double>((edgeIdx * 5 + e * 3) % 11));
          }
          addSubdividedChain(from,
                             to,
                             weights,
                             nextNode,
                             node2d(r, c),
                             node2d(r, c + 1),
                             numEdges,
                             eWeights);
          if (edgeIdx == 2) {
            capturedInteriorA = nextNode - 1;
          }
          ++edgeIdx;
        }
        if (r + 1 < side) {
          const size_t numEdges = 3 + (edgeIdx % 3); // 2-4 interior beads
          std::vector<double> eWeights;
          eWeights.reserve(numEdges);
          for (size_t e = 0; e < numEdges; ++e) {
            eWeights.push_back(
              0.5 + 0.29 * static_cast<double>((edgeIdx * 7 + e * 2) % 13));
          }
          addSubdividedChain(from,
                             to,
                             weights,
                             nextNode,
                             node2d(r, c),
                             node2d(r + 1, c),
                             numEdges,
                             eWeights);
          if (edgeIdx == 10) {
            capturedInteriorB = nextNode - 1;
          }
          ++edgeIdx;
        }
      }
    }

    // Dangling trees attached to junctions and interior beads
    const size_t dj0 = nextNode++;
    const size_t dj1 = nextNode++;
    const size_t dj2 = nextNode++;
    from.insert(from.end(), { node2d(0, 0), dj0, dj0 });
    to.insert(to.end(), { dj0, dj1, dj2 });
    weights.insert(weights.end(), { 1.3, 0.7, 2.1 });

    const size_t dj3 = nextNode++;
    const size_t dj4 = nextNode++;
    from.insert(from.end(), { node2d(1, 2), dj3 });
    to.insert(to.end(), { dj3, dj4 });
    weights.insert(weights.end(), { 0.8, 1.6 });

    const size_t dj5 = nextNode++;
    from.push_back(node2d(3, 3));
    to.push_back(dj5);
    weights.push_back(2.4);

    const size_t di0 = nextNode++;
    const size_t di1 = nextNode++;
    from.insert(from.end(), { capturedInteriorA, di0 });
    to.insert(to.end(), { di0, di1 });
    weights.insert(weights.end(), { 1.1, 0.6 });

    const size_t di2 = nextNode++;
    const size_t di3 = nextNode++;
    const size_t di4 = nextNode++;
    from.insert(from.end(), { capturedInteriorB, di2, di2 });
    to.insert(to.end(), { di2, di3, di4 });
    weights.insert(weights.end(), { 0.9, 1.8, 1.2 });

    const pt::ResistanceDistanceAnalysis grid2d(from, to, weights, nextNode);
    verifyResistanceContractionAndTakahashi(grid2d);
  }

  SECTION("Subdivided 3D 3x3x3 grid (nJ = 27) exercises Takahashi fill-in")
  {
    const size_t side = 3;
    auto node3d = [](const size_t x, const size_t y, const size_t z) -> size_t {
      return (x * side + y) * side + z;
    };

    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> weights;
    size_t nextNode = side * side * side; // 27 junctions
    size_t edgeIdx = 0;

    for (size_t x = 0; x < side; ++x) {
      for (size_t y = 0; y < side; ++y) {
        for (size_t z = 0; z < side; ++z) {
          const size_t u = node3d(x, y, z);
          if (x + 1 < side) {
            const double w1 =
              0.6 + 0.31 * static_cast<double>((edgeIdx * 5) % 9);
            const double w2 =
              0.5 + 0.43 * static_cast<double>((edgeIdx * 3 + 2) % 9);
            addSubdividedChain(from,
                               to,
                               weights,
                               nextNode,
                               u,
                               node3d(x + 1, y, z),
                               2,
                               { w1, w2 });
            ++edgeIdx;
          }
          if (y + 1 < side) {
            const double w1 =
              0.7 + 0.27 * static_cast<double>((edgeIdx * 7 + 1) % 11);
            const double w2 =
              0.4 + 0.39 * static_cast<double>((edgeIdx * 2 + 4) % 11);
            addSubdividedChain(from,
                               to,
                               weights,
                               nextNode,
                               u,
                               node3d(x, y + 1, z),
                               2,
                               { w1, w2 });
            ++edgeIdx;
          }
          if (z + 1 < side) {
            const double w1 =
              0.55 + 0.33 * static_cast<double>((edgeIdx * 4 + 3) % 7);
            const double w2 =
              0.65 + 0.29 * static_cast<double>((edgeIdx * 6 + 1) % 7);
            addSubdividedChain(from,
                               to,
                               weights,
                               nextNode,
                               u,
                               node3d(x, y, z + 1),
                               2,
                               { w1, w2 });
            ++edgeIdx;
          }
        }
      }
    }

    const pt::ResistanceDistanceAnalysis grid3d(from, to, weights, nextNode);
    verifyResistanceContractionAndTakahashi(grid3d);
  }

  SECTION("Edge cases: N=1, N=2 edge, N=3 ring, extreme contrast, tiny weights")
  {
    const pt::ResistanceDistanceAnalysis isolated =
      pt::ResistanceDistanceAnalysis::createLinearChain(1);
    verifyResistanceContractionAndTakahashi(isolated);

    const pt::ResistanceDistanceAnalysis singleEdge({ 0 }, { 1 }, { 3.5 }, 2);
    verifyResistanceContractionAndTakahashi(singleEdge);

    const pt::ResistanceDistanceAnalysis ring3 =
      pt::ResistanceDistanceAnalysis::createRing(3);
    verifyResistanceContractionAndTakahashi(ring3);

    // Extreme weight contrast (1e-10 vs 1.0) on a branching tree:
    // 0 --(1e-10)-- 1 --(1.0)-- 2, 1 --(1.0)-- 3
    // Exercises zero-cancellation LCA on peeled leaves behind a high-resistance
    // stem
    const pt::ResistanceDistanceAnalysis contrastTree(
      { 0, 1, 1 }, { 1, 2, 3 }, { 1e-10, 1.0, 1.0 }, 4);
    CHECK_THAT(contrastTree.computeEffectiveResistance(2, 3),
               Catch::Matchers::WithinAbs(2.0, 1e-12));
    CHECK_THAT(contrastTree.computeEffectiveResistance(1, 2),
               Catch::Matchers::WithinAbs(1.0, 1e-12));
    CHECK_THAT(contrastTree.computeEffectiveResistance(0, 1),
               Catch::Matchers::WithinRel(1e10, 1e-9));
    // Exact Kirchhoff index: (1e10) + (1e10+1) + (1e10+1) + 1 + 1 + 2 = 3e10 +
    // 6
    CHECK_THAT(contrastTree.computeKirchhoffIndex(),
               Catch::Matchers::WithinRel(3e10 + 6.0, 1e-9));

    const pt::ResistanceDistanceAnalysis contrastChain(
      { 0, 1, 2 }, { 1, 2, 3 }, { 1e-10, 1.0, 1.0 }, 4);
    CHECK_THAT(contrastChain.computeEffectiveResistance(1, 3),
               Catch::Matchers::WithinAbs(2.0, 1e-12));
    CHECK_THAT(contrastChain.computeEffectiveResistance(0, 3),
               Catch::Matchers::WithinRel(1e10 + 2.0, 1e-9));
    verifyResistanceContractionAndTakahashi(contrastTree, 1e-5);
    verifyResistanceContractionAndTakahashi(contrastChain, 1e-5);

    // Tiny weights (w = 1e-160, r = 1e160): ensure no intermediate overflow
    const double tinyW = 1e-160;
    const double hugeR = 1.0 / tinyW;
    const pt::ResistanceDistanceAnalysis tinyChain(
      { 0, 1 }, { 1, 2 }, { tinyW, tinyW }, 3);
    const double tinyChainR01 = tinyChain.computeEffectiveResistance(0, 1);
    const double tinyChainR02 = tinyChain.computeEffectiveResistance(0, 2);
    const double tinyChainK = tinyChain.computeKirchhoffIndex();
    CHECK(std::isfinite(tinyChainR01));
    CHECK(std::isfinite(tinyChainR02));
    CHECK(std::isfinite(tinyChainK));
    CHECK_THAT(tinyChainR01, Catch::Matchers::WithinRel(hugeR, 1e-12));
    CHECK_THAT(tinyChainR02, Catch::Matchers::WithinRel(2.0 * hugeR, 1e-12));
    CHECK_THAT(tinyChainK, Catch::Matchers::WithinRel(4.0 * hugeR, 1e-12));

    // Tiny-weight 4-node ring also exercises contracted-chain localGreenDiag
    // and prepareReducedPair without s * (running - s) overflow
    const pt::ResistanceDistanceAnalysis tinyRing(
      { 0, 1, 2, 3 }, { 1, 2, 3, 0 }, { tinyW, tinyW, tinyW, tinyW }, 4);
    const std::vector<std::pair<size_t, size_t>> ringPairs = {
      { 0, 1 }, { 1, 2 }, { 1, 3 }, { 0, 2 }
    };
    const Eigen::VectorXd tinyRingBatched =
      tinyRing.computeEffectiveResistanceBatched(ringPairs, 2);
    for (Eigen::Index idx = 0; idx < tinyRingBatched.size(); ++idx) {
      CHECK(std::isfinite(tinyRingBatched(idx)));
    }
    CHECK_THAT(tinyRingBatched(0),
               Catch::Matchers::WithinRel(0.75 * hugeR, 1e-12));
    CHECK_THAT(tinyRingBatched(1),
               Catch::Matchers::WithinRel(0.75 * hugeR, 1e-12));
    CHECK_THAT(tinyRingBatched(2),
               Catch::Matchers::WithinRel(1.0 * hugeR, 1e-12));
    CHECK_THAT(tinyRingBatched(3),
               Catch::Matchers::WithinRel(1.0 * hugeR, 1e-12));
    const double tinyRingK = tinyRing.computeKirchhoffIndex();
    CHECK(std::isfinite(tinyRingK));
    CHECK_THAT(tinyRingK, Catch::Matchers::WithinRel(5.0 * hugeR, 1e-12));
  }

  SECTION("fromMatrix ignores tiny positive off-diagonal roundoff")
  {
    Eigen::SparseMatrix<double> L(4, 4);
    L.insert(0, 0) = 1.0;
    L.insert(0, 1) = -1.0;
    L.insert(1, 0) = -1.0;
    L.insert(1, 1) = 1.0;
    L.insert(1, 2) = 1e-13;
    L.insert(2, 1) = 1e-13;
    L.insert(2, 2) = 1.0;
    L.insert(2, 3) = -1.0;
    L.insert(3, 2) = -1.0;
    L.insert(3, 3) = 1.0;
    L.makeCompressed();

    const pt::ResistanceDistanceAnalysis rda =
      pt::ResistanceDistanceAnalysis::fromMatrix(L);
    CHECK(rda.getNrOfConnectedComponents() == 2);
    CHECK_FALSE(rda.isConnected());
    CHECK_THAT(rda.computeEffectiveResistance(0, 1),
               Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(rda.computeEffectiveResistance(2, 3),
               Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK(std::isinf(rda.computeEffectiveResistance(0, 2)));
    const Eigen::MatrixXd allR = rda.computeAllPairsEffectiveResistance();
    REQUIRE(allR.rows() == 4);
    CHECK_THAT(allR(0, 1), Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(allR(2, 3), Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK(std::isinf(allR(0, 2)));
  }

  SECTION("fromMatrix handles one-sided negative off-diagonal roundoff")
  {
    // Two edges 0-1 and 2-3, joined only by a lower-triangle entry
    Eigen::SparseMatrix<double> L(4, 4);
    L.insert(0, 0) = 1.0;
    L.insert(0, 1) = -1.0;
    L.insert(1, 0) = -1.0;
    L.insert(1, 1) = 1.0;
    L.insert(2, 1) = -1e-13;
    L.insert(2, 2) = 1.0;
    L.insert(2, 3) = -1.0;
    L.insert(3, 2) = -1.0;
    L.insert(3, 3) = 1.0;
    L.makeCompressed();

    const pt::ResistanceDistanceAnalysis rda =
      pt::ResistanceDistanceAnalysis::fromMatrix(L);
    CHECK(rda.getNrOfConnectedComponents() == 1);
    CHECK_THAT(rda.computeEffectiveResistance(0, 1),
               Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(rda.computeEffectiveResistance(2, 3),
               Catch::Matchers::WithinAbs(1.0, 1e-9));
    CHECK_THAT(rda.computeEffectiveResistance(0, 3),
               Catch::Matchers::WithinRel(2e13, 1e-6));
    CHECK(rda.computeTotalResistancePerNode().allFinite());
  }
}

TEST_CASE("RouseBrownianSimulator FFT time-averaged observables",
          "[sim][RouseBrownianSimulator]")
{
  SECTION("Exact agreement with O(N M^2) reference across frame counts")
  {
    const size_t N = 5;
    const std::vector<size_t> frameCounts = {
      1, 2, 17, 32, 33, 64, 65, 100, 257
    };
    const size_t maxFrames = frameCounts.back();

    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(N, 1.0, 1.5, 1.2, 0.02);
    sim.initializeRandomWalk(1.0, 77);
    sim.setSeed(12345);
    const ps::RouseSimulationResult fullRes = sim.run(maxFrames - 1, 1, true);
    REQUIRE(fullRes.trajectory.size() == maxFrames);

    for (const size_t M : frameCounts) {
      CAPTURE(M);
      const std::vector<Eigen::MatrixXd> traj(fullRes.trajectory.cbegin(),
                                              fullRes.trajectory.cbegin() +
                                                static_cast<std::ptrdiff_t>(M));

      const Eigen::VectorXd refMsd = bruteForceTimeAveragedMSD(traj);
      const Eigen::VectorXd gotMsd =
        ps::RouseBrownianSimulator::computeMSD(traj, true);
      REQUIRE(gotMsd.size() == static_cast<Eigen::Index>(M));

      const Eigen::VectorXd refComMsd = bruteForceTimeAveragedComMSD(traj);
      const Eigen::VectorXd gotComMsd =
        ps::RouseBrownianSimulator::computeCenterOfMassMSD(traj, true);
      REQUIRE(gotComMsd.size() == static_cast<Eigen::Index>(M));

      const Eigen::VectorXd refAc =
        bruteForceTimeAveragedEndToEndAutocorrelation(traj, 0, N - 1);
      const Eigen::VectorXd gotAc =
        ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
          traj, 0, N - 1, true);
      REQUIRE(gotAc.size() == static_cast<Eigen::Index>(M));

      for (Eigen::Index tau = 0; tau < static_cast<Eigen::Index>(M); ++tau) {
        CHECK_THAT(
          gotMsd(tau),
          Catch::Matchers::WithinAbs(
            refMsd(tau), 1e-10 * std::max(1.0, std::abs(refMsd(tau)))));
        CHECK_THAT(
          gotComMsd(tau),
          Catch::Matchers::WithinAbs(
            refComMsd(tau), 1e-10 * std::max(1.0, std::abs(refComMsd(tau)))));
        CHECK_THAT(gotAc(tau),
                   Catch::Matchers::WithinAbs(
                     refAc(tau), 1e-10 * std::max(1.0, std::abs(refAc(tau)))));
      }
    }
  }

  SECTION("Cancellation immunity under large constant coordinate offset")
  {
    const size_t N = 6;
    const size_t M = 100;
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(N, 1.0, 1.0, 1.0, 0.02);
    sim.initializeRandomWalk(1.0, 99);
    sim.setSeed(54321);
    const ps::RouseSimulationResult res = sim.run(M - 1, 1, true);
    REQUIRE(res.trajectory.size() == M);

    std::vector<Eigen::MatrixXd> shiftedTraj;
    shiftedTraj.reserve(M);
    for (const Eigen::MatrixXd& frame : res.trajectory) {
      shiftedTraj.push_back(frame.array() + 1e6);
    }

    const Eigen::VectorXd msdUnshifted =
      ps::RouseBrownianSimulator::computeMSD(res.trajectory, true);
    const Eigen::VectorXd msdShifted =
      ps::RouseBrownianSimulator::computeMSD(shiftedTraj, true);

    const Eigen::VectorXd comMsdUnshifted =
      ps::RouseBrownianSimulator::computeCenterOfMassMSD(res.trajectory, true);
    const Eigen::VectorXd comMsdShifted =
      ps::RouseBrownianSimulator::computeCenterOfMassMSD(shiftedTraj, true);

    const Eigen::VectorXd acUnshifted =
      ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
        res.trajectory, 0, N - 1, true);
    const Eigen::VectorXd acShifted =
      ps::RouseBrownianSimulator::computeEndToEndAutocorrelation(
        shiftedTraj, 0, N - 1, true);

    for (Eigen::Index tau = 0; tau < static_cast<Eigen::Index>(M); ++tau) {
      CHECK_THAT(msdShifted(tau),
                 Catch::Matchers::WithinAbs(
                   msdUnshifted(tau),
                   1e-9 * std::max(1.0, std::abs(msdUnshifted(tau)))));
      CHECK_THAT(comMsdShifted(tau),
                 Catch::Matchers::WithinAbs(
                   comMsdUnshifted(tau),
                   1e-9 * std::max(1.0, std::abs(comMsdUnshifted(tau)))));
      CHECK_THAT(
        acShifted(tau),
        Catch::Matchers::WithinAbs(
          acUnshifted(tau), 1e-9 * std::max(1.0, std::abs(acUnshifted(tau)))));
    }
  }

  SECTION("Zero-displacement constant trajectory and N = 1 trajectory")
  {
    const size_t M = 100;
    Eigen::MatrixXd constFrame(5, 3);
    constFrame << 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 11.0, 12.0,
      13.0, 14.0, 15.0;
    const std::vector<Eigen::MatrixXd> constTraj(M, constFrame);
    const Eigen::VectorXd constMsd =
      ps::RouseBrownianSimulator::computeMSD(constTraj, true);
    const Eigen::VectorXd constComMsd =
      ps::RouseBrownianSimulator::computeCenterOfMassMSD(constTraj, true);
    REQUIRE(constMsd.size() == static_cast<Eigen::Index>(M));
    REQUIRE(constComMsd.size() == static_cast<Eigen::Index>(M));
    for (Eigen::Index tau = 0; tau < static_cast<Eigen::Index>(M); ++tau) {
      CHECK_THAT(constMsd(tau), Catch::Matchers::WithinAbs(0.0, 1e-12));
      CHECK_THAT(constComMsd(tau), Catch::Matchers::WithinAbs(0.0, 1e-12));
    }

    ps::RouseBrownianSimulator single =
      ps::RouseBrownianSimulator::createLinearChain(1, 1.0, 1.0, 1.5, 0.02);
    single.setSeed(2468);
    const ps::RouseSimulationResult singleRes = single.run(M - 1, 1, true);
    REQUIRE(singleRes.trajectory.size() == M);
    const Eigen::VectorXd singleRef =
      bruteForceTimeAveragedMSD(singleRes.trajectory);
    const Eigen::VectorXd singleMsd =
      ps::RouseBrownianSimulator::computeMSD(singleRes.trajectory, true);
    const Eigen::VectorXd singleComMsd =
      ps::RouseBrownianSimulator::computeCenterOfMassMSD(singleRes.trajectory,
                                                         true);
    REQUIRE(singleMsd.size() == static_cast<Eigen::Index>(M));
    REQUIRE(singleComMsd.size() == static_cast<Eigen::Index>(M));
    for (Eigen::Index tau = 0; tau < static_cast<Eigen::Index>(M); ++tau) {
      CHECK_THAT(singleMsd(tau),
                 Catch::Matchers::WithinAbs(
                   singleComMsd(tau),
                   1e-10 * std::max(1.0, std::abs(singleComMsd(tau)))));
      CHECK_THAT(
        singleMsd(tau),
        Catch::Matchers::WithinAbs(
          singleRef(tau), 1e-10 * std::max(1.0, std::abs(singleRef(tau)))));
    }
  }
}

namespace {

struct SimpleAtoms
{
  std::vector<double> x{};
  std::vector<double> y{};
  std::vector<double> z{};
  std::vector<int> nx{};
};

/** Universe in a cubic box of length 10, with all ny = nz = 0 */
pylimer_tools::entities::Universe
makeUniverse(const SimpleAtoms& atoms,
             const std::vector<pylimer_tools::entities::AtomId>& bondFrom,
             const std::vector<pylimer_tools::entities::AtomId>& bondTo)
{
  const size_t n = atoms.x.size();
  std::vector<pylimer_tools::entities::AtomId> ids(n);
  std::iota(ids.begin(), ids.end(), 1);
  pylimer_tools::entities::Universe universe(10.0, 10.0, 10.0);
  universe.addAtoms(ids,
                    std::vector<int>(n, 1),
                    atoms.x,
                    atoms.y,
                    atoms.z,
                    atoms.nx.empty() ? std::vector<int>(n, 0) : atoms.nx,
                    std::vector<int>(n, 0),
                    std::vector<int>(n, 0));
  universe.addBonds(bondFrom, bondTo);
  return universe;
}

/** Edges of an open cubic lattice with `size` nodes per direction */
void
makeCubicLattice(const size_t size,
                 std::vector<size_t>& from,
                 std::vector<size_t>& to)
{
  for (size_t node = 0; node < size * size * size; ++node) {
    size_t stride = 1;
    for (size_t dir = 0; dir < 3; ++dir) {
      if ((node / stride) % size + 1 < size) {
        from.push_back(node);
        to.push_back(node + stride);
      }
      stride *= size;
    }
  }
}

} // namespace

TEST_CASE("RouseBrownianSimulator unwraps the coordinates of a Universe",
          "[sim][RouseBrownianSimulator][PBC]")
{
  using ps::RouseUnwrapMode;

  SECTION("Chain crossing the boundary without image flags")
  {
    // two molecules, of which the first one leaves the box twice
    const SimpleAtoms atoms{ .x = { 8.0, 9.5, 1.0, 2.5, 5.0, 6.0 },
                             .y = { 1.0, 0.2, 9.4, 9.0, 5.0, 5.0 },
                             .z = { 5.0, 5.0, 5.0, 5.0, 5.0, 5.0 } };
    const pylimer_tools::entities::Universe universe =
      makeUniverse(atoms, { 1, 2, 3, 5 }, { 2, 3, 4, 6 });
    const RouseUnwrapMode mode =
      GENERATE(RouseUnwrapMode::AUTO, RouseUnwrapMode::BOND_CONTOUR);
    const ps::RouseBrownianSimulator sim(universe, 1.0, 1.0, 0.0, 0.01, mode);
    Eigen::MatrixXd expected(6, 3);
    expected << 8.0, 1.0, 5.0, 9.5, 0.2, 5.0, 11.0, -0.6, 5.0, 12.5, -1.0, 5.0,
      5.0, 5.0, 5.0, 6.0, 5.0, 5.0;
    CHECK((sim.getPositions() - expected).cwiseAbs().maxCoeff() < 1e-12);

    // the bonds are not stretched to the length of the box
    const ps::RouseBrownianSimulator wrapped(
      universe, 1.0, 1.0, 0.0, 0.01, RouseUnwrapMode::IMAGE_FLAGS);
    CHECK(sim.getPotentialEnergy() < 5.0);
    CHECK(wrapped.getPotentialEnergy() > 50.0);
  }

  SECTION("Image flags allow for bonds longer than half the box")
  {
    const SimpleAtoms atoms{
      .x = { 1.0, 8.0 }, .y = { 0.0, 0.0 }, .z = { 0.0, 0.0 }, .nx = { 0, 1 }
    };
    const pylimer_tools::entities::Universe universe =
      makeUniverse(atoms, { 1 }, { 2 });
    const ps::RouseBrownianSimulator sim(universe);
    CHECK_THAT(sim.getEndToEndVector()(0),
               Catch::Matchers::WithinAbs(17.0, 1e-12));
    const ps::RouseBrownianSimulator contour(
      universe, 1.0, 1.0, 1.0, 0.01, RouseUnwrapMode::BOND_CONTOUR);
    CHECK_THAT(contour.getEndToEndVector()(0),
               Catch::Matchers::WithinAbs(-3.0, 1e-12));
  }

  SECTION("Cycles: local ones close, box-spanning ones cannot")
  {
    const SimpleAtoms local{ .x = { 9.5, 0.5, 0.5, 9.5 },
                             .y = { 0.0, 0.0, 1.0, 1.0 },
                             .z = { 0.0, 0.0, 0.0, 0.0 } };
    const ps::RouseBrownianSimulator localRing(
      makeUniverse(local, { 1, 2, 3, 4 }, { 2, 3, 4, 1 }));
    CHECK_THAT(localRing.getPotentialEnergy(),
               Catch::Matchers::WithinAbs(0.5 * 4.0, 1e-10));

    const SimpleAtoms spanning{ .x = { 0.0, 2.5, 5.0, 7.5 },
                                .y = { 0.0, 0.0, 0.0, 0.0 },
                                .z = { 0.0, 0.0, 0.0, 0.0 } };
    const ps::RouseBrownianSimulator spanningRing(
      makeUniverse(spanning, { 1, 2, 3, 4 }, { 2, 3, 4, 1 }));
    // exactly one bond is stretched, by the length of the box
    CHECK_THAT(
      spanningRing.getPotentialEnergy(),
      Catch::Matchers::WithinAbs(0.5 * (3.0 * 2.5 * 2.5 + 7.5 * 7.5), 1e-10));
  }
}

TEST_CASE("RouseBrownianSimulator chooses a solver automatically",
          "[sim][RouseBrownianSimulator]")
{
  using ps::RouseSolverType;

  SECTION("Chains have no fill-in, hence are factorized")
  {
    ps::RouseBrownianSimulator chain =
      ps::RouseBrownianSimulator::createLinearChain(500);
    CHECK(chain.getSolverType() == RouseSolverType::AUTO);
    CHECK(chain.getEffectiveSolverType() == RouseSolverType::DIRECT_LDLT);
  }

  SECTION("Lattices are factorized for stiff systems only")
  {
    std::vector<size_t> from;
    std::vector<size_t> to;
    makeCubicLattice(16, from, to);
    ps::RouseBrownianSimulator sim(from, to, 1.0, 1.0, 1.0, 0.01);
    CHECK(sim.getEffectiveSolverType() == RouseSolverType::CONJUGATE_GRADIENT);
    ps::RouseBrownianSimulator reference(from, to, 1.0, 1.0, 1.0, 0.01);
    reference.setSolverType(RouseSolverType::DIRECT_LDLT);
    CHECK(reference.getEffectiveSolverType() == RouseSolverType::DIRECT_LDLT);
    sim.step(5);
    reference.step(5);
    CHECK((sim.getPositions() - reference.getPositions()).norm() <
          1e-8 * reference.getPositions().norm());

    sim.setDt(1e4);
    CHECK(sim.getEffectiveSolverType() == RouseSolverType::DIRECT_LDLT);
    CHECK_NOTHROW(sim.step(1));
  }
}

TEST_CASE("RouseBrownianSimulator interrupted or failed steps leave a valid "
          "state",
          "[sim][RouseBrownianSimulator]")
{
  SECTION("A failed conjugate gradient solve can be repeated")
  {
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(20, 1.0, 50.0, 0.0, 0.5);
    sim.initializeLinearPositions();
    sim.setSolverType(ps::RouseSolverType::CONJUGATE_GRADIENT);
    sim.setCGMaxIterations(1);
    const Eigen::MatrixXd before = sim.getPositions();
    CHECK_THROWS_AS(sim.step(), std::runtime_error);
    CHECK(sim.getPositions() == before);
  }

  SECTION("The poll callback aborts the time-stepping")
  {
    ps::RouseBrownianSimulator sim =
      ps::RouseBrownianSimulator::createLinearChain(5);
    ps::RouseBrownianSimulator reference =
      ps::RouseBrownianSimulator::createLinearChain(5);
    int nrOfPolls = 0;
    sim.setPollCallback([&nrOfPolls]() {
      ++nrOfPolls;
      if (nrOfPolls == 3) {
        throw std::runtime_error("interrupted");
      }
    });
    // steps are counted across the samples
    CHECK_THROWS_AS(sim.run(100000, 1), std::runtime_error);
    CHECK(nrOfPolls == 3);
    reference.step(3 * 64);
    CHECK(sim.getPositions() == reference.getPositions());
  }
}
