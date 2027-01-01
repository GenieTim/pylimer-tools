#include "../../src/pylimer_tools_cpp/utils/AMGSolver.h"
#include "../../src/pylimer_tools_cpp/utils/GraphLaplacianUtils.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <atomic>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <cmath>
#include <cstddef>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif
#include <random>
#include <stdexcept>
#include <thread>
#include <utility>
#include <vector>

namespace {

Eigen::SparseMatrix<double>
build3DCubicLatticeLaplacian(const size_t nx, const size_t ny, const size_t nz)
{
  const size_t numNodes = nx * ny * nz;
  std::vector<size_t> from;
  std::vector<size_t> to;
  from.reserve(3 * numNodes);
  to.reserve(3 * numNodes);

  auto nodeId = [nx, ny](const size_t ix, const size_t iy, const size_t iz) {
    return ix + nx * (iy + ny * iz);
  };

  for (size_t iz = 0; iz < nz; ++iz) {
    for (size_t iy = 0; iy < ny; ++iy) {
      for (size_t ix = 0; ix < nx; ++ix) {
        const size_t u = nodeId(ix, iy, iz);
        if (ix + 1 < nx) {
          from.push_back(u);
          to.push_back(nodeId(ix + 1, iy, iz));
        }
        if (iy + 1 < ny) {
          from.push_back(u);
          to.push_back(nodeId(ix, iy + 1, iz));
        }
        if (iz + 1 < nz) {
          from.push_back(u);
          to.push_back(nodeId(ix, iy, iz + 1));
        }
      }
    }
  }

  return pylimer_tools::utils::assembleGraphLaplacian(from, to, {}, numNodes);
}

Eigen::SparseMatrix<double>
buildHeterogeneousPolymerLaplacian(const size_t numChains,
                                   const size_t beadsPerChain,
                                   const size_t numCrosslinks,
                                   const unsigned int seed)
{
  const size_t numNodes = numChains * beadsPerChain;
  std::vector<size_t> from;
  std::vector<size_t> to;
  std::vector<double> weights;
  from.reserve(numNodes + numCrosslinks);
  to.reserve(numNodes + numCrosslinks);
  weights.reserve(numNodes + numCrosslinks);

  std::mt19937_64 rng(seed);
  std::uniform_real_distribution<double> weightDist(0.5, 50.0);
  std::uniform_int_distribution<size_t> nodeDist(0, numNodes - 1);

  for (size_t c = 0; c < numChains; ++c) {
    const size_t offset = c * beadsPerChain;
    for (size_t b = 0; b + 1 < beadsPerChain; ++b) {
      from.push_back(offset + b);
      to.push_back(offset + b + 1);
      // 100x weight variation across chain segments
      const double w = (b % 5 == 0) ? 100.0 : weightDist(rng);
      weights.push_back(w);
    }
  }

  for (size_t k = 0; k < numCrosslinks; ++k) {
    const size_t u = nodeDist(rng);
    const size_t v = nodeDist(rng);
    if (u != v) {
      from.push_back(u);
      to.push_back(v);
      weights.push_back((k % 3 == 0) ? 100.0 : 1.0);
    }
  }

  return pylimer_tools::utils::assembleGraphLaplacian(
    from, to, weights, numNodes);
}

} // namespace

TEST_CASE("AMGSolver solves 3D cubic lattice Laplacians efficiently",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGSolver;

  SECTION("N = 1000 (10x10x10) 3-RHS solve")
  {
    const Eigen::SparseMatrix<double> L =
      build3DCubicLatticeLaplacian(10, 10, 10);
    AMGSolver solver;
    solver.compute(L);

    REQUIRE(solver.isComputed());
    REQUIRE(solver.size() == 1000);
    REQUIRE(solver.numLevels() >= 2);
    REQUIRE(solver.numIsolatedNodes() == 0);
    REQUIRE(solver.numComponents() == 1);

    std::mt19937_64 rng(123);
    std::normal_distribution<double> dist(0.0, 1.0);
    Eigen::MatrixXd Xtrue(1000, 3);
    for (Eigen::Index i = 0; i < 1000; ++i) {
      for (Eigen::Index c = 0; c < 3; ++c) {
        Xtrue(i, c) = dist(rng);
      }
    }
    const Eigen::MatrixXd B = L * Xtrue;

    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(1000, 3);
    int itersDone = 0;
    const bool converged = solver.solve(B, X, 1e-10, 100, itersDone);

    INFO("N = 1000 itersDone = " << itersDone);
    REQUIRE(converged);
    CHECK(itersDone < 35);
    const double relErr = (L * X - B).norm() / B.norm();
    CHECK(relErr < 1e-8);
  }

  SECTION("N = 8000 (20x20x20) 3-RHS solve")
  {
    const Eigen::SparseMatrix<double> L =
      build3DCubicLatticeLaplacian(20, 20, 20);
    AMGSolver solver;
    solver.compute(L);

    REQUIRE(solver.isComputed());
    REQUIRE(solver.size() == 8000);
    REQUIRE(solver.numLevels() >= 3);

    std::mt19937_64 rng(456);
    std::normal_distribution<double> dist(0.0, 1.0);
    Eigen::MatrixXd Xtrue(8000, 3);
    for (Eigen::Index i = 0; i < 8000; ++i) {
      for (Eigen::Index c = 0; c < 3; ++c) {
        Xtrue(i, c) = dist(rng);
      }
    }
    const Eigen::MatrixXd B = L * Xtrue;

    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(8000, 3);
    int itersDone = 0;
    const bool converged = solver.solve(B, X, 1e-10, 100, itersDone);

    INFO("N = 8000 itersDone = " << itersDone);
    REQUIRE(converged);
    CHECK(itersDone < 35);
    const double relErr = (L * X - B).norm() / B.norm();
    CHECK(relErr < 1e-8);
  }
}

TEST_CASE("AMGSolver solves heterogeneous weighted polymer-like Laplacians",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGSolver;

  const Eigen::SparseMatrix<double> L =
    buildHeterogeneousPolymerLaplacian(40, 50, 120, 789);
  const Eigen::Index n = L.rows();

  AMGSolver solver;
  solver.compute(L);
  REQUIRE(solver.isComputed());

  std::mt19937_64 rng(321);
  std::normal_distribution<double> dist(0.0, 1.0);
  Eigen::MatrixXd Xtrue(n, 3);
  for (Eigen::Index i = 0; i < n; ++i) {
    for (Eigen::Index c = 0; c < 3; ++c) {
      Xtrue(i, c) = dist(rng);
    }
  }
  const Eigen::MatrixXd B = L * Xtrue;

  Eigen::MatrixXd X = Eigen::MatrixXd::Zero(n, 3);
  int itersDone = 0;
  const bool converged = solver.solve(B, X, 1e-10, 100, itersDone, true);

  INFO("Heterogeneous polymer graph (UA-AMG) itersDone = " << itersDone);
  REQUIRE(converged);
  CHECK(itersDone <= 50);
  const double relErr = (L * X - B).norm() / B.norm();
  CHECK(relErr < 1e-8);

  pylimer_tools::utils::AMGConfig saConfig;
  saConfig.smoothProlongator = true;
  AMGSolver saSolver(saConfig);
  saSolver.compute(L);
  Eigen::MatrixXd Xsa = Eigen::MatrixXd::Zero(n, 3);
  int saIters = 0;
  const bool saConverged = saSolver.solve(B, Xsa, 1e-10, 100, saIters, true);
  INFO("Heterogeneous polymer graph (SA-AMG) saIters = " << saIters);
  REQUIRE(saConverged);
  CHECK(saIters < 35);
  CHECK((L * Xsa - B).norm() / B.norm() < 1e-8);
}

TEST_CASE("AMGSolver handles disconnected components and isolated zero nodes",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGSolver;

  // Component 0: nodes 0..499 (500 nodes)
  // Component 1: nodes 500..999 (500 nodes)
  // Isolated zero-row/zero-col nodes: 1000..1049 (50 nodes)
  const size_t compSize = 500;
  const size_t numIsolated = 50;
  const size_t totalNodes = 2 * compSize + numIsolated;

  std::vector<size_t> from;
  std::vector<size_t> to;
  std::vector<double> weights;

  // Build 2D grid + random crosslinks in each component
  for (size_t comp = 0; comp < 2; ++comp) {
    const size_t base = comp * compSize;
    for (size_t r = 0; r < 20; ++r) {
      for (size_t c = 0; c < 25; ++c) {
        const size_t u = base + r * 25 + c;
        if (c + 1 < 25) {
          from.push_back(u);
          to.push_back(u + 1);
          weights.push_back(comp == 0 ? 1.0 : 5.0);
        }
        if (r + 1 < 20) {
          from.push_back(u);
          to.push_back(u + 25);
          weights.push_back(comp == 0 ? 2.0 : 0.5);
        }
      }
    }
  }

  const Eigen::SparseMatrix<double> L =
    pylimer_tools::utils::assembleGraphLaplacian(from, to, weights, totalNodes);

  AMGSolver solver;
  solver.compute(L);

  REQUIRE(solver.isComputed());
  REQUIRE(solver.numIsolatedNodes() == numIsolated);
  REQUIRE(solver.numComponents() == 2);

  std::mt19937_64 rng(999);
  std::normal_distribution<double> dist(0.0, 1.0);
  Eigen::MatrixXd Xtrue(static_cast<Eigen::Index>(totalNodes), 3);
  for (size_t i = 0; i < totalNodes; ++i) {
    for (Eigen::Index c = 0; c < 3; ++c) {
      Xtrue(static_cast<Eigen::Index>(i), c) =
        (i < 2 * compSize) ? dist(rng) : 100.0;
    }
  }
  const Eigen::MatrixXd B = L * Xtrue;

  for (const bool projectZero : { false, true }) {
    Eigen::MatrixXd X =
      Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(totalNodes), 3);
    int itersDone = 0;
    const bool converged =
      solver.solve(B, X, 1e-10, 100, itersDone, projectZero);

    INFO("Disconnected + isolated itersDone = "
         << itersDone << ", projectZero = " << projectZero);
    REQUIRE(converged);
    CHECK(itersDone < 35);
    const double relErr = (L * X - B).norm() / B.norm();
    CHECK(relErr < 1e-8);

    // Exact zero on isolated nodes
    for (size_t i = 2 * compSize; i < totalNodes; ++i) {
      for (Eigen::Index c = 0; c < 3; ++c) {
        CHECK(X(static_cast<Eigen::Index>(i), c) == 0.0);
      }
    }
  }
}

TEST_CASE("AMGSolver single/2-RHS solves and V-cycle symmetry/SPD properties",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGConfig;
  using pylimer_tools::utils::AMGSmootherType;
  using pylimer_tools::utils::AMGSolver;

  const Eigen::SparseMatrix<double> L = build3DCubicLatticeLaplacian(8, 8, 8);
  const Eigen::Index n = L.rows();

  SECTION("1-RHS and 2-RHS solves with zero columns and warm-start")
  {
    AMGSolver solver;
    solver.compute(L);

    std::mt19937_64 rng(777);
    std::normal_distribution<double> dist(0.0, 1.0);
    Eigen::MatrixXd Xtrue1(n, 1);
    for (Eigen::Index i = 0; i < n; ++i) {
      Xtrue1(i, 0) = dist(rng);
    }
    const Eigen::MatrixXd B1 = L * Xtrue1;

    Eigen::MatrixXd X1 = Eigen::MatrixXd::Zero(n, 1);
    int iters1 = 0;
    REQUIRE(solver.solve(B1, X1, 1e-10, 100, iters1));
    CHECK(iters1 < 35);
    CHECK((L * X1 - B1).norm() / B1.norm() < 1e-8);

    // 2-RHS with one non-zero and one zero column
    Eigen::MatrixXd B2 = Eigen::MatrixXd::Zero(n, 2);
    B2.col(0) = B1.col(0);

    Eigen::MatrixXd X2 = Eigen::MatrixXd::Zero(n, 2);
    int iters2 = 0;
    REQUIRE(solver.solve(B2, X2, 1e-10, 100, iters2));
    CHECK(iters2 < 35);
    CHECK((L * X2 - B2).norm() / B2.norm() < 1e-8);
    CHECK(X2.col(1).norm() == 0.0);

    // Warm-start should converge in <= 1 iteration
    int itersWarm = 0;
    REQUIRE(solver.solve(B1, X1, 1e-10, 100, itersWarm));
    CHECK(itersWarm <= 1);
  }

  SECTION("V-cycle operator M^{-1} is symmetric and positive definite")
  {
    const std::vector<AMGSmootherType> smoothers = {
      AMGSmootherType::CHEBYSHEV,
      AMGSmootherType::WEIGHTED_JACOBI,
      AMGSmootherType::SYMMETRIC_GAUSS_SEIDEL
    };

    std::mt19937_64 rng(555);
    std::normal_distribution<double> dist(0.0, 1.0);
    Eigen::MatrixXd x(n, 1);
    Eigen::MatrixXd y(n, 1);
    for (Eigen::Index i = 0; i < n; ++i) {
      x(i, 0) = dist(rng);
      y(i, 0) = dist(rng);
    }
    // Project out constant mode so x^T M^{-1} y stays O(1) instead of O(1/eps)
    x.array() -= x.mean();
    y.array() -= y.mean();

    for (const AMGSmootherType sm : smoothers) {
      AMGConfig cfg;
      cfg.smoother = sm;
      AMGSolver solver(cfg);
      solver.compute(L);

      const Eigen::MatrixXd MinvX = solver.applyVcycle(x);
      Eigen::MatrixXd MinvY(n, 1);
      solver.applyVcycle(y, MinvY);

      const double xMinvY = (x.transpose() * MinvY)(0, 0);
      const double yMinvX = (y.transpose() * MinvX)(0, 0);
      const double xMinvX = (x.transpose() * MinvX)(0, 0);
      const double yMinvY = (y.transpose() * MinvY)(0, 0);

      CHECK_THAT(xMinvY,
                 Catch::Matchers::WithinRel(yMinvX, 1e-11) ||
                   Catch::Matchers::WithinAbs(yMinvX, 1e-12));
      CHECK(xMinvX > 0.0);
      CHECK(yMinvY > 0.0);

      // Verify PCG also converges with this smoother
      const Eigen::MatrixXd B = L * x;
      Eigen::MatrixXd sol = Eigen::MatrixXd::Zero(n, 1);
      int itersDone = 0;
      REQUIRE(solver.solve(B, sol, 1e-10, 100, itersDone));
      CHECK(itersDone < 40);
      CHECK((L * sol - B).norm() / B.norm() < 1e-8);
    }
  }

  SECTION("SPD shifted Laplacian L + sigma * I")
  {
    Eigen::SparseMatrix<double> A = L;
    for (Eigen::Index i = 0; i < n; ++i) {
      A.coeffRef(i, i) += 0.05;
    }
    AMGSolver solver;
    solver.compute(A);

    std::mt19937_64 rng(888);
    std::normal_distribution<double> dist(0.0, 1.0);
    Eigen::MatrixXd B(n, 3);
    for (Eigen::Index i = 0; i < n; ++i) {
      for (Eigen::Index c = 0; c < 3; ++c) {
        B(i, c) = dist(rng);
      }
    }

    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(n, 3);
    int itersDone = 0;
    REQUIRE(solver.solve(B, X, 1e-10, 100, itersDone));
    CHECK(itersDone < 35);
    CHECK((A * X - B).norm() / B.norm() < 1e-8);
  }
}

TEST_CASE("AMGSolver validates inputs and handles degenerate matrices",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGConfig;
  using pylimer_tools::utils::AMGSolver;

  SECTION("Invalid configuration throws")
  {
    AMGConfig badCfg;
    badCfg.strengthThreshold = -0.1;
    CHECK_THROWS_AS(AMGSolver(badCfg), std::invalid_argument);

    badCfg = AMGConfig();
    badCfg.maxCoarseSize = 0;
    CHECK_THROWS_AS(AMGSolver(badCfg), std::invalid_argument);

    badCfg = AMGConfig();
    badCfg.jacobiOmega = 0.0;
    CHECK_THROWS_AS(AMGSolver(badCfg), std::invalid_argument);

    badCfg = AMGConfig();
    badCfg.smoothingSteps = 0;
    CHECK_THROWS_AS(AMGSolver(badCfg), std::invalid_argument);
  }

  SECTION("Invalid matrices throw")
  {
    AMGSolver solver;
    Eigen::SparseMatrix<double> rect(3, 4);
    CHECK_THROWS_AS(solver.compute(rect), std::invalid_argument);

    Eigen::SparseMatrix<double> empty(0, 0);
    CHECK_THROWS_AS(solver.compute(empty), std::invalid_argument);

    Eigen::SparseMatrix<double> negDiag(3, 3);
    negDiag.insert(0, 0) = -1.0;
    negDiag.insert(1, 1) = 1.0;
    negDiag.insert(2, 2) = 1.0;
    CHECK_THROWS_AS(solver.compute(negDiag), std::invalid_argument);
  }

  SECTION("Calling solve or applyVcycle before compute throws")
  {
    AMGSolver solver;
    const Eigen::MatrixXd B = Eigen::MatrixXd::Ones(4, 1);
    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(4, 1);
    int iters = 0;
    CHECK_THROWS_AS(solver.applyVcycle(B), std::invalid_argument);
    CHECK_THROWS_AS(solver.solve(B, X, 1e-8, 10, iters), std::invalid_argument);
  }

  SECTION("All-zero matrix (all isolated nodes) solves zero RHS cleanly")
  {
    Eigen::SparseMatrix<double> zeroMat(10, 10);
    AMGSolver solver;
    solver.compute(zeroMat);
    REQUIRE(solver.numIsolatedNodes() == 10);
    const Eigen::MatrixXd B = Eigen::MatrixXd::Zero(10, 2);
    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(10, 2);
    int iters = 0;
    REQUIRE(solver.solve(B, X, 1e-8, 10, iters));
    CHECK(iters == 0);
    CHECK(X.norm() == 0.0);
  }
}

TEST_CASE("AMGSolver reports its hierarchy", "[AMGSolver]")
{
  using pylimer_tools::utils::AMGConfig;
  using pylimer_tools::utils::AMGSolver;

  const Eigen::SparseMatrix<double> L =
    build3DCubicLatticeLaplacian(16, 16, 16);
  AMGConfig cfg;
  cfg.maxCoarseSize = 100;
  cfg.smoothProlongator = GENERATE(false, true);
  AMGSolver solver(cfg);
  solver.compute(L);

  const std::vector<Eigen::Index> sizes = solver.levelSizes();
  REQUIRE(sizes.size() >= 3);
  CHECK(sizes.size() == solver.numLevels());
  CHECK(sizes.front() == L.rows());
  CHECK(sizes.back() <= 100);
  CHECK(std::is_sorted(sizes.rbegin(), sizes.rend()));

  cfg.maxLevels = 2;
  AMGSolver twoLevels(cfg);
  twoLevels.compute(L);
  CHECK(twoLevels.levelSizes() ==
        std::vector<Eigen::Index>(sizes.begin(), sizes.begin() + 2));

  // the solver can be reused, also for smaller matrices
  const Eigen::SparseMatrix<double> small =
    build3DCubicLatticeLaplacian(3, 3, 3);
  solver.compute(small);
  CHECK(solver.levelSizes() == std::vector<Eigen::Index>{ 27 });
  const AMGSolver moved = std::move(solver);
  CHECK(moved.size() == 27);
}

TEST_CASE("AMGSolver smoothing steps take effect with every smoother",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGConfig;
  using pylimer_tools::utils::AMGSmootherType;
  using pylimer_tools::utils::AMGSolver;

  const Eigen::SparseMatrix<double> L =
    build3DCubicLatticeLaplacian(14, 14, 14);
  Eigen::MatrixXd B(L.rows(), 1);
  std::mt19937_64 rng(3);
  std::normal_distribution<double> dist(0.0, 1.0);
  for (Eigen::Index i = 0; i < B.rows(); ++i) {
    B(i, 0) = dist(rng);
  }
  B.array() -= B.mean();

  AMGConfig cfg;
  cfg.smoother = GENERATE(AMGSmootherType::CHEBYSHEV,
                          AMGSmootherType::WEIGHTED_JACOBI,
                          AMGSmootherType::SYMMETRIC_GAUSS_SEIDEL);
  std::vector<int> iterations;
  for (const int steps : { 1, 6 }) {
    cfg.smoothingSteps = steps;
    AMGSolver solver(cfg);
    solver.compute(L);
    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(L.rows(), 1);
    iterations.push_back(0);
    REQUIRE(solver.solve(B, X, 1e-10, 200, iterations.back()));
    CHECK((L * X - B).norm() < 1e-9 * B.norm());
  }
  CHECK(iterations[1] < iterations[0]);
}

TEST_CASE("AMGSolver accepts Eigen::Ref views and preserves thread count "
          "concurrently",
          "[AMGSolver]")
{
  using pylimer_tools::utils::AMGSolver;

  const Eigen::SparseMatrix<double> L = build3DCubicLatticeLaplacian(8, 8, 8);
  const Eigen::Index n = L.rows();

  SECTION("Non-owning column-slice Ref arguments")
  {
    AMGSolver solver;
    solver.compute(L);

    std::mt19937_64 rng(42);
    std::normal_distribution<double> dist(0.0, 1.0);
    Eigen::MatrixXd Xtrue(n, 4);
    for (Eigen::Index c = 0; c < 4; ++c) {
      for (Eigen::Index i = 0; i < n; ++i) {
        Xtrue(i, c) = dist(rng);
      }
    }
    const Eigen::MatrixXd B = L * Xtrue;
    Eigen::MatrixXd X = Eigen::MatrixXd::Zero(n, 4);
    int iters = 0;
    REQUIRE(
      solver.solve(B.middleCols(1, 2), X.middleCols(1, 2), 1e-10, 100, iters));
    CHECK((L * X.middleCols(1, 2) - B.middleCols(1, 2)).norm() /
            B.middleCols(1, 2).norm() <
          1e-8);
    CHECK(X.col(0).norm() == 0.0);
    CHECK(X.col(3).norm() == 0.0);

    // Mismatched output size throws
    Eigen::MatrixXd badX = Eigen::MatrixXd::Zero(n, 1);
    CHECK_THROWS_AS(solver.solve(B.middleCols(1, 2), badX, 1e-10, 10, iters),
                    std::invalid_argument);
    CHECK_THROWS_AS(solver.applyVcycle(B.middleCols(1, 2), badX),
                    std::invalid_argument);
  }

  SECTION("Concurrent multi-threaded solves preserve omp_get_max_threads()")
  {
#ifdef OPENMP_FOUND
    const int initialMaxThreads = omp_get_max_threads();
#else
    const int initialMaxThreads = 1;
#endif
    constexpr size_t kNumThreads = 4;
    std::atomic<bool> allOk{ true };
    std::atomic<bool> threadsStable{ true };

    std::vector<std::thread> workers;
    workers.reserve(kNumThreads);
    for (size_t t = 0; t < kNumThreads; ++t) {
      workers.emplace_back([&, t]() {
        AMGSolver localSolver;
        localSolver.compute(L);
        Eigen::MatrixXd xTrue(n, 1);
        std::mt19937_64 rng(1000 + t);
        std::normal_distribution<double> dist(0.0, 1.0);
        for (Eigen::Index i = 0; i < n; ++i) {
          xTrue(i, 0) = dist(rng);
        }
        const Eigen::MatrixXd b = L * xTrue;
        Eigen::MatrixXd x = Eigen::MatrixXd::Zero(n, 1);
        for (int iter = 0; iter < 10; ++iter) {
          x.setZero();
          int itersDone = 0;
          const bool ok = localSolver.solve(b, x, 1e-9, 100, itersDone);
          if (!ok || (L * x - b).norm() / b.norm() > 1e-7) {
            allOk.store(false);
          }
#ifdef OPENMP_FOUND
          if (omp_get_max_threads() != initialMaxThreads) {
            threadsStable.store(false);
          }
#endif
        }
      });
    }
    for (std::thread& w : workers) {
      w.join();
    }

    CHECK(allOk.load());
    CHECK(threadsStable.load());
#ifdef OPENMP_FOUND
    CHECK(omp_get_max_threads() == initialMaxThreads);
#endif
  }
}
