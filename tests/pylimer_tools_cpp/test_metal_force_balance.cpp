#ifdef USE_METAL

#include "../../src/pylimer_tools_cpp/sim/MetalForceBalanceSolver.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <cmath>
#include <cstdint>
#include <exception>
#include <numeric>
#include <thread>
#include <vector>

namespace pcm = pylimer_tools::sim::mehp;

namespace {

/** A chain with some shortcuts; `shift` = 0 yields a singular Laplacian */
Eigen::SparseMatrix<double>
makeLaplacian(const int numNodes, const double shift)
{
  std::vector<Eigen::Triplet<double>> triplets;
  const auto addSpring = [&](const int a, const int b) {
    triplets.emplace_back(a, b, -1.0);
    triplets.emplace_back(b, a, -1.0);
    triplets.emplace_back(a, a, 1.0);
    triplets.emplace_back(b, b, 1.0);
  };
  for (int i = 0; i + 1 < numNodes; ++i) {
    addSpring(i, i + 1);
    if (i % 5 == 0 && i + 7 < numNodes) {
      addSpring(i, i + 7);
    }
    triplets.emplace_back(i, i, shift);
  }
  triplets.emplace_back(numNodes - 1, numNodes - 1, shift);
  Eigen::SparseMatrix<double> laplacian(numNodes, numNodes);
  laplacian.setFromTriplets(triplets.begin(), triplets.end());
  laplacian.makeCompressed();
  return laplacian;
}

/** Forces without a net component, for which a Laplacian has a solution */
Eigen::VectorXd
makeBalancedForces(const int numNodes)
{
  Eigen::VectorXd b(3 * numNodes);
  for (Eigen::Index i = 0; i < b.size(); ++i) {
    b[i] = std::sin(0.7 * static_cast<double>(i + numNodes));
  }
  Eigen::Map<Eigen::Matrix3Xd> forces(b.data(), 3, numNodes);
  forces.colwise() -= forces.rowwise().mean().eval();
  return b;
}

double
relativeResidual(const Eigen::SparseMatrix<double>& A,
                 const Eigen::VectorXd& b,
                 const Eigen::VectorXd& x)
{
  return (pcm::computeScalarMatrixVector3D_f64(A, x) - b).norm() / b.norm();
}

/** Springs along the chain together with the arrays they refer to */
struct ChainSprings
{
  std::vector<int> from;
  std::vector<int> to;
  std::vector<double> boxOffset;
  std::vector<double> contourLength;

  explicit ChainSprings(const int numNodes)
    : from(static_cast<size_t>(numNodes - 1))
    , to(static_cast<size_t>(numNodes - 1))
    , boxOffset(static_cast<size_t>(3 * (numNodes - 1)), 0.0)
    , contourLength(static_cast<size_t>(numNodes - 1), 1.0)
  {
    std::iota(from.begin(), from.end(), 0);
    std::iota(to.begin(), to.end(), 1);
  }

  [[nodiscard]] pcm::SpringRelaxationData view(
    const double breakingThreshold,
    const double inactiveCutoff) const
  {
    pcm::SpringRelaxationData data;
    data.springIndexA = from.data();
    data.springIndexB = to.data();
    data.springBoxOffset = boxOffset.data();
    data.springContourLength = contourLength.data();
    data.numSprings = from.size();
    data.breakingThreshold = breakingThreshold;
    data.inactiveCutoff = inactiveCutoff;
    return data;
  }
};

} // namespace

TEST_CASE("Metal force balance solves can run concurrently", "[Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  struct Problem
  {
    Eigen::SparseMatrix<double> A;
    Eigen::VectorXd b;
    ChainSprings springs;
    uint32_t expectedBroken;
  };
  constexpr double kTolerance = 1e-4;
  constexpr double kBreakingThreshold = 1.0;

  std::vector<Problem> problems;
  for (const int numNodes : { 400, 900, 1700, 3100 }) {
    Problem problem{ makeLaplacian(numNodes, 0.1),
                     makeBalancedForces(numNodes),
                     ChainSprings(numNodes),
                     0 };
    const pcm::GpuRelaxationStepResult serial =
      pcm::runGpuRelaxationStep(problem.A,
                                problem.b,
                                kTolerance,
                                1000,
                                problem.springs.view(kBreakingThreshold, 0.0),
                                Eigen::VectorXd(),
                                false,
                                true,
                                -1,
                                false);
    REQUIRE(relativeResidual(problem.A, problem.b, serial.solutionCoordinates) <
            1e-3);
    problem.expectedBroken = serial.numBroken;
    REQUIRE(problem.expectedBroken > 0);
    problems.push_back(std::move(problem));
  }

  // Catch2's assertions are not thread-safe
  std::vector<int> failures(problems.size(), 0);
  std::vector<std::exception_ptr> exceptions(problems.size());
  std::vector<std::thread> threads;
  for (size_t p = 0; p < problems.size(); ++p) {
    threads.emplace_back([&, p]() {
      try {
        const Problem& problem = problems[p];
        for (int repetition = 0; repetition < 15; ++repetition) {
          const pcm::GpuRelaxationStepResult result = pcm::runGpuRelaxationStep(
            problem.A,
            problem.b,
            kTolerance,
            1000,
            problem.springs.view(kBreakingThreshold, 0.0),
            Eigen::VectorXd(),
            false,
            true,
            -1,
            false);
          const bool isCorrect =
            relativeResidual(problem.A, problem.b, result.solutionCoordinates) <
              1e-3 &&
            result.numBroken == problem.expectedBroken;
          failures[p] += isCorrect ? 0 : 1;
        }
      } catch (...) {
        exceptions[p] = std::current_exception();
      }
    });
  }
  for (std::thread& thread : threads) {
    thread.join();
  }
  for (size_t p = 0; p < problems.size(); ++p) {
    CHECK(exceptions[p] == nullptr);
    CHECK(failures[p] == 0);
  }
}

TEST_CASE("Metal spring evaluation respects self-springs and detached springs",
          "[Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  Eigen::VectorXd coordinates(6);
  coordinates << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;

  // a loop through the periodic box, a local loop, a regular spring, and
  // a (partially) detached spring
  ChainSprings springs(6);
  springs.from = { 0, 1, 0, -1, -1 };
  springs.to = { 0, 1, 1, -1, 1 };
  springs.boxOffset[0] = 10.0;
  springs.boxOffset[9] = 10.0;
  springs.boxOffset[12] = 10.0;
  pcm::SpringRelaxationData data = springs.view(5.0, 0.1);

  const pcm::SpringEvaluationResult tracked =
    pcm::evaluateSpringStrainAndInactivityMetal(coordinates, data);
  CHECK(tracked.springFlags == std::vector<uint32_t>{ 1, 2, 0, 0, 0 });
  CHECK(tracked.numBroken == 1);
  CHECK(tracked.numInactive == 1);
  CHECK(tracked.totalFlagged == 2);

  data.assumeBoxLargeEnough = true;
  const pcm::SpringEvaluationResult minimumImage =
    pcm::evaluateSpringStrainAndInactivityMetal(coordinates, data);
  CHECK(minimumImage.springFlags == std::vector<uint32_t>{ 2, 2, 0, 0, 0 });
  CHECK(minimumImage.numBroken == 0);
}

TEST_CASE("Metal relaxation step reports convergence of the final solution",
          "[Metal]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }

  constexpr double kTolerance = 1e-8;
  // singular systems can only be rescued by CG; the large one is not
  // factorized for its size
  for (const double shift : { 0.01, 0.0 }) {
    for (const int numNodes : { 200, 6000 }) {
      if (shift == 0.0 && numNodes == 6000) {
        continue; // too ill-conditioned for a quick test
      }
      const Eigen::SparseMatrix<double> A = makeLaplacian(numNodes, shift);
      const Eigen::VectorXd b = makeBalancedForces(numNodes);
      const ChainSprings springs(numNodes);
      // the CPU fallback is granted as many iterations as the GPU
      const int maxIterations = (numNodes == 6000 || shift == 0.0) ? 700 : 3;
      CAPTURE(shift, numNodes);

      const pcm::GpuRelaxationStepResult rescued =
        pcm::runGpuRelaxationStep(A,
                                  b,
                                  kTolerance,
                                  maxIterations,
                                  springs.view(0.0, 0.0),
                                  Eigen::VectorXd(),
                                  shift == 0.0,
                                  true,
                                  -1,
                                  true);
      CHECK(rescued.converged);
      CHECK(relativeResidual(A, b, rescued.solutionCoordinates) <= kTolerance);

      const pcm::GpuRelaxationStepResult aborted =
        pcm::runGpuRelaxationStep(A,
                                  b,
                                  kTolerance,
                                  3,
                                  springs.view(0.0, 0.0),
                                  Eigen::VectorXd(),
                                  shift == 0.0,
                                  true,
                                  -1,
                                  false);
      CHECK_FALSE(aborted.converged);
      CHECK(aborted.solverIterations == 3);
    }
  }
}

TEST_CASE("Metal force balance handles uncompressed CSR and spring breaking "
          "margin",
          "[Metal][MEHPSimulator]")
{
  if (!pcm::isMetalAvailable()) {
    SKIP("Metal is unavailable on this machine");
  }

  SECTION("Uncompressed sparse matrix matches compressed solve and SpMV")
  {
    Eigen::SparseMatrix<double> A(6, 6);
    A.reserve(Eigen::VectorXi::Constant(6, 4));
    for (int i = 0; i < 6; ++i) {
      A.insert(i, i) = 4.0;
      if (i + 1 < 6) {
        A.insert(i, i + 1) = -1.0;
        A.insert(i + 1, i) = -1.0;
      }
    }
    REQUIRE_FALSE(A.isCompressed());

    Eigen::VectorXd x = Eigen::VectorXd::LinSpaced(18, -1.0, 2.0);
    const Eigen::VectorXd yCpu = pcm::computeScalarMatrixVector3D_f64(A, x);
    Eigen::SparseMatrix<double> compressedA = A;
    compressedA.makeCompressed();
    const Eigen::VectorXd yRef =
      pcm::computeScalarMatrixVector3D_f64(compressedA, x);
    CHECK(yCpu.isApprox(yRef, 1e-12));

    int iters = 0;
    const Eigen::VectorXd sol =
      pcm::solveSLEMetalCG3D(A, yRef, 1e-6, 500, iters);
    CHECK(relativeResidual(compressedA, yRef, sol) <= 1e-5);
  }

  SECTION("Solutions do not depend on the units of the system")
  {
    Eigen::SparseMatrix<double> A(6, 6);
    for (int i = 0; i < 6; ++i) {
      A.insert(i, i) = 4.0;
      if (i + 1 < 6) {
        A.insert(i, i + 1) = -1.0;
        A.insert(i + 1, i) = -1.0;
      }
    }
    A.makeCompressed();
    const double matrixScale = GENERATE(1e-20, 1e-12, 1.0, 1e12);
    const double lengthScale = GENERATE(1e-9, 1.0, 1e9);
    CAPTURE(matrixScale, lengthScale);
    const Eigen::SparseMatrix<double> scaledA = matrixScale * A;

    // without the CPU, which would hide that the GPU failed
    int iters = 0;
    const Eigen::VectorXd x3D =
      lengthScale * Eigen::VectorXd::LinSpaced(18, -1.0, 2.0);
    const Eigen::VectorXd b3D =
      pcm::computeScalarMatrixVector3D_f64(scaledA, x3D);
    for (const int pinnedNode : { -1, 0 }) {
      CAPTURE(pinnedNode);
      const Eigen::VectorXd initialX = pinnedNode < 0 ? Eigen::VectorXd() : x3D;
      CHECK(pcm::solveSLEMetalCG3D(scaledA,
                                   b3D,
                                   1e-5,
                                   500,
                                   iters,
                                   initialX,
                                   false,
                                   true,
                                   pinnedNode,
                                   false)
              .isApprox(x3D, 1e-4));
    }

    const Eigen::VectorXd x1D =
      lengthScale * Eigen::VectorXd::LinSpaced(6, -1.0, 2.0);
    CHECK(pcm::solveSLEMetalCG(
            scaledA, scaledA * x1D, 1e-5, 500, iters, {}, false, true, false)
            .isApprox(x1D, 1e-4));
  }

  SECTION("Spring breaking uses conservative float32 margin")
  {
    // Spring length = 1.0, contour = 1.0 -> weightedLen = 1.0
    // Threshold just above 1.0 within 1e-4 margin should be flagged
    Eigen::VectorXd coords(6);
    coords << 0.0, 0.0, 0.0, 1.0, 0.0, 0.0;
    const int idxA[1] = { 0 };
    const int idxB[1] = { 1 };
    const double offsets[3] = { 0.0, 0.0, 0.0 };
    const double contours[1] = { 1.0 };

    pcm::SpringRelaxationData data;
    data.springIndexA = idxA;
    data.springIndexB = idxB;
    data.springBoxOffset = offsets;
    data.springContourLength = contours;
    data.numSprings = 1;
    data.breakingThreshold = 1.00005;
    data.inactiveCutoff = 0.0;
    data.is2D = false;
    data.assumeBoxLargeEnough = false;

    const pcm::SpringEvaluationResult res =
      pcm::evaluateSpringStrainAndInactivityMetal(coords, data);
    CHECK(res.numBroken == 1);
    CHECK(res.totalFlagged == 1);
  }
}

#endif
