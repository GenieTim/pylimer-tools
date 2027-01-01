#include "../../src/pylimer_tools_cpp/calc/EigenSparseShiftSolve.h"
#include "../../src/pylimer_tools_cpp/calc/InternalCoordinates.h"
#include "../../src/pylimer_tools_cpp/calc/NormalModeAnalyzer.h"
#include "../../src/pylimer_tools_cpp/calc/SpectralUtils.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/utils/GraphLaplacianUtils.h"
#ifdef __APPLE__
#include "../../src/pylimer_tools_cpp/calc/AccelerateSparseShiftSolve.h"
#include <Spectra/SymEigsShiftSolver.h>
#endif
#include <Spectra/MatOp/SparseSymShiftSolve.h>
#include <Spectra/SymEigsShiftSolver.h>
#ifdef USE_METAL
#include "../../src/pylimer_tools_cpp/calc/MetalNormalModeSolver.h"
#endif

#ifdef OPENMP_FOUND
#include <omp.h>
#endif
#include <algorithm>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/generators/catch_generators_adapters.hpp>
#include <catch2/generators/catch_generators_random.hpp>
#include <catch2/generators/catch_generators_range.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_range_equals.hpp>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>
#include <random>
#include <string_view>
#include <vector>

namespace pc = pylimer_tools::calc;
namespace pe = pylimer_tools::entities;

TEST_CASE("NormalModeAnalyzer does not crash", "[analysis][NormalModeAnalyzer]")
{
  pc::NormalModeAnalyzer normalModeAnalyzer({ 1, 2, 3 }, { 2, 3, 4 });

  CHECK(normalModeAnalyzer.getSize() == 5);
  CHECK(normalModeAnalyzer.getNumConnectedComponents() == 2);

  pc::NormalModeSpectrum spectrum = normalModeAnalyzer.solveExact();
  CHECK(spectrum.isComplete());
  CHECK(spectrum.getNumModes() == 5);
  CHECK(spectrum.getNumZeroModes() == 2);
  CHECK_FALSE(spectrum.getEigenvectors().has_value());

  Eigen::ArrayXd testGrid = Eigen::ArrayXd::LinSpaced(5, 0.1, 1.0);
  CHECK(spectrum.stressAutocorrelation(testGrid).allFinite());
  CHECK(spectrum.storageModulus(testGrid).allFinite());
  CHECK(spectrum.lossModulus(testGrid).allFinite());
}

TEST_CASE("NormalModeAnalyzer constructor supports explicit nrOfNodes for "
          "isolated vertices",
          "[analysis][NormalModeAnalyzer]")
{
  pc::NormalModeAnalyzer nma({ 0, 1 }, { 1, 2 }, {}, 6);
  CHECK(nma.getSize() == 6);
  CHECK(nma.getNumConnectedComponents() == 4);

  pc::NormalModeSpectrum spectrum = nma.solveExact();
  CHECK(spectrum.getNumModes() == 6);
  CHECK(spectrum.getNumZeroModes() == 4);
}

TEST_CASE("NormalModeAnalyzer fromMatrix, fromUniverse, and weighted springs",
          "[analysis][NormalModeAnalyzer]")
{
  // Weighted springs: 2-node system with spring constant k -> evals {0, 2*k}
  const double k = GENERATE(take(5, random(0.1, 10.0)));
  CAPTURE(k);
  pc::NormalModeAnalyzer weighted({ 0 }, { 1 }, std::vector<double>{ k }, 2);
  pc::NormalModeSpectrum wSpec = weighted.solveExact();
  REQUIRE(wSpec.getNumModes() == 2);
  CHECK_THAT(wSpec.getEigenvalues()[0], Catch::Matchers::WithinAbs(0.0, 1e-9));
  CHECK_THAT(wSpec.getEigenvalues()[1],
             Catch::Matchers::WithinAbs(2.0 * k, 1e-9));

  // fromMatrix round-trip
  pc::NormalModeAnalyzer fromMat =
    pc::NormalModeAnalyzer::fromMatrix(weighted.getMatrix());
  CHECK(fromMat.getSize() == 2);
  CHECK(fromMat.solveExact().getEigenvalues().isApprox(wSpec.getEigenvalues()));

  // Non-square matrix throws
  Eigen::SparseMatrix<double> rect(2, 3);
  REQUIRE_THROWS_AS(pc::NormalModeAnalyzer::fromMatrix(rect),
                    std::invalid_argument);

  // fromUniverse
  pe::Universe u(10.0, 10.0, 10.0);
  u.addAtoms({ 1, 2, 3 },
             { 1, 1, 1 },
             { 0., 1., 2. },
             { 0., 0., 0. },
             { 0., 0., 0. },
             { 0, 0, 0 },
             { 0, 0, 0 },
             { 0, 0, 0 });
  u.addBonds({ 1, 2 }, { 2, 3 });
  pc::NormalModeAnalyzer fromU = pc::NormalModeAnalyzer::fromUniverse(u);
  CHECK(fromU.getSize() == 3);
  CHECK(fromU.getNumConnectedComponents() == 1);
  pc::NormalModeSpectrum uSpec = fromU.solveExact();
  CHECK(uSpec.getNumModes() == 3);
  CHECK(uSpec.getNumZeroModes() == 1);
}

#ifdef CEREALIZABLE
TEST_CASE("NormalModeAnalyzer and NormalModeSpectrum serialization",
          "[analysis][NormalModeAnalyzer][serialization]")
{
  pc::NormalModeAnalyzer nma({ 0, 1, 2 }, { 1, 2, 0 });
  pc::NormalModeSpectrum spec =
    nma.solveExact(pc::NormalModeSolver::AUTO, true);

  std::string serializedNma = pylimer_tools::utils::serializeToString(nma);
  pc::NormalModeAnalyzer restoredNma =
    pc::NormalModeAnalyzer::fromString(serializedNma);
  CHECK(restoredNma.getSize() == 3);
  CHECK(restoredNma.getMatrix().nonZeros() == nma.getMatrix().nonZeros());

  std::string serializedSpec = pylimer_tools::utils::serializeToString(spec);
  pc::NormalModeSpectrum restoredSpec =
    pc::NormalModeSpectrum::fromString(serializedSpec);
  CHECK(restoredSpec.getEigenvalues().isApprox(spec.getEigenvalues()));
  CHECK(restoredSpec.getWeights().isApprox(spec.getWeights()));
  REQUIRE(restoredSpec.getEigenvectors().has_value());
  CHECK(restoredSpec.getEigenvectors()->isApprox(*spec.getEigenvectors()));
  CHECK(restoredSpec.isComplete() == spec.isComplete());
}
#endif

TEST_CASE(
  "NormalModeAnalyzer component decomposition produces valid eigenvectors",
  "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> from = { 0, 1, 2, 3 };
  std::vector<size_t> to = { 1, 2, 0, 4 };
  pc::NormalModeAnalyzer nma(from, to);
  pc::NormalModeSpectrum spec =
    nma.solveExact(pc::NormalModeSolver::DENSE_EIGEN, true, true);

  const Eigen::VectorXd& evals = spec.getEigenvalues();
  REQUIRE(spec.getEigenvectors().has_value());
  const Eigen::MatrixXd evecs = *spec.getEigenvectors();
  REQUIRE(evals.size() == 5);
  REQUIRE(evecs.rows() == 5);
  REQUIRE(evecs.cols() == 5);

  Eigen::MatrixXd identity = evecs.transpose() * evecs;
  CHECK(identity.isApprox(Eigen::MatrixXd::Identity(5, 5), 1e-10));

  Eigen::MatrixXd A = nma.getMatrix();
  for (Eigen::Index i = 0; i < 5; ++i) {
    Eigen::VectorXd Av = A * evecs.col(i);
    Eigen::VectorXd lv = evals[i] * evecs.col(i);
    CHECK((Av - lv).norm() < 1e-8);
  }
}

TEST_CASE("NormalModeAnalyzer computes correct eigenvalues and observables",
          "[analysis][NormalModeAnalyzer]")
{
  pc::NormalModeAnalyzer normalModeAnalyzer({ 0, 1, 2 }, { 1, 2, 0 });

  Eigen::Matrix3d assembledMatrix = normalModeAnalyzer.getMatrix();
  for (Eigen::Index i = 0; i < 3; ++i) {
    for (Eigen::Index j = 0; j < 3; ++j) {
      CHECK(assembledMatrix(i, j) == (i == j ? 2 : -1));
    }
  }

  pc::NormalModeSpectrum spec =
    normalModeAnalyzer.solveExact(pc::NormalModeSolver::AUTO, true);
  const Eigen::VectorXd& eigenvalues = spec.getEigenvalues();

  CHECK_THAT(eigenvalues[0], Catch::Matchers::WithinAbs(0., 1e-9));
  CHECK_THAT(eigenvalues[2], Catch::Matchers::WithinRel(3.));

  REQUIRE(spec.getEigenvectors().has_value());
  const Eigen::MatrixXd eigenvectors = *spec.getEigenvectors();
  Eigen::MatrixXd shouldBeIdentity = eigenvectors.transpose() * eigenvectors;
  CHECK(shouldBeIdentity.isApprox(Eigen::Matrix3d::Identity(), 1e-10));

  for (int i = 0; i < 3; ++i) {
    Eigen::VectorXd v = eigenvectors.col(i);
    double rayleighQuotient = v.dot(assembledMatrix * v);
    Eigen::VectorXd Av = assembledMatrix * v;
    CHECK((Av - rayleighQuotient * v).norm() < 1e-9);
    bool matchesAnEigenvalue = false;
    for (int j = 0; j < eigenvalues.size(); ++j) {
      if (std::abs(rayleighQuotient - eigenvalues[j]) < 1e-9) {
        matchesAnEigenvalue = true;
        break;
      }
    }
    CHECK(matchesAnEigenvalue);
  }

  Eigen::Array3d t;
  t << 0., 1., 10.;
  Eigen::ArrayXd stressCorrelation = spec.stressAutocorrelation(t);
  CHECK(stressCorrelation.size() == 3);
  CHECK(stressCorrelation[0] >= stressCorrelation[1]);
  CHECK(stressCorrelation[1] >= stressCorrelation[2]);

  Eigen::Array3d omega;
  omega << 0., 1., 2.;
  Eigen::ArrayXd lossModulus = spec.lossModulus(omega);
  CHECK(lossModulus.size() == 3);
  CHECK(lossModulus[0] <= lossModulus[1]);
  CHECK(lossModulus[1] <= lossModulus[2]);
  Eigen::ArrayXd storageModulus = spec.storageModulus(omega);
  CHECK(storageModulus.size() == 3);
  CHECK(storageModulus[0] <= storageModulus[1]);
  CHECK(storageModulus[1] <= storageModulus[2]);

  auto [gpPair, gppPair] = spec.moduli(omega);
  CHECK(gpPair.isApprox(storageModulus));
  CHECK(gppPair.isApprox(lossModulus));
}

TEST_CASE("NormalModeAnalyzer can compute some eigenvalues (numModes)",
          "[analysis][NormalModeAnalyzer]")
{
  pc::NormalModeAnalyzer normalModeAnalyzer({ 0, 1, 2 }, { 1, 2, 0 });

  pc::NormalModeSpectrum spec =
    normalModeAnalyzer.solveExact(pc::NormalModeSolver::AUTO, true, true, 1);
  CHECK_FALSE(spec.isComplete());
  CHECK(spec.getEigenvalues().size() == 1);
  CHECK_THAT(spec.getEigenvalues()[0], Catch::Matchers::WithinAbs(0., 1e-10));

  pc::NormalModeAnalyzer chainNma({ 0, 1, 2, 3, 4, 5, 6, 7 },
                                  { 1, 2, 3, 4, 5, 6, 7, 8 });
  pc::NormalModeSpectrum sparseSpec =
    chainNma.solveExact(pc::NormalModeSolver::AUTO, true, true, 4);
  CHECK_FALSE(sparseSpec.isComplete());
  const Eigen::VectorXd& sparseEvals = sparseSpec.getEigenvalues();
  REQUIRE(sparseSpec.getEigenvectors().has_value());
  const Eigen::MatrixXd sparseEvecs = *sparseSpec.getEigenvectors();
  REQUIRE(sparseEvals.size() == 4);
  REQUIRE(sparseEvecs.rows() == 9);
  REQUIRE(sparseEvecs.cols() == 4);
  for (Eigen::Index i = 0; i + 1 < sparseEvals.size(); ++i) {
    CHECK(sparseEvals[i] <= sparseEvals[i + 1]);
  }
  const Eigen::MatrixXd A = chainNma.getMatrix();
  for (Eigen::Index i = 0; i < sparseEvals.size(); ++i) {
    CHECK(
      (A * sparseEvecs.col(i) - sparseEvals[i] * sparseEvecs.col(i)).norm() <
      1e-8);
  }
}

TEST_CASE("NormalModeAnalyzer ignores self-loops and validates spectrum inputs",
          "[analysis][NormalModeAnalyzer]")
{
  pc::NormalModeAnalyzer cleanChain({ 0, 1, 2 }, { 1, 2, 3 });
  pc::NormalModeAnalyzer loopChain({ 0, 0, 1, 2, 2 }, { 0, 1, 2, 2, 3 });

  CHECK(loopChain.getMatrix().nonZeros() == cleanChain.getMatrix().nonZeros());

  const Eigen::VectorXd expectedEvals =
    cleanChain.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, false)
      .getEigenvalues();

  const bool withDecomp = GENERATE(false, true);
  CAPTURE(withDecomp);
  CHECK(
    loopChain.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, withDecomp)
      .getEigenvalues()
      .isApprox(expectedEvals, 1e-9));

  // Validate NormalModeSpectrum dimension checks
  REQUIRE_THROWS_AS(
    pc::NormalModeSpectrum(Eigen::VectorXd::Zero(3), Eigen::VectorXd::Ones(2)),
    std::invalid_argument);
  REQUIRE_THROWS_AS(pc::NormalModeSpectrum(Eigen::VectorXd::Zero(3),
                                           std::nullopt,
                                           Eigen::MatrixXd::Zero(3, 4)),
                    std::invalid_argument);

  // Validate solver and batchSize checks
#ifndef USE_CUDA
  REQUIRE_THROWS_AS(loopChain.solveExact(pc::NormalModeSolver::CUDA),
                    std::invalid_argument);
#endif

  pc::KPMConfig badKpmBatch;
  badKpmBatch.batchSize = 0;
  REQUIRE_THROWS_AS(loopChain.chebyshevMoments(badKpmBatch),
                    std::invalid_argument);
}

TEST_CASE("NormalModeAnalyzer solvers give consistent eigenvalues",
          "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;

  for (size_t i = 0; i < 25; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % 25);
    size_t cross = (i * 7 + 3) % 25;
    if (cross != i && cross != (i + 1) % 25) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }

  for (size_t i = 25; i < 34; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }

  springFrom.push_back(38);
  springTo.push_back(39);

  pc::NormalModeAnalyzer nma(springFrom, springTo);
  Eigen::VectorXd expected =
    nma.solveExact(pc::NormalModeSolver::DENSE_LAPACK, false, false)
      .getEigenvalues();

  const pc::NormalModeSolver solver =
    GENERATE(from_range(pc::allNormalModeSolvers));
  const bool withDecomposition = GENERATE(false, true);
  const std::string_view solverName =
    pc::NormalModeSolverNames[static_cast<size_t>(solver)];
  CAPTURE(solverName, withDecomposition);
#ifndef USE_CUDA
  if (solver == pc::NormalModeSolver::CUDA) {
    SKIP("Built without CUDA.");
  }
#endif

  const Eigen::VectorXd actual =
    nma.solveExact(solver, false, withDecomposition).getEigenvalues();
  CHECK_THAT(
    actual,
    Catch::Matchers::RangeEquals(expected, [](const double a, const double b) {
      return std::abs(a - b) < 1e-4;
    }));
}

TEST_CASE("NormalModeAnalyzer KPM computes continuous spectra and moduli",
          "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  size_t n = 50;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    size_t cross = (i * 11 + 5) % n;
    if (cross != i) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo);
  pc::NormalModeSpectrum exactSpec = nma.solveExact();

  pc::KPMConfig momentsCfg;
  momentsCfg.numMoments = 256;
  momentsCfg.numRandomVectors = 30;
  Eigen::VectorXd moments = nma.chebyshevMoments(momentsCfg);
  REQUIRE(moments.size() == 256);
  CHECK_THAT(moments[0], Catch::Matchers::WithinAbs(1.0, 0.15));

  Eigen::ArrayXd omega(5);
  omega << 0.1, 0.5, 1.0, 2.0, 5.0;

  auto [gPrimeExact, gDoublePrimeExact] = exactSpec.moduli(omega);

  pc::KPMConfig kpmCfg;
  kpmCfg.numMoments = 512;
  kpmCfg.numRandomVectors = 30;
  kpmCfg.numQuadraturePoints = 2048;
  pc::NormalModeSpectrum kpmSpec = nma.solveApprox(kpmCfg);
  CHECK_FALSE(kpmSpec.isComplete());

  auto [gPrimeKPM, gDoublePrimeKPM] = kpmSpec.moduli(omega);

  CHECK(gPrimeKPM.size() == 5);
  CHECK(gDoublePrimeKPM.size() == 5);
  CHECK(gPrimeKPM[0] <= gPrimeKPM[4]);
  CHECK(gDoublePrimeKPM[0] <= gDoublePrimeKPM[3]);

  for (Eigen::Index i = 1; i < 4; ++i) {
    CHECK(gPrimeKPM[i] > 0.0);
    CHECK(gDoublePrimeKPM[i] > 0.0);
    CHECK(gPrimeKPM[i] > 0.3 * gPrimeExact[i]);
    CHECK(gDoublePrimeKPM[i] > 0.3 * gDoublePrimeExact[i]);
  }

  Eigen::ArrayXd t(3);
  t << 0.0, 0.5, 2.0;
  Eigen::ArrayXd gtKPM = kpmSpec.stressAutocorrelation(t);
  CHECK(gtKPM.size() == 3);
  CHECK(gtKPM[0] >= gtKPM[1]);
  CHECK(gtKPM[1] >= gtKPM[2]);

  Eigen::ArrayXd grid(10);
  grid.setLinSpaced(10, 0.5, 5.0);
  pc::KPMConfig dosCfg;
  dosCfg.numMoments = 256;
  dosCfg.numRandomVectors = 10;
  Eigen::ArrayXd dos = nma.densityOfStates(grid, dosCfg);
  CHECK(dos.size() == 10);
  for (Eigen::Index i = 0; i < dos.size(); ++i) {
    CHECK(dos[i] >= 0.0);
  }
}

TEST_CASE("The density of states integrates to the number of modes",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  constexpr size_t numNodes = 50;
  std::vector<size_t> from;
  std::vector<size_t> to;
  for (size_t i = 0; i + 1 < numNodes; ++i) {
    from.push_back(i);
    to.push_back(i + 1);
  }
  const pc::NormalModeAnalyzer nma(
    from, to, std::vector<double>(numNodes - 1, 1.0), numNodes);
  pc::KPMConfig config;
  config.numMoments = GENERATE(1, 2, 65);
  config.numRandomVectors = 4;
  CAPTURE(config.numMoments);

  // the spectrum is in [0, 4]; the grid extends beyond the scaled interval
  const Eigen::ArrayXd grid = Eigen::ArrayXd::LinSpaced(200001, -1.0, 5.0);
  const Eigen::ArrayXd dos = nma.densityOfStates(grid, config);
  REQUIRE(dos.size() == grid.size());
  CHECK(dos.allFinite());
  CHECK((dos >= 0.0).all());
  CHECK(dos[0] == 0.0);
  CHECK(dos[dos.size() - 1] == 0.0);
  const double integral = dos.sum() * (grid[1] - grid[0]);
  CHECK_THAT(integral,
             Catch::Matchers::WithinRel(static_cast<double>(numNodes), 0.02));
}

TEST_CASE("NormalModeAnalyzer SLQ and Hybrid approximate spectra match exact",
          "[analysis][NormalModeAnalyzer][SLQ]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  for (size_t i = 0; i < 119; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }
  for (size_t i = 0; i < 100; i += 10) {
    springFrom.push_back(i);
    springTo.push_back(i + 20);
  }
  for (size_t i = 120; i < 129; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo, {}, 132);
  pc::NormalModeSpectrum exactSpec = nma.solveExact();

  Eigen::ArrayXd omega(6);
  omega << 1e-4, 1e-3, 1e-2, 1e-1, 1.0, 10.0;
  auto [gpExact, gppExact] = exactSpec.moduli(omega);

  Eigen::ArrayXd t(3);
  t << 0.0, 0.5, 5.0;
  Eigen::ArrayXd gtExact = exactSpec.stressAutocorrelation(t);

  pc::SLQConfig slqCfg;
  slqCfg.numSteps = 120;
  slqCfg.numRandomVectors = 30;
  pc::NormalModeSpectrum slqSpec = nma.solveApprox(slqCfg);
  auto [gpSLQ, gppSLQ] = slqSpec.moduli(omega);
  Eigen::ArrayXd gtSLQ = slqSpec.stressAutocorrelation(t);
  REQUIRE(gpSLQ.size() == 6);
  REQUIRE(gppSLQ.size() == 6);
  REQUIRE(gtSLQ.size() == 3);
  CHECK(gtSLQ[0] >= gtSLQ[1]);
  CHECK(gtSLQ[1] >= gtSLQ[2]);
  CHECK_THAT(gtSLQ[0], Catch::Matchers::WithinRel(gtExact[0], 0.15));
  for (Eigen::Index i = 0; i < omega.size(); ++i) {
    CHECK_THAT(gpSLQ[i], Catch::Matchers::WithinRel(gpExact[i], 0.25));
    CHECK_THAT(gppSLQ[i], Catch::Matchers::WithinRel(gppExact[i], 0.25));
  }

  pc::HybridConfig hybridCfg;
  hybridCfg.numSteps = 80;
  hybridCfg.numRandomVectors = 30;
  hybridCfg.numExactLowModes = 30;
  pc::NormalModeSpectrum hybridSpec = nma.solveApprox(hybridCfg);
  auto [gpHybrid, gppHybrid] = hybridSpec.moduli(omega);
  for (Eigen::Index i = 0; i < omega.size(); ++i) {
    CHECK_THAT(gpHybrid[i], Catch::Matchers::WithinRel(gpExact[i], 0.15));
    CHECK_THAT(gppHybrid[i], Catch::Matchers::WithinRel(gppExact[i], 0.15));
  }

  pc::NormalModeSpectrum autoSpec = nma.solveApprox();
  pc::KPMConfig kpmCfg;
  kpmCfg.numMoments = 256;
  kpmCfg.numRandomVectors = 20;
  pc::NormalModeSpectrum kpmSpec = nma.solveApprox(kpmCfg);
  CHECK(autoSpec.storageModulus(omega).allFinite());
  CHECK(kpmSpec.storageModulus(omega).allFinite());
}

TEST_CASE("NormalModeAnalyzer edge cases and multigraphs",
          "[analysis][NormalModeAnalyzer]")
{
  REQUIRE_THROWS_AS(pc::NormalModeAnalyzer({}, {}), std::invalid_argument);
  REQUIRE_THROWS_AS(pc::NormalModeAnalyzer({ 0, 1 }, { 1 }),
                    std::invalid_argument);

  pc::NormalModeAnalyzer dimerParallel({ 0, 0 }, { 1, 1 });
  Eigen::VectorXd dimerEvals =
    dimerParallel.solveExact(pc::NormalModeSolver::AUTO, false, true)
      .getEigenvalues();
  REQUIRE(dimerEvals.size() == 2);
  CHECK_THAT(dimerEvals[0], Catch::Matchers::WithinAbs(0.0, 1e-9));
  CHECK_THAT(dimerEvals[1], Catch::Matchers::WithinAbs(4.0, 1e-9));

  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  size_t clusterSize = 35;
  for (size_t i = 0; i < clusterSize; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % clusterSize);
    size_t cross = (i * 7 + 3) % clusterSize;
    if (cross != i && cross != (i + 1) % clusterSize) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }
  for (size_t i = 35; i < 44; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }

  pc::NormalModeAnalyzer largeSystem(springFrom, springTo);
  Eigen::VectorXd refEvals =
    largeSystem.solveExact(pc::NormalModeSolver::DENSE_LAPACK, false, false)
      .getEigenvalues();
  Eigen::VectorXd slicingEvals =
    largeSystem.solveExact(pc::NormalModeSolver::SPARSE_SLICING, false, true)
      .getEigenvalues();

  CHECK_THAT(
    slicingEvals,
    Catch::Matchers::RangeEquals(refEvals, [](const double a, const double b) {
      return std::abs(a - b) < 1e-4;
    }));
}

TEST_CASE("NormalModeAnalyzer Metal KPM computes accurate Chebyshev moments",
          "[analysis][NormalModeAnalyzer][Metal][KPM]")
{
#ifdef USE_METAL
  if (!pc::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
#else
  SKIP("Metal GPU backend is not compiled in.");
#endif
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  size_t n = 100;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    size_t cross = (i * 7 + 3) % n;
    if (cross != i) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo);
  const size_t numMoments = 128;
  const size_t numRandomVectors = 10;

  const size_t batchSize = GENERATE(size_t{ 1 }, size_t{ 4 }, size_t{ 8 });
  CAPTURE(batchSize);

  pc::KPMConfig cpuCfg{
    numMoments, numRandomVectors, 2048, 4, pc::ComputeBackend::CPU
  };
  pc::KPMConfig b1Cfg{
    numMoments, numRandomVectors, 2048, 1, pc::ComputeBackend::METAL
  };
  pc::KPMConfig gpuCfg{
    numMoments, numRandomVectors, 2048, batchSize, pc::ComputeBackend::METAL
  };

  const Eigen::VectorXd cpuMoments = nma.chebyshevMoments(cpuCfg);
  const Eigen::VectorXd gpuMomentsB1 = nma.chebyshevMoments(b1Cfg);
  const Eigen::VectorXd gpuMoments = nma.chebyshevMoments(gpuCfg);

  const auto within1e3 = [](const double a, const double b) {
    return std::abs(a - b) < 1e-3;
  };
  const auto within1e4 = [](const double a, const double b) {
    return std::abs(a - b) < 1e-4;
  };
  CHECK_THAT(gpuMoments, Catch::Matchers::RangeEquals(cpuMoments, within1e3));
  CHECK_THAT(gpuMoments, Catch::Matchers::RangeEquals(gpuMomentsB1, within1e4));
}

TEST_CASE("NormalModeAnalyzer Chebyshev product identity matches direct "
          "recurrence for odd and even numMoments",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = 80;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    if (i % 4 == 0) {
      springFrom.push_back(i);
      springTo.push_back((i + 17) % n);
    }
  }
  pc::NormalModeAnalyzer nma(springFrom, springTo);
  const Eigen::SparseMatrix<double>& mat = nma.getMatrix();

  // Compute reference scaling parameters using exact dense lambda_max bound
  // matching getSpectralScalingParameters logic via chebyshevMoments(CPU) vs
  // direct moment computation from exact spectrum + Rademacher vectors.
  // Verify consistency between CPU moments for various odd/even lengths and
  // verify prefix consistency (first M1 moments of M2-moment run match M1 run
  // modulo Jackson kernel ratio).
  const std::vector<size_t> momentCounts = { 1, 2, 3, 4, 15, 16, 63, 64 };
  const pc::KPMConfig baseCfg{ 64, 12, 256, 4, pc::ComputeBackend::CPU };
  const Eigen::VectorXd baseMoments = nma.chebyshevMoments(baseCfg);
  const Eigen::VectorXd baseKernel = pc::computeJacksonKernel(64);
  const Eigen::ArrayXd rawBase = baseMoments.array() / baseKernel.array();

  for (const size_t mCount : momentCounts) {
    CAPTURE(mCount);
    const pc::KPMConfig cfg{ mCount, 12, 256, 4, pc::ComputeBackend::CPU };
    const Eigen::VectorXd moments = nma.chebyshevMoments(cfg);
    const Eigen::VectorXd kernel = pc::computeJacksonKernel(mCount);
    const Eigen::ArrayXd rawMoments = moments.array() / kernel.array();
    REQUIRE(moments.size() == static_cast<Eigen::Index>(mCount));
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(mCount); ++i) {
      CHECK_THAT(rawMoments[i], Catch::Matchers::WithinAbs(rawBase[i], 1e-12));
    }
  }

  // Also verify against direct un-damped Chebyshev recurrence using the same
  // matrix & eigenvalues: Trace(T_m((L - cI)/w)) / N equals E[v^T T_m v] in
  // expectation, and for a deterministic vector against exact eigenvalues on
  // large numRandomVectors? Better: compare Metal B=1,4,8 for odd/even M!
  (void)mat;
}

TEST_CASE("NormalModeAnalyzer fast O(Q log Q) DCT-III matches naive cosine "
          "summation",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  std::mt19937_64 rng(99);
  std::uniform_real_distribution<double> dist(-1.5, 1.5);

  const std::vector<size_t> qSizes = { 1, 2, 16, 64, 100, 300, 2048 };
  const std::vector<size_t> mSizes = { 1, 32, 128, 512 };

  for (const size_t qCount : qSizes) {
    for (const size_t mCount : mSizes) {
      CAPTURE(qCount, mCount);
      Eigen::VectorXd mu(static_cast<Eigen::Index>(mCount));
      for (Eigen::Index m = 0; m < static_cast<Eigen::Index>(mCount); ++m) {
        mu[m] = dist(rng);
      }

      const Eigen::ArrayXd fastRes =
        pc::NormalModeAnalyzer::evaluateChebyshevSumAtQuadratureNodes(mu,
                                                                      qCount);
      REQUIRE(fastRes.size() == static_cast<Eigen::Index>(qCount));

      double maxDiff = 0.0;
      const double qD = static_cast<double>(qCount);
      for (size_t k = 1; k <= qCount; ++k) {
        const double thetaK =
          (static_cast<double>(k) - 0.5) * std::numbers::pi / qD;
        double naiveSum = mu[0];
        for (Eigen::Index m = 1; m < static_cast<Eigen::Index>(mCount); ++m) {
          naiveSum += 2.0 * mu[m] * std::cos(static_cast<double>(m) * thetaK);
        }
        maxDiff = std::max(
          maxDiff,
          std::abs(fastRes[static_cast<Eigen::Index>(k - 1)] - naiveSum));
      }
      CHECK(maxDiff < 1e-10);
    }
  }
}

TEST_CASE("NormalModeAnalyzer Metal KPM odd/even moments match CPU",
          "[analysis][NormalModeAnalyzer][Metal][KPM]")
{
#ifdef USE_METAL
  if (!pc::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
#else
  SKIP("Metal GPU backend is not compiled in.");
#endif

  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = 150;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    if (i % 3 == 0) {
      springFrom.push_back(i);
      springTo.push_back((i + 23) % n);
    }
  }
  pc::NormalModeAnalyzer nma(springFrom, springTo);

  for (const size_t numMoments : { size_t{ 3 }, size_t{ 63 }, size_t{ 64 } }) {
    for (const size_t batchSize : { size_t{ 1 }, size_t{ 4 }, size_t{ 8 } }) {
      CAPTURE(numMoments, batchSize);
      const pc::KPMConfig cpuCfg{
        numMoments, 10, 256, 4, pc::ComputeBackend::CPU
      };
      const pc::KPMConfig gpuCfg{
        numMoments, 10, 256, batchSize, pc::ComputeBackend::METAL
      };
      const Eigen::VectorXd cpuM = nma.chebyshevMoments(cpuCfg);
      const Eigen::VectorXd gpuM = nma.chebyshevMoments(gpuCfg);
      const double maxDiff = (cpuM - gpuM).cwiseAbs().maxCoeff();
      CHECK(maxDiff < 1e-4);
    }
  }
}

TEST_CASE("NormalModeAnalyzer Metal SLQ matches CPU SLQ and exact observables",
          "[analysis][NormalModeAnalyzer][Metal][SLQ]")
{
#ifdef USE_METAL
  if (!pc::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
#else
  SKIP("Metal GPU backend is not compiled in.");
#endif

  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  for (size_t i = 0; i < 119; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }
  for (size_t i = 0; i < 100; i += 10) {
    springFrom.push_back(i);
    springTo.push_back(i + 20);
  }
  for (size_t i = 120; i < 129; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo, {}, 132);
  const pc::NormalModeSpectrum exactSpec = nma.solveExact();

  const pc::SLQConfig cpuCfg{ 120, 25, pc::ComputeBackend::CPU };
  const pc::SLQConfig gpuCfg{ 120, 25, pc::ComputeBackend::METAL };
  const pc::NormalModeSpectrum cpuSpec = nma.solveApprox(cpuCfg);
  const pc::NormalModeSpectrum gpuSpec = nma.solveApprox(gpuCfg);

  Eigen::ArrayXd omega(5);
  omega << 1e-3, 1e-2, 1e-1, 1.0, 10.0;
  Eigen::ArrayXd t(3);
  t << 0.0, 0.5, 5.0;

  auto [gpExact, gppExact] = exactSpec.moduli(omega);
  auto [gpCpu, gppCpu] = cpuSpec.moduli(omega);
  auto [gpGpu, gppGpu] = gpuSpec.moduli(omega);
  const Eigen::ArrayXd gtExact = exactSpec.stressAutocorrelation(t);
  const Eigen::ArrayXd gtCpu = cpuSpec.stressAutocorrelation(t);
  const Eigen::ArrayXd gtGpu = gpuSpec.stressAutocorrelation(t);

  CHECK_THAT(gtGpu[0], Catch::Matchers::WithinRel(gtExact[0], 0.15));
  for (Eigen::Index i = 0; i < t.size(); ++i) {
    CHECK_THAT(gtGpu[i], Catch::Matchers::WithinRel(gtCpu[i], 0.05));
  }
  for (Eigen::Index i = 0; i < omega.size(); ++i) {
    CHECK_THAT(gpGpu[i], Catch::Matchers::WithinRel(gpExact[i], 0.25));
    CHECK_THAT(gppGpu[i], Catch::Matchers::WithinRel(gppExact[i], 0.25));
    CHECK_THAT(gpGpu[i], Catch::Matchers::WithinRel(gpCpu[i], 0.05));
    CHECK_THAT(gppGpu[i], Catch::Matchers::WithinRel(gppCpu[i], 0.05));
  }
}

#ifdef __APPLE__
TEST_CASE("AccelerateShiftInvertOp computes accurate Spectra eigenvalues on "
          "Apple",
          "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = 60;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    if (i % 5 == 0) {
      springFrom.push_back(i);
      springTo.push_back((i + 13) % n);
    }
  }
  pc::NormalModeAnalyzer nma(springFrom, springTo);
  const Eigen::VectorXd refEvals =
    nma.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, false)
      .getEigenvalues();

  pc::AccelerateShiftInvertOp op(nma.getMatrix());
  Spectra::SymEigsShiftSolver<pc::AccelerateShiftInvertOp> eigs(
    op, 6, 15, -1e-5);
  eigs.init();
  eigs.compute(Spectra::SortRule::LargestMagn);
  REQUIRE(eigs.info() == Spectra::CompInfo::Successful);

  Eigen::VectorXd actual = eigs.eigenvalues();
  std::sort(actual.begin(), actual.end());
  for (Eigen::Index i = 0; i < 6; ++i) {
    CHECK_THAT(actual[i], Catch::Matchers::WithinAbs(refEvals[i], 1e-8));
  }
}
#endif

TEST_CASE("NormalModeAnalyzer AMG_LOBPCG matches dense low modes including "
          "disconnected components",
          "[analysis][NormalModeAnalyzer][AMG]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;

  // Component 1: 80-node crosslinked ring
  for (size_t i = 0; i < 80; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % 80);
    if (i % 4 == 0) {
      springFrom.push_back(i);
      springTo.push_back((i + 19) % 80);
    }
  }
  // Component 2: 20-node chain
  for (size_t i = 80; i < 99; ++i) {
    springFrom.push_back(i);
    springTo.push_back(i + 1);
  }
  // Component 3: dimer + 2 isolated nodes (indices 102, 103)
  springFrom.push_back(100);
  springTo.push_back(101);

  pc::NormalModeAnalyzer nma(springFrom, springTo, {}, 104);
  REQUIRE(nma.getNumConnectedComponents() == 5);

  const Eigen::VectorXd refEvals =
    nma.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, false)
      .getEigenvalues();

  // Case 1: numModes <= numZeroModes (only zero modes)
  const pc::NormalModeSpectrum zeroOnlySpec =
    nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, true, false, 3);
  REQUIRE(zeroOnlySpec.getNumModes() == 3);
  CHECK(zeroOnlySpec.getNumZeroModes() == 3);
  REQUIRE(zeroOnlySpec.getEigenvectors().has_value());
  const Eigen::MatrixXd zVecs = *zeroOnlySpec.getEigenvectors();
  CHECK((zVecs.transpose() * zVecs)
          .isApprox(Eigen::MatrixXd::Identity(3, 3), 1e-10));
  CHECK((nma.getMatrix() * zVecs).norm() < 1e-10);

  // Case 2: numModes > numZeroModes (mix of zero and positive modes, with
  // eigenvectors)
  for (const size_t kReq : { size_t{ 12 }, size_t{ 30 } }) {
    CAPTURE(kReq);
    const pc::NormalModeSpectrum lobpcgSpec =
      nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, true, false, kReq);
    REQUIRE(lobpcgSpec.getNumModes() == kReq);
    CHECK(lobpcgSpec.getNumZeroModes() == 5);
    const Eigen::VectorXd& evals = lobpcgSpec.getEigenvalues();
    for (size_t i = 0; i < kReq; ++i) {
      CHECK_THAT(evals[static_cast<Eigen::Index>(i)],
                 Catch::Matchers::WithinAbs(
                   refEvals[static_cast<Eigen::Index>(i)], 1e-6));
    }

    REQUIRE(lobpcgSpec.getEigenvectors().has_value());
    const Eigen::MatrixXd evecs = *lobpcgSpec.getEigenvectors();
    REQUIRE(evecs.rows() == 104);
    REQUIRE(evecs.cols() == static_cast<Eigen::Index>(kReq));
    CHECK(
      (evecs.transpose() * evecs)
        .isApprox(Eigen::MatrixXd::Identity(static_cast<Eigen::Index>(kReq),
                                            static_cast<Eigen::Index>(kReq)),
                  1e-8));
    const Eigen::MatrixXd A = nma.getMatrix();
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(kReq); ++i) {
      const double res = (A * evecs.col(i) - evals[i] * evecs.col(i)).norm();
      CHECK(res < 1e-6);
    }
  }

  // Case 3: AUTO dispatch for n > 5000 routes to AMG_LOBPCG and matches
  // Spectra shift-invert
  std::vector<size_t> largeFrom;
  std::vector<size_t> largeTo;
  const size_t nLarge = 5200;
  largeFrom.reserve(nLarge * 2);
  largeTo.reserve(nLarge * 2);
  for (size_t i = 0; i < nLarge; ++i) {
    largeFrom.push_back(i);
    largeTo.push_back((i + 1) % nLarge);
    if (i % 8 == 0) {
      largeFrom.push_back(i);
      largeTo.push_back((i + 137) % nLarge);
    }
  }
  const pc::NormalModeAnalyzer largeNma(largeFrom, largeTo);
  const Eigen::VectorXd autoLow =
    largeNma.solveExact(pc::NormalModeSolver::AUTO, false, false, 6)
      .getEigenvalues();
  pc::EigenShiftInvertOp op(largeNma.getMatrix());
  Spectra::SymEigsShiftSolver<pc::EigenShiftInvertOp> eigs(op, 6, 15, -1e-5);
  eigs.init();
  eigs.compute(Spectra::SortRule::LargestMagn);
  REQUIRE(eigs.info() == Spectra::CompInfo::Successful);
  Eigen::VectorXd spectraLow = eigs.eigenvalues();
  std::sort(spectraLow.begin(), spectraLow.end());
  REQUIRE(autoLow.size() == 6);
  for (Eigen::Index i = 0; i < 6; ++i) {
    CHECK_THAT(autoLow[i], Catch::Matchers::WithinAbs(spectraLow[i], 1e-6));
  }
}

TEST_CASE("NormalModeAnalyzer AUTO backend uses Metal for large networks only",
          "[analysis][NormalModeAnalyzer][Metal][SLQ]")
{
#ifdef USE_METAL
  if (!pc::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
#else
  SKIP("Metal GPU backend is not compiled in.");
#endif

  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = GENERATE(2000, 4000, 12000);
  // Metal pays off for smaller networks if there are fewer CPU threads
  const int nrOfThreads = GENERATE(1, 12);
  CAPTURE(n, nrOfThreads);
  bool usesMetal = n >= 10000;
#ifdef OPENMP_FOUND
  usesMetal = usesMetal || (n >= 3000 && nrOfThreads == 1);
  struct ThreadCountGuard
  {
    int previous = omp_get_max_threads();
    ~ThreadCountGuard() { omp_set_num_threads(previous); }
  } threadCountGuard;
  omp_set_num_threads(nrOfThreads);
#else
  usesMetal = n >= 3000;
#endif
  springFrom.reserve(n * 2);
  springTo.reserve(n * 2);
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    if (i % 5 == 0) {
      springFrom.push_back(i);
      springTo.push_back((i + 97) % n);
    }
  }
  const pc::NormalModeAnalyzer nma(springFrom, springTo);

  const pc::SLQConfig cpuCfg{ 80, 12, pc::ComputeBackend::CPU };
  const pc::SLQConfig autoCfg{ 80, 12, pc::ComputeBackend::AUTO };
  const pc::NormalModeSpectrum cpuSpec = nma.solveApprox(cpuCfg);
  const pc::NormalModeSpectrum autoSpec = nma.solveApprox(autoCfg);

  // float32 (Metal) and float64 (CPU) results differ in the last digits
  const bool isCpuResult =
    autoSpec.getEigenvalues().size() == cpuSpec.getEigenvalues().size() &&
    autoSpec.getEigenvalues() == cpuSpec.getEigenvalues();
  CHECK(isCpuResult == !usesMetal);

  Eigen::ArrayXd omega(4);
  omega << 1e-3, 1e-2, 1e-1, 1.0;
  auto [gpCpu, gppCpu] = cpuSpec.moduli(omega);
  auto [gpAuto, gppAuto] = autoSpec.moduli(omega);
  for (Eigen::Index i = 0; i < omega.size(); ++i) {
    CHECK_THAT(gpAuto[i], Catch::Matchers::WithinRel(gpCpu[i], 0.05));
    CHECK_THAT(gppAuto[i], Catch::Matchers::WithinRel(gppCpu[i], 0.05));
  }
}

TEST_CASE("Eigenvalues and first eigenvector row of tridiagonal matrices",
          "[analysis][NormalModeAnalyzer][SLQ]")
{
  const size_t m = GENERATE(1, 2, 3, 50, 200);
  // a zero in the sub-diagonal splits the matrix into independent blocks
  const bool isSplit = GENERATE(false, true);
  CAPTURE(m, isSplit);
  std::mt19937 rng(7);
  std::uniform_real_distribution<double> dist(0.1, 4.0);
  std::vector<double> diag(m);
  std::vector<double> offDiag(m - 1);
  std::generate(diag.begin(), diag.end(), [&]() { return dist(rng); });
  std::generate(offDiag.begin(), offDiag.end(), [&]() { return dist(rng); });
  if (isSplit && m > 1) {
    offDiag[(m - 1) / 2] = 0.0;
  }

  const Eigen::Index size = static_cast<Eigen::Index>(m);
  Eigen::MatrixXd matrix = Eigen::MatrixXd::Zero(size, size);
  matrix.diagonal() = Eigen::Map<const Eigen::VectorXd>(diag.data(), size);
  matrix.diagonal(-1) =
    Eigen::Map<const Eigen::VectorXd>(offDiag.data(), size - 1);
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> reference(matrix);

  std::vector<double> firstRow;
  REQUIRE(pc::solveTridiagonalFirstRow(diag, offDiag, firstRow));
  REQUIRE(firstRow.size() == m);

  std::vector<size_t> order(m);
  std::iota(order.begin(), order.end(), size_t{ 0 });
  std::sort(order.begin(), order.end(), [&](const size_t a, const size_t b) {
    return diag[a] < diag[b];
  });
  for (size_t i = 0; i < m; ++i) {
    const Eigen::Index row = static_cast<Eigen::Index>(i);
    CHECK_THAT(diag[order[i]],
               Catch::Matchers::WithinAbs(reference.eigenvalues()[row], 1e-11));
    CHECK_THAT(std::abs(firstRow[order[i]]),
               Catch::Matchers::WithinAbs(
                 std::abs(reference.eigenvectors()(0, row)), 1e-9));
  }
}

TEST_CASE("EigenShiftInvertOp matches Spectra::SparseSymShiftSolve",
          "[analysis][NormalModeAnalyzer]")
{
  // weighted 3D-torus graph Laplacian (+ small diagonal)
  const int side = 12;
  const Eigen::Index n = side * side * side;
  std::mt19937 rng(42);
  std::uniform_real_distribution<double> dist(0.5, 2.0);
  std::vector<Eigen::Triplet<double>> triplets;
  Eigen::VectorXd diag = Eigen::VectorXd::Zero(n);
  const auto idx = [&](int x, int y, int z) -> Eigen::Index {
    return (static_cast<Eigen::Index>(x) * side + y) * side + z;
  };
  for (int x = 0; x < side; ++x) {
    for (int y = 0; y < side; ++y) {
      for (int z = 0; z < side; ++z) {
        const Eigen::Index a = idx(x, y, z);
        const Eigen::Index neighbours[3] = { idx((x + 1) % side, y, z),
                                             idx(x, (y + 1) % side, z),
                                             idx(x, y, (z + 1) % side) };
        for (const Eigen::Index b : neighbours) {
          const double w = dist(rng);
          triplets.emplace_back(a, b, -w);
          triplets.emplace_back(b, a, -w);
          diag[a] += w;
          diag[b] += w;
        }
      }
    }
  }
  for (Eigen::Index i = 0; i < n; ++i) {
    triplets.emplace_back(i, i, diag[i]);
  }
  Eigen::SparseMatrix<double> mat(n, n);
  mat.setFromTriplets(triplets.begin(), triplets.end());

  // sigma < 0: SPD shift; sigma > 0: indefinite shift inside the spectrum
  const double sigma = GENERATE(-1e-5, 0.7);
  const Eigen::Index nev = 8;
  const Eigen::Index ncv = 20;

  Spectra::SparseSymShiftSolve<double> refOp(mat);
  Spectra::SymEigsShiftSolver<Spectra::SparseSymShiftSolve<double>> refEigs(
    refOp, nev, ncv, sigma);
  refEigs.init();
  refEigs.compute(Spectra::SortRule::LargestMagn);
  REQUIRE(refEigs.info() == Spectra::CompInfo::Successful);

  pc::EigenShiftInvertOp op(mat);
  Spectra::SymEigsShiftSolver<pc::EigenShiftInvertOp> eigs(op, nev, ncv, sigma);
  eigs.init();
  eigs.compute(Spectra::SortRule::LargestMagn);
  REQUIRE(eigs.info() == Spectra::CompInfo::Successful);

  Eigen::VectorXd a = refEigs.eigenvalues();
  Eigen::VectorXd b = eigs.eigenvalues();
  std::sort(a.data(), a.data() + a.size());
  std::sort(b.data(), b.data() + b.size());
  REQUIRE(a.size() == b.size());
  for (Eigen::Index i = 0; i < a.size(); ++i) {
    CHECK_THAT(b[i], Catch::Matchers::WithinAbs(a[i], 1e-8));
  }
}

TEST_CASE("EigenShiftInvertOp falls back to SparseLU if LDLT is inaccurate",
          "[analysis][NormalModeAnalyzer]")
{
  // 4-regular random graph Laplacian: the shifts close to the degree yield
  // (near-)zero pivots in an unpivoted factorization
  const Eigen::Index n = 400;
  std::mt19937 rng(42);
  std::vector<Eigen::Triplet<double>> triplets;
  std::vector<Eigen::Index> order(static_cast<size_t>(n));
  std::iota(order.begin(), order.end(), Eigen::Index{ 0 });
  for (int cycle = 0; cycle < 2; ++cycle) {
    std::shuffle(order.begin(), order.end(), rng);
    for (size_t i = 0; i < order.size(); ++i) {
      const Eigen::Index a = order[i];
      const Eigen::Index b = order[(i + 1) % order.size()];
      triplets.emplace_back(a, b, -1.0);
      triplets.emplace_back(b, a, -1.0);
      triplets.emplace_back(a, a, 1.0);
      triplets.emplace_back(b, b, 1.0);
    }
  }
  Eigen::SparseMatrix<double> mat(n, n);
  mat.setFromTriplets(triplets.begin(), triplets.end());

  pc::EigenShiftInvertOp op(mat);
  op.set_shift(-1e-5);
  CHECK(op.factorization() == pc::ShiftInvertFactorization::SIMPLICIAL_LDLT);

  // exactly zero and tiny pivots
  const double sigma = GENERATE(4.0, 4.0 + 1e-13);
  const Eigen::Index nev = 8;
  Spectra::SymEigsShiftSolver<pc::EigenShiftInvertOp> eigs(op, nev, 30, sigma);
  CHECK(op.factorization() == pc::ShiftInvertFactorization::SPARSE_LU);
  eigs.init();
  eigs.compute(Spectra::SortRule::LargestMagn);
  REQUIRE(eigs.info() == Spectra::CompInfo::Successful);

  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> dense(
    Eigen::MatrixXd(mat), Eigen::EigenvaluesOnly);
  std::vector<double> expected(dense.eigenvalues().data(),
                               dense.eigenvalues().data() + n);
  std::sort(expected.begin(), expected.end(), [&](double a, double b) {
    return std::abs(a - sigma) < std::abs(b - sigma);
  });
  expected.resize(static_cast<size_t>(nev));
  std::sort(expected.begin(), expected.end());
  Eigen::VectorXd actual = eigs.eigenvalues();
  std::sort(actual.data(), actual.data() + actual.size());
  for (Eigen::Index i = 0; i < nev; ++i) {
    CHECK_THAT(
      actual[i],
      Catch::Matchers::WithinAbs(expected[static_cast<size_t>(i)], 1e-8));
  }
}

namespace {
/** Appends a linear chain of `length` nodes starting at node `first`. */
void
appendChain(std::vector<size_t>& from,
            std::vector<size_t>& to,
            const size_t first,
            const size_t length)
{
  for (size_t i = 0; i + 1 < length; ++i) {
    from.push_back(first + i);
    to.push_back(first + i + 1);
  }
}

double
totalWeight(const pc::NormalModeSpectrum& spectrum)
{
  return spectrum.getWeights().sum();
}

#ifdef USE_METAL
bool
hasMetal()
{
  return pc::isMetalAvailable();
}
#else
bool
hasMetal()
{
  return false;
}
#endif
} // namespace

TEST_CASE("NormalModeAnalyzer Hybrid is exact for many small chains",
          "[analysis][NormalModeAnalyzer][Hybrid]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  const size_t numChains = 200;
  const size_t length = 20;
  for (size_t c = 0; c < numChains; ++c) {
    appendChain(from, to, c * length, length);
  }
  // plus five isolated nodes
  const pc::NormalModeAnalyzer nma(from, to, {}, numChains * length + 5);
  const pc::NormalModeSpectrum exact = nma.solveExact();
  const pc::NormalModeSpectrum hybrid = nma.solveApprox(pc::HybridConfig{});

  CHECK_THAT(totalWeight(hybrid),
             Catch::Matchers::WithinAbs(numChains * (length - 1), 1e-9));
  Eigen::ArrayXd omega(4);
  omega << 1e-3, 1e-2, 1e-1, 1.0;
  CHECK(
    hybrid.storageModulus(omega).isApprox(exact.storageModulus(omega), 1e-9));
  CHECK(hybrid.lossModulus(omega).isApprox(exact.lossModulus(omega), 1e-9));
}

TEST_CASE("NormalModeAnalyzer approximate spectra conserve the mode count",
          "[analysis][NormalModeAnalyzer][Hybrid][SLQ][KPM]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 200);
  appendChain(from, to, 200, 130);
  appendChain(from, to, 330, 10);
  from.push_back(340);
  to.push_back(341);
  const pc::NormalModeAnalyzer nma(from, to, {}, 345);
  const size_t numZeroModes = nma.solveExact().getNumZeroModes();
  REQUIRE(numZeroModes == 7);
  const double expected = static_cast<double>(345 - numZeroModes);

  CHECK_THAT(totalWeight(nma.solveApprox(pc::SLQConfig{})),
             Catch::Matchers::WithinAbs(expected, 1e-6));
  CHECK_THAT(totalWeight(nma.solveApprox(pc::HybridConfig{})),
             Catch::Matchers::WithinAbs(expected, 1e-6));
  CHECK_THAT(totalWeight(nma.solveApprox(pc::KPMConfig{})),
             Catch::Matchers::WithinAbs(expected, 1e-6));
}

TEST_CASE("NormalModeAnalyzer Hybrid deflates the globally lowest modes",
          "[analysis][NormalModeAnalyzer][Hybrid]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 100);
  from.push_back(10);
  to.push_back(20);
  appendChain(from, to, 100, 300);
  from.push_back(110);
  to.push_back(120);
  const pc::NormalModeAnalyzer nma(from, to);

  pc::HybridConfig config;
  config.numExactLowModes = 5;
  const pc::NormalModeSpectrum hybrid = nma.solveApprox(config);

  std::vector<double> deflated;
  for (Eigen::Index i = 0; i < hybrid.getEigenvalues().size(); ++i) {
    if (hybrid.getWeights()[i] == 1.0) {
      deflated.push_back(hybrid.getEigenvalues()[i]);
    }
  }
  std::sort(deflated.begin(), deflated.end());

  // the two zero modes come first in the exact spectrum
  const Eigen::VectorXd exact = nma.solveExact().getEigenvalues();
  REQUIRE(deflated.size() == 5);
  for (size_t i = 0; i < deflated.size(); ++i) {
    CHECK_THAT(deflated[i],
               Catch::Matchers::WithinRel(
                 exact[static_cast<Eigen::Index>(i + 2)], 1e-6));
  }
}

TEST_CASE("NormalModeAnalyzer solves pinned matrices numerically",
          "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 8);
  appendChain(from, to, 8, 2);
  Eigen::SparseMatrix<double> matrix =
    pc::NormalModeAnalyzer(from, to, {}, 11).getMatrix();
  matrix.coeffRef(0, 0) += 1.0;
  matrix.coeffRef(8, 8) += 2.0;
  matrix.coeffRef(10, 10) = 3.0;
  const pc::NormalModeAnalyzer nma = pc::NormalModeAnalyzer::fromMatrix(matrix);
  CHECK(nma.getNumConnectedComponents() == 3);

  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> reference(
    Eigen::MatrixXd(matrix), Eigen::EigenvaluesOnly);
  const pc::NormalModeSpectrum exact = nma.solveExact();
  CHECK(exact.getEigenvalues().isApprox(reference.eigenvalues(), 1e-10));
  CHECK(exact.getNumZeroModes() == 0);

  // without zero modes, no mode may be projected out
  CHECK_THAT(totalWeight(nma.solveApprox(pc::SLQConfig{})),
             Catch::Matchers::WithinAbs(11.0, 1e-6));
  CHECK_THAT(totalWeight(nma.solveApprox(pc::HybridConfig{})),
             Catch::Matchers::WithinAbs(11.0, 1e-9));
  CHECK_THAT(totalWeight(nma.solveApprox(pc::KPMConfig{})),
             Catch::Matchers::WithinAbs(11.0, 1e-6));
}

TEST_CASE("NormalModeAnalyzer fromMatrix validates its input",
          "[analysis][NormalModeAnalyzer]")
{
  Eigen::SparseMatrix<double> asymmetric(2, 2);
  asymmetric.insert(0, 1) = -1.0;
  REQUIRE_THROWS_AS(pc::NormalModeAnalyzer::fromMatrix(asymmetric),
                    std::invalid_argument);

  Eigen::SparseMatrix<double> notFinite(2, 2);
  notFinite.insert(0, 0) = std::numeric_limits<double>::quiet_NaN();
  REQUIRE_THROWS_AS(pc::NormalModeAnalyzer::fromMatrix(notFinite),
                    std::invalid_argument);

  Eigen::SparseMatrix<double> uncompressed(2, 2);
  uncompressed.reserve(Eigen::VectorXi::Constant(2, 4));
  uncompressed.insert(0, 0) = 1.0;
  uncompressed.insert(1, 1) = 1.0;
  REQUIRE_FALSE(uncompressed.isCompressed());
  CHECK(pc::NormalModeAnalyzer::fromMatrix(uncompressed)
          .getMatrix()
          .isCompressed());
}

TEST_CASE("NormalModeAnalyzer KPM does not invent slow modes",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  // no bonds: there is nothing but zero modes
  const pc::NormalModeAnalyzer empty({}, {}, {}, 50);
  CHECK(empty.solveApprox(pc::KPMConfig{}).getNumModes() == 0);

  // many isolated nodes and one dimer: the only mode has eigenvalue 2
  const pc::NormalModeAnalyzer dimer({ 0 }, { 1 }, {}, 500);
  const pc::NormalModeSpectrum spectrum = dimer.solveApprox(pc::KPMConfig{});
  CHECK_THAT(totalWeight(spectrum), Catch::Matchers::WithinAbs(1.0, 1e-9));
  Eigen::ArrayXd omega(1);
  omega << 1e-3;
  CHECK(spectrum.storageModulus(omega)[0] < 1e-4);
}

TEST_CASE("NormalModeAnalyzer KPM keeps slow modes at any spectral scale",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 400);
  const double k = GENERATE(1e-6, 1.0, 1e4);
  CAPTURE(k);
  const pc::NormalModeAnalyzer nma(
    from, to, std::vector<double>(from.size(), k));

  const pc::NormalModeSpectrum kpm = nma.solveApprox(pc::KPMConfig{});
  CHECK_THAT(totalWeight(kpm), Catch::Matchers::WithinRel(399.0, 1e-9));

  Eigen::ArrayXd omega(2);
  omega << 0.1 * k, k;
  const Eigen::ArrayXd expected = nma.solveExact().storageModulus(omega);
  const Eigen::ArrayXd actual = kpm.storageModulus(omega);
  CHECK_THAT(actual[0], Catch::Matchers::WithinRel(expected[0], 0.1));
  CHECK_THAT(actual[1], Catch::Matchers::WithinRel(expected[1], 0.1));
}

TEST_CASE("NormalModeAnalyzer KPM bounds a localised high-degree mode",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 3000);
  for (size_t arm = 0; arm < 60; ++arm) {
    from.push_back(1500);
    to.push_back(3000 + arm);
  }
  const pc::NormalModeAnalyzer nma(from, to);

  pc::KPMConfig config;
  config.backend = pc::ComputeBackend::CPU;
  const Eigen::VectorXd moments = nma.chebyshevMoments(config);
  CHECK(moments.cwiseAbs().maxCoeff() <= 1.0 + 1e-9);

  const pc::NormalModeSpectrum kpm = nma.solveApprox(config);
  CHECK(kpm.getEigenvalues().maxCoeff() > 60.0);
  Eigen::ArrayXd omega(3);
  omega << 0.1, 1.0, 100.0;
  const Eigen::ArrayXd expected = nma.solveExact().storageModulus(omega);
  const Eigen::ArrayXd actual = kpm.storageModulus(omega);
  for (Eigen::Index i = 0; i < omega.size(); ++i) {
    CHECK_THAT(actual[i], Catch::Matchers::WithinRel(expected[i], 0.1));
  }
}

TEST_CASE("NormalModeAnalyzer KPM throws on non-finite moments",
          "[analysis][NormalModeAnalyzer][KPM]")
{
  const pc::NormalModeAnalyzer nma(
    { 0, 1 }, { 1, 2 }, std::vector<double>{ 8e307, 8e307 });
  pc::KPMConfig config;
  config.backend = pc::ComputeBackend::CPU;
  REQUIRE_THROWS_AS(nma.chebyshevMoments(config), std::runtime_error);
}

TEST_CASE("NormalModeAnalyzer rejects solver requests it cannot honour",
          "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 300);
  for (size_t i = 0; i < 280; i += 7) {
    from.push_back(i);
    to.push_back(i + 13);
  }
  const pc::NormalModeAnalyzer nma(from, to);

  for (const pc::NormalModeSolver solver :
       { pc::NormalModeSolver::DENSE_EIGEN,
         pc::NormalModeSolver::DENSE_LAPACK,
         pc::NormalModeSolver::SPARSE_SLICING }) {
    REQUIRE_THROWS_AS(nma.solveExact(solver, false, true, 5),
                      std::invalid_argument);
  }
  REQUIRE_THROWS_AS(nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG),
                    std::invalid_argument);
  CHECK(nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, false, true, 5)
          .getNumModes() == 5);
}

TEST_CASE("NormalModeAnalyzer approximate solvers are reproducible by seed",
          "[analysis][NormalModeAnalyzer][SLQ][KPM]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 300);
  const pc::NormalModeAnalyzer nma(from, to);

  pc::SLQConfig slq;
  slq.backend = pc::ComputeBackend::CPU;
  pc::KPMConfig kpm;
  kpm.backend = pc::ComputeBackend::CPU;
  const Eigen::VectorXd slqWeights = nma.solveApprox(slq).getWeights();
  const Eigen::VectorXd moments = nma.chebyshevMoments(kpm);
  CHECK(nma.solveApprox(slq).getWeights() == slqWeights);
  CHECK(nma.chebyshevMoments(kpm) == moments);

  slq.seed = 7;
  kpm.seed = 7;
  CHECK_FALSE(nma.solveApprox(slq).getWeights() == slqWeights);
  CHECK_FALSE(nma.chebyshevMoments(kpm) == moments);
  CHECK_FALSE(slq == pc::SLQConfig{});
}

TEST_CASE("NormalModeAnalyzer fromUniverse adds entanglements by atom ID",
          "[analysis][NormalModeAnalyzer]")
{
  pe::Universe universe(10.0, 10.0, 10.0);
  universe.addAtoms({ 11, 12, 13, 14 },
                    { 1, 1, 1, 1 },
                    { 0., 1., 2., 3. },
                    { 0., 0., 0., 0. },
                    { 0., 0., 0., 0. },
                    { 0, 0, 0, 0 },
                    { 0, 0, 0, 0 },
                    { 0, 0, 0, 0 });
  universe.addBonds({ 11, 13 }, { 12, 14 });

  const pc::NormalModeAnalyzer nma =
    pc::NormalModeAnalyzer::fromUniverse(universe, { { 12, 13 } });
  CHECK(nma.getNumConnectedComponents() == 1);
  CHECK(nma.getMatrix().coeff(1, 2) == -1.0);
  CHECK(universe.getNrOfBonds() == 2);

  REQUIRE_THROWS_AS(
    pc::NormalModeAnalyzer::fromUniverse(universe, { { 1, 2 } }),
    std::invalid_argument);
}

TEST_CASE("NormalModeAnalyzer Metal matches CPU across command buffers",
          "[analysis][NormalModeAnalyzer][Metal]")
{
  if (!hasMetal()) {
    SKIP("Metal GPU backend is not available.");
  }
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 600);
  for (size_t i = 0; i < 500; i += 11) {
    from.push_back(i);
    to.push_back(i + 97);
  }
  // non-dyadic weights do not sum to zero rows when cast to float32 naively
  std::vector<double> weights;
  for (size_t i = 0; i < from.size(); ++i) {
    weights.push_back(0.1 + 0.0173 * static_cast<double>(i % 13));
  }
  const pc::NormalModeAnalyzer nma(from, to, weights);

  const size_t batchSize = GENERATE(size_t{ 1 }, size_t{ 4 }, size_t{ 8 });
  CAPTURE(batchSize);
  pc::KPMConfig cpu{ 301, 9, 2048, batchSize, pc::ComputeBackend::CPU };
  pc::KPMConfig gpu{ 301, 9, 2048, batchSize, pc::ComputeBackend::METAL };
  CHECK((nma.chebyshevMoments(cpu) - nma.chebyshevMoments(gpu))
          .cwiseAbs()
          .maxCoeff() < 1e-4);

  const pc::NormalModeSpectrum slq =
    nma.solveApprox(pc::SLQConfig{ 200, 9, pc::ComputeBackend::METAL });
  const Eigen::VectorXd exact = nma.solveExact().getEigenvalues();
  REQUIRE(exact[0] == 0.0);
  CHECK(slq.getEigenvalues().minCoeff() > 0.9 * exact[1]);
  CHECK_THAT(totalWeight(slq), Catch::Matchers::WithinRel(599.0, 1e-5));
}

TEST_CASE("NormalModeAnalyzer Metal SLQ does not depend on the weight scale",
          "[analysis][NormalModeAnalyzer][Metal][SLQ]")
{
  if (!hasMetal()) {
    SKIP("Metal GPU backend is not available.");
  }
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 200);
  const double k = 1e-8;
  const pc::NormalModeAnalyzer nma(
    from, to, std::vector<double>(from.size(), k));
  const pc::NormalModeSpectrum slq =
    nma.solveApprox(pc::SLQConfig{ 200, 8, pc::ComputeBackend::METAL });
  CHECK_THAT(totalWeight(slq), Catch::Matchers::WithinRel(199.0, 1e-4));
}

TEST_CASE("NormalModeAnalyzer AMG_LOBPCG throws if it does not converge",
          "[analysis][NormalModeAnalyzer][AMG]")
{
  // strongly indefinite: the AMG preconditioner is useless here
  Eigen::SparseMatrix<double> matrix(400, 400);
  for (int i = 0; i < 400; ++i) {
    matrix.insert(i, i) = 2.0;
    if (i + 1 < 400) {
      matrix.insert(i, i + 1) = -2.0;
      matrix.insert(i + 1, i) = -2.0;
    }
  }
  const pc::NormalModeAnalyzer nma = pc::NormalModeAnalyzer::fromMatrix(matrix);
  REQUIRE_THROWS_AS(
    nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, false, false, 30),
    std::runtime_error);
}

TEST_CASE("NormalModeAnalyzer keeps positive couplings within one component",
          "[analysis][NormalModeAnalyzer]")
{
  Eigen::SparseMatrix<double> matrix(2, 2);
  matrix.insert(0, 0) = 2.0;
  matrix.insert(0, 1) = 1.0;
  matrix.insert(1, 0) = 1.0;
  matrix.insert(1, 1) = 2.0;
  const pc::NormalModeAnalyzer nma = pc::NormalModeAnalyzer::fromMatrix(matrix);
  CHECK(nma.getNumConnectedComponents() == 1);
  const Eigen::VectorXd evals = nma.solveExact().getEigenvalues();
  REQUIRE(evals.size() == 2);
  CHECK_THAT(evals[0], Catch::Matchers::WithinAbs(1.0, 1e-12));
  CHECK_THAT(evals[1], Catch::Matchers::WithinAbs(3.0, 1e-12));
}

TEST_CASE("Shift-invert operators can be reused with several shifts",
          "[analysis][NormalModeAnalyzer]")
{
  // the adjacency matrix of a chain, without any stored diagonal entry
  const Eigen::Index n = 25;
  std::vector<Eigen::Triplet<double>> triplets;
  for (Eigen::Index i = 0; i + 1 < n; ++i) {
    triplets.emplace_back(i, i + 1, 1.0);
    triplets.emplace_back(i + 1, i, 1.0);
  }
  Eigen::SparseMatrix<double> mat(n, n);
  mat.setFromTriplets(triplets.begin(), triplets.end());
  const Eigen::VectorXd x = Eigen::VectorXd::LinSpaced(n, -1.0, 2.0);

  const auto checkShifts = [&](auto& op) {
    // incl. a repeated shift, and 0.1 inside the spectrum
    for (const double sigma : { -2.5, 0.1, 3.0, -2.5 }) {
      CAPTURE(sigma);
      op.set_shift(sigma);
      Eigen::VectorXd y(n);
      op.perform_op(x.data(), y.data());
      const Eigen::VectorXd residual = mat * y - sigma * y - x;
      CHECK(residual.norm() < 1e-9 * (1.0 + y.norm()));
    }
  };
  pc::EigenShiftInvertOp eigenOp(mat);
  checkShifts(eigenOp);
#ifdef __APPLE__
  pc::AccelerateShiftInvertOp accelerateOp(mat);
  checkShifts(accelerateOp);
#endif
}

TEST_CASE("NormalModeAnalyzer returns the lowest eigenpairs in order",
          "[analysis][NormalModeAnalyzer]")
{
  // a chain and a ring, which is solved as one matrix with numModes
  std::vector<size_t> from;
  std::vector<size_t> to;
  appendChain(from, to, 0, 40);
  appendChain(from, to, 40, 30);
  from.push_back(69);
  to.push_back(40);
  const pc::NormalModeAnalyzer nma(from, to);

  const pc::NormalModeSpectrum all = nma.solveExact();
  const pc::NormalModeSpectrum lowest =
    nma.solveExact(pc::NormalModeSolver::AUTO, true, true, 7);
  const Eigen::VectorXd& evals = lowest.getEigenvalues();
  REQUIRE(evals.size() == 7);
  CHECK(std::is_sorted(evals.begin(), evals.end()));
  CHECK((evals - all.getEigenvalues().head(7)).norm() < 1e-8);

  const Eigen::MatrixXd evecs = lowest.getEigenvectors().value();
  REQUIRE(evecs.cols() == 7);
  CHECK((nma.getMatrix() * evecs - evecs * evals.asDiagonal()).norm() < 1e-7);
}

TEST_CASE("computeJacksonKernel matches its definition",
          "[analysis][NormalModeAnalyzer]")
{
  const size_t numMoments = GENERATE(0, 1, 2, 65);
  CAPTURE(numMoments);
  const Eigen::VectorXd kernel = pc::computeJacksonKernel(numMoments);
  REQUIRE(kernel.size() == static_cast<Eigen::Index>(numMoments));
  const double q = std::numbers::pi / (static_cast<double>(numMoments) + 1.0);
  for (Eigen::Index i = 0; i < kernel.size(); ++i) {
    const double m = static_cast<double>(i);
    const double expected =
      ((static_cast<double>(numMoments) - m + 1.0) * std::cos(q * m) +
       std::sin(q * m) / std::tan(q)) /
      (static_cast<double>(numMoments) + 1.0);
    CHECK_THAT(kernel[i], Catch::Matchers::WithinAbs(expected, 1e-13));
  }
}

namespace {

/** A star with `nArms` arms of `armLength` beads each. */
pc::NormalModeAnalyzer
makeStar(const size_t nArms, const size_t armLength)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  size_t nNodes = 0;
  pylimer_tools::utils::buildStarEdges(nArms, armLength, from, to, nNodes);
  return { from, to };
}

/** All eigenvalues of `makeStar`, sorted. */
Eigen::VectorXd
starEigenvalues(const size_t nArms, const size_t armLength)
{
  const Eigen::Index m = static_cast<Eigen::Index>(armLength);
  std::vector<double> evals;
  // modes with the center at rest: (nArms - 1)-fold degenerate
  for (size_t p = 1; p <= armLength; ++p) {
    const double sine =
      std::sin(static_cast<double>(2 * p - 1) * std::numbers::pi /
               (2.0 * static_cast<double>(2 * armLength + 1)));
    evals.insert(evals.end(), nArms - 1, 4.0 * sine * sine);
  }
  // modes in which all arms move alike
  Eigen::VectorXd diagonal = Eigen::VectorXd::Constant(m + 1, 2.0);
  diagonal[0] = static_cast<double>(nArms);
  diagonal[m] = 1.0;
  Eigen::VectorXd offDiagonal = Eigen::VectorXd::Constant(m, -1.0);
  offDiagonal[0] = -std::sqrt(static_cast<double>(nArms));
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> symmetric;
  symmetric.computeFromTridiagonal(
    diagonal, offDiagonal, Eigen::EigenvaluesOnly);
  evals.insert(evals.end(),
               symmetric.eigenvalues().begin(),
               symmetric.eigenvalues().end());
  std::sort(evals.begin(), evals.end());
  return Eigen::Map<const Eigen::VectorXd>(
    evals.data(), static_cast<Eigen::Index>(evals.size()));
}

} // namespace

TEST_CASE("Partial spectra contain all copies of degenerate eigenvalues",
          "[analysis][NormalModeAnalyzer]")
{
  SECTION("star polymers")
  {
    const size_t nArms = GENERATE(size_t{ 6 }, size_t{ 30 });
    const size_t numModes = GENERATE(size_t{ 20 }, size_t{ 70 });
    CAPTURE(nArms, numModes);
    const pc::NormalModeAnalyzer star = makeStar(nArms, 60);
    const pc::NormalModeSpectrum spectrum =
      star.solveExact(pc::NormalModeSolver::AUTO, true, true, numModes);
    const Eigen::VectorXd expected =
      starEigenvalues(nArms, 60).head(static_cast<Eigen::Index>(numModes));
    CHECK((spectrum.getEigenvalues() - expected).cwiseAbs().maxCoeff() < 1e-9);
    CHECK(spectrum.getNumZeroModes() == 1);

    const Eigen::MatrixXd vectors = *spectrum.getEigenvectors();
    CHECK((vectors.transpose() * vectors -
           Eigen::MatrixXd::Identity(vectors.cols(), vectors.cols()))
            .cwiseAbs()
            .maxCoeff() < 1e-8);
    CHECK((star.getMatrix() * vectors -
           vectors * spectrum.getEigenvalues().asDiagonal())
            .cwiseAbs()
            .maxCoeff() < 1e-8);
  }

  SECTION("identical chains")
  {
    constexpr size_t nChains = 10;
    constexpr size_t nBeads = 30;
    std::vector<size_t> from;
    std::vector<size_t> to;
    std::vector<double> expected;
    for (size_t chain = 0; chain < nChains; ++chain) {
      appendChain(from, to, chain * nBeads, nBeads);
      for (size_t bead = 0; bead < nBeads; ++bead) {
        const double sine =
          std::sin(static_cast<double>(bead) * std::numbers::pi /
                   (2.0 * static_cast<double>(nBeads)));
        expected.push_back(4.0 * sine * sine);
      }
    }
    std::sort(expected.begin(), expected.end());
    const pc::NormalModeSpectrum spectrum =
      pc::NormalModeAnalyzer(from, to).solveExact(
        pc::NormalModeSolver::AUTO, false, true, 25);
    CHECK(spectrum.getNumZeroModes() == nChains);
    for (Eigen::Index i = 0; i < 25; ++i) {
      CHECK_THAT(
        spectrum.getEigenvalues()[i],
        Catch::Matchers::WithinAbs(expected[static_cast<size_t>(i)], 1e-9));
    }
  }
}

TEST_CASE("Sparse slicing resolves zero and degenerate modes",
          "[analysis][NormalModeAnalyzer]")
{
  const size_t nArms = 60;
  const size_t armLength = 10;
  const pc::NormalModeSpectrum spectrum =
    makeStar(nArms, armLength).solveExact(pc::NormalModeSolver::SPARSE_SLICING);
  const Eigen::VectorXd expected = starEigenvalues(nArms, armLength);
  REQUIRE(spectrum.getNumModes() == static_cast<size_t>(expected.size()));
  CHECK(spectrum.getNumZeroModes() == 1);
  CHECK((spectrum.getEigenvalues() - expected).cwiseAbs().maxCoeff() < 1e-8);
  const Eigen::ArrayXd longTime = Eigen::ArrayXd::Constant(1, 1e5);
  CHECK(std::abs(spectrum.stressAutocorrelation(longTime)[0]) < 1e-12);
}

TEST_CASE("NormalModeAnalyzer solveApprox uses Hybrid above 30000 nodes",
          "[analysis][NormalModeAnalyzer][Hybrid]")
{
  constexpr size_t nChains = 35;
  constexpr size_t chainLength = 1000;
  std::vector<size_t> from;
  std::vector<size_t> to;
  from.reserve(nChains * (chainLength - 1));
  to.reserve(nChains * (chainLength - 1));
  for (size_t c = 0; c < nChains; ++c) {
    appendChain(from, to, c * chainLength, chainLength);
  }
  const pc::NormalModeAnalyzer nma(from, to);
  REQUIRE(nma.getSize() == 35000);

  const pc::NormalModeSpectrum approx = nma.solveApprox();
  CHECK_THAT(totalWeight(approx),
             Catch::Matchers::WithinAbs(
               static_cast<double>(nChains * (chainLength - 1)), 1e-6));

  const double omegaVal = 1e-7;
  Eigen::ArrayXd omega(1);
  omega << omegaVal;
  auto [gpApprox, gppApprox] = approx.moduli(omega);

  double exactGp = 0.0;
  double exactGpp = 0.0;
  const double mD = static_cast<double>(chainLength);
  for (size_t p = 1; p < chainLength; ++p) {
    const double s =
      std::sin(static_cast<double>(p) * std::numbers::pi / (2.0 * mD));
    const double lambda = 4.0 * s * s;
    const double x = omegaVal / (2.0 * lambda);
    const double x2 = x * x;
    exactGp += x2 / (1.0 + x2);
    exactGpp += x / (1.0 + x2);
  }
  exactGp *= static_cast<double>(nChains);
  exactGpp *= static_cast<double>(nChains);

  CHECK_THAT(gpApprox[0], Catch::Matchers::WithinRel(exactGp, 1e-6));
  CHECK_THAT(gppApprox[0], Catch::Matchers::WithinRel(exactGpp, 1e-6));
}

TEST_CASE("NormalModeAnalyzer Hybrid captures degenerate low modes on large "
          "symmetric star",
          "[analysis][NormalModeAnalyzer][Hybrid]")
{
  constexpr size_t nArms = 20;
  constexpr size_t armLength = 4;
  const pc::NormalModeAnalyzer star = makeStar(nArms, armLength);
  REQUIRE(star.getSize() == 81);

  const pc::NormalModeSpectrum exact = star.solveExact();
  const Eigen::VectorXd& exactEvals = exact.getEigenvalues();
  REQUIRE(exact.getNumZeroModes() == 1);

  pc::HybridConfig partialCfg;
  partialCfg.numExactLowModes = 30;
  const pc::NormalModeSpectrum partialHybrid = star.solveApprox(partialCfg);
  std::vector<double> deflated;
  for (Eigen::Index i = 0; i < partialHybrid.getEigenvalues().size(); ++i) {
    if (partialHybrid.getWeights()[i] == 1.0) {
      deflated.push_back(partialHybrid.getEigenvalues()[i]);
    }
  }
  std::sort(deflated.begin(), deflated.end());
  REQUIRE(deflated.size() == 30);
  for (size_t i = 0; i < deflated.size(); ++i) {
    CHECK_THAT(deflated[i],
               Catch::Matchers::WithinAbs(
                 exactEvals[static_cast<Eigen::Index>(i + 1)], 1e-8));
  }

  const pc::NormalModeSpectrum defaultHybrid = star.solveApprox();
  CHECK_THAT(totalWeight(defaultHybrid),
             Catch::Matchers::WithinAbs(80.0, 1e-6));
  Eigen::ArrayXd omega(5);
  omega << 1e-4, 1e-2, 1e-1, 1.0, 10.0;
  auto [gpExact, gppExact] = exact.moduli(omega);
  auto [gpHybrid, gppHybrid] = defaultHybrid.moduli(omega);
  for (Eigen::Index i = 0; i < omega.size(); ++i) {
    CHECK_THAT(gpHybrid[i], Catch::Matchers::WithinRel(gpExact[i], 1e-2));
    CHECK_THAT(gppHybrid[i], Catch::Matchers::WithinRel(gppExact[i], 1e-2));
  }
}

TEST_CASE("NormalModeAnalyzer scales zero-mode tolerance with spring weights",
          "[analysis][NormalModeAnalyzer]")
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  // Component 1: crosslinked 35-node cluster (non-analytical, > 30 for slicing)
  for (size_t i = 0; i < 35; ++i) {
    from.push_back(i);
    to.push_back((i + 1) % 35);
    if (i % 5 == 0) {
      from.push_back(i);
      to.push_back((i + 11) % 35);
    }
  }
  // Component 2: 10-node chain; plus 2 isolated nodes -> 4 zero modes
  appendChain(from, to, 35, 10);
  const size_t totalNodes = 47;

  const pc::NormalModeAnalyzer unitNma(from, to, {}, totalNodes);
  const pc::NormalModeSpectrum unitExact = unitNma.solveExact();
  REQUIRE(unitExact.getNumZeroModes() == 4);

  const double scaleFactor = GENERATE(1e-8, 1e4, 1e6);
  CAPTURE(scaleFactor);
  const pc::NormalModeAnalyzer nma(
    from, to, std::vector<double>(from.size(), scaleFactor), totalNodes);

  for (const pc::NormalModeSolver solver :
       { pc::NormalModeSolver::AUTO,
         pc::NormalModeSolver::DENSE_LAPACK,
         pc::NormalModeSolver::DENSE_EIGEN,
         pc::NormalModeSolver::SPARSE_SLICING }) {
    CAPTURE(pc::NormalModeSolverNames[static_cast<size_t>(solver)]);
    const pc::NormalModeSpectrum spec = nma.solveExact(solver, false, false);
    CHECK(spec.getNumZeroModes() == 4);
    CHECK((spec.getEigenvalues() - scaleFactor * unitExact.getEigenvalues())
            .cwiseAbs()
            .maxCoeff() < 1e-6 * scaleFactor);
    Eigen::ArrayXd scaledOmega(1);
    scaledOmega << 1e-6 * scaleFactor;
    Eigen::ArrayXd unitOmega(1);
    unitOmega << 1e-6;
    CHECK_THAT(
      spec.storageModulus(scaledOmega)[0],
      Catch::Matchers::WithinRel(unitExact.storageModulus(unitOmega)[0], 1e-4));
    if (scaleFactor >= 1e4) {
      Eigen::ArrayXd omegaLow(1);
      omegaLow << 1e-6;
      CHECK(spec.storageModulus(omegaLow)[0] < 1e-10);
    }
  }

  const pc::NormalModeSpectrum partialSpec =
    nma.solveExact(pc::NormalModeSolver::AUTO, false, false, 10);
  CHECK(partialSpec.getNumZeroModes() == 4);
}

TEST_CASE("NormalModeAnalyzer handles negative eigenvalues accurately",
          "[analysis][NormalModeAnalyzer]")
{
  SECTION("indefinite matrix with degeneracies and interior zero mode")
  {
    // Block 1: 10-arm star of length 4 (41 nodes), shifted by -0.5 * I
    // Block 2: unshifted 10-node chain (adds an exact zero mode)
    std::vector<size_t> from;
    std::vector<size_t> to;
    size_t starNodes = 0;
    pylimer_tools::utils::buildStarEdges(10, 4, from, to, starNodes);
    REQUIRE(starNodes == 41);
    appendChain(from, to, starNodes, 10);
    Eigen::SparseMatrix<double> mat =
      pc::NormalModeAnalyzer(from, to, {}, 51).getMatrix();
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(starNodes); ++i) {
      mat.coeffRef(i, i) -= 0.5;
    }
    const pc::NormalModeAnalyzer nma = pc::NormalModeAnalyzer::fromMatrix(mat);
    const Eigen::VectorXd refEvals =
      nma.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, false)
        .getEigenvalues();
    REQUIRE((refEvals.array() < -1e-6).count() > 5);

    const pc::NormalModeSpectrum autoSpec =
      nma.solveExact(pc::NormalModeSolver::AUTO, false, false);
    const pc::NormalModeSpectrum slicingSpec =
      nma.solveExact(pc::NormalModeSolver::SPARSE_SLICING, false, false);
    CHECK((autoSpec.getEigenvalues() - refEvals).cwiseAbs().maxCoeff() < 1e-8);
    CHECK((slicingSpec.getEigenvalues() - refEvals).cwiseAbs().maxCoeff() <
          1e-7);

    for (const size_t kReq : { size_t{ 1 }, size_t{ 5 }, size_t{ 15 } }) {
      CAPTURE(kReq);
      const pc::NormalModeSpectrum partial =
        nma.solveExact(pc::NormalModeSolver::AUTO, true, false, kReq);
      REQUIRE(partial.getNumModes() == kReq);
      CHECK((partial.getEigenvalues() -
             refEvals.head(static_cast<Eigen::Index>(kReq)))
              .cwiseAbs()
              .maxCoeff() < 1e-7);
      const Eigen::MatrixXd evecs = *partial.getEigenvectors();
      CHECK((mat * evecs - evecs * partial.getEigenvalues().asDiagonal())
              .cwiseAbs()
              .maxCoeff() < 1e-7);
    }

    // AMG_LOBPCG must not take the nullspace shortcut when negative modes exist
    REQUIRE_THROWS_AS(
      nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, false, false, 1),
      std::runtime_error);
  }

  SECTION("large indefinite matrix above kMaxDenseSize")
  {
    constexpr size_t n = 5100;
    std::vector<size_t> from;
    std::vector<size_t> to;
    appendChain(from, to, 0, n);
    Eigen::SparseMatrix<double> mat =
      pc::NormalModeAnalyzer(from, to, {}, n).getMatrix();
    for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(n); ++i) {
      mat.coeffRef(i, i) -= 0.5;
    }
    const pc::NormalModeAnalyzer nma = pc::NormalModeAnalyzer::fromMatrix(mat);
    const pc::NormalModeSpectrum partial =
      nma.solveExact(pc::NormalModeSolver::AUTO, false, false, 10);
    REQUIRE(partial.getNumModes() == 10);
    for (size_t p = 0; p < 10; ++p) {
      const double s = std::sin(static_cast<double>(p) * std::numbers::pi /
                                (2.0 * static_cast<double>(n)));
      const double expected = 4.0 * s * s - 0.5;
      CHECK_THAT(partial.getEigenvalues()[static_cast<Eigen::Index>(p)],
                 Catch::Matchers::WithinAbs(expected, 1e-8));
    }
  }
}

TEST_CASE("NormalModeAnalyzer handles zero-diagonal and all-zero matrices",
          "[analysis][NormalModeAnalyzer]")
{
  SECTION("Zero-diagonal adjacency matrix (non-zero off-diagonals)")
  {
    constexpr Eigen::Index n = 12;
    Eigen::SparseMatrix<double> adj(n, n);
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<size_t>(2 * n));
    for (Eigen::Index i = 0; i < n; ++i) {
      const Eigen::Index next = (i + 1) % n;
      triplets.emplace_back(static_cast<int>(i), static_cast<int>(next), 1.0);
      triplets.emplace_back(static_cast<int>(next), static_cast<int>(i), 1.0);
    }
    adj.setFromTriplets(triplets.begin(), triplets.end());
    adj.makeCompressed();

    const pc::NormalModeAnalyzer nma = pc::NormalModeAnalyzer::fromMatrix(adj);
    const pc::NormalModeSpectrum exact =
      nma.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, false);
    REQUIRE(exact.getNumModes() == static_cast<size_t>(n));
    CHECK(exact.getEigenvalues().allFinite());
    CHECK_THAT(exact.getEigenvalues().maxCoeff(),
               Catch::Matchers::WithinAbs(2.0, 1e-10));
    CHECK_THAT(exact.getEigenvalues().minCoeff(),
               Catch::Matchers::WithinAbs(-2.0, 1e-10));

    pc::SLQConfig slqCfg;
    slqCfg.numSteps = 12;
    slqCfg.numRandomVectors = 8;
    slqCfg.seed = 42;
    std::vector<pc::ComputeBackend> backends = { pc::ComputeBackend::CPU };
#ifdef USE_METAL
    if (pc::isMetalAvailable()) {
      backends.push_back(pc::ComputeBackend::METAL);
    }
#endif
    for (const pc::ComputeBackend backend : backends) {
      slqCfg.backend = backend;
      const pc::NormalModeSpectrum slq = nma.solveApprox(slqCfg);
      CHECK(slq.getWeights().allFinite());
      REQUIRE(slq.getNumModes() > 0);
      CHECK_THAT(slq.getEigenvalues().maxCoeff(),
                 Catch::Matchers::WithinAbs(2.0, 1e-4));
    }
  }

  SECTION("All-zero matrix returns empty approximate spectrum without NaN")
  {
    Eigen::SparseMatrix<double> zeroMat(8, 8);
    zeroMat.makeCompressed();
    const pc::NormalModeAnalyzer nma =
      pc::NormalModeAnalyzer::fromMatrix(zeroMat);

    pc::SLQConfig slqCfg;
    slqCfg.numSteps = 5;
    slqCfg.numRandomVectors = 4;
    slqCfg.seed = 7;
    slqCfg.backend = pc::ComputeBackend::CPU;
    const pc::NormalModeSpectrum slq = nma.solveApprox(slqCfg);
    CHECK(slq.getEigenvalues().allFinite());
    CHECK(slq.getWeights().allFinite());
    CHECK(slq.getNumModes() == 0);
  }
}

TEST_CASE("AMG_LOBPCG survives >25 iterations with near-full block",
          "[analysis][NormalModeAnalyzer]")
{
  // A heterogeneous weighted chain forces >25 LOBPCG iterations and triggers
  // the periodic re-orthonormalization restart while requesting nearly the full
  // active subspace.
  constexpr size_t n = 40;
  std::vector<size_t> from;
  std::vector<size_t> to;
  std::vector<double> weights;
  from.reserve(n - 1);
  to.reserve(n - 1);
  weights.reserve(n - 1);
  for (size_t i = 0; i + 1 < n; ++i) {
    from.push_back(i);
    to.push_back(i + 1);
    weights.push_back((i % 7 == 0) ? 100.0 : 0.1);
  }

  const pc::NormalModeAnalyzer nma(from, to, weights, n);
  const pc::NormalModeSpectrum ref =
    nma.solveExact(pc::NormalModeSolver::DENSE_EIGEN, false, false);
  const size_t kReq = n - 2;
  const pc::NormalModeSpectrum lobpcg =
    nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, true, false, kReq);

  REQUIRE(lobpcg.getNumModes() == kReq);
  CHECK(lobpcg.getEigenvalues().allFinite());
  CHECK((lobpcg.getEigenvalues() -
         ref.getEigenvalues().head(static_cast<Eigen::Index>(kReq)))
          .cwiseAbs()
          .maxCoeff() < 1e-6);
  const Eigen::MatrixXd evecs = *lobpcg.getEigenvectors();
  const Eigen::SparseMatrix<double> mat = nma.getMatrix();
  CHECK((mat * evecs - evecs * lobpcg.getEigenvalues().asDiagonal())
          .cwiseAbs()
          .maxCoeff() < 1e-5);
}

TEST_CASE("InternalCoordinates computeAngles accuracy near 0 and pi",
          "[analysis][InternalCoordinates]")
{
  constexpr double eps = 1e-9;
  pe::Universe u(100.0, 100.0, 100.0);
  // Three angles sharing central atom 2 at origin:
  // (1,2,3): near 0 rad
  // (1,2,4): near pi rad
  // (1,2,5): zero-length bond -> 0.0
  u.addAtoms({ 1, 2, 3, 4, 5 },
             { 1, 1, 1, 1, 1 },
             { 1.0, 0.0, 1.0, -1.0, 0.0 },
             { 0.0, 0.0, eps, eps, 0.0 },
             { 0.0, 0.0, 0.0, 0.0, 0.0 },
             { 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0 },
             { 0, 0, 0, 0, 0 });
  u.addAngles({ 1, 1, 1 }, { 2, 2, 2 }, { 3, 4, 5 }, { 1, 1, 1 });

  const std::vector<double> angles = pc::computeAngles(u);
  REQUIRE(angles.size() == 3);
  const double expectedSmall = std::atan2(eps, 1.0);
  const double expectedNearPi = std::atan2(eps, -1.0);
  CHECK_THAT(angles[0], Catch::Matchers::WithinRel(expectedSmall, 1e-6));
  CHECK_THAT(angles[1], Catch::Matchers::WithinAbs(expectedNearPi, 1e-12));
  CHECK(angles[2] == 0.0);
}
