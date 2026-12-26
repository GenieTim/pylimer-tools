#include "RouseBrownianSimulator.h"

#include "../entities/Universe.h"
#include "../utils/BlockJacobiCg.h"
#include "../utils/GraphLaplacianUtils.h"
#include "../utils/utilityMacros.h"
#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <unsupported/Eigen/FFT>
#include <utility>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::sim {

namespace {

  void validateTrajectoryFrames(const std::vector<Eigen::MatrixXd>& trajectory)
  {
    INVALIDARG_EXP_IFN(!trajectory.empty(), "Trajectory cannot be empty");
    const Eigen::Index numNodes = trajectory[0].rows();
    INVALIDARG_EXP_IFN(
      numNodes > 0 && trajectory[0].cols() == 3,
      "Trajectory frames must have dimensions (numNodes, 3) with numNodes > 0");
    for (size_t t = 1; t < trajectory.size(); ++t) {
      INVALIDARG_EXP_IFN(
        trajectory[t].rows() == numNodes && trajectory[t].cols() == 3,
        "All trajectory frames must have uniform (numNodes, 3) dimensions");
    }
  }

  constexpr size_t kFftThreshold = 32;

  Eigen::Index computeValidatedFftLength(const size_t numFrames)
  {
    // Largest power of two representable by Eigen::FFT's int sizes is 2^30
    RUNTIME_EXP_IFN(numFrames <= (size_t{ 1 } << 29),
                    "Trajectory is too long for the FFT");
    return static_cast<Eigen::Index>(std::bit_ceil(2 * numFrames));
  }

  Eigen::VectorXd finalizeMSDFromPower(const Eigen::VectorXd& dTotal,
                                       const Eigen::VectorXd& powerSum,
                                       const size_t numFrames,
                                       const Eigen::Index fftLen,
                                       const double normDenom)
  {
    const Eigen::VectorXcd powerComplex = powerSum.cast<std::complex<double>>();
    Eigen::VectorXcd corr(fftLen);
    Eigen::FFT<double> fft;
    fft.inv(corr, powerComplex);

    std::vector<double> prefix(numFrames + 1, 0.0);
    for (size_t t = 0; t < numFrames; ++t) {
      prefix[t + 1] = prefix[t] + dTotal(static_cast<Eigen::Index>(t));
    }

    Eigen::VectorXd msd =
      Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numFrames));
    for (size_t tau = 1; tau < numFrames; ++tau) {
      const Eigen::Index tauIdx = static_cast<Eigen::Index>(tau);
      const double s1 =
        prefix[numFrames - tau] + (prefix[numFrames] - prefix[tau]);
      const double s2 = corr(tauIdx).real();
      const double denom = static_cast<double>(numFrames - tau) * normDenom;
      const double diff = s1 - 2.0 * s2;
      msd(tauIdx) = (diff < 0.0) ? 0.0 : (diff / denom);
    }

    return msd;
  }

  Eigen::VectorXd computeTimeAveragedMSDFFT(
    const std::vector<Eigen::MatrixXd>& trajectory,
    const Eigen::Index numFrames,
    const Eigen::Index numNodes)
  {
    const size_t M = static_cast<size_t>(numFrames);
    const Eigen::Index fftLen = computeValidatedFftLength(M);

    Eigen::VectorXd dTotal = Eigen::VectorXd::Zero(numFrames);
    Eigen::VectorXd powerSum = Eigen::VectorXd::Zero(fftLen);

    // Gather a few nodes per pass over the frames, as each frame is a separate
    // matrix. The number of series per block (3 per node) is even.
    constexpr Eigen::Index kNodesPerBlock = 16;
    const Eigen::Index numBlocks =
      (numNodes + kNodesPerBlock - 1) / kNodesPerBlock;

#ifdef OPENMP_FOUND
    const int nThreads =
      std::min(omp_get_max_threads(),
               static_cast<int>(std::min<Eigen::Index>(
                 numBlocks, std::numeric_limits<int>::max())));
#pragma omp parallel if (numBlocks > 1) num_threads(nThreads)
#endif
    {
      Eigen::FFT<double> fft;
      Eigen::VectorXcd timeBuf = Eigen::VectorXcd::Zero(fftLen);
      Eigen::VectorXcd freqBuf(fftLen);
      Eigen::VectorXd localD = Eigen::VectorXd::Zero(numFrames);
      Eigen::VectorXd localPower = Eigen::VectorXd::Zero(fftLen);
      Eigen::MatrixXd series =
        Eigen::MatrixXd::Zero(numFrames, 3 * kNodesPerBlock);

#ifdef OPENMP_FOUND
#pragma omp for schedule(static)
#endif
      for (Eigen::Index block = 0; block < numBlocks; ++block) {
        const Eigen::Index firstNode = block * kNodesPerBlock;
        const Eigen::Index blockSize =
          std::min(kNodesPerBlock, numNodes - firstNode);
        series.setZero();
        for (Eigen::Index t = 0; t < numFrames; ++t) {
          const Eigen::MatrixXd& frame = trajectory[static_cast<size_t>(t)];
          for (Eigen::Index c = 0; c < 3; ++c) {
            for (Eigen::Index i = 0; i < blockSize; ++i) {
              const double val =
                frame(firstNode + i, c) - trajectory[0](firstNode + i, c);
              series(t, 3 * i + c) = val;
              localD(t) += val * val;
            }
          }
        }

        // Transform two real series a, b at once: the real part of the
        // autocorrelation of a + ib is the sum of both autocorrelations
        for (Eigen::Index q = 0; q < 3 * blockSize; q += 2) {
          for (Eigen::Index t = 0; t < numFrames; ++t) {
            timeBuf(t) = std::complex<double>(series(t, q), series(t, q + 1));
          }
          fft.fwd(freqBuf, timeBuf);
          localPower += freqBuf.cwiseAbs2();
        }
      }

#ifdef OPENMP_FOUND
#pragma omp critical(rouse_msd_reduce)
#endif
      {
        dTotal += localD;
        powerSum += localPower;
      }
    }

    return finalizeMSDFromPower(
      dTotal, powerSum, M, fftLen, static_cast<double>(numNodes));
  }

  Eigen::VectorXd computeVectorSeriesAutocorrelationFFT(
    const std::vector<Eigen::Vector3d>& series,
    const double normFactor)
  {
    const size_t M = series.size();
    const Eigen::Index numFrames = static_cast<Eigen::Index>(M);
    const Eigen::Index fftLen = computeValidatedFftLength(M);

    Eigen::FFT<double> fft;
    Eigen::VectorXcd timeBuf = Eigen::VectorXcd::Zero(fftLen);
    Eigen::VectorXcd freqBuf(fftLen);
    Eigen::VectorXd powerSum = Eigen::VectorXd::Zero(fftLen);

    for (Eigen::Index c = 0; c < 3; ++c) {
      for (size_t t = 0; t < M; ++t) {
        timeBuf(static_cast<Eigen::Index>(t)) =
          std::complex<double>(series[t](c), 0.0);
      }
      fft.fwd(freqBuf, timeBuf);
      powerSum += freqBuf.cwiseAbs2();
    }

    const Eigen::VectorXcd powerComplex = powerSum.cast<std::complex<double>>();
    Eigen::VectorXcd rawCorr(fftLen);
    fft.inv(rawCorr, powerComplex);

    Eigen::VectorXd corr(numFrames);
    for (size_t tau = 0; tau < M; ++tau) {
      const Eigen::Index tauIdx = static_cast<Eigen::Index>(tau);
      const double count = static_cast<double>(M - tau);
      corr(tauIdx) = (rawCorr(tauIdx).real() / count) / normFactor;
    }

    return corr;
  }

  bool hasImageFlags(const pylimer_tools::entities::Universe& universe)
  {
    const pylimer_tools::entities::AtomTable& atoms = universe.atoms();
    const auto isNonZero = [](const int32_t flag) { return flag != 0; };
    return std::ranges::any_of(atoms.nx, isNonZero) ||
           std::ranges::any_of(atoms.ny, isNonZero) ||
           std::ranges::any_of(atoms.nz, isNonZero);
  }

  /**
   * @brief Unwrap by walking along the bonds. The first atom of each molecule
   * keeps its position.
   */
  Eigen::VectorXd unwrapAlongBonds(
    const pylimer_tools::entities::Universe& universe,
    const Eigen::SparseMatrix<double>& laplacian)
  {
    const Eigen::VectorXd& wrapped = universe.getVertexCoordinates();
    Eigen::VectorXd coords =
      universe.getAssumedVertexCoordinates(universe.getBox());
    std::vector<std::vector<size_t>> molecules;
    pylimer_tools::utils::computeConnectedComponents(laplacian, molecules);
    for (const std::vector<size_t>& molecule : molecules) {
      const Eigen::Index first =
        3 * static_cast<Eigen::Index>(molecule.front());
      const Eigen::Vector3d shift =
        wrapped.segment<3>(first) - coords.segment<3>(first);
      for (const size_t vertex : molecule) {
        coords.segment<3>(3 * static_cast<Eigen::Index>(vertex)) += shift;
      }
    }
    return coords;
  }

  Eigen::VectorXd unwrapCoordinates(
    const pylimer_tools::entities::Universe& universe,
    const Eigen::SparseMatrix<double>& laplacian,
    const RouseUnwrapMode mode)
  {
    switch (mode) {
      case RouseUnwrapMode::AUTO:
        return unwrapCoordinates(universe,
                                 laplacian,
                                 hasImageFlags(universe)
                                   ? RouseUnwrapMode::IMAGE_FLAGS
                                   : RouseUnwrapMode::BOND_CONTOUR);
      case RouseUnwrapMode::IMAGE_FLAGS:
        return universe.getUnwrappedVertexCoordinates(universe.getBox());
      case RouseUnwrapMode::BOND_CONTOUR:
        return unwrapAlongBonds(universe, laplacian);
      default:
        throw std::invalid_argument("Unknown RouseUnwrapMode");
    }
  }

  /** Largest factor RouseSolverType::AUTO accepts, about 1 GB */
  constexpr size_t kMaxAutoFactorNonZeros = 100'000'000;

  /**
   * @brief Upper estimate of the iterations of Jacobi-preconditioned CG for
   * I + alpha * L.
   *
   * The spectrum of the preconditioned matrix lies in [1 / (1 + alpha d), 2],
   * with d the largest degree, as 1 + alpha d is its largest diagonal entry and
   * it is diagonally dominant. The error decreases by
   * (sqrt(kappa) - 1) / (sqrt(kappa) + 1) per iteration.
   */
  double estimateCgIterations(const double maxDiagonal, const double tolerance)
  {
    const double alphaDegree = maxDiagonal - 1.0;
    if (alphaDegree <= 0.0) {
      return 1.0;
    }
    const double kappa = 1.0 + 2.0 * alphaDegree;
    const double rate = (std::sqrt(kappa) - 1.0) / (std::sqrt(kappa) + 1.0);
    return std::max(1.0, std::log(2.0 / tolerance) / -std::log(rate));
  }

} // namespace

void
RouseBrownianSimulator::validateSimulationParameters(const double gamma,
                                                     const double k,
                                                     const double T,
                                                     const double dt)
{
  INVALIDARG_EXP_IFN(std::isfinite(gamma) && gamma > 0.0,
                     "Friction gamma must be finite and positive");
  INVALIDARG_EXP_IFN(std::isfinite(k) && k > 0.0,
                     "Spring constant k must be finite and positive");
  INVALIDARG_EXP_IFN(std::isfinite(T) && T >= 0.0,
                     "Temperature T must be finite and non-negative");
  INVALIDARG_EXP_IFN(std::isfinite(dt) && dt > 0.0,
                     "Time step dt must be finite and positive");
}

RouseBrownianSimulator::RouseBrownianSimulator(
  const std::vector<size_t>& springFrom,
  const std::vector<size_t>& springTo,
  const double gamma,
  const double k,
  const double T,
  const double dt,
  const size_t numNodes,
  const std::vector<double>& weights)
  : gamma_(gamma)
  , k_(k)
  , T_(T)
  , dt_(dt)
{
  validateSimulationParameters(gamma_, k_, T_, dt_);

  initializeFromEdges(springFrom, springTo, numNodes, weights);
  positions_ = Eigen::MatrixXd::Zero(numNodes_, 3);
  rhsBuffer_.resize(numNodes_, 3);
  updateShiftedMatrixAndFactorization();
}

RouseBrownianSimulator::RouseBrownianSimulator(
  const Eigen::SparseMatrix<double>& L,
  const double gamma,
  const double k,
  const double T,
  const double dt)
  : numNodes_(L.rows())
  , gamma_(gamma)
  , k_(k)
  , T_(T)
  , dt_(dt)
  , L_(L)
{
  validateSimulationParameters(gamma_, k_, T_, dt_);
  L_.makeCompressed();
  pylimer_tools::utils::validateGraphLaplacian(L_);

  positions_ = Eigen::MatrixXd::Zero(numNodes_, 3);
  rhsBuffer_.resize(numNodes_, 3);
  updateShiftedMatrixAndFactorization();
}

RouseBrownianSimulator::RouseBrownianSimulator(
  const pylimer_tools::entities::Universe& universe,
  const double gamma,
  const double k,
  const double T,
  const double dt,
  const RouseUnwrapMode unwrapMode)
  : gamma_(gamma)
  , k_(k)
  , T_(T)
  , dt_(dt)
{
  validateSimulationParameters(gamma_, k_, T_, dt_);

  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  size_t nNodes = 0;
  pylimer_tools::utils::extractUniverseEdges(
    universe, springFrom, springTo, nNodes);
  initializeFromEdges(springFrom, springTo, nNodes, {});

  positions_.resize(numNodes_, 3);
  setPositionsFlattened(unwrapCoordinates(universe, L_, unwrapMode), true);

  rhsBuffer_.resize(numNodes_, 3);
  updateShiftedMatrixAndFactorization();
}

RouseBrownianSimulator
RouseBrownianSimulator::fromMatrix(const Eigen::SparseMatrix<double>& L,
                                   const double gamma,
                                   const double k,
                                   const double T,
                                   const double dt)
{
  return RouseBrownianSimulator(L, gamma, k, T, dt);
}

RouseBrownianSimulator
RouseBrownianSimulator::fromUniverse(
  const pylimer_tools::entities::Universe& universe,
  const double gamma,
  const double k,
  const double T,
  const double dt,
  const RouseUnwrapMode unwrapMode)
{
  return RouseBrownianSimulator(universe, gamma, k, T, dt, unwrapMode);
}

void
RouseBrownianSimulator::initializeFromEdges(
  const std::vector<size_t>& springFrom,
  const std::vector<size_t>& springTo,
  const size_t numNodes,
  const std::vector<double>& weights)
{
  size_t resolvedNumNodes = 0;
  L_ = pylimer_tools::utils::assembleGraphLaplacian(
    springFrom, springTo, weights, numNodes, &resolvedNumNodes);
  numNodes_ = static_cast<Eigen::Index>(resolvedNumNodes);
}

void
RouseBrownianSimulator::updateShiftedMatrixAndFactorization()
{
  // A = I + dt * (k / gamma) * L
  A_ =
    pylimer_tools::utils::scaleAndShiftDiagonal(L_, dt_ * (k_ / gamma_), 1.0);
  solverFactorized_ = false;
}

void
RouseBrownianSimulator::analyzeFactorization() const
{
  if (!factorizationAnalyzed_) {
    factorizationCost_ =
      pylimer_tools::utils::analyzeCholeskyCost(A_, kMaxAutoFactorNonZeros);
    factorizationAnalyzed_ = true;
  }
}

RouseSolverType
RouseBrownianSimulator::chooseSolverType() const
{
  this->analyzeFactorization();
  if (!factorizationCost_.has_value()) {
    return RouseSolverType::CONJUGATE_GRADIENT;
  }

  // Approximate time per step and coordinate in ns, fitted to measurements on
  // bead chains and networks of 2e4 to 1e6 beads. The factorization is spread
  // over an assumed number of steps.
  constexpr double kAssumedSteps = 100.0;
  constexpr double kFactorizationFlopsPerNs = 10.0;
  const double n = static_cast<double>(numNodes_);
  const double directCost =
    3.0 * n + 2.0 * static_cast<double>(factorizationCost_->factorNonZeros) +
    factorizationCost_->factorizationFlops /
      (kFactorizationFlopsPerNs * 3.0 * kAssumedSteps);
  const double cgCost =
    8.0 * n + estimateCgIterations(A_.diagonal().maxCoeff(), cgTolerance_) *
                (0.4 * n + 0.1 * static_cast<double>(A_.nonZeros()));
  return directCost <= cgCost ? RouseSolverType::DIRECT_LDLT
                              : RouseSolverType::CONJUGATE_GRADIENT;
}

RouseSolverType
RouseBrownianSimulator::getEffectiveSolverType() const
{
  return solverType_ == RouseSolverType::AUTO ? this->chooseSolverType()
                                              : solverType_;
}

void
RouseBrownianSimulator::ensureFactorized() const
{
  if (solverFactorized_) {
    return;
  }
  ldltSolver_.reset();
  lltSolver_.reset();
  switch (this->getEffectiveSolverType()) {
    case RouseSolverType::DIRECT_LDLT: {
      this->analyzeFactorization();
      // every edge of a forest has exactly one entry in the factor
      const bool hasFillIn = !factorizationCost_.has_value() ||
                             2 * factorizationCost_->factorNonZeros >
                               static_cast<size_t>(A_.nonZeros() + numNodes_);
      ldltSolver_ = std::make_unique<pylimer_tools::utils::SparseLDLTSolver>(
        hasFillIn ? pylimer_tools::utils::SparseLDLTBackend::PLATFORM_DEFAULT
                  : pylimer_tools::utils::SparseLDLTBackend::SIMPLICIAL_LDLT);
      RUNTIME_EXP_IFN(ldltSolver_->compute(A_),
                      "Sparse LDLT factorization of A failed");
      break;
    }
    case RouseSolverType::DIRECT_LLT:
      lltSolver_ =
        std::make_unique<Eigen::SimplicialLLT<Eigen::SparseMatrix<double>>>();
      lltSolver_->compute(A_);
      RUNTIME_EXP_IFN(lltSolver_->info() == Eigen::Success,
                      "SimplicialLLT factorization of A failed");
      break;
    case RouseSolverType::CONJUGATE_GRADIENT:
      break;
    default:
      throw std::invalid_argument("Unknown RouseSolverType");
  }
  solverFactorized_ = true;
}

void
RouseBrownianSimulator::solveShiftedRHS(const Eigen::MatrixXd& rhs,
                                        Eigen::MatrixXd& result)
{
  ensureFactorized();
  if (ldltSolver_ != nullptr) {
    ldltSolver_->solve(rhs, result);
    return;
  }
  if (lltSolver_ != nullptr) {
    result.noalias() = lltSolver_->solve(rhs);
    return;
  }
  // the previous positions, still in `result`, are the initial guess. They are
  // only replaced on success, such that a failed step can be repeated.
  cgSolutionBuffer_ = result;
  const pylimer_tools::utils::BlockCgResult cg =
    pylimer_tools::utils::solveBlockJacobiCg<3>(
      A_,
      rhs,
      cgSolutionBuffer_,
      cgTolerance_,
      static_cast<int>(std::min<Eigen::Index>(
        this->getCGMaxIterations(), std::numeric_limits<int>::max())));
  RUNTIME_EXP_IFN(cg.allConverged, "ConjugateGradient solve of A failed");
  result.swap(cgSolutionBuffer_);
}

void
RouseBrownianSimulator::pollIfDue()
{
  // a step of a large system takes long enough to poll more often
  constexpr size_t kMaxStepsPerPoll = 64;
  constexpr size_t kNodeStepsPerPoll = 1'000'000;
  ++stepsSincePoll_;
  if (stepsSincePoll_ >= kMaxStepsPerPoll ||
      stepsSincePoll_ * static_cast<size_t>(numNodes_) >= kNodeStepsPerPoll) {
    stepsSincePoll_ = 0;
    if (pollCallback_) {
      pollCallback_();
    }
  }
}

void
RouseBrownianSimulator::setPollCallback(std::function<void()> callback)
{
  pollCallback_ = std::move(callback);
}

void
RouseBrownianSimulator::setParameters(const double gamma,
                                      const double k,
                                      const double T,
                                      const double dt)
{
  validateSimulationParameters(gamma, k, T, dt);

  const bool needsUpdate = (gamma != gamma_ || k != k_ || dt != dt_);
  gamma_ = gamma;
  k_ = k;
  T_ = T;
  dt_ = dt;

  if (needsUpdate) {
    updateShiftedMatrixAndFactorization();
  }
}

void
RouseBrownianSimulator::setGamma(const double gamma)
{
  setParameters(gamma, k_, T_, dt_);
}

void
RouseBrownianSimulator::setK(const double k)
{
  setParameters(gamma_, k, T_, dt_);
}

void
RouseBrownianSimulator::setTemperature(const double T)
{
  setParameters(gamma_, k_, T, dt_);
}

void
RouseBrownianSimulator::setDt(const double dt)
{
  setParameters(gamma_, k_, T_, dt);
}

void
RouseBrownianSimulator::setKB(const double kB)
{
  INVALIDARG_EXP_IFN(std::isfinite(kB) && kB > 0.0,
                     "Boltzmann constant kB must be finite and positive");
  kB_ = kB;
}

void
RouseBrownianSimulator::setSolverType(const RouseSolverType type)
{
  if (type != solverType_) {
    solverType_ = type;
    solverFactorized_ = false;
    ldltSolver_.reset();
    lltSolver_.reset();
    cgSolutionBuffer_ = Eigen::MatrixXd();
  }
}

void
RouseBrownianSimulator::setCGTolerance(const double tol)
{
  INVALIDARG_EXP_IFN(std::isfinite(tol) && tol > 0.0,
                     "CG tolerance must be finite and positive");
  if (tol != cgTolerance_) {
    cgTolerance_ = tol;
    if (solverType_ == RouseSolverType::AUTO) {
      solverFactorized_ = false;
    }
  }
}

void
RouseBrownianSimulator::setCGMaxIterations(const Eigen::Index maxIter)
{
  INVALIDARG_EXP_IFN(maxIter > 0, "CG max iterations must be positive");
  cgMaxIterations_ = maxIter;
}

void
RouseBrownianSimulator::setSeed(const uint64_t seed)
{
  rng_.seed(seed);
  normalDist_.reset();
}

void
RouseBrownianSimulator::setPositions(const Eigen::MatrixXd& positions)
{
  INVALIDARG_EXP_IFN(positions.rows() == numNodes_ && positions.cols() == 3,
                     "Positions matrix must have dimensions (numNodes, 3)");
  INVALIDARG_EXP_IFN(positions.allFinite(),
                     "Positions matrix must contain only finite values");
  positions_ = positions;
}

void
RouseBrownianSimulator::setPositionsFlattened(const Eigen::VectorXd& r,
                                              const bool interleaved)
{
  INVALIDARG_EXP_IFN(r.size() == numNodes_ * 3,
                     "Flattened positions vector must have size 3 * numNodes");
  INVALIDARG_EXP_IFN(
    r.allFinite(),
    "Flattened positions vector must contain only finite values");

  if (interleaved) {
    positions_.noalias() = r.reshaped<Eigen::RowMajor>(numNodes_, 3);
  } else {
    positions_.col(0) = r.segment(0, numNodes_);
    positions_.col(1) = r.segment(numNodes_, numNodes_);
    positions_.col(2) = r.segment(2 * numNodes_, numNodes_);
  }
}

Eigen::VectorXd
RouseBrownianSimulator::getPositionsFlattened(const bool interleaved) const
{
  Eigen::VectorXd r(numNodes_ * 3);
  if (interleaved) {
    r.reshaped(3, numNodes_).noalias() = positions_.transpose();
  } else {
    r.segment(0, numNodes_) = positions_.col(0);
    r.segment(numNodes_, numNodes_) = positions_.col(1);
    r.segment(2 * numNodes_, numNodes_) = positions_.col(2);
  }
  return r;
}

void
RouseBrownianSimulator::initializeLinearPositions(
  const double bondLength,
  const pylimer_tools::entities::Axis axis)
{
  INVALIDARG_EXP_IFN(std::isfinite(bondLength) && bondLength >= 0.0,
                     "bondLength must be finite and non-negative");
  const Eigen::Index axisIdx = static_cast<Eigen::Index>(axis);
  INVALIDARG_EXP_IFN(axisIdx >= 0 && axisIdx < 3,
                     "axis must be Axis::X, Axis::Y, or Axis::Z");
  positions_ = Eigen::MatrixXd::Zero(numNodes_, 3);
  for (Eigen::Index i = 0; i < numNodes_; ++i) {
    positions_(i, axisIdx) = static_cast<double>(i) * bondLength;
  }
}

void
RouseBrownianSimulator::initializeRandomWalk(const double bondLength,
                                             const uint64_t seed)
{
  INVALIDARG_EXP_IFN(std::isfinite(bondLength) && bondLength >= 0.0,
                     "bondLength must be finite and non-negative");
  std::mt19937_64 gen(seed);
  std::normal_distribution<double> dist(0.0, 1.0);

  positions_ = Eigen::MatrixXd::Zero(numNodes_, 3);
  for (Eigen::Index i = 1; i < numNodes_; ++i) {
    const double dx = dist(gen);
    const double dy = dist(gen);
    const double dz = dist(gen);
    Eigen::Vector3d step(dx, dy, dz);
    const double norm = step.norm();
    if (norm > 0.0) {
      step /= norm;
    } else {
      step = Eigen::Vector3d(1.0, 0.0, 0.0);
    }
    positions_.row(i) = positions_.row(i - 1) + (bondLength * step).transpose();
  }
}

void
RouseBrownianSimulator::stepImpl(const size_t numSteps,
                                 const bool stochastic,
                                 const Eigen::MatrixXd* externalForces)
{
  if (externalForces != nullptr) {
    INVALIDARG_EXP_IFN(
      externalForces->rows() == numNodes_ && externalForces->cols() == 3,
      "External forces matrix must have dimensions (numNodes, 3)");
    INVALIDARG_EXP_IFN(
      externalForces->allFinite(),
      "External forces matrix must contain only finite values");
  }

  const double sigma = (stochastic && T_ > 0.0)
                         ? std::sqrt(2.0 * getDiffusionCoefficient() * dt_)
                         : 0.0;
  const double forceCoeff = (externalForces != nullptr) ? (dt_ / gamma_) : 0.0;

  for (size_t s = 0; s < numSteps; ++s) {
    if (externalForces != nullptr) {
      rhsBuffer_.noalias() = positions_ + forceCoeff * (*externalForces);
    } else {
      rhsBuffer_.noalias() = positions_;
    }

    if (sigma > 0.0) {
      for (Eigen::Index c = 0; c < 3; ++c) {
        double* rhsCol = rhsBuffer_.col(c).data();
        for (Eigen::Index i = 0; i < numNodes_; ++i) {
          rhsCol[i] += sigma * normalDist_(rng_);
        }
      }
    }

    solveShiftedRHS(rhsBuffer_, positions_);
    pollIfDue();
  }
}

void
RouseBrownianSimulator::step(const size_t numSteps)
{
  stepImpl(numSteps, true, nullptr);
}

void
RouseBrownianSimulator::stepWithExternalForces(const Eigen::MatrixXd& forces,
                                               const size_t numSteps)
{
  stepImpl(numSteps, true, &forces);
}

void
RouseBrownianSimulator::stepDeterministic(const size_t numSteps)
{
  stepImpl(numSteps, false, nullptr);
}

void
RouseBrownianSimulator::stepDeterministicWithExternalForces(
  const Eigen::MatrixXd& forces,
  const size_t numSteps)
{
  stepImpl(numSteps, false, &forces);
}

Eigen::Vector3d
RouseBrownianSimulator::getCenterOfMass() const
{
  return positions_.colwise().mean().transpose();
}

Eigen::Vector3d
RouseBrownianSimulator::getEndToEndVector(
  const size_t nodeA,
  const std::optional<size_t> nodeB) const
{
  const size_t numNodesSz = static_cast<size_t>(numNodes_);
  const size_t resolvedNodeB = nodeB.value_or(numNodesSz - 1);
  INVALIDINDEX_EXP_IFN(nodeA < numNodesSz && resolvedNodeB < numNodesSz,
                       "End-to-end node index out of range");

  return (positions_.row(static_cast<Eigen::Index>(resolvedNodeB)) -
          positions_.row(static_cast<Eigen::Index>(nodeA)))
    .transpose();
}

double
RouseBrownianSimulator::getEndToEndDistance(
  const size_t nodeA,
  const std::optional<size_t> nodeB) const
{
  return getEndToEndVector(nodeA, nodeB).norm();
}

double
RouseBrownianSimulator::getRadiusOfGyration() const
{
  if (numNodes_ <= 1) {
    return 0.0;
  }
  const Eigen::Vector3d cm = getCenterOfMass();
  const double rgSq = (positions_.rowwise() - cm.transpose()).squaredNorm();
  return std::sqrt(rgSq / static_cast<double>(numNodes_));
}

double
RouseBrownianSimulator::getPotentialEnergy() const
{
  return 0.5 * k_ * positions_.cwiseProduct(L_ * positions_).sum();
}

RouseSimulationResult
RouseBrownianSimulator::run(const size_t totalSteps,
                            const size_t sampleInterval,
                            const bool saveTrajectory,
                            const size_t endToEndNodeA,
                            const std::optional<size_t> endToEndNodeB)
{
  INVALIDARG_EXP_IFN(sampleInterval > 0, "sampleInterval must be > 0");
  const size_t numNodesSz = static_cast<size_t>(numNodes_);
  const size_t resolvedNodeB = endToEndNodeB.value_or(numNodesSz - 1);
  INVALIDINDEX_EXP_IFN(endToEndNodeA < numNodesSz && resolvedNodeB < numNodesSz,
                       "End-to-end node index out of range");

  const size_t numSamples = totalSteps / sampleInterval + 1;
  RouseSimulationResult result;
  result.times = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numSamples));
  result.msd = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numSamples));
  result.msdCenterOfMass =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numSamples));
  result.endToEndCorrelation =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numSamples));

  if (saveTrajectory) {
    result.trajectory.reserve(numSamples);
  }

  const Eigen::MatrixXd initialPos = positions_;
  const Eigen::Vector3d initialCM = getCenterOfMass();
  const Eigen::Vector3d initialR_ee =
    getEndToEndVector(endToEndNodeA, resolvedNodeB);
  const double initialR_eeSq = initialR_ee.squaredNorm();
  const double normFactor = (initialR_eeSq > 0.0) ? initialR_eeSq : 1.0;

  // Record t = 0
  result.times(0) = 0.0;
  result.msd(0) = 0.0;
  result.msdCenterOfMass(0) = 0.0;
  result.endToEndCorrelation(0) = initialR_eeSq / normFactor;
  if (saveTrajectory) {
    result.trajectory.push_back(positions_);
  }

  size_t currentStep = 0;
  const Eigen::Index numSamplesIdx = static_cast<Eigen::Index>(numSamples);
  Eigen::Index sampleIdx = 1;
  while (currentStep < totalSteps) {
    const size_t stepsToTake =
      std::min(sampleInterval, totalSteps - currentStep);
    step(stepsToTake);
    currentStep += stepsToTake;

    if (currentStep % sampleInterval == 0 && sampleIdx < numSamplesIdx) {
      const double t = static_cast<double>(currentStep) * dt_;
      result.times(sampleIdx) = t;

      // Bead MSD: (1/N) * sum_i |r_i(t) - r_i(0)|^2
      result.msd(sampleIdx) = (positions_ - initialPos).squaredNorm() /
                              static_cast<double>(numNodes_);

      // Center of mass MSD: |r_cm(t) - r_cm(0)|^2
      const Eigen::Vector3d curCM = getCenterOfMass();
      result.msdCenterOfMass(sampleIdx) = (curCM - initialCM).squaredNorm();

      // End-to-end vector autocorrelation: <R_ee(t) . R_ee(0)> / |R_ee(0)|^2
      const Eigen::Vector3d curR_ee =
        getEndToEndVector(endToEndNodeA, resolvedNodeB);
      result.endToEndCorrelation(sampleIdx) =
        curR_ee.dot(initialR_ee) / normFactor;

      if (saveTrajectory) {
        result.trajectory.push_back(positions_);
      }
      ++sampleIdx;
    }
  }

  return result;
}

Eigen::VectorXd
RouseBrownianSimulator::computeMSD(
  const std::vector<Eigen::MatrixXd>& trajectory,
  const bool timeAveraged)
{
  validateTrajectoryFrames(trajectory);
  const size_t M = trajectory.size();
  const Eigen::Index numFrames = static_cast<Eigen::Index>(M);
  const Eigen::Index N = trajectory[0].rows();

  Eigen::VectorXd msd = Eigen::VectorXd::Zero(numFrames);

  if (!timeAveraged) {
    const Eigen::MatrixXd& r0 = trajectory[0];
    for (size_t t = 0; t < M; ++t) {
      msd(static_cast<Eigen::Index>(t)) =
        (trajectory[t] - r0).squaredNorm() / static_cast<double>(N);
    }
  } else if (M <= kFftThreshold) {
    for (Eigen::Index tau = 0; tau < numFrames; ++tau) {
      double sumSq = 0.0;
      const size_t tauSz = static_cast<size_t>(tau);
      const size_t count = M - tauSz;
      for (size_t t = 0; t < count; ++t) {
        sumSq += (trajectory[t + tauSz] - trajectory[t]).squaredNorm();
      }
      msd(tau) = sumSq / (static_cast<double>(count) * static_cast<double>(N));
    }
  } else {
    msd = computeTimeAveragedMSDFFT(trajectory, numFrames, N);
  }

  return msd;
}

Eigen::VectorXd
RouseBrownianSimulator::computeCenterOfMassMSD(
  const std::vector<Eigen::MatrixXd>& trajectory,
  const bool timeAveraged)
{
  validateTrajectoryFrames(trajectory);

  // The center of mass is a trajectory of a single node
  std::vector<Eigen::MatrixXd> centersOfMass;
  centersOfMass.reserve(trajectory.size());
  for (const Eigen::MatrixXd& frame : trajectory) {
    centersOfMass.emplace_back(frame.colwise().mean());
  }

  return computeMSD(centersOfMass, timeAveraged);
}

Eigen::VectorXd
RouseBrownianSimulator::computeEndToEndAutocorrelation(
  const std::vector<Eigen::MatrixXd>& trajectory,
  const size_t nodeA,
  const std::optional<size_t> nodeB,
  const bool timeAveraged)
{
  validateTrajectoryFrames(trajectory);
  const size_t M = trajectory.size();
  const Eigen::Index numFrames = static_cast<Eigen::Index>(M);
  const size_t N = static_cast<size_t>(trajectory[0].rows());
  const size_t resolvedNodeB = nodeB.value_or(N - 1);
  INVALIDINDEX_EXP_IFN(nodeA < N && resolvedNodeB < N,
                       "Node index out of range");

  const Eigen::Index nodeAIdx = static_cast<Eigen::Index>(nodeA);
  const Eigen::Index nodeBIdx = static_cast<Eigen::Index>(resolvedNodeB);
  std::vector<Eigen::Vector3d> r_ee(M);
  for (size_t t = 0; t < M; ++t) {
    r_ee[t] =
      (trajectory[t].row(nodeBIdx) - trajectory[t].row(nodeAIdx)).transpose();
  }

  Eigen::VectorXd corr = Eigen::VectorXd::Zero(numFrames);

  if (!timeAveraged) {
    const double norm0Sq = r_ee[0].squaredNorm();
    const double normFactor = (norm0Sq > 0.0) ? norm0Sq : 1.0;
    for (size_t t = 0; t < M; ++t) {
      corr(static_cast<Eigen::Index>(t)) = r_ee[t].dot(r_ee[0]) / normFactor;
    }
  } else {
    double totalNormSq = 0.0;
    for (size_t t = 0; t < M; ++t) {
      totalNormSq += r_ee[t].squaredNorm();
    }
    const double meanNormSq = totalNormSq / static_cast<double>(M);
    const double normFactor = (meanNormSq > 0.0) ? meanNormSq : 1.0;

    if (M <= kFftThreshold) {
      for (Eigen::Index tau = 0; tau < numFrames; ++tau) {
        double sumDot = 0.0;
        const size_t tauSz = static_cast<size_t>(tau);
        const size_t count = M - tauSz;
        for (size_t t = 0; t < count; ++t) {
          sumDot += r_ee[t + tauSz].dot(r_ee[t]);
        }
        corr(tau) = (sumDot / static_cast<double>(count)) / normFactor;
      }
    } else {
      corr = computeVectorSeriesAutocorrelationFFT(r_ee, normFactor);
    }
  }

  return corr;
}

RouseBrownianSimulator
RouseBrownianSimulator::createLinearChain(const size_t numNodes,
                                          const double gamma,
                                          const double k,
                                          const double T,
                                          const double dt)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  pylimer_tools::utils::buildLinearChainEdges(numNodes, from, to);
  return RouseBrownianSimulator(from, to, gamma, k, T, dt, numNodes);
}

RouseBrownianSimulator
RouseBrownianSimulator::createRing(const size_t numNodes,
                                   const double gamma,
                                   const double k,
                                   const double T,
                                   const double dt)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  pylimer_tools::utils::buildRingEdges(numNodes, from, to);
  return RouseBrownianSimulator(from, to, gamma, k, T, dt, numNodes);
}

RouseBrownianSimulator
RouseBrownianSimulator::createComplete(const size_t numNodes,
                                       const double gamma,
                                       const double k,
                                       const double T,
                                       const double dt)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  pylimer_tools::utils::buildCompleteGraphEdges(numNodes, from, to);
  return RouseBrownianSimulator(from, to, gamma, k, T, dt, numNodes);
}

RouseBrownianSimulator
RouseBrownianSimulator::createStar(const size_t numArms,
                                   const size_t armLength,
                                   const double gamma,
                                   const double k,
                                   const double T,
                                   const double dt)
{
  std::vector<size_t> from;
  std::vector<size_t> to;
  size_t numNodes = 0;
  pylimer_tools::utils::buildStarEdges(numArms, armLength, from, to, numNodes);
  return RouseBrownianSimulator(from, to, gamma, k, T, dt, numNodes);
}

} // namespace pylimer_tools::sim
