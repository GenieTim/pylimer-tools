#ifndef AMG_SOLVER_H
#define AMG_SOLVER_H

#include "./utilityMacros.h"
#include <Eigen/Cholesky>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::utils {

/**
 * @brief Smoother type for Smoothed-Aggregation AMG V-cycles.
 */
enum class AMGSmootherType
{
  WEIGHTED_JACOBI,
  SYMMETRIC_GAUSS_SEIDEL,
  CHEBYSHEV
};

/**
 * @brief Configuration parameters for AMGSolver.
 */
struct AMGConfig
{
  double strengthThreshold = 0.08;
  size_t maxCoarseSize = 256;
  size_t maxLevels = 20;
  int preSmoothingSteps = 2;
  int postSmoothingSteps = 2;
  double jacobiOmega = 2.0 / 3.0;
  double maxCoarseningRatio = 0.85;
  double coarseRegularization = 1e-10;
  bool smoothProlongator = false;
  AMGSmootherType smoother = AMGSmootherType::CHEBYSHEV;
};

/**
 * @brief Header-only Smoothed-Aggregation Algebraic Multigrid (SA-AMG)
 *        preconditioner and Fused Multi-RHS Block-PCG solver for symmetric
 *        positive semi-definite (SPSD) sparse matrices.
 */
class AMGSolver
{
public:
  using RowSparseMatrix = Eigen::SparseMatrix<double, Eigen::RowMajor>;
  using ColSparseMatrix = Eigen::SparseMatrix<double, Eigen::ColMajor>;
  using StorageIndex = RowSparseMatrix::StorageIndex;

  /**
   * @brief Construct an uninitialized AMGSolver with optional configuration.
   */
  explicit AMGSolver(const AMGConfig& config = AMGConfig())
    : config_(config)
  {
    validateConfig(config_);
  }

  /**
   * @brief Build the SA-AMG hierarchy for an SPSD sparse matrix A.
   *
   * @param A Symmetric positive semi-definite sparse matrix (N x N)
   */
  void compute(const Eigen::SparseMatrix<double>& A)
  {
    validateConfig(config_);
    INVALIDARG_EXP_IFN(A.rows() == A.cols(), "Matrix A must be square");
    INVALIDARG_EXP_IFN(A.rows() > 0, "Matrix A cannot be empty");

    levels_.clear();
    denseCoarseSolver_.reset();
    sparseCoarseSolver_.reset();
    useDenseCoarseSolver_ = false;
    coarsestSize_ = 0;
    componentOffsets_.clear();
    componentNodes_.clear();
    isolatedNodes_.clear();
    isComputed_ = false;

    n_ = A.rows();

    RowSparseMatrix fineA = A;
    fineA.makeCompressed();

    // Validate finite entries on fineA
    const StorageIndex fineNnz = fineA.nonZeros();
    const double* fineVals = fineA.valuePtr();
    for (StorageIndex idx = 0; idx < fineNnz; ++idx) {
      INVALIDARG_EXP_IFN(std::isfinite(fineVals[idx]),
                         "Matrix A must contain only finite entries");
    }

    // Build connected component structure for optional zero-mode projection
    buildConnectedComponents(fineA);

    // Build AMG hierarchy
    RowSparseMatrix currentA = std::move(fineA);
    for (size_t levelIdx = 0; levelIdx < config_.maxLevels; ++levelIdx) {
      AMGLevel level;
      level.A = std::move(currentA);
      level.n = level.A.rows();

      Eigen::VectorXd diag;
      double gershgorinMax = 0.0;
      double maxDiag = 0.0;
      size_t numActive = 0;
      analyzeMatrixDiagonal(level.A,
                            diag,
                            level.invDiag,
                            level.isIsolated,
                            numActive,
                            maxDiag,
                            gershgorinMax);

      if (levelIdx == 0) {
        numIsolatedFine_ = static_cast<size_t>(level.n) - numActive;
      }

      const double lambdaEst =
        estimateMaxSpectralRadius(level.A, level.invDiag, level.isIsolated);
      const double effectiveRho = (lambdaEst > 0.0) ? lambdaEst : gershgorinMax;
      level.lambdaHigh = (lambdaEst > 0.0)
                           ? std::min(gershgorinMax, 1.05 * lambdaEst)
                           : gershgorinMax;
      if (level.lambdaHigh <= 0.0) {
        level.lambdaHigh = 1.0;
      }

      // Check stopping criteria for coarsening
      const bool atMaxLevels = (levelIdx + 1 >= config_.maxLevels);
      const bool smallEnough = (numActive <= config_.maxCoarseSize);
      if (atMaxLevels || smallEnough || numActive <= 2) {
        levels_.push_back(std::move(level));
        break;
      }

      // Build double pairwise aggregates
      std::vector<Eigen::Index> aggId;
      Eigen::Index numAggs = 0;
      buildDoublePairwiseAggregates(level.A,
                                    diag,
                                    level.isIsolated,
                                    config_.strengthThreshold,
                                    aggId,
                                    numAggs);

      if (numAggs == 0 ||
          static_cast<double>(numAggs) >
            config_.maxCoarseningRatio * static_cast<double>(numActive)) {
        levels_.push_back(std::move(level));
        break;
      }

      // Build tentative piecewise-constant prolongator P0
      RowSparseMatrix P0 = buildTentativeProlongator(level.n, numAggs, aggId);
      RowSparseMatrix Ac;

      if (config_.smoothProlongator) {
        // Smooth prolongator: P = (I - omega * D^{-1} * A) * P0
        const double omega =
          (effectiveRho > 0.0)
            ? std::min(config_.jacobiOmega, 4.0 / (3.0 * effectiveRho))
            : 0.0;

        if (omega > 0.0) {
          RowSparseMatrix AP0 = (level.A * P0).eval();
          const StorageIndex* ap0Outer = AP0.outerIndexPtr();
          double* ap0Vals = AP0.valuePtr();
          for (Eigen::Index i = 0; i < level.n; ++i) {
            const double scale = -omega * level.invDiag[static_cast<size_t>(i)];
            const StorageIndex end = ap0Outer[i + 1];
            for (StorageIndex idx = ap0Outer[i]; idx < end; ++idx) {
              ap0Vals[idx] *= scale;
            }
          }
          level.P = (P0 + AP0).pruned(1.0, 1e-14);
        } else {
          level.P = std::move(P0);
        }
        level.P.makeCompressed();

        level.R = level.P.transpose();
        level.R.makeCompressed();

        // Galerkin coarse matrix: A_c = R * A * P (symmetrized)
        Ac = (level.R * level.A * level.P).eval();
        const RowSparseMatrix AcT = Ac.transpose();
        Ac = (0.5 * (Ac + AcT)).pruned();
        Ac.makeCompressed();
      } else {
        // Unsmoothed aggregation (UA-AMG): zero 3-hop fill-in, O(nnz(A))
        level.P = std::move(P0);
        level.P.makeCompressed();
        level.R = level.P.transpose();
        level.R.makeCompressed();

        Ac = assembleUnsmoothedGalerkin(level.A, numAggs, aggId);
      }

      levels_.push_back(std::move(level));
      currentA = std::move(Ac);
    }

    // Factorize coarsest level with regularization
    factorizeCoarsestLevel();
    isComputed_ = true;
  }

  /**
   * @brief Apply one symmetric SA-AMG V-cycle: Z = M^{-1} R.
   *
   * @param R Input residual matrix (N x K)
   * @param Z Output preconditioned matrix (N x K)
   */
  void applyVcycle(const Eigen::MatrixXd& R, Eigen::MatrixXd& Z) const
  {
    INVALIDARG_EXP_IFN(
      isComputed_, "AMGSolver::compute() must be called before applyVcycle");
    INVALIDARG_EXP_IFN(R.rows() == n_,
                       "Residual matrix row count does not match matrix A");
    INVALIDARG_EXP_IFN(R.allFinite(),
                       "Residual matrix contains non-finite values");

    const Eigen::Index cols = R.cols();
    if (Z.rows() != n_ || Z.cols() != cols) {
      Z.resize(n_, cols);
    }
    if (cols == 0) {
      return;
    }

    VcycleWorkspace workspace;
    prepareWorkspace(cols, workspace);
    applyVcycleLevel(0, R, Z, workspace);
  }

  /**
   * @brief Apply one symmetric SA-AMG V-cycle and return Z = M^{-1} R.
   *
   * @param R Input residual matrix (N x K)
   * @return Preconditioned matrix Z (N x K)
   */
  Eigen::MatrixXd applyVcycle(const Eigen::MatrixXd& R) const
  {
    Eigen::MatrixXd Z;
    applyVcycle(R, Z);
    return Z;
  }

  /**
   * @brief Solve A * X = B using Fused Multi-RHS Block-PCG preconditioned by
   *        the SA-AMG V-cycle.
   *
   * @param B Right-hand side matrix (N x K)
   * @param X Solution matrix (N x K); warm-started if matching dimensions and
   *          finite non-zero
   * @param tol Relative residual convergence tolerance per column
   * @param maxIters Maximum number of PCG iterations
   * @param itersDone Output number of PCG iterations performed
   * @param projectPerComponentZeroModes If true, projects out per-component
   *        constant nullspace modes (and zeros isolated nodes) during PCG
   * @return true if all columns converged within tol
   */
  bool solve(const Eigen::MatrixXd& B,
             Eigen::MatrixXd& X,
             const double tol,
             const int maxIters,
             int& itersDone,
             const bool projectPerComponentZeroModes = false) const
  {
    INVALIDARG_EXP_IFN(isComputed_,
                       "AMGSolver::compute() must be called before solve");
    INVALIDARG_EXP_IFN(B.rows() == n_,
                       "RHS matrix B row count does not match matrix A");
    INVALIDARG_EXP_IFN(B.allFinite(),
                       "RHS matrix B contains non-finite values");
    INVALIDARG_EXP_IFN(std::isfinite(tol) && tol > 0.0,
                       "Tolerance must be finite and positive");
    INVALIDARG_EXP_IFN(maxIters >= 0, "maxIters must be non-negative");

    itersDone = 0;
    const Eigen::Index cols = B.cols();
    if (cols == 0) {
      X.resize(n_, 0);
      return true;
    }

    const size_t k = static_cast<size_t>(cols);
    const bool canWarmStart = (X.rows() == n_ && X.cols() == cols &&
                               X.allFinite() && X.cwiseAbs().maxCoeff() > 0.0);
    if (!canWarmStart) {
      X = Eigen::MatrixXd::Zero(n_, cols);
    } else {
      zeroIsolatedRows(X);
      if (projectPerComponentZeroModes) {
        projectZeroModes(X);
      }
    }

    std::vector<double> bNorm(k, 0.0);
    std::vector<bool> converged(k, false);
    for (size_t c = 0; c < k; ++c) {
      bNorm[c] = B.col(static_cast<Eigen::Index>(c)).norm();
      if (bNorm[c] <= 1e-15) {
        X.col(static_cast<Eigen::Index>(c)).setZero();
        converged[c] = true;
      }
    }

    auto allConverged = [&converged]() -> bool {
      return std::all_of(
        converged.begin(), converged.end(), [](const bool v) { return v; });
    };

    if (allConverged()) {
      return true;
    }

    Eigen::MatrixXd R(n_, cols);
    if (canWarmStart) {
      spmmImpl<SpmmMode::SUB>(levels_[0].A, X, B, R);
    } else {
      R = B;
    }

    for (size_t c = 0; c < k; ++c) {
      if (converged[c]) {
        R.col(static_cast<Eigen::Index>(c)).setZero();
      }
    }
    if (projectPerComponentZeroModes) {
      projectZeroModes(R);
    }

    std::vector<double> rNorm(k, 0.0);
    for (size_t c = 0; c < k; ++c) {
      if (!converged[c]) {
        rNorm[c] = R.col(static_cast<Eigen::Index>(c)).norm();
        if (rNorm[c] <= tol * bNorm[c]) {
          converged[c] = true;
          R.col(static_cast<Eigen::Index>(c)).setZero();
        }
      }
    }

    if (allConverged() || maxIters == 0) {
      return allConverged();
    }

    VcycleWorkspace workspace;
    prepareWorkspace(cols, workspace);

    Eigen::MatrixXd Z(n_, cols);
    applyVcycleLevel(0, R, Z, workspace);
    if (projectPerComponentZeroModes) {
      projectZeroModes(Z);
    }

    Eigen::MatrixXd P = Z;
    Eigen::MatrixXd AP(n_, cols);
    std::vector<double> rzOld(k, 0.0);

    for (size_t c = 0; c < k; ++c) {
      const Eigen::Index colIdx = static_cast<Eigen::Index>(c);
      if (converged[c]) {
        P.col(colIdx).setZero();
        continue;
      }
      rzOld[c] = R.col(colIdx).dot(Z.col(colIdx));
      if (!std::isfinite(rzOld[c]) || rzOld[c] <= 0.0) {
        if (rNorm[c] <= std::max(tol, 1e-12) * bNorm[c]) {
          converged[c] = true;
        }
        P.col(colIdx).setZero();
      }
    }

    if (allConverged()) {
      return true;
    }

    for (int iter = 0; iter < maxIters; ++iter) {
      spmmImpl<SpmmMode::ASSIGN>(levels_[0].A, P, P, AP);
      itersDone = iter + 1;

      for (size_t c = 0; c < k; ++c) {
        if (converged[c]) {
          continue;
        }
        const Eigen::Index colIdx = static_cast<Eigen::Index>(c);
        const double pAp = P.col(colIdx).dot(AP.col(colIdx));
        if (!std::isfinite(pAp) || pAp <= 1e-30) {
          if (rNorm[c] <= std::max(tol, 1e-12) * bNorm[c]) {
            converged[c] = true;
          }
          P.col(colIdx).setZero();
          R.col(colIdx).setZero();
          continue;
        }

        const double alpha = rzOld[c] / pAp;
        X.col(colIdx) += alpha * P.col(colIdx);
        R.col(colIdx) -= alpha * AP.col(colIdx);
      }

      if (projectPerComponentZeroModes) {
        projectZeroModes(R);
      }

      // Periodically refresh residual to prevent floating-point drift
      if ((iter + 1) % 50 == 0) {
        Eigen::MatrixXd AX(n_, cols);
        spmmImpl<SpmmMode::ASSIGN>(levels_[0].A, X, X, AX);
        for (size_t c = 0; c < k; ++c) {
          if (!converged[c]) {
            const Eigen::Index colIdx = static_cast<Eigen::Index>(c);
            R.col(colIdx) = B.col(colIdx) - AX.col(colIdx);
          }
        }
        if (projectPerComponentZeroModes) {
          projectZeroModes(R);
        }
      }

      for (size_t c = 0; c < k; ++c) {
        if (converged[c]) {
          continue;
        }
        const Eigen::Index colIdx = static_cast<Eigen::Index>(c);
        rNorm[c] = R.col(colIdx).norm();
        if (rNorm[c] <= tol * bNorm[c]) {
          converged[c] = true;
          P.col(colIdx).setZero();
          R.col(colIdx).setZero();
        }
      }

      if (allConverged()) {
        break;
      }

      applyVcycleLevel(0, R, Z, workspace);
      if (projectPerComponentZeroModes) {
        projectZeroModes(Z);
      }

      for (size_t c = 0; c < k; ++c) {
        if (converged[c]) {
          continue;
        }
        const Eigen::Index colIdx = static_cast<Eigen::Index>(c);
        const double rzNew = R.col(colIdx).dot(Z.col(colIdx));
        if (!std::isfinite(rzNew) || rzNew <= 0.0 || rzOld[c] <= 0.0) {
          // Restart direction if numerical precision degrades
          P.col(colIdx) = Z.col(colIdx);
          rzOld[c] = std::max(0.0, rzNew);
        } else {
          const double beta = rzNew / rzOld[c];
          P.col(colIdx) = Z.col(colIdx) + beta * P.col(colIdx);
          rzOld[c] = rzNew;
        }
      }
    }

    zeroIsolatedRows(X);
    if (projectPerComponentZeroModes) {
      projectZeroModes(X);
    }

    return allConverged();
  }

  /**
   * @brief Return whether compute() has been called successfully.
   */
  bool isComputed() const { return isComputed_; }

  /**
   * @brief Return the number of hierarchy levels.
   */
  size_t numLevels() const { return levels_.size(); }

  /**
   * @brief Return the dimension N of the fine-level matrix.
   */
  Eigen::Index size() const { return n_; }

  /**
   * @brief Return the number of isolated zero-diagonal nodes at level 0.
   */
  size_t numIsolatedNodes() const { return numIsolatedFine_; }

  /**
   * @brief Return the number of active connected components at level 0.
   */
  size_t numComponents() const
  {
    return componentOffsets_.size() > 0 ? componentOffsets_.size() - 1 : 0;
  }

  /**
   * @brief Return the matrix size at each AMG level.
   */
  std::vector<Eigen::Index> levelSizes() const
  {
    std::vector<Eigen::Index> sizes;
    sizes.reserve(levels_.size());
    for (const AMGLevel& level : levels_) {
      sizes.push_back(level.n);
    }
    return sizes;
  }

  /**
   * @brief Return the current AMG configuration.
   */
  const AMGConfig& config() const { return config_; }

private:
  struct AMGLevel
  {
    RowSparseMatrix A = RowSparseMatrix();
    RowSparseMatrix P = RowSparseMatrix();
    RowSparseMatrix R = RowSparseMatrix();
    std::vector<double> invDiag = {};
    std::vector<bool> isIsolated = {};
    Eigen::Index n = 0;
    double lambdaHigh = 1.0;
  };

  struct VcycleWorkspace
  {
    std::vector<Eigen::MatrixXd> rSmooth = {};
    std::vector<Eigen::MatrixXd> deltaX = {};
    std::vector<Eigen::MatrixXd> bCoarse = {};
    std::vector<Eigen::MatrixXd> xCoarse = {};
    std::vector<Eigen::MatrixXd> rFine = {};
  };

  AMGConfig config_ = AMGConfig();
  std::vector<AMGLevel> levels_ = {};
  std::shared_ptr<Eigen::LDLT<Eigen::MatrixXd>> denseCoarseSolver_ = nullptr;
  std::shared_ptr<Eigen::SimplicialLDLT<ColSparseMatrix>> sparseCoarseSolver_ =
    nullptr;
  bool useDenseCoarseSolver_ = false;
  Eigen::Index coarsestSize_ = 0;
  Eigen::Index n_ = 0;
  size_t numIsolatedFine_ = 0;
  bool isComputed_ = false;

  // Connected components of active (non-isolated) fine-level nodes in CSR
  std::vector<size_t> componentOffsets_ = {};
  std::vector<Eigen::Index> componentNodes_ = {};
  std::vector<Eigen::Index> isolatedNodes_ = {};

  static void validateConfig(const AMGConfig& cfg)
  {
    INVALIDARG_EXP_IFN(std::isfinite(cfg.strengthThreshold) &&
                         cfg.strengthThreshold >= 0.0 &&
                         cfg.strengthThreshold <= 1.0,
                       "strengthThreshold must be in [0, 1]");
    INVALIDARG_EXP_IFN(cfg.maxCoarseSize >= 1, "maxCoarseSize must be >= 1");
    INVALIDARG_EXP_IFN(cfg.maxLevels >= 1, "maxLevels must be >= 1");
    INVALIDARG_EXP_IFN(cfg.preSmoothingSteps >= 0,
                       "preSmoothingSteps must be >= 0");
    INVALIDARG_EXP_IFN(cfg.postSmoothingSteps >= 0,
                       "postSmoothingSteps must be >= 0");
    INVALIDARG_EXP_IFN(std::isfinite(cfg.jacobiOmega) && cfg.jacobiOmega > 0.0,
                       "jacobiOmega must be finite and positive");
    INVALIDARG_EXP_IFN(std::isfinite(cfg.maxCoarseningRatio) &&
                         cfg.maxCoarseningRatio > 0.0 &&
                         cfg.maxCoarseningRatio <= 1.0,
                       "maxCoarseningRatio must be in (0, 1]");
    INVALIDARG_EXP_IFN(std::isfinite(cfg.coarseRegularization) &&
                         cfg.coarseRegularization >= 0.0,
                       "coarseRegularization must be finite and non-negative");
  }

  static void analyzeMatrixDiagonal(const RowSparseMatrix& A,
                                    Eigen::VectorXd& outDiag,
                                    std::vector<double>& outInvDiag,
                                    std::vector<bool>& outIsIsolated,
                                    size_t& outNumActive,
                                    double& outMaxDiag,
                                    double& outGershgorinMax)
  {
    const Eigen::Index n = A.rows();
    outDiag = Eigen::VectorXd::Zero(n);
    outInvDiag.assign(static_cast<size_t>(n), 0.0);
    outIsIsolated.assign(static_cast<size_t>(n), true);
    std::vector<double> rowAbsSum(static_cast<size_t>(n), 0.0);

    const StorageIndex* outerPtr = A.outerIndexPtr();
    const StorageIndex* innerPtr = A.innerIndexPtr();
    const double* valPtr = A.valuePtr();

    outMaxDiag = 0.0;
    for (Eigen::Index i = 0; i < n; ++i) {
      const StorageIndex end = outerPtr[i + 1];
      double diagVal = 0.0;
      double absSum = 0.0;
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const double v = valPtr[idx];
        absSum += std::abs(v);
        if (innerPtr[idx] == i) {
          diagVal += v;
        }
      }
      outDiag(i) = diagVal;
      rowAbsSum[static_cast<size_t>(i)] = absSum;
      if (diagVal > outMaxDiag) {
        outMaxDiag = diagVal;
      }
    }

    const double negTol = -1e-12 * std::max(1.0, outMaxDiag);
    outNumActive = 0;
    outGershgorinMax = 0.0;

    for (Eigen::Index i = 0; i < n; ++i) {
      const double d = outDiag(i);
      INVALIDARG_EXP_IFN(
        d >= negTol,
        "Matrix A must be positive semi-definite (negative diagonal found)");
      const size_t si = static_cast<size_t>(i);
      if (d <= 1e-15) {
        outIsIsolated[si] = true;
        outInvDiag[si] = 0.0;
      } else {
        outIsIsolated[si] = false;
        const double invD = 1.0 / d;
        outInvDiag[si] = invD;
        ++outNumActive;
        const double gBound = rowAbsSum[si] * invD;
        if (gBound > outGershgorinMax) {
          outGershgorinMax = gBound;
        }
      }
    }
  }

  static double estimateMaxSpectralRadius(const RowSparseMatrix& A,
                                          const std::vector<double>& invDiag,
                                          const std::vector<bool>& isIsolated)
  {
    const Eigen::Index n = A.rows();
    size_t activeCount = 0;
    std::vector<double> invSqrtDiag(static_cast<size_t>(n), 0.0);
    for (Eigen::Index i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      if (!isIsolated[si]) {
        invSqrtDiag[si] = std::sqrt(invDiag[si]);
        ++activeCount;
      }
    }
    if (activeCount == 0) {
      return 0.0;
    }

    // Deterministic Lanczos iteration on D^{-1/2} A D^{-1/2}
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);

    Eigen::VectorXd qCurr = Eigen::VectorXd::Zero(n);
    for (Eigen::Index i = 0; i < n; ++i) {
      if (!isIsolated[static_cast<size_t>(i)]) {
        qCurr(i) = dist(rng);
      }
    }
    double normQ = qCurr.norm();
    if (normQ <= 1e-15) {
      for (Eigen::Index i = 0; i < n; ++i) {
        if (!isIsolated[static_cast<size_t>(i)]) {
          qCurr(i) = 1.0;
          break;
        }
      }
      normQ = qCurr.norm();
    }
    qCurr /= normQ;

    Eigen::VectorXd qPrev = Eigen::VectorXd::Zero(n);
    Eigen::VectorXd tmp(n);
    Eigen::VectorXd w(n);

    const size_t maxSteps = std::min<size_t>(25, activeCount);
    std::vector<double> alphas;
    std::vector<double> betas;
    alphas.reserve(maxSteps);
    betas.reserve(maxSteps);

    const StorageIndex* outerPtr = A.outerIndexPtr();
    const StorageIndex* innerPtr = A.innerIndexPtr();
    const double* valPtr = A.valuePtr();

    for (size_t step = 0; step < maxSteps; ++step) {
      for (Eigen::Index i = 0; i < n; ++i) {
        tmp(i) = invSqrtDiag[static_cast<size_t>(i)] * qCurr(i);
      }

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (n > 256)
#endif
      for (Eigen::Index i = 0; i < n; ++i) {
        const size_t si = static_cast<size_t>(i);
        if (isIsolated[si]) {
          w(i) = 0.0;
          continue;
        }
        double sum = 0.0;
        const StorageIndex end = outerPtr[i + 1];
        for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
          sum += valPtr[idx] * tmp(innerPtr[idx]);
        }
        w(i) = invSqrtDiag[si] * sum;
      }

      if (step > 0) {
        w -= betas.back() * qPrev;
      }
      const double alpha = qCurr.dot(w);
      alphas.push_back(alpha);
      w -= alpha * qCurr;
      const double beta = w.norm();
      if (beta <= 1e-12 || step + 1 == maxSteps) {
        break;
      }
      betas.push_back(beta);
      qPrev = qCurr;
      qCurr = w / beta;
    }

    const Eigen::Index m = static_cast<Eigen::Index>(alphas.size());
    if (m == 0) {
      return 0.0;
    }
    Eigen::MatrixXd T = Eigen::MatrixXd::Zero(m, m);
    for (Eigen::Index i = 0; i < m; ++i) {
      T(i, i) = alphas[static_cast<size_t>(i)];
      if (i + 1 < m) {
        const double b = betas[static_cast<size_t>(i)];
        T(i, i + 1) = b;
        T(i + 1, i) = b;
      }
    }
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(
      T, Eigen::EigenvaluesOnly);
    if (es.info() != Eigen::Success) {
      return 0.0;
    }
    return std::max(0.0, es.eigenvalues().maxCoeff());
  }

  static void pairwiseMatchingPass(const RowSparseMatrix& A,
                                   const Eigen::VectorXd& diag,
                                   const std::vector<bool>& isIsolated,
                                   const double strengthThreshold,
                                   std::vector<Eigen::Index>& outPairId,
                                   Eigen::Index& outNumPairs)
  {
    const Eigen::Index n = A.rows();
    outPairId.assign(static_cast<size_t>(n), -1);

    const StorageIndex* outerPtr = A.outerIndexPtr();
    const StorageIndex* innerPtr = A.innerIndexPtr();
    const double* valPtr = A.valuePtr();

    std::vector<double> sqrtDiag(static_cast<size_t>(n), 0.0);
    std::vector<size_t> strongDeg(static_cast<size_t>(n), 0);
    std::vector<Eigen::Index> activeOrder;
    activeOrder.reserve(static_cast<size_t>(n));

    for (Eigen::Index i = 0; i < n; ++i) {
      const size_t si = static_cast<size_t>(i);
      if (!isIsolated[si]) {
        sqrtDiag[si] = std::sqrt(diag(i));
        activeOrder.push_back(i);
      }
    }

    for (const Eigen::Index i : activeOrder) {
      const size_t si = static_cast<size_t>(i);
      const double sdi = sqrtDiag[si];
      size_t deg = 0;
      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const Eigen::Index j = innerPtr[idx];
        const size_t sj = static_cast<size_t>(j);
        if (j != i && !isIsolated[sj]) {
          const double thresh = strengthThreshold * sdi * sqrtDiag[sj];
          if (std::abs(valPtr[idx]) >= thresh) {
            ++deg;
          }
        }
      }
      strongDeg[si] = deg;
    }

    // Visit low-degree nodes first so chain ends / boundary nodes pair cleanly
    std::sort(activeOrder.begin(),
              activeOrder.end(),
              [&strongDeg](const Eigen::Index a, const Eigen::Index b) {
                const size_t da = strongDeg[static_cast<size_t>(a)];
                const size_t db = strongDeg[static_cast<size_t>(b)];
                if (da != db) {
                  return da < db;
                }
                return a < b;
              });

    std::vector<bool> matched(static_cast<size_t>(n), false);
    Eigen::Index nextPair = 0;

    for (const Eigen::Index i : activeOrder) {
      const size_t si = static_cast<size_t>(i);
      if (matched[si]) {
        continue;
      }

      const double sdi = sqrtDiag[si];
      Eigen::Index bestJ = -1;
      double bestScore = -1.0;
      size_t bestDeg = std::numeric_limits<size_t>::max();

      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const Eigen::Index j = innerPtr[idx];
        const size_t sj = static_cast<size_t>(j);
        if (j == i || isIsolated[sj] || matched[sj]) {
          continue;
        }
        const double denom = sdi * sqrtDiag[sj];
        if (denom <= 0.0) {
          continue;
        }
        const double score = std::abs(valPtr[idx]) / denom;
        if (score >= strengthThreshold) {
          const size_t degJ = strongDeg[sj];
          if (score > bestScore + 1e-12 ||
              (std::abs(score - bestScore) <= 1e-12 && degJ < bestDeg)) {
            bestScore = score;
            bestDeg = degJ;
            bestJ = j;
          }
        }
      }

      matched[si] = true;
      outPairId[si] = nextPair;
      if (bestJ >= 0) {
        matched[static_cast<size_t>(bestJ)] = true;
        outPairId[static_cast<size_t>(bestJ)] = nextPair;
      }
      ++nextPair;
    }

    outNumPairs = nextPair;
  }

  static void buildDoublePairwiseAggregates(const RowSparseMatrix& A,
                                            const Eigen::VectorXd& diag,
                                            const std::vector<bool>& isIsolated,
                                            const double strengthThreshold,
                                            std::vector<Eigen::Index>& outAggId,
                                            Eigen::Index& outNumAggs)
  {
    const Eigen::Index n = A.rows();
    std::vector<Eigen::Index> pairId1;
    Eigen::Index numPass1 = 0;
    pairwiseMatchingPass(
      A, diag, isIsolated, strengthThreshold, pairId1, numPass1);

    if (numPass1 <= 2) {
      outAggId = std::move(pairId1);
      outNumAggs = numPass1;
      return;
    }

    // Build pass-1 quotient matrix A1 = P1^T * A * P1 directly from pairId1
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<size_t>(A.nonZeros()));
    const StorageIndex* outerPtr = A.outerIndexPtr();
    const StorageIndex* innerPtr = A.innerIndexPtr();
    const double* valPtr = A.valuePtr();

    for (Eigen::Index i = 0; i < n; ++i) {
      const Eigen::Index gi = pairId1[static_cast<size_t>(i)];
      if (gi < 0) {
        continue;
      }
      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const Eigen::Index gj = pairId1[static_cast<size_t>(innerPtr[idx])];
        if (gj >= 0) {
          triplets.emplace_back(
            static_cast<int>(gi), static_cast<int>(gj), valPtr[idx]);
        }
      }
    }

    RowSparseMatrix A1(numPass1, numPass1);
    A1.setFromTriplets(triplets.begin(), triplets.end());
    A1.makeCompressed();

    Eigen::VectorXd diag1 = Eigen::VectorXd::Zero(numPass1);
    std::vector<bool> isIsolated1(static_cast<size_t>(numPass1), true);
    const StorageIndex* a1Outer = A1.outerIndexPtr();
    const StorageIndex* a1Inner = A1.innerIndexPtr();
    const double* a1Vals = A1.valuePtr();

    for (Eigen::Index i = 0; i < numPass1; ++i) {
      double d = 0.0;
      const StorageIndex end = a1Outer[i + 1];
      for (StorageIndex idx = a1Outer[i]; idx < end; ++idx) {
        if (a1Inner[idx] == i) {
          d += a1Vals[idx];
        }
      }
      diag1(i) = d;
      isIsolated1[static_cast<size_t>(i)] = (d <= 1e-15);
    }

    std::vector<Eigen::Index> pairId2;
    Eigen::Index numPass2 = 0;
    pairwiseMatchingPass(
      A1, diag1, isIsolated1, strengthThreshold, pairId2, numPass2);

    // Collapsed 0-diagonal pass-1 aggregates (e.g., 2-node components) are
    // already resolved by the fine-level smoother; leave their outAggId as -1
    // so they do not bloat coarse levels.
    outAggId.assign(static_cast<size_t>(n), -1);
    for (Eigen::Index i = 0; i < n; ++i) {
      const Eigen::Index g1 = pairId1[static_cast<size_t>(i)];
      if (g1 >= 0 && !isIsolated1[static_cast<size_t>(g1)]) {
        outAggId[static_cast<size_t>(i)] = pairId2[static_cast<size_t>(g1)];
      }
    }
    outNumAggs = numPass2;
  }

  static RowSparseMatrix assembleUnsmoothedGalerkin(
    const RowSparseMatrix& A,
    const Eigen::Index numAggs,
    const std::vector<Eigen::Index>& aggId)
  {
    const Eigen::Index n = A.rows();
    const StorageIndex* outerPtr = A.outerIndexPtr();
    const StorageIndex* innerPtr = A.innerIndexPtr();
    const double* valPtr = A.valuePtr();

    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<size_t>(A.nonZeros()));
    for (Eigen::Index i = 0; i < n; ++i) {
      const Eigen::Index gi = aggId[static_cast<size_t>(i)];
      if (gi < 0) {
        continue;
      }
      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const Eigen::Index gj = aggId[static_cast<size_t>(innerPtr[idx])];
        if (gj >= 0) {
          triplets.emplace_back(
            static_cast<int>(gi), static_cast<int>(gj), valPtr[idx]);
        }
      }
    }

    RowSparseMatrix Ac(numAggs, numAggs);
    Ac.setFromTriplets(triplets.begin(), triplets.end());
    Ac.makeCompressed();
    return Ac;
  }

  static RowSparseMatrix buildTentativeProlongator(
    const Eigen::Index numFine,
    const Eigen::Index numCoarse,
    const std::vector<Eigen::Index>& aggId)
  {
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(static_cast<size_t>(numFine));
    for (Eigen::Index i = 0; i < numFine; ++i) {
      const Eigen::Index g = aggId[static_cast<size_t>(i)];
      if (g >= 0) {
        triplets.emplace_back(static_cast<int>(i), static_cast<int>(g), 1.0);
      }
    }
    RowSparseMatrix P0(numFine, numCoarse);
    P0.setFromTriplets(triplets.begin(), triplets.end());
    P0.makeCompressed();
    return P0;
  }

  void factorizeCoarsestLevel()
  {
    const AMGLevel& coarsest = levels_.back();
    coarsestSize_ = coarsest.n;
    const RowSparseMatrix& Ac = coarsest.A;

    double sumDiag = 0.0;
    size_t activeCount = 0;
    const StorageIndex* outerPtr = Ac.outerIndexPtr();
    const StorageIndex* innerPtr = Ac.innerIndexPtr();
    const double* valPtr = Ac.valuePtr();

    for (Eigen::Index i = 0; i < coarsestSize_; ++i) {
      if (!coarsest.isIsolated[static_cast<size_t>(i)]) {
        const StorageIndex end = outerPtr[i + 1];
        for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
          if (innerPtr[idx] == i) {
            sumDiag += valPtr[idx];
            break;
          }
        }
        ++activeCount;
      }
    }

    const double avgDiag =
      (activeCount > 0) ? (sumDiag / static_cast<double>(activeCount)) : 0.0;
    const double eps =
      (avgDiag > 0.0)
        ? std::max(config_.coarseRegularization * avgDiag, 1e-15 * avgDiag)
        : 1.0;

    if (coarsestSize_ <= 512) {
      useDenseCoarseSolver_ = true;
      Eigen::MatrixXd denseAc = Eigen::MatrixXd(Ac);
      for (Eigen::Index i = 0; i < coarsestSize_; ++i) {
        denseAc(i, i) += eps;
      }
      denseCoarseSolver_ =
        std::make_shared<Eigen::LDLT<Eigen::MatrixXd>>(denseAc);
    } else {
      useDenseCoarseSolver_ = false;
      ColSparseMatrix regAc(Ac);
      for (Eigen::Index i = 0; i < coarsestSize_; ++i) {
        regAc.coeffRef(i, i) += eps;
      }
      regAc.makeCompressed();
      sparseCoarseSolver_ =
        std::make_shared<Eigen::SimplicialLDLT<ColSparseMatrix>>(regAc);
    }
  }

  void buildConnectedComponents(const RowSparseMatrix& A)
  {
    const size_t n = static_cast<size_t>(A.rows());
    std::vector<double> diag(n, 0.0);
    const StorageIndex* outerPtr = A.outerIndexPtr();
    const StorageIndex* innerPtr = A.innerIndexPtr();
    const double* valPtr = A.valuePtr();

    for (Eigen::Index i = 0; i < A.rows(); ++i) {
      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        if (innerPtr[idx] == i) {
          diag[static_cast<size_t>(i)] += valPtr[idx];
        }
      }
    }

    std::vector<bool> isIso(n, true);
    isolatedNodes_.clear();
    for (size_t i = 0; i < n; ++i) {
      if (diag[i] <= 1e-15) {
        isIso[i] = true;
        isolatedNodes_.push_back(static_cast<Eigen::Index>(i));
      } else {
        isIso[i] = false;
      }
    }

    std::vector<size_t> parent(n);
    std::iota(parent.begin(), parent.end(), 0);
    auto findRoot = [&parent](size_t x) -> size_t {
      while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
      }
      return x;
    };

    for (Eigen::Index i = 0; i < A.rows(); ++i) {
      const size_t si = static_cast<size_t>(i);
      if (isIso[si]) {
        continue;
      }
      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const size_t sj = static_cast<size_t>(innerPtr[idx]);
        if (sj != si && !isIso[sj] && valPtr[idx] != 0.0) {
          const size_t ru = findRoot(si);
          const size_t rv = findRoot(sj);
          if (ru != rv) {
            parent[ru] = rv;
          }
        }
      }
    }

    std::vector<Eigen::Index> rootToComp(n, -1);
    std::vector<std::vector<Eigen::Index>> comps;
    for (size_t i = 0; i < n; ++i) {
      if (isIso[i]) {
        continue;
      }
      const size_t root = findRoot(i);
      if (rootToComp[root] < 0) {
        rootToComp[root] = static_cast<Eigen::Index>(comps.size());
        comps.emplace_back();
      }
      comps[static_cast<size_t>(rootToComp[root])].push_back(
        static_cast<Eigen::Index>(i));
    }

    componentOffsets_.clear();
    componentNodes_.clear();
    componentOffsets_.reserve(comps.size() + 1);
    componentOffsets_.push_back(0);
    for (const std::vector<Eigen::Index>& comp : comps) {
      componentNodes_.insert(componentNodes_.end(), comp.begin(), comp.end());
      componentOffsets_.push_back(componentNodes_.size());
    }
  }

  void zeroIsolatedRows(Eigen::MatrixXd& X) const
  {
    for (const Eigen::Index idx : isolatedNodes_) {
      X.row(idx).setZero();
    }
  }

  void projectZeroModes(Eigen::MatrixXd& X) const
  {
    zeroIsolatedRows(X);
    const Eigen::Index cols = X.cols();
    const size_t numComps =
      componentOffsets_.size() > 0 ? componentOffsets_.size() - 1 : 0;

    for (size_t compIdx = 0; compIdx < numComps; ++compIdx) {
      const size_t begin = componentOffsets_[compIdx];
      const size_t end = componentOffsets_[compIdx + 1];
      const size_t len = end - begin;
      if (len == 0) {
        continue;
      }
      const double invLen = 1.0 / static_cast<double>(len);
      for (Eigen::Index c = 0; c < cols; ++c) {
        double sum = 0.0;
        for (size_t k = begin; k < end; ++k) {
          sum += X(componentNodes_[k], c);
        }
        const double mean = sum * invLen;
        for (size_t k = begin; k < end; ++k) {
          X(componentNodes_[k], c) -= mean;
        }
      }
    }
  }

  void prepareWorkspace(const Eigen::Index cols, VcycleWorkspace& ws) const
  {
    const size_t numLvls = levels_.size();
    ws.rSmooth.resize(numLvls);
    ws.deltaX.resize(numLvls);
    ws.bCoarse.resize(numLvls);
    ws.xCoarse.resize(numLvls);
    ws.rFine.resize(numLvls);

    for (size_t l = 0; l < numLvls; ++l) {
      const Eigen::Index nl = levels_[l].n;
      ws.rSmooth[l].resize(nl, cols);
      ws.deltaX[l].resize(nl, cols);
      ws.rFine[l].resize(nl, cols);
      if (l + 1 < numLvls) {
        const Eigen::Index nc = levels_[l + 1].n;
        ws.bCoarse[l].resize(nc, cols);
        ws.xCoarse[l].resize(nc, cols);
      }
    }
  }

  void applyVcycleLevel(const size_t levelIdx,
                        const Eigen::MatrixXd& B,
                        Eigen::MatrixXd& X,
                        VcycleWorkspace& ws) const
  {
    const AMGLevel& level = levels_[levelIdx];
    const Eigen::Index n = level.n;
    const Eigen::Index cols = B.cols();

    // Coarsest level direct solve
    if (levelIdx + 1 == levels_.size()) {
      if (useDenseCoarseSolver_) {
        X.noalias() = denseCoarseSolver_->solve(B);
      } else {
        X = sparseCoarseSolver_->solve(B);
      }
      for (Eigen::Index i = 0; i < n; ++i) {
        if (level.isIsolated[static_cast<size_t>(i)]) {
          X.row(i).setZero();
        }
      }
      return;
    }

    // Pre-smoothing starting from X = 0
    X.setZero();
    if (config_.preSmoothingSteps > 0) {
      smooth(level,
             B,
             X,
             config_.preSmoothingSteps,
             true,
             true,
             ws.rSmooth[levelIdx],
             ws.deltaX[levelIdx]);
    }

    // Residual: rFine = B - A * X
    spmmImpl<SpmmMode::SUB>(level.A, X, B, ws.rFine[levelIdx]);

    // Restriction: bCoarse = R * rFine
    spmmImpl<SpmmMode::ASSIGN>(
      level.R, ws.rFine[levelIdx], ws.rFine[levelIdx], ws.bCoarse[levelIdx]);

    // Recursive coarse solve
    applyVcycleLevel(
      levelIdx + 1, ws.bCoarse[levelIdx], ws.xCoarse[levelIdx], ws);

    // Prolongation: X += P * xCoarse
    spmmImpl<SpmmMode::ADD>(level.P, ws.xCoarse[levelIdx], X, X);

    // Post-smoothing
    if (config_.postSmoothingSteps > 0) {
      smooth(level,
             B,
             X,
             config_.postSmoothingSteps,
             false,
             false,
             ws.rSmooth[levelIdx],
             ws.deltaX[levelIdx]);
    }

    // Ensure isolated nodes always output exact zero
    for (Eigen::Index i = 0; i < n; ++i) {
      if (level.isIsolated[static_cast<size_t>(i)]) {
        for (Eigen::Index c = 0; c < cols; ++c) {
          X(i, c) = 0.0;
        }
      }
    }
  }

  void smooth(const AMGLevel& level,
              const Eigen::MatrixXd& B,
              Eigen::MatrixXd& X,
              const int steps,
              const bool isPreSmooth,
              const bool initialGuessIsZero,
              Eigen::MatrixXd& rTmp,
              Eigen::MatrixXd& deltaX) const
  {
    const Eigen::Index n = level.n;
    const Eigen::Index cols = B.cols();

    switch (config_.smoother) {
      case AMGSmootherType::WEIGHTED_JACOBI: {
        const double omega =
          std::min(config_.jacobiOmega, 1.8 / level.lambdaHigh);
        for (int s = 0; s < steps; ++s) {
          if (s == 0 && initialGuessIsZero) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (n > 256)
#endif
            for (Eigen::Index i = 0; i < n; ++i) {
              const double scale =
                omega * level.invDiag[static_cast<size_t>(i)];
              for (Eigen::Index c = 0; c < cols; ++c) {
                X(i, c) = scale * B(i, c);
              }
            }
          } else {
            spmmImpl<SpmmMode::SUB>(level.A, X, B, rTmp);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (n > 256)
#endif
            for (Eigen::Index i = 0; i < n; ++i) {
              const double scale =
                omega * level.invDiag[static_cast<size_t>(i)];
              for (Eigen::Index c = 0; c < cols; ++c) {
                X(i, c) += scale * rTmp(i, c);
              }
            }
          }
        }
        break;
      }

      case AMGSmootherType::SYMMETRIC_GAUSS_SEIDEL: {
        const StorageIndex* outerPtr = level.A.outerIndexPtr();
        const StorageIndex* innerPtr = level.A.innerIndexPtr();
        const double* valPtr = level.A.valuePtr();

        for (int s = 0; s < steps; ++s) {
          for (Eigen::Index step = 0; step < n; ++step) {
            const Eigen::Index i = isPreSmooth ? step : (n - 1 - step);
            const size_t si = static_cast<size_t>(i);
            if (level.isIsolated[si]) {
              for (Eigen::Index c = 0; c < cols; ++c) {
                X(i, c) = 0.0;
              }
              continue;
            }
            const double invD = level.invDiag[si];
            const StorageIndex end = outerPtr[i + 1];
            for (Eigen::Index c = 0; c < cols; ++c) {
              double sum = 0.0;
              for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
                const Eigen::Index j = innerPtr[idx];
                if (j != i) {
                  sum += valPtr[idx] * X(j, c);
                }
              }
              X(i, c) = invD * (B(i, c) - sum);
            }
          }
        }
        break;
      }

      case AMGSmootherType::CHEBYSHEV: {
        // 4th-kind Chebyshev polynomial smoother on [0, lambdaHigh],
        // strictly symmetric and OpenMP row-parallel.
        const double lambdaHigh = level.lambdaHigh;
        for (int m = 0; m < steps; ++m) {
          if (m == 0) {
            const double c0 = 4.0 / (3.0 * lambdaHigh);
            if (initialGuessIsZero) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (n > 256)
#endif
              for (Eigen::Index i = 0; i < n; ++i) {
                const double scale = c0 * level.invDiag[static_cast<size_t>(i)];
                for (Eigen::Index c = 0; c < cols; ++c) {
                  const double dx = scale * B(i, c);
                  deltaX(i, c) = dx;
                  X(i, c) = dx;
                }
              }
            } else {
              spmmImpl<SpmmMode::SUB>(level.A, X, B, rTmp);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (n > 256)
#endif
              for (Eigen::Index i = 0; i < n; ++i) {
                const double scale = c0 * level.invDiag[static_cast<size_t>(i)];
                for (Eigen::Index c = 0; c < cols; ++c) {
                  const double dx = scale * rTmp(i, c);
                  deltaX(i, c) = dx;
                  X(i, c) += dx;
                }
              }
            }
          } else {
            const double c1 =
              static_cast<double>(2 * m - 1) / static_cast<double>(2 * m + 3);
            const double c2 = (4.0 * static_cast<double>(2 * m + 1)) /
                              (static_cast<double>(2 * m + 3) * lambdaHigh);
            spmmImpl<SpmmMode::SUB>(level.A, X, B, rTmp);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (n > 256)
#endif
            for (Eigen::Index i = 0; i < n; ++i) {
              const double scale = c2 * level.invDiag[static_cast<size_t>(i)];
              for (Eigen::Index c = 0; c < cols; ++c) {
                const double dx = c1 * deltaX(i, c) + scale * rTmp(i, c);
                deltaX(i, c) = dx;
                X(i, c) += dx;
              }
            }
          }
        }
        break;
      }

      default: {
        throw std::invalid_argument("Unsupported AMGSmootherType");
      }
    }
  }

  enum class SpmmMode
  {
    ASSIGN,
    ADD,
    SUB
  };

  template<SpmmMode Mode>
  static void spmmImpl(const RowSparseMatrix& M,
                       const Eigen::MatrixXd& X,
                       const Eigen::MatrixXd& B,
                       Eigen::MatrixXd& Y)
  {
    const Eigen::Index rows = M.rows();
    const Eigen::Index cols = X.cols();
    const StorageIndex* outerPtr = M.outerIndexPtr();
    const StorageIndex* innerPtr = M.innerIndexPtr();
    const double* valPtr = M.valuePtr();

    if (cols == 1) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (rows > 256)
#endif
      for (Eigen::Index i = 0; i < rows; ++i) {
        double s0 = 0.0;
        const StorageIndex end = outerPtr[i + 1];
        for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
          s0 += valPtr[idx] * X(innerPtr[idx], 0);
        }
        if constexpr (Mode == SpmmMode::ASSIGN) {
          Y(i, 0) = s0;
        } else if constexpr (Mode == SpmmMode::ADD) {
          Y(i, 0) += s0;
        } else {
          Y(i, 0) = B(i, 0) - s0;
        }
      }
    } else if (cols == 3) {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (rows > 256)
#endif
      for (Eigen::Index i = 0; i < rows; ++i) {
        double s0 = 0.0;
        double s1 = 0.0;
        double s2 = 0.0;
        const StorageIndex end = outerPtr[i + 1];
        for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
          const Eigen::Index j = innerPtr[idx];
          const double v = valPtr[idx];
          s0 += v * X(j, 0);
          s1 += v * X(j, 1);
          s2 += v * X(j, 2);
        }
        if constexpr (Mode == SpmmMode::ASSIGN) {
          Y(i, 0) = s0;
          Y(i, 1) = s1;
          Y(i, 2) = s2;
        } else if constexpr (Mode == SpmmMode::ADD) {
          Y(i, 0) += s0;
          Y(i, 1) += s1;
          Y(i, 2) += s2;
        } else {
          Y(i, 0) = B(i, 0) - s0;
          Y(i, 1) = B(i, 1) - s1;
          Y(i, 2) = B(i, 2) - s2;
        }
      }
    } else {
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (rows > 256)
#endif
      for (Eigen::Index i = 0; i < rows; ++i) {
        if constexpr (Mode == SpmmMode::ASSIGN) {
          for (Eigen::Index c = 0; c < cols; ++c) {
            Y(i, c) = 0.0;
          }
        } else if constexpr (Mode == SpmmMode::SUB) {
          for (Eigen::Index c = 0; c < cols; ++c) {
            Y(i, c) = B(i, c);
          }
        }
        const StorageIndex end = outerPtr[i + 1];
        for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
          const Eigen::Index j = innerPtr[idx];
          const double v = valPtr[idx];
          for (Eigen::Index c = 0; c < cols; ++c) {
            if constexpr (Mode == SpmmMode::SUB) {
              Y(i, c) -= v * X(j, c);
            } else {
              Y(i, c) += v * X(j, c);
            }
          }
        }
      }
    }
  }
};

} // namespace pylimer_tools::utils

#endif // AMG_SOLVER_H
