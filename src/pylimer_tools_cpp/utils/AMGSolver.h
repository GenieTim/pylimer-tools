#ifndef AMG_SOLVER_H
#define AMG_SOLVER_H

#ifndef AMGCL_NO_BOOST
#define AMGCL_NO_BOOST
#endif

#include "./GraphLaplacianUtils.h"
#include "./utilityMacros.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <amgcl/amg.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/backend/eigen.hpp>
#include <amgcl/coarsening/aggregation.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/relaxation/chebyshev.hpp>
#include <amgcl/relaxation/damped_jacobi.hpp>
#include <amgcl/relaxation/gauss_seidel.hpp>
#include <amgcl/solver/cg.hpp>
#include <cmath>
#include <cstddef>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace pylimer_tools::utils {

/**
 * @brief Smoother type for AMG V-cycles.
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
 * @brief Wrapper around `amgcl::amg` (`amgcl::backend::eigen<double>`) and
 *        `amgcl::solver::cg` for symmetric positive semi-definite (SPSD)
 *        sparse matrices (including disconnected graph Laplacians and isolated
 *        zero-diagonal nodes).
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
   * @brief Build the AMG hierarchy for an SPSD sparse matrix A.
   *
   * @param A Symmetric positive semi-definite sparse matrix (N x N)
   */
  void compute(const Eigen::SparseMatrix<double>& A)
  {
    validateConfig(config_);
    INVALIDARG_EXP_IFN(A.rows() == A.cols(), "Matrix A must be square");
    INVALIDARG_EXP_IFN(A.rows() > 0, "Matrix A cannot be empty");

    precond_.reset();
    fineEigenMat_.reset();
    cachedLevelSizes_.clear();
    componentOffsets_.clear();
    componentNodes_.clear();
    isolatedNodes_.clear();
    isIsolated_.clear();
    numIsolatedFine_ = 0;
    isComputed_ = false;

    n_ = A.rows();
    const RowSparseMatrix fineRow = A;
    const StorageIndex fineNnz = fineRow.nonZeros();
    const double* const fineVals = fineRow.valuePtr();
    for (StorageIndex idx = 0; idx < fineNnz; ++idx) {
      INVALIDARG_EXP_IFN(std::isfinite(fineVals[idx]),
                         "Matrix A must contain only finite entries");
    }

    const Eigen::VectorXd diag = fineRow.diagonal();
    const double maxDiag = diag.size() > 0 ? diag.maxCoeff() : 0.0;
    const double negTol = -1e-12 * std::max(1.0, maxDiag);

    isIsolated_.assign(static_cast<size_t>(n_), true);
    double sumActiveDiag = 0.0;
    size_t numActive = 0;

    for (Eigen::Index i = 0; i < n_; ++i) {
      const double d = diag[i];
      INVALIDARG_EXP_IFN(
        d >= negTol,
        "Matrix A must be positive semi-definite (negative diagonal found)");
      const size_t si = static_cast<size_t>(i);
      if (d <= 1e-15) {
        isIsolated_[si] = true;
        isolatedNodes_.push_back(i);
      } else {
        isIsolated_[si] = false;
        sumActiveDiag += d;
        ++numActive;
      }
    }
    numIsolatedFine_ = static_cast<size_t>(n_) - numActive;

    // Reuse GraphLaplacianUtils::computeConnectedComponents for active nodes
    std::vector<std::vector<size_t>> rawComponents;
    pylimer_tools::utils::computeConnectedComponents(A, rawComponents);
    componentOffsets_.reserve(rawComponents.size() + 1);
    componentOffsets_.push_back(0);
    for (const std::vector<size_t>& comp : rawComponents) {
      if (comp.empty() || isIsolated_[comp.front()]) {
        continue;
      }
      for (const size_t node : comp) {
        componentNodes_.push_back(static_cast<Eigen::Index>(node));
      }
      componentOffsets_.push_back(componentNodes_.size());
    }

    const std::shared_ptr<BuildMatrix> fineCrs = buildCrsFromRowMajor(fineRow);
    fineEigenMat_ =
      AmgBackend::copy_matrix(fineCrs, typename AmgBackend::params{});

    if (numActive == 0) {
      cachedLevelSizes_.push_back(n_);
      isComputed_ = true;
      return;
    }

    // Build a strictly SPD CRS matrix for amgcl: isolated rows get 1.0 on the
    // diagonal, active rows get +eps on the diagonal so amgcl's coarse
    // direct solver (skyline_lu) and smoothers never hit zero pivots.
    const double avgDiag = sumActiveDiag / static_cast<double>(numActive);
    const double eps =
      std::max(config_.coarseRegularization * avgDiag, 1e-10 * avgDiag);

    const std::shared_ptr<BuildMatrix> precCrs =
      buildRegularizedCrs(fineRow, isIsolated_, eps);
    precond_ = createAmgclPrecond(precCrs, config_);
    isComputed_ = true;
  }

  /**
   * @brief Apply one symmetric AMG V-cycle: Z = M^{-1} R.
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
    if (!precond_) {
      Z.setZero();
      return;
    }

    if (isolatedNodes_.empty()) {
      for (Eigen::Index c = 0; c < cols; ++c) {
        const Eigen::Map<const Eigen::VectorXd> rMap(R.col(c).data(), n_);
        Eigen::Map<Eigen::VectorXd> zMap(Z.col(c).data(), n_);
        precond_->apply(rMap, zMap);
      }
      return;
    }

    Eigen::VectorXd rBuf(n_);
    for (Eigen::Index c = 0; c < cols; ++c) {
      rBuf = R.col(c);
      zeroIsolatedVec(rBuf.data());
      Eigen::Map<Eigen::VectorXd> zMap(Z.col(c).data(), n_);
      precond_->apply(Eigen::Map<const Eigen::VectorXd>(rBuf.data(), n_), zMap);
      zeroIsolatedVec(zMap.data());
    }
  }

  /**
   * @brief Apply one symmetric AMG V-cycle and return Z = M^{-1} R.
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
   * @brief Solve A * X = B using `amgcl::solver::cg` preconditioned by
   *        `amgcl::amg`.
   *
   * @param B Right-hand side matrix (N x K)
   * @param X Solution matrix (N x K); warm-started if matching dimensions and
   *          finite non-zero
   * @param tol Relative residual convergence tolerance per column
   * @param maxIters Maximum number of PCG iterations
   * @param itersDone Output number of PCG iterations performed
   * @param projectPerComponentZeroModes If true, projects out per-component
   *        constant nullspace modes (and zeros isolated nodes)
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

    if (!precond_) {
      X.setZero();
      return (B.cwiseAbs().maxCoeff() <= 1e-15);
    }

    const size_t nU = static_cast<size_t>(n_);
    amgcl::solver::cg<AmgBackend>::params cgPrm;
    cgPrm.tol = tol;
    cgPrm.abstol = 0.0;
    cgPrm.maxiter = static_cast<size_t>(maxIters);

    const amgcl::solver::cg<AmgBackend> cgSolver(nU, cgPrm);
    const PrecondAdapter precondAdapter(this, projectPerComponentZeroModes, n_);

    bool allConverged = true;
    for (Eigen::Index c = 0; c < cols; ++c) {
      const double bNorm = B.col(c).norm();
      if (bNorm <= 1e-15) {
        X.col(c).setZero();
        continue;
      }

      const Eigen::Map<const Eigen::VectorXd> bMap(B.col(c).data(), n_);
      Eigen::Map<Eigen::VectorXd> xMap(X.col(c).data(), n_);
      const std::tuple<size_t, double> res =
        cgSolver(*fineEigenMat_, precondAdapter, bMap, xMap);
      itersDone = std::max(itersDone, static_cast<int>(std::get<0>(res)));
      if (std::get<1>(res) > tol) {
        allConverged = false;
      }
    }

    zeroIsolatedRows(X);
    if (projectPerComponentZeroModes) {
      projectZeroModes(X);
    }

    return allConverged;
  }

  /**
   * @brief Return whether compute() has been called successfully.
   */
  bool isComputed() const { return isComputed_; }

  /**
   * @brief Return the number of hierarchy levels.
   */
  size_t numLevels() const
  {
    ensureLevelSizesCached();
    return cachedLevelSizes_.size();
  }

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
    ensureLevelSizesCached();
    return cachedLevelSizes_;
  }

  /**
   * @brief Return the current AMG configuration.
   */
  const AMGConfig& config() const { return config_; }

private:
  using AmgBackend = amgcl::backend::eigen<double>;
  using BuildMatrix = amgcl::backend::builtin<double>::matrix;
  using EigenMapMatrix = AmgBackend::matrix;
  using ConstVectorMap = Eigen::Map<const Eigen::VectorXd>;
  using VectorMap = Eigen::Map<Eigen::VectorXd>;

  struct AmgclPrecondBase
  {
    virtual ~AmgclPrecondBase() = default;
    virtual void apply(const ConstVectorMap& rhs, VectorMap& z) const = 0;
    virtual void apply(const Eigen::VectorXd& rhs,
                       Eigen::VectorXd& z) const = 0;
    virtual std::vector<Eigen::Index> levelSizes() const = 0;
  };

  template<template<class> class Coarsening, template<class> class Relax>
  struct AmgclPrecondImpl final : public AmgclPrecondBase
  {
    using AmgType = amgcl::amg<AmgBackend, Coarsening, Relax>;
    AmgType amg;

    AmgclPrecondImpl(const std::shared_ptr<BuildMatrix>& precCrs,
                     const typename AmgType::params& prm)
      : amg(precCrs, prm)
    {
    }

    void apply(const ConstVectorMap& rhs, VectorMap& z) const override
    {
      amg.apply(rhs, z);
    }

    void apply(const Eigen::VectorXd& rhs, Eigen::VectorXd& z) const override
    {
      amg.apply(rhs, z);
    }

    std::vector<Eigen::Index> levelSizes() const override
    {
      std::ostringstream oss;
      oss << amg;
      std::istringstream iss(oss.str());
      std::vector<Eigen::Index> sizes;
      std::string line;
      bool inTable = false;
      while (std::getline(iss, line)) {
        if (!inTable) {
          if (line.find("---") != std::string::npos) {
            inTable = true;
          }
          continue;
        }
        std::istringstream lss(line);
        size_t depth = 0;
        Eigen::Index unknowns = 0;
        if (lss >> depth >> unknowns) {
          sizes.push_back(unknowns);
        }
      }
      if (sizes.empty()) {
        sizes.push_back(amg.system_matrix().rows());
      }
      return sizes;
    }
  };

  struct PrecondAdapter
  {
    const AMGSolver* solver = nullptr;
    bool projectZero = false;
    mutable Eigen::VectorXd rScratch = {};

    PrecondAdapter(const AMGSolver* const solverPtr,
                   const bool projectZeroFlag,
                   const Eigen::Index n)
      : solver(solverPtr)
      , projectZero(projectZeroFlag)
    {
      if (projectZeroFlag || !solverPtr->isolatedNodes_.empty()) {
        rScratch.resize(n);
      }
    }

    void apply(const Eigen::VectorXd& r, Eigen::VectorXd& z) const
    {
      if (!projectZero && solver->isolatedNodes_.empty()) {
        solver->precond_->apply(r, z);
        return;
      }

      rScratch = r;
      solver->zeroIsolatedVec(rScratch.data());
      if (projectZero) {
        solver->projectZeroModesVec(rScratch.data());
      }

      solver->precond_->apply(rScratch, z);

      solver->zeroIsolatedVec(z.data());
      if (projectZero) {
        solver->projectZeroModesVec(z.data());
      }
    }
  };

  AMGConfig config_ = AMGConfig();
  std::shared_ptr<EigenMapMatrix> fineEigenMat_ = nullptr;
  std::shared_ptr<AmgclPrecondBase> precond_ = nullptr;
  mutable std::vector<Eigen::Index> cachedLevelSizes_ = {};
  std::vector<size_t> componentOffsets_ = {};
  std::vector<Eigen::Index> componentNodes_ = {};
  std::vector<Eigen::Index> isolatedNodes_ = {};
  std::vector<bool> isIsolated_ = {};
  Eigen::Index n_ = 0;
  size_t numIsolatedFine_ = 0;
  bool isComputed_ = false;

  void ensureLevelSizesCached() const
  {
    if (cachedLevelSizes_.empty() && precond_) {
      cachedLevelSizes_ = precond_->levelSizes();
    }
  }

  static std::shared_ptr<BuildMatrix> buildCrsFromRowMajor(
    const RowSparseMatrix& mat)
  {
    const size_t nU = static_cast<size_t>(mat.rows());
    const size_t nnz = static_cast<size_t>(mat.nonZeros());
    std::shared_ptr<BuildMatrix> crs = std::make_shared<BuildMatrix>();
    crs->set_size(nU, nU, false);
    crs->set_nonzeros(nnz, true);

    const StorageIndex* const outerPtr = mat.outerIndexPtr();
    const StorageIndex* const innerPtr = mat.innerIndexPtr();
    const double* const valPtr = mat.valuePtr();

    for (size_t i = 0; i <= nU; ++i) {
      crs->ptr[i] = static_cast<ptrdiff_t>(outerPtr[i]);
    }
    for (size_t k = 0; k < nnz; ++k) {
      crs->col[k] = static_cast<ptrdiff_t>(innerPtr[k]);
      crs->val[k] = valPtr[k];
    }
    return crs;
  }

  static std::shared_ptr<BuildMatrix> buildRegularizedCrs(
    const RowSparseMatrix& mat,
    const std::vector<bool>& isIsolated,
    const double eps)
  {
    const size_t nU = static_cast<size_t>(mat.rows());
    const StorageIndex* const outerPtr = mat.outerIndexPtr();
    const StorageIndex* const innerPtr = mat.innerIndexPtr();
    const double* const valPtr = mat.valuePtr();

    std::shared_ptr<BuildMatrix> crs = std::make_shared<BuildMatrix>();
    crs->set_size(nU, nU, false);
    crs->ptr[0] = 0;

    std::vector<bool> hasDiag(nU, false);
    for (size_t i = 0; i < nU; ++i) {
      if (isIsolated[i]) {
        crs->ptr[i + 1] = crs->ptr[i] + 1;
        continue;
      }
      ptrdiff_t rowCount = 0;
      const StorageIndex end = outerPtr[i + 1];
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        ++rowCount;
        if (static_cast<size_t>(innerPtr[idx]) == i) {
          hasDiag[i] = true;
        }
      }
      if (!hasDiag[i]) {
        ++rowCount;
      }
      crs->ptr[i + 1] = crs->ptr[i] + rowCount;
    }

    crs->set_nonzeros(static_cast<size_t>(crs->ptr[nU]), true);

    for (size_t i = 0; i < nU; ++i) {
      ptrdiff_t writeIdx = crs->ptr[i];
      if (isIsolated[i]) {
        crs->col[writeIdx] = static_cast<ptrdiff_t>(i);
        crs->val[writeIdx] = 1.0;
        continue;
      }
      const StorageIndex end = outerPtr[i + 1];
      bool diagWritten = false;
      for (StorageIndex idx = outerPtr[i]; idx < end; ++idx) {
        const ptrdiff_t c = static_cast<ptrdiff_t>(innerPtr[idx]);
        if (!diagWritten && !hasDiag[i] && c > static_cast<ptrdiff_t>(i)) {
          crs->col[writeIdx] = static_cast<ptrdiff_t>(i);
          crs->val[writeIdx] = eps;
          ++writeIdx;
          diagWritten = true;
        }
        crs->col[writeIdx] = c;
        crs->val[writeIdx] =
          (c == static_cast<ptrdiff_t>(i)) ? (valPtr[idx] + eps) : valPtr[idx];
        ++writeIdx;
      }
      if (!hasDiag[i] && !diagWritten) {
        crs->col[writeIdx] = static_cast<ptrdiff_t>(i);
        crs->val[writeIdx] = eps;
      }
    }

    return crs;
  }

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

  template<template<class> class Coarsening, template<class> class Relax>
  static std::shared_ptr<AmgclPrecondBase> buildTypedPrecond(
    const std::shared_ptr<BuildMatrix>& precCrs,
    const AMGConfig& cfg)
  {
    using AmgType = amgcl::amg<AmgBackend, Coarsening, Relax>;
    typename AmgType::params prm;
    prm.coarse_enough = static_cast<unsigned>(cfg.maxCoarseSize);
    prm.max_levels = static_cast<unsigned>(cfg.maxLevels);
    prm.coarsening.aggr.eps_strong = static_cast<float>(cfg.strengthThreshold);

    if constexpr (std::is_same_v<
                    Coarsening<AmgBackend>,
                    amgcl::coarsening::smoothed_aggregation<AmgBackend>>) {
      prm.coarsening.estimate_spectral_radius = false;
    } else if constexpr (std::is_same_v<
                           Coarsening<AmgBackend>,
                           amgcl::coarsening::aggregation<AmgBackend>>) {
      prm.coarsening.over_interp = 1.5f;
    }

    if constexpr (std::is_same_v<Relax<AmgBackend>,
                                 amgcl::relaxation::chebyshev<AmgBackend>>) {
      prm.npre = 1;
      prm.npost = 1;
      prm.relax.degree =
        static_cast<unsigned>(std::max(1, cfg.preSmoothingSteps));
      prm.relax.power_iters = 0;
      prm.relax.higher = 1.0f;
      prm.relax.lower = 0.15f;
      prm.relax.scale = true;
    } else {
      prm.npre = static_cast<unsigned>(cfg.preSmoothingSteps);
      prm.npost = static_cast<unsigned>(cfg.postSmoothingSteps);
      if constexpr (std::is_same_v<
                      Relax<AmgBackend>,
                      amgcl::relaxation::damped_jacobi<AmgBackend>>) {
        prm.relax.damping = cfg.jacobiOmega;
      }
    }

    return std::make_shared<AmgclPrecondImpl<Coarsening, Relax>>(precCrs, prm);
  }

  template<template<class> class Coarsening>
  static std::shared_ptr<AmgclPrecondBase> buildWithSmoother(
    const std::shared_ptr<BuildMatrix>& precCrs,
    const AMGConfig& cfg)
  {
    switch (cfg.smoother) {
      case AMGSmootherType::WEIGHTED_JACOBI:
        return buildTypedPrecond<Coarsening, amgcl::relaxation::damped_jacobi>(
          precCrs, cfg);
      case AMGSmootherType::SYMMETRIC_GAUSS_SEIDEL:
        return buildTypedPrecond<Coarsening, amgcl::relaxation::gauss_seidel>(
          precCrs, cfg);
      case AMGSmootherType::CHEBYSHEV:
        return buildTypedPrecond<Coarsening, amgcl::relaxation::chebyshev>(
          precCrs, cfg);
      default:
        throw std::invalid_argument("Unsupported AMGSmootherType");
    }
  }

  static std::shared_ptr<AmgclPrecondBase> createAmgclPrecond(
    const std::shared_ptr<BuildMatrix>& precCrs,
    const AMGConfig& cfg)
  {
    if (cfg.smoothProlongator) {
      return buildWithSmoother<amgcl::coarsening::smoothed_aggregation>(precCrs,
                                                                        cfg);
    }
    return buildWithSmoother<amgcl::coarsening::aggregation>(precCrs, cfg);
  }

  void zeroIsolatedVec(double* const v) const
  {
    for (const Eigen::Index idx : isolatedNodes_) {
      v[idx] = 0.0;
    }
  }

  void zeroIsolatedRows(Eigen::MatrixXd& X) const
  {
    for (const Eigen::Index idx : isolatedNodes_) {
      X.row(idx).setZero();
    }
  }

  void projectZeroModesVec(double* const v) const
  {
    const size_t numComps =
      componentOffsets_.size() > 0 ? componentOffsets_.size() - 1 : 0;
    for (size_t compIdx = 0; compIdx < numComps; ++compIdx) {
      const size_t begin = componentOffsets_[compIdx];
      const size_t end = componentOffsets_[compIdx + 1];
      const size_t len = end - begin;
      if (len == 0) {
        continue;
      }
      double sum = 0.0;
      for (size_t k = begin; k < end; ++k) {
        sum += v[componentNodes_[k]];
      }
      const double mean = sum / static_cast<double>(len);
      for (size_t k = begin; k < end; ++k) {
        v[componentNodes_[k]] -= mean;
      }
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
};

} // namespace pylimer_tools::utils

#endif // AMG_SOLVER_H
