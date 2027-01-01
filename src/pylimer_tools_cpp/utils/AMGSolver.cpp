#include "./AMGSolver.h"

#ifndef AMGCL_NO_BOOST
#define AMGCL_NO_BOOST
#endif

#include "./GraphLaplacianUtils.h"
#include "./utilityMacros.h"
#include <algorithm>
#include <amgcl/amg.hpp>
#include <amgcl/backend/builtin.hpp>
#include <amgcl/coarsening/aggregation.hpp>
#include <amgcl/coarsening/smoothed_aggregation.hpp>
#include <amgcl/relaxation/chebyshev.hpp>
#include <amgcl/relaxation/damped_jacobi.hpp>
#include <amgcl/relaxation/gauss_seidel.hpp>
#include <amgcl/solver/cg.hpp>
#include <cmath>
#include <span>
#include <stdexcept>
#include <tuple>
#include <type_traits>

namespace pylimer_tools::utils {

namespace {

  // OpenMP-parallel builtin backend. Note: amgcl::amg::apply() mutates
  // per-level scratch vectors (*lvl->t, *nxt->f, *nxt->u) and smoothers such
  // as chebyshev mutate internal buffers (p, r), so a single AMGSolver instance
  // must NOT invoke precond_->apply() concurrently from multiple threads.
  using AmgBackend = amgcl::backend::builtin<double>;
  using AmgVector = AmgBackend::vector;
  using BuildMatrix = AmgBackend::matrix;
  using ConstRange = amgcl::iterator_range<const double*>;
  using MutableRange = amgcl::iterator_range<double*>;

  ConstRange toConstRange(const double* const data, const Eigen::Index size)
  {
    return amgcl::make_iterator_range(data, data + size);
  }

  MutableRange toMutableRange(double* const data, const Eigen::Index size)
  {
    return amgcl::make_iterator_range(data, data + size);
  }

  /**
   * @brief Temporarily cap OpenMP threads for amgcl operations to avoid
   * thread-spawn / E-core straggler overhead on small/coarse AMG levels.
   *
   * Only active on OpenMP >= 4.0 POSIX runtimes where nthreads-var is strictly
   * thread-local; disabled on MSVC / OpenMP 2.0 where omp_set_num_threads()
   * mutates process-global state and races across concurrent threads.
   */
  struct ScopedOmpThreads
  {
#if defined(OPENMP_FOUND) && (_OPENMP >= 201307) && !defined(_MSC_VER)
    bool active = false;
    int prevMax = 1;

    explicit ScopedOmpThreads(const int target)
    {
      if (!omp_in_parallel()) {
        prevMax = omp_get_max_threads();
        const int clamped = std::max(1, std::min(target, prevMax));
        if (clamped != prevMax) {
          omp_set_num_threads(clamped);
          active = true;
        }
      }
    }

    ~ScopedOmpThreads()
    {
      if (active) {
        omp_set_num_threads(prevMax);
      }
    }
#else
    explicit ScopedOmpThreads(int) {}
#endif
    ScopedOmpThreads(const ScopedOmpThreads&) = delete;
    ScopedOmpThreads& operator=(const ScopedOmpThreads&) = delete;
  };

  int selectAmgThreads(const Eigen::Index nRows)
  {
#ifdef OPENMP_FOUND
    return (nRows < 15000) ? 1 : std::min(4, omp_get_max_threads());
#else
    (void)nRows;
    return 1;
#endif
  }

  /**
   * @brief The original matrix, on top of the (regularized) finest level of the
   * preconditioner, which only differs from it in the diagonal.
   *
   * Sharing the off-diagonal entries saves a copy of the matrix.
   */
  struct FineOperator
  {
    using value_type = double;

    std::shared_ptr<const BuildMatrix> regularized = nullptr;
    /** Original diagonal, exactly 0 for isolated nodes */
    Eigen::VectorXd diagonal{};

    /** row i of the matrix times x */
    template<typename Vector>
    double rowTimes(const ptrdiff_t i, const Vector& x) const
    {
      const double diag = this->diagonal[i];
      if (diag == 0.0) {
        return 0.0;
      }
      double sum = 0.0;
      for (ptrdiff_t k = this->regularized->ptr[i];
           k < this->regularized->ptr[i + 1];
           ++k) {
        const ptrdiff_t col = this->regularized->col[k];
        sum += (col == i ? diag : this->regularized->val[k]) *
               x[static_cast<size_t>(col)];
      }
      return sum;
    }

    /** Call `fn(i, (matrix * x)_i)` for every row i, possibly concurrently */
    template<typename Vector, typename RowFn>
    void forEachRow(const Vector& x, const RowFn& fn) const
    {
      const ptrdiff_t n = this->diagonal.size();
      const int nThreads = selectAmgThreads(static_cast<Eigen::Index>(n));
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static)                                      \
  num_threads(nThreads) if (this->regularized->nnz > 20000)
#else
      (void)nThreads;
#endif
      for (ptrdiff_t i = 0; i < n; ++i) {
        fn(i, this->rowTimes(i, x));
      }
    }
  };

  /**
   * @brief Coarsening policy that reports the size of each coarse level, as
   * amgcl::amg does not expose its levels.
   */
  template<template<class> class Base>
  struct SizeRecording
  {
    template<class Backend>
    struct Coarsening : public Base<Backend>
    {
      struct params : public Base<Backend>::params
      {
        std::vector<Eigen::Index>* levelSizes = nullptr;
      };

      std::vector<Eigen::Index>* levelSizes = nullptr;

      explicit Coarsening(const params& prm)
        : Base<Backend>(prm)
        , levelSizes(prm.levelSizes)
      {
      }

      template<class Matrix>
      std::shared_ptr<Matrix> coarse_operator(const Matrix& A,
                                              const Matrix& P,
                                              const Matrix& R) const
      {
        std::shared_ptr<Matrix> coarse =
          Base<Backend>::coarse_operator(A, P, R);
        if (this->levelSizes != nullptr) {
          this->levelSizes->push_back(static_cast<Eigen::Index>(coarse->nrows));
        }
        return coarse;
      }
    };
  };

  struct AmgclPrecondBase
  {
    virtual ~AmgclPrecondBase() = default;
    virtual void apply(const ConstRange& rhs, MutableRange& z) const = 0;
    virtual void apply(const AmgVector& rhs, AmgVector& z) const = 0;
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

    void apply(const ConstRange& rhs, MutableRange& z) const override
    {
      amg.apply(rhs, z);
    }

    void apply(const AmgVector& rhs, AmgVector& z) const override
    {
      amg.apply(rhs, z);
    }
  };

  void validateConfig(const AMGConfig& cfg)
  {
    INVALIDARG_EXP_IFN(std::isfinite(cfg.strengthThreshold) &&
                         cfg.strengthThreshold >= 0.0 &&
                         cfg.strengthThreshold <= 1.0,
                       "strengthThreshold must be in [0, 1]");
    INVALIDARG_EXP_IFN(cfg.maxCoarseSize >= 1, "maxCoarseSize must be >= 1");
    INVALIDARG_EXP_IFN(cfg.maxLevels >= 1, "maxLevels must be >= 1");
    INVALIDARG_EXP_IFN(cfg.smoothingSteps >= 1, "smoothingSteps must be >= 1");
    INVALIDARG_EXP_IFN(std::isfinite(cfg.jacobiOmega) && cfg.jacobiOmega > 0.0,
                       "jacobiOmega must be finite and positive");
    INVALIDARG_EXP_IFN(std::isfinite(cfg.coarseRegularization) &&
                         cfg.coarseRegularization >= 0.0,
                       "coarseRegularization must be finite and non-negative");
  }

  /**
   * @brief Strictly positive definite CRS matrix for amgcl: isolated rows get
   * 1.0 on the diagonal, active ones get +eps, so that amgcl's coarse direct
   * solver (skyline_lu) and smoothers never hit zero pivots.
   */
  std::shared_ptr<BuildMatrix> buildRegularizedCrs(
    const Eigen::SparseMatrix<double>& mat,
    const std::vector<bool>& isIsolated,
    const double eps)
  {
    const size_t n = static_cast<size_t>(mat.rows());
    std::shared_ptr<BuildMatrix> crs = std::make_shared<BuildMatrix>();
    crs->set_size(n, n, false);
    crs->ptr[0] = 0;
    for (size_t i = 0; i < n; ++i) {
      const Eigen::Index col = static_cast<Eigen::Index>(i);
      const ptrdiff_t rowSize =
        isIsolated[i] ? 1 : static_cast<ptrdiff_t>(mat.col(col).nonZeros());
      crs->ptr[i + 1] = crs->ptr[i] + rowSize;
    }
    crs->set_nonzeros(static_cast<size_t>(crs->ptr[n]), true);

    for (size_t i = 0; i < n; ++i) {
      ptrdiff_t writeIdx = crs->ptr[i];
      if (isIsolated[i]) {
        crs->col[writeIdx] = static_cast<ptrdiff_t>(i);
        crs->val[writeIdx] = 1.0;
        continue;
      }
      // the matrix is symmetric, hence its columns are its rows
      const Eigen::Index col = static_cast<Eigen::Index>(i);
      for (Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it) {
        crs->col[writeIdx] = static_cast<ptrdiff_t>(it.row());
        crs->val[writeIdx] = it.value() + (it.row() == col ? eps : 0.0);
        ++writeIdx;
      }
    }
    return crs;
  }

  template<template<class> class BaseCoarsening, template<class> class Relax>
  std::shared_ptr<AmgclPrecondBase> buildTypedPrecond(
    const std::shared_ptr<BuildMatrix>& precCrs,
    const AMGConfig& cfg,
    std::vector<Eigen::Index>& levelSizes)
  {
    using PrecondType =
      AmgclPrecondImpl<SizeRecording<BaseCoarsening>::template Coarsening,
                       Relax>;
    typename PrecondType::AmgType::params prm;
    prm.coarse_enough = static_cast<unsigned>(cfg.maxCoarseSize);
    prm.max_levels = static_cast<unsigned>(cfg.maxLevels);
    prm.coarsening.aggr.eps_strong = static_cast<float>(cfg.strengthThreshold);
    prm.coarsening.levelSizes = &levelSizes;

    if constexpr (std::is_same_v<
                    BaseCoarsening<AmgBackend>,
                    amgcl::coarsening::smoothed_aggregation<AmgBackend>>) {
      prm.coarsening.estimate_spectral_radius = false;
    } else {
      prm.coarsening.over_interp = 1.5f;
    }

    const unsigned smoothingSteps = static_cast<unsigned>(cfg.smoothingSteps);
    if constexpr (std::is_same_v<Relax<AmgBackend>,
                                 amgcl::relaxation::chebyshev<AmgBackend>>) {
      prm.npre = 1;
      prm.npost = 1;
      prm.relax.degree = smoothingSteps;
      prm.relax.power_iters = 0;
      prm.relax.higher = 1.0f;
      prm.relax.lower = 0.15f;
      prm.relax.scale = true;
    } else {
      prm.npre = smoothingSteps;
      prm.npost = smoothingSteps;
      if constexpr (std::is_same_v<
                      Relax<AmgBackend>,
                      amgcl::relaxation::damped_jacobi<AmgBackend>>) {
        prm.relax.damping = cfg.jacobiOmega;
      }
    }

    std::shared_ptr<PrecondType> precond =
      std::make_shared<PrecondType>(precCrs, prm);
    // levelSizes does not necessarily outlive the preconditioner
    precond->amg.prm.coarsening.levelSizes = nullptr;
    return precond;
  }

  template<template<class> class BaseCoarsening>
  std::shared_ptr<AmgclPrecondBase> buildWithSmoother(
    const std::shared_ptr<BuildMatrix>& precCrs,
    const AMGConfig& cfg,
    std::vector<Eigen::Index>& levelSizes)
  {
    switch (cfg.smoother) {
      case AMGSmootherType::WEIGHTED_JACOBI:
        return buildTypedPrecond<BaseCoarsening,
                                 amgcl::relaxation::damped_jacobi>(
          precCrs, cfg, levelSizes);
      case AMGSmootherType::SYMMETRIC_GAUSS_SEIDEL:
        return buildTypedPrecond<BaseCoarsening,
                                 amgcl::relaxation::gauss_seidel>(
          precCrs, cfg, levelSizes);
      case AMGSmootherType::CHEBYSHEV:
        return buildTypedPrecond<BaseCoarsening, amgcl::relaxation::chebyshev>(
          precCrs, cfg, levelSizes);
      default:
        throw std::invalid_argument("Unsupported AMGSmootherType");
    }
  }

} // namespace
} // namespace pylimer_tools::utils

namespace amgcl::backend {

template<class Alpha, class V1, class Beta, class V2>
struct spmv_impl<Alpha, pylimer_tools::utils::FineOperator, V1, Beta, V2>
{
  static void apply(const Alpha alpha,
                    const pylimer_tools::utils::FineOperator& A,
                    const V1& x,
                    const Beta beta,
                    V2& y)
  {
    if (math::is_zero(beta)) {
      A.forEachRow(x, [&](const ptrdiff_t i, const double ax) {
        y[static_cast<size_t>(i)] = alpha * ax;
      });
    } else {
      A.forEachRow(x, [&](const ptrdiff_t i, const double ax) {
        const size_t ui = static_cast<size_t>(i);
        y[ui] = alpha * ax + beta * y[ui];
      });
    }
  }
};

template<class V1, class V2, class V3>
struct residual_impl<pylimer_tools::utils::FineOperator, V1, V2, V3>
{
  static void apply(const V1& rhs,
                    const pylimer_tools::utils::FineOperator& A,
                    const V2& x,
                    V3& r)
  {
    A.forEachRow(x, [&](const ptrdiff_t i, const double ax) {
      const size_t ui = static_cast<size_t>(i);
      r[ui] = rhs[ui] - ax;
    });
  }
};

} // namespace amgcl::backend

namespace pylimer_tools::utils {

struct AMGSolver::Impl
{
  AMGConfig config_ = AMGConfig();
  FineOperator fineOperator_{};
  std::shared_ptr<AmgclPrecondBase> precond_ = nullptr;
  std::vector<Eigen::Index> levelSizes_ = {};
  std::vector<size_t> componentOffsets_ = {};
  std::vector<Eigen::Index> componentNodes_ = {};
  std::vector<Eigen::Index> isolatedNodes_ = {};
  Eigen::Index n_ = 0;
  bool isComputed_ = false;

  explicit Impl(const AMGConfig& config)
    : config_(config)
  {
  }

  struct PrecondAdapter
  {
    const Impl& solver;
    bool projectZero = false;
    mutable AmgVector rScratch{};

    PrecondAdapter(const Impl& solverRef, const bool projectZeroFlag)
      : solver(solverRef)
      , projectZero(projectZeroFlag)
    {
      if (projectZeroFlag || !solverRef.isolatedNodes_.empty()) {
        rScratch.resize(static_cast<size_t>(solverRef.n_), false);
      }
    }

    void apply(const AmgVector& r, AmgVector& z) const
    {
      if (!projectZero && solver.isolatedNodes_.empty()) {
        solver.precond_->apply(r, z);
        return;
      }

      amgcl::backend::copy(r, rScratch);
      solver.zeroIsolatedVec(rScratch.data());
      if (projectZero) {
        solver.projectZeroModesVec(rScratch.data());
      }

      solver.precond_->apply(rScratch, z);

      solver.zeroIsolatedVec(z.data());
      if (projectZero) {
        solver.projectZeroModesVec(z.data());
      }
    }
  };

  void compute(const Eigen::SparseMatrix<double>& A)
  {
    INVALIDARG_EXP_IFN(A.rows() == A.cols(), "Matrix A must be square");
    INVALIDARG_EXP_IFN(A.rows() > 0, "Matrix A cannot be empty");
    for (Eigen::Index col = 0; col < A.outerSize(); ++col) {
      for (Eigen::SparseMatrix<double>::InnerIterator it(A, col); it; ++it) {
        INVALIDARG_EXP_IFN(std::isfinite(it.value()),
                           "Matrix A must contain only finite entries");
      }
    }

    // release the previous hierarchy before building the next one
    *this = Impl(this->config_);
    n_ = A.rows();

    Eigen::VectorXd diag = A.diagonal();
    const double negTol = -1e-12 * std::max(1.0, diag.maxCoeff());

    std::vector<bool> isIsolated(static_cast<size_t>(n_), false);
    double sumActiveDiag = 0.0;
    for (Eigen::Index i = 0; i < n_; ++i) {
      INVALIDARG_EXP_IFN(
        diag[i] >= negTol,
        "Matrix A must be positive semi-definite (negative diagonal found)");
      if (diag[i] <= 1e-15) {
        isIsolated[static_cast<size_t>(i)] = true;
        isolatedNodes_.push_back(i);
        diag[i] = 0.0;
      } else {
        sumActiveDiag += diag[i];
      }
    }

    this->findActiveComponents(A, isIsolated);

    levelSizes_.push_back(n_);
    const size_t numActive = static_cast<size_t>(n_) - isolatedNodes_.size();
    if (numActive == 0) {
      isComputed_ = true;
      return;
    }

    const double avgDiag = sumActiveDiag / static_cast<double>(numActive);
    const double eps = std::max(config_.coarseRegularization, 1e-10) * avgDiag;
    const ScopedOmpThreads ompGuard(selectAmgThreads(n_));
    const std::shared_ptr<BuildMatrix> precCrs =
      buildRegularizedCrs(A, isIsolated, eps);
    fineOperator_.regularized = precCrs;
    fineOperator_.diagonal = std::move(diag);
    precond_ = config_.smoothProlongator
                 ? buildWithSmoother<amgcl::coarsening::smoothed_aggregation>(
                     precCrs, config_, levelSizes_)
                 : buildWithSmoother<amgcl::coarsening::aggregation>(
                     precCrs, config_, levelSizes_);
    isComputed_ = true;
  }

  void findActiveComponents(const Eigen::SparseMatrix<double>& A,
                            const std::vector<bool>& isIsolated)
  {
    std::vector<std::vector<size_t>> rawComponents;
    computeConnectedComponents(A, rawComponents);
    componentOffsets_.push_back(0);
    for (const std::vector<size_t>& comp : rawComponents) {
      if (comp.empty() || isIsolated[comp.front()]) {
        continue;
      }
      for (const size_t node : comp) {
        componentNodes_.push_back(static_cast<Eigen::Index>(node));
      }
      componentOffsets_.push_back(componentNodes_.size());
    }
  }

  size_t numComponents() const
  {
    return componentOffsets_.empty() ? 0 : componentOffsets_.size() - 1;
  }

  void applyVcycle(const Eigen::Ref<const Eigen::MatrixXd>& R,
                   Eigen::Ref<Eigen::MatrixXd> Z) const
  {
    INVALIDARG_EXP_IFN(
      isComputed_, "AMGSolver::compute() must be called before applyVcycle");
    INVALIDARG_EXP_IFN(R.rows() == n_,
                       "Residual matrix row count does not match matrix A");
    INVALIDARG_EXP_IFN(R.allFinite(),
                       "Residual matrix contains non-finite values");

    const Eigen::Index cols = R.cols();
    INVALIDARG_EXP_IFN(
      Z.rows() == n_ && Z.cols() == cols,
      "Preconditioned output matrix Z must match dimensions of matrix A and R");
    if (cols == 0) {
      return;
    }
    if (!precond_) {
      Z.setZero();
      return;
    }

    const ScopedOmpThreads ompGuard(selectAmgThreads(n_));
    if (isolatedNodes_.empty()) {
      for (Eigen::Index c = 0; c < cols; ++c) {
        MutableRange z = toMutableRange(Z.col(c).data(), n_);
        precond_->apply(toConstRange(R.col(c).data(), n_), z);
      }
      return;
    }

    AmgVector rBuf(static_cast<size_t>(n_), false);
    for (Eigen::Index c = 0; c < cols; ++c) {
      std::copy_n(R.col(c).data(), n_, rBuf.data());
      zeroIsolatedVec(rBuf.data());
      MutableRange z = toMutableRange(Z.col(c).data(), n_);
      precond_->apply(toConstRange(rBuf.data(), n_), z);
      zeroIsolatedVec(Z.col(c).data());
    }
  }

  bool solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
             Eigen::Ref<Eigen::MatrixXd> X,
             const double tol,
             const int maxIters,
             int& itersDone,
             const bool projectPerComponentZeroModes) const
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
    INVALIDARG_EXP_IFN(
      X.rows() == n_ && X.cols() == cols,
      "Solution matrix X must match dimensions of matrix A and RHS B");
    if (cols == 0) {
      return true;
    }

    const bool canWarmStart = (X.allFinite() && X.cwiseAbs().maxCoeff() > 0.0);
    if (!canWarmStart) {
      X.setZero();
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

    const ScopedOmpThreads ompGuard(selectAmgThreads(n_));
    const size_t nU = static_cast<size_t>(n_);
    amgcl::solver::cg<AmgBackend>::params cgPrm;
    cgPrm.tol = tol;
    cgPrm.abstol = 0.0;
    cgPrm.maxiter = static_cast<size_t>(maxIters);

    const amgcl::solver::cg<AmgBackend> cgSolver(nU, cgPrm);
    const PrecondAdapter precondAdapter(*this, projectPerComponentZeroModes);

    bool allConverged = true;
    for (Eigen::Index c = 0; c < cols; ++c) {
      const double bNorm = B.col(c).norm();
      if (bNorm <= 1e-15) {
        X.col(c).setZero();
        continue;
      }

      const ConstRange bRange = toConstRange(B.col(c).data(), n_);
      MutableRange xRange = toMutableRange(X.col(c).data(), n_);
      const auto [iterations, residual] =
        cgSolver(fineOperator_, precondAdapter, bRange, xRange);
      itersDone = std::max(itersDone, static_cast<int>(iterations));
      if (residual > tol) {
        allConverged = false;
      }
    }

    zeroIsolatedRows(X);
    if (projectPerComponentZeroModes) {
      projectZeroModes(X);
    }

    return allConverged;
  }

  void zeroIsolatedVec(double* const v) const
  {
    for (const Eigen::Index idx : isolatedNodes_) {
      v[idx] = 0.0;
    }
  }

  void zeroIsolatedRows(Eigen::Ref<Eigen::MatrixXd> X) const
  {
    X(isolatedNodes_, Eigen::placeholders::all).setZero();
  }

  void projectZeroModesVec(double* const v) const
  {
    const size_t numComps = this->numComponents();
    for (size_t compIdx = 0; compIdx < numComps; ++compIdx) {
      const std::span<const Eigen::Index> nodes(
        componentNodes_.begin() +
          static_cast<ptrdiff_t>(componentOffsets_[compIdx]),
        componentNodes_.begin() +
          static_cast<ptrdiff_t>(componentOffsets_[compIdx + 1]));
      double sum = 0.0;
      for (const Eigen::Index node : nodes) {
        sum += v[node];
      }
      const double mean = sum / static_cast<double>(nodes.size());
      for (const Eigen::Index node : nodes) {
        v[node] -= mean;
      }
    }
  }

  void projectZeroModes(Eigen::Ref<Eigen::MatrixXd> X) const
  {
    for (Eigen::Index c = 0; c < X.cols(); ++c) {
      projectZeroModesVec(X.col(c).data());
    }
  }
};

AMGSolver::AMGSolver(const AMGConfig& config)
{
  validateConfig(config);
  impl_ = std::make_unique<Impl>(config);
}

AMGSolver::~AMGSolver() = default;
AMGSolver::AMGSolver(AMGSolver&& other) noexcept = default;
AMGSolver&
AMGSolver::operator=(AMGSolver&& other) noexcept = default;

void
AMGSolver::compute(const Eigen::SparseMatrix<double>& A)
{
  impl_->compute(A);
}

void
AMGSolver::applyVcycle(const Eigen::Ref<const Eigen::MatrixXd>& R,
                       Eigen::Ref<Eigen::MatrixXd> Z) const
{
  impl_->applyVcycle(R, Z);
}

Eigen::MatrixXd
AMGSolver::applyVcycle(const Eigen::Ref<const Eigen::MatrixXd>& R) const
{
  Eigen::MatrixXd Z(impl_->n_, R.cols());
  impl_->applyVcycle(R, Z);
  return Z;
}

bool
AMGSolver::solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
                 Eigen::Ref<Eigen::MatrixXd> X,
                 const double tol,
                 const int maxIters,
                 int& itersDone,
                 const bool projectPerComponentZeroModes) const
{
  return impl_->solve(
    B, X, tol, maxIters, itersDone, projectPerComponentZeroModes);
}

bool
AMGSolver::isComputed() const
{
  return impl_->isComputed_;
}

size_t
AMGSolver::numLevels() const
{
  return impl_->levelSizes_.size();
}

Eigen::Index
AMGSolver::size() const
{
  return impl_->n_;
}

size_t
AMGSolver::numIsolatedNodes() const
{
  return impl_->isolatedNodes_.size();
}

size_t
AMGSolver::numComponents() const
{
  return impl_->numComponents();
}

std::vector<Eigen::Index>
AMGSolver::levelSizes() const
{
  return impl_->levelSizes_;
}

const AMGConfig&
AMGSolver::config() const
{
  return impl_->config_;
}

} // namespace pylimer_tools::utils
