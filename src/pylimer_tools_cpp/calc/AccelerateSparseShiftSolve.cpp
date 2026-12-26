#ifdef __APPLE__

// Avoid header symbol conflict between Eigen's lapacke.h and Apple Accelerate.h
#undef EIGEN_USE_LAPACKE
#undef EIGEN_USE_BLAS

#include "./AccelerateSparseShiftSolve.h"

#include "../utils/GraphLaplacianUtils.h"
#include <Eigen/AccelerateSupport>
#include <Eigen/Sparse>
#include <optional>
#include <stdexcept>

namespace pylimer_tools::calc {

struct AccelerateShiftInvertOp::Impl
{
  explicit Impl(const Eigen::SparseMatrix<double>& mat)
    : n(mat.rows())
    , shifted(mat)
  {
  }

  Eigen::Index n;
  pylimer_tools::utils::ShiftedMatrix shifted;

  Eigen::AccelerateLLT<Eigen::SparseMatrix<double>> llt =
    Eigen::AccelerateLLT<Eigen::SparseMatrix<double>>();
  Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>> ldlt =
    Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>>();
  Eigen::AccelerateLDLTTPP<Eigen::SparseMatrix<double>> ldltTpp =
    Eigen::AccelerateLDLTTPP<Eigen::SparseMatrix<double>>();

  /** Outcome of the symbolic analysis, which is done once per factorization. */
  std::optional<bool> lltAnalyzed;
  std::optional<bool> ldltAnalyzed;
  std::optional<bool> ldltTppAnalyzed;

  enum class ActiveFactor
  {
    NONE,
    LLT,
    LDLT,
    LDLT_TPP
  };
  ActiveFactor active = ActiveFactor::NONE;
};

AccelerateShiftInvertOp::AccelerateShiftInvertOp(
  const Eigen::SparseMatrix<double>& mat)
  : impl_(std::make_unique<Impl>(mat))
{
}

AccelerateShiftInvertOp::~AccelerateShiftInvertOp() = default;

AccelerateShiftInvertOp::AccelerateShiftInvertOp(
  AccelerateShiftInvertOp&&) noexcept = default;

AccelerateShiftInvertOp&
AccelerateShiftInvertOp::operator=(AccelerateShiftInvertOp&&) noexcept =
  default;

Eigen::Index
AccelerateShiftInvertOp::rows() const
{
  return impl_->n;
}

Eigen::Index
AccelerateShiftInvertOp::cols() const
{
  return impl_->n;
}

void
AccelerateShiftInvertOp::set_shift(const double sigma)
{
  impl_->shifted.setShift(sigma);

  // info() reports the last operation, hence it must not be queried before
  // factorizing: that would report the failure of a previous shift
  const auto factorize = [this](auto& solver, std::optional<bool>& analyzed) {
    if (!analyzed.has_value()) {
      solver.analyzePattern(impl_->shifted.matrix());
      analyzed = solver.info() == Eigen::Success;
    }
    if (!*analyzed) {
      return false;
    }
    solver.factorize(impl_->shifted.matrix());
    return solver.info() == Eigen::Success;
  };

  if (sigma < 0.0 && factorize(impl_->llt, impl_->lltAnalyzed)) {
    impl_->active = Impl::ActiveFactor::LLT;
    return;
  }
  if (factorize(impl_->ldlt, impl_->ldltAnalyzed)) {
    impl_->active = Impl::ActiveFactor::LDLT;
    return;
  }
  if (factorize(impl_->ldltTpp, impl_->ldltTppAnalyzed)) {
    impl_->active = Impl::ActiveFactor::LDLT_TPP;
    return;
  }

  impl_->active = Impl::ActiveFactor::NONE;
  throw std::runtime_error(
    "AccelerateShiftInvertOp: factorization failed for shift");
}

void
AccelerateShiftInvertOp::perform_op(const double* x_in, double* y_out) const
{
  if (impl_->n == 0) {
    return;
  }
  const Eigen::Map<const Eigen::VectorXd> rhs(x_in, impl_->n);
  Eigen::Map<Eigen::VectorXd> sol(y_out, impl_->n);

  switch (impl_->active) {
    case Impl::ActiveFactor::LLT:
      sol.noalias() = impl_->llt.solve(rhs);
      if (impl_->llt.info() != Eigen::Success) {
        throw std::runtime_error("AccelerateShiftInvertOp: LLT solve failed");
      }
      break;
    case Impl::ActiveFactor::LDLT:
      sol.noalias() = impl_->ldlt.solve(rhs);
      if (impl_->ldlt.info() != Eigen::Success) {
        throw std::runtime_error("AccelerateShiftInvertOp: LDLT solve failed");
      }
      break;
    case Impl::ActiveFactor::LDLT_TPP:
      sol.noalias() = impl_->ldltTpp.solve(rhs);
      if (impl_->ldltTpp.info() != Eigen::Success) {
        throw std::runtime_error(
          "AccelerateShiftInvertOp: LDLTTPP solve failed");
      }
      break;
    default:
      throw std::runtime_error(
        "AccelerateShiftInvertOp: perform_op called before set_shift");
  }
}

} // namespace pylimer_tools::calc

#endif // __APPLE__
