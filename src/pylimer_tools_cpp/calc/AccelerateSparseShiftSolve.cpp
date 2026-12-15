#ifdef __APPLE__

// Avoid header symbol conflict between Eigen's lapacke.h and Apple Accelerate.h
#undef EIGEN_USE_LAPACKE
#undef EIGEN_USE_BLAS

#include "./AccelerateSparseShiftSolve.h"

#include <Eigen/AccelerateSupport>
#include <Eigen/Sparse>
#include <algorithm>
#include <stdexcept>
#include <vector>

namespace pylimer_tools::calc {

struct AccelerateShiftInvertOp::Impl
{
  Eigen::Index n = 0;
  Eigen::SparseMatrix<double> shifted = Eigen::SparseMatrix<double>();
  Eigen::VectorXd origDiag = Eigen::VectorXd();
  std::vector<double*> diagValPtrs = {};

  Eigen::AccelerateLLT<Eigen::SparseMatrix<double>> llt =
    Eigen::AccelerateLLT<Eigen::SparseMatrix<double>>();
  Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>> ldlt =
    Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>>();
  Eigen::AccelerateLDLTTPP<Eigen::SparseMatrix<double>> ldltTpp =
    Eigen::AccelerateLDLTTPP<Eigen::SparseMatrix<double>>();

  bool lltAnalyzed = false;
  bool ldltAnalyzed = false;
  bool ldltTppAnalyzed = false;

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
  : impl_(std::make_unique<Impl>())
{
  if (mat.rows() != mat.cols()) {
    throw std::invalid_argument("AccelerateShiftInvertOp: matrix must be "
                                "square");
  }
  impl_->n = mat.rows();
  impl_->shifted = mat;
  for (Eigen::Index i = 0; i < impl_->n; ++i) {
    impl_->shifted.coeffRef(i, i) += 0.0;
  }
  impl_->shifted.makeCompressed();
  impl_->origDiag = impl_->shifted.diagonal();
  impl_->diagValPtrs.assign(static_cast<size_t>(impl_->n), nullptr);

  for (Eigen::Index col = 0; col < impl_->shifted.outerSize(); ++col) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(impl_->shifted, col); it;
         ++it) {
      if (it.row() == col) {
        impl_->diagValPtrs[static_cast<size_t>(col)] = &it.valueRef();
        break;
      }
    }
  }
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
  for (Eigen::Index i = 0; i < impl_->n; ++i) {
    *impl_->diagValPtrs[static_cast<size_t>(i)] = impl_->origDiag[i] - sigma;
  }

  if (sigma < 0.0) {
    if (!impl_->lltAnalyzed) {
      impl_->llt.analyzePattern(impl_->shifted);
      impl_->lltAnalyzed = true;
    }
    if (impl_->llt.info() == Eigen::Success) {
      impl_->llt.factorize(impl_->shifted);
      if (impl_->llt.info() == Eigen::Success) {
        impl_->active = Impl::ActiveFactor::LLT;
        return;
      }
    }
  }

  if (!impl_->ldltAnalyzed) {
    impl_->ldlt.analyzePattern(impl_->shifted);
    impl_->ldltAnalyzed = true;
  }
  if (impl_->ldlt.info() == Eigen::Success) {
    impl_->ldlt.factorize(impl_->shifted);
    if (impl_->ldlt.info() == Eigen::Success) {
      impl_->active = Impl::ActiveFactor::LDLT;
      return;
    }
  }

  if (!impl_->ldltTppAnalyzed) {
    impl_->ldltTpp.analyzePattern(impl_->shifted);
    impl_->ldltTppAnalyzed = true;
  }
  if (impl_->ldltTpp.info() == Eigen::Success) {
    impl_->ldltTpp.factorize(impl_->shifted);
    if (impl_->ldltTpp.info() == Eigen::Success) {
      impl_->active = Impl::ActiveFactor::LDLT_TPP;
      return;
    }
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
  Eigen::VectorXd rhs = Eigen::Map<const Eigen::VectorXd>(x_in, impl_->n);
  Eigen::VectorXd sol(impl_->n);

  switch (impl_->active) {
    case Impl::ActiveFactor::LLT:
      sol = impl_->llt.solve(rhs);
      if (impl_->llt.info() != Eigen::Success) {
        throw std::runtime_error("AccelerateShiftInvertOp: LLT solve failed");
      }
      break;
    case Impl::ActiveFactor::LDLT:
      sol = impl_->ldlt.solve(rhs);
      if (impl_->ldlt.info() != Eigen::Success) {
        throw std::runtime_error("AccelerateShiftInvertOp: LDLT solve failed");
      }
      break;
    case Impl::ActiveFactor::LDLT_TPP:
      sol = impl_->ldltTpp.solve(rhs);
      if (impl_->ldltTpp.info() != Eigen::Success) {
        throw std::runtime_error(
          "AccelerateShiftInvertOp: LDLTTPP solve failed");
      }
      break;
    default:
      throw std::runtime_error(
        "AccelerateShiftInvertOp: perform_op called before set_shift");
  }

  std::copy_n(sol.data(), impl_->n, y_out);
}

} // namespace pylimer_tools::calc

#endif // __APPLE__
