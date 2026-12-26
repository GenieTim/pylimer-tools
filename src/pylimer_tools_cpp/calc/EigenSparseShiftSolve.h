#ifndef EIGEN_SPARSE_SHIFT_SOLVE_H
#define EIGEN_SPARSE_SHIFT_SOLVE_H

#include "../utils/GraphLaplacianUtils.h"

#include <Eigen/Core>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseCore>
#include <Eigen/SparseLU>
#include <cmath>
#include <random>
#include <stdexcept>

namespace pylimer_tools::calc {

/** The factorization an `EigenShiftInvertOp` solves with. */
enum class ShiftInvertFactorization
{
  NONE,
  SIMPLICIAL_LDLT,
  SPARSE_LU
};

/**
 * @brief Spectra-compatible shift-invert operator \f$(A - \sigma I)^{-1}\f$ for
 *        a symmetric sparse matrix.
 *
 * This is the portable (non-Apple) counterpart of `AccelerateShiftInvertOp`.
 * `Eigen::SimplicialLDLT` is preferred over the `SparseLU` used by
 * `Spectra::SparseSymShiftSolve`: on polymer-network Laplacians it factorizes
 * several times faster, both for long bead chains and for 3D-like
 * coarse-grained connectivity.
 *
 * `SimplicialLDLT` does not pivot, and can hence fail or silently lose accuracy
 * for indefinite shifts (\f$\sigma\f$ inside the spectrum), in particular for
 * \f$\sigma\f$ close to a node degree. Every factorization is therefore
 * verified with a probe solve, and `SparseLU` (partial pivoting) is used if it
 * is not backward stable.
 */
class EigenShiftInvertOp
{
public:
  using Scalar = double;

  explicit EigenShiftInvertOp(const Eigen::SparseMatrix<double>& mat)
    : n_(mat.rows())
    , shifted_(symmetrized(mat))
  {
  }

  Eigen::Index rows() const { return n_; }
  Eigen::Index cols() const { return n_; }

  /** The factorization chosen by the last call to `set_shift`. */
  ShiftInvertFactorization factorization() const { return factorization_; }

  void set_shift(const double sigma)
  {
    factorization_ = ShiftInvertFactorization::NONE;
    shifted_.setShift(sigma);
    const Eigen::SparseMatrix<double>& shifted = shifted_.matrix();

    // the sparsity pattern does not depend on the shift
    if (!isLdltAnalyzed_) {
      ldlt_.analyzePattern(shifted);
      isLdltAnalyzed_ = true;
    }
    ldlt_.factorize(shifted);
    if (ldlt_.info() == Eigen::Success && this->isLdltAccurate()) {
      factorization_ = ShiftInvertFactorization::SIMPLICIAL_LDLT;
      return;
    }

    if (!isLuAnalyzed_) {
      lu_.isSymmetric(true);
      lu_.analyzePattern(shifted);
      isLuAnalyzed_ = true;
    }
    lu_.factorize(shifted);
    if (lu_.info() != Eigen::Success) {
      throw std::invalid_argument(
        "EigenShiftInvertOp: factorization failed with the given shift");
    }
    factorization_ = ShiftInvertFactorization::SPARSE_LU;
  }

  void perform_op(const double* x_in, double* y_out) const
  {
    const Eigen::Map<const Eigen::VectorXd> x(x_in, n_);
    Eigen::Map<Eigen::VectorXd> y(y_out, n_);
    switch (factorization_) {
      case ShiftInvertFactorization::SIMPLICIAL_LDLT:
        y.noalias() = ldlt_.solve(x);
        break;
      case ShiftInvertFactorization::SPARSE_LU:
        y.noalias() = lu_.solve(x);
        break;
      case ShiftInvertFactorization::NONE:
      default:
        throw std::runtime_error(
          "EigenShiftInvertOp: perform_op called before set_shift");
    }
  }

private:
  /** Largest accepted normwise backward error of the LDLT probe solve. */
  static constexpr double MAX_BACKWARD_ERROR = 1e-10;

  Eigen::Index n_;
  utils::ShiftedMatrix shifted_;
  bool isLdltAnalyzed_ = false;
  bool isLuAnalyzed_ = false;
  ShiftInvertFactorization factorization_ = ShiftInvertFactorization::NONE;
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt_;
  Eigen::SparseLU<Eigen::SparseMatrix<double>> lu_;

  /** The full matrix, of which only the lower triangle is given. */
  static Eigen::SparseMatrix<double> symmetrized(
    const Eigen::SparseMatrix<double>& mat)
  {
    if (mat.rows() != mat.cols()) {
      throw std::invalid_argument("EigenShiftInvertOp: matrix must be square");
    }
    return mat.selfadjointView<Eigen::Lower>();
  }

  bool isLdltAccurate() const
  {
    const Eigen::SparseMatrix<double>& shifted = shifted_.matrix();
    std::mt19937 rng(42);
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    Eigen::VectorXd z(n_);
    for (Eigen::Index i = 0; i < n_; ++i) {
      z[i] = dist(rng);
    }
    // a right-hand side in the range of the matrix keeps the solution bounded
    // for near-singular shifts, which would else hide factorization errors
    const Eigen::VectorXd b = shifted * z;
    const Eigen::VectorXd x = ldlt_.solve(b);
    const double matrixNorm =
      (shifted.cwiseAbs() * Eigen::VectorXd::Ones(n_)).maxCoeff();
    const double backwardError =
      (shifted * x - b).norm() / (matrixNorm * x.norm() + b.norm());
    return std::isfinite(backwardError) && backwardError <= MAX_BACKWARD_ERROR;
  }
};

} // namespace pylimer_tools::calc

#endif // EIGEN_SPARSE_SHIFT_SOLVE_H
