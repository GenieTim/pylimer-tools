#ifndef ACCELERATE_SPARSE_SHIFT_SOLVE_H
#define ACCELERATE_SPARSE_SHIFT_SOLVE_H

#ifdef __APPLE__

#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <memory>
#include <vector>

namespace pylimer_tools::calc {

/**
 * @brief Spectra-compatible shift-invert operator \f$(A - \sigma I)^{-1}\f$
 *        backed by Apple Accelerate sparse Cholesky (`AccelerateLLT` for SPD
 *        shifts \f$\sigma < 0\f$) and `AccelerateLDLT` / `AccelerateLDLTTPP`
 *        (for indefinite shifts \f$\sigma \ge 0\f$).
 *
 * Uses pimpl so callers (e.g. `NormalModeAnalyzer.cpp`) do not pull in
 * `<Accelerate/Accelerate.h>` and avoid macro conflicts with `LAPACKE`.
 */
class AccelerateShiftInvertOp
{
public:
  using Scalar = double;

  explicit AccelerateShiftInvertOp(const Eigen::SparseMatrix<double>& mat);
  ~AccelerateShiftInvertOp();

  AccelerateShiftInvertOp(const AccelerateShiftInvertOp&) = delete;
  AccelerateShiftInvertOp& operator=(const AccelerateShiftInvertOp&) = delete;
  AccelerateShiftInvertOp(AccelerateShiftInvertOp&&) noexcept;
  AccelerateShiftInvertOp& operator=(AccelerateShiftInvertOp&&) noexcept;

  Eigen::Index rows() const;
  Eigen::Index cols() const;

  void set_shift(double sigma);
  void perform_op(const double* x_in, double* y_out) const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

/**
 * @brief Attempt to compute the number of eigenvalues strictly less than
 *        `shift` using Apple Accelerate sparse LDL^T.
 *
 * Note: Apple Accelerate's `SparseOpaqueFactorization` / Eigen's
 * `AccelerateLDLT` does not expose the diagonal entries of $D$ needed for
 * Sylvester inertia counting, so this function sets `ok = false` and callers
 * should fall back to `Eigen::SimplicialLDLT` for inertia counting while
 * still using `AccelerateShiftInvertOp` for Spectra shift-invert solves.
 */
size_t
accelerateInertiaCountLessThan(const Eigen::SparseMatrix<double>& mat,
                               double shift,
                               bool& ok);

/**
 * @brief Compute double-precision unnormalized DCT-III in $O(Q \log Q)$ via
 *        Apple Accelerate vDSP FFT:
 *        `out[j] = sum_{r=0}^{Q-1} coeffs[r] * cos(r * (j + 0.5) * pi / Q)`.
 */
bool
accelerateDCTIII(const std::vector<double>& coeffs, std::vector<double>& out);

} // namespace pylimer_tools::calc

#endif // __APPLE__

#endif // ACCELERATE_SPARSE_SHIFT_SOLVE_H
