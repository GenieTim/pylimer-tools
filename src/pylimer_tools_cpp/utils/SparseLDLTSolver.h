#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <memory>

namespace pylimer_tools::utils {

/**
 * @brief Direct sparse LDL^T solver for symmetric (positive definite)
 *        matrices.
 *
 * On macOS, this is backed by Apple's Accelerate sparse solvers
 * (`Eigen::AccelerateLDLT`), which are substantially faster than
 * `Eigen::SimplicialLDLT` for both the factorization and the solves.
 * Everywhere else, `Eigen::SimplicialLDLT` is used.
 *
 * After `compute()`, `solve()` is safe to call concurrently from multiple
 * threads. The implementation lives in its own translation unit, because
 * Accelerate's headers clash with Eigen's LAPACKE bindings.
 */
class SparseLDLTSolver
{
public:
  SparseLDLTSolver();
  ~SparseLDLTSolver();
  SparseLDLTSolver(const SparseLDLTSolver& other) = delete;
  SparseLDLTSolver& operator=(const SparseLDLTSolver& other) = delete;
  SparseLDLTSolver(SparseLDLTSolver&& other) noexcept;
  SparseLDLTSolver& operator=(SparseLDLTSolver&& other) noexcept;

  /**
   * @brief Factorize `A` (only the lower triangle is referenced by the
   *        Accelerate backend; `A` is expected to be symmetric).
   *
   * @return true on success
   */
  bool compute(const Eigen::SparseMatrix<double>& A);

  Eigen::MatrixXd solve(const Eigen::MatrixXd& B) const;
  Eigen::VectorXd solve(const Eigen::VectorXd& b) const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace pylimer_tools::utils
