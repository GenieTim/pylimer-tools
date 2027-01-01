#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cstddef>
#include <memory>
#include <optional>
#include <type_traits>

namespace pylimer_tools::utils {

/** The factorization (and library) a `SparseLDLTSolver` is backed by. */
enum class SparseLDLTBackend
{
  /** Apple Accelerate's LDLT on macOS, else `Eigen::SimplicialLDLT` */
  PLATFORM_DEFAULT,
  /**
   * `Eigen::SimplicialLDLT`. Without fill-in, e.g. for linear chains, its
   * solves are faster than those of the supernodal Accelerate solvers.
   */
  SIMPLICIAL_LDLT,
  /** Apple Accelerate's Cholesky, for positive definite matrices, macOS only */
  ACCELERATE_LLT
};

/**
 * @brief Direct sparse LDL^T solver for symmetric (positive definite)
 *        matrices.
 *
 * On macOS, this is by default backed by Apple's Accelerate sparse solvers
 * (`Eigen::AccelerateLDLT`), which are substantially faster than
 * `Eigen::SimplicialLDLT` for the factorization, and for the solves of matrices
 * with fill-in. Everywhere else, `Eigen::SimplicialLDLT` is used.
 *
 * After `compute()`, `solve()` is safe to call concurrently from multiple
 * threads. The implementation lives in its own translation unit, because
 * Accelerate's headers clash with Eigen's LAPACKE bindings.
 */
class SparseLDLTSolver
{
public:
  /**
   * @throws std::invalid_argument if the backend is not available
   */
  explicit SparseLDLTSolver(
    SparseLDLTBackend backend = SparseLDLTBackend::PLATFORM_DEFAULT);
  ~SparseLDLTSolver();
  SparseLDLTSolver(const SparseLDLTSolver& other) = delete;
  SparseLDLTSolver& operator=(const SparseLDLTSolver& other) = delete;
  SparseLDLTSolver(SparseLDLTSolver&& other) noexcept;
  SparseLDLTSolver& operator=(SparseLDLTSolver&& other) noexcept;

  /**
   * @brief Factorize `A` (only the lower triangle is referenced; `A` is
   *        expected to be symmetric).
   *
   * @return true on success
   */
  bool compute(const Eigen::SparseMatrix<double>& A);

  /** Outcome of the last `compute()` */
  Eigen::ComputationInfo info() const;

  template<typename Derived>
  std::enable_if_t<Derived::ColsAtCompileTime != 1, Eigen::MatrixXd> solve(
    const Eigen::MatrixBase<Derived>& B) const
  {
    return this->solveMatrix(Eigen::Ref<const Eigen::MatrixXd>(B.derived()));
  }

  template<typename Derived>
  std::enable_if_t<Derived::ColsAtCompileTime == 1, Eigen::VectorXd> solve(
    const Eigen::MatrixBase<Derived>& b) const
  {
    return this->solveVector(Eigen::Ref<const Eigen::VectorXd>(b.derived()));
  }

  /**
   * @brief Solve A * X = B, reusing the memory of `X` if it has the right size.
   *
   * @param B Right-hand sides, must not alias `X`
   * @param X Receives the solutions
   */
  void solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
             Eigen::MatrixXd& X) const;

private:
  Eigen::MatrixXd solveMatrix(const Eigen::Ref<const Eigen::MatrixXd>& B) const;
  Eigen::VectorXd solveVector(const Eigen::Ref<const Eigen::VectorXd>& b) const;

  struct Impl;
  std::unique_ptr<Impl> impl_;
};

/** Costs of a sparse Cholesky (or LDL^T) factorization */
struct CholeskyCost
{
  /** Non-zeros of the triangular factor, including its diagonal */
  size_t factorNonZeros = 0;
  /** Floating point operations of the numerical factorization */
  double factorizationFlops = 0.0;
};

/**
 * @brief Costs of factorizing `A` with a minimum degree ordering, from a
 *        symbolic analysis that does not store the factor.
 *
 * @param A Symmetric matrix, only the lower triangle is referenced
 * @param maxFactorNonZeros The analysis is stopped once the factor is known to
 *        have more non-zeros
 * @return std::nullopt if the factor has more than `maxFactorNonZeros`
 */
std::optional<CholeskyCost>
analyzeCholeskyCost(const Eigen::SparseMatrix<double>& A,
                    size_t maxFactorNonZeros);

} // namespace pylimer_tools::utils
