#ifndef AMG_SOLVER_H
#define AMG_SOLVER_H

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cstddef>
#include <memory>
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
  /**
   * Smoothing effort, both before and after the coarse-grid correction (the two
   * have to be equal for the V-cycle to be symmetric, as CG requires): the
   * number of sweeps, or the polynomial degree of one CHEBYSHEV application.
   */
  int smoothingSteps = 2;
  /** Damping factor, only used by WEIGHTED_JACOBI */
  double jacobiOmega = 2.0 / 3.0;
  /**
   * Shift of the diagonal of the preconditioner, relative to the mean diagonal.
   * Values below 1e-10 are raised to 1e-10.
   */
  double coarseRegularization = 1e-10;
  bool smoothProlongator = false;
  AMGSmootherType smoother = AMGSmootherType::CHEBYSHEV;
};

/**
 * @brief Conjugate gradient solver, preconditioned by algebraic multigrid
 *        (`amgcl`), for symmetric positive semi-definite (SPSD) sparse matrices
 *        (including disconnected graph Laplacians and isolated zero-diagonal
 *        nodes).
 *
 * The implementation lives in its own translation unit, because amgcl's headers
 * are expensive to compile.
 */
class AMGSolver
{
public:
  /**
   * @brief Construct an uninitialized AMGSolver with optional configuration.
   */
  explicit AMGSolver(const AMGConfig& config = AMGConfig());
  ~AMGSolver();
  AMGSolver(const AMGSolver& other) = delete;
  AMGSolver& operator=(const AMGSolver& other) = delete;
  AMGSolver(AMGSolver&& other) noexcept;
  AMGSolver& operator=(AMGSolver&& other) noexcept;

  /**
   * @brief Build the AMG hierarchy for an SPSD sparse matrix A.
   *
   * @param A Symmetric positive semi-definite sparse matrix (N x N). It is not
   *          referenced anymore after this call.
   */
  void compute(const Eigen::SparseMatrix<double>& A);

  /**
   * @brief Apply one symmetric AMG V-cycle: Z = M^{-1} R.
   *
   * @param R Input residual matrix (N x K)
   * @param Z Output preconditioned matrix (N x K)
   */
  void applyVcycle(const Eigen::Ref<const Eigen::MatrixXd>& R,
                   Eigen::Ref<Eigen::MatrixXd> Z) const;

  /**
   * @brief Apply one symmetric AMG V-cycle and return Z = M^{-1} R.
   *
   * @param R Input residual matrix (N x K)
   * @return Preconditioned matrix Z (N x K)
   */
  Eigen::MatrixXd applyVcycle(const Eigen::Ref<const Eigen::MatrixXd>& R) const;

  /**
   * @brief Solve A * X = B using `amgcl::solver::cg` preconditioned by
   *        `amgcl::amg`.
   *
   * @param B Right-hand side matrix (N x K)
   * @param X Solution matrix (N x K); warm-started if finite and non-zero
   * @param tol Relative residual convergence tolerance per column
   * @param maxIters Maximum number of PCG iterations
   * @param itersDone Output number of PCG iterations performed
   * @param projectPerComponentZeroModes If true, projects out per-component
   *        constant nullspace modes (and zeros isolated nodes)
   * @return true if all columns converged within tol
   */
  bool solve(const Eigen::Ref<const Eigen::MatrixXd>& B,
             Eigen::Ref<Eigen::MatrixXd> X,
             double tol,
             int maxIters,
             int& itersDone,
             bool projectPerComponentZeroModes = false) const;

  /**
   * @brief Return whether compute() has been called successfully.
   */
  bool isComputed() const;

  /**
   * @brief Return the number of hierarchy levels.
   */
  size_t numLevels() const;

  /**
   * @brief Return the dimension N of the fine-level matrix.
   */
  Eigen::Index size() const;

  /**
   * @brief Return the number of isolated zero-diagonal nodes at level 0.
   */
  size_t numIsolatedNodes() const;

  /**
   * @brief Return the number of active connected components at level 0.
   */
  size_t numComponents() const;

  /**
   * @brief Return the matrix size at each AMG level.
   */
  std::vector<Eigen::Index> levelSizes() const;

  /**
   * @brief Return the current AMG configuration.
   */
  const AMGConfig& config() const;

private:
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

} // namespace pylimer_tools::utils

#endif // AMG_SOLVER_H
