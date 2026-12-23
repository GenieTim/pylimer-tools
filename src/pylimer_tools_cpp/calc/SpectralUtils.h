#ifndef SPECTRAL_UTILS_H
#define SPECTRAL_UTILS_H

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cmath>
#include <cstddef>
#include <functional>
#include <vector>

namespace pylimer_tools::calc {

/**
 * @brief A row sum below this fraction of the absolute row sum counts as zero.
 */
inline constexpr double ZERO_ROW_SUM_TOLERANCE = 1e-11;

/**
 * @brief The sum of a row (or column) of a symmetric matrix, exactly 0 if it
 * vanishes up to roundoff.
 */
inline double
rowSumOrZero(const Eigen::SparseMatrix<double>& mat, const Eigen::Index row)
{
  double sum = 0.0;
  double absSum = 0.0;
  for (Eigen::SparseMatrix<double>::InnerIterator it(mat, row); it; ++it) {
    sum += it.value();
    absSum += std::abs(it.value());
  }
  return std::abs(sum) <= ZERO_ROW_SUM_TOLERANCE * absSum ? 0.0 : sum;
}

/**
 * @brief Writes the (deterministic) random start vector `index` of a stochastic
 * trace estimator into `out`. Must be callable concurrently.
 */
using StartVectorGenerator =
  std::function<void(size_t index, Eigen::VectorXd& out)>;

/**
 * @brief Appends the Gauss quadrature of one Lanczos run to the spectrum.
 *
 * @param alpha Diagonal of the Lanczos tridiagonal matrix
 * @param beta Sub-diagonal (at least `alpha.size() - 1` entries)
 * @param totalWeight Number of modes represented by the start vector
 * @param zeroTolerance Ritz values up to this value are numerical zeros
 * @param outLambda Receives the Ritz values
 * @param outWeight Receives their weights, `totalWeight * q_{0j}^2`
 */
inline void
appendRitzQuadrature(const std::vector<double>& alpha,
                     const std::vector<double>& beta,
                     const double totalWeight,
                     const double zeroTolerance,
                     std::vector<double>& outLambda,
                     std::vector<double>& outWeight)
{
  const Eigen::Index m = static_cast<Eigen::Index>(alpha.size());
  if (m == 0) {
    return;
  }
  if (m == 1) {
    if (alpha[0] > zeroTolerance) {
      outLambda.push_back(alpha[0]);
      outWeight.push_back(totalWeight);
    }
    return;
  }

  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver;
  solver.computeFromTridiagonal(
    Eigen::Map<const Eigen::VectorXd>(alpha.data(), m),
    Eigen::Map<const Eigen::VectorXd>(beta.data(), m - 1),
    Eigen::ComputeEigenvectors);
  if (solver.info() != Eigen::Success) {
    return;
  }
  for (Eigen::Index j = 0; j < m; ++j) {
    const double lambda = solver.eigenvalues()[j];
    if (lambda > zeroTolerance) {
      const double q0 = solver.eigenvectors()(0, j);
      outLambda.push_back(lambda);
      outWeight.push_back(totalWeight * q0 * q0);
    }
  }
}

} // namespace pylimer_tools::calc

#endif // SPECTRAL_UTILS_H
