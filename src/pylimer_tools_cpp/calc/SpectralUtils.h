#ifndef SPECTRAL_UTILS_H
#define SPECTRAL_UTILS_H

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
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
 * @brief The largest absolute column sum, i.e., for symmetric matrices, the
 * infinity norm.
 */
inline double
maxAbsColumnSum(const Eigen::SparseMatrix<double>& mat)
{
  double maxSum = 0.0;
  for (Eigen::Index col = 0; col < mat.outerSize(); ++col) {
    double sum = 0.0;
    for (Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it) {
      sum += std::abs(it.value());
    }
    maxSum = std::max(maxSum, sum);
  }
  return maxSum;
}

/**
 * @brief Writes the (deterministic) random start vector `index` of a stochastic
 * trace estimator into `out`. Must be callable concurrently.
 */
using StartVectorGenerator =
  std::function<void(size_t index, Eigen::VectorXd& out)>;

/**
 * @brief The tridiagonal matrix of one Lanczos run. `alpha` is empty if the
 * start vector vanished.
 */
struct LanczosCoefficients
{
  std::vector<double> alpha; ///< Diagonal
  std::vector<double> beta;  ///< Sub-diagonal, `alpha.size() - 1` entries
};

/**
 * @brief Eigenvalues of a symmetric tridiagonal matrix, and the first component
 * of each normalised eigenvector (Golub-Welsch, implicit QL).
 *
 * Takes $O(m^2)$ instead of the $O(m^3)$ operations needed for full
 * eigenvectors.
 *
 * @param diag In: diagonal; out: eigenvalues, not sorted
 * @param offDiag In: sub-diagonal (`diag.size() - 1` entries); out: destroyed
 * @param firstRow Receives the first components of the eigenvectors
 * @return Whether the iteration converged
 */
inline bool
solveTridiagonalFirstRow(std::vector<double>& diag,
                         std::vector<double>& offDiag,
                         std::vector<double>& firstRow)
{
  const size_t m = diag.size();
  firstRow.assign(m, 0.0);
  if (m == 0) {
    return true;
  }
  firstRow[0] = 1.0;
  offDiag.resize(m, 0.0);

  size_t remainingIterations = 30 * m;
  for (size_t l = 0; l < m; ++l) {
    while (true) {
      // the end of the unreduced block that starts at l
      size_t end = l;
      while (end + 1 < m &&
             std::abs(offDiag[end]) >
               std::numeric_limits<double>::epsilon() *
                 (std::abs(diag[end]) + std::abs(diag[end + 1]))) {
        ++end;
      }
      if (end == l) {
        break;
      }
      if (remainingIterations-- == 0) {
        return false;
      }

      // Wilkinson shift
      double g = (diag[l + 1] - diag[l]) / (2.0 * offDiag[l]);
      g = diag[end] - diag[l] +
          offDiag[l] / (g + std::copysign(std::hypot(g, 1.0), g));
      double s = 1.0;
      double c = 1.0;
      double p = 0.0;
      bool isSplit = false;
      for (size_t i = end; i-- > l;) {
        const double f = s * offDiag[i];
        const double b = c * offDiag[i];
        const double r = std::hypot(f, g);
        offDiag[i + 1] = r;
        if (r == 0.0) {
          diag[i + 1] -= p;
          isSplit = true;
          break;
        }
        s = f / r;
        c = g / r;
        g = diag[i + 1] - p;
        const double t = (diag[i] - g) * s + 2.0 * c * b;
        p = s * t;
        diag[i + 1] = g + p;
        g = c * t - b;

        const double z = firstRow[i + 1];
        firstRow[i + 1] = s * firstRow[i] + c * z;
        firstRow[i] = c * firstRow[i] - s * z;
      }
      if (!isSplit) {
        diag[l] -= p;
        offDiag[l] = g;
      }
      offDiag[end] = 0.0;
    }
  }
  return true;
}

} // namespace pylimer_tools::calc

#endif // SPECTRAL_UTILS_H
