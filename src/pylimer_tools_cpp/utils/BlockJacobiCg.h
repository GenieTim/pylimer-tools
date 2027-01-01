#pragma once

#include <Eigen/Dense>
#include <Eigen/SparseCore>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::utils {

struct BlockCgResult
{
  bool allConverged = true;
  size_t iterations = 0; ///< of the column which needed the most
};

/**
 * @brief Jacobi-preconditioned conjugate gradient for NumCols right hand
 * sides at once.
 *
 * Each column has its own step sizes and stops by itself, such that the
 * iterates are those of NumCols separate solves. The shared matrix product
 * loads the matrix only once per iteration.
 *
 * @param matrix Symmetric definite (or semi-definite, consistent) matrix
 * @param rhs Right hand sides
 * @param sol Initial guess, overwritten with the solution
 * @param tolerance Relative residual to reach, per column
 * @param maxIterations Maximum number of iterations
 * @param zeroRhsTolerance Columns whose right hand side does not exceed this
 * (absolute) value anywhere are solved by zero
 */
template<int NumCols>
[[nodiscard]] BlockCgResult
solveBlockJacobiCg(const Eigen::SparseMatrix<double>& matrix,
                   const Eigen::Ref<const Eigen::MatrixX3d>& rhs,
                   Eigen::Ref<Eigen::MatrixX3d> sol,
                   const double tolerance,
                   const int maxIterations,
                   const double zeroRhsTolerance = 0.0)
{
  using Block = Eigen::Matrix<double, Eigen::Dynamic, NumCols, Eigen::RowMajor>;
  using Row = Eigen::Array<double, 1, NumCols>;

  const Eigen::Index n = matrix.rows();
  if (matrix.rows() != matrix.cols()) {
    throw std::invalid_argument("solveBlockJacobiCg requires a square matrix.");
  }
  if (rhs.rows() != n) {
    throw std::invalid_argument(
      "solveBlockJacobiCg rhs row count must match matrix dimensions.");
  }
  if (sol.rows() != n) {
    throw std::invalid_argument(
      "solveBlockJacobiCg solution row count must match matrix dimensions.");
  }
  if (n == 0) {
    return BlockCgResult{ true, 0 };
  }

  const bool isCompressed = matrix.isCompressed();
  const int* const outer = matrix.outerIndexPtr();
  const int* const inner = matrix.innerIndexPtr();
  const int* const innerNNZ = isCompressed ? nullptr : matrix.innerNonZeroPtr();
  const double* const values = matrix.valuePtr();
  Eigen::VectorXd invDiagonal = matrix.diagonal();
  invDiagonal =
    (invDiagonal.array() != 0.0).select(invDiagonal.cwiseInverse(), 1.0);

  const auto b = rhs.template leftCols<NumCols>();
  Block x = sol.template leftCols<NumCols>();
  Eigen::Array<bool, 1, NumCols> active;
  Eigen::Array<bool, 1, NumCols> converged;
  for (int col = 0; col < NumCols; ++col) {
    // formulated such that non-finite entries do not count as zero
    const bool isZeroRhs = (b.col(col).array().abs() <= zeroRhsTolerance).all();
    active[col] = !isZeroRhs;
    converged[col] = isZeroRhs;
    if (!active[col] || !x.col(col).allFinite()) {
      x.col(col).setZero();
    }
  }
  Block r(n, NumCols);
  Block p(n, NumCols);
  Block q(n, NumCols);

#ifdef OPENMP_FOUND
  // with more threads, synchronisation costs more than is gained
  const int nrOfThreads = std::min(4, omp_get_max_threads());
#endif

  // out = matrix * in, returning the column-wise dot products of in and out.
  // The matrix is symmetric, hence its columns are its rows.
  const auto multiply = [&](const Block& in, Block& out) -> Row {
    const double* const inData = in.data();
    double* const outData = out.data();
    double dotSums[NumCols] = {};
#ifdef OPENMP_FOUND
#pragma omp parallel for num_threads(nrOfThreads) schedule(static)             \
  reduction(+ : dotSums) if (n > 4096)
#endif
    for (Eigen::Index i = 0; i < n; ++i) {
      double sum[NumCols] = {};
      const int rowEnd = isCompressed ? outer[i + 1] : outer[i] + innerNNZ[i];
      for (int k = outer[i]; k < rowEnd; ++k) {
        const double value = values[k];
        const double* const row = inData + NumCols * inner[k];
        for (int col = 0; col < NumCols; ++col) {
          sum[col] += value * row[col];
        }
      }
      for (int col = 0; col < NumCols; ++col) {
        outData[NumCols * i + col] = sum[col];
        dotSums[col] += sum[col] * inData[NumCols * i + col];
      }
    }
    return Eigen::Map<const Row>(dotSums);
  };

  const Row rhsNormSq = b.colwise().squaredNorm().array();
  const Row threshold = (tolerance * tolerance * rhsNormSq)
                          .max((std::numeric_limits<double>::min)());

  multiply(x, q);
  r = b - q;
  p = invDiagonal.asDiagonal() * r;
  Row residualNormSq = r.colwise().squaredNorm().array();
  Row rz = r.cwiseProduct(p).colwise().sum().array();

  BlockCgResult result;
  int nrActive = 0;
  for (int col = 0; col < NumCols; ++col) {
    if (!active[col]) {
      continue;
    }
    if (residualNormSq[col] < threshold[col]) {
      active[col] = false;
      converged[col] = true;
    } else if (rz[col] <= 0.0 || !std::isfinite(rz[col])) {
      active[col] = false;
    } else {
      nrActive += 1;
    }
  }

  for (int iteration = 0; iteration < maxIterations && nrActive > 0;
       ++iteration) {
    const Row pq = multiply(p, q);
    result.iterations = static_cast<size_t>(iteration + 1);
    Row alpha = Row::Zero();
    for (int col = 0; col < NumCols; ++col) {
      if (!active[col]) {
        continue;
      }
      if (pq[col] <= 0.0 || !std::isfinite(pq[col]) || rz[col] <= 0.0 ||
          !std::isfinite(rz[col])) {
        active[col] = false;
        nrActive -= 1;
        continue;
      }
      alpha[col] = rz[col] / pq[col];
    }
    if (nrActive == 0) {
      break;
    }

    double rrSums[NumCols] = {};
    double rzSums[NumCols] = {};
    double* const xData = x.data();
    double* const rData = r.data();
    double* const pData = p.data();
    const double* const qData = q.data();
    const double* const invDiagonalData = invDiagonal.data();
#ifdef OPENMP_FOUND
#pragma omp parallel for num_threads(nrOfThreads) schedule(static)             \
  reduction(+ : rrSums, rzSums) if (n > 4096)
#endif
    for (Eigen::Index i = 0; i < n; ++i) {
      for (int col = 0; col < NumCols; ++col) {
        const Eigen::Index k = NumCols * i + col;
        xData[k] += alpha[col] * pData[k];
        rData[k] -= alpha[col] * qData[k];
        const double squared = rData[k] * rData[k];
        rrSums[col] += squared;
        rzSums[col] += squared * invDiagonalData[i];
      }
    }

    Row beta = Row::Zero();
    for (int col = 0; col < NumCols; ++col) {
      if (!active[col]) {
        continue;
      }
      if (rrSums[col] < threshold[col]) {
        active[col] = false;
        converged[col] = true;
        nrActive -= 1;
        continue;
      }
      if (rz[col] <= 0.0 || !std::isfinite(rz[col]) || rzSums[col] <= 0.0 ||
          !std::isfinite(rzSums[col])) {
        active[col] = false;
        nrActive -= 1;
        continue;
      }
      beta[col] = rzSums[col] / rz[col];
      rz[col] = rzSums[col];
    }
    if (nrActive == 0) {
      break;
    }

    // finished columns have alpha = 0 from now on, so their search direction
    // is not used anymore
#ifdef OPENMP_FOUND
#pragma omp parallel for num_threads(nrOfThreads) schedule(static) if (n > 4096)
#endif
    for (Eigen::Index i = 0; i < n; ++i) {
      for (int col = 0; col < NumCols; ++col) {
        const Eigen::Index k = NumCols * i + col;
        pData[k] = invDiagonalData[i] * rData[k] + beta[col] * pData[k];
      }
    }
  }

  result.allConverged = converged.all();
  sol.template leftCols<NumCols>() = x;
  return result;
}

} // namespace pylimer_tools::utils
