#pragma once

#include <Eigen/Dense>
#include <Eigen/SparseCore>
#include <algorithm>
#include <cstddef>
#include <limits>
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
  const int* const outer = matrix.outerIndexPtr();
  const int* const inner = matrix.innerIndexPtr();
  const double* const values = matrix.valuePtr();
  Eigen::VectorXd invDiagonal = matrix.diagonal();
  invDiagonal =
    (invDiagonal.array() != 0.0).select(invDiagonal.cwiseInverse(), 1.0);

  const auto b = rhs.template leftCols<NumCols>();
  Block x = sol.template leftCols<NumCols>();
  Eigen::Array<bool, 1, NumCols> active;
  for (int col = 0; col < NumCols; ++col) {
    // formulated such that non-finite entries do not count as zero
    active[col] = !(b.col(col).array().abs() <= zeroRhsTolerance).all();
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
      for (int k = outer[i]; k < outer[i + 1]; ++k) {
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
    active[col] = active[col] && !(residualNormSq[col] < threshold[col]);
    nrActive += static_cast<int>(active[col]);
  }

  for (int iteration = 0; iteration < maxIterations && nrActive > 0;
       ++iteration) {
    const Row pq = multiply(p, q);
    result.iterations = static_cast<size_t>(iteration);
    Row alpha = Row::Zero();
    for (int col = 0; col < NumCols; ++col) {
      if (active[col]) {
        alpha[col] = rz[col] / pq[col];
      }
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
        nrActive -= 1;
        continue;
      }
      beta[col] = rzSums[col] / rz[col];
      rz[col] = rzSums[col];
    }
    if (nrActive > 0) {
      result.iterations += 1;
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

  result.allConverged = nrActive == 0;
  sol.template leftCols<NumCols>() = x;
  return result;
}

} // namespace pylimer_tools::utils
