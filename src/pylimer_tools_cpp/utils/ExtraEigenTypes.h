#pragma once

#include <Eigen/Dense>
#include <Eigen/SparseCore>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace Eigen {

typedef Array<long int, 3, 1> Array3li;
typedef Array<long int, Dynamic, 1> ArrayXli;
typedef Array<size_t, Dynamic, 1> ArrayXst;
typedef Array<bool, Dynamic, 1> ArrayXb;

/**
 * @brief Equality comparison between Eigen vector and std::vector
 *
 * @tparam Derived The derived Eigen type
 * @tparam T The scalar type of the std::vector
 * @param eigenVec The Eigen vector
 * @param stdVec The std::vector
 * @return true if vectors are equal
 * @return false otherwise
 */
template<typename Derived, typename T>
bool
operator==(const Eigen::DenseBase<Derived>& eigenVec,
           const std::vector<T>& stdVec)
{
  if (eigenVec.size() != static_cast<Eigen::Index>(stdVec.size())) {
    return false;
  }

  for (Eigen::Index i = 0; i < eigenVec.size(); ++i) {
    if (eigenVec(i) != stdVec[static_cast<size_t>(i)]) {
      return false;
    }
  }

  return true;
}

template<typename Derived>
typename Derived::Scalar
median(const Eigen::DenseBase<Derived>& d)
{
  if (d.size() == 0) {
    throw std::invalid_argument(
      "Cannot compute median of empty Eigen expression.");
  }
  typename Derived::PlainObject copy = d.eval();
  auto r = copy.reshaped();
  const Eigen::Index n = r.size();
  const Eigen::Index mid = n / 2;
  std::nth_element(r.begin(), r.begin() + mid, r.end());
  if (n % 2 != 0) {
    return r(mid);
  } else {
    typename decltype(r)::iterator max_it =
      std::max_element(r.begin(), r.begin() + mid);
    return (*max_it + r(mid)) * 0.5;
  }
}

static inline bool
isSelfAdjoint(const SparseMatrix<double>& mat, const double tol = 1e-9)
{
  if (mat.rows() != mat.cols())
    return false; // Must be square

  for (Eigen::Index k = 0; k < mat.outerSize(); ++k) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(mat, k); it; ++it) {
      const Eigen::Index row = it.row();
      const Eigen::Index col = it.col();
      const double value = it.value();

      // Check symmetry within tolerance
      if (std::abs(value - mat.coeff(col, row)) > tol) {
        return false;
      }
    }
  }
  return true;
}

}

#ifdef OPENMP_FOUND
#pragma omp declare reduction(+ : Eigen::VectorXd : omp_out =                  \
                                omp_out + omp_in)                              \
  initializer(omp_priv = Eigen::VectorXd::Zero(omp_orig.size()))
#pragma omp declare reduction(+ : Eigen::Matrix3d : omp_out =                  \
                                omp_out + omp_in)                              \
  initializer(omp_priv = Eigen::Matrix3d::Zero())
#endif
