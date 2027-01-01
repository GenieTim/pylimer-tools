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
  return std::ranges::equal(eigenVec, stdVec);
}

} // namespace Eigen

#ifdef OPENMP_FOUND
#pragma omp declare reduction(+ : Eigen::VectorXd : omp_out =                  \
                                omp_out + omp_in)                              \
  initializer(omp_priv = Eigen::VectorXd::Zero(omp_orig.size()))
#pragma omp declare reduction(+ : Eigen::Matrix3d : omp_out =                  \
                                omp_out + omp_in)                              \
  initializer(omp_priv = Eigen::Matrix3d::Zero())
#endif
