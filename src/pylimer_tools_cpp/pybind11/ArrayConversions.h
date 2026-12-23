#pragma once

#include <Eigen/Dense>
#include <cstdint>
#include <pybind11/eigen.h>
#include <pybind11/pybind11.h>
#include <vector>

namespace pylimer_tools::bindings {

/** Convert a vector to a one-dimensional NumPy array */
template<typename Scalar, typename Source>
[[nodiscard]] inline Eigen::Matrix<Scalar, Eigen::Dynamic, 1>
toArray(const std::vector<Source>& values)
{
  return Eigen::Map<const Eigen::Matrix<Source, Eigen::Dynamic, 1>>(
           values.data(), static_cast<Eigen::Index>(values.size()))
    .template cast<Scalar>();
}

[[nodiscard]] inline Eigen::VectorXd
toDoubleArray(const std::vector<double>& values)
{
  return toArray<double>(values);
}

template<typename Source>
[[nodiscard]] inline pybind11::object
toIntArray(const std::vector<Source>& values)
{
  return pybind11::cast(toArray<int64_t>(values));
}

} // namespace pylimer_tools::bindings
