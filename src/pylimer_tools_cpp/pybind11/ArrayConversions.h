#pragma once

#include "../entities/EntityTypes.h"

#include <concepts>
#include <cstdint>
#include <memory>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/typing.h>
#include <utility>
#include <vector>

namespace pylimer_tools::bindings {

using IntArray = pybind11::array_t<int64_t>;
using IntArrayDict = pybind11::typing::Dict<pybind11::str, IntArray>;

/** Hand a vector's memory over to a one-dimensional NumPy array */
template<typename Scalar>
[[nodiscard]] inline pybind11::array_t<Scalar>
toArray(std::vector<Scalar>&& values)
{
  auto owned = std::make_unique<std::vector<Scalar>>(std::move(values));
  const pybind11::ssize_t size = static_cast<pybind11::ssize_t>(owned->size());
  const Scalar* const data = owned->data();
  const pybind11::capsule owner(owned.get(), [](void* pointer) {
    delete static_cast<std::vector<Scalar>*>(pointer);
  });
  (void)owned.release();
  return pybind11::array_t<Scalar>(size, data, owner);
}

/** Convert integers to int64; without a copy if they already are */
template<std::integral Source>
[[nodiscard]] inline IntArray
toIntArray(std::vector<Source>&& values)
{
  if constexpr (std::same_as<Source, int64_t>) {
    return toArray(std::move(values));
  } else {
    return toArray(std::vector<int64_t>(values.begin(), values.end()));
  }
}

[[nodiscard]] inline IntArrayDict
edgeListToDict(entities::EdgeList&& edges)
{
  IntArrayDict result;
  result["edge_from"] = toIntArray(std::move(edges.from));
  result["edge_to"] = toIntArray(std::move(edges.to));
  result["edge_type"] = toIntArray(std::move(edges.type));
  return result;
}

[[nodiscard]] inline IntArrayDict
bondListToDict(entities::BondList&& bonds)
{
  IntArrayDict result;
  result["bond_from"] = toIntArray(std::move(bonds.from));
  result["bond_to"] = toIntArray(std::move(bonds.to));
  result["bond_type"] = toIntArray(std::move(bonds.type));
  return result;
}

} // namespace pylimer_tools::bindings
