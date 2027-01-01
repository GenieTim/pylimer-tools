#pragma once

#include "../entities/EntityTypes.h"

#include <Eigen/Core>
#include <concepts>
#include <cstdint>
#include <limits>
#include <memory>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/typing.h>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace pylimer_tools::bindings {

using IntArray = pybind11::array_t<int64_t>;
using IntArrayDict = pybind11::typing::Dict<pybind11::str, pybind11::array>;

template<std::integral Source>
using NativeIntArrayType = std::conditional_t<
  std::same_as<Source, int64_t> || std::same_as<Source, int32_t> ||
    std::same_as<Source, uint32_t> || std::same_as<Source, long int>,
  pybind11::array_t<Source>,
  IntArray>;

/**
 * Hand a vector's memory over to a NumPy array of the given shape. The elements
 * can also be fixed-size vectors of the scalar.
 */
template<typename Element, typename Scalar = Element>
[[nodiscard]] inline pybind11::array_t<Scalar>
toArray(std::vector<Element>&& values, pybind11::array::ShapeContainer shape)
{
  static_assert(
    std::is_trivially_copyable_v<Element> ||
      (std::is_standard_layout_v<Element> &&
       std::is_same_v<Element, Eigen::Vector3d> &&
       std::is_same_v<Scalar, double>),
    "Element must be trivially copyable (or standard-layout Eigen::Vector3d "
    "of double) to expose as a NumPy array.");
  static_assert(sizeof(Element) % sizeof(Scalar) == 0,
                "Element size must be a multiple of Scalar size.");
  constexpr size_t scalarsPerElement = sizeof(Element) / sizeof(Scalar);
  if (values.size() > std::numeric_limits<size_t>::max() / scalarsPerElement) {
    throw std::invalid_argument("Array element count overflows size_t.");
  }
  const size_t expectedCount = values.size() * scalarsPerElement;
  size_t shapeCount = 1;
  for (const pybind11::ssize_t dim : *shape) {
    if (dim < 0) {
      throw std::invalid_argument(
        "Array shape dimensions must be non-negative.");
    }
    const size_t udim = static_cast<size_t>(dim);
    if (udim == 0) {
      shapeCount = 0;
    } else if (shapeCount > std::numeric_limits<size_t>::max() / udim) {
      throw std::invalid_argument("Array shape product overflows size_t.");
    } else {
      shapeCount *= udim;
    }
  }
  if (shapeCount != expectedCount) {
    throw std::invalid_argument("Array shape product (" +
                                std::to_string(shapeCount) +
                                ") does not match element count (" +
                                std::to_string(expectedCount) + ").");
  }
  auto owned = std::make_unique<std::vector<Element>>(std::move(values));
  const Scalar* const data = reinterpret_cast<const Scalar*>(owned->data());
  const pybind11::capsule owner(owned.get(), [](void* pointer) {
    delete static_cast<std::vector<Element>*>(pointer);
  });
  (void)owned.release();
  return pybind11::array_t<Scalar>(std::move(shape), data, owner);
}

/** Hand a vector's memory over to a one-dimensional NumPy array */
template<typename Scalar>
[[nodiscard]] inline pybind11::array_t<Scalar>
toArray(std::vector<Scalar>&& values)
{
  const pybind11::ssize_t size = static_cast<pybind11::ssize_t>(values.size());
  return toArray(std::move(values), { size });
}

/** Copy a vector into an owning one-dimensional NumPy array */
template<typename Scalar>
[[nodiscard]] inline pybind11::array_t<Scalar>
copyToArray(const std::vector<Scalar>& values)
{
  return toArray(std::vector<Scalar>(values));
}

/**
 * Forbid writing to an array that is a copy of an object's data, as changes
 * would be lost silently.
 */
template<typename Scalar>
[[nodiscard]] inline pybind11::array_t<Scalar>
makeReadOnly(pybind11::array_t<Scalar> values)
{
  values.attr("setflags")(pybind11::arg("write") = false);
  return values;
}

/** Any object NumPy can convert to an array */
class ArrayLike : public pybind11::object
{
public:
  PYBIND11_OBJECT_DEFAULT(ArrayLike, object, PyObject_Type)
};

/**
 * Convert a one-dimensional array-like to a vector.
 *
 * @throws pybind11::value_error if integers are expected, but a value is
 * fractional or out of range
 */
template<typename Scalar>
[[nodiscard]] inline std::vector<Scalar>
toVector(const ArrayLike& values, const char* const name)
{
  using Converted =
    pybind11::array_t<Scalar,
                      pybind11::array::c_style | pybind11::array::forcecast>;
  const pybind11::array original = pybind11::array::ensure(values);
  const Converted converted = Converted::ensure(original);
  if (!original || !converted) {
    throw pybind11::type_error(std::string("Cannot convert ") + name +
                               " to a numeric array.");
  }
  if (converted.ndim() != 1) {
    throw pybind11::value_error(std::string("Expected a 1D array for ") + name +
                                ".");
  }
  if constexpr (std::integral<Scalar>) {
    if (!pybind11::module_::import("numpy")
           .attr("array_equal")(original, converted)
           .template cast<bool>()) {
      throw pybind11::value_error(
        std::string(name) + " must only contain integers in the range of its " +
        "data type.");
    }
  }
  return std::vector<Scalar>(converted.data(),
                             converted.data() + converted.size());
}

/**
 * Bind an Eigen vector as a property that is a read-only copy.
 *
 * A view would dangle once the vector is resized, and writing to a writeable
 * copy would have no effect. Assign a whole array to change the vector.
 */
template<typename ClassType, typename FieldType, typename PyClass>
void
defEigenVectorProperty(PyClass& cls,
                       const char* const name,
                       FieldType ClassType::* const member,
                       const char* const doc = "")
{
  using Scalar = typename FieldType::Scalar;
  cls.def_property(
    name,
    [member](const ClassType& self) -> pybind11::array_t<Scalar> {
      const FieldType& values = self.*member;
      return makeReadOnly(
        pybind11::array_t<Scalar>(values.size(), values.data()));
    },
    [member](ClassType& self, const FieldType& values) {
      self.*member = values;
    },
    doc);
}

/**
 * Convert integers to a NumPy array; zero-copy with native dtype for int64_t,
 * int32_t, uint32_t, and long int.
 */
template<std::integral Source>
[[nodiscard]] inline NativeIntArrayType<Source>
toIntArray(std::vector<Source>&& values)
{
  if constexpr (std::same_as<Source, int64_t> ||
                std::same_as<Source, int32_t> ||
                std::same_as<Source, uint32_t> ||
                std::same_as<Source, long int>) {
    return toArray<Source>(std::move(values));
  } else {
    return toArray<int64_t>(std::vector<int64_t>(values.begin(), values.end()));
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

namespace pybind11::detail {
template<>
struct handle_type_name<pylimer_tools::bindings::ArrayLike>
{
  static constexpr auto name = const_name("numpy.typing.ArrayLike");
};
} // namespace pybind11::detail
