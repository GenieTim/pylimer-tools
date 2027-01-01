#pragma once

#include <pybind11/pybind11.h>
#include <string>

namespace pylimer_tools::bindings {

/**
 * @brief How the value of a bound enum is written in Python, e.g.
 * `ExitReason.MAX_STEPS`.
 *
 * Unlike `str()`, this is the same for members of `enum.Enum` and
 * `enum.IntEnum`.
 */
template<typename EnumType>
[[nodiscard]] std::string
enumRepr(const EnumType value)
{
  const pybind11::object member = pybind11::cast(value);
  return pybind11::str("{}.{}")
    .format(pybind11::type::of(member).attr("__name__"), member.attr("name"))
    .template cast<std::string>();
}

} // namespace pylimer_tools::bindings
