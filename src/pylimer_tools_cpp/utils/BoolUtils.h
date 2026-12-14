#pragma once
#include <concepts>

template<typename T, typename... Rest>
  requires(std::equality_comparable_with<T, Rest> && ...)
constexpr bool
all_equal(const T& first, const Rest&... rest) noexcept
{
  return ((first == rest) && ...);
}
