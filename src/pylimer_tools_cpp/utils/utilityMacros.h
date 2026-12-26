#pragma once

#include <algorithm>
#include <cmath>
#include <concepts>
#include <stdexcept>
#include <string>
#include <type_traits>

// to string, without macro expansion
#define STRINGINFY(s) #s
// to string, with macro expansion
#define XSTRINGINFY(s) STRINGINFY(s)

// Raise exceptions under condition: similar to assert, but kept when compiling
// for any optimisation. These are macros such that the message is only
// assembled on failure, and to quote the failed condition.
#define THROW_IFN_(exceptionType, condition, conditionText, message)           \
  do {                                                                         \
    if (!(condition)) {                                                        \
      throw exceptionType(std::string(message) +                               \
                          std::string("\nFailed condition: " conditionText));  \
    }                                                                          \
  } while (0)

#define INVALIDINDEX_EXP_IFN(condition, message)                               \
  THROW_IFN_(std::out_of_range, condition, #condition, message)

#define INVALIDARG_EXP_IFN(condition, message)                                 \
  THROW_IFN_(std::invalid_argument, condition, #condition, message)

#define RUNTIME_EXP_IFN(condition, message)                                    \
  THROW_IFN_(std::runtime_error, condition, #condition, message)

#define RUNTIME_EXP(message) throw std::runtime_error(std::string(message))

#define SHOULD_NOT_REACH_HERE(message) RUNTIME_EXP(message)

// mathematical closeness
#define APPROX_EQUAL(value1, value2, eps)                                      \
  (::pylimer_tools::utils::approxEqual((value1), (value2), (eps)))

#define APPROX_REL_EQUAL(value1, value2, eps)                                  \
  (::pylimer_tools::utils::approxRelEqual((value1), (value2), (eps)))

#define APPROX_WITHIN(value1, lo, hi, eps)                                     \
  (::pylimer_tools::utils::approxWithin((value1), (lo), (hi), (eps)))

#define XOR(value1, value2) (!(value1) != !(value2))

namespace pylimer_tools::utils {

/**
 * @brief Whether two values differ by at most the absolute tolerance `eps`.
 */
constexpr bool
approxEqual(const double value1, const double value2, const double eps) noexcept
{
  return ((value1 + eps) >= value2) && ((value1 - eps) <= value2);
}

/**
 * @brief Whether two values differ by at most `eps` relative to the larger
 * magnitude of the two.
 */
inline bool
approxRelEqual(const double value1,
               const double value2,
               const double eps) noexcept
{
  // NOTE: The "<=" is needed (not "<") to account for 0.
  return std::abs(value1 - value2) <=
         (eps * std::max(std::abs(value1), std::abs(value2)));
}

/**
 * @brief Whether a value is in [lo, hi], widened by `eps` on both sides.
 */
constexpr bool
approxWithin(const double value,
             const double lo,
             const double hi,
             const double eps) noexcept
{
  return ((value + eps) >= lo) && ((value - eps) <= hi);
}

template<typename T>
constexpr T
square(const T& val) noexcept
{
  return val * val;
}

template<typename E>
struct EnableBitmaskOperators : std::false_type
{};

template<typename E>
concept BitmaskEnum = std::is_enum_v<E> && EnableBitmaskOperators<E>::value;

template<BitmaskEnum E>
constexpr E
operator~(const E a) noexcept
{
  using U = std::underlying_type_t<E>;
  return static_cast<E>(static_cast<U>(~static_cast<U>(a)));
}

template<BitmaskEnum E>
constexpr E
operator|(const E a, const E b) noexcept
{
  using U = std::underlying_type_t<E>;
  return static_cast<E>(static_cast<U>(a) | static_cast<U>(b));
}

template<BitmaskEnum E>
constexpr E
operator&(const E a, const E b) noexcept
{
  using U = std::underlying_type_t<E>;
  return static_cast<E>(static_cast<U>(a) & static_cast<U>(b));
}

template<BitmaskEnum E>
constexpr E
operator^(const E a, const E b) noexcept
{
  using U = std::underlying_type_t<E>;
  return static_cast<E>(static_cast<U>(a) ^ static_cast<U>(b));
}

template<BitmaskEnum E>
constexpr E&
operator|=(E& a, const E b) noexcept
{
  a = a | b;
  return a;
}

template<BitmaskEnum E>
constexpr E&
operator&=(E& a, const E b) noexcept
{
  a = a & b;
  return a;
}

template<BitmaskEnum E>
constexpr E&
operator^=(E& a, const E b) noexcept
{
  a = a ^ b;
  return a;
}

/**
 * @brief Test whether a given flag bit is set in a BitmaskEnum bitmask.
 *
 * @param flags Combined bitmask flags.
 * @param flag Single flag bit (or mask) to check.
 * @return true if any bit of @p flag is set in @p flags.
 */
template<BitmaskEnum E>
constexpr bool
hasFlag(const E flags, const E flag) noexcept
{
  using U = std::underlying_type_t<E>;
  return (static_cast<U>(flags) & static_cast<U>(flag)) != static_cast<U>(0);
}

} // namespace pylimer_tools::utils
