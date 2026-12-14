#pragma once

#include <concepts>
#include <iostream>
#include <type_traits>
#ifdef __cpp_lib_stacktrace
#include <stacktrace>
#endif

// to string, without macro expansion
#define STRINGINFY(s) #s
// to string, with macro expansion
#define XSTRINGINFY(s) STRINGINFY(s)

// raise exceptions under condition – similar to assert, but kept when compiling
// for any optimisation
#define INVALIDINDEX_EXP_IFN(condition, message)                               \
  if (!(condition)) {                                                          \
    std::cerr << "Incorrect Arguments: " << message << std::endl;              \
    throw std::out_of_range(std::string(message) +                             \
                            std::string("\nFailed condition: " #condition));   \
  }

#define INVALIDARG_EXP_IFN(condition, message)                                 \
  if (!(condition)) {                                                          \
    std::cerr << "Incorrect Arguments: " << message << std::endl;              \
    throw std::invalid_argument(                                               \
      std::string(message) + std::string("\nFailed condition: " #condition));  \
  }

#ifdef __cpp_lib_stacktrace
#define RUNTIME_EXP_IFN(condition, message)                                    \
  if (!(condition)) {                                                          \
    (void)("LCOV_EXCL_START");                                                 \
    std::cerr << "Runtime error: " << message << std::endl;                    \
    std::cerr << std::stacktrace::current() << std::endl;                      \
    throw std::runtime_error(std::string(message) +                            \
                             std::string("\nFailed condition: " #condition));  \
    (void)("LCOV_EXCL_STOP");                                                  \
  }
#else
#define RUNTIME_EXP_IFN(condition, message)                                    \
  if (!(condition)) {                                                          \
    (void)("LCOV_EXCL_START");                                                 \
    std::cerr << "A problem occurred: " << message << std::endl;               \
    throw std::runtime_error(std::string(message) +                            \
                             std::string("\nFailed condition: " #condition));  \
    (void)("LCOV_EXCL_STOP");                                                  \
  }
#endif
#define RUNTIME_EXP(message)                                                   \
  std::cerr << "A problem occurred: " << message << std::endl;                 \
  throw std::runtime_error(std::string(message));

#define SHOULD_NOT_REACH_HERE(message) RUNTIME_EXP(message)

// mathematical closeness
#define APPROX_EQUAL(value1, value2, eps)                                      \
  (((value1 + eps) >= value2) && ((value1 - eps) <= value2))

// NOTE: The "<=" is needed (not "<") to account for 0.
#define APPROX_REL_EQUAL(value1, value2, eps)                                  \
  (std::abs(value1 - value2) <=                                                \
   (eps * std::max(std::abs(value1), std::abs(value2))))

#define APPROX_WITHIN(value1, lo, hi, eps)                                     \
  (((value1 + eps) >= lo) && ((value1 - eps) <= hi))

#define XOR(value1, value2) !(value1) != !(value2)

namespace pylimer_tools::utils {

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
