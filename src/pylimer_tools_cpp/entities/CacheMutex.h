#pragma once

#include <mutex>

namespace pylimer_tools::entities {

/**
 * @brief A mutex to guard the caches of an otherwise copyable object.
 *
 * Every object has its own mutex: copying or moving an object constructs a new
 * one, and assignment keeps the existing one. Neither locks anything.
 */
class CacheMutex : public std::mutex
{
public:
  CacheMutex() = default;
  ~CacheMutex() = default;
  CacheMutex(const CacheMutex& /*other*/) noexcept
    : std::mutex()
  {
  }
  CacheMutex& operator=(const CacheMutex& /*other*/) noexcept { return *this; }
};

} // namespace pylimer_tools::entities
