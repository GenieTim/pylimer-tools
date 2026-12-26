#pragma once

#include <atomic>
#include <exception>
#include <utility>

namespace pylimer_tools::utils {

/**
 * @brief Keeps the first exception thrown by any thread, to rethrow it later,
 * e.g. after an OpenMP region.
 */
class ParallelExceptionGuard
{
public:
  /**
   * @brief Whether an exception is available to rethrowIfException().
   */
  [[nodiscard]] bool hasException() const noexcept
  {
    return this->state_.load(std::memory_order_acquire) == State::CAPTURED;
  }

  void capture(std::exception_ptr ex) noexcept
  {
    State expected = State::EMPTY;
    if (ex && this->state_.compare_exchange_strong(
                expected, State::CAPTURING, std::memory_order_relaxed)) {
      this->exception_ = std::move(ex);
      // publishes exception_ to the threads that observe CAPTURED
      this->state_.store(State::CAPTURED, std::memory_order_release);
    }
  }

  void captureCurrent() noexcept { this->capture(std::current_exception()); }

  template<typename Fn>
  void run(Fn&& fn) noexcept
  {
    if (this->hasException()) {
      return;
    }
    try {
      std::forward<Fn>(fn)();
    } catch (...) {
      this->captureCurrent();
    }
  }

  void rethrowIfException() const
  {
    if (this->hasException()) {
      std::rethrow_exception(this->exception_);
    }
  }

private:
  enum class State
  {
    EMPTY,
    CAPTURING,
    CAPTURED
  };

  std::atomic<State> state_{ State::EMPTY };
  std::exception_ptr exception_{ nullptr };
};

} // namespace pylimer_tools::utils
