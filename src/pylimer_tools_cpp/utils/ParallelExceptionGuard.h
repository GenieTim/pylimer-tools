#pragma once

#include <atomic>
#include <exception>
#include <utility>

namespace pylimer_tools::utils {

class ParallelExceptionGuard
{
public:
  [[nodiscard]] bool hasException() const noexcept
  {
    return this->hasException_.load(std::memory_order_relaxed);
  }

  void capture(std::exception_ptr ex) noexcept
  {
    if (ex && !this->hasException_.exchange(true, std::memory_order_acq_rel)) {
      this->exception_ = std::move(ex);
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
    if (this->exception_) {
      std::rethrow_exception(this->exception_);
    }
  }

private:
  std::atomic<bool> hasException_{ false };
  std::exception_ptr exception_{ nullptr };
};

} // namespace pylimer_tools::utils
