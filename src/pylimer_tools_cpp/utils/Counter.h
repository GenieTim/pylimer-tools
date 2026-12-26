#pragma once

#include <cstddef>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace pylimer_tools {
namespace utils {
  class IndexCounter
  {
  private:
    std::vector<int> counts = {};

  public:
    explicit IndexCounter(const int size = 0)
    {
      if (size > 0) {
        this->counts.resize(static_cast<size_t>(size), 0);
      }
    }

    void increment(const int index)
    {
      if (index < 0) {
        throw std::out_of_range("Cannot count the negative index " +
                                std::to_string(index) + ".");
      }
      const size_t idx = static_cast<size_t>(index);
      if (idx >= this->counts.size()) {
        this->counts.resize(idx + 1, 0);
      }

      this->counts[idx] += 1;
    }

    std::unordered_map<int, int> asMap() const
    {
      std::unordered_map<int, int> result;
      for (size_t i = 0; i < this->counts.size(); ++i) {
        if (this->counts[i] > 0) {
          result[static_cast<int>(i)] = this->counts[i];
        }
      }
      return result;
    }
  };

  template<class T>
  class Counter
  {
  private:
    std::unordered_map<T, int> counts = {};

  public:
    explicit Counter(const int size = 0)
    {
      if (size > 0) {
        this->counts.reserve(static_cast<size_t>(size));
      }
    }

    void increment(const T& value) { this->counts[value] += 1; }

    std::unordered_map<T, int> asMap() const { return this->counts; }
  };
}
}
