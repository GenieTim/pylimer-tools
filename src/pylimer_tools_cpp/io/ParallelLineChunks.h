#pragma once

#ifdef OPENMP_FOUND

#include <atomic>
#include <cstddef>
#include <cstring>
#include <exception>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace pylimer_tools::utils {

/**
 * @brief Parse a line-oriented byte range [start, end) with OpenMP.
 *
 * The range is split into `maxThreads` newline-aligned chunks, which are
 * distributed over the team (that may be smaller than requested). Pass 1 counts
 * the data lines in each chunk (as defined by `nextLine`), a prefix sum then
 * yields the global row index of every chunk's first line, and pass 2 calls
 * `parseRow(rowIdx, lineView, errorMessage)` for every data line.
 * The first error reported by `parseRow` is thrown as `std::runtime_error`;
 * exceptions thrown by the callbacks are rethrown with their original type.
 *
 * @param nextLine `bool(const char*& cursor, const char* end, std::string_view&
 * out)`: advance to the next data line (skipping empty/comment lines).
 * @param parseRow `bool(size_t rowIdx, std::string_view line, std::string&
 * err)`: must be thread-safe w.r.t. distinct rowIdx.
 */
template<typename NextLineFn, typename ParseRowFn>
void
parseLinesInParallelChunks(const char* const start,
                           const char* const end,
                           const int maxThreads,
                           NextLineFn&& nextLine,
                           ParseRowFn&& parseRow)
{
  const size_t totalBytes = static_cast<size_t>(end - start);
  const size_t nChunks = static_cast<size_t>(maxThreads);

  std::vector<const char*> chunkBounds(nChunks + 1, end);
  chunkBounds[0] = start;
  for (size_t t = 1; t < nChunks; ++t) {
    const char* const approx = start + (totalBytes * t) / nChunks;
    if (approx <= chunkBounds[t - 1]) {
      chunkBounds[t] = chunkBounds[t - 1];
    } else if (approx >= end) {
      chunkBounds[t] = end;
    } else {
      const void* const nl =
        std::memchr(approx, '\n', static_cast<size_t>(end - approx));
      chunkBounds[t] =
        (nl == nullptr) ? end : (static_cast<const char*>(nl) + 1);
    }
  }

  std::vector<size_t> chunkCounts(nChunks, 0);
  std::vector<size_t> chunkOffsets(nChunks + 1, 0);
  std::atomic<bool> hasError{ false };
  std::exception_ptr firstError;
  const auto recordError = [&](const std::exception_ptr& error) {
    // only the thread that flips the flag writes firstError
    if (!hasError.exchange(true, std::memory_order_acq_rel)) {
      firstError = error;
    }
  };

#pragma omp parallel num_threads(maxThreads)
  {
#pragma omp for schedule(static, 1)
    for (size_t t = 0; t < nChunks; ++t) {
      try {
        size_t localCount = 0;
        const char* scan = chunkBounds[t];
        std::string_view line;
        while (nextLine(scan, chunkBounds[t + 1], line)) {
          ++localCount;
        }
        chunkCounts[t] = localCount;
      } catch (...) {
        recordError(std::current_exception());
      }
    }

#pragma omp single
    {
      for (size_t t = 0; t < nChunks; ++t) {
        chunkOffsets[t + 1] = chunkOffsets[t] + chunkCounts[t];
      }
    }

#pragma omp for schedule(static, 1)
    for (size_t t = 0; t < nChunks; ++t) {
      try {
        size_t writeIdx = chunkOffsets[t];
        const char* parseCur = chunkBounds[t];
        std::string_view line;
        std::string localErr;
        while (!hasError.load(std::memory_order_relaxed) &&
               nextLine(parseCur, chunkBounds[t + 1], line)) {
          if (!parseRow(writeIdx, line, localErr)) {
            recordError(std::make_exception_ptr(std::runtime_error(localErr)));
            break;
          }
          ++writeIdx;
        }
      } catch (...) {
        recordError(std::current_exception());
      }
    }
  }

  if (firstError) {
    std::rethrow_exception(firstError);
  }
}

} // namespace pylimer_tools::utils

#endif
