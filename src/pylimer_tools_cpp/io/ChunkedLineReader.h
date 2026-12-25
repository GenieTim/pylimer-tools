#pragma once

#include "CompressedStream.h"
#include "ParallelLineChunks.h"
#include <algorithm>
#include <cstddef>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::utils {

/**
 * @brief Reads lines from a (compressed) stream in large chunks, optionally
 * limited to a range of bytes from the current position of the stream.
 *
 * The buffer is passed by the caller, so that it can be reused.
 */
class ChunkedLineReader
{
public:
  static constexpr size_t CHUNK_SIZE = 16 * 1024 * 1024;

  ChunkedLineReader(CompressedInputStream& source,
                    std::vector<char>& buffer,
                    const size_t maxBytes = std::numeric_limits<size_t>::max())
    : stream(source)
    , buf(buffer)
    , remaining(maxBytes)
  {
    if (this->buf.size() < CHUNK_SIZE) {
      this->buf.resize(CHUNK_SIZE);
    }
    this->refill();
  }

  /**
   * @brief Return @p line again from the next call of nextRawLine().
   */
  void pushBackLine(const std::string_view line)
  {
    this->pushedBackLine.assign(line.data(), line.size());
    this->hasPushedBack = true;
  }

  /**
   * @brief Read the next line, without its newline character. The view is valid
   * until the next call of any method.
   */
  bool nextRawLine(std::string_view& lineOut)
  {
    if (this->hasPushedBack) {
      this->hasPushedBack = false;
      this->lastLine.swap(this->pushedBackLine);
      lineOut = this->lastLine;
      return true;
    }

    // only used for lines longer than the buffer
    this->lastLine.clear();
    while (true) {
      const char* const cur = this->buf.data() + this->pos;
      const size_t avail = this->filled - this->pos;
      const void* const nl =
        avail > 0 ? std::memchr(cur, '\n', avail) : nullptr;
      if (nl != nullptr || this->eof) {
        const size_t lineLen =
          nl != nullptr
            ? static_cast<size_t>(static_cast<const char*>(nl) - cur)
            : avail;
        this->pos += lineLen + (nl != nullptr ? 1 : 0);
        if (this->lastLine.empty()) {
          lineOut = std::string_view(cur, lineLen);
        } else {
          this->lastLine.append(cur, lineLen);
          lineOut = this->lastLine;
        }
        return nl != nullptr || !lineOut.empty();
      }
      if (this->pos == 0) {
        this->lastLine.append(cur, avail);
        this->pos = this->filled;
      }
      this->refill();
    }
  }

  /**
   * @brief Parse up to @p count non-empty lines, in parallel if there are
   * enough of them.
   *
   * @param nextLine `bool(const char*& cursor, const char* end,
   * std::string_view& line)`, extracts the next non-empty, cleaned line
   * @param parseRow `bool(size_t rowIdx, std::string_view line, std::string&
   * errMsg)`
   * @return the number of parsed lines; less than @p count at the end of the
   * stream
   */
  template<typename NextLineFn, typename RowParserFn>
  size_t parseRows(const size_t count,
                   const size_t parallelThreshold,
                   NextLineFn&& nextLine,
                   RowParserFn&& parseRow)
  {
    size_t rowsRead = 0;
    std::string_view line;
    std::string errMsg;
    while (rowsRead < count) {
      if (this->pos >= this->filled) {
        if (this->eof) {
          break;
        }
        this->refill();
        continue;
      }

      // restrict the batch to the complete lines in the buffer
      const char* const sliceStart = this->buf.data() + this->pos;
      const char* sliceEnd = this->buf.data() + this->filled;
      if (!this->eof) {
        while (sliceEnd > sliceStart && *(sliceEnd - 1) != '\n') {
          --sliceEnd;
        }
        if (sliceEnd == sliceStart) {
          if (this->pos > 0) {
            this->refill();
            continue;
          }
          // a single line exceeds the buffer
          std::string_view rawLine;
          if (this->nextRawLine(rawLine)) {
            const char* rawCursor = rawLine.data();
            if (nextLine(rawCursor, rawCursor + rawLine.size(), line)) {
              if (!parseRow(rowsRead, line, errMsg)) {
                throw std::runtime_error(errMsg);
              }
              ++rowsRead;
            }
          }
          continue;
        }
      }

      const char* scan = sliceStart;
      const char* batchStart = nullptr;
      const char* batchEnd = sliceEnd;
      size_t batchCount = 0;
      while (batchCount < count - rowsRead && nextLine(scan, sliceEnd, line)) {
        if (batchCount == 0) {
          batchStart = line.data();
        }
        batchEnd = scan;
        ++batchCount;
      }
      this->pos = static_cast<size_t>((batchCount == 0 ? sliceEnd : batchEnd) -
                                      this->buf.data());
      if (batchCount == 0) {
        continue;
      }

#ifdef OPENMP_FOUND
      const int maxThreads = omp_in_parallel() ? 1 : omp_get_max_threads();
      if (batchCount >= parallelThreshold && maxThreads > 1) {
        parseLinesInParallelChunks(
          batchStart,
          batchEnd,
          maxThreads,
          nextLine,
          [&parseRow, rowsRead](const size_t idx,
                                const std::string_view row,
                                std::string& err) -> bool {
            return parseRow(rowsRead + idx, row, err);
          });
      } else
#endif
      {
        const char* cursor = batchStart;
        for (size_t idx = 0; idx < batchCount; ++idx) {
          static_cast<void>(nextLine(cursor, batchEnd, line));
          if (!parseRow(rowsRead + idx, line, errMsg)) {
            throw std::runtime_error(errMsg);
          }
        }
      }
      rowsRead += batchCount;
    }
    return rowsRead;
  }

private:
  /**
   * @brief Move the unread bytes to the front and fill the rest of the buffer.
   */
  void refill()
  {
    const size_t unread = this->filled - this->pos;
    if (this->pos > 0 && unread > 0) {
      std::memmove(this->buf.data(), this->buf.data() + this->pos, unread);
    }
    this->pos = 0;
    this->filled = unread;
    while (this->filled < this->buf.size() && !this->eof) {
      const size_t nRead = this->stream.read(
        this->buf.data() + this->filled,
        std::min(this->buf.size() - this->filled, this->remaining));
      this->filled += nRead;
      this->remaining -= nRead;
      this->eof = (nRead == 0 || this->remaining == 0);
    }
  }

  CompressedInputStream& stream;
  std::vector<char>& buf;
  size_t remaining = 0;
  size_t pos = 0;
  size_t filled = 0;
  bool eof = false;
  bool hasPushedBack = false;
  std::string pushedBackLine{};
  std::string lastLine{};
};

} // namespace pylimer_tools::utils
