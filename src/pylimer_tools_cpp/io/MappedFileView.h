#pragma once

#include <cstddef>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#if (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#endif

namespace pylimer_tools::utils {

/**
 * @brief RAII read-only view over a file's contents.
 *
 * Uses POSIX `mmap` with `MADV_SEQUENTIAL` on Unix/macOS (non-Emscripten)
 * regular files, and transparently falls back to buffered `std::ifstream`
 * reading on Windows, Emscripten, or when `mmap` is unavailable/unsuitable.
 */
class MappedFileView
{
public:
  MappedFileView() = default;

  explicit MappedFileView(const std::string& filePath) { this->open(filePath); }

  ~MappedFileView() { this->close(); }

  MappedFileView(const MappedFileView&) = delete;
  MappedFileView& operator=(const MappedFileView&) = delete;

  MappedFileView(MappedFileView&& other) noexcept
    : dataPtr(other.dataPtr)
    , dataSize(other.dataSize)
    , mapped(other.mapped)
    , fallbackBuffer(std::move(other.fallbackBuffer))
  {
    if (!this->mapped && !this->fallbackBuffer.empty()) {
      this->dataPtr = this->fallbackBuffer.data();
    }
    other.dataPtr = nullptr;
    other.dataSize = 0;
    other.mapped = false;
  }

  MappedFileView& operator=(MappedFileView&& other) noexcept
  {
    if (this != &other) {
      this->close();
      this->dataPtr = other.dataPtr;
      this->dataSize = other.dataSize;
      this->mapped = other.mapped;
      this->fallbackBuffer = std::move(other.fallbackBuffer);
      if (!this->mapped && !this->fallbackBuffer.empty()) {
        this->dataPtr = this->fallbackBuffer.data();
      }
      other.dataPtr = nullptr;
      other.dataSize = 0;
      other.mapped = false;
    }
    return *this;
  }

  void open(const std::string& filePath)
  {
    this->close();

#if (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
    const int fd = ::open(filePath.c_str(), O_RDONLY);
    if (fd >= 0) {
      struct stat st{};
      if (::fstat(fd, &st) == 0 && S_ISREG(st.st_mode)) {
        if (st.st_size <= 0) {
          ::close(fd);
          this->dataPtr = nullptr;
          this->dataSize = 0;
          this->mapped = false;
          return;
        }
        const size_t fileSize = static_cast<size_t>(st.st_size);
        void* const ptr =
          ::mmap(nullptr, fileSize, PROT_READ, MAP_PRIVATE, fd, 0);
        ::close(fd);
        if (ptr != MAP_FAILED) {
#ifdef MADV_SEQUENTIAL
          ::madvise(ptr, fileSize, MADV_SEQUENTIAL);
#endif
          this->dataPtr = static_cast<const char*>(ptr);
          this->dataSize = fileSize;
          this->mapped = true;
          return;
        }
      } else {
        ::close(fd);
      }
    }
#endif

    std::ifstream in(filePath, std::ios::binary | std::ios::ate);
    if (!in.is_open()) {
      throw std::invalid_argument("File to read ('" + filePath +
                                  "'): failed to open.");
    }

    const std::streampos endPos = in.tellg();
    if (endPos > 0) {
      const size_t fileSize = static_cast<size_t>(endPos);
      this->fallbackBuffer.resize(fileSize);
      in.seekg(0, std::ios::beg);
      if (!in.read(this->fallbackBuffer.data(),
                   static_cast<std::streamsize>(fileSize))) {
        const std::streamsize actuallyRead = in.gcount();
        this->fallbackBuffer.resize(
          actuallyRead > 0 ? static_cast<size_t>(actuallyRead) : 0);
      }
    } else {
      in.clear();
      in.seekg(0, std::ios::beg);
      constexpr size_t chunkSize = 65536;
      std::vector<char> chunk(chunkSize);
      while (in) {
        in.read(chunk.data(), static_cast<std::streamsize>(chunkSize));
        const std::streamsize bytesRead = in.gcount();
        if (bytesRead <= 0) {
          break;
        }
        this->fallbackBuffer.insert(this->fallbackBuffer.end(),
                                    chunk.data(),
                                    chunk.data() +
                                      static_cast<size_t>(bytesRead));
      }
    }

    if (this->fallbackBuffer.empty()) {
      this->dataPtr = nullptr;
      this->dataSize = 0;
      this->mapped = false;
    } else {
      this->dataPtr = this->fallbackBuffer.data();
      this->dataSize = this->fallbackBuffer.size();
      this->mapped = false;
    }
  }

  void close() noexcept
  {
#if (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
    if (this->mapped && this->dataPtr != nullptr) {
      ::munmap(const_cast<char*>(this->dataPtr), this->dataSize);
    }
#endif
    this->fallbackBuffer.clear();
    this->fallbackBuffer.shrink_to_fit();
    this->dataPtr = nullptr;
    this->dataSize = 0;
    this->mapped = false;
  }

  [[nodiscard]] std::string_view view() const noexcept
  {
    return (this->dataPtr != nullptr && this->dataSize > 0)
             ? std::string_view(this->dataPtr, this->dataSize)
             : std::string_view();
  }

  [[nodiscard]] const char* data() const noexcept { return this->dataPtr; }

  [[nodiscard]] size_t size() const noexcept { return this->dataSize; }

  [[nodiscard]] bool isMapped() const noexcept { return this->mapped; }

private:
  const char* dataPtr = nullptr;
  size_t dataSize = 0;
  bool mapped = false;
  std::vector<char> fallbackBuffer{};
};

} // namespace pylimer_tools::utils
