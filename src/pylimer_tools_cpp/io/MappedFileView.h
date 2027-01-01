#pragma once

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <utility>
#include <vector>

#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#ifndef NOMINMAX
#define NOMINMAX
#endif
// wingdi.h defines macros such as ERROR
#ifndef NOGDI
#define NOGDI
#endif
#include <windows.h>
#elif (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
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
 * regular files, Windows `CreateFileMapping` / `MapViewOfFile` on Win32,
 * and transparently falls back to buffered `std::ifstream` reading on
 * Emscripten or when memory-mapping is unavailable/unsuitable.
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

    std::error_code ignoredError;
    if (std::filesystem::is_directory(filePath, ignoredError)) {
      throw std::runtime_error("Cannot open directory '" + filePath +
                               "' as a file.");
    }

#ifdef _WIN32
    // the same path conversion as used by std::ifstream below
    const HANDLE file =
      ::CreateFileA(filePath.c_str(),
                    GENERIC_READ,
                    FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE,
                    nullptr,
                    OPEN_EXISTING,
                    FILE_ATTRIBUTE_NORMAL,
                    nullptr);
    if (file != INVALID_HANDLE_VALUE) {
      LARGE_INTEGER fileSize{};
      const bool hasSize = ::GetFileSizeEx(file, &fileSize) != 0;
      if (hasSize && fileSize.QuadPart > 0) {
        const HANDLE mapping =
          ::CreateFileMappingA(file, nullptr, PAGE_READONLY, 0, 0, nullptr);
        if (mapping != nullptr) {
          const void* const ptr =
            ::MapViewOfFile(mapping, FILE_MAP_READ, 0, 0, 0);
          // the view keeps the mapping and the file alive by itself
          ::CloseHandle(mapping);
          if (ptr != nullptr) {
            ::CloseHandle(file);
            this->dataPtr = static_cast<const char*>(ptr);
            this->dataSize = static_cast<size_t>(fileSize.QuadPart);
            this->mapped = true;
            return;
          }
        }
      }
      ::CloseHandle(file);
      if (hasSize && fileSize.QuadPart == 0) {
        // empty files cannot be mapped
        return;
      }
    }
#elif (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
    const int fd = ::open(filePath.c_str(), O_RDONLY);
    if (fd >= 0) {
      struct stat st{};
      if (::fstat(fd, &st) == 0) {
        if (S_ISREG(st.st_mode)) {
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
        if (in.bad()) {
          throw std::runtime_error("I/O error while reading '" + filePath +
                                   "'.");
        }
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
      if (in.bad()) {
        throw std::runtime_error("I/O error while reading '" + filePath + "'.");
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
#ifdef _WIN32
    if (this->mapped && this->dataPtr != nullptr) {
      ::UnmapViewOfFile(this->dataPtr);
    }
#elif (defined(__unix__) || defined(__APPLE__)) && !defined(__EMSCRIPTEN__)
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
