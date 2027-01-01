#include "CompressedStream.h"
#include "../utils/StringUtils.h"

#include <algorithm>
#include <cstdio>
#include <cstring>
#include <exception>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef PYLIMER_HAS_ZLIB
#include <zlib.h>
#endif

#ifdef PYLIMER_HAS_ZSTD
#include <zstd.h>
#endif

namespace pylimer_tools::utils {

namespace {
  constexpr size_t IO_CHUNK_SIZE = 256 * 1024;

  void writeAllToFile(std::FILE* const file,
                      const char* const data,
                      const size_t len,
                      const std::string& filePath)
  {
    if (len == 0) {
      return;
    }
    const size_t written = std::fwrite(data, 1, len, file);
    if (written != len || std::ferror(file) != 0) {
      throw std::runtime_error("Failed to write compressed output to '" +
                               filePath + "'.");
    }
  }
} // namespace

CompressionFormat
detectCompressionFromMagic(const unsigned char* const bytes,
                           const size_t len) noexcept
{
  if (bytes == nullptr) {
    return CompressionFormat::NONE;
  }
  // GZIP magic: 1F 8B
  if (len >= 2 && bytes[0] == 0x1F && bytes[1] == 0x8B) {
    return CompressionFormat::GZIP;
  }
  // ZSTD frame magic: 28 B5 2F FD, or skippable frame: (50..5F) 2A 4D 18
  if (len >= 4 && ((bytes[0] == 0x28 && bytes[1] == 0xB5 && bytes[2] == 0x2F &&
                    bytes[3] == 0xFD) ||
                   ((bytes[0] & 0xF0) == 0x50 && bytes[1] == 0x2A &&
                    bytes[2] == 0x4D && bytes[3] == 0x18))) {
    return CompressionFormat::ZSTD;
  }
  return CompressionFormat::NONE;
}

CompressionFormat
detectCompressionFromPath(const std::string& filePath) noexcept
{
  const std::string_view pathView(filePath);
  if (endsWithCaseInsensitive(pathView, ".gz") ||
      endsWithCaseInsensitive(pathView, ".gzip")) {
    return CompressionFormat::GZIP;
  }
  if (endsWithCaseInsensitive(pathView, ".zst") ||
      endsWithCaseInsensitive(pathView, ".zstd")) {
    return CompressionFormat::ZSTD;
  }
  return CompressionFormat::NONE;
}

CompressionFormat
detectCompressionForReading(const std::string& filePath)
{
  std::ifstream in(filePath, std::ios::binary);
  if (!in.is_open()) {
    throw std::invalid_argument("File to read (" + filePath +
                                ") cannot be opened.");
  }
  unsigned char header[4] = { 0, 0, 0, 0 };
  in.read(reinterpret_cast<char*>(header), sizeof(header));
  const std::streamsize nRead = in.gcount();
  if (nRead > 0) {
    const CompressionFormat fromMagic =
      detectCompressionFromMagic(header, static_cast<size_t>(nRead));
    if (fromMagic != CompressionFormat::NONE) {
      return fromMagic;
    }
  }
  return detectCompressionFromPath(filePath);
}

CompressionFormat
resolveOutputCompression(const std::string& filePath,
                         const CompressionFormat requested) noexcept
{
  if (requested == CompressionFormat::AUTO) {
    return detectCompressionFromPath(filePath);
  }
  return requested;
}

std::string
stripCompressionExtension(const std::string& filePath)
{
  const std::string_view pathView(filePath);
  if (endsWithCaseInsensitive(pathView, ".gzip")) {
    return filePath.substr(0, filePath.size() - 5);
  }
  if (endsWithCaseInsensitive(pathView, ".gz")) {
    return filePath.substr(0, filePath.size() - 3);
  }
  if (endsWithCaseInsensitive(pathView, ".zstd")) {
    return filePath.substr(0, filePath.size() - 5);
  }
  if (endsWithCaseInsensitive(pathView, ".zst")) {
    return filePath.substr(0, filePath.size() - 4);
  }
  return filePath;
}

// ============================================================================
// CompressedInputStream
// ============================================================================

struct CompressedInputStream::Impl
{
  std::string filePath;
  CompressionFormat format = CompressionFormat::NONE;
  std::FILE* file = nullptr;
  bool fileEof = false;
  bool streamEnded = false;
  size_t decompressedOffset = 0;
  std::vector<unsigned char> inBuf;
  size_t inPos = 0;
  size_t inLen = 0;
  std::vector<char> skipScratch;

#ifdef PYLIMER_HAS_ZLIB
  z_stream zStream{};
  bool zInitialized = false;
  bool zMemberStarted = false;
  bool zMemberCompleted = false;
#endif

#ifdef PYLIMER_HAS_ZSTD
  ZSTD_DCtx* zstdCtx = nullptr;
  size_t zstdLastRet = 0;
#endif

  ~Impl()
  {
#ifdef PYLIMER_HAS_ZLIB
    if (this->zInitialized) {
      inflateEnd(&this->zStream);
      this->zInitialized = false;
    }
#endif
#ifdef PYLIMER_HAS_ZSTD
    if (this->zstdCtx != nullptr) {
      ZSTD_freeDCtx(this->zstdCtx);
      this->zstdCtx = nullptr;
    }
#endif
    if (this->file != nullptr) {
      std::fclose(this->file);
      this->file = nullptr;
    }
  }

  size_t readRawFromFile(unsigned char* const dst, const size_t maxBytes)
  {
    const size_t n = std::fread(dst, 1, maxBytes, this->file);
    if (std::ferror(this->file) != 0) {
      throw std::runtime_error("I/O error while reading '" + this->filePath +
                               "'.");
    }
    if (n == 0 || std::feof(this->file) != 0) {
      this->fileEof = true;
    }
    return n;
  }
};

CompressedInputStream::CompressedInputStream(const std::string& filePath,
                                             const CompressionFormat format)
  : impl(std::make_unique<Impl>())
{
  this->impl->filePath = filePath;
  const CompressionFormat resolved = (format == CompressionFormat::AUTO)
                                       ? detectCompressionForReading(filePath)
                                       : format;
  this->impl->format = resolved;

  if (resolved == CompressionFormat::GZIP) {
#ifndef PYLIMER_HAS_ZLIB
    throw std::runtime_error(
      "Cannot read gzip file '" + filePath +
      "': pylimer-tools was built without zlib support.");
#endif
  } else if (resolved == CompressionFormat::ZSTD) {
#ifndef PYLIMER_HAS_ZSTD
    throw std::runtime_error(
      "Cannot read zstd file '" + filePath +
      "': pylimer-tools was built without libzstd support.");
#endif
  } else if (resolved != CompressionFormat::NONE) {
    throw std::invalid_argument("Unsupported compression format for reading.");
  }

  this->impl->file = std::fopen(filePath.c_str(), "rb");
  if (this->impl->file == nullptr) {
    throw std::invalid_argument("File to read (" + filePath +
                                ") cannot be opened.");
  }

  if (resolved == CompressionFormat::GZIP) {
#ifdef PYLIMER_HAS_ZLIB
    this->impl->inBuf.resize(IO_CHUNK_SIZE);
    this->impl->zStream.zalloc = Z_NULL;
    this->impl->zStream.zfree = Z_NULL;
    this->impl->zStream.opaque = Z_NULL;
    this->impl->zStream.avail_in = 0;
    this->impl->zStream.next_in = Z_NULL;
    const int ret = inflateInit2(&this->impl->zStream, 15 + 16);
    if (ret != Z_OK) {
      throw std::runtime_error("Failed to initialize zlib inflater for '" +
                               filePath + "' (error " + std::to_string(ret) +
                               ").");
    }
    this->impl->zInitialized = true;
    this->impl->zMemberStarted = false;
#endif
  } else if (resolved == CompressionFormat::ZSTD) {
#ifdef PYLIMER_HAS_ZSTD
    this->impl->inBuf.resize(
      std::max<size_t>(IO_CHUNK_SIZE, ZSTD_DStreamInSize()));
    this->impl->zstdCtx = ZSTD_createDCtx();
    if (this->impl->zstdCtx == nullptr) {
      throw std::runtime_error("Failed to allocate zstd decompression context "
                               "for '" +
                               filePath + "'.");
    }
    this->impl->zstdLastRet = 0;
#endif
  }
}

CompressedInputStream::~CompressedInputStream() = default;

CompressedInputStream::CompressedInputStream(CompressedInputStream&&) noexcept =
  default;

CompressedInputStream&
CompressedInputStream::operator=(CompressedInputStream&&) noexcept = default;

size_t
CompressedInputStream::read(char* const dst, const size_t maxBytes)
{
  if (maxBytes == 0 || this->impl->streamEnded) {
    return 0;
  }

  if (this->impl->format == CompressionFormat::NONE) {
    const size_t n = this->impl->readRawFromFile(
      reinterpret_cast<unsigned char*>(dst), maxBytes);
    if (n == 0) {
      this->impl->streamEnded = true;
    }
    this->impl->decompressedOffset += n;
    return n;
  }

  size_t totalOut = 0;

  if (this->impl->format == CompressionFormat::GZIP) {
#ifdef PYLIMER_HAS_ZLIB
    while (totalOut < maxBytes && !this->impl->streamEnded) {
      if (this->impl->zStream.avail_in == 0 && !this->impl->fileEof) {
        const size_t n = this->impl->readRawFromFile(this->impl->inBuf.data(),
                                                     this->impl->inBuf.size());
        this->impl->zStream.next_in = this->impl->inBuf.data();
        this->impl->zStream.avail_in = static_cast<uInt>(n);
      }

      // like gzip, accept zero padding after a complete member
      if (this->impl->zMemberCompleted && !this->impl->zMemberStarted) {
        while (this->impl->zStream.avail_in > 0 &&
               *this->impl->zStream.next_in == 0) {
          this->impl->zStream.next_in += 1;
          this->impl->zStream.avail_in -= 1;
        }
        if (this->impl->zStream.avail_in == 0 && !this->impl->fileEof) {
          continue;
        }
      }

      if (this->impl->zStream.avail_in == 0 && this->impl->fileEof &&
          !this->impl->zMemberStarted) {
        this->impl->streamEnded = true;
        break;
      }

      const size_t chunkOut =
        std::min<size_t>(maxBytes - totalOut, std::numeric_limits<uInt>::max());
      this->impl->zStream.next_out = reinterpret_cast<Bytef*>(dst + totalOut);
      this->impl->zStream.avail_out = static_cast<uInt>(chunkOut);
      this->impl->zMemberStarted = true;

      const int ret = inflate(&this->impl->zStream, Z_NO_FLUSH);
      const size_t produced =
        chunkOut - static_cast<size_t>(this->impl->zStream.avail_out);
      totalOut += produced;

      if (ret == Z_STREAM_END) {
        this->impl->zMemberStarted = false;
        this->impl->zMemberCompleted = true;
        if (this->impl->zStream.avail_in == 0 && this->impl->fileEof) {
          this->impl->streamEnded = true;
          break;
        }
        const int resetRet = inflateReset(&this->impl->zStream);
        if (resetRet != Z_OK) {
          throw std::runtime_error(
            "Failed to reset zlib inflater for next member in '" +
            this->impl->filePath + "'.");
        }
        continue;
      }
      if (ret == Z_OK) {
        continue;
      }
      // no progress was possible. As there is space for output and the input
      // has been refilled above, this only happens at the end of the file
      if (ret == Z_BUF_ERROR) {
        throw std::runtime_error("Truncated gzip stream in '" +
                                 this->impl->filePath + "'.");
      }
      const std::string detail = (this->impl->zStream.msg != nullptr)
                                   ? std::string(this->impl->zStream.msg)
                                   : ("zlib error " + std::to_string(ret));
      throw std::runtime_error("Gzip decompression error in '" +
                               this->impl->filePath + "': " + detail);
    }
#endif
  } else if (this->impl->format == CompressionFormat::ZSTD) {
#ifdef PYLIMER_HAS_ZSTD
    while (totalOut < maxBytes && !this->impl->streamEnded) {
      if (this->impl->inPos >= this->impl->inLen && !this->impl->fileEof) {
        const size_t n = this->impl->readRawFromFile(this->impl->inBuf.data(),
                                                     this->impl->inBuf.size());
        this->impl->inPos = 0;
        this->impl->inLen = n;
      }

      if (this->impl->inPos >= this->impl->inLen && this->impl->fileEof &&
          this->impl->zstdLastRet == 0) {
        this->impl->streamEnded = true;
        break;
      }

      ZSTD_inBuffer in = { this->impl->inBuf.data(),
                           this->impl->inLen,
                           this->impl->inPos };
      ZSTD_outBuffer out = { dst + totalOut, maxBytes - totalOut, 0 };
      const size_t ret = ZSTD_decompressStream(this->impl->zstdCtx, &out, &in);
      if (ZSTD_isError(ret) != 0) {
        throw std::runtime_error("Zstd decompression error in '" +
                                 this->impl->filePath +
                                 "': " + std::string(ZSTD_getErrorName(ret)));
      }
      this->impl->inPos = in.pos;
      totalOut += out.pos;
      this->impl->zstdLastRet = ret;
      if (this->impl->inPos >= this->impl->inLen && this->impl->fileEof) {
        if (ret == 0) {
          this->impl->streamEnded = true;
          break;
        }
        if (out.pos == 0) {
          throw std::runtime_error("Truncated zstd stream in '" +
                                   this->impl->filePath + "'.");
        }
      }
    }
#endif
  }

  this->impl->decompressedOffset += totalOut;
  return totalOut;
}

void
CompressedInputStream::skip(const size_t nBytes)
{
  if (nBytes == 0) {
    return;
  }
  if (this->impl->skipScratch.empty()) {
    this->impl->skipScratch.resize(IO_CHUNK_SIZE);
  }
  size_t remaining = nBytes;
  while (remaining > 0) {
    const size_t toRead = std::min(remaining, this->impl->skipScratch.size());
    const size_t n = this->read(this->impl->skipScratch.data(), toRead);
    if (n == 0) {
      throw std::runtime_error(
        "Unexpected end of compressed stream while skipping bytes in '" +
        this->impl->filePath + "'.");
    }
    remaining -= n;
  }
}

void
CompressedInputStream::rewind()
{
  std::clearerr(this->impl->file);
  if (std::fseek(this->impl->file, 0, SEEK_SET) != 0) {
    throw std::runtime_error("Failed to rewind compressed file '" +
                             this->impl->filePath + "'.");
  }
  this->impl->fileEof = false;
  this->impl->streamEnded = false;
  this->impl->decompressedOffset = 0;
  this->impl->inPos = 0;
  this->impl->inLen = 0;

  if (this->impl->format == CompressionFormat::GZIP) {
#ifdef PYLIMER_HAS_ZLIB
    this->impl->zStream.avail_in = 0;
    this->impl->zStream.next_in = Z_NULL;
    this->impl->zMemberStarted = false;
    this->impl->zMemberCompleted = false;
    const int resetRet = inflateReset(&this->impl->zStream);
    if (resetRet != Z_OK) {
      throw std::runtime_error("Failed to reset zlib inflater on rewind for '" +
                               this->impl->filePath + "'.");
    }
#endif
  } else if (this->impl->format == CompressionFormat::ZSTD) {
#ifdef PYLIMER_HAS_ZSTD
    const size_t resetRet =
      ZSTD_DCtx_reset(this->impl->zstdCtx, ZSTD_reset_session_only);
    if (ZSTD_isError(resetRet) != 0) {
      throw std::runtime_error("Failed to reset zstd context on rewind for '" +
                               this->impl->filePath + "'.");
    }
    this->impl->zstdLastRet = 0;
#endif
  }
}

size_t
CompressedInputStream::tell() const noexcept
{
  return this->impl->decompressedOffset;
}

// ============================================================================
// CompressedOutputStream
// ============================================================================

struct CompressedOutputStream::Impl
{
  std::string filePath;
  CompressionFormat format = CompressionFormat::NONE;
  std::FILE* file = nullptr;
  bool closed = false;
  std::vector<unsigned char> outBuf;

#ifdef PYLIMER_HAS_ZLIB
  z_stream zStream{};
  bool zInitialized = false;
#endif

#ifdef PYLIMER_HAS_ZSTD
  ZSTD_CCtx* zstdCtx = nullptr;
#endif

  void releaseResources() noexcept
  {
#ifdef PYLIMER_HAS_ZLIB
    if (this->zInitialized) {
      deflateEnd(&this->zStream);
      this->zInitialized = false;
    }
#endif
#ifdef PYLIMER_HAS_ZSTD
    if (this->zstdCtx != nullptr) {
      ZSTD_freeCCtx(this->zstdCtx);
      this->zstdCtx = nullptr;
    }
#endif
    if (this->file != nullptr) {
      std::fclose(this->file);
      this->file = nullptr;
    }
    this->closed = true;
  }

  ~Impl() { this->releaseResources(); }
};

CompressedOutputStream::CompressedOutputStream(const std::string& filePath,
                                               const CompressionFormat format,
                                               const int level)
  : impl(std::make_unique<Impl>())
{
  if (level < 0) {
    throw std::invalid_argument(
      "Compression level must be >= 0 (0 selects default), got " +
      std::to_string(level) + ".");
  }

  this->impl->filePath = filePath;
  const CompressionFormat resolved = resolveOutputCompression(filePath, format);
  this->impl->format = resolved;

  if (resolved == CompressionFormat::GZIP) {
#ifndef PYLIMER_HAS_ZLIB
    throw std::runtime_error(
      "Cannot write gzip file '" + filePath +
      "': pylimer-tools was built without zlib support.");
#endif
  } else if (resolved == CompressionFormat::ZSTD) {
#ifndef PYLIMER_HAS_ZSTD
    throw std::runtime_error(
      "Cannot write zstd file '" + filePath +
      "': pylimer-tools was built without libzstd support.");
#endif
  } else if (resolved != CompressionFormat::NONE) {
    throw std::invalid_argument("Unsupported compression format for writing.");
  }

  this->impl->file = std::fopen(filePath.c_str(), "wb");
  if (this->impl->file == nullptr) {
    throw std::invalid_argument("Failed to open '" + filePath +
                                "' for writing.");
  }

  if (resolved == CompressionFormat::GZIP) {
#ifdef PYLIMER_HAS_ZLIB
    this->impl->outBuf.resize(IO_CHUNK_SIZE);
    this->impl->zStream.zalloc = Z_NULL;
    this->impl->zStream.zfree = Z_NULL;
    this->impl->zStream.opaque = Z_NULL;
    const int zLevel =
      (level == 0) ? Z_DEFAULT_COMPRESSION : std::clamp(level, 1, 9);
    const int ret = deflateInit2(
      &this->impl->zStream, zLevel, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY);
    if (ret != Z_OK) {
      throw std::runtime_error("Failed to initialize zlib deflater for '" +
                               filePath + "' (error " + std::to_string(ret) +
                               ").");
    }
    this->impl->zInitialized = true;
#endif
  } else if (resolved == CompressionFormat::ZSTD) {
#ifdef PYLIMER_HAS_ZSTD
    this->impl->outBuf.resize(
      std::max<size_t>(IO_CHUNK_SIZE, ZSTD_CStreamOutSize()));
    this->impl->zstdCtx = ZSTD_createCCtx();
    if (this->impl->zstdCtx == nullptr) {
      throw std::runtime_error("Failed to allocate zstd compression context "
                               "for '" +
                               filePath + "'.");
    }
    if (level != 0) {
      const size_t setRet = ZSTD_CCtx_setParameter(
        this->impl->zstdCtx, ZSTD_c_compressionLevel, level);
      if (ZSTD_isError(setRet) != 0) {
        throw std::invalid_argument("Invalid zstd compression level " +
                                    std::to_string(level) + ": " +
                                    std::string(ZSTD_getErrorName(setRet)));
      }
    }
#endif
  }
}

CompressedOutputStream::~CompressedOutputStream()
{
  if (this->impl != nullptr && !this->impl->closed) {
    try {
      this->close();
    } catch (...) {
      this->impl->releaseResources();
    }
  }
}

CompressedOutputStream::CompressedOutputStream(
  CompressedOutputStream&&) noexcept = default;

CompressedOutputStream&
CompressedOutputStream::operator=(CompressedOutputStream&&) noexcept = default;

void
CompressedOutputStream::write(const char* const data, const size_t len)
{
  if (this->impl->closed) {
    throw std::runtime_error(
      "Cannot write to closed compressed output stream '" +
      this->impl->filePath + "'.");
  }
  if (len == 0) {
    return;
  }

  if (this->impl->format == CompressionFormat::NONE) {
    writeAllToFile(this->impl->file, data, len, this->impl->filePath);
    return;
  }

  if (this->impl->format == CompressionFormat::GZIP) {
#ifdef PYLIMER_HAS_ZLIB
    size_t offset = 0;
    while (offset < len) {
      const size_t chunkIn =
        std::min<size_t>(len - offset, std::numeric_limits<uInt>::max());
      this->impl->zStream.next_in =
        reinterpret_cast<Bytef*>(const_cast<char*>(data + offset));
      this->impl->zStream.avail_in = static_cast<uInt>(chunkIn);
      offset += chunkIn;

      while (this->impl->zStream.avail_in > 0) {
        this->impl->zStream.next_out = this->impl->outBuf.data();
        this->impl->zStream.avail_out =
          static_cast<uInt>(this->impl->outBuf.size());
        const int ret = deflate(&this->impl->zStream, Z_NO_FLUSH);
        if (ret != Z_OK) {
          throw std::runtime_error("Gzip compression error while writing '" +
                                   this->impl->filePath + "' (zlib error " +
                                   std::to_string(ret) + ").");
        }
        const size_t produced =
          this->impl->outBuf.size() -
          static_cast<size_t>(this->impl->zStream.avail_out);
        if (produced > 0) {
          writeAllToFile(
            this->impl->file,
            reinterpret_cast<const char*>(this->impl->outBuf.data()),
            produced,
            this->impl->filePath);
        }
      }
    }
#endif
  } else if (this->impl->format == CompressionFormat::ZSTD) {
#ifdef PYLIMER_HAS_ZSTD
    ZSTD_inBuffer in = { data, len, 0 };
    while (in.pos < in.size) {
      ZSTD_outBuffer out = { this->impl->outBuf.data(),
                             this->impl->outBuf.size(),
                             0 };
      const size_t ret =
        ZSTD_compressStream2(this->impl->zstdCtx, &out, &in, ZSTD_e_continue);
      if (ZSTD_isError(ret) != 0) {
        throw std::runtime_error("Zstd compression error while writing '" +
                                 this->impl->filePath +
                                 "': " + std::string(ZSTD_getErrorName(ret)));
      }
      if (out.pos > 0) {
        writeAllToFile(this->impl->file,
                       reinterpret_cast<const char*>(this->impl->outBuf.data()),
                       out.pos,
                       this->impl->filePath);
      }
    }
#endif
  }
}

void
CompressedOutputStream::close()
{
  if (this->impl == nullptr || this->impl->closed) {
    return;
  }

  std::string deferredError;

  try {
    if (this->impl->format == CompressionFormat::GZIP) {
#ifdef PYLIMER_HAS_ZLIB
      if (this->impl->zInitialized) {
        this->impl->zStream.next_in = Z_NULL;
        this->impl->zStream.avail_in = 0;
        int ret = Z_OK;
        do {
          this->impl->zStream.next_out = this->impl->outBuf.data();
          this->impl->zStream.avail_out =
            static_cast<uInt>(this->impl->outBuf.size());
          ret = deflate(&this->impl->zStream, Z_FINISH);
          if (ret != Z_OK && ret != Z_STREAM_END) {
            throw std::runtime_error("Gzip finalization error for '" +
                                     this->impl->filePath + "' (zlib error " +
                                     std::to_string(ret) + ").");
          }
          const size_t produced =
            this->impl->outBuf.size() -
            static_cast<size_t>(this->impl->zStream.avail_out);
          if (produced > 0) {
            writeAllToFile(
              this->impl->file,
              reinterpret_cast<const char*>(this->impl->outBuf.data()),
              produced,
              this->impl->filePath);
          }
        } while (ret != Z_STREAM_END);
      }
#endif
    } else if (this->impl->format == CompressionFormat::ZSTD) {
#ifdef PYLIMER_HAS_ZSTD
      if (this->impl->zstdCtx != nullptr) {
        ZSTD_inBuffer in = { nullptr, 0, 0 };
        size_t remaining = 0;
        do {
          ZSTD_outBuffer out = { this->impl->outBuf.data(),
                                 this->impl->outBuf.size(),
                                 0 };
          remaining =
            ZSTD_compressStream2(this->impl->zstdCtx, &out, &in, ZSTD_e_end);
          if (ZSTD_isError(remaining) != 0) {
            throw std::runtime_error(
              "Zstd finalization error for '" + this->impl->filePath +
              "': " + std::string(ZSTD_getErrorName(remaining)));
          }
          if (out.pos > 0) {
            writeAllToFile(
              this->impl->file,
              reinterpret_cast<const char*>(this->impl->outBuf.data()),
              out.pos,
              this->impl->filePath);
          }
        } while (remaining != 0);
      }
#endif
    }

    if (this->impl->file != nullptr && std::fflush(this->impl->file) != 0) {
      throw std::runtime_error("Failed to flush compressed output file '" +
                               this->impl->filePath + "'.");
    }
  } catch (const std::exception& e) {
    deferredError = e.what();
  }

  std::FILE* const fileToClose = this->impl->file;
  this->impl->file = nullptr;
  int closeRet = 0;
  if (fileToClose != nullptr) {
    closeRet = std::fclose(fileToClose);
  }
  this->impl->releaseResources();

  if (!deferredError.empty()) {
    throw std::runtime_error(deferredError);
  }
  if (closeRet != 0) {
    throw std::runtime_error("Failed to close compressed output file '" +
                             this->impl->filePath + "'.");
  }
}

// ============================================================================
// CompressedOStreamBuf & CompressedOStream
// ============================================================================

CompressedOStreamBuf::CompressedOStreamBuf(const std::string& filePath,
                                           const CompressionFormat format,
                                           const int level)
  : stream(filePath, format, level)
  , buffer(BUFFER_SIZE)
{
  this->setp(this->buffer.data(), this->buffer.data() + this->buffer.size());
}

CompressedOStreamBuf::~CompressedOStreamBuf()
{
  if (!this->closed) {
    try {
      this->close();
    } catch (...) {
      // Never throw from destructor
    }
  }
}

bool
CompressedOStreamBuf::flushBuffer()
{
  if (this->closed || this->firstError) {
    return false;
  }
  const std::ptrdiff_t n = this->pptr() - this->pbase();
  if (n > 0) {
    this->stream.write(this->pbase(), static_cast<size_t>(n));
    this->setp(this->buffer.data(), this->buffer.data() + this->buffer.size());
  }
  return true;
}

CompressedOStreamBuf::int_type
CompressedOStreamBuf::overflow(const int_type ch)
{
  try {
    if (!this->flushBuffer()) {
      return traits_type::eof();
    }
    if (!traits_type::eq_int_type(ch, traits_type::eof())) {
      *this->pptr() = traits_type::to_char_type(ch);
      this->pbump(1);
    }
    return traits_type::not_eof(ch);
  } catch (...) {
    this->firstError = std::current_exception();
    return traits_type::eof();
  }
}

std::streamsize
CompressedOStreamBuf::xsputn(const char* const s, const std::streamsize count)
{
  if (count <= 0) {
    return 0;
  }
  try {
    const size_t total = static_cast<size_t>(count);
    const size_t avail = static_cast<size_t>(this->epptr() - this->pptr());
    if (total <= avail) {
      std::memcpy(this->pptr(), s, total);
      this->pbump(static_cast<int>(total));
      return count;
    }
    if (!this->flushBuffer()) {
      return 0;
    }
    if (total >= this->buffer.size()) {
      this->stream.write(s, total);
      return count;
    }
    std::memcpy(this->pptr(), s, total);
    this->pbump(static_cast<int>(total));
    return count;
  } catch (...) {
    this->firstError = std::current_exception();
    return 0;
  }
}

int
CompressedOStreamBuf::sync()
{
  try {
    return this->flushBuffer() ? 0 : -1;
  } catch (...) {
    this->firstError = std::current_exception();
    return -1;
  }
}

void
CompressedOStreamBuf::close()
{
  if (this->closed) {
    return;
  }
  this->sync();
  this->closed = true;
  // no buffer: anything written from now on fails in overflow() or xsputn()
  this->setp(nullptr, nullptr);
  try {
    this->stream.close();
  } catch (...) {
    if (!this->firstError) {
      this->firstError = std::current_exception();
    }
  }
  if (this->firstError) {
    std::rethrow_exception(this->firstError);
  }
}

CompressedOStream::CompressedOStream(const std::string& filePath,
                                     const CompressionFormat format,
                                     const int level)
  : std::ostream(nullptr)
  , buf(filePath, format, level)
{
  this->rdbuf(&this->buf);
}

CompressedOStream::~CompressedOStream() = default;

void
CompressedOStream::close()
{
  try {
    this->buf.close();
  } catch (...) {
    this->setstate(std::ios::badbit);
    throw;
  }
}

} // namespace pylimer_tools::utils
