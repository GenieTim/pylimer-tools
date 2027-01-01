#pragma once

#include <cstddef>
#include <exception>
#include <memory>
#include <ostream>
#include <streambuf>
#include <string>
#include <string_view>
#include <vector>

namespace pylimer_tools::utils {

/**
 * @brief Supported file compression formats for LAMMPS data and dump I/O.
 */
enum class CompressionFormat : int
{
  AUTO = 0,
  NONE = 1,
  GZIP = 2,
  ZSTD = 3
};

/**
 * @brief Detect compression format from the leading magic bytes of a file.
 */
[[nodiscard]] CompressionFormat
detectCompressionFromMagic(const unsigned char* bytes, size_t len) noexcept;

/**
 * @brief Detect compression format from a file path extension
 * (case-insensitive `.gz`/`.gzip` and `.zst`/`.zstd`).
 */
[[nodiscard]] CompressionFormat
detectCompressionFromPath(const std::string& filePath) noexcept;

/**
 * @brief Detect compression format for reading by inspecting magic bytes first
 * and falling back to the file extension when magic bytes are unrecognized.
 */
[[nodiscard]] CompressionFormat
detectCompressionForReading(const std::string& filePath);

/**
 * @brief Resolve output compression format when CompressionFormat::AUTO is
 * requested.
 */
[[nodiscard]] CompressionFormat
resolveOutputCompression(const std::string& filePath,
                         CompressionFormat requested) noexcept;

/**
 * @brief Strip a single trailing compression extension (`.gz`, `.gzip`, `.zst`,
 * `.zstd`, case-insensitively) from a file path.
 */
[[nodiscard]] std::string
stripCompressionExtension(const std::string& filePath);

/**
 * @brief Streaming decompressor for uncompressed, gzip (`.gz`), and zstd
 * (`.zst`) files, supporting multi-member gzip and multi-frame zstd streams.
 */
class CompressedInputStream
{
public:
  CompressedInputStream(const std::string& filePath, CompressionFormat format);
  ~CompressedInputStream();

  CompressedInputStream(const CompressedInputStream&) = delete;
  CompressedInputStream& operator=(const CompressedInputStream&) = delete;
  CompressedInputStream(CompressedInputStream&&) noexcept;
  CompressedInputStream& operator=(CompressedInputStream&&) noexcept;

  /**
   * @brief Decompress up to @p maxBytes bytes into @p dst.
   *
   * Returns 0 only on clean EOF. Throws std::runtime_error on corrupt or
   * truncated streams or I/O errors.
   */
  size_t read(char* dst, size_t maxBytes);

  /**
   * @brief Discard exactly @p nBytes decompressed bytes from the stream.
   *
   * Throws std::runtime_error if EOF is reached before @p nBytes are skipped.
   */
  void skip(size_t nBytes);

  /**
   * @brief Reset the stream back to decompressed byte offset 0.
   */
  void rewind();

  /**
   * @brief Return the current decompressed byte offset from the start of the
   * stream.
   */
  [[nodiscard]] size_t tell() const noexcept;

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};

/**
 * @brief Streaming compressor for uncompressed, gzip (`.gz`), and zstd
 * (`.zst`) output files.
 */
class CompressedOutputStream
{
public:
  CompressedOutputStream(const std::string& filePath,
                         CompressionFormat format,
                         int level = 0);
  ~CompressedOutputStream();

  CompressedOutputStream(const CompressedOutputStream&) = delete;
  CompressedOutputStream& operator=(const CompressedOutputStream&) = delete;
  CompressedOutputStream(CompressedOutputStream&&) noexcept;
  CompressedOutputStream& operator=(CompressedOutputStream&&) noexcept;

  /**
   * @brief Compress and write @p len bytes from @p data to the output file.
   */
  void write(const char* data, size_t len);

  /**
   * @brief Finalize the compressed frame/stream, flush all buffered output, and
   * close the underlying file. Throws std::runtime_error on failure.
   */
  void close();

private:
  struct Impl;
  std::unique_ptr<Impl> impl;
};

/**
 * @brief Buffered std::streambuf forwarding output to a CompressedOutputStream.
 */
class CompressedOStreamBuf : public std::streambuf
{
public:
  CompressedOStreamBuf(const std::string& filePath,
                       CompressionFormat format,
                       int level = 0);
  ~CompressedOStreamBuf() override;

  CompressedOStreamBuf(const CompressedOStreamBuf&) = delete;
  CompressedOStreamBuf& operator=(const CompressedOStreamBuf&) = delete;

  /**
   * @brief Flush the internal buffer and finalize the underlying compressed
   * stream. Throws the first error of this or any previous write, since
   * std::ostream swallows the exceptions of its buffer.
   */
  void close();

protected:
  int_type overflow(int_type ch) override;
  std::streamsize xsputn(const char* s, std::streamsize count) override;
  int sync() override;

private:
  bool flushBuffer();

  static constexpr size_t BUFFER_SIZE = 4 * 1024 * 1024;
  CompressedOutputStream stream;
  std::vector<char> buffer;
  std::exception_ptr firstError{};
  bool closed = false;
};

/**
 * @brief std::ostream backed by a CompressedOStreamBuf.
 */
class CompressedOStream : public std::ostream
{
public:
  CompressedOStream(const std::string& filePath,
                    CompressionFormat format,
                    int level = 0);
  ~CompressedOStream() override;

  CompressedOStream(const CompressedOStream&) = delete;
  CompressedOStream& operator=(const CompressedOStream&) = delete;

  /**
   * @brief Flush buffered output and finalize the compressed stream, throwing
   * std::runtime_error on error.
   */
  void close();

private:
  CompressedOStreamBuf buf;
};

} // namespace pylimer_tools::utils
