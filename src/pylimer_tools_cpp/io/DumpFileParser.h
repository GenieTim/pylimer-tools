#ifndef DUMP_FILE_PARSER_H
#define DUMP_FILE_PARSER_H

#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include "../utils/utilityMacros.h"
#include <algorithm>
#include <cstdint>
#include <fstream> // std::ifstream
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pylimer_tools::utils {
// types
typedef std::map<std::string, std::vector<pylimer_tools::utils::CsvTokenizer>>
  data_item_t;

/**
 * @brief Bitmask flags specifying which sections of a LAMMPS dump file to
 * parse.
 */
enum class ReadableDumpFileSections : uint32_t
{
  NONE = 0,
  TIMESTEP = (1u << 0),
  BOX = (1u << 1),
  ATOM = (1u << 2),
  EXTRA_ATOM = (1u << 3)
};

constexpr ReadableDumpFileSections
operator~(const ReadableDumpFileSections a) noexcept
{
  return static_cast<ReadableDumpFileSections>(~static_cast<uint32_t>(a));
}

constexpr ReadableDumpFileSections
operator|(const ReadableDumpFileSections a,
          const ReadableDumpFileSections b) noexcept
{
  return static_cast<ReadableDumpFileSections>(static_cast<uint32_t>(a) |
                                               static_cast<uint32_t>(b));
}

constexpr ReadableDumpFileSections
operator&(const ReadableDumpFileSections a,
          const ReadableDumpFileSections b) noexcept
{
  return static_cast<ReadableDumpFileSections>(static_cast<uint32_t>(a) &
                                               static_cast<uint32_t>(b));
}

constexpr ReadableDumpFileSections
operator^(const ReadableDumpFileSections a,
          const ReadableDumpFileSections b) noexcept
{
  return static_cast<ReadableDumpFileSections>(static_cast<uint32_t>(a) ^
                                               static_cast<uint32_t>(b));
}

constexpr ReadableDumpFileSections&
operator|=(ReadableDumpFileSections& a,
           const ReadableDumpFileSections b) noexcept
{
  a = a | b;
  return a;
}

constexpr ReadableDumpFileSections&
operator&=(ReadableDumpFileSections& a,
           const ReadableDumpFileSections b) noexcept
{
  a = a & b;
  return a;
}

constexpr ReadableDumpFileSections&
operator^=(ReadableDumpFileSections& a,
           const ReadableDumpFileSections b) noexcept
{
  a = a ^ b;
  return a;
}

/**
 * @brief Test whether a given flag bit is set in a ReadableDumpFileSections
 * bitmask.
 *
 * @param flags Combined bitmask flags.
 * @param flag Single flag bit (or mask) to check.
 * @return true if any bit of @p flag is set in @p flags.
 */
constexpr bool
hasFlag(const ReadableDumpFileSections flags,
        const ReadableDumpFileSections flag) noexcept
{
  return (static_cast<uint32_t>(flags) & static_cast<uint32_t>(flag)) != 0u;
}

/**
 * @brief Container holding the parsed sections returned by
 * DumpFileParser::readDumpFileSections().
 */
struct ReadDumpFileSections
{
  /// @brief Parsed simulation timesteps per frame.
  std::vector<long int> timesteps;
  /// @brief Parsed simulation boxes per frame.
  std::vector<pylimer_tools::entities::Box> boxes;
  /// @brief Parsed atom objects per frame.
  std::vector<std::vector<pylimer_tools::entities::Atom>> atoms;
  /// @brief Per-frame map from atom column name to per-atom numeric values.
  std::vector<std::unordered_map<std::string, std::vector<double>>>
    extraAtomsData;
  /// @brief Per-frame flag indicating whether the `id` column was present.
  std::vector<bool> hasAtomIdColumn;
  /// @brief Per-frame flag indicating whether the `type` column was present.
  std::vector<bool> hasAtomTypeColumn;
  /// @brief Per-frame flag indicating whether x/y/z position columns were
  /// present.
  std::vector<bool> hasAtomPositionColumns;
};

/**
 * @brief Parser and random-access reader for LAMMPS trajectory dump files.
 *
 * Indexes frame byte offsets on construction so individual timesteps or frame
 * ranges can be parsed on demand, and also provides fast streaming extraction
 * via readTimeSteps(), readBoxes(), readAtoms(), and readDumpFileSections().
 */
class DumpFileParser
{
public:
  /**
   * @brief Default-construct an uninitialized parser with no associated file.
   */
  DumpFileParser() = default;

  /**
   * @brief Construct a parser and index frame positions in a dump file.
   *
   * @param filePath Path to an existing LAMMPS dump file.
   */
  explicit DumpFileParser(const std::string& filePath);

  /// @brief Destructor closing any open file stream.
  ~DumpFileParser();
  /// @brief Copy constructor preserving parsed cache and reopening the stream
  /// if open.
  DumpFileParser(const DumpFileParser& src);
  /// @brief Move constructor transferring ownership in O(1).
  DumpFileParser(DumpFileParser&&) noexcept = default;
  /// @brief Copy assignment operator.
  DumpFileParser& operator=(const DumpFileParser& src);
  /// @brief Move assignment operator transferring ownership in O(1).
  DumpFileParser& operator=(DumpFileParser&&) noexcept = default;

  /**
   * @brief Read and cache all frames in the dump file, then close the file
   * stream.
   */
  void read();

  /**
   * @brief Close the underlying file stream if open.
   */
  void finish();

  /**
   * @brief Read and cache @p N frames starting at frame index @p start.
   *
   * @param start Zero-based index of the first frame to read.
   * @param N Number of frames to read, or `-1` to read through the end of the
   * file.
   */
  void readNGroups(const size_t start, const int N);

  /**
   * @brief Read and cache a single frame by its zero-based index.
   *
   * @param i Zero-based frame index.
   */
  void readGroupByIdx(const size_t i);

  /**
   * @brief Evict cached parsed data for frame @p index to free memory.
   *
   * @param index Zero-based frame index to remove from the in-memory cache.
   */
  void forgetAt(const size_t index);

  /**
   * @brief Extract typed values for a named column of a section in frame
   * @p index.
   *
   * Loads frame @p index on demand if it is not already cached.
   *
   * @tparam OUT Target value type (`std::string`, `double`, `int`, `long int`,
   * etc.).
   * @param index Zero-based frame index.
   * @param headerKey Normalized section header name (e.g., `"ATOMS"`).
   * @param column Column name within that header (e.g., `"x"`, `"KE"`).
   * @return Vector of parsed values for every row in that section.
   */
  template<typename OUT>
  std::vector<OUT> getValuesForAt(const size_t index,
                                  const std::string& headerKey,
                                  const std::string& column);

  /**
   * @brief Extract typed values for a column index of a section in frame
   * @p index.
   *
   * Loads frame @p index on demand if it is not already cached.
   *
   * @tparam OUT Target value type (`std::string`, `double`, `int`, `long int`,
   * etc.).
   * @param index Zero-based frame index.
   * @param headerKey Normalized section header name (e.g., `"TIMESTEP"`, `"BOX
   * BOUNDS"`).
   * @param column Zero-based token index on each row of that section.
   * @return Vector of parsed values for every row in that section.
   */
  template<typename OUT>
  std::vector<OUT> getValuesForAt(const size_t index,
                                  const std::string& headerKey,
                                  const size_t column);

  /**
   * @brief Extract string values for a named column in frame @p index.
   *
   * @param index Zero-based frame index.
   * @param headerKey Normalized section header name.
   * @param column Column name within that header.
   * @return Vector of string values.
   */
  std::vector<std::string> getStringValuesForAt(const size_t index,
                                                const std::string& headerKey,
                                                const std::string& column)
  {
    return this->getValuesForAt<std::string>(index, headerKey, column);
  };

  /**
   * @brief Extract string values for a column index in frame @p index.
   *
   * @param index Zero-based frame index.
   * @param headerKey Normalized section header name.
   * @param column Zero-based column index within each row of that section.
   * @return Vector of string values.
   */
  std::vector<std::string> getStringValuesForAt(const size_t index,
                                                const std::string& headerKey,
                                                const size_t column)
  {
    return this->getValuesForAt<std::string>(index, headerKey, column);
  }

  /**
   * @brief Extract floating-point values for a named column in frame @p index.
   *
   * @param index Zero-based frame index.
   * @param headerKey Normalized section header name.
   * @param column Column name within that header.
   * @return Vector of `double` values.
   */
  std::vector<double> getNumericValuesForAt(const size_t index,
                                            const std::string& headerKey,
                                            const std::string& column)
  {
    return this->getValuesForAt<double>(index, headerKey, column);
  }

  /**
   * @brief Extract floating-point values for a column index in frame @p index.
   *
   * @param index Zero-based frame index.
   * @param headerKey Normalized section header name.
   * @param column Zero-based column index within each row of that section.
   * @return Vector of `double` values.
   */
  std::vector<double> getNumericValuesForAt(const size_t index,
                                            const std::string& headerKey,
                                            const size_t column)
  {
    return this->getValuesForAt<double>(index, headerKey, column);
  }

  /**
   * @brief Get the total number of frames indexed in the dump file.
   *
   * @return Number of frames.
   */
  [[nodiscard]] size_t getLength() const;

  /**
   * @brief Check whether a header key exists in the parsed section metadata.
   *
   * @param headerKey Normalized section header name.
   * @return true if @p headerKey is present.
   */
  [[nodiscard]] bool hasKey(const std::string& headerKey) const;

  /**
   * @brief Check whether a parsed header key defines the specified column.
   *
   * @param headerKey Normalized section header name.
   * @param column Column name to search for.
   * @return true if @p column is present in @p headerKey.
   */
  [[nodiscard]] bool keyHasColumn(const std::string& headerKey,
                                  const std::string& column) const;

  /**
   * @brief Check whether a header has directional columns
   * `{dirPraefix}{x|y|z}{dirSuffix}`.
   *
   * @param headerKey Normalized section header name.
   * @param dirPraefix Prefix before `x`, `y`, `z`.
   * @param dirSuffix Suffix after `x`, `y`, `z`.
   * @return true if all three directional columns exist.
   */
  [[nodiscard]] bool keyHasDirectionalColumn(
    const std::string& headerKey,
    const std::string& dirPraefix,
    const std::string& dirSuffix) const;

  /**
   * @brief Get the path of the dump file associated with this parser.
   *
   * @return Const reference to the file path string.
   */
  [[nodiscard]] const std::string& getFilePath() const
  {
    return this->filePath;
  }

  /**
   * @brief Stream-read all timesteps from the dump file.
   *
   * @return Vector of timesteps in frame order.
   */
  std::vector<long int> readTimeSteps();

  /**
   * @brief Stream-read all simulation boxes from the dump file.
   *
   * @return Vector of Box instances in frame order.
   */
  std::vector<pylimer_tools::entities::Box> readBoxes();

  /**
   * @brief Stream-read all atom lists from the dump file.
   *
   * @return Per-frame vectors of Atom instances.
   */
  std::vector<std::vector<pylimer_tools::entities::Atom>> readAtoms();

  /**
   * @brief Stream-read selected dump sections across a contiguous frame range.
   *
   * @param sectionsToRead Bitmask of sections to extract.
   * @param startFrame Zero-based index of the first frame to read.
   * @param numFrames Number of frames to read.
   * @param fallbackBox Optional fallback box used to unscale coordinates when a
   *        frame omits `ITEM: BOX BOUNDS`.
   * @return Populated ReadDumpFileSections structure.
   */
  ReadDumpFileSections readDumpFileSections(
    ReadableDumpFileSections sectionsToRead,
    size_t startFrame,
    size_t numFrames,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox =
      std::nullopt);

  /**
   * @brief Stream-read selected dump sections across all frames in the file.
   *
   * @param sectionsToRead Bitmask of sections to extract.
   * @return Populated ReadDumpFileSections structure.
   */
  ReadDumpFileSections readDumpFileSections(
    ReadableDumpFileSections sectionsToRead);

private:
  void mergeHeaderColumns(const std::string& headerKey,
                          const std::vector<std::string>& cols);
  void ensureFileOpen();
  void rewind();
  void openFile();

  //// data
  std::string filePath = "";
  std::string newGroupKey = "";
  std::string currentLine = "";
  std::ifstream file;
  size_t nrOfGroups = 0;
  std::unordered_map<size_t, data_item_t> data;
  std::map<std::string, std::vector<std::string>> headerColMap;
  std::unordered_map<size_t, std::map<std::string, std::vector<std::string>>>
    frameHeaderColMap;
  std::map<size_t, std::streampos> groupPosMap;
  std::vector<std::streampos> frameStartPos;
};

template<typename OUT>
std::vector<OUT>
DumpFileParser::getValuesForAt(const size_t index,
                               const std::string& headerKey,
                               const std::string& column)
{
  if (!pylimer_tools::utils::map_has_key(this->data, index)) {
    this->readGroupByIdx(index);
  }

  const std::map<std::string, std::vector<std::string>>& headerCols =
    pylimer_tools::utils::map_has_key(this->frameHeaderColMap, index)
      ? this->frameHeaderColMap.at(index)
      : this->headerColMap;
  if (!pylimer_tools::utils::map_has_key(headerCols, headerKey)) {
    throw std::invalid_argument(headerKey + " is not a key in dataItem.");
  }

  const std::vector<std::string>& cols = headerCols.at(headerKey);
  const std::vector<std::string>::const_iterator colItIdx =
    std::find(cols.begin(), cols.end(), column);
  if (cols.end() == colItIdx) {
    throw std::invalid_argument("Column '" + column +
                                "' not found for header '" + headerKey + "'");
  }
  const size_t colIdx = static_cast<size_t>(colItIdx - cols.begin());
  return this->getValuesForAt<OUT>(index, headerKey, colIdx);
}

template<typename OUT>
std::vector<OUT>
DumpFileParser::getValuesForAt(const size_t index,
                               const std::string& headerKey,
                               const size_t colIdx)
{
  if (!pylimer_tools::utils::map_has_key(this->data, index)) {
    this->readGroupByIdx(index);
  }

  const data_item_t& dataItem = this->data.at(index);
  if (!pylimer_tools::utils::map_has_key(dataItem, headerKey)) {
    throw std::invalid_argument(headerKey + " is not a key in dataItem.");
  }
  const std::vector<pylimer_tools::utils::CsvTokenizer>& relevantData =
    dataItem.at(headerKey);
  std::vector<OUT> results;
  results.reserve(relevantData.size());

  for (const pylimer_tools::utils::CsvTokenizer& lineTok : relevantData) {
    results.push_back(lineTok.get<OUT>(colIdx));
  }

  return results;
}
}

#endif
