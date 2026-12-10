#ifndef DUMP_FILE_PARSER_H
#define DUMP_FILE_PARSER_H

#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/EntityTypes.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include "../utils/utilityMacros.h"
#include "MappedFileView.h"
#include <Eigen/Core>
#include <algorithm>
#include <cstdint>
#include <map>
#include <memory>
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
 * @brief Structure-of-Arrays representation of a single parsed LAMMPS dump
 * frame, avoiding AoS `std::vector<Atom>` materialization.
 */
struct DumpFrameSoA
{
  long int timestep = 0;
  pylimer_tools::entities::Box box{ 1.0, 1.0, 1.0 };
  std::vector<pylimer_tools::entities::AtomId> ids{};
  std::vector<int32_t> types{};
  Eigen::VectorXd coords{};
  std::vector<int32_t> nx{};
  std::vector<int32_t> ny{};
  std::vector<int32_t> nz{};
  std::unordered_map<std::string, std::vector<double>> extraProps{};
  bool hasTimestep = false;
  bool hasBox = false;
  bool hasAtoms = false;
  bool hasAtomIdColumn = false;
  bool hasAtomTypeColumn = false;
  bool hasAtomPositionColumns = false;
};

/**
 * @brief Parser and random-access reader for LAMMPS trajectory dump files
 * (both ASCII text and binary `.bin` formats).
 *
 * Indexes frame byte offsets on construction so individual timesteps or frame
 * ranges can be parsed on demand, and provides both AoS and direct SoA
 * extraction via readTimeSteps(), readBoxes(), readAtoms(),
 * readDumpFileSections(), and readDumpFrameSoA().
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

  /// @brief Destructor releasing any mapped/open file resources.
  ~DumpFileParser();
  /// @brief Copy constructor preserving parsed cache and sharing mapped view.
  DumpFileParser(const DumpFileParser& src) = default;
  /// @brief Move constructor transferring ownership in O(1).
  DumpFileParser(DumpFileParser&&) noexcept = default;
  /// @brief Copy assignment operator.
  DumpFileParser& operator=(const DumpFileParser& src) = default;
  /// @brief Move assignment operator transferring ownership in O(1).
  DumpFileParser& operator=(DumpFileParser&&) noexcept = default;

  /**
   * @brief Read and cache all frames in the dump file, then release the file
   * mapping.
   */
  void read();

  /**
   * @brief Release the underlying file mapping if open.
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
   */
  template<typename OUT>
  std::vector<OUT> getValuesForAt(const size_t index,
                                  const std::string& headerKey,
                                  const size_t column);

  /**
   * @brief Extract string values for a named column in frame @p index.
   */
  std::vector<std::string> getStringValuesForAt(const size_t index,
                                                const std::string& headerKey,
                                                const std::string& column)
  {
    return this->getValuesForAt<std::string>(index, headerKey, column);
  };

  /**
   * @brief Extract string values for a column index in frame @p index.
   */
  std::vector<std::string> getStringValuesForAt(const size_t index,
                                                const std::string& headerKey,
                                                const size_t column)
  {
    return this->getValuesForAt<std::string>(index, headerKey, column);
  }

  /**
   * @brief Extract floating-point values for a named column in frame @p index.
   */
  std::vector<double> getNumericValuesForAt(const size_t index,
                                            const std::string& headerKey,
                                            const std::string& column)
  {
    return this->getValuesForAt<double>(index, headerKey, column);
  }

  /**
   * @brief Extract floating-point values for a column index in frame @p index.
   */
  std::vector<double> getNumericValuesForAt(const size_t index,
                                            const std::string& headerKey,
                                            const size_t column)
  {
    return this->getValuesForAt<double>(index, headerKey, column);
  }

  /**
   * @brief Get the total number of frames indexed in the dump file.
   */
  [[nodiscard]] size_t getLength() const;

  /**
   * @brief Alias for getLength(): get the total number of frames indexed.
   */
  [[nodiscard]] size_t getNrOfFrames() const noexcept
  {
    return this->nrOfGroups;
  }

  /**
   * @brief Return the byte range `[startOffset, endOffset)` of frame @p
   * frameIdx.
   */
  [[nodiscard]] std::pair<size_t, size_t> getFrameByteRange(
    size_t frameIdx) const;

  /**
   * @brief Override column names used for classic binary dump files that omit
   * embedded column headers.
   */
  void setBinaryColumnNames(const std::vector<std::string>& columnNames);

  /**
   * @brief Check whether the opened dump file was detected as LAMMPS binary.
   */
  [[nodiscard]] bool isBinaryFile() const noexcept { return this->isBinary; }

  /**
   * @brief Check whether a header key exists in the parsed section metadata.
   */
  [[nodiscard]] bool hasKey(const std::string& headerKey) const;

  /**
   * @brief Check whether a parsed header key defines the specified column.
   */
  [[nodiscard]] bool keyHasColumn(const std::string& headerKey,
                                  const std::string& column) const;

  /**
   * @brief Check whether a header has directional columns
   * `{dirPraefix}{x|y|z}{dirSuffix}`.
   */
  [[nodiscard]] bool keyHasDirectionalColumn(
    const std::string& headerKey,
    const std::string& dirPraefix,
    const std::string& dirSuffix) const;

  /**
   * @brief Get the path of the dump file associated with this parser.
   */
  [[nodiscard]] const std::string& getFilePath() const
  {
    return this->filePath;
  }

  /**
   * @brief Stream-read all timesteps from the dump file.
   */
  std::vector<long int> readTimeSteps();

  /**
   * @brief Alias for readTimeSteps().
   */
  std::vector<long int> getTimesteps() { return this->readTimeSteps(); }

  /**
   * @brief Stream-read all simulation boxes from the dump file.
   */
  std::vector<pylimer_tools::entities::Box> readBoxes();

  /**
   * @brief Stream-read all atom lists from the dump file.
   */
  std::vector<std::vector<pylimer_tools::entities::Atom>> readAtoms();

  /**
   * @brief Parse a single frame directly into a Structure-of-Arrays layout.
   */
  DumpFrameSoA readDumpFrameSoA(
    size_t frameIdx,
    ReadableDumpFileSections sectionsToRead =
      ReadableDumpFileSections::TIMESTEP | ReadableDumpFileSections::BOX |
      ReadableDumpFileSections::ATOM,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox =
      std::nullopt);

  /**
   * @brief Parse a frame given by byte offsets `[startOffset, endOffset)`
   * directly into a Structure-of-Arrays layout.
   */
  DumpFrameSoA readDumpFrameSoAByByteRange(
    size_t startOffset,
    size_t endOffset,
    ReadableDumpFileSections sectionsToRead =
      ReadableDumpFileSections::TIMESTEP | ReadableDumpFileSections::BOX |
      ReadableDumpFileSections::ATOM,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox =
      std::nullopt);

  /**
   * @brief Stream-read selected dump sections across a contiguous frame range.
   */
  ReadDumpFileSections readDumpFileSections(
    ReadableDumpFileSections sectionsToRead,
    size_t startFrame,
    size_t numFrames,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox =
      std::nullopt);

  /**
   * @brief Stream-read selected dump sections across all frames in the file.
   */
  ReadDumpFileSections readDumpFileSections(
    ReadableDumpFileSections sectionsToRead);

private:
  void mergeHeaderColumns(const std::string& headerKey,
                          const std::vector<std::string>& cols);
  void ensureFileOpen();
  void openFile();
  DumpFrameSoA readTextFrameSoAByByteRange(
    size_t startOffset,
    size_t endOffset,
    ReadableDumpFileSections sectionsToRead,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox) const;
  DumpFrameSoA readBinaryFrameSoAByByteRange(
    size_t startOffset,
    size_t endOffset,
    ReadableDumpFileSections sectionsToRead,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox) const;

  //// data
  std::string filePath = "";
  std::string newGroupKey = "";
  std::shared_ptr<const MappedFileView> mappedFile;
  size_t nrOfGroups = 0;
  bool isBinary = false;
  std::vector<std::string> binaryColumnNames;
  std::unordered_map<size_t, data_item_t> data;
  std::map<std::string, std::vector<std::string>> headerColMap;
  std::unordered_map<size_t, std::map<std::string, std::vector<std::string>>>
    frameHeaderColMap;
  std::vector<size_t> groupBodyOffsets;
  std::vector<size_t> frameStartOffsets;
  std::vector<size_t> frameEndOffsets;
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
