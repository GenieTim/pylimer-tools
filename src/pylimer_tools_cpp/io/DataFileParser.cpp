#include "DataFileParser.h"
#include "../utils/StringUtils.h"
#include "../utils/utilityMacros.h"
#include "ChunkedLineReader.h"
#include "CompressedStream.h"
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <initializer_list>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>
#ifdef OPENMP_FOUND
#include "ParallelLineChunks.h"
#include <omp.h>
#endif

namespace pylimer_tools::utils {

namespace {
  constexpr size_t PARALLEL_DATA_SECTION_THRESHOLD = 10000;

  bool isDataFileSectionHeader(const std::string_view trimmedNoComment)
  {
    return trimmedNoComment == "Masses" || trimmedNoComment == "Atoms" ||
           trimmedNoComment == "Bonds" || trimmedNoComment == "Angles" ||
           trimmedNoComment == "Dihedrals" || trimmedNoComment == "Impropers" ||
           trimmedNoComment == "Velocities" ||
           trimmedNoComment == "Ellipsoids" || trimmedNoComment == "Lines" ||
           trimmedNoComment == "Triangles" || trimmedNoComment == "Bodies" ||
           trimmedNoComment.ends_with("Coeffs") ||
           trimmedNoComment.ends_with("Labels");
  }

  inline std::string_view cleanDataFileLine(const std::string_view rawLine)
  {
    return pylimer_tools::utils::trimLineOmitCommentAndWhitespaceView(rawLine);
  }

  bool consumeExactTokens(
    std::string_view sv,
    const std::initializer_list<std::string_view> expected)
  {
    for (const std::string_view exp : expected) {
      const size_t start =
        sv.find_first_not_of(pylimer_tools::utils::WHITESPACE_VIEW);
      if (start == std::string_view::npos) {
        return false;
      }
      sv.remove_prefix(start);
      const size_t end =
        sv.find_first_of(pylimer_tools::utils::WHITESPACE_VIEW);
      const std::string_view tok =
        (end == std::string_view::npos) ? sv : sv.substr(0, end);
      if (tok != exp) {
        return false;
      }
      sv.remove_prefix(tok.size());
    }
    return !pylimer_tools::utils::hasRemainingTokens(sv);
  }

  /**
   * @brief Whether the keyword (sequence of tokens) occurs anywhere in the
   * line. Deliberately not anchored: lines with unexpected tokens around a
   * keyword should be rejected when parsed, rather than be ignored.
   */
  bool containsKeyword(const std::vector<std::string_view>& tokens,
                       const std::initializer_list<std::string_view> keyword)
  {
    return std::search(
             tokens.begin(), tokens.end(), keyword.begin(), keyword.end()) !=
           tokens.end();
  }

  int parseTdpdSpeciesCount(const std::string_view tok)
  {
    std::string_view cursor = tok;
    int speciesCount = 0;
    if (!pylimer_tools::utils::parseNumericToken(cursor, speciesCount) ||
        pylimer_tools::utils::hasRemainingTokens(cursor) || speciesCount <= 0) {
      throw std::invalid_argument("Invalid tdpd species count '" +
                                  std::string(tok) + "' in Atoms header.");
    }
    return speciesCount;
  }

  void verifySectionCount(const size_t actualCount,
                          const int expectedCount,
                          const char* const entityName,
                          const char* const sectionName)
  {
    if (actualCount == static_cast<size_t>(expectedCount)) {
      return;
    }
    if (expectedCount > 0 && actualCount == 0) {
      throw std::runtime_error("Data file header declares " +
                               std::to_string(expectedCount) + " " +
                               entityName + ", but the '" + sectionName +
                               "' section is missing or empty.");
    }
    throw std::runtime_error("Data file '" + std::string(sectionName) +
                             "' section count mismatch: expected " +
                             std::to_string(expectedCount) + " " + entityName +
                             ", read " + std::to_string(actualCount) + ".");
  }

  int getExtraVelocityColsForStyle(const AtomStyle style)
  {
    switch (style) {
      case AtomStyle::SPHERE:
      case AtomStyle::BPM_SPHERE:
      case AtomStyle::LINE:
      case AtomStyle::ELLIPSOID:
      case AtomStyle::TRI:
      case AtomStyle::BODY:
        return 3;
      case AtomStyle::ELECTRON:
      case AtomStyle::WAVEPACKET:
        return 1;
      default:
        return 0;
    }
  }

  int getExtraVelocityCols(const std::vector<AtomStyle>& styles)
  {
    if (styles.empty()) {
      return 0;
    }
    if (styles[0] != AtomStyle::HYBRID) {
      return getExtraVelocityColsForStyle(styles[0]);
    }
    bool hasOmega = false;
    bool hasAngmom = false;
    bool hasErvel = false;
    for (size_t i = 1; i < styles.size(); ++i) {
      switch (styles[i]) {
        case AtomStyle::SPHERE:
        case AtomStyle::BPM_SPHERE:
        case AtomStyle::LINE:
          hasOmega = true;
          break;
        case AtomStyle::ELLIPSOID:
        case AtomStyle::TRI:
        case AtomStyle::BODY:
          hasAngmom = true;
          break;
        case AtomStyle::ELECTRON:
        case AtomStyle::WAVEPACKET:
          hasErvel = true;
          break;
        default:
          break;
      }
    }
    return (hasOmega ? 3 : 0) + (hasAngmom ? 3 : 0) + (hasErvel ? 1 : 0);
  }

  bool nextNonEmptyDataLineView(const char*& cursor,
                                const char* const end,
                                std::string_view& lineOut) noexcept
  {
    std::string_view rawLine;
    while (pylimer_tools::utils::nextLineView(cursor, end, rawLine)) {
      const std::string_view cleaned = cleanDataFileLine(rawLine);
      if (!cleaned.empty()) {
        lineOut = cleaned;
        return true;
      }
    }
    lineOut = std::string_view();
    return false;
  }

  [[noreturn]] void throwSectionTooShort(const size_t rowsRead,
                                         const int count,
                                         const char* const sectionName)
  {
    if (rowsRead == 0) {
      throw std::runtime_error(
        std::string("Data file ended too early. Not able to read any ") +
        sectionName + ".");
    }
    throw std::runtime_error(
      std::string("Data file ended too early. Not enough ") + sectionName +
      " read. Read " + std::to_string(rowsRead) + " of " +
      std::to_string(count) + " expected " + sectionName + ".");
  }

  std::pair<const char*, const char*> findSectionByteRange(
    const char*& cursor,
    const char* const end,
    const int count,
    const char* const sectionName)
  {
    if (count <= 0) {
      return { cursor, cursor };
    }
    const char* secStart = nullptr;
    std::string_view cleanedLine;
    for (int i = 0; i < count; ++i) {
      if (!nextNonEmptyDataLineView(cursor, end, cleanedLine)) {
        throwSectionTooShort(static_cast<size_t>(i), count, sectionName);
      }
      if (i == 0) {
        secStart = cleanedLine.data();
      }
    }
    return { secStart, cursor };
  }

  template<typename RowParserFn>
  void executeSectionParsing(const char*& cursor,
                             const char* const end,
                             const int count,
                             const char* const sectionName,
                             RowParserFn&& parseRow)
  {
    if (count <= 0) {
      return;
    }

#ifdef OPENMP_FOUND
    const int maxThreads = omp_in_parallel() ? 1 : omp_get_max_threads();
    if (static_cast<size_t>(count) >= PARALLEL_DATA_SECTION_THRESHOLD &&
        maxThreads > 1) {
      const std::pair<const char*, const char*> range =
        findSectionByteRange(cursor, end, count, sectionName);
      const char* const secStart = range.first;
      const char* const secEnd = range.second;
      parseLinesInParallelChunks(
        secStart, secEnd, maxThreads, nextNonEmptyDataLineView, parseRow);
      return;
    }
#endif

    std::string_view cleanedLine;
    for (int i = 0; i < count; ++i) {
      if (!nextNonEmptyDataLineView(cursor, end, cleanedLine)) {
        throwSectionTooShort(static_cast<size_t>(i), count, sectionName);
      }
      std::string errMsg;
      if (!parseRow(static_cast<size_t>(i), cleanedLine, errMsg)) {
        throw std::runtime_error(errMsg);
      }
    }
  }

  inline bool parseOptionalImageFlags(const char*& cursor,
                                      const char* const lineEnd,
                                      int& nx,
                                      int& ny,
                                      int& nz) noexcept
  {
    const std::string_view remaining(cursor,
                                     static_cast<size_t>(lineEnd - cursor));
    if (!pylimer_tools::utils::hasRemainingTokens(remaining)) {
      nx = 0;
      ny = 0;
      nz = 0;
      return true;
    }
    if (!pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nx) ||
        !pylimer_tools::utils::parseNumericToken(cursor, lineEnd, ny) ||
        !pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nz)) {
      return false;
    }
    const std::string_view tail(cursor, static_cast<size_t>(lineEnd - cursor));
    return !pylimer_tools::utils::hasRemainingTokens(tail);
  }
} // namespace

/**
 * @brief Lines of a data file, either memory-mapped or decompressed in chunks.
 */
struct DataFileParser::DataInputSource
{
  // Uncompressed files (MappedFileView)
  const char* cursor = nullptr;
  const char* end = nullptr;
  // Compressed files
  std::optional<CompressedInputStream> stream;
  std::vector<char> buffer;
  std::optional<ChunkedLineReader> reader;

  DataInputSource() = default;
  // the reader refers to the other members
  DataInputSource(const DataInputSource&) = delete;
  DataInputSource& operator=(const DataInputSource&) = delete;

  void initMapped(const char* const dataPtr, const size_t size) noexcept
  {
    this->cursor = dataPtr;
    this->end = dataPtr + size;
  }

  void initCompressed(const std::string& filePath,
                      const CompressionFormat format)
  {
    this->stream.emplace(filePath, format);
    this->reader.emplace(*this->stream, this->buffer);
  }

  bool nextRawLine(std::string_view& lineOut)
  {
    return this->reader.has_value() ? this->reader->nextRawLine(lineOut)
                                    : pylimer_tools::utils::nextLineView(
                                        this->cursor, this->end, lineOut);
  }

  template<typename RowParserFn>
  void executeSectionParsing(const int count,
                             const char* const sectionName,
                             RowParserFn&& parseRow)
  {
    if (!this->reader.has_value()) {
      pylimer_tools::utils::executeSectionParsing(
        this->cursor, this->end, count, sectionName, parseRow);
      return;
    }
    if (count <= 0) {
      return;
    }
    const size_t rowsRead =
      this->reader->parseRows(static_cast<size_t>(count),
                              PARALLEL_DATA_SECTION_THRESHOLD,
                              nextNonEmptyDataLineView,
                              parseRow);
    if (rowsRead < static_cast<size_t>(count)) {
      throwSectionTooShort(rowsRead, count, sectionName);
    }
  }
};

void
DataFileParser::reset()
{
  this->nAtoms = 0;
  this->nBonds = 0;
  this->nAngles = 0;
  this->nAtomTypes = 0;
  this->nBondTypes = 0;
  this->nAngleTypes = 0;
  this->nDihedralAngles = 0;
  this->nDihedralAngleTypes = 0;

  this->xLo = 0.0;
  this->xHi = 0.0;
  this->yLo = 0.0;
  this->yHi = 0.0;
  this->zLo = 0.0;
  this->zHi = 0.0;
  this->xy = 0.0;
  this->xz = 0.0;
  this->yz = 0.0;

  this->masses.clear();
  this->additionalAtomData.clear();
  this->atomIds.clear();
  this->moleculeIds.clear();
  this->atomTypes.clear();
  this->atomX.clear();
  this->atomY.clear();
  this->atomZ.clear();
  this->atomNx.clear();
  this->atomNy.clear();
  this->atomNz.clear();

  this->bondIds.clear();
  this->bondTypes.clear();
  this->bondFrom.clear();
  this->bondTo.clear();

  this->angleIds.clear();
  this->angleTypes.clear();
  this->angleFrom.clear();
  this->angleVia.clear();
  this->angleTo.clear();

  this->dihedralAngleIds.clear();
  this->dihedralAngleTypes.clear();
  this->dihedralAngleFrom.clear();
  this->dihedralAngleVia1.clear();
  this->dihedralAngleVia2.clear();
  this->dihedralAngleTo.clear();
}

void
DataFileParser::read(const std::string& filePath,
                     const AtomStyle atomStyle,
                     const AtomStyle atomStyle2,
                     const AtomStyle atomStyle3,
                     const int defaultTdpdSpeciesCount)
{
  std::vector<AtomStyle> styles;
  styles.push_back(atomStyle);
  if (atomStyle == AtomStyle::HYBRID) {
    if (atomStyle2 != AtomStyle::NONE) {
      styles.push_back(atomStyle2);
    }
    if (atomStyle3 != AtomStyle::NONE) {
      styles.push_back(atomStyle3);
    }
  }
  this->read(filePath, styles, defaultTdpdSpeciesCount);
}

void
DataFileParser::read(const std::string& filePath,
                     const std::vector<AtomStyle>& atomStyles,
                     const int defaultTdpdSpeciesCount)
{
  if (defaultTdpdSpeciesCount <= 0) {
    throw std::invalid_argument(
      "Default tdpd species count must be positive, got " +
      std::to_string(defaultTdpdSpeciesCount) + ".");
  }

  if (!std::filesystem::exists(filePath)) {
    throw std::invalid_argument("Data file to read (" + filePath +
                                ") does not exist.");
  }

  const CompressionFormat compressionFormat =
    detectCompressionForReading(filePath);
  MappedFileView fileView;
  DataInputSource source;
  if (compressionFormat == CompressionFormat::NONE) {
    fileView.open(filePath);
    source.initMapped(fileView.data(), fileView.size());
  } else {
    source.initCompressed(filePath, compressionFormat);
  }

  this->reset();

  std::string_view rawLine;
  std::string pendingHeaderLine;
  // First line of a LAMMPS data file is always a title/comment line
  if (!source.nextRawLine(rawLine)) {
    return;
  }

  bool hasPendingSection = false;
  while (source.nextRawLine(rawLine)) {
    const std::string_view cleaned = cleanDataFileLine(rawLine);
    if (cleaned.empty()) {
      continue;
    }
    if (isDataFileSectionHeader(cleaned)) {
      pendingHeaderLine.assign(rawLine.data(), rawLine.size());
      hasPendingSection = true;
      break;
    }
    this->readNs(cleaned);
  }

  RUNTIME_EXP_IFN(this->nAtoms >= 0 && this->nBonds >= 0 &&
                    this->nAngles >= 0 && this->nDihedralAngles >= 0,
                  "Negative entity count encountered in data file header.");

  std::vector<AtomStyle> effectiveAtomStyles =
    atomStyles.empty() ? std::vector<AtomStyle>{ AtomStyle::ANGLE }
                       : atomStyles;
  std::vector<int64_t> pendingVelAtomIds;
  std::vector<double> pendingVx;
  std::vector<double> pendingVy;
  std::vector<double> pendingVz;
  int pendingExtraVelCols = -1;

  while (hasPendingSection) {
    const std::string currentHeaderLine = std::move(pendingHeaderLine);
    const std::string_view currentHeaderView = currentHeaderLine;
    const std::string_view sectionName = cleanDataFileLine(currentHeaderView);
    hasPendingSection = false;

    if (sectionName == "Masses") {
      while (source.nextRawLine(rawLine)) {
        const std::string_view cleaned = cleanDataFileLine(rawLine);
        if (cleaned.empty()) {
          continue;
        }
        if (isDataFileSectionHeader(cleaned)) {
          pendingHeaderLine.assign(rawLine.data(), rawLine.size());
          hasPendingSection = true;
          break;
        }
        this->readMass(cleaned);
      }
    } else if (sectionName == "Atoms") {
      std::vector<AtomStyle> effStyles = effectiveAtomStyles;
      int tdpdSpeciesCount = defaultTdpdSpeciesCount;
      const size_t hashPos = currentHeaderView.find('#');
      if (hashPos != std::string_view::npos) {
        std::string_view commentView = currentHeaderView.substr(hashPos + 1);
        const size_t secondHashPos = commentView.find('#');
        if (secondHashPos != std::string_view::npos) {
          commentView = commentView.substr(0, secondHashPos);
        }
        const std::vector<std::string_view> styleTokens =
          pylimer_tools::utils::splitWhitespaceView(commentView);
        if (!styleTokens.empty()) {
          const AtomStyle headerPrimaryStyle =
            pylimer_tools::utils::getAtomStyleFromString(styleTokens[0]);
          if (headerPrimaryStyle == AtomStyle::HYBRID) {
            if (styleTokens.size() == 1) {
              // "Atoms # hybrid" without sub-styles listed in the comment:
              // preserve caller-supplied hybrid sub-styles if available.
              if (effStyles.empty() || effStyles[0] != AtomStyle::HYBRID) {
                effStyles = { AtomStyle::HYBRID };
              }
            } else {
              effStyles.clear();
              effStyles.push_back(AtomStyle::HYBRID);
              AtomStyle lastSubStyle = AtomStyle::NONE;
              for (size_t tokIdx = 1; tokIdx < styleTokens.size(); ++tokIdx) {
                const std::string_view tok = styleTokens[tokIdx];
                AtomStyle parsedStyle = AtomStyle::NONE;
                if (pylimer_tools::utils::tryGetAtomStyleFromString(
                      tok, parsedStyle)) {
                  effStyles.push_back(parsedStyle);
                  lastSubStyle = parsedStyle;
                } else if (lastSubStyle == AtomStyle::TDPD) {
                  tdpdSpeciesCount = parseTdpdSpeciesCount(tok);
                  lastSubStyle = AtomStyle::NONE;
                } else if (lastSubStyle == AtomStyle::TEMPLATE) {
                  // "template <mol-ID>" takes exactly one argument
                  lastSubStyle = AtomStyle::NONE;
                } else if (lastSubStyle == AtomStyle::BODY) {
                  // Skip body sub-style arguments (e.g., "body nparticle 2 2")
                  // until the next recognized AtomStyle.
                  continue;
                } else {
                  throw std::invalid_argument("Atom style " + std::string(tok) +
                                              " not recognized");
                }
              }
            }
          } else {
            effStyles = { headerPrimaryStyle };
            if (headerPrimaryStyle == AtomStyle::TDPD &&
                styleTokens.size() >= 2) {
              tdpdSpeciesCount = parseTdpdSpeciesCount(styleTokens[1]);
              if (styleTokens.size() > 2) {
                throw std::invalid_argument("Unexpected trailing token '" +
                                            std::string(styleTokens[2]) +
                                            "' in Atoms header.");
              }
            }
          }
        }
      }
      effectiveAtomStyles = effStyles;
      this->readAtomsSection(source, effStyles, tdpdSpeciesCount);
    } else if (sectionName == "Bonds") {
      this->readBonds(source);
    } else if (sectionName == "Angles") {
      this->readAngles(source);
    } else if (sectionName == "Dihedrals") {
      this->readDihedralAngles(source);
    } else if (sectionName == "Velocities") {
      this->readVelocities(source,
                           getExtraVelocityCols(effectiveAtomStyles),
                           pendingVelAtomIds,
                           pendingVx,
                           pendingVy,
                           pendingVz,
                           pendingExtraVelCols);
    }

    if (!hasPendingSection) {
      while (source.nextRawLine(rawLine)) {
        const std::string_view cleaned = cleanDataFileLine(rawLine);
        if (isDataFileSectionHeader(cleaned)) {
          pendingHeaderLine.assign(rawLine.data(), rawLine.size());
          hasPendingSection = true;
          break;
        }
      }
    }
  }

  verifySectionCount(this->atomIds.size(), this->nAtoms, "atoms", "Atoms");
  verifySectionCount(this->bondIds.size(), this->nBonds, "bonds", "Bonds");
  verifySectionCount(this->angleIds.size(), this->nAngles, "angles", "Angles");
  verifySectionCount(this->dihedralAngleIds.size(),
                     this->nDihedralAngles,
                     "dihedrals",
                     "Dihedrals");

  if (!pendingVelAtomIds.empty()) {
    this->finalizePendingVelocities(pendingVelAtomIds,
                                    pendingVx,
                                    pendingVy,
                                    pendingVz,
                                    pendingExtraVelCols,
                                    getExtraVelocityCols(effectiveAtomStyles));
  }
}

void
DataFileParser::readNs(const std::string_view line)
{
  const std::vector<std::string_view> tokens =
    pylimer_tools::utils::splitWhitespaceView(line);
  const auto parseOneInt =
    [&line](const std::initializer_list<std::string_view> expected) -> int {
    std::string_view cursor = line;
    int val = 0;
    RUNTIME_EXP_IFN(pylimer_tools::utils::parseNumericToken(cursor, val) &&
                      consumeExactTokens(cursor, expected),
                    "Failed to parse count in header line '" +
                      std::string(line) + "'.");
    INVALIDARG_EXP_IFN(
      val >= 0, "Negative count in header line '" + std::string(line) + "'.");
    return val;
  };
  const auto parseTwoDoubles =
    [&line](double& lo,
            double& hi,
            const std::initializer_list<std::string_view> expected) {
      std::string_view cursor = line;
      RUNTIME_EXP_IFN(pylimer_tools::utils::parseNumericToken(cursor, lo) &&
                        pylimer_tools::utils::parseNumericToken(cursor, hi) &&
                        consumeExactTokens(cursor, expected),
                      "Failed to parse box bounds in header line '" +
                        std::string(line) + "'.");
      INVALIDARG_EXP_IFN(lo <= hi,
                         "Invalid inverted box bounds in header line '" +
                           std::string(line) + "'.");
    };

  if (containsKeyword(tokens, { "atoms" })) {
    this->nAtoms = parseOneInt({ "atoms" });
  } else if (containsKeyword(tokens, { "bonds" })) {
    this->nBonds = parseOneInt({ "bonds" });
  } else if (containsKeyword(tokens, { "angles" })) {
    this->nAngles = parseOneInt({ "angles" });
  } else if (containsKeyword(tokens, { "dihedrals" })) {
    this->nDihedralAngles = parseOneInt({ "dihedrals" });
  } else if (containsKeyword(tokens, { "atom", "types" })) {
    this->nAtomTypes = parseOneInt({ "atom", "types" });
  } else if (containsKeyword(tokens, { "bond", "types" })) {
    this->nBondTypes = parseOneInt({ "bond", "types" });
  } else if (containsKeyword(tokens, { "angle", "types" })) {
    this->nAngleTypes = parseOneInt({ "angle", "types" });
  } else if (containsKeyword(tokens, { "dihedral", "types" })) {
    this->nDihedralAngleTypes = parseOneInt({ "dihedral", "types" });
  } else if (containsKeyword(tokens, { "xlo", "xhi" })) {
    parseTwoDoubles(this->xLo, this->xHi, { "xlo", "xhi" });
  } else if (containsKeyword(tokens, { "ylo", "yhi" })) {
    parseTwoDoubles(this->yLo, this->yHi, { "ylo", "yhi" });
  } else if (containsKeyword(tokens, { "zlo", "zhi" })) {
    parseTwoDoubles(this->zLo, this->zHi, { "zlo", "zhi" });
  } else if (containsKeyword(tokens, { "xy", "xz", "yz" })) {
    std::string_view cursor = line;
    double parsedXy = 0.0;
    double parsedXz = 0.0;
    double parsedYz = 0.0;
    RUNTIME_EXP_IFN(
      pylimer_tools::utils::parseNumericToken(cursor, parsedXy) &&
        pylimer_tools::utils::parseNumericToken(cursor, parsedXz) &&
        pylimer_tools::utils::parseNumericToken(cursor, parsedYz) &&
        consumeExactTokens(cursor, { "xy", "xz", "yz" }),
      "Failed to parse triclinic tilt factors in header line '" +
        std::string(line) + "'.");
    INVALIDARG_EXP_IFN(
      std::isfinite(parsedXy) && std::isfinite(parsedXz) &&
        std::isfinite(parsedYz),
      "Triclinic tilt factors must be finite in header line '" +
        std::string(line) + "'.");
    this->xy = parsedXy;
    this->xz = parsedXz;
    this->yz = parsedYz;
  }
}

void
DataFileParser::readMass(const std::string_view line)
{
  std::string_view cursor = line;
  int key = 0;
  double massVal = 0.0;
  if (!pylimer_tools::utils::parseNumericToken(cursor, key) ||
      !pylimer_tools::utils::parseNumericToken(cursor, massVal) ||
      pylimer_tools::utils::hasRemainingTokens(cursor)) {
    throw std::runtime_error(
      "Incorrect nr of fields tokenized when reading masses");
  }
  this->masses[key] = massVal;
}

void
DataFileParser::readAtomsSection(DataInputSource& source,
                                 const std::vector<AtomStyle>& atomStyles,
                                 const int tdpdSpeciesCount)
{
  if (this->nAtoms <= 0) {
    return;
  }

  std::optional<AtomFieldDescriptor> hybridDescriptor;
  const AtomFieldDescriptor& descriptor =
    resolveAtomStyleDescriptor(atomStyles, hybridDescriptor);
  using FT = AtomFieldDescriptor::FieldType;

  struct ColumnPlan
  {
    FT type;
    std::vector<double>* extraVec = nullptr;
  };

  const size_t nAtomsSz = static_cast<size_t>(this->nAtoms);
  this->atomIds.resize(nAtomsSz);
  this->moleculeIds.resize(nAtomsSz, 0);
  this->atomTypes.resize(nAtomsSz);
  this->atomX.resize(nAtomsSz);
  this->atomY.resize(nAtomsSz);
  this->atomZ.resize(nAtomsSz);
  this->atomNx.resize(nAtomsSz, 0);
  this->atomNy.resize(nAtomsSz, 0);
  this->atomNz.resize(nAtomsSz, 0);

  const AtomStyle primaryStyle =
    atomStyles.empty() ? AtomStyle::ANGLE : atomStyles[0];

  if (primaryStyle == AtomStyle::FULL) {
    std::vector<double>& chargeVec = this->additionalAtomData["charge"];
    chargeVec.resize(nAtomsSz);
    source.executeSectionParsing(
      this->nAtoms,
      "atoms",
      [this, &chargeVec](const size_t idx,
                         const std::string_view line,
                         std::string& errMsg) -> bool {
        const char* p = line.data();
        const char* const lineEnd = p + line.size();
        int64_t id = 0;
        int mol = 0;
        int type = 0;
        double charge = 0.0;
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        int nx = 0;
        int ny = 0;
        int nz = 0;
        if (!pylimer_tools::utils::parseNumericToken(p, lineEnd, id) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, mol) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, type) ||
            !pylimer_tools::utils::parseNumericToken(
              p,
              lineEnd,
              charge,
              pylimer_tools::utils::FloatParsePolicy::ALLOW_NAN) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, x) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, y) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, z) ||
            !parseOptionalImageFlags(p, lineEnd, nx, ny, nz)) {
          errMsg = "Invalid atom format in line '" + std::string(line) + "'.";
          return false;
        }
        this->atomIds[idx] = id;
        this->moleculeIds[idx] = mol;
        this->atomTypes[idx] = type;
        chargeVec[idx] = charge;
        this->atomX[idx] = x;
        this->atomY[idx] = y;
        this->atomZ[idx] = z;
        this->atomNx[idx] = nx;
        this->atomNy[idx] = ny;
        this->atomNz[idx] = nz;
        return true;
      });
    return;
  }

  if (primaryStyle == AtomStyle::ANGLE || primaryStyle == AtomStyle::BOND ||
      primaryStyle == AtomStyle::MOLECULAR) {
    source.executeSectionParsing(
      this->nAtoms,
      "atoms",
      [this](const size_t idx,
             const std::string_view line,
             std::string& errMsg) -> bool {
        const char* p = line.data();
        const char* const lineEnd = p + line.size();
        int64_t id = 0;
        int mol = 0;
        int type = 0;
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        int nx = 0;
        int ny = 0;
        int nz = 0;
        if (!pylimer_tools::utils::parseNumericToken(p, lineEnd, id) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, mol) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, type) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, x) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, y) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, z) ||
            !parseOptionalImageFlags(p, lineEnd, nx, ny, nz)) {
          errMsg = "Invalid atom format in line '" + std::string(line) + "'.";
          return false;
        }
        this->atomIds[idx] = id;
        this->moleculeIds[idx] = mol;
        this->atomTypes[idx] = type;
        this->atomX[idx] = x;
        this->atomY[idx] = y;
        this->atomZ[idx] = z;
        this->atomNx[idx] = nx;
        this->atomNy[idx] = ny;
        this->atomNz[idx] = nz;
        return true;
      });
    return;
  }

  if (primaryStyle == AtomStyle::ATOMIC) {
    source.executeSectionParsing(
      this->nAtoms,
      "atoms",
      [this](const size_t idx,
             const std::string_view line,
             std::string& errMsg) -> bool {
        const char* p = line.data();
        const char* const lineEnd = p + line.size();
        int64_t id = 0;
        int type = 0;
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        int nx = 0;
        int ny = 0;
        int nz = 0;
        if (!pylimer_tools::utils::parseNumericToken(p, lineEnd, id) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, type) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, x) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, y) ||
            !pylimer_tools::utils::parseNumericToken(p, lineEnd, z) ||
            !parseOptionalImageFlags(p, lineEnd, nx, ny, nz)) {
          errMsg = "Invalid atom format in line '" + std::string(line) + "'.";
          return false;
        }
        this->atomIds[idx] = id;
        this->atomTypes[idx] = type;
        this->atomX[idx] = x;
        this->atomY[idx] = y;
        this->atomZ[idx] = z;
        this->atomNx[idx] = nx;
        this->atomNy[idx] = ny;
        this->atomNz[idx] = nz;
        return true;
      });
    return;
  }

  std::vector<ColumnPlan> columns;
  columns.reserve(descriptor.fields.size());
  for (const FT fieldType : descriptor.fields) {
    if (fieldType == FT::CC1) {
      const int nSpecies = std::max(1, tdpdSpeciesCount);
      for (int s = 1; s <= nSpecies; ++s) {
        std::vector<double>& vec =
          this->additionalAtomData["cc" + std::to_string(s)];
        vec.resize(nAtomsSz);
        columns.push_back(ColumnPlan{ FT::CC1, &vec });
      }
      continue;
    }
    if (fieldType == FT::CC2) {
      continue;
    }
    const char* const key = AtomFieldDescriptor::getExtraFieldKey(fieldType);
    if (key != nullptr) {
      std::vector<double>& vec = this->additionalAtomData[key];
      vec.resize(nAtomsSz);
      columns.push_back(ColumnPlan{ fieldType, &vec });
    } else {
      columns.push_back(ColumnPlan{ fieldType, nullptr });
    }
  }

  const size_t numFields = columns.size();
  const int minRequiredFields = static_cast<int>(numFields) - 3;
  const int fullRequiredFields = static_cast<int>(numFields);

  source.executeSectionParsing(
    this->nAtoms,
    "atoms",
    [this, &columns, numFields, minRequiredFields, fullRequiredFields](
      const size_t idx,
      const std::string_view line,
      std::string& errMsg) -> bool {
      const char* p = line.data();
      const char* const lineEnd = p + line.size();
      int resFound = 0;

      for (size_t f = 0; f < numFields; ++f) {
        if (columns[f].extraVec != nullptr) {
          double val = 0.0;
          if (!pylimer_tools::utils::parseNumericToken(
                p,
                lineEnd,
                val,
                pylimer_tools::utils::FloatParsePolicy::ALLOW_NAN)) {
            break;
          }
          (*columns[f].extraVec)[idx] = val;
          ++resFound;
          continue;
        }

        bool ok = false;
        switch (columns[f].type) {
          case FT::ATOM_ID: {
            int64_t val = 0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomIds[idx] = val;
            }
            break;
          }
          case FT::MOLECULE_ID: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->moleculeIds[idx] = val;
            }
            break;
          }
          case FT::ATOM_TYPE: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomTypes[idx] = val;
            }
            break;
          }
          case FT::X: {
            double val = 0.0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomX[idx] = val;
            }
            break;
          }
          case FT::Y: {
            double val = 0.0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomY[idx] = val;
            }
            break;
          }
          case FT::Z: {
            double val = 0.0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomZ[idx] = val;
            }
            break;
          }
          case FT::NX: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomNx[idx] = val;
            }
            break;
          }
          case FT::NY: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomNy[idx] = val;
            }
            break;
          }
          case FT::NZ: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, val);
            if (ok) {
              this->atomNz[idx] = val;
            }
            break;
          }
          default:
            break;
        }
        if (!ok) {
          break;
        }
        ++resFound;
      }

      const std::string_view remaining(p, static_cast<size_t>(lineEnd - p));
      if ((resFound != minRequiredFields && resFound != fullRequiredFields) ||
          pylimer_tools::utils::hasRemainingTokens(remaining)) {
        errMsg = "Invalid atom format in line '" + std::string(line) +
                 "': parsed " + std::to_string(resFound) + " fields.";
        return false;
      }
      return true;
    });
}

void
DataFileParser::readBonds(DataInputSource& source)
{
  if (this->nBonds <= 0) {
    return;
  }
  const size_t nBondsSz = static_cast<size_t>(this->nBonds);
  this->bondIds.resize(nBondsSz);
  this->bondTypes.resize(nBondsSz);
  this->bondFrom.resize(nBondsSz);
  this->bondTo.resize(nBondsSz);

  source.executeSectionParsing(
    this->nBonds,
    "bonds",
    [this](const size_t idx,
           const std::string_view line,
           std::string& errMsg) -> bool {
      const char* p = line.data();
      const char* const lineEnd = p + line.size();
      int64_t bondId = 0;
      int64_t newBondFrom = 0;
      int64_t newBondTo = 0;
      int bondType = 0;
      const bool ok =
        pylimer_tools::utils::parseNumericToken(p, lineEnd, bondId) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, bondType) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newBondFrom) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newBondTo) &&
        !pylimer_tools::utils::hasRemainingTokens(
          std::string_view(p, static_cast<size_t>(lineEnd - p)));
      if (!ok) {
        errMsg = "Invalid bond line '" + std::string(line) + "'.";
        return false;
      }
      this->bondIds[idx] = bondId;
      this->bondTypes[idx] = bondType;
      this->bondFrom[idx] = newBondFrom;
      this->bondTo[idx] = newBondTo;
      return true;
    });
}

void
DataFileParser::readAngles(DataInputSource& source)
{
  if (this->nAngles <= 0) {
    return;
  }
  const size_t nAnglesSz = static_cast<size_t>(this->nAngles);
  this->angleIds.resize(nAnglesSz);
  this->angleTypes.resize(nAnglesSz);
  this->angleFrom.resize(nAnglesSz);
  this->angleVia.resize(nAnglesSz);
  this->angleTo.resize(nAnglesSz);

  source.executeSectionParsing(
    this->nAngles,
    "angles",
    [this](const size_t idx,
           const std::string_view line,
           std::string& errMsg) -> bool {
      const char* p = line.data();
      const char* const lineEnd = p + line.size();
      int64_t newAngleId = 0;
      int64_t newAngleFrom = 0;
      int64_t newAngleVia = 0;
      int64_t newAngleTo = 0;
      int newAngleType = 0;
      const bool ok =
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleId) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleType) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleFrom) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleVia) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleTo) &&
        !pylimer_tools::utils::hasRemainingTokens(
          std::string_view(p, static_cast<size_t>(lineEnd - p)));
      if (!ok) {
        errMsg = "Invalid angle line '" + std::string(line) + "'.";
        return false;
      }
      this->angleIds[idx] = newAngleId;
      this->angleTypes[idx] = newAngleType;
      this->angleFrom[idx] = newAngleFrom;
      this->angleVia[idx] = newAngleVia;
      this->angleTo[idx] = newAngleTo;
      return true;
    });
}

void
DataFileParser::readDihedralAngles(DataInputSource& source)
{
  if (this->nDihedralAngles <= 0) {
    return;
  }
  const size_t nDihedralsSz = static_cast<size_t>(this->nDihedralAngles);
  this->dihedralAngleIds.resize(nDihedralsSz);
  this->dihedralAngleTypes.resize(nDihedralsSz);
  this->dihedralAngleFrom.resize(nDihedralsSz);
  this->dihedralAngleVia1.resize(nDihedralsSz);
  this->dihedralAngleVia2.resize(nDihedralsSz);
  this->dihedralAngleTo.resize(nDihedralsSz);

  source.executeSectionParsing(
    this->nDihedralAngles,
    "dihedral angles",
    [this](const size_t idx,
           const std::string_view line,
           std::string& errMsg) -> bool {
      const char* p = line.data();
      const char* const lineEnd = p + line.size();
      int64_t newAngleId = 0;
      int64_t newAngleFrom = 0;
      int64_t newAngleVia1 = 0;
      int64_t newAngleVia2 = 0;
      int64_t newAngleTo = 0;
      int newAngleType = 0;
      const bool ok =
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleId) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleType) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleFrom) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleVia1) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleVia2) &&
        pylimer_tools::utils::parseNumericToken(p, lineEnd, newAngleTo) &&
        !pylimer_tools::utils::hasRemainingTokens(
          std::string_view(p, static_cast<size_t>(lineEnd - p)));
      if (!ok) {
        errMsg = "Invalid dihedral angle line '" + std::string(line) + "'.";
        return false;
      }
      this->dihedralAngleIds[idx] = newAngleId;
      this->dihedralAngleTypes[idx] = newAngleType;
      this->dihedralAngleFrom[idx] = newAngleFrom;
      this->dihedralAngleVia1[idx] = newAngleVia1;
      this->dihedralAngleVia2[idx] = newAngleVia2;
      this->dihedralAngleTo[idx] = newAngleTo;
      return true;
    });
}

void
DataFileParser::readVelocities(DataInputSource& source,
                               const int extraVelocityCols,
                               std::vector<int64_t>& pendingVelAtomIds,
                               std::vector<double>& pendingVx,
                               std::vector<double>& pendingVy,
                               std::vector<double>& pendingVz,
                               int& pendingExtraVelCols)
{
  if (this->nAtoms <= 0) {
    return;
  }

  const size_t nAtomsSz = static_cast<size_t>(this->nAtoms);
  const bool atomsAlreadyRead = (this->atomIds.size() == nAtomsSz);

  const auto parseVelocityLine =
    [extraVelocityCols, atomsAlreadyRead](const std::string_view line,
                                          int64_t& atomId,
                                          double& vx,
                                          double& vy,
                                          double& vz,
                                          int& lineExtraCols,
                                          std::string& errMsg) -> bool {
    const char* p = line.data();
    const char* const lineEnd = p + line.size();
    bool ok = pylimer_tools::utils::parseNumericToken(p, lineEnd, atomId) &&
              pylimer_tools::utils::parseNumericToken(p, lineEnd, vx) &&
              pylimer_tools::utils::parseNumericToken(p, lineEnd, vy) &&
              pylimer_tools::utils::parseNumericToken(p, lineEnd, vz);
    lineExtraCols = 0;
    if (ok) {
      if (atomsAlreadyRead) {
        if (extraVelocityCols > 0 &&
            pylimer_tools::utils::hasRemainingTokens(
              std::string_view(p, static_cast<size_t>(lineEnd - p)))) {
          double ignoredExtra = 0.0;
          for (int c = 0; c < extraVelocityCols && ok; ++c) {
            ok =
              pylimer_tools::utils::parseNumericToken(p, lineEnd, ignoredExtra);
            if (ok) {
              ++lineExtraCols;
            }
          }
        }
      } else {
        double ignoredExtra = 0.0;
        while (pylimer_tools::utils::hasRemainingTokens(
          std::string_view(p, static_cast<size_t>(lineEnd - p)))) {
          if (!pylimer_tools::utils::parseNumericToken(
                p, lineEnd, ignoredExtra)) {
            ok = false;
            break;
          }
          ++lineExtraCols;
        }
      }
    }
    ok = ok && !pylimer_tools::utils::hasRemainingTokens(
                 std::string_view(p, static_cast<size_t>(lineEnd - p)));
    if (!ok) {
      errMsg = "Invalid velocity line '" + std::string(line) + "'.";
      return false;
    }
    return true;
  };

  if (!atomsAlreadyRead) {
    pendingVelAtomIds.resize(nAtomsSz);
    pendingVx.resize(nAtomsSz);
    pendingVy.resize(nAtomsSz);
    pendingVz.resize(nAtomsSz);
    std::vector<int> lineExtraColsVec(nAtomsSz, 0);

    source.executeSectionParsing(
      this->nAtoms,
      "velocities",
      [&parseVelocityLine,
       &pendingVelAtomIds,
       &pendingVx,
       &pendingVy,
       &pendingVz,
       &lineExtraColsVec](const size_t idx,
                          const std::string_view line,
                          std::string& errMsg) -> bool {
        return parseVelocityLine(line,
                                 pendingVelAtomIds[idx],
                                 pendingVx[idx],
                                 pendingVy[idx],
                                 pendingVz[idx],
                                 lineExtraColsVec[idx],
                                 errMsg);
      });

    pendingExtraVelCols = lineExtraColsVec[0];
    for (size_t k = 1; k < nAtomsSz; ++k) {
      RUNTIME_EXP_IFN(lineExtraColsVec[k] == pendingExtraVelCols,
                      "Inconsistent velocity column count in Velocities "
                      "section.");
    }
    return;
  }

  std::vector<int64_t> parsedAtomIds(nAtomsSz);
  std::vector<double> parsedVx(nAtomsSz);
  std::vector<double> parsedVy(nAtomsSz);
  std::vector<double> parsedVz(nAtomsSz);

  source.executeSectionParsing(
    this->nAtoms,
    "velocities",
    [&parseVelocityLine, &parsedAtomIds, &parsedVx, &parsedVy, &parsedVz](
      const size_t idx,
      const std::string_view line,
      std::string& errMsg) -> bool {
      int ignoredLineExtra = 0;
      return parseVelocityLine(line,
                               parsedAtomIds[idx],
                               parsedVx[idx],
                               parsedVy[idx],
                               parsedVz[idx],
                               ignoredLineExtra,
                               errMsg);
    });

  const bool inOrder = (parsedAtomIds == this->atomIds);

  if (inOrder) {
    this->additionalAtomData["vx"] = std::move(parsedVx);
    this->additionalAtomData["vy"] = std::move(parsedVy);
    this->additionalAtomData["vz"] = std::move(parsedVz);
    return;
  }

  std::unordered_map<int64_t, size_t> atomIdToIdx;
  atomIdToIdx.reserve(nAtomsSz);
  for (size_t k = 0; k < nAtomsSz; ++k) {
    atomIdToIdx.emplace(this->atomIds[k], k);
  }

  std::vector<double> orderedVx(nAtomsSz, 0.0);
  std::vector<double> orderedVy(nAtomsSz, 0.0);
  std::vector<double> orderedVz(nAtomsSz, 0.0);
  std::vector<uint8_t> seen(nAtomsSz, 0);

  for (size_t k = 0; k < nAtomsSz; ++k) {
    const int64_t atomId = parsedAtomIds[k];
    const std::unordered_map<int64_t, size_t>::const_iterator it =
      atomIdToIdx.find(atomId);
    RUNTIME_EXP_IFN(it != atomIdToIdx.end(),
                    "Velocity entry references unknown atom ID " +
                      std::to_string(atomId) + ".");
    const size_t targetIdx = it->second;
    orderedVx[targetIdx] = parsedVx[k];
    orderedVy[targetIdx] = parsedVy[k];
    orderedVz[targetIdx] = parsedVz[k];
    seen[targetIdx] = 1;
  }

  for (size_t k = 0; k < nAtomsSz; ++k) {
    RUNTIME_EXP_IFN(seen[k] != 0,
                    "Missing velocity entry for atom ID " +
                      std::to_string(this->atomIds[k]) + ".");
  }

  this->additionalAtomData["vx"] = std::move(orderedVx);
  this->additionalAtomData["vy"] = std::move(orderedVy);
  this->additionalAtomData["vz"] = std::move(orderedVz);
}

void
DataFileParser::finalizePendingVelocities(
  const std::vector<int64_t>& pendingVelAtomIds,
  const std::vector<double>& pendingVx,
  const std::vector<double>& pendingVy,
  const std::vector<double>& pendingVz,
  const int pendingExtraVelCols,
  const int expectedExtraVelCols)
{
  const size_t nAtomsSz = this->atomIds.size();
  RUNTIME_EXP_IFN(pendingVelAtomIds.size() == nAtomsSz,
                  "Mismatch between velocity count and atom count.");
  RUNTIME_EXP_IFN(
    pendingExtraVelCols <= 0 || pendingExtraVelCols == expectedExtraVelCols,
    "Invalid velocity column count (" +
      std::to_string(4 + pendingExtraVelCols) + ") for atom style (expected 4" +
      (expectedExtraVelCols > 0
         ? (" or " + std::to_string(4 + expectedExtraVelCols))
         : std::string()) +
      ").");

  const bool inOrder = (pendingVelAtomIds == this->atomIds);
  if (inOrder) {
    this->additionalAtomData["vx"] = pendingVx;
    this->additionalAtomData["vy"] = pendingVy;
    this->additionalAtomData["vz"] = pendingVz;
    return;
  }

  std::unordered_map<int64_t, size_t> atomIdToIdx;
  atomIdToIdx.reserve(nAtomsSz);
  for (size_t i = 0; i < nAtomsSz; ++i) {
    atomIdToIdx.emplace(pendingVelAtomIds[i], i);
  }

  std::vector<double> orderedVx(nAtomsSz, 0.0);
  std::vector<double> orderedVy(nAtomsSz, 0.0);
  std::vector<double> orderedVz(nAtomsSz, 0.0);
  for (size_t i = 0; i < nAtomsSz; ++i) {
    const std::unordered_map<int64_t, size_t>::const_iterator it =
      atomIdToIdx.find(this->atomIds[i]);
    RUNTIME_EXP_IFN(it != atomIdToIdx.end(),
                    "Missing velocity entry for atom ID " +
                      std::to_string(this->atomIds[i]) + ".");
    const size_t realIdx = it->second;
    orderedVx[i] = pendingVx[realIdx];
    orderedVy[i] = pendingVy[realIdx];
    orderedVz[i] = pendingVz[realIdx];
  }

  this->additionalAtomData["vx"] = std::move(orderedVx);
  this->additionalAtomData["vy"] = std::move(orderedVy);
  this->additionalAtomData["vz"] = std::move(orderedVz);
}
} // namespace pylimer_tools::utils
