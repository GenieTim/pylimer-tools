#include "DumpFileParser.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cassert>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <fstream> // std::ifstream
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pylimer_tools::utils {
namespace {
  constexpr size_t DUMP_SCAN_BUFFER_SIZE = 256 * 1024;

  enum class DumpAtomField
  {
    ID,
    TYPE,
    X,
    XU,
    XS,
    XSU,
    Y,
    YU,
    YS,
    YSU,
    Z,
    ZU,
    ZS,
    ZSU,
    IX,
    IY,
    IZ,
    EXTRA
  };

  struct DumpAtomColumn
  {
    DumpAtomField field;
    std::vector<double>* extraVec = nullptr;
  };

  DumpAtomField parseDumpAtomField(const std::string_view name)
  {
    if (name == "id") {
      return DumpAtomField::ID;
    }
    if (name == "type") {
      return DumpAtomField::TYPE;
    }
    if (name == "x") {
      return DumpAtomField::X;
    }
    if (name == "xu") {
      return DumpAtomField::XU;
    }
    if (name == "xs") {
      return DumpAtomField::XS;
    }
    if (name == "xsu") {
      return DumpAtomField::XSU;
    }
    if (name == "y") {
      return DumpAtomField::Y;
    }
    if (name == "yu") {
      return DumpAtomField::YU;
    }
    if (name == "ys") {
      return DumpAtomField::YS;
    }
    if (name == "ysu") {
      return DumpAtomField::YSU;
    }
    if (name == "z") {
      return DumpAtomField::Z;
    }
    if (name == "zu") {
      return DumpAtomField::ZU;
    }
    if (name == "zs") {
      return DumpAtomField::ZS;
    }
    if (name == "zsu") {
      return DumpAtomField::ZSU;
    }
    if (name == "ix") {
      return DumpAtomField::IX;
    }
    if (name == "iy") {
      return DumpAtomField::IY;
    }
    if (name == "iz") {
      return DumpAtomField::IZ;
    }
    return DumpAtomField::EXTRA;
  }

  inline bool isUpperToken(const std::string_view token)
  {
    for (const char c : token) {
      if (!std::isupper(static_cast<unsigned char>(c))) {
        return false;
      }
    }
    return true;
  }

  std::pair<std::string, std::vector<std::string>> parseDumpHeader(
    std::string_view headerView)
  {
    headerView = pylimer_tools::utils::trimWhitespaceView(headerView);
    if (headerView.starts_with("ITEM:")) {
      headerView.remove_prefix(std::string_view("ITEM:").size());
    } else {
      headerView = std::string_view();
    }
    headerView = pylimer_tools::utils::trimWhitespaceView(headerView);
    const std::vector<std::string_view> tokens =
      pylimer_tools::utils::splitWhitespaceView(headerView);

    std::string newHeader;
    std::vector<std::string> columns;
    if (tokens.empty()) {
      return { newHeader, columns };
    }

    if (tokens.size() >= 3 && tokens[0] == "NUMBER" && tokens[1] == "OF" &&
        tokens[2] == "ATOMS") {
      newHeader = "NUMBER OF ATOMS";
      return { newHeader, columns };
    }
    if (tokens.size() >= 2 && tokens[0] == "BOX" && tokens[1] == "BOUNDS") {
      newHeader = "BOX BOUNDS";
      return { newHeader, columns };
    }
    if (tokens[0] == "ATOMS" || tokens[0] == "ENTRIES") {
      newHeader = std::string(tokens[0]);
      columns.reserve(tokens.size() - 1);
      for (size_t i = 1; i < tokens.size(); ++i) {
        columns.emplace_back(tokens[i]);
      }
      return { newHeader, columns };
    }
    if (tokens[0] == "TIMESTEP" || tokens[0] == "TIME" ||
        tokens[0] == "UNITS") {
      newHeader = std::string(tokens[0]);
      return { newHeader, columns };
    }

    // Unknown header: stop appending to section key at the first non-uppercase
    // token.
    size_t colStart = 0;
    for (; colStart < tokens.size(); ++colStart) {
      if (!isUpperToken(tokens[colStart])) {
        break;
      }
      if (!newHeader.empty()) {
        newHeader.push_back(' ');
      }
      newHeader.append(tokens[colStart]);
    }
    columns.reserve(tokens.size() - colStart);
    for (size_t i = colStart; i < tokens.size(); ++i) {
      columns.emplace_back(tokens[i]);
    }
    return { newHeader, columns };
  }

  inline std::string_view trimDumpKeyView(const std::string_view line)
  {
    return pylimer_tools::utils::trimLineOmitCommentAndWhitespaceView(line);
  }

  inline bool nextNonEmptyDumpDataLine(std::ifstream& file,
                                       std::string& rawLine,
                                       std::string_view& cleanedView)
  {
    while (std::getline(file, rawLine)) {
      cleanedView = trimDumpKeyView(rawLine);
      if (!cleanedView.empty()) {
        return true;
      }
    }
    cleanedView = std::string_view();
    return false;
  }

  inline bool lineMatchesKey(const std::string_view line,
                             const std::string& key)
  {
    const size_t keyLen = key.size();
    const size_t lineLen = line.size();
    if (lineLen < keyLen) {
      return false;
    }
    if (lineLen == keyLen) {
      return std::memcmp(line.data(), key.data(), keyLen) == 0;
    }
    const char first = line[0];
    if (first != key[0] && first != ' ' && first != '\t' && first != '\r' &&
        first != '\n' && first != '\f' && first != '\v') {
      return false;
    }
    return trimDumpKeyView(line) == key;
  }

  inline bool parseBoxBoundsLine(const std::string_view line,
                                 const bool isTriclinic,
                                 double& lo,
                                 double& hi,
                                 double& tilt)
  {
    std::string_view cursor = line;
    if (!pylimer_tools::utils::parseNumericToken(cursor, lo) ||
        !pylimer_tools::utils::parseNumericToken(cursor, hi)) {
      return false;
    }
    if (isTriclinic && !pylimer_tools::utils::parseNumericToken(cursor, tilt)) {
      return false;
    }
    if (pylimer_tools::utils::hasRemainingTokens(cursor)) {
      return false;
    }
    return true;
  }
} // namespace

// rule of five:
// 1. destructor
DumpFileParser::~DumpFileParser()
{
  this->finish();
};

// 2. copy constructor
DumpFileParser::DumpFileParser(const DumpFileParser& src)
  : filePath(src.filePath)
  , newGroupKey(src.newGroupKey)
  , currentLine(src.currentLine)
  , nrOfGroups(src.nrOfGroups)
  , data(src.data)
  , headerColMap(src.headerColMap)
  , frameHeaderColMap(src.frameHeaderColMap)
  , groupPosMap(src.groupPosMap)
  , frameStartPos(src.frameStartPos)
{
  if (!src.filePath.empty() && src.file.is_open()) {
    this->file.open(src.filePath, std::ios::binary);
    if (this->file.is_open() && !this->groupPosMap.empty()) {
      this->file.seekg(this->groupPosMap.at(0));
    }
  }
};

// 3. copy assignment operator (copy-and-swap via noexcept move assignment)
DumpFileParser&
DumpFileParser::operator=(const DumpFileParser& src)
{
  if (this == &src) {
    return *this;
  }
  DumpFileParser copy(src);
  *this = std::move(copy);
  return *this;
};

/**
 * @brief Initialize the parser to read from a certain file path
 *
 * @param filePath Path to the dump file to index and read
 */
DumpFileParser::DumpFileParser(const std::string& filePath)
{
  if (!std::filesystem::exists(filePath)) {
    throw std::invalid_argument("File to read (" + filePath +
                                ") does not exist.");
  }
  this->filePath = filePath;

  this->openFile();
}

/**
 * @brief Read a group by its index
 *
 * Useful for not having to read all universes at once if only interested in
 * one. Position of groups is determined using tellg()/byte offsets, whereas the
 * recorded position is sought again using seekg().
 *
 * @param i the index of the group to read
 */
void
DumpFileParser::readGroupByIdx(const size_t i)
{
  this->readNGroups(i, 1);
}

/**
 * @brief Get the nr of groups
 *
 * @return size_t
 */
size_t
DumpFileParser::getLength() const
{
  return this->nrOfGroups;
}

void
DumpFileParser::mergeHeaderColumns(const std::string& headerKey,
                                   const std::vector<std::string>& cols)
{
  const std::map<std::string, std::vector<std::string>>::iterator it =
    this->headerColMap.find(headerKey);
  if (it == this->headerColMap.end()) {
    this->headerColMap.emplace(headerKey, cols);
    return;
  }
  std::vector<std::string>& existing = it->second;
  for (const std::string& col : cols) {
    if (std::find(existing.begin(), existing.end(), col) == existing.end()) {
      existing.push_back(col);
    }
  }
}

/**
 * @brief Check whether a header key exists
 *
 * @param headerKey
 * @return bool
 */
bool
DumpFileParser::hasKey(const std::string& headerKey) const
{
  if (this->headerColMap.empty()) {
    throw std::invalid_argument("Cannot check for header '" + headerKey +
                                "' without reading a group first.");
  }
  return pylimer_tools::utils::map_has_key(this->headerColMap, headerKey);
}

/**
 * @brief Check whether a header key has a certain column
 *
 * @param headerKey
 * @param column
 * @return bool
 */
bool
DumpFileParser::keyHasColumn(const std::string& headerKey,
                             const std::string& column) const
{
  if (this->headerColMap.empty()) {
    throw std::invalid_argument("Cannot check for column '" + column +
                                "' without reading a group first.");
  }
  const std::map<std::string, std::vector<std::string>>::const_iterator it =
    this->headerColMap.find(headerKey);
  if (it == this->headerColMap.end()) {
    throw std::invalid_argument(headerKey + " is not a key in dataItem.");
  }
  const std::vector<std::string>& cols = it->second;
  return std::find(cols.begin(), cols.end(), column) != cols.end();
}

/**
 * @brief Check whether a header key has a certain column three times
 *
 * @param headerKey the key to check
 * @param dirPraefix the praefix in front of the "x", "y" and "z" of the
 * column
 * @param dirSuffix the suffix behind the "x", "y" and "z" of the column
 * @return bool
 */
bool
DumpFileParser::keyHasDirectionalColumn(const std::string& headerKey,
                                        const std::string& dirPraefix,
                                        const std::string& dirSuffix) const
{
  return this->keyHasColumn(headerKey, dirPraefix + "x" + dirSuffix) &&
         this->keyHasColumn(headerKey, dirPraefix + "y" + dirSuffix) &&
         this->keyHasColumn(headerKey, dirPraefix + "z" + dirSuffix);
}

/**
 * @brief Read N timesteps
 *
 * @param start the index to start at reading
 * @param N the nr of groups to read; a negative value results in all groups
 * being read.
 */
void
DumpFileParser::readNGroups(const size_t start, const int N)
{
  this->ensureFileOpen();

  if (start >= this->getLength() ||
      (N != -1 &&
       (N < 0 || (start + static_cast<size_t>(N)) > this->getLength()))) {
    throw std::invalid_argument(
      "Cannot read from outside the length of the "
      "dump file. Tried to read from " +
      std::to_string(start) + " to " + std::to_string(N) + " for a file with " +
      std::to_string(this->getLength()) + " time-steps.");
  }

  if (N == 0) {
    return;
  }

  if (this->file.eof() || this->file.fail()) {
    this->file.clear();
  }
  this->file.seekg(this->groupPosMap.at(start));

  size_t groupsRead = 0;
  std::map<std::string, std::vector<std::string>> currentFrameCols;
  std::pair<std::string, std::vector<std::string>> parsedInitial =
    parseDumpHeader(this->newGroupKey);
  std::string currentKey = parsedInitial.first;
  size_t currentNrOfExpectedGroups = parsedInitial.second.size();
  this->mergeHeaderColumns(currentKey, parsedInitial.second);
  currentFrameCols.insert_or_assign(currentKey,
                                    std::move(parsedInitial.second));

  data_item_t dataItem;
  std::string line = this->currentLine;
  int linesRead = 0;

  while (std::getline(this->file, line)) {
    linesRead += 1;
    line = std::string(trimDumpKeyView(line));
    if (line.empty()) {
      continue;
    }

    if (line == this->newGroupKey) {
      this->data.insert_or_assign(start + groupsRead, std::move(dataItem));
      this->frameHeaderColMap.insert_or_assign(start + groupsRead,
                                               std::move(currentFrameCols));
      groupsRead += 1;
      dataItem.clear();
      currentFrameCols.clear();
      if (N > 0 && groupsRead >= static_cast<size_t>(N)) {
        break;
      }

      std::pair<std::string, std::vector<std::string>> parsed =
        parseDumpHeader(line);
      currentKey = std::move(parsed.first);
      currentNrOfExpectedGroups = parsed.second.size();
      this->mergeHeaderColumns(currentKey, parsed.second);
      currentFrameCols.insert_or_assign(currentKey, std::move(parsed.second));
      continue;
    }

    if (pylimer_tools::utils::startsWith(line, "ITEM:")) {
      std::pair<std::string, std::vector<std::string>> parsed =
        parseDumpHeader(line);
      currentKey = std::move(parsed.first);
      currentNrOfExpectedGroups = parsed.second.size();
      this->mergeHeaderColumns(currentKey, parsed.second);
      currentFrameCols.insert_or_assign(currentKey, std::move(parsed.second));
      dataItem[currentKey];
    } else {
      dataItem[currentKey].emplace_back(line, currentNrOfExpectedGroups);
    }
  }

  if (!dataItem.empty()) {
    this->data.insert_or_assign(start + groupsRead, std::move(dataItem));
    this->frameHeaderColMap.insert_or_assign(start + groupsRead,
                                             std::move(currentFrameCols));
    groupsRead += 1;
  }
  if (N != -1 && groupsRead != static_cast<size_t>(N)) {
    throw std::runtime_error("Failed to read " + std::to_string(N) + ", read " +
                             std::to_string(groupsRead) + " groups on " +
                             std::to_string(linesRead) + " lines.");
  }
};

std::vector<long int>
DumpFileParser::readTimeSteps()
{
  return this->readDumpFileSections(ReadableDumpFileSections::TIMESTEP)
    .timesteps;
};

std::vector<pylimer_tools::entities::Box>
DumpFileParser::readBoxes()
{
  return this->readDumpFileSections(ReadableDumpFileSections::BOX).boxes;
};

std::vector<std::vector<pylimer_tools::entities::Atom>>
DumpFileParser::readAtoms()
{
  return this->readDumpFileSections(ReadableDumpFileSections::ATOM).atoms;
};

ReadDumpFileSections
DumpFileParser::readDumpFileSections(
  const ReadableDumpFileSections sectionsToRead)
{
  return this->readDumpFileSections(sectionsToRead, 0, this->getLength());
}

ReadDumpFileSections
DumpFileParser::readDumpFileSections(
  const ReadableDumpFileSections sectionsToRead,
  const size_t startFrame,
  const size_t numFrames,
  const std::optional<pylimer_tools::entities::Box>& fallbackBox)
{
  ReadDumpFileSections results;
  const size_t totalFrames = this->getLength();
  if (totalFrames == 0) {
    if (startFrame == 0 && numFrames == 0) {
      return results;
    }
    throw std::invalid_argument("Cannot read frames from an empty dump file.");
  }
  if (startFrame >= totalFrames || numFrames > (totalFrames - startFrame)) {
    throw std::invalid_argument(
      "Frame range starting at " + std::to_string(startFrame) + " with " +
      std::to_string(numFrames) + " frames is out of bounds for file with " +
      std::to_string(totalFrames) + " frames.");
  }
  if (numFrames == 0) {
    return results;
  }

  this->ensureFileOpen();
  if (this->file.eof() || this->file.fail()) {
    this->file.clear();
  }
  this->file.seekg(this->frameStartPos.at(startFrame));

  const bool readTimestep =
    hasFlag(sectionsToRead, ReadableDumpFileSections::TIMESTEP);
  const bool readBox = hasFlag(sectionsToRead, ReadableDumpFileSections::BOX);
  const bool readAtom = hasFlag(sectionsToRead, ReadableDumpFileSections::ATOM);
  const bool readExtraAtom =
    hasFlag(sectionsToRead, ReadableDumpFileSections::EXTRA_ATOM);
  const bool needAtomSection = readAtom || readExtraAtom;

  if (readAtom) {
    results.atoms.reserve(numFrames);
    results.hasAtomIdColumn.reserve(numFrames);
    results.hasAtomTypeColumn.reserve(numFrames);
    results.hasAtomPositionColumns.reserve(numFrames);
  }
  if (readExtraAtom) {
    results.extraAtomsData.reserve(numFrames);
  }
  if (readBox) {
    results.boxes.reserve(numFrames);
  }
  if (readTimestep) {
    results.timesteps.reserve(numFrames);
  }

  std::string line = this->currentLine;
  int numAtoms = 0;
  bool hasNumAtoms = false;
  bool frameHasTimestep = false;
  bool frameHasBox = false;
  bool frameHasAtoms = false;
  size_t framesCompleted = 0;
  bool inFrame = false;
  std::optional<pylimer_tools::entities::Box> currentFrameBox;

  const auto finalizeCurrentFrame = [&]() {
    if (!inFrame) {
      return;
    }
    RUNTIME_EXP_IFN(!readTimestep || frameHasTimestep,
                    "Dump frame is missing ITEM: TIMESTEP section.");
    if (readBox && !frameHasBox) {
      RUNTIME_EXP_IFN(fallbackBox.has_value(),
                      "Dump frame is missing ITEM: BOX BOUNDS section.");
      results.boxes.push_back(*fallbackBox);
      frameHasBox = true;
    }
    RUNTIME_EXP_IFN(!needAtomSection || frameHasAtoms,
                    "Dump frame is missing ITEM: ATOMS section.");
    framesCompleted += 1;
  };

  while (std::getline(this->file, line)) {
    const std::string_view trimmedHeader = trimDumpKeyView(line);
    if (!this->newGroupKey.empty() && trimmedHeader == this->newGroupKey) {
      if (inFrame) {
        finalizeCurrentFrame();
        if (framesCompleted >= numFrames) {
          inFrame = false;
          break;
        }
      }
      inFrame = true;
      numAtoms = 0;
      hasNumAtoms = false;
      frameHasTimestep = false;
      frameHasBox = false;
      frameHasAtoms = false;
      currentFrameBox.reset();
    }

    if (trimmedHeader.starts_with("ITEM: TIMESTEP") && readTimestep) {
      std::string_view cleanedLine;
      RUNTIME_EXP_IFN(nextNonEmptyDumpDataLine(this->file, line, cleanedLine),
                      "File ended before reading an indicated time-step.");
      long int timestep = 0;
      RUNTIME_EXP_IFN(
        pylimer_tools::utils::parseNumericToken(cleanedLine, timestep) &&
          !pylimer_tools::utils::hasRemainingTokens(cleanedLine),
        "Could not parse timestep from line '" + line + "'.");
      results.timesteps.push_back(timestep);
      frameHasTimestep = true;
    } else if (trimmedHeader.starts_with("ITEM: BOX BOUNDS") &&
               (readBox || readAtom)) {
      const std::string_view boxHeaderRest =
        pylimer_tools::utils::trimWhitespaceView(
          trimmedHeader.substr(std::string_view("ITEM: BOX BOUNDS").size()));
      const std::vector<std::string_view> boxTokens =
        pylimer_tools::utils::splitWhitespaceView(boxHeaderRest);
      const bool isTriclinic = boxTokens.size() >= 3 && boxTokens[0] == "xy" &&
                               boxTokens[1] == "xz" && boxTokens[2] == "yz";

      double loX = 0.0, hiX = 0.0, xy = 0.0;
      double loY = 0.0, hiY = 0.0, xz = 0.0;
      double loZ = 0.0, hiZ = 0.0, yz = 0.0;
      std::string_view cleanedBoundsLine;

      RUNTIME_EXP_IFN(
        nextNonEmptyDumpDataLine(this->file, line, cleanedBoundsLine),
        "File ended before box could be read");
      RUNTIME_EXP_IFN(
        parseBoxBoundsLine(cleanedBoundsLine, isTriclinic, loX, hiX, xy),
        "Could not read the expected two box coords");
      RUNTIME_EXP_IFN(
        nextNonEmptyDumpDataLine(this->file, line, cleanedBoundsLine),
        "File ended before reading box bounds of all three coordinates");
      RUNTIME_EXP_IFN(
        parseBoxBoundsLine(cleanedBoundsLine, isTriclinic, loY, hiY, xz),
        "Could not read the expected two box coords");
      RUNTIME_EXP_IFN(
        nextNonEmptyDumpDataLine(this->file, line, cleanedBoundsLine),
        "File ended before reading box bounds of all three coordinates");
      RUNTIME_EXP_IFN(
        parseBoxBoundsLine(cleanedBoundsLine, isTriclinic, loZ, hiZ, yz),
        "Could not read the expected two box coords");

      double xLo = loX;
      double xHi = hiX;
      double yLo = loY;
      double yHi = hiY;
      const double zLo = loZ;
      const double zHi = hiZ;
      if (isTriclinic) {
        // Convert LAMMPS dump bounding-box bounds to orthogonal sub-box bounds
        xLo = loX - std::min({ 0.0, xy, xz, xy + xz });
        xHi = hiX - std::max({ 0.0, xy, xz, xy + xz });
        yLo = loY - std::min(0.0, yz);
        yHi = hiY - std::max(0.0, yz);
      }

      const pylimer_tools::entities::Box frameBox =
        isTriclinic
          ? pylimer_tools::entities::Box(
              xLo, xHi, yLo, yHi, zLo, zHi, xy, xz, yz)
          : pylimer_tools::entities::Box(xLo, xHi, yLo, yHi, zLo, zHi);
      currentFrameBox = frameBox;
      if (readBox) {
        results.boxes.push_back(frameBox);
        frameHasBox = true;
      }
    } else if (trimmedHeader.starts_with("ITEM: NUMBER OF ATOMS") &&
               needAtomSection) {
      std::string_view cleanedLine;
      RUNTIME_EXP_IFN(nextNonEmptyDumpDataLine(this->file, line, cleanedLine),
                      "File ended before num atoms could be read");
      RUNTIME_EXP_IFN(
        pylimer_tools::utils::parseNumericToken(cleanedLine, numAtoms) &&
          !pylimer_tools::utils::hasRemainingTokens(cleanedLine) &&
          numAtoms >= 0,
        "Could not parse valid number of atoms from line '" + line + "'.");
      hasNumAtoms = true;
    } else if (trimmedHeader.starts_with("ITEM: ATOMS") && needAtomSection) {
      constexpr std::string_view atomsPrefix = "ITEM: ATOMS";
      const std::string_view trimmedFormat =
        pylimer_tools::utils::trimWhitespaceView(
          trimmedHeader.substr(atomsPrefix.size()));

      bool isUnwrappedX = false, isUnwrappedY = false, isUnwrappedZ = false;
      bool isScaledX = false, isScaledY = false, isScaledZ = false;
      bool hasIdCol = false, hasTypeCol = false;
      bool hasXCol = false, hasYCol = false, hasZCol = false;
      std::vector<pylimer_tools::entities::Atom> localResults;
      if (readAtom && hasNumAtoms) {
        localResults.reserve(static_cast<size_t>(numAtoms));
      }
      std::unordered_map<std::string, std::vector<double>> localExtraAtomData;

      const bool useDefaultFastPath =
        (trimmedFormat == "id type x y z ix iy iz") && !readExtraAtom;
      std::vector<DumpAtomColumn> columns;
      if (useDefaultFastPath) {
        hasIdCol = true;
        hasTypeCol = true;
        hasXCol = true;
        hasYCol = true;
        hasZCol = true;
      } else {
        const std::vector<std::string_view> colViews =
          pylimer_tools::utils::splitWhitespaceView(trimmedFormat);
        columns.reserve(colViews.size());
        std::unordered_map<std::string, size_t> seenExtraColIdx;
        for (const std::string_view colView : colViews) {
          const DumpAtomField field = parseDumpAtomField(colView);
          switch (field) {
            case DumpAtomField::ID:
              hasIdCol = true;
              break;
            case DumpAtomField::TYPE:
              hasTypeCol = true;
              break;
            case DumpAtomField::X:
              hasXCol = true;
              isUnwrappedX = false;
              isScaledX = false;
              break;
            case DumpAtomField::XU:
              hasXCol = true;
              isUnwrappedX = true;
              isScaledX = false;
              break;
            case DumpAtomField::XS:
              hasXCol = true;
              isUnwrappedX = false;
              isScaledX = true;
              break;
            case DumpAtomField::XSU:
              hasXCol = true;
              isUnwrappedX = true;
              isScaledX = true;
              break;
            case DumpAtomField::Y:
              hasYCol = true;
              isUnwrappedY = false;
              isScaledY = false;
              break;
            case DumpAtomField::YU:
              hasYCol = true;
              isUnwrappedY = true;
              isScaledY = false;
              break;
            case DumpAtomField::YS:
              hasYCol = true;
              isUnwrappedY = false;
              isScaledY = true;
              break;
            case DumpAtomField::YSU:
              hasYCol = true;
              isUnwrappedY = true;
              isScaledY = true;
              break;
            case DumpAtomField::Z:
              hasZCol = true;
              isUnwrappedZ = false;
              isScaledZ = false;
              break;
            case DumpAtomField::ZU:
              hasZCol = true;
              isUnwrappedZ = true;
              isScaledZ = false;
              break;
            case DumpAtomField::ZS:
              hasZCol = true;
              isUnwrappedZ = false;
              isScaledZ = true;
              break;
            case DumpAtomField::ZSU:
              hasZCol = true;
              isUnwrappedZ = true;
              isScaledZ = true;
              break;
            default:
              break;
          }

          std::vector<double>* extraVec = nullptr;
          if (readExtraAtom) {
            const std::string colName(colView);
            const std::unordered_map<std::string, size_t>::const_iterator
              prevIt = seenExtraColIdx.find(colName);
            if (prevIt != seenExtraColIdx.end()) {
              columns[prevIt->second].extraVec = nullptr;
            }
            seenExtraColIdx[colName] = columns.size();
            extraVec = &localExtraAtomData[colName];
            if (hasNumAtoms) {
              extraVec->reserve(static_cast<size_t>(numAtoms));
            }
          }
          columns.push_back(DumpAtomColumn{ field, extraVec });
        }
      }

      const bool anyScaled = isScaledX || isScaledY || isScaledZ;
      const pylimer_tools::entities::Box* const activeBox =
        currentFrameBox.has_value()
          ? &(*currentFrameBox)
          : (fallbackBox.has_value() ? &(*fallbackBox) : nullptr);
      RUNTIME_EXP_IFN(
        !readAtom || !anyScaled || activeBox != nullptr,
        "Scaled atom coordinates require BOX BOUNDS in dump file.");
      const bool useTriclinicScaled =
        anyScaled && activeBox != nullptr && !activeBox->isOrthogonal();
      INVALIDARG_EXP_IFN(
        !readAtom || !useTriclinicScaled ||
          (isScaledX && isScaledY && isScaledZ),
        "Scaled atom coordinates in a triclinic box require all three axes "
        "(xs/ys/zs or xsu/ysu/zsu) to be scaled.");
      const double scaleX =
        (isScaledX && activeBox != nullptr) ? activeBox->getLx() : 1.0;
      const double scaleY =
        (isScaledY && activeBox != nullptr) ? activeBox->getLy() : 1.0;
      const double scaleZ =
        (isScaledZ && activeBox != nullptr) ? activeBox->getLz() : 1.0;
      const double offsetX =
        (isScaledX && activeBox != nullptr) ? activeBox->getLowX() : 0.0;
      const double offsetY =
        (isScaledY && activeBox != nullptr) ? activeBox->getLowY() : 0.0;
      const double offsetZ =
        (isScaledZ && activeBox != nullptr) ? activeBox->getLowZ() : 0.0;

      const auto parseAtomRow = [&](std::string_view rowView,
                                    const std::string& rawForErr) {
        const char* cursor = rowView.data();
        const char* const lineEnd = cursor + rowView.size();
        long int id = 0;
        int type = 1;
        double x = 0.0, y = 0.0, z = 0.0;
        int nx = 0, ny = 0, nz = 0;
        bool ok = true;

        if (useDefaultFastPath) {
          ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, id) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, type) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, x) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, y) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, z) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nx) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, ny) &&
               pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nz);
        } else {
          for (const DumpAtomColumn& col : columns) {
            double extraVal = 0.0;
            switch (col.field) {
              case DumpAtomField::ID:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, id);
                extraVal = static_cast<double>(id);
                break;
              case DumpAtomField::TYPE:
                ok = pylimer_tools::utils::parseNumericToken(
                  cursor, lineEnd, type);
                extraVal = static_cast<double>(type);
                break;
              case DumpAtomField::X:
              case DumpAtomField::XU:
              case DumpAtomField::XS:
              case DumpAtomField::XSU:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, x);
                extraVal = x;
                break;
              case DumpAtomField::Y:
              case DumpAtomField::YU:
              case DumpAtomField::YS:
              case DumpAtomField::YSU:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, y);
                extraVal = y;
                break;
              case DumpAtomField::Z:
              case DumpAtomField::ZU:
              case DumpAtomField::ZS:
              case DumpAtomField::ZSU:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, z);
                extraVal = z;
                break;
              case DumpAtomField::IX:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nx);
                extraVal = static_cast<double>(nx);
                break;
              case DumpAtomField::IY:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, ny);
                extraVal = static_cast<double>(ny);
                break;
              case DumpAtomField::IZ:
                ok =
                  pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nz);
                extraVal = static_cast<double>(nz);
                break;
              case DumpAtomField::EXTRA:
              default:
                ok = pylimer_tools::utils::parseNumericToken(
                  cursor, lineEnd, extraVal);
                break;
            }
            if (!ok) {
              break;
            }
            if (col.extraVec != nullptr) {
              col.extraVec->push_back(extraVal);
            }
          }
        }
        const std::string_view remaining(cursor,
                                         static_cast<size_t>(lineEnd - cursor));
        RUNTIME_EXP_IFN(ok &&
                          !pylimer_tools::utils::hasRemainingTokens(remaining),
                        "Failed to parse atom line '" + rawForErr + "'.");

        if (readAtom) {
          if (useTriclinicScaled) {
            const Eigen::Vector3d cart =
              activeBox->fromFractional(Eigen::Vector3d(x, y, z));
            localResults.emplace_back(id,
                                      type,
                                      cart[0],
                                      cart[1],
                                      cart[2],
                                      isUnwrappedX ? 0 : nx,
                                      isUnwrappedY ? 0 : ny,
                                      isUnwrappedZ ? 0 : nz);
          } else {
            localResults.emplace_back(id,
                                      type,
                                      offsetX + x * scaleX,
                                      offsetY + y * scaleY,
                                      offsetZ + z * scaleZ,
                                      isUnwrappedX ? 0 : nx,
                                      isUnwrappedY ? 0 : ny,
                                      isUnwrappedZ ? 0 : nz);
          }
        }
      };

      if (hasNumAtoms) {
        std::string_view cleanedAtomLine;
        for (int i = 0; i < numAtoms; ++i) {
          RUNTIME_EXP_IFN(
            nextNonEmptyDumpDataLine(this->file, line, cleanedAtomLine),
            "File ended before all atoms could be read");
          parseAtomRow(cleanedAtomLine, line);
        }
      } else {
        while (true) {
          const std::streampos posBeforeLine = this->file.tellg();
          if (!std::getline(this->file, line)) {
            break;
          }
          const std::string_view cleanedAtomLine = trimDumpKeyView(line);
          if (cleanedAtomLine.empty()) {
            continue;
          }
          if (cleanedAtomLine.starts_with("ITEM:")) {
            this->file.clear();
            this->file.seekg(posBeforeLine);
            break;
          }
          parseAtomRow(cleanedAtomLine, line);
        }
      }

      if (readAtom) {
        results.atoms.push_back(std::move(localResults));
        results.hasAtomIdColumn.push_back(hasIdCol);
        results.hasAtomTypeColumn.push_back(hasTypeCol);
        results.hasAtomPositionColumns.push_back(hasXCol && hasYCol && hasZCol);
      }
      if (readExtraAtom) {
        results.extraAtomsData.push_back(std::move(localExtraAtomData));
      }
      frameHasAtoms = true;
    }
  }

  if (inFrame) {
    finalizeCurrentFrame();
  }
  RUNTIME_EXP_IFN(framesCompleted == numFrames,
                  "Expected to read " + std::to_string(numFrames) +
                    " dump frames, but read " +
                    std::to_string(framesCompleted) + ".");

  // go back to the beginning of the file
  this->file.clear();
  if (!this->groupPosMap.empty()) {
    this->file.seekg(this->groupPosMap.at(0));
  }

  return results;
};

void
DumpFileParser::ensureFileOpen()
{
  if (this->file.is_open()) {
    return;
  }
  if (this->filePath.empty()) {
    throw std::runtime_error("Cannot read from closed file.");
  }
  if (this->groupPosMap.empty()) {
    this->openFile();
    return;
  }
  this->file.open(this->filePath, std::ios::binary);
  if (!this->file.is_open()) {
    throw std::runtime_error("Failed to reopen file '" + this->filePath + "'.");
  }
}

void
DumpFileParser::rewind()
{
  this->ensureFileOpen();

  if (this->file.eof() || this->file.fail()) {
    this->file.clear();
  }
  this->file.seekg(0, std::ios::beg);
}

void
DumpFileParser::openFile()
{
  this->file.open(this->filePath, std::ios::binary);

  if (!this->file.is_open()) {
    throw std::invalid_argument("File to read ('" + this->filePath +
                                "'): failed to open.");
  }

  this->groupPosMap.clear();
  this->frameStartPos.clear();

  std::vector<char> buffer(DUMP_SCAN_BUFFER_SIZE);
  std::string carry;
  std::streamoff chunkStartOffset = 0;
  bool foundFirstKey = false;
  size_t groupsFound = 0;

  while (this->file) {
    this->file.read(buffer.data(),
                    static_cast<std::streamsize>(DUMP_SCAN_BUFFER_SIZE));
    const std::streamsize bytesRead = this->file.gcount();
    if (bytesRead <= 0) {
      break;
    }

    const char* ptr = buffer.data();
    const char* const end = buffer.data() + bytesRead;

    while (ptr < end) {
      const char* const newline = static_cast<const char*>(
        std::memchr(ptr, '\n', static_cast<size_t>(end - ptr)));
      if (newline == nullptr) {
        carry.append(ptr, static_cast<size_t>(end - ptr));
        break;
      }

      std::string_view lineView;
      if (carry.empty()) {
        lineView = std::string_view(ptr, static_cast<size_t>(newline - ptr));
      } else {
        carry.append(ptr, static_cast<size_t>(newline - ptr));
        lineView = std::string_view(carry);
      }

      const std::streamoff newlineOffset =
        chunkStartOffset + (newline - buffer.data());
      const std::streampos lineStartPos = static_cast<std::streampos>(
        newlineOffset - static_cast<std::streamoff>(lineView.size()));
      const std::streampos nextLinePos =
        static_cast<std::streampos>(newlineOffset + 1);

      if (!foundFirstKey) {
        const std::string_view trimmed = trimDumpKeyView(lineView);
        if (!trimmed.empty()) {
          // new group key: key for a new timestep (group)
          this->newGroupKey.assign(trimmed.data(), trimmed.size());
          this->currentLine = this->newGroupKey;
          // record position of index to jump back at some point
          this->groupPosMap.emplace(0, nextLinePos);
          this->frameStartPos.push_back(lineStartPos);
          foundFirstKey = true;
        }
      } else if (lineMatchesKey(lineView, this->newGroupKey)) {
        // new timestep
        groupsFound += 1;
        this->groupPosMap.emplace(groupsFound, nextLinePos);
        this->frameStartPos.push_back(lineStartPos);
      }

      if (!carry.empty()) {
        carry.clear();
      }
      ptr = newline + 1;
    }

    chunkStartOffset += bytesRead;
  }

  if (!carry.empty()) {
    const std::streampos lineStartPos = static_cast<std::streampos>(
      chunkStartOffset - static_cast<std::streamoff>(carry.size()));
    const std::streampos eofPos = static_cast<std::streampos>(chunkStartOffset);
    if (!foundFirstKey) {
      const std::string_view trimmed = trimDumpKeyView(carry);
      if (!trimmed.empty()) {
        this->newGroupKey.assign(trimmed.data(), trimmed.size());
        this->currentLine = this->newGroupKey;
        this->groupPosMap.emplace(0, eofPos);
        this->frameStartPos.push_back(lineStartPos);
        foundFirstKey = true;
      }
    } else if (lineMatchesKey(carry, this->newGroupKey)) {
      groupsFound += 1;
      this->groupPosMap.emplace(groupsFound, eofPos);
      this->frameStartPos.push_back(lineStartPos);
    }
  }

  if (!foundFirstKey) {
    this->newGroupKey.clear();
    this->currentLine.clear();
    this->nrOfGroups = 0;
    this->groupPosMap.emplace(0, static_cast<std::streampos>(0));
  } else {
    this->nrOfGroups = groupsFound + 1;
  }
  // reset position to start of first group
  this->file.clear();
  this->file.seekg(this->groupPosMap.at(0));
}

/**
 * @brief Forget the data at a certain index
 *
 * @param index
 */
void
DumpFileParser::forgetAt(const size_t index)
{
  if (pylimer_tools::utils::map_has_key(this->data, index)) {
    this->data.erase(index);
  }
  if (pylimer_tools::utils::map_has_key(this->frameHeaderColMap, index)) {
    this->frameHeaderColMap.erase(index);
  }
};

/**
 * @brief Read all frames in the dump file and close the stream.
 */
void
DumpFileParser::read()
{
  if (this->getLength() == 0) {
    this->finish();
    return;
  }
  this->data.reserve(this->getLength());
  this->readNGroups(0, -1);
  this->finish();
}

void
DumpFileParser::finish()
{
  if (this->file.is_open()) {
    this->file.close();
  }
}
}
