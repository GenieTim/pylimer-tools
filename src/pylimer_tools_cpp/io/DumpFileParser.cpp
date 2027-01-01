#include "DumpFileParser.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include "ChunkedLineReader.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <map>
#include <mutex>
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
  constexpr size_t PARALLEL_DUMP_ATOM_THRESHOLD = 10000;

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
      if (tokens.size() >= 5 && tokens[2] == "xy" && tokens[3] == "xz" &&
          tokens[4] == "yz") {
        columns = { "xy", "xz", "yz" };
      }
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

  inline bool nextNonEmptyDumpDataLineView(const char*& cursor,
                                           const char* const end,
                                           std::string_view& cleanedView)
  {
    std::string_view rawLine;
    while (pylimer_tools::utils::nextLineView(cursor, end, rawLine)) {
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

  template<typename T>
  inline T byteSwapValue(const T val) noexcept
  {
    std::array<std::byte, sizeof(T)> bytes =
      std::bit_cast<std::array<std::byte, sizeof(T)>>(val);
    std::ranges::reverse(bytes);
    return std::bit_cast<T>(bytes);
  }

  /**
   * @brief Convert the bounds of the bounding box of a triclinic cell, as
   * written to dump files by LAMMPS, to the box itself.
   */
  pylimer_tools::entities::Box boxFromTriclinicBounds(const double xLoBound,
                                                      const double xHiBound,
                                                      const double yLoBound,
                                                      const double yHiBound,
                                                      const double zLo,
                                                      const double zHi,
                                                      const double xy,
                                                      const double xz,
                                                      const double yz)
  {
    return pylimer_tools::entities::Box(
      xLoBound - std::min({ 0.0, xy, xz, xy + xz }),
      xHiBound - std::max({ 0.0, xy, xz, xy + xz }),
      yLoBound - std::min(0.0, yz),
      yHiBound - std::max(0.0, yz),
      zLo,
      zHi,
      xy,
      xz,
      yz);
  }

  /**
   * @brief Typed reads on top of `Derived::readSome(char*, size_t)`, which
   * returns fewer bytes than requested only at the end of the data.
   */
  template<typename Derived>
  struct BinaryReaderBase
  {
    size_t offset = 0;

    explicit BinaryReaderBase(const size_t startOffset)
      : offset(startOffset)
    {
    }

    /**
     * @return false if there is no further frame
     */
    bool readFirstFrameWord(int64_t& outVal)
    {
      std::array<char, sizeof(int64_t)> raw{};
      const size_t got = this->derived().readSome(raw.data(), raw.size());
      if (got == 0) {
        return false;
      }
      if (got < raw.size()) {
        throwUnexpectedEnd("timestep/magic");
      }
      outVal = std::bit_cast<int64_t>(raw);
      return true;
    }

    template<typename T>
    T readPod(const bool swapEndian, const char* const context)
    {
      std::array<char, sizeof(T)> raw{};
      if (this->derived().readSome(raw.data(), raw.size()) != raw.size()) {
        throwUnexpectedEnd(context);
      }
      const T val = std::bit_cast<T>(raw);
      return swapEndian ? byteSwapValue(val) : val;
    }

    std::string readString(const size_t len, const char* const context)
    {
      std::string out(len, '\0');
      if (this->derived().readSome(out.data(), len) != len) {
        throwUnexpectedEnd(context);
      }
      while (!out.empty() && out.back() == '\0') {
        out.pop_back();
      }
      return out;
    }

  private:
    Derived& derived() { return static_cast<Derived&>(*this); }

    [[noreturn]] static void throwUnexpectedEnd(const char* const context)
    {
      throw std::runtime_error(
        std::string("Unexpected end of binary dump file while reading ") +
        context + ".");
    }
  };

  struct MappedBinaryReader : BinaryReaderBase<MappedBinaryReader>
  {
    const char* cursor = nullptr;
    const char* end = nullptr;

    MappedBinaryReader(const char* const start,
                       const char* const stop,
                       const size_t startOffset = 0)
      : BinaryReaderBase<MappedBinaryReader>(startOffset)
      , cursor(start)
      , end(stop)
    {
    }

    void pushBack(const char* const /* data */, const size_t len)
    {
      this->cursor -= len;
      this->offset -= len;
    }

    size_t readSome(char* const dst, const size_t maxBytes)
    {
      const size_t avail = static_cast<size_t>(this->end - this->cursor);
      const size_t got = std::min(maxBytes, avail);
      if (got > 0) {
        std::memcpy(dst, this->cursor, got);
        this->cursor += got;
        this->offset += got;
      }
      return got;
    }

    /**
     * @brief Advance by the given number of bytes, without copying them.
     */
    const char* readChunkBytes(const size_t nBytes)
    {
      const char* const ptr = this->cursor;
      this->skipBytes(nBytes);
      return ptr;
    }

    void skipBytes(const size_t nBytes)
    {
      if (static_cast<size_t>(this->end - this->cursor) < nBytes) {
        throw std::runtime_error(
          "Unexpected EOF inside binary dump atom chunk.");
      }
      this->cursor += nBytes;
      this->offset += nBytes;
    }
  };

  bool hasBinaryExtension(const std::string& filePath)
  {
    return endsWithCaseInsensitive(filePath, ".bin") ||
           endsWithCaseInsensitive(filePath, ".lammpsbin");
  }

  bool detectBinaryDump(const std::string& filePath,
                        const char* const data,
                        const size_t size)
  {
    if (size == 0 || data == nullptr) {
      return false;
    }
    if (size >= 17) {
      int64_t tag = 0;
      std::memcpy(&tag, data, sizeof(int64_t));
      const int64_t swappedTag = byteSwapValue(tag);
      if ((tag == -9 || swappedTag == -9) &&
          std::memcmp(data + 8, "DUMPMAGIC", 9) == 0) {
        return true;
      }
    }
    if (hasBinaryExtension(filePath)) {
      if (size >= 5 && std::memcmp(data, "ITEM:", 5) == 0) {
        return false;
      }
      return true;
    }
    const size_t inspectLen = std::min<size_t>(size, 512);
    for (size_t i = 0; i < inspectLen; ++i) {
      const unsigned char uc = static_cast<unsigned char>(data[i]);
      if (uc == '\0' || uc == 0x7F ||
          (uc < 0x20 && uc != '\t' && uc != '\r' && uc != '\n' && uc != '\f' &&
           uc != '\v')) {
        return true;
      }
    }
    return false;
  }

  std::vector<std::string> resolveBinaryColumnNames(
    const int sizeOne,
    const std::string& magicColumns,
    const std::vector<std::string>& userOverride)
  {
    if (!magicColumns.empty()) {
      const std::vector<std::string_view> toks =
        pylimer_tools::utils::splitWhitespaceView(magicColumns);
      std::vector<std::string> cols;
      cols.reserve(toks.size());
      for (const std::string_view t : toks) {
        cols.emplace_back(t);
      }
      return cols;
    }
    if (!userOverride.empty() &&
        static_cast<int>(userOverride.size()) == sizeOne) {
      return userOverride;
    }
    if (sizeOne == 3) {
      return { "x", "y", "z" };
    }
    if (sizeOne == 5) {
      return { "id", "type", "x", "y", "z" };
    }
    if (sizeOne == 8) {
      return { "id", "type", "x", "y", "z", "ix", "iy", "iz" };
    }
    const std::vector<std::string> baseCols = { "id", "type", "x",  "y",
                                                "z",  "ix",   "iy", "iz" };
    std::vector<std::string> cols;
    cols.reserve(static_cast<size_t>(std::max(0, sizeOne)));
    const int nBase = (sizeOne >= 8) ? 8 : std::min(sizeOne, 5);
    for (int i = 0; i < nBase; ++i) {
      cols.push_back(baseCols[static_cast<size_t>(i)]);
    }
    for (int i = nBase; i < sizeOne; ++i) {
      cols.push_back("col_" + std::to_string(i));
    }
    return cols;
  }

  struct BinaryFrameHeader
  {
    int64_t timestep = 0;
    int64_t nAtoms = 0;
    int32_t triclinic = 0;
    pylimer_tools::entities::Box box{ 1.0, 1.0, 1.0 };
    int32_t sizeOne = 0;
    int32_t nChunk = 0;
    bool swapEndian = false;
    std::string columnsStr{};
  };

  struct AtomColumnPlan
  {
    std::vector<DumpAtomColumn> columns;
    bool useDefaultFastPath = false;
    bool hasIdCol = false;
    bool hasTypeCol = false;
    bool hasXCol = false;
    bool hasYCol = false;
    bool hasZCol = false;
    std::array<bool, 3> hasImageCol = { false, false, false };
    bool isUnwrappedX = false;
    bool isUnwrappedY = false;
    bool isUnwrappedZ = false;
    bool isScaledX = false;
    bool isScaledY = false;
    bool isScaledZ = false;
    bool anyScaled = false;
    bool useTriclinicScaled = false;
    double scaleX = 1.0;
    double scaleY = 1.0;
    double scaleZ = 1.0;
    double offsetX = 0.0;
    double offsetY = 0.0;
    double offsetZ = 0.0;
    const pylimer_tools::entities::Box* activeBox = nullptr;
  };

  bool needsAtomSection(const ReadableDumpFileSections sections)
  {
    return hasFlag(sections, ReadableDumpFileSections::ATOM) ||
           hasFlag(sections, ReadableDumpFileSections::EXTRA_ATOM) ||
           hasFlag(sections, ReadableDumpFileSections::EXTRA_ATOM_ONLY);
  }

  AtomColumnPlan buildAtomColumnPlan(
    const std::vector<std::string_view>& colViews,
    const ReadableDumpFileSections sectionsToRead,
    const bool checkDefaultFastPath,
    const std::string_view trimmedFormat,
    const pylimer_tools::entities::Box* const activeBox,
    const size_t reserveExtraSize,
    std::unordered_map<std::string, std::vector<double>>& extraProps)
  {
    const bool readAtom =
      hasFlag(sectionsToRead, ReadableDumpFileSections::ATOM);
    const bool readExtraAtom =
      hasFlag(sectionsToRead, ReadableDumpFileSections::EXTRA_ATOM);
    const bool readExtraAtomOnly =
      hasFlag(sectionsToRead, ReadableDumpFileSections::EXTRA_ATOM_ONLY);

    AtomColumnPlan plan;
    plan.activeBox = activeBox;

    if (checkDefaultFastPath && trimmedFormat == "id type x y z ix iy iz" &&
        !readExtraAtom) {
      plan.useDefaultFastPath = true;
      plan.hasIdCol = true;
      plan.hasTypeCol = true;
      plan.hasXCol = true;
      plan.hasYCol = true;
      plan.hasZCol = true;
      plan.hasImageCol[0] = true;
      plan.hasImageCol[1] = true;
      plan.hasImageCol[2] = true;
      return plan;
    }

    plan.columns.reserve(colViews.size());
    std::unordered_map<std::string, size_t> seenExtraColIdx;
    for (const std::string_view colView : colViews) {
      const DumpAtomField field = parseDumpAtomField(colView);
      switch (field) {
        case DumpAtomField::ID:
          plan.hasIdCol = true;
          break;
        case DumpAtomField::TYPE:
          plan.hasTypeCol = true;
          break;
        case DumpAtomField::X:
          plan.hasXCol = true;
          plan.isUnwrappedX = false;
          plan.isScaledX = false;
          break;
        case DumpAtomField::XU:
          plan.hasXCol = true;
          plan.isUnwrappedX = true;
          plan.isScaledX = false;
          break;
        case DumpAtomField::XS:
          plan.hasXCol = true;
          plan.isUnwrappedX = false;
          plan.isScaledX = true;
          break;
        case DumpAtomField::XSU:
          plan.hasXCol = true;
          plan.isUnwrappedX = true;
          plan.isScaledX = true;
          break;
        case DumpAtomField::Y:
          plan.hasYCol = true;
          plan.isUnwrappedY = false;
          plan.isScaledY = false;
          break;
        case DumpAtomField::YU:
          plan.hasYCol = true;
          plan.isUnwrappedY = true;
          plan.isScaledY = false;
          break;
        case DumpAtomField::YS:
          plan.hasYCol = true;
          plan.isUnwrappedY = false;
          plan.isScaledY = true;
          break;
        case DumpAtomField::YSU:
          plan.hasYCol = true;
          plan.isUnwrappedY = true;
          plan.isScaledY = true;
          break;
        case DumpAtomField::Z:
          plan.hasZCol = true;
          plan.isUnwrappedZ = false;
          plan.isScaledZ = false;
          break;
        case DumpAtomField::ZU:
          plan.hasZCol = true;
          plan.isUnwrappedZ = true;
          plan.isScaledZ = false;
          break;
        case DumpAtomField::ZS:
          plan.hasZCol = true;
          plan.isUnwrappedZ = false;
          plan.isScaledZ = true;
          break;
        case DumpAtomField::ZSU:
          plan.hasZCol = true;
          plan.isUnwrappedZ = true;
          plan.isScaledZ = true;
          break;
        case DumpAtomField::IX:
          plan.hasImageCol[0] = true;
          break;
        case DumpAtomField::IY:
          plan.hasImageCol[1] = true;
          break;
        case DumpAtomField::IZ:
          plan.hasImageCol[2] = true;
          break;
        default:
          break;
      }

      std::vector<double>* extraVec = nullptr;
      const bool storeAsExtra =
        readExtraAtom || (readExtraAtomOnly && field == DumpAtomField::EXTRA);
      if (storeAsExtra) {
        const std::string colName(colView);
        const std::unordered_map<std::string, size_t>::const_iterator prevIt =
          seenExtraColIdx.find(colName);
        if (prevIt != seenExtraColIdx.end()) {
          plan.columns[prevIt->second].extraVec = nullptr;
        }
        seenExtraColIdx[colName] = plan.columns.size();
        extraVec = &extraProps[colName];
        if (reserveExtraSize > 0) {
          extraVec->reserve(reserveExtraSize);
        }
      }
      plan.columns.push_back(DumpAtomColumn{ field, extraVec });
    }

    plan.anyScaled = plan.isScaledX || plan.isScaledY || plan.isScaledZ;
    RUNTIME_EXP_IFN(!readAtom || !plan.anyScaled || activeBox != nullptr,
                    "Scaled atom coordinates require BOX BOUNDS in dump file.");
    plan.useTriclinicScaled =
      plan.anyScaled && activeBox != nullptr && !activeBox->isOrthogonal();
    INVALIDARG_EXP_IFN(
      !readAtom || !plan.useTriclinicScaled ||
        (plan.isScaledX && plan.isScaledY && plan.isScaledZ),
      "Scaled atom coordinates in a triclinic box require all three axes "
      "(xs/ys/zs or xsu/ysu/zsu) to be scaled.");
    plan.scaleX =
      (plan.isScaledX && activeBox != nullptr) ? activeBox->getLx() : 1.0;
    plan.scaleY =
      (plan.isScaledY && activeBox != nullptr) ? activeBox->getLy() : 1.0;
    plan.scaleZ =
      (plan.isScaledZ && activeBox != nullptr) ? activeBox->getLz() : 1.0;
    plan.offsetX =
      (plan.isScaledX && activeBox != nullptr) ? activeBox->getLowX() : 0.0;
    plan.offsetY =
      (plan.isScaledY && activeBox != nullptr) ? activeBox->getLowY() : 0.0;
    plan.offsetZ =
      (plan.isScaledZ && activeBox != nullptr) ? activeBox->getLowZ() : 0.0;

    return plan;
  }

  inline void storeSoAAtomValues(const AtomColumnPlan& plan,
                                 const size_t rowIdx,
                                 const pylimer_tools::entities::AtomId id,
                                 const int32_t type,
                                 const double x,
                                 const double y,
                                 const double z,
                                 const int32_t nx,
                                 const int32_t ny,
                                 const int32_t nz,
                                 DumpFrameSoA& out)
  {
    out.ids[rowIdx] = id;
    out.types[rowIdx] = type;
    const Eigen::Index base = static_cast<Eigen::Index>(rowIdx) * 3;
    if (plan.useTriclinicScaled) {
      const Eigen::Vector3d cart =
        plan.activeBox->fromFractional(Eigen::Vector3d(x, y, z));
      out.coords[base] = cart[0];
      out.coords[base + 1] = cart[1];
      out.coords[base + 2] = cart[2];
    } else {
      out.coords[base] = plan.offsetX + x * plan.scaleX;
      out.coords[base + 1] = plan.offsetY + y * plan.scaleY;
      out.coords[base + 2] = plan.offsetZ + z * plan.scaleZ;
    }
    out.nx[rowIdx] = plan.isUnwrappedX ? 0 : nx;
    out.ny[rowIdx] = plan.isUnwrappedY ? 0 : ny;
    out.nz[rowIdx] = plan.isUnwrappedZ ? 0 : nz;
  }

  bool parseTextAtomRowAt(const AtomColumnPlan& plan,
                          const std::string_view rowView,
                          const size_t rowIdx,
                          const bool readAtom,
                          DumpFrameSoA& out,
                          std::string& errMsg)
  {
    const char* cursor = rowView.data();
    const char* const lineEnd = cursor + rowView.size();
    int64_t id = 0;
    int type = 1;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
    bool ok = true;

    if (plan.useDefaultFastPath) {
      ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, id) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, type) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, x) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, y) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, z) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nx) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, ny) &&
           pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nz);
    } else {
      for (const DumpAtomColumn& col : plan.columns) {
        double extraVal = 0.0;
        switch (col.field) {
          case DumpAtomField::ID:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, id);
            extraVal = static_cast<double>(id);
            break;
          case DumpAtomField::TYPE:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, type);
            extraVal = static_cast<double>(type);
            break;
          case DumpAtomField::X:
          case DumpAtomField::XU:
          case DumpAtomField::XS:
          case DumpAtomField::XSU:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, x);
            extraVal = x;
            break;
          case DumpAtomField::Y:
          case DumpAtomField::YU:
          case DumpAtomField::YS:
          case DumpAtomField::YSU:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, y);
            extraVal = y;
            break;
          case DumpAtomField::Z:
          case DumpAtomField::ZU:
          case DumpAtomField::ZS:
          case DumpAtomField::ZSU:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, z);
            extraVal = z;
            break;
          case DumpAtomField::IX:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nx);
            extraVal = static_cast<double>(nx);
            break;
          case DumpAtomField::IY:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, ny);
            extraVal = static_cast<double>(ny);
            break;
          case DumpAtomField::IZ:
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, nz);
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
          (*col.extraVec)[rowIdx] = extraVal;
        }
      }
    }

    const std::string_view remaining(cursor,
                                     static_cast<size_t>(lineEnd - cursor));
    if (!ok || pylimer_tools::utils::hasRemainingTokens(remaining)) {
      errMsg = "Failed to parse atom line '" + std::string(rowView) + "'.";
      return false;
    }

    if (readAtom) {
      storeSoAAtomValues(plan,
                         rowIdx,
                         static_cast<pylimer_tools::entities::AtomId>(id),
                         static_cast<int32_t>(type),
                         x,
                         y,
                         z,
                         static_cast<int32_t>(nx),
                         static_cast<int32_t>(ny),
                         static_cast<int32_t>(nz),
                         out);
    }
    return true;
  }

  void copyColumnInfo(const AtomColumnPlan& plan, DumpFrameSoA& result)
  {
    result.hasAtomIdColumn = plan.hasIdCol;
    result.hasAtomTypeColumn = plan.hasTypeCol;
    result.hasAtomPositionColumns =
      plan.hasXCol && plan.hasYCol && plan.hasZCol;
    result.hasImageFlagColumns = plan.hasImageCol;
    result.isCoordUnwrapped = { plan.isUnwrappedX,
                                plan.isUnwrappedY,
                                plan.isUnwrappedZ };
  }

  /**
   * @brief Resize all per-atom arrays that get read to `nRows`, keeping the
   * rows read so far.
   */
  void resizeAtomRows(const AtomColumnPlan& plan,
                      const size_t nRows,
                      const bool readAtom,
                      DumpFrameSoA& out)
  {
    if (readAtom) {
      out.ids.resize(nRows);
      out.types.resize(nRows);
      out.coords.conservativeResize(static_cast<Eigen::Index>(nRows) * 3);
      out.nx.resize(nRows, 0);
      out.ny.resize(nRows, 0);
      out.nz.resize(nRows, 0);
    }
    for (const DumpAtomColumn& col : plan.columns) {
      if (col.extraVec != nullptr) {
        col.extraVec->resize(nRows);
      }
    }
  }

  /**
   * @brief Read the atom rows of a frame that does not state its number of
   * atoms, up to the next "ITEM:" line or the end of the frame.
   *
   * @param nextLine `bool(std::string_view&)`, provides the next raw line
   * @param pushBackLine `void(std::string_view)`, returns the "ITEM:" line that
   * ended the section
   */
  template<typename NextLine, typename PushBackLine>
  void parseUncountedAtomRows(const AtomColumnPlan& plan,
                              const bool readAtom,
                              DumpFrameSoA& out,
                              NextLine&& nextLine,
                              PushBackLine&& pushBackLine)
  {
    constexpr size_t initialCapacity = 1024;
    size_t capacity = 0;
    size_t nRows = 0;
    std::string errMsg;
    std::string_view lineView;
    while (nextLine(lineView)) {
      const std::string_view row = trimDumpKeyView(lineView);
      if (row.empty()) {
        continue;
      }
      if (row.starts_with("ITEM:")) {
        pushBackLine(lineView);
        break;
      }
      if (nRows == capacity) {
        // grow geometrically: Eigen itself would reallocate for every row
        capacity = std::max(initialCapacity, 2 * capacity);
        resizeAtomRows(plan, capacity, readAtom, out);
      }
      if (!parseTextAtomRowAt(plan, row, nRows, readAtom, out, errMsg)) {
        throw std::runtime_error(errMsg);
      }
      ++nRows;
    }
    resizeAtomRows(plan, nRows, readAtom, out);
  }

  std::string formatDoubleForTokenizer(const double v)
  {
    std::string out;
    appendDoubleGeneral(out, v, 17);
    return out;
  }

  constexpr size_t COMPRESSED_INDEX_BUFFER_SIZE = 4 * 1024 * 1024;

  bool nextNonEmptyDumpLine(ChunkedLineReader& reader,
                            std::string_view& cleanedOut)
  {
    std::string_view rawLine;
    while (reader.nextRawLine(rawLine)) {
      cleanedOut = trimDumpKeyView(rawLine);
      if (!cleanedOut.empty()) {
        return true;
      }
    }
    cleanedOut = std::string_view();
    return false;
  }

  struct StreamBinaryReader : BinaryReaderBase<StreamBinaryReader>
  {
    CompressedInputStream& stream;
    std::vector<char>& chunkBuffer;
    std::vector<char> prefetch;
    size_t prefetchPos = 0;

    /**
     * @param buffer backs the results of readChunkBytes(), passed by the caller
     * so that it can be reused
     */
    StreamBinaryReader(CompressedInputStream& source,
                       std::vector<char>& buffer,
                       const size_t startOffset)
      : BinaryReaderBase<StreamBinaryReader>(startOffset)
      , stream(source)
      , chunkBuffer(buffer)
    {
    }

    void pushBack(const char* const data, const size_t len)
    {
      if (len == 0) {
        return;
      }
      if (this->prefetchPos == this->prefetch.size()) {
        this->prefetch.assign(data, data + len);
        this->prefetchPos = 0;
      } else {
        std::vector<char> merged;
        merged.reserve(len + (this->prefetch.size() - this->prefetchPos));
        merged.insert(merged.end(), data, data + len);
        merged.insert(merged.end(),
                      this->prefetch.begin() +
                        static_cast<std::ptrdiff_t>(this->prefetchPos),
                      this->prefetch.end());
        this->prefetch.swap(merged);
        this->prefetchPos = 0;
      }
      this->offset -= len;
    }

    size_t readSome(char* const dst, const size_t maxBytes)
    {
      size_t got = 0;
      if (this->prefetchPos < this->prefetch.size()) {
        const size_t fromPrefetch =
          std::min(maxBytes, this->prefetch.size() - this->prefetchPos);
        std::memcpy(
          dst, this->prefetch.data() + this->prefetchPos, fromPrefetch);
        this->prefetchPos += fromPrefetch;
        if (this->prefetchPos == this->prefetch.size()) {
          this->prefetch.clear();
          this->prefetchPos = 0;
        }
        got += fromPrefetch;
      }
      while (got < maxBytes) {
        const size_t n = this->stream.read(dst + got, maxBytes - got);
        if (n == 0) {
          break;
        }
        got += n;
      }
      this->offset += got;
      return got;
    }

    void skipBytes(const size_t nBytes)
    {
      size_t remaining = nBytes;
      if (this->prefetchPos < this->prefetch.size()) {
        const size_t fromPrefetch =
          std::min(remaining, this->prefetch.size() - this->prefetchPos);
        this->prefetchPos += fromPrefetch;
        if (this->prefetchPos == this->prefetch.size()) {
          this->prefetch.clear();
          this->prefetchPos = 0;
        }
        remaining -= fromPrefetch;
        this->offset += fromPrefetch;
      }
      if (remaining > 0) {
        this->stream.skip(remaining);
        this->offset += remaining;
      }
    }

    const char* readChunkBytes(const size_t nBytes)
    {
      if (this->chunkBuffer.size() < nBytes) {
        this->chunkBuffer.resize(nBytes);
      }
      if (this->readSome(this->chunkBuffer.data(), nBytes) != nBytes) {
        throw std::runtime_error(
          "Unexpected EOF inside binary dump atom chunk.");
      }
      return this->chunkBuffer.data();
    }
  };

  template<typename Reader>
  BinaryFrameHeader parseBinaryFrameHeaderFromReader(Reader& reader,
                                                     const int64_t firstBigInt)
  {
    BinaryFrameHeader hdr;
    bool hasMagic = false;
    int32_t revision = 0;

    // files with a magic string start with its negated length
    constexpr int64_t maxMagicLen = 64;
    const int64_t swappedFirst = byteSwapValue(firstBigInt);
    const int64_t negatedMagicLen =
      (firstBigInt < 0 && firstBigInt >= -maxMagicLen) ? firstBigInt
                                                       : swappedFirst;
    if (negatedMagicLen < 0 && negatedMagicLen >= -maxMagicLen) {
      const size_t magicLen = static_cast<size_t>(-negatedMagicLen);
      std::array<char, static_cast<size_t>(maxMagicLen)> magicBuf{};
      const size_t got = reader.readSome(magicBuf.data(), magicLen);
      if (got == magicLen &&
          std::string_view(magicBuf.data(), magicLen).starts_with("DUMP")) {
        hasMagic = true;
      } else {
        reader.pushBack(magicBuf.data(), got);
      }
    }

    if (hasMagic) {
      const int32_t rawEndian =
        reader.template readPod<int32_t>(false, "endian");
      if (rawEndian == 1) {
        hdr.swapEndian = false;
      } else if (byteSwapValue(rawEndian) == 1) {
        hdr.swapEndian = true;
      } else {
        throw std::runtime_error("Unsupported endianness in binary dump.");
      }
      revision = reader.template readPod<int32_t>(hdr.swapEndian, "revision");
      if (revision < 0 || revision > 2) {
        throw std::runtime_error("Unsupported binary dump revision " +
                                 std::to_string(revision) + ".");
      }
      hdr.timestep =
        reader.template readPod<int64_t>(hdr.swapEndian, "ntimestep");
      hdr.nAtoms = reader.template readPod<int64_t>(hdr.swapEndian, "natoms");
      hdr.triclinic =
        reader.template readPod<int32_t>(hdr.swapEndian, "triclinic");
    } else {
      hdr.timestep = firstBigInt;
      hdr.nAtoms = reader.template readPod<int64_t>(false, "natoms");
      hdr.triclinic = reader.template readPod<int32_t>(false, "triclinic");
      if (hdr.triclinic != 0 && hdr.triclinic != 1 &&
          byteSwapValue(hdr.triclinic) != 1) {
        throw std::runtime_error(
          "Invalid header metadata in binary LAMMPS dump file.");
      }
    }

    for (int i = 0; i < 6; ++i) {
      static_cast<void>(reader.template readPod<int32_t>(false, "boundary"));
    }

    double rawBounds[6] = { 0.0, 0.0, 0.0, 0.0, 0.0, 0.0 };
    for (int i = 0; i < 6; ++i) {
      rawBounds[i] = reader.template readPod<double>(false, "box_bound");
    }

    double rawTilts[3] = { 0.0, 0.0, 0.0 };
    if (hdr.triclinic != 0) {
      rawTilts[0] = reader.template readPod<double>(false, "xy");
      rawTilts[1] = reader.template readPod<double>(false, "xz");
      rawTilts[2] = reader.template readPod<double>(false, "yz");
    }

    const int32_t rawSizeOne =
      reader.template readPod<int32_t>(false, "size_one");
    if (!hasMagic) {
      // Without a magic string, the endianness has to be inferred. The time
      // step, the number of atoms and the triclinic flag can be valid both ways
      // (e.g. 0, or 65536 atoms), but the number of columns is never 0 and far
      // below 2^16, such that the wrong interpretation is always the larger one
      hdr.swapEndian = static_cast<uint32_t>(byteSwapValue(rawSizeOne)) <
                       static_cast<uint32_t>(rawSizeOne);
      if (hdr.swapEndian) {
        hdr.timestep = byteSwapValue(hdr.timestep);
        hdr.nAtoms = byteSwapValue(hdr.nAtoms);
        hdr.triclinic = byteSwapValue(hdr.triclinic);
      }
    }
    if (hdr.nAtoms < 0 || (hdr.triclinic != 0 && hdr.triclinic != 1)) {
      throw std::runtime_error(
        "Invalid header metadata in binary LAMMPS dump file.");
    }

    const auto decodeDouble = [&hdr](const double v) -> double {
      return hdr.swapEndian ? byteSwapValue(v) : v;
    };
    const double loX = decodeDouble(rawBounds[0]);
    const double hiX = decodeDouble(rawBounds[1]);
    const double loY = decodeDouble(rawBounds[2]);
    const double hiY = decodeDouble(rawBounds[3]);
    const double loZ = decodeDouble(rawBounds[4]);
    const double hiZ = decodeDouble(rawBounds[5]);

    if (hdr.triclinic != 0) {
      const double xy = decodeDouble(rawTilts[0]);
      const double xz = decodeDouble(rawTilts[1]);
      const double yz = decodeDouble(rawTilts[2]);
      hdr.box =
        boxFromTriclinicBounds(loX, hiX, loY, hiY, loZ, hiZ, xy, xz, yz);
    } else {
      hdr.box = pylimer_tools::entities::Box(loX, hiX, loY, hiY, loZ, hiZ);
    }

    hdr.sizeOne = hdr.swapEndian ? byteSwapValue(rawSizeOne) : rawSizeOne;
    if (hdr.sizeOne <= 0) {
      throw std::runtime_error("Invalid size_one in binary dump header.");
    }

    if (hasMagic) {
      if (revision >= 2) {
        const int32_t unitLen =
          reader.template readPod<int32_t>(hdr.swapEndian, "unit_style_len");
        if (unitLen < 0 || unitLen > 1024) {
          throw std::runtime_error(
            "Invalid unit_style length in binary dump header.");
        }
        if (unitLen > 0) {
          static_cast<void>(
            reader.readString(static_cast<size_t>(unitLen), "unit_style"));
        }
        const char timeFlag = reader.template readPod<char>(false, "time_flag");
        if (timeFlag != 0 && timeFlag != 1) {
          throw std::runtime_error("Invalid time_flag in binary dump header.");
        }
        if (timeFlag == 1) {
          static_cast<void>(
            reader.template readPod<double>(hdr.swapEndian, "time"));
        }
      }
      const int32_t colLen =
        reader.template readPod<int32_t>(hdr.swapEndian, "columns_len");
      if (colLen < 0 || colLen > 65536) {
        throw std::runtime_error(
          "Invalid columns length in binary dump header.");
      }
      if (colLen > 0) {
        hdr.columnsStr =
          reader.readString(static_cast<size_t>(colLen), "columns");
      }
    }

    hdr.nChunk = reader.template readPod<int32_t>(hdr.swapEndian, "nchunk");
    if (hdr.nChunk < 0) {
      throw std::runtime_error("Invalid negative nchunk in binary dump.");
    }

    return hdr;
  }

  /**
   * @brief Find the byte ranges of all frames of a binary dump file.
   */
  template<typename Reader>
  void indexBinaryFrames(Reader& reader,
                         std::vector<size_t>& frameStartOffsets,
                         std::vector<size_t>& frameEndOffsets)
  {
    int64_t firstWord = 0;
    while (true) {
      const size_t frameStart = reader.offset;
      if (!reader.readFirstFrameWord(firstWord)) {
        break;
      }
      const BinaryFrameHeader hdr =
        parseBinaryFrameHeaderFromReader(reader, firstWord);
      const size_t sizeOneSz = static_cast<size_t>(hdr.sizeOne);
      for (int32_t c = 0; c < hdr.nChunk; ++c) {
        const int32_t nDoubles =
          reader.template readPod<int32_t>(hdr.swapEndian, "chunk_size");
        if (nDoubles < 0 || (static_cast<size_t>(nDoubles) % sizeOneSz) != 0) {
          throw std::runtime_error("Corrupt chunk size in binary LAMMPS dump.");
        }
        reader.skipBytes(static_cast<size_t>(nDoubles) * sizeof(double));
      }
      frameStartOffsets.push_back(frameStart);
      frameEndOffsets.push_back(reader.offset);
    }
  }

  template<typename Reader>
  DumpFrameSoA readBinaryFrameSoAImpl(
    Reader& reader,
    const std::vector<std::string>& userBinaryColumnNames,
    const ReadableDumpFileSections sectionsToRead,
    int32_t* const outTriclinic = nullptr,
    std::vector<std::string>* const outColNames = nullptr)
  {
    DumpFrameSoA result;
    int64_t firstWord = 0;
    if (!reader.readFirstFrameWord(firstWord)) {
      throw std::runtime_error(
        "Unexpected end of binary dump file while reading timestep/magic.");
    }
    const BinaryFrameHeader hdr =
      parseBinaryFrameHeaderFromReader(reader, firstWord);
    if (outTriclinic != nullptr) {
      *outTriclinic = hdr.triclinic;
    }

    const bool readTimestep =
      hasFlag(sectionsToRead, ReadableDumpFileSections::TIMESTEP);
    const bool readBox = hasFlag(sectionsToRead, ReadableDumpFileSections::BOX);
    const bool readAtom =
      hasFlag(sectionsToRead, ReadableDumpFileSections::ATOM);
    const bool needAtom = needsAtomSection(sectionsToRead);

    if (readTimestep) {
      result.timestep = hdr.timestep;
      result.hasTimestep = true;
    }
    if (readBox) {
      result.box = hdr.box;
      result.hasBox = true;
    }

    if (!needAtom) {
      return result;
    }

    const std::vector<std::string> colNames = resolveBinaryColumnNames(
      hdr.sizeOne, hdr.columnsStr, userBinaryColumnNames);
    if (static_cast<int>(colNames.size()) != hdr.sizeOne) {
      throw std::runtime_error("Binary dump column count mismatch: expected " +
                               std::to_string(hdr.sizeOne) + " columns, got " +
                               std::to_string(colNames.size()) + ".");
    }
    if (outColNames != nullptr) {
      *outColNames = colNames;
    }

    std::vector<std::string_view> colViews;
    colViews.reserve(colNames.size());
    for (const std::string& name : colNames) {
      colViews.push_back(name);
    }

    const size_t nAtomsSz = static_cast<size_t>(hdr.nAtoms);
    AtomColumnPlan plan = buildAtomColumnPlan(colViews,
                                              sectionsToRead,
                                              false,
                                              std::string_view(),
                                              &hdr.box,
                                              nAtomsSz,
                                              result.extraProps);
    copyColumnInfo(plan, result);
    resizeAtomRows(plan, nAtomsSz, readAtom, result);

    size_t atomCursorIdx = 0;
    const size_t sizeOneSz = static_cast<size_t>(hdr.sizeOne);
    for (int32_t c = 0; c < hdr.nChunk; ++c) {
      const int32_t nDoubles =
        reader.template readPod<int32_t>(hdr.swapEndian, "chunk_size");
      if (nDoubles < 0 || (static_cast<size_t>(nDoubles) % sizeOneSz) != 0) {
        throw std::runtime_error("Corrupt chunk size in binary LAMMPS dump.");
      }
      const size_t chunkByteSize =
        static_cast<size_t>(nDoubles) * sizeof(double);
      const size_t chunkAtoms = static_cast<size_t>(nDoubles) / sizeOneSz;
      if (atomCursorIdx + chunkAtoms > nAtomsSz) {
        throw std::runtime_error(
          "Binary dump atom chunks exceed declared natoms.");
      }
      const char* chunkCur = reader.readChunkBytes(chunkByteSize);

      for (size_t a = 0; a < chunkAtoms; ++a) {
        const size_t rowIdx = atomCursorIdx + a;
        pylimer_tools::entities::AtomId id = 0;
        int32_t type = 1;
        double x = 0.0;
        double y = 0.0;
        double z = 0.0;
        int32_t nx = 0;
        int32_t ny = 0;
        int32_t nz = 0;

        for (size_t f = 0; f < sizeOneSz; ++f) {
          double val = 0.0;
          std::memcpy(&val, chunkCur, sizeof(double));
          chunkCur += sizeof(double);
          if (hdr.swapEndian) {
            val = byteSwapValue(val);
          }
          const DumpAtomColumn& col = plan.columns[f];
          switch (col.field) {
            case DumpAtomField::ID:
              id =
                static_cast<pylimer_tools::entities::AtomId>(std::llround(val));
              break;
            case DumpAtomField::TYPE:
              type = static_cast<int32_t>(std::llround(val));
              break;
            case DumpAtomField::X:
            case DumpAtomField::XU:
            case DumpAtomField::XS:
            case DumpAtomField::XSU:
              x = val;
              break;
            case DumpAtomField::Y:
            case DumpAtomField::YU:
            case DumpAtomField::YS:
            case DumpAtomField::YSU:
              y = val;
              break;
            case DumpAtomField::Z:
            case DumpAtomField::ZU:
            case DumpAtomField::ZS:
            case DumpAtomField::ZSU:
              z = val;
              break;
            case DumpAtomField::IX:
              nx = static_cast<int32_t>(std::llround(val));
              break;
            case DumpAtomField::IY:
              ny = static_cast<int32_t>(std::llround(val));
              break;
            case DumpAtomField::IZ:
              nz = static_cast<int32_t>(std::llround(val));
              break;
            case DumpAtomField::EXTRA:
            default:
              break;
          }
          if (col.extraVec != nullptr) {
            (*col.extraVec)[rowIdx] = val;
          }
        }

        if (readAtom) {
          storeSoAAtomValues(
            plan, rowIdx, id, type, x, y, z, nx, ny, nz, result);
        }
      }
      atomCursorIdx += chunkAtoms;
    }

    if (atomCursorIdx != nAtomsSz) {
      throw std::runtime_error("Binary dump atom count mismatch: expected " +
                               std::to_string(nAtomsSz) + ", read " +
                               std::to_string(atomCursorIdx) + ".");
    }

    result.hasAtoms = true;
    return result;
  }

  struct MappedTextLineSource
  {
    const char* cursor = nullptr;
    const char* end = nullptr;

    MappedTextLineSource(const char* const start, const char* const stop)
      : cursor(start)
      , end(stop)
    {
    }

    bool nextRawLine(std::string_view& out)
    {
      return pylimer_tools::utils::nextLineView(this->cursor, this->end, out);
    }

    bool nextNonEmptyLine(std::string_view& out)
    {
      return nextNonEmptyDumpDataLineView(this->cursor, this->end, out);
    }

    void pushBackLine(const std::string_view line)
    {
      this->cursor = line.data();
    }

    void parseCountedAtoms(const AtomColumnPlan& plan,
                           const size_t nAtomsSz,
                           const bool readAtom,
                           DumpFrameSoA& result)
    {
#ifdef OPENMP_FOUND
      const int maxThreads = omp_in_parallel() ? 1 : omp_get_max_threads();
      if (nAtomsSz >= PARALLEL_DUMP_ATOM_THRESHOLD && maxThreads > 1) {
        const char* atomsStart = nullptr;
        const char* scan = this->cursor;
        std::string_view cleanedAtomLine;
        for (size_t i = 0; i < nAtomsSz; ++i) {
          RUNTIME_EXP_IFN(
            nextNonEmptyDumpDataLineView(scan, this->end, cleanedAtomLine),
            "File ended before all atoms could be read");
          if (i == 0) {
            atomsStart = cleanedAtomLine.data();
          }
        }
        const char* const atomsEnd = scan;
        this->cursor = atomsEnd;

        parseLinesInParallelChunks(atomsStart,
                                   atomsEnd,
                                   maxThreads,
                                   nextNonEmptyDumpDataLineView,
                                   [&](const size_t idx,
                                       const std::string_view row,
                                       std::string& err) -> bool {
                                     return parseTextAtomRowAt(
                                       plan, row, idx, readAtom, result, err);
                                   });
        return;
      }
#endif
      std::string_view cleanedAtomLine;
      std::string errMsg;
      for (size_t i = 0; i < nAtomsSz; ++i) {
        RUNTIME_EXP_IFN(nextNonEmptyDumpDataLineView(
                          this->cursor, this->end, cleanedAtomLine),
                        "File ended before all atoms could be read");
        if (!parseTextAtomRowAt(
              plan, cleanedAtomLine, i, readAtom, result, errMsg)) {
          throw std::runtime_error(errMsg);
        }
      }
    }
  };

  struct StreamTextLineSource
  {
    ChunkedLineReader& reader;

    explicit StreamTextLineSource(ChunkedLineReader& r)
      : reader(r)
    {
    }

    bool nextRawLine(std::string_view& out)
    {
      return this->reader.nextRawLine(out);
    }

    bool nextNonEmptyLine(std::string_view& out)
    {
      return nextNonEmptyDumpLine(this->reader, out);
    }

    void pushBackLine(const std::string_view line)
    {
      this->reader.pushBackLine(line);
    }

    void parseCountedAtoms(const AtomColumnPlan& plan,
                           const size_t nAtomsSz,
                           const bool readAtom,
                           DumpFrameSoA& result)
    {
      const size_t rowsRead = this->reader.parseRows(
        nAtomsSz,
        PARALLEL_DUMP_ATOM_THRESHOLD,
        nextNonEmptyDumpDataLineView,
        [&](const size_t idx,
            const std::string_view row,
            std::string& err) -> bool {
          return parseTextAtomRowAt(plan, row, idx, readAtom, result, err);
        });
      RUNTIME_EXP_IFN(rowsRead == nAtomsSz,
                      "File ended before all atoms could be read");
    }
  };

  template<typename LineSource>
  DumpFrameSoA readTextFrameSoAImpl(
    LineSource& source,
    const ReadableDumpFileSections sectionsToRead,
    const std::optional<pylimer_tools::entities::Box>& fallbackBox)
  {
    DumpFrameSoA result;

    const bool readTimestep =
      hasFlag(sectionsToRead, ReadableDumpFileSections::TIMESTEP);
    const bool readBox = hasFlag(sectionsToRead, ReadableDumpFileSections::BOX);
    const bool readAtom =
      hasFlag(sectionsToRead, ReadableDumpFileSections::ATOM);
    const bool needAtom = needsAtomSection(sectionsToRead);

    int64_t numAtoms = 0;
    bool hasNumAtoms = false;
    std::optional<pylimer_tools::entities::Box> currentFrameBox;
    std::string_view rawLine;

    while (source.nextRawLine(rawLine)) {
      const std::string_view trimmedHeader = trimDumpKeyView(rawLine);
      if (trimmedHeader.empty()) {
        continue;
      }

      if (trimmedHeader.starts_with("ITEM: TIMESTEP") && readTimestep) {
        std::string_view cleanedLine;
        RUNTIME_EXP_IFN(source.nextNonEmptyLine(cleanedLine),
                        "File ended before reading an indicated time-step.");
        const std::string_view rawForErr = cleanedLine;
        int64_t timestep = 0;
        RUNTIME_EXP_IFN(
          pylimer_tools::utils::parseNumericToken(cleanedLine, timestep) &&
            !pylimer_tools::utils::hasRemainingTokens(cleanedLine),
          "Could not parse timestep from line '" + std::string(rawForErr) +
            "'.");
        result.timestep = timestep;
        result.hasTimestep = true;
        if (!readBox && !needAtom) {
          break;
        }
      } else if (trimmedHeader.starts_with("ITEM: BOX BOUNDS") &&
                 (readBox || readAtom)) {
        const std::string_view boxHeaderRest =
          pylimer_tools::utils::trimWhitespaceView(
            trimmedHeader.substr(std::string_view("ITEM: BOX BOUNDS").size()));
        const std::vector<std::string_view> boxTokens =
          pylimer_tools::utils::splitWhitespaceView(boxHeaderRest);
        const bool isTriclinic = boxTokens.size() >= 3 &&
                                 boxTokens[0] == "xy" && boxTokens[1] == "xz" &&
                                 boxTokens[2] == "yz";

        double loX = 0.0, hiX = 0.0, xy = 0.0;
        double loY = 0.0, hiY = 0.0, xz = 0.0;
        double loZ = 0.0, hiZ = 0.0, yz = 0.0;
        std::string_view cleanedBoundsLine;

        RUNTIME_EXP_IFN(source.nextNonEmptyLine(cleanedBoundsLine),
                        "File ended before box could be read");
        RUNTIME_EXP_IFN(
          parseBoxBoundsLine(cleanedBoundsLine, isTriclinic, loX, hiX, xy),
          "Could not read the expected two box coords");
        RUNTIME_EXP_IFN(
          source.nextNonEmptyLine(cleanedBoundsLine),
          "File ended before reading box bounds of all three coordinates");
        RUNTIME_EXP_IFN(
          parseBoxBoundsLine(cleanedBoundsLine, isTriclinic, loY, hiY, xz),
          "Could not read the expected two box coords");
        RUNTIME_EXP_IFN(
          source.nextNonEmptyLine(cleanedBoundsLine),
          "File ended before reading box bounds of all three coordinates");
        RUNTIME_EXP_IFN(
          parseBoxBoundsLine(cleanedBoundsLine, isTriclinic, loZ, hiZ, yz),
          "Could not read the expected two box coords");

        const pylimer_tools::entities::Box frameBox =
          isTriclinic
            ? boxFromTriclinicBounds(loX, hiX, loY, hiY, loZ, hiZ, xy, xz, yz)
            : pylimer_tools::entities::Box(loX, hiX, loY, hiY, loZ, hiZ);
        currentFrameBox = frameBox;
        if (readBox) {
          result.box = frameBox;
          result.hasBox = true;
        }
        if (!needAtom && (!readTimestep || result.hasTimestep)) {
          break;
        }
      } else if (trimmedHeader.starts_with("ITEM: NUMBER OF ATOMS") &&
                 needAtom) {
        std::string_view cleanedLine;
        RUNTIME_EXP_IFN(source.nextNonEmptyLine(cleanedLine),
                        "File ended before num atoms could be read");
        const std::string_view rawForErr = cleanedLine;
        RUNTIME_EXP_IFN(
          pylimer_tools::utils::parseNumericToken(cleanedLine, numAtoms) &&
            !pylimer_tools::utils::hasRemainingTokens(cleanedLine) &&
            numAtoms >= 0,
          "Could not parse valid number of atoms from line '" +
            std::string(rawForErr) + "'.");
        hasNumAtoms = true;
      } else if (trimmedHeader.starts_with("ITEM: ATOMS") && needAtom) {
        constexpr std::string_view atomsPrefix = "ITEM: ATOMS";
        const std::string trimmedFormatStr(
          pylimer_tools::utils::trimWhitespaceView(
            trimmedHeader.substr(atomsPrefix.size())));
        const std::string_view trimmedFormat = trimmedFormatStr;

        const pylimer_tools::entities::Box* const activeBox =
          currentFrameBox.has_value()
            ? &(*currentFrameBox)
            : (fallbackBox.has_value() ? &(*fallbackBox) : nullptr);

        const std::vector<std::string_view> colViews =
          (trimmedFormat == "id type x y z ix iy iz" &&
           !hasFlag(sectionsToRead, ReadableDumpFileSections::EXTRA_ATOM))
            ? std::vector<std::string_view>{}
            : pylimer_tools::utils::splitWhitespaceView(trimmedFormat);

        const size_t nAtomsSz =
          hasNumAtoms ? static_cast<size_t>(numAtoms) : size_t{ 0 };

        AtomColumnPlan plan = buildAtomColumnPlan(colViews,
                                                  sectionsToRead,
                                                  true,
                                                  trimmedFormat,
                                                  activeBox,
                                                  nAtomsSz,
                                                  result.extraProps);
        copyColumnInfo(plan, result);

        if (hasNumAtoms) {
          resizeAtomRows(plan, nAtomsSz, readAtom, result);
          source.parseCountedAtoms(plan, nAtomsSz, readAtom, result);
        } else {
          parseUncountedAtomRows(
            plan,
            readAtom,
            result,
            [&](std::string_view& line) -> bool {
              return source.nextRawLine(line);
            },
            [&](const std::string_view line) { source.pushBackLine(line); });
        }

        result.hasAtoms = true;
        if ((!readTimestep || result.hasTimestep) &&
            (!readBox || result.hasBox)) {
          break;
        }
      }
    }

    RUNTIME_EXP_IFN(!readTimestep || result.hasTimestep,
                    "Dump frame is missing ITEM: TIMESTEP section.");
    if (readBox && !result.hasBox) {
      RUNTIME_EXP_IFN(fallbackBox.has_value(),
                      "Dump frame is missing ITEM: BOX BOUNDS section.");
      result.box = *fallbackBox;
      result.hasBox = true;
    }
    RUNTIME_EXP_IFN(!needAtom || result.hasAtoms,
                    "Dump frame is missing ITEM: ATOMS section.");

    return result;
  }
} // namespace

struct DumpFileParser::CompressedStreamState
{
  CompressedStreamState(const std::string& path, const CompressionFormat fmt)
    : stream(path, fmt)
  {
  }

  CompressedInputStream stream;
  std::mutex mutex;
  std::vector<char> lineBuf;
  std::vector<char> binaryChunkBuf;

  void seekTo(const size_t targetOffset)
  {
    const size_t current = this->stream.tell();
    if (targetOffset < current) {
      this->stream.rewind();
      if (targetOffset > 0) {
        this->stream.skip(targetOffset);
      }
    } else if (targetOffset > current) {
      this->stream.skip(targetOffset - current);
    }
  }
};

DumpFileParser::~DumpFileParser()
{
  this->finish();
}

DumpFileParser::DumpFileParser(const std::string& filePath)
{
  if (!std::filesystem::exists(filePath)) {
    throw std::invalid_argument("File to read (" + filePath +
                                ") does not exist.");
  }
  this->filePath = filePath;

  this->openFile();
}

void
DumpFileParser::readGroupByIdx(const size_t i)
{
  this->readNGroups(i, 1);
}

size_t
DumpFileParser::getLength() const
{
  return this->nrOfGroups;
}

std::pair<size_t, size_t>
DumpFileParser::getFrameByteRange(const size_t frameIdx) const
{
  if (frameIdx >= this->nrOfGroups) {
    throw std::out_of_range("Frame index " + std::to_string(frameIdx) +
                            " out of range for file with " +
                            std::to_string(this->nrOfGroups) + " frames.");
  }
  return { this->frameStartOffsets[frameIdx], this->frameEndOffsets[frameIdx] };
}

void
DumpFileParser::setBinaryColumnNames(
  const std::vector<std::string>& columnNames)
{
  this->binaryColumnNames = columnNames;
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

bool
DumpFileParser::hasKey(const std::string& headerKey) const
{
  if (this->headerColMap.empty()) {
    throw std::invalid_argument("Cannot check for header '" + headerKey +
                                "' without reading a group first.");
  }
  return this->headerColMap.contains(headerKey);
}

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

bool
DumpFileParser::keyHasDirectionalColumn(const std::string& headerKey,
                                        const std::string& dirPraefix,
                                        const std::string& dirSuffix) const
{
  return this->keyHasColumn(headerKey, dirPraefix + "x" + dirSuffix) &&
         this->keyHasColumn(headerKey, dirPraefix + "y" + dirSuffix) &&
         this->keyHasColumn(headerKey, dirPraefix + "z" + dirSuffix);
}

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

  const size_t countToRead =
    (N == -1) ? (this->getLength() - start) : static_cast<size_t>(N);

  if (this->isBinary) {
    for (size_t offsetIdx = 0; offsetIdx < countToRead; ++offsetIdx) {
      const size_t frameIdx = start + offsetIdx;
      int32_t triclinic = 0;
      std::vector<std::string> colNames;
      DumpFrameSoA soa;

      if (this->isCompressedFile()) {
        soa = this->readBinaryFrameSoAFromStream(
          this->frameStartOffsets[frameIdx],
          this->frameEndOffsets[frameIdx],
          ReadableDumpFileSections::TIMESTEP | ReadableDumpFileSections::BOX |
            ReadableDumpFileSections::ATOM |
            ReadableDumpFileSections::EXTRA_ATOM,
          std::nullopt,
          &triclinic,
          &colNames);
      } else {
        MappedBinaryReader reader(
          this->mappedFile->data() + this->frameStartOffsets[frameIdx],
          this->mappedFile->data() + this->frameEndOffsets[frameIdx],
          this->frameStartOffsets[frameIdx]);
        soa = readBinaryFrameSoAImpl(reader,
                                     this->binaryColumnNames,
                                     ReadableDumpFileSections::TIMESTEP |
                                       ReadableDumpFileSections::BOX |
                                       ReadableDumpFileSections::ATOM |
                                       ReadableDumpFileSections::EXTRA_ATOM,
                                     &triclinic,
                                     &colNames);
      }

      data_item_t dataItem;
      std::map<std::string, std::vector<std::string>> frameCols;

      this->mergeHeaderColumns("TIMESTEP", {});
      frameCols.insert_or_assign("TIMESTEP", std::vector<std::string>{});
      dataItem["TIMESTEP"].emplace_back(std::to_string(soa.timestep), 1);

      this->mergeHeaderColumns("NUMBER OF ATOMS", {});
      frameCols.insert_or_assign("NUMBER OF ATOMS", std::vector<std::string>{});
      dataItem["NUMBER OF ATOMS"].emplace_back(std::to_string(soa.ids.size()),
                                               1);

      if (triclinic != 0) {
        const std::vector<std::string> boxCols = { "xy", "xz", "yz" };
        this->mergeHeaderColumns("BOX BOUNDS", boxCols);
        frameCols.insert_or_assign("BOX BOUNDS", boxCols);
        const double xy = soa.box.getTiltXY();
        const double xz = soa.box.getTiltXZ();
        const double yz = soa.box.getTiltYZ();
        const double xLoBound =
          soa.box.getLowX() + std::min({ 0.0, xy, xz, xy + xz });
        const double xHiBound =
          soa.box.getHighX() + std::max({ 0.0, xy, xz, xy + xz });
        const double yLoBound = soa.box.getLowY() + std::min(0.0, yz);
        const double yHiBound = soa.box.getHighY() + std::max(0.0, yz);
        dataItem["BOX BOUNDS"].emplace_back(
          formatDoubleForTokenizer(xLoBound) + " " +
            formatDoubleForTokenizer(xHiBound) + " " +
            formatDoubleForTokenizer(xy),
          3);
        dataItem["BOX BOUNDS"].emplace_back(
          formatDoubleForTokenizer(yLoBound) + " " +
            formatDoubleForTokenizer(yHiBound) + " " +
            formatDoubleForTokenizer(xz),
          3);
        dataItem["BOX BOUNDS"].emplace_back(
          formatDoubleForTokenizer(soa.box.getLowZ()) + " " +
            formatDoubleForTokenizer(soa.box.getHighZ()) + " " +
            formatDoubleForTokenizer(yz),
          3);
      } else {
        this->mergeHeaderColumns("BOX BOUNDS", {});
        frameCols.insert_or_assign("BOX BOUNDS", std::vector<std::string>{});
        dataItem["BOX BOUNDS"].emplace_back(
          formatDoubleForTokenizer(soa.box.getLowX()) + " " +
            formatDoubleForTokenizer(soa.box.getHighX()),
          2);
        dataItem["BOX BOUNDS"].emplace_back(
          formatDoubleForTokenizer(soa.box.getLowY()) + " " +
            formatDoubleForTokenizer(soa.box.getHighY()),
          2);
        dataItem["BOX BOUNDS"].emplace_back(
          formatDoubleForTokenizer(soa.box.getLowZ()) + " " +
            formatDoubleForTokenizer(soa.box.getHighZ()),
          2);
      }

      this->mergeHeaderColumns("ATOMS", colNames);
      frameCols.insert_or_assign("ATOMS", colNames);
      std::vector<pylimer_tools::utils::CsvTokenizer>& atomRows =
        dataItem["ATOMS"];
      atomRows.reserve(soa.ids.size());
      for (size_t i = 0; i < soa.ids.size(); ++i) {
        std::string rowStr;
        rowStr.reserve(colNames.size() * 14);
        for (size_t c = 0; c < colNames.size(); ++c) {
          if (c > 0) {
            rowStr.push_back(' ');
          }
          const std::unordered_map<std::string,
                                   std::vector<double>>::const_iterator exIt =
            soa.extraProps.find(colNames[c]);
          if (exIt != soa.extraProps.end() && i < exIt->second.size()) {
            rowStr += formatDoubleForTokenizer(exIt->second[i]);
          }
        }
        atomRows.emplace_back(rowStr, colNames.size());
      }

      this->data.insert_or_assign(frameIdx, std::move(dataItem));
      this->frameHeaderColMap.insert_or_assign(frameIdx, std::move(frameCols));
    }
    return;
  }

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
  std::string_view rawLine;
  size_t linesRead = 0;

  auto handleLine = [&](const std::string_view line) -> bool {
    linesRead += 1;
    const std::string_view cleaned = trimDumpKeyView(line);
    if (cleaned.empty()) {
      return true;
    }

    if (cleaned == this->newGroupKey) {
      this->data.insert_or_assign(start + groupsRead, std::move(dataItem));
      this->frameHeaderColMap.insert_or_assign(start + groupsRead,
                                               std::move(currentFrameCols));
      groupsRead += 1;
      dataItem.clear();
      currentFrameCols.clear();
      if (N > 0 && groupsRead >= static_cast<size_t>(N)) {
        return false;
      }

      std::pair<std::string, std::vector<std::string>> parsed =
        parseDumpHeader(cleaned);
      currentKey = std::move(parsed.first);
      currentNrOfExpectedGroups = parsed.second.size();
      this->mergeHeaderColumns(currentKey, parsed.second);
      currentFrameCols.insert_or_assign(currentKey, std::move(parsed.second));
      return true;
    }

    if (cleaned.starts_with("ITEM:")) {
      std::pair<std::string, std::vector<std::string>> parsed =
        parseDumpHeader(cleaned);
      currentKey = std::move(parsed.first);
      currentNrOfExpectedGroups = parsed.second.size();
      this->mergeHeaderColumns(currentKey, parsed.second);
      currentFrameCols.insert_or_assign(currentKey, std::move(parsed.second));
      dataItem[currentKey];
    } else {
      dataItem[currentKey].emplace_back(cleaned, currentNrOfExpectedGroups);
    }
    return true;
  };

  if (this->isCompressedFile()) {
    const size_t bodyStart = this->groupBodyOffsets.at(start);
    const size_t endOffset =
      (start + countToRead < this->frameStartOffsets.size())
        ? this->frameStartOffsets[start + countToRead]
        : this->frameEndOffsets.back();
    CompressedStreamState& state = *this->compressedStream;
    std::lock_guard<std::mutex> lock(state.mutex);
    state.seekTo(bodyStart);
    ChunkedLineReader reader(
      state.stream, state.lineBuf, endOffset - bodyStart);
    while (reader.nextRawLine(rawLine)) {
      if (!handleLine(rawLine)) {
        break;
      }
    }
  } else {
    const char* const basePtr = this->mappedFile->data();
    const char* cursor = basePtr + this->groupBodyOffsets.at(start);
    const size_t endOffset =
      (start + countToRead < this->frameStartOffsets.size())
        ? this->frameStartOffsets[start + countToRead]
        : this->mappedFile->size();
    const char* const rangeEnd = basePtr + endOffset;
    while (pylimer_tools::utils::nextLineView(cursor, rangeEnd, rawLine)) {
      if (!handleLine(rawLine)) {
        break;
      }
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
}

std::vector<int64_t>
DumpFileParser::readTimeSteps()
{
  return this->readDumpFileSections(ReadableDumpFileSections::TIMESTEP)
    .timesteps;
}

std::vector<pylimer_tools::entities::Box>
DumpFileParser::readBoxes()
{
  return this->readDumpFileSections(ReadableDumpFileSections::BOX).boxes;
}

std::vector<std::vector<pylimer_tools::entities::Atom>>
DumpFileParser::readAtoms()
{
  return this->readDumpFileSections(ReadableDumpFileSections::ATOM).atoms;
}

DumpFrameSoA
DumpFileParser::readDumpFrameSoA(
  const size_t frameIdx,
  const ReadableDumpFileSections sectionsToRead,
  const std::optional<pylimer_tools::entities::Box>& fallbackBox)
{
  if (frameIdx >= this->nrOfGroups) {
    throw std::invalid_argument("Frame index " + std::to_string(frameIdx) +
                                " is out of bounds for file with " +
                                std::to_string(this->nrOfGroups) + " frames.");
  }
  return this->readDumpFrameSoAByByteRange(this->frameStartOffsets[frameIdx],
                                           this->frameEndOffsets[frameIdx],
                                           sectionsToRead,
                                           fallbackBox);
}

DumpFrameSoA
DumpFileParser::readDumpFrameSoAByByteRange(
  const size_t startOffset,
  const size_t endOffset,
  const ReadableDumpFileSections sectionsToRead,
  const std::optional<pylimer_tools::entities::Box>& fallbackBox)
{
  this->ensureFileOpen();
  if (this->isCompressedFile()) {
    if (startOffset > endOffset) {
      throw std::invalid_argument("Invalid byte range for dump frame.");
    }
    if (this->isBinary) {
      return this->readBinaryFrameSoAFromStream(
        startOffset, endOffset, sectionsToRead, fallbackBox);
    }
    return this->readTextFrameSoAFromStream(
      startOffset, endOffset, sectionsToRead, fallbackBox);
  }
  if (startOffset > endOffset || endOffset > this->mappedFile->size()) {
    throw std::invalid_argument("Invalid byte range for dump frame.");
  }
  if (this->isBinary) {
    return this->readBinaryFrameSoAByByteRange(
      startOffset, endOffset, sectionsToRead, fallbackBox);
  }
  return this->readTextFrameSoAByByteRange(
    startOffset, endOffset, sectionsToRead, fallbackBox);
}

DumpFrameSoA
DumpFileParser::readBinaryFrameSoAByByteRange(
  const size_t startOffset,
  const size_t endOffset,
  const ReadableDumpFileSections sectionsToRead,
  const std::optional<pylimer_tools::entities::Box>& /* fallbackBox */) const
{
  MappedBinaryReader reader(this->mappedFile->data() + startOffset,
                            this->mappedFile->data() + endOffset,
                            startOffset);
  return readBinaryFrameSoAImpl(
    reader, this->binaryColumnNames, sectionsToRead);
}

DumpFrameSoA
DumpFileParser::readTextFrameSoAByByteRange(
  const size_t startOffset,
  const size_t endOffset,
  const ReadableDumpFileSections sectionsToRead,
  const std::optional<pylimer_tools::entities::Box>& fallbackBox) const
{
  MappedTextLineSource source(this->mappedFile->data() + startOffset,
                              this->mappedFile->data() + endOffset);
  return readTextFrameSoAImpl(source, sectionsToRead, fallbackBox);
}

DumpFrameSoA
DumpFileParser::readBinaryFrameSoAFromStream(
  const size_t startOffset,
  const size_t /* endOffset */,
  const ReadableDumpFileSections sectionsToRead,
  const std::optional<pylimer_tools::entities::Box>& /* fallbackBox */,
  int32_t* const outTriclinic,
  std::vector<std::string>* const outColNames) const
{
  CompressedStreamState& state = *this->compressedStream;
  std::lock_guard<std::mutex> lock(state.mutex);
  state.seekTo(startOffset);

  StreamBinaryReader reader(state.stream, state.binaryChunkBuf, startOffset);
  return readBinaryFrameSoAImpl(
    reader, this->binaryColumnNames, sectionsToRead, outTriclinic, outColNames);
}

DumpFrameSoA
DumpFileParser::readTextFrameSoAFromStream(
  const size_t startOffset,
  const size_t endOffset,
  const ReadableDumpFileSections sectionsToRead,
  const std::optional<pylimer_tools::entities::Box>& fallbackBox) const
{
  CompressedStreamState& state = *this->compressedStream;
  std::lock_guard<std::mutex> lock(state.mutex);
  state.seekTo(startOffset);
  ChunkedLineReader reader(
    state.stream, state.lineBuf, endOffset - startOffset);
  StreamTextLineSource source(reader);
  return readTextFrameSoAImpl(source, sectionsToRead, fallbackBox);
}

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

  const bool readTimestep =
    hasFlag(sectionsToRead, ReadableDumpFileSections::TIMESTEP);
  const bool readBox = hasFlag(sectionsToRead, ReadableDumpFileSections::BOX);
  const bool readAtom = hasFlag(sectionsToRead, ReadableDumpFileSections::ATOM);
  const bool readExtraAtom =
    hasFlag(sectionsToRead, ReadableDumpFileSections::EXTRA_ATOM) ||
    hasFlag(sectionsToRead, ReadableDumpFileSections::EXTRA_ATOM_ONLY);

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

  for (size_t f = 0; f < numFrames; ++f) {
    const size_t frameIdx = startFrame + f;
    DumpFrameSoA frame =
      this->readDumpFrameSoAByByteRange(this->frameStartOffsets[frameIdx],
                                        this->frameEndOffsets[frameIdx],
                                        sectionsToRead,
                                        fallbackBox);

    if (readTimestep) {
      results.timesteps.push_back(frame.timestep);
    }
    if (readBox) {
      results.boxes.push_back(frame.box);
    }
    if (readAtom) {
      const size_t nAtoms = frame.ids.size();
      std::vector<pylimer_tools::entities::Atom> frameAtoms;
      frameAtoms.reserve(nAtoms);
      for (size_t i = 0; i < nAtoms; ++i) {
        const Eigen::Index base = static_cast<Eigen::Index>(i) * 3;
        frameAtoms.emplace_back(frame.ids[i],
                                static_cast<int>(frame.types[i]),
                                frame.coords[base],
                                frame.coords[base + 1],
                                frame.coords[base + 2],
                                static_cast<int>(frame.nx[i]),
                                static_cast<int>(frame.ny[i]),
                                static_cast<int>(frame.nz[i]));
      }
      results.atoms.push_back(std::move(frameAtoms));
      results.hasAtomIdColumn.push_back(frame.hasAtomIdColumn);
      results.hasAtomTypeColumn.push_back(frame.hasAtomTypeColumn);
      results.hasAtomPositionColumns.push_back(frame.hasAtomPositionColumns);
    }
    if (readExtraAtom) {
      results.extraAtomsData.push_back(std::move(frame.extraProps));
    }
  }

  return results;
}

void
DumpFileParser::ensureFileOpen()
{
  if (this->isCompressedFile()) {
    if (this->compressedStream != nullptr) {
      return;
    }
    if (this->filePath.empty()) {
      throw std::runtime_error("Cannot read from closed file.");
    }
    if (this->frameStartOffsets.empty() && this->nrOfGroups == 0) {
      this->openFile();
      return;
    }
    this->compressedStream = std::make_shared<CompressedStreamState>(
      this->filePath, this->compressionFormat);
    return;
  }
  if (this->mappedFile != nullptr) {
    return;
  }
  if (this->filePath.empty()) {
    throw std::runtime_error("Cannot read from closed file.");
  }
  if (this->frameStartOffsets.empty() && this->nrOfGroups == 0) {
    this->openFile();
    return;
  }
  this->mappedFile = std::make_shared<MappedFileView>(this->filePath);
}

void
DumpFileParser::openFile()
{
  this->groupBodyOffsets.clear();
  this->frameStartOffsets.clear();
  this->frameEndOffsets.clear();
  this->newGroupKey.clear();
  this->nrOfGroups = 0;

  this->compressionFormat = detectCompressionForReading(this->filePath);

  if (this->isCompressedFile()) {
    this->mappedFile.reset();
    auto state = std::make_shared<CompressedStreamState>(
      this->filePath, this->compressionFormat);

    char probe[512];
    const size_t probeLen = state->stream.read(probe, sizeof(probe));
    this->isBinary = detectBinaryDump(
      stripCompressionExtension(this->filePath), probe, probeLen);

    if (probeLen == 0) {
      state->stream.rewind();
      this->compressedStream = std::move(state);
      return;
    }

    if (this->isBinary) {
      StreamBinaryReader reader(state->stream, state->binaryChunkBuf, probeLen);
      reader.pushBack(probe, probeLen);
      indexBinaryFrames(reader, this->frameStartOffsets, this->frameEndOffsets);
      this->nrOfGroups = this->frameStartOffsets.size();
      state->stream.rewind();
      this->compressedStream = std::move(state);
      return;
    }

    std::vector<char> idxBuf(COMPRESSED_INDEX_BUFFER_SIZE);
    std::memcpy(idxBuf.data(), probe, probeLen);
    size_t filled = probeLen;
    size_t baseOffset = 0;
    std::string carry;
    size_t carryStartOffset = 0;
    bool foundFirstKey = false;

    auto indexLine = [&](const std::string_view lineView,
                         const size_t lineStartOffset,
                         const size_t nextLineOffset) {
      if (!foundFirstKey) {
        const std::string_view trimmed = trimDumpKeyView(lineView);
        if (!trimmed.empty()) {
          this->newGroupKey.assign(trimmed.data(), trimmed.size());
          this->groupBodyOffsets.push_back(nextLineOffset);
          this->frameStartOffsets.push_back(lineStartOffset);
          foundFirstKey = true;
        }
      } else if (lineMatchesKey(lineView, this->newGroupKey)) {
        this->groupBodyOffsets.push_back(nextLineOffset);
        this->frameStartOffsets.push_back(lineStartOffset);
      }
    };

    while (filled > 0) {
      size_t pos = 0;
      while (pos < filled) {
        const void* const nlPtr =
          std::memchr(idxBuf.data() + pos, '\n', filled - pos);
        if (nlPtr == nullptr) {
          if (carry.empty()) {
            carryStartOffset = baseOffset + pos;
          }
          carry.append(idxBuf.data() + pos, filled - pos);
          break;
        }
        const size_t nlIdx =
          static_cast<size_t>(static_cast<const char*>(nlPtr) - idxBuf.data());
        size_t lineStartOffset = 0;
        std::string_view lineView;
        if (!carry.empty()) {
          carry.append(idxBuf.data() + pos, nlIdx - pos);
          lineStartOffset = carryStartOffset;
          lineView = carry;
        } else {
          lineStartOffset = baseOffset + pos;
          lineView = std::string_view(idxBuf.data() + pos, nlIdx - pos);
        }
        const size_t nextLineOffset = baseOffset + nlIdx + 1;
        indexLine(lineView, lineStartOffset, nextLineOffset);
        carry.clear();
        pos = nlIdx + 1;
      }
      baseOffset += filled;
      filled = state->stream.read(idxBuf.data(), idxBuf.size());
    }

    if (!carry.empty()) {
      indexLine(carry, carryStartOffset, baseOffset);
    }

    const size_t totalDecompressedSize = baseOffset;
    this->nrOfGroups = this->frameStartOffsets.size();
    if (this->nrOfGroups > 0) {
      this->frameEndOffsets.resize(this->nrOfGroups);
      for (size_t i = 0; i + 1 < this->nrOfGroups; ++i) {
        this->frameEndOffsets[i] = this->frameStartOffsets[i + 1];
      }
      this->frameEndOffsets[this->nrOfGroups - 1] = totalDecompressedSize;
    }

    state->stream.rewind();
    this->compressedStream = std::move(state);
    return;
  }

  this->compressedStream.reset();
  this->mappedFile = std::make_shared<MappedFileView>(this->filePath);
  const char* const base = this->mappedFile->data();
  const size_t fileSize = this->mappedFile->size();

  this->isBinary = detectBinaryDump(this->filePath, base, fileSize);

  if (fileSize == 0 || base == nullptr) {
    return;
  }

  if (this->isBinary) {
    MappedBinaryReader reader(base, base + fileSize, 0);
    indexBinaryFrames(reader, this->frameStartOffsets, this->frameEndOffsets);
    this->nrOfGroups = this->frameStartOffsets.size();
    return;
  }

  const char* cursor = base;
  const char* const end = base + fileSize;
  bool foundFirstKey = false;
  std::string_view lineView;

  while (pylimer_tools::utils::nextLineView(cursor, end, lineView)) {
    const size_t lineStartOffset = static_cast<size_t>(lineView.data() - base);
    const size_t nextLineOffset = static_cast<size_t>(cursor - base);

    if (!foundFirstKey) {
      const std::string_view trimmed = trimDumpKeyView(lineView);
      if (!trimmed.empty()) {
        this->newGroupKey.assign(trimmed.data(), trimmed.size());
        this->groupBodyOffsets.push_back(nextLineOffset);
        this->frameStartOffsets.push_back(lineStartOffset);
        foundFirstKey = true;
      }
    } else if (lineMatchesKey(lineView, this->newGroupKey)) {
      this->groupBodyOffsets.push_back(nextLineOffset);
      this->frameStartOffsets.push_back(lineStartOffset);
    }
  }

  this->nrOfGroups = this->frameStartOffsets.size();
  if (this->nrOfGroups > 0) {
    this->frameEndOffsets.resize(this->nrOfGroups);
    for (size_t i = 0; i + 1 < this->nrOfGroups; ++i) {
      this->frameEndOffsets[i] = this->frameStartOffsets[i + 1];
    }
    this->frameEndOffsets[this->nrOfGroups - 1] = fileSize;
  }
}

void
DumpFileParser::forgetAt(const size_t index)
{
  this->data.erase(index);
  this->frameHeaderColMap.erase(index);
}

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
  this->mappedFile.reset();
  this->compressedStream.reset();
}
} // namespace pylimer_tools::utils
