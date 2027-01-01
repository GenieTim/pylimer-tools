#include "DataFileWriter.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstdint>
#include <ctime>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::utils {

namespace {
  constexpr size_t PARALLEL_WRITE_THRESHOLD = 10000;
  constexpr size_t WRITE_IO_BUFFER_SIZE = 4 * 1024 * 1024;

  inline void appendDouble(std::string& out, const double value)
  {
    appendDoubleGeneral(out, value, std::numeric_limits<double>::digits10 + 1);
  }

  template<typename FormatRowFn>
  void writeFormattedRows(std::ostream& file,
                          const size_t count,
                          const size_t approxBytesPerRow,
                          FormatRowFn&& formatRow)
  {
    if (count == 0) {
      return;
    }

#ifdef OPENMP_FOUND
    const int maxThreads = omp_in_parallel() ? 1 : omp_get_max_threads();
    if (count >= PARALLEL_WRITE_THRESHOLD && maxThreads > 1) {
      const size_t nChunks = static_cast<size_t>(maxThreads);
      std::vector<std::string> buffers(nChunks);
      ParallelExceptionGuard errorGuard;

      // loop over the chunks (rather than using the thread number), since the
      // team may be smaller than requested
#pragma omp parallel for num_threads(maxThreads) schedule(static, 1)
      for (size_t chunk = 0; chunk < nChunks; ++chunk) {
        errorGuard.run([&]() {
          const size_t beginIdx = (count * chunk) / nChunks;
          const size_t endIdx = (count * (chunk + 1)) / nChunks;
          std::string& localBuf = buffers[chunk];
          localBuf.reserve((endIdx - beginIdx) * approxBytesPerRow);
          for (size_t i = beginIdx; i < endIdx; ++i) {
            if (errorGuard.hasException()) {
              break;
            }
            formatRow(i, localBuf);
          }
        });
      }

      errorGuard.rethrowIfException();

      for (const std::string& chunk : buffers) {
        if (!chunk.empty()) {
          file.write(chunk.data(), static_cast<std::streamsize>(chunk.size()));
        }
      }
      return;
    }
#endif

    std::string buf;
    buf.reserve(
      std::min<size_t>(count * approxBytesPerRow, WRITE_IO_BUFFER_SIZE));
    for (size_t i = 0; i < count; ++i) {
      formatRow(i, buf);
      if (buf.size() >= WRITE_IO_BUFFER_SIZE) {
        file.write(buf.data(), static_cast<std::streamsize>(buf.size()));
        buf.clear();
      }
    }
    if (!buf.empty()) {
      file.write(buf.data(), static_cast<std::streamsize>(buf.size()));
    }
  }

  struct AtomOutputItem
  {
    size_t vertexIdx = 0;
    int moleculeIdx = 0;
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    int nx = 0;
    int ny = 0;
    int nz = 0;
  };
} // namespace

void
DataFileWriter::configAtomStyles(const std::vector<AtomStyle>& newAtomStyles)
{
  if (newAtomStyles.empty()) {
    throw std::invalid_argument("At least one atom style must be specified.");
  }
  this->atomStyles = newAtomStyles;
}

void
DataFileWriter::setCustomAtomFormat(const std::string& atomFormat)
{
  this->customAtomFormat = atomFormat;
  this->customFormatParts.clear();

  const auto appendLiteral = [this](const std::string_view lit) {
    if (lit.empty()) {
      return;
    }
    if (!this->customFormatParts.empty() &&
        this->customFormatParts.back().kind ==
          CustomFormatPart::Kind::LITERAL) {
      this->customFormatParts.back().text.append(lit);
    } else {
      this->customFormatParts.push_back(
        CustomFormatPart{ CustomFormatPart::Kind::LITERAL, std::string(lit) });
    }
  };

  using FT = AtomFieldDescriptor::FieldType;

  size_t pos = 0;
  const size_t len = atomFormat.size();
  while (pos < len) {
    const size_t dollarPos = atomFormat.find('$', pos);
    if (dollarPos == std::string::npos) {
      appendLiteral(std::string_view(atomFormat).substr(pos));
      break;
    }
    appendLiteral(std::string_view(atomFormat).substr(pos, dollarPos - pos));

    size_t nameEnd = dollarPos + 1;
    while (nameEnd < len &&
           (std::isalnum(static_cast<unsigned char>(atomFormat[nameEnd])) ||
            atomFormat[nameEnd] == '_')) {
      ++nameEnd;
    }

    if (nameEnd == dollarPos + 1) {
      appendLiteral("$");
      pos = dollarPos + 1;
      continue;
    }

    const std::string_view name =
      std::string_view(atomFormat)
        .substr(dollarPos + 1, nameEnd - dollarPos - 1);

    if (name == "atomId") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::ATOM_ID });
    } else if (name == "moleculeId") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::MOLECULE_ID });
    } else if (name == "atomType") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::ATOM_TYPE });
    } else if (name == "x") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::X });
    } else if (name == "y") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::Y });
    } else if (name == "z") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::Z });
    } else if (name == "nx") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::NX });
    } else if (name == "ny") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::NY });
    } else if (name == "nz") {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::FIELD, std::string(), FT::NZ });
    } else {
      this->customFormatParts.push_back(CustomFormatPart{
        CustomFormatPart::Kind::EXTRA_PROPERTY, std::string(name) });
    }

    pos = nameEnd;
  }
}

pylimer_tools::entities::AtomId
DataFileWriter::mapAtomId(
  const pylimer_tools::entities::AtomId originalId) const
{
  if (!this->reindexAtoms) {
    return originalId;
  }
  if (this->useFlatIdMap) {
    if (originalId >= this->flatAtomIdOffset) {
      const size_t idx =
        static_cast<size_t>(originalId - this->flatAtomIdOffset);
      if (idx < this->flatAtomIdMap.size()) {
        const pylimer_tools::entities::AtomId mapped = this->flatAtomIdMap[idx];
        if (mapped >= 0) {
          return mapped;
        }
      }
    }
    throw std::out_of_range("Atom ID " + std::to_string(originalId) +
                            " not found in reindex map.");
  }
  return this->oldNewAtomIdMap.at(originalId);
}

int
DataFileWriter::resolveTdpdSpeciesCount() const
{
  if (this->tdpdSpeciesCount > 0) {
    return this->tdpdSpeciesCount;
  }
  int detected = 0;
  while (this->universe.vertexPropertyExists(
    ("cc" + std::to_string(detected + 1)).c_str())) {
    ++detected;
  }
  return detected > 0 ? detected : 2;
}

std::vector<DataFileWriter::WriteColumn>
DataFileWriter::buildWriteColumns(const int resolvedTdpdSpeciesCount) const
{
  std::vector<WriteColumn> columns;

  if (!this->customAtomFormat.empty()) {
    columns.reserve(this->customFormatParts.size());
    for (const CustomFormatPart& part : this->customFormatParts) {
      if (part.kind == CustomFormatPart::Kind::LITERAL) {
        columns.push_back(WriteColumn{ WriteColumn::Kind::LITERAL,
                                       part.text,
                                       AtomFieldDescriptor::FieldType::ATOM_ID,
                                       {} });
      } else if (part.kind == CustomFormatPart::Kind::FIELD) {
        columns.push_back(WriteColumn{
          WriteColumn::Kind::FIELD, std::string(), part.fieldType, {} });
      } else {
        if (!this->universe.vertexPropertyExists(part.text.c_str())) {
          throw std::out_of_range(
            "Atom property '" + part.text +
            "' requested in custom atom format does not exist in universe.");
        }
        columns.push_back(WriteColumn{
          WriteColumn::Kind::EXTRA_PROPERTY,
          part.text,
          AtomFieldDescriptor::FieldType::ATOM_ID,
          this->universe.getPropertyValues<double>(part.text.c_str()) });
      }
    }
    return columns;
  }

  std::optional<AtomFieldDescriptor> hybridStorage;
  const AtomFieldDescriptor& descriptor =
    resolveAtomStyleDescriptor(this->atomStyles, hybridStorage);
  using FT = AtomFieldDescriptor::FieldType;

  columns.reserve(descriptor.fields.size() + 2);
  for (const FT fieldType : descriptor.fields) {
    if (fieldType == FT::CC1) {
      for (int s = 1; s <= resolvedTdpdSpeciesCount; ++s) {
        const std::string key = "cc" + std::to_string(s);
        if (!this->universe.vertexPropertyExists(key.c_str())) {
          throw std::out_of_range(
            "Atom property '" + key +
            "' is required for TDPD atom style but does not exist in "
            "universe.");
        }
        columns.push_back(
          WriteColumn{ WriteColumn::Kind::EXTRA_PROPERTY,
                       key,
                       FT::CC1,
                       this->universe.getPropertyValues<double>(key.c_str()) });
      }
      continue;
    }
    if (fieldType == FT::CC2) {
      continue;
    }

    const char* const key = AtomFieldDescriptor::getExtraFieldKey(fieldType);
    if (key != nullptr) {
      if (!this->universe.vertexPropertyExists(key)) {
        throw std::out_of_range("Atom property '" + std::string(key) +
                                "' is required for atom style '" +
                                getAtomStyleString(this->atomStyles[0]) +
                                "' but does not exist in universe.");
      }
      columns.push_back(
        WriteColumn{ WriteColumn::Kind::EXTRA_PROPERTY,
                     key,
                     fieldType,
                     this->universe.getPropertyValues<double>(key) });
    } else {
      columns.push_back(
        WriteColumn{ WriteColumn::Kind::FIELD, std::string(), fieldType, {} });
    }
  }

  return columns;
}

void
DataFileWriter::writeAtomsHeader(std::ostream& file,
                                 const int resolvedTdpdSpeciesCount) const
{
  if (!this->customAtomFormat.empty()) {
    file << "Atoms\n\n";
    return;
  }

  file << "Atoms # " << getAtomStyleString(this->atomStyles[0]);
  if (this->atomStyles[0] == AtomStyle::HYBRID) {
    for (size_t i = 1; i < this->atomStyles.size(); ++i) {
      if (this->atomStyles[i] == AtomStyle::NONE) {
        continue;
      }
      file << " " << getAtomStyleString(this->atomStyles[i]);
      if (this->atomStyles[i] == AtomStyle::TDPD) {
        file << " " << resolvedTdpdSpeciesCount;
      }
    }
  } else if (this->atomStyles[0] == AtomStyle::TDPD) {
    file << " " << resolvedTdpdSpeciesCount;
  }
  file << "\n\n";
}

void
DataFileWriter::writeAtoms(std::ostream& file)
{
  const int resolvedTdpdSpeciesCount = this->resolveTdpdSpeciesCount();
  this->writeAtomsHeader(file, resolvedTdpdSpeciesCount);

  const size_t nrOfAtoms = this->universe.getNrOfAtoms();
  if (nrOfAtoms == 0) {
    file << '\n';
    return;
  }

  const std::vector<WriteColumn> columns =
    this->buildWriteColumns(resolvedTdpdSpeciesCount);
  const pylimer_tools::entities::Box box = this->universe.getBox();
  const pylimer_tools::entities::AtomTable& atomTable = this->universe.atoms();

  std::vector<AtomOutputItem> outputItems;
  outputItems.reserve(nrOfAtoms);
  std::vector<uint8_t> vertexHasBeenOutput(nrOfAtoms, 0);

  auto pushVertex = [&](const size_t vertexIdx, const int moleculeIdx) {
    const Eigen::Index base = static_cast<Eigen::Index>(vertexIdx) * 3;
    outputItems.push_back(
      AtomOutputItem{ vertexIdx,
                      moleculeIdx,
                      atomTable.coords[base],
                      atomTable.coords[base + 1],
                      atomTable.coords[base + 2],
                      static_cast<int>(atomTable.nx[vertexIdx]),
                      static_cast<int>(atomTable.ny[vertexIdx]),
                      static_cast<int>(atomTable.nz[vertexIdx]) });
    vertexHasBeenOutput[vertexIdx] = 1;
  };

  // First, output the crosslinker beads (moleculeIdx = 0)
  for (size_t vertexIdx = 0; vertexIdx < nrOfAtoms; ++vertexIdx) {
    if (static_cast<int>(atomTable.types[vertexIdx]) == this->crossLinkerType) {
      pushVertex(vertexIdx, 0);
    }
  }

  // Next, output chain atoms grouped by molecule
  int nMoleculesOutput = 0;
  const std::vector<pylimer_tools::entities::Molecule>& chains =
    this->universe.getChainsWithCrosslinker(this->crossLinkerType);
  for (const pylimer_tools::entities::Molecule& chain : chains) {
    nMoleculesOutput += 1;
    if (this->attemptImageReset) {
      const std::vector<pylimer_tools::entities::Atom> atoms =
        chain.getAtomsLinedUp(
          this->crossLinkerType, this->attemptImageReset, false);
      for (size_t i = 0; i < atoms.size(); ++i) {
        const pylimer_tools::entities::Atom& atom = atoms[i];
        const size_t vertexIdx =
          static_cast<size_t>(atomTable.findVertex(atom.getId()));
        if (vertexHasBeenOutput[vertexIdx] != 0) {
          continue;
        }
        const size_t ip1 = i + 1;
        const size_t swappableMoleculeIdx =
          (2 * i >= atoms.size()) ? (atoms.size() - i) : ip1;
        const int moleculeIdx = this->moleculeIdxSwappable
                                  ? static_cast<int>(swappableMoleculeIdx)
                                  : nMoleculesOutput;
        outputItems.push_back(AtomOutputItem{ vertexIdx,
                                              moleculeIdx,
                                              atom.getX(),
                                              atom.getY(),
                                              atom.getZ(),
                                              atom.getNX(),
                                              atom.getNY(),
                                              atom.getNZ() });
        vertexHasBeenOutput[vertexIdx] = 1;
      }
    } else if (this->moleculeIdxSwappable) {
      const std::vector<pylimer_tools::entities::VertexIdx> linedVertices =
        chain.getVerticesLinedUp(this->crossLinkerType, false);
      const size_t chainSize = linedVertices.size();
      for (size_t i = 0; i < chainSize; ++i) {
        const size_t vertexIdx = static_cast<size_t>(
          atomTable.findVertex(chain.getAtomIdByIdx(linedVertices[i])));
        if (vertexHasBeenOutput[vertexIdx] != 0) {
          continue;
        }
        const size_t ip1 = i + 1;
        const size_t swappableMoleculeIdx =
          (2 * i >= chainSize) ? (chainSize - i) : ip1;
        pushVertex(vertexIdx, static_cast<int>(swappableMoleculeIdx));
      }
    } else {
      const int chainLen = chain.getNrOfAtoms();
      for (int i = 0; i < chainLen; ++i) {
        const size_t vertexIdx =
          static_cast<size_t>(atomTable.findVertex(chain.getAtomIdByIdx(
            static_cast<pylimer_tools::entities::VertexIdx>(i))));
        if (vertexHasBeenOutput[vertexIdx] != 0) {
          continue;
        }
        pushVertex(vertexIdx, nMoleculesOutput);
      }
    }
  }

  // Finally, output any remaining atoms
  for (size_t vertexIdx = 0; vertexIdx < nrOfAtoms; ++vertexIdx) {
    if (vertexHasBeenOutput[vertexIdx] != 0) {
      continue;
    }
    pushVertex(vertexIdx, 0);
  }

  if (this->reindexAtoms) {
    if (atomTable.idsAreContiguousOneBased) {
      this->useFlatIdMap = true;
      this->flatAtomIdOffset = 1;
      this->flatAtomIdMap.assign(nrOfAtoms, -1);
      for (size_t i = 0; i < outputItems.size(); ++i) {
        const pylimer_tools::entities::AtomId origId =
          atomTable.ids[outputItems[i].vertexIdx];
        this->flatAtomIdMap[static_cast<size_t>(origId - 1)] =
          static_cast<pylimer_tools::entities::AtomId>(i + 1);
      }
    } else {
      pylimer_tools::entities::AtomId minId =
        std::numeric_limits<pylimer_tools::entities::AtomId>::max();
      pylimer_tools::entities::AtomId maxId =
        std::numeric_limits<pylimer_tools::entities::AtomId>::min();
      for (size_t i = 0; i < nrOfAtoms; ++i) {
        const pylimer_tools::entities::AtomId id = atomTable.ids[i];
        minId = std::min(minId, id);
        maxId = std::max(maxId, id);
      }
      const pylimer_tools::entities::AtomId maxSpan =
        static_cast<pylimer_tools::entities::AtomId>(
          std::max<size_t>(nrOfAtoms * 4, 1024));
      if (minId >= 0 && (maxId - minId) <= maxSpan) {
        this->useFlatIdMap = true;
        this->flatAtomIdOffset = minId;
        this->flatAtomIdMap.assign(static_cast<size_t>(maxId - minId + 1), -1);
        for (size_t i = 0; i < outputItems.size(); ++i) {
          const pylimer_tools::entities::AtomId origId =
            atomTable.ids[outputItems[i].vertexIdx];
          this->flatAtomIdMap[static_cast<size_t>(origId - minId)] =
            static_cast<pylimer_tools::entities::AtomId>(i + 1);
        }
      } else {
        this->useFlatIdMap = false;
        this->oldNewAtomIdMap.reserve(nrOfAtoms);
        for (size_t i = 0; i < outputItems.size(); ++i) {
          const pylimer_tools::entities::AtomId origId =
            atomTable.ids[outputItems[i].vertexIdx];
          this->oldNewAtomIdMap[origId] =
            static_cast<pylimer_tools::entities::AtomId>(i + 1);
        }
      }
    }
  }

  const bool isCustom = !this->customAtomFormat.empty();
  const bool doReindex = this->reindexAtoms;
  const bool doMoveIntoBox = this->moveIntoBox;
  using FT = AtomFieldDescriptor::FieldType;

  writeFormattedRows(
    file,
    outputItems.size(),
    columns.size() * 14,
    [&](const size_t outIdx, std::string& outBuf) {
      const AtomOutputItem& item = outputItems[outIdx];
      const size_t vertexIdx = item.vertexIdx;
      const pylimer_tools::entities::AtomId atomId =
        doReindex ? static_cast<pylimer_tools::entities::AtomId>(outIdx + 1)
                  : atomTable.ids[vertexIdx];
      const int atomType = static_cast<int>(atomTable.types[vertexIdx]);

      double x = item.x;
      double y = item.y;
      double z = item.z;
      int nx = item.nx;
      int ny = item.ny;
      int nz = item.nz;
      if (doMoveIntoBox) {
        const Eigen::Vector3d unwrapped =
          Eigen::Vector3d(x, y, z) + box.getImageOffset(nx, ny, nz);
        box.wrapCoordinatesWithImageFlags(
          unwrapped[0], unwrapped[1], unwrapped[2], x, y, z, nx, ny, nz);
      }

      for (size_t c = 0; c < columns.size(); ++c) {
        const WriteColumn& col = columns[c];
        if (!isCustom) {
          outBuf.push_back('\t');
        }
        if (col.kind == WriteColumn::Kind::LITERAL) {
          outBuf.append(col.literal);
          continue;
        }
        if (col.kind == WriteColumn::Kind::EXTRA_PROPERTY) {
          appendDouble(outBuf, col.extraValues[vertexIdx]);
          continue;
        }

        switch (col.fieldType) {
          case FT::ATOM_ID:
            appendInteger(outBuf, atomId);
            break;
          case FT::MOLECULE_ID:
            appendInteger(outBuf, item.moleculeIdx);
            break;
          case FT::ATOM_TYPE:
            appendInteger(outBuf, atomType);
            break;
          case FT::X:
            appendDouble(outBuf, x);
            break;
          case FT::Y:
            appendDouble(outBuf, y);
            break;
          case FT::Z:
            appendDouble(outBuf, z);
            break;
          case FT::NX:
            appendInteger(outBuf, nx);
            break;
          case FT::NY:
            appendInteger(outBuf, ny);
            break;
          case FT::NZ:
            appendInteger(outBuf, nz);
            break;
          default:
            throw std::logic_error("Unhandled core field type in writeAtom.");
        }
      }
      outBuf.push_back('\n');
    });

  file << '\n';
}

void
DataFileWriter::writeToFile(const std::string& filePath)
{
  this->oldNewAtomIdMap.clear();
  this->flatAtomIdMap.clear();
  this->flatAtomIdOffset = 0;
  this->useFlatIdMap = false;

  const std::time_t t = std::time(nullptr);
  std::tm tmBuf{};
#ifdef _WIN32
  localtime_s(&tmBuf, &t);
#else
  localtime_r(&t, &tmBuf);
#endif

  const size_t nrOfAtoms = this->universe.getNrOfAtoms();
  const std::map<int, double> masses = this->universe.getMasses();

  int nrOfAtomTypes =
    pylimer_tools::utils::max_element(this->universe.atoms().types, 0);
  if (!masses.empty()) {
    // the masses are sorted by atom type
    nrOfAtomTypes = std::max(nrOfAtomTypes, masses.rbegin()->first);
  }
  if (nrOfAtomTypes < 1 && (nrOfAtoms > 0 || !masses.empty())) {
    nrOfAtomTypes = 1;
  }

  const pylimer_tools::entities::BondList bonds = this->universe.getBonds();
  const std::vector<int32_t>& bondTypes = bonds.type;
  const std::vector<pylimer_tools::entities::AtomId>& bondFrom = bonds.from;
  const std::vector<pylimer_tools::entities::AtomId>& bondTo = bonds.to;
  const size_t nrOfBonds = bondFrom.size();

  int64_t nrOfBondTypes = 0;
  if (nrOfBonds > 0) {
    nrOfBondTypes = static_cast<int64_t>(std::max<int32_t>(
      1, pylimer_tools::utils::max_element<int32_t>(bondTypes, 1)));
  }

  const pylimer_tools::entities::AngleList& angles = this->universe.getAngles();
  size_t nrOfAngles = 0;
  int64_t nrOfAngleTypes = 0;
  if (this->includeAngles) {
    nrOfAngles = angles.size();
    if (nrOfAngles > 0) {
      nrOfAngleTypes = static_cast<int64_t>(std::max<int32_t>(
        1, pylimer_tools::utils::max_element<int32_t>(angles.type, 0)));
    }
  }

  const pylimer_tools::entities::DihedralList& dihedralAngles =
    this->universe.getDihedralAngles();
  size_t nrOfDihedrals = 0;
  int64_t nrOfDihedralAngleTypes = 0;
  if (this->includeDihedralAngles) {
    nrOfDihedrals = dihedralAngles.size();
    if (nrOfDihedrals > 0) {
      nrOfDihedralAngleTypes = std::max<int64_t>(
        1, pylimer_tools::utils::max_element<int64_t>(dihedralAngles.type, 0));
    }
  }

  const pylimer_tools::entities::Box writeBox = this->universe.getBox();
  if (writeBox.isTriclinic()) {
    RUNTIME_EXP_IFN(
      writeBox.isLammpsTriclinic(),
      "LAMMPS data files require upper-triangular triclinic boxes "
      "(xy, xz, yz).");
  }

  const CompressionFormat resolvedFormat =
    resolveOutputCompression(filePath, this->compressionFormat);
  // Declare ioBuffer before plainFile so plainFile is destroyed while ioBuffer
  // is still alive.
  std::vector<char> ioBuffer;
  std::ofstream plainFile;
  std::unique_ptr<CompressedOStream> compressedFile;
  std::ostream* filePtr = nullptr;

  if (resolvedFormat == CompressionFormat::NONE) {
    ioBuffer.resize(WRITE_IO_BUFFER_SIZE);
    plainFile.rdbuf()->pubsetbuf(ioBuffer.data(),
                                 static_cast<std::streamsize>(ioBuffer.size()));
    plainFile.imbue(std::locale::classic());
    plainFile.open(filePath, std::ios::out | std::ios::trunc);
    if (!plainFile.is_open()) {
      throw std::invalid_argument("Failed to open '" + filePath +
                                  "' for writing.");
    }
    filePtr = &plainFile;
  } else {
    compressedFile = std::make_unique<CompressedOStream>(
      filePath, resolvedFormat, this->compressionLevel);
    compressedFile->imbue(std::locale::classic());
    filePtr = compressedFile.get();
  }

  std::ostream& file = *filePtr;
  file.imbue(std::locale::classic());
  file << std::setprecision(std::numeric_limits<double>::digits10 + 1);

  // write header
  file << "LAMMPS file generated using pylimer_tools at "
       << std::put_time(&tmBuf, "%Y/%m/%d %H-%M-%S") << ".\n\n";
  file << "\t " << nrOfAtoms << " atoms\n";
  file << "\t " << nrOfBonds << " bonds\n";
  file << "\t " << nrOfAngles << " angles\n";
  file << "\t " << nrOfDihedrals << " dihedrals\n";
  file << "\t " << 0 << " impropers\n";
  file << "\n";
  file << "\t " << nrOfAtomTypes << " atom types\n";
  file << "\t " << nrOfBondTypes << " bond types\n";
  file << "\t " << nrOfAngleTypes << " angle types\n";
  file << "\t " << nrOfDihedralAngleTypes << " dihedral types\n";
  file << "\t " << 0 << " improper types\n";
  file << "\n";

  file << "\t " << writeBox.getLowX() << " " << writeBox.getHighX()
       << " xlo xhi\n";
  file << "\t " << writeBox.getLowY() << " " << writeBox.getHighY()
       << " ylo yhi\n";
  file << "\t " << writeBox.getLowZ() << " " << writeBox.getHighZ()
       << " zlo zhi\n";
  if (writeBox.isTriclinic()) {
    file << "\t " << writeBox.getTiltXY() << " " << writeBox.getTiltXZ() << " "
         << writeBox.getTiltYZ() << " xy xz yz\n";
  }
  file << "\n";

  // write masses
  if (!masses.empty()) {
    file << "Masses\n\n";
    for (const std::pair<const int, double>& massPair : masses) {
      file << '\t' << massPair.first << ' ' << massPair.second << '\n';
    }
    file << '\n';
  }

  // write atoms
  this->writeAtoms(file);

  // write velocities
  if (nrOfAtoms > 0 && this->includeVelocities &&
      this->universe.vertexPropertyExists("vx") &&
      this->universe.vertexPropertyExists("vy") &&
      this->universe.vertexPropertyExists("vz")) {
    const std::vector<pylimer_tools::entities::AtomId>& atomIds =
      this->universe.atoms().ids;
    const std::vector<double> vx =
      this->universe.getPropertyValues<double>("vx");
    const std::vector<double> vy =
      this->universe.getPropertyValues<double>("vy");
    const std::vector<double> vz =
      this->universe.getPropertyValues<double>("vz");

    file << "Velocities\n\n";
    writeFormattedRows(
      file, nrOfAtoms, 64, [&](const size_t i, std::string& outBuf) {
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(atomIds[i]));
        outBuf.push_back('\t');
        appendDouble(outBuf, vx[i]);
        outBuf.push_back('\t');
        appendDouble(outBuf, vy[i]);
        outBuf.push_back('\t');
        appendDouble(outBuf, vz[i]);
        outBuf.push_back('\n');
      });
    file << '\n';
  }

  // write bonds
  if (nrOfBonds > 0) {
    file << "Bonds\n\n";
    writeFormattedRows(
      file, nrOfBonds, 32, [&](const size_t i, std::string& outBuf) {
        int32_t bondType = bondTypes[i];
        if (bondType == -1) {
          bondType = 1;
        }
        outBuf.push_back('\t');
        appendInteger(outBuf, i + 1);
        outBuf.push_back('\t');
        appendInteger(outBuf, bondType);
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(bondFrom[i]));
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(bondTo[i]));
        outBuf.push_back('\n');
      });
    file << '\n';
  }

  // write angles
  if (this->includeAngles && nrOfAngles > 0) {
    const std::vector<int32_t>& angleTypes = angles.type;
    const std::vector<pylimer_tools::entities::AtomId>& angleFrom = angles.from;
    const std::vector<pylimer_tools::entities::AtomId>& angleVia = angles.via;
    const std::vector<pylimer_tools::entities::AtomId>& angleTo = angles.to;

    file << "Angles\n\n";
    writeFormattedRows(
      file, nrOfAngles, 40, [&](const size_t i, std::string& outBuf) {
        outBuf.push_back('\t');
        appendInteger(outBuf, i + 1);
        outBuf.push_back('\t');
        appendInteger(outBuf, angleTypes[i]);
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(angleFrom[i]));
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(angleVia[i]));
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(angleTo[i]));
        outBuf.push_back('\n');
      });
    file << '\n';
  }

  // write dihedral angles
  if (this->includeDihedralAngles && nrOfDihedrals > 0) {
    const std::vector<int64_t>& dihedralTypes = dihedralAngles.type;
    const std::vector<pylimer_tools::entities::AtomId>& dihedralFrom =
      dihedralAngles.from;
    const std::vector<pylimer_tools::entities::AtomId>& dihedralVia1 =
      dihedralAngles.via1;
    const std::vector<pylimer_tools::entities::AtomId>& dihedralVia2 =
      dihedralAngles.via2;
    const std::vector<pylimer_tools::entities::AtomId>& dihedralTo =
      dihedralAngles.to;

    file << "Dihedrals\n\n";
    writeFormattedRows(
      file, nrOfDihedrals, 48, [&](const size_t i, std::string& outBuf) {
        outBuf.push_back('\t');
        appendInteger(outBuf, i + 1);
        outBuf.push_back('\t');
        appendInteger(outBuf, dihedralTypes[i]);
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(dihedralFrom[i]));
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(dihedralVia1[i]));
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(dihedralVia2[i]));
        outBuf.push_back('\t');
        appendInteger(outBuf, this->mapAtomId(dihedralTo[i]));
        outBuf.push_back('\n');
      });
    file << '\n';
  }

  if (compressedFile != nullptr) {
    const bool streamFailed = !file || file.fail() || file.bad();
    compressedFile->close();
    if (streamFailed) {
      throw std::runtime_error("Failed to write compressed data file '" +
                               filePath + "'.");
    }
  } else {
    const bool failedBeforeClose =
      !plainFile || plainFile.fail() || plainFile.bad();
    plainFile.close();
    if (failedBeforeClose || plainFile.fail() || plainFile.bad()) {
      throw std::runtime_error("Failed to write data file '" + filePath + "'.");
    }
  }
}

} // namespace pylimer_tools::utils
