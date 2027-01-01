#ifndef DATA_FILE_WRITER_H
#define DATA_FILE_WRITER_H

#include "../entities/Atom.h"
#include "../entities/Universe.h"
#include "../utils/LammpsAtomStyle.h"
#include "CompressedStream.h"
#include <fstream>
#include <ostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::utils {

class DataFileWriter
{
public:
  explicit DataFileWriter(const pylimer_tools::entities::Universe& u)
    : universe(u)
  {
  }

  void setUniverseToWrite(const pylimer_tools::entities::Universe& u)
  {
    this->universe = u;
  }

  void configIncludeAngles(const bool doIncludeAngles)
  {
    this->includeAngles = doIncludeAngles;
  }

  void configIncludeDihedralAngles(const bool doIncludeDihedralAngles)
  {
    this->includeDihedralAngles = doIncludeDihedralAngles;
  }

  void configIncludeVelocities(const bool includeV)
  {
    this->includeVelocities = includeV;
  }

  void configMoveIntoBox(const bool doMoveIntoBox = true)
  {
    this->moveIntoBox = doMoveIntoBox;
  }

  void configAttemptImageReset(const bool doImageReset = true)
  {
    this->attemptImageReset = doImageReset;
  }

  void configAtomStyle(const AtomStyle newAtomStyle = AtomStyle::ANGLE)
  {
    this->atomStyles = { newAtomStyle };
  }

  void configAtomStyles(const std::vector<AtomStyle>& newAtomStyles);

  void configTdpdSpeciesCount(const int speciesCount)
  {
    this->tdpdSpeciesCount = speciesCount;
  }

  void setCustomAtomFormat(const std::string& atomFormat);

  void configMoleculeIdxForSwap(const bool includeSwap)
  {
    this->moleculeIdxSwappable = includeSwap;
  }

  void configCrosslinkerType(const int newCrossLinkerType)
  {
    this->crossLinkerType = newCrossLinkerType;
  }

  void configReindexAtoms(const bool reindex = true)
  {
    this->reindexAtoms = reindex;
  }

  void configCompression(
    const CompressionFormat format = CompressionFormat::AUTO)
  {
    this->compressionFormat = format;
  }

  void configCompressionLevel(const int level = 0)
  {
    if (level < 0) {
      throw std::invalid_argument(
        "Compression level must be >= 0 (0 selects default), got " +
        std::to_string(level) + ".");
    }
    this->compressionLevel = level;
  }

  void writeToFile(const std::string& filePath);

private:
  struct CustomFormatPart
  {
    enum class Kind
    {
      LITERAL,
      FIELD,
      EXTRA_PROPERTY
    };

    Kind kind;
    std::string text;
    AtomFieldDescriptor::FieldType fieldType =
      AtomFieldDescriptor::FieldType::ATOM_ID;
  };

  struct WriteColumn
  {
    enum class Kind
    {
      LITERAL,
      FIELD,
      EXTRA_PROPERTY
    };

    Kind kind;
    std::string literal;
    AtomFieldDescriptor::FieldType fieldType =
      AtomFieldDescriptor::FieldType::ATOM_ID;
    std::vector<double> extraValues;
  };

  // properties
  pylimer_tools::entities::Universe universe;
  std::unordered_map<pylimer_tools::entities::AtomId,
                     pylimer_tools::entities::AtomId>
    oldNewAtomIdMap;
  std::vector<pylimer_tools::entities::AtomId> flatAtomIdMap;
  pylimer_tools::entities::AtomId flatAtomIdOffset = 0;
  bool useFlatIdMap = false;

  // config
  bool includeAngles = true;
  bool includeDihedralAngles = true;
  bool includeVelocities = true;
  bool moleculeIdxSwappable = false;
  int crossLinkerType = 2;
  bool reindexAtoms = false;
  bool moveIntoBox = false;
  bool attemptImageReset = false;
  std::vector<AtomStyle> atomStyles = { AtomStyle::ANGLE };
  int tdpdSpeciesCount = 0; // <= 0 means auto-detect cc1, cc2, ...
  std::string customAtomFormat;
  std::vector<CustomFormatPart> customFormatParts;
  CompressionFormat compressionFormat = CompressionFormat::AUTO;
  int compressionLevel = 0;

  // helpers
  [[nodiscard]] pylimer_tools::entities::AtomId mapAtomId(
    pylimer_tools::entities::AtomId originalId) const;
  [[nodiscard]] int resolveTdpdSpeciesCount() const;
  [[nodiscard]] std::vector<WriteColumn> buildWriteColumns(
    int resolvedTdpdSpeciesCount) const;
  void writeAtomsHeader(std::ostream& file, int resolvedTdpdSpeciesCount) const;
  void writeAtoms(std::ostream& file);
};

} // namespace pylimer_tools::utils

#endif
