#include "DataFileParser.h"
#include "../utils/StringUtils.h"
#include "../utils/utilityMacros.h"
#include <algorithm>
#include <cstdint>
#include <filesystem>
#include <fstream> // std::ifstream
#include <initializer_list>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pylimer_tools::utils {

namespace {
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

  std::string_view cleanDataFileLine(const std::string_view rawLine)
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
                          const char* entityName,
                          const char* sectionName)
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
} // namespace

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

bool
DataFileParser::nextNonEmptyDataLine(std::ifstream& file, std::string& lineOut)
{
  while (std::getline(file, lineOut)) {
    const size_t commentPos = lineOut.find('#');
    if (commentPos != std::string::npos) {
      lineOut.erase(commentPos);
    }
    const size_t endPos =
      lineOut.find_last_not_of(pylimer_tools::utils::WHITESPACE_VIEW);
    if (endPos == std::string::npos) {
      continue;
    }
    lineOut.erase(endPos + 1);
    return true;
  }
  return false;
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

  std::ifstream file(filePath);
  if (!file.is_open()) {
    throw std::invalid_argument("File to read (" + filePath +
                                "): failed to open.");
  }

  this->reset();

  std::string rawLine;
  // First line of a LAMMPS data file is always a title/comment line
  if (!std::getline(file, rawLine)) {
    return;
  }

  bool hasPendingSection = false;
  while (std::getline(file, rawLine)) {
    const std::string_view cleaned = cleanDataFileLine(rawLine);
    if (cleaned.empty()) {
      continue;
    }
    if (isDataFileSectionHeader(cleaned)) {
      hasPendingSection = true;
      break;
    }
    this->readNs(cleaned);
  }

  RUNTIME_EXP_IFN(this->nAtoms >= 0 && this->nBonds >= 0 &&
                    this->nAngles >= 0 && this->nDihedralAngles >= 0,
                  "Negative entity count encountered in data file header.");

  // reserve space for atom, bond, angle, and dihedral data
  const size_t nAtomsSz = static_cast<size_t>(this->nAtoms);
  this->atomIds.reserve(nAtomsSz);
  this->atomTypes.reserve(nAtomsSz);
  this->moleculeIds.reserve(nAtomsSz);
  this->atomX.reserve(nAtomsSz);
  this->atomY.reserve(nAtomsSz);
  this->atomZ.reserve(nAtomsSz);
  this->atomNx.reserve(nAtomsSz);
  this->atomNy.reserve(nAtomsSz);
  this->atomNz.reserve(nAtomsSz);

  const size_t nBondsSz = static_cast<size_t>(this->nBonds);
  this->bondIds.reserve(nBondsSz);
  this->bondTypes.reserve(nBondsSz);
  this->bondFrom.reserve(nBondsSz);
  this->bondTo.reserve(nBondsSz);

  const size_t nAnglesSz = static_cast<size_t>(this->nAngles);
  this->angleIds.reserve(nAnglesSz);
  this->angleTypes.reserve(nAnglesSz);
  this->angleFrom.reserve(nAnglesSz);
  this->angleVia.reserve(nAnglesSz);
  this->angleTo.reserve(nAnglesSz);

  const size_t nDihedralAnglesSz = static_cast<size_t>(this->nDihedralAngles);
  this->dihedralAngleIds.reserve(nDihedralAnglesSz);
  this->dihedralAngleTypes.reserve(nDihedralAnglesSz);
  this->dihedralAngleFrom.reserve(nDihedralAnglesSz);
  this->dihedralAngleVia1.reserve(nDihedralAnglesSz);
  this->dihedralAngleVia2.reserve(nDihedralAnglesSz);
  this->dihedralAngleTo.reserve(nDihedralAnglesSz);

  std::vector<AtomStyle> effectiveAtomStyles =
    atomStyles.empty() ? std::vector<AtomStyle>{ AtomStyle::ANGLE }
                       : atomStyles;
  std::vector<long int> pendingVelAtomIds;
  std::vector<double> pendingVx;
  std::vector<double> pendingVy;
  std::vector<double> pendingVz;
  int pendingExtraVelCols = -1;

  while (hasPendingSection) {
    const std::string_view sectionName = cleanDataFileLine(rawLine);
    hasPendingSection = false;

    if (sectionName == "Masses") {
      while (std::getline(file, rawLine)) {
        const std::string_view cleaned = cleanDataFileLine(rawLine);
        if (cleaned.empty()) {
          continue;
        }
        if (isDataFileSectionHeader(cleaned)) {
          hasPendingSection = true;
          break;
        }
        this->readMass(cleaned);
      }
    } else if (sectionName == "Atoms") {
      std::vector<AtomStyle> effStyles = effectiveAtomStyles;
      int tdpdSpeciesCount = defaultTdpdSpeciesCount;
      const size_t hashPos = rawLine.find('#');
      if (hashPos != std::string::npos) {
        std::string_view commentView =
          std::string_view(rawLine).substr(hashPos + 1);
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
      this->readAtomsSection(file, effStyles, tdpdSpeciesCount);
    } else if (sectionName == "Bonds") {
      this->readBonds(file);
    } else if (sectionName == "Angles") {
      this->readAngles(file);
    } else if (sectionName == "Dihedrals") {
      this->readDihedralAngles(file);
    } else if (sectionName == "Velocities") {
      this->readVelocities(file,
                           getExtraVelocityCols(effectiveAtomStyles),
                           pendingVelAtomIds,
                           pendingVx,
                           pendingVy,
                           pendingVz,
                           pendingExtraVelCols);
    }

    if (!hasPendingSection) {
      while (std::getline(file, rawLine)) {
        const std::string_view cleaned = cleanDataFileLine(rawLine);
        if (isDataFileSectionHeader(cleaned)) {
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
  const auto parseOneInt =
    [&line](const std::initializer_list<std::string_view> expected) -> int {
    std::string_view cursor = line;
    int val = 0;
    RUNTIME_EXP_IFN(pylimer_tools::utils::parseNumericToken(cursor, val) &&
                      consumeExactTokens(cursor, expected),
                    "Failed to parse count in header line '" +
                      std::string(line) + "'.");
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

  if (line.find("atoms") != std::string_view::npos) {
    this->nAtoms = parseOneInt({ "atoms" });
  } else if (line.find("bonds") != std::string_view::npos) {
    this->nBonds = parseOneInt({ "bonds" });
  } else if (line.find("angles") != std::string_view::npos) {
    this->nAngles = parseOneInt({ "angles" });
  } else if (line.find("dihedrals") != std::string_view::npos) {
    this->nDihedralAngles = parseOneInt({ "dihedrals" });
  } else if (line.find("atom types") != std::string_view::npos) {
    this->nAtomTypes = parseOneInt({ "atom", "types" });
  } else if (line.find("bond types") != std::string_view::npos) {
    this->nBondTypes = parseOneInt({ "bond", "types" });
  } else if (line.find("angle types") != std::string_view::npos) {
    this->nAngleTypes = parseOneInt({ "angle", "types" });
  } else if (line.find("dihedral types") != std::string_view::npos) {
    this->nDihedralAngleTypes = parseOneInt({ "dihedral", "types" });
  } else if (line.find("xlo xhi") != std::string_view::npos) {
    parseTwoDoubles(this->xLo, this->xHi, { "xlo", "xhi" });
  } else if (line.find("ylo yhi") != std::string_view::npos) {
    parseTwoDoubles(this->yLo, this->yHi, { "ylo", "yhi" });
  } else if (line.find("zlo zhi") != std::string_view::npos) {
    parseTwoDoubles(this->zLo, this->zHi, { "zlo", "zhi" });
  } else if (line.find("xy xz yz") != std::string_view::npos) {
    std::string_view cursor = line;
    double xy = 0.0;
    double xz = 0.0;
    double yz = 0.0;
    RUNTIME_EXP_IFN(pylimer_tools::utils::parseNumericToken(cursor, xy) &&
                      pylimer_tools::utils::parseNumericToken(cursor, xz) &&
                      pylimer_tools::utils::parseNumericToken(cursor, yz) &&
                      consumeExactTokens(cursor, { "xy", "xz", "yz" }),
                    "Failed to parse triclinic tilt factors in header line '" +
                      std::string(line) + "'.");
    if (xy != 0.0 || xz != 0.0 || yz != 0.0) {
      throw std::invalid_argument(
        "Non-zero triclinic tilt factors (xy=" + std::to_string(xy) +
        ", xz=" + std::to_string(xz) + ", yz=" + std::to_string(yz) +
        ") are not supported in DataFileParser.");
    }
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

const DataFileParser::AtomFieldDescriptor&
DataFileParser::getAtomStyleDescriptor(const AtomStyle style)
{
  using FT = AtomFieldDescriptor::FieldType;

  switch (style) {
    case AtomStyle::ANGLE:
    case AtomStyle::BOND:
    case AtomStyle::MOLECULAR: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::MOLECULE_ID, FT::ATOM_TYPE, FT::X, FT::Y,
        FT::Z,       FT::NX,          FT::NY,        FT::NZ
      };
      return desc;
    }

    case AtomStyle::ATOMIC: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::X, FT::Y, FT::Z, FT::NX, FT::NY, FT::NZ
      };
      return desc;
    }

    case AtomStyle::BODY: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::BODYFLAG, FT::MASS, FT::X,
        FT::Y,       FT::Z,         FT::NX,       FT::NY,   FT::NZ
      };
      return desc;
    }

    case AtomStyle::BPM_SPHERE: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::MOLECULE_ID, FT::ATOM_TYPE, FT::DIAMETER,
        FT::DENSITY, FT::X,           FT::Y,         FT::Z,
        FT::NX,      FT::NY,          FT::NZ
      };
      return desc;
    }

    case AtomStyle::CHARGE: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::ATOM_CHARGE, FT::X, FT::Y,
        FT::Z,       FT::NX,        FT::NY,          FT::NZ
      };
      return desc;
    }

    case AtomStyle::DIELECTRIC: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::ATOM_CHARGE, FT::X,    FT::Y,  FT::Z,
        FT::MUX,     FT::MUY,       FT::MUZ,         FT::AREA, FT::ED, FT::EM,
        FT::EPSILON, FT::CURVATURE, FT::NX,          FT::NY,   FT::NZ
      };
      return desc;
    }

    case AtomStyle::DIPOLE: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::ATOM_CHARGE, FT::X,  FT::Y,  FT::Z,
        FT::MUX,     FT::MUY,       FT::MUZ,         FT::NX, FT::NY, FT::NZ
      };
      return desc;
    }

    case AtomStyle::DPD: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::THETA, FT::X, FT::Y,
        FT::Z,       FT::NX,        FT::NY,    FT::NZ
      };
      return desc;
    }

    case AtomStyle::EDPD: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::EDPD_TEMP, FT::EDPD_CV, FT::X,
        FT::Y,       FT::Z,         FT::NX,        FT::NY,      FT::NZ
      };
      return desc;
    }

    case AtomStyle::ELECTRON: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::ATOM_CHARGE, FT::ESPIN,
        FT::ERADIUS, FT::X,         FT::Y,           FT::Z,
        FT::NX,      FT::NY,        FT::NZ
      };
      return desc;
    }

    case AtomStyle::ELLIPSOID: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::ELLIPSOIDFLAG,
        FT::DENSITY, FT::X,         FT::Y,
        FT::Z,       FT::NX,        FT::NY,
        FT::NZ
      };
      return desc;
    }

    case AtomStyle::LINE: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::MOLECULE_ID, FT::ATOM_TYPE, FT::LINEFLAG,
        FT::DENSITY, FT::X,           FT::Y,         FT::Z,
        FT::NX,      FT::NY,          FT::NZ
      };
      return desc;
    }

    case AtomStyle::MDPD: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::RHO, FT::X, FT::Y,
        FT::Z,       FT::NX,        FT::NY,  FT::NZ
      };
      return desc;
    }

    case AtomStyle::PERI: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::VOLUME, FT::DENSITY, FT::X,
        FT::Y,       FT::Z,         FT::NX,     FT::NY,      FT::NZ
      };
      return desc;
    }

    case AtomStyle::RHEO: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::STATUS, FT::RHO, FT::X,
        FT::Y,       FT::Z,         FT::NX,     FT::NY,  FT::NZ
      };
      return desc;
    }

    case AtomStyle::RHEO_THERMAL: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::STATUS, FT::RHO, FT::ENERGY, FT::X,
        FT::Y,       FT::Z,         FT::NX,     FT::NY,  FT::NZ
      };
      return desc;
    }

    case AtomStyle::SMD: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::MOLECULE_ID, FT::VOLUME,
        FT::MASS,    FT::KRADIUS,   FT::CRADIUS,     FT::X0,
        FT::Y0,      FT::Z0,        FT::X,           FT::Y,
        FT::Z,       FT::NX,        FT::NY,          FT::NZ
      };
      return desc;
    }

    case AtomStyle::SPH: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::RHO, FT::ESPH, FT::CV, FT::X,
        FT::Y,       FT::Z,         FT::NX,  FT::NY,   FT::NZ
      };
      return desc;
    }

    case AtomStyle::SPHERE: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::DIAMETER, FT::DENSITY, FT::X,
        FT::Y,       FT::Z,         FT::NX,       FT::NY,      FT::NZ
      };
      return desc;
    }

    case AtomStyle::SPIN: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::X,  FT::Y,  FT::Z,  FT::SPX,
        FT::SPY,     FT::SPZ,       FT::SP, FT::NX, FT::NY, FT::NZ
      };
      return desc;
    }

    case AtomStyle::TDPD: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::X,  FT::Y,  FT::Z,
        FT::CC1,     FT::CC2,       FT::NX, FT::NY, FT::NZ
      };
      return desc;
    }

    case AtomStyle::TEMPLATE: {
      static const AtomFieldDescriptor desc = { FT::ATOM_ID,
                                                FT::ATOM_TYPE,
                                                FT::MOLECULE_ID,
                                                FT::TEMPLATE_INDEX,
                                                FT::TEMPLATE_ATOM,
                                                FT::X,
                                                FT::Y,
                                                FT::Z,
                                                FT::NX,
                                                FT::NY,
                                                FT::NZ };
      return desc;
    }

    case AtomStyle::TRI: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::MOLECULE_ID, FT::ATOM_TYPE, FT::TRIANGLEFLAG,
        FT::DENSITY, FT::X,           FT::Y,         FT::Z,
        FT::NX,      FT::NY,          FT::NZ
      };
      return desc;
    }

    case AtomStyle::WAVEPACKET: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::ATOM_TYPE, FT::ATOM_CHARGE, FT::ESPIN, FT::ERADIUS,
        FT::ETAG,    FT::CS_RE,     FT::CS_IM,       FT::X,     FT::Y,
        FT::Z,       FT::NX,        FT::NY,          FT::NZ
      };
      return desc;
    }

    case AtomStyle::FULL: {
      static const AtomFieldDescriptor desc = {
        FT::ATOM_ID, FT::MOLECULE_ID, FT::ATOM_TYPE, FT::ATOM_CHARGE, FT::X,
        FT::Y,       FT::Z,           FT::NX,        FT::NY,          FT::NZ
      };
      return desc;
    }

    default:
      throw std::invalid_argument("Unsupported atom style (" +
                                  getAtomStyleString(style) +
                                  ") for generic parsing");
  }
}

DataFileParser::AtomFieldDescriptor
DataFileParser::buildHybridAtomStyleDescriptor(
  const std::vector<AtomStyle>& subStyles)
{
  using FT = AtomFieldDescriptor::FieldType;

  std::vector<AtomStyle> effectiveSubStyles;
  effectiveSubStyles.reserve(subStyles.size());
  for (const AtomStyle subStyle : subStyles) {
    if (subStyle == AtomStyle::NONE) {
      continue;
    }
    if (subStyle == AtomStyle::HYBRID) {
      throw std::invalid_argument("Nested hybrid atom styles are not allowed.");
    }
    effectiveSubStyles.push_back(subStyle);
  }

  if (effectiveSubStyles.empty()) {
    throw std::invalid_argument(
      "Hybrid atom style requires at least one sub-style.");
  }

  std::vector<FT> fields = { FT::ATOM_ID, FT::ATOM_TYPE, FT::X, FT::Y, FT::Z };

  const auto isBaseOrImageField = [](const FT f) -> bool {
    return f == FT::ATOM_ID || f == FT::ATOM_TYPE || f == FT::X || f == FT::Y ||
           f == FT::Z || f == FT::NX || f == FT::NY || f == FT::NZ;
  };

  for (const AtomStyle subStyle : effectiveSubStyles) {
    const AtomFieldDescriptor& subDesc = getAtomStyleDescriptor(subStyle);
    for (const FT field : subDesc.fields) {
      if (isBaseOrImageField(field)) {
        continue;
      }
      if (std::find(fields.begin(), fields.end(), field) == fields.end()) {
        fields.push_back(field);
      }
    }
  }

  fields.push_back(FT::NX);
  fields.push_back(FT::NY);
  fields.push_back(FT::NZ);

  return AtomFieldDescriptor(std::move(fields));
}

void
DataFileParser::readAtomsSection(std::ifstream& file,
                                 const std::vector<AtomStyle>& atomStyles,
                                 const int tdpdSpeciesCount)
{
  if (this->nAtoms <= 0) {
    return;
  }

  if (atomStyles.empty()) {
    throw std::invalid_argument("At least one atom style must be specified.");
  }

  const AtomStyle primaryStyle = atomStyles[0];
  std::optional<AtomFieldDescriptor> hybridDescriptor;
  const AtomFieldDescriptor* descriptorPtr = nullptr;
  if (primaryStyle == AtomStyle::HYBRID) {
    const std::vector<AtomStyle> subStyles(atomStyles.begin() + 1,
                                           atomStyles.end());
    hybridDescriptor.emplace(buildHybridAtomStyleDescriptor(subStyles));
    descriptorPtr = &(*hybridDescriptor);
  } else {
    descriptorPtr = &getAtomStyleDescriptor(primaryStyle);
  }

  const AtomFieldDescriptor& descriptor = *descriptorPtr;
  using FT = AtomFieldDescriptor::FieldType;

  struct ColumnPlan
  {
    FT type;
    std::vector<double>* extraVec = nullptr;
  };

  const size_t nAtomsSz = static_cast<size_t>(this->nAtoms);
  std::vector<ColumnPlan> columns;
  columns.reserve(descriptor.fields.size());
  for (const FT fieldType : descriptor.fields) {
    if (fieldType == FT::CC1) {
      const int nSpecies = std::max(1, tdpdSpeciesCount);
      for (int s = 1; s <= nSpecies; ++s) {
        std::vector<double>& vec =
          this->additionalAtomData["cc" + std::to_string(s)];
        vec.reserve(nAtomsSz);
        columns.push_back(ColumnPlan{ FT::CC1, &vec });
      }
      continue;
    }
    if (fieldType == FT::CC2) {
      continue;
    }
    const char* key = AtomFieldDescriptor::getExtraFieldKey(fieldType);
    if (key != nullptr) {
      std::vector<double>& vec = this->additionalAtomData[key];
      vec.reserve(nAtomsSz);
      columns.push_back(ColumnPlan{ fieldType, &vec });
    } else {
      columns.push_back(ColumnPlan{ fieldType, nullptr });
    }
  }

  const size_t numFields = columns.size();
  const int minRequiredFields = static_cast<int>(numFields) - 3;
  const int fullRequiredFields = static_cast<int>(numFields);

  this->readSectionLines(
    file, this->nAtoms, "atoms", [&](const std::string& line) {
      const char* cursor = line.data();
      const char* const lineEnd = cursor + line.size();
      int resFound = 0;

      for (size_t f = 0; f < numFields; ++f) {
        if (columns[f].extraVec != nullptr) {
          double val = 0.0;
          if (!pylimer_tools::utils::parseNumericToken(
                cursor,
                lineEnd,
                val,
                pylimer_tools::utils::FloatParsePolicy::ALLOW_NAN)) {
            break;
          }
          columns[f].extraVec->push_back(val);
          ++resFound;
          continue;
        }

        bool ok = false;
        switch (columns[f].type) {
          case FT::ATOM_ID: {
            long int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomIds.push_back(val);
            }
            break;
          }
          case FT::MOLECULE_ID: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->moleculeIds.push_back(val);
            }
            break;
          }
          case FT::ATOM_TYPE: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomTypes.push_back(val);
            }
            break;
          }
          case FT::X: {
            double val = 0.0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomX.push_back(val);
            }
            break;
          }
          case FT::Y: {
            double val = 0.0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomY.push_back(val);
            }
            break;
          }
          case FT::Z: {
            double val = 0.0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomZ.push_back(val);
            }
            break;
          }
          case FT::NX: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomNx.push_back(val);
            }
            break;
          }
          case FT::NY: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomNy.push_back(val);
            }
            break;
          }
          case FT::NZ: {
            int val = 0;
            ok = pylimer_tools::utils::parseNumericToken(cursor, lineEnd, val);
            if (ok) {
              this->atomNz.push_back(val);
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

      const std::string_view remaining(cursor,
                                       static_cast<size_t>(lineEnd - cursor));
      RUNTIME_EXP_IFN(
        (resFound == minRequiredFields || resFound == fullRequiredFields) &&
          !pylimer_tools::utils::hasRemainingTokens(remaining),
        "Invalid atom format in line '" + line + "': parsed " +
          std::to_string(resFound) + " fields.");

      if (resFound == minRequiredFields) {
        this->atomNx.push_back(0);
        this->atomNy.push_back(0);
        this->atomNz.push_back(0);
      }

      // Set default molecule ID for styles that don't have it
      if (!descriptor.hasMoleculeId) {
        this->moleculeIds.push_back(0);
      }
    });
}

template<typename ParseFn>
void
DataFileParser::readSectionLines(std::ifstream& file,
                                 const int count,
                                 const char* sectionName,
                                 ParseFn&& parseLine)
{
  if (count <= 0) {
    return;
  }

  std::string line;
  for (int i = 0; i < count; ++i) {
    if (!nextNonEmptyDataLine(file, line)) {
      if (i == 0) {
        throw std::runtime_error(
          std::string("Data file ended too early. Not able to read any ") +
          sectionName + ".");
      }
      throw std::runtime_error(
        std::string("Data file ended too early. Not enough ") + sectionName +
        " read. Read " + std::to_string(i) + " of " + std::to_string(count) +
        " expected " + sectionName + ".");
    }
    parseLine(line);
  }
}

void
DataFileParser::readBonds(std::ifstream& file)
{
  this->readSectionLines(file,
                         this->nBonds,
                         "bonds",
                         [this](const std::string& l) { this->readBond(l); });
}

void
DataFileParser::readBond(const std::string& line)
{
  const char* cursor = line.data();
  const char* const lineEnd = cursor + line.size();
  long int bondId = 0, newBondFrom = 0, newBondTo = 0;
  int bondType = 0;
  const bool ok =
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, bondId) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, bondType) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newBondFrom) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newBondTo) &&
    !pylimer_tools::utils::hasRemainingTokens(
      std::string_view(cursor, static_cast<size_t>(lineEnd - cursor)));
  RUNTIME_EXP_IFN(ok, "Invalid bond line '" + line + "'.");
  this->bondIds.push_back(bondId);
  this->bondTypes.push_back(bondType);
  this->bondFrom.push_back(newBondFrom);
  this->bondTo.push_back(newBondTo);
}

void
DataFileParser::readAngles(std::ifstream& file)
{
  this->readSectionLines(file,
                         this->nAngles,
                         "angles",
                         [this](const std::string& l) { this->readAngle(l); });
}

void
DataFileParser::readAngle(const std::string& line)
{
  const char* cursor = line.data();
  const char* const lineEnd = cursor + line.size();
  long int newAngleId = 0, newAngleFrom = 0, newAngleVia = 0, newAngleTo = 0;
  int newAngleType = 0;
  const bool ok =
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleId) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleType) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleFrom) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleVia) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleTo) &&
    !pylimer_tools::utils::hasRemainingTokens(
      std::string_view(cursor, static_cast<size_t>(lineEnd - cursor)));
  RUNTIME_EXP_IFN(ok, "Invalid angle line '" + line + "'.");

  this->angleIds.push_back(newAngleId);
  this->angleTypes.push_back(newAngleType);
  this->angleFrom.push_back(newAngleFrom);
  this->angleVia.push_back(newAngleVia);
  this->angleTo.push_back(newAngleTo);
}

void
DataFileParser::readDihedralAngles(std::ifstream& file)
{
  this->readSectionLines(
    file,
    this->nDihedralAngles,
    "dihedral angles",
    [this](const std::string& l) { this->readDihedralAngle(l); });
}

void
DataFileParser::readDihedralAngle(const std::string& line)
{
  const char* cursor = line.data();
  const char* const lineEnd = cursor + line.size();
  long int newAngleId = 0, newAngleFrom = 0, newAngleVia1 = 0, newAngleVia2 = 0,
           newAngleTo = 0;
  int newAngleType = 0;
  const bool ok =
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleId) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleType) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleFrom) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleVia1) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleVia2) &&
    pylimer_tools::utils::parseNumericToken(cursor, lineEnd, newAngleTo) &&
    !pylimer_tools::utils::hasRemainingTokens(
      std::string_view(cursor, static_cast<size_t>(lineEnd - cursor)));
  RUNTIME_EXP_IFN(ok, "Invalid dihedral angle line '" + line + "'.");

  this->dihedralAngleIds.push_back(newAngleId);
  this->dihedralAngleTypes.push_back(newAngleType);
  this->dihedralAngleFrom.push_back(newAngleFrom);
  this->dihedralAngleVia1.push_back(newAngleVia1);
  this->dihedralAngleVia2.push_back(newAngleVia2);
  this->dihedralAngleTo.push_back(newAngleTo);
}

void
DataFileParser::readVelocities(std::ifstream& file,
                               const int extraVelocityCols,
                               std::vector<long int>& pendingVelAtomIds,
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

  const auto parseVelocityLine = [extraVelocityCols,
                                  atomsAlreadyRead](const std::string& line,
                                                    long int& atomId,
                                                    double& vx,
                                                    double& vy,
                                                    double& vz,
                                                    int& lineExtraCols) {
    const char* cursor = line.data();
    const char* const lineEnd = cursor + line.size();
    bool ok =
      pylimer_tools::utils::parseNumericToken(cursor, lineEnd, atomId) &&
      pylimer_tools::utils::parseNumericToken(cursor, lineEnd, vx) &&
      pylimer_tools::utils::parseNumericToken(cursor, lineEnd, vy) &&
      pylimer_tools::utils::parseNumericToken(cursor, lineEnd, vz);
    lineExtraCols = 0;
    if (ok) {
      if (atomsAlreadyRead) {
        if (extraVelocityCols > 0 &&
            pylimer_tools::utils::hasRemainingTokens(std::string_view(
              cursor, static_cast<size_t>(lineEnd - cursor)))) {
          double ignoredExtra = 0.0;
          for (int c = 0; c < extraVelocityCols && ok; ++c) {
            ok = pylimer_tools::utils::parseNumericToken(
              cursor, lineEnd, ignoredExtra);
            if (ok) {
              ++lineExtraCols;
            }
          }
        }
      } else {
        // Atoms section has not been read yet (so Atoms # <style> may still
        // refine the expected extra velocity column count). Parse any extra
        // numeric columns now and validate the count in
        // finalizePendingVelocities.
        double ignoredExtra = 0.0;
        while (pylimer_tools::utils::hasRemainingTokens(
          std::string_view(cursor, static_cast<size_t>(lineEnd - cursor)))) {
          if (!pylimer_tools::utils::parseNumericToken(
                cursor, lineEnd, ignoredExtra)) {
            ok = false;
            break;
          }
          ++lineExtraCols;
        }
      }
    }
    ok = ok && !pylimer_tools::utils::hasRemainingTokens(std::string_view(
                 cursor, static_cast<size_t>(lineEnd - cursor)));
    RUNTIME_EXP_IFN(ok, "Invalid velocity line '" + line + "'.");
  };

  if (!atomsAlreadyRead) {
    pendingVelAtomIds.clear();
    pendingVx.clear();
    pendingVy.clear();
    pendingVz.clear();
    pendingVelAtomIds.reserve(nAtomsSz);
    pendingVx.reserve(nAtomsSz);
    pendingVy.reserve(nAtomsSz);
    pendingVz.reserve(nAtomsSz);
    pendingExtraVelCols = -1;

    this->readSectionLines(
      file, this->nAtoms, "velocities", [&](const std::string& line) {
        long int atomId = 0;
        double vx = 0.0, vy = 0.0, vz = 0.0;
        int lineExtraCols = 0;
        parseVelocityLine(line, atomId, vx, vy, vz, lineExtraCols);
        if (pendingExtraVelCols < 0) {
          pendingExtraVelCols = lineExtraCols;
        } else {
          RUNTIME_EXP_IFN(lineExtraCols == pendingExtraVelCols,
                          "Inconsistent velocity column count in line '" +
                            line + "'.");
        }
        pendingVelAtomIds.push_back(atomId);
        pendingVx.push_back(vx);
        pendingVy.push_back(vy);
        pendingVz.push_back(vz);
      });
    return;
  }

  std::vector<double> orderedVx(nAtomsSz, 0.0);
  std::vector<double> orderedVy(nAtomsSz, 0.0);
  std::vector<double> orderedVz(nAtomsSz, 0.0);
  std::unordered_map<long int, size_t> atomIdToIdx;
  std::vector<uint8_t> seen;
  bool inOrder = true;
  size_t i = 0;

  this->readSectionLines(
    file, this->nAtoms, "velocities", [&](const std::string& line) {
      long int atomId = 0;
      double vx = 0.0, vy = 0.0, vz = 0.0;
      int lineExtraCols = 0;
      parseVelocityLine(line, atomId, vx, vy, vz, lineExtraCols);

      if (inOrder && atomId == this->atomIds[i]) {
        orderedVx[i] = vx;
        orderedVy[i] = vy;
        orderedVz[i] = vz;
      } else {
        if (inOrder) {
          inOrder = false;
          atomIdToIdx.reserve(nAtomsSz);
          for (size_t k = 0; k < nAtomsSz; ++k) {
            atomIdToIdx.emplace(this->atomIds[k], k);
          }
          seen.assign(nAtomsSz, 0);
          for (size_t k = 0; k < i; ++k) {
            seen[k] = 1;
          }
        }
        const std::unordered_map<long int, size_t>::const_iterator it =
          atomIdToIdx.find(atomId);
        RUNTIME_EXP_IFN(it != atomIdToIdx.end(),
                        "Velocity entry references unknown atom ID " +
                          std::to_string(atomId) + ".");
        const size_t targetIdx = it->second;
        orderedVx[targetIdx] = vx;
        orderedVy[targetIdx] = vy;
        orderedVz[targetIdx] = vz;
        seen[targetIdx] = 1;
      }
      ++i;
    });

  if (!inOrder) {
    for (size_t k = 0; k < nAtomsSz; ++k) {
      RUNTIME_EXP_IFN(seen[k] != 0,
                      "Missing velocity entry for atom ID " +
                        std::to_string(this->atomIds[k]) + ".");
    }
  }

  this->additionalAtomData["vx"] = std::move(orderedVx);
  this->additionalAtomData["vy"] = std::move(orderedVy);
  this->additionalAtomData["vz"] = std::move(orderedVz);
}

void
DataFileParser::finalizePendingVelocities(
  const std::vector<long int>& pendingVelAtomIds,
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

  std::unordered_map<long int, size_t> atomIdToIdx;
  atomIdToIdx.reserve(nAtomsSz);
  for (size_t i = 0; i < nAtomsSz; ++i) {
    atomIdToIdx.emplace(pendingVelAtomIds[i], i);
  }

  std::vector<double> orderedVx(nAtomsSz, 0.0);
  std::vector<double> orderedVy(nAtomsSz, 0.0);
  std::vector<double> orderedVz(nAtomsSz, 0.0);
  for (size_t i = 0; i < nAtomsSz; ++i) {
    const std::unordered_map<long int, size_t>::const_iterator it =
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
