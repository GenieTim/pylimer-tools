#include "DataFileWriter.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cctype>
#include <ctime>
#include <iomanip>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <vector>

namespace pylimer_tools::utils {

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
      // Lone '$' not followed by an identifier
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

long int
DataFileWriter::mapAtomId(const long int originalId) const
{
  if (!this->reindexAtoms) {
    return originalId;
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

    const char* key = AtomFieldDescriptor::getExtraFieldKey(fieldType);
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
DataFileWriter::writeAtomsHeader(std::ofstream& file,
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
DataFileWriter::writeAtom(std::ofstream& file,
                          const pylimer_tools::entities::Atom& atom,
                          const size_t vertexIdx,
                          const int moleculeIdx,
                          const long int nAtomsOutput,
                          const pylimer_tools::entities::Box& box,
                          const std::vector<WriteColumn>& columns)
{
  const long int atomId = this->reindexAtoms ? nAtomsOutput : atom.getId();
  if (this->reindexAtoms) {
    this->oldNewAtomIdMap[atom.getId()] = atomId;
  }

  double x = atom.getX();
  double y = atom.getY();
  double z = atom.getZ();
  int nx = atom.getNX();
  int ny = atom.getNY();
  int nz = atom.getNZ();
  if (this->moveIntoBox) {
    const Eigen::Vector3d unwrapped = atom.getUnwrappedCoordinates(box);
    box.wrapCoordinatesWithImageFlags(
      unwrapped[0], unwrapped[1], unwrapped[2], x, y, z, nx, ny, nz);
  }

  const bool isCustom = !this->customAtomFormat.empty();
  using FT = AtomFieldDescriptor::FieldType;

  for (size_t i = 0; i < columns.size(); ++i) {
    const WriteColumn& col = columns[i];
    if (!isCustom) {
      file << '\t';
    }
    if (col.kind == WriteColumn::Kind::LITERAL) {
      file << col.literal;
      continue;
    }
    if (col.kind == WriteColumn::Kind::EXTRA_PROPERTY) {
      file << col.extraValues[vertexIdx];
      continue;
    }

    switch (col.fieldType) {
      case FT::ATOM_ID:
        file << atomId;
        break;
      case FT::MOLECULE_ID:
        file << moleculeIdx;
        break;
      case FT::ATOM_TYPE:
        file << atom.getType();
        break;
      case FT::X:
        file << x;
        break;
      case FT::Y:
        file << y;
        break;
      case FT::Z:
        file << z;
        break;
      case FT::NX:
        file << nx;
        break;
      case FT::NY:
        file << ny;
        break;
      case FT::NZ:
        file << nz;
        break;
      default:
        throw std::logic_error("Unhandled core field type in writeAtom.");
    }
  }
  file << '\n';
}

void
DataFileWriter::writeAtoms(std::ofstream& file)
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

  if (this->reindexAtoms) {
    this->oldNewAtomIdMap.reserve(nrOfAtoms);
  }

  long int nAtomsOutput = 0;
  std::vector<bool> vertexHasBeenOutput(nrOfAtoms, false);

  // First, output the crosslinker beads (moleculeIdx = 0)
  const std::vector<pylimer_tools::entities::Atom> crossLinkers =
    this->universe.getAtomsOfType(this->crossLinkerType);
  for (const pylimer_tools::entities::Atom& crossLinker : crossLinkers) {
    const size_t vertexIdx =
      static_cast<size_t>(this->universe.getIdxByAtomId(crossLinker.getId()));
    if (vertexHasBeenOutput[vertexIdx]) {
      continue;
    }
    nAtomsOutput += 1;
    this->writeAtom(
      file, crossLinker, vertexIdx, 0, nAtomsOutput, box, columns);
    vertexHasBeenOutput[vertexIdx] = true;
  }

  // Next, output chain atoms grouped by molecule
  int nMoleculesOutput = 0;
  const std::vector<pylimer_tools::entities::Molecule>& chains =
    this->universe.getChainsWithCrosslinker(this->crossLinkerType);
  for (const pylimer_tools::entities::Molecule& chain : chains) {
    const std::vector<pylimer_tools::entities::Atom> atoms =
      (this->moleculeIdxSwappable || this->attemptImageReset)
        ? chain.getAtomsLinedUp(
            this->crossLinkerType, this->attemptImageReset, false)
        : chain.getAtoms();
    nMoleculesOutput += 1;

    for (size_t i = 0; i < atoms.size(); ++i) {
      const pylimer_tools::entities::Atom& atom = atoms[i];
      const size_t vertexIdx =
        static_cast<size_t>(this->universe.getIdxByAtomId(atom.getId()));
      if (vertexHasBeenOutput[vertexIdx]) {
        continue;
      }
      nAtomsOutput += 1;
      const size_t ip1 = i + 1;
      const size_t swappableMoleculeIdx =
        (2 * i >= atoms.size()) ? (atoms.size() - i) : ip1;
      const int moleculeIdx = this->moleculeIdxSwappable
                                ? static_cast<int>(swappableMoleculeIdx)
                                : nMoleculesOutput;

      this->writeAtom(
        file, atom, vertexIdx, moleculeIdx, nAtomsOutput, box, columns);
      vertexHasBeenOutput[vertexIdx] = true;
    }
  }

  // Finally, output any remaining atoms (e.g., junctions with degree > 2
  // whose atom type differs from crossLinkerType)
  for (size_t vertexIdx = 0; vertexIdx < nrOfAtoms; ++vertexIdx) {
    if (vertexHasBeenOutput[vertexIdx]) {
      continue;
    }
    nAtomsOutput += 1;
    const pylimer_tools::entities::Atom atom =
      this->universe.getAtomByVertexIdx(
        static_cast<pylimer_tools::entities::VertexIdx>(vertexIdx));
    this->writeAtom(file, atom, vertexIdx, 0, nAtomsOutput, box, columns);
    vertexHasBeenOutput[vertexIdx] = true;
  }

  file << '\n';
}

void
DataFileWriter::writeToFile(const std::string& filePath)
{
  this->oldNewAtomIdMap.clear();

  const std::time_t t = std::time(nullptr);
  std::tm tmBuf{};
#ifdef _WIN32
  localtime_s(&tmBuf, &t);
#else
  localtime_r(&t, &tmBuf);
#endif

  const size_t nrOfAtoms = this->universe.getNrOfAtoms();
  const std::vector<int> allAtomTypes = this->universe.getAtomTypes();
  const std::map<int, double> masses = this->universe.getMasses();

  int nrOfAtomTypes = pylimer_tools::utils::max_element<int>(allAtomTypes, 0);
  for (const std::pair<const int, double>& massPair : masses) {
    nrOfAtomTypes = std::max(nrOfAtomTypes, massPair.first);
  }
  if (nrOfAtomTypes < 1 && (nrOfAtoms > 0 || !masses.empty())) {
    nrOfAtomTypes = 1;
  }

  const pylimer_tools::entities::BondList bonds = this->universe.getBonds();
  const std::vector<int32_t>& bondTypes = bonds.type;
  const std::vector<pylimer_tools::entities::AtomId>& bondFrom = bonds.from;
  const std::vector<pylimer_tools::entities::AtomId>& bondTo = bonds.to;
  const size_t nrOfBonds = bondFrom.size();

  long int nrOfBondTypes = 0;
  if (nrOfBonds > 0) {
    nrOfBondTypes = static_cast<long int>(std::max<int32_t>(
      1, pylimer_tools::utils::max_element<int32_t>(bondTypes, 1)));
  }

  const pylimer_tools::entities::AngleList& angles = this->universe.getAngles();
  size_t nrOfAngles = 0;
  long int nrOfAngleTypes = 0;
  if (this->includeAngles) {
    nrOfAngles = angles.size();
    if (nrOfAngles > 0) {
      nrOfAngleTypes = static_cast<long int>(std::max<int32_t>(
        1, pylimer_tools::utils::max_element<int32_t>(angles.type, 0)));
    }
  }

  const pylimer_tools::entities::DihedralList& dihedralAngles =
    this->universe.getDihedralAngles();
  size_t nrOfDihedrals = 0;
  long int nrOfDihedralAngleTypes = 0;
  if (this->includeDihedralAngles) {
    nrOfDihedrals = dihedralAngles.size();
    if (nrOfDihedrals > 0) {
      nrOfDihedralAngleTypes = static_cast<long int>(std::max<int64_t>(
        1, pylimer_tools::utils::max_element<int64_t>(dihedralAngles.type, 0)));
    }
  }

  const pylimer_tools::entities::Box writeBox = this->universe.getBox();
  if (writeBox.isTriclinic()) {
    RUNTIME_EXP_IFN(
      writeBox.isLammpsTriclinic(),
      "LAMMPS data files require upper-triangular triclinic boxes "
      "(xy, xz, yz).");
  }

  std::ofstream file;
  std::vector<char> ioBuffer(65536);
  file.rdbuf()->pubsetbuf(ioBuffer.data(),
                          static_cast<std::streamsize>(ioBuffer.size()));
  file.open(filePath, std::ios::out | std::ios::trunc);
  if (!file.is_open()) {
    throw std::invalid_argument("Failed to open '" + filePath +
                                "' for writing.");
  }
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
    const std::vector<pylimer_tools::entities::AtomId> atomIds =
      this->universe.getPropertyValues<pylimer_tools::entities::AtomId>("id");
    const std::vector<double> vx =
      this->universe.getPropertyValues<double>("vx");
    const std::vector<double> vy =
      this->universe.getPropertyValues<double>("vy");
    const std::vector<double> vz =
      this->universe.getPropertyValues<double>("vz");

    file << "Velocities\n\n";
    for (size_t i = 0; i < nrOfAtoms; ++i) {
      file << '\t' << this->mapAtomId(static_cast<long int>(atomIds[i])) << '\t'
           << vx[i] << '\t' << vy[i] << '\t' << vz[i] << '\n';
    }
    file << '\n';
  }

  // write bonds
  if (nrOfBonds > 0) {
    file << "Bonds\n\n";
    for (size_t i = 0; i < nrOfBonds; ++i) {
      int32_t bondType = bondTypes[i];
      if (bondType == -1) {
        bondType = 1;
      }
      file << '\t' << (i + 1) << '\t' << bondType << '\t'
           << this->mapAtomId(static_cast<long int>(bondFrom[i])) << '\t'
           << this->mapAtomId(static_cast<long int>(bondTo[i])) << '\n';
    }
    file << '\n';
  }

  // write angles
  if (this->includeAngles && nrOfAngles > 0) {
    const std::vector<int32_t>& angleTypes = angles.type;
    const std::vector<pylimer_tools::entities::AtomId>& angleFrom = angles.from;
    const std::vector<pylimer_tools::entities::AtomId>& angleVia = angles.via;
    const std::vector<pylimer_tools::entities::AtomId>& angleTo = angles.to;

    file << "Angles\n\n";
    for (size_t i = 0; i < nrOfAngles; ++i) {
      file << '\t' << (i + 1) << '\t' << angleTypes[i] << '\t'
           << this->mapAtomId(static_cast<long int>(angleFrom[i])) << '\t'
           << this->mapAtomId(static_cast<long int>(angleVia[i])) << '\t'
           << this->mapAtomId(static_cast<long int>(angleTo[i])) << '\n';
    }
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
    for (size_t i = 0; i < nrOfDihedrals; ++i) {
      file << '\t' << (i + 1) << '\t' << dihedralTypes[i] << '\t'
           << this->mapAtomId(static_cast<long int>(dihedralFrom[i])) << '\t'
           << this->mapAtomId(static_cast<long int>(dihedralVia1[i])) << '\t'
           << this->mapAtomId(static_cast<long int>(dihedralVia2[i])) << '\t'
           << this->mapAtomId(static_cast<long int>(dihedralTo[i])) << '\n';
    }
    file << '\n';
  }

  file.close();
}

} // namespace pylimer_tools::utils
