#ifndef DATA_FILE_PARSER_H
#define DATA_FILE_PARSER_H

#include "../utils/LammpsAtomStyle.h"
#include <algorithm>
#include <fstream>
#include <initializer_list>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pylimer_tools::utils {

#define DATA_ATOM_FIELD_TYPES                                                  \
  X(ATOM_ID, nullptr)                                                          \
  X(MOLECULE_ID, nullptr)                                                      \
  X(ATOM_TYPE, nullptr)                                                        \
  X(X, nullptr)                                                                \
  X(Y, nullptr)                                                                \
  X(Z, nullptr)                                                                \
  X(NX, nullptr)                                                               \
  X(NY, nullptr)                                                               \
  X(NZ, nullptr)                                                               \
  X(ATOM_CHARGE, "charge")                                                     \
  X(MASS, "mass")                                                              \
  X(DENSITY, "density")                                                        \
  X(VOLUME, "volume")                                                          \
  X(DIAMETER, "diameter")                                                      \
  X(MUX, "mux")                                                                \
  X(MUY, "muy")                                                                \
  X(MUZ, "muz")                                                                \
  X(THETA, "theta")                                                            \
  X(RHO, "rho")                                                                \
  X(EDPD_TEMP, "edpd_temp")                                                    \
  X(EDPD_CV, "edpd_cv")                                                        \
  X(ESPH, "esph")                                                              \
  X(CV, "cv")                                                                  \
  X(ENERGY, "energy")                                                          \
  X(BODYFLAG, "bodyflag")                                                      \
  X(ELLIPSOIDFLAG, "ellipsoidflag")                                            \
  X(LINEFLAG, "lineflag")                                                      \
  X(TRIANGLEFLAG, "triangleflag")                                              \
  X(STATUS, "status")                                                          \
  X(KRADIUS, "kradius")                                                        \
  X(CRADIUS, "cradius")                                                        \
  X(ERADIUS, "eradius")                                                        \
  X(X0, "x0")                                                                  \
  X(Y0, "y0")                                                                  \
  X(Z0, "z0")                                                                  \
  X(SPX, "spx")                                                                \
  X(SPY, "spy")                                                                \
  X(SPZ, "spz")                                                                \
  X(SP, "sp")                                                                  \
  X(ESPIN, "espin")                                                            \
  X(AREA, "area")                                                              \
  X(ED, "ed")                                                                  \
  X(EM, "em")                                                                  \
  X(EPSILON, "epsilon")                                                        \
  X(CURVATURE, "curvature")                                                    \
  X(TEMPLATE_INDEX, "template_index")                                          \
  X(TEMPLATE_ATOM, "template_atom")                                            \
  X(ETAG, "etag")                                                              \
  X(CS_RE, "cs_re")                                                            \
  X(CS_IM, "cs_im")                                                            \
  X(CC1, "cc1")                                                                \
  X(CC2, "cc2")

/**
 * @brief Parser for LAMMPS `write_data` / `read_data` structure files.
 *
 * Reads simulation box bounds, masses, atoms (across all supported LAMMPS atom
 * styles including `hybrid` and `tdpd`), velocities, bonds, angles, and
 * dihedrals from a LAMMPS data file.
 */
class DataFileParser
{

public:
  /**
   * @brief Read and parse a LAMMPS data file.
   *
   * @param filePath Path to the LAMMPS data file to read.
   * @param atomStyle Primary LAMMPS atom style (default: AtomStyle::ANGLE).
   *        Overridden automatically if the `Atoms # ...` header specifies a
   * style.
   * @param atomStyle2 First sub-style when @p atomStyle is AtomStyle::HYBRID.
   * @param atomStyle3 Second sub-style when @p atomStyle is AtomStyle::HYBRID.
   * @param defaultTdpdSpeciesCount Default number of `tdpd` chemical species
   *        when not specified in the `Atoms` header comment (must be > 0).
   */
  void read(const std::string& filePath,
            AtomStyle atomStyle = AtomStyle::ANGLE,
            AtomStyle atomStyle2 = AtomStyle::NONE,
            AtomStyle atomStyle3 = AtomStyle::NONE,
            int defaultTdpdSpeciesCount = 2);

  /**
   * @brief Read and parse a LAMMPS data file with an explicit list of atom
   * styles.
   *
   * @param filePath Path to the LAMMPS data file to read.
   * @param atomStyles List of atom styles (for example,
   *        `{AtomStyle::HYBRID, AtomStyle::BOND, AtomStyle::CHARGE}`).
   *        Overridden automatically if the `Atoms # ...` header specifies a
   * style.
   * @param defaultTdpdSpeciesCount Default number of `tdpd` chemical species
   *        when not specified in the `Atoms` header comment (must be > 0).
   */
  void read(const std::string& filePath,
            const std::vector<AtomStyle>& atomStyles,
            int defaultTdpdSpeciesCount = 2);

  /// @brief Get the number of atoms declared in the data file header.
  [[nodiscard]] int getNrOfAtoms() const { return this->nAtoms; }

  /// @brief Get the number of atom types declared in the data file header.
  [[nodiscard]] int getNrOfAtomTypes() const { return this->nAtomTypes; }

  /// @brief Get the parsed atom IDs in file order.
  [[nodiscard]] const std::vector<long int>& getAtomIds() const
  {
    return this->atomIds;
  }

  /// @brief Get the parsed molecule IDs (0 for atom styles without molecule
  /// IDs).
  [[nodiscard]] const std::vector<int>& getMoleculeIds() const
  {
    return this->moleculeIds;
  }

  /// @brief Get the parsed atom types.
  [[nodiscard]] const std::vector<int>& getAtomTypes() const
  {
    return this->atomTypes;
  }

  /// @brief Get the parsed x coordinates of all atoms.
  [[nodiscard]] const std::vector<double>& getAtomX() const
  {
    return this->atomX;
  }

  /// @brief Get the parsed y coordinates of all atoms.
  [[nodiscard]] const std::vector<double>& getAtomY() const
  {
    return this->atomY;
  }

  /// @brief Get the parsed z coordinates of all atoms.
  [[nodiscard]] const std::vector<double>& getAtomZ() const
  {
    return this->atomZ;
  }

  /// @brief Get the parsed x periodic image flags of all atoms.
  [[nodiscard]] const std::vector<int>& getAtomNx() const
  {
    return this->atomNx;
  }

  /// @brief Get the parsed y periodic image flags of all atoms.
  [[nodiscard]] const std::vector<int>& getAtomNy() const
  {
    return this->atomNy;
  }

  /// @brief Get the parsed z periodic image flags of all atoms.
  [[nodiscard]] const std::vector<int>& getAtomNz() const
  {
    return this->atomNz;
  }

  /// @brief Get the map from atom type to mass from the `Masses` section.
  [[nodiscard]] const std::map<int, double>& getMasses() const
  {
    return this->masses;
  }

  /// @brief Get the number of bonds declared in the data file header.
  [[nodiscard]] int getNrOfBonds() const { return this->nBonds; }

  /// @brief Get the number of bond types declared in the data file header.
  [[nodiscard]] int getNrOfBondTypes() const { return this->nBondTypes; }

  /// @brief Get the parsed bond IDs.
  [[nodiscard]] const std::vector<long int>& getBondIds() const
  {
    return this->bondIds;
  }

  /// @brief Get the parsed bond types.
  [[nodiscard]] const std::vector<int>& getBondTypes() const
  {
    return this->bondTypes;
  }

  /// @brief Get the first atom ID of each bond.
  [[nodiscard]] const std::vector<long int>& getBondFrom() const
  {
    return this->bondFrom;
  }

  /// @brief Get the second atom ID of each bond.
  [[nodiscard]] const std::vector<long int>& getBondTo() const
  {
    return this->bondTo;
  }

  /// @brief Get the number of angles declared in the data file header.
  [[nodiscard]] int getNrOfAngles() const { return this->nAngles; }

  /// @brief Get the number of angle types declared in the data file header.
  [[nodiscard]] int getNrOfAngleTypes() const { return this->nAngleTypes; }

  /// @brief Get the parsed angle IDs.
  [[nodiscard]] const std::vector<long int>& getAngleIds() const
  {
    return this->angleIds;
  }

  /// @brief Get the parsed angle types.
  [[nodiscard]] const std::vector<int>& getAngleTypes() const
  {
    return this->angleTypes;
  }

  /// @brief Get the first atom ID of each angle.
  [[nodiscard]] const std::vector<long int>& getAngleFrom() const
  {
    return this->angleFrom;
  }

  /// @brief Get the central atom ID of each angle.
  [[nodiscard]] const std::vector<long int>& getAngleVia() const
  {
    return this->angleVia;
  }

  /// @brief Get the third atom ID of each angle.
  [[nodiscard]] const std::vector<long int>& getAngleTo() const
  {
    return this->angleTo;
  }

  /// @brief Get the number of dihedrals declared in the data file header.
  [[nodiscard]] int getNrOfDihedralAngles() const
  {
    return this->nDihedralAngles;
  }

  /// @brief Get the number of dihedral types declared in the data file header.
  [[nodiscard]] int getNrOfDihedralAngleTypes() const
  {
    return this->nDihedralAngleTypes;
  }

  /// @brief Get the parsed dihedral IDs.
  [[nodiscard]] const std::vector<long int>& getDihedralAngleIds() const
  {
    return this->dihedralAngleIds;
  }

  /// @brief Get the parsed dihedral types.
  [[nodiscard]] const std::vector<int>& getDihedralAngleTypes() const
  {
    return this->dihedralAngleTypes;
  }

  /// @brief Get the first atom ID of each dihedral.
  [[nodiscard]] const std::vector<long int>& getDihedralAngleFrom() const
  {
    return this->dihedralAngleFrom;
  }

  /// @brief Get the second atom ID of each dihedral.
  [[nodiscard]] const std::vector<long int>& getDihedralAngleVia1() const
  {
    return this->dihedralAngleVia1;
  }

  /// @brief Get the third atom ID of each dihedral.
  [[nodiscard]] const std::vector<long int>& getDihedralAngleVia2() const
  {
    return this->dihedralAngleVia2;
  }

  /// @brief Get the fourth atom ID of each dihedral.
  [[nodiscard]] const std::vector<long int>& getDihedralAngleTo() const
  {
    return this->dihedralAngleTo;
  }

  /**
   * @brief Get additional per-atom properties parsed from atom styles or
   * velocities.
   *
   * Keys include style-specific attributes (such as `charge`, `diameter`,
   * `density`, `cc1`, `cc2`, ...) and velocity components (`vx`, `vy`, `vz`).
   */
  [[nodiscard]] const std::unordered_map<std::string, std::vector<double>>&
  getAdditionalAtomData() const
  {
    return this->additionalAtomData;
  }

  /// @brief Get the lower box bound along x (`xlo`).
  [[nodiscard]] double getLowX() const { return this->xLo; }

  /// @brief Get the upper box bound along x (`xhi`).
  [[nodiscard]] double getHighX() const { return this->xHi; }

  /// @brief Get the box length along x (`xhi - xlo`).
  [[nodiscard]] double getLx() const { return this->xHi - this->xLo; }

  /// @brief Get the lower box bound along y (`ylo`).
  [[nodiscard]] double getLowY() const { return this->yLo; }

  /// @brief Get the upper box bound along y (`yhi`).
  [[nodiscard]] double getHighY() const { return this->yHi; }

  /// @brief Get the box length along y (`yhi - ylo`).
  [[nodiscard]] double getLy() const { return this->yHi - this->yLo; }

  /// @brief Get the lower box bound along z (`zlo`).
  [[nodiscard]] double getLowZ() const { return this->zLo; }

  /// @brief Get the upper box bound along z (`zhi`).
  [[nodiscard]] double getHighZ() const { return this->zHi; }

  /// @brief Get the box length along z (`zhi - zlo`).
  [[nodiscard]] double getLz() const { return this->zHi - this->zLo; }

private:
  // Atom style parsing descriptors
  struct AtomFieldDescriptor
  {
    enum class FieldType
    {
#define X(name, key) name,
      DATA_ATOM_FIELD_TYPES
#undef X
    };

    static const char* getExtraFieldKey(const FieldType fieldType)
    {
      switch (fieldType) {
#define X(name, key)                                                           \
  case FieldType::name:                                                        \
    return key;
        DATA_ATOM_FIELD_TYPES
#undef X
        default:
          throw std::invalid_argument(
            "Unknown field type in AtomFieldDescriptor: " +
            std::to_string(static_cast<int>(fieldType)));
      }
    }
#undef DATA_ATOM_FIELD_TYPES

    std::vector<FieldType> fields;
    bool hasMoleculeId = false;

    AtomFieldDescriptor(std::initializer_list<FieldType> fieldList)
      : fields(fieldList)
      , hasMoleculeId(std::find(fields.begin(),
                                fields.end(),
                                FieldType::MOLECULE_ID) != fields.end())
    {
    }

    explicit AtomFieldDescriptor(std::vector<FieldType> fieldList)
      : fields(std::move(fieldList))
      , hasMoleculeId(std::find(fields.begin(),
                                fields.end(),
                                FieldType::MOLECULE_ID) != fields.end())
    {
    }
  };

  void reset();
  void readNs(std::string_view line);
  void readMass(std::string_view line);
  // atom styles
  void readAtomsSection(std::ifstream& file,
                        const std::vector<AtomStyle>& atomStyles,
                        int tdpdSpeciesCount = 2);

  static const AtomFieldDescriptor& getAtomStyleDescriptor(AtomStyle style);
  static AtomFieldDescriptor buildHybridAtomStyleDescriptor(
    const std::vector<AtomStyle>& subStyles);

  // bonds, angles, etc.
  template<typename ParseFn>
  void readSectionLines(std::ifstream& file,
                        int count,
                        const char* sectionName,
                        ParseFn&& parseLine);
  void readBonds(std::ifstream& file);
  void readBond(const std::string& line);
  void readAngles(std::ifstream& file);
  void readAngle(const std::string& line);
  void readDihedralAngles(std::ifstream& file);
  void readDihedralAngle(const std::string& line);
  // additional atom data
  void readVelocities(std::ifstream& file,
                      int extraVelocityCols,
                      std::vector<long int>& pendingVelAtomIds,
                      std::vector<double>& pendingVx,
                      std::vector<double>& pendingVy,
                      std::vector<double>& pendingVz,
                      int& pendingExtraVelCols);
  void finalizePendingVelocities(const std::vector<long int>& pendingVelAtomIds,
                                 const std::vector<double>& pendingVx,
                                 const std::vector<double>& pendingVy,
                                 const std::vector<double>& pendingVz,
                                 int pendingExtraVelCols,
                                 int expectedExtraVelCols);
  static bool nextNonEmptyDataLine(std::ifstream& file, std::string& lineOut);

  //// data
  // nr of data points to read
  int nAtoms = 0; // number of atoms
  int nBonds = 0;
  int nAngles = 0;
  int nAtomTypes = 0;
  int nBondTypes = 0;
  int nAngleTypes = 0;
  int nDihedralAngles = 0;
  int nDihedralAngleTypes = 0;

  // box sizes
  double xLo = 0;
  double xHi = 0;
  double yLo = 0;
  double yHi = 0;
  double zLo = 0;
  double zHi = 0;

  // actual dimensional values
  std::map<int, double> masses;
  std::unordered_map<std::string, std::vector<double>> additionalAtomData;
  std::vector<long int> atomIds = {};
  std::vector<int> moleculeIds = {};
  std::vector<int> atomTypes = {};
  std::vector<double> atomX = {};
  std::vector<double> atomY = {};
  std::vector<double> atomZ = {};
  std::vector<int> atomNx = {};
  std::vector<int> atomNy = {};
  std::vector<int> atomNz = {};

  // bonds
  std::vector<long int> bondIds = {};
  std::vector<int> bondTypes = {};
  std::vector<long int> bondFrom = {};
  std::vector<long int> bondTo = {};

  // angles
  std::vector<long int> angleIds = {};
  std::vector<int> angleTypes = {};
  std::vector<long int> angleFrom = {};
  std::vector<long int> angleVia = {};
  std::vector<long int> angleTo = {};

  // dihedrals
  std::vector<long int> dihedralAngleIds = {};
  std::vector<int> dihedralAngleTypes = {};
  std::vector<long int> dihedralAngleFrom = {};
  std::vector<long int> dihedralAngleVia1 = {};
  std::vector<long int> dihedralAngleVia2 = {};
  std::vector<long int> dihedralAngleTo = {};
};
}

#endif
