#pragma once

#include <algorithm>
#include <initializer_list>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace pylimer_tools::utils {
#define LAMMPS_ATOM_STYLES                                                     \
  X(NONE, "none")                                                              \
  X(ANGLE, "angle")                                                            \
  X(ATOMIC, "atomic")                                                          \
  X(BODY, "body")                                                              \
  X(BOND, "bond")                                                              \
  X(BPM_SPHERE, "bpm/sphere")                                                  \
  X(CHARGE, "charge")                                                          \
  X(DIELECTRIC, "dielectric")                                                  \
  X(DIPOLE, "dipole")                                                          \
  X(DPD, "dpd")                                                                \
  X(EDPD, "edpd")                                                              \
  X(ELECTRON, "electron")                                                      \
  X(ELLIPSOID, "ellipsoid")                                                    \
  X(FULL, "full")                                                              \
  X(LINE, "line")                                                              \
  X(MDPD, "mdpd")                                                              \
  X(MOLECULAR, "molecular")                                                    \
  X(PERI, "peri")                                                              \
  X(RHEO, "rheo")                                                              \
  X(RHEO_THERMAL, "rheo/thermal")                                              \
  X(SMD, "smd")                                                                \
  X(SPH, "sph")                                                                \
  X(SPHERE, "sphere")                                                          \
  X(SPIN, "spin")                                                              \
  X(TDPD, "tdpd")                                                              \
  X(TEMPLATE, "template")                                                      \
  X(TRI, "tri")                                                                \
  X(WAVEPACKET, "wavepacket")                                                  \
  X(HYBRID, "hybrid")

enum class AtomStyle : int
{
#define X(e, s) e,
  LAMMPS_ATOM_STYLES
#undef X
};

static inline std::string
getAtomStyleString(const AtomStyle type)
{
  switch (type) {
#define X(e, s)                                                                \
  case AtomStyle::e:                                                           \
    return s;
    LAMMPS_ATOM_STYLES
#undef X
    default:
      throw std::invalid_argument("Atom style " +
                                  std::to_string(static_cast<int>(type)) +
                                  " not recognized");
  }
}

static inline std::vector<std::string>
getAtomStyleStrings()
{
  return {
#define X(e, s) s,
    LAMMPS_ATOM_STYLES
#undef X
  };
}

static inline bool
tryGetAtomStyleFromString(const std::string_view src, AtomStyle& out)
{
#define X(e, s)                                                                \
  if (src == s) {                                                              \
    out = AtomStyle::e;                                                        \
    return true;                                                               \
  }
  LAMMPS_ATOM_STYLES
#undef X
  return false;
}

static inline AtomStyle
getAtomStyleFromString(const std::string_view src)
{
  AtomStyle result = AtomStyle::NONE;
  if (tryGetAtomStyleFromString(src, result)) {
    return result;
  }
  throw std::invalid_argument("Atom style " + std::string(src) +
                              " not recognized");
}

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

#undef DATA_ATOM_FIELD_TYPES

inline const AtomFieldDescriptor&
getAtomStyleDescriptor(const AtomStyle style)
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
                                  getAtomStyleString(style) + ")");
  }
}

inline AtomFieldDescriptor
buildHybridAtomStyleDescriptor(const std::vector<AtomStyle>& subStyles)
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

inline const AtomFieldDescriptor&
resolveAtomStyleDescriptor(const std::vector<AtomStyle>& atomStyles,
                           std::optional<AtomFieldDescriptor>& hybridStorage)
{
  if (atomStyles.empty()) {
    throw std::invalid_argument("At least one atom style must be specified.");
  }
  const AtomStyle primaryStyle = atomStyles[0];
  if (primaryStyle == AtomStyle::HYBRID) {
    const std::vector<AtomStyle> subStyles(atomStyles.begin() + 1,
                                           atomStyles.end());
    hybridStorage.emplace(buildHybridAtomStyleDescriptor(subStyles));
    return *hybridStorage;
  }
  return getAtomStyleDescriptor(primaryStyle);
}
}
