#pragma once

#include <stdexcept>
#include <string>
#include <string_view>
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
}
