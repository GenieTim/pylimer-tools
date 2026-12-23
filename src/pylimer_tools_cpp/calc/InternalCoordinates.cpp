#include "InternalCoordinates.h"

#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/Molecule.h"
#include "../entities/Universe.h"
#include "../entities/UniverseState.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/utilityMacros.h"

#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>

namespace pylimer_tools::calc {

namespace {

  [[nodiscard]] std::vector<double> extractDisplacementComponent(
    const entities::Universe& u,
    const std::span<const entities::AtomId> bondFrom,
    const std::span<const entities::AtomId> bondTo,
    const Eigen::Index axis)
  {
    const Eigen::MatrixX3d displacements =
      computeBondDisplacements(u, bondFrom, bondTo);
    const Eigen::Index nBonds = displacements.rows();
    std::vector<double> result(static_cast<size_t>(nBonds));
    for (Eigen::Index i = 0; i < nBonds; ++i) {
      result[static_cast<size_t>(i)] = displacements(i, axis);
    }
    return result;
  }

  [[nodiscard]] bool isHashableType(const int type)
  {
    return type >= 0 && type <= 1000;
  }

  /** Neighbour slices are sorted, hence duplicates are adjacent. */
  void collectUniqueNeighborsExcluding(
    const std::span<const entities::VertexIdx> neighbors,
    const entities::VertexIdx exclude1,
    const entities::VertexIdx exclude2,
    std::vector<entities::VertexIdx>& out)
  {
    out.clear();
    for (const entities::VertexIdx nb : neighbors) {
      if (nb != exclude1 && nb != exclude2 &&
          (out.empty() || out.back() != nb)) {
        out.push_back(nb);
      }
    }
  }

} // namespace

Eigen::MatrixX3d
computeBondDisplacements(const entities::Universe& u,
                         const std::span<const entities::AtomId> bondFrom,
                         const std::span<const entities::AtomId> bondTo)
{
  INVALIDARG_EXP_IFN(bondFrom.size() == bondTo.size(),
                     "bond from and bond to must have the same size");

  const size_t nBonds = bondFrom.size();
  Eigen::MatrixX3d displacements(static_cast<Eigen::Index>(nBonds), 3);
  if (nBonds == 0) {
    return displacements;
  }

  const entities::AtomTable& atoms = u.atoms();
  const entities::Box& box = u.getBox();
  utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (nBonds > 50000)
  for (size_t i = 0; i < nBonds; ++i) {
    guard.run([&]() {
      const entities::VertexIdx vFrom = atoms.findVertex(bondFrom[i]);
      const entities::VertexIdx vTo = atoms.findVertex(bondTo[i]);
      Eigen::Vector3d d = atoms.position(vTo) - atoms.position(vFrom);
      box.handlePBC(d);
      displacements.row(static_cast<Eigen::Index>(i)) = d.transpose();
    });
  }
  guard.rethrowIfException();

  return displacements;
}

std::vector<double>
computeDxs(const entities::Universe& u,
           const std::span<const entities::AtomId> bondFrom,
           const std::span<const entities::AtomId> bondTo)
{
  return extractDisplacementComponent(u, bondFrom, bondTo, 0);
}

std::vector<double>
computeDys(const entities::Universe& u,
           const std::span<const entities::AtomId> bondFrom,
           const std::span<const entities::AtomId> bondTo)
{
  return extractDisplacementComponent(u, bondFrom, bondTo, 1);
}

std::vector<double>
computeDzs(const entities::Universe& u,
           const std::span<const entities::AtomId> bondFrom,
           const std::span<const entities::AtomId> bondTo)
{
  return extractDisplacementComponent(u, bondFrom, bondTo, 2);
}

Eigen::MatrixX3d
computeBondVectors(const entities::Universe& u)
{
  const entities::AtomTable& atoms = u.atoms();
  const entities::BondGraph& graph = u.graph();
  const entities::Box& box = u.getBox();
  const size_t nEdges = graph.nrOfEdges();
  Eigen::MatrixX3d vectors(static_cast<Eigen::Index>(nEdges), 3);

  utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (nEdges > 50000)
  for (size_t e = 0; e < nEdges; ++e) {
    guard.run([&]() {
      Eigen::Vector3d d =
        atoms.position(graph.edgeTo[e]) - atoms.position(graph.edgeFrom[e]);
      box.handlePBC(d);
      vectors.row(static_cast<Eigen::Index>(e)) = d.transpose();
    });
  }
  guard.rethrowIfException();

  return vectors;
}

entities::AngleList
detectAngles(const entities::Universe& u)
{
  const entities::AtomTable& atoms = u.atoms();
  const entities::BondGraph& graph = u.graph();
  const size_t nVertices = atoms.size();

  entities::AngleList result;
  std::vector<entities::VertexIdx> uniqueNbs;

  for (size_t vIdx = 0; vIdx < nVertices; ++vIdx) {
    const entities::VertexIdx v = static_cast<entities::VertexIdx>(vIdx);
    const std::span<const entities::VertexIdx> nbs = graph.neighbors(v);
    if (nbs.size() < 2) {
      continue;
    }

    uniqueNbs.clear();
    for (const entities::VertexIdx nb : nbs) {
      if (nb == v) {
        continue;
      }
      if (uniqueNbs.empty() || uniqueNbs.back() != nb) {
        uniqueNbs.push_back(nb);
      }
    }
    if (uniqueNbs.size() < 2) {
      continue;
    }

    const entities::AtomId idVia = atoms.ids[vIdx];
    const int typeVia = static_cast<int>(atoms.types[vIdx]);
    for (size_t i = 0; i < uniqueNbs.size(); ++i) {
      const entities::VertexIdx vFrom = uniqueNbs[i];
      const entities::AtomId idFrom = atoms.ids[vFrom];
      const int typeFrom = static_cast<int>(atoms.types[vFrom]);
      for (size_t j = i + 1; j < uniqueNbs.size(); ++j) {
        const entities::VertexIdx vTo = uniqueNbs[j];
        const entities::AtomId idTo = atoms.ids[vTo];
        const int typeTo = static_cast<int>(atoms.types[vTo]);
        result.from.push_back(idFrom);
        result.via.push_back(idVia);
        result.to.push_back(idTo);
        result.type.push_back(
          isHashableType(typeFrom) && isHashableType(typeVia) &&
              isHashableType(typeTo)
            ? entities::Universe::hashAngleType(typeFrom, typeVia, typeTo)
            : -1);
      }
    }
  }

  return result;
}

entities::DihedralList
detectDihedralAngles(const entities::Universe& u)
{
  const entities::AtomTable& atoms = u.atoms();
  const entities::BondGraph& graph = u.graph();

  entities::DihedralList result;
  if (graph.nrOfEdges() == 0 || atoms.size() < 4) {
    return result;
  }

  std::vector<entities::VertexIdx> uniqueNbsB;
  std::vector<entities::VertexIdx> uniqueNbsC;

  // Visit every bonded pair b < c once; neighbour slices are sorted.
  const auto visitCentralBond = [&](const entities::VertexIdx b,
                                    const entities::VertexIdx c) {
    const std::span<const entities::VertexIdx> nbsB = graph.neighbors(b);
    const std::span<const entities::VertexIdx> nbsC = graph.neighbors(c);
    if (nbsB.size() <= 1 || nbsC.size() <= 1) {
      return;
    }

    collectUniqueNeighborsExcluding(nbsB, b, c, uniqueNbsB);
    if (uniqueNbsB.empty()) {
      return;
    }
    collectUniqueNeighborsExcluding(nbsC, c, b, uniqueNbsC);

    for (const entities::VertexIdx a : uniqueNbsB) {
      for (const entities::VertexIdx d : uniqueNbsC) {
        if (a == d) {
          continue;
        }
        entities::VertexIdx vFrom = a;
        entities::VertexIdx vVia1 = b;
        entities::VertexIdx vVia2 = c;
        entities::VertexIdx vTo = d;
        if (vFrom > vTo) {
          std::swap(vFrom, vTo);
          std::swap(vVia1, vVia2);
        }

        result.from.push_back(atoms.ids[vFrom]);
        result.via1.push_back(atoms.ids[vVia1]);
        result.via2.push_back(atoms.ids[vVia2]);
        result.to.push_back(atoms.ids[vTo]);
        const int typeFrom = static_cast<int>(atoms.types[vFrom]);
        const int typeVia1 = static_cast<int>(atoms.types[vVia1]);
        const int typeVia2 = static_cast<int>(atoms.types[vVia2]);
        const int typeTo = static_cast<int>(atoms.types[vTo]);
        result.type.push_back(
          isHashableType(typeFrom) && isHashableType(typeVia1) &&
              isHashableType(typeVia2) && isHashableType(typeTo)
            ? entities::Universe::hashDihedralAngleType(
                typeFrom, typeVia1, typeVia2, typeTo)
            : -1);
      }
    }
  };

  const size_t nVertices = atoms.size();
  for (size_t vIdx = 0; vIdx < nVertices; ++vIdx) {
    const entities::VertexIdx b = static_cast<entities::VertexIdx>(vIdx);
    entities::VertexIdx previous = b;
    for (const entities::VertexIdx c : graph.neighbors(b)) {
      if (c > b && c != previous) {
        visitCentralBond(b, c);
        previous = c;
      }
    }
  }

  return result;
}

std::vector<double>
computeAngles(const entities::Universe& u)
{
  const entities::AngleList& angles = u.getAngles();
  RUNTIME_EXP_IFN(angles.from.size() == angles.to.size() &&
                    angles.from.size() == angles.via.size() &&
                    angles.from.size() == angles.type.size(),
                  "Angles' state is inconsistent.");

  const size_t nAngles = angles.from.size();
  std::vector<double> results(nAngles, 0.0);
  if (nAngles == 0) {
    return results;
  }

  const entities::AtomTable& atoms = u.atoms();
  const entities::Box& box = u.getBox();
  utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (nAngles > 50000)
  for (size_t i = 0; i < nAngles; ++i) {
    guard.run([&]() {
      const entities::VertexIdx vFrom = atoms.findVertex(angles.from[i]);
      const entities::VertexIdx vVia = atoms.findVertex(angles.via[i]);
      const entities::VertexIdx vTo = atoms.findVertex(angles.to[i]);

      const Eigen::Vector3d posVia = atoms.position(vVia);
      Eigen::Vector3d vec1 = atoms.position(vTo) - posVia;
      box.handlePBC(vec1);
      Eigen::Vector3d vec2 = atoms.position(vFrom) - posVia;
      box.handlePBC(vec2);

      const double denom = vec1.norm() * vec2.norm();
      if (denom <= 0.0) {
        results[i] = 0.0;
        return;
      }
      const double cosTheta = std::clamp(vec1.dot(vec2) / denom, -1.0, 1.0);
      results[i] = std::acos(cosTheta);
    });
  }
  guard.rethrowIfException();

  return results;
}

std::vector<double>
computeDihedralAngles(const entities::Universe& u)
{
  const entities::DihedralList& dihedrals = u.getDihedralAngles();
  RUNTIME_EXP_IFN(dihedrals.from.size() == dihedrals.via1.size() &&
                    dihedrals.from.size() == dihedrals.via2.size() &&
                    dihedrals.from.size() == dihedrals.to.size(),
                  "Dihedral angles' state is inconsistent.");

  const size_t nDihedrals = dihedrals.size();
  std::vector<double> results(nDihedrals, 0.0);

  const entities::AtomTable& atoms = u.atoms();
  const entities::Box& box = u.getBox();
  utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (nDihedrals > 50000)
  for (size_t i = 0; i < nDihedrals; ++i) {
    guard.run([&]() {
      const Eigen::Vector3d p0 =
        atoms.position(atoms.findVertex(dihedrals.from[i]));
      const Eigen::Vector3d p1 =
        atoms.position(atoms.findVertex(dihedrals.via1[i]));
      const Eigen::Vector3d p2 =
        atoms.position(atoms.findVertex(dihedrals.via2[i]));
      const Eigen::Vector3d p3 =
        atoms.position(atoms.findVertex(dihedrals.to[i]));
      Eigen::Vector3d b1 = p1 - p0;
      box.handlePBC(b1);
      Eigen::Vector3d b2 = p2 - p1;
      box.handlePBC(b2);
      Eigen::Vector3d b3 = p3 - p2;
      box.handlePBC(b3);

      const Eigen::Vector3d n1 = b1.cross(b2);
      const Eigen::Vector3d n2 = b2.cross(b3);
      const double sinPart = b2.norm() * b1.dot(n2);
      const double cosPart = n1.dot(n2);
      results[i] = (n1.squaredNorm() == 0.0 || n2.squaredNorm() == 0.0)
                     ? std::numeric_limits<double>::quiet_NaN()
                     : std::atan2(sinPart, cosPart);
    });
  }
  guard.rethrowIfException();

  return results;
}

void
inferCoordinates(entities::Universe& u, const int crosslinkerType)
{
  // Copy by value intentionally: replaceAtom() mutates state and clears
  // cachedMolecules_.
  const std::vector<entities::Molecule> molecules =
    u.getMolecules(crosslinkerType);
  std::vector<entities::Atom> replacements;
  replacements.reserve(u.getNrOfAtoms());
  for (const entities::Molecule& molecule : molecules) {
    const std::vector<entities::Atom> linedUpAtoms =
      molecule.getAtomsLinedUp(crosslinkerType, true, false);
    replacements.insert(
      replacements.end(), linedUpAtoms.begin(), linedUpAtoms.end());
  }
  u.replaceAtoms(replacements);
}

std::vector<std::pair<size_t, size_t>>
interpolateEdges(const entities::Universe& u,
                 const int crosslinkerType,
                 const double interpolationFactor)
{
  INVALIDARG_EXP_IFN(interpolationFactor >= 0.0,
                     "Negative interpolation factor does not make sense");

  constexpr size_t kUnassigned = std::numeric_limits<size_t>::max();
  std::vector<size_t> vertexIdToNewIdx(u.getNrOfAtoms(), kUnassigned);
  size_t currentMaxIdx = 0;
  std::vector<std::pair<size_t, size_t>> results;
  const std::vector<entities::Molecule>& chainsToInterpolate =
    u.getChainsWithCrosslinker(crosslinkerType);

  for (const entities::Molecule& chain : chainsToInterpolate) {
    const std::vector<entities::Atom> ends =
      chain.getChainEnds(crosslinkerType, true);
    RUNTIME_EXP_IFN(ends.size() == 2, "Chain must have exactly two ends");
    const size_t end0 = static_cast<size_t>(u.getIdxByAtomId(ends[0].getId()));
    const size_t end1 = static_cast<size_t>(u.getIdxByAtomId(ends[1].getId()));
    if (vertexIdToNewIdx[end0] == kUnassigned) {
      vertexIdToNewIdx[end0] = currentMaxIdx;
      currentMaxIdx += 1;
    }
    size_t previousId = vertexIdToNewIdx[end0];
    const size_t numExtraBonds = static_cast<size_t>(std::round(
      static_cast<double>(chain.getNrOfBonds()) * interpolationFactor));
    for (size_t i = 1; i < numExtraBonds; ++i) {
      results.emplace_back(previousId, currentMaxIdx);
      previousId = currentMaxIdx;
      currentMaxIdx += 1;
    }
    if (vertexIdToNewIdx[end1] == kUnassigned) {
      vertexIdToNewIdx[end1] = currentMaxIdx;
      currentMaxIdx += 1;
    }
    results.emplace_back(vertexIdToNewIdx[end1], previousId);
  }

  return results;
}

} // namespace pylimer_tools::calc
