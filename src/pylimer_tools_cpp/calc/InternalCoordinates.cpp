#include "InternalCoordinates.h"

#include "../entities/Atom.h"
#include "../entities/Box.h"
#include "../entities/Molecule.h"
#include "../entities/Universe.h"
#include "../entities/UniverseState.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/utilityMacros.h"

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

  void collectUniqueNeighborsExcluding(
    const std::span<const entities::VertexIdx> neighbors,
    const entities::VertexIdx exclude1,
    const entities::VertexIdx exclude2,
    std::vector<entities::VertexIdx>& out)
  {
    out.clear();
    for (const entities::VertexIdx nb : neighbors) {
      if (nb != exclude1 && nb != exclude2) {
        out.push_back(nb);
      }
    }
    if (out.size() > 1) {
      std::sort(out.begin(), out.end());
      out.erase(std::unique(out.begin(), out.end()), out.end());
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

std::vector<Eigen::Vector3d>
computeBondVectors(const entities::Universe& u)
{
  const entities::AtomTable& atoms = u.atoms();
  const entities::BondGraph& graph = u.graph();
  const size_t nEdges = graph.nrOfEdges();
  std::vector<Eigen::Vector3d> vectors;
  vectors.reserve(nEdges);

  for (size_t e = 0; e < nEdges; ++e) {
    vectors.push_back(atoms.position(graph.edgeTo[e]) -
                      atoms.position(graph.edgeFrom[e]));
  }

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
        result.type.push_back(static_cast<int32_t>(
          entities::Universe::hashAngleType(typeFrom, typeVia, typeTo)));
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
  const size_t nEdges = graph.nrOfEdges();

  entities::DihedralList result;
  if (nEdges == 0 || atoms.size() < 4) {
    return result;
  }

  std::vector<uint64_t> centralEdges;
  centralEdges.reserve(nEdges);
  for (size_t e = 0; e < nEdges; ++e) {
    const entities::VertexIdx b = graph.edgeFrom[e];
    const entities::VertexIdx c = graph.edgeTo[e];
    if (b == c) {
      continue;
    }
    const entities::VertexIdx uMin = std::min(b, c);
    const entities::VertexIdx uMax = std::max(b, c);
    centralEdges.push_back((static_cast<uint64_t>(uMin) << 32) |
                           static_cast<uint64_t>(uMax));
  }

  std::sort(centralEdges.begin(), centralEdges.end());
  centralEdges.erase(std::unique(centralEdges.begin(), centralEdges.end()),
                     centralEdges.end());

  std::vector<entities::VertexIdx> uniqueNbsB;
  std::vector<entities::VertexIdx> uniqueNbsC;

  for (const uint64_t edgeKey : centralEdges) {
    const entities::VertexIdx b =
      static_cast<entities::VertexIdx>(edgeKey >> 32);
    const entities::VertexIdx c =
      static_cast<entities::VertexIdx>(edgeKey & 0xFFFFFFFFULL);

    const std::span<const entities::VertexIdx> nbsB = graph.neighbors(b);
    const std::span<const entities::VertexIdx> nbsC = graph.neighbors(c);
    if (nbsB.size() <= 1 || nbsC.size() <= 1) {
      continue;
    }

    collectUniqueNeighborsExcluding(nbsB, b, c, uniqueNbsB);
    if (uniqueNbsB.empty()) {
      continue;
    }
    collectUniqueNeighborsExcluding(nbsC, c, b, uniqueNbsC);
    if (uniqueNbsC.empty()) {
      continue;
    }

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
        result.type.push_back(entities::Universe::hashDihedralAngleType(
          static_cast<int>(atoms.types[vFrom]),
          static_cast<int>(atoms.types[vVia1]),
          static_cast<int>(atoms.types[vVia2]),
          static_cast<int>(atoms.types[vTo])));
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

void
inferCoordinates(entities::Universe& u, const int crosslinkerType)
{
  // Copy by value intentionally: replaceAtom() mutates state and clears
  // cachedMolecules_.
  const std::vector<entities::Molecule> molecules =
    u.getMolecules(crosslinkerType);
  for (const entities::Molecule& molecule : molecules) {
    const std::vector<entities::Atom> linedUpAtoms =
      molecule.getAtomsLinedUp(crosslinkerType, true, false);
    for (const entities::Atom& atom : linedUpAtoms) {
      u.replaceAtom(atom.getId(), atom);
    }
  }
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
