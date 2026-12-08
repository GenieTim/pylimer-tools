#include "LoopAnalysis.h"

#include "../entities/Box.h"
#include "../entities/Universe.h"
#include "../entities/UniverseState.h"
#include "../utils/utilityMacros.h"
#include "CycleFinder.h"
#include "TopologyCalc.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace pylimer_tools::topo {

namespace {

  struct RawLoopHit
  {
    size_t diskIdx = 0;
    size_t diskPrevIdx = 0;
    size_t rayIdx = 0;
    size_t rayPrevIdx = 0;
    Eigen::Vector3d intersectionPoint = Eigen::Vector3d::Zero();
    int sign = 0;
    double signedDot = 0.0;
  };

  void unwrapLoop(const entities::AtomTable& atoms,
                  const entities::Box& box,
                  const std::span<const entities::VertexIdx> vIdxs,
                  std::vector<Eigen::Vector3d>& outPts,
                  std::vector<Eigen::Vector3d>& outSegs,
                  Eigen::Vector3d& outNetClosure)
  {
    const size_t n = vIdxs.size();
    outPts.resize(n);
    outSegs.resize(n);
    outPts[0] = atoms.position(vIdxs[0]);
    for (size_t i = 1; i < n; ++i) {
      Eigen::Vector3d step =
        atoms.position(vIdxs[i]) - atoms.position(vIdxs[i - 1]);
      box.handlePBC(step);
      outSegs[i - 1] = step;
      outPts[i] = outPts[i - 1] + step;
    }
    Eigen::Vector3d closingStep =
      atoms.position(vIdxs[0]) - atoms.position(vIdxs[n - 1]);
    box.handlePBC(closingStep);
    outSegs[n - 1] = closingStep;
    outNetClosure = (outPts[n - 1] + closingStep) - outPts[0];
  }

} // namespace

std::vector<std::vector<entities::VertexIdx>>
findLoops(const entities::Universe& u,
          [[maybe_unused]] const int crossLinkerType,
          const int maxLength,
          const bool skipSelfLoops,
          std::vector<std::vector<entities::EdgeIdx>>* const edges)
{
  if (edges != nullptr) {
    edges->clear();
  }
  std::vector<std::vector<entities::VertexIdx>> results;
  if (skipSelfLoops && maxLength >= 0 && maxLength < 2) {
    return results;
  }

  const int minLength = skipSelfLoops ? 2 : -1;
  enumerateSimpleCycles(
    u.graph(),
    minLength,
    maxLength,
    [&results, edges](const std::span<const entities::VertexIdx> verts,
                      const std::span<const entities::EdgeIdx> cycleEdges) {
      results.emplace_back(verts.begin(), verts.end());
      if (edges != nullptr) {
        edges->emplace_back(cycleEdges.begin(), cycleEdges.end());
      }
      return true;
    });

  return results;
}

std::unordered_map<int, int>
countLoopLengths(const entities::Universe& u, const int maxLength)
{
  std::unordered_map<int, int> counts;
  enumerateSimpleCycles(
    u.graph(),
    -1,
    maxLength,
    [&counts](
      const std::span<const entities::VertexIdx> verts,
      [[maybe_unused]] const std::span<const entities::EdgeIdx> cycleEdges) {
      counts[static_cast<int>(verts.size())] += 1;
      return true;
    });
  return counts;
}

std::map<int, std::vector<std::vector<entities::Atom>>>
findLoopsOfAtoms(const entities::Universe& u,
                 const int crossLinkerType,
                 const int maxLength,
                 const bool skipSelfLoops)
{
  std::map<int, std::vector<std::vector<entities::Atom>>> results;
  if (skipSelfLoops && maxLength >= 0 && maxLength < 2) {
    return results;
  }

  const entities::AtomTable& atoms = u.atoms();
  const int minLength = skipSelfLoops ? 2 : -1;
  enumerateSimpleCycles(
    u.graph(),
    minLength,
    maxLength,
    [&atoms, &results, crossLinkerType](
      const std::span<const entities::VertexIdx> verts,
      [[maybe_unused]] const std::span<const entities::EdgeIdx> cycleEdges) {
      std::vector<entities::Atom> currentPath;
      currentPath.reserve(verts.size());
      int currentFunctionality = 0;
      for (const entities::VertexIdx v : verts) {
        const entities::Atom atom = atoms.getAtom(v);
        if (atom.getType() == crossLinkerType) {
          currentFunctionality += 1;
        }
        currentPath.push_back(atom);
      }
      results[currentFunctionality].push_back(std::move(currentPath));
      return true;
    });

  return results;
}

std::vector<entities::Atom>
findMinimalOrderLoopFrom(const entities::Universe& u,
                         const entities::AtomId loopStart,
                         const entities::AtomId loopStep1,
                         const int maxLength,
                         const bool skipSelfLoops)
{
  const entities::VertexIdx startV = u.getIdxByAtomId(loopStart);
  const entities::VertexIdx stepV = u.getIdxByAtomId(loopStep1);

  if (maxLength == 0) {
    return {};
  }

  const entities::BondGraph& graph = u.graph();

  if (startV == stepV) {
    if (!skipSelfLoops && (maxLength < 0 || maxLength >= 1)) {
      const std::span<const entities::VertexIdx> nbrs = graph.neighbors(startV);
      if (std::find(nbrs.begin(), nbrs.end(), startV) != nbrs.end()) {
        return { u.getAtomByVertexIdx(startV) };
      }
    }
    return {};
  }

  const std::vector<entities::EdgeIdx> directEdges =
    graph.getEdgeIdsFromTo(startV, stepV);
  if (directEdges.size() > 1) {
    if (maxLength < 0 || maxLength >= 2) {
      return { u.getAtomByVertexIdx(startV), u.getAtomByVertexIdx(stepV) };
    }
    return {};
  }

  if (maxLength >= 0 && maxLength < 3) {
    return {};
  }

  const size_t n = graph.nrOfVertices;
  std::vector<entities::VertexIdx> parent(n, entities::kInvalidVertexIdx);
  parent[startV] = startV;

  std::vector<entities::VertexIdx> frontier;
  frontier.push_back(startV);
  std::vector<entities::VertexIdx> nextFrontier;

  int numVertsOnPath = 1;
  bool found = false;

  while (!frontier.empty() && !found) {
    numVertsOnPath += 1;
    if (maxLength >= 0 && numVertsOnPath > maxLength) {
      break;
    }
    nextFrontier.clear();
    for (const entities::VertexIdx curr : frontier) {
      const std::span<const entities::VertexIdx> nbrs = graph.neighbors(curr);
      for (const entities::VertexIdx nbr : nbrs) {
        if (nbr == curr) {
          continue;
        }
        if (curr == startV && nbr == stepV) {
          continue;
        }
        if (parent[nbr] != entities::kInvalidVertexIdx) {
          continue;
        }
        parent[nbr] = curr;
        if (nbr == stepV) {
          found = true;
          break;
        }
        nextFrontier.push_back(nbr);
      }
      if (found) {
        break;
      }
    }
    frontier.swap(nextFrontier);
  }

  if (!found) {
    return {};
  }

  std::vector<entities::VertexIdx> pathVerts;
  pathVerts.reserve(static_cast<size_t>(numVertsOnPath));
  pathVerts.push_back(startV);
  entities::VertexIdx cur = stepV;
  while (cur != startV) {
    pathVerts.push_back(cur);
    cur = parent[cur];
  }

  const entities::AtomTable& atoms = u.atoms();
  std::vector<entities::Atom> result;
  result.reserve(pathVerts.size());
  for (const entities::VertexIdx v : pathVerts) {
    result.push_back(atoms.getAtom(v));
  }
  return result;
}

bool
hasInfiniteStrand(const entities::Universe& u,
                  [[maybe_unused]] const int crossLinkerType,
                  const int maxLength)
{
  const entities::BondGraph& graph = u.graph();
  const size_t n = graph.nrOfVertices;
  if (n == 0 || graph.nrOfEdges() == 0 || (maxLength >= 0 && maxLength < 2)) {
    return false;
  }

  const entities::AtomTable& atoms = u.atoms();
  const entities::Box& box = u.getBox();

  std::vector<Eigen::Vector3d> unwrapped(n, Eigen::Vector3d::Zero());
  std::vector<uint8_t> visited(n, 0);
  std::vector<entities::EdgeIdx> parentEdge(n, entities::kInvalidEdgeIdx);
  std::vector<entities::VertexIdx> queue;
  queue.reserve(n);

  for (size_t start = 0; start < n; ++start) {
    if (visited[start] != 0) {
      continue;
    }
    const entities::VertexIdx startV = static_cast<entities::VertexIdx>(start);
    visited[startV] = 1;
    unwrapped[startV] = atoms.position(startV);
    queue.clear();
    queue.push_back(startV);

    size_t head = 0;
    while (head < queue.size()) {
      const entities::VertexIdx v = queue[head++];
      const Eigen::Vector3d posV = atoms.position(v);
      const std::span<const entities::VertexIdx> nbrs = graph.neighbors(v);
      const std::span<const entities::EdgeIdx> incEdges =
        graph.incidentEdges(v);
      for (size_t i = 0; i < nbrs.size(); ++i) {
        const entities::VertexIdx w = nbrs[i];
        if (visited[w] != 0) {
          continue;
        }
        visited[w] = 1;
        parentEdge[w] = incEdges[i];
        Eigen::Vector3d step = atoms.position(w) - posV;
        box.handlePBC(step);
        unwrapped[w] = unwrapped[v] + step;
        queue.push_back(w);
      }
    }
  }

  bool foundWinding = false;
  const size_t nEdges = graph.nrOfEdges();
  for (size_t e = 0; e < nEdges; ++e) {
    const entities::VertexIdx v = graph.edgeFrom[e];
    const entities::VertexIdx w = graph.edgeTo[e];
    if (v == w) {
      continue;
    }
    const entities::EdgeIdx edgeIdx = static_cast<entities::EdgeIdx>(e);
    if (edgeIdx == parentEdge[v] || edgeIdx == parentEdge[w]) {
      continue;
    }
    Eigen::Vector3d step = atoms.position(w) - atoms.position(v);
    box.handlePBC(step);
    const Eigen::Vector3d residual = (unwrapped[v] + step) - unwrapped[w];
    if (residual.squaredNorm() > 1e-12) {
      foundWinding = true;
      break;
    }
  }

  if (!foundWinding) {
    return false;
  }
  if (maxLength < 0) {
    return true;
  }

  bool foundWithinMaxLength = false;
  enumerateSimpleCycles(
    graph,
    2,
    maxLength,
    [&atoms, &box, &foundWithinMaxLength](
      const std::span<const entities::VertexIdx> verts,
      [[maybe_unused]] const std::span<const entities::EdgeIdx> cycleEdges) {
      if (verts.size() < 2) {
        return true;
      }
      Eigen::Vector3d netPbcStep = Eigen::Vector3d::Zero();
      const size_t nVerts = verts.size();
      for (size_t i = 0; i < nVerts; ++i) {
        const entities::VertexIdx currentVertex = verts[i];
        const entities::VertexIdx nextVertex = verts[(i + 1) % nVerts];
        Eigen::Vector3d step =
          atoms.position(nextVertex) - atoms.position(currentVertex);
        box.handlePBC(step);
        netPbcStep += step;
      }
      if (netPbcStep.squaredNorm() > 1e-12) {
        foundWithinMaxLength = true;
        return false;
      }
      return true;
    });

  return foundWithinMaxLength;
}

std::vector<LoopIntersectionInfo>
findLoopEntanglements(
  const entities::Universe& u,
  const std::span<const entities::VertexIdx> vertexIndicesLoop1,
  const std::span<const entities::VertexIdx> vertexIndicesLoop2,
  const std::span<const entities::EdgeIdx> edgeIndicesLoop1,
  const std::span<const entities::EdgeIdx> edgeIndicesLoop2)
{
  INVALIDARG_EXP_IFN(
    (edgeIndicesLoop1.size() == vertexIndicesLoop1.size()) ||
      edgeIndicesLoop1.empty(),
    "Every loop must consist of equal number of edges and vertices");
  INVALIDARG_EXP_IFN(
    (edgeIndicesLoop2.size() == vertexIndicesLoop2.size()) ||
      edgeIndicesLoop2.empty(),
    "Every loop must consist of equal number of edges and vertices");

  std::vector<LoopIntersectionInfo> results;
  if (vertexIndicesLoop1.size() < 3 || vertexIndicesLoop2.size() < 3) {
    return results;
  }

  const entities::AtomTable& atoms = u.atoms();
  const entities::Box& box = u.getBox();

  std::vector<Eigen::Vector3d> pts1;
  std::vector<Eigen::Vector3d> segs1;
  Eigen::Vector3d net1 = Eigen::Vector3d::Zero();
  unwrapLoop(atoms, box, vertexIndicesLoop1, pts1, segs1, net1);

  std::vector<Eigen::Vector3d> pts2;
  std::vector<Eigen::Vector3d> segs2;
  Eigen::Vector3d net2 = Eigen::Vector3d::Zero();
  unwrapLoop(atoms, box, vertexIndicesLoop2, pts2, segs2, net2);

  const bool closed1 = net1.squaredNorm() <= 1e-6;
  const bool closed2 = net2.squaredNorm() <= 1e-6;
  if (!closed1 && !closed2) {
    return results;
  }

  // Triangulate a contractible loop; swap roles internally if only loop2 closes
  const bool swapped = (!closed1 && closed2);
  const std::span<const entities::VertexIdx> diskVerts =
    swapped ? vertexIndicesLoop2 : vertexIndicesLoop1;
  const std::span<const entities::VertexIdx> rayVerts =
    swapped ? vertexIndicesLoop1 : vertexIndicesLoop2;
  const std::span<const entities::EdgeIdx> diskEdges =
    swapped ? edgeIndicesLoop2 : edgeIndicesLoop1;
  const std::span<const entities::EdgeIdx> rayEdges =
    swapped ? edgeIndicesLoop1 : edgeIndicesLoop2;
  const std::vector<Eigen::Vector3d>& diskPts = swapped ? pts2 : pts1;
  const std::vector<Eigen::Vector3d>& rayPts = swapped ? pts1 : pts2;
  const std::vector<Eigen::Vector3d>& raySegs = swapped ? segs1 : segs2;

  const size_t nDisk = diskPts.size();
  const size_t nRay = rayPts.size();

  Eigen::Vector3d diskMin = diskPts[0];
  Eigen::Vector3d diskMax = diskPts[0];
  Eigen::Vector3d diskCentroid = Eigen::Vector3d::Zero();
  for (size_t i = 0; i < nDisk; ++i) {
    diskMin = diskMin.cwiseMin(diskPts[i]);
    diskMax = diskMax.cwiseMax(diskPts[i]);
    diskCentroid += diskPts[i];
  }
  diskCentroid /= static_cast<double>(nDisk);

  Eigen::Vector3d rayMin = rayPts[0];
  Eigen::Vector3d rayMax = rayPts[0];
  for (size_t j = 0; j < nRay; ++j) {
    rayMin = rayMin.cwiseMin(rayPts[j]);
    rayMax = rayMax.cwiseMax(rayPts[j]);
    rayMin = rayMin.cwiseMin(rayPts[j] + raySegs[j]);
    rayMax = rayMax.cwiseMax(rayPts[j] + raySegs[j]);
  }

  const double shiftMag =
    std::max(1e-5 * 0.5 * (diskMax - diskMin).norm(), 1e-5);
  const double pad = 2.0 * shiftMag + 1e-6;
  const Eigen::Vector3d diffMin = (diskMin - rayMax).array() - pad;
  const Eigen::Vector3d diffMax = (diskMax - rayMin).array() + pad;
  const Eigen::Vector3d diffCenter = 0.5 * (diffMin + diffMax);
  const Eigen::Vector3d diffHalf = 0.5 * (diffMax - diffMin);

  const Eigen::Matrix3d& H = box.getCellMatrix();
  const Eigen::Matrix3d& HInv = box.getInverseCellMatrix();
  const Eigen::Vector3d fracCenter = HInv * diffCenter;
  const Eigen::Vector3d fracHalf = HInv.cwiseAbs() * diffHalf;

  const long int nxMin =
    static_cast<long int>(std::floor(fracCenter[0] - fracHalf[0] - 1e-6));
  const long int nxMax =
    static_cast<long int>(std::ceil(fracCenter[0] + fracHalf[0] + 1e-6));
  const long int nyMin =
    static_cast<long int>(std::floor(fracCenter[1] - fracHalf[1] - 1e-6));
  const long int nyMax =
    static_cast<long int>(std::ceil(fracCenter[1] + fracHalf[1] + 1e-6));
  const long int nzMin =
    static_cast<long int>(std::floor(fracCenter[2] - fracHalf[2] - 1e-6));
  const long int nzMax =
    static_cast<long int>(std::ceil(fracCenter[2] + fracHalf[2] + 1e-6));

  const std::array<Eigen::Vector3d, 5>& apexDirs = getFanApexPerturbationDirs();

  for (long int nx = nxMin; nx <= nxMax; ++nx) {
    for (long int ny = nyMin; ny <= nyMax; ++ny) {
      for (long int nz = nzMin; nz <= nzMax; ++nz) {
        const Eigen::Vector3d shiftVec =
          H * Eigen::Vector3d(static_cast<double>(nx),
                              static_cast<double>(ny),
                              static_cast<double>(nz));
        if ((diskMax.array() + pad < (rayMin + shiftVec).array()).any() ||
            ((rayMax + shiftVec).array() + pad < diskMin.array()).any()) {
          continue;
        }

        std::vector<RawLoopHit> bestHits;
        int bestNetLk = 0;
        size_t bestGrazeCount = std::numeric_limits<size_t>::max();

        for (size_t attempt = 0; attempt < apexDirs.size(); ++attempt) {
          const Eigen::Vector3d apex =
            diskCentroid + shiftMag * apexDirs[attempt];
          std::vector<RawLoopHit> hits;
          int netLk = 0;
          size_t grazeCount = 0;

          for (size_t i = 0; i < nDisk; ++i) {
            const size_t iPrev = (i == 0) ? (nDisk - 1) : (i - 1);
            const Eigen::Vector3d& v0 = diskPts[iPrev];
            const Eigen::Vector3d& v1 = diskPts[i];
            const Eigen::Vector3d triMin = apex.cwiseMin(v0).cwiseMin(v1);
            const Eigen::Vector3d triMax = apex.cwiseMax(v0).cwiseMax(v1);

            for (size_t j = 0; j < nRay; ++j) {
              const size_t jPrev = (j == 0) ? (nRay - 1) : (j - 1);
              if (nx == 0 && ny == 0 && nz == 0 &&
                  (diskVerts[iPrev] == rayVerts[jPrev] ||
                   diskVerts[iPrev] == rayVerts[j] ||
                   diskVerts[i] == rayVerts[jPrev] ||
                   diskVerts[i] == rayVerts[j])) {
                continue;
              }
              const Eigen::Vector3d segStart = rayPts[jPrev] + shiftVec;
              const Eigen::Vector3d segEnd = segStart + raySegs[jPrev];
              const Eigen::Vector3d segMin = segStart.cwiseMin(segEnd);
              const Eigen::Vector3d segMax = segStart.cwiseMax(segEnd);
              if ((triMax.array() + 1e-6 < segMin.array()).any() ||
                  (segMax.array() + 1e-6 < triMin.array()).any()) {
                continue;
              }

              Eigen::Vector3d intersectionPt = Eigen::Vector3d::Zero();
              int sign = 0;
              bool grazed = false;
              if (segmentIntersectsTriangleSigned(segStart,
                                                  segEnd,
                                                  apex,
                                                  v0,
                                                  v1,
                                                  intersectionPt,
                                                  sign,
                                                  grazed)) {
                const Eigen::Vector3d triNormal = (v0 - apex).cross(v1 - apex);
                const double signedDot = triNormal.dot(segEnd - segStart);
                hits.push_back(RawLoopHit{
                  i, iPrev, j, jPrev, intersectionPt, sign, signedDot });
                netLk += sign;
              }
              if (grazed) {
                grazeCount += 1;
              }
            }
          }

          if (grazeCount == 0) {
            bestHits = std::move(hits);
            bestNetLk = netLk;
            break;
          }
          if (grazeCount < bestGrazeCount) {
            bestGrazeCount = grazeCount;
            bestHits = std::move(hits);
            bestNetLk = netLk;
          }
        }

        if (bestNetLk == 0) {
          continue;
        }

        const int targetSign = (bestNetLk > 0) ? 1 : -1;
        std::vector<RawLoopHit> majorityHits;
        std::vector<RawLoopHit> minorityHits;
        for (const RawLoopHit& hit : bestHits) {
          if (hit.sign == targetSign) {
            majorityHits.push_back(hit);
          } else {
            minorityHits.push_back(hit);
          }
        }

        for (const RawLoopHit& minHit : minorityHits) {
          if (majorityHits.empty()) {
            break;
          }
          size_t closestIdx = 0;
          double closestDistSq = std::numeric_limits<double>::infinity();
          for (size_t k = 0; k < majorityHits.size(); ++k) {
            const double dSq =
              (majorityHits[k].intersectionPoint - minHit.intersectionPoint)
                .squaredNorm();
            if (dSq < closestDistSq) {
              closestDistSq = dSq;
              closestIdx = k;
            }
          }
          majorityHits.erase(majorityHits.begin() +
                             static_cast<std::ptrdiff_t>(closestIdx));
        }

        for (const RawLoopHit& hit : majorityHits) {
          LoopIntersectionInfo info;
          info.involvedAtoms.reserve(4);
          if (!swapped) {
            info.involvedAtoms.push_back(atoms.getAtom(diskVerts[hit.diskIdx]));
            info.involvedAtoms.push_back(
              atoms.getAtom(diskVerts[hit.diskPrevIdx]));
            info.involvedAtoms.push_back(atoms.getAtom(rayVerts[hit.rayIdx]));
            info.involvedAtoms.push_back(
              atoms.getAtom(rayVerts[hit.rayPrevIdx]));
            info.edge1 = diskEdges.empty()
                           ? -1L
                           : static_cast<long int>(diskEdges[hit.diskPrevIdx]);
            info.edge2 = rayEdges.empty()
                           ? -1L
                           : static_cast<long int>(rayEdges[hit.rayPrevIdx]);
          } else {
            info.involvedAtoms.push_back(atoms.getAtom(rayVerts[hit.rayIdx]));
            info.involvedAtoms.push_back(
              atoms.getAtom(rayVerts[hit.rayPrevIdx]));
            info.involvedAtoms.push_back(atoms.getAtom(diskVerts[hit.diskIdx]));
            info.involvedAtoms.push_back(
              atoms.getAtom(diskVerts[hit.diskPrevIdx]));
            info.edge1 = rayEdges.empty()
                           ? -1L
                           : static_cast<long int>(rayEdges[hit.rayPrevIdx]);
            info.edge2 = diskEdges.empty()
                           ? -1L
                           : static_cast<long int>(diskEdges[hit.diskPrevIdx]);
          }
          Eigen::Vector3d wrappedPt = hit.intersectionPoint;
          box.handlePBC(wrappedPt);
          info.intersectionPoint = wrappedPt;
          info.direction = hit.signedDot;
          results.push_back(std::move(info));
        }
      }
    }
  }

  return results;
}

} // namespace pylimer_tools::topo
