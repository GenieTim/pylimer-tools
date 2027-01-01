#include "LoopAnalysis.h"

#include "../entities/Box.h"
#include "../entities/Universe.h"
#include "../entities/UniverseState.h"
#include "../utils/utilityMacros.h"
#include "CycleFinder.h"
#include "FanIntersection.h"
#include "TopologyCalc.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <tuple>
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

  const double shiftMag = computeFanShiftMag(diskMin, diskMax);
  const double pad = 2.0 * shiftMag + 1e-6;

  const Eigen::Matrix3d& H = box.getCellMatrix();
  const Eigen::Matrix3d& HInv = box.getInverseCellMatrix();
  const Eigen::Matrix3d absHInv = HInv.cwiseAbs();
  const PeriodicShiftRange shiftRange = computePeriodicShiftRange(
    diskMin, diskMax, rayMin, rayMax, HInv, absHInv, pad);

  using ShiftTriple = std::tuple<long int, long int, long int>;
  // All images of a periodic loop shifted by multiples of its net lattice
  // vector are part of the same infinite contour: their intersections with the
  // disk must be summed. For closed loops, dNet is zero, and every shift is a
  // class of its own.
  const Eigen::Vector3d dNetD = HInv * (swapped ? net1 : net2);
  Eigen::Matrix<long int, 3, 1> dNet(
    std::llround(dNetD[0]), std::llround(dNetD[1]), std::llround(dNetD[2]));
  Eigen::Index dNetPivot = 0;
  const bool rayIsPeriodic = dNet.cwiseAbs().maxCoeff(&dNetPivot) > 0;
  if (dNet[dNetPivot] < 0) {
    dNet = -dNet;
  }

  auto floorDiv = [](const long int a, const long int b) -> long int {
    // Assumes b > 0
    const long int q = a / b;
    const long int r = a % b;
    return (r < 0) ? (q - 1) : q;
  };

  // The loops may be unwrapped from different periodic images, i.e., a shared
  // vertex does not necessarily coincide for a shift of zero
  auto isSharedVertex = [&](const size_t diskIdx,
                            const size_t rayIdx,
                            const Eigen::Vector3d& rayPosition) -> bool {
    return diskVerts[diskIdx] == rayVerts[rayIdx] &&
           isSameLatticeImage(HInv, rayPosition - diskPts[diskIdx]);
  };

  auto emitClassHits = [&](const std::vector<Eigen::Vector3d>& shifts) {
    const FanEvalResult<RawLoopHit> eval =
      evaluateFanWithPerturbations<RawLoopHit>(
        diskCentroid,
        shiftMag,
        [&](const Eigen::Vector3d& apex,
            std::vector<RawLoopHit>& hits,
            int& netLk,
            size_t& unsignedCount,
            size_t& grazeCount) {
          for (const Eigen::Vector3d& shiftVec : shifts) {
            for (size_t i = 0; i < nDisk; ++i) {
              const size_t iPrev = (i == 0) ? (nDisk - 1) : (i - 1);
              const Eigen::Vector3d& v0 = diskPts[iPrev];
              const Eigen::Vector3d& v1 = diskPts[i];
              const Eigen::Vector3d triMin = apex.cwiseMin(v0).cwiseMin(v1);
              const Eigen::Vector3d triMax = apex.cwiseMax(v0).cwiseMax(v1);

              for (size_t j = 0; j < nRay; ++j) {
                const size_t jPrev = (j == 0) ? (nRay - 1) : (j - 1);
                const Eigen::Vector3d segStart = rayPts[jPrev] + shiftVec;
                const Eigen::Vector3d segEnd = segStart + raySegs[jPrev];
                if (isSharedVertex(iPrev, jPrev, segStart) ||
                    isSharedVertex(iPrev, j, segEnd) ||
                    isSharedVertex(i, jPrev, segStart) ||
                    isSharedVertex(i, j, segEnd)) {
                  continue;
                }
                Eigen::Vector3d intersectionPt = Eigen::Vector3d::Zero();
                int sign = 0;
                bool grazed = false;
                if (evaluateFanTriangleVsSegment(apex,
                                                 v0,
                                                 v1,
                                                 segStart,
                                                 segEnd,
                                                 triMin,
                                                 triMax,
                                                 intersectionPt,
                                                 sign,
                                                 grazed)) {
                  const Eigen::Vector3d triNormal =
                    (v0 - apex).cross(v1 - apex);
                  const double signedDot = triNormal.dot(segEnd - segStart);
                  hits.push_back(RawLoopHit{
                    i, iPrev, j, jPrev, intersectionPt, sign, signedDot });
                  netLk += sign;
                  unsignedCount += 1;
                }
                if (grazed) {
                  grazeCount += 1;
                }
              }
            }
          }
        });

    if (eval.netLk == 0) {
      return;
    }

    const std::vector<RawLoopHit> majorityHits = cancelOppositeSignHits(
      eval.hits,
      eval.netLk,
      [](const RawLoopHit& hit) -> const Eigen::Vector3d& {
        return hit.intersectionPoint;
      },
      [](const RawLoopHit& hit) { return hit.sign; });

    for (const RawLoopHit& hit : majorityHits) {
      LoopIntersectionInfo info;
      info.involvedAtoms.reserve(4);
      if (!swapped) {
        info.involvedAtoms.push_back(atoms.getAtom(diskVerts[hit.diskIdx]));
        info.involvedAtoms.push_back(atoms.getAtom(diskVerts[hit.diskPrevIdx]));
        info.involvedAtoms.push_back(atoms.getAtom(rayVerts[hit.rayIdx]));
        info.involvedAtoms.push_back(atoms.getAtom(rayVerts[hit.rayPrevIdx]));
        info.edge1 = diskEdges.empty()
                       ? -1L
                       : static_cast<long int>(diskEdges[hit.diskPrevIdx]);
        info.edge2 = rayEdges.empty()
                       ? -1L
                       : static_cast<long int>(rayEdges[hit.rayPrevIdx]);
      } else {
        info.involvedAtoms.push_back(atoms.getAtom(rayVerts[hit.rayIdx]));
        info.involvedAtoms.push_back(atoms.getAtom(rayVerts[hit.rayPrevIdx]));
        info.involvedAtoms.push_back(atoms.getAtom(diskVerts[hit.diskIdx]));
        info.involvedAtoms.push_back(atoms.getAtom(diskVerts[hit.diskPrevIdx]));
        info.edge1 = rayEdges.empty()
                       ? -1L
                       : static_cast<long int>(rayEdges[hit.rayPrevIdx]);
        info.edge2 = diskEdges.empty()
                       ? -1L
                       : static_cast<long int>(diskEdges[hit.diskPrevIdx]);
      }
      Eigen::Vector3d wrappedPt = hit.intersectionPoint;
      box.wrapPosition(wrappedPt);
      info.intersectionPoint = wrappedPt;
      info.direction = hit.signedDot;
      results.push_back(std::move(info));
    }
  };

  std::map<ShiftTriple, std::vector<Eigen::Vector3d>> shiftClasses;
  for (long int nx = shiftRange.nxMin; nx <= shiftRange.nxMax; ++nx) {
    for (long int ny = shiftRange.nyMin; ny <= shiftRange.nyMax; ++ny) {
      for (long int nz = shiftRange.nzMin; nz <= shiftRange.nzMax; ++nz) {
        const Eigen::Vector3d shiftVec =
          H * Eigen::Vector3d(static_cast<double>(nx),
                              static_cast<double>(ny),
                              static_cast<double>(nz));
        if (!aabbOverlaps(
              diskMin, diskMax, rayMin + shiftVec, rayMax + shiftVec, pad)) {
          continue;
        }
        const std::array<long int, 3> shift = { nx, ny, nz };
        const long int k =
          rayIsPeriodic
            ? floorDiv(shift[static_cast<size_t>(dNetPivot)], dNet[dNetPivot])
            : 0;
        const ShiftTriple classKey{ nx - k * dNet[0],
                                    ny - k * dNet[1],
                                    nz - k * dNet[2] };
        shiftClasses[classKey].push_back(shiftVec);
      }
    }
  }

  for (const std::pair<const ShiftTriple, std::vector<Eigen::Vector3d>>& entry :
       shiftClasses) {
    emitClassHits(entry.second);
  }

  return results;
}

} // namespace pylimer_tools::topo
