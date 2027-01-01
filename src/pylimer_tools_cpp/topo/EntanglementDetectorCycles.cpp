#include "EntanglementDetector.h"
#include "EntanglementDetectorInternal.h"

#include "../entities/Universe.h"
#include "../topo/FanIntersection.h"
#include "../topo/TwoCorePeeling.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/PeriodicGridUtils.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::topo::entanglement_detection {

using detail::runBoundedBfs;

namespace {

  /**
   * @brief Periodic 3D spatial grid storing cycle indices in all cells
   *        overlapped by each cycle's padded AABB using flat 2-pass CSR
   *        storage and shear-aware coordinate mapping.
   */
  class StrandSpatialGrid
  {
  public:
    StrandSpatialGrid(const pylimer_tools::entities::Box& box,
                      const double targetCellSize,
                      const size_t nStrands)
    {
      const double safeCellSize = std::max(1e-3, targetCellSize);
      const size_t maxCells = std::max<size_t>(4096, 8 * nStrands);
      const std::array<size_t, 3> nCells =
        pylimer_tools::utils::computePeriodicGridDims(
          box.getReducedPerpendicularThicknesses(), safeCellSize, maxCells);
      this->geom_ = pylimer_tools::utils::PeriodicGridGeometry(box, nCells);
      this->absHredInv_ = this->geom_.HredInv.cwiseAbs();
      this->cellOffsets_.assign(this->geom_.totalCells + 1, 0);
    }

    void insertAABB(const size_t strandIdx,
                    const Eigen::Vector3d& center,
                    const Eigen::Vector3d& halfExtents,
                    const double pad)
    {
      this->forEachCellInAABB(center, halfExtents, pad, [&](const size_t cell) {
        this->pendingEntries_.emplace_back(cell, strandIdx);
        this->cellOffsets_[cell + 1] += 1;
      });
    }

    void finalize()
    {
      std::partial_sum(this->cellOffsets_.begin(),
                       this->cellOffsets_.end(),
                       this->cellOffsets_.begin());
      this->flatEntries_.resize(this->pendingEntries_.size());
      std::vector<size_t> cursor(
        this->cellOffsets_.begin(),
        this->cellOffsets_.begin() +
          static_cast<std::ptrdiff_t>(this->geom_.totalCells));
      for (const std::pair<size_t, size_t>& entry : this->pendingEntries_) {
        this->flatEntries_[cursor[entry.first]++] = entry.second;
      }
      this->pendingEntries_.clear();
      this->pendingEntries_.shrink_to_fit();
    }

    template<typename Callback>
    void forEachInAABB(const Eigen::Vector3d& center,
                       const Eigen::Vector3d& halfExtents,
                       const double pad,
                       Callback&& cb) const
    {
      this->forEachCellInAABB(center, halfExtents, pad, [&](const size_t cell) {
        const size_t start = this->cellOffsets_[cell];
        const size_t end = this->cellOffsets_[cell + 1];
        for (size_t idx = start; idx < end; ++idx) {
          cb(this->flatEntries_[idx]);
        }
      });
    }

  private:
    template<typename Callback>
    void forEachCellInAABB(const Eigen::Vector3d& center,
                           const Eigen::Vector3d& halfExtents,
                           const double pad,
                           Callback&& cb) const
    {
      const Eigen::Vector3d effHalf = halfExtents.array() + pad + 1e-6;
      const Eigen::Vector3d fracHalf = this->absHredInv_ * effHalf;
      const Eigen::Vector3d fracCenter =
        this->geom_.wrappedFractional(center).matrix();
      const pylimer_tools::utils::AxisCellRange range =
        this->geom_.fractionalCellRange(fracCenter, fracHalf);

      for (long int iz = range.lo[2]; iz <= range.hi[2]; ++iz) {
        const size_t wz =
          pylimer_tools::utils::wrapCellIndex(iz, this->geom_.nCells[2]);
        for (long int iy = range.lo[1]; iy <= range.hi[1]; ++iy) {
          const size_t wy =
            pylimer_tools::utils::wrapCellIndex(iy, this->geom_.nCells[1]);
          for (long int ix = range.lo[0]; ix <= range.hi[0]; ++ix) {
            const size_t wx =
              pylimer_tools::utils::wrapCellIndex(ix, this->geom_.nCells[0]);
            cb(this->geom_.flatIndex(wx, wy, wz));
          }
        }
      }
    }

    pylimer_tools::utils::PeriodicGridGeometry geom_{};
    Eigen::Matrix3d absHredInv_ = Eigen::Matrix3d::Identity();
    std::vector<std::pair<size_t, size_t>> pendingEntries_;
    std::vector<size_t> cellOffsets_;
    std::vector<size_t> flatEntries_;
  };

  struct ReducedStrand
  {
    long int fromJunc = -1;
    long int toJunc = -1;
    bool isRing = false;
    bool isActive = false;
    std::vector<size_t> internalVertices;
    std::vector<Eigen::Vector3d> unwrappedInternalCoords;
    Eigen::Vector3d startPos = Eigen::Vector3d::Zero();
    Eigen::Vector3d endPos = Eigen::Vector3d::Zero();
    Eigen::Vector3d deltaR = Eigen::Vector3d::Zero();
  };

  struct ExtractedCycle
  {
    std::vector<size_t> strandIds;
    /// Per strand: translation from its own unwrapped frame into the cycle's
    std::vector<Eigen::Vector3d> strandOffsets;
    std::vector<Eigen::Vector3d> polygonPts;
    std::vector<size_t> vertexIds;
    std::vector<size_t> segStrandIdx;
    std::vector<Eigen::Vector3d> subFanMin;
    std::vector<Eigen::Vector3d> subFanMax;
    Eigen::Vector3d centroid = Eigen::Vector3d::Zero();
    Eigen::Vector3d aabbMin = Eigen::Vector3d::Zero();
    Eigen::Vector3d aabbMax = Eigen::Vector3d::Zero();
    Eigen::Vector3d gridCenter = Eigen::Vector3d::Zero();
    Eigen::Vector3d gridHalfExtents = Eigen::Vector3d::Zero();
    double shiftMag = 1e-5;
    bool isOneStrandCycle = false;
  };

  struct LoopHit
  {
    size_t diskStrandIdx = 0; ///< Index into the strands of the disk cycle
    size_t rayStrandIdx = 0;  ///< Index into the strands of the ray cycle
    Eigen::Vector3d hitPt = Eigen::Vector3d::Zero();
    int sign = 0;
  };

  struct DiskRayEval
  {
    std::vector<LoopHit> netHits;
    size_t unsignedCount = 0;
    int netLk = 0;
  };

  /**
   * @brief Signed intersections of a cycle with the fan disk of another one.
   *
   * Strands and vertices shared by both cycles are only skipped where their
   * images coincide. This does not correspond to any specific @p rayShift,
   * since the cycles may be unwrapped from different periodic images.
   */
  DiskRayEval evaluateDiskVsRay(const ExtractedCycle& diskCycle,
                                const ExtractedCycle& rayCycle,
                                const Eigen::Vector3d& rayShift,
                                const Eigen::Matrix3d& HInv,
                                const double eps = 1e-8)
  {
    DiskRayEval eval;
    const size_t nDisk = diskCycle.polygonPts.size();
    const size_t nRay = rayCycle.polygonPts.size();
    const size_t nDiskStrands = diskCycle.strandIds.size();
    const size_t nRayStrands = rayCycle.strandIds.size();
    if (nDisk < 3 || nRay < 3) {
      return eval;
    }

    // Map each polygon segment range per strand for sub-fan AABB culling
    const std::vector<std::pair<size_t, size_t>> diskSegRanges =
      pylimer_tools::topo::computeSubFanSegRanges(diskCycle.segStrandIdx,
                                                  nDiskStrands);
    const std::vector<std::pair<size_t, size_t>> raySegRanges =
      pylimer_tools::topo::computeSubFanSegRanges(rayCycle.segStrandIdx,
                                                  nRayStrands);

    std::vector<Eigen::Vector3d> rayStrandMin(nRayStrands);
    std::vector<Eigen::Vector3d> rayStrandMax(nRayStrands);
    for (size_t k = 0; k < nRayStrands; ++k) {
      rayStrandMin[k] =
        Eigen::Vector3d::Constant(std::numeric_limits<double>::infinity());
      rayStrandMax[k] =
        Eigen::Vector3d::Constant(-std::numeric_limits<double>::infinity());
    }
    for (size_t j = 0; j < nRay; ++j) {
      const size_t k = rayCycle.segStrandIdx[j];
      const Eigen::Vector3d p0 = rayCycle.polygonPts[j] + rayShift;
      const Eigen::Vector3d p1 = rayCycle.polygonPts[(j + 1) % nRay] + rayShift;
      rayStrandMin[k] = rayStrandMin[k].cwiseMin(p0).cwiseMin(p1);
      rayStrandMax[k] = rayStrandMax[k].cwiseMax(p0).cwiseMax(p1);
    }

    const auto isSharedVertex = [&](const size_t i, const size_t j) -> bool {
      return diskCycle.vertexIds[i] == rayCycle.vertexIds[j] &&
             pylimer_tools::topo::isSameLatticeImage(
               HInv,
               rayCycle.polygonPts[j] + rayShift - diskCycle.polygonPts[i]);
    };

    const double apexPad = diskCycle.shiftMag + 1e-6;
    const pylimer_tools::topo::FanEvalResult<LoopHit> fanEval =
      pylimer_tools::topo::evaluateFanWithPerturbations<LoopHit>(
        diskCycle.centroid,
        diskCycle.shiftMag,
        [&](const Eigen::Vector3d& apex,
            std::vector<LoopHit>& hits,
            int& netLk,
            size_t& unsignedCnt,
            size_t& grazeCount) {
          for (size_t ds = 0; ds < nDiskStrands; ++ds) {
            const Eigen::Vector3d& dfMin = diskCycle.subFanMin[ds];
            const Eigen::Vector3d& dfMax = diskCycle.subFanMax[ds];
            const size_t iBeg = diskSegRanges[ds].first;
            const size_t iEnd = diskSegRanges[ds].second;

            for (size_t rs = 0; rs < nRayStrands; ++rs) {
              if (diskCycle.strandIds[ds] == rayCycle.strandIds[rs] &&
                  pylimer_tools::topo::isSameLatticeImage(
                    HInv,
                    rayCycle.strandOffsets[rs] + rayShift -
                      diskCycle.strandOffsets[ds])) {
                continue;
              }
              if (!pylimer_tools::topo::aabbOverlaps(dfMin,
                                                     dfMax,
                                                     rayStrandMin[rs],
                                                     rayStrandMax[rs],
                                                     apexPad)) {
                continue;
              }

              const size_t jBeg = raySegRanges[rs].first;
              const size_t jEnd = raySegRanges[rs].second;
              for (size_t i = iBeg; i < iEnd; ++i) {
                const size_t iNext = (i + 1) % nDisk;
                const Eigen::Vector3d& v0 = diskCycle.polygonPts[i];
                const Eigen::Vector3d& v1 = diskCycle.polygonPts[iNext];
                const Eigen::Vector3d triMin = apex.cwiseMin(v0).cwiseMin(v1);
                const Eigen::Vector3d triMax = apex.cwiseMax(v0).cwiseMax(v1);

                for (size_t j = jBeg; j < jEnd; ++j) {
                  const size_t jNext = (j + 1) % nRay;
                  if (isSharedVertex(i, j) || isSharedVertex(i, jNext) ||
                      isSharedVertex(iNext, j) ||
                      isSharedVertex(iNext, jNext)) {
                    continue;
                  }
                  const Eigen::Vector3d q0 = rayCycle.polygonPts[j] + rayShift;
                  const Eigen::Vector3d q1 =
                    rayCycle.polygonPts[jNext] + rayShift;
                  Eigen::Vector3d hitPt;
                  int sign = 0;
                  bool grazed = false;
                  if (pylimer_tools::topo::evaluateFanTriangleVsSegment(apex,
                                                                        v0,
                                                                        v1,
                                                                        q0,
                                                                        q1,
                                                                        triMin,
                                                                        triMax,
                                                                        hitPt,
                                                                        sign,
                                                                        grazed,
                                                                        eps)) {
                    hits.push_back(LoopHit{ ds, rs, hitPt, sign });
                    netLk += sign;
                    unsignedCnt += 1;
                  }
                  if (grazed) {
                    grazeCount += 1;
                  }
                }
              }
            }
          }
        });

    eval.unsignedCount = fanEval.firstAttemptUnsignedCount;
    eval.netLk = fanEval.netLk;
    eval.netHits = pylimer_tools::topo::cancelOppositeSignHits(
      fanEval.hits,
      fanEval.netLk,
      [](const LoopHit& h) -> const Eigen::Vector3d& { return h.hitPt; },
      [](const LoopHit& h) { return h.sign; });
    return eval;
  }

} // anonymous namespace

LoopEntanglementResult
detectLoopEntanglements(const pylimer_tools::entities::Universe& universe,
                        const int crossLinkerType,
                        const int maxCycleOrder,
                        const double upperCutoff,
                        const double sameStrandCutoff,
                        const LoopCycleMode cycleMode,
                        const EntanglementFilteringMode filteringMode)
{
  INVALIDARG_EXP_IFN(maxCycleOrder >= 1,
                     "maxCycleOrder must be at least 1, got " +
                       std::to_string(maxCycleOrder) + ".");
  INVALIDARG_EXP_IFN(
    std::isfinite(upperCutoff) && (upperCutoff < 0.0 || upperCutoff > 0.0),
    "upperCutoff must be negative (disabled) or strictly positive, got " +
      std::to_string(upperCutoff) + ".");
  INVALIDARG_EXP_IFN(std::isfinite(sameStrandCutoff) && sameStrandCutoff >= 0.0,
                     "sameStrandCutoff must be finite and >= 0.0, got " +
                       std::to_string(sameStrandCutoff) + ".");

  const size_t nAtoms = universe.getNrOfAtoms();
  const size_t nBonds = universe.getNrOfBonds();
  LoopEntanglementResult result;
  result.atomPairEntanglements.pairOfAtom.assign(nAtoms, -1);

  if (nAtoms < 5 || nBonds < 6) {
    return result;
  }

  const pylimer_tools::entities::Box box = universe.getBox();
  const Eigen::VectorXd coords = universe.getVertexCoordinates();
  const std::vector<int> vertexTypes = universe.getPropertyValues<int>("type");
  const std::vector<int> vertexDegrees = universe.getVertexDegrees();
  const pylimer_tools::entities::BondGraph& graph = universe.graph();

  std::vector<uint8_t> isJunction(nAtoms, 0);
  std::vector<long int> vertexToJunc(nAtoms, -1);
  std::vector<size_t> juncToVertex;
  juncToVertex.reserve(nAtoms / 8 + 1);
  for (size_t v = 0; v < nAtoms; ++v) {
    if (vertexTypes[v] == crossLinkerType || vertexDegrees[v] > 2) {
      isJunction[v] = 1;
      vertexToJunc[v] = static_cast<long int>(juncToVertex.size());
      juncToVertex.push_back(v);
    }
  }
  const size_t nJuncs = juncToVertex.size();

  std::vector<uint8_t> edgeVisited(nBonds, 0);
  std::vector<ReducedStrand> strands;
  strands.reserve(juncToVertex.size() * 2 + 16);

  const auto posOf = [&coords](const size_t v) -> Eigen::Vector3d {
    return coords.segment<3>(static_cast<Eigen::Index>(3 * v));
  };

  // Phase 1a: Walk strands incident to junctions
  for (size_t jIdx = 0; jIdx < nJuncs; ++jIdx) {
    const size_t startV = juncToVertex[jIdx];
    const std::span<const pylimer_tools::entities::EdgeIdx> incEdges =
      graph.incidentEdges(
        static_cast<pylimer_tools::entities::VertexIdx>(startV));

    for (const pylimer_tools::entities::EdgeIdx eId : incEdges) {
      if (edgeVisited[static_cast<size_t>(eId)] != 0) {
        continue;
      }
      edgeVisited[static_cast<size_t>(eId)] = 1;

      size_t prevV = startV;
      size_t currV = static_cast<size_t>(graph.otherEndpoint(
        eId, static_cast<pylimer_tools::entities::VertexIdx>(startV)));

      ReducedStrand s;
      s.fromJunc = static_cast<long int>(jIdx);
      s.startPos = posOf(startV);
      Eigen::Vector3d currPos = s.startPos;

      Eigen::Vector3d firstStep = posOf(currV) - s.startPos;
      box.handlePBC(firstStep);
      currPos += firstStep;

      while (isJunction[currV] == 0) {
        s.internalVertices.push_back(currV);
        s.unwrappedInternalCoords.push_back(currPos);

        const std::span<const pylimer_tools::entities::EdgeIdx> currEdges =
          graph.incidentEdges(
            static_cast<pylimer_tools::entities::VertexIdx>(currV));
        pylimer_tools::entities::EdgeIdx nextEdge =
          pylimer_tools::entities::kInvalidEdgeIdx;
        for (const pylimer_tools::entities::EdgeIdx candE : currEdges) {
          if (edgeVisited[static_cast<size_t>(candE)] == 0) {
            nextEdge = candE;
            break;
          }
        }
        if (nextEdge == pylimer_tools::entities::kInvalidEdgeIdx) {
          // Dangling end (degree 1)
          break;
        }
        edgeVisited[static_cast<size_t>(nextEdge)] = 1;
        const size_t nextV = static_cast<size_t>(graph.otherEndpoint(
          nextEdge, static_cast<pylimer_tools::entities::VertexIdx>(currV)));
        Eigen::Vector3d step = posOf(nextV) - posOf(currV);
        box.handlePBC(step);
        currPos += step;
        prevV = currV;
        currV = nextV;
      }

      if (isJunction[currV] != 0) {
        s.toJunc = vertexToJunc[currV];
        s.endPos = currPos;
        s.deltaR = s.endPos - s.startPos;
      } else {
        s.toJunc = -1;
        s.endPos = currPos;
        s.deltaR = s.endPos - s.startPos;
      }
      (void)prevV;
      strands.push_back(std::move(s));
    }
  }

  // Phase 1b: Walk remaining isolated degree-2 rings (no junctions)
  for (size_t v = 0; v < nAtoms; ++v) {
    if (isJunction[v] != 0 || vertexDegrees[v] != 2) {
      continue;
    }
    const std::span<const pylimer_tools::entities::EdgeIdx> startEdges =
      graph.incidentEdges(static_cast<pylimer_tools::entities::VertexIdx>(v));
    pylimer_tools::entities::EdgeIdx firstEdge =
      pylimer_tools::entities::kInvalidEdgeIdx;
    for (const pylimer_tools::entities::EdgeIdx candE : startEdges) {
      if (edgeVisited[static_cast<size_t>(candE)] == 0) {
        firstEdge = candE;
        break;
      }
    }
    if (firstEdge == pylimer_tools::entities::kInvalidEdgeIdx) {
      continue;
    }

    // Only collect pure degree-2 closed rings (ignore free linear chains)
    std::vector<size_t> ringVerts;
    bool isPureRing = true;
    size_t currV = v;
    pylimer_tools::entities::EdgeIdx currEdge = firstEdge;
    while (currEdge != pylimer_tools::entities::kInvalidEdgeIdx) {
      edgeVisited[static_cast<size_t>(currEdge)] = 1;
      ringVerts.push_back(currV);
      const size_t nextV = static_cast<size_t>(graph.otherEndpoint(
        currEdge, static_cast<pylimer_tools::entities::VertexIdx>(currV)));
      if (vertexDegrees[nextV] != 2) {
        isPureRing = false;
      }
      if (nextV == v) {
        break;
      }
      const std::span<const pylimer_tools::entities::EdgeIdx> nextEdges =
        graph.incidentEdges(
          static_cast<pylimer_tools::entities::VertexIdx>(nextV));
      pylimer_tools::entities::EdgeIdx foundNext =
        pylimer_tools::entities::kInvalidEdgeIdx;
      for (const pylimer_tools::entities::EdgeIdx candE : nextEdges) {
        if (edgeVisited[static_cast<size_t>(candE)] == 0) {
          foundNext = candE;
          break;
        }
      }
      currV = nextV;
      currEdge = foundNext;
    }
    // Check if it walked into a degree-1 endpoint (non-closed linear chain)
    if (isPureRing && ringVerts.size() >= 3) {
      const std::span<const pylimer_tools::entities::EdgeIdx> lastEdges =
        graph.incidentEdges(
          static_cast<pylimer_tools::entities::VertexIdx>(ringVerts.back()));
      bool closedToStart = false;
      for (const pylimer_tools::entities::EdgeIdx candE : lastEdges) {
        const size_t eFrom = static_cast<size_t>(graph.edgeFrom[candE]);
        const size_t eTo = static_cast<size_t>(graph.edgeTo[candE]);
        if (eFrom == v || eTo == v) {
          closedToStart = true;
          break;
        }
      }
      if (closedToStart) {
        ReducedStrand s;
        s.isRing = true;
        s.internalVertices = std::move(ringVerts);
        s.unwrappedInternalCoords.resize(s.internalVertices.size());
        s.startPos = posOf(s.internalVertices[0]);
        s.unwrappedInternalCoords[0] = s.startPos;
        for (size_t i = 1; i < s.internalVertices.size(); ++i) {
          Eigen::Vector3d step =
            posOf(s.internalVertices[i]) - posOf(s.internalVertices[i - 1]);
          box.handlePBC(step);
          s.unwrappedInternalCoords[i] =
            s.unwrappedInternalCoords[i - 1] + step;
        }
        Eigen::Vector3d closingStep =
          posOf(s.internalVertices[0]) - posOf(s.internalVertices.back());
        box.handlePBC(closingStep);
        s.endPos = s.unwrappedInternalCoords.back() + closingStep;
        s.deltaR = s.endPos - s.startPos;
        strands.push_back(std::move(s));
      }
    }
  }

  const size_t nStrands = strands.size();
  if (nStrands == 0) {
    return result;
  }

  // Phase 1c: 2-core leaf peeling on the junction-strand multigraph
  const pylimer_tools::topo::MultigraphTwoCoreResult twoCore =
    pylimer_tools::topo::peelMultigraphTwoCore(
      nJuncs,
      nStrands,
      [&strands](const size_t sIdx) -> std::pair<long int, long int> {
        const ReducedStrand& s = strands[sIdx];
        if (s.isRing) {
          return { -1L, -1L };
        }
        return { s.fromJunc, s.toJunc };
      });
  for (size_t sIdx = 0; sIdx < nStrands; ++sIdx) {
    strands[sIdx].isActive = !twoCore.edgeIsPeeled[sIdx];
  }

  if (filteringMode == EntanglementFilteringMode::NONE) {
    for (size_t sIdx = 0; sIdx < nStrands; ++sIdx) {
      if (strands[sIdx].isRing) {
        strands[sIdx].isActive = true;
      }
    }
  }

  // Phase 2: Extract contractible cycles
  struct CandidateCycle
  {
    std::vector<size_t> strandIds;
    std::vector<bool> strandReversed;
    size_t startJunc = 0;
    size_t nPolyVerts = 0;
    bool isRing = false;
  };

  std::vector<CandidateCycle> candidates;

  // 2a: Isolated rings & order-1 primary loops
  for (size_t sIdx = 0; sIdx < nStrands; ++sIdx) {
    const ReducedStrand& s = strands[sIdx];
    if (!s.isActive) {
      continue;
    }
    if (s.isRing) {
      if (s.internalVertices.size() >= 3 && s.deltaR.squaredNorm() <= 1e-6) {
        CandidateCycle cyc;
        cyc.strandIds = { sIdx };
        cyc.strandReversed = { false };
        cyc.nPolyVerts = s.internalVertices.size();
        cyc.isRing = true;
        candidates.push_back(std::move(cyc));
      }
    } else if (s.fromJunc == s.toJunc) {
      if (s.internalVertices.size() >= 2 && s.deltaR.squaredNorm() <= 1e-6) {
        CandidateCycle cyc;
        cyc.strandIds = { sIdx };
        cyc.strandReversed = { false };
        cyc.startJunc = static_cast<size_t>(s.fromJunc);
        cyc.nPolyVerts = 1 + s.internalVertices.size();
        candidates.push_back(std::move(cyc));
      }
    }
  }

  // Build active non-loop adjacency list on junctions
  struct JuncAdjEntry
  {
    size_t neighborJunc;
    size_t strandIdx;
    bool reversed;
    Eigen::Vector3d disp;
  };
  std::vector<std::vector<JuncAdjEntry>> juncAdj(nJuncs);
  std::map<std::pair<size_t, size_t>, std::vector<size_t>> parallelBuckets;

  for (size_t sIdx = 0; sIdx < nStrands; ++sIdx) {
    const ReducedStrand& s = strands[sIdx];
    if (!s.isActive || s.isRing || s.fromJunc == s.toJunc) {
      continue;
    }
    const size_t u = static_cast<size_t>(s.fromJunc);
    const size_t v = static_cast<size_t>(s.toJunc);
    juncAdj[u].push_back(JuncAdjEntry{ v, sIdx, false, s.deltaR });
    juncAdj[v].push_back(JuncAdjEntry{ u, sIdx, true, -s.deltaR });
    const size_t lo = std::min(u, v);
    const size_t hi = std::max(u, v);
    parallelBuckets[{ lo, hi }].push_back(sIdx);
  }

  // 2b: Order-2 secondary loops
  if (maxCycleOrder >= 2) {
    for (const std::pair<const std::pair<size_t, size_t>, std::vector<size_t>>&
           entry : parallelBuckets) {
      const std::pair<size_t, size_t>& uv = entry.first;
      const std::vector<size_t>& bucket = entry.second;
      if (bucket.size() < 2) {
        continue;
      }
      const size_t u = uv.first;
      for (size_t i = 0; i < bucket.size(); ++i) {
        const size_t sA = bucket[i];
        const bool revA = (static_cast<size_t>(strands[sA].fromJunc) != u);
        const Eigen::Vector3d dA =
          revA ? -strands[sA].deltaR : strands[sA].deltaR;
        for (size_t j = i + 1; j < bucket.size(); ++j) {
          const size_t sB = bucket[j];
          const bool revB = (static_cast<size_t>(strands[sB].fromJunc) != u);
          const Eigen::Vector3d dB =
            revB ? -strands[sB].deltaR : strands[sB].deltaR;
          if ((dA - dB).squaredNorm() <= 1e-6) {
            const size_t nPoly = 2 + strands[sA].internalVertices.size() +
                                 strands[sB].internalVertices.size();
            if (nPoly >= 3) {
              CandidateCycle cyc;
              cyc.strandIds = { sA, sB };
              cyc.strandReversed = { revA, !revB };
              cyc.startJunc = u;
              cyc.nPolyVerts = nPoly;
              candidates.push_back(std::move(cyc));
            }
          }
        }
      }
    }
  }

  // 2c: Order >= 3 shortest contractible cycles via bounded meet-in-the-middle
  // BFS per active non-loop strand
  if (maxCycleOrder >= 3 && nJuncs >= 3) {
    struct BfsNode
    {
      size_t junc;
      long int parentIdx;
      size_t strandIdx;
      bool reversed;
      int depth;
      Eigen::Vector3d disp;
    };

    const int dFwdMax = maxCycleOrder / 2;
    const int dBwdMax = maxCycleOrder - 1 - dFwdMax;

    auto expandHalfBfs = [&](const size_t startJunc,
                             const size_t forbiddenStrand,
                             const size_t forbiddenOtherJunc,
                             const int maxDepth,
                             std::vector<BfsNode>& nodes) {
      nodes.clear();
      nodes.push_back(
        BfsNode{ startJunc, -1, 0, false, 0, Eigen::Vector3d::Zero() });

      std::unordered_set<uint64_t> visitedStates;
      visitedStates.reserve(128);
      auto quantKey = [](const size_t junc, const Eigen::Vector3d& d) {
        const int64_t qx = static_cast<int64_t>(std::llround(d.x() * 1e3));
        const int64_t qy = static_cast<int64_t>(std::llround(d.y() * 1e3));
        const int64_t qz = static_cast<int64_t>(std::llround(d.z() * 1e3));
        uint64_t h = static_cast<uint64_t>(junc);
        h ^= static_cast<uint64_t>(qx) * 0x9e3779b97f4a7c15ULL;
        h ^= static_cast<uint64_t>(qy) * 0xbf58476d1ce4e5b9ULL;
        h ^= static_cast<uint64_t>(qz) * 0x94d049bb133111ebULL;
        return h;
      };
      visitedStates.insert(quantKey(startJunc, Eigen::Vector3d::Zero()));

      size_t head = 0;
      while (head < nodes.size()) {
        const BfsNode cur = nodes[head];
        if (cur.depth >= maxDepth) {
          ++head;
          continue;
        }
        for (const JuncAdjEntry& adj : juncAdj[cur.junc]) {
          if (adj.strandIdx == forbiddenStrand) {
            continue;
          }
          // Avoid immediate backtrack along the same strand
          if (cur.parentIdx >= 0 && adj.strandIdx == cur.strandIdx) {
            continue;
          }
          // Avoid immediate length-1 parallel shortcut back to opposite
          // endpoint
          if (cur.depth == 0 && adj.neighborJunc == forbiddenOtherJunc) {
            continue;
          }
          // Check simple junction path up to depth <= 4
          bool juncVisitedOnPath = (adj.neighborJunc == forbiddenOtherJunc);
          if (!juncVisitedOnPath) {
            long int pIdx = static_cast<long int>(head);
            while (pIdx >= 0) {
              if (nodes[static_cast<size_t>(pIdx)].junc == adj.neighborJunc) {
                juncVisitedOnPath = true;
                break;
              }
              pIdx = nodes[static_cast<size_t>(pIdx)].parentIdx;
            }
          }
          if (juncVisitedOnPath) {
            continue;
          }
          const Eigen::Vector3d nextDisp = cur.disp + adj.disp;
          const uint64_t key = quantKey(adj.neighborJunc, nextDisp);
          if (visitedStates.size() > 4096) {
            break;
          }
          if (visitedStates.insert(key).second) {
            nodes.push_back(BfsNode{ adj.neighborJunc,
                                     static_cast<long int>(head),
                                     adj.strandIdx,
                                     adj.reversed,
                                     cur.depth + 1,
                                     nextDisp });
          }
        }
        ++head;
      }
    };

    std::vector<BfsNode> fwdNodes;
    std::vector<BfsNode> bwdNodes;
    std::unordered_map<size_t, std::vector<size_t>> bwdByJunc;

    for (size_t eIdx = 0; eIdx < nStrands; ++eIdx) {
      const ReducedStrand& e = strands[eIdx];
      if (!e.isActive || e.isRing || e.fromJunc == e.toJunc) {
        continue;
      }
      const size_t u = static_cast<size_t>(e.fromJunc);
      const size_t v = static_cast<size_t>(e.toJunc);
      const Eigen::Vector3d deltaE = e.deltaR; // u -> v

      expandHalfBfs(v, eIdx, u, dFwdMax, fwdNodes);
      expandHalfBfs(u, eIdx, v, dBwdMax, bwdNodes);

      bwdByJunc.clear();
      for (size_t bIdx = 0; bIdx < bwdNodes.size(); ++bIdx) {
        bwdByJunc[bwdNodes[bIdx].junc].push_back(bIdx);
      }

      int bestOrder = maxCycleOrder + 1;
      std::vector<CandidateCycle> localBest;

      for (size_t fIdx = 0; fIdx < fwdNodes.size(); ++fIdx) {
        const BfsNode& fn = fwdNodes[fIdx];
        if (fn.depth == 0) {
          continue;
        }
        if (1 + fn.depth > bestOrder) {
          break;
        }
        const std::unordered_map<size_t, std::vector<size_t>>::const_iterator
          bIt = bwdByJunc.find(fn.junc);
        if (bIt == bwdByJunc.end()) {
          continue;
        }
        for (const size_t bIdx : bIt->second) {
          const BfsNode& bn = bwdNodes[bIdx];
          const int totalOrder = 1 + fn.depth + bn.depth;
          if (totalOrder < 3 || totalOrder > maxCycleOrder ||
              totalOrder > bestOrder) {
            continue;
          }
          // Closed displacement: u --(e)--> v --(fwd)--> mid --(bwd_rev)--> u
          // where bn.disp is u -> mid, so mid -> u is -bn.disp.
          if ((deltaE + fn.disp - bn.disp).squaredNorm() > 1e-5) {
            continue;
          }

          // Reconstruct forward and backward paths & check simple-cycle
          // disjointness
          std::vector<size_t> fwdChain;
          std::vector<bool> fwdRev;
          std::vector<size_t> fwdJuncs;
          long int curF = static_cast<long int>(fIdx);
          while (curF > 0) {
            const BfsNode& node = fwdNodes[static_cast<size_t>(curF)];
            fwdChain.push_back(node.strandIdx);
            fwdRev.push_back(node.reversed);
            fwdJuncs.push_back(node.junc);
            curF = node.parentIdx;
          }
          std::reverse(fwdChain.begin(), fwdChain.end());
          std::reverse(fwdRev.begin(), fwdRev.end());

          std::vector<size_t> bwdChain;
          std::vector<bool> bwdRev;
          bool overlap = false;
          long int curB = static_cast<long int>(bIdx);
          while (curB > 0) {
            const BfsNode& node = bwdNodes[static_cast<size_t>(curB)];
            // node.disp walked u -> ... -> fn.junc; reversing returns toward u
            bwdChain.push_back(node.strandIdx);
            bwdRev.push_back(!node.reversed);
            if (curB != static_cast<long int>(bIdx)) {
              if (std::find(fwdJuncs.begin(), fwdJuncs.end(), node.junc) !=
                  fwdJuncs.end()) {
                overlap = true;
                break;
              }
            }
            curB = node.parentIdx;
          }
          if (overlap) {
            continue;
          }

          CandidateCycle cyc;
          cyc.startJunc = u;
          cyc.strandIds.reserve(static_cast<size_t>(totalOrder));
          cyc.strandReversed.reserve(static_cast<size_t>(totalOrder));
          cyc.strandIds.push_back(eIdx);
          cyc.strandReversed.push_back(false);
          cyc.nPolyVerts = 1 + strands[eIdx].internalVertices.size();
          for (size_t idx = 0; idx < fwdChain.size(); ++idx) {
            cyc.strandIds.push_back(fwdChain[idx]);
            cyc.strandReversed.push_back(fwdRev[idx]);
            cyc.nPolyVerts +=
              1 + strands[fwdChain[idx]].internalVertices.size();
          }
          for (size_t idx = 0; idx < bwdChain.size(); ++idx) {
            cyc.strandIds.push_back(bwdChain[idx]);
            cyc.strandReversed.push_back(bwdRev[idx]);
            cyc.nPolyVerts +=
              1 + strands[bwdChain[idx]].internalVertices.size();
          }
          if (cyc.nPolyVerts < 3) {
            continue;
          }

          if (totalOrder < bestOrder) {
            bestOrder = totalOrder;
            localBest.clear();
          }
          if (localBest.size() < 4) {
            localBest.push_back(std::move(cyc));
          }
        }
      }

      for (CandidateCycle& cyc : localBest) {
        candidates.push_back(std::move(cyc));
      }
    }
  }

  if (candidates.empty()) {
    result.nrOfCycles = 0;
    return result;
  }

  // Deduplicate by sorted strand-ID signature and sort by (order, nPolyVerts)
  struct IndexedCandidate
  {
    std::vector<size_t> sortedStrands;
    CandidateCycle cycle;
  };
  std::vector<IndexedCandidate> uniqueCandidates;
  uniqueCandidates.reserve(candidates.size());
  for (CandidateCycle& cyc : candidates) {
    std::vector<size_t> sortedS = cyc.strandIds;
    std::sort(sortedS.begin(), sortedS.end());
    uniqueCandidates.push_back(
      IndexedCandidate{ std::move(sortedS), std::move(cyc) });
  }

  std::sort(uniqueCandidates.begin(),
            uniqueCandidates.end(),
            [](const IndexedCandidate& a, const IndexedCandidate& b) {
              if (a.sortedStrands.size() != b.sortedStrands.size()) {
                return a.sortedStrands.size() < b.sortedStrands.size();
              }
              if (a.cycle.nPolyVerts != b.cycle.nPolyVerts) {
                return a.cycle.nPolyVerts < b.cycle.nPolyVerts;
              }
              return a.sortedStrands < b.sortedStrands;
            });

  const auto duplicates =
    std::ranges::unique(uniqueCandidates, {}, &IndexedCandidate::sortedStrands);
  uniqueCandidates.erase(duplicates.begin(), duplicates.end());

  // Apply GF(2) Minimum Cycle Basis filtering if requested
  std::vector<CandidateCycle> selectedCycles;
  selectedCycles.reserve(uniqueCandidates.size());
  if (cycleMode == LoopCycleMode::MINIMUM_CYCLE_BASIS) {
    std::unordered_map<size_t, std::vector<size_t>> pivotByStrand;
    std::vector<size_t> nextRow;
    for (IndexedCandidate& ic : uniqueCandidates) {
      if (ic.sortedStrands.size() == 1) {
        pivotByStrand[ic.sortedStrands[0]] = ic.sortedStrands;
        selectedCycles.push_back(std::move(ic.cycle));
        continue;
      }
      std::vector<size_t> row = ic.sortedStrands;
      bool independent = false;
      while (!row.empty()) {
        const size_t lead = row[0];
        const std::unordered_map<size_t, std::vector<size_t>>::iterator it =
          pivotByStrand.find(lead);
        if (it == pivotByStrand.end()) {
          pivotByStrand.emplace(lead, std::move(row));
          independent = true;
          break;
        }
        nextRow.clear();
        std::set_symmetric_difference(row.begin(),
                                      row.end(),
                                      it->second.begin(),
                                      it->second.end(),
                                      std::back_inserter(nextRow));
        row.swap(nextRow);
      }
      if (independent) {
        selectedCycles.push_back(std::move(ic.cycle));
      }
    }
  } else {
    for (IndexedCandidate& ic : uniqueCandidates) {
      selectedCycles.push_back(std::move(ic.cycle));
    }
  }

  result.nrOfCycles = selectedCycles.size();
  if (selectedCycles.empty()) {
    return result;
  }

  // Phase 3: Materialize unwrapped cycle polygons & per-strand sub-fan AABBs
  std::vector<ExtractedCycle> cycles(selectedCycles.size());
  std::vector<double> cycleRadii;
  cycleRadii.reserve(selectedCycles.size());

  for (size_t cIdx = 0; cIdx < selectedCycles.size(); ++cIdx) {
    const CandidateCycle& src = selectedCycles[cIdx];
    ExtractedCycle& dst = cycles[cIdx];
    dst.strandIds = src.strandIds;
    dst.isOneStrandCycle = (src.strandIds.size() == 1);
    dst.polygonPts.reserve(src.nPolyVerts);
    dst.vertexIds.reserve(src.nPolyVerts);
    dst.segStrandIdx.reserve(src.nPolyVerts);

    if (src.isRing) {
      const ReducedStrand& s = strands[src.strandIds[0]];
      dst.strandOffsets.push_back(Eigen::Vector3d::Zero());
      for (size_t i = 0; i < s.internalVertices.size(); ++i) {
        dst.polygonPts.push_back(s.unwrappedInternalCoords[i]);
        dst.vertexIds.push_back(s.internalVertices[i]);
        dst.segStrandIdx.push_back(0);
      }
    } else {
      Eigen::Vector3d anchorPos = posOf(juncToVertex[src.startJunc]);
      for (size_t k = 0; k < src.strandIds.size(); ++k) {
        const ReducedStrand& s = strands[src.strandIds[k]];
        const bool rev = src.strandReversed[k];
        const size_t startJ =
          rev ? static_cast<size_t>(s.toJunc) : static_cast<size_t>(s.fromJunc);
        dst.polygonPts.push_back(anchorPos);
        dst.vertexIds.push_back(juncToVertex[startJ]);
        dst.segStrandIdx.push_back(k);

        const size_t nInt = s.internalVertices.size();
        if (!rev) {
          const Eigen::Vector3d offset = anchorPos - s.startPos;
          dst.strandOffsets.push_back(offset);
          for (size_t b = 0; b < nInt; ++b) {
            dst.polygonPts.push_back(s.unwrappedInternalCoords[b] + offset);
            dst.vertexIds.push_back(s.internalVertices[b]);
            dst.segStrandIdx.push_back(k);
          }
          anchorPos += s.deltaR;
        } else {
          const Eigen::Vector3d offset = anchorPos - s.endPos;
          dst.strandOffsets.push_back(offset);
          for (size_t b = nInt; b > 0; --b) {
            dst.polygonPts.push_back(s.unwrappedInternalCoords[b - 1] + offset);
            dst.vertexIds.push_back(s.internalVertices[b - 1]);
            dst.segStrandIdx.push_back(k);
          }
          anchorPos -= s.deltaR;
        }
      }
    }

    const size_t nPoly = dst.polygonPts.size();
    dst.aabbMin = dst.polygonPts[0];
    dst.aabbMax = dst.polygonPts[0];
    dst.centroid = Eigen::Vector3d::Zero();
    for (size_t i = 0; i < nPoly; ++i) {
      dst.aabbMin = dst.aabbMin.cwiseMin(dst.polygonPts[i]);
      dst.aabbMax = dst.aabbMax.cwiseMax(dst.polygonPts[i]);
      dst.centroid += dst.polygonPts[i];
    }
    dst.centroid /= static_cast<double>(nPoly);
    dst.shiftMag =
      pylimer_tools::topo::computeFanShiftMag(dst.aabbMin, dst.aabbMax);
    dst.aabbMin = dst.aabbMin.cwiseMin(dst.centroid);
    dst.aabbMax = dst.aabbMax.cwiseMax(dst.centroid);

    dst.gridHalfExtents = 0.5 * (dst.aabbMax - dst.aabbMin);
    dst.gridCenter = 0.5 * (dst.aabbMin + dst.aabbMax);
    cycleRadii.push_back(dst.gridHalfExtents.norm());

    // Build per-strand sub-fan AABBs
    const size_t nCycStrands = dst.strandIds.size();
    dst.subFanMin.assign(nCycStrands, dst.centroid);
    dst.subFanMax.assign(nCycStrands, dst.centroid);
    for (size_t i = 0; i < nPoly; ++i) {
      const size_t k = dst.segStrandIdx[i];
      const Eigen::Vector3d& p0 = dst.polygonPts[i];
      const Eigen::Vector3d& p1 = dst.polygonPts[(i + 1) % nPoly];
      dst.subFanMin[k] = dst.subFanMin[k].cwiseMin(p0).cwiseMin(p1);
      dst.subFanMax[k] = dst.subFanMax[k].cwiseMax(p0).cwiseMax(p1);
    }
  }

  std::nth_element(cycleRadii.begin(),
                   cycleRadii.begin() +
                     static_cast<std::ptrdiff_t>(cycleRadii.size() / 2),
                   cycleRadii.end());
  const double medianRadius = cycleRadii[cycleRadii.size() / 2];

  StrandSpatialGrid cycleGrid(
    box, std::max(1.0, 2.0 * medianRadius), cycles.size());
  for (size_t cIdx = 0; cIdx < cycles.size(); ++cIdx) {
    cycleGrid.insertAABB(
      cIdx, cycles[cIdx].gridCenter, cycles[cIdx].gridHalfExtents, 1e-2);
  }
  cycleGrid.finalize();

  // Phase 4: Periodic spatial grid + signed linking + strand-pair deduplication
  const Eigen::Matrix3d& H = box.getCellMatrix();
  const Eigen::Matrix3d& HInv = box.getInverseCellMatrix();
  const Eigen::Matrix3d absHInv = HInv.cwiseAbs();

  struct HookCandidate
  {
    size_t v1;
    size_t v2;
    double dist;
    int lk;
  };
  struct StrandPairGroup
  {
    int maxAbsLk = 0;
    std::vector<HookCandidate> hooks;
  };
  using PairKey = std::tuple<size_t, size_t, long int, long int, long int>;
  std::map<PairKey, StrandPairGroup> groupedHooks;

  const size_t cutoffCeil = sameStrandCutoff > 0.0
                              ? static_cast<size_t>(std::ceil(sameStrandCutoff))
                              : 0;
  struct BeadPair
  {
    size_t v1;
    size_t v2;
    double dist;
  };
  // scratch memory of the bounded BFS; one per thread
  struct BfsScratch
  {
    std::vector<uint32_t> visited;
    uint32_t epoch = 0;
    std::vector<std::pair<size_t, size_t>> queue;
  };

  // Whether the beads u and v, with v displaced by `displacement` from u, are
  // separated by at least `cutoffCeil` bonds. Images of v other than the one
  // reached along the bonds from u are not close along the contour.
  const auto checkVertexPairGraphSep = [&](const size_t u,
                                           const size_t v,
                                           const Eigen::Vector3d& displacement,
                                           BfsScratch& scratch) -> bool {
    if (cutoffCeil == 0) {
      return true;
    }
    if (scratch.visited.empty()) {
      scratch.visited.assign(nAtoms, 0);
    }
    runBoundedBfs(
      graph, u, cutoffCeil - 1, scratch.visited, scratch.epoch, scratch.queue);
    if (scratch.visited[v] != scratch.epoch) {
      return true;
    }

    // Walk the shortest path back from v to u. The BFS queue is ordered by
    // depth, i.e., the predecessor of a bead always precedes it in the queue.
    Eigen::Vector3d contourVector = Eigen::Vector3d::Zero();
    size_t current = v;
    for (size_t q = scratch.queue.size(); q > 0 && current != u; --q) {
      if (scratch.queue[q - 1].first != current) {
        continue;
      }
      const std::span<const pylimer_tools::entities::VertexIdx> neighbors =
        graph.neighbors(
          static_cast<pylimer_tools::entities::VertexIdx>(current));
      for (const std::pair<size_t, size_t>& previous : scratch.queue) {
        if (std::ranges::find(neighbors,
                              static_cast<pylimer_tools::entities::VertexIdx>(
                                previous.first)) != neighbors.end()) {
          Eigen::Vector3d step = posOf(current) - posOf(previous.first);
          box.handlePBC(step);
          contourVector += step;
          current = previous.first;
          break;
        }
      }
    }
    return !pylimer_tools::topo::isSameLatticeImage(
      HInv, displacement - contourVector);
  };

  const double maxPairDistance =
    (upperCutoff > 0.0) ? upperCutoff : std::numeric_limits<double>::infinity();

  // Find the closest pair of usable internal beads on two strands, where s2 is
  // translated by the lattice vector `image2` relative to its unwrapped frame.
  // Distances to `refPt` (in the frame of s1), if any, only break ties.
  const auto findClosestBeadPairOnStrands =
    [&](const size_t s1,
        const size_t s2,
        const Eigen::Vector3d& image2,
        const Eigen::Vector3d* const refPt,
        const auto& isUsable,
        BfsScratch& bfsScratch) -> std::optional<BeadPair> {
    const ReducedStrand& st1 = strands[s1];
    const ReducedStrand& st2 = strands[s2];
    const size_t n1 = st1.internalVertices.size();
    const size_t n2 = st2.internalVertices.size();

    double maxStep = 0.0;
    for (size_t j = 1; j < n2; ++j) {
      maxStep = std::max(
        maxStep,
        (st2.unwrappedInternalCoords[j] - st2.unwrappedInternalCoords[j - 1])
          .norm());
    }

    std::optional<BeadPair> best;
    double bestScore = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < n1; ++i) {
      const size_t v1 = st1.internalVertices[i];
      if (!isUsable(v1)) {
        continue;
      }
      const Eigen::Vector3d& p1 = st1.unwrappedInternalCoords[i];
      const double refBias =
        (refPt != nullptr) ? 1e-4 * (p1 - *refPt).norm() : 0.0;
      const Eigen::Vector3d p1Shifted = p1 - image2;

      size_t j = 0;
      while (j < n2) {
        const size_t v2 = st2.internalVertices[j];
        const Eigen::Vector3d d = st2.unwrappedInternalCoords[j] - p1Shifted;
        const double dist = d.norm();
        const double score = dist + refBias;
        if (dist <= maxPairDistance && score < bestScore && v1 != v2 &&
            isUsable(v2) &&
            (s1 == s2 || checkVertexPairGraphSep(v1, v2, d, bfsScratch))) {
          bestScore = score;
          best = BeadPair{ v1, v2, dist };
        }
        // Consecutive beads are at most `maxStep` apart: skip those which
        // cannot be close enough yet
        const double excess =
          dist - std::min(maxPairDistance, bestScore - refBias);
        size_t stride = 1;
        if (excess > maxStep && maxStep > 0.0) {
          stride = static_cast<size_t>(
            std::min(excess / maxStep, static_cast<double>(n2)));
        }
        j += stride;
      }
    }
    return best;
  };

  // The pairs of cycles are independent: evaluate them in parallel, collect
  // the hooks per cycle, and merge them serially in cycle order afterwards,
  // such that the result is independent of the number of threads.
  struct HookEmit
  {
    PairKey key;
    HookCandidate hook;
    int absLk;
  };
  std::vector<std::vector<HookEmit>> hooksOfCycle(cycles.size());
  std::vector<size_t> unsignedIntersectionsOfCycle(cycles.size(), 0);
  std::vector<size_t> linkedPairsOfCycle(cycles.size(), 0);

  pylimer_tools::utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel if (cycles.size() >= 64)
#endif
  {
    std::vector<uint32_t> cycleSeen(cycles.size(), 0);
    uint32_t seenEpoch = 0;
    std::vector<size_t> candidateBs;
    BfsScratch bfsScratch;

#ifdef OPENMP_FOUND
#pragma omp for schedule(dynamic, 8)
#endif
    for (size_t a = 0; a < cycles.size(); ++a) {
      exceptionGuard.run([&]() {
        const ExtractedCycle& cycA = cycles[a];
        ++seenEpoch;
        if (seenEpoch == 0) {
          std::fill(cycleSeen.begin(), cycleSeen.end(), 0);
          seenEpoch = 1;
        }
        candidateBs.clear();
        cycleGrid.forEachInAABB(
          cycA.gridCenter, cycA.gridHalfExtents, 1e-2, [&](const size_t b) {
            if (b >= a && cycleSeen[b] != seenEpoch) {
              cycleSeen[b] = seenEpoch;
              candidateBs.push_back(b);
            }
          });

        for (const size_t b : candidateBs) {
          const ExtractedCycle& cycB = cycles[b];
          const double pad = std::max(cycA.shiftMag, cycB.shiftMag) + 1e-4;
          const pylimer_tools::topo::PeriodicShiftRange shiftRange =
            pylimer_tools::topo::computePeriodicShiftRange(cycA.aabbMin,
                                                           cycA.aabbMax,
                                                           cycB.aabbMin,
                                                           cycB.aabbMax,
                                                           HInv,
                                                           absHInv,
                                                           pad);

          for (long int nx = shiftRange.nxMin; nx <= shiftRange.nxMax; ++nx) {
            for (long int ny = shiftRange.nyMin; ny <= shiftRange.nyMax; ++ny) {
              for (long int nz = shiftRange.nzMin; nz <= shiftRange.nzMax;
                   ++nz) {
                if (a == b) {
                  if (nx < 0 || (nx == 0 && (ny < 0 || (ny == 0 && nz <= 0)))) {
                    continue;
                  }
                }
                const Eigen::Vector3d shift =
                  H * Eigen::Vector3d(static_cast<double>(nx),
                                      static_cast<double>(ny),
                                      static_cast<double>(nz));
                if (!pylimer_tools::topo::aabbOverlaps(cycA.aabbMin,
                                                       cycA.aabbMax,
                                                       cycB.aabbMin + shift,
                                                       cycB.aabbMax + shift,
                                                       pad)) {
                  continue;
                }

                const DiskRayEval eval =
                  evaluateDiskVsRay(cycA, cycB, shift, HInv);
                unsignedIntersectionsOfCycle[a] += eval.unsignedCount;

                if (eval.netLk == 0) {
                  continue;
                }
                linkedPairsOfCycle[a] += 1;

                const int absLk = std::abs(eval.netLk);
                for (const LoopHit& hit : eval.netHits) {
                  const size_t s1 = cycA.strandIds[hit.diskStrandIdx];
                  const size_t s2 = cycB.strandIds[hit.rayStrandIdx];

                  // The image of s2 relative to s1 in the frames of the
                  // strands, which, unlike the shift between the cycles,
                  // identifies a crossing irrespective of the pair of cycles
                  const Eigen::Vector3d& offset1 =
                    cycA.strandOffsets[hit.diskStrandIdx];
                  const Eigen::Vector3d image =
                    (HInv *
                     (cycB.strandOffsets[hit.rayStrandIdx] + shift - offset1))
                      .array()
                      .round();
                  const Eigen::Vector3d refPt = hit.hitPt - offset1;
                  const std::optional<BeadPair> beadPair =
                    findClosestBeadPairOnStrands(
                      s1,
                      s2,
                      H * image,
                      &refPt,
                      [](const size_t) { return true; },
                      bfsScratch);
                  if (!beadPair.has_value()) {
                    continue;
                  }

                  size_t v1 = beadPair->v1;
                  size_t v2 = beadPair->v2;
                  const long int ix = static_cast<long int>(image[0]);
                  const long int iy = static_cast<long int>(image[1]);
                  const long int iz = static_cast<long int>(image[2]);
                  PairKey key{ s1, s2, ix, iy, iz };
                  const PairKey reversedKey{ s2, s1, -ix, -iy, -iz };
                  if (reversedKey < key) {
                    std::swap(v1, v2);
                    key = reversedKey;
                  }

                  hooksOfCycle[a].push_back(HookEmit{
                    key,
                    HookCandidate{ v1, v2, beadPair->dist, eval.netLk },
                    absLk });
                }
              }
            }
          }
        }
      });
    }
  }
  exceptionGuard.rethrowIfException();

  for (size_t a = 0; a < cycles.size(); ++a) {
    result.nrOfUnsignedIntersections += unsignedIntersectionsOfCycle[a];
    result.nrOfLinkedCyclePairs += linkedPairsOfCycle[a];
    for (HookEmit& emit : hooksOfCycle[a]) {
      StrandPairGroup& grp = groupedHooks[emit.key];
      grp.maxAbsLk = std::max(grp.maxAbsLk, emit.absLk);
      grp.hooks.push_back(emit.hook);
    }
    std::vector<HookEmit>().swap(hooksOfCycle[a]);
  }
  BfsScratch emitBfsScratch;

  // Emit deduplicated entanglements enforcing unique atom pairing for MEHP
  struct RankedHook
  {
    double dist;
    PairKey key;
    HookCandidate hc;
  };
  std::vector<RankedHook> rankedHooks;
  for (std::pair<const PairKey, StrandPairGroup>& entry : groupedHooks) {
    const PairKey& key = entry.first;
    StrandPairGroup& grp = entry.second;
    std::sort(grp.hooks.begin(),
              grp.hooks.end(),
              [](const HookCandidate& a, const HookCandidate& b) {
                return a.dist < b.dist;
              });
    const size_t cap = static_cast<size_t>(std::max(1, grp.maxAbsLk));
    size_t kept = 0;
    std::vector<std::pair<size_t, size_t>> keptPairs;
    for (const HookCandidate& hc : grp.hooks) {
      if (kept >= cap) {
        break;
      }
      bool tooCloseToKept = false;
      for (const std::pair<size_t, size_t>& kp : keptPairs) {
        if (hc.v1 == kp.first || hc.v2 == kp.second) {
          tooCloseToKept = true;
          break;
        }
      }
      if (tooCloseToKept) {
        continue;
      }
      keptPairs.emplace_back(hc.v1, hc.v2);
      rankedHooks.push_back(RankedHook{ hc.dist, key, hc });
      kept += 1;
    }
  }

  std::sort(
    rankedHooks.begin(),
    rankedHooks.end(),
    [](const RankedHook& a, const RankedHook& b) { return a.dist < b.dist; });

  for (const RankedHook& rh : rankedHooks) {
    const size_t s1 = std::get<0>(rh.key);
    const size_t s2 = std::get<1>(rh.key);
    size_t v1 = rh.hc.v1;
    size_t v2 = rh.hc.v2;
    double finalDist = rh.dist;

    if (result.atomPairEntanglements.pairOfAtom[v1] != -1 ||
        result.atomPairEntanglements.pairOfAtom[v2] != -1) {
      // Find closest unpaired internal degree-2 beads on (s1, s2)
      const Eigen::Vector3d image(static_cast<double>(std::get<2>(rh.key)),
                                  static_cast<double>(std::get<3>(rh.key)),
                                  static_cast<double>(std::get<4>(rh.key)));
      const std::optional<BeadPair> alternative = findClosestBeadPairOnStrands(
        s1,
        s2,
        H * image,
        nullptr,
        [&result](const size_t v) {
          return result.atomPairEntanglements.pairOfAtom[v] == -1;
        },
        emitBfsScratch);
      if (!alternative.has_value()) {
        continue;
      }
      v1 = alternative->v1;
      v2 = alternative->v2;
      finalDist = alternative->dist;
    }

    const long int pairIdx =
      static_cast<long int>(result.atomPairEntanglements.pairsOfAtoms.size());
    result.atomPairEntanglements.pairOfAtom[v1] = pairIdx;
    result.atomPairEntanglements.pairOfAtom[v2] = pairIdx;
    result.atomPairEntanglements.pairsOfAtoms.emplace_back(
      static_cast<size_t>(universe.getAtomIdByIdx(
        static_cast<pylimer_tools::entities::VertexIdx>(v1))),
      static_cast<size_t>(universe.getAtomIdByIdx(
        static_cast<pylimer_tools::entities::VertexIdx>(v2))));
    result.strandIdx1.push_back(s1);
    result.strandIdx2.push_back(s2);
    result.linkingNumbers.push_back(rh.hc.lk);
    result.minPairDistances.push_back(finalDist);
  }

  return result;
}
}
