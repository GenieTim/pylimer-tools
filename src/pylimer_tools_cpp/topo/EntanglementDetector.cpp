#include "EntanglementDetector.h"

#include "../entities/EigenNeighbourList.h"
#include "../entities/Universe.h"
#include "../topo/ActiveNetwork.h"
#include "../topo/FanIntersection.h"
#include "../topo/TopologyCalc.h"
#include "../topo/TwoCorePeeling.h"
#include "../utils/FastRng.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/PeriodicGridUtils.h"
#include "../utils/RandomWalker.h"
#include "../utils/StringUtils.h"
#include "EntanglementDetectorInternal.h"
#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(_M_ARM64)
#include <intrin.h>
#endif
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <random>
#include <string>
#include <tuple>
#include <type_traits>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::topo::entanglement_detection {

using detail::runBoundedBfs;

namespace {

  void validateEntanglementParameters(const size_t totalAtoms,
                                      const size_t nrOfEntanglementsToSample,
                                      const size_t minimumNrOfEntanglements,
                                      const double upperCutoff,
                                      const double lowerCutoff)
  {
    INVALIDARG_EXP_IFN(minimumNrOfEntanglements < totalAtoms / 2 ||
                         (minimumNrOfEntanglements == 0 && totalAtoms == 0),
                       "Minimum number of slip-links must be less than the "
                       "possible number of slip-links to place.");
    INVALIDARG_EXP_IFN(nrOfEntanglementsToSample < totalAtoms / 2 ||
                         (nrOfEntanglementsToSample == 0 && totalAtoms == 0),
                       "Number of slip-links to place must be less than "
                       "the possible number of slip-links to place.");
    INVALIDARG_EXP_IFN(nrOfEntanglementsToSample >= minimumNrOfEntanglements,
                       "Maximum nr. should be larger than minimum, got " +
                         std::to_string(nrOfEntanglementsToSample) + " and " +
                         std::to_string(minimumNrOfEntanglements) + ".");
    INVALIDARG_EXP_IFN(upperCutoff > 0.0,
                       "Expected a cutoff > 0.0, got " +
                         std::to_string(upperCutoff) + ".");
    INVALIDARG_EXP_IFN(lowerCutoff >= 0.0,
                       "Expected lower cut-off >= 0.0, got " +
                         std::to_string(lowerCutoff) + ".");
    INVALIDARG_EXP_IFN(
      lowerCutoff < upperCutoff,
      "Expected lower cut-off to be smaller than upper cut-off, got " +
        std::to_string(lowerCutoff) + " >= " + std::to_string(upperCutoff) +
        ".");
  }

  void requireMinimumNrOfEntanglements(const size_t nrOfEntanglements,
                                       const size_t minimumNrOfEntanglements)
  {
    RUNTIME_EXP_IFN(nrOfEntanglements >= minimumNrOfEntanglements,
                    "Could only sample " + std::to_string(nrOfEntanglements) +
                      " entanglements, fewer than the minimum of " +
                      std::to_string(minimumNrOfEntanglements) +
                      ". Lower the minimum or relax the cutoffs.");
  }

  std::mt19937 initializeRng(const std::string& seed)
  {
    if (seed.empty()) {
      std::random_device rd{};
      return std::mt19937(rd());
    }
    std::seed_seq seedSeq(seed.begin(), seed.end());
    return std::mt19937(seedSeq);
  }

  struct StrandTopology
  {
    std::vector<int32_t> strandId;
    std::vector<uint32_t> posInStrand;
    std::vector<uint32_t> distToEnd;
    std::vector<uint32_t> strandLength;
    std::vector<uint8_t> strandIsRing;
  };

  /**
   * @brief Label every degree-2 bead with its strand ID, position along the
   * strand, and distance to the nearest non-degree-2 vertex in O(N_atoms).
   */
  StrandTopology buildStrandTopology(
    const pylimer_tools::entities::BondGraph& graph,
    const std::vector<int>& vertexDegrees)
  {
    const size_t nAtoms = vertexDegrees.size();
    StrandTopology topo;
    topo.strandId.assign(nAtoms, -1);
    topo.posInStrand.assign(nAtoms, 0);
    topo.distToEnd.assign(nAtoms, 0);

    // 1. Walk linear strands starting from non-degree-2 vertices
    for (size_t v = 0; v < nAtoms; ++v) {
      if (vertexDegrees[v] == 2) {
        continue;
      }
      const std::span<const pylimer_tools::entities::VertexIdx> neighbors =
        graph.neighbors(static_cast<pylimer_tools::entities::VertexIdx>(v));
      for (const pylimer_tools::entities::VertexIdx startNbIdx : neighbors) {
        const size_t startNb = static_cast<size_t>(startNbIdx);
        if (vertexDegrees[startNb] != 2 || topo.strandId[startNb] != -1) {
          continue;
        }
        const int32_t sid = static_cast<int32_t>(topo.strandLength.size());
        size_t prev = v;
        size_t curr = startNb;
        uint32_t pos = 0;
        while (vertexDegrees[curr] == 2 && topo.strandId[curr] == -1) {
          topo.strandId[curr] = sid;
          topo.posInStrand[curr] = pos++;
          const std::span<const pylimer_tools::entities::VertexIdx>
            deg2Neighbors = graph.neighbors(
              static_cast<pylimer_tools::entities::VertexIdx>(curr));
          if (deg2Neighbors.size() < 2) {
            break;
          }
          const size_t n0 = static_cast<size_t>(deg2Neighbors[0]);
          const size_t n1 = static_cast<size_t>(deg2Neighbors[1]);
          const size_t next = (n0 != prev) ? n0 : n1;
          prev = curr;
          curr = next;
        }
        topo.strandLength.push_back(pos);
        topo.strandIsRing.push_back(0);
      }
    }

    // 2. Walk isolated cyclic rings (components where all vertices have degree
    // 2)
    for (size_t v = 0; v < nAtoms; ++v) {
      if (vertexDegrees[v] != 2 || topo.strandId[v] != -1) {
        continue;
      }
      const int32_t sid = static_cast<int32_t>(topo.strandLength.size());
      size_t prev = v;
      size_t curr = v;
      uint32_t pos = 0;
      while (topo.strandId[curr] == -1) {
        topo.strandId[curr] = sid;
        topo.posInStrand[curr] = pos++;
        const std::span<const pylimer_tools::entities::VertexIdx>
          deg2Neighbors = graph.neighbors(
            static_cast<pylimer_tools::entities::VertexIdx>(curr));
        if (deg2Neighbors.size() < 2) {
          // 1-bead self-loop ring has degree == 2 but neighbors.size() == 1
          break;
        }
        const size_t n0 = static_cast<size_t>(deg2Neighbors[0]);
        const size_t n1 = static_cast<size_t>(deg2Neighbors[1]);
        const size_t next =
          (pos == 1) ? ((n0 != curr) ? n0 : n1) : ((n0 != prev) ? n0 : n1);
        prev = curr;
        curr = next;
      }
      topo.strandLength.push_back(pos);
      topo.strandIsRing.push_back(1);
    }

    // 3. Populate distToEnd for every degree-2 vertex
    constexpr uint32_t kRingDist = std::numeric_limits<uint32_t>::max() / 2;
    for (size_t v = 0; v < nAtoms; ++v) {
      const int32_t sid = topo.strandId[v];
      if (sid < 0) {
        continue;
      }
      if (topo.strandIsRing[static_cast<size_t>(sid)] != 0) {
        topo.distToEnd[v] = kRingDist;
      } else {
        const uint32_t pos = topo.posInStrand[v];
        const uint32_t len = topo.strandLength[static_cast<size_t>(sid)];
        topo.distToEnd[v] = std::min(pos + 1, len - pos);
      }
    }

    return topo;
  }

} // anonymous namespace

AtomPairEntanglements
randomlyFindEntanglements(const pylimer_tools::entities::Universe& universe,
                          const size_t nrOfEntanglementsToSample,
                          const double upperCutoff,
                          const double lowerCutoff,
                          const size_t minimumNrOfEntanglements,
                          const double sameStrandCutoff,
                          const std::string& seed,
                          const int crossLinkerType,
                          const bool ignoreCrosslinks,
                          const EntanglementFilteringMode filteringMode)
{
  validateEntanglementParameters(universe.getNrOfAtoms(),
                                 nrOfEntanglementsToSample,
                                 minimumNrOfEntanglements,
                                 upperCutoff,
                                 lowerCutoff);

  std::vector<std::pair<size_t, size_t>> pairsOfAtoms;
  pairsOfAtoms.reserve(nrOfEntanglementsToSample);
  std::vector<long int> pairOfAtom(universe.getNrOfAtoms(), -1);

  if (nrOfEntanglementsToSample == 0 || universe.getNrOfAtoms() < 2) {
    return AtomPairEntanglements(pairsOfAtoms, pairOfAtom);
  }

  std::mt19937 rng = initializeRng(seed);

  const pylimer_tools::entities::Box box = universe.getBox();
  const Eigen::VectorXd coordinates = universe.getVertexCoordinates();
  const pylimer_tools::entities::EigenNeighbourList neighbourList(
    coordinates, box, upperCutoff);
  std::vector<uint8_t> vertexIsEligible(universe.getNrOfAtoms(), 1);
  const std::vector<int> vertexTypes = universe.getPropertyValues<int>("type");
  const std::vector<int> vertexDegrees = universe.getVertexDegrees();

  const size_t cutoffCeil = sameStrandCutoff > 0.0
                              ? static_cast<size_t>(std::ceil(sameStrandCutoff))
                              : 0;
  StrandTopology strandTopo;
  std::vector<uint32_t> bfsVisited;
  uint32_t bfsEpoch = 0;
  std::vector<std::pair<size_t, size_t>> bfsQueue;
  if (cutoffCeil > 0) {
    strandTopo = buildStrandTopology(universe.graph(), vertexDegrees);
    bfsVisited.assign(universe.getNrOfAtoms(), 0);
  }

  std::vector<uint8_t> activeAtoms;
  if (filteringMode != EntanglementFilteringMode::NONE) {
    const std::vector<bool> activeAtomsBool =
      pylimer_tools::topo::identifyActiveAtoms(universe, crossLinkerType);
    activeAtoms.resize(activeAtomsBool.size());
    for (size_t i = 0; i < activeAtomsBool.size(); ++i) {
      activeAtoms[i] = activeAtomsBool[i] ? 1 : 0;
    }
  }

  std::vector<long int> vertexIdsToSample;
  vertexIdsToSample.reserve(universe.getNrOfAtoms());

  for (size_t i = 0; i < universe.getNrOfAtoms(); ++i) {
    if (vertexDegrees[i] != 2) {
      vertexIsEligible[i] = 0;
    }
    if (ignoreCrosslinks && vertexTypes[i] == crossLinkerType) {
      vertexIsEligible[i] = 0;
    }
    if (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT &&
        !activeAtoms.empty() && activeAtoms[i] == 0) {
      vertexIsEligible[i] = 0;
    }
    if (vertexIsEligible[i] != 0) {
      vertexIdsToSample.push_back(static_cast<long int>(i));
    }
  }

  size_t numLinksFoundInIteration = 1;
  Eigen::ArrayXi neighbourIndices = Eigen::ArrayXi::Zero(12);
  size_t numEntanglementsSampled = 0;
  // pruned upfront, only the recorded ones count, else all sampled ones
  const auto nrFound = [&]() -> size_t {
    return (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
             ? pairsOfAtoms.size()
             : numEntanglementsSampled;
  };

  do {
    numLinksFoundInIteration = 0;
    for (size_t sampleIdx = 0; sampleIdx < vertexIdsToSample.size();
         ++sampleIdx) {
      const size_t randSampleIdx = std::uniform_int_distribution<size_t>(
        sampleIdx, vertexIdsToSample.size() - 1)(rng);
      std::swap(vertexIdsToSample[sampleIdx], vertexIdsToSample[randSampleIdx]);
      const long int atomVertexIdx1 = vertexIdsToSample[sampleIdx];
      const size_t atomIdx1 = static_cast<size_t>(atomVertexIdx1);
      if (pairOfAtom[atomIdx1] != -1) {
        continue;
      }
      vertexIsEligible[atomIdx1] = 0;

      const Eigen::Index nNeighbours =
        static_cast<Eigen::Index>(neighbourList.getIndicesCloseToCoordinates(
          neighbourIndices,
          coordinates.segment<3>(3 * atomVertexIdx1),
          upperCutoff));
      long int atomVertexIdx2 = -1;
      bool hasBfsForSource = false;

      for (Eigen::Index idxInNeighbours = 0; idxInNeighbours < nNeighbours;
           ++idxInNeighbours) {
        const Eigen::Index randNeighbourIdx =
          std::uniform_int_distribution<Eigen::Index>(idxInNeighbours,
                                                      nNeighbours - 1)(rng);
        std::swap(neighbourIndices[idxInNeighbours],
                  neighbourIndices[randNeighbourIdx]);
        const long int candidateVertex = neighbourIndices[idxInNeighbours];
        const size_t candIdx = static_cast<size_t>(candidateVertex);
        if (vertexIsEligible[candIdx] == 0 || pairOfAtom[candIdx] != -1) {
          continue;
        }

        Eigen::Vector3d distance = coordinates.segment<3>(3 * candidateVertex) -
                                   coordinates.segment<3>(3 * atomVertexIdx1);
        box.handlePBC(distance);

        const double dist2 = distance.squaredNorm();
        if (dist2 < lowerCutoff * lowerCutoff ||
            dist2 > upperCutoff * upperCutoff) {
          continue;
        }

        bool pathValid = true;
        if (cutoffCeil > 0) {
          const size_t u = static_cast<size_t>(atomVertexIdx1);
          const size_t v = static_cast<size_t>(candidateVertex);
          const int32_t sidU = strandTopo.strandId[u];
          const int32_t sidV = strandTopo.strandId[v];
          if (sidU == sidV && sidU >= 0) {
            const uint32_t posU = strandTopo.posInStrand[u];
            const uint32_t posV = strandTopo.posInStrand[v];
            const uint32_t diff = (posU > posV) ? (posU - posV) : (posV - posU);
            if (strandTopo.strandIsRing[static_cast<size_t>(sidU)] != 0) {
              const uint32_t len =
                strandTopo.strandLength[static_cast<size_t>(sidU)];
              const uint32_t ringDist = std::min(diff, len - diff);
              pathValid = (ringDist >= cutoffCeil);
            } else if (diff < cutoffCeil) {
              pathValid = false;
            } else if (static_cast<uint64_t>(strandTopo.distToEnd[u]) +
                         static_cast<uint64_t>(strandTopo.distToEnd[v]) <
                       cutoffCeil) {
              if (!hasBfsForSource) {
                runBoundedBfs(universe.graph(),
                              u,
                              cutoffCeil - 1,
                              bfsVisited,
                              bfsEpoch,
                              bfsQueue);
                hasBfsForSource = true;
              }
              pathValid = (bfsVisited[v] != bfsEpoch);
            }
          } else if (static_cast<uint64_t>(strandTopo.distToEnd[u]) +
                       static_cast<uint64_t>(strandTopo.distToEnd[v]) <
                     cutoffCeil) {
            if (!hasBfsForSource) {
              runBoundedBfs(universe.graph(),
                            u,
                            cutoffCeil - 1,
                            bfsVisited,
                            bfsEpoch,
                            bfsQueue);
              hasBfsForSource = true;
            }
            pathValid = (bfsVisited[v] != bfsEpoch);
          }
        }
        if (pathValid) {
          atomVertexIdx2 = candidateVertex;
          break;
        }
      }

      if (atomVertexIdx2 < 0) {
        continue;
      }
      const size_t atomIdx2 = static_cast<size_t>(atomVertexIdx2);

      RUNTIME_EXP_IFN(pairOfAtom[atomIdx2] == -1,
                      "Expected not to be able to sample the same atom twice.");

      if (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT) {
        pairOfAtom[atomIdx2] = static_cast<long int>(pairsOfAtoms.size());
        pairOfAtom[atomIdx1] = static_cast<long int>(pairsOfAtoms.size());
        pairsOfAtoms.emplace_back(
          static_cast<size_t>(universe.getAtomIdByIdx(
            static_cast<pylimer_tools::entities::VertexIdx>(atomVertexIdx1))),
          static_cast<size_t>(universe.getAtomIdByIdx(
            static_cast<pylimer_tools::entities::VertexIdx>(atomVertexIdx2))));
      } else if (filteringMode == EntanglementFilteringMode::OMIT_INACTIVE) {
        if (activeAtoms.empty() ||
            (activeAtoms[atomIdx1] != 0 && activeAtoms[atomIdx2] != 0)) {
          pairOfAtom[atomIdx2] = static_cast<long int>(pairsOfAtoms.size());
          pairOfAtom[atomIdx1] = static_cast<long int>(pairsOfAtoms.size());
          pairsOfAtoms.emplace_back(
            static_cast<size_t>(universe.getAtomIdByIdx(
              static_cast<pylimer_tools::entities::VertexIdx>(atomVertexIdx1))),
            static_cast<size_t>(universe.getAtomIdByIdx(
              static_cast<pylimer_tools::entities::VertexIdx>(
                atomVertexIdx2))));
        } else {
          pairOfAtom[atomIdx2] = -2;
          pairOfAtom[atomIdx1] = -2;
        }
      } else { // NONE
        pairOfAtom[atomIdx2] = static_cast<long int>(pairsOfAtoms.size());
        pairOfAtom[atomIdx1] = static_cast<long int>(pairsOfAtoms.size());
        pairsOfAtoms.emplace_back(
          static_cast<size_t>(universe.getAtomIdByIdx(
            static_cast<pylimer_tools::entities::VertexIdx>(atomVertexIdx1))),
          static_cast<size_t>(universe.getAtomIdByIdx(
            static_cast<pylimer_tools::entities::VertexIdx>(atomVertexIdx2))));
      }

      vertexIsEligible[atomIdx2] = 0;
      numEntanglementsSampled += 1;
      numLinksFoundInIteration += 1;

      if (nrFound() >= nrOfEntanglementsToSample) {
        break;
      }
    }

    if (nrFound() >= nrOfEntanglementsToSample) {
      break;
    }
  } while (nrFound() < minimumNrOfEntanglements &&
           numLinksFoundInIteration > 0);

  requireMinimumNrOfEntanglements(nrFound(), minimumNrOfEntanglements);

  for (long int& i : pairOfAtom) {
    if (i == -2) {
      i = -1;
    }
  }

  AtomPairEntanglements result;
  result.pairsOfAtoms = std::move(pairsOfAtoms);
  result.pairOfAtom = std::move(pairOfAtom);
  return result;
}

AtomPairEntanglements
StrandPairEntanglements::toAtomPairEntanglements(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse)
  const
{
  const size_t nCrosslinks = crosslinkerUniverse.xlinkX.size();
  const size_t nStrands = crosslinkerUniverse.beadsInStrand.size();
  std::vector<size_t> firstBeadVertexIdx(nStrands, nCrosslinks);
  size_t currentVertexIdx = nCrosslinks;
  for (size_t s = 0; s < nStrands; ++s) {
    firstBeadVertexIdx[s] = currentVertexIdx;
    currentVertexIdx += static_cast<size_t>(
      std::max<int>(0, crosslinkerUniverse.beadsInStrand[s]));
  }
  const size_t totalAtoms = currentVertexIdx;

  AtomPairEntanglements result;
  result.pairsOfAtoms.reserve(this->size());
  result.pairOfAtom.assign(totalAtoms, -1);

  for (size_t e = 0; e < this->size(); ++e) {
    const size_t s1 = this->strandIdx1[e];
    const size_t s2 = this->strandIdx2[e];
    INVALIDARG_EXP_IFN(
      s1 < nStrands && s2 < nStrands,
      "Strand index out of bounds in toAtomPairEntanglements.");
    const size_t k1 = this->beadIdx1[e];
    const size_t k2 = this->beadIdx2[e];
    INVALIDARG_EXP_IFN(
      static_cast<int>(k1) < crosslinkerUniverse.beadsInStrand[s1] &&
        static_cast<int>(k2) < crosslinkerUniverse.beadsInStrand[s2],
      "Bead index out of bounds in toAtomPairEntanglements.");

    const size_t v1 = firstBeadVertexIdx[s1] + k1;
    const size_t v2 = firstBeadVertexIdx[s2] + k2;
    const size_t pairIdx = result.pairsOfAtoms.size();
    result.pairOfAtom[v1] = static_cast<long int>(pairIdx);
    result.pairOfAtom[v2] = static_cast<long int>(pairIdx);
    // Atom IDs in MCUniverseGenerator::getUniverse() are 1-based (vertexIdx +
    // 1)
    result.pairsOfAtoms.emplace_back(v1 + 1, v2 + 1);
  }

  return result;
}

TopologicalLeafPeelingResult
peelTopologicalLeavesDetailed(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse)
{
  const size_t nCrosslinks = crosslinkerUniverse.xlinkX.size();
  const size_t nStrands = crosslinkerUniverse.beadsInStrand.size();
  pylimer_tools::topo::MultigraphTwoCoreResult twoCore =
    pylimer_tools::topo::peelMultigraphTwoCore(
      nCrosslinks,
      nStrands,
      [&crosslinkerUniverse](const size_t s) -> std::pair<long int, long int> {
        return { crosslinkerUniverse.strandFrom[s],
                 crosslinkerUniverse.strandTo[s] };
      });
  TopologicalLeafPeelingResult result;
  result.strandIsIgnored = std::move(twoCore.edgeIsPeeled);
  result.crosslinkerIsIgnored = std::move(twoCore.nodeIsPeeled);
  return result;
}

std::vector<bool>
peelTopologicalLeaves(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse)
{
  return peelTopologicalLeavesDetailed(crosslinkerUniverse).strandIsIgnored;
}

namespace {

  /** The cross-link from which the beads of an attached strand are sampled. */
  Eigen::Vector3d strandAnchorPosition(
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
    const size_t strandIdx)
  {
    const size_t anchor = static_cast<size_t>(cu.strandFrom[strandIdx] >= 0
                                                ? cu.strandFrom[strandIdx]
                                                : cu.strandTo[strandIdx]);
    return { cu.xlinkX[anchor], cu.xlinkY[anchor], cu.xlinkZ[anchor] };
  }

  const double* sampleStrandBeadsInto(
    const pylimer_tools::entities::Box& box,
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
    const size_t strandIdx,
    const uint64_t strandSeed,
    const int nMcSteps,
    Eigen::VectorXd& scratch,
    const pylimer_tools::sim::ChainEquilibrationMode equilibrationMode)
  {
    const int nBeads = cu.beadsInStrand[strandIdx];
    if (nBeads <= 0) {
      return nullptr;
    }
    const double meanSqDist =
      cu.meanSquaredBeadDistanceInStrand.size() > strandIdx
        ? cu.meanSquaredBeadDistanceInStrand[strandIdx]
        : 1.0;
    const double beadDist = cu.beadDistanceInStrand.size() > strandIdx
                              ? cu.beadDistanceInStrand[strandIdx]
                              : std::min(1.0, std::sqrt(meanSqDist));

    pylimer_tools::utils::Xoshiro256StarStar strandRng(strandSeed);
    const long int from = cu.strandFrom[strandIdx];
    const long int to = cu.strandTo[strandIdx];

    if (equilibrationMode ==
        pylimer_tools::sim::ChainEquilibrationMode::EXACT_GAUSSIAN) {
      const bool isAnchored = from >= 0 || to >= 0;
      const bool isBridge = from >= 0 && to >= 0;
      Eigen::Vector3d rStart;
      if (isAnchored) {
        rStart = strandAnchorPosition(cu, strandIdx);
      } else {
        const double fx = strandRng.uniform01();
        const double fy = strandRng.uniform01();
        const double fz = strandRng.uniform01();
        rStart = box.fromFractional(Eigen::Vector3d(fx, fy, fz));
      }

      // the cross-links at the ends are part of the sampled chain
      const int firstBead = isAnchored ? 1 : 0;
      const int nPoints = nBeads + firstBead + (isBridge ? 1 : 0);
      const Eigen::Index needed = static_cast<Eigen::Index>(3 * nPoints);
      if (scratch.size() < needed) {
        scratch.resize(needed);
      }
      scratch.segment<3>(0) = rStart;
      if (isBridge) {
        const size_t toIdx = static_cast<size_t>(to);
        Eigen::Vector3d delta = Eigen::Vector3d(cu.xlinkX[toIdx],
                                                cu.xlinkY[toIdx],
                                                cu.xlinkZ[toIdx]) -
                                rStart;
        box.handlePBC(delta);
        scratch.segment<3>(needed - 3) = rStart + delta;
      }
      pylimer_tools::sim::sampleExactGaussianChain(scratch.data(),
                                                   static_cast<size_t>(nPoints),
                                                   meanSqDist,
                                                   strandRng,
                                                   true,
                                                   isBridge);
      return scratch.data() + 3 * firstBead;
    }

    if (from >= 0 && to >= 0) {
      const size_t fromIdx = static_cast<size_t>(from);
      const size_t toIdx = static_cast<size_t>(to);
      const Eigen::Vector3d rFrom(
        cu.xlinkX[fromIdx], cu.xlinkY[fromIdx], cu.xlinkZ[fromIdx]);
      const Eigen::Vector3d rTo(
        cu.xlinkX[toIdx], cu.xlinkY[toIdx], cu.xlinkZ[toIdx]);
      // the Monte Carlo moves also need the fixed ends
      const bool equilibrate = nMcSteps > 0;
      const int nPoints = equilibrate ? nBeads + 2 : nBeads;
      const Eigen::Index needed = static_cast<Eigen::Index>(3 * nPoints);
      if (scratch.size() < needed) {
        scratch.resize(needed);
      }
      pylimer_tools::utils::doRandomWalkChainFromToInto(scratch.data(),
                                                        box,
                                                        rFrom,
                                                        rTo,
                                                        nBeads,
                                                        beadDist,
                                                        meanSqDist,
                                                        strandRng,
                                                        equilibrate);
      if (!equilibrate) {
        return scratch.data();
      }
      pylimer_tools::sim::equilibrateChainWithMC(scratch.data(),
                                                 static_cast<size_t>(nPoints),
                                                 meanSqDist,
                                                 strandRng,
                                                 true,
                                                 true,
                                                 static_cast<size_t>(nMcSteps));
      return scratch.data() + 3;
    }

    const Eigen::Index needed = static_cast<Eigen::Index>(3 * nBeads);
    if (scratch.size() < needed) {
      scratch.resize(needed);
    }

    Eigen::Vector3d rFrom = Eigen::Vector3d::Zero();
    if (from >= 0 || to >= 0) {
      rFrom = strandAnchorPosition(cu, strandIdx);
    } else {
      const double fx = strandRng.uniform01();
      const double fy = strandRng.uniform01();
      const double fz = strandRng.uniform01();
      rFrom = box.fromFractional(Eigen::Vector3d(fx, fy, fz));
    }

    pylimer_tools::utils::doRandomWalkChainInto(
      scratch.data(), nBeads, beadDist, meanSqDist, strandRng);
    if (nMcSteps > 0) {
      pylimer_tools::sim::equilibrateChainWithMC(scratch.data(),
                                                 static_cast<size_t>(nBeads),
                                                 meanSqDist,
                                                 strandRng,
                                                 true,
                                                 false,
                                                 static_cast<size_t>(nMcSteps));
    }
    double* const data = scratch.data();
    for (int i = 0; i < nBeads; ++i) {
      data[3 * i + 0] += rFrom[0];
      data[3 * i + 1] += rFrom[1];
      data[3 * i + 2] += rFrom[2];
    }
    return data;
  }

  struct StrandMeta
  {
    uint32_t nInternalBeads = 0;
    uint32_t firstBeadOffset = 0;
    uint32_t nBonds = 1;
    bool isPrimaryLoop = false;
  };

  /**
   * @brief Dilated 3D spatial grid storing query bead indices in every cell
   *        within `upperCutoff` of each query position using 2-pass flat CSR
   *        storage and optional zero-PBC SoA float coordinates.
   */
  class DilatedQueryGrid
  {
  public:
    void build(const pylimer_tools::entities::Box& box,
               const double* const qx,
               const double* const qy,
               const double* const qz,
               double* const qxW,
               double* const qyW,
               double* const qzW,
               const size_t nQueries,
               const double upperCutoff)
    {
      const double safeCellSize = std::max(1e-3, upperCutoff);
      const size_t maxCells =
        std::min<size_t>(2000000, std::max<size_t>(4096, 16 * nQueries));
      const std::array<size_t, 3> nCells =
        pylimer_tools::utils::computePeriodicGridDims(
          box.getReducedPerpendicularThicknesses(), safeCellSize, maxCells);
      this->geom_ = pylimer_tools::utils::PeriodicGridGeometry(box, nCells);

      const double minL = std::min(
        { this->geom_.perpL[0], this->geom_.perpL[1], this->geom_.perpL[2] });
      this->noPbcFastPath_ =
        this->geom_.isOrthogonal && this->geom_.nCells[0] >= 3 &&
        this->geom_.nCells[1] >= 3 && this->geom_.nCells[2] >= 3 &&
        (2.0 * (upperCutoff + 1e-3) < minL);

      const double maxL = std::max({ this->geom_.perpL[0],
                                     this->geom_.perpL[1],
                                     this->geom_.perpL[2],
                                     1.0 });
      const float coordScaleF = static_cast<float>(maxL);
      const float filterMarginF = std::max(
        1e-3f, 8.0f * std::numeric_limits<float>::epsilon() * coordScaleF);
      this->filterCutoffSqF_ =
        (static_cast<float>(upperCutoff) + filterMarginF) *
        (static_cast<float>(upperCutoff) + filterMarginF);

      this->cellOffsets_.assign(this->geom_.totalCells + 1, 0);
      if (nQueries == 0) {
        this->entryQ_.clear();
        this->entryX_.clear();
        this->entryY_.clear();
        this->entryZ_.clear();
        return;
      }

      size_t totalEntries = 0;
      this->forEachOverlappedCell(qx,
                                  qy,
                                  qz,
                                  qxW,
                                  qyW,
                                  qzW,
                                  nQueries,
                                  upperCutoff,
                                  true,
                                  [&](const size_t cell,
                                      const size_t /*q*/,
                                      const float /*imgX*/,
                                      const float /*imgY*/,
                                      const float /*imgZ*/) {
                                    this->cellOffsets_[cell + 1] += 1;
                                    ++totalEntries;
                                  });

      std::partial_sum(this->cellOffsets_.begin(),
                       this->cellOffsets_.end(),
                       this->cellOffsets_.begin());
      this->cursor_.assign(
        this->cellOffsets_.begin(),
        this->cellOffsets_.begin() +
          static_cast<std::ptrdiff_t>(this->geom_.totalCells));
      this->entryQ_.resize(totalEntries);
      const size_t nCoordinates = this->noPbcFastPath_ ? totalEntries : 0;
      this->entryX_.resize(nCoordinates);
      this->entryY_.resize(nCoordinates);
      this->entryZ_.resize(nCoordinates);
      this->forEachOverlappedCell(qx,
                                  qy,
                                  qz,
                                  qxW,
                                  qyW,
                                  qzW,
                                  nQueries,
                                  upperCutoff,
                                  false,
                                  [&](const size_t cell,
                                      const size_t q,
                                      const float imgX,
                                      const float imgY,
                                      const float imgZ) {
                                    const uint32_t pos = this->cursor_[cell]++;
                                    this->entryQ_[pos] =
                                      static_cast<uint32_t>(q);
                                    if (this->noPbcFastPath_) {
                                      this->entryX_[pos] = imgX;
                                      this->entryY_[pos] = imgY;
                                      this->entryZ_[pos] = imgZ;
                                    }
                                  });
    }

    [[nodiscard]] bool hasNoPbcFastPath() const noexcept
    {
      return this->noPbcFastPath_;
    }

    [[nodiscard]] float filterCutoffSqF() const noexcept
    {
      return this->filterCutoffSqF_;
    }

    [[nodiscard]] const uint32_t* entryQ() const noexcept
    {
      return this->entryQ_.data();
    }

    [[nodiscard]] const float* entryX() const noexcept
    {
      return this->entryX_.data();
    }

    [[nodiscard]] const float* entryY() const noexcept
    {
      return this->entryY_.data();
    }

    [[nodiscard]] const float* entryZ() const noexcept
    {
      return this->entryZ_.data();
    }

    [[nodiscard]] const uint32_t* cellOffsets() const noexcept
    {
      return this->cellOffsets_.data();
    }

    [[nodiscard]] const pylimer_tools::utils::PeriodicGridGeometry& geometry()
      const noexcept
    {
      return this->geom_;
    }

    [[nodiscard]] std::pair<const uint32_t*, const uint32_t*> cellRange(
      const size_t c) const noexcept
    {
      const uint32_t* const base = this->entryQ_.data();
      return { base + this->cellOffsets_[c], base + this->cellOffsets_[c + 1] };
    }

  private:
    template<typename Callback>
    void forEachOverlappedCell(const double* const qx,
                               const double* const qy,
                               const double* const qz,
                               double* const qxW,
                               double* const qyW,
                               double* const qzW,
                               const size_t nQueries,
                               const double upperCutoff,
                               const bool writeWrapped,
                               Callback&& cb) const
    {
      const double pad = upperCutoff + 1e-9;
      const double padSq = pad * pad;
      const Eigen::Vector3d padExtents = Eigen::Vector3d::Constant(pad);
      const bool collapseFullAxis = !this->noPbcFastPath_;
      const bool isOrtho = this->geom_.isOrthogonal;

      for (size_t q = 0; q < nQueries; ++q) {
        Eigen::Vector3d rel = Eigen::Vector3d::Zero();
        if (isOrtho) {
          rel[0] =
            pylimer_tools::utils::wrapPeriodicCoord(qx[q],
                                                    this->geom_.origin[0],
                                                    this->geom_.perpL[0],
                                                    this->geom_.invL[0]);
          rel[1] =
            pylimer_tools::utils::wrapPeriodicCoord(qy[q],
                                                    this->geom_.origin[1],
                                                    this->geom_.perpL[1],
                                                    this->geom_.invL[1]);
          rel[2] =
            pylimer_tools::utils::wrapPeriodicCoord(qz[q],
                                                    this->geom_.origin[2],
                                                    this->geom_.perpL[2],
                                                    this->geom_.invL[2]);
          if (writeWrapped && qxW != nullptr) {
            qxW[q] = rel[0];
            qyW[q] = rel[1];
            qzW[q] = rel[2];
          }
        } else {
          const Eigen::Array3d frac =
            this->geom_.wrappedFractional(Eigen::Vector3d(qx[q], qy[q], qz[q]));
          rel = (frac * this->geom_.perpL).matrix();
        }

        const pylimer_tools::utils::AxisCellRange range =
          this->geom_.normalExtentCellRange(
            rel, padExtents, false, collapseFullAxis);

        for (long int iz = range.lo[2]; iz <= range.hi[2]; ++iz) {
          double dz = 0.0;
          if (isOrtho && !range.fullAxis[2]) {
            const double cLo =
              static_cast<double>(iz) * this->geom_.cellWidth[2];
            const double cHi =
              static_cast<double>(iz + 1) * this->geom_.cellWidth[2];
            if (rel[2] < cLo) {
              dz = cLo - rel[2];
            } else if (rel[2] > cHi) {
              dz = rel[2] - cHi;
            }
          }
          const double dz2 = dz * dz;
          if (isOrtho && dz2 > padSq) {
            continue;
          }
          const size_t wz =
            pylimer_tools::utils::wrapCellIndex(iz, this->geom_.nCells[2]);
          const long int wrapCyclesZ =
            (static_cast<long int>(wz) - iz) /
            static_cast<long int>(this->geom_.nCells[2]);
          const float imgZ = static_cast<float>(
            rel[2] + static_cast<double>(wrapCyclesZ) * this->geom_.perpL[2]);

          for (long int iy = range.lo[1]; iy <= range.hi[1]; ++iy) {
            double dy = 0.0;
            if (isOrtho && !range.fullAxis[1]) {
              const double cLo =
                static_cast<double>(iy) * this->geom_.cellWidth[1];
              const double cHi =
                static_cast<double>(iy + 1) * this->geom_.cellWidth[1];
              if (rel[1] < cLo) {
                dy = cLo - rel[1];
              } else if (rel[1] > cHi) {
                dy = rel[1] - cHi;
              }
            }
            const double dzy2 = dz2 + dy * dy;
            if (isOrtho && dzy2 > padSq) {
              continue;
            }
            const size_t wy =
              pylimer_tools::utils::wrapCellIndex(iy, this->geom_.nCells[1]);
            const long int wrapCyclesY =
              (static_cast<long int>(wy) - iy) /
              static_cast<long int>(this->geom_.nCells[1]);
            const float imgY = static_cast<float>(
              rel[1] + static_cast<double>(wrapCyclesY) * this->geom_.perpL[1]);

            for (long int ix = range.lo[0]; ix <= range.hi[0]; ++ix) {
              if (isOrtho) {
                double dx = 0.0;
                if (!range.fullAxis[0]) {
                  const double cLo =
                    static_cast<double>(ix) * this->geom_.cellWidth[0];
                  const double cHi =
                    static_cast<double>(ix + 1) * this->geom_.cellWidth[0];
                  if (rel[0] < cLo) {
                    dx = cLo - rel[0];
                  } else if (rel[0] > cHi) {
                    dx = rel[0] - cHi;
                  }
                }
                if (dzy2 + dx * dx > padSq) {
                  continue;
                }
              }
              const size_t wx =
                pylimer_tools::utils::wrapCellIndex(ix, this->geom_.nCells[0]);
              const long int wrapCyclesX =
                (static_cast<long int>(wx) - ix) /
                static_cast<long int>(this->geom_.nCells[0]);
              const float imgX =
                static_cast<float>(rel[0] + static_cast<double>(wrapCyclesX) *
                                              this->geom_.perpL[0]);
              const size_t cell = this->geom_.flatIndex(wx, wy, wz);
              cb(cell, q, imgX, imgY, imgZ);
            }
          }
        }
      }
    }

    pylimer_tools::utils::PeriodicGridGeometry geom_{};
    bool noPbcFastPath_ = false;
    float filterCutoffSqF_ = 0.0f;
    std::vector<uint32_t> cellOffsets_;
    std::vector<uint32_t> entryQ_;
    std::vector<float> entryX_;
    std::vector<float> entryY_;
    std::vector<float> entryZ_;
    std::vector<uint32_t> cursor_;
  };

  constexpr size_t kTopK = 4;
  constexpr size_t kNumStripeLocks = 4096;

  struct QueryHotState
  {
    uint64_t hashSeed = 0;
    std::atomic<uint64_t> fastRejectPrio{
      std::numeric_limits<uint64_t>::max()
    };
  };

  struct TopKCandidate
  {
    uint64_t prio = 0;
    uint32_t strandIdx = 0;
    uint32_t beadIdx = 0;
    double dx = 0.0;
    double dy = 0.0;
    double dz = 0.0;

    bool operator<(const TopKCandidate& other) const noexcept
    {
      if (this->prio != other.prio) {
        return this->prio < other.prio;
      }
      if (this->strandIdx != other.strandIdx) {
        return this->strandIdx < other.strandIdx;
      }
      return this->beadIdx < other.beadIdx;
    }
  };

  struct alignas(128) PaddedSpinLock
  {
    std::atomic_flag flag{};

    void lock() noexcept
    {
      while (this->flag.test_and_set(std::memory_order_acquire)) {
        while (this->flag.test(std::memory_order_relaxed)) {
#if defined(__x86_64__) || defined(_M_X64)
          _mm_pause();
#elif defined(_M_ARM64)
          __yield();
#elif defined(__aarch64__)
          __asm__ volatile("yield");
#endif
        }
      }
    }

    void unlock() noexcept { this->flag.clear(std::memory_order_release); }
  };

  template<bool UseLocks>
  inline void considerCandidate(const size_t q,
                                const uint64_t prio,
                                const uint32_t strandIdx,
                                const uint32_t beadIdx,
                                const double dx,
                                const double dy,
                                const double dz,
                                TopKCandidate* const topK,
                                uint8_t* const topKCount,
                                QueryHotState* const qHot,
                                uint8_t* const hasOverflow,
                                PaddedSpinLock* const stripeLocks) noexcept
  {
    if (prio > qHot[q].fastRejectPrio.load(std::memory_order_relaxed)) {
      return;
    }

    const TopKCandidate cand{ prio, strandIdx, beadIdx, dx, dy, dz };
    if constexpr (UseLocks) {
      stripeLocks[q & (kNumStripeLocks - 1)].lock();
    }
    TopKCandidate* const slot = topK + q * kTopK;
    uint8_t cnt = topKCount[q];
    if (cnt < kTopK) {
      slot[cnt] = cand;
      cnt += 1;
      topKCount[q] = cnt;
      if (cnt == kTopK) {
        std::sort(slot, slot + kTopK);
      }
    } else {
      hasOverflow[q] = 1;
      if (cand < slot[kTopK - 1]) {
        size_t pos = kTopK - 1;
        while (pos > 0 && cand < slot[pos - 1]) {
          slot[pos] = slot[pos - 1];
          --pos;
        }
        slot[pos] = cand;
      }
      qHot[q].fastRejectPrio.store(slot[kTopK - 1].prio,
                                   std::memory_order_relaxed);
    }
    if constexpr (UseLocks) {
      stripeLocks[q & (kNumStripeLocks - 1)].unlock();
    }
  }

} // anonymous namespace

Eigen::VectorXd
sampleStrandBeadsOnDemand(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
  const size_t strandIdx,
  const uint64_t strandSeed,
  const int nMcSteps,
  const pylimer_tools::sim::ChainEquilibrationMode equilibrationMode)
{
  const int nBeads = cu.beadsInStrand[strandIdx];
  if (nBeads <= 0) {
    return Eigen::VectorXd(0);
  }
  Eigen::VectorXd scratch;
  const double* const ptr = sampleStrandBeadsInto(
    box, cu, strandIdx, strandSeed, nMcSteps, scratch, equilibrationMode);
  if (ptr == nullptr) {
    return Eigen::VectorXd(0);
  }
  const Eigen::Index needed = static_cast<Eigen::Index>(3 * nBeads);
  if (ptr == scratch.data() && scratch.size() == needed) {
    return scratch;
  }
  return Eigen::Map<const Eigen::VectorXd>(ptr, needed);
}

StrandPairEntanglements
randomlyFindEntanglementsOnDemand(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse,
  const size_t nrOfEntanglementsToSample,
  const double upperCutoff,
  const double lowerCutoff,
  const size_t minimumNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const EntanglementFilteringMode filteringMode,
  const int nMcSteps,
  const pylimer_tools::sim::ChainEquilibrationMode equilibrationMode)
{
  const size_t nCrosslinks = crosslinkerUniverse.xlinkX.size();
  const size_t nStrands = crosslinkerUniverse.beadsInStrand.size();
  INVALIDARG_EXP_IFN(crosslinkerUniverse.xlinkY.size() == nCrosslinks &&
                       crosslinkerUniverse.xlinkZ.size() == nCrosslinks,
                     "Crosslinker coordinate vectors xlinkX, xlinkY, xlinkZ "
                     "must have matching sizes.");
  INVALIDARG_EXP_IFN(crosslinkerUniverse.strandFrom.size() == nStrands &&
                       crosslinkerUniverse.strandTo.size() == nStrands,
                     "Strand connectivity vectors strandFrom, strandTo, "
                     "beadsInStrand must have matching sizes.");
  INVALIDARG_EXP_IFN(
    crosslinkerUniverse.meanSquaredBeadDistanceInStrand.empty() ||
      crosslinkerUniverse.meanSquaredBeadDistanceInStrand.size() == nStrands,
    "meanSquaredBeadDistanceInStrand must be empty or match the number of "
    "strands.");

  size_t totalAtoms = nCrosslinks;
  for (size_t s = 0; s < nStrands; ++s) {
    totalAtoms += static_cast<size_t>(
      std::max<int>(0, crosslinkerUniverse.beadsInStrand[s]));
  }

  validateEntanglementParameters(totalAtoms,
                                 nrOfEntanglementsToSample,
                                 minimumNrOfEntanglements,
                                 upperCutoff,
                                 lowerCutoff);

  StrandPairEntanglements result;
  if (nrOfEntanglementsToSample == 0 || nStrands == 0) {
    requireMinimumNrOfEntanglements(0, minimumNrOfEntanglements);
    return result;
  }

  std::vector<bool> strandIsIgnored(nStrands, false);
  if (filteringMode != EntanglementFilteringMode::NONE) {
    strandIsIgnored = peelTopologicalLeaves(crosslinkerUniverse);
  }

  std::mt19937 masterRng = initializeRng(seed);

  std::vector<uint64_t> strandSeeds(nStrands);
  if (crosslinkerUniverse.strandSeeds.size() == nStrands) {
    strandSeeds = crosslinkerUniverse.strandSeeds;
  } else {
    std::uniform_int_distribution<uint64_t> seedDist(
      0, std::numeric_limits<uint64_t>::max());
    for (size_t s = 0; s < nStrands; ++s) {
      strandSeeds[s] = seedDist(masterRng);
    }
  }

  std::vector<StrandMeta> strandMeta(nStrands);
  std::vector<size_t> strandInternalOffset(nStrands + 1, 0);
  std::vector<size_t> activeStrands;
  activeStrands.reserve(nStrands);

  for (size_t s = 0; s < nStrands; ++s) {
    const int nBeads = crosslinkerUniverse.beadsInStrand[s];
    const long int from = crosslinkerUniverse.strandFrom[s];
    const long int to = crosslinkerUniverse.strandTo[s];

    int nInternalBeads = 0;
    int firstBeadOffset = 0;
    int nBonds = 1;
    if (from >= 0 && to >= 0) {
      nInternalBeads = std::max(0, nBeads);
      firstBeadOffset = 0;
      nBonds = std::max(1, nBeads + 1);
    } else if (from >= 0 || to >= 0) {
      // Last bead is the degree-1 dangling chain end
      nInternalBeads = std::max(0, nBeads - 1);
      firstBeadOffset = 0;
      nBonds = std::max(1, nBeads);
    } else {
      // First and last beads are the degree-1 free chain ends
      nInternalBeads = std::max(0, nBeads - 2);
      firstBeadOffset = 1;
      nBonds = std::max(1, nBeads - 1);
    }

    strandMeta[s].nInternalBeads = static_cast<uint32_t>(nInternalBeads);
    strandMeta[s].firstBeadOffset = static_cast<uint32_t>(firstBeadOffset);
    strandMeta[s].nBonds = static_cast<uint32_t>(nBonds);
    strandMeta[s].isPrimaryLoop = (from >= 0 && from == to);

    const bool ignoreInOffset =
      (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT &&
       strandIsIgnored[s]) ||
      nInternalBeads <= 0;
    strandInternalOffset[s + 1] =
      strandInternalOffset[s] +
      (ignoreInOffset ? 0 : static_cast<size_t>(nInternalBeads));

    if (!ignoreInOffset) {
      activeStrands.push_back(s);
    }
  }

  const size_t totalInternalBeads = strandInternalOffset[nStrands];
  if (totalInternalBeads < 2) {
    requireMinimumNrOfEntanglements(0, minimumNrOfEntanglements);
    return result;
  }

  std::uniform_int_distribution<uint64_t> batchSeedDist(
    0, std::numeric_limits<uint64_t>::max());
  pylimer_tools::utils::Xoshiro256StarStar batchRng(batchSeedDist(masterRng));

  std::vector<bool> beadUnavailable(totalInternalBeads, false);
  size_t totalUnavailable = 0;

  std::vector<Eigen::Vector3d> sampledPos1;
  std::vector<Eigen::Vector3d> sampledPos2;
  std::vector<Eigen::Vector3d> sampledMidpoints;
  std::vector<Eigen::Vector3d> sampledContourVectors1;
  std::vector<Eigen::Vector3d> sampledContourVectors2;
  result.strandIdx1.reserve(nrOfEntanglementsToSample);
  result.strandIdx2.reserve(nrOfEntanglementsToSample);
  result.alpha1.reserve(nrOfEntanglementsToSample);
  result.alpha2.reserve(nrOfEntanglementsToSample);
  result.beadIdx1.reserve(nrOfEntanglementsToSample);
  result.beadIdx2.reserve(nrOfEntanglementsToSample);
  sampledPos1.reserve(nrOfEntanglementsToSample);
  sampledPos2.reserve(nrOfEntanglementsToSample);
  sampledMidpoints.reserve(nrOfEntanglementsToSample);
  sampledContourVectors1.reserve(nrOfEntanglementsToSample);
  sampledContourVectors2.reserve(nrOfEntanglementsToSample);

  // free strands start anywhere
  const auto strandStart =
    [&crosslinkerUniverse](const size_t s) -> Eigen::Vector3d {
    const bool isFree = crosslinkerUniverse.strandFrom[s] < 0 &&
                        crosslinkerUniverse.strandTo[s] < 0;
    return isFree ? Eigen::Vector3d::Zero()
                  : strandAnchorPosition(crosslinkerUniverse, s);
  };

  size_t numEntanglementsSampled = 0;
  // pruned upfront, only the recorded ones count, else all sampled ones
  const auto nrFound = [&]() -> size_t {
    return (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
             ? result.size()
             : numEntanglementsSampled;
  };

  static constexpr size_t kMaxBatchSize = 200000;
  static constexpr size_t kEmptySlot = std::numeric_limits<size_t>::max();
  size_t prevBatchSize = 0;
  size_t prevLinksFound = 0;

  std::vector<size_t> batchGlobals;
  std::vector<size_t> hashTable;
  std::vector<size_t> unsetScratch;
  std::vector<std::pair<size_t, uint32_t>> sortedQueries;
  std::vector<size_t> queryGlobalIdx;
  std::vector<uint32_t> queryStrandIdx;
  std::vector<uint32_t> queryBeadIdx;
  std::vector<double> qx;
  std::vector<double> qy;
  std::vector<double> qz;
  std::vector<double> qxW;
  std::vector<double> qyW;
  std::vector<double> qzW;

  struct QueryStrandGroup
  {
    size_t strandIdx = 0;
    uint32_t startInSorted = 0;
    uint32_t count = 0;
  };
  std::vector<QueryStrandGroup> uniqueQueryStrands;

  DilatedQueryGrid queryGrid;

  std::vector<TopKCandidate> topK;
  std::vector<uint8_t> topKCount;
  std::unique_ptr<QueryHotState[]> qHot;
  std::vector<uint8_t> hasOverflow;
  size_t reservoirCapacity = 0;
  std::vector<PaddedSpinLock> stripeLocks(kNumStripeLocks);

  const double upperCutoffSq = upperCutoff * upperCutoff;
  const double lowerCutoffSq = lowerCutoff * lowerCutoff;
  const bool boxIsOrthogonal = box.isOrthogonal();
  const Eigen::Vector3d origin = box.getOrigin();
  const double ox = origin[0];
  const double oy = origin[1];
  const double oz = origin[2];
  const double lx = box.getLx();
  const double ly = box.getLy();
  const double lz = box.getLz();
  const double halfLx = 0.5 * lx;
  const double halfLy = 0.5 * ly;
  const double halfLz = 0.5 * lz;
  const double invLx = 1.0 / lx;
  const double invLy = 1.0 / ly;
  const double invLz = 1.0 / lz;

  while (nrFound() < nrOfEntanglementsToSample) {
    const size_t totalRemaining = totalInternalBeads - totalUnavailable;
    if (totalRemaining < 2) {
      break;
    }

    const size_t remainingNeeded = nrOfEntanglementsToSample - nrFound();
    const size_t maxAllowed = std::min(totalRemaining, kMaxBatchSize);
    size_t batchSize = 0;
    if (prevBatchSize == 0) {
      const double collisionFactor =
        std::min(0.35,
                 2.0 * static_cast<double>(remainingNeeded) /
                   static_cast<double>(totalRemaining));
      const double oversample = 1.0 + std::max(0.08, collisionFactor);
      batchSize =
        std::max<size_t>(remainingNeeded + 16,
                         static_cast<size_t>(std::ceil(
                           oversample * static_cast<double>(remainingNeeded))));
    } else if (prevLinksFound == 0) {
      batchSize = std::max<size_t>(remainingNeeded * 4, prevBatchSize * 4);
    } else {
      const double hitRate = static_cast<double>(prevLinksFound) /
                             static_cast<double>(prevBatchSize);
      const double est =
        (1.35 * static_cast<double>(remainingNeeded)) / std::max(1e-4, hitRate);
      batchSize = static_cast<size_t>(std::ceil(est));
    }
    batchSize = std::clamp<size_t>(batchSize, 1, maxAllowed);

    // Step 1: Draw batchSize distinct unpaired g1 indices
    batchGlobals.clear();
    batchGlobals.reserve(batchSize);
    if (totalRemaining > totalInternalBeads / 4 &&
        batchSize <= totalRemaining / 2) {
      const size_t tableSize =
        std::bit_ceil(std::max<size_t>(16, 4 * batchSize));
      const size_t tableMask = tableSize - 1;
      hashTable.assign(tableSize, kEmptySlot);
      while (batchGlobals.size() < batchSize) {
        const size_t g =
          static_cast<size_t>(batchRng.uniformBounded(totalInternalBeads));
        if (beadUnavailable[g]) {
          continue;
        }
        size_t pos = static_cast<size_t>(pylimer_tools::utils::splitMix64Hash(
                       static_cast<uint64_t>(g))) &
                     tableMask;
        bool duplicate = false;
        while (hashTable[pos] != kEmptySlot) {
          if (hashTable[pos] == g) {
            duplicate = true;
            break;
          }
          pos = (pos + 1) & tableMask;
        }
        if (duplicate) {
          continue;
        }
        hashTable[pos] = g;
        batchGlobals.push_back(g);
      }
    } else {
      unsetScratch.clear();
      for (size_t g = 0; g < totalInternalBeads; ++g) {
        if (!beadUnavailable[g]) {
          unsetScratch.push_back(g);
        }
      }
      for (size_t i = 0; i < batchSize; ++i) {
        const size_t j =
          i +
          static_cast<size_t>(batchRng.uniformBounded(unsetScratch.size() - i));
        std::swap(unsetScratch[i], unsetScratch[j]);
        batchGlobals.push_back(unsetScratch[i]);
      }
    }

    // Prepare bottom-K reservoir table and QueryHotState
    if (batchSize > reservoirCapacity) {
      topK.resize(batchSize * kTopK);
      topKCount.resize(batchSize);
      qHot = std::make_unique<QueryHotState[]>(batchSize);
      hasOverflow.resize(batchSize);
      reservoirCapacity = batchSize;
    }
    std::fill(topKCount.begin(),
              topKCount.begin() + static_cast<std::ptrdiff_t>(batchSize),
              uint8_t{ 0 });
    std::fill(hasOverflow.begin(),
              hasOverflow.begin() + static_cast<std::ptrdiff_t>(batchSize),
              uint8_t{ 0 });

    // Step 2: Map g1 -> (s1, m1), group by s1, generate query coordinates
    sortedQueries.resize(batchSize);
    queryGlobalIdx.resize(batchSize);
    queryStrandIdx.resize(batchSize);
    queryBeadIdx.resize(batchSize);
    qx.resize(batchSize);
    qy.resize(batchSize);
    qz.resize(batchSize);
    if (boxIsOrthogonal) {
      qxW.resize(batchSize);
      qyW.resize(batchSize);
      qzW.resize(batchSize);
    }

    for (size_t q = 0; q < batchSize; ++q) {
      const size_t g1 = batchGlobals[q];
      queryGlobalIdx[q] = g1;
      qHot[q].hashSeed = batchRng.next();
      qHot[q].fastRejectPrio.store(std::numeric_limits<uint64_t>::max(),
                                   std::memory_order_relaxed);
      sortedQueries[q] = { g1, static_cast<uint32_t>(q) };
    }

    std::sort(
      sortedQueries.begin(),
      sortedQueries.end(),
      [](const std::pair<size_t, uint32_t>& a,
         const std::pair<size_t, uint32_t>& b) { return a.first < b.first; });

    uniqueQueryStrands.clear();
    std::vector<size_t>::const_iterator offIt = strandInternalOffset.cbegin();
    size_t currentStrand = std::numeric_limits<size_t>::max();
    for (size_t idx = 0; idx < batchSize; ++idx) {
      const size_t g1 = sortedQueries[idx].first;
      const uint32_t q = sortedQueries[idx].second;
      if (offIt + 1 == strandInternalOffset.cend() || g1 >= *(offIt + 1)) {
        offIt = std::upper_bound(offIt, strandInternalOffset.cend(), g1) - 1;
      }
      const size_t s1 = static_cast<size_t>(
        std::distance(strandInternalOffset.cbegin(), offIt));
      const size_t m1 = g1 - *offIt;
      queryStrandIdx[q] = static_cast<uint32_t>(s1);
      queryBeadIdx[q] = static_cast<uint32_t>(m1);

      if (s1 != currentStrand) {
        uniqueQueryStrands.push_back(
          QueryStrandGroup{ s1, static_cast<uint32_t>(idx), 1 });
        currentStrand = s1;
      } else {
        uniqueQueryStrands.back().count += 1;
      }
    }

    pylimer_tools::utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel if (uniqueQueryStrands.size() >= 64)
#endif
    {
      Eigen::VectorXd scratch;
#ifdef OPENMP_FOUND
#pragma omp for schedule(dynamic, 32)
#endif
      for (size_t gIdx = 0; gIdx < uniqueQueryStrands.size(); ++gIdx) {
        exceptionGuard.run([&]() {
          const QueryStrandGroup& grp = uniqueQueryStrands[gIdx];
          const size_t s1 = grp.strandIdx;
          const double* const coords =
            sampleStrandBeadsInto(box,
                                  crosslinkerUniverse,
                                  s1,
                                  strandSeeds[s1],
                                  nMcSteps,
                                  scratch,
                                  equilibrationMode);
          const size_t firstOff =
            static_cast<size_t>(strandMeta[s1].firstBeadOffset);
          for (uint32_t i = 0; i < grp.count; ++i) {
            const uint32_t q = sortedQueries[grp.startInSorted + i].second;
            const size_t k1 = firstOff + static_cast<size_t>(queryBeadIdx[q]);
            qx[q] = coords[3 * k1 + 0];
            qy[q] = coords[3 * k1 + 1];
            qz[q] = coords[3 * k1 + 2];
          }
        });
      }
    }
    exceptionGuard.rethrowIfException();

    // Step 3: Build dilated query grid
    queryGrid.build(box,
                    qx.data(),
                    qy.data(),
                    qz.data(),
                    boxIsOrthogonal ? qxW.data() : nullptr,
                    boxIsOrthogonal ? qyW.data() : nullptr,
                    boxIsOrthogonal ? qzW.data() : nullptr,
                    batchSize,
                    upperCutoff);

    // Step 4: Parallel single-pass scan over all active strands
    TopKCandidate* const topKPtr = topK.data();
    uint8_t* const topKCountPtr = topKCount.data();
    QueryHotState* const qHotPtr = qHot.get();
    uint8_t* const hasOverflowPtr = hasOverflow.data();
    PaddedSpinLock* const locksPtr = stripeLocks.data();
    const size_t nActiveStrands = activeStrands.size();
    const bool useNoPbcFastPath = queryGrid.hasNoPbcFastPath();
    const float filterCutoffSqF = queryGrid.filterCutoffSqF();
    const uint32_t* const eq = queryGrid.entryQ();
    const float* const ex = queryGrid.entryX();
    const float* const ey = queryGrid.entryY();
    const float* const ez = queryGrid.entryZ();
    const uint32_t* const cellOffsets = queryGrid.cellOffsets();
    const double* const qxWPtr = qxW.data();
    const double* const qyWPtr = qyW.data();
    const double* const qzWPtr = qzW.data();

    const auto scanStrand = [&](const auto useLocksTag,
                                const size_t s2,
                                Eigen::VectorXd& scratch) -> void {
      constexpr bool UseLocks = decltype(useLocksTag)::value;
      const StrandMeta& meta = strandMeta[s2];
      const size_t nInternalBeads2 = static_cast<size_t>(meta.nInternalBeads);
      const size_t baseOffset2 = strandInternalOffset[s2];

      bool anyUnpaired = false;
      for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
        if (!beadUnavailable[baseOffset2 + m2]) {
          anyUnpaired = true;
          break;
        }
      }
      if (!anyUnpaired) {
        return;
      }

      const double* const coords2 = sampleStrandBeadsInto(box,
                                                          crosslinkerUniverse,
                                                          s2,
                                                          strandSeeds[s2],
                                                          nMcSteps,
                                                          scratch,
                                                          equilibrationMode);
      const size_t firstOffset2 = static_cast<size_t>(meta.firstBeadOffset);

      const uint64_t strandKey =
        static_cast<uint64_t>(s2) * 0x9e3779b97f4a7c15ULL;
      const auto computePriority = [&](const uint32_t q,
                                       const size_t m2) -> uint64_t {
        return pylimer_tools::utils::splitMix64Hash(
                 qHotPtr[q].hashSeed ^
                 (strandKey + static_cast<uint64_t>(m2))) >>
               1;
      };
      // everything which decides about a pair, except for its distance
      const auto isEligiblePair = [&](const uint32_t q,
                                      const uint64_t prio,
                                      const size_t m2,
                                      const size_t g2) -> bool {
        if (prio > qHotPtr[q].fastRejectPrio.load(std::memory_order_relaxed) ||
            g2 == queryGlobalIdx[q]) {
          return false;
        }
        if (s2 != static_cast<size_t>(queryStrandIdx[q]) ||
            sameStrandCutoff <= 0.0) {
          return true;
        }
        double bondDist = std::abs(static_cast<double>(queryBeadIdx[q]) -
                                   static_cast<double>(m2));
        if (meta.isPrimaryLoop) {
          bondDist =
            std::min(bondDist, static_cast<double>(meta.nBonds) - bondDist);
        }
        return bondDist >= sameStrandCutoff;
      };
      const auto consider = [&](const uint32_t q,
                                const uint64_t prio,
                                const size_t m2,
                                const double rx,
                                const double ry,
                                const double rz) -> void {
        considerCandidate<UseLocks>(q,
                                    prio,
                                    static_cast<uint32_t>(s2),
                                    static_cast<uint32_t>(m2),
                                    rx - qx[q],
                                    ry - qy[q],
                                    rz - qz[q],
                                    topKPtr,
                                    topKCountPtr,
                                    qHotPtr,
                                    hasOverflowPtr,
                                    locksPtr);
      };

      if (useNoPbcFastPath) {
        for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
          const size_t g2 = baseOffset2 + m2;
          if (beadUnavailable[g2]) {
            continue;
          }
          const size_t k2 = firstOffset2 + m2;
          const double rx = coords2[3 * k2 + 0];
          const double ry = coords2[3 * k2 + 1];
          const double rz = coords2[3 * k2 + 2];

          double r2Wx = rx - ox;
          r2Wx -= lx * std::floor(r2Wx * invLx);
          if (r2Wx >= lx || r2Wx < 0.0) {
            r2Wx = 0.0;
          }
          double r2Wy = ry - oy;
          r2Wy -= ly * std::floor(r2Wy * invLy);
          if (r2Wy >= ly || r2Wy < 0.0) {
            r2Wy = 0.0;
          }
          double r2Wz = rz - oz;
          r2Wz -= lz * std::floor(r2Wz * invLz);
          if (r2Wz >= lz || r2Wz < 0.0) {
            r2Wz = 0.0;
          }

          const size_t cell =
            queryGrid.geometry().cellIndexFromWrappedOrthogonal(
              r2Wx, r2Wy, r2Wz);
          const float r2Wxf = static_cast<float>(r2Wx);
          const float r2Wyf = static_cast<float>(r2Wy);
          const float r2Wzf = static_cast<float>(r2Wz);

          const uint32_t start = cellOffsets[cell];
          const uint32_t end = cellOffsets[cell + 1];
          for (uint32_t idx = start; idx < end; ++idx) {
            const float fdx = r2Wxf - ex[idx];
            const float fdy = r2Wyf - ey[idx];
            const float fdz = r2Wzf - ez[idx];
            if (fdx * fdx + fdy * fdy + fdz * fdz > filterCutoffSqF) {
              continue;
            }
            const uint32_t q = eq[idx];
            const uint64_t prio = computePriority(q, m2);
            if (!isEligiblePair(q, prio, m2, g2)) {
              continue;
            }

            double dx = r2Wx - qxWPtr[q];
            if (dx > halfLx) {
              dx -= lx;
            } else if (dx < -halfLx) {
              dx += lx;
            }
            const double dx2 = dx * dx;
            if (dx2 > upperCutoffSq) {
              continue;
            }
            double dy = r2Wy - qyWPtr[q];
            if (dy > halfLy) {
              dy -= ly;
            } else if (dy < -halfLy) {
              dy += ly;
            }
            const double dxy2 = dx2 + dy * dy;
            if (dxy2 > upperCutoffSq) {
              continue;
            }
            double dz = r2Wz - qzWPtr[q];
            if (dz > halfLz) {
              dz -= lz;
            } else if (dz < -halfLz) {
              dz += lz;
            }
            const double d2 = dxy2 + dz * dz;
            if (d2 > upperCutoffSq || d2 < lowerCutoffSq) {
              continue;
            }

            consider(q, prio, m2, rx, ry, rz);
          }
        }
      } else if (boxIsOrthogonal) {
        for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
          const size_t g2 = baseOffset2 + m2;
          if (beadUnavailable[g2]) {
            continue;
          }
          const size_t k2 = firstOffset2 + m2;
          const double rx = coords2[3 * k2 + 0];
          const double ry = coords2[3 * k2 + 1];
          const double rz = coords2[3 * k2 + 2];

          const size_t cell =
            queryGrid.geometry().cellIndexOrthogonal(rx, ry, rz);
          const std::pair<const uint32_t*, const uint32_t*> range =
            queryGrid.cellRange(cell);
          for (const uint32_t* it = range.first; it != range.second; ++it) {
            const uint32_t q = *it;
            const uint64_t prio = computePriority(q, m2);
            if (!isEligiblePair(q, prio, m2, g2)) {
              continue;
            }

            double dx = rx - qx[q];
            dx -= lx * std::nearbyint(dx * invLx);
            const double dx2 = dx * dx;
            if (dx2 > upperCutoffSq) {
              continue;
            }
            double dy = ry - qy[q];
            dy -= ly * std::nearbyint(dy * invLy);
            const double dxy2 = dx2 + dy * dy;
            if (dxy2 > upperCutoffSq) {
              continue;
            }
            double dz = rz - qz[q];
            dz -= lz * std::nearbyint(dz * invLz);
            const double d2 = dxy2 + dz * dz;
            if (d2 > upperCutoffSq || d2 < lowerCutoffSq) {
              continue;
            }

            consider(q, prio, m2, rx, ry, rz);
          }
        }
      } else {
        for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
          const size_t g2 = baseOffset2 + m2;
          if (beadUnavailable[g2]) {
            continue;
          }
          const size_t k2 = firstOffset2 + m2;
          const double rx = coords2[3 * k2 + 0];
          const double ry = coords2[3 * k2 + 1];
          const double rz = coords2[3 * k2 + 2];

          const size_t cell =
            queryGrid.geometry().cellIndexTriclinic({ rx, ry, rz });
          const std::pair<const uint32_t*, const uint32_t*> range =
            queryGrid.cellRange(cell);
          for (const uint32_t* it = range.first; it != range.second; ++it) {
            const uint32_t q = *it;
            const uint64_t prio = computePriority(q, m2);
            if (!isEligiblePair(q, prio, m2, g2)) {
              continue;
            }

            Eigen::Vector3d delta(rx - qx[q], ry - qy[q], rz - qz[q]);
            box.handlePBC(delta);
            const double d2 = delta.squaredNorm();
            if (d2 > upperCutoffSq || d2 < lowerCutoffSq) {
              continue;
            }

            consider(q, prio, m2, rx, ry, rz);
          }
        }
      }
    };

#ifdef OPENMP_FOUND
#pragma omp parallel if (totalInternalBeads >= 8192 && nStrands >= 32)
    {
      Eigen::VectorXd scratch;
      const bool useLocks = (omp_get_num_threads() > 1);
#pragma omp for schedule(dynamic, 32)
      for (size_t aIdx = 0; aIdx < nActiveStrands; ++aIdx) {
        exceptionGuard.run([&]() {
          if (useLocks) {
            scanStrand(std::true_type{}, activeStrands[aIdx], scratch);
          } else {
            scanStrand(std::false_type{}, activeStrands[aIdx], scratch);
          }
        });
      }
    }
    exceptionGuard.rethrowIfException();
#else
    {
      Eigen::VectorXd scratch;
      for (size_t aIdx = 0; aIdx < nActiveStrands; ++aIdx) {
        scanStrand(std::false_type{}, activeStrands[aIdx], scratch);
      }
    }
#endif

    // Step 5: Sort incomplete top-K slices and commit serially
    for (size_t q = 0; q < batchSize; ++q) {
      const uint8_t cnt = topKCount[q];
      if (cnt > 1 && cnt < kTopK) {
        TopKCandidate* const slot = topK.data() + q * kTopK;
        std::sort(slot, slot + cnt);
      }
    }

    size_t numLinksFoundInBatch = 0;
    for (size_t q = 0; q < batchSize; ++q) {
      if (nrFound() >= nrOfEntanglementsToSample) {
        break;
      }
      const size_t g1 = queryGlobalIdx[q];
      if (beadUnavailable[g1]) {
        continue;
      }

      const uint8_t cnt = topKCount[q];
      const TopKCandidate* const slot = topK.data() + q * kTopK;
      bool paired = false;
      for (uint8_t idx = 0; idx < cnt; ++idx) {
        const TopKCandidate& chosen = slot[idx];
        const size_t s2 = static_cast<size_t>(chosen.strandIdx);
        const size_t m2 = static_cast<size_t>(chosen.beadIdx);
        const size_t g2 = strandInternalOffset[s2] + m2;
        if (beadUnavailable[g2]) {
          continue;
        }

        beadUnavailable[g1] = true;
        beadUnavailable[g2] = true;
        totalUnavailable += 2;

        const size_t s1 = static_cast<size_t>(queryStrandIdx[q]);
        const size_t m1 = static_cast<size_t>(queryBeadIdx[q]);

        if (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT ||
            filteringMode == EntanglementFilteringMode::NONE ||
            (!strandIsIgnored[s1] && !strandIsIgnored[s2])) {
          const size_t k1 =
            static_cast<size_t>(strandMeta[s1].firstBeadOffset) + m1;
          const size_t k2 =
            static_cast<size_t>(strandMeta[s2].firstBeadOffset) + m2;
          result.strandIdx1.push_back(s1);
          result.strandIdx2.push_back(s2);
          result.alpha1.push_back(static_cast<double>(m1 + 1) /
                                  static_cast<double>(strandMeta[s1].nBonds));
          result.alpha2.push_back(static_cast<double>(m2 + 1) /
                                  static_cast<double>(strandMeta[s2].nBonds));
          result.beadIdx1.push_back(k1);
          result.beadIdx2.push_back(k2);

          const Eigen::Vector3d pos1(qx[q], qy[q], qz[q]);
          // the candidates store the distance along the unwrapped contours
          const Eigen::Vector3d contourDelta(chosen.dx, chosen.dy, chosen.dz);
          Eigen::Vector3d delta = contourDelta;
          box.handlePBC(delta);
          const Eigen::Vector3d pos2 = pos1 + delta;
          Eigen::Vector3d mid = pos1 + 0.5 * delta;
          box.wrapPosition(mid);
          sampledPos1.push_back(pos1);
          sampledPos2.push_back(pos2);
          sampledMidpoints.push_back(mid);
          sampledContourVectors1.push_back(pos1 - strandStart(s1));
          sampledContourVectors2.push_back(pos1 + contourDelta -
                                           strandStart(s2));
        }

        numEntanglementsSampled += 1;
        numLinksFoundInBatch += 1;
        paired = true;
        break;
      }

      if (!paired && hasOverflow[q] == 0) {
        beadUnavailable[g1] = true;
        totalUnavailable += 1;
      }
    }

    prevBatchSize = batchSize;
    prevLinksFound = numLinksFoundInBatch;
    if (numLinksFoundInBatch == 0 && batchSize == totalRemaining) {
      break;
    }
  }

  requireMinimumNrOfEntanglements(nrFound(), minimumNrOfEntanglements);

  const size_t nRecorded = result.strandIdx1.size();
  const Eigen::Index nRecordedIdx = static_cast<Eigen::Index>(nRecorded);
  result.x.resize(nRecordedIdx);
  result.y.resize(nRecordedIdx);
  result.z.resize(nRecordedIdx);
  result.position1.resize(3 * nRecordedIdx);
  result.position2.resize(3 * nRecordedIdx);
  result.contourVector1.resize(3 * nRecordedIdx);
  result.contourVector2.resize(3 * nRecordedIdx);
  for (size_t e = 0; e < nRecorded; ++e) {
    const Eigen::Index eIdx = static_cast<Eigen::Index>(e);
    result.x[eIdx] = sampledMidpoints[e].x();
    result.y[eIdx] = sampledMidpoints[e].y();
    result.z[eIdx] = sampledMidpoints[e].z();
    result.position1.segment<3>(3 * eIdx) = sampledPos1[e];
    result.position2.segment<3>(3 * eIdx) = sampledPos2[e];
    result.contourVector1.segment<3>(3 * eIdx) = sampledContourVectors1[e];
    result.contourVector2.segment<3>(3 * eIdx) = sampledContourVectors2[e];
  }

  return result;
}

} // namespace pylimer_tools::topo::entanglement_detection
