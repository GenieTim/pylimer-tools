#include "EntanglementDetector.h"

#include "../entities/EigenNeighbourList.h"
#include "../entities/Universe.h"
#include "../topo/ActiveNetwork.h"
#include "../topo/TopologyCalc.h"
#include "../utils/FastRng.h"
#include "../utils/RandomWalker.h"
#include "../utils/StringUtils.h"
#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cmath>
#include <cstdint>
#include <exception>
#include <iostream>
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

  /**
   * @brief Stamp all vertices within <= maxDepth bonds of source using an
   * epoch counter to avoid clearing bfsVisited between queries.
   */
  void runBoundedBfs(const pylimer_tools::entities::BondGraph& graph,
                     const size_t source,
                     const size_t maxDepth,
                     std::vector<uint32_t>& bfsVisited,
                     uint32_t& bfsEpoch,
                     std::vector<std::pair<size_t, size_t>>& bfsQueue)
  {
    ++bfsEpoch;
    if (bfsEpoch == 0) {
      std::fill(bfsVisited.begin(), bfsVisited.end(), 0);
      bfsEpoch = 1;
    }
    bfsQueue.clear();
    bfsVisited[source] = bfsEpoch;
    bfsQueue.emplace_back(source, 0);

    size_t head = 0;
    while (head < bfsQueue.size()) {
      const size_t curr = bfsQueue[head].first;
      const size_t depth = bfsQueue[head].second;
      ++head;
      if (depth >= maxDepth) {
        continue;
      }
      const std::span<const pylimer_tools::entities::VertexIdx> neighbors =
        graph.neighbors(static_cast<pylimer_tools::entities::VertexIdx>(curr));
      for (const pylimer_tools::entities::VertexIdx nbIdx : neighbors) {
        const size_t nb = static_cast<size_t>(nbIdx);
        if (bfsVisited[nb] != bfsEpoch) {
          bfsVisited[nb] = bfsEpoch;
          bfsQueue.emplace_back(nb, depth + 1);
        }
      }
    }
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
  TopologicalLeafPeelingResult result;
  result.strandIsIgnored.assign(nStrands, false);
  result.crosslinkerIsIgnored.assign(nCrosslinks, false);
  std::vector<std::vector<size_t>> incidentStrands(nCrosslinks);
  std::vector<size_t> activeNonLoopDegree(nCrosslinks, 0);
  std::vector<size_t> primaryLoopCount(nCrosslinks, 0);

  for (size_t s = 0; s < nStrands; ++s) {
    const long int u = crosslinkerUniverse.strandFrom[s];
    const long int v = crosslinkerUniverse.strandTo[s];
    if (u < 0 || v < 0) {
      result.strandIsIgnored[s] = true;
    } else {
      const size_t uIdx = static_cast<size_t>(u);
      const size_t vIdx = static_cast<size_t>(v);
      INVALIDARG_EXP_IFN(
        uIdx < nCrosslinks && vIdx < nCrosslinks,
        "Crosslinker index out of bounds in strandFrom / strandTo.");
      if (uIdx == vIdx) {
        primaryLoopCount[uIdx] += 1;
      } else {
        incidentStrands[uIdx].push_back(s);
        incidentStrands[vIdx].push_back(s);
        activeNonLoopDegree[uIdx] += 1;
        activeNonLoopDegree[vIdx] += 1;
      }
    }
  }

  std::vector<size_t> peelQueue;
  peelQueue.reserve(nCrosslinks);
  for (size_t xl = 0; xl < nCrosslinks; ++xl) {
    if (activeNonLoopDegree[xl] <= 1 && primaryLoopCount[xl] == 0) {
      peelQueue.push_back(xl);
      result.crosslinkerIsIgnored[xl] = true;
    }
  }

  size_t qHead = 0;
  while (qHead < peelQueue.size()) {
    const size_t xl = peelQueue[qHead++];
    for (const size_t s : incidentStrands[xl]) {
      if (result.strandIsIgnored[s]) {
        continue;
      }
      result.strandIsIgnored[s] = true;
      const size_t u = static_cast<size_t>(crosslinkerUniverse.strandFrom[s]);
      const size_t v = static_cast<size_t>(crosslinkerUniverse.strandTo[s]);
      const size_t other = (u == xl) ? v : u;
      if (activeNonLoopDegree[xl] > 0) {
        activeNonLoopDegree[xl] -= 1;
      }
      if (activeNonLoopDegree[other] > 0) {
        activeNonLoopDegree[other] -= 1;
        if (activeNonLoopDegree[other] <= 1 && primaryLoopCount[other] == 0 &&
            !result.crosslinkerIsIgnored[other]) {
          peelQueue.push_back(other);
          result.crosslinkerIsIgnored[other] = true;
        }
      }
    }
  }
  return result;
}

std::vector<bool>
peelTopologicalLeaves(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& crosslinkerUniverse)
{
  return peelTopologicalLeavesDetailed(crosslinkerUniverse).strandIsIgnored;
}

namespace {

  const double* sampleStrandBeadsInto(
    const pylimer_tools::entities::Box& box,
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
    const size_t strandIdx,
    const uint64_t strandSeed,
    const int nMcSteps,
    Eigen::VectorXd& scratch)
  {
    const int nBeads = cu.beadsInStrand[strandIdx];
    if (nBeads <= 0) {
      return nullptr;
    }
    const double beadDist = cu.beadDistanceInStrand.size() > strandIdx
                              ? cu.beadDistanceInStrand[strandIdx]
                              : 1.0;
    const double meanSqDist =
      cu.meanSquaredBeadDistanceInStrand.size() > strandIdx
        ? cu.meanSquaredBeadDistanceInStrand[strandIdx]
        : 1.0;

    pylimer_tools::utils::Xoshiro256StarStar strandRng(strandSeed);
    const long int from = cu.strandFrom[strandIdx];
    const long int to = cu.strandTo[strandIdx];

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
      const size_t anchor = static_cast<size_t>(from >= 0 ? from : to);
      rFrom = Eigen::Vector3d(
        cu.xlinkX[anchor], cu.xlinkY[anchor], cu.xlinkZ[anchor]);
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

  class CompactBitset
  {
  public:
    explicit CompactBitset(const size_t nBits = 0)
      : words_((nBits + 63) / 64, 0ULL)
    {
    }

    [[nodiscard]] bool test(const size_t idx) const noexcept
    {
      return (this->words_[idx >> 6] & (uint64_t{ 1 } << (idx & 63))) != 0ULL;
    }

    bool setIfUnset(const size_t idx) noexcept
    {
      uint64_t& word = this->words_[idx >> 6];
      const uint64_t mask = uint64_t{ 1 } << (idx & 63);
      if ((word & mask) != 0ULL) {
        return false;
      }
      word |= mask;
      return true;
    }

    void collectUnsetIndices(const size_t nBits, std::vector<size_t>& out) const
    {
      out.clear();
      if (nBits == 0) {
        return;
      }
      const size_t nWords = (nBits + 63) / 64;
      for (size_t w = 0; w < nWords; ++w) {
        uint64_t inv = ~this->words_[w];
        if (w + 1 == nWords && (nBits & 63) != 0) {
          const uint64_t validMask = (uint64_t{ 1 } << (nBits & 63)) - 1ULL;
          inv &= validMask;
        }
        const size_t base = w << 6;
        while (inv != 0ULL) {
          const unsigned int bit =
            static_cast<unsigned int>(std::countr_zero(inv));
          out.push_back(base + static_cast<size_t>(bit));
          inv &= (inv - 1ULL);
        }
      }
    }

  private:
    std::vector<uint64_t> words_;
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
      this->perpL_ = box.getReducedPerpendicularThicknesses();
      this->HredInv_ = box.getReducedInverseCellMatrix();
      this->origin_ = box.getOrigin();
      this->isOrthogonal_ = box.isOrthogonal();

      const double safeCellSize = std::max(1e-3, upperCutoff);
      for (int d = 0; d < 3; ++d) {
        const double ratio = this->perpL_[d] / safeCellSize;
        this->nCells_[d] = (std::isfinite(ratio) && ratio >= 1.0)
                             ? static_cast<size_t>(std::floor(ratio))
                             : 1;
      }
      const size_t maxCells =
        std::min<size_t>(2000000, std::max<size_t>(4096, 16 * nQueries));
      const double prodD = static_cast<double>(this->nCells_[0]) *
                           static_cast<double>(this->nCells_[1]) *
                           static_cast<double>(this->nCells_[2]);
      if (prodD > static_cast<double>(maxCells)) {
        const double scale = std::cbrt(prodD / static_cast<double>(maxCells));
        for (int d = 0; d < 3; ++d) {
          this->nCells_[d] =
            std::max<size_t>(1,
                             static_cast<size_t>(std::floor(
                               static_cast<double>(this->nCells_[d]) / scale)));
        }
        while (this->nCells_[0] * this->nCells_[1] * this->nCells_[2] >
               maxCells) {
          int maxAxis = 0;
          if (this->nCells_[1] > this->nCells_[maxAxis]) {
            maxAxis = 1;
          }
          if (this->nCells_[2] > this->nCells_[maxAxis]) {
            maxAxis = 2;
          }
          if (this->nCells_[maxAxis] <= 1) {
            break;
          }
          this->nCells_[maxAxis] =
            std::max<size_t>(1, this->nCells_[maxAxis] / 2);
        }
      }

      this->totalCells_ =
        this->nCells_[0] * this->nCells_[1] * this->nCells_[2];
      for (int d = 0; d < 3; ++d) {
        this->cellWidth_[d] =
          this->perpL_[d] / static_cast<double>(this->nCells_[d]);
        this->invL_[d] = 1.0 / box.getL(d);
        this->nCellsD_[d] = static_cast<double>(this->nCells_[d]);
        this->invCellWidth_[d] = this->nCellsD_[d] * this->invL_[d];
      }

      const double minL =
        std::min({ this->perpL_[0], this->perpL_[1], this->perpL_[2] });
      this->noPbcFastPath_ = this->isOrthogonal_ && this->nCells_[0] >= 3 &&
                             this->nCells_[1] >= 3 && this->nCells_[2] >= 3 &&
                             (2.0 * (upperCutoff + 1e-3) < minL);

      const double maxL =
        std::max({ this->perpL_[0], this->perpL_[1], this->perpL_[2], 1.0 });
      const float coordScaleF = static_cast<float>(maxL);
      const float filterMarginF = std::max(
        1e-3f, 8.0f * std::numeric_limits<float>::epsilon() * coordScaleF);
      this->filterCutoffSqF_ =
        (static_cast<float>(upperCutoff) + filterMarginF) *
        (static_cast<float>(upperCutoff) + filterMarginF);

      this->cellOffsets_.assign(this->totalCells_ + 1, 0);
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

      for (size_t c = 0; c < this->totalCells_; ++c) {
        this->cellOffsets_[c + 1] += this->cellOffsets_[c];
      }
      this->cursor_.assign(this->cellOffsets_.begin(),
                           this->cellOffsets_.begin() +
                             static_cast<std::ptrdiff_t>(this->totalCells_));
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

    [[nodiscard]] size_t cellIndexFromWrappedOrthogonal(
      const double r2Wx,
      const double r2Wy,
      const double r2Wz) const noexcept
    {
      const size_t ix =
        std::min<size_t>(static_cast<size_t>(r2Wx * this->invCellWidth_[0]),
                         this->nCells_[0] - 1);
      const size_t iy =
        std::min<size_t>(static_cast<size_t>(r2Wy * this->invCellWidth_[1]),
                         this->nCells_[1] - 1);
      const size_t iz =
        std::min<size_t>(static_cast<size_t>(r2Wz * this->invCellWidth_[2]),
                         this->nCells_[2] - 1);
      return this->flatIndex(ix, iy, iz);
    }

    [[nodiscard]] size_t cellIndexOrthogonal(const double x,
                                             const double y,
                                             const double z) const noexcept
    {
      double fx = (x - this->origin_[0]) * this->invL_[0];
      fx -= std::floor(fx);
      if (fx >= 1.0 || fx < 0.0) {
        fx = 0.0;
      }
      double fy = (y - this->origin_[1]) * this->invL_[1];
      fy -= std::floor(fy);
      if (fy >= 1.0 || fy < 0.0) {
        fy = 0.0;
      }
      double fz = (z - this->origin_[2]) * this->invL_[2];
      fz -= std::floor(fz);
      if (fz >= 1.0 || fz < 0.0) {
        fz = 0.0;
      }
      const size_t ix = std::min<size_t>(
        static_cast<size_t>(fx * this->nCellsD_[0]), this->nCells_[0] - 1);
      const size_t iy = std::min<size_t>(
        static_cast<size_t>(fy * this->nCellsD_[1]), this->nCells_[1] - 1);
      const size_t iz = std::min<size_t>(
        static_cast<size_t>(fz * this->nCellsD_[2]), this->nCells_[2] - 1);
      return this->flatIndex(ix, iy, iz);
    }

    [[nodiscard]] size_t cellIndexTriclinic(const double x,
                                            const double y,
                                            const double z) const noexcept
    {
      const Eigen::Vector3d d(
        x - this->origin_[0], y - this->origin_[1], z - this->origin_[2]);
      Eigen::Array3d frac = (this->HredInv_ * d).array();
      frac -= frac.floor();
      size_t idx[3];
      for (int axis = 0; axis < 3; ++axis) {
        if (frac[axis] >= 1.0 || frac[axis] < 0.0) {
          frac[axis] = 0.0;
        }
        const long int raw =
          static_cast<long int>(std::floor(frac[axis] * this->nCellsD_[axis]));
        idx[axis] = static_cast<size_t>(std::clamp<long int>(
          raw, 0, static_cast<long int>(this->nCells_[axis]) - 1));
      }
      return this->flatIndex(idx[0], idx[1], idx[2]);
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

      for (size_t q = 0; q < nQueries; ++q) {
        const Eigen::Vector3d dPos(qx[q] - this->origin_[0],
                                   qy[q] - this->origin_[1],
                                   qz[q] - this->origin_[2]);
        double rel[3];
        if (this->isOrthogonal_) {
          for (int d = 0; d < 3; ++d) {
            double w =
              dPos[d] - this->perpL_[d] * std::floor(dPos[d] * this->invL_[d]);
            if (w >= this->perpL_[d] || w < 0.0) {
              w = 0.0;
            }
            rel[d] = w;
          }
          if (writeWrapped && qxW != nullptr) {
            qxW[q] = rel[0];
            qyW[q] = rel[1];
            qzW[q] = rel[2];
          }
        } else {
          Eigen::Array3d frac = (this->HredInv_ * dPos).array();
          frac -= frac.floor();
          for (int d = 0; d < 3; ++d) {
            if (frac[d] >= 1.0 || frac[d] < 0.0) {
              frac[d] = 0.0;
            }
            rel[d] = frac[d] * this->perpL_[d];
          }
        }

        long int lo[3];
        long int hi[3];
        bool fullAxis[3];
        for (int d = 0; d < 3; ++d) {
          lo[d] = static_cast<long int>(
            std::floor((rel[d] - pad) / this->cellWidth_[d]));
          hi[d] = static_cast<long int>(
            std::floor((rel[d] + pad) / this->cellWidth_[d]));
          fullAxis[d] =
            !this->noPbcFastPath_ &&
            (hi[d] - lo[d] + 1 >= static_cast<long int>(this->nCells_[d]));
          if (fullAxis[d]) {
            lo[d] = 0;
            hi[d] = static_cast<long int>(this->nCells_[d]) - 1;
          }
        }

        for (long int ix = lo[0]; ix <= hi[0]; ++ix) {
          double dx = 0.0;
          if (this->isOrthogonal_ && !fullAxis[0]) {
            const double cLo = static_cast<double>(ix) * this->cellWidth_[0];
            const double cHi =
              static_cast<double>(ix + 1) * this->cellWidth_[0];
            if (rel[0] < cLo) {
              dx = cLo - rel[0];
            } else if (rel[0] > cHi) {
              dx = rel[0] - cHi;
            }
          }
          const double dx2 = dx * dx;
          if (this->isOrthogonal_ && dx2 > padSq) {
            continue;
          }
          const size_t wx = wrapIndex(ix, this->nCells_[0]);
          const long int wrapCyclesX = (static_cast<long int>(wx) - ix) /
                                       static_cast<long int>(this->nCells_[0]);
          const float imgX = static_cast<float>(
            rel[0] + static_cast<double>(wrapCyclesX) * this->perpL_[0]);

          for (long int iy = lo[1]; iy <= hi[1]; ++iy) {
            double dy = 0.0;
            if (this->isOrthogonal_ && !fullAxis[1]) {
              const double cLo = static_cast<double>(iy) * this->cellWidth_[1];
              const double cHi =
                static_cast<double>(iy + 1) * this->cellWidth_[1];
              if (rel[1] < cLo) {
                dy = cLo - rel[1];
              } else if (rel[1] > cHi) {
                dy = rel[1] - cHi;
              }
            }
            const double dxy2 = dx2 + dy * dy;
            if (this->isOrthogonal_ && dxy2 > padSq) {
              continue;
            }
            const size_t wy = wrapIndex(iy, this->nCells_[1]);
            const long int wrapCyclesY =
              (static_cast<long int>(wy) - iy) /
              static_cast<long int>(this->nCells_[1]);
            const float imgY = static_cast<float>(
              rel[1] + static_cast<double>(wrapCyclesY) * this->perpL_[1]);

            for (long int iz = lo[2]; iz <= hi[2]; ++iz) {
              if (this->isOrthogonal_) {
                double dz = 0.0;
                if (!fullAxis[2]) {
                  const double cLo =
                    static_cast<double>(iz) * this->cellWidth_[2];
                  const double cHi =
                    static_cast<double>(iz + 1) * this->cellWidth_[2];
                  if (rel[2] < cLo) {
                    dz = cLo - rel[2];
                  } else if (rel[2] > cHi) {
                    dz = rel[2] - cHi;
                  }
                }
                if (dxy2 + dz * dz > padSq) {
                  continue;
                }
              }
              const size_t wz = wrapIndex(iz, this->nCells_[2]);
              const long int wrapCyclesZ =
                (static_cast<long int>(wz) - iz) /
                static_cast<long int>(this->nCells_[2]);
              const float imgZ = static_cast<float>(
                rel[2] + static_cast<double>(wrapCyclesZ) * this->perpL_[2]);
              const size_t cell = this->flatIndex(wx, wy, wz);
              cb(cell, q, imgX, imgY, imgZ);
            }
          }
        }
      }
    }

    static size_t wrapIndex(const long int idx, const size_t n) noexcept
    {
      const long int m = static_cast<long int>(n);
      const long int r = idx % m;
      return static_cast<size_t>(r < 0 ? r + m : r);
    }

    [[nodiscard]] size_t flatIndex(const size_t x,
                                   const size_t y,
                                   const size_t z) const noexcept
    {
      return (x * this->nCells_[1] + y) * this->nCells_[2] + z;
    }

    Eigen::Array3d perpL_ = Eigen::Array3d::Ones();
    Eigen::Matrix3d HredInv_ = Eigen::Matrix3d::Identity();
    Eigen::Vector3d origin_ = Eigen::Vector3d::Zero();
    bool isOrthogonal_ = true;
    bool noPbcFastPath_ = false;
    float filterCutoffSqF_ = 0.0f;
    size_t nCells_[3] = { 1, 1, 1 };
    size_t totalCells_ = 1;
    Eigen::Array3d cellWidth_ = Eigen::Array3d::Ones();
    Eigen::Array3d invL_ = Eigen::Array3d::Ones();
    Eigen::Array3d nCellsD_ = Eigen::Array3d::Ones();
    Eigen::Array3d invCellWidth_ = Eigen::Array3d::Ones();
    std::vector<uint32_t> cellOffsets_;
    std::vector<uint32_t> entryQ_;
    std::vector<float> entryX_;
    std::vector<float> entryY_;
    std::vector<float> entryZ_;
    std::vector<uint32_t> cursor_;
  };

  /**
   * @brief Keeps the first exception thrown in an OpenMP region, which must not
   * leave the region, to rethrow it afterwards.
   */
  class ParallelExceptionGuard
  {
  public:
    template<typename Function>
    void run(Function&& function) noexcept
    {
      try {
        function();
      } catch (...) {
#ifdef OPENMP_FOUND
#pragma omp critical(entanglementDetectorException)
#endif
        if (!this->exception_) {
          this->exception_ = std::current_exception();
        }
      }
    }

    void rethrow() const
    {
      if (this->exception_) {
        std::rethrow_exception(this->exception_);
      }
    }

  private:
    std::exception_ptr exception_;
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

  struct alignas(64) PaddedSpinLock
  {
    std::atomic_flag flag = ATOMIC_FLAG_INIT;

    void lock() noexcept
    {
      while (this->flag.test_and_set(std::memory_order_acquire)) {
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
  const int nMcSteps)
{
  const int nBeads = cu.beadsInStrand[strandIdx];
  if (nBeads <= 0) {
    return Eigen::VectorXd(0);
  }
  Eigen::VectorXd scratch;
  const double* const ptr =
    sampleStrandBeadsInto(box, cu, strandIdx, strandSeed, nMcSteps, scratch);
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
  const int nMcSteps)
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
  if (seed.empty() && crosslinkerUniverse.strandSeeds.size() == nStrands) {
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

  CompactBitset beadUnavailable(totalInternalBeads);
  size_t totalUnavailable = 0;

  std::vector<Eigen::Vector3d> sampledPos1;
  std::vector<Eigen::Vector3d> sampledPos2;
  std::vector<Eigen::Vector3d> sampledMidpoints;
  result.strandIdx1.reserve(nrOfEntanglementsToSample);
  result.strandIdx2.reserve(nrOfEntanglementsToSample);
  result.alpha1.reserve(nrOfEntanglementsToSample);
  result.alpha2.reserve(nrOfEntanglementsToSample);
  result.beadIdx1.reserve(nrOfEntanglementsToSample);
  result.beadIdx2.reserve(nrOfEntanglementsToSample);
  sampledPos1.reserve(nrOfEntanglementsToSample);
  sampledPos2.reserve(nrOfEntanglementsToSample);
  sampledMidpoints.reserve(nrOfEntanglementsToSample);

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
        if (beadUnavailable.test(g)) {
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
      beadUnavailable.collectUnsetIndices(totalInternalBeads, unsetScratch);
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

    ParallelExceptionGuard exceptionGuard;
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
          const double* const coords = sampleStrandBeadsInto(
            box, crosslinkerUniverse, s1, strandSeeds[s1], nMcSteps, scratch);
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
    exceptionGuard.rethrow();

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
        if (!beadUnavailable.test(baseOffset2 + m2)) {
          anyUnpaired = true;
          break;
        }
      }
      if (!anyUnpaired) {
        return;
      }

      const double* const coords2 = sampleStrandBeadsInto(
        box, crosslinkerUniverse, s2, strandSeeds[s2], nMcSteps, scratch);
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
                                const double dx,
                                const double dy,
                                const double dz) -> void {
        considerCandidate<UseLocks>(q,
                                    prio,
                                    static_cast<uint32_t>(s2),
                                    static_cast<uint32_t>(m2),
                                    dx,
                                    dy,
                                    dz,
                                    topKPtr,
                                    topKCountPtr,
                                    qHotPtr,
                                    hasOverflowPtr,
                                    locksPtr);
      };

      if (useNoPbcFastPath) {
        for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
          const size_t g2 = baseOffset2 + m2;
          if (beadUnavailable.test(g2)) {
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
            queryGrid.cellIndexFromWrappedOrthogonal(r2Wx, r2Wy, r2Wz);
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

            consider(q, prio, m2, dx, dy, dz);
          }
        }
      } else if (boxIsOrthogonal) {
        for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
          const size_t g2 = baseOffset2 + m2;
          if (beadUnavailable.test(g2)) {
            continue;
          }
          const size_t k2 = firstOffset2 + m2;
          const double rx = coords2[3 * k2 + 0];
          const double ry = coords2[3 * k2 + 1];
          const double rz = coords2[3 * k2 + 2];

          const size_t cell = queryGrid.cellIndexOrthogonal(rx, ry, rz);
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

            consider(q, prio, m2, dx, dy, dz);
          }
        }
      } else {
        for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
          const size_t g2 = baseOffset2 + m2;
          if (beadUnavailable.test(g2)) {
            continue;
          }
          const size_t k2 = firstOffset2 + m2;
          const double rx = coords2[3 * k2 + 0];
          const double ry = coords2[3 * k2 + 1];
          const double rz = coords2[3 * k2 + 2];

          const size_t cell = queryGrid.cellIndexTriclinic(rx, ry, rz);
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

            consider(q, prio, m2, delta[0], delta[1], delta[2]);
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
    exceptionGuard.rethrow();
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
      if (beadUnavailable.test(g1)) {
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
        if (beadUnavailable.test(g2)) {
          continue;
        }

        beadUnavailable.setIfUnset(g1);
        beadUnavailable.setIfUnset(g2);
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
          const Eigen::Vector3d delta(chosen.dx, chosen.dy, chosen.dz);
          const Eigen::Vector3d pos2 = pos1 + delta;
          Eigen::Vector3d mid = pos1 + 0.5 * delta;
          box.handlePBC(mid);
          sampledPos1.push_back(pos1);
          sampledPos2.push_back(pos2);
          sampledMidpoints.push_back(mid);
        }

        numEntanglementsSampled += 1;
        numLinksFoundInBatch += 1;
        paired = true;
        break;
      }

      if (!paired && hasOverflow[q] == 0) {
        if (beadUnavailable.setIfUnset(g1)) {
          totalUnavailable += 1;
        }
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
  for (size_t e = 0; e < nRecorded; ++e) {
    const Eigen::Index eIdx = static_cast<Eigen::Index>(e);
    result.x[eIdx] = sampledMidpoints[e].x();
    result.y[eIdx] = sampledMidpoints[e].y();
    result.z[eIdx] = sampledMidpoints[e].z();
    result.position1.segment<3>(3 * eIdx) = sampledPos1[e];
    result.position2.segment<3>(3 * eIdx) = sampledPos2[e];
  }

  return result;
}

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
      : origin_(box.getOrigin())
      , HredInv_(box.getReducedInverseCellMatrix())
      , absHredInv_(HredInv_.cwiseAbs())
      , perpL_(box.getReducedPerpendicularThicknesses())
    {
      const double safeCellSize = std::max(1e-3, targetCellSize);
      for (int d = 0; d < 3; ++d) {
        const double ratio = perpL_[d] / safeCellSize;
        nCells_[d] = (std::isfinite(ratio) && ratio >= 1.0)
                       ? static_cast<size_t>(std::floor(ratio))
                       : 1;
      }
      const size_t maxCells = std::max<size_t>(4096, 8 * nStrands);
      const double prodD = static_cast<double>(nCells_[0]) *
                           static_cast<double>(nCells_[1]) *
                           static_cast<double>(nCells_[2]);
      if (prodD > static_cast<double>(maxCells)) {
        const double scale = std::cbrt(prodD / static_cast<double>(maxCells));
        for (int d = 0; d < 3; ++d) {
          nCells_[d] =
            std::max<size_t>(1,
                             static_cast<size_t>(std::floor(
                               static_cast<double>(nCells_[d]) / scale)));
        }
      }
      totalCells_ = nCells_[0] * nCells_[1] * nCells_[2];
      cellOffsets_.assign(totalCells_ + 1, 0);
    }

    void insertAABB(const size_t strandIdx,
                    const Eigen::Vector3d& center,
                    const Eigen::Vector3d& halfExtents,
                    const double pad)
    {
      const Eigen::Vector3d effHalf = halfExtents.array() + pad + 1e-6;
      const Eigen::Vector3d fracHalf = absHredInv_ * effHalf;
      Eigen::Array3d fracCenter = (HredInv_ * (center - origin_)).array();
      fracCenter -= fracCenter.floor();

      long int lo[3];
      long int hi[3];
      for (int d = 0; d < 3; ++d) {
        if (2.0 * fracHalf[d] >= 1.0) {
          lo[d] = 0;
          hi[d] = static_cast<long int>(nCells_[d]) - 1;
          continue;
        }
        const double nCd = static_cast<double>(nCells_[d]);
        lo[d] = static_cast<long int>(
          std::floor((fracCenter[d] - fracHalf[d]) * nCd));
        hi[d] = static_cast<long int>(
          std::floor((fracCenter[d] + fracHalf[d]) * nCd));
        if (static_cast<size_t>(hi[d] - lo[d] + 1) >= nCells_[d]) {
          lo[d] = 0;
          hi[d] = static_cast<long int>(nCells_[d]) - 1;
        }
      }
      for (long int ix = lo[0]; ix <= hi[0]; ++ix) {
        const size_t wx = wrapIndex(ix, nCells_[0]);
        for (long int iy = lo[1]; iy <= hi[1]; ++iy) {
          const size_t wy = wrapIndex(iy, nCells_[1]);
          for (long int iz = lo[2]; iz <= hi[2]; ++iz) {
            const size_t wz = wrapIndex(iz, nCells_[2]);
            const size_t cell = flatIndex(wx, wy, wz);
            pendingEntries_.emplace_back(cell, strandIdx);
            cellOffsets_[cell + 1] += 1;
          }
        }
      }
    }

    void finalize()
    {
      for (size_t c = 0; c < totalCells_; ++c) {
        cellOffsets_[c + 1] += cellOffsets_[c];
      }
      flatEntries_.resize(pendingEntries_.size());
      std::vector<size_t> cursor(cellOffsets_.begin(),
                                 cellOffsets_.begin() +
                                   static_cast<std::ptrdiff_t>(totalCells_));
      for (const std::pair<size_t, size_t>& entry : pendingEntries_) {
        flatEntries_[cursor[entry.first]++] = entry.second;
      }
      pendingEntries_.clear();
      pendingEntries_.shrink_to_fit();
    }

    template<typename Callback>
    void forEachInAABB(const Eigen::Vector3d& center,
                       const Eigen::Vector3d& halfExtents,
                       const double pad,
                       Callback&& cb) const
    {
      const Eigen::Vector3d effHalf = halfExtents.array() + pad + 1e-6;
      const Eigen::Vector3d fracHalf = absHredInv_ * effHalf;
      Eigen::Array3d fracCenter = (HredInv_ * (center - origin_)).array();
      fracCenter -= fracCenter.floor();

      long int lo[3];
      long int hi[3];
      for (int d = 0; d < 3; ++d) {
        if (2.0 * fracHalf[d] >= 1.0) {
          lo[d] = 0;
          hi[d] = static_cast<long int>(nCells_[d]) - 1;
          continue;
        }
        const double nCd = static_cast<double>(nCells_[d]);
        lo[d] = static_cast<long int>(
          std::floor((fracCenter[d] - fracHalf[d]) * nCd));
        hi[d] = static_cast<long int>(
          std::floor((fracCenter[d] + fracHalf[d]) * nCd));
        if (static_cast<size_t>(hi[d] - lo[d] + 1) >= nCells_[d]) {
          lo[d] = 0;
          hi[d] = static_cast<long int>(nCells_[d]) - 1;
        }
      }
      for (long int ix = lo[0]; ix <= hi[0]; ++ix) {
        const size_t wx = wrapIndex(ix, nCells_[0]);
        for (long int iy = lo[1]; iy <= hi[1]; ++iy) {
          const size_t wy = wrapIndex(iy, nCells_[1]);
          for (long int iz = lo[2]; iz <= hi[2]; ++iz) {
            const size_t wz = wrapIndex(iz, nCells_[2]);
            const size_t cell = flatIndex(wx, wy, wz);
            const size_t start = cellOffsets_[cell];
            const size_t end = cellOffsets_[cell + 1];
            for (size_t idx = start; idx < end; ++idx) {
              cb(flatEntries_[idx]);
            }
          }
        }
      }
    }

  private:
    static size_t wrapIndex(const long int idx, const size_t n)
    {
      const long int m = static_cast<long int>(n);
      const long int r = idx % m;
      return static_cast<size_t>(r < 0 ? r + m : r);
    }

    size_t flatIndex(const size_t x, const size_t y, const size_t z) const
    {
      return (x * nCells_[1] + y) * nCells_[2] + z;
    }

    Eigen::Vector3d origin_;
    Eigen::Matrix3d HredInv_;
    Eigen::Matrix3d absHredInv_;
    Eigen::Array3d perpL_;
    size_t nCells_[3] = { 1, 1, 1 };
    size_t totalCells_ = 1;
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

  std::vector<size_t> gf2SymmetricDiff(const std::vector<size_t>& a,
                                       const std::vector<size_t>& b)
  {
    std::vector<size_t> out;
    out.reserve(a.size() + b.size());
    size_t i = 0;
    size_t j = 0;
    while (i < a.size() && j < b.size()) {
      if (a[i] < b[j]) {
        out.push_back(a[i++]);
      } else if (b[j] < a[i]) {
        out.push_back(b[j++]);
      } else {
        ++i;
        ++j;
      }
    }
    while (i < a.size()) {
      out.push_back(a[i++]);
    }
    while (j < b.size()) {
      out.push_back(b[j++]);
    }
    return out;
  }

  struct LoopHit
  {
    size_t diskStrandIdx = 0;
    size_t rayStrandIdx = 0;
    Eigen::Vector3d hitPt = Eigen::Vector3d::Zero();
    int sign = 0;
  };

  struct DiskRayEval
  {
    std::vector<LoopHit> netHits;
    size_t unsignedCount = 0;
    int netLk = 0;
  };

  DiskRayEval evaluateDiskVsRay(const ExtractedCycle& diskCycle,
                                const ExtractedCycle& rayCycle,
                                const Eigen::Vector3d& rayShift,
                                const bool checkSharedVertices,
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

    const std::array<Eigen::Vector3d, 5>& apexDirs =
      pylimer_tools::topo::getFanApexPerturbationDirs();

    std::vector<LoopHit> bestHits;
    int bestNetLk = 0;
    size_t bestUnsignedCount = 0;
    size_t bestGrazeCount = std::numeric_limits<size_t>::max();

    // Map each polygon segment range per strand for sub-fan AABB culling
    std::vector<std::pair<size_t, size_t>> diskSegRanges(nDiskStrands,
                                                         { 0, 0 });
    for (size_t i = 0; i < nDisk; ++i) {
      const size_t k = diskCycle.segStrandIdx[i];
      if (diskSegRanges[k].second == 0 && diskSegRanges[k].first == 0 &&
          i > 0) {
        diskSegRanges[k].first = i;
      }
      diskSegRanges[k].second = i + 1;
    }

    std::vector<std::pair<size_t, size_t>> raySegRanges(nRayStrands, { 0, 0 });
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
      if (raySegRanges[k].second == 0 && raySegRanges[k].first == 0 && j > 0) {
        raySegRanges[k].first = j;
      }
      raySegRanges[k].second = j + 1;
      const Eigen::Vector3d p0 = rayCycle.polygonPts[j] + rayShift;
      const Eigen::Vector3d p1 = rayCycle.polygonPts[(j + 1) % nRay] + rayShift;
      rayStrandMin[k] = rayStrandMin[k].cwiseMin(p0).cwiseMin(p1);
      rayStrandMax[k] = rayStrandMax[k].cwiseMax(p0).cwiseMax(p1);
    }

    for (size_t attempt = 0; attempt < apexDirs.size(); ++attempt) {
      const Eigen::Vector3d apex =
        diskCycle.centroid + diskCycle.shiftMag * apexDirs[attempt];
      const double apexPad = diskCycle.shiftMag + 1e-6;

      std::vector<LoopHit> hits;
      int netLk = 0;
      size_t unsignedCnt = 0;
      size_t grazeCount = 0;

      for (size_t ds = 0; ds < nDiskStrands; ++ds) {
        const Eigen::Vector3d& dfMin = diskCycle.subFanMin[ds];
        const Eigen::Vector3d& dfMax = diskCycle.subFanMax[ds];
        const size_t iBeg = diskSegRanges[ds].first;
        const size_t iEnd = diskSegRanges[ds].second;

        for (size_t rs = 0; rs < nRayStrands; ++rs) {
          if (checkSharedVertices &&
              diskCycle.strandIds[ds] == rayCycle.strandIds[rs]) {
            continue;
          }
          if ((dfMax.array() + apexPad < rayStrandMin[rs].array()).any() ||
              (rayStrandMax[rs].array() + apexPad < dfMin.array()).any()) {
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
              if (checkSharedVertices &&
                  (diskCycle.vertexIds[i] == rayCycle.vertexIds[j] ||
                   diskCycle.vertexIds[i] == rayCycle.vertexIds[jNext] ||
                   diskCycle.vertexIds[iNext] == rayCycle.vertexIds[j] ||
                   diskCycle.vertexIds[iNext] == rayCycle.vertexIds[jNext])) {
                continue;
              }
              const Eigen::Vector3d q0 = rayCycle.polygonPts[j] + rayShift;
              const Eigen::Vector3d q1 = rayCycle.polygonPts[jNext] + rayShift;
              const Eigen::Vector3d segMin = q0.cwiseMin(q1);
              const Eigen::Vector3d segMax = q0.cwiseMax(q1);
              if ((triMax.array() + 1e-6 < segMin.array()).any() ||
                  (segMax.array() + 1e-6 < triMin.array()).any()) {
                continue;
              }

              Eigen::Vector3d hitPt;
              int sign = 0;
              bool grazed = false;
              if (pylimer_tools::topo::segmentIntersectsTriangleSigned(
                    q0, q1, apex, v0, v1, hitPt, sign, grazed, eps)) {
                hits.push_back(LoopHit{ diskCycle.strandIds[ds],
                                        rayCycle.strandIds[rs],
                                        hitPt,
                                        sign });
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

      if (attempt == 0) {
        bestUnsignedCount = unsignedCnt;
      }
      if (grazeCount == 0) {
        bestHits = std::move(hits);
        bestNetLk = netLk;
        if (attempt == 0) {
          bestUnsignedCount = unsignedCnt;
        }
        break;
      }
      if (grazeCount < bestGrazeCount) {
        bestGrazeCount = grazeCount;
        bestHits = std::move(hits);
        bestNetLk = netLk;
      }
    }

    eval.unsignedCount = bestUnsignedCount;
    eval.netLk = bestNetLk;
    if (bestNetLk == 0) {
      return eval;
    }

    const int targetSign = (bestNetLk > 0) ? 1 : -1;
    std::vector<LoopHit> majorityHits;
    std::vector<LoopHit> minorityHits;
    for (const LoopHit& h : bestHits) {
      if (h.sign == targetSign) {
        majorityHits.push_back(h);
      } else {
        minorityHits.push_back(h);
      }
    }

    for (const LoopHit& minH : minorityHits) {
      if (majorityHits.empty()) {
        break;
      }
      size_t bestIdx = 0;
      double bestDistSq = std::numeric_limits<double>::infinity();
      for (size_t k = 0; k < majorityHits.size(); ++k) {
        const double dSq = (majorityHits[k].hitPt - minH.hitPt).squaredNorm();
        if (dSq < bestDistSq) {
          bestDistSq = dSq;
          bestIdx = k;
        }
      }
      majorityHits.erase(majorityHits.begin() +
                         static_cast<std::ptrdiff_t>(bestIdx));
    }

    eval.netHits = std::move(majorityHits);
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
  std::vector<std::vector<size_t>> juncIncidentNonLoop(nJuncs);
  std::vector<size_t> activeNonLoopDeg(nJuncs, 0);
  std::vector<size_t> primaryLoopCount(nJuncs, 0);
  std::vector<uint8_t> juncPeeled(nJuncs, 0);

  for (size_t sIdx = 0; sIdx < nStrands; ++sIdx) {
    const ReducedStrand& s = strands[sIdx];
    if (s.isRing || s.fromJunc < 0 || s.toJunc < 0) {
      continue;
    }
    const size_t u = static_cast<size_t>(s.fromJunc);
    const size_t v = static_cast<size_t>(s.toJunc);
    if (u == v) {
      primaryLoopCount[u] += 1;
      strands[sIdx].isActive = true;
    } else {
      juncIncidentNonLoop[u].push_back(sIdx);
      juncIncidentNonLoop[v].push_back(sIdx);
      activeNonLoopDeg[u] += 1;
      activeNonLoopDeg[v] += 1;
      strands[sIdx].isActive = true;
    }
  }

  std::vector<size_t> peelQueue;
  peelQueue.reserve(nJuncs);
  for (size_t j = 0; j < nJuncs; ++j) {
    if (activeNonLoopDeg[j] <= 1 && primaryLoopCount[j] == 0) {
      peelQueue.push_back(j);
      juncPeeled[j] = 1;
    }
  }

  size_t qHead = 0;
  while (qHead < peelQueue.size()) {
    const size_t j = peelQueue[qHead++];
    for (const size_t sIdx : juncIncidentNonLoop[j]) {
      if (!strands[sIdx].isActive) {
        continue;
      }
      strands[sIdx].isActive = false;
      const size_t u = static_cast<size_t>(strands[sIdx].fromJunc);
      const size_t v = static_cast<size_t>(strands[sIdx].toJunc);
      const size_t other = (u == j) ? v : u;
      if (activeNonLoopDeg[j] > 0) {
        activeNonLoopDeg[j] -= 1;
      }
      if (activeNonLoopDeg[other] > 0) {
        activeNonLoopDeg[other] -= 1;
        if (activeNonLoopDeg[other] <= 1 && primaryLoopCount[other] == 0 &&
            juncPeeled[other] == 0) {
          peelQueue.push_back(other);
          juncPeeled[other] = 1;
        }
      }
    }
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

  std::vector<IndexedCandidate> deduped;
  deduped.reserve(uniqueCandidates.size());
  for (size_t i = 0; i < uniqueCandidates.size(); ++i) {
    if (i > 0 && uniqueCandidates[i].sortedStrands ==
                   uniqueCandidates[i - 1].sortedStrands) {
      continue;
    }
    deduped.push_back(std::move(uniqueCandidates[i]));
  }

  // Apply GF(2) Minimum Cycle Basis filtering if requested
  std::vector<CandidateCycle> selectedCycles;
  selectedCycles.reserve(deduped.size());
  if (cycleMode == LoopCycleMode::MINIMUM_CYCLE_BASIS) {
    std::unordered_map<size_t, std::vector<size_t>> pivotByStrand;
    for (IndexedCandidate& ic : deduped) {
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
        row = gf2SymmetricDiff(row, it->second);
      }
      if (independent) {
        selectedCycles.push_back(std::move(ic.cycle));
      }
    }
  } else {
    for (IndexedCandidate& ic : deduped) {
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
          for (size_t b = 0; b < nInt; ++b) {
            dst.polygonPts.push_back(s.unwrappedInternalCoords[b] + offset);
            dst.vertexIds.push_back(s.internalVertices[b]);
            dst.segStrandIdx.push_back(k);
          }
          anchorPos += s.deltaR;
        } else {
          const Eigen::Vector3d offset = anchorPos - s.endPos;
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
      std::max(1e-5 * 0.5 * (dst.aabbMax - dst.aabbMin).norm(), 1e-5);
    dst.aabbMin = dst.aabbMin.cwiseMin(dst.centroid);
    dst.aabbMax = dst.aabbMax.cwiseMax(dst.centroid);

    dst.gridHalfExtents = 0.5 * (dst.aabbMax - dst.aabbMin);
    dst.gridCenter = 0.5 * (dst.aabbMin + dst.aabbMax);
    box.handlePBC(dst.gridCenter);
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
  std::vector<uint32_t> bfsVisited(nAtoms, 0);
  uint32_t bfsEpoch = 0;
  std::vector<std::pair<size_t, size_t>> bfsQueue;

  const auto checkVertexPairGraphSep = [&](const size_t u,
                                           const size_t v) -> bool {
    if (cutoffCeil == 0) {
      return u != v;
    }
    if (u == v) {
      return false;
    }
    runBoundedBfs(graph, u, cutoffCeil - 1, bfsVisited, bfsEpoch, bfsQueue);
    return bfsVisited[v] != bfsEpoch;
  };

  auto findClosestBeadPairOnStrands = [&](const size_t s1,
                                          const size_t s2,
                                          const Eigen::Vector3d& shift1To2,
                                          const bool sameImage,
                                          const Eigen::Vector3d& refPt,
                                          size_t& outV1,
                                          size_t& outV2,
                                          double& outDist) -> bool {
    const ReducedStrand& st1 = strands[s1];
    const ReducedStrand& st2 = strands[s2];
    if (st1.internalVertices.empty() || st2.internalVertices.empty()) {
      return false;
    }

    // Order candidate beads by proximity to the piercing point when large
    double bestScore = std::numeric_limits<double>::infinity();
    bool found = false;
    for (size_t i = 0; i < st1.internalVertices.size(); ++i) {
      const size_t v1 = st1.internalVertices[i];
      const Eigen::Vector3d p1 = posOf(v1);
      for (size_t j = 0; j < st2.internalVertices.size(); ++j) {
        const size_t v2 = st2.internalVertices[j];
        if (s1 == s2) {
          if (v1 == v2) {
            continue;
          }
          const double bondDiff =
            std::abs(static_cast<double>(i) - static_cast<double>(j));
          if (sameImage && cutoffCeil > 0 &&
              bondDiff < static_cast<double>(cutoffCeil)) {
            continue;
          }
        }
        Eigen::Vector3d d = posOf(v2) - p1;
        box.handlePBC(d);
        const double dist = d.norm();
        if (upperCutoff > 0.0 && dist > upperCutoff) {
          continue;
        }
        // Small bias toward the piercing point to break ties cleanly
        Eigen::Vector3d dToRef = p1 - refPt;
        box.handlePBC(dToRef);
        const double score = dist + 1e-4 * dToRef.norm();
        if (score < bestScore) {
          if (sameImage && s1 != s2 && !checkVertexPairGraphSep(v1, v2)) {
            continue;
          }
          bestScore = score;
          outV1 = v1;
          outV2 = v2;
          outDist = dist;
          found = true;
        }
      }
    }
    (void)shift1To2;
    return found;
  };

  std::vector<uint32_t> cycleSeen(cycles.size(), 0);
  uint32_t seenEpoch = 0;
  std::vector<size_t> candidateBs;

  for (size_t a = 0; a < cycles.size(); ++a) {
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
      const Eigen::Vector3d diffMin =
        (cycA.aabbMin - cycB.aabbMax).array() - pad;
      const Eigen::Vector3d diffMax =
        (cycA.aabbMax - cycB.aabbMin).array() + pad;
      const Eigen::Vector3d diffCenter = 0.5 * (diffMin + diffMax);
      const Eigen::Vector3d diffHalf = 0.5 * (diffMax - diffMin);
      const Eigen::Vector3d fracCenter = HInv * diffCenter;
      const Eigen::Vector3d fracHalf = absHInv * diffHalf;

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

      for (long int nx = nxMin; nx <= nxMax; ++nx) {
        for (long int ny = nyMin; ny <= nyMax; ++ny) {
          for (long int nz = nzMin; nz <= nzMax; ++nz) {
            if (a == b) {
              if (nx < 0 || (nx == 0 && (ny < 0 || (ny == 0 && nz <= 0)))) {
                continue;
              }
            }
            const Eigen::Vector3d shift =
              H * Eigen::Vector3d(static_cast<double>(nx),
                                  static_cast<double>(ny),
                                  static_cast<double>(nz));
            if ((cycA.aabbMax.array() + pad < (cycB.aabbMin + shift).array())
                  .any() ||
                ((cycB.aabbMax + shift).array() + pad < cycA.aabbMin.array())
                  .any()) {
              continue;
            }

            const bool sameZeroImage = (nx == 0 && ny == 0 && nz == 0);
            const DiskRayEval fwdEval =
              evaluateDiskVsRay(cycA, cycB, shift, sameZeroImage);
            result.nrOfUnsignedIntersections += fwdEval.unsignedCount;

            if (fwdEval.netLk == 0) {
              continue;
            }
            result.nrOfLinkedCyclePairs += 1;

            const DiskRayEval revEval =
              evaluateDiskVsRay(cycB, cycA, -shift, sameZeroImage);

            const int absLk = std::abs(fwdEval.netLk);
            for (size_t hIdx = 0; hIdx < fwdEval.netHits.size(); ++hIdx) {
              const LoopHit& hit = fwdEval.netHits[hIdx];
              size_t s1 = hit.diskStrandIdx;
              size_t s2 = hit.rayStrandIdx;

              // Prefer non-shared strand attribution when reverse disk eval
              // identifies a piercing strand on cycA
              if (sameZeroImage && s1 == s2 && !revEval.netHits.empty()) {
                for (const LoopHit& rh : revEval.netHits) {
                  if (rh.rayStrandIdx != s2) {
                    s1 = rh.rayStrandIdx;
                    break;
                  }
                }
              }

              size_t v1 = 0;
              size_t v2 = 0;
              double dMin = 0.0;
              if (!findClosestBeadPairOnStrands(
                    s1, s2, shift, sameZeroImage, hit.hitPt, v1, v2, dMin)) {
                continue;
              }

              PairKey key;
              if (s1 < s2) {
                key = PairKey{ s1, s2, nx, ny, nz };
              } else if (s2 < s1) {
                std::swap(v1, v2);
                key = PairKey{ s2, s1, -nx, -ny, -nz };
              } else {
                const bool posShift =
                  (nx > 0 || (nx == 0 && (ny > 0 || (ny == 0 && nz >= 0))));
                if (posShift) {
                  key = PairKey{ s1, s2, nx, ny, nz };
                } else {
                  std::swap(v1, v2);
                  key = PairKey{ s1, s2, -nx, -ny, -nz };
                }
              }

              StrandPairGroup& grp = groupedHooks[key];
              grp.maxAbsLk = std::max(grp.maxAbsLk, absLk);
              grp.hooks.push_back(HookCandidate{ v1, v2, dMin, fwdEval.netLk });
            }
          }
        }
      }
    }
  }

  // Emit deduplicated entanglements enforcing unique atom pairing for MEHP
  struct RankedHook
  {
    double dist;
    PairKey key;
    HookCandidate hc;
    bool sameZeroImage;
  };
  std::vector<RankedHook> rankedHooks;
  for (std::pair<const PairKey, StrandPairGroup>& entry : groupedHooks) {
    const PairKey& key = entry.first;
    StrandPairGroup& grp = entry.second;
    const bool sameZeroImage =
      (std::get<2>(key) == 0 && std::get<3>(key) == 0 && std::get<4>(key) == 0);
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
      rankedHooks.push_back(RankedHook{ hc.dist, key, hc, sameZeroImage });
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
      bool foundAlt = false;
      double bestAltDist = std::numeric_limits<double>::infinity();
      for (const size_t cand1 : strands[s1].internalVertices) {
        if (result.atomPairEntanglements.pairOfAtom[cand1] != -1) {
          continue;
        }
        const Eigen::Vector3d p1 = posOf(cand1);
        for (const size_t cand2 : strands[s2].internalVertices) {
          if (cand1 == cand2 ||
              result.atomPairEntanglements.pairOfAtom[cand2] != -1) {
            continue;
          }
          Eigen::Vector3d d = posOf(cand2) - p1;
          box.handlePBC(d);
          const double candDist = d.norm();
          if (upperCutoff > 0.0 && candDist > upperCutoff) {
            continue;
          }
          if (candDist < bestAltDist &&
              (!rh.sameZeroImage || checkVertexPairGraphSep(cand1, cand2))) {
            bestAltDist = candDist;
            v1 = cand1;
            v2 = cand2;
            finalDist = candDist;
            foundAlt = true;
          }
        }
      }
      if (!foundAlt) {
        continue;
      }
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
