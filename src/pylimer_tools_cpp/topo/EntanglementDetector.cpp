#include "EntanglementDetector.h"

#include "../entities/EigenNeighbourList.h"
#include "../entities/Molecule.h"
#include "../entities/Universe.h"
#include "../topo/TopologyCalc.h"
#include "../utils/RandomWalker.h"
#include "../utils/StringUtils.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <list>
#include <map>
#include <numeric>
#include <random>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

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
  StrandTopology buildStrandTopology(const igraph_t& graph,
                                     const std::vector<int>& vertexDegrees)
  {
    const size_t nAtoms = vertexDegrees.size();
    StrandTopology topo;
    topo.strandId.assign(nAtoms, -1);
    topo.posInStrand.assign(nAtoms, 0);
    topo.distToEnd.assign(nAtoms, 0);

    igraph_vector_int_t neighbors;
    igraph_vector_int_init(&neighbors, 8);
    igraph_vector_int_t deg2Neighbors;
    igraph_vector_int_init(&deg2Neighbors, 2);

    // 1. Walk linear strands starting from non-degree-2 vertices
    for (size_t v = 0; v < nAtoms; ++v) {
      if (vertexDegrees[v] == 2) {
        continue;
      }
      REQUIRE_IGRAPH_SUCCESS(igraph_neighbors(&graph,
                                              &neighbors,
                                              static_cast<igraph_integer_t>(v),
                                              IGRAPH_ALL,
                                              IGRAPH_LOOPS_TWICE,
                                              true));
      const igraph_integer_t nDeg = igraph_vector_int_size(&neighbors);
      for (igraph_integer_t k = 0; k < nDeg; ++k) {
        const size_t startNb =
          static_cast<size_t>(igraph_vector_int_get(&neighbors, k));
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
          REQUIRE_IGRAPH_SUCCESS(
            igraph_neighbors(&graph,
                             &deg2Neighbors,
                             static_cast<igraph_integer_t>(curr),
                             IGRAPH_ALL,
                             IGRAPH_LOOPS_TWICE,
                             true));
          const size_t n0 =
            static_cast<size_t>(igraph_vector_int_get(&deg2Neighbors, 0));
          const size_t n1 =
            static_cast<size_t>(igraph_vector_int_get(&deg2Neighbors, 1));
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
        REQUIRE_IGRAPH_SUCCESS(
          igraph_neighbors(&graph,
                           &deg2Neighbors,
                           static_cast<igraph_integer_t>(curr),
                           IGRAPH_ALL,
                           IGRAPH_LOOPS_TWICE,
                           true));
        const size_t n0 =
          static_cast<size_t>(igraph_vector_int_get(&deg2Neighbors, 0));
        const size_t n1 =
          static_cast<size_t>(igraph_vector_int_get(&deg2Neighbors, 1));
        const size_t next =
          (pos == 1) ? ((n0 != curr) ? n0 : n1) : ((n0 != prev) ? n0 : n1);
        prev = curr;
        curr = next;
      }
      topo.strandLength.push_back(pos);
      topo.strandIsRing.push_back(1);
    }

    igraph_vector_int_destroy(&deg2Neighbors);
    igraph_vector_int_destroy(&neighbors);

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
  void runBoundedBfs(const igraph_t& graph,
                     const size_t source,
                     const size_t maxDepth,
                     std::vector<uint32_t>& bfsVisited,
                     uint32_t& bfsEpoch,
                     std::vector<std::pair<size_t, size_t>>& bfsQueue,
                     igraph_vector_int_t& neighbors)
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
      REQUIRE_IGRAPH_SUCCESS(
        igraph_neighbors(&graph,
                         &neighbors,
                         static_cast<igraph_integer_t>(curr),
                         IGRAPH_ALL,
                         IGRAPH_LOOPS_TWICE,
                         true));
      const igraph_integer_t nDeg = igraph_vector_int_size(&neighbors);
      for (igraph_integer_t k = 0; k < nDeg; ++k) {
        const size_t nb =
          static_cast<size_t>(igraph_vector_int_get(&neighbors, k));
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
  igraph_vector_int_t bfsNeighbors;
  if (cutoffCeil > 0) {
    strandTopo = buildStrandTopology(universe.getGraph(), vertexDegrees);
    bfsVisited.assign(universe.getNrOfAtoms(), 0);
    igraph_vector_int_init(&bfsNeighbors, 8);
  }

  std::vector<uint8_t> activeAtoms;
  if (filteringMode != EntanglementFilteringMode::NONE) {
    const std::vector<bool> activeAtomsBool =
      universe.identifyActiveAtoms(crossLinkerType);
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
                runBoundedBfs(universe.getGraph(),
                              u,
                              cutoffCeil - 1,
                              bfsVisited,
                              bfsEpoch,
                              bfsQueue,
                              bfsNeighbors);
                hasBfsForSource = true;
              }
              pathValid = (bfsVisited[v] != bfsEpoch);
            }
          } else if (static_cast<uint64_t>(strandTopo.distToEnd[u]) +
                       static_cast<uint64_t>(strandTopo.distToEnd[v]) <
                     cutoffCeil) {
            if (!hasBfsForSource) {
              runBoundedBfs(universe.getGraph(),
                            u,
                            cutoffCeil - 1,
                            bfsVisited,
                            bfsEpoch,
                            bfsQueue,
                            bfsNeighbors);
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
        pairsOfAtoms.emplace_back(universe.getAtomIdByIdx(atomVertexIdx1),
                                  universe.getAtomIdByIdx(atomVertexIdx2));
      } else if (filteringMode == EntanglementFilteringMode::OMIT_INACTIVE) {
        if (activeAtoms.empty() ||
            (activeAtoms[atomIdx1] != 0 && activeAtoms[atomIdx2] != 0)) {
          pairOfAtom[atomIdx2] = static_cast<long int>(pairsOfAtoms.size());
          pairOfAtom[atomIdx1] = static_cast<long int>(pairsOfAtoms.size());
          pairsOfAtoms.emplace_back(universe.getAtomIdByIdx(atomVertexIdx1),
                                    universe.getAtomIdByIdx(atomVertexIdx2));
        } else {
          pairOfAtom[atomIdx2] = -2;
          pairOfAtom[atomIdx1] = -2;
        }
      } else { // NONE
        pairOfAtom[atomIdx2] = static_cast<long int>(pairsOfAtoms.size());
        pairOfAtom[atomIdx1] = static_cast<long int>(pairsOfAtoms.size());
        pairsOfAtoms.emplace_back(universe.getAtomIdByIdx(atomVertexIdx1),
                                  universe.getAtomIdByIdx(atomVertexIdx2));
      }

      vertexIsEligible[atomIdx2] = 0;
      numEntanglementsSampled += 1;
      numLinksFoundInIteration += 1;

      const size_t targetCount =
        (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
          ? pairsOfAtoms.size()
          : numEntanglementsSampled;
      if (targetCount >= nrOfEntanglementsToSample) {
        break;
      }
    }

    const size_t targetCount =
      (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
        ? pairsOfAtoms.size()
        : numEntanglementsSampled;
    if (targetCount >= nrOfEntanglementsToSample) {
      break;
    }
  } while (((filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
              ? pairsOfAtoms.size() < minimumNrOfEntanglements
              : numEntanglementsSampled < minimumNrOfEntanglements) &&
           numLinksFoundInIteration > 0);

  for (long int& i : pairOfAtom) {
    if (i == -2) {
      i = -1;
    }
  }

  if (cutoffCeil > 0) {
    igraph_vector_int_destroy(&bfsNeighbors);
  }

  AtomPairEntanglements result;
  result.pairsOfAtoms = pairsOfAtoms;
  result.pairOfAtom = pairOfAtom;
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

  struct StrandBoundingBox
  {
    Eigen::Vector3d center = Eigen::Vector3d::Zero();
    Eigen::Vector3d halfExtents = Eigen::Vector3d::Zero();
    double radius = 0.0;
    uint64_t seed = 0;
    uint32_t nInternalBeads = 0;
    uint32_t firstBeadOffset = 0;
    uint32_t nBonds = 1;
    bool isPrimaryLoop = false;
    bool isIgnored = false;
  };

  inline bool isAABBWithinCutoff(const Eigen::Vector3d& point,
                                 const Eigen::Vector3d& aabbCenter,
                                 const Eigen::Vector3d& aabbHalfExtents,
                                 const pylimer_tools::entities::Box& box,
                                 const double cutoff)
  {
    Eigen::Vector3d delta = aabbCenter - point;
    box.handlePBC(delta);
    double distSq = 0.0;
    for (int d = 0; d < 3; ++d) {
      const double excess = std::abs(delta[d]) - aabbHalfExtents[d];
      if (excess > 0.0) {
        distSq += excess * excess;
      }
    }
    return distSq <= cutoff * cutoff;
  }

  /**
   * @brief Bead-budgeted LRU cache for regenerated strand coordinates.
   */
  class StrandCache
  {
  public:
    explicit StrandCache(const size_t maxBeads = 250000)
      : maxBeads_(std::max<size_t>(1, maxBeads))
    {
    }

    template<typename Generator>
    const Eigen::VectorXd& get(const size_t strandIdx, Generator&& gen)
    {
      const auto it = indexMap_.find(strandIdx);
      if (it != indexMap_.end()) {
        if (it->second != entries_.begin()) {
          entries_.splice(entries_.begin(), entries_, it->second);
        }
        return entries_.front().coords;
      }
      Eigen::VectorXd coords = gen();
      const size_t nBeads = static_cast<size_t>(coords.size() / 3);
      while (cachedBeads_ + nBeads > maxBeads_ && !entries_.empty()) {
        cachedBeads_ -= static_cast<size_t>(entries_.back().coords.size() / 3);
        indexMap_.erase(entries_.back().strandIdx);
        entries_.pop_back();
      }
      cachedBeads_ += nBeads;
      entries_.push_front(Entry{ strandIdx, std::move(coords) });
      indexMap_[strandIdx] = entries_.begin();
      return entries_.front().coords;
    }

    void putIfFits(const size_t strandIdx, Eigen::VectorXd&& coords)
    {
      if (indexMap_.find(strandIdx) != indexMap_.end()) {
        return;
      }
      const size_t nBeads = static_cast<size_t>(coords.size() / 3);
      if (cachedBeads_ + nBeads > maxBeads_) {
        return;
      }
      cachedBeads_ += nBeads;
      entries_.push_front(Entry{ strandIdx, std::move(coords) });
      indexMap_[strandIdx] = entries_.begin();
    }

  private:
    struct Entry
    {
      size_t strandIdx;
      Eigen::VectorXd coords;
    };
    size_t maxBeads_;
    size_t cachedBeads_ = 0;
    std::list<Entry> entries_;
    std::unordered_map<size_t, std::list<Entry>::iterator> indexMap_;
  };

  /**
   * @brief Periodic 3D spatial grid storing strand indices in all cells
   *        overlapped by each strand's padded AABB using flat 2-pass CSR
   *        storage and shear-aware coordinate mapping.
   *
   * Eliminates global max-radius sensitivity, inner-vector heap fragmentation,
   * and small-box 1x1x1 bucket collapse: a point query only inspects the single
   * cell containing the point.
   */
  class StrandSpatialGrid
  {
  public:
    struct CellSlice
    {
      const size_t* ptr = nullptr;
      size_t count = 0;
      [[nodiscard]] const size_t* begin() const noexcept { return ptr; }
      [[nodiscard]] const size_t* end() const noexcept { return ptr + count; }
    };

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

    size_t cellIndexForPoint(const Eigen::Vector3d& pt) const
    {
      Eigen::Array3d frac = (HredInv_ * (pt - origin_)).array();
      frac -= frac.floor();
      size_t idx[3];
      for (int d = 0; d < 3; ++d) {
        const long int raw = static_cast<long int>(
          std::floor(frac[d] * static_cast<double>(nCells_[d])));
        idx[d] = static_cast<size_t>(
          std::clamp<long int>(raw, 0, static_cast<long int>(nCells_[d]) - 1));
      }
      return flatIndex(idx[0], idx[1], idx[2]);
    }

    CellSlice queryPoint(const Eigen::Vector3d& pt) const
    {
      const size_t c = cellIndexForPoint(pt);
      const size_t start = cellOffsets_[c];
      const size_t end = cellOffsets_[c + 1];
      return CellSlice{ flatEntries_.data() + start, end - start };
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

    size_t numCells() const { return totalCells_; }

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
  const double beadDist = cu.beadDistanceInStrand.size() > strandIdx
                            ? cu.beadDistanceInStrand[strandIdx]
                            : 1.0;
  const double meanSqDist =
    cu.meanSquaredBeadDistanceInStrand.size() > strandIdx
      ? cu.meanSquaredBeadDistanceInStrand[strandIdx]
      : 1.0;

  std::mt19937 strandRng(static_cast<std::mt19937::result_type>(strandSeed));
  const long int from = cu.strandFrom[strandIdx];
  const long int to = cu.strandTo[strandIdx];

  if (from >= 0 && to >= 0) {
    const size_t fromIdx = static_cast<size_t>(from);
    const size_t toIdx = static_cast<size_t>(to);
    const Eigen::Vector3d rFrom(
      cu.xlinkX[fromIdx], cu.xlinkY[fromIdx], cu.xlinkZ[fromIdx]);
    const Eigen::Vector3d rTo(
      cu.xlinkX[toIdx], cu.xlinkY[toIdx], cu.xlinkZ[toIdx]);
    Eigen::VectorXd positions = pylimer_tools::utils::doRandomWalkChainFromTo(
      box, rFrom, rTo, nBeads, beadDist, meanSqDist, strandRng, true);
    if (nMcSteps > 0) {
      pylimer_tools::sim::equilibrateChainWithMC(positions,
                                                 meanSqDist,
                                                 strandRng,
                                                 true,
                                                 true,
                                                 static_cast<size_t>(nMcSteps));
    }
    return positions.segment(3, 3 * nBeads);
  } else if (from >= 0 || to >= 0) {
    const size_t anchor = static_cast<size_t>(from >= 0 ? from : to);
    const Eigen::Vector3d rAnchor(
      cu.xlinkX[anchor], cu.xlinkY[anchor], cu.xlinkZ[anchor]);
    Eigen::VectorXd positions = pylimer_tools::utils::doRandomWalkChain(
      nBeads, beadDist, meanSqDist, strandRng);
    if (nMcSteps > 0) {
      pylimer_tools::sim::equilibrateChainWithMC(positions,
                                                 meanSqDist,
                                                 strandRng,
                                                 true,
                                                 false,
                                                 static_cast<size_t>(nMcSteps));
    }
    positions.reshaped(3, nBeads).colwise() += rAnchor;
    return positions;
  } else {
    std::uniform_real_distribution<double> distUnit(0.0, 1.0);
    const Eigen::Vector3d rFrom = box.fromFractional(Eigen::Vector3d(
      distUnit(strandRng), distUnit(strandRng), distUnit(strandRng)));
    Eigen::VectorXd positions = pylimer_tools::utils::doRandomWalkChain(
      nBeads, beadDist, meanSqDist, strandRng);
    if (nMcSteps > 0) {
      pylimer_tools::sim::equilibrateChainWithMC(positions,
                                                 meanSqDist,
                                                 strandRng,
                                                 true,
                                                 false,
                                                 static_cast<size_t>(nMcSteps));
    }
    positions.reshaped(3, nBeads).colwise() += rFrom;
    return positions;
  }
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

  std::vector<StrandBoundingBox> bboxes(nStrands);
  std::vector<size_t> strandInternalOffset(nStrands + 1, 0);
  StrandCache cache(250000);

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

    bboxes[s].seed = strandSeeds[s];
    bboxes[s].nInternalBeads = static_cast<uint32_t>(nInternalBeads);
    bboxes[s].firstBeadOffset = static_cast<uint32_t>(firstBeadOffset);
    bboxes[s].nBonds = static_cast<uint32_t>(nBonds);
    bboxes[s].isPrimaryLoop = (from >= 0 && from == to);
    bboxes[s].isIgnored = strandIsIgnored[s];

    const bool ignoreInOffset =
      (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT &&
       strandIsIgnored[s]) ||
      nInternalBeads <= 0;
    strandInternalOffset[s + 1] =
      strandInternalOffset[s] +
      (ignoreInOffset ? 0 : static_cast<size_t>(nInternalBeads));

    if (ignoreInOffset) {
      continue;
    }

    Eigen::VectorXd coords = sampleStrandBeadsOnDemand(
      box, crosslinkerUniverse, s, strandSeeds[s], nMcSteps);
    if (coords.size() < 3 * nBeads) {
      continue;
    }

    const auto beadBlock =
      coords.segment(3 * firstBeadOffset, 3 * nInternalBeads)
        .reshaped(3, nInternalBeads);
    const Eigen::Vector3d minCoord = beadBlock.rowwise().minCoeff();
    const Eigen::Vector3d maxCoord = beadBlock.rowwise().maxCoeff();

    Eigen::Vector3d unwrappedCenter = 0.5 * (minCoord + maxCoord);
    bboxes[s].halfExtents = 0.5 * (maxCoord - minCoord);
    bboxes[s].center = unwrappedCenter;
    box.handlePBC(bboxes[s].center);
    bboxes[s].radius = bboxes[s].halfExtents.norm();
    cache.putIfFits(s, std::move(coords));
  }

  const size_t totalInternalBeads = strandInternalOffset[nStrands];
  if (totalInternalBeads < 2) {
    return result;
  }

  // Build spatial grid over strand AABBs using median radius for cell sizing
  std::vector<double> activeRadii;
  activeRadii.reserve(nStrands);
  for (size_t s = 0; s < nStrands; ++s) {
    if (bboxes[s].nInternalBeads == 0 ||
        (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT &&
         bboxes[s].isIgnored)) {
      continue;
    }
    activeRadii.push_back(bboxes[s].radius);
  }
  double medianRadius = 0.0;
  if (!activeRadii.empty()) {
    const size_t midIdx = activeRadii.size() / 2;
    std::nth_element(activeRadii.begin(),
                     activeRadii.begin() + static_cast<std::ptrdiff_t>(midIdx),
                     activeRadii.end());
    medianRadius = activeRadii[midIdx];
  }
  StrandSpatialGrid strandGrid(box, 2.0 * medianRadius + upperCutoff, nStrands);
  std::vector<size_t> strandCell(nStrands, 0);
  for (size_t s = 0; s < nStrands; ++s) {
    if (bboxes[s].nInternalBeads == 0 ||
        (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT &&
         bboxes[s].isIgnored)) {
      continue;
    }
    strandGrid.insertAABB(
      s, bboxes[s].center, bboxes[s].halfExtents, upperCutoff);
    strandCell[s] = strandGrid.cellIndexForPoint(bboxes[s].center);
  }
  strandGrid.finalize();

  std::vector<uint8_t> beadIsPaired(totalInternalBeads, 0);
  std::vector<size_t> candidateOrder;
  candidateOrder.reserve(totalInternalBeads);

  struct BatchCandidate
  {
    size_t cellIdx;
    size_t strandIdx;
    size_t beadIdx;
    size_t globalIdx;
  };
  std::vector<BatchCandidate> batchCandidates;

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

  struct PartnerCandidate
  {
    size_t strandIdx;
    size_t beadIdx;
    size_t globalIdx;
    Eigen::Vector3d delta;
  };
  std::vector<PartnerCandidate> candidatePartners;
  candidatePartners.reserve(32);

  size_t numEntanglementsSampled = 0;
  size_t numLinksFoundInIteration = 0;

  do {
    numLinksFoundInIteration = 0;
    // Shuffle all unpaired beads globally so every spatial region is sampled
    // uniformly, then process in batches bounded by remainingNeeded and sorted
    // by spatial cell so nearby strands stay hot in the LRU cache.
    candidateOrder.clear();
    for (size_t g = 0; g < totalInternalBeads; ++g) {
      if (!beadIsPaired[g]) {
        candidateOrder.push_back(g);
      }
    }
    std::ranges::shuffle(candidateOrder, masterRng);

    for (size_t candidatePos = 0; candidatePos < candidateOrder.size();) {
      const size_t currentTargetCount =
        (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
          ? result.size()
          : numEntanglementsSampled;
      if (currentTargetCount >= nrOfEntanglementsToSample) {
        break;
      }
      const size_t remainingNeeded =
        nrOfEntanglementsToSample - currentTargetCount;
      const size_t batchEnd =
        std::min(candidateOrder.size(), candidatePos + remainingNeeded);

      batchCandidates.clear();
      batchCandidates.reserve(batchEnd - candidatePos);
      for (size_t idx = candidatePos; idx < batchEnd; ++idx) {
        const size_t g1 = candidateOrder[idx];
        if (beadIsPaired[g1]) {
          continue;
        }
        const std::vector<size_t>::const_iterator it1 =
          std::upper_bound(
            strandInternalOffset.cbegin(), strandInternalOffset.cend(), g1) -
          1;
        const size_t s1 = static_cast<size_t>(
          std::distance(strandInternalOffset.cbegin(), it1));
        const size_t m1 = g1 - *it1;
        batchCandidates.push_back(BatchCandidate{ strandCell[s1], s1, m1, g1 });
      }
      candidatePos = batchEnd;

      std::sort(batchCandidates.begin(),
                batchCandidates.end(),
                [](const BatchCandidate& a, const BatchCandidate& b) {
                  if (a.cellIdx != b.cellIdx) {
                    return a.cellIdx < b.cellIdx;
                  }
                  return a.strandIdx < b.strandIdx;
                });

      for (const BatchCandidate& cand : batchCandidates) {
        const size_t g1 = cand.globalIdx;
        if (beadIsPaired[g1]) {
          continue;
        }
        const size_t s1 = cand.strandIdx;
        const size_t m1 = cand.beadIdx;
        const size_t firstOffset1 =
          static_cast<size_t>(bboxes[s1].firstBeadOffset);
        const size_t k1 = firstOffset1 + m1;
        const size_t baseOffset1 = strandInternalOffset[s1];

        const Eigen::VectorXd& coords1 = cache.get(s1, [&]() {
          return sampleStrandBeadsOnDemand(
            box, crosslinkerUniverse, s1, strandSeeds[s1], nMcSteps);
        });
        const Eigen::Vector3d r1 =
          coords1.segment<3>(static_cast<Eigen::Index>(3 * k1));
        Eigen::Vector3d r1Wrapped = r1;
        box.handlePBC(r1Wrapped);

        candidatePartners.clear();

        // 1. Same-strand candidate beads
        const size_t nInternalBeads1 =
          static_cast<size_t>(bboxes[s1].nInternalBeads);
        for (size_t m2 = 0; m2 < nInternalBeads1; ++m2) {
          if (m1 == m2) {
            continue;
          }
          if (sameStrandCutoff > 0.0) {
            double bondDist =
              std::abs(static_cast<double>(m1) - static_cast<double>(m2));
            if (bboxes[s1].isPrimaryLoop) {
              bondDist = std::min(
                bondDist, static_cast<double>(bboxes[s1].nBonds) - bondDist);
            }
            if (bondDist < sameStrandCutoff) {
              continue;
            }
          }
          const size_t g2 = baseOffset1 + m2;
          if (beadIsPaired[g2]) {
            continue;
          }
          const Eigen::Vector3d r2 = coords1.segment<3>(
            static_cast<Eigen::Index>(3 * (firstOffset1 + m2)));
          Eigen::Vector3d delta = r2 - r1;
          box.handlePBC(delta);
          const double d2 = delta.squaredNorm();
          if (d2 <= upperCutoff * upperCutoff &&
              d2 >= lowerCutoff * lowerCutoff) {
            candidatePartners.push_back({ s1, m2, g2, delta });
          }
        }

        // 2. Different-strand candidate beads
        const StrandSpatialGrid::CellSlice nearbyStrands =
          strandGrid.queryPoint(r1Wrapped);

        for (const size_t s2 : nearbyStrands) {
          if (s2 == s1 ||
              (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT &&
               bboxes[s2].isIgnored) ||
              bboxes[s2].nInternalBeads == 0) {
            continue;
          }
          if (!isAABBWithinCutoff(r1Wrapped,
                                  bboxes[s2].center,
                                  bboxes[s2].halfExtents,
                                  box,
                                  upperCutoff)) {
            continue;
          }

          const Eigen::VectorXd& coords2 = cache.get(s2, [&]() {
            return sampleStrandBeadsOnDemand(
              box, crosslinkerUniverse, s2, strandSeeds[s2], nMcSteps);
          });
          const size_t nInternalBeads2 =
            static_cast<size_t>(bboxes[s2].nInternalBeads);
          const size_t firstOffset2 =
            static_cast<size_t>(bboxes[s2].firstBeadOffset);
          const size_t baseOffset2 = strandInternalOffset[s2];

          for (size_t m2 = 0; m2 < nInternalBeads2; ++m2) {
            const size_t g2 = baseOffset2 + m2;
            if (beadIsPaired[g2]) {
              continue;
            }
            const Eigen::Vector3d r2 = coords2.segment<3>(
              static_cast<Eigen::Index>(3 * (firstOffset2 + m2)));
            Eigen::Vector3d delta = r2 - r1;
            box.handlePBC(delta);
            const double d2 = delta.squaredNorm();
            if (d2 <= upperCutoff * upperCutoff &&
                d2 >= lowerCutoff * lowerCutoff) {
              candidatePartners.push_back({ s2, m2, g2, delta });
            }
          }
        }

        if (candidatePartners.empty()) {
          beadIsPaired[g1] = 1;
          continue;
        }

        const size_t chosenIdx = std::uniform_int_distribution<size_t>{
          0, candidatePartners.size() - 1
        }(masterRng);
        const PartnerCandidate& chosen = candidatePartners[chosenIdx];

        beadIsPaired[g1] = 1;
        beadIsPaired[chosen.globalIdx] = 1;

        if (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT ||
            filteringMode == EntanglementFilteringMode::NONE ||
            (!strandIsIgnored[s1] && !strandIsIgnored[chosen.strandIdx])) {
          const size_t s2 = chosen.strandIdx;
          const size_t m2 = chosen.beadIdx;
          const size_t k2 =
            static_cast<size_t>(bboxes[s2].firstBeadOffset) + m2;
          result.strandIdx1.push_back(s1);
          result.strandIdx2.push_back(s2);
          result.alpha1.push_back(static_cast<double>(m1 + 1) /
                                  static_cast<double>(bboxes[s1].nBonds));
          result.alpha2.push_back(static_cast<double>(m2 + 1) /
                                  static_cast<double>(bboxes[s2].nBonds));
          result.beadIdx1.push_back(k1);
          result.beadIdx2.push_back(k2);

          const Eigen::Vector3d pos1 = r1;
          const Eigen::Vector3d pos2 = r1 + chosen.delta;
          Eigen::Vector3d mid = r1 + 0.5 * chosen.delta;
          box.handlePBC(mid);
          sampledPos1.push_back(pos1);
          sampledPos2.push_back(pos2);
          sampledMidpoints.push_back(mid);
        }

        numEntanglementsSampled += 1;
        numLinksFoundInIteration += 1;

        const size_t targetCount =
          (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
            ? result.size()
            : numEntanglementsSampled;
        if (targetCount >= nrOfEntanglementsToSample) {
          break;
        }
      }
    }

    const size_t targetCount =
      (filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
        ? result.size()
        : numEntanglementsSampled;
    if (targetCount >= nrOfEntanglementsToSample) {
      break;
    }
  } while (((filteringMode == EntanglementFilteringMode::PRUNE_UPFRONT)
              ? result.size() < minimumNrOfEntanglements
              : numEntanglementsSampled < minimumNrOfEntanglements) &&
           numLinksFoundInIteration > 0);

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
  const igraph_t& graph = universe.getGraph();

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

  igraph_inclist_t inclist;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_inclist_init(&graph, &inclist, IGRAPH_ALL, IGRAPH_LOOPS_TWICE));

  std::vector<uint8_t> edgeVisited(nBonds, 0);
  std::vector<ReducedStrand> strands;
  strands.reserve(juncToVertex.size() * 2 + 16);

  const auto posOf = [&coords](const size_t v) -> Eigen::Vector3d {
    return coords.segment<3>(static_cast<Eigen::Index>(3 * v));
  };

  // Phase 1a: Walk strands incident to junctions
  for (size_t jIdx = 0; jIdx < nJuncs; ++jIdx) {
    const size_t startV = juncToVertex[jIdx];
    const igraph_vector_int_t* incEdges =
      igraph_inclist_get(&inclist, static_cast<igraph_integer_t>(startV));
    const igraph_integer_t deg = igraph_vector_int_size(incEdges);

    for (igraph_integer_t k = 0; k < deg; ++k) {
      const igraph_integer_t eId = igraph_vector_int_get(incEdges, k);
      if (edgeVisited[static_cast<size_t>(eId)] != 0) {
        continue;
      }
      edgeVisited[static_cast<size_t>(eId)] = 1;

      const size_t eFrom = static_cast<size_t>(IGRAPH_FROM(&graph, eId));
      const size_t eTo = static_cast<size_t>(IGRAPH_TO(&graph, eId));
      size_t prevV = startV;
      size_t currV = (eFrom == startV) ? eTo : eFrom;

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

        const igraph_vector_int_t* currEdges =
          igraph_inclist_get(&inclist, static_cast<igraph_integer_t>(currV));
        const igraph_integer_t currDeg = igraph_vector_int_size(currEdges);
        igraph_integer_t nextEdge = -1;
        for (igraph_integer_t m = 0; m < currDeg; ++m) {
          const igraph_integer_t candE = igraph_vector_int_get(currEdges, m);
          if (edgeVisited[static_cast<size_t>(candE)] == 0) {
            nextEdge = candE;
            break;
          }
        }
        if (nextEdge < 0) {
          // Dangling end (degree 1)
          break;
        }
        edgeVisited[static_cast<size_t>(nextEdge)] = 1;
        const size_t nFrom = static_cast<size_t>(IGRAPH_FROM(&graph, nextEdge));
        const size_t nTo = static_cast<size_t>(IGRAPH_TO(&graph, nextEdge));
        const size_t nextV = (nFrom == currV) ? nTo : nFrom;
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
    const igraph_vector_int_t* startEdges =
      igraph_inclist_get(&inclist, static_cast<igraph_integer_t>(v));
    igraph_integer_t firstEdge = -1;
    for (igraph_integer_t k = 0; k < igraph_vector_int_size(startEdges); ++k) {
      const igraph_integer_t candE = igraph_vector_int_get(startEdges, k);
      if (edgeVisited[static_cast<size_t>(candE)] == 0) {
        firstEdge = candE;
        break;
      }
    }
    if (firstEdge < 0) {
      continue;
    }

    // Only collect pure degree-2 closed rings (ignore free linear chains)
    std::vector<size_t> ringVerts;
    bool isPureRing = true;
    size_t currV = v;
    igraph_integer_t currEdge = firstEdge;
    while (currEdge >= 0) {
      edgeVisited[static_cast<size_t>(currEdge)] = 1;
      ringVerts.push_back(currV);
      const size_t eFrom = static_cast<size_t>(IGRAPH_FROM(&graph, currEdge));
      const size_t eTo = static_cast<size_t>(IGRAPH_TO(&graph, currEdge));
      const size_t nextV = (eFrom == currV) ? eTo : eFrom;
      if (vertexDegrees[nextV] != 2) {
        isPureRing = false;
      }
      if (nextV == v) {
        break;
      }
      const igraph_vector_int_t* nextEdges =
        igraph_inclist_get(&inclist, static_cast<igraph_integer_t>(nextV));
      igraph_integer_t foundNext = -1;
      for (igraph_integer_t k = 0; k < igraph_vector_int_size(nextEdges); ++k) {
        const igraph_integer_t candE = igraph_vector_int_get(nextEdges, k);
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
      const igraph_vector_int_t* lastEdges = igraph_inclist_get(
        &inclist, static_cast<igraph_integer_t>(ringVerts.back()));
      bool closedToStart = false;
      for (igraph_integer_t k = 0; k < igraph_vector_int_size(lastEdges); ++k) {
        const igraph_integer_t candE = igraph_vector_int_get(lastEdges, k);
        const size_t eFrom = static_cast<size_t>(IGRAPH_FROM(&graph, candE));
        const size_t eTo = static_cast<size_t>(IGRAPH_TO(&graph, candE));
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

  igraph_inclist_destroy(&inclist);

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
  igraph_vector_int_t bfsNeighbors;
  igraph_vector_int_init(&bfsNeighbors, 8);

  const auto checkVertexPairGraphSep = [&](const size_t u,
                                           const size_t v) -> bool {
    if (cutoffCeil == 0) {
      return u != v;
    }
    if (u == v) {
      return false;
    }
    runBoundedBfs(
      graph, u, cutoffCeil - 1, bfsVisited, bfsEpoch, bfsQueue, bfsNeighbors);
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
      static_cast<size_t>(
        universe.getAtomIdByIdx(static_cast<igraph_integer_t>(v1))),
      static_cast<size_t>(
        universe.getAtomIdByIdx(static_cast<igraph_integer_t>(v2))));
    result.strandIdx1.push_back(s1);
    result.strandIdx2.push_back(s2);
    result.linkingNumbers.push_back(rh.hc.lk);
    result.minPairDistances.push_back(finalDist);
  }

  igraph_vector_int_destroy(&bfsNeighbors);
  return result;
}
}
