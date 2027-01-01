#include "MEHPNetwork.h"
#include "MEHPNetworkInternal.h"

#include "../entities/Atom.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <numeric>
#include <stack>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pylimer_tools::sim::mehp {

using detail::getNrOfInteriorAtoms;
using detail::populateBoxMetadata;
using detail::recomputeStrandPartitionsFromContourLengths;

namespace {

  /**
   * @brief Remove all polymer primary loop strands (along with attached
   * entanglement coupling springs), preserving existing crosslink node indices.
   */
  void removePrimaryLoopStrandsInternal(MEHPNetwork& net)
  {
    std::vector<size_t> springsToRemove;
    for (size_t strandIdx = 0; strandIdx < net.nrOfStrands; ++strandIdx) {
      if (net.isEntanglementStrand(strandIdx) ||
          !net.isLoopingStrand(strandIdx)) {
        continue;
      }
      for (const size_t spIdx : net.springIndicesOfStrand[strandIdx]) {
        springsToRemove.push_back(spIdx);
      }
      pylimer_tools::utils::append(
        springsToRemove, net.getEntanglementSpringsAtStrand(strandIdx));
      net.omitAtomsAtLink(net.linkIndicesOfStrand[strandIdx].front(),
                          getNrOfInteriorAtoms(net, strandIdx));
    }
    if (!springsToRemove.empty()) {
      net.removeSprings(springsToRemove, false, nullptr);
    }
  }

  struct StrandEndpointSummary
  {
    size_t nCrosslinks = 0;
    size_t nDanglingEnds = 0;
    size_t nFreeEnds = 0;
    size_t nrOfOmittedAtoms = 0;
    std::vector<size_t> includedStrandIndices;
    std::vector<size_t> danglingEndPartners;
    std::vector<int> danglingEndTypes;
    std::vector<int> freeEndTypes;
  };

  int getStrandBeadType(const CrosslinkerUniverse& cu,
                        const size_t rawStrandIdx)
  {
    if (rawStrandIdx < cu.strandBeadType.size()) {
      return cu.strandBeadType[rawStrandIdx];
    }
    return 1;
  }

  /**
   * @brief Remove the free chains of a network without entanglements, where
   * they carry no stress. Their atoms remain accounted for in
   * `nrOfOmittedAtoms`.
   */
  void removeFreeChains(MEHPNetwork& net, const int crossLinkerType)
  {
    const auto isFreeEnd = [&](const size_t linkIdx) {
      return net.strandIndicesOfLink[linkIdx].size() == 1 &&
             net.oldAtomTypes[static_cast<Eigen::Index>(linkIdx)] !=
               crossLinkerType;
    };
    std::vector<size_t> springsToRemove;
    for (size_t s = 0; s < net.nrOfStrands; ++s) {
      const size_t endA = net.linkIndicesOfStrand[s].front();
      const size_t endB = net.linkIndicesOfStrand[s].back();
      if (endA != endB && isFreeEnd(endA) && isFreeEnd(endB)) {
        pylimer_tools::utils::append(springsToRemove,
                                     net.springIndicesOfStrand[s]);
        net.nrOfOmittedAtoms += static_cast<size_t>(std::llround(
          net.strandContourLength[static_cast<Eigen::Index>(s)] + 1.0));
      }
    }
    net.removeSprings(springsToRemove, true, nullptr);
  }

  StrandEndpointSummary collectIncludedStrands(const CrosslinkerUniverse& cu,
                                               const bool includeDanglingChains,
                                               const bool includeFreeChains)
  {
    StrandEndpointSummary summary;
    summary.nCrosslinks = cu.xlinkTypes.size();
    const size_t nRawStrands = cu.strandFrom.size();

    INVALIDARG_EXP_IFN(cu.xlinkX.size() == summary.nCrosslinks &&
                         cu.xlinkY.size() == summary.nCrosslinks &&
                         cu.xlinkZ.size() == summary.nCrosslinks,
                       "Crosslinker coordinate arrays in CrosslinkerUniverse "
                       "have mismatched sizes.");
    INVALIDARG_EXP_IFN(
      cu.strandTo.size() == nRawStrands &&
        cu.beadsInStrand.size() == nRawStrands,
      "Strand arrays in CrosslinkerUniverse have mismatched sizes.");

    summary.includedStrandIndices.reserve(nRawStrands);
    for (size_t s = 0; s < nRawStrands; ++s) {
      const long int fromXl = cu.strandFrom[s];
      const long int toXl = cu.strandTo[s];

      if (fromXl >= 0 && toXl >= 0) {
        INVALIDARG_EXP_IFN(static_cast<size_t>(fromXl) < summary.nCrosslinks &&
                             static_cast<size_t>(toXl) < summary.nCrosslinks,
                           "CrosslinkerUniverse strand references out-of-range "
                           "crosslink index.");
        summary.includedStrandIndices.push_back(s);
      } else if (fromXl >= 0 || toXl >= 0) {
        const long int partner = (fromXl >= 0) ? fromXl : toXl;
        INVALIDARG_EXP_IFN(static_cast<size_t>(partner) < summary.nCrosslinks,
                           "CrosslinkerUniverse dangling strand references "
                           "out-of-range crosslink.");
        if (includeDanglingChains) {
          summary.includedStrandIndices.push_back(s);
          summary.danglingEndPartners.push_back(static_cast<size_t>(partner));
          summary.danglingEndTypes.push_back(getStrandBeadType(cu, s));
          summary.nDanglingEnds += 1;
        }
      } else {
        if (!includeFreeChains) {
          summary.nrOfOmittedAtoms +=
            static_cast<size_t>(std::max(0, cu.beadsInStrand[s]));
        } else {
          summary.includedStrandIndices.push_back(s);
          const int bType = getStrandBeadType(cu, s);
          summary.freeEndTypes.push_back(bType);
          summary.freeEndTypes.push_back(bType);
          summary.nFreeEnds += 2;
        }
      }
    }
    return summary;
  }

} // namespace

// =============================================================================
// Network Builders
// =============================================================================

MEHPNetwork
MEHPNetwork::fromUniverse(
  const pylimer_tools::entities::Universe& universe,
  const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements&
    entanglements,
  const int crossLinkerType,
  const EntanglementMode entanglementMode,
  const bool keep2FunctionalCrosslinkers,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  MEHPNetwork net;
  populateBoxMetadata(net, universe.getBox());
  net.assumeBoxLargeEnough = assumeBoxLargeEnough;
  net.assumeComplete = false;

  const size_t nAtoms = universe.getNrOfAtoms();
  if (nAtoms == 0) {
    net.extractUniverseMetadata(universe);
    net.validate();
    return net;
  }

  std::vector<std::pair<size_t, size_t>> pairsOfAtoms;
  std::vector<long int> pairOfAtom(nAtoms, -1);

  if (entanglementMode != EntanglementMode::NONE) {
    pairsOfAtoms = entanglements.pairsOfAtoms;
    if (entanglements.pairOfAtom.size() == nAtoms) {
      pairOfAtom = entanglements.pairOfAtom;
    } else if (entanglements.pairOfAtom.empty() && !pairsOfAtoms.empty()) {
      for (size_t pairIdx = 0; pairIdx < pairsOfAtoms.size(); ++pairIdx) {
        INVALIDARG_EXP_IFN(
          pairsOfAtoms[pairIdx].first != pairsOfAtoms[pairIdx].second,
          "Entanglement atom pairs cannot pair an atom with itself.");
        const size_t fstV = static_cast<size_t>(
          universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
            pairsOfAtoms[pairIdx].first)));
        const size_t sndV = static_cast<size_t>(
          universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
            pairsOfAtoms[pairIdx].second)));
        INVALIDARG_EXP_IFN(pairOfAtom[fstV] < 0 && pairOfAtom[sndV] < 0,
                           "Duplicate atom in entanglement pairsOfAtoms.");
        pairOfAtom[fstV] = static_cast<long int>(pairIdx);
        pairOfAtom[sndV] = static_cast<long int>(pairIdx);
      }
    } else {
      INVALIDARG_EXP_IFN(
        entanglements.pairOfAtom.size() == nAtoms ||
          (entanglements.pairOfAtom.empty() && pairsOfAtoms.empty()),
        "Entanglement pairOfAtom length must match universe atom count.");
    }
  }

  const pylimer_tools::entities::BondGraph& graph = universe.graph();
  const std::vector<int> vertexDegrees = universe.getVertexDegrees();
  const std::vector<int> atomTypes = universe.getPropertyValues<int>("type");
  const std::vector<pylimer_tools::entities::AtomId> atomIds =
    universe.getPropertyValues<pylimer_tools::entities::AtomId>("id");
  assert(vertexDegrees.size() == nAtoms);
  assert(atomTypes.size() == nAtoms);
  assert(atomIds.size() == nAtoms);

  // Pre-resolve atom pair IDs -> vertex indices once before DFS
  std::vector<std::pair<size_t, size_t>> pairVertices;
  pairVertices.reserve(pairsOfAtoms.size());
  for (size_t pairIdx = 0; pairIdx < pairsOfAtoms.size(); ++pairIdx) {
    INVALIDARG_EXP_IFN(
      pairsOfAtoms[pairIdx].first != pairsOfAtoms[pairIdx].second,
      "Entanglement atom pairs cannot pair an atom with itself.");
    const size_t fstV = static_cast<size_t>(
      universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
        pairsOfAtoms[pairIdx].first)));
    const size_t sndV = static_cast<size_t>(
      universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
        pairsOfAtoms[pairIdx].second)));
    pairVertices.emplace_back(fstV, sndV);
  }

  for (size_t i = 0; i < pairOfAtom.size(); ++i) {
    if (pairOfAtom[i] >= 0) {
      if (static_cast<size_t>(pairOfAtom[i]) >= pairVertices.size()) {
        throw std::out_of_range(
          "Entanglement pair index in pairOfAtom is out of range.");
      }
      INVALIDARG_EXP_IFN(
        vertexDegrees[i] == 2,
        "Only degree-2 strand beads are allowed as entanglement targets.");
      INVALIDARG_EXP_IFN(
        !(keep2FunctionalCrosslinkers && atomTypes[i] == crossLinkerType),
        "A 2-functional crosslinker cannot simultaneously serve as an "
        "entanglement bead when keep2FunctionalCrosslinkers is enabled.");
    }
  }

  // Build starting vertex traversal order:
  // 1) degree > 2 junctions
  // 2) optional degree == 2 crosslinkers when keep2FunctionalCrosslinkers
  // 3) degree == 1 chain ends
  // 4) remaining unentangled degree == 2 vertices (handles isolated cycles)
  // 5) remaining entangled degree == 2 vertices (handles isolated all-entangled
  //    rings)
  std::vector<pylimer_tools::entities::VertexIdx> startingVertices;
  startingVertices.reserve(nAtoms);
  size_t nJunctionsAndEnds = 0;
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] > 2) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
      nJunctionsAndEnds += 1;
    }
  }
  if (keep2FunctionalCrosslinkers) {
    for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
      if (vertexDegrees[vIdx] == 2 && atomTypes[vIdx] == crossLinkerType &&
          pairOfAtom[vIdx] < 0) {
        startingVertices.push_back(
          static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
        nJunctionsAndEnds += 1;
      }
    }
  }
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] == 1 && pairOfAtom[vIdx] < 0) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
      nJunctionsAndEnds += 1;
    }
  }
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] == 2 && pairOfAtom[vIdx] < 0 &&
        !(keep2FunctionalCrosslinkers && atomTypes[vIdx] == crossLinkerType)) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
    }
  }
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] == 2 && pairOfAtom[vIdx] >= 0) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
    }
  }

  Eigen::VectorXd effectiveCoordinates =
    universe.getUnwrappedVertexCoordinates(net.box);

  std::vector<long int> oldVertexIdToNewLinkId(nAtoms, -1);
  std::vector<bool> vertexVisited(nAtoms, false);
  std::vector<bool> edgeFollowed(universe.getNrOfBonds(), false);

  const size_t estimatedLinks = nJunctionsAndEnds + pairVertices.size() + 16;
  const size_t estimatedSprings = 2 * estimatedLinks;
  std::vector<size_t> springFromVertexIdx;
  std::vector<size_t> springToVertexIdx;
  std::vector<size_t> springContourLen;
  std::vector<Eigen::Vector3d> springBoxOffsets;
  std::vector<Eigen::Vector3d> newLinkPositions;
  std::vector<size_t> newLinkIdxToOldVertexIdx;
  ArrayXArrayXi springIndicesOfStrand;
  ArrayXArrayXi linkIndicesOfStrand;
  springFromVertexIdx.reserve(estimatedSprings);
  springToVertexIdx.reserve(estimatedSprings);
  springContourLen.reserve(estimatedSprings);
  springBoxOffsets.reserve(estimatedSprings);
  newLinkPositions.reserve(estimatedLinks);
  newLinkIdxToOldVertexIdx.reserve(estimatedLinks);
  springIndicesOfStrand.reserve(estimatedSprings);
  linkIndicesOfStrand.reserve(estimatedSprings);

  long int nextLinkIdx = 0;
  long int currentStrandIdx = 0;
  long int currentSpringContourLength = 0;

  for (const pylimer_tools::entities::VertexIdx vIdx : startingVertices) {
    if (vertexVisited[static_cast<size_t>(vIdx)]) {
      continue;
    }
    vertexVisited[static_cast<size_t>(vIdx)] = true;
    std::stack<pylimer_tools::entities::VertexIdx> vertexStack;
    vertexStack.push(vIdx);
    std::stack<size_t> newLinkIdStack;
    std::stack<size_t> addedVertexIdStack;
    Eigen::Vector3d currentPosition =
      effectiveCoordinates.segment<3>(3 * static_cast<Eigen::Index>(vIdx));

    while (!vertexStack.empty()) {
      assert(addedVertexIdStack.size() == newLinkIdStack.size());
      pylimer_tools::entities::VertexIdx currentVertex = vertexStack.top();
      const size_t currentVertexIdx = static_cast<size_t>(currentVertex);

      Eigen::Vector3d distanceToCurrent =
        effectiveCoordinates.segment<3>(
          3 * static_cast<Eigen::Index>(currentVertex)) -
        currentPosition;
      net.box.handlePBC(distanceToCurrent);
      currentPosition += distanceToCurrent;

      const std::span<const pylimer_tools::entities::VertexIdx> neighbors =
        graph.neighbors(currentVertex);
      const std::span<const pylimer_tools::entities::EdgeIdx> incidentEdges =
        graph.incidentEdges(currentVertex);

      if (oldVertexIdToNewLinkId[currentVertexIdx] == -1) {
        bool addNewLink = false;
        bool addSpring = false;
        bool addNewStrand = false;

        if (newLinkIdStack.empty()) {
          if (pairOfAtom[currentVertexIdx] >= 0) {
            const long int rawPIdx = pairOfAtom[currentVertexIdx];
            if (rawPIdx < 0 ||
                static_cast<size_t>(rawPIdx) >= pairVertices.size()) {
              throw std::out_of_range(
                "Entanglement pair index in pairOfAtom is out of range.");
            }
            const size_t pIdx = static_cast<size_t>(rawPIdx);
            const size_t fst = pairVertices[pIdx].first;
            const size_t snd = pairVertices[pIdx].second;
            addNewLink = (entanglementMode == EntanglementMode::SPRING) ||
                         (oldVertexIdToNewLinkId[fst] < 0 &&
                          oldVertexIdToNewLinkId[snd] < 0);
            if (!addNewLink) {
              const long int existingLink = std::max(
                oldVertexIdToNewLinkId[fst], oldVertexIdToNewLinkId[snd]);
              oldVertexIdToNewLinkId[currentVertexIdx] = existingLink;
              currentPosition =
                newLinkPositions[static_cast<size_t>(existingLink)];
              effectiveCoordinates.segment<3>(
                3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
              newLinkIdStack.push(static_cast<size_t>(existingLink));
              addedVertexIdStack.push(currentVertexIdx);
            } else if (entanglementMode == EntanglementMode::MERGED_LINKS) {
              const size_t partnerVertex =
                (fst == currentVertexIdx) ? snd : fst;
              Eigen::Vector3d dist =
                effectiveCoordinates.segment<3>(
                  3 * static_cast<Eigen::Index>(partnerVertex)) -
                currentPosition;
              net.box.handlePBC(dist);
              currentPosition += 0.5 * dist;
            }
          } else {
            addNewLink = true;
          }
        } else if (pairOfAtom[currentVertexIdx] >= 0) {
          const long int rawPIdx = pairOfAtom[currentVertexIdx];
          if (rawPIdx < 0 ||
              static_cast<size_t>(rawPIdx) >= pairVertices.size()) {
            throw std::out_of_range(
              "Entanglement pair index in pairOfAtom is out of range.");
          }
          const size_t pIdx = static_cast<size_t>(rawPIdx);
          const size_t fst = pairVertices[pIdx].first;
          const size_t snd = pairVertices[pIdx].second;
          addNewLink = (entanglementMode == EntanglementMode::SPRING) ||
                       (oldVertexIdToNewLinkId[fst] < 0 &&
                        oldVertexIdToNewLinkId[snd] < 0);
          if (!addNewLink) {
            oldVertexIdToNewLinkId[currentVertexIdx] = std::max(
              oldVertexIdToNewLinkId[fst], oldVertexIdToNewLinkId[snd]);
          }
          // In MERGED_LINKS mode, unify both entangled beads at their midpoint.
          // In SPRING mode, each bead keeps its unwrapped position along its
          // own strand and the compliant entanglement spring bridges the two.
          if (entanglementMode == EntanglementMode::MERGED_LINKS) {
            const size_t partnerVertex = (fst == currentVertexIdx) ? snd : fst;
            Eigen::Vector3d dist =
              effectiveCoordinates.segment<3>(
                3 * static_cast<Eigen::Index>(partnerVertex)) -
              currentPosition;
            net.box.handlePBC(dist);
            currentPosition += dist * (addNewLink ? 0.5 : 1.0);
          }
          effectiveCoordinates.segment<3>(
            3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
          addSpring = true;
        } else if (vertexDegrees[currentVertexIdx] > 2 ||
                   vertexDegrees[currentVertexIdx] == 1 ||
                   (keep2FunctionalCrosslinkers &&
                    vertexDegrees[currentVertexIdx] == 2 &&
                    atomTypes[currentVertexIdx] == crossLinkerType)) {
          addNewLink = true;
          addSpring = true;
          addNewStrand = true;
        }

        if (addSpring) {
          const size_t strandIdx = static_cast<size_t>(currentStrandIdx);
          if (springIndicesOfStrand.size() <= strandIdx) {
            springIndicesOfStrand.push_back(
              std::vector<size_t>{ springFromVertexIdx.size() });
            linkIndicesOfStrand.push_back(
              std::vector<size_t>{ newLinkIdStack.top() });
          } else {
            springIndicesOfStrand[strandIdx].push_back(
              springFromVertexIdx.size());
          }
          springFromVertexIdx.push_back(addedVertexIdStack.top());

          if (oldVertexIdToNewLinkId[currentVertexIdx] >= 0) {
            effectiveCoordinates.segment<3>(
              3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
          }
          springToVertexIdx.push_back(currentVertexIdx);
          linkIndicesOfStrand[strandIdx].push_back(static_cast<size_t>(
            addNewLink ? nextLinkIdx
                       : oldVertexIdToNewLinkId[currentVertexIdx]));

          const Eigen::Vector3d shouldBeDistance =
            currentPosition -
            effectiveCoordinates.segment<3>(
              3 * static_cast<Eigen::Index>(springFromVertexIdx.back()));
          const Eigen::Vector3d targetLinkPos =
            addNewLink ? currentPosition
                       : newLinkPositions[static_cast<size_t>(
                           oldVertexIdToNewLinkId[currentVertexIdx])];
          const Eigen::Vector3d isDistance =
            targetLinkPos -
            newLinkPositions[static_cast<size_t>(
              oldVertexIdToNewLinkId[springFromVertexIdx.back()])];

          const Eigen::Vector3d offset = shouldBeDistance - isDistance;
          springBoxOffsets.emplace_back(offset);
          springContourLen.push_back(
            static_cast<size_t>(currentSpringContourLength));
          currentSpringContourLength = 0;

          if (!addNewLink) {
            newLinkIdStack.push(static_cast<size_t>(
              oldVertexIdToNewLinkId[springToVertexIdx.back()]));
            addedVertexIdStack.push(currentVertexIdx);
          }
        }
        if (addNewStrand) {
          currentStrandIdx += 1;
        }
        if (addNewLink) {
          oldVertexIdToNewLinkId[currentVertexIdx] = nextLinkIdx;
          newLinkIdxToOldVertexIdx.push_back(currentVertexIdx);
          newLinkPositions.push_back(currentPosition);
          effectiveCoordinates.segment<3>(
            3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
          newLinkIdStack.push(static_cast<size_t>(nextLinkIdx));
          addedVertexIdStack.push(currentVertexIdx);
          nextLinkIdx += 1;
        }
      }

      bool goDeeper = false;
      for (size_t i = 0; i < neighbors.size(); ++i) {
        const pylimer_tools::entities::VertexIdx neighbor = neighbors[i];
        const pylimer_tools::entities::EdgeIdx edge = incidentEdges[i];
        const size_t neighborIdx = static_cast<size_t>(neighbor);
        const size_t edgeIdx = static_cast<size_t>(edge);

        if (vertexVisited[neighborIdx] && edgeFollowed[edgeIdx]) {
          continue;
        }
        if (!vertexVisited[neighborIdx]) {
          goDeeper = true;
          currentSpringContourLength += 1;
          vertexVisited[neighborIdx] = true;
          edgeFollowed[edgeIdx] = true;
          vertexStack.push(neighbor);
          break;
        }

        // Loop closure onto an already-visited junction vertex
        const size_t strandIdx = static_cast<size_t>(currentStrandIdx);
        if (springIndicesOfStrand.size() <= strandIdx) {
          springIndicesOfStrand.push_back(
            std::vector<size_t>{ springFromVertexIdx.size() });
          linkIndicesOfStrand.push_back(
            std::vector<size_t>{ newLinkIdStack.top() });
        } else {
          springIndicesOfStrand[strandIdx].push_back(
            springFromVertexIdx.size());
        }
        linkIndicesOfStrand[strandIdx].push_back(
          static_cast<size_t>(oldVertexIdToNewLinkId[neighborIdx]));
        springFromVertexIdx.push_back(addedVertexIdStack.top());
        springToVertexIdx.push_back(neighborIdx);
        springContourLen.push_back(
          static_cast<size_t>(currentSpringContourLength + 1));
        edgeFollowed[edgeIdx] = true;

        const Eigen::Vector3d targetPos = effectiveCoordinates.segment<3>(
          3 * static_cast<Eigen::Index>(neighbor));
        Eigen::Vector3d lastStepToTarget = currentPosition - targetPos;
        net.box.handlePBC(lastStepToTarget);
        const Eigen::Vector3d actualTargetPos =
          currentPosition - lastStepToTarget;

        const Eigen::Vector3d shouldBeDistance =
          actualTargetPos -
          effectiveCoordinates.segment<3>(
            3 * static_cast<Eigen::Index>(springFromVertexIdx.back()));
        const Eigen::Vector3d isDistance =
          newLinkPositions[static_cast<size_t>(
            oldVertexIdToNewLinkId[neighborIdx])] -
          newLinkPositions[static_cast<size_t>(
            oldVertexIdToNewLinkId[springFromVertexIdx.back()])];

        springBoxOffsets.emplace_back(shouldBeDistance - isDistance);
        currentStrandIdx += 1;
        currentSpringContourLength = 0;
      }

      if (!goDeeper) {
        if (newLinkIdStack.empty()) {
          break;
        }
        if (oldVertexIdToNewLinkId[static_cast<size_t>(currentVertex)] ==
            static_cast<long int>(newLinkIdStack.top())) {
          newLinkIdStack.pop();
          addedVertexIdStack.pop();
          if (newLinkIdStack.empty()) {
            break;
          }
        }
        while (oldVertexIdToNewLinkId[static_cast<size_t>(currentVertex)] !=
               static_cast<long int>(newLinkIdStack.top())) {
          vertexStack.pop();
          currentVertex = vertexStack.top();
        }
        currentPosition = newLinkPositions[newLinkIdStack.top()];
      }
    }
  }

  const size_t nPolymerSprings = springFromVertexIdx.size();
  if (entanglementMode == EntanglementMode::SPRING) {
    for (const std::pair<size_t, size_t>& pv : pairVertices) {
      const long int newLink1 = oldVertexIdToNewLinkId[pv.first];
      const long int newLink2 = oldVertexIdToNewLinkId[pv.second];
      RUNTIME_EXP_IFN(
        newLink1 >= 0 && newLink2 >= 0,
        "Entanglement bead was not visited during DFS network construction.");
      springFromVertexIdx.push_back(pv.first);
      springToVertexIdx.push_back(pv.second);
      springContourLen.push_back(1);
      springBoxOffsets.emplace_back(
        net.box.getOffset(newLinkPositions[static_cast<size_t>(newLink2)] -
                          newLinkPositions[static_cast<size_t>(newLink1)]));
      linkIndicesOfStrand.push_back(
        { static_cast<size_t>(newLink1), static_cast<size_t>(newLink2) });
      springIndicesOfStrand.push_back({ springFromVertexIdx.size() - 1 });
      currentStrandIdx += 1;
    }
  }

  net.nrOfSprings = springFromVertexIdx.size();
  net.nrOfStrands = springIndicesOfStrand.size();
  net.nrOfLinks = static_cast<size_t>(nextLinkIdx);
  net.springIndicesOfStrand = std::move(springIndicesOfStrand);
  net.linkIndicesOfStrand = std::move(linkIndicesOfStrand);

  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(net.nrOfSprings);
  const Eigen::Index nStrandsE = static_cast<Eigen::Index>(net.nrOfStrands);
  const Eigen::Index nLinksE = static_cast<Eigen::Index>(net.nrOfLinks);

  net.springIndexA = Eigen::ArrayXi(nSpringsE);
  net.springIndexB = Eigen::ArrayXi(nSpringsE);
  net.springBoxOffset = Eigen::VectorXd::Zero(3 * nSpringsE);
  net.springContourLength = Eigen::VectorXd(nSpringsE);
  net.springPartitions = Eigen::VectorXd::Zero(nSpringsE);
  net.strandIndexOfSpring = Eigen::ArrayXi::Constant(nSpringsE, -1);
  net.springIsEntanglement = Eigen::ArrayXb::Constant(nSpringsE, false);
  if (entanglementMode == EntanglementMode::SPRING &&
      net.nrOfSprings > nPolymerSprings) {
    net.springIsEntanglement.tail(
      static_cast<Eigen::Index>(net.nrOfSprings - nPolymerSprings)) = true;
  }

  for (size_t i = 0; i < net.nrOfSprings; ++i) {
    const Eigen::Index sIdx = static_cast<Eigen::Index>(i);
    net.springIndexA[sIdx] =
      static_cast<int>(oldVertexIdToNewLinkId[springFromVertexIdx[i]]);
    net.springIndexB[sIdx] =
      static_cast<int>(oldVertexIdToNewLinkId[springToVertexIdx[i]]);
    net.springContourLength[sIdx] = static_cast<double>(springContourLen[i]);
    net.springBoxOffset.segment<3>(3 * sIdx) = springBoxOffsets[i];
  }

  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    for (const size_t spIdx : net.springIndicesOfStrand[s]) {
      net.strandIndexOfSpring[static_cast<Eigen::Index>(spIdx)] =
        static_cast<int>(s);
    }
  }

  net.strandIndicesOfLink = std::vector<std::vector<size_t>>(net.nrOfLinks);
  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    for (const size_t lIdx : net.linkIndicesOfStrand[s]) {
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[lIdx], s);
    }
  }

  net.coordinates = Eigen::VectorXd::Zero(3 * nLinksE);
  net.linkIsEntanglement = Eigen::ArrayXb::Constant(nLinksE, false);
  net.oldAtomIds =
    Eigen::Array<long int, Eigen::Dynamic, 1>::Constant(nLinksE, -1);
  net.oldAtomTypes = Eigen::ArrayXi::Zero(nLinksE);
  net.nrOfCrosslinkSwapsEndured = Eigen::ArrayXi::Zero(nLinksE);

  for (size_t linkIdx = 0; linkIdx < net.nrOfLinks; ++linkIdx) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(linkIdx);
    const size_t oldVertexIdx = newLinkIdxToOldVertexIdx[linkIdx];
    const bool isEnt = (pairOfAtom[oldVertexIdx] >= 0);
    net.linkIsEntanglement[lIdx] = isEnt;
    net.oldAtomIds[lIdx] =
      isEnt ? -1L : static_cast<long int>(atomIds[oldVertexIdx]);
    net.oldAtomTypes[lIdx] = atomTypes[oldVertexIdx];
    net.coordinates.segment<3>(3 * lIdx) = newLinkPositions[linkIdx];
  }
  net.nrOfNodes =
    static_cast<size_t>((net.linkIsEntanglement == false).count());

  net.strandContourLength = Eigen::VectorXd::Zero(nStrandsE);
  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    recomputeStrandPartitionsFromContourLengths(net, s);
  }
  net.recomputeMeanContourLengths();
  net.extractUniverseMetadata(universe);
  if (entanglementMode == EntanglementMode::NONE) {
    removeFreeChains(net, crossLinkerType);
  }

  if (removePrimaryLoops) {
    removePrimaryLoopStrandsInternal(net);
  }

  net.validate();
  return net;
}

MEHPNetwork
MEHPNetwork::fromUniverseWithRandomEntanglements(
  const pylimer_tools::entities::Universe& universe,
  const size_t nrOfEntanglementsToSample,
  const double upperSamplingCutoff,
  const double lowerSamplingCutoff,
  const size_t minNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const int crossLinkerType,
  const EntanglementMode entanglementMode,
  const bool ignoreCrosslinks,
  const pylimer_tools::topo::entanglement_detection::EntanglementFilteringMode
    filteringMode,
  const bool keep2FunctionalCrosslinkers,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements;
  if (entanglementMode != EntanglementMode::NONE &&
      nrOfEntanglementsToSample > 0) {
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglements(
        universe,
        nrOfEntanglementsToSample,
        upperSamplingCutoff,
        lowerSamplingCutoff,
        minNrOfEntanglements,
        sameStrandCutoff,
        seed,
        crossLinkerType,
        ignoreCrosslinks,
        filteringMode);
  } else {
    RUNTIME_EXP_IFN(minNrOfEntanglements == 0,
                    "Cannot reach the minimum number of entanglements without "
                    "sampling any.");
  }
  return MEHPNetwork::fromUniverse(universe,
                                   entanglements,
                                   crossLinkerType,
                                   entanglementMode,
                                   keep2FunctionalCrosslinkers,
                                   removePrimaryLoops,
                                   assumeBoxLargeEnough);
}

MEHPNetwork
MEHPNetwork::fromCrosslinkerUniverse(
  const pylimer_tools::entities::Box& box,
  const CrosslinkerUniverse& cu,
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  const EntanglementMode entanglementMode,
  const bool removeDanglingChains,
  const bool includeFreeChains,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  MEHPNetwork net;
  populateBoxMetadata(net, box);
  net.assumeBoxLargeEnough = assumeBoxLargeEnough;
  net.assumeComplete = false;

  const size_t nRawStrands = cu.strandFrom.size();
  const bool includeDanglingChains = !removeDanglingChains;
  // free chains may only be left out if they cannot be entangled
  const StrandEndpointSummary summary = collectIncludedStrands(
    cu,
    includeDanglingChains,
    includeFreeChains || entanglementMode != EntanglementMode::NONE);
  net.nrOfOmittedAtoms = summary.nrOfOmittedAtoms;

  const size_t nCrosslinks = summary.nCrosslinks;
  const size_t nDanglingEnds = summary.nDanglingEnds;
  const size_t nFreeEnds = summary.nFreeEnds;
  const size_t nPolymerStrands = summary.includedStrandIndices.size();

  const bool ignoreEntanglements = (entanglementMode == EntanglementMode::NONE);
  const size_t nEntanglements = ignoreEntanglements ? 0 : entanglements.size();
  const bool entanglementsAsSprings =
    (entanglementMode == EntanglementMode::SPRING);

  if (!ignoreEntanglements) {
    INVALIDARG_EXP_IFN(
      entanglements.strandIdx2.size() == nEntanglements &&
        entanglements.alpha1.size() == nEntanglements &&
        entanglements.alpha2.size() == nEntanglements &&
        static_cast<size_t>(entanglements.x.size()) == nEntanglements &&
        static_cast<size_t>(entanglements.y.size()) == nEntanglements &&
        static_cast<size_t>(entanglements.z.size()) == nEntanglements,
      "Inconsistent StrandPairEntanglements vector sizes.");
  }

  std::vector<long int> rawToIncludedStrand(nRawStrands, -1);
  for (size_t idx = 0; idx < nPolymerStrands; ++idx) {
    rawToIncludedStrand[summary.includedStrandIndices[idx]] =
      static_cast<long int>(idx);
  }

  const size_t nNodes = nCrosslinks + nDanglingEnds + nFreeEnds;
  const size_t nEntLinks =
    entanglementsAsSprings ? (2 * nEntanglements) : nEntanglements;
  net.nrOfNodes = nNodes;
  net.nrOfLinks = nNodes + nEntLinks;

  const Eigen::Index nLinksE = static_cast<Eigen::Index>(net.nrOfLinks);
  net.coordinates = Eigen::VectorXd::Zero(3 * nLinksE);
  net.linkIsEntanglement = Eigen::ArrayXb::Constant(nLinksE, false);
  net.oldAtomIds =
    Eigen::Array<long int, Eigen::Dynamic, 1>::Constant(nLinksE, -1);
  net.oldAtomTypes = Eigen::ArrayXi::Ones(nLinksE);
  net.nrOfCrosslinkSwapsEndured = Eigen::ArrayXi::Zero(nLinksE);

  std::iota(net.oldAtomIds.begin(),
            net.oldAtomIds.begin() + static_cast<Eigen::Index>(nNodes),
            0L);

  for (Eigen::Index xl = 0; xl < static_cast<Eigen::Index>(nCrosslinks); ++xl) {
    const size_t xlIdx = static_cast<size_t>(xl);
    Eigen::Vector3d pos(cu.xlinkX[xlIdx], cu.xlinkY[xlIdx], cu.xlinkZ[xlIdx]);
    box.wrapPosition(pos);
    net.coordinates.segment<3>(3 * xl) = pos;
    net.oldAtomTypes[xl] = cu.xlinkTypes[xlIdx];
  }

  for (size_t dIdx = 0; dIdx < nDanglingEnds; ++dIdx) {
    const Eigen::Index nodeIdx = static_cast<Eigen::Index>(nCrosslinks + dIdx);
    const Eigen::Index partnerXl =
      static_cast<Eigen::Index>(summary.danglingEndPartners[dIdx]);
    net.coordinates.segment<3>(3 * nodeIdx) =
      net.coordinates.segment<3>(3 * partnerXl);
    net.oldAtomTypes[nodeIdx] = summary.danglingEndTypes[dIdx];
  }

  for (size_t fIdx = 0; fIdx < nFreeEnds; ++fIdx) {
    const Eigen::Index nodeIdx =
      static_cast<Eigen::Index>(nCrosslinks + nDanglingEnds + fIdx);
    net.coordinates.segment<3>(3 * nodeIdx).setZero();
    net.oldAtomTypes[nodeIdx] = summary.freeEndTypes[fIdx];
  }

  struct StrandEntanglementPlacement
  {
    double alpha;
    size_t beadIdx;
    size_t entIdx;
    size_t linkIdx;
    // from the start of the strand to the bead, if `hasContourVectors`
    Eigen::Vector3d contourVector;
  };
  std::vector<std::vector<StrandEntanglementPlacement>> entanglementsOnStrand(
    nPolymerStrands);

  const bool hasSeparatePositions =
    (static_cast<size_t>(entanglements.position1.size()) ==
       3 * nEntanglements &&
     static_cast<size_t>(entanglements.position2.size()) == 3 * nEntanglements);
  const bool hasContourVectors = entanglements.contourVector1.size() > 0 ||
                                 entanglements.contourVector2.size() > 0;
  INVALIDARG_EXP_IFN(
    !hasContourVectors ||
      (static_cast<size_t>(entanglements.contourVector1.size()) ==
         3 * nEntanglements &&
       static_cast<size_t>(entanglements.contourVector2.size()) ==
         3 * nEntanglements),
    "The contour vectors of the entanglements must either be empty or have "
    "three entries per entanglement.");

  for (size_t e = 0; e < nEntanglements; ++e) {
    const size_t rawS1 = entanglements.strandIdx1[e];
    const size_t rawS2 = entanglements.strandIdx2[e];
    INVALIDARG_EXP_IFN(rawS1 < nRawStrands && rawS2 < nRawStrands,
                       "Entanglement strand index out of range.");
    const long int s1 = rawToIncludedStrand[rawS1];
    const long int s2 = rawToIncludedStrand[rawS2];
    INVALIDARG_EXP_IFN(s1 >= 0 && s2 >= 0,
                       "Entanglement references an excluded strand.");

    const double a1 = std::clamp(entanglements.alpha1[e], 0.0, 1.0);
    const double a2 = std::clamp(entanglements.alpha2[e], 0.0, 1.0);
    const size_t k1 =
      (e < entanglements.beadIdx1.size()) ? entanglements.beadIdx1[e] : 0;
    const size_t k2 =
      (e < entanglements.beadIdx2.size()) ? entanglements.beadIdx2[e] : 0;
    const Eigen::Index entE = static_cast<Eigen::Index>(e);
    Eigen::Vector3d contour1 = Eigen::Vector3d::Zero();
    Eigen::Vector3d contour2 = Eigen::Vector3d::Zero();
    if (hasContourVectors) {
      contour1 = entanglements.contourVector1.segment<3>(3 * entE);
      contour2 = entanglements.contourVector2.segment<3>(3 * entE);
    }

    if (!entanglementsAsSprings) {
      const size_t linkIdx = nNodes + e;
      const Eigen::Index linkE = static_cast<Eigen::Index>(linkIdx);
      Eigen::Vector3d mid(
        entanglements.x[entE], entanglements.y[entE], entanglements.z[entE]);
      box.wrapPosition(mid);
      net.coordinates.segment<3>(3 * linkE) = mid;
      net.linkIsEntanglement[linkE] = true;
      net.oldAtomIds[linkE] = -1;
      net.oldAtomTypes[linkE] = getStrandBeadType(cu, rawS1);
      entanglementsOnStrand[static_cast<size_t>(s1)].push_back(
        StrandEntanglementPlacement{ a1, k1, e, linkIdx, contour1 });
      entanglementsOnStrand[static_cast<size_t>(s2)].push_back(
        StrandEntanglementPlacement{ a2, k2, e, linkIdx, contour2 });
    } else {
      const size_t link1 = nNodes + 2 * e;
      const size_t link2 = nNodes + 2 * e + 1;
      const Eigen::Index link1E = static_cast<Eigen::Index>(link1);
      const Eigen::Index link2E = static_cast<Eigen::Index>(link2);
      Eigen::Vector3d pos1 =
        hasSeparatePositions
          ? Eigen::Vector3d(entanglements.position1.segment<3>(3 * entE))
          : Eigen::Vector3d(entanglements.x[entE],
                            entanglements.y[entE],
                            entanglements.z[entE]);
      Eigen::Vector3d pos2 =
        hasSeparatePositions
          ? Eigen::Vector3d(entanglements.position2.segment<3>(3 * entE))
          : Eigen::Vector3d(entanglements.x[entE],
                            entanglements.y[entE],
                            entanglements.z[entE]);
      box.wrapPosition(pos1);
      box.wrapPosition(pos2);
      net.coordinates.segment<3>(3 * link1E) = pos1;
      net.coordinates.segment<3>(3 * link2E) = pos2;
      net.linkIsEntanglement[link1E] = true;
      net.linkIsEntanglement[link2E] = true;
      net.oldAtomIds[link1E] = -1;
      net.oldAtomIds[link2E] = -1;
      net.oldAtomTypes[link1E] = getStrandBeadType(cu, rawS1);
      net.oldAtomTypes[link2E] = getStrandBeadType(cu, rawS2);
      entanglementsOnStrand[static_cast<size_t>(s1)].push_back(
        StrandEntanglementPlacement{ a1, k1, e, link1, contour1 });
      entanglementsOnStrand[static_cast<size_t>(s2)].push_back(
        StrandEntanglementPlacement{ a2, k2, e, link2, contour2 });
    }
  }

  net.nrOfStrands =
    nPolymerStrands + (entanglementsAsSprings ? nEntanglements : 0);
  net.nrOfSprings =
    nPolymerStrands +
    (entanglementsAsSprings ? (3 * nEntanglements) : (2 * nEntanglements));

  const Eigen::Index nStrandsE = static_cast<Eigen::Index>(net.nrOfStrands);
  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(net.nrOfSprings);

  net.strandContourLength = Eigen::VectorXd::Zero(nStrandsE);
  net.springIndicesOfStrand.resize(net.nrOfStrands);
  net.linkIndicesOfStrand.resize(net.nrOfStrands);
  net.strandIndicesOfLink.assign(net.nrOfLinks, std::vector<size_t>());

  net.springIndexA = Eigen::ArrayXi::Zero(nSpringsE);
  net.springIndexB = Eigen::ArrayXi::Zero(nSpringsE);
  net.springContourLength = Eigen::VectorXd::Zero(nSpringsE);
  net.springPartitions = Eigen::VectorXd::Zero(nSpringsE);
  net.springBoxOffset = Eigen::VectorXd::Zero(3 * nSpringsE);
  net.springIsEntanglement = Eigen::ArrayXb::Constant(nSpringsE, false);
  net.strandIndexOfSpring = Eigen::ArrayXi::Constant(nSpringsE, -1);

  size_t handledDanglingIdx = 0;
  size_t handledFreeIdx = 0;
  size_t nextSpringIdx = 0;
  double sumBondLength = 0.0;
  double sumR02 = 0.0;
  size_t countBondStats = 0;

  for (size_t s = 0; s < nPolymerStrands; ++s) {
    const size_t rawS = summary.includedStrandIndices[s];
    const long int rawFrom = cu.strandFrom[rawS];
    const long int rawTo = cu.strandTo[rawS];
    const int nBeads = cu.beadsInStrand[rawS];

    size_t nodeFrom = 0;
    size_t nodeTo = 0;
    double totalBonds = 1.0;

    if (rawFrom >= 0 && rawTo >= 0) {
      nodeFrom = static_cast<size_t>(rawFrom);
      nodeTo = static_cast<size_t>(rawTo);
      totalBonds = static_cast<double>(nBeads + 1);
    } else if (rawFrom >= 0 && rawTo < 0) {
      nodeFrom = static_cast<size_t>(rawFrom);
      nodeTo = nCrosslinks + handledDanglingIdx++;
      totalBonds = static_cast<double>(std::max(1, nBeads));
    } else if (rawFrom < 0 && rawTo >= 0) {
      nodeFrom = static_cast<size_t>(rawTo);
      nodeTo = nCrosslinks + handledDanglingIdx++;
      totalBonds = static_cast<double>(std::max(1, nBeads));
    } else {
      nodeFrom = nCrosslinks + nDanglingEnds + handledFreeIdx;
      nodeTo = nodeFrom + 1;
      handledFreeIdx += 2;
      totalBonds = static_cast<double>(std::max(1, nBeads - 1));
    }

    if (rawS < cu.beadDistanceInStrand.size() &&
        cu.beadDistanceInStrand[rawS] > 0.0) {
      sumBondLength += cu.beadDistanceInStrand[rawS];
      countBondStats += 1;
    }
    if (rawS < cu.meanSquaredBeadDistanceInStrand.size() &&
        cu.meanSquaredBeadDistanceInStrand[rawS] > 0.0) {
      sumR02 += cu.meanSquaredBeadDistanceInStrand[rawS];
    }

    std::vector<StrandEntanglementPlacement>& placements =
      entanglementsOnStrand[s];
    std::sort(placements.begin(),
              placements.end(),
              [](const StrandEntanglementPlacement& a,
                 const StrandEntanglementPlacement& b) {
                if (std::abs(a.alpha - b.alpha) > 1e-12) {
                  return a.alpha < b.alpha;
                }
                if (a.beadIdx != b.beadIdx) {
                  return a.beadIdx < b.beadIdx;
                }
                return a.entIdx < b.entIdx;
              });

    const size_t kEnt = placements.size();
    const size_t nSubSprings = kEnt + 1;

    net.linkIndicesOfStrand[s].reserve(nSubSprings + 1);
    net.springIndicesOfStrand[s].reserve(nSubSprings);
    net.linkIndicesOfStrand[s].push_back(nodeFrom);
    for (size_t m = 0; m < kEnt; ++m) {
      net.linkIndicesOfStrand[s].push_back(placements[m].linkIdx);
    }
    net.linkIndicesOfStrand[s].push_back(nodeTo);

    for (const size_t lIdx : net.linkIndicesOfStrand[s]) {
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[lIdx], s);
    }

    const Eigen::Vector3d pStart =
      net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * nodeFrom));
    Eigen::Vector3d strandChord =
      net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * nodeTo)) -
      pStart;
    box.handlePBC(strandChord);
    const Eigen::Vector3d pEnd = pStart + strandChord;

    std::vector<Eigen::Vector3d> unwrappedPositions(nSubSprings + 1);
    unwrappedPositions[0] = pStart;
    unwrappedPositions[nSubSprings] = pEnd;
    // Place each entanglement in the periodic image which the contour of the
    // strand runs through: this need not be the one closest to the chord.
    Eigen::Vector3d contourStart = pStart;
    if (hasContourVectors && rawFrom < 0 && rawTo < 0 && kEnt > 0) {
      // the ends of free chains have no position; only the relative one of the
      // entanglements matters
      contourStart = net.coordinates.segment<3>(
                       static_cast<Eigen::Index>(3 * placements[0].linkIdx)) -
                     placements[0].contourVector;
    }
    for (size_t m = 0; m < kEnt; ++m) {
      const Eigen::Vector3d fromStart =
        hasContourVectors ? placements[m].contourVector
                          : Eigen::Vector3d(placements[m].alpha * strandChord);
      const Eigen::Vector3d expectedPos = contourStart + fromStart;
      Eigen::Vector3d diff =
        net.coordinates.segment<3>(
          static_cast<Eigen::Index>(3 * placements[m].linkIdx)) -
        expectedPos;
      box.handlePBC(diff);
      unwrappedPositions[m + 1] = expectedPos + diff;
    }

    std::vector<double> subContourLengths(nSubSprings, 0.0);
    double prevBondPos = 0.0;
    for (size_t m = 0; m < kEnt; ++m) {
      double bondPos = placements[m].alpha * totalBonds;
      if (std::abs(bondPos - std::round(bondPos)) < 1e-7) {
        bondPos = std::round(bondPos);
      }
      const double minAllowed = prevBondPos + 1e-6;
      const double maxAllowed =
        totalBonds - static_cast<double>(kEnt - m) * 1e-6;
      bondPos = std::clamp(bondPos, minAllowed, maxAllowed);
      subContourLengths[m] = bondPos - prevBondPos;
      prevBondPos = bondPos;
    }
    subContourLengths[kEnt] = std::max(1e-6, totalBonds - prevBondPos);

    for (size_t m = 0; m < nSubSprings; ++m) {
      const size_t spIdx = nextSpringIdx++;
      const Eigen::Index spE = static_cast<Eigen::Index>(spIdx);
      const size_t linkA = net.linkIndicesOfStrand[s][m];
      const size_t linkB = net.linkIndicesOfStrand[s][m + 1];

      net.springIndicesOfStrand[s].push_back(spIdx);
      net.strandIndexOfSpring[spE] = static_cast<int>(s);
      net.springIndexA[spE] = static_cast<int>(linkA);
      net.springIndexB[spE] = static_cast<int>(linkB);
      net.springContourLength[spE] = subContourLengths[m];

      const Eigen::Vector3d shouldBeDist =
        unwrappedPositions[m + 1] - unwrappedPositions[m];
      const Eigen::Vector3d isDist =
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * linkB)) -
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * linkA));
      net.springBoxOffset.segment<3>(3 * spE) = shouldBeDist - isDist;
    }

    recomputeStrandPartitionsFromContourLengths(net, s);
  }

  if (entanglementsAsSprings) {
    for (size_t e = 0; e < nEntanglements; ++e) {
      const size_t entStrandIdx = nPolymerStrands + e;
      const size_t spIdx = nextSpringIdx++;
      const Eigen::Index spE = static_cast<Eigen::Index>(spIdx);
      const size_t link1 = nNodes + 2 * e;
      const size_t link2 = nNodes + 2 * e + 1;

      net.linkIndicesOfStrand[entStrandIdx] = { link1, link2 };
      net.springIndicesOfStrand[entStrandIdx] = { spIdx };
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[link1],
                                              entStrandIdx);
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[link2],
                                              entStrandIdx);

      net.strandIndexOfSpring[spE] = static_cast<int>(entStrandIdx);
      net.springIsEntanglement[spE] = true;
      net.springContourLength[spE] = 1.0;
      net.springPartitions[spE] = 1.0;
      net.strandContourLength[static_cast<Eigen::Index>(entStrandIdx)] = 1.0;
      net.springIndexA[spE] = static_cast<int>(link1);
      net.springIndexB[spE] = static_cast<int>(link2);
      net.springBoxOffset.segment<3>(3 * spE) = box.getOffset(
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * link2)) -
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * link1)));
    }
  }

  assert(nextSpringIdx == net.nrOfSprings);
  if (countBondStats > 0) {
    net.defaultBondLength = sumBondLength / static_cast<double>(countBondStats);
    net.defaultR02 = (sumR02 > 0.0)
                       ? (sumR02 / static_cast<double>(countBondStats))
                       : (net.defaultBondLength * net.defaultBondLength);
  }

  net.extractSelfMetadata();
  if (removePrimaryLoops) {
    removePrimaryLoopStrandsInternal(net);
  }
  net.recomputeMeanContourLengths();
  net.validate();
  return net;
}

} // namespace pylimer_tools::sim::mehp
