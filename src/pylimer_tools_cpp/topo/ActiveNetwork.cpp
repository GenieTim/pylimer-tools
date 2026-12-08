#include "ActiveNetwork.h"

#include "../entities/Universe.h"
#include "../entities/UniverseState.h"
#include "../sim/MEHPUtilityStructures.h"
#include "Decomposition.h"
#include "EntanglementDetector.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace pylimer_tools::topo {

namespace {

  [[nodiscard]] bool isJunctionVertex(const entities::BondGraph& graph,
                                      const std::vector<int32_t>& types,
                                      const size_t vertexIdx,
                                      const int crosslinkerType)
  {
    return types[vertexIdx] == crosslinkerType ||
           graph.degree(static_cast<entities::VertexIdx>(vertexIdx)) > 2;
  }

} // namespace

std::vector<bool>
peelTopologicalLeaves(const entities::Universe& u, const int crosslinkerType)
{
  const sim::mehp::CrosslinkerUniverse cu =
    toCrosslinkerUniverse(u, crosslinkerType);
  return entanglement_detection::peelTopologicalLeaves(cu);
}

std::vector<bool>
identifyActiveAtoms(const entities::Universe& u, const int crosslinkerType)
{
  const size_t nAtoms = u.getNrOfAtoms();
  std::vector<bool> isActive(nAtoms, false);
  if (nAtoms == 0) {
    return isActive;
  }

  const entities::BondGraph& graph = u.graph();
  const std::vector<int32_t>& types = u.atoms().types;

  const sim::mehp::CrosslinkerUniverse cu =
    toCrosslinkerUniverse(u, crosslinkerType);
  const entanglement_detection::TopologicalLeafPeelingResult peelResult =
    entanglement_detection::peelTopologicalLeavesDetailed(cu);

  std::vector<size_t> xlToVertex;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (isJunctionVertex(graph, types, v, crosslinkerType)) {
      xlToVertex.push_back(v);
    }
  }

  const size_t nXlinks =
    std::min(xlToVertex.size(), peelResult.crosslinkerIsIgnored.size());
  for (size_t xlIdx = 0; xlIdx < nXlinks; ++xlIdx) {
    if (!peelResult.crosslinkerIsIgnored[xlIdx]) {
      isActive[xlToVertex[xlIdx]] = true;
    }
  }

  const StrandDecomposition decomp = decomposeStrands(u, crosslinkerType);
  const size_t nStrands = decomp.nrOfStrands();
  for (size_t s = 0; s < nStrands; ++s) {
    const entities::MoleculeType strandType = decomp.strandTypes[s];
    if (strandType != entities::MoleculeType::NETWORK_STRAND &&
        strandType != entities::MoleculeType::PRIMARY_LOOP) {
      continue;
    }

    const std::span<const entities::VertexIdx> verts = decomp.verticesOf(s);
    if (verts.empty()) {
      continue;
    }

    const size_t first = static_cast<size_t>(verts.front());
    const size_t last = static_cast<size_t>(verts.back());
    bool hasJunctionEndpoint = false;
    bool allEndpointsActive = true;

    if (isJunctionVertex(graph, types, first, crosslinkerType)) {
      hasJunctionEndpoint = true;
      allEndpointsActive = allEndpointsActive && isActive[first];
    }
    if (last != first &&
        isJunctionVertex(graph, types, last, crosslinkerType)) {
      hasJunctionEndpoint = true;
      allEndpointsActive = allEndpointsActive && isActive[last];
    }

    if (!hasJunctionEndpoint &&
        strandType == entities::MoleculeType::PRIMARY_LOOP) {
      for (const entities::VertexIdx v : verts) {
        const size_t vIdx = static_cast<size_t>(v);
        if (isJunctionVertex(graph, types, vIdx, crosslinkerType)) {
          hasJunctionEndpoint = true;
          allEndpointsActive = allEndpointsActive && isActive[vIdx];
        }
      }
    }

    if (hasJunctionEndpoint && allEndpointsActive) {
      for (const entities::VertexIdx v : verts) {
        isActive[static_cast<size_t>(v)] = true;
      }
    }
  }

  return isActive;
}

std::vector<entities::MoleculeType>
identifyObviouslyDanglingAtoms(const entities::Universe& u,
                               const bool distinguishFree)
{
  const size_t nAtoms = u.getNrOfAtoms();
  std::vector<entities::MoleculeType> result(nAtoms,
                                             entities::MoleculeType::UNDEFINED);
  if (nAtoms == 0) {
    return result;
  }

  const entities::BondGraph& graph = u.graph();
  const size_t nBonds = graph.nrOfEdges();

  std::vector<bool> vertexVisited(nAtoms, false);
  std::vector<bool> edgeVisited(nBonds, false);

  for (size_t startingVertexIdx = 0; startingVertexIdx < nAtoms;
       ++startingVertexIdx) {
    const entities::VertexIdx startVertex =
      static_cast<entities::VertexIdx>(startingVertexIdx);
    const size_t startDegree = graph.degree(startVertex);
    if (startDegree > 1) {
      continue;
    }

    // Free bead (degree 0)
    if (startDegree == 0) {
      result[startingVertexIdx] = entities::MoleculeType::FREE_CHAIN;
      continue;
    }

    // Degree-1 end: walk down the dangling chain
    entities::VertexIdx currentVertexIdx = startVertex;
    do {
      const size_t currentVertexSizeT = static_cast<size_t>(currentVertexIdx);
      assert(!vertexVisited[currentVertexSizeT]);
      vertexVisited[currentVertexSizeT] = true;

      const std::span<const entities::VertexIdx> neighbors =
        graph.neighbors(currentVertexIdx);
      const std::span<const entities::EdgeIdx> neighbourEdges =
        graph.incidentEdges(currentVertexIdx);
      const int currentDegree =
        static_cast<int>(graph.degree(currentVertexIdx));
      assert(neighbors.size() == neighbourEdges.size());

      size_t nVisitedNeighbours = 0;
      size_t nVisitedNeighbourEdges = 0;
      size_t nDanglingNeighbours = 0;
      entities::VertexIdx unvisitedNeighbour = entities::kInvalidVertexIdx;
      entities::EdgeIdx unvisitedNeighbourEdge = entities::kInvalidEdgeIdx;

      for (size_t neighbourIdx = 0; neighbourIdx < neighbors.size();
           ++neighbourIdx) {
        const entities::VertexIdx neighbourVertex = neighbors[neighbourIdx];
        const entities::EdgeIdx neighbourEdge = neighbourEdges[neighbourIdx];
        const size_t neighbourVertexSizeT =
          static_cast<size_t>(neighbourVertex);
        const size_t neighbourEdgeSizeT = static_cast<size_t>(neighbourEdge);
        // BondGraph stores each self-loop once in CSR while degree() counts
        // it twice (each self-loop contributes 2 to vertex degree).
        const size_t multiplicity =
          (neighbourVertex == currentVertexIdx) ? 2 : 1;

        assert(graph.otherEndpoint(neighbourEdge, currentVertexIdx) ==
               neighbourVertex);

        if (vertexVisited[neighbourVertexSizeT]) {
          nVisitedNeighbours += multiplicity;
        }
        if (edgeVisited[neighbourEdgeSizeT]) {
          nVisitedNeighbourEdges += multiplicity;
        }
        if (result[neighbourVertexSizeT] ==
            entities::MoleculeType::DANGLING_CHAIN) {
          nDanglingNeighbours += multiplicity;
        }
        if (!vertexVisited[neighbourVertexSizeT] &&
            !edgeVisited[neighbourEdgeSizeT]) {
          unvisitedNeighbour = neighbourVertex;
          unvisitedNeighbourEdge = neighbourEdge;
        }
      }

      if (static_cast<int>(nDanglingNeighbours) >= currentDegree - 1) {
        result[currentVertexSizeT] = entities::MoleculeType::DANGLING_CHAIN;
      }

      if (static_cast<int>(nVisitedNeighbourEdges) == currentDegree - 1 &&
          static_cast<int>(nVisitedNeighbours) == currentDegree - 1) {
        assert(unvisitedNeighbour != entities::kInvalidVertexIdx);
        assert(unvisitedNeighbourEdge != entities::kInvalidEdgeIdx);
        currentVertexIdx = unvisitedNeighbour;
        edgeVisited[static_cast<size_t>(unvisitedNeighbourEdge)] = true;
      } else {
        vertexVisited[currentVertexSizeT] = false;
        break;
      }
    } while (true);
  }

  if (distinguishFree) {
    std::fill(vertexVisited.begin(), vertexVisited.end(), false);
    std::vector<bool> clusterNonFree(nAtoms, false);
    std::vector<entities::VertexIdx> verticesOfCluster;
    verticesOfCluster.reserve(nAtoms / 100);
    std::vector<entities::VertexIdx> vertexSearchStack;

    for (size_t startingVertexIdx = 0; startingVertexIdx < nAtoms;
         ++startingVertexIdx) {
      if (vertexVisited[startingVertexIdx]) {
        continue;
      }
      const entities::VertexIdx startVertex =
        static_cast<entities::VertexIdx>(startingVertexIdx);
      if (graph.degree(startVertex) == 1) {
        bool isFree = true;
        vertexSearchStack.clear();
        vertexSearchStack.push_back(startVertex);
        do {
          const entities::VertexIdx currentVertex = vertexSearchStack.back();
          vertexSearchStack.pop_back();
          const size_t currentVertexSizeT = static_cast<size_t>(currentVertex);
          if (vertexVisited[currentVertexSizeT]) {
            continue;
          }
          vertexVisited[currentVertexSizeT] = true;
          verticesOfCluster.push_back(currentVertex);

          const std::span<const entities::VertexIdx> neighbors =
            graph.neighbors(currentVertex);
          for (const entities::VertexIdx neighbourVertex : neighbors) {
            const size_t neighbourVertexSizeT =
              static_cast<size_t>(neighbourVertex);
            if (clusterNonFree[neighbourVertexSizeT] ||
                result[neighbourVertexSizeT] !=
                  entities::MoleculeType::DANGLING_CHAIN) {
              isFree = false;
              break;
            }
            if (!vertexVisited[neighbourVertexSizeT]) {
              vertexSearchStack.push_back(neighbourVertex);
            }
          }
        } while (!vertexSearchStack.empty() && isFree);

        if (isFree) {
          for (const entities::VertexIdx vertex : verticesOfCluster) {
            result[static_cast<size_t>(vertex)] =
              entities::MoleculeType::FREE_CHAIN;
          }
        } else {
          for (const entities::VertexIdx vertex : verticesOfCluster) {
            clusterNonFree[static_cast<size_t>(vertex)] = true;
          }
        }
        verticesOfCluster.clear();
      }
    }
  }

  return result;
}

} // namespace pylimer_tools::topo
