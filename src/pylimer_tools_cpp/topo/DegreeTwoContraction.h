#pragma once

#include "../utils/utilityMacros.h"
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pylimer_tools::topo {

inline constexpr size_t kNotJunction = std::numeric_limits<size_t>::max();

struct ContractedChain
{
  size_t start = 0;             // original vertex index
  size_t end = 0;               // original vertex index
  size_t startJunction = 0;     // compact index in [0, junctionVertices.size())
  size_t endJunction = 0;       // compact index in [0, junctionVertices.size())
  bool isSelfLoop = false;      // start == end
  bool isIsolatedCycle = false; // entire component was a pure degree-2 cycle
  // Strictly interior vertices: path is start -> interiorVertices[0] -> ... ->
  // end
  std::vector<size_t> interiorVertices{};
  // Edge indices along the path (size == interiorVertices.size() + 1)
  std::vector<size_t> edges{};
};

struct DegreeTwoContractionResult
{
  std::vector<size_t>
    junctionVertices{}; // sorted ascending original vertex indices
  std::vector<size_t>
    vertexToJunction{}; // size nNodes; kNotJunction for interior vertices
  std::vector<ContractedChain> chains{}; // all active non-input-self-loop edges
                                         // partitioned into maximal chains
};

namespace detail {

  struct HalfEdge
  {
    size_t neighbor = 0;
    size_t edge = 0;
  };

} // namespace detail

/**
 * @brief Contracts maximal paths of degree-2 vertices (with two distinct
 *        neighbors) in a multigraph into single chains between junction
 *        vertices using a 2-pass flat CSR adjacency representation.
 *
 * Input edges with a negative endpoint or self-loops (`u == v`) are ignored
 * and do not contribute to vertex degrees or emitted chains. A pure degree-2
 * connected component (isolated cycle of length >= 3) is broken at its lowest
 * original vertex index, which is promoted to a junction, emitting a single
 * chain with `isSelfLoop == true` and `isIsolatedCycle == true`.
 *
 * @tparam EndpointFn Callable taking `size_t edgeIdx` and returning
 *         `std::pair<std::int64_t, std::int64_t>` vertex indices (`< 0` marks
 *         an ignored edge).
 * @param nNodes Number of vertices in the multigraph.
 * @param nEdges Number of edges in the multigraph.
 * @param getEndpoints Endpoint accessor for edge `0 <= e < nEdges`.
 * @return DegreeTwoContractionResult Junction mapping and maximal contracted
 *         chains covering all active non-self-loop edges.
 */
template<typename EndpointFn>
[[nodiscard]] DegreeTwoContractionResult
contractDegreeTwoPaths(const size_t nNodes,
                       const size_t nEdges,
                       EndpointFn&& getEndpoints)
{
  DegreeTwoContractionResult result;

  std::vector<size_t> offsets(nNodes + 1, 0);

  // Pass 1: validate endpoints and count CSR degrees of active non-self-loop
  // edges
  for (size_t e = 0; e < nEdges; ++e) {
    const std::pair<std::int64_t, std::int64_t> endpoints = getEndpoints(e);
    const std::int64_t u = endpoints.first;
    const std::int64_t v = endpoints.second;
    if (u < 0 || v < 0) {
      continue;
    }
    const size_t uIdx = static_cast<size_t>(u);
    const size_t vIdx = static_cast<size_t>(v);
    INVALIDARG_EXP_IFN(uIdx < nNodes && vIdx < nNodes,
                       "Node index out of bounds in contractDegreeTwoPaths.");
    if (uIdx != vIdx) {
      offsets[uIdx + 1] += 1;
      offsets[vIdx + 1] += 1;
    }
  }

  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());

  const size_t totalHalfEdges = offsets[nNodes];
  std::vector<detail::HalfEdge> halfEdges(totalHalfEdges);
  std::vector<size_t> cursor(
    offsets.begin(), offsets.begin() + static_cast<std::ptrdiff_t>(nNodes));

  // Pass 2: fill flat CSR half-edge list
  for (size_t e = 0; e < nEdges; ++e) {
    const std::pair<std::int64_t, std::int64_t> endpoints = getEndpoints(e);
    const std::int64_t u = endpoints.first;
    const std::int64_t v = endpoints.second;
    if (u < 0 || v < 0) {
      continue;
    }
    const size_t uIdx = static_cast<size_t>(u);
    const size_t vIdx = static_cast<size_t>(v);
    if (uIdx != vIdx) {
      halfEdges[cursor[uIdx]++] = detail::HalfEdge{ vIdx, e };
      halfEdges[cursor[vIdx]++] = detail::HalfEdge{ uIdx, e };
    }
  }

  // Classify vertices: contractible iff deg == 2 with two distinct neighbors
  std::vector<uint8_t> isJunction(nNodes, 1);
  for (size_t v = 0; v < nNodes; ++v) {
    const size_t start = offsets[v];
    const size_t deg = offsets[v + 1] - start;
    if (deg == 2 &&
        halfEdges[start].neighbor != halfEdges[start + 1].neighbor) {
      isJunction[v] = 0;
    }
  }

  std::vector<uint8_t> edgeVisited(nEdges, 0);

  // Chain extraction pass 1: chains anchored at junctions
  for (size_t u = 0; u < nNodes; ++u) {
    if (isJunction[u] == 0) {
      continue;
    }
    const size_t start = offsets[u];
    const size_t end = offsets[u + 1];
    for (size_t idx = start; idx < end; ++idx) {
      const detail::HalfEdge firstHe = halfEdges[idx];
      if (edgeVisited[firstHe.edge] != 0) {
        continue;
      }

      ContractedChain chain;
      chain.start = u;
      edgeVisited[firstHe.edge] = 1;
      chain.edges.push_back(firstHe.edge);

      size_t next = firstHe.neighbor;
      size_t prevEdge = firstHe.edge;
      while (isJunction[next] == 0) {
        chain.interiorVertices.push_back(next);
        const size_t nStart = offsets[next];
        const detail::HalfEdge nextHe = (halfEdges[nStart].edge != prevEdge)
                                          ? halfEdges[nStart]
                                          : halfEdges[nStart + 1];
        edgeVisited[nextHe.edge] = 1;
        chain.edges.push_back(nextHe.edge);
        next = nextHe.neighbor;
        prevEdge = nextHe.edge;
      }

      chain.end = next;
      chain.isSelfLoop = (u == next);
      chain.isIsolatedCycle = false;
      result.chains.push_back(std::move(chain));
    }
  }

  // Chain extraction pass 2: pure degree-2 isolated cycles
  for (size_t u = 0; u < nNodes; ++u) {
    if (isJunction[u] != 0) {
      continue;
    }
    const detail::HalfEdge firstHe = halfEdges[offsets[u]];
    if (edgeVisited[firstHe.edge] != 0) {
      continue;
    }

    std::vector<size_t> cycleVerts;
    std::vector<size_t> cycleEdges;
    cycleVerts.push_back(u);
    edgeVisited[firstHe.edge] = 1;
    cycleEdges.push_back(firstHe.edge);

    size_t next = firstHe.neighbor;
    size_t prevEdge = firstHe.edge;
    while (next != u) {
      cycleVerts.push_back(next);
      const size_t nStart = offsets[next];
      const detail::HalfEdge nextHe = (halfEdges[nStart].edge != prevEdge)
                                        ? halfEdges[nStart]
                                        : halfEdges[nStart + 1];
      edgeVisited[nextHe.edge] = 1;
      cycleEdges.push_back(nextHe.edge);
      next = nextHe.neighbor;
      prevEdge = nextHe.edge;
    }

    // Since the outer loop scans u = 0..nNodes-1 ascending, no vertex < u can
    // lie on an unvisited isolated cycle, so cycleVerts[0] == u is guaranteed
    // to be the minimum original vertex index on the cycle.
    const size_t minV = cycleVerts[0];
    isJunction[minV] = 1;

    ContractedChain chain;
    chain.start = minV;
    chain.end = minV;
    chain.isSelfLoop = true;
    chain.isIsolatedCycle = true;
    chain.interiorVertices.assign(cycleVerts.begin() + 1, cycleVerts.end());
    chain.edges = std::move(cycleEdges);
    result.chains.push_back(std::move(chain));
  }

  // Finalize compact junction numbering
  result.vertexToJunction.assign(nNodes, kNotJunction);
  for (size_t v = 0; v < nNodes; ++v) {
    if (isJunction[v] != 0) {
      result.vertexToJunction[v] = result.junctionVertices.size();
      result.junctionVertices.push_back(v);
    }
  }

  for (ContractedChain& chain : result.chains) {
    chain.startJunction = result.vertexToJunction[chain.start];
    chain.endJunction = result.vertexToJunction[chain.end];
  }

  return result;
}

} // namespace pylimer_tools::topo
