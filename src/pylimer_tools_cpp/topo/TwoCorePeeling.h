#pragma once

#include "../utils/utilityMacros.h"
#include <cstddef>
#include <numeric>
#include <utility>
#include <vector>

namespace pylimer_tools::topo {

struct MultigraphTwoCoreResult
{
  std::vector<bool> nodeIsPeeled{};
  std::vector<bool> edgeIsPeeled{};
};

/**
 * @brief Peels degree <= 1 leaves (excluding nodes with primary self-loops)
 *        from a multigraph using a 2-pass flat CSR adjacency representation.
 *
 * @tparam EndpointFn Callable taking `size_t edgeIdx` and returning
 *         `std::pair<long int, long int>` node indices (`< 0` marks an ignored
 *         or ring edge that is treated as peeled and excluded from adjacency).
 * @param nNodes Number of nodes in the multigraph.
 * @param nEdges Number of edges in the multigraph.
 * @param getEndpoints Endpoint accessor for edge `0 <= e < nEdges`.
 * @return MultigraphTwoCoreResult Peel status for all nodes and edges.
 */
template<typename EndpointFn>
[[nodiscard]] MultigraphTwoCoreResult
peelMultigraphTwoCore(const size_t nNodes,
                      const size_t nEdges,
                      EndpointFn&& getEndpoints)
{
  MultigraphTwoCoreResult result;
  result.nodeIsPeeled.assign(nNodes, false);
  result.edgeIsPeeled.assign(nEdges, false);

  std::vector<size_t> offsets(nNodes + 1, 0);
  std::vector<size_t> activeNonLoopDegree(nNodes, 0);
  std::vector<size_t> primaryLoopCount(nNodes, 0);

  // Pass 1: validate endpoints, count primary self-loops and CSR degrees
  for (size_t e = 0; e < nEdges; ++e) {
    const std::pair<long int, long int> endpoints = getEndpoints(e);
    const long int u = endpoints.first;
    const long int v = endpoints.second;
    if (u < 0 || v < 0) {
      result.edgeIsPeeled[e] = true;
      continue;
    }
    const size_t uIdx = static_cast<size_t>(u);
    const size_t vIdx = static_cast<size_t>(v);
    INVALIDARG_EXP_IFN(uIdx < nNodes && vIdx < nNodes,
                       "Node index out of bounds in peelMultigraphTwoCore.");
    if (uIdx == vIdx) {
      primaryLoopCount[uIdx] += 1;
    } else {
      offsets[uIdx + 1] += 1;
      offsets[vIdx + 1] += 1;
      activeNonLoopDegree[uIdx] += 1;
      activeNonLoopDegree[vIdx] += 1;
    }
  }

  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());

  const size_t totalHalfEdges = offsets[nNodes];
  std::vector<size_t> incidentEdges(totalHalfEdges);
  std::vector<size_t> cursor(
    offsets.begin(), offsets.begin() + static_cast<std::ptrdiff_t>(nNodes));
  // Pass 2: fill flat CSR incident edge list
  for (size_t e = 0; e < nEdges; ++e) {
    if (result.edgeIsPeeled[e]) {
      continue;
    }
    const std::pair<long int, long int> endpoints = getEndpoints(e);
    const size_t uIdx = static_cast<size_t>(endpoints.first);
    const size_t vIdx = static_cast<size_t>(endpoints.second);
    if (uIdx != vIdx) {
      incidentEdges[cursor[uIdx]++] = e;
      incidentEdges[cursor[vIdx]++] = e;
    }
  }

  std::vector<size_t> peelQueue;
  peelQueue.reserve(nNodes);
  for (size_t u = 0; u < nNodes; ++u) {
    if (activeNonLoopDegree[u] <= 1 && primaryLoopCount[u] == 0) {
      peelQueue.push_back(u);
      result.nodeIsPeeled[u] = true;
    }
  }

  size_t qHead = 0;
  while (qHead < peelQueue.size()) {
    const size_t u = peelQueue[qHead++];
    const size_t start = offsets[u];
    const size_t end = offsets[u + 1];
    for (size_t idx = start; idx < end; ++idx) {
      const size_t e = incidentEdges[idx];
      if (result.edgeIsPeeled[e]) {
        continue;
      }
      result.edgeIsPeeled[e] = true;
      const std::pair<long int, long int> endpoints = getEndpoints(e);
      const size_t eu = static_cast<size_t>(endpoints.first);
      const size_t ev = static_cast<size_t>(endpoints.second);
      const size_t other = (eu == u) ? ev : eu;
      if (activeNonLoopDegree[u] > 0) {
        activeNonLoopDegree[u] -= 1;
      }
      if (activeNonLoopDegree[other] > 0) {
        activeNonLoopDegree[other] -= 1;
        if (activeNonLoopDegree[other] <= 1 && primaryLoopCount[other] == 0 &&
            !result.nodeIsPeeled[other]) {
          peelQueue.push_back(other);
          result.nodeIsPeeled[other] = true;
        }
      }
    }
  }

  return result;
}

}
