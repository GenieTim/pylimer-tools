#ifndef ENTANGLEMENT_DETECTOR_INTERNAL_H
#define ENTANGLEMENT_DETECTOR_INTERNAL_H

#include "../entities/Universe.h"
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace pylimer_tools::topo::entanglement_detection::detail {

/**
 * @brief Stamp all vertices within <= maxDepth bonds of source using an
 * epoch counter to avoid clearing bfsVisited between queries.
 */
inline void
runBoundedBfs(const pylimer_tools::entities::BondGraph& graph,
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

} // namespace pylimer_tools::topo::entanglement_detection::detail

#endif // ENTANGLEMENT_DETECTOR_INTERNAL_H
