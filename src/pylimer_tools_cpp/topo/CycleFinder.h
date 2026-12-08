#pragma once

#include "../entities/EntityTypes.h"
#include <functional>
#include <span>

namespace pylimer_tools::entities {
struct BondGraph;
}

namespace pylimer_tools::topo {

/**
 * @brief Enumerate all simple cycles in an undirected multigraph within a
 *        given length range.
 *
 * Cycle length is the number of edges (equal to the number of vertices) in the
 * cycle. Self-loops have length 1, pairs of parallel edges have length 2, and
 * simple cycles of length >= 3 are reported once per undirected vertex cycle
 * (canonicalized with minimum start vertex and second vertex < last vertex),
 * expanded across all combinations of parallel edges along the cycle.
 *
 * @param graph The undirected bond multigraph.
 * @param minLength Minimum cycle length (values <= 0 are treated as 1).
 * @param maxLength Maximum cycle length (values < 0 mean unbounded).
 * @param callback Invoked for each cycle with (vertices, edges); returning
 *                 false stops enumeration immediately.
 */
void
enumerateSimpleCycles(
  const entities::BondGraph& graph,
  int minLength,
  int maxLength,
  const std::function<bool(std::span<const entities::VertexIdx>,
                           std::span<const entities::EdgeIdx>)>& callback);

} // namespace pylimer_tools::topo
