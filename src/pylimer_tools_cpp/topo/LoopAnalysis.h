#pragma once

#include "../entities/Atom.h"
#include "../entities/EntityTypes.h"

#include <Eigen/Core>
#include <map>
#include <span>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::entities {
class Universe;
}

namespace pylimer_tools::topo {

struct LoopIntersectionInfo
{
  std::vector<entities::Atom> involvedAtoms{};
  long int edge1 = -1;
  long int edge2 = -1;
  Eigen::Vector3d intersectionPoint = Eigen::Vector3d::Zero();
  double direction = 0.0;
};

/**
 * @brief Enumerate all simple cycles in the universe's bond graph up to
 *        @p maxLength.
 *
 * @param u The universe whose bond graph is searched.
 * @param crossLinkerType Unused; kept for API compatibility.
 * @param maxLength Maximum cycle length (values < 0 mean unbounded).
 * @param skipSelfLoops If true, omit length-1 self-loops.
 * @param edges Optional output vector populated with edge indices per cycle
 *              (cleared before populating if non-null).
 * @return Vector of vertex-index cycles.
 */
[[nodiscard]] std::vector<std::vector<entities::VertexIdx>>
findLoops(const entities::Universe& u,
          int crossLinkerType,
          int maxLength = -1,
          bool skipSelfLoops = false,
          std::vector<std::vector<entities::EdgeIdx>>* edges = nullptr);

/**
 * @brief Count simple cycles in the universe grouped by cycle length.
 *
 * @param u The universe whose bond graph is searched.
 * @param maxLength Maximum cycle length (values < 0 mean unbounded).
 * @return Map from cycle length (number of vertices) to cycle count.
 */
[[nodiscard]] std::unordered_map<int, int>
countLoopLengths(const entities::Universe& u, int maxLength = -1);

/**
 * @brief Find all simple cycles and group them by the number of crosslinker
 *        atoms they contain.
 *
 * @param u The universe whose bond graph is searched.
 * @param crossLinkerType Atom type considered a crosslinker.
 * @param maxLength Maximum cycle length (values < 0 mean unbounded).
 * @param skipSelfLoops If true, omit length-1 self-loops.
 * @return Map from crosslinker count in the cycle to atom cycles.
 */
[[nodiscard]] std::map<int, std::vector<std::vector<entities::Atom>>>
findLoopsOfAtoms(const entities::Universe& u,
                 int crossLinkerType,
                 int maxLength = -1,
                 bool skipSelfLoops = false);

/**
 * @brief Find a minimal-order simple loop starting from @p loopStart with
 *        first step toward @p loopStep1.
 *
 * @param u The universe whose bond graph is searched.
 * @param loopStart Starting atom ID.
 * @param loopStep1 Next atom ID along the first bond.
 * @param maxLength Maximum loop length (values < 0 mean unbounded).
 * @param skipSelfLoops If true, disallow length-1 self-loops when
 *                      @p loopStart == @p loopStep1.
 * @return Ordered atoms forming the minimal-order loop, or empty if none found.
 */
[[nodiscard]] std::vector<entities::Atom>
findMinimalOrderLoopFrom(const entities::Universe& u,
                         entities::AtomId loopStart,
                         entities::AtomId loopStep1,
                         int maxLength = -1,
                         bool skipSelfLoops = false);

/**
 * @brief Check whether the universe contains at least one simple cycle with
 *        non-zero net periodic boundary winding.
 *
 * @param u The universe to check.
 * @param crossLinkerType Unused; kept for API compatibility.
 * @param maxLength Maximum cycle length to consider (values < 0 mean
 *                  unbounded).
 * @return True if a PBC-winding simple cycle exists within @p maxLength.
 */
[[nodiscard]] bool
hasInfiniteStrand(const entities::Universe& u,
                  int crossLinkerType,
                  int maxLength = -1);

/**
 * @brief Detect topological linking intersections between two closed loops in
 *        periodic boundary conditions.
 *
 * @param u The universe providing atom coordinates, atoms, and periodic box.
 * @param vertexIndicesLoop1 Ordered vertex indices of loop 1.
 * @param vertexIndicesLoop2 Ordered vertex indices of loop 2.
 * @param edgeIndicesLoop1 Optional edge indices of loop 1 (empty or same size
 *                         as @p vertexIndicesLoop1).
 * @param edgeIndicesLoop2 Optional edge indices of loop 2 (empty or same size
 *                         as @p vertexIndicesLoop2).
 * @return List of surviving signed intersection hits after linking
 * cancellation.
 */
[[nodiscard]] std::vector<LoopIntersectionInfo>
findLoopEntanglements(const entities::Universe& u,
                      std::span<const entities::VertexIdx> vertexIndicesLoop1,
                      std::span<const entities::VertexIdx> vertexIndicesLoop2,
                      std::span<const entities::EdgeIdx> edgeIndicesLoop1 = {},
                      std::span<const entities::EdgeIdx> edgeIndicesLoop2 = {});

} // namespace pylimer_tools::topo
