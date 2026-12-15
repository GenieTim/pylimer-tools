#include "CycleFinder.h"

#include "../entities/UniverseState.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::topo {

namespace {

  struct EdgeRange
  {
    uint32_t begin = 0;
    uint32_t end = 0;
  };

  struct SimpleEdgeGroup
  {
    entities::VertexIdx neighbor = 0;
    uint32_t edgeBegin = 0;
    uint32_t edgeEnd = 0;
  };

  struct SimpleMultigraph
  {
    entities::VertexIdx nrOfVertices = 0;
    std::vector<uint32_t> offsets{};
    std::vector<SimpleEdgeGroup> adj{};
    std::vector<entities::EdgeIdx> flatParallelEdges{};
  };

  struct BoundedDfsFrame
  {
    entities::VertexIdx vertex = 0;
    uint32_t adjIdx = 0;
    uint32_t adjEnd = 0;
  };

  struct TarjanFrame
  {
    entities::VertexIdx vertex = 0;
    entities::VertexIdx parent = entities::kInvalidVertexIdx;
    uint32_t adjIdx = 0;
    uint32_t adjEnd = 0;
    entities::VertexIdx activeChild = entities::kInvalidVertexIdx;
  };

  struct JohnsonFrame
  {
    entities::VertexIdx vertex = 0;
    uint32_t adjBegin = 0;
    uint32_t adjIdx = 0;
    uint32_t adjEnd = 0;
    bool foundCycle = false;
    bool waitingForChild = false;
  };

  using CycleCallback = std::function<bool(std::span<const entities::VertexIdx>,
                                           std::span<const entities::EdgeIdx>)>;

  /**
   * @brief Binary-search for the first neighbor >= target in
   * simpleAdj[begin..end).
   */
  uint32_t findNeighborLowerBound(const std::vector<SimpleEdgeGroup>& adj,
                                  const uint32_t beginIdx,
                                  const uint32_t endIdx,
                                  const entities::VertexIdx target)
  {
    const SimpleEdgeGroup* const base = adj.data();
    const SimpleEdgeGroup* const it = std::lower_bound(
      base + beginIdx,
      base + endIdx,
      target,
      [](const SimpleEdgeGroup& grp, const entities::VertexIdx val) {
        return grp.neighbor < val;
      });
    return static_cast<uint32_t>(it - base);
  }

  /**
   * @brief Binary-search for the first neighbor > target in
   * simpleAdj[begin..end).
   */
  uint32_t findNeighborUpperBound(const std::vector<SimpleEdgeGroup>& adj,
                                  const uint32_t beginIdx,
                                  const uint32_t endIdx,
                                  const entities::VertexIdx target)
  {
    const SimpleEdgeGroup* const base = adj.data();
    const SimpleEdgeGroup* const it = std::upper_bound(
      base + beginIdx,
      base + endIdx,
      target,
      [](const entities::VertexIdx val, const SimpleEdgeGroup& grp) {
        return val < grp.neighbor;
      });
    return static_cast<uint32_t>(it - base);
  }

  /**
   * @brief Emit all length-1 cycles (self-loops). Returns false if stopped
   * early.
   */
  bool emitLength1Cycles(const entities::BondGraph& graph,
                         const CycleCallback& callback)
  {
    const size_t nrOfEdges = graph.nrOfEdges();
    std::array<entities::VertexIdx, 1> verts{};
    std::array<entities::EdgeIdx, 1> edges{};
    for (size_t e = 0; e < nrOfEdges; ++e) {
      const entities::VertexIdx u = graph.edgeFrom[e];
      const entities::VertexIdx v = graph.edgeTo[e];
      if (u >= graph.nrOfVertices || v >= graph.nrOfVertices) {
        throw std::out_of_range(
          "BondGraph edge endpoint exceeds nrOfVertices.");
      }
      if (u == v) {
        verts[0] = u;
        edges[0] = static_cast<entities::EdgeIdx>(e);
        if (!callback(verts, edges)) {
          return false;
        }
      }
    }
    return true;
  }

  /**
   * @brief Build simplified CSR adjacency list excluding self-loops, grouping
   *        parallel edges per undirected neighbor sorted by neighbor ascending.
   */
  SimpleMultigraph buildSimpleMultigraph(const entities::BondGraph& graph)
  {
    SimpleMultigraph result{};
    const entities::VertexIdx nVerts =
      static_cast<entities::VertexIdx>(graph.nrOfVertices);
    result.nrOfVertices = nVerts;
    const size_t nrOfEdges = graph.nrOfEdges();

    std::vector<uint32_t> rawDeg(nVerts, 0);
    for (size_t e = 0; e < nrOfEdges; ++e) {
      const entities::VertexIdx u = graph.edgeFrom[e];
      const entities::VertexIdx v = graph.edgeTo[e];
      if (u >= nVerts || v >= nVerts) {
        throw std::out_of_range(
          "BondGraph edge endpoint exceeds nrOfVertices.");
      }
      if (u != v) {
        ++rawDeg[u];
        ++rawDeg[v];
      }
    }

    std::vector<uint32_t> rawOffsets(static_cast<size_t>(nVerts) + 1, 0);
    for (entities::VertexIdx u = 0; u < nVerts; ++u) {
      rawOffsets[u + 1] = rawOffsets[u] + rawDeg[u];
    }

    const uint32_t totalHalfEdges = rawOffsets[nVerts];
    std::vector<std::pair<entities::VertexIdx, entities::EdgeIdx>> rawAdj(
      totalHalfEdges);
    std::vector<uint32_t> writePos = rawOffsets;

    for (size_t e = 0; e < nrOfEdges; ++e) {
      const entities::VertexIdx u = graph.edgeFrom[e];
      const entities::VertexIdx v = graph.edgeTo[e];
      if (u != v) {
        const entities::EdgeIdx edgeIdx = static_cast<entities::EdgeIdx>(e);
        rawAdj[writePos[u]++] = { v, edgeIdx };
        rawAdj[writePos[v]++] = { u, edgeIdx };
      }
    }

    result.offsets.resize(static_cast<size_t>(nVerts) + 1, 0);
    result.flatParallelEdges.resize(totalHalfEdges);
    result.adj.reserve(totalHalfEdges);

    for (entities::VertexIdx u = 0; u < nVerts; ++u) {
      const uint32_t beginIdx = rawOffsets[u];
      const uint32_t endIdx = rawOffsets[u + 1];
      std::sort(rawAdj.begin() + beginIdx,
                rawAdj.begin() + endIdx,
                [](const std::pair<entities::VertexIdx, entities::EdgeIdx>& a,
                   const std::pair<entities::VertexIdx, entities::EdgeIdx>& b) {
                  if (a.first != b.first) {
                    return a.first < b.first;
                  }
                  return a.second < b.second;
                });

      result.offsets[u] = static_cast<uint32_t>(result.adj.size());
      uint32_t idx = beginIdx;
      while (idx < endIdx) {
        const entities::VertexIdx nbr = rawAdj[idx].first;
        const uint32_t groupBegin = idx;
        while (idx < endIdx && rawAdj[idx].first == nbr) {
          result.flatParallelEdges[idx] = rawAdj[idx].second;
          ++idx;
        }
        result.adj.push_back(SimpleEdgeGroup{ nbr, groupBegin, idx });
      }
    }
    result.offsets[nVerts] = static_cast<uint32_t>(result.adj.size());

    return result;
  }

  /**
   * @brief Emit all length-2 cycles (pairs of parallel edges). Returns false if
   *        stopped early.
   */
  bool emitLength2Cycles(const SimpleMultigraph& simpleGraph,
                         const CycleCallback& callback)
  {
    std::array<entities::VertexIdx, 2> verts{};
    std::array<entities::EdgeIdx, 2> edges{};
    for (entities::VertexIdx u = 0; u < simpleGraph.nrOfVertices; ++u) {
      const uint32_t beginIdx = simpleGraph.offsets[u];
      const uint32_t endIdx = simpleGraph.offsets[u + 1];
      const uint32_t gtBegin =
        findNeighborUpperBound(simpleGraph.adj, beginIdx, endIdx, u);
      for (uint32_t idx = gtBegin; idx < endIdx; ++idx) {
        const SimpleEdgeGroup& grp = simpleGraph.adj[idx];
        if (grp.edgeEnd - grp.edgeBegin < 2) {
          continue;
        }
        verts[0] = u;
        verts[1] = grp.neighbor;
        for (uint32_t i = grp.edgeBegin; i < grp.edgeEnd; ++i) {
          edges[0] = simpleGraph.flatParallelEdges[i];
          for (uint32_t j = i + 1; j < grp.edgeEnd; ++j) {
            edges[1] = simpleGraph.flatParallelEdges[j];
            if (!callback(verts, edges)) {
              return false;
            }
          }
        }
      }
    }
    return true;
  }

  /**
   * @brief Strip vertices outside the 2-core of the simplified graph.
   *        No simple cycle of length >= 3 can include any vertex outside this
   *        2-core.
   */
  void pruneToTwoCore(SimpleMultigraph& simpleGraph)
  {
    const entities::VertexIdx nVerts = simpleGraph.nrOfVertices;
    std::vector<uint8_t> inCore(nVerts, 1);
    std::vector<uint32_t> deg(nVerts, 0);
    std::vector<entities::VertexIdx> peelQueue;

    for (entities::VertexIdx u = 0; u < nVerts; ++u) {
      deg[u] = simpleGraph.offsets[u + 1] - simpleGraph.offsets[u];
      if (deg[u] < 2) {
        inCore[u] = 0;
        peelQueue.push_back(u);
      }
    }

    while (!peelQueue.empty()) {
      const entities::VertexIdx u = peelQueue.back();
      peelQueue.pop_back();
      const uint32_t beginIdx = simpleGraph.offsets[u];
      const uint32_t endIdx = simpleGraph.offsets[u + 1];
      for (uint32_t idx = beginIdx; idx < endIdx; ++idx) {
        const entities::VertexIdx v = simpleGraph.adj[idx].neighbor;
        if (inCore[v] != 0) {
          --deg[v];
          if (deg[v] < 2) {
            inCore[v] = 0;
            peelQueue.push_back(v);
          }
        }
      }
    }

    uint32_t writePos = 0;
    for (entities::VertexIdx u = 0; u < nVerts; ++u) {
      const uint32_t oldBegin = simpleGraph.offsets[u];
      const uint32_t oldEnd = simpleGraph.offsets[u + 1];
      simpleGraph.offsets[u] = writePos;
      if (inCore[u] == 0) {
        continue;
      }
      for (uint32_t idx = oldBegin; idx < oldEnd; ++idx) {
        if (inCore[simpleGraph.adj[idx].neighbor] != 0) {
          simpleGraph.adj[writePos++] = simpleGraph.adj[idx];
        }
      }
    }
    simpleGraph.offsets[nVerts] = writePos;
    simpleGraph.adj.resize(writePos);
  }

  /**
   * @brief Expand all parallel-edge combinations for a simple vertex cycle and
   *        invoke callback for each. Returns false if stopped early.
   */
  bool emitParallelEdgeCombinations(
    const std::span<const entities::VertexIdx> pathVerts,
    const std::vector<EdgeRange>& pathEdgeRanges,
    const std::vector<entities::EdgeIdx>& flatParallelEdges,
    std::vector<uint32_t>& edgeCursors,
    std::vector<entities::EdgeIdx>& chosenEdges,
    const CycleCallback& callback)
  {
    const size_t cycleLen = pathVerts.size();
    edgeCursors.resize(cycleLen);
    chosenEdges.resize(cycleLen);

    bool hasMultiple = false;
    for (size_t i = 0; i < cycleLen; ++i) {
      edgeCursors[i] = pathEdgeRanges[i].begin;
      chosenEdges[i] = flatParallelEdges[edgeCursors[i]];
      if (pathEdgeRanges[i].end - pathEdgeRanges[i].begin > 1) {
        hasMultiple = true;
      }
    }

    if (!hasMultiple) {
      return callback(pathVerts, chosenEdges);
    }

    while (true) {
      if (!callback(pathVerts, chosenEdges)) {
        return false;
      }
      bool advanced = false;
      for (size_t i = cycleLen; i-- > 0;) {
        ++edgeCursors[i];
        if (edgeCursors[i] < pathEdgeRanges[i].end) {
          chosenEdges[i] = flatParallelEdges[edgeCursors[i]];
          advanced = true;
          break;
        }
        edgeCursors[i] = pathEdgeRanges[i].begin;
        chosenEdges[i] = flatParallelEdges[edgeCursors[i]];
      }
      if (!advanced) {
        return true;
      }
    }
  }

  /**
   * @brief Scratch memory for the search for bounded cycles from one root.
   */
  struct BoundedCycleScratch
  {
    explicit BoundedCycleScratch(const entities::VertexIdx nVerts)
      : distToS(nVerts, std::numeric_limits<int>::max())
      , onPath(nVerts, 0)
    {
    }

    std::vector<int> distToS;
    std::vector<uint8_t> onPath;
    std::vector<entities::VertexIdx> bfsVisited;
    std::vector<entities::VertexIdx> bfsQueue;
    std::vector<entities::VertexIdx> pathVerts;
    std::vector<EdgeRange> pathEdgeRanges;
    std::vector<BoundedDfsFrame> dfsStack;
    std::vector<uint32_t> edgeCursors;
    std::vector<entities::EdgeIdx> chosenEdges;
  };

  /**
   * @brief Enumerate all bounded simple cycles whose smallest vertex is `s`.
   *        Returns true if the callback requested to stop.
   */
  bool enumerateBoundedCyclesFromRoot(const SimpleMultigraph& simpleGraph,
                                      const size_t minLenSz,
                                      const size_t maxLenSz,
                                      const int maxLength,
                                      const entities::VertexIdx s,
                                      BoundedCycleScratch& scratch,
                                      const CycleCallback& callback)
  {
    constexpr int kInfDist = std::numeric_limits<int>::max();
    std::vector<int>& distToS = scratch.distToS;
    std::vector<uint8_t>& onPath = scratch.onPath;
    std::vector<entities::VertexIdx>& bfsVisited = scratch.bfsVisited;
    std::vector<entities::VertexIdx>& bfsQueue = scratch.bfsQueue;
    std::vector<entities::VertexIdx>& pathVerts = scratch.pathVerts;
    std::vector<EdgeRange>& pathEdgeRanges = scratch.pathEdgeRanges;
    std::vector<BoundedDfsFrame>& dfsStack = scratch.dfsStack;
    std::vector<uint32_t>& edgeCursors = scratch.edgeCursors;
    std::vector<entities::EdgeIdx>& chosenEdges = scratch.chosenEdges;

    const uint32_t sBegin = simpleGraph.offsets[s];
    const uint32_t sEnd = simpleGraph.offsets[s + 1];
    if (sEnd - sBegin < 2) {
      return false;
    }
    const uint32_t sGtBegin =
      findNeighborUpperBound(simpleGraph.adj, sBegin, sEnd, s);
    if (sEnd - sGtBegin < 2) {
      return false;
    }

    // BFS in induced subgraph {v >= s} up to distance maxLength - 1.
    bfsVisited.clear();
    bfsQueue.clear();
    distToS[s] = 0;
    bfsVisited.push_back(s);
    bfsQueue.push_back(s);

    size_t qHead = 0;
    while (qHead < bfsQueue.size()) {
      const entities::VertexIdx u = bfsQueue[qHead++];
      const int uDist = distToS[u];
      if (uDist >= maxLength - 1) {
        continue;
      }
      const int nextDist = uDist + 1;
      const uint32_t uBegin =
        (u == s) ? sGtBegin
                 : findNeighborLowerBound(simpleGraph.adj,
                                          simpleGraph.offsets[u],
                                          simpleGraph.offsets[u + 1],
                                          s);
      const uint32_t uEnd = simpleGraph.offsets[u + 1];
      for (uint32_t idx = uBegin; idx < uEnd; ++idx) {
        const entities::VertexIdx w = simpleGraph.adj[idx].neighbor;
        if (distToS[w] == kInfDist) {
          distToS[w] = nextDist;
          bfsVisited.push_back(w);
          bfsQueue.push_back(w);
        }
      }
    }

    // Iterative DFS starting from s. Skipping s's largest neighbor as
    // pathVerts[1] is exact because pathVerts[1] < u could never hold there.
    pathVerts.clear();
    pathEdgeRanges.clear();
    dfsStack.clear();

    pathVerts.push_back(s);
    onPath[s] = 1;
    dfsStack.push_back(BoundedDfsFrame{ s, sGtBegin, sEnd - 1 });

    bool stopped = false;
    while (!dfsStack.empty()) {
      BoundedDfsFrame& frame = dfsStack.back();
      if (frame.adjIdx == frame.adjEnd) {
        onPath[frame.vertex] = 0;
        pathVerts.pop_back();
        if (!pathEdgeRanges.empty()) {
          pathEdgeRanges.pop_back();
        }
        dfsStack.pop_back();
        continue;
      }

      const SimpleEdgeGroup& grp = simpleGraph.adj[frame.adjIdx++];
      const entities::VertexIdx w = grp.neighbor;
      const size_t depth = pathVerts.size() - 1;

      if (w == s) {
        if (depth >= 2 && depth + 1 >= minLenSz &&
            pathVerts[1] < frame.vertex) {
          pathEdgeRanges.push_back(EdgeRange{ grp.edgeBegin, grp.edgeEnd });
          const bool ok =
            emitParallelEdgeCombinations(pathVerts,
                                         pathEdgeRanges,
                                         simpleGraph.flatParallelEdges,
                                         edgeCursors,
                                         chosenEdges,
                                         callback);
          pathEdgeRanges.pop_back();
          if (!ok) {
            stopped = true;
            break;
          }
        }
      } else if (onPath[w] == 0 && distToS[w] != kInfDist &&
                 depth + 1 + static_cast<size_t>(distToS[w]) <= maxLenSz) {
        const uint32_t wBegin =
          findNeighborLowerBound(simpleGraph.adj,
                                 simpleGraph.offsets[w],
                                 simpleGraph.offsets[w + 1],
                                 s);
        const uint32_t wEnd = simpleGraph.offsets[w + 1];
        onPath[w] = 1;
        pathVerts.push_back(w);
        pathEdgeRanges.push_back(EdgeRange{ grp.edgeBegin, grp.edgeEnd });
        dfsStack.push_back(BoundedDfsFrame{ w, wBegin, wEnd });
      }
    }

    if (stopped) {
      return true;
    }

    for (const entities::VertexIdx v : bfsVisited) {
      distToS[v] = kInfDist;
    }

    return false;
  }

  /**
   * @brief Cycles found from one root, stored flat for later replay.
   */
  struct BufferedCycles
  {
    std::vector<entities::VertexIdx> verts;
    std::vector<entities::EdgeIdx> edges;
    std::vector<uint32_t> lengths;

    void clear()
    {
      this->verts.clear();
      this->edges.clear();
      this->lengths.clear();
    }
  };

  /**
   * @brief Enumerate simple cycles of length in [effMin, maxLength] with
   *        maxLength >= 3 using shortest-path-pruned iterative DFS.
   *        The searches from different roots are independent: they run in
   *        parallel in blocks, and the cycles are passed to the callback
   *        serially, in the same order as a serial search would find them.
   */
  void enumerateBoundedCycles(const SimpleMultigraph& simpleGraph,
                              const int effMin,
                              const int maxLength,
                              const CycleCallback& callback)
  {
    const entities::VertexIdx nVerts = simpleGraph.nrOfVertices;
    const size_t minLenSz = static_cast<size_t>(effMin);
    const size_t maxLenSz = static_cast<size_t>(maxLength);

    int nThreads = 1;
#ifdef OPENMP_FOUND
    nThreads = omp_get_max_threads();
#endif
    constexpr size_t kMinVerticesForParallel = 2048;
    if (nThreads <= 1 || nVerts < kMinVerticesForParallel) {
      BoundedCycleScratch scratch(nVerts);
      for (entities::VertexIdx s = 0; s < nVerts; ++s) {
        if (enumerateBoundedCyclesFromRoot(simpleGraph,
                                           minLenSz,
                                           maxLenSz,
                                           maxLength,
                                           s,
                                           scratch,
                                           callback)) {
          return;
        }
      }
      return;
    }

    constexpr size_t kRootsPerBlock = 512;
    std::vector<BufferedCycles> buffers(kRootsPerBlock);
    std::vector<BoundedCycleScratch> scratches;
    scratches.reserve(static_cast<size_t>(nThreads));
    for (int t = 0; t < nThreads; ++t) {
      scratches.emplace_back(nVerts);
    }

    for (size_t blockStart = 0; blockStart < static_cast<size_t>(nVerts);
         blockStart += kRootsPerBlock) {
      const size_t blockEnd =
        std::min(static_cast<size_t>(nVerts), blockStart + kRootsPerBlock);
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic, 4)
#endif
      for (size_t root = blockStart; root < blockEnd; ++root) {
        int tid = 0;
#ifdef OPENMP_FOUND
        tid = omp_get_thread_num();
#endif
        BufferedCycles& buffer = buffers[root - blockStart];
        buffer.clear();
        const CycleCallback collect =
          [&buffer](const std::span<const entities::VertexIdx> verts,
                    const std::span<const entities::EdgeIdx> edges) {
            buffer.verts.insert(buffer.verts.end(), verts.begin(), verts.end());
            buffer.edges.insert(buffer.edges.end(), edges.begin(), edges.end());
            buffer.lengths.push_back(static_cast<uint32_t>(verts.size()));
            return true;
          };
        enumerateBoundedCyclesFromRoot(simpleGraph,
                                       minLenSz,
                                       maxLenSz,
                                       maxLength,
                                       static_cast<entities::VertexIdx>(root),
                                       scratches[static_cast<size_t>(tid)],
                                       collect);
      }

      for (size_t root = blockStart; root < blockEnd; ++root) {
        const BufferedCycles& buffer = buffers[root - blockStart];
        size_t offset = 0;
        for (const uint32_t len : buffer.lengths) {
          if (!callback(std::span<const entities::VertexIdx>(
                          buffer.verts.data() + offset, len),
                        std::span<const entities::EdgeIdx>(
                          buffer.edges.data() + offset, len))) {
            return;
          }
          offset += len;
        }
      }
    }
  }

  /**
   * @brief Collect all vertices >= s sharing a biconnected block of size >= 3
   *        with s in the induced subgraph {v >= s}, using iterative Tarjan DFS.
   */
  void collectBiconnectedActiveVertices(
    const SimpleMultigraph& simpleGraph,
    const entities::VertexIdx s,
    const uint32_t sGtBegin,
    const uint32_t sEnd,
    std::vector<int>& disc,
    std::vector<int>& low,
    std::vector<entities::VertexIdx>& tarjanVisited,
    std::vector<std::pair<entities::VertexIdx, entities::VertexIdx>>& edgeStack,
    std::vector<TarjanFrame>& tarjanStack,
    std::vector<uint8_t>& inActive,
    std::vector<entities::VertexIdx>& activeVerts)
  {
    int timer = 0;
    tarjanVisited.clear();
    edgeStack.clear();
    tarjanStack.clear();
    activeVerts.clear();

    disc[s] = timer;
    low[s] = timer;
    ++timer;
    tarjanVisited.push_back(s);
    tarjanStack.push_back(TarjanFrame{ s,
                                       entities::kInvalidVertexIdx,
                                       sGtBegin,
                                       sEnd,
                                       entities::kInvalidVertexIdx });

    while (!tarjanStack.empty()) {
      TarjanFrame& frame = tarjanStack.back();
      if (frame.activeChild != entities::kInvalidVertexIdx) {
        const entities::VertexIdx child = frame.activeChild;
        frame.activeChild = entities::kInvalidVertexIdx;
        low[frame.vertex] = std::min(low[frame.vertex], low[child]);
        if (low[child] >= disc[frame.vertex]) {
          size_t cutIdx = edgeStack.size();
          while (cutIdx > 0) {
            --cutIdx;
            if (edgeStack[cutIdx].first == frame.vertex &&
                edgeStack[cutIdx].second == child) {
              break;
            }
          }
          const size_t blockEdgeCount = edgeStack.size() - cutIdx;
          // Only biconnected blocks attached to root s with >= 2 edges can
          // contain simple cycles passing through s.
          if (frame.vertex == s && blockEdgeCount >= 2) {
            for (size_t idx = cutIdx; idx < edgeStack.size(); ++idx) {
              const entities::VertexIdx a = edgeStack[idx].first;
              const entities::VertexIdx b = edgeStack[idx].second;
              if (inActive[a] == 0) {
                inActive[a] = 1;
                activeVerts.push_back(a);
              }
              if (inActive[b] == 0) {
                inActive[b] = 1;
                activeVerts.push_back(b);
              }
            }
          }
          edgeStack.resize(cutIdx);
        }
      }

      bool pushedChild = false;
      while (frame.adjIdx < frame.adjEnd) {
        const entities::VertexIdx w = simpleGraph.adj[frame.adjIdx++].neighbor;
        if (w == frame.parent) {
          continue;
        }
        if (disc[w] == -1) {
          edgeStack.emplace_back(frame.vertex, w);
          disc[w] = timer;
          low[w] = timer;
          ++timer;
          tarjanVisited.push_back(w);
          frame.activeChild = w;
          const uint32_t wBegin =
            findNeighborLowerBound(simpleGraph.adj,
                                   simpleGraph.offsets[w],
                                   simpleGraph.offsets[w + 1],
                                   s);
          const uint32_t wEnd = simpleGraph.offsets[w + 1];
          tarjanStack.push_back(TarjanFrame{
            w, frame.vertex, wBegin, wEnd, entities::kInvalidVertexIdx });
          pushedChild = true;
          break;
        } else if (disc[w] < disc[frame.vertex]) {
          edgeStack.emplace_back(frame.vertex, w);
          low[frame.vertex] = std::min(low[frame.vertex], disc[w]);
        }
      }

      if (!pushedChild) {
        tarjanStack.pop_back();
      }
    }

    for (const entities::VertexIdx v : tarjanVisited) {
      disc[v] = -1;
      low[v] = -1;
    }
  }

  /**
   * @brief Enumerate all simple cycles of length >= effMin (unbounded max)
   *        using Tarjan biconnected-component pruning + iterative Johnson's
   *        algorithm on {v >= s}.
   */
  void enumerateUnboundedCycles(const SimpleMultigraph& simpleGraph,
                                const int effMin,
                                const CycleCallback& callback)
  {
    const entities::VertexIdx nVerts = simpleGraph.nrOfVertices;
    const size_t minLenSz = static_cast<size_t>(effMin);

    std::vector<int> disc(nVerts, -1);
    std::vector<int> low(nVerts, -1);
    std::vector<entities::VertexIdx> tarjanVisited;
    std::vector<std::pair<entities::VertexIdx, entities::VertexIdx>> edgeStack;
    std::vector<TarjanFrame> tarjanStack;

    std::vector<uint8_t> inActive(nVerts, 0);
    std::vector<entities::VertexIdx> activeVerts;
    std::vector<uint8_t> blocked(nVerts, 0);
    std::vector<std::vector<entities::VertexIdx>> blockedMap(nVerts);
    std::vector<entities::VertexIdx> unblockStack;

    std::vector<entities::VertexIdx> pathVerts;
    std::vector<EdgeRange> pathEdgeRanges;
    std::vector<JohnsonFrame> johnsonStack;
    std::vector<uint32_t> edgeCursors;
    std::vector<entities::EdgeIdx> chosenEdges;

    auto unblock = [&](const entities::VertexIdx startVertex) {
      unblockStack.clear();
      unblockStack.push_back(startVertex);
      while (!unblockStack.empty()) {
        const entities::VertexIdx u = unblockStack.back();
        unblockStack.pop_back();
        if (blocked[u] != 0) {
          blocked[u] = 0;
          for (const entities::VertexIdx w : blockedMap[u]) {
            if (blocked[w] != 0) {
              unblockStack.push_back(w);
            }
          }
          blockedMap[u].clear();
        }
      }
    };

    for (entities::VertexIdx s = 0; s < nVerts; ++s) {
      const uint32_t sBegin = simpleGraph.offsets[s];
      const uint32_t sEnd = simpleGraph.offsets[s + 1];
      if (sEnd - sBegin < 2) {
        continue;
      }
      const uint32_t sGtBegin =
        findNeighborUpperBound(simpleGraph.adj, sBegin, sEnd, s);
      if (sEnd - sGtBegin < 2) {
        continue;
      }

      collectBiconnectedActiveVertices(simpleGraph,
                                       s,
                                       sGtBegin,
                                       sEnd,
                                       disc,
                                       low,
                                       tarjanVisited,
                                       edgeStack,
                                       tarjanStack,
                                       inActive,
                                       activeVerts);

      if (inActive[s] == 0) {
        continue;
      }

      pathVerts.clear();
      pathEdgeRanges.clear();
      johnsonStack.clear();

      pathVerts.push_back(s);
      blocked[s] = 1;
      // Skipping s's largest neighbor as pathVerts[1] is exact because
      // pathVerts[1] < u could never hold there, and it is the final root
      // branch.
      johnsonStack.push_back(
        JohnsonFrame{ s, sGtBegin, sGtBegin, sEnd - 1, false, false });

      bool stopped = false;
      bool lastChildFoundCycle = false;

      while (!johnsonStack.empty()) {
        JohnsonFrame& frame = johnsonStack.back();
        if (frame.waitingForChild) {
          frame.waitingForChild = false;
          pathEdgeRanges.pop_back();
          if (lastChildFoundCycle) {
            frame.foundCycle = true;
          }
        }

        bool pushedChild = false;
        while (frame.adjIdx < frame.adjEnd) {
          const SimpleEdgeGroup& grp = simpleGraph.adj[frame.adjIdx++];
          const entities::VertexIdx w = grp.neighbor;
          if (inActive[w] == 0) {
            continue;
          }
          if (w == s) {
            const size_t depth = pathVerts.size() - 1;
            if (depth >= 2) {
              // Must mark foundCycle even when pathVerts[1] > frame.vertex
              // so vertices on this cycle path are properly unblocked.
              frame.foundCycle = true;
              if (pathVerts[1] < frame.vertex && depth + 1 >= minLenSz) {
                pathEdgeRanges.push_back(
                  EdgeRange{ grp.edgeBegin, grp.edgeEnd });
                const bool ok =
                  emitParallelEdgeCombinations(pathVerts,
                                               pathEdgeRanges,
                                               simpleGraph.flatParallelEdges,
                                               edgeCursors,
                                               chosenEdges,
                                               callback);
                pathEdgeRanges.pop_back();
                if (!ok) {
                  stopped = true;
                  break;
                }
              }
            }
          } else if (blocked[w] == 0) {
            const uint32_t wBegin =
              findNeighborLowerBound(simpleGraph.adj,
                                     simpleGraph.offsets[w],
                                     simpleGraph.offsets[w + 1],
                                     s);
            const uint32_t wEnd = simpleGraph.offsets[w + 1];
            frame.waitingForChild = true;
            pathEdgeRanges.push_back(EdgeRange{ grp.edgeBegin, grp.edgeEnd });
            pathVerts.push_back(w);
            blocked[w] = 1;
            johnsonStack.push_back(
              JohnsonFrame{ w, wBegin, wBegin, wEnd, false, false });
            pushedChild = true;
            break;
          }
        }

        if (stopped) {
          break;
        }

        if (!pushedChild) {
          const entities::VertexIdx u = frame.vertex;
          const bool uFound = frame.foundCycle;
          if (uFound) {
            unblock(u);
          } else {
            for (uint32_t idx = frame.adjBegin; idx < frame.adjEnd; ++idx) {
              const entities::VertexIdx w = simpleGraph.adj[idx].neighbor;
              if (inActive[w] != 0 && w != s) {
                std::vector<entities::VertexIdx>& bList = blockedMap[w];
                if (std::find(bList.begin(), bList.end(), u) == bList.end()) {
                  bList.push_back(u);
                }
              }
            }
          }
          pathVerts.pop_back();
          lastChildFoundCycle = uFound;
          johnsonStack.pop_back();
        }
      }

      if (stopped) {
        return;
      }

      for (const entities::VertexIdx v : activeVerts) {
        inActive[v] = 0;
        blocked[v] = 0;
        blockedMap[v].clear();
      }
    }
  }

} // namespace

void
enumerateSimpleCycles(
  const entities::BondGraph& graph,
  const int minLength,
  const int maxLength,
  const std::function<bool(std::span<const entities::VertexIdx>,
                           std::span<const entities::EdgeIdx>)>& callback)
{
  if (!callback) {
    throw std::invalid_argument(
      "enumerateSimpleCycles requires a valid callback.");
  }
  if (graph.edgeFrom.size() != graph.edgeTo.size()) {
    throw std::invalid_argument(
      "BondGraph edgeFrom and edgeTo sizes must match.");
  }
  if (graph.nrOfVertices >= static_cast<size_t>(entities::kInvalidVertexIdx)) {
    throw std::invalid_argument(
      "BondGraph nrOfVertices exceeds supported VertexIdx range.");
  }
  if (graph.nrOfEdges() >
      static_cast<size_t>(std::numeric_limits<uint32_t>::max() / 2)) {
    throw std::invalid_argument(
      "BondGraph nrOfEdges exceeds supported half-edge index range.");
  }

  const int effMin = (minLength <= 0) ? 1 : minLength;
  if (graph.nrOfVertices == 0 || graph.nrOfEdges() == 0 || maxLength == 0 ||
      (maxLength >= 0 && effMin > maxLength)) {
    return;
  }

  // Length 1 (self-loops)
  if (effMin <= 1 && (maxLength < 0 || maxLength >= 1)) {
    if (!emitLength1Cycles(graph, callback)) {
      return;
    }
  }

  if (maxLength >= 0 && maxLength < 2) {
    return;
  }

  SimpleMultigraph simpleGraph = buildSimpleMultigraph(graph);

  // Length 2 (parallel edges)
  if (effMin <= 2 && (maxLength < 0 || maxLength >= 2)) {
    if (!emitLength2Cycles(simpleGraph, callback)) {
      return;
    }
  }

  if (maxLength >= 0 && maxLength < 3) {
    return;
  }

  pruneToTwoCore(simpleGraph);
  if (simpleGraph.adj.empty()) {
    return;
  }

  if (maxLength >= 3) {
    enumerateBoundedCycles(simpleGraph, effMin, maxLength, callback);
  } else {
    enumerateUnboundedCycles(simpleGraph, effMin, callback);
  }
}

} // namespace pylimer_tools::topo
