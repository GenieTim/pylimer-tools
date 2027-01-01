#include "CycleFinder.h"

#include "../entities/UniverseState.h"
#include "../utils/ParallelExceptionGuard.h"
#include "DegreeTwoContraction.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::topo {

namespace {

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

  struct ActiveEdge
  {
    entities::VertexIdx u = 0;
    entities::VertexIdx v = 0;
    entities::EdgeIdx origEdge = 0;
  };

  struct ChainRef
  {
    size_t chainIdx = 0;
    size_t origLen = 0;
  };

  struct ContractedEdgeGroup
  {
    entities::VertexIdx neighbor = 0;
    uint32_t chainBegin = 0;
    uint32_t chainEnd = 0;
    size_t minChainLen = 0;
  };

  struct ContractedJunctionGraph
  {
    entities::VertexIdx nrOfVertices = 0;
    std::vector<uint32_t> offsets{};
    std::vector<ContractedEdgeGroup> adj{};
    std::vector<ChainRef> flatChains{};
  };

  struct BlockGraph
  {
    entities::VertexIdx nrOfVertices = 0;
    std::vector<entities::VertexIdx> compactVerts{};
    std::vector<uint32_t> offsets{};
    std::vector<ContractedEdgeGroup> adj{};
  };

  struct BccEdge
  {
    entities::VertexIdx u = 0;
    entities::VertexIdx v = 0;
    uint32_t adjIdx = 0;
  };

  struct DijkstraEntry
  {
    size_t dist = 0;
    entities::VertexIdx vertex = 0;

    bool operator>(const DijkstraEntry& other) const
    {
      return this->dist > other.dist;
    }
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
   * @brief Binary-search for the first neighbor >= target in adj[begin..end).
   */
  template<typename EdgeGroupT>
  uint32_t findNeighborLowerBound(const std::vector<EdgeGroupT>& adj,
                                  const uint32_t beginIdx,
                                  const uint32_t endIdx,
                                  const entities::VertexIdx target)
  {
    const EdgeGroupT* const base = adj.data();
    const EdgeGroupT* const it = std::lower_bound(
      base + beginIdx,
      base + endIdx,
      target,
      [](const EdgeGroupT& grp, const entities::VertexIdx val) {
        return grp.neighbor < val;
      });
    return static_cast<uint32_t>(it - base);
  }

  /**
   * @brief Binary-search for the first neighbor > target in adj[begin..end).
   */
  template<typename EdgeGroupT>
  uint32_t findNeighborUpperBound(const std::vector<EdgeGroupT>& adj,
                                  const uint32_t beginIdx,
                                  const uint32_t endIdx,
                                  const entities::VertexIdx target)
  {
    const EdgeGroupT* const base = adj.data();
    const EdgeGroupT* const it = std::upper_bound(
      base + beginIdx,
      base + endIdx,
      target,
      [](const entities::VertexIdx val, const EdgeGroupT& grp) {
        return val < grp.neighbor;
      });
    return static_cast<uint32_t>(it - base);
  }

  /**
   * @brief Canonicalize a cycle (rotate so minimum vertex is first, orient so
   *        verts[1] < verts.back() for length >= 3) and invoke callback.
   */
  bool canonicalizeAndEmit(std::vector<entities::VertexIdx>& verts,
                           std::vector<entities::EdgeIdx>& edges,
                           const CycleCallback& callback)
  {
    if (verts.size() >= 2) {
      const std::vector<entities::VertexIdx>::iterator minIt =
        std::min_element(verts.begin(), verts.end());
      const std::ptrdiff_t minPos = std::distance(verts.begin(), minIt);
      if (minPos != 0) {
        std::rotate(verts.begin(), verts.begin() + minPos, verts.end());
        std::rotate(edges.begin(), edges.begin() + minPos, edges.end());
      }
      if (verts.size() >= 3 && verts[1] > verts.back()) {
        std::reverse(verts.begin() + 1, verts.end());
        std::reverse(edges.begin(), edges.end());
      }
    }
    return callback(verts, edges);
  }

  /**
   * @brief Append a contracted chain starting from `currCompactVertex`
   *        (excluding its opposite endpoint), mapping compact vertices back to
   *        original `entities::VertexIdx` via `compactToOrig`, and return the
   *        opposite compact endpoint vertex.
   */
  entities::VertexIdx appendChainFrom(
    const ContractedChain& chain,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const entities::VertexIdx currCompactVertex,
    std::vector<entities::VertexIdx>& verts,
    std::vector<entities::EdgeIdx>& edges)
  {
    const size_t curr = static_cast<size_t>(currCompactVertex);
    if (curr == chain.start) {
      verts.push_back(compactToOrig[chain.start]);
      for (const size_t v : chain.interiorVertices) {
        verts.push_back(compactToOrig[v]);
      }
      for (const size_t e : chain.edges) {
        edges.push_back(activeEdges[e].origEdge);
      }
      return static_cast<entities::VertexIdx>(chain.end);
    }

    INVALIDARG_EXP_IFN(
      curr == chain.end,
      "Chain endpoint mismatch while expanding contracted cycle.");
    verts.push_back(compactToOrig[chain.end]);
    for (size_t i = chain.interiorVertices.size(); i-- > 0;) {
      verts.push_back(compactToOrig[chain.interiorVertices[i]]);
    }
    for (size_t i = chain.edges.size(); i-- > 0;) {
      edges.push_back(activeEdges[chain.edges[i]].origEdge);
    }
    return static_cast<entities::VertexIdx>(chain.start);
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
    std::partial_sum(rawDeg.begin(), rawDeg.end(), rawOffsets.begin() + 1);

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
   * @brief Extract each undirected edge of the pruned 2-core multigraph once
   *        (including parallel edges).
   */
  std::vector<ActiveEdge> extractActiveEdges(
    const SimpleMultigraph& simpleGraph)
  {
    std::vector<ActiveEdge> activeEdges;
    for (entities::VertexIdx u = 0; u < simpleGraph.nrOfVertices; ++u) {
      const uint32_t beginIdx = simpleGraph.offsets[u];
      const uint32_t endIdx = simpleGraph.offsets[u + 1];
      const uint32_t gtBegin =
        findNeighborUpperBound(simpleGraph.adj, beginIdx, endIdx, u);
      for (uint32_t idx = gtBegin; idx < endIdx; ++idx) {
        const SimpleEdgeGroup& grp = simpleGraph.adj[idx];
        for (uint32_t eIdx = grp.edgeBegin; eIdx < grp.edgeEnd; ++eIdx) {
          activeEdges.push_back(
            ActiveEdge{ u, grp.neighbor, simpleGraph.flatParallelEdges[eIdx] });
        }
      }
    }
    return activeEdges;
  }

  /**
   * @brief Emit standalone cycles directly from self-loop contracted chains
   *        (isolated pure rings and junction-anchored primary loops).
   */
  bool emitStandaloneChainCycles(
    const DegreeTwoContractionResult& contraction,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const size_t minLenSz,
    const size_t maxLenSz,
    std::vector<entities::VertexIdx>& expandVerts,
    std::vector<entities::EdgeIdx>& expandEdges,
    const CycleCallback& callback)
  {
    for (const ContractedChain& chain : contraction.chains) {
      if (!chain.isSelfLoop) {
        continue;
      }
      const size_t chainLen = chain.edges.size();
      if (chainLen < minLenSz || chainLen > maxLenSz) {
        continue;
      }
      expandVerts.clear();
      expandEdges.clear();
      expandVerts.reserve(chainLen);
      expandEdges.reserve(chainLen);
      appendChainFrom(chain,
                      activeEdges,
                      compactToOrig,
                      static_cast<entities::VertexIdx>(chain.start),
                      expandVerts,
                      expandEdges);
      if (!canonicalizeAndEmit(expandVerts, expandEdges, callback)) {
        return false;
      }
    }
    return true;
  }

  /**
   * @brief Build CSR contracted junction multigraph over non-self-loop chains,
   *        sharing a single flatChains slice per undirected junction pair
   *        sorted ascending by (origLen, chainIdx).
   */
  ContractedJunctionGraph buildContractedJunctionGraph(
    const DegreeTwoContractionResult& contraction)
  {
    struct TempChainPair
    {
      entities::VertexIdx jMin = 0;
      entities::VertexIdx jMax = 0;
      ChainRef ref{};
    };

    const entities::VertexIdx nJ =
      static_cast<entities::VertexIdx>(contraction.junctionVertices.size());

    std::vector<TempChainPair> pairs;
    pairs.reserve(contraction.chains.size());
    for (size_t cIdx = 0; cIdx < contraction.chains.size(); ++cIdx) {
      const ContractedChain& chain = contraction.chains[cIdx];
      if (chain.isSelfLoop) {
        continue;
      }
      const entities::VertexIdx ja =
        static_cast<entities::VertexIdx>(chain.startJunction);
      const entities::VertexIdx jb =
        static_cast<entities::VertexIdx>(chain.endJunction);
      pairs.push_back(TempChainPair{ std::min(ja, jb),
                                     std::max(ja, jb),
                                     ChainRef{ cIdx, chain.edges.size() } });
    }

    std::sort(pairs.begin(),
              pairs.end(),
              [](const TempChainPair& a, const TempChainPair& b) {
                if (a.jMin != b.jMin) {
                  return a.jMin < b.jMin;
                }
                if (a.jMax != b.jMax) {
                  return a.jMax < b.jMax;
                }
                if (a.ref.origLen != b.ref.origLen) {
                  return a.ref.origLen < b.ref.origLen;
                }
                return a.ref.chainIdx < b.ref.chainIdx;
              });

    ContractedJunctionGraph result{};
    result.nrOfVertices = nJ;
    result.flatChains.reserve(pairs.size());

    std::vector<uint32_t> deg(nJ, 0);
    struct UndirectedGroup
    {
      entities::VertexIdx jMin = 0;
      entities::VertexIdx jMax = 0;
      uint32_t chainBegin = 0;
      uint32_t chainEnd = 0;
      size_t minChainLen = 0;
    };
    std::vector<UndirectedGroup> undirectedGroups;

    size_t idx = 0;
    while (idx < pairs.size()) {
      const entities::VertexIdx jMin = pairs[idx].jMin;
      const entities::VertexIdx jMax = pairs[idx].jMax;
      const uint32_t beginPos = static_cast<uint32_t>(result.flatChains.size());
      while (idx < pairs.size() && pairs[idx].jMin == jMin &&
             pairs[idx].jMax == jMax) {
        result.flatChains.push_back(pairs[idx].ref);
        ++idx;
      }
      const uint32_t endPos = static_cast<uint32_t>(result.flatChains.size());
      undirectedGroups.push_back(UndirectedGroup{
        jMin, jMax, beginPos, endPos, result.flatChains[beginPos].origLen });
      ++deg[jMin];
      ++deg[jMax];
    }

    result.offsets.resize(static_cast<size_t>(nJ) + 1, 0);
    std::partial_sum(deg.begin(), deg.end(), result.offsets.begin() + 1);
    result.adj.resize(result.offsets[nJ]);

    std::vector<uint32_t> writePos = result.offsets;
    for (const UndirectedGroup& ug : undirectedGroups) {
      result.adj[writePos[ug.jMin]++] = ContractedEdgeGroup{
        ug.jMax, ug.chainBegin, ug.chainEnd, ug.minChainLen
      };
      result.adj[writePos[ug.jMax]++] = ContractedEdgeGroup{
        ug.jMin, ug.chainBegin, ug.chainEnd, ug.minChainLen
      };
    }

    for (entities::VertexIdx u = 0; u < nJ; ++u) {
      std::sort(result.adj.begin() + result.offsets[u],
                result.adj.begin() + result.offsets[u + 1],
                [](const ContractedEdgeGroup& a, const ContractedEdgeGroup& b) {
                  return a.neighbor < b.neighbor;
                });
    }

    return result;
  }

  /**
   * @brief Emit all 2-junction cycles formed by pairs of parallel chains
   *        between distinct junctions (skipping length-2 pairs already
   * emitted).
   */
  bool emitTwoJunctionCycles(
    const ContractedJunctionGraph& jGraph,
    const DegreeTwoContractionResult& contraction,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const size_t minLenSz,
    const size_t maxLenSz,
    std::vector<entities::VertexIdx>& expandVerts,
    std::vector<entities::EdgeIdx>& expandEdges,
    const CycleCallback& callback)
  {
    for (entities::VertexIdx ju = 0; ju < jGraph.nrOfVertices; ++ju) {
      const uint32_t beginIdx = jGraph.offsets[ju];
      const uint32_t endIdx = jGraph.offsets[ju + 1];
      const uint32_t gtBegin =
        findNeighborUpperBound(jGraph.adj, beginIdx, endIdx, ju);
      for (uint32_t idx = gtBegin; idx < endIdx; ++idx) {
        const ContractedEdgeGroup& grp = jGraph.adj[idx];
        if (grp.chainEnd - grp.chainBegin < 2) {
          continue;
        }
        for (uint32_t i = grp.chainBegin; i < grp.chainEnd; ++i) {
          const ChainRef& refI = jGraph.flatChains[i];
          if (refI.origLen >= maxLenSz) {
            break;
          }
          for (uint32_t j = i + 1; j < grp.chainEnd; ++j) {
            const ChainRef& refJ = jGraph.flatChains[j];
            if (refJ.origLen > maxLenSz - refI.origLen) {
              break;
            }
            const size_t totalLen = refI.origLen + refJ.origLen;
            if (totalLen < 3 || totalLen < minLenSz) {
              continue;
            }
            const ContractedChain& chainI = contraction.chains[refI.chainIdx];
            const ContractedChain& chainJ = contraction.chains[refJ.chainIdx];
            expandVerts.clear();
            expandEdges.clear();
            expandVerts.reserve(totalLen);
            expandEdges.reserve(totalLen);
            const entities::VertexIdx startCompact =
              static_cast<entities::VertexIdx>(chainI.start);
            const entities::VertexIdx midCompact =
              appendChainFrom(chainI,
                              activeEdges,
                              compactToOrig,
                              startCompact,
                              expandVerts,
                              expandEdges);
            appendChainFrom(chainJ,
                            activeEdges,
                            compactToOrig,
                            midCompact,
                            expandVerts,
                            expandEdges);
            if (!canonicalizeAndEmit(expandVerts, expandEdges, callback)) {
              return false;
            }
          }
        }
      }
    }
    return true;
  }

  /**
   * @brief Partition simple undirected edges of the contracted junction graph
   *        into biconnected blocks with >= 3 vertices via a single iterative
   *        Tarjan DFS pass.
   */
  std::vector<BlockGraph> buildBiconnectedBlocks(
    const ContractedJunctionGraph& jGraph,
    const DegreeTwoContractionResult& contraction)
  {
    constexpr uint32_t kUnvisited = std::numeric_limits<uint32_t>::max();
    const entities::VertexIdx nJ = jGraph.nrOfVertices;
    std::vector<uint32_t> disc(nJ, kUnvisited);
    std::vector<uint32_t> low(nJ, kUnvisited);
    std::vector<BccEdge> edgeStack;
    std::vector<TarjanFrame> tarjanStack;

    std::vector<entities::VertexIdx> globalToLocal(nJ,
                                                   entities::kInvalidVertexIdx);
    std::vector<entities::VertexIdx> blockVerts;
    std::vector<uint32_t> localDeg;
    std::vector<uint32_t> writePos;
    std::vector<BlockGraph> blocks;

    auto finalizeBlock = [&](const size_t cutIdx) {
      const size_t blockEdgeCount = edgeStack.size() - cutIdx;
      // Every biconnected component with >= 3 vertices has >= 3 simple edges.
      if (blockEdgeCount < 3) {
        edgeStack.resize(cutIdx);
        return;
      }

      blockVerts.clear();
      for (size_t idx = cutIdx; idx < edgeStack.size(); ++idx) {
        const BccEdge& be = edgeStack[idx];
        if (globalToLocal[be.u] == entities::kInvalidVertexIdx) {
          globalToLocal[be.u] = 0;
          blockVerts.push_back(be.u);
        }
        if (globalToLocal[be.v] == entities::kInvalidVertexIdx) {
          globalToLocal[be.v] = 0;
          blockVerts.push_back(be.v);
        }
      }

      std::sort(blockVerts.begin(), blockVerts.end());

      BlockGraph bg{};
      const entities::VertexIdx nLocal =
        static_cast<entities::VertexIdx>(blockVerts.size());
      bg.nrOfVertices = nLocal;
      bg.compactVerts.resize(nLocal);
      for (entities::VertexIdx localIdx = 0; localIdx < nLocal; ++localIdx) {
        const entities::VertexIdx gIdx = blockVerts[localIdx];
        globalToLocal[gIdx] = localIdx;
        bg.compactVerts[localIdx] =
          static_cast<entities::VertexIdx>(contraction.junctionVertices[gIdx]);
      }

      localDeg.assign(nLocal, 0);
      for (size_t idx = cutIdx; idx < edgeStack.size(); ++idx) {
        const BccEdge& be = edgeStack[idx];
        ++localDeg[globalToLocal[be.u]];
        ++localDeg[globalToLocal[be.v]];
      }

      bg.offsets.resize(static_cast<size_t>(nLocal) + 1, 0);
      std::partial_sum(
        localDeg.begin(), localDeg.end(), bg.offsets.begin() + 1);
      bg.adj.resize(bg.offsets[nLocal]);

      writePos.assign(bg.offsets.begin(),
                      bg.offsets.begin() + static_cast<std::ptrdiff_t>(nLocal));
      for (size_t idx = cutIdx; idx < edgeStack.size(); ++idx) {
        const BccEdge& be = edgeStack[idx];
        const entities::VertexIdx lu = globalToLocal[be.u];
        const entities::VertexIdx lv = globalToLocal[be.v];
        const ContractedEdgeGroup& srcGrp = jGraph.adj[be.adjIdx];
        bg.adj[writePos[lu]++] = ContractedEdgeGroup{
          lv, srcGrp.chainBegin, srcGrp.chainEnd, srcGrp.minChainLen
        };
        bg.adj[writePos[lv]++] = ContractedEdgeGroup{
          lu, srcGrp.chainBegin, srcGrp.chainEnd, srcGrp.minChainLen
        };
      }

      for (entities::VertexIdx localIdx = 0; localIdx < nLocal; ++localIdx) {
        std::sort(
          bg.adj.begin() + bg.offsets[localIdx],
          bg.adj.begin() + bg.offsets[localIdx + 1],
          [](const ContractedEdgeGroup& a, const ContractedEdgeGroup& b) {
            return a.neighbor < b.neighbor;
          });
      }

      for (const entities::VertexIdx v : blockVerts) {
        globalToLocal[v] = entities::kInvalidVertexIdx;
      }

      edgeStack.resize(cutIdx);
      blocks.push_back(std::move(bg));
    };

    uint32_t timer = 0;
    for (entities::VertexIdx root = 0; root < nJ; ++root) {
      if (disc[root] != kUnvisited ||
          jGraph.offsets[root] == jGraph.offsets[root + 1]) {
        continue;
      }

      disc[root] = timer;
      low[root] = timer;
      ++timer;
      tarjanStack.push_back(TarjanFrame{ root,
                                         entities::kInvalidVertexIdx,
                                         jGraph.offsets[root],
                                         jGraph.offsets[root + 1],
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
              if (edgeStack[cutIdx].u == frame.vertex &&
                  edgeStack[cutIdx].v == child) {
                break;
              }
            }
            finalizeBlock(cutIdx);
          }
        }

        bool pushedChild = false;
        while (frame.adjIdx < frame.adjEnd) {
          const uint32_t adjIdx = frame.adjIdx++;
          const entities::VertexIdx w = jGraph.adj[adjIdx].neighbor;
          if (w == frame.parent) {
            continue;
          }
          if (disc[w] == kUnvisited) {
            edgeStack.push_back(BccEdge{ frame.vertex, w, adjIdx });
            disc[w] = timer;
            low[w] = timer;
            ++timer;
            frame.activeChild = w;
            tarjanStack.push_back(TarjanFrame{ w,
                                               frame.vertex,
                                               jGraph.offsets[w],
                                               jGraph.offsets[w + 1],
                                               entities::kInvalidVertexIdx });
            pushedChild = true;
            break;
          } else if (disc[w] < disc[frame.vertex]) {
            edgeStack.push_back(BccEdge{ frame.vertex, w, adjIdx });
            low[frame.vertex] = std::min(low[frame.vertex], disc[w]);
          }
        }

        if (!pushedChild) {
          tarjanStack.pop_back();
        }
      }
    }

    return blocks;
  }

  /**
   * @brief Expand all valid chain combinations for a junction cycle (with
   *        exact suffix-minimum pruning when bounded) and emit canonicalized
   *        original-vertex/original-edge cycles.
   */
  bool expandAndEmitChainCombinations(
    const entities::VertexIdx startCompactVertex,
    const std::vector<ContractedEdgeGroup>& pathGroups,
    const std::vector<ChainRef>& flatChains,
    const std::vector<ContractedChain>& chains,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const size_t minLenSz,
    const size_t maxLenSz,
    std::vector<size_t>& suffixMinLen,
    std::vector<uint32_t>& chainCursors,
    std::vector<size_t>& partialOrigLens,
    std::vector<size_t>& chosenChainIndices,
    std::vector<entities::VertexIdx>& expandVerts,
    std::vector<entities::EdgeIdx>& expandEdges,
    const CycleCallback& callback)
  {
    const size_t cycleLen = pathGroups.size();
    suffixMinLen.resize(cycleLen + 1);
    suffixMinLen[cycleLen] = 0;
    for (size_t i = cycleLen; i-- > 0;) {
      suffixMinLen[i] = suffixMinLen[i + 1] + pathGroups[i].minChainLen;
    }
    if (suffixMinLen[0] > maxLenSz) {
      return true;
    }

    chainCursors.resize(cycleLen);
    partialOrigLens.resize(cycleLen + 1);
    chosenChainIndices.resize(cycleLen);
    partialOrigLens[0] = 0;

    size_t depth = 0;
    chainCursors[0] = pathGroups[0].chainBegin;

    while (true) {
      if (depth == cycleLen) {
        const size_t totalLen = partialOrigLens[cycleLen];
        if (totalLen >= minLenSz) {
          expandVerts.clear();
          expandEdges.clear();
          expandVerts.reserve(totalLen);
          expandEdges.reserve(totalLen);
          entities::VertexIdx currCompact = startCompactVertex;
          for (size_t i = 0; i < cycleLen; ++i) {
            const ContractedChain& chain = chains[chosenChainIndices[i]];
            currCompact = appendChainFrom(chain,
                                          activeEdges,
                                          compactToOrig,
                                          currCompact,
                                          expandVerts,
                                          expandEdges);
          }
          if (!canonicalizeAndEmit(expandVerts, expandEdges, callback)) {
            return false;
          }
        }
        --depth;
        ++chainCursors[depth];
        continue;
      }

      const ContractedEdgeGroup& grp = pathGroups[depth];
      const uint32_t cur = chainCursors[depth];
      if (cur >= grp.chainEnd) {
        if (depth == 0) {
          return true;
        }
        --depth;
        ++chainCursors[depth];
        continue;
      }

      const ChainRef& ref = flatChains[cur];
      const size_t remainingBudget =
        maxLenSz - suffixMinLen[depth + 1] - partialOrigLens[depth];
      if (ref.origLen > remainingBudget) {
        // flatChains in each group are sorted ascending by origLen.
        if (depth == 0) {
          return true;
        }
        --depth;
        ++chainCursors[depth];
        continue;
      }

      chosenChainIndices[depth] = ref.chainIdx;
      partialOrigLens[depth + 1] = partialOrigLens[depth] + ref.origLen;
      ++depth;
      if (depth < cycleLen) {
        chainCursors[depth] = pathGroups[depth].chainBegin;
      }
    }
  }

  /**
   * @brief Scratch memory for bounded cycle search from one root in a block.
   */
  struct BoundedCycleScratch
  {
    explicit BoundedCycleScratch(const entities::VertexIdx nVerts)
      : distToS(nVerts, std::numeric_limits<size_t>::max())
      , onPath(nVerts, 0)
    {
    }

    std::vector<size_t> distToS;
    std::vector<uint8_t> onPath;
    std::vector<entities::VertexIdx> dijkstraVisited{};
    std::priority_queue<DijkstraEntry,
                        std::vector<DijkstraEntry>,
                        std::greater<DijkstraEntry>>
      dijkstraHeap{};
    std::vector<entities::VertexIdx> pathVerts{};
    std::vector<ContractedEdgeGroup> pathGroups{};
    std::vector<BoundedDfsFrame> dfsStack{};
    std::vector<size_t> suffixMinLen{};
    std::vector<uint32_t> chainCursors{};
    std::vector<size_t> partialOrigLens{};
    std::vector<size_t> chosenChainIndices{};
    std::vector<entities::VertexIdx> expandVerts{};
    std::vector<entities::EdgeIdx> expandEdges{};
  };

  /**
   * @brief Enumerate all bounded simple cycles in `block` whose smallest local
   *        junction vertex is `s`. Returns true if the callback requested stop.
   */
  bool enumerateBoundedCyclesFromRoot(
    const BlockGraph& block,
    const std::vector<ChainRef>& flatChains,
    const DegreeTwoContractionResult& contraction,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const size_t minLenSz,
    const size_t maxLenSz,
    const entities::VertexIdx s,
    BoundedCycleScratch& scratch,
    const CycleCallback& callback)
  {
    constexpr size_t kInfDist = std::numeric_limits<size_t>::max();
    std::vector<size_t>& distToS = scratch.distToS;
    std::vector<uint8_t>& onPath = scratch.onPath;
    std::vector<entities::VertexIdx>& dijkstraVisited = scratch.dijkstraVisited;
    std::priority_queue<DijkstraEntry,
                        std::vector<DijkstraEntry>,
                        std::greater<DijkstraEntry>>& heap =
      scratch.dijkstraHeap;
    std::vector<entities::VertexIdx>& pathVerts = scratch.pathVerts;
    std::vector<ContractedEdgeGroup>& pathGroups = scratch.pathGroups;
    std::vector<BoundedDfsFrame>& dfsStack = scratch.dfsStack;

    const uint32_t sBegin = block.offsets[s];
    const uint32_t sEnd = block.offsets[s + 1];
    if (sEnd - sBegin < 2) {
      return false;
    }
    const uint32_t sGtBegin =
      findNeighborUpperBound(block.adj, sBegin, sEnd, s);
    if (sEnd - sGtBegin < 2) {
      return false;
    }

    // Weighted Dijkstra in {v >= s} using minChainLen edge weights.
    dijkstraVisited.clear();
    while (!heap.empty()) {
      heap.pop();
    }
    distToS[s] = 0;
    dijkstraVisited.push_back(s);
    heap.push(DijkstraEntry{ 0, s });

    while (!heap.empty()) {
      const DijkstraEntry top = heap.top();
      heap.pop();
      if (top.dist != distToS[top.vertex]) {
        continue;
      }
      if (top.dist >= maxLenSz - 1) {
        break;
      }
      const entities::VertexIdx u = top.vertex;
      const uint32_t uBegin =
        (u == s) ? sGtBegin
                 : findNeighborLowerBound(
                     block.adj, block.offsets[u], block.offsets[u + 1], s);
      const uint32_t uEnd = block.offsets[u + 1];
      for (uint32_t idx = uBegin; idx < uEnd; ++idx) {
        const ContractedEdgeGroup& grp = block.adj[idx];
        const entities::VertexIdx w = grp.neighbor;
        if (w == s || grp.minChainLen >= maxLenSz - top.dist) {
          continue;
        }
        const size_t nd = top.dist + grp.minChainLen;
        if (nd < distToS[w]) {
          if (distToS[w] == kInfDist) {
            dijkstraVisited.push_back(w);
          }
          distToS[w] = nd;
          heap.push(DijkstraEntry{ nd, w });
        }
      }
    }

    const entities::VertexIdx sCompact = block.compactVerts[s];
    pathVerts.clear();
    pathGroups.clear();
    dfsStack.clear();

    pathVerts.push_back(s);
    onPath[s] = 1;
    // Skipping s's largest neighbor as pathVerts[1] is exact because
    // pathVerts[1] < frame.vertex could never hold there.
    dfsStack.push_back(BoundedDfsFrame{ s, sGtBegin, sEnd - 1 });

    size_t pathMinOrigLen = 0;
    bool stopped = false;

    while (!dfsStack.empty()) {
      BoundedDfsFrame& frame = dfsStack.back();
      if (frame.adjIdx == frame.adjEnd) {
        onPath[frame.vertex] = 0;
        pathVerts.pop_back();
        if (!pathGroups.empty()) {
          pathMinOrigLen -= pathGroups.back().minChainLen;
          pathGroups.pop_back();
        }
        dfsStack.pop_back();
        continue;
      }

      const ContractedEdgeGroup& grp = block.adj[frame.adjIdx++];
      const entities::VertexIdx w = grp.neighbor;
      const size_t depth = pathVerts.size() - 1;

      if (w == s) {
        if (depth >= 2 && pathVerts[1] < frame.vertex &&
            grp.minChainLen <= maxLenSz &&
            pathMinOrigLen <= maxLenSz - grp.minChainLen) {
          pathGroups.push_back(grp);
          const bool ok =
            expandAndEmitChainCombinations(sCompact,
                                           pathGroups,
                                           flatChains,
                                           contraction.chains,
                                           activeEdges,
                                           compactToOrig,
                                           minLenSz,
                                           maxLenSz,
                                           scratch.suffixMinLen,
                                           scratch.chainCursors,
                                           scratch.partialOrigLens,
                                           scratch.chosenChainIndices,
                                           scratch.expandVerts,
                                           scratch.expandEdges,
                                           callback);
          pathGroups.pop_back();
          if (!ok) {
            stopped = true;
            break;
          }
        }
      } else if (onPath[w] == 0 && distToS[w] != kInfDist &&
                 grp.minChainLen <= maxLenSz - distToS[w] &&
                 pathMinOrigLen <= maxLenSz - distToS[w] - grp.minChainLen) {
        const uint32_t wBegin = findNeighborLowerBound(
          block.adj, block.offsets[w], block.offsets[w + 1], s);
        const uint32_t wEnd = block.offsets[w + 1];
        onPath[w] = 1;
        pathVerts.push_back(w);
        pathGroups.push_back(grp);
        pathMinOrigLen += grp.minChainLen;
        dfsStack.push_back(BoundedDfsFrame{ w, wBegin, wEnd });
      }
    }

    for (const entities::VertexIdx v : pathVerts) {
      onPath[v] = 0;
    }
    for (const entities::VertexIdx v : dijkstraVisited) {
      distToS[v] = kInfDist;
    }

    return stopped;
  }

  /**
   * @brief Cycles found from one root, stored flat for later replay.
   */
  struct BufferedCycles
  {
    std::vector<entities::VertexIdx> verts{};
    std::vector<entities::EdgeIdx> edges{};
    std::vector<uint32_t> lengths{};

    void clear()
    {
      this->verts.clear();
      this->edges.clear();
      this->lengths.clear();
    }
  };

  /**
   * @brief Enumerate bounded simple cycles in a single biconnected block.
   *        Returns false if callback requested early termination.
   */
  bool enumerateBoundedCyclesInBlock(
    const BlockGraph& block,
    const std::vector<ChainRef>& flatChains,
    const DegreeTwoContractionResult& contraction,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const size_t minLenSz,
    const size_t maxLenSz,
    const CycleCallback& callback)
  {
    const entities::VertexIdx nVerts = block.nrOfVertices;

    int nThreads = 1;
#ifdef OPENMP_FOUND
    nThreads = omp_get_max_threads();
#endif
    // counts junctions, not beads
    constexpr size_t kMinVerticesForParallel = 256;
    if (nThreads <= 1 || nVerts < kMinVerticesForParallel) {
      BoundedCycleScratch scratch(nVerts);
      for (entities::VertexIdx s = 0; s < nVerts; ++s) {
        if (enumerateBoundedCyclesFromRoot(block,
                                           flatChains,
                                           contraction,
                                           activeEdges,
                                           compactToOrig,
                                           minLenSz,
                                           maxLenSz,
                                           s,
                                           scratch,
                                           callback)) {
          return false;
        }
      }
      return true;
    }

    constexpr size_t kInitialRootsPerBlock = 32;
    constexpr size_t kMaxRootsPerBlock = 512;
    size_t batchSize = kInitialRootsPerBlock;
    std::vector<BufferedCycles> buffers;
    std::vector<BoundedCycleScratch> scratches;
    scratches.reserve(static_cast<size_t>(nThreads));
    for (int t = 0; t < nThreads; ++t) {
      scratches.emplace_back(nVerts);
    }

    size_t blockStart = 0;
    while (blockStart < static_cast<size_t>(nVerts)) {
      const size_t blockEnd =
        std::min(static_cast<size_t>(nVerts), blockStart + batchSize);
      const size_t currentBatchLen = blockEnd - blockStart;
      if (buffers.size() < currentBatchLen) {
        buffers.resize(currentBatchLen);
      }
      utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic, 4)
#endif
      for (size_t root = blockStart; root < blockEnd; ++root) {
        exceptionGuard.run([&]() {
          int tid = 0;
#ifdef OPENMP_FOUND
          tid = omp_get_thread_num();
#endif
          BufferedCycles& buffer = buffers[root - blockStart];
          buffer.clear();
          const CycleCallback collect =
            [&buffer](const std::span<const entities::VertexIdx> verts,
                      const std::span<const entities::EdgeIdx> edges) {
              buffer.verts.insert(
                buffer.verts.end(), verts.begin(), verts.end());
              buffer.edges.insert(
                buffer.edges.end(), edges.begin(), edges.end());
              buffer.lengths.push_back(static_cast<uint32_t>(verts.size()));
              return true;
            };
          enumerateBoundedCyclesFromRoot(block,
                                         flatChains,
                                         contraction,
                                         activeEdges,
                                         compactToOrig,
                                         minLenSz,
                                         maxLenSz,
                                         static_cast<entities::VertexIdx>(root),
                                         scratches[static_cast<size_t>(tid)],
                                         collect);
        });
      }
      exceptionGuard.rethrowIfException();

      for (size_t root = blockStart; root < blockEnd; ++root) {
        const BufferedCycles& buffer = buffers[root - blockStart];
        size_t offset = 0;
        for (const uint32_t len : buffer.lengths) {
          if (!callback(std::span<const entities::VertexIdx>(
                          buffer.verts.data() + offset, len),
                        std::span<const entities::EdgeIdx>(
                          buffer.edges.data() + offset, len))) {
            return false;
          }
          offset += len;
        }
      }

      blockStart = blockEnd;
      batchSize = std::min<size_t>(batchSize * 2, kMaxRootsPerBlock);
    }
    return true;
  }

  /**
   * @brief Enumerate all simple cycles of length >= minLenSz (unbounded max)
   *        in a single biconnected block using iterative Johnson's algorithm
   *        directly on {v >= s} (without re-running Tarjan per root).
   *        Returns false if callback requested early termination.
   */
  bool enumerateUnboundedCyclesInBlock(
    const BlockGraph& block,
    const std::vector<ChainRef>& flatChains,
    const DegreeTwoContractionResult& contraction,
    const std::vector<ActiveEdge>& activeEdges,
    const std::vector<entities::VertexIdx>& compactToOrig,
    const size_t minLenSz,
    const CycleCallback& callback)
  {
    const entities::VertexIdx nVerts = block.nrOfVertices;

    std::vector<uint8_t> blocked(nVerts, 0);
    std::vector<uint8_t> inTouched(nVerts, 0);
    std::vector<entities::VertexIdx> touchedVerts;
    std::vector<std::vector<entities::VertexIdx>> blockedMap(nVerts);
    std::vector<entities::VertexIdx> unblockStack;

    std::vector<entities::VertexIdx> pathVerts;
    std::vector<ContractedEdgeGroup> pathGroups;
    std::vector<JohnsonFrame> johnsonStack;

    std::vector<size_t> suffixMinLen;
    std::vector<uint32_t> chainCursors;
    std::vector<size_t> partialOrigLens;
    std::vector<size_t> chosenChainIndices;
    std::vector<entities::VertexIdx> expandVerts;
    std::vector<entities::EdgeIdx> expandEdges;

    auto markTouched = [&](const entities::VertexIdx v) {
      if (inTouched[v] == 0) {
        inTouched[v] = 1;
        touchedVerts.push_back(v);
      }
    };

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
      const uint32_t sBegin = block.offsets[s];
      const uint32_t sEnd = block.offsets[s + 1];
      if (sEnd - sBegin < 2) {
        continue;
      }
      const uint32_t sGtBegin =
        findNeighborUpperBound(block.adj, sBegin, sEnd, s);
      if (sEnd - sGtBegin < 2) {
        continue;
      }

      const entities::VertexIdx sCompact = block.compactVerts[s];
      pathVerts.clear();
      pathGroups.clear();
      johnsonStack.clear();

      pathVerts.push_back(s);
      blocked[s] = 1;
      markTouched(s);
      // Skipping s's largest neighbor as pathVerts[1] is exact because
      // pathVerts[1] < frame.vertex could never hold there, and it is the
      // final root branch.
      johnsonStack.push_back(
        JohnsonFrame{ s, sGtBegin, sGtBegin, sEnd - 1, false, false });

      bool stopped = false;
      bool lastChildFoundCycle = false;

      while (!johnsonStack.empty()) {
        JohnsonFrame& frame = johnsonStack.back();
        if (frame.waitingForChild) {
          frame.waitingForChild = false;
          pathGroups.pop_back();
          if (lastChildFoundCycle) {
            frame.foundCycle = true;
          }
        }

        bool pushedChild = false;
        while (frame.adjIdx < frame.adjEnd) {
          const ContractedEdgeGroup& grp = block.adj[frame.adjIdx++];
          const entities::VertexIdx w = grp.neighbor;
          if (w == s) {
            const size_t depth = pathVerts.size() - 1;
            if (depth >= 2) {
              // Must mark foundCycle even when pathVerts[1] > frame.vertex
              // so vertices on this cycle path are properly unblocked.
              frame.foundCycle = true;
              if (pathVerts[1] < frame.vertex) {
                pathGroups.push_back(grp);
                const bool ok = expandAndEmitChainCombinations(
                  sCompact,
                  pathGroups,
                  flatChains,
                  contraction.chains,
                  activeEdges,
                  compactToOrig,
                  minLenSz,
                  std::numeric_limits<size_t>::max(),
                  suffixMinLen,
                  chainCursors,
                  partialOrigLens,
                  chosenChainIndices,
                  expandVerts,
                  expandEdges,
                  callback);
                pathGroups.pop_back();
                if (!ok) {
                  stopped = true;
                  break;
                }
              }
            }
          } else if (blocked[w] == 0) {
            const uint32_t wBegin = findNeighborLowerBound(
              block.adj, block.offsets[w], block.offsets[w + 1], s);
            const uint32_t wEnd = block.offsets[w + 1];
            frame.waitingForChild = true;
            pathGroups.push_back(grp);
            pathVerts.push_back(w);
            blocked[w] = 1;
            markTouched(w);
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
              const entities::VertexIdx w = block.adj[idx].neighbor;
              if (w != s) {
                std::vector<entities::VertexIdx>& bList = blockedMap[w];
                if (std::find(bList.begin(), bList.end(), u) == bList.end()) {
                  bList.push_back(u);
                  markTouched(w);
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
        return false;
      }

      for (const entities::VertexIdx v : touchedVerts) {
        blocked[v] = 0;
        blockedMap[v].clear();
        inTouched[v] = 0;
      }
      touchedVerts.clear();
    }

    return true;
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

  std::vector<ActiveEdge> activeEdges = extractActiveEdges(simpleGraph);
  if (activeEdges.empty()) {
    return;
  }

  // Compact active 2-core vertices into [0, compactN) so degree-2 contraction
  // and subsequent junction graphs do not allocate or scan pruned vertices.
  std::vector<entities::VertexIdx> compactToOrig;
  {
    std::vector<entities::VertexIdx> origToCompact(simpleGraph.nrOfVertices,
                                                   entities::kInvalidVertexIdx);
    compactToOrig.reserve(std::min(
      static_cast<size_t>(simpleGraph.nrOfVertices), activeEdges.size() * 2));
    for (ActiveEdge& ae : activeEdges) {
      if (origToCompact[ae.u] == entities::kInvalidVertexIdx) {
        origToCompact[ae.u] =
          static_cast<entities::VertexIdx>(compactToOrig.size());
        compactToOrig.push_back(ae.u);
      }
      if (origToCompact[ae.v] == entities::kInvalidVertexIdx) {
        origToCompact[ae.v] =
          static_cast<entities::VertexIdx>(compactToOrig.size());
        compactToOrig.push_back(ae.v);
      }
      ae.u = origToCompact[ae.u];
      ae.v = origToCompact[ae.v];
    }
  }

  const DegreeTwoContractionResult contraction = contractDegreeTwoPaths(
    compactToOrig.size(), activeEdges.size(), [&activeEdges](const size_t e) {
      return std::pair<std::int64_t, std::int64_t>{
        static_cast<std::int64_t>(activeEdges[e].u),
        static_cast<std::int64_t>(activeEdges[e].v)
      };
    });

  const size_t minLenSz = static_cast<size_t>(effMin);
  const bool hasMaxLen = (maxLength >= 0);
  const size_t maxLenSz = hasMaxLen ? static_cast<size_t>(maxLength)
                                    : std::numeric_limits<size_t>::max();

  std::vector<entities::VertexIdx> expandVerts;
  std::vector<entities::EdgeIdx> expandEdges;

  // Standalone cycles: isolated pure degree-2 rings and junction self-loops
  if (!emitStandaloneChainCycles(contraction,
                                 activeEdges,
                                 compactToOrig,
                                 minLenSz,
                                 maxLenSz,
                                 expandVerts,
                                 expandEdges,
                                 callback)) {
    return;
  }

  const ContractedJunctionGraph jGraph =
    buildContractedJunctionGraph(contraction);
  if (jGraph.adj.empty()) {
    return;
  }

  // 2-junction cycles: pairs of parallel chains between distinct junctions
  if (!emitTwoJunctionCycles(jGraph,
                             contraction,
                             activeEdges,
                             compactToOrig,
                             minLenSz,
                             maxLenSz,
                             expandVerts,
                             expandEdges,
                             callback)) {
    return;
  }

  // Single-pass Tarjan BCC on contracted junction graph
  const std::vector<BlockGraph> blocks =
    buildBiconnectedBlocks(jGraph, contraction);
  for (const BlockGraph& block : blocks) {
    const bool keepGoing =
      hasMaxLen ? enumerateBoundedCyclesInBlock(block,
                                                jGraph.flatChains,
                                                contraction,
                                                activeEdges,
                                                compactToOrig,
                                                minLenSz,
                                                maxLenSz,
                                                callback)
                : enumerateUnboundedCyclesInBlock(block,
                                                  jGraph.flatChains,
                                                  contraction,
                                                  activeEdges,
                                                  compactToOrig,
                                                  minLenSz,
                                                  callback);
    if (!keepGoing) {
      return;
    }
  }
}

} // namespace pylimer_tools::topo
