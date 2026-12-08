#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include "../../src/pylimer_tools_cpp/entities/Universe.h"
#include "../../src/pylimer_tools_cpp/entities/UniverseState.h"
#include "../../src/pylimer_tools_cpp/topo/CycleFinder.h"
#include "../../src/pylimer_tools_cpp/topo/LoopAnalysis.h"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pe = pylimer_tools::entities;
namespace pt = pylimer_tools::topo;

namespace {

struct CanonicalCycle
{
  std::vector<pe::VertexIdx> verts{};
  std::vector<pe::EdgeIdx> sortedEdges{};

  bool operator<(const CanonicalCycle& other) const
  {
    if (this->verts != other.verts) {
      return this->verts < other.verts;
    }
    return this->sortedEdges < other.sortedEdges;
  }

  bool operator==(const CanonicalCycle& other) const = default;
};

CanonicalCycle
canonicalizeCycle(const std::vector<pe::VertexIdx>& verts,
                  const std::vector<pe::EdgeIdx>& edges)
{
  CanonicalCycle res;
  res.verts = verts;
  if (res.verts.size() >= 2) {
    const std::vector<pe::VertexIdx>::iterator minIt =
      std::min_element(res.verts.begin(), res.verts.end());
    std::rotate(res.verts.begin(), minIt, res.verts.end());
    if (res.verts.size() >= 3 && res.verts[1] > res.verts.back()) {
      std::reverse(res.verts.begin() + 1, res.verts.end());
    }
  }
  res.sortedEdges = edges;
  std::sort(res.sortedEdges.begin(), res.sortedEdges.end());
  return res;
}

void
oracleDfs(
  const pe::BondGraph& graph,
  const std::vector<std::vector<std::pair<pe::VertexIdx, pe::EdgeIdx>>>& adj,
  const pe::VertexIdx start,
  const pe::VertexIdx curr,
  const int effMin,
  const int maxLength,
  std::vector<uint8_t>& visitedVerts,
  std::vector<uint8_t>& visitedEdges,
  std::vector<pe::VertexIdx>& pathVerts,
  std::vector<pe::EdgeIdx>& pathEdges,
  std::set<CanonicalCycle>& outCycles)
{
  for (const std::pair<pe::VertexIdx, pe::EdgeIdx>& nb : adj[curr]) {
    const pe::VertexIdx nextV = nb.first;
    const pe::EdgeIdx edgeIdx = nb.second;
    if (visitedEdges[edgeIdx] != 0) {
      continue;
    }
    if (nextV == start) {
      const int cycleLen = static_cast<int>(pathVerts.size());
      if (cycleLen >= 2 && cycleLen >= effMin &&
          (maxLength < 0 || cycleLen <= maxLength)) {
        pathEdges.push_back(edgeIdx);
        outCycles.insert(canonicalizeCycle(pathVerts, pathEdges));
        pathEdges.pop_back();
      }
      continue;
    }
    if (visitedVerts[nextV] != 0) {
      continue;
    }
    if (maxLength >= 0 && static_cast<int>(pathVerts.size()) >= maxLength) {
      continue;
    }
    visitedVerts[nextV] = 1;
    visitedEdges[edgeIdx] = 1;
    pathVerts.push_back(nextV);
    pathEdges.push_back(edgeIdx);

    oracleDfs(graph,
              adj,
              start,
              nextV,
              effMin,
              maxLength,
              visitedVerts,
              visitedEdges,
              pathVerts,
              pathEdges,
              outCycles);

    pathEdges.pop_back();
    pathVerts.pop_back();
    visitedEdges[edgeIdx] = 0;
    visitedVerts[nextV] = 0;
  }
}

std::vector<CanonicalCycle>
bruteForceSimpleCycles(const pe::BondGraph& graph,
                       const int minLength,
                       const int maxLength)
{
  const int effMin = (minLength <= 0) ? 1 : minLength;
  if (graph.nrOfVertices == 0 || graph.nrOfEdges() == 0 || maxLength == 0 ||
      (maxLength >= 0 && effMin > maxLength)) {
    return {};
  }

  std::set<CanonicalCycle> uniqueCycles;

  // Length 1 (self-loops)
  if (effMin <= 1 && (maxLength < 0 || maxLength >= 1)) {
    for (size_t e = 0; e < graph.nrOfEdges(); ++e) {
      if (graph.edgeFrom[e] == graph.edgeTo[e]) {
        uniqueCycles.insert(canonicalizeCycle({ graph.edgeFrom[e] },
                                              { static_cast<pe::EdgeIdx>(e) }));
      }
    }
  }

  if (maxLength >= 0 && maxLength < 2) {
    return std::vector<CanonicalCycle>(uniqueCycles.begin(),
                                       uniqueCycles.end());
  }

  std::vector<std::vector<std::pair<pe::VertexIdx, pe::EdgeIdx>>> adj(
    graph.nrOfVertices);
  for (size_t e = 0; e < graph.nrOfEdges(); ++e) {
    const pe::VertexIdx u = graph.edgeFrom[e];
    const pe::VertexIdx v = graph.edgeTo[e];
    if (u != v) {
      const pe::EdgeIdx edgeIdx = static_cast<pe::EdgeIdx>(e);
      adj[u].emplace_back(v, edgeIdx);
      adj[v].emplace_back(u, edgeIdx);
    }
  }

  std::vector<uint8_t> visitedVerts(graph.nrOfVertices, 0);
  std::vector<uint8_t> visitedEdges(graph.nrOfEdges(), 0);
  std::vector<pe::VertexIdx> pathVerts;
  std::vector<pe::EdgeIdx> pathEdges;

  for (size_t s = 0; s < graph.nrOfVertices; ++s) {
    const pe::VertexIdx start = static_cast<pe::VertexIdx>(s);
    visitedVerts[start] = 1;
    pathVerts.push_back(start);

    oracleDfs(graph,
              adj,
              start,
              start,
              effMin,
              maxLength,
              visitedVerts,
              visitedEdges,
              pathVerts,
              pathEdges,
              uniqueCycles);

    pathVerts.pop_back();
    visitedVerts[start] = 0;
  }

  return std::vector<CanonicalCycle>(uniqueCycles.begin(), uniqueCycles.end());
}

void
verifyCycleValidInGraph(const pe::BondGraph& graph,
                        const std::vector<pe::VertexIdx>& verts,
                        const std::vector<pe::EdgeIdx>& edges,
                        const int effMin,
                        const int maxLength)
{
  REQUIRE(verts.size() == edges.size());
  const int len = static_cast<int>(verts.size());
  REQUIRE(len >= effMin);
  if (maxLength >= 0) {
    REQUIRE(len <= maxLength);
  }

  // Distinct vertices and edges
  std::set<pe::VertexIdx> vSet(verts.begin(), verts.end());
  std::set<pe::EdgeIdx> eSet(edges.begin(), edges.end());
  REQUIRE(vSet.size() == verts.size());
  REQUIRE(eSet.size() == edges.size());

  // Canonicalization invariant
  const pe::VertexIdx minV = *std::min_element(verts.begin(), verts.end());
  REQUIRE(verts[0] == minV);
  if (verts.size() >= 3) {
    REQUIRE(verts[1] < verts.back());
  }

  // Each edge connects consecutive vertices
  for (size_t i = 0; i < verts.size(); ++i) {
    const pe::VertexIdx u = verts[i];
    const pe::VertexIdx v = verts[(i + 1) % verts.size()];
    const pe::EdgeIdx e = edges[i];
    REQUIRE(e < graph.nrOfEdges());
    const pe::VertexIdx ef = graph.edgeFrom[e];
    const pe::VertexIdx et = graph.edgeTo[e];
    const bool matches = ((ef == u && et == v) || (ef == v && et == u));
    REQUIRE(matches);
  }
}

pe::BondGraph
makeGraph(const size_t nrOfVertices,
          const std::vector<std::pair<pe::VertexIdx, pe::VertexIdx>>& edgePairs)
{
  pe::BondGraph g;
  g.nrOfVertices = nrOfVertices;
  g.edgeFrom.reserve(edgePairs.size());
  g.edgeTo.reserve(edgePairs.size());
  for (const std::pair<pe::VertexIdx, pe::VertexIdx>& ep : edgePairs) {
    g.edgeFrom.push_back(ep.first);
    g.edgeTo.push_back(ep.second);
  }
  return g;
}

pe::BondGraph
makeCompleteGraph(const size_t n)
{
  std::vector<std::pair<pe::VertexIdx, pe::VertexIdx>> edges;
  for (size_t i = 0; i < n; ++i) {
    for (size_t j = i + 1; j < n; ++j) {
      edges.emplace_back(static_cast<pe::VertexIdx>(i),
                         static_cast<pe::VertexIdx>(j));
    }
  }
  return makeGraph(n, edges);
}

pe::BondGraph
makePetersenGraph()
{
  // Outer 5-cycle 0..4, inner 5-star 5..9, spokes i <-> i+5
  std::vector<std::pair<pe::VertexIdx, pe::VertexIdx>> edges;
  for (pe::VertexIdx i = 0; i < 5; ++i) {
    edges.emplace_back(i, static_cast<pe::VertexIdx>((i + 1) % 5));
    edges.emplace_back(static_cast<pe::VertexIdx>(5 + i),
                       static_cast<pe::VertexIdx>(5 + ((i + 2) % 5)));
    edges.emplace_back(i, static_cast<pe::VertexIdx>(5 + i));
  }
  return makeGraph(10, edges);
}

pe::BondGraph
makeGrid3x3()
{
  std::vector<std::pair<pe::VertexIdx, pe::VertexIdx>> edges;
  for (pe::VertexIdx r = 0; r < 3; ++r) {
    for (pe::VertexIdx c = 0; c < 3; ++c) {
      const pe::VertexIdx v = static_cast<pe::VertexIdx>(r * 3 + c);
      if (c + 1 < 3) {
        edges.emplace_back(v, static_cast<pe::VertexIdx>(v + 1));
      }
      if (r + 1 < 3) {
        edges.emplace_back(v, static_cast<pe::VertexIdx>(v + 3));
      }
    }
  }
  return makeGraph(9, edges);
}

struct NamedGraph
{
  const char* name;
  pe::BondGraph graph;
};

void
addBeadsToUniverse(pe::Universe& u,
                   const std::vector<pe::AtomId>& ids,
                   const std::vector<int>& types,
                   const std::vector<std::array<double, 3>>& coords)
{
  const size_t n = ids.size();
  std::vector<double> xs(n);
  std::vector<double> ys(n);
  std::vector<double> zs(n);
  for (size_t i = 0; i < n; ++i) {
    xs[i] = coords[i][0];
    ys[i] = coords[i][1];
    zs[i] = coords[i][2];
  }
  const std::vector<int> zeros(n, 0);
  u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
}

} // namespace

TEST_CASE("CycleFinder matches brute-force multigraph oracle across graph "
          "topologies and length bounds",
          "[topo][LoopAnalysis][CycleFinder]")
{
  std::vector<NamedGraph> testGraphs;
  testGraphs.push_back(NamedGraph{ "empty_0v", makeGraph(0, {}) });
  testGraphs.push_back(NamedGraph{ "edgeless_4v", makeGraph(4, {}) });
  testGraphs.push_back(NamedGraph{
    "tree_7v",
    makeGraph(
      7, { { 0, 1 }, { 0, 2 }, { 1, 3 }, { 1, 4 }, { 2, 5 }, { 5, 6 } }) });
  testGraphs.push_back(NamedGraph{ "self_loops_1_and_2_per_vertex",
                                   makeGraph(4,
                                             { { 0, 0 },
                                               { 1, 1 },
                                               { 1, 1 },
                                               { 0, 1 },
                                               { 1, 2 },
                                               { 2, 3 },
                                               { 3, 0 } }) });
  testGraphs.push_back(NamedGraph{
    "parallel_edges_2_and_3",
    makeGraph(
      3, { { 0, 1 }, { 0, 1 }, { 1, 2 }, { 1, 2 }, { 1, 2 }, { 2, 0 } }) });
  testGraphs.push_back(NamedGraph{ "K4", makeCompleteGraph(4) });
  testGraphs.push_back(NamedGraph{ "K5", makeCompleteGraph(5) });
  testGraphs.push_back(NamedGraph{ "Petersen", makePetersenGraph() });
  testGraphs.push_back(NamedGraph{
    "bowtie_figure_8",
    makeGraph(
      5, { { 0, 1 }, { 1, 2 }, { 2, 0 }, { 0, 3 }, { 3, 4 }, { 4, 0 } }) });
  testGraphs.push_back(NamedGraph{ "grid_3x3", makeGrid3x3() });
  testGraphs.push_back(NamedGraph{ "disconnected_multigraph",
                                   makeGraph(11,
                                             { // Comp 0: isolated v0
                                               // Comp 1: tree v1-v2-v3
                                               { 1, 2 },
                                               { 2, 3 },
                                               // Comp 2: parallel + self-loops
                                               // on v4, v5, v6
                                               { 4, 4 },
                                               { 4, 5 },
                                               { 4, 5 },
                                               { 5, 6 },
                                               { 6, 4 },
                                               { 6, 6 },
                                               { 6, 6 },
                                               // Comp 3: two triangles + bridge
                                               // v7-v8-v9 + v9-v10 +
                                               // parallel v7-v9
                                               { 7, 8 },
                                               { 8, 9 },
                                               { 9, 7 },
                                               { 9, 7 },
                                               { 9, 10 } }) });

  const std::array<int, 5> minLengths = { -1, 1, 2, 3, 4 };
  const std::array<int, 7> maxLengths = { -1, 1, 2, 3, 4, 5, 6 };

  for (const NamedGraph& ng : testGraphs) {
    CAPTURE(ng.name);
    for (const int minLen : minLengths) {
      for (const int maxLen : maxLengths) {
        CAPTURE(minLen, maxLen);
        const int effMin = (minLen <= 0) ? 1 : minLen;

        const std::vector<CanonicalCycle> expected =
          bruteForceSimpleCycles(ng.graph, minLen, maxLen);

        std::vector<CanonicalCycle> actual;
        pt::enumerateSimpleCycles(
          ng.graph,
          minLen,
          maxLen,
          [&](const std::span<const pe::VertexIdx> verts,
              const std::span<const pe::EdgeIdx> edges) -> bool {
            const std::vector<pe::VertexIdx> vVec(verts.begin(), verts.end());
            const std::vector<pe::EdgeIdx> eVec(edges.begin(), edges.end());
            verifyCycleValidInGraph(ng.graph, vVec, eVec, effMin, maxLen);
            actual.push_back(canonicalizeCycle(vVec, eVec));
            return true;
          });

        std::sort(actual.begin(), actual.end());
        REQUIRE(actual.size() == expected.size());
        REQUIRE(actual == expected);
      }
    }
  }
}

TEST_CASE("CycleFinder supports early stopping and boundary validation",
          "[topo][LoopAnalysis][CycleFinder]")
{
  const pe::BondGraph k5 = makeCompleteGraph(5);
  const pe::BondGraph petersen = makePetersenGraph();
  const pe::BondGraph multi = makeGraph(
    4,
    { { 0, 0 }, { 1, 1 }, { 0, 1 }, { 0, 1 }, { 1, 2 }, { 2, 3 }, { 3, 0 } });

  SECTION("Early stop after k = 1, 3, 5 cycles")
  {
    const std::array<int, 3> stopCounts = { 1, 3, 5 };
    for (const int stopAfter : stopCounts) {
      CAPTURE(stopAfter);

      // Unbounded K5 (37 total cycles)
      int countK5 = 0;
      pt::enumerateSimpleCycles(
        k5,
        -1,
        -1,
        [&](const std::span<const pe::VertexIdx>,
            const std::span<const pe::EdgeIdx>) -> bool {
          ++countK5;
          return countK5 < stopAfter;
        });
      CHECK(countK5 == stopAfter);

      // Bounded Petersen up to length 6 (22 total cycles)
      int countPet = 0;
      pt::enumerateSimpleCycles(
        petersen,
        3,
        6,
        [&](const std::span<const pe::VertexIdx>,
            const std::span<const pe::EdgeIdx>) -> bool {
          ++countPet;
          return countPet < stopAfter;
        });
      CHECK(countPet == stopAfter);

      // Multigraph starting from length 1 (2 self-loops + 1 length-2 + 2
      // length-4 = 5 cycles)
      int countMulti = 0;
      pt::enumerateSimpleCycles(
        multi,
        1,
        -1,
        [&](const std::span<const pe::VertexIdx>,
            const std::span<const pe::EdgeIdx>) -> bool {
          ++countMulti;
          return countMulti < stopAfter;
        });
      CHECK(countMulti == stopAfter);
    }
  }

  SECTION("Empty ranges and invalid arguments")
  {
    int countZero = 0;
    pt::enumerateSimpleCycles(k5,
                              1,
                              0,
                              [&](const std::span<const pe::VertexIdx>,
                                  const std::span<const pe::EdgeIdx>) -> bool {
                                ++countZero;
                                return true;
                              });
    CHECK(countZero == 0);

    int countInverted = 0;
    pt::enumerateSimpleCycles(k5,
                              5,
                              3,
                              [&](const std::span<const pe::VertexIdx>,
                                  const std::span<const pe::EdgeIdx>) -> bool {
                                ++countInverted;
                                return true;
                              });
    CHECK(countInverted == 0);

    std::function<bool(std::span<const pe::VertexIdx>,
                       std::span<const pe::EdgeIdx>)>
      emptyCb;
    CHECK_THROWS_AS(pt::enumerateSimpleCycles(k5, 1, -1, emptyCb),
                    std::invalid_argument);
  }
}

TEST_CASE("LoopAnalysis cycle wrappers findLoops, countLoopLengths, and "
          "findLoopsOfAtoms",
          "[topo][LoopAnalysis][CycleFinder]")
{
  pe::Universe u(10.0, 10.0, 10.0);
  // 4 atoms: crosslinker type 2 at IDs 1, 3; bead type 1 at IDs 2, 4
  // Self-loop on 1, parallel edge between 1-2, and triangle 1-2-3-1, plus
  // dangling 3-4
  addBeadsToUniverse(u,
                     { 1, 2, 3, 4 },
                     { 2, 1, 2, 1 },
                     { { 1.0, 1.0, 1.0 },
                       { 2.0, 1.0, 1.0 },
                       { 2.0, 2.0, 1.0 },
                       { 3.0, 2.0, 1.0 } });
  u.addBonds({ 1, 1, 1, 2, 3, 3 }, { 1, 2, 2, 3, 1, 4 });

  std::vector<std::vector<pe::EdgeIdx>> edges;
  const std::vector<std::vector<pe::VertexIdx>> allLoops =
    pt::findLoops(u, 2, -1, false, &edges);
  // 1 length-1 self-loop + 1 length-2 parallel + 2 length-3 triangles = 4
  CHECK(allLoops.size() == 4);
  CHECK(edges.size() == 4);

  const std::vector<std::vector<pe::VertexIdx>> noSelfLoops =
    pt::findLoops(u, 2, -1, true, &edges);
  CHECK(noSelfLoops.size() == 3);
  CHECK(edges.size() == 3);

  CHECK(pt::findLoops(u, 2, 1, true).empty());

  const std::unordered_map<int, int> counts = pt::countLoopLengths(u, -1);
  CHECK(counts.at(1) == 1);
  CHECK(counts.at(2) == 1);
  CHECK(counts.at(3) == 2);

  const std::map<int, std::vector<std::vector<pe::Atom>>> byXlinks =
    pt::findLoopsOfAtoms(u, 2, -1, false);
  // Self-loop (1) -> 1 crosslinker; parallel (1,2) -> 1 crosslinker;
  // triangles (1,2,3) -> 2 crosslinkers
  REQUIRE(byXlinks.count(1) == 1);
  REQUIRE(byXlinks.count(2) == 1);
  CHECK(byXlinks.at(1).size() == 2);
  CHECK(byXlinks.at(2).size() == 2);
}

TEST_CASE("findMinimalOrderLoopFrom handles self-loops, parallel edges, "
          "triangles, longer cycles, and bridges",
          "[topo][LoopAnalysis][CycleFinder]")
{
  pe::Universe u(20.0, 20.0, 20.0);
  // IDs 1..9:
  // 1 has self-loop (1-1)
  // 1-2 has parallel edges (2 edges)
  // 2-3-4-2 forms a triangle (3-cycle)
  // 4-5-6-7-8-4 forms a 5-cycle, with a chord 4-6 creating a 3-cycle 4-5-6-4
  // and 4-6-7-8-4 (4-cycle)
  // 8-9 is a bridge to leaf 9
  // 10-11 is a disconnected edge
  addBeadsToUniverse(u,
                     { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 },
                     std::vector<int>(11, 1),
                     { { 1.0, 0.0, 0.0 },
                       { 2.0, 0.0, 0.0 },
                       { 3.0, 0.0, 0.0 },
                       { 4.0, 0.0, 0.0 },
                       { 5.0, 0.0, 0.0 },
                       { 6.0, 0.0, 0.0 },
                       { 7.0, 0.0, 0.0 },
                       { 8.0, 0.0, 0.0 },
                       { 9.0, 0.0, 0.0 },
                       { 10.0, 0.0, 0.0 },
                       { 11.0, 0.0, 0.0 } });
  u.addBonds({ 1, 1, 1, 2, 3, 4, 4, 5, 6, 7, 8, 4, 8, 10 },
             { 1, 2, 2, 3, 4, 2, 5, 6, 7, 8, 4, 6, 9, 11 });

  SECTION("Self-loop with skipSelfLoops and maxLength")
  {
    const std::vector<pe::Atom> selfFound =
      pt::findMinimalOrderLoopFrom(u, 1, 1, -1, false);
    REQUIRE(selfFound.size() == 1);
    CHECK(selfFound[0].getId() == 1);

    const std::vector<pe::Atom> selfMax1 =
      pt::findMinimalOrderLoopFrom(u, 1, 1, 1, false);
    REQUIRE(selfMax1.size() == 1);
    CHECK(selfMax1[0].getId() == 1);

    CHECK(pt::findMinimalOrderLoopFrom(u, 1, 1, -1, true).empty());
    CHECK(pt::findMinimalOrderLoopFrom(u, 1, 1, 0, false).empty());
    // Vertex without self-loop
    CHECK(pt::findMinimalOrderLoopFrom(u, 2, 2, -1, false).empty());
  }

  SECTION("Parallel-edge 2-cycle")
  {
    const std::vector<pe::Atom> parLoop =
      pt::findMinimalOrderLoopFrom(u, 1, 2, 2, false);
    REQUIRE(parLoop.size() == 2);
    CHECK(parLoop[0].getId() == 1);
    CHECK(parLoop[1].getId() == 2);

    // skipSelfLoops only skips length-1 self-loops
    const std::vector<pe::Atom> parLoopSkip =
      pt::findMinimalOrderLoopFrom(u, 1, 2, 2, true);
    REQUIRE(parLoopSkip.size() == 2);
    CHECK(parLoopSkip[0].getId() == 1);
    CHECK(parLoopSkip[1].getId() == 2);

    CHECK(pt::findMinimalOrderLoopFrom(u, 1, 2, 1, false).empty());
  }

  SECTION("Triangle (3-cycle) with exact maxLength = 3 vs maxLength = 2")
  {
    CHECK(pt::findMinimalOrderLoopFrom(u, 2, 3, 2, false).empty());

    const std::vector<pe::Atom> tri =
      pt::findMinimalOrderLoopFrom(u, 2, 3, 3, false);
    REQUIRE(tri.size() == 3);
    CHECK(tri[0].getId() == 2);
    CHECK(tri[1].getId() == 3);
    CHECK(tri[2].getId() == 4);
  }

  SECTION("Longer cycles (4, 5, 6) and shortest among multiple paths")
  {
    // From 4 -> 8: shortest loop is 4 -> 8 -> 7 -> 6 -> 4 (length 4),
    // NOT 4 -> 8 -> 7 -> 6 -> 5 -> 4 (length 5)
    const std::vector<pe::Atom> loop4 =
      pt::findMinimalOrderLoopFrom(u, 4, 8, -1, false);
    REQUIRE(loop4.size() == 4);
    CHECK(loop4[0].getId() == 4);
    CHECK(loop4[1].getId() == 8);
    CHECK(loop4[2].getId() == 7);
    CHECK(loop4[3].getId() == 6);
    CHECK(pt::findMinimalOrderLoopFrom(u, 4, 8, 3, false).empty());
    CHECK(pt::findMinimalOrderLoopFrom(u, 4, 8, 4, false).size() == 4);

    // Build a clean 5-cycle and 6-cycle universe to test lengths 5 and 6
    pe::Universe uRing(20.0, 20.0, 20.0);
    addBeadsToUniverse(
      uRing,
      { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 },
      std::vector<int>(11, 1),
      std::vector<std::array<double, 3>>(11, { 0.0, 0.0, 0.0 }));
    // 5-cycle: 1-2-3-4-5-1
    // 6-cycle: 6-7-8-9-10-11-6
    uRing.addBonds({ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 },
                   { 2, 3, 4, 5, 1, 7, 8, 9, 10, 11, 6 });

    CHECK(pt::findMinimalOrderLoopFrom(uRing, 1, 2, 4, false).empty());
    const std::vector<pe::Atom> loop5 =
      pt::findMinimalOrderLoopFrom(uRing, 1, 2, 5, false);
    REQUIRE(loop5.size() == 5);
    CHECK(loop5.front().getId() == 1);
    CHECK(loop5.back().getId() == 5);

    CHECK(pt::findMinimalOrderLoopFrom(uRing, 6, 7, 5, false).empty());
    const std::vector<pe::Atom> loop6 =
      pt::findMinimalOrderLoopFrom(uRing, 6, 7, 6, false);
    REQUIRE(loop6.size() == 6);
    CHECK(loop6.front().getId() == 6);
    CHECK(loop6.back().getId() == 11);
  }

  SECTION("Bridge edges and disconnected vertices return empty")
  {
    CHECK(pt::findMinimalOrderLoopFrom(u, 8, 9, -1, false).empty());
    CHECK(pt::findMinimalOrderLoopFrom(u, 1, 10, -1, false).empty());
    CHECK(pt::findMinimalOrderLoopFrom(u, 10, 11, -1, false).empty());
  }
}

TEST_CASE("hasInfiniteStrand detects PBC winding in orthorhombic and triclinic "
          "boxes and respects maxLength",
          "[topo][LoopAnalysis][CycleFinder]")
{
  SECTION("Local cycles only return false")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    addBeadsToUniverse(u,
                       { 1, 2, 3, 4 },
                       { 2, 1, 1, 1 },
                       { { 2.0, 2.0, 2.0 },
                         { 4.0, 2.0, 2.0 },
                         { 4.0, 4.0, 2.0 },
                         { 2.0, 4.0, 2.0 } });
    u.addBonds({ 1, 2, 3, 4 }, { 2, 3, 4, 1 });
    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, -1));
    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, 4));
  }

  SECTION("Orthorhombic PBC-spanning strand and maxLength boundary")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // 3-atom local triangle (1-2-3-1) + 5-atom PBC-winding cycle
    // (1-4-5-6-7-1 along x: 1 -> 3 -> 5 -> 7 -> 9 -> 11(=1+10))
    addBeadsToUniverse(u,
                       { 1, 2, 3, 4, 5, 6, 7 },
                       { 2, 1, 1, 1, 1, 1, 1 },
                       { { 1.0, 5.0, 5.0 },
                         { 1.0, 6.0, 5.0 },
                         { 2.0, 5.5, 5.0 },
                         { 3.0, 5.0, 5.0 },
                         { 5.0, 5.0, 5.0 },
                         { 7.0, 5.0, 5.0 },
                         { 9.0, 5.0, 5.0 } });
    u.addBonds({ 1, 2, 3, 1, 4, 5, 6, 7 }, { 2, 3, 1, 4, 5, 6, 7, 1 });

    // Local 3-cycle is within maxLength=3/4, but winding cycle has length 5
    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, 3));
    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, 4));
    CHECK(pt::hasInfiniteStrand(u, 2, 5));
    CHECK(pt::hasInfiniteStrand(u, 2, -1));
  }

  SECTION("Triclinic sheared box winding")
  {
    const pe::Box triclinicBox(0.0, 10.0, 0.0, 10.0, 0.0, 10.0, 4.0, 2.0, 0.0);
    pe::Universe u(triclinicBox);
    // Lattice vector b = (4, 10, 0). Step along b in 3 hops:
    // (1, 1, 5) -> (2.3, 4.3, 5) -> (3.7, 7.7, 5) -> (1, 1, 5) + (4, 10, 0)
    addBeadsToUniverse(
      u,
      { 1, 2, 3 },
      { 2, 1, 1 },
      { { 1.0, 1.0, 5.0 }, { 2.3, 4.3, 5.0 }, { 3.7, 7.7, 5.0 } });
    u.addBonds({ 1, 2, 3 }, { 2, 3, 1 });

    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, 2));
    CHECK(pt::hasInfiniteStrand(u, 2, 3));
    CHECK(pt::hasInfiniteStrand(u, 2, -1));
  }

  SECTION("Large cycle-free tree fast path spanning PBC returns false")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    const size_t n = 250;
    std::vector<pe::AtomId> ids(n);
    std::vector<int> types(n, 1);
    std::vector<double> xs(n);
    std::vector<double> ys(n, 5.0);
    std::vector<double> zs(n, 5.0);
    std::vector<int> zeros(n, 0);
    std::vector<pe::AtomId> from;
    std::vector<pe::AtomId> to;
    for (size_t i = 0; i < n; ++i) {
      ids[i] = static_cast<pe::AtomId>(i + 1);
      // Step by 2.0 each bead, wrapping manually into [0, 10)
      xs[i] = std::fmod(static_cast<double>(i) * 2.0, 10.0);
      if (i > 0) {
        from.push_back(static_cast<pe::AtomId>(i));
        to.push_back(static_cast<pe::AtomId>(i + 1));
      }
    }
    types[0] = 2;
    u.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);
    u.addBonds(from, to);

    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, -1));
    CHECK_FALSE(pt::hasInfiniteStrand(u, 2, 10));
  }
}

TEST_CASE("findLoopEntanglements handles Hopf links, PBC straddling, triclinic "
          "boxes, cancellations, and invalid inputs",
          "[topo][LoopAnalysis][CycleFinder]")
{
  const std::vector<pe::EdgeIdx> emptyEdges;

  SECTION("Hopf link and unlinked rings")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    // Loop 1: square in z=10 plane: [8,12] x [8,12]
    // Loop 2 (linked): square in y=10 plane: [10,14] x [8,12]
    // Loop 3 (unlinked): square in y=10 plane: [15,18] x [8,12]
    addBeadsToUniverse(u,
                       { 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 },
                       std::vector<int>(12, 1),
                       { { 8.0, 8.0, 10.0 },
                         { 12.0, 8.0, 10.0 },
                         { 12.0, 12.0, 10.0 },
                         { 8.0, 12.0, 10.0 },
                         { 10.0, 10.0, 8.0 },
                         { 14.0, 10.0, 8.0 },
                         { 14.0, 10.0, 12.0 },
                         { 10.0, 10.0, 12.0 },
                         { 15.0, 10.0, 8.0 },
                         { 18.0, 10.0, 8.0 },
                         { 18.0, 10.0, 12.0 },
                         { 15.0, 10.0, 12.0 } });
    u.addBonds({ 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 },
               { 2, 3, 4, 1, 6, 7, 8, 5, 10, 11, 12, 9 });

    const std::vector<pe::VertexIdx> loop1 = { 0, 1, 2, 3 };
    const std::vector<pe::VertexIdx> loop2 = { 4, 5, 6, 7 };
    const std::vector<pe::VertexIdx> loop3 = { 8, 9, 10, 11 };
    const std::vector<pe::EdgeIdx> edges1 = { 0, 1, 2, 3 };
    const std::vector<pe::EdgeIdx> edges2 = { 4, 5, 6, 7 };

    const std::vector<pt::LoopIntersectionInfo> hopf =
      pt::findLoopEntanglements(u, loop1, loop2, edges1, edges2);
    REQUIRE(hopf.size() == 1);
    CHECK(hopf[0].involvedAtoms.size() == 4);
    CHECK(hopf[0].edge1 >= 0);
    CHECK(hopf[0].edge2 >= 0);

    const std::vector<pt::LoopIntersectionInfo> unlinked =
      pt::findLoopEntanglements(u, loop1, loop3, emptyEdges, emptyEdges);
    CHECK(unlinked.empty());
  }

  SECTION("PBC-straddling ring Hopf link")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    // Loop 1 straddles x=0/10 and y=0/10 boundaries around origin: [-2,2]^2 at
    // z=0 Loop 2 straddles z=0/10 boundary around (0,0,0): [0,4] x {0} x [-2,2]
    addBeadsToUniverse(u,
                       { 1, 2, 3, 4, 5, 6, 7, 8 },
                       std::vector<int>(8, 1),
                       { { 8.0, 8.0, 0.0 },
                         { 2.0, 8.0, 0.0 },
                         { 2.0, 2.0, 0.0 },
                         { 8.0, 2.0, 0.0 },
                         { 0.0, 0.0, 8.0 },
                         { 4.0, 0.0, 8.0 },
                         { 4.0, 0.0, 2.0 },
                         { 0.0, 0.0, 2.0 } });
    u.addBonds({ 1, 2, 3, 4, 5, 6, 7, 8 }, { 2, 3, 4, 1, 6, 7, 8, 5 });

    const std::array<pe::VertexIdx, 4> l1 = { 0, 1, 2, 3 };
    const std::array<pe::VertexIdx, 4> l2 = { 4, 5, 6, 7 };
    const std::vector<pt::LoopIntersectionInfo> hits =
      pt::findLoopEntanglements(u, l1, l2, emptyEdges, emptyEdges);
    REQUIRE(hits.size() == 1);
    CHECK(hits[0].involvedAtoms.size() == 4);
  }

  SECTION("Triclinic box Hopf link across sheared lattice shift")
  {
    const pe::Box triclinicBox(0.0, 12.0, 0.0, 12.0, 0.0, 12.0, 4.0, 2.0, 1.0);
    const Eigen::Matrix3d& H = triclinicBox.getCellMatrix();
    const Eigen::Vector3d shift = H * Eigen::Vector3d(1.0, 1.0, 0.0);

    pe::Universe u(triclinicBox);
    // Loop 1 around (6, 6, 6) in z=6 plane
    // Loop 2 around (8, 6, 6) in y=6 plane, shifted by -H*(1, 1, 0) so
    // non-zero (nx, ny, nz) = (1, 1, 0) in triclinic lattice is required
    const std::array<Eigen::Vector3d, 4> l2Pts = {
      Eigen::Vector3d(6.0, 6.0, 4.0) - shift,
      Eigen::Vector3d(10.0, 6.0, 4.0) - shift,
      Eigen::Vector3d(10.0, 6.0, 8.0) - shift,
      Eigen::Vector3d(6.0, 6.0, 8.0) - shift
    };
    addBeadsToUniverse(u,
                       { 1, 2, 3, 4, 5, 6, 7, 8 },
                       std::vector<int>(8, 1),
                       { { 4.0, 4.0, 6.0 },
                         { 8.0, 4.0, 6.0 },
                         { 8.0, 8.0, 6.0 },
                         { 4.0, 8.0, 6.0 },
                         { l2Pts[0].x(), l2Pts[0].y(), l2Pts[0].z() },
                         { l2Pts[1].x(), l2Pts[1].y(), l2Pts[1].z() },
                         { l2Pts[2].x(), l2Pts[2].y(), l2Pts[2].z() },
                         { l2Pts[3].x(), l2Pts[3].y(), l2Pts[3].z() } });
    u.addBonds({ 1, 2, 3, 4, 5, 6, 7, 8 }, { 2, 3, 4, 1, 6, 7, 8, 5 });

    const std::array<pe::VertexIdx, 4> l1 = { 0, 1, 2, 3 };
    const std::array<pe::VertexIdx, 4> l2 = { 4, 5, 6, 7 };
    const std::vector<pt::LoopIntersectionInfo> hits =
      pt::findLoopEntanglements(u, l1, l2, emptyEdges, emptyEdges);
    REQUIRE(hits.size() == 1);
    CHECK(hits[0].involvedAtoms.size() == 4);
  }

  SECTION("Reverse-wrapping cancellation yields zero net hits")
  {
    pe::Universe u(20.0, 20.0, 20.0);
    // Loop 1: square [6,14] x [6,14] at z=10
    // Loop 2: unlinked rectangle in y=10 piercing Loop 1's disk upward at
    // x=9 and downward at x=11 -> net linking number 0
    addBeadsToUniverse(u,
                       { 1, 2, 3, 4, 5, 6, 7, 8 },
                       std::vector<int>(8, 1),
                       { { 6.0, 6.0, 10.0 },
                         { 14.0, 6.0, 10.0 },
                         { 14.0, 14.0, 10.0 },
                         { 6.0, 14.0, 10.0 },
                         { 9.0, 10.0, 7.0 },
                         { 9.0, 10.0, 13.0 },
                         { 11.0, 10.0, 13.0 },
                         { 11.0, 10.0, 7.0 } });
    u.addBonds({ 1, 2, 3, 4, 5, 6, 7, 8 }, { 2, 3, 4, 1, 6, 7, 8, 5 });

    const std::array<pe::VertexIdx, 4> l1 = { 0, 1, 2, 3 };
    const std::array<pe::VertexIdx, 4> l2 = { 4, 5, 6, 7 };
    const std::vector<pt::LoopIntersectionInfo> hits =
      pt::findLoopEntanglements(u, l1, l2, emptyEdges, emptyEdges);
    CHECK(hits.empty());
  }

  SECTION("Mismatched edgeIndicesLoop throws std::invalid_argument")
  {
    pe::Universe u(10.0, 10.0, 10.0);
    addBeadsToUniverse(
      u,
      { 1, 2, 3, 4, 5, 6 },
      std::vector<int>(6, 1),
      std::vector<std::array<double, 3>>(6, { 1.0, 1.0, 1.0 }));
    const std::vector<pe::VertexIdx> l1 = { 0, 1, 2 };
    const std::vector<pe::VertexIdx> l2 = { 3, 4, 5 };
    const std::vector<pe::EdgeIdx> badEdges = { 0, 1 };

    CHECK_THROWS_AS(pt::findLoopEntanglements(u, l1, l2, badEdges, emptyEdges),
                    std::invalid_argument);
    CHECK_THROWS_AS(pt::findLoopEntanglements(u, l1, l2, emptyEdges, badEdges),
                    std::invalid_argument);
  }
}
