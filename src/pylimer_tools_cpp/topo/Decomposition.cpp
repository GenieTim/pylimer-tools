#include "Decomposition.h"

#include "../entities/Box.h"
#include "../entities/UniverseState.h"

#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

namespace pylimer_tools::topo {

namespace {

  size_t findRootHalving(std::vector<size_t>& parent, size_t x) noexcept
  {
    while (parent[x] != x) {
      parent[x] = parent[parent[x]];
      x = parent[x];
    }
    return x;
  }

  struct HalfStrandWalk
  {
    std::vector<entities::VertexIdx> beads{};
    std::vector<entities::EdgeIdx> edges{};
    entities::VertexIdx endJunction = entities::kInvalidVertexIdx;
    bool closedPureRing = false;
  };

  HalfStrandWalk walkHalfStrand(const entities::BondGraph& graph,
                                const std::vector<uint8_t>& isJunction,
                                const entities::VertexIdx startV,
                                const entities::EdgeIdx firstEdge)
  {
    HalfStrandWalk result;
    entities::EdgeIdx currEdge = firstEdge;
    entities::VertexIdx curr = graph.otherEndpoint(currEdge, startV);
    result.edges.push_back(currEdge);

    while (true) {
      if (isJunction[curr] != 0) {
        result.endJunction = curr;
        break;
      }
      if (curr == startV) {
        result.closedPureRing = true;
        break;
      }
      result.beads.push_back(curr);
      const std::span<const entities::EdgeIdx> nbEdges =
        graph.incidentEdges(curr);
      entities::EdgeIdx nextEdge = entities::kInvalidEdgeIdx;
      for (const entities::EdgeIdx candEdge : nbEdges) {
        if (candEdge != currEdge) {
          nextEdge = candEdge;
          break;
        }
      }
      if (nextEdge == entities::kInvalidEdgeIdx) {
        break;
      }
      result.edges.push_back(nextEdge);
      currEdge = nextEdge;
      curr = graph.otherEndpoint(nextEdge, curr);
    }

    return result;
  }

  void appendStrand(StrandDecomposition& decomp,
                    const std::vector<entities::VertexIdx>& verts,
                    const std::vector<entities::EdgeIdx>& edges,
                    const entities::MoleculeType molType,
                    const uint8_t closesLoop)
  {
    decomp.strandVertices.insert(
      decomp.strandVertices.end(), verts.begin(), verts.end());
    decomp.strandVertexOffsets.push_back(decomp.strandVertices.size());
    decomp.strandEdges.insert(
      decomp.strandEdges.end(), edges.begin(), edges.end());
    decomp.strandEdgeOffsets.push_back(decomp.strandEdges.size());
    decomp.strandTypes.push_back(molType);
    decomp.strandClosesLoop.push_back(closesLoop);
  }

  std::vector<entities::Molecule> materializeMoleculeComponents(
    const entities::Universe& u,
    const std::span<const uint8_t> vertexIsOmitted)
  {
    const entities::UniverseState& state = u.state();
    const entities::BondGraph& graph = state.graph;
    const ComponentDecomposition decomp =
      computeConnectedComponents(graph, vertexIsOmitted);
    if (decomp.nComponents == 0) {
      return {};
    }

    const size_t nComponents = decomp.nComponents;
    const size_t nVertices = graph.nrOfVertices;
    const size_t nEdges = graph.nrOfEdges();

    std::vector<std::vector<entities::VertexIdx>> compVertices(nComponents);
    for (size_t c = 0; c < nComponents; ++c) {
      compVertices[c].reserve(decomp.compSizes[c]);
    }
    for (size_t v = 0; v < nVertices; ++v) {
      const size_t c = decomp.compOfVertex[v];
      if (c != kOmittedComp) {
        compVertices[c].push_back(static_cast<entities::VertexIdx>(v));
      }
    }

    std::vector<std::vector<entities::EdgeIdx>> compEdges(nComponents);
    for (size_t e = 0; e < nEdges; ++e) {
      const size_t cu = decomp.compOfVertex[graph.edgeFrom[e]];
      if (cu != kOmittedComp && cu == decomp.compOfVertex[graph.edgeTo[e]]) {
        compEdges[cu].push_back(static_cast<entities::EdgeIdx>(e));
      }
    }

    const std::shared_ptr<const entities::UniverseState>& shared =
      u.sharedState();
    std::vector<entities::Molecule> molecules;
    molecules.reserve(nComponents);
    for (size_t c = 0; c < nComponents; ++c) {
      molecules.emplace_back(shared,
                             std::move(compVertices[c]),
                             std::move(compEdges[c]),
                             entities::MoleculeType::UNDEFINED,
                             false,
                             false,
                             -1);
    }
    return molecules;
  }

} // namespace

std::span<const entities::VertexIdx>
StrandDecomposition::verticesOf(const size_t s) const noexcept
{
  if (s + 1 >= this->strandVertexOffsets.size()) {
    return {};
  }
  const size_t start = this->strandVertexOffsets[s];
  const size_t end = this->strandVertexOffsets[s + 1];
  if (start == end) {
    return {};
  }
  return std::span<const entities::VertexIdx>(
    this->strandVertices.data() + start, end - start);
}

std::span<const entities::EdgeIdx>
StrandDecomposition::edgesOf(const size_t s) const noexcept
{
  if (s + 1 >= this->strandEdgeOffsets.size()) {
    return {};
  }
  const size_t start = this->strandEdgeOffsets[s];
  const size_t end = this->strandEdgeOffsets[s + 1];
  if (start == end) {
    return {};
  }
  return std::span<const entities::EdgeIdx>(this->strandEdges.data() + start,
                                            end - start);
}

ComponentDecomposition
computeConnectedComponents(const entities::BondGraph& graph,
                           const std::span<const uint8_t> vertexIsOmitted)
{
  ComponentDecomposition result;
  const size_t nVertices = graph.nrOfVertices;
  if (nVertices == 0) {
    return result;
  }

  if (!vertexIsOmitted.empty() && vertexIsOmitted.size() != nVertices) {
    throw std::invalid_argument(
      "vertexIsOmitted size must match BondGraph::nrOfVertices.");
  }

  const size_t nEdges = graph.nrOfEdges();
  if (graph.edgeTo.size() != nEdges) {
    throw std::runtime_error(
      "BondGraph invariant violated: edgeFrom and edgeTo sizes differ.");
  }

  std::vector<size_t> parent(nVertices);
  std::vector<size_t> dsuSize(nVertices, 1);
  for (size_t v = 0; v < nVertices; ++v) {
    parent[v] = v;
  }

  const bool hasOmissions = !vertexIsOmitted.empty();
  for (size_t e = 0; e < nEdges; ++e) {
    const size_t u = static_cast<size_t>(graph.edgeFrom[e]);
    const size_t v = static_cast<size_t>(graph.edgeTo[e]);
    if (u >= nVertices || v >= nVertices) {
      throw std::out_of_range(
        "BondGraph edge endpoint vertex index out of range.");
    }
    if (u == v) {
      continue;
    }
    if (hasOmissions && (vertexIsOmitted[u] != 0 || vertexIsOmitted[v] != 0)) {
      continue;
    }
    size_t ru = findRootHalving(parent, u);
    size_t rv = findRootHalving(parent, v);
    if (ru != rv) {
      if (dsuSize[ru] < dsuSize[rv]) {
        std::swap(ru, rv);
      }
      parent[rv] = ru;
      dsuSize[ru] += dsuSize[rv];
    }
  }

  result.compOfVertex.assign(nVertices, kOmittedComp);
  std::vector<size_t> compIdOfRoot(nVertices, kOmittedComp);
  result.compSizes.reserve(nVertices);

  for (size_t v = 0; v < nVertices; ++v) {
    if (hasOmissions && vertexIsOmitted[v] != 0) {
      continue;
    }
    const size_t r = findRootHalving(parent, v);
    size_t c = compIdOfRoot[r];
    if (c == kOmittedComp) {
      c = result.nComponents++;
      compIdOfRoot[r] = c;
      result.compSizes.push_back(0);
    }
    result.compOfVertex[v] = c;
    ++result.compSizes[c];
  }

  return result;
}

std::vector<entities::Universe>
getClusters(const entities::Universe& u)
{
  std::vector<entities::Universe> clusters;
  const entities::UniverseState& src = u.state();
  const size_t nVertices = src.atoms.size();
  if (nVertices == 0) {
    return clusters;
  }

  const ComponentDecomposition decomp = computeConnectedComponents(src.graph);
  if (decomp.nComponents == 0) {
    return clusters;
  }

  const size_t nrOfAngles = src.angles.size();
  const size_t nrOfDihedrals = src.dihedrals.size();

  if (decomp.nComponents == 1) {
    bool allValid = true;
    for (size_t i = 0; i < nrOfAngles; ++i) {
      if (!src.atoms.containsId(src.angles.from[i]) ||
          !src.atoms.containsId(src.angles.via[i]) ||
          !src.atoms.containsId(src.angles.to[i])) {
        allValid = false;
        break;
      }
    }
    if (allValid) {
      for (size_t i = 0; i < nrOfDihedrals; ++i) {
        if (!src.atoms.containsId(src.dihedrals.from[i]) ||
            !src.atoms.containsId(src.dihedrals.via1[i]) ||
            !src.atoms.containsId(src.dihedrals.via2[i]) ||
            !src.atoms.containsId(src.dihedrals.to[i])) {
          allValid = false;
          break;
        }
      }
    }
    if (allValid) {
      clusters.reserve(1);
      clusters.push_back(u);
      return clusters;
    }
  }

  const size_t nComponents = decomp.nComponents;
  std::vector<std::shared_ptr<entities::UniverseState>> clusterStates(
    nComponents);
  for (size_t c = 0; c < nComponents; ++c) {
    auto state = std::make_shared<entities::UniverseState>();
    const size_t vCount = decomp.compSizes[c];
    state->box = src.box;
    state->massPerType = src.massPerType;
    state->timestep = src.timestep;
    state->atoms.ids.reserve(vCount);
    state->atoms.types.reserve(vCount);
    state->atoms.nx.reserve(vCount);
    state->atoms.ny.reserve(vCount);
    state->atoms.nz.reserve(vCount);
    state->atoms.coords.resize(static_cast<Eigen::Index>(vCount) * 3);
    state->graph.nrOfVertices = vCount;
    clusterStates[c] = std::move(state);
  }

  struct ExtraPropCopy
  {
    const std::vector<double>* srcCol = nullptr;
    std::vector<std::vector<double>*> dstCols{};
  };
  std::vector<ExtraPropCopy> vertexPropCopies;
  vertexPropCopies.reserve(src.atoms.extraProps.size());
  for (const std::pair<const std::string, std::vector<double>>& entry :
       src.atoms.extraProps) {
    ExtraPropCopy copy;
    copy.srcCol = &entry.second;
    copy.dstCols.resize(nComponents);
    for (size_t c = 0; c < nComponents; ++c) {
      std::vector<double>& dst =
        clusterStates[c]->atoms.extraProps[entry.first];
      dst.reserve(decomp.compSizes[c]);
      copy.dstCols[c] = &dst;
    }
    vertexPropCopies.push_back(std::move(copy));
  }

  std::vector<entities::VertexIdx> localIdxOfVertex(
    nVertices, entities::kInvalidVertexIdx);
  for (size_t v = 0; v < nVertices; ++v) {
    const size_t c = decomp.compOfVertex[v];
    entities::AtomTable& dstAtoms = clusterStates[c]->atoms;
    const size_t localIdx = dstAtoms.ids.size();
    localIdxOfVertex[v] = static_cast<entities::VertexIdx>(localIdx);

    dstAtoms.ids.push_back(src.atoms.ids[v]);
    dstAtoms.types.push_back(src.atoms.types[v]);
    dstAtoms.nx.push_back(src.atoms.nx[v]);
    dstAtoms.ny.push_back(src.atoms.ny[v]);
    dstAtoms.nz.push_back(src.atoms.nz[v]);
    const Eigen::Index srcBase = static_cast<Eigen::Index>(v) * 3;
    const Eigen::Index dstBase = static_cast<Eigen::Index>(localIdx) * 3;
    dstAtoms.coords[dstBase] = src.atoms.coords[srcBase];
    dstAtoms.coords[dstBase + 1] = src.atoms.coords[srcBase + 1];
    dstAtoms.coords[dstBase + 2] = src.atoms.coords[srcBase + 2];

    for (const ExtraPropCopy& propCopy : vertexPropCopies) {
      propCopy.dstCols[c]->push_back((*propCopy.srcCol)[v]);
    }
  }

  const entities::BondGraph& srcGraph = src.graph;
  const size_t nEdges = srcGraph.nrOfEdges();
  const bool hasEdgeTypes = srcGraph.hasEdgeTypes();

  std::vector<ExtraPropCopy> edgePropCopies;
  edgePropCopies.reserve(srcGraph.extraEdgeProps.size());
  for (const std::pair<const std::string, std::vector<double>>& entry :
       srcGraph.extraEdgeProps) {
    ExtraPropCopy copy;
    copy.srcCol = &entry.second;
    copy.dstCols.resize(nComponents);
    for (size_t c = 0; c < nComponents; ++c) {
      copy.dstCols[c] = &clusterStates[c]->graph.extraEdgeProps[entry.first];
    }
    edgePropCopies.push_back(std::move(copy));
  }

  for (size_t e = 0; e < nEdges; ++e) {
    const entities::VertexIdx vFrom = srcGraph.edgeFrom[e];
    const entities::VertexIdx vTo = srcGraph.edgeTo[e];
    const size_t c = decomp.compOfVertex[vFrom];
    entities::BondGraph& dstGraph = clusterStates[c]->graph;
    dstGraph.edgeFrom.push_back(localIdxOfVertex[vFrom]);
    dstGraph.edgeTo.push_back(localIdxOfVertex[vTo]);
    if (hasEdgeTypes) {
      dstGraph.edgeTypes.push_back(srcGraph.edgeTypes[e]);
    }
    for (const ExtraPropCopy& propCopy : edgePropCopies) {
      propCopy.dstCols[c]->push_back((*propCopy.srcCol)[e]);
    }
  }

  for (size_t i = 0; i < nrOfAngles; ++i) {
    const std::optional<entities::VertexIdx> vFrom =
      src.atoms.tryFindVertex(src.angles.from[i]);
    const std::optional<entities::VertexIdx> vVia =
      src.atoms.tryFindVertex(src.angles.via[i]);
    const std::optional<entities::VertexIdx> vTo =
      src.atoms.tryFindVertex(src.angles.to[i]);
    if (vFrom.has_value() && vVia.has_value() && vTo.has_value()) {
      const size_t cFrom = decomp.compOfVertex[*vFrom];
      const size_t cVia = decomp.compOfVertex[*vVia];
      const size_t cTo = decomp.compOfVertex[*vTo];
      if (cFrom != kOmittedComp && cFrom == cVia && cFrom == cTo) {
        entities::AngleList& dstAngles = clusterStates[cFrom]->angles;
        dstAngles.from.push_back(src.angles.from[i]);
        dstAngles.via.push_back(src.angles.via[i]);
        dstAngles.to.push_back(src.angles.to[i]);
        dstAngles.type.push_back(src.angles.type[i]);
      }
    }
  }

  for (size_t i = 0; i < nrOfDihedrals; ++i) {
    const std::optional<entities::VertexIdx> vFrom =
      src.atoms.tryFindVertex(src.dihedrals.from[i]);
    const std::optional<entities::VertexIdx> vVia1 =
      src.atoms.tryFindVertex(src.dihedrals.via1[i]);
    const std::optional<entities::VertexIdx> vVia2 =
      src.atoms.tryFindVertex(src.dihedrals.via2[i]);
    const std::optional<entities::VertexIdx> vTo =
      src.atoms.tryFindVertex(src.dihedrals.to[i]);
    if (vFrom.has_value() && vVia1.has_value() && vVia2.has_value() &&
        vTo.has_value()) {
      const size_t cFrom = decomp.compOfVertex[*vFrom];
      const size_t cVia1 = decomp.compOfVertex[*vVia1];
      const size_t cVia2 = decomp.compOfVertex[*vVia2];
      const size_t cTo = decomp.compOfVertex[*vTo];
      if (cFrom != kOmittedComp && cFrom == cVia1 && cFrom == cVia2 &&
          cFrom == cTo) {
        entities::DihedralList& dstDihedrals = clusterStates[cFrom]->dihedrals;
        dstDihedrals.from.push_back(src.dihedrals.from[i]);
        dstDihedrals.via1.push_back(src.dihedrals.via1[i]);
        dstDihedrals.via2.push_back(src.dihedrals.via2[i]);
        dstDihedrals.to.push_back(src.dihedrals.to[i]);
        dstDihedrals.type.push_back(src.dihedrals.type[i]);
      }
    }
  }

  clusters.reserve(nComponents);
  for (size_t c = 0; c < nComponents; ++c) {
    clusterStates[c]->atoms.rebuildIdIndex();
    clusters.emplace_back(std::move(clusterStates[c]));
  }
  return clusters;
}

size_t
getNrOfClusters(const entities::Universe& u)
{
  if (u.getNrOfAtoms() == 0) {
    return 0;
  }
  return computeConnectedComponents(u.graph()).nComponents;
}

std::vector<size_t>
getClusterSizes(const entities::Universe& u)
{
  if (u.getNrOfAtoms() == 0) {
    return {};
  }
  return computeConnectedComponents(u.graph()).compSizes;
}

StrandAffiliationInfo
getStrandAffiliation(const entities::Universe& u, const int crosslinkerType)
{
  StrandAffiliationInfo result;
  const entities::UniverseState& state = u.state();
  const entities::AtomTable& atoms = state.atoms;
  const entities::BondGraph& graph = state.graph;
  const size_t nAtoms = atoms.size();
  result.strandIdOfVertex.assign(nAtoms, -1);
  result.indexOfVertexInStrand.assign(nAtoms, -1);
  if (nAtoms == 0) {
    return result;
  }

  std::vector<uint8_t> isJunction(nAtoms, 0);
  std::vector<entities::VertexIdx> startingPoints;
  startingPoints.reserve(nAtoms);
  for (size_t v = 0; v < nAtoms; ++v) {
    const entities::VertexIdx vIdx = static_cast<entities::VertexIdx>(v);
    const size_t deg = graph.degree(vIdx);
    if (static_cast<int>(atoms.types[v]) == crosslinkerType || deg > 2) {
      isJunction[v] = 1;
      startingPoints.push_back(vIdx);
    } else if (deg != 2) {
      startingPoints.push_back(vIdx);
    }
  }

  long int currentStrandId = 0;
  std::vector<uint8_t> visited(nAtoms, 0);

  const auto walkStrandFrom = [&](const entities::VertexIdx firstVertex) {
    currentStrandId += 1;
    long int currentIndexOfVertexInStrand = 0;
    entities::VertexIdx currentVertex = firstVertex;

    while (true) {
      visited[currentVertex] = 1;
      result.strandIdOfVertex[currentVertex] = currentStrandId;
      result.indexOfVertexInStrand[currentVertex] =
        currentIndexOfVertexInStrand;
      currentIndexOfVertexInStrand += 1;

      bool foundNext = false;
      for (const entities::VertexIdx neighborIdx :
           graph.neighbors(currentVertex)) {
        if (visited[neighborIdx] == 0 && isJunction[neighborIdx] == 0) {
          currentVertex = neighborIdx;
          foundNext = true;
          break;
        }
      }
      if (!foundNext) {
        break;
      }
    }
  };

  for (const entities::VertexIdx startingPoint : startingPoints) {
    if (isJunction[startingPoint] != 0) {
      for (const entities::VertexIdx neighborIdx :
           graph.neighbors(startingPoint)) {
        if (visited[neighborIdx] == 0 && isJunction[neighborIdx] == 0) {
          walkStrandFrom(neighborIdx);
        }
      }
    } else if (visited[startingPoint] == 0) {
      walkStrandFrom(startingPoint);
    }
  }

  return result;
}

StrandDecomposition
decomposeStrands(const entities::Universe& u, const int crosslinkerType)
{
  StrandDecomposition decomp;
  const entities::UniverseState& state = u.state();
  const entities::AtomTable& atoms = state.atoms;
  const entities::BondGraph& graph = state.graph;
  const size_t nAtoms = atoms.size();
  const size_t nEdges = graph.nrOfEdges();
  if (nAtoms == 0) {
    return decomp;
  }

  std::vector<uint8_t> isJunction(nAtoms, 0);
  for (size_t v = 0; v < nAtoms; ++v) {
    const entities::VertexIdx vIdx = static_cast<entities::VertexIdx>(v);
    if (static_cast<int>(atoms.types[v]) == crosslinkerType ||
        graph.degree(vIdx) > 2) {
      isJunction[v] = 1;
    }
  }

  std::vector<uint8_t> vertexVisited(nAtoms, 0);
  std::vector<uint8_t> edgeVisited(nEdges, 0);

  // Pass 1: Strands containing at least one non-junction bead (in ascending
  // minimum non-junction vertex index order).
  for (size_t v = 0; v < nAtoms; ++v) {
    if (isJunction[v] != 0 || vertexVisited[v] != 0) {
      continue;
    }
    const entities::VertexIdx startV = static_cast<entities::VertexIdx>(v);
    const std::span<const entities::EdgeIdx> incEdges =
      graph.incidentEdges(startV);

    if (incEdges.empty()) {
      vertexVisited[startV] = 1;
      appendStrand(
        decomp, { startV }, {}, entities::MoleculeType::FREE_CHAIN, 0);
      continue;
    }

    if (incEdges.size() == 1 && graph.isSelfLoop(incEdges[0])) {
      const entities::EdgeIdx e = incEdges[0];
      vertexVisited[startV] = 1;
      edgeVisited[e] = 1;
      appendStrand(
        decomp, { startV }, { e }, entities::MoleculeType::PRIMARY_LOOP, 1);
      continue;
    }

    const HalfStrandWalk half0 =
      walkHalfStrand(graph, isJunction, startV, incEdges[0]);

    if (half0.closedPureRing) {
      std::vector<entities::VertexIdx> verts;
      verts.reserve(1 + half0.beads.size());
      verts.push_back(startV);
      verts.insert(verts.end(), half0.beads.begin(), half0.beads.end());

      for (const entities::VertexIdx bv : verts) {
        vertexVisited[bv] = 1;
      }
      for (const entities::EdgeIdx be : half0.edges) {
        edgeVisited[be] = 1;
      }

      appendStrand(
        decomp, verts, half0.edges, entities::MoleculeType::PRIMARY_LOOP, 1);
      continue;
    }

    HalfStrandWalk half1;
    if (incEdges.size() == 2) {
      half1 = walkHalfStrand(graph, isJunction, startV, incEdges[1]);
    }

    std::vector<entities::VertexIdx> verts;
    const size_t junctionCount =
      (half0.endJunction != entities::kInvalidVertexIdx ? 1 : 0) +
      (half1.endJunction != entities::kInvalidVertexIdx ? 1 : 0);
    verts.reserve(junctionCount + half0.beads.size() + 1 + half1.beads.size());
    if (half0.endJunction != entities::kInvalidVertexIdx) {
      verts.push_back(half0.endJunction);
    }
    verts.insert(verts.end(), half0.beads.rbegin(), half0.beads.rend());
    verts.push_back(startV);
    verts.insert(verts.end(), half1.beads.begin(), half1.beads.end());
    if (half1.endJunction != entities::kInvalidVertexIdx) {
      verts.push_back(half1.endJunction);
    }

    std::vector<entities::EdgeIdx> edges;
    edges.reserve(half0.edges.size() + half1.edges.size());
    edges.insert(edges.end(), half0.edges.rbegin(), half0.edges.rend());
    edges.insert(edges.end(), half1.edges.begin(), half1.edges.end());

    vertexVisited[startV] = 1;
    for (const entities::VertexIdx bv : half0.beads) {
      vertexVisited[bv] = 1;
    }
    for (const entities::VertexIdx bv : half1.beads) {
      vertexVisited[bv] = 1;
    }
    for (const entities::EdgeIdx be : edges) {
      edgeVisited[be] = 1;
    }

    if (junctionCount == 2 && half0.endJunction == half1.endJunction) {
      verts.pop_back();
      appendStrand(
        decomp, verts, edges, entities::MoleculeType::PRIMARY_LOOP, 1);
      continue;
    }

    entities::MoleculeType molType = entities::MoleculeType::FREE_CHAIN;
    if (junctionCount == 2) {
      molType = entities::MoleculeType::NETWORK_STRAND;
    } else if (junctionCount == 1) {
      molType = entities::MoleculeType::DANGLING_CHAIN;
    }

    if (verts.size() >= 2 &&
        atoms.ids[verts.back()] < atoms.ids[verts.front()]) {
      std::reverse(verts.begin(), verts.end());
      std::reverse(edges.begin(), edges.end());
    }

    appendStrand(decomp, verts, edges, molType, 0);
  }

  // Pass 2: Remaining unvisited edges must be direct junction-to-junction bonds
  // or junction self-loops (0 internal beads).
  for (size_t v = 0; v < nAtoms; ++v) {
    if (isJunction[v] == 0) {
      continue;
    }
    const entities::VertexIdx j = static_cast<entities::VertexIdx>(v);
    for (const entities::EdgeIdx e : graph.incidentEdges(j)) {
      if (edgeVisited[e] != 0) {
        continue;
      }
      edgeVisited[e] = 1;

      if (graph.isSelfLoop(e)) {
        appendStrand(
          decomp, { j }, { e }, entities::MoleculeType::PRIMARY_LOOP, 1);
        continue;
      }

      const entities::VertexIdx curr = graph.otherEndpoint(e, j);
      const size_t degJ = graph.degree(j);
      const size_t degCurr = graph.degree(curr);
      entities::MoleculeType molType = entities::MoleculeType::NETWORK_STRAND;
      if (degJ == 1 && degCurr == 1) {
        molType = entities::MoleculeType::FREE_CHAIN;
      } else if (degJ == 1 || degCurr == 1) {
        molType = entities::MoleculeType::DANGLING_CHAIN;
      }

      std::vector<entities::VertexIdx> verts = { j, curr };
      if (atoms.ids[curr] < atoms.ids[j]) {
        std::swap(verts[0], verts[1]);
      }
      appendStrand(decomp, verts, { e }, molType, 0);
    }
  }

  return decomp;
}

std::vector<entities::Molecule>
getChainsWithCrosslinker(const entities::Universe& u, const int crosslinkerType)
{
  if (u.getNrOfAtoms() == 0) {
    return {};
  }

  const StrandDecomposition decomp = decomposeStrands(u, crosslinkerType);
  const size_t nStrands = decomp.nrOfStrands();
  const std::shared_ptr<const entities::UniverseState>& state = u.sharedState();

  std::vector<entities::Molecule> molecules;
  molecules.reserve(nStrands);
  for (size_t s = 0; s < nStrands; ++s) {
    const std::span<const entities::VertexIdx> verts = decomp.verticesOf(s);
    const std::span<const entities::EdgeIdx> edges = decomp.edgesOf(s);
    molecules.emplace_back(
      state,
      std::vector<entities::VertexIdx>(verts.begin(), verts.end()),
      std::vector<entities::EdgeIdx>(edges.begin(), edges.end()),
      decomp.strandTypes[s],
      true,
      decomp.strandClosesLoop[s] != 0,
      crosslinkerType);
  }
  return molecules;
}

std::vector<entities::Molecule>
getMolecules(const entities::Universe& u, const int atomTypeToOmit)
{
  const entities::UniverseState& state = u.state();
  const size_t nAtoms = state.atoms.size();
  if (nAtoms == 0) {
    return {};
  }

  std::vector<uint8_t> vertexIsOmitted(nAtoms, 0);
  size_t omittedCount = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (static_cast<int>(state.atoms.types[v]) == atomTypeToOmit) {
      vertexIsOmitted[v] = 1;
      ++omittedCount;
    }
  }
  if (omittedCount == nAtoms) {
    return {};
  }

  return materializeMoleculeComponents(
    u,
    (omittedCount > 0) ? std::span<const uint8_t>(vertexIsOmitted)
                       : std::span<const uint8_t>{});
}

std::vector<entities::Molecule>
getMolecules(const entities::Universe& u,
             const std::vector<int>& atomTypesToOmit)
{
  if (atomTypesToOmit.empty()) {
    return getMolecules(u, -1);
  }
  if (atomTypesToOmit.size() == 1) {
    return getMolecules(u, atomTypesToOmit[0]);
  }

  const entities::UniverseState& state = u.state();
  const size_t nAtoms = state.atoms.size();
  if (nAtoms == 0) {
    return {};
  }

  std::vector<uint8_t> vertexIsOmitted(nAtoms, 0);
  size_t omittedCount = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    const int t = static_cast<int>(state.atoms.types[v]);
    if (std::find(atomTypesToOmit.begin(), atomTypesToOmit.end(), t) !=
        atomTypesToOmit.end()) {
      vertexIsOmitted[v] = 1;
      ++omittedCount;
    }
  }
  if (omittedCount == nAtoms) {
    return {};
  }

  return materializeMoleculeComponents(
    u,
    (omittedCount > 0) ? std::span<const uint8_t>(vertexIsOmitted)
                       : std::span<const uint8_t>{});
}

size_t
getNrOfMolecules(const entities::Universe& u, const int atomTypeToOmit)
{
  const entities::UniverseState& state = u.state();
  const size_t nAtoms = state.atoms.size();
  if (nAtoms == 0) {
    return 0;
  }

  std::vector<uint8_t> vertexIsOmitted(nAtoms, 0);
  size_t omittedCount = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (static_cast<int>(state.atoms.types[v]) == atomTypeToOmit) {
      vertexIsOmitted[v] = 1;
      ++omittedCount;
    }
  }
  if (omittedCount == nAtoms) {
    return 0;
  }

  return computeConnectedComponents(
           state.graph,
           (omittedCount > 0) ? std::span<const uint8_t>(vertexIsOmitted)
                              : std::span<const uint8_t>{})
    .nComponents;
}

sim::mehp::CrosslinkerUniverse
toCrosslinkerUniverse(const entities::Universe& u, const int crosslinkerType)
{
  sim::mehp::CrosslinkerUniverse cu;
  const entities::UniverseState& state = u.state();
  const entities::AtomTable& atoms = state.atoms;
  const entities::BondGraph& graph = state.graph;
  const entities::Box& box = state.box;
  const size_t nAtoms = atoms.size();
  if (nAtoms == 0) {
    return cu;
  }

  std::vector<long int> vertexToXlinkIdx(nAtoms, -1);
  size_t nXlinks = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    const entities::VertexIdx vIdx = static_cast<entities::VertexIdx>(v);
    if (static_cast<int>(atoms.types[v]) == crosslinkerType ||
        graph.degree(vIdx) > 2) {
      vertexToXlinkIdx[v] = static_cast<long int>(nXlinks++);
    }
  }

  cu.xlinkX.resize(nXlinks);
  cu.xlinkY.resize(nXlinks);
  cu.xlinkZ.resize(nXlinks);
  cu.xlinkTypes.resize(nXlinks);
  cu.xlinkChainId.resize(nXlinks);
  cu.strandsOfXlink.resize(nXlinks);

  const std::unordered_map<std::string, std::vector<double>>::const_iterator
    molIt = atoms.extraProps.find("molecule");
  const std::vector<double>* moleculeCol =
    (molIt != atoms.extraProps.end()) ? &molIt->second : nullptr;

  for (size_t v = 0; v < nAtoms; ++v) {
    const long int xl = vertexToXlinkIdx[v];
    if (xl >= 0) {
      const size_t xlIdx = static_cast<size_t>(xl);
      const Eigen::Index base = static_cast<Eigen::Index>(v) * 3;
      cu.xlinkX[xlIdx] = atoms.coords[base];
      cu.xlinkY[xlIdx] = atoms.coords[base + 1];
      cu.xlinkZ[xlIdx] = atoms.coords[base + 2];
      cu.xlinkTypes[xlIdx] = static_cast<int>(atoms.types[v]);
      cu.xlinkChainId[xlIdx] = (moleculeCol != nullptr)
                                 ? static_cast<int>((*moleculeCol)[v])
                                 : static_cast<int>(xl);
    }
  }

  const StrandDecomposition decomp = decomposeStrands(u, crosslinkerType);
  const size_t nStrands = decomp.nrOfStrands();
  cu.strandFrom.reserve(nStrands);
  cu.strandTo.reserve(nStrands);
  cu.beadsInStrand.reserve(nStrands);
  cu.meanSquaredBeadDistanceInStrand.reserve(nStrands);
  cu.beadDistanceInStrand.reserve(nStrands);
  cu.strandBeadType.reserve(nStrands);

  for (size_t s = 0; s < nStrands; ++s) {
    const std::span<const entities::VertexIdx> verts = decomp.verticesOf(s);
    const std::span<const entities::EdgeIdx> edges = decomp.edgesOf(s);
    const bool closesLoop = (decomp.strandClosesLoop[s] != 0);

    long int fromXlink = -1;
    long int toXlink = -1;
    if (!verts.empty()) {
      if (closesLoop) {
        fromXlink = vertexToXlinkIdx[verts[0]];
        toXlink = fromXlink;
      } else if (verts.size() >= 2) {
        fromXlink = vertexToXlinkIdx[verts.front()];
        toXlink = vertexToXlinkIdx[verts.back()];
      } else {
        fromXlink = vertexToXlinkIdx[verts[0]];
      }
    }

    int internalBeads = 0;
    int beadType = 1;
    bool foundBeadType = false;
    for (const entities::VertexIdx v : verts) {
      if (vertexToXlinkIdx[v] < 0) {
        ++internalBeads;
      }
      if (!foundBeadType &&
          static_cast<int>(atoms.types[v]) != crosslinkerType) {
        beadType = static_cast<int>(atoms.types[v]);
        foundBeadType = true;
      }
    }

    double b2 = 1.0;
    if (!edges.empty() && verts.size() >= 2) {
      double bondDistSum = 0.0;
      size_t nBonds = 0;
      for (size_t i = 0; i + 1 < verts.size(); ++i) {
        Eigen::Vector3d delta =
          atoms.position(verts[i + 1]) - atoms.position(verts[i]);
        box.handlePBC(delta);
        bondDistSum += delta.squaredNorm();
        ++nBonds;
      }
      if (closesLoop) {
        Eigen::Vector3d delta =
          atoms.position(verts.front()) - atoms.position(verts.back());
        box.handlePBC(delta);
        bondDistSum += delta.squaredNorm();
        ++nBonds;
      }
      if (nBonds > 0) {
        b2 = bondDistSum / static_cast<double>(nBonds);
      }
    }

    const size_t strandIdx = cu.strandFrom.size();
    cu.strandFrom.push_back(fromXlink);
    cu.strandTo.push_back(toXlink);
    cu.beadsInStrand.push_back(internalBeads);
    cu.meanSquaredBeadDistanceInStrand.push_back(b2);
    cu.beadDistanceInStrand.push_back(std::sqrt(b2));
    cu.strandBeadType.push_back(beadType);

    if (fromXlink >= 0) {
      cu.strandsOfXlink[static_cast<size_t>(fromXlink)].push_back(
        static_cast<long int>(strandIdx));
    }
    if (toXlink >= 0 && toXlink != fromXlink) {
      cu.strandsOfXlink[static_cast<size_t>(toXlink)].push_back(
        static_cast<long int>(strandIdx));
    }
  }

  return cu;
}

entities::Universe
getNetworkOfCrosslinker(const entities::Universe& u, const int crosslinkerType)
{
  const entities::UniverseState& src = u.state();
  const entities::AtomTable& atoms = src.atoms;
  const entities::BondGraph& graph = src.graph;
  const size_t nAtoms = atoms.size();

  auto outState = std::make_shared<entities::UniverseState>();
  outState->box = src.box;

  if (nAtoms == 0) {
    return entities::Universe(std::move(outState));
  }

  std::vector<entities::VertexIdx> xlIdxOfVertex(nAtoms,
                                                 entities::kInvalidVertexIdx);
  std::vector<entities::VertexIdx> crosslinkers;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (static_cast<int>(atoms.types[v]) == crosslinkerType) {
      xlIdxOfVertex[v] = static_cast<entities::VertexIdx>(crosslinkers.size());
      crosslinkers.push_back(static_cast<entities::VertexIdx>(v));
    }
  }

  const size_t nXlinks = crosslinkers.size();
  outState->atoms.ids.reserve(nXlinks);
  outState->atoms.types.reserve(nXlinks);
  outState->atoms.nx.assign(nXlinks, 0);
  outState->atoms.ny.assign(nXlinks, 0);
  outState->atoms.nz.assign(nXlinks, 0);
  outState->atoms.coords.resize(static_cast<Eigen::Index>(nXlinks) * 3);

  for (size_t xl = 0; xl < nXlinks; ++xl) {
    const entities::VertexIdx v = crosslinkers[xl];
    outState->atoms.ids.push_back(atoms.ids[v]);
    outState->atoms.types.push_back(atoms.types[v]);
    const Eigen::Index srcBase = static_cast<Eigen::Index>(v) * 3;
    const Eigen::Index dstBase = static_cast<Eigen::Index>(xl) * 3;
    outState->atoms.coords[dstBase] = atoms.coords[srcBase];
    outState->atoms.coords[dstBase + 1] = atoms.coords[srcBase + 1];
    outState->atoms.coords[dstBase + 2] = atoms.coords[srcBase + 2];
  }
  outState->atoms.rebuildIdIndex();
  outState->graph.nrOfVertices = nXlinks;

  std::vector<uint8_t> edgeVisited(graph.nrOfEdges(), 0);
  for (size_t xl = 0; xl < nXlinks; ++xl) {
    const entities::VertexIdx startV = crosslinkers[xl];
    const entities::VertexIdx startXl = static_cast<entities::VertexIdx>(xl);

    for (const entities::EdgeIdx firstEdge : graph.incidentEdges(startV)) {
      if (edgeVisited[firstEdge] != 0) {
        continue;
      }
      edgeVisited[firstEdge] = 1;

      if (graph.isSelfLoop(firstEdge)) {
        outState->graph.edgeFrom.push_back(startXl);
        outState->graph.edgeTo.push_back(startXl);
        continue;
      }

      entities::EdgeIdx prevEdge = firstEdge;
      entities::VertexIdx curr = graph.otherEndpoint(firstEdge, startV);
      while (xlIdxOfVertex[curr] == entities::kInvalidVertexIdx) {
        const size_t deg = graph.degree(curr);
        if (deg <= 1) {
          break;
        }
        if (deg != 2) {
          throw std::runtime_error(
            "Expected interior strand atom to have degree 2 in "
            "getNetworkOfCrosslinker.");
        }
        const std::span<const entities::EdgeIdx> nbEdges =
          graph.incidentEdges(curr);
        entities::EdgeIdx nextEdge = entities::kInvalidEdgeIdx;
        for (const entities::EdgeIdx candEdge : nbEdges) {
          if (candEdge != prevEdge) {
            nextEdge = candEdge;
            break;
          }
        }
        if (nextEdge == entities::kInvalidEdgeIdx ||
            edgeVisited[nextEdge] != 0) {
          break;
        }
        edgeVisited[nextEdge] = 1;
        prevEdge = nextEdge;
        curr = graph.otherEndpoint(nextEdge, curr);
      }

      const entities::VertexIdx endXl = xlIdxOfVertex[curr];
      if (endXl != entities::kInvalidVertexIdx) {
        outState->graph.edgeFrom.push_back(std::min(startXl, endXl));
        outState->graph.edgeTo.push_back(std::max(startXl, endXl));
      }
    }
  }

  outState->graph.edgeTypes.assign(outState->graph.edgeFrom.size(), 0);
  return entities::Universe(std::move(outState));
}

entities::Universe
contractVerticesAlongBondType(const entities::Universe& u, const int bondType)
{
  const entities::UniverseState& src = u.state();
  const size_t nVertices = src.atoms.size();
  const size_t nEdges = src.graph.nrOfEdges();

  if (nVertices == 0 || nEdges == 0) {
    auto outState = std::make_shared<entities::UniverseState>(src);
    outState->angles.clear();
    outState->dihedrals.clear();
    return entities::Universe(std::move(outState));
  }

  if (!src.graph.hasEdgeTypes()) {
    throw std::runtime_error(
      "The graph does not have any bond types associated.");
  }

  std::vector<size_t> parent(nVertices);
  for (size_t v = 0; v < nVertices; ++v) {
    parent[v] = v;
  }

  for (size_t e = 0; e < nEdges; ++e) {
    if (src.graph.edgeTypes[e] != bondType) {
      continue;
    }
    size_t ru = findRootHalving(parent, src.graph.edgeFrom[e]);
    size_t rv = findRootHalving(parent, src.graph.edgeTo[e]);
    if (ru != rv) {
      if (rv < ru) {
        std::swap(ru, rv);
      }
      parent[rv] = ru;
    }
  }

  std::vector<entities::VertexIdx> newIdxOfRoot(nVertices,
                                                entities::kInvalidVertexIdx);
  std::vector<entities::VertexIdx> survivingVertices;
  survivingVertices.reserve(nVertices);
  for (size_t v = 0; v < nVertices; ++v) {
    if (parent[v] == v) {
      newIdxOfRoot[v] =
        static_cast<entities::VertexIdx>(survivingVertices.size());
      survivingVertices.push_back(static_cast<entities::VertexIdx>(v));
    }
  }

  const size_t nSurviving = survivingVertices.size();
  auto outState = std::make_shared<entities::UniverseState>();
  outState->box = src.box;
  outState->massPerType = src.massPerType;
  outState->timestep = src.timestep;

  outState->atoms.ids.reserve(nSurviving);
  outState->atoms.types.reserve(nSurviving);
  outState->atoms.nx.reserve(nSurviving);
  outState->atoms.ny.reserve(nSurviving);
  outState->atoms.nz.reserve(nSurviving);
  outState->atoms.coords.resize(static_cast<Eigen::Index>(nSurviving) * 3);

  for (const std::pair<const std::string, std::vector<double>>& entry :
       src.atoms.extraProps) {
    std::vector<double>& dstCol = outState->atoms.extraProps[entry.first];
    dstCol.reserve(nSurviving);
    for (const entities::VertexIdx v : survivingVertices) {
      dstCol.push_back(entry.second[v]);
    }
  }

  for (size_t i = 0; i < nSurviving; ++i) {
    const entities::VertexIdx v = survivingVertices[i];
    outState->atoms.ids.push_back(src.atoms.ids[v]);
    outState->atoms.types.push_back(src.atoms.types[v]);
    outState->atoms.nx.push_back(src.atoms.nx[v]);
    outState->atoms.ny.push_back(src.atoms.ny[v]);
    outState->atoms.nz.push_back(src.atoms.nz[v]);
    const Eigen::Index srcBase = static_cast<Eigen::Index>(v) * 3;
    const Eigen::Index dstBase = static_cast<Eigen::Index>(i) * 3;
    outState->atoms.coords[dstBase] = src.atoms.coords[srcBase];
    outState->atoms.coords[dstBase + 1] = src.atoms.coords[srcBase + 1];
    outState->atoms.coords[dstBase + 2] = src.atoms.coords[srcBase + 2];
  }
  outState->atoms.rebuildIdIndex();

  outState->graph.nrOfVertices = nSurviving;
  struct EdgeExtraCopy
  {
    const std::vector<double>* srcCol = nullptr;
    std::vector<double>* dstCol = nullptr;
  };
  std::vector<EdgeExtraCopy> edgePropCopies;
  edgePropCopies.reserve(src.graph.extraEdgeProps.size());
  for (const std::pair<const std::string, std::vector<double>>& entry :
       src.graph.extraEdgeProps) {
    EdgeExtraCopy copy;
    copy.srcCol = &entry.second;
    copy.dstCol = &outState->graph.extraEdgeProps[entry.first];
    edgePropCopies.push_back(copy);
  }

  for (size_t e = 0; e < nEdges; ++e) {
    if (src.graph.edgeTypes[e] == bondType) {
      continue;
    }
    const size_t ru = findRootHalving(parent, src.graph.edgeFrom[e]);
    const size_t rv = findRootHalving(parent, src.graph.edgeTo[e]);
    outState->graph.edgeFrom.push_back(newIdxOfRoot[ru]);
    outState->graph.edgeTo.push_back(newIdxOfRoot[rv]);
    outState->graph.edgeTypes.push_back(src.graph.edgeTypes[e]);
    for (const EdgeExtraCopy& propCopy : edgePropCopies) {
      propCopy.dstCol->push_back((*propCopy.srcCol)[e]);
    }
  }

  return entities::Universe(std::move(outState));
}

} // namespace pylimer_tools::topo
