#include "UniverseState.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace pylimer_tools::entities {

// ============================================================================
// AtomTable
// ============================================================================

std::optional<VertexIdx>
AtomTable::tryFindVertex(const AtomId id) const
{
  if (this->idsAreContiguousOneBased) {
    if (id >= 1 && static_cast<size_t>(id) <= this->ids.size()) {
      return static_cast<VertexIdx>(id - 1);
    }
    return std::nullopt;
  }

  const std::unordered_map<AtomId, VertexIdx>::const_iterator it =
    this->idToVertex.find(id);
  if (it != this->idToVertex.end()) {
    return it->second;
  }
  return std::nullopt;
}

VertexIdx
AtomTable::findVertex(const AtomId id) const
{
  const std::optional<VertexIdx> vertex = this->tryFindVertex(id);
  if (!vertex.has_value()) {
    throw std::out_of_range("Atom with id " + std::to_string(id) +
                            " does not exist.");
  }
  return *vertex;
}

bool
AtomTable::containsId(const AtomId id) const
{
  return this->tryFindVertex(id).has_value();
}

Eigen::Vector3d
AtomTable::position(const VertexIdx v) const
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->ids.size()) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range for AtomTable of size " +
                            std::to_string(this->ids.size()) + ".");
  }
  const Eigen::Index base = static_cast<Eigen::Index>(idx) * 3;
  if (base + 2 >= this->coords.size()) {
    throw std::runtime_error(
      "AtomTable invariant violated: coords size is smaller than 3 * N.");
  }
  return Eigen::Vector3d(
    this->coords[base], this->coords[base + 1], this->coords[base + 2]);
}

Eigen::Vector3d
AtomTable::unwrappedPosition(const VertexIdx v, const Box& box) const
{
  const Eigen::Vector3d pos = this->position(v);
  const size_t idx = static_cast<size_t>(v);
  return pos + box.getImageOffset(this->nx[idx], this->ny[idx], this->nz[idx]);
}

Atom
AtomTable::getAtom(const VertexIdx v) const
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->ids.size()) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range for AtomTable of size " +
                            std::to_string(this->ids.size()) + ".");
  }
  const Eigen::Index base = static_cast<Eigen::Index>(idx) * 3;
  if (base + 2 >= this->coords.size()) {
    throw std::runtime_error(
      "AtomTable invariant violated: coords size is smaller than 3 * N.");
  }

  if (this->extraProps.empty()) {
    return Atom(this->ids[idx],
                static_cast<int>(this->types[idx]),
                this->coords[base],
                this->coords[base + 1],
                this->coords[base + 2],
                static_cast<int>(this->nx[idx]),
                static_cast<int>(this->ny[idx]),
                static_cast<int>(this->nz[idx]));
  }

  std::unordered_map<std::string, double> atomExtra;
  atomExtra.reserve(this->extraProps.size());
  for (const std::pair<const std::string, std::vector<double>>& entry :
       this->extraProps) {
    if (idx >= entry.second.size()) {
      throw std::runtime_error(
        "AtomTable invariant violated: extra property '" + entry.first +
        "' column length mismatch.");
    }
    atomExtra.emplace(entry.first, entry.second[idx]);
  }
  return Atom(this->ids[idx],
              static_cast<int>(this->types[idx]),
              this->coords[base],
              this->coords[base + 1],
              this->coords[base + 2],
              static_cast<int>(this->nx[idx]),
              static_cast<int>(this->ny[idx]),
              static_cast<int>(this->nz[idx]),
              std::move(atomExtra));
}

void
AtomTable::rebuildIdIndex()
{
  bool contiguous = true;
  for (size_t i = 0; i < this->ids.size(); ++i) {
    if (this->ids[i] != static_cast<AtomId>(i + 1)) {
      contiguous = false;
      break;
    }
  }

  if (contiguous) {
    this->idsAreContiguousOneBased = true;
    this->idToVertex.clear();
    return;
  }

  this->idsAreContiguousOneBased = false;
  this->idToVertex.clear();
  this->idToVertex.reserve(this->ids.size());
  for (size_t i = 0; i < this->ids.size(); ++i) {
    this->idToVertex.emplace(this->ids[i], static_cast<VertexIdx>(i));
  }
}

bool
AtomTable::propertyExists(const std::string& name) const
{
  if (name == "id" || name == "type" || name == "x" || name == "y" ||
      name == "z" || name == "nx" || name == "ny" || name == "nz") {
    return true;
  }
  return this->extraProps.contains(name);
}

void
AtomTable::setPropertyValue(const VertexIdx v,
                            const std::string& name,
                            const double val)
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->ids.size()) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range for AtomTable of size " +
                            std::to_string(this->ids.size()) + ".");
  }

  if (name == "id") {
    this->ids[idx] = static_cast<AtomId>(std::lround(val));
    this->rebuildIdIndex();
    return;
  }
  if (name == "type") {
    this->types[idx] = static_cast<int32_t>(std::lround(val));
    return;
  }
  if (name == "x" || name == "y" || name == "z") {
    const Eigen::Index base = static_cast<Eigen::Index>(idx) * 3;
    if (base + 2 >= this->coords.size()) {
      throw std::runtime_error(
        "AtomTable invariant violated: coords size is smaller than 3 * N.");
    }
    const Eigen::Index offset = (name == "x") ? 0 : ((name == "y") ? 1 : 2);
    this->coords[base + offset] = val;
    return;
  }
  if (name == "nx") {
    this->nx[idx] = static_cast<int32_t>(std::lround(val));
    return;
  }
  if (name == "ny") {
    this->ny[idx] = static_cast<int32_t>(std::lround(val));
    return;
  }
  if (name == "nz") {
    this->nz[idx] = static_cast<int32_t>(std::lround(val));
    return;
  }

  std::unordered_map<std::string, std::vector<double>>::iterator it =
    this->extraProps.find(name);
  if (it == this->extraProps.end()) {
    std::pair<std::unordered_map<std::string, std::vector<double>>::iterator,
              bool>
      inserted = this->extraProps.emplace(
        name,
        std::vector<double>(this->ids.size(),
                            std::numeric_limits<double>::quiet_NaN()));
    it = inserted.first;
  } else if (it->second.size() != this->ids.size()) {
    it->second.resize(this->ids.size(),
                      std::numeric_limits<double>::quiet_NaN());
  }
  it->second[idx] = val;
}

std::vector<std::string>
AtomTable::getVertexPropertyNames() const
{
  std::vector<std::string> names = { "id", "type", "x",  "y",
                                     "z",  "nx",   "ny", "nz" };
  if (this->extraProps.empty()) {
    return names;
  }

  std::vector<std::string> extraNames;
  extraNames.reserve(this->extraProps.size());
  for (const std::pair<const std::string, std::vector<double>>& entry :
       this->extraProps) {
    extraNames.push_back(entry.first);
  }
  std::sort(extraNames.begin(), extraNames.end());
  names.insert(names.end(), extraNames.begin(), extraNames.end());
  return names;
}

// ============================================================================
// BondGraph
// ============================================================================

BondGraph::BondGraph(const BondGraph& other)
  : nrOfVertices(other.nrOfVertices)
  , edgeFrom(other.edgeFrom)
  , edgeTo(other.edgeTo)
  , edgeTypes(other.edgeTypes)
  , extraEdgeProps(other.extraEdgeProps)
  , csrBuilt(false)
  , csrMutex()
  , csrOffsets()
  , csrNeighbors()
  , csrEdgeIds()
  , selfLoopCounts()
{
}

BondGraph&
BondGraph::operator=(const BondGraph& other)
{
  if (this != &other) {
    this->nrOfVertices = other.nrOfVertices;
    this->edgeFrom = other.edgeFrom;
    this->edgeTo = other.edgeTo;
    this->edgeTypes = other.edgeTypes;
    this->extraEdgeProps = other.extraEdgeProps;
    this->csrBuilt.store(false, std::memory_order_release);
    this->csrOffsets.clear();
    this->csrNeighbors.clear();
    this->csrEdgeIds.clear();
    this->selfLoopCounts.clear();
  }
  return *this;
}

BondGraph::BondGraph(BondGraph&& other) noexcept
  : nrOfVertices(other.nrOfVertices)
  , edgeFrom(std::move(other.edgeFrom))
  , edgeTo(std::move(other.edgeTo))
  , edgeTypes(std::move(other.edgeTypes))
  , extraEdgeProps(std::move(other.extraEdgeProps))
  , csrBuilt(false)
  , csrMutex()
  , csrOffsets()
  , csrNeighbors()
  , csrEdgeIds()
  , selfLoopCounts()
{
  other.nrOfVertices = 0;
  other.csrBuilt.store(false, std::memory_order_release);
  other.csrOffsets.clear();
  other.csrNeighbors.clear();
  other.csrEdgeIds.clear();
  other.selfLoopCounts.clear();
}

BondGraph&
BondGraph::operator=(BondGraph&& other) noexcept
{
  if (this != &other) {
    this->nrOfVertices = other.nrOfVertices;
    this->edgeFrom = std::move(other.edgeFrom);
    this->edgeTo = std::move(other.edgeTo);
    this->edgeTypes = std::move(other.edgeTypes);
    this->extraEdgeProps = std::move(other.extraEdgeProps);
    this->csrBuilt.store(false, std::memory_order_release);
    this->csrOffsets.clear();
    this->csrNeighbors.clear();
    this->csrEdgeIds.clear();
    this->selfLoopCounts.clear();

    other.nrOfVertices = 0;
    other.csrBuilt.store(false, std::memory_order_release);
    other.csrOffsets.clear();
    other.csrNeighbors.clear();
    other.csrEdgeIds.clear();
    other.selfLoopCounts.clear();
  }
  return *this;
}

void
BondGraph::ensureCsr() const
{
  if (this->csrBuilt.load(std::memory_order_acquire)) {
    return;
  }

  const std::lock_guard<std::mutex> lock(this->csrMutex);
  if (this->csrBuilt.load(std::memory_order_relaxed)) {
    return;
  }

  const size_t nV = this->nrOfVertices;
  const size_t nE = this->edgeFrom.size();
  if (this->edgeTo.size() != nE) {
    throw std::runtime_error(
      "BondGraph invariant violated: edgeFrom and edgeTo sizes differ.");
  }

  this->selfLoopCounts.assign(nV, 0);
  this->csrOffsets.assign(nV + 1, 0);

  for (size_t e = 0; e < nE; ++e) {
    const VertexIdx u = this->edgeFrom[e];
    const VertexIdx v = this->edgeTo[e];
    if (static_cast<size_t>(u) >= nV || static_cast<size_t>(v) >= nV) {
      throw std::out_of_range(
        "BondGraph edge endpoint vertex index out of range.");
    }
    if (u != v) {
      ++this->csrOffsets[static_cast<size_t>(u) + 1];
      ++this->csrOffsets[static_cast<size_t>(v) + 1];
    } else {
      // Self-loop emitted ONCE in u's adjacency slice, tracked in
      // selfLoopCounts
      ++this->csrOffsets[static_cast<size_t>(u) + 1];
      ++this->selfLoopCounts[static_cast<size_t>(u)];
    }
  }

  for (size_t i = 0; i < nV; ++i) {
    this->csrOffsets[i + 1] += this->csrOffsets[i];
  }

  const size_t totalEntries = static_cast<size_t>(this->csrOffsets[nV]);
  this->csrNeighbors.resize(totalEntries);
  this->csrEdgeIds.resize(totalEntries);

  std::vector<uint32_t> writePos = this->csrOffsets;
  for (size_t e = 0; e < nE; ++e) {
    const VertexIdx u = this->edgeFrom[e];
    const VertexIdx v = this->edgeTo[e];
    const EdgeIdx edgeIdx = static_cast<EdgeIdx>(e);
    if (u != v) {
      const uint32_t posU = writePos[static_cast<size_t>(u)]++;
      this->csrNeighbors[posU] = v;
      this->csrEdgeIds[posU] = edgeIdx;

      const uint32_t posV = writePos[static_cast<size_t>(v)]++;
      this->csrNeighbors[posV] = u;
      this->csrEdgeIds[posV] = edgeIdx;
    } else {
      const uint32_t posU = writePos[static_cast<size_t>(u)]++;
      this->csrNeighbors[posU] = u;
      this->csrEdgeIds[posU] = edgeIdx;
    }
  }

  std::vector<std::pair<VertexIdx, EdgeIdx>> sortBuf;
  for (size_t v = 0; v < nV; ++v) {
    const uint32_t start = this->csrOffsets[v];
    const uint32_t end = this->csrOffsets[v + 1];
    const uint32_t len = end - start;
    if (len <= 1) {
      continue;
    }
    if (len <= 16) {
      for (uint32_t i = start + 1; i < end; ++i) {
        const VertexIdx keyNb = this->csrNeighbors[i];
        const EdgeIdx keyEdge = this->csrEdgeIds[i];
        uint32_t j = i;
        while (j > start && (this->csrNeighbors[j - 1] > keyNb ||
                             (this->csrNeighbors[j - 1] == keyNb &&
                              this->csrEdgeIds[j - 1] > keyEdge))) {
          this->csrNeighbors[j] = this->csrNeighbors[j - 1];
          this->csrEdgeIds[j] = this->csrEdgeIds[j - 1];
          --j;
        }
        this->csrNeighbors[j] = keyNb;
        this->csrEdgeIds[j] = keyEdge;
      }
    } else {
      sortBuf.resize(len);
      for (uint32_t k = 0; k < len; ++k) {
        sortBuf[k] = { this->csrNeighbors[start + k],
                       this->csrEdgeIds[start + k] };
      }
      std::sort(sortBuf.begin(), sortBuf.end());
      for (uint32_t k = 0; k < len; ++k) {
        this->csrNeighbors[start + k] = sortBuf[k].first;
        this->csrEdgeIds[start + k] = sortBuf[k].second;
      }
    }
  }

  this->csrBuilt.store(true, std::memory_order_release);
}

std::span<const VertexIdx>
BondGraph::neighbors(const VertexIdx v) const
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->nrOfVertices) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range in BondGraph::neighbors.");
  }
  this->ensureCsr();
  const uint32_t start = this->csrOffsets[idx];
  const uint32_t end = this->csrOffsets[idx + 1];
  if (start == end) {
    return {};
  }
  return std::span<const VertexIdx>(this->csrNeighbors.data() + start,
                                    static_cast<size_t>(end - start));
}

std::span<const EdgeIdx>
BondGraph::incidentEdges(const VertexIdx v) const
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->nrOfVertices) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range in BondGraph::incidentEdges.");
  }
  this->ensureCsr();
  const uint32_t start = this->csrOffsets[idx];
  const uint32_t end = this->csrOffsets[idx + 1];
  if (start == end) {
    return {};
  }
  return std::span<const EdgeIdx>(this->csrEdgeIds.data() + start,
                                  static_cast<size_t>(end - start));
}

size_t
BondGraph::degree(const VertexIdx v) const
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->nrOfVertices) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range in BondGraph::degree.");
  }
  this->ensureCsr();
  return static_cast<size_t>(this->csrOffsets[idx + 1] -
                             this->csrOffsets[idx]) +
         static_cast<size_t>(this->selfLoopCounts[idx]);
}

size_t
BondGraph::degreeNoLoops(const VertexIdx v) const
{
  const size_t idx = static_cast<size_t>(v);
  if (idx >= this->nrOfVertices) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range in BondGraph::degreeNoLoops.");
  }
  this->ensureCsr();
  return static_cast<size_t>(this->csrOffsets[idx + 1] -
                             this->csrOffsets[idx]) -
         static_cast<size_t>(this->selfLoopCounts[idx]);
}

std::vector<EdgeIdx>
BondGraph::getEdgeIdsFromTo(const VertexIdx u, const VertexIdx v) const
{
  if (static_cast<size_t>(u) >= this->nrOfVertices ||
      static_cast<size_t>(v) >= this->nrOfVertices) {
    throw std::out_of_range(
      "Vertex index out of range in BondGraph::getEdgeIdsFromTo.");
  }
  this->ensureCsr();
  const size_t idxU = static_cast<size_t>(u);
  const size_t idxV = static_cast<size_t>(v);
  const uint32_t degU = this->csrOffsets[idxU + 1] - this->csrOffsets[idxU];
  const uint32_t degV = this->csrOffsets[idxV + 1] - this->csrOffsets[idxV];

  const size_t searchIdx = (degU <= degV) ? idxU : idxV;
  const VertexIdx target = (degU <= degV) ? v : u;
  const uint32_t start = this->csrOffsets[searchIdx];
  const uint32_t end = this->csrOffsets[searchIdx + 1];

  std::vector<EdgeIdx> result;
  for (uint32_t i = start; i < end; ++i) {
    if (this->csrNeighbors[i] == target) {
      result.push_back(this->csrEdgeIds[i]);
    }
  }
  return result;
}

std::vector<VertexIdx>
BondGraph::shortestPath(const VertexIdx from, const VertexIdx to) const
{
  if (static_cast<size_t>(from) >= this->nrOfVertices ||
      static_cast<size_t>(to) >= this->nrOfVertices) {
    throw std::out_of_range(
      "Vertex index out of range in BondGraph::shortestPath.");
  }
  if (from == to) {
    return { from };
  }

  this->ensureCsr();
  std::vector<uint8_t> visited(this->nrOfVertices, 0);
  std::vector<VertexIdx> parent(this->nrOfVertices, kInvalidVertexIdx);
  std::vector<VertexIdx> queue;
  queue.push_back(from);
  visited[static_cast<size_t>(from)] = 1;

  bool found = false;
  size_t head = 0;
  while (head < queue.size() && !found) {
    const VertexIdx curr = queue[head++];
    const size_t currIdx = static_cast<size_t>(curr);
    const uint32_t start = this->csrOffsets[currIdx];
    const uint32_t end = this->csrOffsets[currIdx + 1];
    for (uint32_t i = start; i < end; ++i) {
      const VertexIdx nb = this->csrNeighbors[i];
      const size_t nbIdx = static_cast<size_t>(nb);
      if (visited[nbIdx] == 0) {
        visited[nbIdx] = 1;
        parent[nbIdx] = curr;
        if (nb == to) {
          found = true;
          break;
        }
        queue.push_back(nb);
      }
    }
  }

  if (!found) {
    return {};
  }

  std::vector<VertexIdx> path;
  VertexIdx curr = to;
  while (curr != kInvalidVertexIdx) {
    path.push_back(curr);
    if (curr == from) {
      break;
    }
    curr = parent[static_cast<size_t>(curr)];
  }
  std::reverse(path.begin(), path.end());
  return path;
}

int
BondGraph::pathLength(const VertexIdx from,
                      const VertexIdx to,
                      const int maxLength) const
{
  if (static_cast<size_t>(from) >= this->nrOfVertices ||
      static_cast<size_t>(to) >= this->nrOfVertices) {
    throw std::out_of_range(
      "Vertex index out of range in BondGraph::pathLength.");
  }
  if (from == to) {
    return 0;
  }
  if (maxLength == 0) {
    return -1;
  }

  this->ensureCsr();
  std::vector<uint8_t> visited(this->nrOfVertices, 0);
  std::vector<VertexIdx> frontier = { from };
  visited[static_cast<size_t>(from)] = 1;

  int depth = 0;
  while (!frontier.empty()) {
    if (maxLength >= 0 && depth >= maxLength) {
      return -1;
    }
    ++depth;
    std::vector<VertexIdx> nextFrontier;
    for (const VertexIdx curr : frontier) {
      const size_t currIdx = static_cast<size_t>(curr);
      const uint32_t start = this->csrOffsets[currIdx];
      const uint32_t end = this->csrOffsets[currIdx + 1];
      for (uint32_t i = start; i < end; ++i) {
        const VertexIdx nb = this->csrNeighbors[i];
        if (nb == to) {
          return depth;
        }
        const size_t nbIdx = static_cast<size_t>(nb);
        if (visited[nbIdx] == 0) {
          visited[nbIdx] = 1;
          nextFrontier.push_back(nb);
        }
      }
    }
    frontier = std::move(nextFrontier);
  }

  return -1;
}

Eigen::VectorXd
BondGraph::computeAssumedCoordinates(const Eigen::VectorXd& coords,
                                     const Box& box) const
{
  if (static_cast<size_t>(coords.size()) != this->nrOfVertices * 3) {
    throw std::invalid_argument("coords must have size 3 * nrOfVertices in "
                                "BondGraph::computeAssumedCoordinates.");
  }
  if (this->nrOfVertices == 0) {
    return Eigen::VectorXd(0);
  }

  this->ensureCsr();
  Eigen::VectorXd result(coords.size());
  std::vector<uint8_t> visited(this->nrOfVertices, 0);
  std::vector<VertexIdx> queue;
  queue.reserve(this->nrOfVertices);

  for (size_t root = 0; root < this->nrOfVertices; ++root) {
    if (visited[root] != 0) {
      continue;
    }
    visited[root] = 1;
    Eigen::Vector3d rootPos =
      coords.segment<3>(static_cast<Eigen::Index>(root) * 3);
    box.handlePBC(rootPos);
    result.segment<3>(static_cast<Eigen::Index>(root) * 3) = rootPos;

    queue.clear();
    queue.push_back(static_cast<VertexIdx>(root));
    size_t head = 0;
    while (head < queue.size()) {
      const VertexIdx curr = queue[head++];
      const size_t currIdx = static_cast<size_t>(curr);
      const Eigen::Index currBase = static_cast<Eigen::Index>(currIdx) * 3;
      const Eigen::Vector3d parentPos = result.segment<3>(currBase);
      const Eigen::Vector3d parentWrapped = coords.segment<3>(currBase);

      const uint32_t start = this->csrOffsets[currIdx];
      const uint32_t end = this->csrOffsets[currIdx + 1];
      for (uint32_t i = start; i < end; ++i) {
        const VertexIdx nb = this->csrNeighbors[i];
        const size_t nbIdx = static_cast<size_t>(nb);
        if (visited[nbIdx] == 0) {
          visited[nbIdx] = 1;
          const Eigen::Index nbBase = static_cast<Eigen::Index>(nbIdx) * 3;
          Eigen::Vector3d diff = coords.segment<3>(nbBase) - parentWrapped;
          box.handlePBC(diff);
          result.segment<3>(nbBase) = parentPos + diff;
          queue.push_back(nb);
        }
      }
    }
  }

  return result;
}

Eigen::VectorXd
BondGraph::computeAssumedCoordinatesForOrderedVertices(
  const Eigen::VectorXd& coords,
  const Box& box,
  const std::span<const VertexIdx> vertices) const
{
  if (coords.size() % 3 != 0) {
    throw std::invalid_argument(
      "coords size must be a multiple of 3 in "
      "BondGraph::computeAssumedCoordinatesForOrderedVertices.");
  }
  if (vertices.empty()) {
    return Eigen::VectorXd(0);
  }

  const size_t numAtoms = static_cast<size_t>(coords.size() / 3);
  for (const VertexIdx v : vertices) {
    if (static_cast<size_t>(v) >= numAtoms) {
      throw std::out_of_range(
        "Vertex index out of range in "
        "BondGraph::computeAssumedCoordinatesForOrderedVertices.");
    }
  }

  Eigen::VectorXd result(static_cast<Eigen::Index>(vertices.size()) * 3);
  const Eigen::Index firstBase = static_cast<Eigen::Index>(vertices[0]) * 3;
  Eigen::Vector3d currentPos = coords.segment<3>(firstBase);
  box.handlePBC(currentPos);
  result.segment<3>(0) = currentPos;

  for (size_t i = 1; i < vertices.size(); ++i) {
    const Eigen::Index prevBase =
      static_cast<Eigen::Index>(vertices[i - 1]) * 3;
    const Eigen::Index currBase = static_cast<Eigen::Index>(vertices[i]) * 3;
    Eigen::Vector3d delta =
      coords.segment<3>(currBase) - coords.segment<3>(prevBase);
    box.handlePBC(delta);
    currentPos += delta;
    result.segment<3>(static_cast<Eigen::Index>(i) * 3) = currentPos;
  }

  return result;
}

} // namespace pylimer_tools::entities
