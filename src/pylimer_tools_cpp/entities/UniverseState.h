#pragma once

#include "Atom.h"
#include "Box.h"
#include "EntityTypes.h"

#include <Eigen/Core>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <map>
#include <mutex>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::entities {

/**
 * @brief Structure-of-Arrays storage for atom properties in a Universe.
 */
struct AtomTable
{
  std::vector<AtomId> ids{};
  std::vector<int32_t> types{};
  Eigen::VectorXd coords{}; // interleaved [x0, y0, z0, ...], size 3 * N
  std::vector<int32_t> nx{};
  std::vector<int32_t> ny{};
  std::vector<int32_t> nz{};
  std::unordered_map<std::string, std::vector<double>> extraProps{};
  bool idsAreContiguousOneBased = true;
  std::unordered_map<AtomId, VertexIdx> idToVertex{};

  [[nodiscard]] size_t size() const noexcept { return this->ids.size(); }

  [[nodiscard]] bool empty() const noexcept { return this->ids.empty(); }

  [[nodiscard]] bool hasExtraProps() const noexcept
  {
    return !this->extraProps.empty();
  }

  [[nodiscard]] std::optional<VertexIdx> tryFindVertex(AtomId id) const;

  [[nodiscard]] VertexIdx findVertex(AtomId id) const;

  [[nodiscard]] bool containsId(AtomId id) const;

  [[nodiscard]] Eigen::Vector3d position(VertexIdx v) const;

  [[nodiscard]] Eigen::Vector3d unwrappedPosition(VertexIdx v,
                                                  const Box& box) const;

  [[nodiscard]] Atom getAtom(VertexIdx v) const;

  void rebuildIdIndex();

  [[nodiscard]] bool propertyExists(const std::string& name) const;

  template<typename T>
  [[nodiscard]] std::vector<T> getPropertyValues(const std::string& name) const
  {
    const size_t n = this->ids.size();
    std::vector<T> result;
    result.reserve(n);

    if (name == "id") {
      for (size_t i = 0; i < n; ++i) {
        result.push_back(static_cast<T>(this->ids[i]));
      }
      return result;
    }
    if (name == "type") {
      for (size_t i = 0; i < n; ++i) {
        result.push_back(static_cast<T>(this->types[i]));
      }
      return result;
    }
    if (name == "x" || name == "y" || name == "z") {
      if (static_cast<size_t>(this->coords.size()) != n * 3) {
        throw std::runtime_error(
          "AtomTable invariant violated: coords size does not match 3 * N.");
      }
      const Eigen::Index offset = (name == "x") ? 0 : ((name == "y") ? 1 : 2);
      for (size_t i = 0; i < n; ++i) {
        result.push_back(static_cast<T>(
          this->coords[static_cast<Eigen::Index>(i) * 3 + offset]));
      }
      return result;
    }
    if (name == "nx") {
      for (size_t i = 0; i < n; ++i) {
        result.push_back(static_cast<T>(this->nx[i]));
      }
      return result;
    }
    if (name == "ny") {
      for (size_t i = 0; i < n; ++i) {
        result.push_back(static_cast<T>(this->ny[i]));
      }
      return result;
    }
    if (name == "nz") {
      for (size_t i = 0; i < n; ++i) {
        result.push_back(static_cast<T>(this->nz[i]));
      }
      return result;
    }

    const std::unordered_map<std::string, std::vector<double>>::const_iterator
      it = this->extraProps.find(name);
    if (it == this->extraProps.end()) {
      throw std::invalid_argument("Vertex property '" + name +
                                  "' does not exist.");
    }
    const std::vector<double>& col = it->second;
    for (size_t i = 0; i < col.size(); ++i) {
      result.push_back(static_cast<T>(col[i]));
    }
    return result;
  }

  void setPropertyValue(VertexIdx v, const std::string& name, double val);

  [[nodiscard]] std::vector<std::string> getVertexPropertyNames() const;
};

/**
 * @brief Edge-list storage with lazy thread-safe CSR adjacency cache.
 */
struct BondGraph
{
  size_t nrOfVertices = 0;
  std::vector<VertexIdx> edgeFrom{};
  std::vector<VertexIdx> edgeTo{};
  std::vector<int32_t> edgeTypes{};
  std::unordered_map<std::string, std::vector<double>> extraEdgeProps{};

  // Lazy thread-safe CSR cache
  mutable std::atomic<bool> csrBuilt{ false };
  mutable std::mutex csrMutex{};
  mutable std::vector<uint32_t> csrOffsets{};
  mutable std::vector<VertexIdx> csrNeighbors{};
  mutable std::vector<EdgeIdx> csrEdgeIds{};
  mutable std::vector<uint32_t> selfLoopCounts{};

  BondGraph() = default;
  ~BondGraph() = default;
  BondGraph(const BondGraph& other);
  BondGraph& operator=(const BondGraph& other);
  BondGraph(BondGraph&& other) noexcept;
  BondGraph& operator=(BondGraph&& other) noexcept;

  void invalidateCsr() noexcept
  {
    this->csrBuilt.store(false, std::memory_order_release);
  }

  void ensureCsr() const;

  [[nodiscard]] std::span<const VertexIdx> neighbors(VertexIdx v) const;

  [[nodiscard]] std::span<const EdgeIdx> incidentEdges(VertexIdx v) const;

  [[nodiscard]] size_t degree(VertexIdx v) const;

  [[nodiscard]] size_t degreeNoLoops(VertexIdx v) const;

  [[nodiscard]] size_t nrOfEdges() const noexcept
  {
    return this->edgeFrom.size();
  }

  [[nodiscard]] bool hasEdgeTypes() const noexcept
  {
    return !this->edgeTypes.empty();
  }

  [[nodiscard]] VertexIdx otherEndpoint(EdgeIdx e, VertexIdx v) const noexcept
  {
    return this->edgeFrom[e] == v ? this->edgeTo[e] : this->edgeFrom[e];
  }

  [[nodiscard]] bool isSelfLoop(EdgeIdx e) const noexcept
  {
    return this->edgeFrom[e] == this->edgeTo[e];
  }

  [[nodiscard]] std::vector<EdgeIdx> getEdgeIdsFromTo(VertexIdx u,
                                                      VertexIdx v) const;

  [[nodiscard]] std::vector<VertexIdx> shortestPath(VertexIdx from,
                                                    VertexIdx to) const;

  [[nodiscard]] int pathLength(VertexIdx from,
                               VertexIdx to,
                               int maxLength = -1) const;

  [[nodiscard]] Eigen::VectorXd computeAssumedCoordinates(
    const Eigen::VectorXd& coords,
    const Box& box) const;

  [[nodiscard]] Eigen::VectorXd computeAssumedCoordinatesForOrderedVertices(
    const Eigen::VectorXd& coords,
    const Box& box,
    std::span<const VertexIdx> vertices) const;
};

/**
 * @brief Complete shared state backing a Universe.
 */
struct UniverseState
{
  AtomTable atoms{};
  BondGraph graph{};
  Box box{ 1.0, 1.0, 1.0 };
  std::map<int, double> massPerType{};
  AngleList angles{};
  DihedralList dihedrals{};
  int64_t timestep = 0;
};

} // namespace pylimer_tools::entities
