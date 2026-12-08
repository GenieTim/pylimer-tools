#pragma once

#include "../entities/EntityTypes.h"
#include "../entities/Molecule.h"
#include "../entities/Universe.h"
#include "../sim/MEHPUtilityStructures.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace pylimer_tools::entities {
struct BondGraph;
}

namespace pylimer_tools::topo {

inline constexpr size_t kOmittedComp = std::numeric_limits<size_t>::max();

/**
 * @brief Connected-component labeling of a BondGraph (with optional omitted
 * vertices).
 */
struct ComponentDecomposition
{
  size_t nComponents = 0;
  std::vector<size_t> compOfVertex{};
  std::vector<size_t> compSizes{};
};

/**
 * @brief Per-vertex strand ID (1-based; -1 for junctions/rings) and position
 * along its strand.
 */
struct StrandAffiliationInfo
{
  std::vector<long int> strandIdOfVertex{};
  std::vector<long int> indexOfVertexInStrand{};
};

/**
 * @brief Flat CSR-style decomposition of a polymer network into ordered
 * strands.
 */
struct StrandDecomposition
{
  std::vector<size_t> strandVertexOffsets{ 0 };
  std::vector<entities::VertexIdx> strandVertices{};
  std::vector<size_t> strandEdgeOffsets{ 0 };
  std::vector<entities::EdgeIdx> strandEdges{};
  std::vector<entities::MoleculeType> strandTypes{};
  std::vector<uint8_t> strandClosesLoop{};

  [[nodiscard]] size_t nrOfStrands() const noexcept
  {
    return this->strandTypes.size();
  }

  [[nodiscard]] std::span<const entities::VertexIdx> verticesOf(
    size_t s) const noexcept;

  [[nodiscard]] std::span<const entities::EdgeIdx> edgesOf(
    size_t s) const noexcept;
};

/**
 * @brief Compute connected components of @p graph using single-pass DSU.
 *
 * Omitted vertices receive @ref kOmittedComp in @c compOfVertex and are
 * excluded from @c nComponents and @c compSizes.
 */
[[nodiscard]] ComponentDecomposition
computeConnectedComponents(const entities::BondGraph& graph,
                           std::span<const uint8_t> vertexIsOmitted = {});

/**
 * @brief Split @p u into disconnected Universe clusters.
 */
[[nodiscard]] std::vector<entities::Universe>
getClusters(const entities::Universe& u);

/**
 * @brief Return the number of disconnected clusters in @p u.
 */
[[nodiscard]] size_t
getNrOfClusters(const entities::Universe& u);

/**
 * @brief Return the atom counts of all disconnected clusters in @p u.
 */
[[nodiscard]] std::vector<size_t>
getClusterSizes(const entities::Universe& u);

/**
 * @brief Assign 1-based strand IDs and intra-strand indices to non-junction,
 * non-ring vertices.
 */
[[nodiscard]] StrandAffiliationInfo
getStrandAffiliation(const entities::Universe& u, int crosslinkerType);

/**
 * @brief Decompose @p u into ordered strands in a single-pass CSR walk.
 */
[[nodiscard]] StrandDecomposition
decomposeStrands(const entities::Universe& u, int crosslinkerType);

/**
 * @brief Decompose @p u into ordered @ref entities::Molecule strand views.
 */
[[nodiscard]] std::vector<entities::Molecule>
getChainsWithCrosslinker(const entities::Universe& u, int crosslinkerType);

/**
 * @brief Decompose @p u into connected @ref entities::Molecule views,
 * optionally omitting atoms of type @p atomTypeToOmit.
 */
[[nodiscard]] std::vector<entities::Molecule>
getMolecules(const entities::Universe& u, int atomTypeToOmit = -1);

/**
 * @brief Decompose @p u into connected @ref entities::Molecule views, omitting
 * all atom types in @p atomTypesToOmit.
 */
[[nodiscard]] std::vector<entities::Molecule>
getMolecules(const entities::Universe& u,
             const std::vector<int>& atomTypesToOmit);

/**
 * @brief Return the number of connected components in @p u when omitting atoms
 * of type @p atomTypeToOmit.
 */
[[nodiscard]] size_t
getNrOfMolecules(const entities::Universe& u, int atomTypeToOmit = -1);

/**
 * @brief Build a compact @ref sim::mehp::CrosslinkerUniverse from @p u.
 */
[[nodiscard]] sim::mehp::CrosslinkerUniverse
toCrosslinkerUniverse(const entities::Universe& u, int crosslinkerType = 2);

/**
 * @brief Reduce @p u to a Universe containing only atoms of @p crosslinkerType
 * connected by effective strand bonds.
 */
[[nodiscard]] entities::Universe
getNetworkOfCrosslinker(const entities::Universe& u, int crosslinkerType);

/**
 * @brief Contract all edges of @p bondType by merging their endpoint vertices.
 */
[[nodiscard]] entities::Universe
contractVerticesAlongBondType(const entities::Universe& u, int bondType);

} // namespace pylimer_tools::topo
