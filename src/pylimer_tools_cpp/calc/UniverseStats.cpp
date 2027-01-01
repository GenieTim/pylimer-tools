#include "UniverseStats.h"

#include "../entities/Box.h"
#include "../entities/EigenNeighbourList.h"
#include "../entities/Molecule.h"
#include "../entities/UniverseState.h"
#include "../topo/Decomposition.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/utilityMacros.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

namespace pylimer_tools::calc {

namespace {

  double bondLengthOfEdge(const entities::BondGraph& g,
                          const Eigen::VectorXd& coords,
                          const entities::Box& box,
                          const size_t e)
  {
    Eigen::Vector3d distance =
      coords.segment<3>(static_cast<Eigen::Index>(g.edgeTo[e]) * 3) -
      coords.segment<3>(static_cast<Eigen::Index>(g.edgeFrom[e]) * 3);
    box.handlePBC(distance);
    return distance.norm();
  }

  /**
   * One value per atom type. Small types, i.e., practically all, take an array
   * access only, which matters in loops over all atoms.
   */
  template<typename T>
  class PerTypeTable
  {
  public:
    PerTypeTable() = default;

    explicit PerTypeTable(const std::map<int, T>& values)
    {
      for (const std::pair<const int, T>& entry : values) {
        (*this)[entry.first] = entry.second;
      }
    }

    /** The value of a type, added (as zero) if there is none yet */
    T& operator[](const int type)
    {
      if (!isInArray(type)) {
        return overflow_[type];
      }
      const size_t idx = static_cast<size_t>(type);
      isPresent_[idx] = true;
      return values_[idx];
    }

    /** nullptr if there is no value for this type */
    [[nodiscard]] const T* find(const int type) const
    {
      if (isInArray(type)) {
        const size_t idx = static_cast<size_t>(type);
        return isPresent_[idx] ? &values_[idx] : nullptr;
      }
      const typename std::map<int, T>::const_iterator it = overflow_.find(type);
      return it != overflow_.end() ? &it->second : nullptr;
    }

    [[nodiscard]] std::map<int, T> toMap() const
    {
      std::map<int, T> result = overflow_;
      for (size_t idx = 0; idx < kArraySize; ++idx) {
        if (isPresent_[idx]) {
          result.emplace(static_cast<int>(idx), values_[idx]);
        }
      }
      return result;
    }

  private:
    static constexpr size_t kArraySize = 256;

    static bool isInArray(const int type)
    {
      return type >= 0 && static_cast<size_t>(type) < kArraySize;
    }

    std::array<T, kArraySize> values_{};
    std::array<bool, kArraySize> isPresent_{};
    std::map<int, T> overflow_;
  };

  /** Masses per type; throws for types without a mass */
  class MassLookup
  {
  public:
    explicit MassLookup(const std::map<int, double>& massPerType)
      : massPerType_(massPerType)
      , table_(massPerType)
    {
    }

    [[nodiscard]] double operator()(const int type) const
    {
      const double* const mass = table_.find(type);
      return mass != nullptr ? *mass : entities::massOfType(massPerType_, type);
    }

  private:
    const std::map<int, double>& massPerType_;
    PerTypeTable<double> table_;
  };

  /** Atoms omitted from the decomposition do not count */
  std::vector<double> computeMassPerComponent(
    const entities::Universe& u,
    const topo::ComponentDecomposition& decomp)
  {
    const std::vector<int32_t>& types = u.atoms().types;
    const MassLookup massLookup(u.getMasses());
    std::vector<double> masses(decomp.nComponents, 0.0);
    for (size_t v = 0; v < types.size(); ++v) {
      if (decomp.compOfVertex[v] == topo::kOmittedComp) {
        continue;
      }
      masses[decomp.compOfVertex[v]] += massLookup(static_cast<int>(types[v]));
    }
    return masses;
  }

  bool moleculeMatchesCategory(const entities::MoleculeType molType,
                               const utils::StrandCategory category)
  {
    switch (category) {
      case utils::StrandCategory::ALL:
        return true;
      case utils::StrandCategory::NETWORK_STRAND:
        return molType == entities::MoleculeType::NETWORK_STRAND;
      case utils::StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS:
        return molType == entities::MoleculeType::NETWORK_STRAND ||
               molType == entities::MoleculeType::PRIMARY_LOOP;
      case utils::StrandCategory::DANGLING_CHAIN:
        return molType == entities::MoleculeType::DANGLING_CHAIN;
      case utils::StrandCategory::FREE_CHAIN:
        return molType == entities::MoleculeType::FREE_CHAIN;
      case utils::StrandCategory::PRIMARY_LOOP:
        return molType == entities::MoleculeType::PRIMARY_LOOP;
      default:
        return false;
    }
  }

  /**
   * @brief Compute the end-to-end vector of each selected molecule in
   * parallel (over molecules).
   */
  std::vector<Eigen::Vector3d> computeEndToEndVectorsOf(
    const std::vector<entities::Molecule>& molecules,
    const std::vector<size_t>& selected,
    const int crossLinkerType,
    const bool implyImageFlags)
  {
    const size_t n = selected.size();
    std::vector<Eigen::Vector3d> out(n);
    utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (n > 256)
    for (size_t i = 0; i < n; ++i) {
      guard.run([&]() {
        const entities::Molecule& molecule = molecules[selected[i]];
        if (!implyImageFlags &&
            molecule.getType() == entities::MoleculeType::PRIMARY_LOOP) {
          // Both ends are the same atom, i.e., have the same image flags
          out[i].setZero();
          return;
        }
        out[i] = implyImageFlags
                   ? molecule.computeEndToEndVectorWithDerivedImageFlags(
                       crossLinkerType)
                   : molecule.computeEndToEndVector();
      });
    }
    guard.rethrowIfException();
    return out;
  }

  std::vector<size_t> selectMolecules(
    const std::vector<entities::Molecule>& molecules,
    const utils::StrandCategory category)
  {
    std::vector<size_t> selected;
    selected.reserve(molecules.size());
    for (size_t i = 0; i < molecules.size(); ++i) {
      if (moleculeMatchesCategory(molecules[i].getType(), category)) {
        selected.push_back(i);
      }
    }
    return selected;
  }

  /**
   * @brief Whether the strand starts and ends at a crosslinker (the same one
   * for primary loops), and is not a dangling chain.
   */
  bool isBetweenCrosslinkers(const entities::Molecule& strand,
                             const std::vector<int32_t>& types,
                             const int crossLinkerType)
  {
    const std::vector<entities::VertexIdx>& vertices = strand.globalVertices();
    if (vertices.empty() ||
        static_cast<int>(types[vertices.front()]) != crossLinkerType) {
      return false;
    }
    switch (strand.getType()) {
      case entities::MoleculeType::PRIMARY_LOOP:
        return true;
      case entities::MoleculeType::NETWORK_STRAND:
      case entities::MoleculeType::FREE_CHAIN:
        return vertices.size() >= 2 &&
               static_cast<int>(types[vertices.back()]) == crossLinkerType;
      default:
        return false;
    }
  }

  /**
   * @brief Connected components after omitting all atoms of a type, i.e., the
   * molecules of Universe::getMolecules without materializing them.
   */
  topo::ComponentDecomposition computeComponentsWithoutType(
    const entities::Universe& u,
    const int typeToOmit)
  {
    const std::vector<int32_t>& types = u.atoms().types;
    std::vector<uint8_t> isOmitted(types.size(), 0);
    for (size_t v = 0; v < types.size(); ++v) {
      isOmitted[v] = (static_cast<int>(types[v]) == typeToOmit) ? 1 : 0;
    }
    return topo::computeConnectedComponents(u.graph(), isOmitted);
  }

  /**
   * @brief Mark the atoms (incl. the crosslinker) of primary dangling chains.
   */
  std::vector<uint8_t> markDanglingAtoms(const entities::Universe& u,
                                         const int crossLinkerType)
  {
    std::vector<uint8_t> isDangling(u.getNrOfAtoms(), 0);
    const topo::StrandDecomposition decomp =
      topo::decomposeStrands(u, crossLinkerType);
    for (size_t s = 0; s < decomp.nrOfStrands(); ++s) {
      if (decomp.strandTypes[s] != entities::MoleculeType::DANGLING_CHAIN) {
        continue;
      }
      for (const entities::VertexIdx v : decomp.verticesOf(s)) {
        isDangling[v] = 1;
      }
    }
    return isDangling;
  }

  struct MolecularWeights
  {
    double weightAverage = 0.0;
    double numberAverage = 0.0;
  };

  MolecularWeights computeMolecularWeights(const entities::Universe& u,
                                           const int crossLinkerType)
  {
    MolecularWeights result;
    const topo::ComponentDecomposition decomp =
      computeComponentsWithoutType(u, crossLinkerType);
    if (decomp.nComponents == 0) {
      return result;
    }

    const std::vector<double> strandMasses = computeMassPerComponent(u, decomp);
    const double totalMass =
      std::accumulate(strandMasses.begin(), strandMasses.end(), 0.0);
    if (totalMass == 0.0) {
      return result;
    }

    const double massDivisor = 1.0 / totalMass;
    for (const double strandMass : strandMasses) {
      result.weightAverage += strandMass * strandMass * massDivisor;
    }
    result.numberAverage = totalMass / static_cast<double>(decomp.nComponents);
    return result;
  }

} // namespace

utils::BondLengthStats
computeBondLengthStats(const entities::Universe& u)
{
  utils::BondLengthStats stats;
  const entities::BondGraph& g = u.graph();
  const size_t nBonds = g.nrOfEdges();
  if (nBonds == 0) {
    return stats;
  }

  const Eigen::VectorXd& coords = u.atoms().coords;
  const entities::Box& box = u.getBox();

  // Sum in blocks of fixed size, then add up the blocks in order, so that the
  // result does not depend on the number of threads.
  constexpr size_t kBondsPerBlock = 4096;
  struct BlockSums
  {
    double sum = 0.0;
    double sumSquared = 0.0;
    double min = std::numeric_limits<double>::infinity();
    double max = 0.0;
  };
  std::vector<BlockSums> blocks((nBonds + kBondsPerBlock - 1) / kBondsPerBlock);

  utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (nBonds > 50000)
  for (size_t block = 0; block < blocks.size(); ++block) {
    guard.run([&]() {
      BlockSums sums;
      const size_t end = std::min(nBonds, (block + 1) * kBondsPerBlock);
      for (size_t e = block * kBondsPerBlock; e < end; ++e) {
        const double len = bondLengthOfEdge(g, coords, box, e);
        sums.sum += len;
        sums.sumSquared += len * len;
        sums.min = std::min(sums.min, len);
        sums.max = std::max(sums.max, len);
      }
      blocks[block] = sums;
    });
  }
  guard.rethrowIfException();

  stats.nrOfBonds = nBonds;
  stats.minBondLength = blocks.front().min;
  for (const BlockSums& sums : blocks) {
    stats.meanBondLength += sums.sum;
    stats.meanSquaredBondLength += sums.sumSquared;
    stats.minBondLength = std::min(stats.minBondLength, sums.min);
    stats.maxBondLength = std::max(stats.maxBondLength, sums.max);
  }
  stats.meanBondLength /= static_cast<double>(nBonds);
  stats.meanSquaredBondLength /= static_cast<double>(nBonds);
  return stats;
}

std::vector<double>
computeBondLengths(const entities::Universe& u)
{
  const entities::BondGraph& g = u.graph();
  const size_t nBonds = g.nrOfEdges();
  std::vector<double> lengths(nBonds);

  const Eigen::VectorXd& coords = u.atoms().coords;
  const entities::Box& box = u.getBox();
  utils::ParallelExceptionGuard guard;
#pragma omp parallel for schedule(static) if (nBonds > 50000)
  for (size_t e = 0; e < nBonds; ++e) {
    guard.run([&]() { lengths[e] = bondLengthOfEdge(g, coords, box, e); });
  }
  guard.rethrowIfException();
  return lengths;
}

double
computeMeanBondLength(const entities::Universe& u)
{
  return computeBondLengthStats(u).meanBondLength;
}

double
computeMeanSquaredBondLength(const entities::Universe& u)
{
  return computeBondLengthStats(u).meanSquaredBondLength;
}

Eigen::MatrixX3d
computeEndToEndVectors(const entities::Universe& u,
                       const int crossLinkerType,
                       const utils::StrandCategory category,
                       const bool implyImageFlags)
{
  const std::vector<entities::Molecule>& molecules =
    u.getChainsWithCrosslinker(crossLinkerType);
  const std::vector<size_t> selected = selectMolecules(molecules, category);
  const std::vector<Eigen::Vector3d> perMolecule = computeEndToEndVectorsOf(
    molecules, selected, crossLinkerType, implyImageFlags);

  Eigen::MatrixX3d vectors(static_cast<Eigen::Index>(selected.size()), 3);
  for (size_t i = 0; i < perMolecule.size(); ++i) {
    vectors.row(static_cast<Eigen::Index>(i)) = perMolecule[i].transpose();
  }
  return vectors;
}

std::vector<std::pair<std::string, Eigen::Vector3d>>
computeEndToEndVectorsByMoleculeKey(const entities::Universe& u,
                                    const int crossLinkerType,
                                    const bool implyImageFlags)
{
  const std::vector<entities::Molecule>& molecules =
    u.getChainsWithCrosslinker(crossLinkerType);
  const entities::AtomTable& atoms = u.atoms();
  std::vector<size_t> selected;
  selected.reserve(molecules.size());
  for (size_t i = 0; i < molecules.size(); ++i) {
    if (isBetweenCrosslinkers(molecules[i], atoms.types, crossLinkerType)) {
      selected.push_back(i);
    }
  }
  const std::vector<Eigen::Vector3d> vectors = computeEndToEndVectorsOf(
    molecules, selected, crossLinkerType, implyImageFlags);

  std::vector<std::pair<std::string, Eigen::Vector3d>> results;
  results.reserve(selected.size());
  std::unordered_map<std::string, size_t> nrOfBondsPerKey;
  for (size_t i = 0; i < selected.size(); ++i) {
    const entities::Molecule& molecule = molecules[selected[i]];
    const std::vector<entities::VertexIdx>& vertices =
      molecule.globalVertices();
    Eigen::Vector3d vector = vectors[i];
    // The decomposition orders strands by the ID of their ends already, but
    // walks loops in a direction that depends on the order of the bonds.
    if (molecule.getType() == entities::MoleculeType::PRIMARY_LOOP &&
        vertices.size() > 2 &&
        atoms.ids[vertices.back()] < atoms.ids[vertices[1]]) {
      vector = -vector;
    }

    std::string key = molecule.getKey();
    if (molecule.getNrOfBonds() == 1) {
      // Only strands without beads can share all their atoms
      const size_t occurrence = ++nrOfBondsPerKey[key];
      if (occurrence > 1) {
        key += "#" + std::to_string(occurrence);
      }
    }
    results.emplace_back(std::move(key), vector);
  }
  return results;
}

utils::EndToEndStats
computeEndToEndStats(const entities::Universe& u,
                     const int crossLinkerType,
                     const utils::StrandCategory category,
                     const bool implyImageFlags)
{
  const std::vector<entities::Molecule>& molecules =
    u.getChainsWithCrosslinker(crossLinkerType);

  const std::vector<Eigen::Vector3d> vectors =
    computeEndToEndVectorsOf(molecules,
                             selectMolecules(molecules, category),
                             crossLinkerType,
                             implyImageFlags);
  std::vector<double> distances(vectors.size());
  std::ranges::transform(
    vectors, distances.begin(), [](const Eigen::Vector3d& vector) {
      return vector.norm();
    });
  return utils::summarizeEndToEndDistances(distances);
}

std::vector<double>
computeEndToEndDistances(const entities::Universe& u,
                         const int crossLinkerType,
                         const bool implyImageFlags)
{
  const std::vector<entities::Molecule>& molecules =
    u.getChainsWithCrosslinker(crossLinkerType);

  std::vector<size_t> all(molecules.size());
  std::iota(all.begin(), all.end(), size_t{ 0 });
  const std::vector<Eigen::Vector3d> perMolecule =
    computeEndToEndVectorsOf(molecules, all, crossLinkerType, implyImageFlags);
  std::vector<double> distances;
  distances.reserve(molecules.size());
  for (const Eigen::Vector3d& vec : perMolecule) {
    distances.push_back(vec.norm());
  }
  return distances;
}

double
computeMeanEndToEndDistance(const entities::Universe& u,
                            const int crossLinkerType,
                            const bool implyImageFlags)
{
  const utils::EndToEndStats stats = computeEndToEndStats(
    u, crossLinkerType, utils::StrandCategory::ALL, implyImageFlags);
  return stats.meanEndToEndDistance;
}

double
computeMeanSquareEndToEndDistance(const entities::Universe& u,
                                  const int crossLinkerType,
                                  const bool onlyThoseWithTwoCrosslinkers,
                                  const bool implyImageFlags)
{
  const utils::StrandCategory category =
    onlyThoseWithTwoCrosslinkers ? utils::StrandCategory::NETWORK_STRAND
                                 : utils::StrandCategory::ALL;
  const utils::EndToEndStats stats =
    computeEndToEndStats(u, crossLinkerType, category, implyImageFlags);
  return stats.meanSquaredEndToEndDistance;
}

double
getMeanStrandLength(const entities::Universe& u, const int crossLinkerType)
{
  const std::vector<size_t> strandLengths =
    computeComponentsWithoutType(u, crossLinkerType).compSizes;
  if (strandLengths.empty()) {
    return 0.0;
  }
  const size_t totalLength =
    std::accumulate(strandLengths.begin(), strandLengths.end(), size_t{ 0 });
  return static_cast<double>(totalLength) /
         static_cast<double>(strandLengths.size());
}

double
computeWeightAverageMolecularWeight(const entities::Universe& u,
                                    const int crossLinkerType)
{
  return computeMolecularWeights(u, crossLinkerType).weightAverage;
}

double
computeNumberAverageMolecularWeight(const entities::Universe& u,
                                    const int crossLinkerType)
{
  return computeMolecularWeights(u, crossLinkerType).numberAverage;
}

double
computePolydispersityIndex(const entities::Universe& u,
                           const int crossLinkerType)
{
  const MolecularWeights weights = computeMolecularWeights(u, crossLinkerType);
  if (weights.numberAverage == 0.0 && weights.weightAverage == 0.0) {
    return 0.0;
  }
  return weights.weightAverage / weights.numberAverage;
}

std::map<int, double>
computeWeightFractions(const entities::Universe& u)
{
  std::map<int, double> partialMasses;
  const size_t nAtoms = u.getNrOfAtoms();
  if (nAtoms == 0) {
    return partialMasses;
  }

  const std::map<int, int> numberPerType = countAtomTypes(u);
  const std::map<int, double>& massPerType = u.getMasses();

  // If no masses are stored, fall back to number fractions.
  if (massPerType.empty()) {
    for (const std::pair<const int, int>& entry : numberPerType) {
      partialMasses[entry.first] =
        static_cast<double>(entry.second) / static_cast<double>(nAtoms);
    }
    return partialMasses;
  }

  double totalMass = 0.0;

  // Ensure every configured mass type is represented in the output map.
  for (const std::pair<const int, double>& entry : massPerType) {
    partialMasses[entry.first] = 0.0;
  }

  for (const std::pair<const int, int>& entry : numberPerType) {
    const double typeMass = entities::massOfType(massPerType, entry.first) *
                            static_cast<double>(entry.second);
    totalMass += typeMass;
    partialMasses[entry.first] += typeMass;
  }

  if (totalMass == 0.0) {
    return partialMasses;
  }

  for (std::pair<const int, double>& entry : partialMasses) {
    entry.second /= totalMass;
  }

  return partialMasses;
}

std::pair<double, double>
computeDanglingChainWeightFraction(const entities::Universe& u,
                                   const int crossLinkerType)
{
  const size_t nAtoms = u.getNrOfAtoms();
  if (nAtoms == 0) {
    return { 0.0, 0.0 };
  }

  const std::vector<int32_t>& types = u.atoms().types;
  const PerTypeTable<double> massPerType(u.getMasses());
  const std::vector<uint8_t> isDangling = markDanglingAtoms(u, crossLinkerType);

  double weightTotal = 0.0;
  double weightDangling = 0.0;
  size_t numDangling = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    const double* const massOfType =
      massPerType.find(static_cast<int>(types[v]));
    const double mass = massOfType != nullptr ? *massOfType : 1.0;
    weightTotal += mass;
    if (isDangling[v] != 0) {
      weightDangling += mass;
      ++numDangling;
    }
  }

  const double numFraction =
    static_cast<double>(numDangling) / static_cast<double>(nAtoms);
  const double weightFraction =
    (weightTotal == 0.0) ? 0.0 : (weightDangling / weightTotal);
  return { weightFraction, numFraction };
}

double
computeBackboneWeightFraction(const entities::Universe& u,
                              const int crossLinkerType,
                              const double solubleRelTol,
                              const std::optional<double> solubleAbsTol)
{
  if (u.getNrOfAtoms() == 0) {
    return 0.0;
  }

  const topo::ComponentDecomposition clusters =
    topo::computeConnectedComponents(u.graph());
  const std::vector<double> clusterMass = computeMassPerComponent(u, clusters);
  const double totalMass =
    std::accumulate(clusterMass.begin(), clusterMass.end(), 0.0);
  if (totalMass == 0.0) {
    return 1.0;
  }
  const double threshold = solubleAbsTol.value_or(
    solubleRelTol * *std::ranges::max_element(clusterMass));

  const std::vector<int32_t>& types = u.atoms().types;
  const MassLookup massLookup(u.getMasses());
  const std::vector<uint8_t> isDangling = markDanglingAtoms(u, crossLinkerType);
  double inactiveMass = 0.0;
  for (size_t v = 0; v < types.size(); ++v) {
    if (isDangling[v] != 0 ||
        clusterMass[clusters.compOfVertex[v]] < threshold) {
      inactiveMass += massLookup(static_cast<int>(types[v]));
    }
  }
  return 1.0 - inactiveMass / totalMass;
}

double
computeLowerBoundSolubleWeightFraction(const entities::Universe& u,
                                       const double relTol,
                                       const std::optional<double> absTol)
{
  if (u.getNrOfAtoms() == 0) {
    return 0.0;
  }

  const topo::ComponentDecomposition decomp =
    topo::computeConnectedComponents(u.graph());
  const std::vector<double> clusterMass = computeMassPerComponent(u, decomp);
  const double totalMass =
    std::accumulate(clusterMass.begin(), clusterMass.end(), 0.0);
  if (totalMass == 0.0) {
    return 0.0;
  }

  const entities::BondGraph& g = u.graph();
  const size_t nEdges = g.nrOfEdges();
  std::vector<size_t> compEdges(decomp.nComponents, 0);
  for (size_t e = 0; e < nEdges; ++e) {
    compEdges[decomp.compOfVertex[g.edgeFrom[e]]] += 1;
  }

  const double maxMass =
    *std::max_element(clusterMass.begin(), clusterMass.end());
  const double threshold = absTol.has_value() ? *absTol : relTol * maxMass;

  double solubleMass = 0.0;
  for (size_t c = 0; c < decomp.nComponents; ++c) {
    if (clusterMass[c] < threshold && compEdges[c] == decomp.compSizes[c] - 1) {
      solubleMass += clusterMass[c];
    }
  }

  return solubleMass / totalMass;
}

double
computeWeightFractionOfClustersAssociatedWith(
  const entities::Universe& u,
  const std::span<const entities::AtomId> atomIds)
{
  const topo::ComponentDecomposition decomp =
    topo::computeConnectedComponents(u.graph());
  const std::vector<double> clusterMass = computeMassPerComponent(u, decomp);
  const double totalMass =
    std::accumulate(clusterMass.begin(), clusterMass.end(), 0.0);
  if (totalMass <= 0.0) {
    return 0.0;
  }

  std::vector<uint8_t> clusterAssociated(decomp.nComponents, 0);
  for (const entities::AtomId atomId : atomIds) {
    const std::optional<entities::VertexIdx> vIdx = u.tryGetIdxByAtomId(atomId);
    if (vIdx.has_value()) {
      const size_t c = decomp.compOfVertex[static_cast<size_t>(*vIdx)];
      if (c < decomp.nComponents) {
        clusterAssociated[c] = 1;
      }
    }
  }

  double partialMass = 0.0;
  for (size_t c = 0; c < decomp.nComponents; ++c) {
    if (clusterAssociated[c] != 0) {
      partialMass += clusterMass[c];
    }
  }

  return partialMass / totalMass;
}

std::vector<double>
computeClusterMasses(const entities::Universe& u)
{
  return computeMassPerComponent(u,
                                 topo::computeConnectedComponents(u.graph()));
}

std::map<int, int>
determineFunctionalityPerType(const entities::Universe& u)
{
  const entities::BondGraph& g = u.graph();
  const std::vector<int32_t>& types = u.atoms().types;

  PerTypeTable<int> functionality;
  for (const std::pair<const int, double>& entry : u.getMasses()) {
    functionality[entry.first] = 0;
  }
  const size_t nAtoms = u.getNrOfAtoms();
  for (size_t v = 0; v < nAtoms; ++v) {
    const int deg =
      static_cast<int>(g.degreeNoLoops(static_cast<entities::VertexIdx>(v)));
    int& maxDeg = functionality[static_cast<int>(types[v])];
    maxDeg = std::max(deg, maxDeg);
  }
  return functionality.toMap();
}

std::map<int, double>
determineEffectiveFunctionalityPerType(const entities::Universe& u)
{
  const entities::BondGraph& g = u.graph();
  const std::vector<int32_t>& types = u.atoms().types;
  const size_t nAtoms = u.getNrOfAtoms();

  PerTypeTable<double> degreeSums;
  PerTypeTable<int> counts;
  for (size_t v = 0; v < nAtoms; ++v) {
    const int type = static_cast<int>(types[v]);
    degreeSums[type] +=
      static_cast<double>(g.degreeNoLoops(static_cast<entities::VertexIdx>(v)));
    counts[type] += 1;
  }

  std::map<int, double> result = degreeSums.toMap();
  for (std::pair<const int, double>& entry : result) {
    entry.second /= static_cast<double>(counts[entry.first]);
  }
  return result;
}

std::vector<int>
getFunctionalitiesOfAtomsOfType(const entities::Universe& u, const int atomType)
{
  std::vector<int> functionalities;
  const entities::BondGraph& g = u.graph();
  const std::vector<int32_t>& types = u.atoms().types;
  for (size_t v = 0; v < types.size(); ++v) {
    if (static_cast<int>(types[v]) == atomType) {
      functionalities.push_back(
        static_cast<int>(g.degreeNoLoops(static_cast<entities::VertexIdx>(v))));
    }
  }
  return functionalities;
}

std::map<int, int>
determineChainFunctionalityPerType(const entities::Universe& u,
                                   const int crossLinkerType)
{
  std::map<int, int> result = determineFunctionalityPerType(u);
  if (u.getNrOfAtoms() == 0) {
    return result;
  }
  const entities::BondGraph& g = u.graph();
  const std::vector<int32_t>& types = u.atoms().types;
  const topo::StrandDecomposition decomp =
    topo::decomposeStrands(u, crossLinkerType);

  std::map<int, int> maxBondsPerType;
  bool anyBondToCrosslinker = false;
  for (size_t s = 0; s < decomp.nrOfStrands(); ++s) {
    int nrOfCrosslinkerBonds = 0;
    for (const entities::EdgeIdx e : decomp.edgesOf(s)) {
      const bool fromCrosslinker =
        static_cast<int>(types[g.edgeFrom[e]]) == crossLinkerType;
      const bool toCrosslinker =
        static_cast<int>(types[g.edgeTo[e]]) == crossLinkerType;
      nrOfCrosslinkerBonds += (fromCrosslinker != toCrosslinker) ? 1 : 0;
    }
    anyBondToCrosslinker = anyBondToCrosslinker || nrOfCrosslinkerBonds > 0;

    // Most beads have the type of their predecessor, no need to look it up
    int previousType = crossLinkerType;
    for (const entities::VertexIdx v : decomp.verticesOf(s)) {
      const int type = static_cast<int>(types[v]);
      if (type != previousType && type != crossLinkerType) {
        int& maxBonds = maxBondsPerType[type];
        maxBonds = std::max(maxBonds, nrOfCrosslinkerBonds);
      }
      previousType = type;
    }
  }

  for (std::pair<const int, int>& entry : result) {
    if (entry.first == crossLinkerType) {
      continue;
    }
    const std::map<int, int>::const_iterator it =
      maxBondsPerType.find(entry.first);
    if (!anyBondToCrosslinker) {
      entry.second = 2;
    } else {
      entry.second = (it != maxBondsPerType.end()) ? it->second : 0;
    }
  }
  return result;
}

std::map<int, size_t>
countStrandsByFunctionality(const entities::Universe& u,
                            const int crossLinkerType,
                            const std::map<int, int>& functionalityPerType,
                            const std::vector<int>& ignoreTypes)
{
  constexpr int kUnknown = std::numeric_limits<int>::max();
  const std::vector<int32_t>& types = u.atoms().types;
  const topo::ComponentDecomposition decomp =
    computeComponentsWithoutType(u, crossLinkerType);
  std::vector<int> functionalityOfStrand(decomp.nComponents, kUnknown);
  std::vector<uint8_t> hasReactiveType(decomp.nComponents, 0);

  int previousType = crossLinkerType;
  bool isIgnored = false;
  int functionality = kUnknown;
  for (size_t v = 0; v < types.size(); ++v) {
    const size_t strand = decomp.compOfVertex[v];
    if (strand == topo::kOmittedComp) {
      continue;
    }
    const int type = static_cast<int>(types[v]);
    if (type != previousType) {
      previousType = type;
      isIgnored = std::ranges::contains(ignoreTypes, type);
      const std::map<int, int>::const_iterator it =
        functionalityPerType.find(type);
      functionality =
        (it != functionalityPerType.end()) ? it->second : kUnknown;
    }
    if (!isIgnored) {
      hasReactiveType[strand] = 1;
      functionalityOfStrand[strand] =
        std::min(functionalityOfStrand[strand], functionality);
    }
  }

  std::map<int, size_t> result;
  for (size_t strand = 0; strand < decomp.nComponents; ++strand) {
    if (hasReactiveType[strand] == 0) {
      result[0] += 1;
    } else if (functionalityOfStrand[strand] == kUnknown) {
      result[2] += 1;
    } else {
      result[functionalityOfStrand[strand]] += 1;
    }
  }
  return result;
}

size_t
countBondsBetweenCrosslinkersAndStrands(const entities::Universe& u,
                                        const int crossLinkerType,
                                        const std::vector<int>& ignoreTypes)
{
  const entities::BondGraph& g = u.graph();
  const std::vector<int32_t>& types = u.atoms().types;
  size_t nrOfBonds = 0;
  for (size_t e = 0; e < g.nrOfEdges(); ++e) {
    const int typeFrom = static_cast<int>(types[g.edgeFrom[e]]);
    const int typeTo = static_cast<int>(types[g.edgeTo[e]]);
    if ((typeFrom == crossLinkerType) == (typeTo == crossLinkerType)) {
      continue;
    }
    const int strandType = (typeFrom == crossLinkerType) ? typeTo : typeFrom;
    if (!std::ranges::contains(ignoreTypes, strandType)) {
      ++nrOfBonds;
    }
  }
  return nrOfBonds;
}

double
computeTemperature(const entities::Universe& u,
                   const int dimensions,
                   const double kb)
{
  INVALIDARG_EXP_IFN(dimensions == 2 || dimensions == 3,
                     "Dimensions must be 2 or 3.");
  const size_t nAtoms = u.getNrOfAtoms();
  if (nAtoms == 0) {
    return 0.0;
  }

  const entities::AtomTable& atoms = u.atoms();
  const entities::StringUnorderedMap<std::vector<double>>::const_iterator itVx =
    atoms.extraProps.find("vx");
  const entities::StringUnorderedMap<std::vector<double>>::const_iterator itVy =
    atoms.extraProps.find("vy");
  const entities::StringUnorderedMap<std::vector<double>>::const_iterator itVz =
    (dimensions >= 3) ? atoms.extraProps.find("vz") : atoms.extraProps.end();

  INVALIDARG_EXP_IFN(
    itVx != atoms.extraProps.end() && itVy != atoms.extraProps.end() &&
      (dimensions < 3 || itVz != atoms.extraProps.end()),
    "Velocities are not present in this universe. Cannot compute temperature.");

  const std::vector<double>& vx = itVx->second;
  const std::vector<double>& vy = itVy->second;
  const std::vector<double>* vz = (dimensions >= 3) ? &itVz->second : nullptr;
  if (vx.size() != nAtoms || vy.size() != nAtoms ||
      (vz != nullptr && vz->size() != nAtoms)) {
    throw std::runtime_error(
      "Velocity property length does not match number of atoms.");
  }

  const MassLookup massLookup(u.getMasses());
  double kineticEnergy = 0.0;
  for (size_t i = 0; i < nAtoms; ++i) {
    const double vSq = vx[i] * vx[i] + vy[i] * vy[i] +
                       (vz != nullptr ? (*vz)[i] * (*vz)[i] : 0.0);
    kineticEnergy += 0.5 * massLookup(static_cast<int>(atoms.types[i])) * vSq;
  }

  return kineticEnergy / ((static_cast<double>(dimensions) / 2.0) *
                          static_cast<double>(nAtoms) * kb);
}

double
computeTotalMass(const entities::Universe& u)
{
  return computeTotalMassWithMasses(u, u.getMasses());
}

double
computeTotalMassWithMasses(const entities::Universe& u,
                           const std::map<int, double>& massPerTypeToUse)
{
  const std::vector<int32_t>& types = u.atoms().types;
  const MassLookup massLookup(massPerTypeToUse);
  double weight = 0.0;
  for (const int32_t type : types) {
    weight += massLookup(static_cast<int>(type));
  }
  return weight;
}

std::map<int, int>
countAtomTypes(const entities::Universe& u)
{
  PerTypeTable<int> counts;
  for (const int32_t atomType : u.atoms().types) {
    counts[static_cast<int>(atomType)] += 1;
  }
  return counts.toMap();
}

std::vector<size_t>
countAtomsInSkinDistance(const entities::Universe& u,
                         const std::vector<double>& distances,
                         const bool unwrapped)
{
  if (distances.size() <= 1) {
    return std::vector<size_t>();
  }
  const size_t nBins = distances.size() - 1;
  std::vector<size_t> result(nBins, 0);

  // Validate input distance shell boundaries.
  INVALIDARG_EXP_IFN(std::isfinite(distances[0]),
                     "Distances must all be finite.");
  INVALIDARG_EXP_IFN(distances[0] >= 0.0, "Distances must be positive.");
  for (size_t i = 1; i < distances.size(); ++i) {
    INVALIDARG_EXP_IFN(std::isfinite(distances[i]),
                       "Distances must all be finite.");
    if (distances[i] <= distances[i - 1]) {
      throw std::invalid_argument(
        "Distances must be increasing and unique, got " +
        std::to_string(distances[i]) + " and " +
        std::to_string(distances[i - 1]) + " at i = " + std::to_string(i) +
        " and i-1.");
    }
  }

  const size_t nAtoms = u.getNrOfAtoms();
  if (nAtoms == 0) {
    return result;
  }

  const entities::Box& currentBox = u.getBox();
  Eigen::VectorXd unwrappedCoords;
  if (unwrapped) {
    unwrappedCoords = u.getUnwrappedVertexCoordinates(currentBox);
  }
  const Eigen::Ref<const Eigen::VectorXd> coordinates =
    unwrapped ? Eigen::Ref<const Eigen::VectorXd>(unwrappedCoords)
              : Eigen::Ref<const Eigen::VectorXd>(u.getVertexCoordinates());

  const double maxCutoff = distances.back();
  const double listCutoff = std::max(maxCutoff, 1e-2);
  const entities::EigenNeighbourList neighbourList(
    coordinates, currentBox, listCutoff);

  std::vector<double> distSquared(distances.size());
  for (size_t i = 0; i < distances.size(); ++i) {
    distSquared[i] = distances[i] * distances[i];
  }
  const double minDistSq = distSquared.front();
  const double maxDistSq = distSquared.back();
  const double r0 = distances.front();
  const double dr = (distances.back() - r0) / static_cast<double>(nBins);
  const double invDr = (dr > 0.0) ? (1.0 / dr) : 0.0;
  bool isUniform = (nBins > 8 && dr > 0.0 && std::isfinite(invDr));
  if (isUniform) {
    const double uniformTol = 1e-12 * dr;
    for (size_t i = 1; i < nBins; ++i) {
      const double expected = r0 + static_cast<double>(i) * dr;
      if (std::abs(distances[i] - expected) > uniformTol) {
        isUniform = false;
        break;
      }
    }
  }

  utils::ParallelExceptionGuard guard;
#ifdef OPENMP_FOUND
#pragma omp parallel if (nAtoms > 64)
#endif
  {
    std::vector<size_t> localResult;
    Eigen::ArrayXi neighbours;
    bool hasScratch = false;
    guard.run([&]() {
      localResult.assign(nBins, 0);
      neighbours.setZero(32);
      hasScratch = true;
    });

#ifdef OPENMP_FOUND
#pragma omp for schedule(guided)
#endif
    for (size_t a = 0; a < nAtoms; ++a) {
      guard.run([&]() {
        if (!hasScratch) {
          return;
        }
        const Eigen::Vector3d posA =
          coordinates.segment<3>(static_cast<Eigen::Index>(3 * a));
        const size_t nFound =
          static_cast<size_t>(neighbourList.getIndicesCloseToCoordinates(
            neighbours, posA, listCutoff, true));
        for (size_t k = 0; k < nFound; ++k) {
          const size_t b =
            static_cast<size_t>(neighbours[static_cast<Eigen::Index>(k)]);
          if (b <= a) {
            continue;
          }
          Eigen::Vector3d d =
            coordinates.segment<3>(static_cast<Eigen::Index>(3 * b)) - posA;
          if (!unwrapped) {
            currentBox.handlePBC(d);
          }
          const double d2 = d.squaredNorm();
          if (d2 < minDistSq || d2 > maxDistSq) {
            continue;
          }
          if (nBins == 1) {
            localResult[0] += 2;
            continue;
          }
          size_t idx = 0;
          if (isUniform) {
            idx = static_cast<size_t>(std::clamp(
              (std::sqrt(d2) - r0) * invDr, 0.0, static_cast<double>(nBins)));
            while (idx > 0 && d2 < distSquared[idx]) {
              --idx;
            }
            while (idx < nBins && d2 >= distSquared[idx + 1]) {
              ++idx;
            }
          } else {
            idx = static_cast<size_t>(std::upper_bound(distSquared.begin() + 1,
                                                       distSquared.end(),
                                                       d2) -
                                      distSquared.begin()) -
                  1;
          }
          if (idx == nBins) {
            localResult[nBins - 1] += 2;
          } else {
            localResult[idx] += 2;
            if (idx > 0 && d2 == distSquared[idx]) {
              localResult[idx - 1] += 2;
            }
          }
        }
      });
    }

#ifdef OPENMP_FOUND
#pragma omp critical
#endif
    if (hasScratch) {
      for (size_t i = 0; i < nBins; ++i) {
        result[i] += localResult[i];
      }
    }
  }
  guard.rethrowIfException();

  return result;
}

} // namespace pylimer_tools::calc
