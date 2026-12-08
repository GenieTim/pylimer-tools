#pragma once

#include "Atom.h"
#include "Box.h"
#include "EntityTypes.h"
#include "UniverseState.h"

#include <Eigen/Core>
#include <cstddef>
#include <memory>
#include <span>
#include <string>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::entities {

/**
 * @brief Lightweight view-like handle over a subset of atoms and bonds in a
 * UniverseState, representing a polymer strand, loop, or connected component.
 */
class Molecule final
{
public:
  Molecule() = default;

  Molecule(std::shared_ptr<const UniverseState> state,
           std::vector<VertexIdx> vertices,
           std::vector<EdgeIdx> edges,
           MoleculeType type,
           bool isOrdered = false,
           bool closesLoop = false,
           int orderedForCrosslinkerType = -1);

  ~Molecule() = default;
  Molecule(const Molecule& src);
  Molecule(Molecule&& other) noexcept = default;
  Molecule& operator=(const Molecule& src);
  Molecule& operator=(Molecule&& other) noexcept = default;

  bool operator==(const Molecule& ref) const;
  bool operator!=(const Molecule& ref) const;

  void clearCaches() const;

  [[nodiscard]] int getLength() const;
  [[nodiscard]] int getNrOfAtoms() const;
  [[nodiscard]] int getNrOfBonds() const;
  [[nodiscard]] MoleculeType getType() const;
  [[nodiscard]] const Box& getBox() const;
  [[nodiscard]] const std::string& getKey() const;
  [[nodiscard]] std::vector<int> getAtomTypes() const;
  [[nodiscard]] std::vector<Atom> getAtoms() const;
  [[nodiscard]] Atom getAtomByVertexIdx(VertexIdx localIdx) const;
  [[nodiscard]] AtomId getAtomIdByIdx(VertexIdx localIdx) const;
  [[nodiscard]] VertexIdx getIdxByAtomId(AtomId atomId) const;
  [[nodiscard]] bool containsAtom(const Atom& atom) const;
  [[nodiscard]] std::vector<Atom> getAtomsOfType(int atomType) const;
  [[nodiscard]] std::vector<Atom> getAtomsOfDegree(int degree) const;
  [[nodiscard]] std::vector<VertexIdx> getVertexIdxsConnectedTo(
    VertexIdx localIdx) const;
  [[nodiscard]] std::vector<Atom> getAtomsConnectedTo(AtomId atomId) const;
  [[nodiscard]] std::vector<Atom> getConnectedAtoms(const Atom& atom) const;
  [[nodiscard]] EdgeList getEdges() const;
  [[nodiscard]] BondList getBonds() const;
  [[nodiscard]] std::vector<EdgeIdx> getIncidentEdgeIds(
    VertexIdx localIdx) const;
  [[nodiscard]] std::vector<EdgeIdx> getEdgeIdsFromTo(VertexIdx localA,
                                                      VertexIdx localB) const;
  [[nodiscard]] int getPathLength(VertexIdx localFrom,
                                  VertexIdx localTo,
                                  int maxLength = -1) const;
  [[nodiscard]] std::vector<Atom> getChainEnds(
    int crossLinkerType = 2,
    bool closePrimaryLoop = true) const;
  [[nodiscard]] std::vector<VertexIdx> getVerticesLinedUp(
    int crossLinkerType = 2,
    bool closeLoop = false) const;
  [[nodiscard]] std::vector<Atom> getAtomsLinedUp(
    int crossLinkerType = 2,
    bool assumedCoordinates = false,
    bool closeLoop = false) const;
  [[nodiscard]] Eigen::VectorXd getAssumedVertexCoordinates(
    const Box& box) const;
  [[nodiscard]] Eigen::VectorXd getAssumedVertexCoordinates(
    const Box& box,
    std::span<const VertexIdx> localVertices) const;

  [[nodiscard]] double computeTotalMass() const;
  [[nodiscard]] std::vector<double> computeBondLengths() const;
  [[nodiscard]] double computeTotalLength() const;
  [[nodiscard]] Eigen::Vector3d computeEndToEndVector() const;
  [[nodiscard]] double computeEndToEndDistance() const;
  [[nodiscard]] Eigen::Vector3d computeEndToEndVectorWithDerivedImageFlags(
    int crossLinkerType = 2) const;
  [[nodiscard]] double computeEndToEndDistanceWithDerivedImageFlags(
    int crossLinkerType = 2) const;
  [[nodiscard]] double computeRadiusOfGyration() const;
  [[nodiscard]] double computeRadiusOfGyrationWithDerivedImageFlags() const;

  [[nodiscard]] Eigen::Vector3d getOverallBondSum(int crossLinkerType = 2,
                                                  bool closeLoop = true) const;
  [[nodiscard]] Eigen::Vector3d getOverallBondSumFromTo(
    AtomId atomIdFrom,
    AtomId atomIdTo,
    int crossLinkerType = 2,
    bool requireOrder = true) const;
  [[nodiscard]] size_t getNrOfBondsFromTo(AtomId atomIdFrom,
                                          AtomId atomIdTo,
                                          int crossLinkerType = 2,
                                          bool requireOrder = true) const;

  [[nodiscard]] Atom operator[](const size_t index) const
  {
    return this->getAtomByVertexIdx(static_cast<VertexIdx>(index));
  }

  [[nodiscard]] const std::shared_ptr<const UniverseState>& sharedState()
    const noexcept
  {
    return this->state_;
  }
  [[nodiscard]] const std::vector<VertexIdx>& globalVertices() const noexcept
  {
    return this->vertices_;
  }
  [[nodiscard]] const std::vector<EdgeIdx>& globalEdges() const noexcept
  {
    return this->edges_;
  }

private:
  struct LocalCsr
  {
    std::vector<uint32_t> offsets{};
    std::vector<VertexIdx> neighbors{};

    [[nodiscard]] std::span<const VertexIdx> neighborsOf(
      const VertexIdx v) const noexcept
    {
      const uint32_t start = this->offsets[v];
      const uint32_t end = this->offsets[static_cast<size_t>(v) + 1];
      return std::span<const VertexIdx>(this->neighbors.data() + start,
                                        end - start);
    }
  };

  [[nodiscard]] LocalCsr buildLocalCsr(bool includeSelfLoops) const;
  [[nodiscard]] const UniverseState& requireState() const;
  [[nodiscard]] VertexIdx mapGlobalToLocal(VertexIdx globalV) const;
  void validateLocalIndex(VertexIdx localIdx) const;

  std::shared_ptr<const UniverseState> state_{};
  std::vector<VertexIdx> vertices_{};
  std::vector<EdgeIdx> edges_{};
  MoleculeType type_ = MoleculeType::UNDEFINED;
  bool isOrdered_ = false;
  bool closesLoop_ = false;
  int orderedForCrosslinkerType_ = -1;
  mutable std::string key_{};
  mutable bool keyInitialized_ = false;
  mutable std::unique_ptr<std::unordered_map<VertexIdx, VertexIdx>>
    globalToLocal_{};
};

} // namespace pylimer_tools::entities
