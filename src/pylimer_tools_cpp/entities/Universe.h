#pragma once

#include "Atom.h"
#include "Box.h"
#include "CacheMutex.h"
#include "EntityTypes.h"
#include "Molecule.h"
#include "UniverseState.h"

#include <Eigen/Core>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pylimer_tools::entities {

/**
 * @brief Simulation universe owning/sharing a copy-on-write UniverseState
 * (atoms, bonds, box, masses, angles, dihedrals, and timestep).
 */
class Universe
{
public:
  explicit Universe(double Lx = 1., double Ly = 1., double Lz = 1.);
  explicit Universe(const Box& box);
  explicit Universe(std::shared_ptr<UniverseState> state);

  ~Universe() = default;
  Universe(const Universe& src);
  Universe(Universe&& other) noexcept = default;
  Universe& operator=(const Universe& src);
  Universe& operator=(Universe&& other) noexcept = default;

  bool operator==(const Universe& other) const;

  // State accessors
  [[nodiscard]] const UniverseState& state() const noexcept
  {
    return *this->state_;
  }
  [[nodiscard]] std::shared_ptr<const UniverseState> sharedState()
    const noexcept
  {
    return this->state_;
  }
  [[nodiscard]] const AtomTable& atoms() const noexcept
  {
    return this->state_->atoms;
  }
  [[nodiscard]] const BondGraph& graph() const noexcept
  {
    return *this->state_->graph;
  }
  [[nodiscard]] std::shared_ptr<const BondGraph> sharedGraph() const noexcept
  {
    return this->state_->graph;
  }

  // Mutations
  void setBox(const Box& passedBox, bool rescaleAtomCoordinates = false);
  void setBoxLengths(double Lx,
                     double Ly,
                     double Lz,
                     bool rescaleAtomCoordinates = false);

  void addAtoms(const std::vector<AtomId>& ids,
                const std::vector<int>& types,
                const std::vector<double>& x,
                const std::vector<double>& y,
                const std::vector<double>& z,
                const std::vector<int>& nx,
                const std::vector<int>& ny,
                const std::vector<int>& nz);
  void addAtoms(
    const std::vector<AtomId>& ids,
    const std::vector<int>& types,
    const std::vector<double>& x,
    const std::vector<double>& y,
    const std::vector<double>& z,
    const std::vector<int>& nx,
    const std::vector<int>& ny,
    const std::vector<int>& nz,
    const std::unordered_map<std::string, std::vector<double>>& additionalData);
  void removeAtoms(const std::vector<AtomId>& ids);
  void replaceAtom(AtomId id, const Atom& replacement);
  /** Replace several atoms, identified by their IDs, at once */
  void replaceAtoms(const std::vector<Atom>& replacements);
  void replaceAtomType(AtomId id, int newType);
  /**
   * @brief Add a displacement to the (wrapped) coordinates of every atom.
   *
   * @param displacements Matrix with one row (dx, dy, dz) per atom, in the
   *        order of the atoms (i.e., vertices) in this universe
   */
  void displaceAtoms(const Eigen::Ref<const Eigen::MatrixX3d>& displacements);

  void addBonds(const std::vector<AtomId>& from, const std::vector<AtomId>& to);
  void addBonds(const std::vector<AtomId>& from,
                const std::vector<AtomId>& to,
                const std::vector<int>& types);
  void addBonds(size_t nNewBonds,
                const std::vector<AtomId>& from,
                const std::vector<AtomId>& to);
  void addBonds(size_t nNewBonds,
                const std::vector<AtomId>& from,
                const std::vector<AtomId>& to,
                const std::vector<int>& bondTypes,
                bool ignoreNonExistentAtoms = false,
                bool simplify = false);
  void removeBonds(const std::vector<AtomId>& atomIdsFrom,
                   const std::vector<AtomId>& atomIdsTo);
  void removeBondsOfType(int bondType);

  void addAngles(const std::vector<AtomId>& from,
                 const std::vector<AtomId>& via,
                 const std::vector<AtomId>& to,
                 const std::vector<int>& types);
  void removeAllAngles();

  void addDihedralAngles(const std::vector<AtomId>& from,
                         const std::vector<AtomId>& via1,
                         const std::vector<AtomId>& via2,
                         const std::vector<AtomId>& to,
                         const std::vector<int>& types);
  void removeAllDihedralAngles();

  void setMasses(const std::map<int, double>& atomMassPerType);
  void setMassForType(int atomType, double mass);
  void setTimestep(int64_t newTimestep);
  void setPropertyValue(VertexIdx vertexIdx,
                        std::string_view propertyName,
                        double value);
  void resampleVelocities(double mean,
                          double stdDev,
                          std::string seed = "",
                          bool is2d = false);
  void simplify();
  void clearCaches() const;

  // Core queries
  [[nodiscard]] const Box& getBox() const;
  [[nodiscard]] double getVolume() const;
  [[nodiscard]] size_t getNrOfAtoms() const;
  [[nodiscard]] size_t getNrOfBonds() const;
  [[nodiscard]] size_t getNrOfAngles() const;
  [[nodiscard]] size_t getNrOfDihedralAngles() const;
  [[nodiscard]] const std::map<int, double>& getMasses() const;
  [[nodiscard]] int64_t getTimestep() const;

  [[nodiscard]] bool containsAtom(const Atom& atom) const;
  [[nodiscard]] bool containsAtomWithId(AtomId atomId) const;
  [[nodiscard]] Atom getAtom(AtomId atomId) const;
  [[nodiscard]] Atom getAtomByVertexIdx(VertexIdx vertexIdx) const;
  [[nodiscard]] std::vector<Atom> getAtoms() const;
  [[nodiscard]] std::vector<Atom> getAtomsOfType(int atomType) const;
  [[nodiscard]] std::vector<Atom> getAtomsOfDegree(int degree) const;
  [[nodiscard]] std::vector<int> getAtomTypes() const;
  [[nodiscard]] AtomId getAtomIdByIdx(VertexIdx vertexIdx) const;
  [[nodiscard]] VertexIdx getIdxByAtomId(AtomId atomId) const;
  [[nodiscard]] std::optional<VertexIdx> tryGetIdxByAtomId(AtomId atomId) const;
  [[nodiscard]] Atom operator[](AtomId atomId) const;

  [[nodiscard]] bool vertexPropertyExists(std::string_view propertyName) const;
  template<typename T>
  [[nodiscard]] std::vector<T> getPropertyValues(
    const std::string_view propertyName) const
  {
    return this->state_->atoms.getPropertyValues<T>(propertyName);
  }
  [[nodiscard]] std::pair<std::vector<std::string>, std::vector<std::string>>
  getVertexAndEdgePropertyNames() const;

  [[nodiscard]] Eigen::Vector3d getPositionVectorForVertex(
    VertexIdx vertexIdx) const;
  [[nodiscard]] Eigen::Vector3d getUnwrappedPositionVectorForVertex(
    VertexIdx vertexIdx,
    const Box& box) const;
  [[nodiscard]] const Eigen::VectorXd& getVertexCoordinates() const;
  [[nodiscard]] Eigen::VectorXd getVertexCoordinates(
    std::span<const VertexIdx> vertices) const;
  [[nodiscard]] Eigen::VectorXd getUnwrappedVertexCoordinates(
    const Box& box) const;
  [[nodiscard]] Eigen::VectorXd getUnwrappedVertexCoordinates(
    std::span<const VertexIdx> vertices,
    const Box& box) const;
  [[nodiscard]] Eigen::VectorXd getAssumedVertexCoordinates(
    const Box& box) const;
  [[nodiscard]] Eigen::VectorXd getAssumedVertexCoordinates(
    const Box& box,
    std::span<const VertexIdx> vertices) const;

  [[nodiscard]] EdgeList getEdges() const;
  [[nodiscard]] BondList getBonds() const;
  [[nodiscard]] const AngleList& getAngles() const;
  [[nodiscard]] const DihedralList& getDihedralAngles() const;

  [[nodiscard]] size_t getVertexDegree(VertexIdx vertexIdx) const;
  [[nodiscard]] std::vector<int> getVertexDegrees() const;
  [[nodiscard]] std::vector<VertexIdx> getVertexIdxsConnectedTo(
    VertexIdx vertexIdx) const;
  [[nodiscard]] std::vector<Atom> getAtomsConnectedTo(AtomId atomId) const;
  [[nodiscard]] std::vector<Atom> getConnectedAtoms(const Atom& atom) const;
  [[nodiscard]] std::vector<EdgeIdx> getEdgeIdsFromTo(VertexIdx from,
                                                      VertexIdx to) const;
  [[nodiscard]] std::vector<EdgeIdx> getIncidentEdgeIds(
    VertexIdx vertexIdx) const;
  [[nodiscard]] std::vector<VertexIdx> getShortestPath(VertexIdx from,
                                                       VertexIdx to) const;
  [[nodiscard]] int getPathLength(VertexIdx from,
                                  VertexIdx to,
                                  int maxLength = -1) const;
  [[nodiscard]] int computeFunctionalityForVertex(VertexIdx vertexIdx) const;
  [[nodiscard]] int computeFunctionalityForAtom(AtomId atomId) const;

  /** Largest atom type that fits the angle and dihedral type hashes */
  static constexpr int MAX_HASHABLE_TYPE = 1000;
  [[nodiscard]] static constexpr bool isHashableType(const int type)
  {
    return type >= 0 && type <= MAX_HASHABLE_TYPE;
  }
  [[nodiscard]] static int hashAngleType(int typeFrom, int typeVia, int typeTo);
  [[nodiscard]] static int64_t hashDihedralAngleType(int typeFrom,
                                                     int typeVia1,
                                                     int typeVia2,
                                                     int typeTo);

  [[nodiscard]] bool validate() const;
  void writeGraphToFile(const std::string& filename) const;

  // Cache-backed decomposition forwarding methods
  [[nodiscard]] const std::vector<Molecule>& getMolecules(
    int atomTypeToOmit = -1) const;
  [[nodiscard]] std::vector<Molecule> getMolecules(
    const std::vector<int>& atomTypesToOmit) const;
  [[nodiscard]] const std::vector<Molecule>& getChainsWithCrosslinker(
    int crossLinkerType) const;

private:
  UniverseState& ensureUnique();

  std::shared_ptr<UniverseState> state_;
  mutable CacheMutex cacheMutex_{};
  mutable std::unordered_map<int, std::vector<Molecule>>
    cachedChainsWithCrosslinker_{};
  mutable std::unordered_map<int, std::vector<Molecule>> cachedMolecules_{};
};

} // namespace pylimer_tools::entities
