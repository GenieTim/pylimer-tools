#include "Universe.h"

#include "../topo/Decomposition.h"
#include "../utils/BoolUtils.h"
#include "../utils/utilityMacros.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <random>
#include <stdexcept>
#include <tuple>
#include <unordered_set>

namespace pylimer_tools::entities {

namespace {

  bool isStandardAtomProperty(const std::string& key)
  {
    return key == "id" || key == "type" || key == "x" || key == "y" ||
           key == "z" || key == "nx" || key == "ny" || key == "nz";
  }

  std::vector<std::tuple<AtomId, AtomId, int32_t>> getSortedBondTuples(
    const UniverseState& st)
  {
    const BondGraph& g = *st.graph;
    const AtomTable& a = st.atoms;
    const size_t nE = g.nrOfEdges();
    const bool hasTypes = g.hasEdgeTypes();
    std::vector<std::tuple<AtomId, AtomId, int32_t>> sortedBonds;
    sortedBonds.reserve(nE);
    for (size_t e = 0; e < nE; ++e) {
      const AtomId idFrom = a.ids[g.edgeFrom[e]];
      const AtomId idTo = a.ids[g.edgeTo[e]];
      const int32_t bondType = hasTypes ? g.edgeTypes[e] : -1;
      sortedBonds.emplace_back(
        std::min(idFrom, idTo), std::max(idFrom, idTo), bondType);
    }
    std::sort(sortedBonds.begin(), sortedBonds.end());
    return sortedBonds;
  }

} // namespace

Universe::Universe(const double Lx, const double Ly, const double Lz)
  : Universe(Box(Lx, Ly, Lz))
{
}

Universe::Universe(const Box& box)
  : state_(std::make_shared<UniverseState>())
{
  this->state_->box = box;
}

Universe::Universe(std::shared_ptr<UniverseState> state)
  : state_(std::move(state))
{
  if (this->state_ == nullptr) {
    throw std::invalid_argument(
      "Universe cannot be constructed with a null UniverseState.");
  }
}

Universe::Universe(const Universe& src)
  : state_(src.state_)
{
}

Universe&
Universe::operator=(const Universe& src)
{
  if (this != &src) {
    this->clearCaches();
    this->state_ = src.state_;
  }
  return *this;
}

Universe&
Universe::operator=(Universe&& other) noexcept
{
  if (this != &other) {
    this->clearCaches();
    other.clearCaches();
    this->state_ = std::move(other.state_);
  }
  return *this;
}

UniverseState&
Universe::ensureUnique()
{
  this->clearCaches();
  if (this->state_.use_count() > 1) {
    this->state_ = std::make_shared<UniverseState>(*this->state_);
  }
  return *this->state_;
}

void
Universe::clearCaches() const
{
  this->cachedChainsWithCrosslinker_.clear();
  this->cachedMolecules_.clear();
}

bool
Universe::operator==(const Universe& other) const
{
  if (this->state_ == other.state_) {
    return true;
  }
  if (this->state_ == nullptr || other.state_ == nullptr) {
    return false;
  }

  const UniverseState& lhs = *this->state_;
  const UniverseState& rhs = *other.state_;

  if (lhs.timestep != rhs.timestep || lhs.box != rhs.box ||
      lhs.massPerType != rhs.massPerType || lhs.angles != rhs.angles ||
      lhs.dihedrals != rhs.dihedrals) {
    return false;
  }

  const AtomTable& la = lhs.atoms;
  const AtomTable& ra = rhs.atoms;
  if (la.size() != ra.size() || la.coords.size() != ra.coords.size() ||
      la.extraProps.size() != ra.extraProps.size()) {
    return false;
  }

  if (la.ids == ra.ids) {
    if (la.types != ra.types || la.nx != ra.nx || la.ny != ra.ny ||
        la.nz != ra.nz) {
      return false;
    }
    for (Eigen::Index i = 0; i < la.coords.size(); ++i) {
      if (!APPROX_EQUAL(la.coords[i], ra.coords[i], 1e-12)) {
        return false;
      }
    }
    for (const std::pair<const std::string, std::vector<double>>& entry :
         la.extraProps) {
      const StringUnorderedMap<std::vector<double>>::const_iterator it =
        ra.extraProps.find(entry.first);
      if (it == ra.extraProps.end() ||
          it->second.size() != entry.second.size()) {
        return false;
      }
      const std::vector<double>& lCol = entry.second;
      const std::vector<double>& rCol = it->second;
      for (size_t i = 0; i < lCol.size(); ++i) {
        if (std::isnan(lCol[i]) && std::isnan(rCol[i])) {
          continue;
        }
        if (!APPROX_EQUAL(lCol[i], rCol[i], 1e-12)) {
          return false;
        }
      }
    }
  } else {
    std::vector<
      std::pair<const std::vector<double>*, const std::vector<double>*>>
      propCols;
    propCols.reserve(la.extraProps.size());
    for (const std::pair<const std::string, std::vector<double>>& entry :
         la.extraProps) {
      const StringUnorderedMap<std::vector<double>>::const_iterator it =
        ra.extraProps.find(entry.first);
      if (it == ra.extraProps.end() ||
          it->second.size() != entry.second.size()) {
        return false;
      }
      propCols.emplace_back(&entry.second, &it->second);
    }

    for (size_t i = 0; i < la.size(); ++i) {
      const std::optional<VertexIdx> rOpt = ra.tryFindVertex(la.ids[i]);
      if (!rOpt.has_value()) {
        return false;
      }
      const size_t rIdx = static_cast<size_t>(*rOpt);
      if (la.types[i] != ra.types[rIdx] || la.nx[i] != ra.nx[rIdx] ||
          la.ny[i] != ra.ny[rIdx] || la.nz[i] != ra.nz[rIdx]) {
        return false;
      }
      const Eigen::Index lBase = static_cast<Eigen::Index>(i) * 3;
      const Eigen::Index rBase = static_cast<Eigen::Index>(rIdx) * 3;
      if (!APPROX_EQUAL(la.coords[lBase], ra.coords[rBase], 1e-12) ||
          !APPROX_EQUAL(la.coords[lBase + 1], ra.coords[rBase + 1], 1e-12) ||
          !APPROX_EQUAL(la.coords[lBase + 2], ra.coords[rBase + 2], 1e-12)) {
        return false;
      }
      for (const std::pair<const std::vector<double>*,
                           const std::vector<double>*>& colPair : propCols) {
        const double lv = (*colPair.first)[i];
        const double rv = (*colPair.second)[rIdx];
        if (std::isnan(lv) && std::isnan(rv)) {
          continue;
        }
        if (!APPROX_EQUAL(lv, rv, 1e-12)) {
          return false;
        }
      }
    }
  }

  if (lhs.graph->nrOfEdges() != rhs.graph->nrOfEdges()) {
    return false;
  }
  if (lhs.graph->nrOfEdges() > 0 &&
      getSortedBondTuples(lhs) != getSortedBondTuples(rhs)) {
    return false;
  }

  return true;
}

void
Universe::setBox(const Box& passedBox, const bool rescaleAtomCoordinates)
{
  UniverseState& state = this->ensureUnique();
  if (rescaleAtomCoordinates && state.atoms.size() > 0) {
    state.box.adjustPositionsTo(state.atoms.coords, passedBox);
  }
  state.box = passedBox;
}

void
Universe::setBoxLengths(const double Lx,
                        const double Ly,
                        const double Lz,
                        const bool rescaleAtomCoordinates)
{
  this->setBox(Box(Lx, Ly, Lz), rescaleAtomCoordinates);
}

void
Universe::addAtoms(const std::vector<AtomId>& ids,
                   const std::vector<int>& types,
                   const std::vector<double>& x,
                   const std::vector<double>& y,
                   const std::vector<double>& z,
                   const std::vector<int>& nx,
                   const std::vector<int>& ny,
                   const std::vector<int>& nz)
{
  const std::unordered_map<std::string, std::vector<double>> additionalData;
  this->addAtoms(ids, types, x, y, z, nx, ny, nz, additionalData);
}

void
Universe::addAtoms(
  const std::vector<AtomId>& ids,
  const std::vector<int>& types,
  const std::vector<double>& x,
  const std::vector<double>& y,
  const std::vector<double>& z,
  const std::vector<int>& nx,
  const std::vector<int>& ny,
  const std::vector<int>& nz,
  const std::unordered_map<std::string, std::vector<double>>& additionalData)
{
  const size_t nNewAtoms = ids.size();
  INVALIDARG_EXP_IFN(all_equal(types.size(),
                               ids.size(),
                               x.size(),
                               nx.size(),
                               y.size(),
                               ny.size(),
                               z.size(),
                               nz.size()),
                     "All atom inputs must have the same size.");

  for (const std::pair<const std::string, std::vector<double>>& entry :
       additionalData) {
    INVALIDARG_EXP_IFN(nNewAtoms == entry.second.size(),
                       "Key " + entry.first +
                         " in additional atom data has not the same length "
                         "as the other atom properties.");
  }

  for (const AtomId newId : ids) {
    if (this->state_->atoms.containsId(newId)) {
      throw std::invalid_argument("Atom ids must be unique; at least " +
                                  std::to_string(newId) + " is found twice.");
    }
  }
  if (nNewAtoms > 1) {
    if (nNewAtoms <= 16) {
      for (size_t i = 0; i < nNewAtoms; ++i) {
        for (size_t j = i + 1; j < nNewAtoms; ++j) {
          if (ids[i] == ids[j]) {
            throw std::invalid_argument("Atom ids must be unique; at least " +
                                        std::to_string(ids[i]) +
                                        " is found twice.");
          }
        }
      }
    } else {
      std::unordered_set<AtomId> seenIds;
      seenIds.reserve(nNewAtoms);
      for (const AtomId newId : ids) {
        if (!seenIds.emplace(newId).second) {
          throw std::invalid_argument("Atom ids must be unique; at least " +
                                      std::to_string(newId) +
                                      " is found twice.");
        }
      }
    }
  }

  if (nNewAtoms == 0) {
    return;
  }

  UniverseState& state = this->ensureUnique();
  AtomTable& atoms = state.atoms;
  const size_t oldN = atoms.size();
  const size_t newN = oldN + nNewAtoms;

  atoms.ids.reserve(newN);
  atoms.types.reserve(newN);
  atoms.nx.reserve(newN);
  atoms.ny.reserve(newN);
  atoms.nz.reserve(newN);

  atoms.ids.insert(atoms.ids.end(), ids.begin(), ids.end());
  for (size_t i = 0; i < nNewAtoms; ++i) {
    atoms.types.push_back(static_cast<int32_t>(types[i]));
    atoms.nx.push_back(static_cast<int32_t>(nx[i]));
    atoms.ny.push_back(static_cast<int32_t>(ny[i]));
    atoms.nz.push_back(static_cast<int32_t>(nz[i]));
  }

  atoms.coords.conservativeResize(static_cast<Eigen::Index>(newN * 3));
  for (size_t i = 0; i < nNewAtoms; ++i) {
    const Eigen::Index base = static_cast<Eigen::Index>(oldN + i) * 3;
    atoms.coords[base] = x[i];
    atoms.coords[base + 1] = y[i];
    atoms.coords[base + 2] = z[i];
  }

  const double kNaN = std::numeric_limits<double>::quiet_NaN();
  for (std::pair<const std::string, std::vector<double>>& entry :
       atoms.extraProps) {
    const std::unordered_map<std::string, std::vector<double>>::const_iterator
      addIt = additionalData.find(entry.first);
    if (addIt != additionalData.end()) {
      entry.second.insert(
        entry.second.end(), addIt->second.begin(), addIt->second.end());
    } else {
      entry.second.resize(newN, kNaN);
    }
  }

  for (const std::pair<const std::string, std::vector<double>>& entry :
       additionalData) {
    if (isStandardAtomProperty(entry.first) ||
        atoms.extraProps.contains(entry.first)) {
      continue;
    }
    std::vector<double> col(newN, kNaN);
    std::copy(entry.second.begin(),
              entry.second.end(),
              col.begin() + static_cast<std::ptrdiff_t>(oldN));
    atoms.extraProps.emplace(entry.first, std::move(col));
  }

  atoms.rebuildIdIndex();
  BondGraph& graph = state.ensureUniqueGraph();
  graph.nrOfVertices = atoms.size();
  graph.invalidateCsr();
}

void
Universe::removeAtoms(const std::vector<AtomId>& ids)
{
  if (ids.empty()) {
    return;
  }

  const size_t oldN = this->state_->atoms.size();
  std::vector<uint8_t> removeMask(oldN, 0);
  for (const AtomId id : ids) {
    const VertexIdx v = this->state_->atoms.findVertex(id);
    removeMask[v] = 1;
  }

  UniverseState& state = this->ensureUnique();
  AtomTable& atoms = state.atoms;
  BondGraph& graph = state.ensureUniqueGraph();

  std::vector<VertexIdx> oldToNew(oldN, kInvalidVertexIdx);
  size_t writeV = 0;
  for (size_t oldV = 0; oldV < oldN; ++oldV) {
    if (removeMask[oldV] != 0) {
      continue;
    }
    oldToNew[oldV] = static_cast<VertexIdx>(writeV);
    if (writeV != oldV) {
      atoms.ids[writeV] = atoms.ids[oldV];
      atoms.types[writeV] = atoms.types[oldV];
      atoms.nx[writeV] = atoms.nx[oldV];
      atoms.ny[writeV] = atoms.ny[oldV];
      atoms.nz[writeV] = atoms.nz[oldV];
      const Eigen::Index srcBase = static_cast<Eigen::Index>(oldV) * 3;
      const Eigen::Index dstBase = static_cast<Eigen::Index>(writeV) * 3;
      atoms.coords[dstBase] = atoms.coords[srcBase];
      atoms.coords[dstBase + 1] = atoms.coords[srcBase + 1];
      atoms.coords[dstBase + 2] = atoms.coords[srcBase + 2];
    }
    ++writeV;
  }
  atoms.ids.resize(writeV);
  atoms.types.resize(writeV);
  atoms.nx.resize(writeV);
  atoms.ny.resize(writeV);
  atoms.nz.resize(writeV);
  atoms.coords.conservativeResize(static_cast<Eigen::Index>(writeV * 3));

  for (std::pair<const std::string, std::vector<double>>& entry :
       atoms.extraProps) {
    std::vector<double>& col = entry.second;
    size_t writeProp = 0;
    for (size_t oldV = 0; oldV < oldN; ++oldV) {
      if (removeMask[oldV] == 0) {
        col[writeProp++] = col[oldV];
      }
    }
    col.resize(writeProp);
  }

  const size_t oldE = graph.nrOfEdges();
  const bool hasEdgeTypes = graph.hasEdgeTypes();
  for (std::pair<const std::string, std::vector<double>>& entry :
       graph.extraEdgeProps) {
    std::vector<double>& col = entry.second;
    size_t writeProp = 0;
    for (size_t oldEIdx = 0; oldEIdx < oldE; ++oldEIdx) {
      if (removeMask[graph.edgeFrom[oldEIdx]] == 0 &&
          removeMask[graph.edgeTo[oldEIdx]] == 0) {
        col[writeProp++] = col[oldEIdx];
      }
    }
    col.resize(writeProp);
  }

  size_t writeE = 0;
  for (size_t oldEIdx = 0; oldEIdx < oldE; ++oldEIdx) {
    const VertexIdx u = graph.edgeFrom[oldEIdx];
    const VertexIdx v = graph.edgeTo[oldEIdx];
    if (removeMask[u] != 0 || removeMask[v] != 0) {
      continue;
    }
    graph.edgeFrom[writeE] = oldToNew[u];
    graph.edgeTo[writeE] = oldToNew[v];
    if (hasEdgeTypes) {
      graph.edgeTypes[writeE] = graph.edgeTypes[oldEIdx];
    }
    ++writeE;
  }
  graph.edgeFrom.resize(writeE);
  graph.edgeTo.resize(writeE);
  if (hasEdgeTypes) {
    graph.edgeTypes.resize(writeE);
  }

  if (!state.angles.empty() || !state.dihedrals.empty()) {
    const std::unordered_set<AtomId> removedIds(ids.begin(), ids.end());

    if (!state.angles.empty()) {
      AngleList& angles = state.angles;
      const size_t oldAngles = angles.size();
      size_t writeAngle = 0;
      for (size_t i = 0; i < oldAngles; ++i) {
        if (removedIds.contains(angles.from[i]) ||
            removedIds.contains(angles.via[i]) ||
            removedIds.contains(angles.to[i])) {
          continue;
        }
        if (writeAngle != i) {
          angles.from[writeAngle] = angles.from[i];
          angles.via[writeAngle] = angles.via[i];
          angles.to[writeAngle] = angles.to[i];
          angles.type[writeAngle] = angles.type[i];
        }
        ++writeAngle;
      }
      angles.from.resize(writeAngle);
      angles.via.resize(writeAngle);
      angles.to.resize(writeAngle);
      angles.type.resize(writeAngle);
    }

    if (!state.dihedrals.empty()) {
      DihedralList& dihedrals = state.dihedrals;
      const size_t oldDihedrals = dihedrals.size();
      size_t writeDihedral = 0;
      for (size_t i = 0; i < oldDihedrals; ++i) {
        if (removedIds.contains(dihedrals.from[i]) ||
            removedIds.contains(dihedrals.via1[i]) ||
            removedIds.contains(dihedrals.via2[i]) ||
            removedIds.contains(dihedrals.to[i])) {
          continue;
        }
        if (writeDihedral != i) {
          dihedrals.from[writeDihedral] = dihedrals.from[i];
          dihedrals.via1[writeDihedral] = dihedrals.via1[i];
          dihedrals.via2[writeDihedral] = dihedrals.via2[i];
          dihedrals.to[writeDihedral] = dihedrals.to[i];
          dihedrals.type[writeDihedral] = dihedrals.type[i];
        }
        ++writeDihedral;
      }
      dihedrals.from.resize(writeDihedral);
      dihedrals.via1.resize(writeDihedral);
      dihedrals.via2.resize(writeDihedral);
      dihedrals.to.resize(writeDihedral);
      dihedrals.type.resize(writeDihedral);
    }
  }

  atoms.rebuildIdIndex();
  graph.nrOfVertices = atoms.size();
  graph.invalidateCsr();
}

namespace {
  void overwriteAtom(AtomTable& atoms,
                     const VertexIdx vertexIdx,
                     const Atom& replacement)
  {
    const Eigen::Index base = static_cast<Eigen::Index>(vertexIdx) * 3;
    atoms.coords[base] = replacement.getX();
    atoms.coords[base + 1] = replacement.getY();
    atoms.coords[base + 2] = replacement.getZ();
    atoms.nx[vertexIdx] = static_cast<int32_t>(replacement.getNX());
    atoms.ny[vertexIdx] = static_cast<int32_t>(replacement.getNY());
    atoms.nz[vertexIdx] = static_cast<int32_t>(replacement.getNZ());
    atoms.types[vertexIdx] = static_cast<int32_t>(replacement.getType());
    for (const std::pair<const std::string, double>& entry :
         replacement.getExtraData()) {
      atoms.setPropertyValue(vertexIdx, entry.first, entry.second);
    }
  }
} // namespace

void
Universe::replaceAtom(const AtomId id, const Atom& replacement)
{
  if (replacement.getId() != id) {
    throw std::invalid_argument("The replacement atom's id must be the same "
                                "as the one of the atom to be replaced.");
  }
  const VertexIdx vertexIdx = this->state_->atoms.findVertex(id);
  overwriteAtom(this->ensureUnique().atoms, vertexIdx, replacement);
}

void
Universe::replaceAtoms(const std::vector<Atom>& replacements)
{
  std::vector<VertexIdx> vertexIndices;
  vertexIndices.reserve(replacements.size());
  for (const Atom& replacement : replacements) {
    vertexIndices.push_back(
      this->state_->atoms.findVertex(replacement.getId()));
  }
  AtomTable& atoms = this->ensureUnique().atoms;
  for (size_t i = 0; i < replacements.size(); ++i) {
    overwriteAtom(atoms, vertexIndices[i], replacements[i]);
  }
}

void
Universe::displaceAtoms(const Eigen::Ref<const Eigen::MatrixX3d>& displacements)
{
  INVALIDARG_EXP_IFN(static_cast<size_t>(displacements.rows()) ==
                       this->getNrOfAtoms(),
                     "Expected one displacement per atom (" +
                       std::to_string(this->getNrOfAtoms()) + "), got " +
                       std::to_string(displacements.rows()) + ".");
  UniverseState& state = this->ensureUnique();
  Eigen::VectorXd& coords = state.atoms.coords;
  const Eigen::Index nAtoms = displacements.rows();
  for (Eigen::Index i = 0; i < nAtoms; ++i) {
    coords[3 * i] += displacements(i, 0);
    coords[3 * i + 1] += displacements(i, 1);
    coords[3 * i + 2] += displacements(i, 2);
  }
}

void
Universe::replaceAtomType(const AtomId id, const int newType)
{
  const VertexIdx vertexIdx = this->state_->atoms.findVertex(id);
  UniverseState& state = this->ensureUnique();
  state.atoms.types[vertexIdx] = static_cast<int32_t>(newType);
}

void
Universe::addBonds(const std::vector<AtomId>& from,
                   const std::vector<AtomId>& to)
{
  this->addBonds(from.size(), from, to);
}

void
Universe::addBonds(const std::vector<AtomId>& from,
                   const std::vector<AtomId>& to,
                   const std::vector<int>& types)
{
  this->addBonds(from.size(), from, to, types);
}

void
Universe::addBonds(const size_t nNewBonds,
                   const std::vector<AtomId>& from,
                   const std::vector<AtomId>& to)
{
  this->addBonds(nNewBonds, from, to, std::vector<int>());
}

void
Universe::addBonds(const size_t nNewBonds,
                   const std::vector<AtomId>& from,
                   const std::vector<AtomId>& to,
                   const std::vector<int>& bondTypes,
                   const bool ignoreNonExistentAtoms,
                   const bool simplify)
{
  INVALIDARG_EXP_IFN(from.size() == to.size() && from.size() == nNewBonds &&
                       (bondTypes.size() == nNewBonds || bondTypes.empty()),
                     "All bond inputs must have the same size. Got " +
                       std::to_string(from.size()) + " atoms from, " +
                       std::to_string(to.size()) + " to, and " +
                       std::to_string(bondTypes.size()) + " types, alleged " +
                       std::to_string(nNewBonds) + ".");

  const bool hasExplicitBondTypes = (bondTypes.size() == nNewBonds);
  std::vector<VertexIdx> newFrom;
  std::vector<VertexIdx> newTo;
  std::vector<int32_t> addedBondTypes;
  newFrom.reserve(nNewBonds);
  newTo.reserve(nNewBonds);
  if (hasExplicitBondTypes) {
    addedBondTypes.reserve(nNewBonds);
  }

  for (size_t i = 0; i < nNewBonds; ++i) {
    const std::optional<VertexIdx> idxFrom =
      this->state_->atoms.tryFindVertex(from[i]);
    const std::optional<VertexIdx> idxTo =
      idxFrom.has_value() ? this->state_->atoms.tryFindVertex(to[i])
                          : std::nullopt;
    if (!idxFrom.has_value() || !idxTo.has_value()) {
      if (!ignoreNonExistentAtoms) {
        throw std::invalid_argument(
          "Bond with atom with id " + std::to_string(to[i]) + " and " +
          std::to_string(from[i]) + " impossible as atom is not added yet.");
      }
      continue;
    }
    newFrom.push_back(*idxFrom);
    newTo.push_back(*idxTo);
    if (hasExplicitBondTypes) {
      addedBondTypes.push_back(static_cast<int32_t>(bondTypes[i]));
    }
  }

  if (newFrom.empty()) {
    return;
  }

  UniverseState& state = this->ensureUnique();
  BondGraph& graph = state.ensureUniqueGraph();
  const size_t oldE = graph.nrOfEdges();
  graph.edgeFrom.insert(graph.edgeFrom.end(), newFrom.begin(), newFrom.end());
  graph.edgeTo.insert(graph.edgeTo.end(), newTo.begin(), newTo.end());
  const size_t newE = graph.nrOfEdges();

  if (hasExplicitBondTypes) {
    if (!graph.hasEdgeTypes() && oldE > 0) {
      graph.edgeTypes.assign(oldE, -1);
    }
    graph.edgeTypes.insert(
      graph.edgeTypes.end(), addedBondTypes.begin(), addedBondTypes.end());
  } else if (graph.hasEdgeTypes()) {
    graph.edgeTypes.resize(newE, -1);
  }

  for (std::pair<const std::string, std::vector<double>>& entry :
       graph.extraEdgeProps) {
    entry.second.resize(newE, std::numeric_limits<double>::quiet_NaN());
  }

  graph.invalidateCsr();

  if (simplify) {
    this->simplify();
  }
}

void
Universe::removeBonds(const std::vector<AtomId>& atomIdsFrom,
                      const std::vector<AtomId>& atomIdsTo)
{
  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Vertex ids from and to must have the same length.");
  if (atomIdsFrom.empty()) {
    return;
  }

  std::vector<std::pair<VertexIdx, VertexIdx>> pairsToRemove;
  pairsToRemove.reserve(atomIdsFrom.size());
  for (size_t i = 0; i < atomIdsFrom.size(); ++i) {
    pairsToRemove.emplace_back(this->state_->atoms.findVertex(atomIdsFrom[i]),
                               this->state_->atoms.findVertex(atomIdsTo[i]));
  }

  UniverseState& state = this->ensureUnique();
  BondGraph& graph = state.ensureUniqueGraph();
  const size_t oldE = graph.nrOfEdges();
  if (oldE == 0) {
    return;
  }

  std::vector<uint8_t> removeMask(oldE, 0);
  bool anyRemoved = false;
  for (const std::pair<VertexIdx, VertexIdx>& pair : pairsToRemove) {
    const std::vector<EdgeIdx> edgeIds =
      graph.getEdgeIdsFromTo(pair.first, pair.second);
    for (const EdgeIdx edgeId : edgeIds) {
      removeMask[edgeId] = 1;
      anyRemoved = true;
    }
  }

  if (!anyRemoved) {
    return;
  }

  const bool hasEdgeTypes = graph.hasEdgeTypes();
  for (std::pair<const std::string, std::vector<double>>& entry :
       graph.extraEdgeProps) {
    std::vector<double>& col = entry.second;
    size_t writeProp = 0;
    for (size_t e = 0; e < oldE; ++e) {
      if (removeMask[e] == 0) {
        col[writeProp++] = col[e];
      }
    }
    col.resize(writeProp);
  }

  size_t writeE = 0;
  for (size_t e = 0; e < oldE; ++e) {
    if (removeMask[e] == 0) {
      graph.edgeFrom[writeE] = graph.edgeFrom[e];
      graph.edgeTo[writeE] = graph.edgeTo[e];
      if (hasEdgeTypes) {
        graph.edgeTypes[writeE] = graph.edgeTypes[e];
      }
      ++writeE;
    }
  }
  graph.edgeFrom.resize(writeE);
  graph.edgeTo.resize(writeE);
  if (hasEdgeTypes) {
    graph.edgeTypes.resize(writeE);
  }
  graph.invalidateCsr();
}

void
Universe::removeBondsOfType(const int bondType)
{
  RUNTIME_EXP_IFN(this->state_->graph->hasEdgeTypes(),
                  "The graph does not have any bond types associated.");

  UniverseState& state = this->ensureUnique();
  BondGraph& graph = state.ensureUniqueGraph();
  const size_t oldE = graph.nrOfEdges();
  std::vector<uint8_t> removeMask(oldE, 0);
  bool anyRemoved = false;
  for (size_t e = 0; e < oldE; ++e) {
    if (graph.edgeTypes[e] == bondType) {
      removeMask[e] = 1;
      anyRemoved = true;
    }
  }
  if (!anyRemoved) {
    return;
  }

  for (std::pair<const std::string, std::vector<double>>& entry :
       graph.extraEdgeProps) {
    std::vector<double>& col = entry.second;
    size_t writeProp = 0;
    for (size_t e = 0; e < oldE; ++e) {
      if (removeMask[e] == 0) {
        col[writeProp++] = col[e];
      }
    }
    col.resize(writeProp);
  }

  size_t writeE = 0;
  for (size_t e = 0; e < oldE; ++e) {
    if (removeMask[e] == 0) {
      graph.edgeFrom[writeE] = graph.edgeFrom[e];
      graph.edgeTo[writeE] = graph.edgeTo[e];
      graph.edgeTypes[writeE] = graph.edgeTypes[e];
      ++writeE;
    }
  }
  graph.edgeFrom.resize(writeE);
  graph.edgeTo.resize(writeE);
  graph.edgeTypes.resize(writeE);
  graph.invalidateCsr();
}

void
Universe::addAngles(const std::vector<AtomId>& from,
                    const std::vector<AtomId>& via,
                    const std::vector<AtomId>& to,
                    const std::vector<int>& types)
{
  if (!all_equal(from.size(), to.size(), via.size(), types.size())) {
    throw std::invalid_argument("All angle inputs must have the same size.");
  }

  UniverseState& state = this->ensureUnique();
  AngleList& angles = state.angles;
  angles.from.insert(angles.from.end(), from.begin(), from.end());
  angles.via.insert(angles.via.end(), via.begin(), via.end());
  angles.to.insert(angles.to.end(), to.begin(), to.end());
  angles.type.reserve(angles.type.size() + types.size());
  for (const int t : types) {
    angles.type.push_back(static_cast<int32_t>(t));
  }
}

void
Universe::removeAllAngles()
{
  UniverseState& state = this->ensureUnique();
  state.angles.clear();
}

void
Universe::addDihedralAngles(const std::vector<AtomId>& from,
                            const std::vector<AtomId>& via1,
                            const std::vector<AtomId>& via2,
                            const std::vector<AtomId>& to,
                            const std::vector<int>& types)
{
  INVALIDARG_EXP_IFN(
    all_equal(from.size(), to.size(), via1.size(), via2.size(), types.size()),
    "All dihedral angle inputs must have the same size.");

  UniverseState& state = this->ensureUnique();
  DihedralList& dihedrals = state.dihedrals;
  dihedrals.from.insert(dihedrals.from.end(), from.begin(), from.end());
  dihedrals.via1.insert(dihedrals.via1.end(), via1.begin(), via1.end());
  dihedrals.via2.insert(dihedrals.via2.end(), via2.begin(), via2.end());
  dihedrals.to.insert(dihedrals.to.end(), to.begin(), to.end());
  dihedrals.type.reserve(dihedrals.type.size() + types.size());
  for (const int t : types) {
    dihedrals.type.push_back(static_cast<int64_t>(t));
  }
}

void
Universe::removeAllDihedralAngles()
{
  UniverseState& state = this->ensureUnique();
  state.dihedrals.clear();
}

void
Universe::setMasses(const std::map<int, double>& atomMassPerType)
{
  UniverseState& state = this->ensureUnique();
  state.massPerType = atomMassPerType;
}

void
Universe::setMassForType(const int atomType, const double mass)
{
  UniverseState& state = this->ensureUnique();
  state.massPerType[atomType] = mass;
}

void
Universe::setTimestep(const int64_t newTimestep)
{
  UniverseState& state = this->ensureUnique();
  state.timestep = newTimestep;
}

void
Universe::setPropertyValue(const VertexIdx vertexIdx,
                           const std::string_view propertyName,
                           const double value)
{
  if (static_cast<size_t>(vertexIdx) >= this->state_->atoms.size()) {
    throw std::out_of_range("Index " + std::to_string(vertexIdx) +
                            " is out of bounds");
  }
  UniverseState& state = this->ensureUnique();
  state.atoms.setPropertyValue(vertexIdx, propertyName, value);
}

void
Universe::resampleVelocities(const double mean,
                             const double stdDev,
                             std::string seed,
                             const bool is2d)
{
  std::mt19937 e2;
  if (seed.empty()) {
    std::random_device rd;
    e2 = std::mt19937(rd());
  } else {
    std::seed_seq seed2(seed.begin(), seed.end());
    e2 = std::mt19937(seed2);
  }
  std::normal_distribution<double> dist(mean, stdDev);

  UniverseState& state = this->ensureUnique();
  const size_t n = state.atoms.size();
  std::vector<double>& vx = state.atoms.extraProps["vx"];
  vx.resize(n);
  std::vector<double>& vy = state.atoms.extraProps["vy"];
  vy.resize(n);
  std::vector<double>* vz = is2d ? nullptr : &state.atoms.extraProps["vz"];
  if (vz != nullptr) {
    vz->resize(n);
  }
  for (size_t i = 0; i < n; ++i) {
    vx[i] = dist(e2);
    vy[i] = dist(e2);
    if (vz != nullptr) {
      (*vz)[i] = dist(e2);
    }
  }
}

void
Universe::simplify()
{
  UniverseState& state = this->ensureUnique();
  BondGraph& graph = state.ensureUniqueGraph();
  const size_t nE = graph.nrOfEdges();
  if (nE == 0) {
    return;
  }

  const bool hasTypes = graph.hasEdgeTypes();
  std::vector<VertexIdx> newFrom;
  std::vector<VertexIdx> newTo;
  std::vector<size_t> counts;
  std::vector<double> typeSums;
  newFrom.reserve(nE);
  newTo.reserve(nE);
  counts.reserve(nE);
  if (hasTypes) {
    typeSums.reserve(nE);
  }

  StringUnorderedMap<std::vector<double>> newExtra;
  for (const std::pair<const std::string, std::vector<double>>& entry :
       graph.extraEdgeProps) {
    newExtra[entry.first].reserve(nE);
  }

  std::unordered_map<uint64_t, size_t> pairToNewIdx;
  pairToNewIdx.reserve(nE);

  for (size_t e = 0; e < nE; ++e) {
    const VertexIdx u = graph.edgeFrom[e];
    const VertexIdx v = graph.edgeTo[e];
    if (u == v) {
      continue;
    }
    const VertexIdx lo = std::min(u, v);
    const VertexIdx hi = std::max(u, v);
    const uint64_t key =
      (static_cast<uint64_t>(lo) << 32) | static_cast<uint64_t>(hi);
    const std::pair<std::unordered_map<uint64_t, size_t>::iterator, bool>
      inserted = pairToNewIdx.emplace(key, newFrom.size());
    if (inserted.second) {
      newFrom.push_back(lo);
      newTo.push_back(hi);
      counts.push_back(1);
      if (hasTypes) {
        typeSums.push_back(static_cast<double>(graph.edgeTypes[e]));
      }
      for (const std::pair<const std::string, std::vector<double>>& entry :
           graph.extraEdgeProps) {
        newExtra[entry.first].push_back(entry.second[e]);
      }
    } else {
      const size_t idx = inserted.first->second;
      ++counts[idx];
      if (hasTypes) {
        typeSums[idx] += static_cast<double>(graph.edgeTypes[e]);
      }
      for (const std::pair<const std::string, std::vector<double>>& entry :
           graph.extraEdgeProps) {
        newExtra[entry.first][idx] += entry.second[e];
      }
    }
  }

  graph.edgeFrom = std::move(newFrom);
  graph.edgeTo = std::move(newTo);
  if (hasTypes) {
    graph.edgeTypes.resize(counts.size());
    for (size_t i = 0; i < counts.size(); ++i) {
      graph.edgeTypes[i] = static_cast<int32_t>(
        std::lround(typeSums[i] / static_cast<double>(counts[i])));
    }
  }
  for (std::pair<const std::string, std::vector<double>>& entry : newExtra) {
    for (size_t i = 0; i < counts.size(); ++i) {
      entry.second[i] /= static_cast<double>(counts[i]);
    }
  }
  graph.extraEdgeProps = std::move(newExtra);
  graph.invalidateCsr();
}

const Box&
Universe::getBox() const
{
  return this->state_->box;
}

double
Universe::getVolume() const
{
  return this->state_->box.getVolume();
}

size_t
Universe::getNrOfAtoms() const
{
  return this->state_->atoms.size();
}

size_t
Universe::getNrOfBonds() const
{
  return this->state_->graph->nrOfEdges();
}

size_t
Universe::getNrOfAngles() const
{
  return this->state_->angles.size();
}

size_t
Universe::getNrOfDihedralAngles() const
{
  return this->state_->dihedrals.size();
}

const std::map<int, double>&
Universe::getMasses() const
{
  return this->state_->massPerType;
}

int64_t
Universe::getTimestep() const
{
  return this->state_->timestep;
}

bool
Universe::containsAtomWithId(const AtomId atomId) const
{
  return this->state_->atoms.containsId(atomId);
}

bool
Universe::containsAtom(const Atom& atom) const
{
  const std::optional<VertexIdx> v =
    this->state_->atoms.tryFindVertex(atom.getId());
  if (!v.has_value()) {
    return false;
  }
  return this->state_->atoms.getAtom(*v) == atom;
}

Atom
Universe::getAtom(const AtomId atomId) const
{
  return this->state_->atoms.getAtom(this->state_->atoms.findVertex(atomId));
}

Atom
Universe::getAtomByVertexIdx(const VertexIdx vertexIdx) const
{
  return this->state_->atoms.getAtom(vertexIdx);
}

std::vector<Atom>
Universe::getAtoms() const
{
  const AtomTable& atoms = this->state_->atoms;
  std::vector<Atom> result;
  result.reserve(atoms.size());
  for (size_t i = 0; i < atoms.size(); ++i) {
    result.push_back(atoms.getAtom(static_cast<VertexIdx>(i)));
  }
  return result;
}

std::vector<Atom>
Universe::getAtomsOfType(const int atomType) const
{
  const AtomTable& atoms = this->state_->atoms;
  std::vector<Atom> result;
  for (size_t i = 0; i < atoms.size(); ++i) {
    if (static_cast<int>(atoms.types[i]) == atomType) {
      result.push_back(atoms.getAtom(static_cast<VertexIdx>(i)));
    }
  }
  return result;
}

std::vector<Atom>
Universe::getAtomsOfDegree(const int degree) const
{
  if (degree < 0) {
    return {};
  }
  const AtomTable& atoms = this->state_->atoms;
  const BondGraph& graph = *this->state_->graph;
  const size_t targetDegree = static_cast<size_t>(degree);
  std::vector<Atom> result;
  for (size_t i = 0; i < atoms.size(); ++i) {
    const VertexIdx v = static_cast<VertexIdx>(i);
    if (graph.degreeNoLoops(v) == targetDegree) {
      result.push_back(atoms.getAtom(v));
    }
  }
  return result;
}

std::vector<int>
Universe::getAtomTypes() const
{
  return this->state_->atoms.getPropertyValues<int>("type");
}

AtomId
Universe::getAtomIdByIdx(const VertexIdx vertexIdx) const
{
  const size_t idx = static_cast<size_t>(vertexIdx);
  if (idx >= this->state_->atoms.size()) {
    throw std::out_of_range("Vertex index " + std::to_string(idx) +
                            " out of range for Universe of size " +
                            std::to_string(this->state_->atoms.size()) + ".");
  }
  return this->state_->atoms.ids[idx];
}

VertexIdx
Universe::getIdxByAtomId(const AtomId atomId) const
{
  return this->state_->atoms.findVertex(atomId);
}

std::optional<VertexIdx>
Universe::tryGetIdxByAtomId(const AtomId atomId) const
{
  return this->state_->atoms.tryFindVertex(atomId);
}

Atom
Universe::operator[](const AtomId atomId) const
{
  return this->getAtom(atomId);
}

bool
Universe::vertexPropertyExists(const std::string_view propertyName) const
{
  return this->state_->atoms.propertyExists(propertyName);
}

std::pair<std::vector<std::string>, std::vector<std::string>>
Universe::getVertexAndEdgePropertyNames() const
{
  std::vector<std::string> vertexNames =
    this->state_->atoms.getVertexPropertyNames();
  std::vector<std::string> edgeNames;
  const BondGraph& graph = *this->state_->graph;
  if (graph.hasEdgeTypes()) {
    edgeNames.emplace_back("type");
  }
  if (!graph.extraEdgeProps.empty()) {
    std::vector<std::string> extraEdgeNames;
    extraEdgeNames.reserve(graph.extraEdgeProps.size());
    for (const std::pair<const std::string, std::vector<double>>& entry :
         graph.extraEdgeProps) {
      extraEdgeNames.push_back(entry.first);
    }
    std::sort(extraEdgeNames.begin(), extraEdgeNames.end());
    edgeNames.insert(
      edgeNames.end(), extraEdgeNames.begin(), extraEdgeNames.end());
  }
  return std::make_pair(std::move(vertexNames), std::move(edgeNames));
}

Eigen::Vector3d
Universe::getPositionVectorForVertex(const VertexIdx vertexIdx) const
{
  return this->state_->atoms.position(vertexIdx);
}

Eigen::Vector3d
Universe::getUnwrappedPositionVectorForVertex(const VertexIdx vertexIdx,
                                              const Box& box) const
{
  return this->state_->atoms.unwrappedPosition(vertexIdx, box);
}

const Eigen::VectorXd&
Universe::getVertexCoordinates() const
{
  return this->state_->atoms.coords;
}

Eigen::VectorXd
Universe::getVertexCoordinates(const std::span<const VertexIdx> vertices) const
{
  const AtomTable& atoms = this->state_->atoms;
  const size_t nAtoms = atoms.size();
  Eigen::VectorXd results(static_cast<Eigen::Index>(vertices.size() * 3));
  for (size_t i = 0; i < vertices.size(); ++i) {
    const size_t v = static_cast<size_t>(vertices[i]);
    if (v >= nAtoms) {
      throw std::out_of_range("Vertex index " + std::to_string(v) +
                              " out of range for Universe.");
    }
    results.segment<3>(static_cast<Eigen::Index>(i) * 3) =
      atoms.coords.segment<3>(static_cast<Eigen::Index>(v) * 3);
  }
  return results;
}

Eigen::VectorXd
Universe::getUnwrappedVertexCoordinates(const Box& box) const
{
  const AtomTable& atoms = this->state_->atoms;
  const size_t nAtoms = atoms.size();
  Eigen::VectorXd results(static_cast<Eigen::Index>(nAtoms * 3));
  for (size_t i = 0; i < nAtoms; ++i) {
    results.segment<3>(static_cast<Eigen::Index>(i) * 3) =
      atoms.unwrappedPosition(static_cast<VertexIdx>(i), box);
  }
  return results;
}

Eigen::VectorXd
Universe::getUnwrappedVertexCoordinates(
  const std::span<const VertexIdx> vertices,
  const Box& box) const
{
  const AtomTable& atoms = this->state_->atoms;
  Eigen::VectorXd results(static_cast<Eigen::Index>(vertices.size() * 3));
  for (size_t i = 0; i < vertices.size(); ++i) {
    results.segment<3>(static_cast<Eigen::Index>(i) * 3) =
      atoms.unwrappedPosition(vertices[i], box);
  }
  return results;
}

Eigen::VectorXd
Universe::getAssumedVertexCoordinates(const Box& box) const
{
  return this->state_->graph->computeAssumedCoordinates(
    this->state_->atoms.coords, box);
}

Eigen::VectorXd
Universe::getAssumedVertexCoordinates(
  const Box& box,
  const std::span<const VertexIdx> vertices) const
{
  return this->state_->graph->computeAssumedCoordinatesForOrderedVertices(
    this->state_->atoms.coords, box, vertices);
}

EdgeList
Universe::getEdges() const
{
  EdgeList result;
  const BondGraph& g = *this->state_->graph;
  result.from = g.edgeFrom;
  result.to = g.edgeTo;
  if (g.hasEdgeTypes()) {
    result.type = g.edgeTypes;
  } else {
    result.type.assign(g.nrOfEdges(), -1);
  }
  return result;
}

BondList
Universe::getBonds() const
{
  BondList result;
  const BondGraph& g = *this->state_->graph;
  const AtomTable& a = this->state_->atoms;
  const size_t nE = g.nrOfEdges();
  result.from.reserve(nE);
  result.to.reserve(nE);
  for (size_t e = 0; e < nE; ++e) {
    result.from.push_back(a.ids[g.edgeFrom[e]]);
    result.to.push_back(a.ids[g.edgeTo[e]]);
  }
  if (g.hasEdgeTypes()) {
    result.type = g.edgeTypes;
  } else {
    result.type.assign(nE, -1);
  }
  return result;
}

const AngleList&
Universe::getAngles() const
{
  return this->state_->angles;
}

const DihedralList&
Universe::getDihedralAngles() const
{
  return this->state_->dihedrals;
}

size_t
Universe::getVertexDegree(const VertexIdx vertexIdx) const
{
  return this->state_->graph->degree(vertexIdx);
}

std::vector<int>
Universe::getVertexDegrees() const
{
  const size_t nAtoms = this->state_->atoms.size();
  const BondGraph& g = *this->state_->graph;
  std::vector<int> result;
  result.reserve(nAtoms);
  for (size_t i = 0; i < nAtoms; ++i) {
    result.push_back(static_cast<int>(g.degree(static_cast<VertexIdx>(i))));
  }
  return result;
}

std::vector<VertexIdx>
Universe::getVertexIdxsConnectedTo(const VertexIdx vertexIdx) const
{
  const std::span<const VertexIdx> nbs =
    this->state_->graph->neighbors(vertexIdx);
  return std::vector<VertexIdx>(nbs.begin(), nbs.end());
}

std::vector<Atom>
Universe::getAtomsConnectedTo(const AtomId atomId) const
{
  const VertexIdx vertexIdx = this->state_->atoms.findVertex(atomId);
  const std::span<const VertexIdx> nbs =
    this->state_->graph->neighbors(vertexIdx);
  std::vector<Atom> results;
  results.reserve(nbs.size());
  for (const VertexIdx nb : nbs) {
    results.push_back(this->state_->atoms.getAtom(nb));
  }
  return results;
}

std::vector<Atom>
Universe::getConnectedAtoms(const Atom& atom) const
{
  return this->getAtomsConnectedTo(atom.getId());
}

std::vector<EdgeIdx>
Universe::getEdgeIdsFromTo(const VertexIdx from, const VertexIdx to) const
{
  return this->state_->graph->getEdgeIdsFromTo(from, to);
}

std::vector<EdgeIdx>
Universe::getIncidentEdgeIds(const VertexIdx vertexIdx) const
{
  const std::span<const EdgeIdx> edges =
    this->state_->graph->incidentEdges(vertexIdx);
  return std::vector<EdgeIdx>(edges.begin(), edges.end());
}

std::vector<VertexIdx>
Universe::getShortestPath(const VertexIdx from, const VertexIdx to) const
{
  return this->state_->graph->shortestPath(from, to);
}

int
Universe::getPathLength(const VertexIdx from,
                        const VertexIdx to,
                        const int maxLength) const
{
  const int len = this->state_->graph->pathLength(from, to, maxLength);
  return len < 0 ? 0 : len;
}

int
Universe::computeFunctionalityForVertex(const VertexIdx vertexIdx) const
{
  return static_cast<int>(this->state_->graph->degree(vertexIdx));
}

int
Universe::computeFunctionalityForAtom(const AtomId atomId) const
{
  return this->computeFunctionalityForVertex(
    this->state_->atoms.findVertex(atomId));
}

int
Universe::hashAngleType(int typeFrom, const int typeVia, int typeTo)
{
  if (typeFrom < 0 || typeTo < 0 || typeVia < 0) {
    throw std::invalid_argument(
      "Universe::hashAngleType requires positive types");
  }
  if (typeFrom > 1000 || typeTo > 1000 || typeVia > 1000) {
    throw std::invalid_argument(
      "Universe::hashAngleType requires types <= 1000");
  }
  if (typeFrom < typeTo) {
    std::swap(typeFrom, typeTo);
  }
  return (typeFrom << 20) | (typeVia << 10) | typeTo;
}

int64_t
Universe::hashDihedralAngleType(int typeFrom,
                                int typeVia1,
                                int typeVia2,
                                int typeTo)
{
  if (typeFrom < 0 || typeTo < 0 || typeVia1 < 0 || typeVia2 < 0) {
    throw std::invalid_argument(
      "Universe::hashDihedralAngleType requires positive types");
  }
  if (typeFrom > 1000 || typeTo > 1000 || typeVia1 > 1000 || typeVia2 > 1000) {
    throw std::invalid_argument(
      "Universe::hashDihedralAngleType requires types <= 1000");
  }
  if (typeFrom < typeTo) {
    std::swap(typeFrom, typeTo);
    std::swap(typeVia1, typeVia2);
  }
  const uint64_t hash = (static_cast<uint64_t>(typeFrom) << 30) |
                        (static_cast<uint64_t>(typeVia1) << 20) |
                        (static_cast<uint64_t>(typeVia2) << 10) |
                        static_cast<uint64_t>(typeTo);
  return static_cast<int64_t>(hash);
}

bool
Universe::validate() const
{
  RUNTIME_EXP_IFN(this->state_ != nullptr,
                  "Validation failed: UniverseState is null.");
  const AtomTable& a = this->state_->atoms;
  const BondGraph& g = *this->state_->graph;
  const size_t nAtoms = a.size();

  RUNTIME_EXP_IFN(a.types.size() == nAtoms,
                  "Validation failed: atom types size mismatch.");
  RUNTIME_EXP_IFN(static_cast<size_t>(a.coords.size()) == nAtoms * 3,
                  "Validation failed: atom coords size mismatch.");
  RUNTIME_EXP_IFN(a.nx.size() == nAtoms && a.ny.size() == nAtoms &&
                    a.nz.size() == nAtoms,
                  "Validation failed: atom image flags size mismatch.");
  for (const std::pair<const std::string, std::vector<double>>& entry :
       a.extraProps) {
    RUNTIME_EXP_IFN(entry.second.size() == nAtoms,
                    "Validation failed: extra atom property '" + entry.first +
                      "' size mismatch.");
  }

  RUNTIME_EXP_IFN(g.nrOfVertices == nAtoms,
                  "Validation failed: " + std::to_string(nAtoms) +
                    " atoms for " + std::to_string(g.nrOfVertices) +
                    " vertices.");
  const size_t nEdges = g.nrOfEdges();
  RUNTIME_EXP_IFN(g.edgeTo.size() == nEdges,
                  "Validation failed: edgeFrom and edgeTo size mismatch.");
  if (g.hasEdgeTypes()) {
    RUNTIME_EXP_IFN(g.edgeTypes.size() == nEdges,
                    "Validation failed: edgeTypes size mismatch.");
  }
  for (const std::pair<const std::string, std::vector<double>>& entry :
       g.extraEdgeProps) {
    RUNTIME_EXP_IFN(entry.second.size() == nEdges,
                    "Validation failed: extra edge property '" + entry.first +
                      "' size mismatch.");
  }
  for (size_t e = 0; e < nEdges; ++e) {
    RUNTIME_EXP_IFN(static_cast<size_t>(g.edgeFrom[e]) < nAtoms &&
                      static_cast<size_t>(g.edgeTo[e]) < nAtoms,
                    "Validation failed: edge endpoint out of range.");
  }

  RUNTIME_EXP_IFN(all_equal(this->state_->angles.from.size(),
                            this->state_->angles.via.size(),
                            this->state_->angles.to.size(),
                            this->state_->angles.type.size()),
                  "Validation failed: angles state is inconsistent.");
  RUNTIME_EXP_IFN(all_equal(this->state_->dihedrals.from.size(),
                            this->state_->dihedrals.via1.size(),
                            this->state_->dihedrals.via2.size(),
                            this->state_->dihedrals.to.size(),
                            this->state_->dihedrals.type.size()),
                  "Validation failed: dihedral angles state is inconsistent.");

  return true;
}

void
Universe::writeGraphToFile(const std::string& filename) const
{
  std::ofstream out(filename);
  if (!out.is_open()) {
    throw std::runtime_error("Failed to open file '" + filename +
                             "' for writing GML graph.");
  }
  const AtomTable& a = this->state_->atoms;
  const BondGraph& g = *this->state_->graph;
  out << "Creator \"pylimer-tools\"\n";
  out << "graph [\n";
  out << "  directed 0\n";
  for (size_t v = 0; v < a.size(); ++v) {
    const Eigen::Index base = static_cast<Eigen::Index>(v) * 3;
    out << "  node [\n";
    out << "    id " << v << "\n";
    out << "    atom_id " << a.ids[v] << "\n";
    out << "    type " << a.types[v] << "\n";
    out << "    x " << a.coords[base] << "\n";
    out << "    y " << a.coords[base + 1] << "\n";
    out << "    z " << a.coords[base + 2] << "\n";
    out << "    nx " << a.nx[v] << "\n";
    out << "    ny " << a.ny[v] << "\n";
    out << "    nz " << a.nz[v] << "\n";
    for (const std::pair<const std::string, std::vector<double>>& extra :
         a.extraProps) {
      out << "    " << extra.first << " " << extra.second[v] << "\n";
    }
    out << "  ]\n";
  }
  for (size_t e = 0; e < g.nrOfEdges(); ++e) {
    out << "  edge [\n";
    out << "    source " << g.edgeFrom[e] << "\n";
    out << "    target " << g.edgeTo[e] << "\n";
    if (g.hasEdgeTypes()) {
      out << "    type " << g.edgeTypes[e] << "\n";
    }
    for (const std::pair<const std::string, std::vector<double>>& extra :
         g.extraEdgeProps) {
      out << "    " << extra.first << " " << extra.second[e] << "\n";
    }
    out << "  ]\n";
  }
  out << "]\n";
}

const std::vector<Molecule>&
Universe::getMolecules(const int atomTypeToOmit) const
{
  const std::unordered_map<int, std::vector<Molecule>>::const_iterator it =
    this->cachedMolecules_.find(atomTypeToOmit);
  if (it != this->cachedMolecules_.end()) {
    return it->second;
  }
  std::vector<Molecule>& cached = this->cachedMolecules_[atomTypeToOmit];
  cached = pylimer_tools::topo::getMolecules(*this, atomTypeToOmit);
  return cached;
}

std::vector<Molecule>
Universe::getMolecules(const std::vector<int>& atomTypesToOmit) const
{
  if (atomTypesToOmit.empty()) {
    return this->getMolecules(-1);
  }
  if (atomTypesToOmit.size() == 1) {
    return this->getMolecules(atomTypesToOmit[0]);
  }
  return pylimer_tools::topo::getMolecules(*this, atomTypesToOmit);
}

const std::vector<Molecule>&
Universe::getChainsWithCrosslinker(const int crossLinkerType) const
{
  const std::unordered_map<int, std::vector<Molecule>>::const_iterator it =
    this->cachedChainsWithCrosslinker_.find(crossLinkerType);
  if (it != this->cachedChainsWithCrosslinker_.end()) {
    return it->second;
  }
  std::vector<Molecule>& cached =
    this->cachedChainsWithCrosslinker_[crossLinkerType];
  cached =
    pylimer_tools::topo::getChainsWithCrosslinker(*this, crossLinkerType);
  return cached;
}

} // namespace pylimer_tools::entities
