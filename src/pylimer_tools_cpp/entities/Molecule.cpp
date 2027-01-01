#include "Molecule.h"

#include "../utils/StringUtils.h"
#include "../utils/utilityMacros.h"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <map>
#include <mutex>
#include <numeric>
#include <stdexcept>
#include <tuple>
#include <utility>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::entities {

namespace {
  constexpr size_t kLinearLookupThreshold = 32;
} // namespace

Molecule::Molecule(std::shared_ptr<const UniverseState> state,
                   std::vector<VertexIdx> vertices,
                   std::vector<EdgeIdx> edges,
                   const MoleculeType type,
                   const bool isOrdered,
                   const bool closesLoop,
                   const int orderedForCrosslinkerType)
  : state_(std::move(state))
  , vertices_(std::move(vertices))
  , edges_(std::move(edges))
  , type_(type)
  , isOrdered_(isOrdered)
  , closesLoop_(closesLoop)
  , orderedForCrosslinkerType_(orderedForCrosslinkerType)
{
  if (this->state_ == nullptr) {
    if (!this->vertices_.empty() || !this->edges_.empty()) {
      throw std::invalid_argument(
        "Molecule cannot reference vertices or edges without a UniverseState.");
    }
    return;
  }

  const size_t nAtoms = this->state_->atoms.size();
  for (const VertexIdx v : this->vertices_) {
    if (static_cast<size_t>(v) >= nAtoms) {
      throw std::out_of_range(
        "Molecule vertex index out of range for UniverseState.");
    }
  }

  const size_t nEdges = this->state_->graph->nrOfEdges();
  for (const EdgeIdx e : this->edges_) {
    if (static_cast<size_t>(e) >= nEdges) {
      throw std::out_of_range(
        "Molecule edge index out of range for UniverseState.");
    }
  }
}

Molecule::Molecule(const Molecule& src)
  : state_(src.state_)
  , vertices_(src.vertices_)
  , edges_(src.edges_)
  , type_(src.type_)
  , isOrdered_(src.isOrdered_)
  , closesLoop_(src.closesLoop_)
  , orderedForCrosslinkerType_(src.orderedForCrosslinkerType_)
{
}

Molecule&
Molecule::operator=(const Molecule& src)
{
  if (this != &src) {
    *this = Molecule(src);
  }
  return *this;
}

const UniverseState&
Molecule::requireState() const
{
  if (this->state_ == nullptr) {
    throw std::runtime_error("Molecule has no associated UniverseState.");
  }
  return *this->state_;
}

void
Molecule::validateLocalIndex(const VertexIdx localIdx) const
{
  if (static_cast<size_t>(localIdx) >= this->vertices_.size()) {
    throw std::out_of_range("Local vertex index " + std::to_string(localIdx) +
                            " out of range for Molecule of size " +
                            std::to_string(this->vertices_.size()) + ".");
  }
}

const Molecule::GlobalToLocalMap*
Molecule::ensureGlobalToLocal() const
{
  const size_t n = this->vertices_.size();
  if (n <= kLinearLookupThreshold) {
    return nullptr;
  }
  {
    std::lock_guard<std::mutex> lock(this->cacheMutex_);
    if (this->globalToLocal_ != nullptr) {
      return this->globalToLocal_.get();
    }
  }

  auto map = std::make_unique<GlobalToLocalMap>();
  map->reserve(n);
  for (size_t i = 0; i < n; ++i) {
    map->emplace(this->vertices_[i], static_cast<VertexIdx>(i));
  }

  std::lock_guard<std::mutex> lock(this->cacheMutex_);
  if (this->globalToLocal_ == nullptr) {
    this->globalToLocal_ = std::move(map);
  }
  return this->globalToLocal_.get();
}

VertexIdx
Molecule::lookupLocal(const GlobalToLocalMap* const globalToLocal,
                      const VertexIdx globalV) const
{
  if (globalToLocal != nullptr) {
    const GlobalToLocalMap::const_iterator it = globalToLocal->find(globalV);
    return (it == globalToLocal->end()) ? kInvalidVertexIdx : it->second;
  }
  for (size_t i = 0; i < this->vertices_.size(); ++i) {
    if (this->vertices_[i] == globalV) {
      return static_cast<VertexIdx>(i);
    }
  }
  return kInvalidVertexIdx;
}

VertexIdx
Molecule::mapGlobalToLocal(const VertexIdx globalV) const
{
  return this->lookupLocal(this->ensureGlobalToLocal(), globalV);
}

bool
Molecule::operator==(const Molecule& ref) const
{
  if (this == &ref) {
    return true;
  }
  if (this->type_ != ref.type_) {
    return false;
  }
  if (this->vertices_.size() != ref.vertices_.size() ||
      this->edges_.size() != ref.edges_.size()) {
    return false;
  }
  if (this->getBox() != ref.getBox()) {
    return false;
  }

  static const std::map<int, double> emptyMasses;
  const std::map<int, double>& lhsMass =
    (this->state_ != nullptr) ? this->state_->massPerType : emptyMasses;
  const std::map<int, double>& rhsMass =
    (ref.state_ != nullptr) ? ref.state_->massPerType : emptyMasses;
  if (lhsMass != rhsMass) {
    return false;
  }

  const bool sameAtoms =
    (this->state_ == ref.state_ && this->vertices_ == ref.vertices_);
  if (!sameAtoms) {
    for (size_t i = 0; i < this->vertices_.size(); ++i) {
      const VertexIdx localIdx = static_cast<VertexIdx>(i);
      if (this->getAtomByVertexIdx(localIdx) !=
          ref.getAtomByVertexIdx(localIdx)) {
        return false;
      }
    }
  }

  if (this->edges_.empty()) {
    return true;
  }
  if (sameAtoms && this->edges_ == ref.edges_) {
    return true;
  }

  auto buildNormalizedEdges = [](const Molecule& mol)
    -> std::vector<std::tuple<VertexIdx, VertexIdx, int32_t>> {
    const UniverseState& st = mol.requireState();
    const BondGraph& g = *st.graph;
    const bool hasTypes = g.hasEdgeTypes();
    std::vector<std::tuple<VertexIdx, VertexIdx, int32_t>> result;
    result.reserve(mol.edges_.size());
    const GlobalToLocalMap* const globalToLocal = mol.ensureGlobalToLocal();
    for (const EdgeIdx ge : mol.edges_) {
      const VertexIdx lu = mol.lookupLocal(globalToLocal, g.edgeFrom[ge]);
      const VertexIdx lv = mol.lookupLocal(globalToLocal, g.edgeTo[ge]);
      if (lu == kInvalidVertexIdx || lv == kInvalidVertexIdx) {
        throw std::runtime_error(
          "Molecule edge references vertex outside molecule.");
      }
      const int32_t edgeType = hasTypes ? g.edgeTypes[ge] : -1;
      result.emplace_back(std::min(lu, lv), std::max(lu, lv), edgeType);
    }
    std::sort(result.begin(), result.end());
    return result;
  };

  return buildNormalizedEdges(*this) == buildNormalizedEdges(ref);
}

void
Molecule::clearCaches() const
{
  std::lock_guard<std::mutex> lock(this->cacheMutex_);
  this->key_.reset();
  this->globalToLocal_.reset();
  this->localAdjCsr_.reset();
}

int
Molecule::getLength() const
{
  return static_cast<int>(this->vertices_.size());
}

int
Molecule::getNrOfAtoms() const
{
  return static_cast<int>(this->vertices_.size());
}

int
Molecule::getNrOfBonds() const
{
  return static_cast<int>(this->edges_.size());
}

MoleculeType
Molecule::getType() const
{
  return this->type_;
}

const Box&
Molecule::getBox() const
{
  if (this->state_ == nullptr) {
    static const Box defaultBox;
    return defaultBox;
  }
  return this->state_->box;
}

const std::string&
Molecule::getKey() const
{
  {
    std::lock_guard<std::mutex> lock(this->cacheMutex_);
    if (this->key_ != nullptr) {
      return *this->key_;
    }
  }
  std::string computed;
  if (!this->vertices_.empty()) {
    const AtomTable& atoms = this->requireState().atoms;
    std::vector<AtomId> ids;
    ids.reserve(this->vertices_.size());
    for (const VertexIdx gv : this->vertices_) {
      ids.push_back(atoms.ids[gv]);
    }
    std::sort(ids.begin(), ids.end());
    computed.reserve(ids.size() * 8);
    for (size_t i = 0; i < ids.size(); ++i) {
      if (i > 0) {
        computed.push_back('-');
      }
      pylimer_tools::utils::appendInteger(computed, ids[i]);
    }
  }
  std::lock_guard<std::mutex> lock(this->cacheMutex_);
  if (this->key_ == nullptr) {
    this->key_ = std::make_unique<const std::string>(std::move(computed));
  }
  return *this->key_;
}

std::vector<int>
Molecule::getAtomTypes() const
{
  if (this->vertices_.empty()) {
    return {};
  }
  const AtomTable& atoms = this->requireState().atoms;
  std::vector<int> result;
  result.reserve(this->vertices_.size());
  for (const VertexIdx gv : this->vertices_) {
    result.push_back(static_cast<int>(atoms.types[gv]));
  }
  return result;
}

std::vector<Atom>
Molecule::getAtoms() const
{
  if (this->vertices_.empty()) {
    return {};
  }
  const AtomTable& atoms = this->requireState().atoms;
  std::vector<Atom> results;
  results.reserve(this->vertices_.size());
  for (const VertexIdx gv : this->vertices_) {
    results.push_back(atoms.getAtom(gv));
  }
  return results;
}

Atom
Molecule::getAtomByVertexIdx(const VertexIdx localIdx) const
{
  this->validateLocalIndex(localIdx);
  return this->requireState().atoms.getAtom(this->vertices_[localIdx]);
}

AtomId
Molecule::getAtomIdByIdx(const VertexIdx localIdx) const
{
  this->validateLocalIndex(localIdx);
  return this->requireState().atoms.ids[this->vertices_[localIdx]];
}

VertexIdx
Molecule::getIdxByAtomId(const AtomId atomId) const
{
  if (this->state_ == nullptr) {
    throw std::invalid_argument("Molecule cannot return vertex idx of this "
                                "atom: an atom with this id (" +
                                std::to_string(atomId) + ") does not exist");
  }
  const std::optional<VertexIdx> globalV =
    this->state_->atoms.tryFindVertex(atomId);
  if (!globalV.has_value()) {
    throw std::invalid_argument("Molecule cannot return vertex idx of this "
                                "atom: an atom with this id (" +
                                std::to_string(atomId) + ") does not exist");
  }
  const VertexIdx localV = this->mapGlobalToLocal(*globalV);
  if (localV == kInvalidVertexIdx) {
    throw std::invalid_argument("Molecule cannot return vertex idx of this "
                                "atom: an atom with this id (" +
                                std::to_string(atomId) +
                                ") does not exist in this molecule");
  }
  return localV;
}

bool
Molecule::containsAtom(const Atom& atom) const
{
  if (this->state_ == nullptr) {
    return false;
  }
  const std::optional<VertexIdx> globalV =
    this->state_->atoms.tryFindVertex(atom.getId());
  if (!globalV.has_value()) {
    return false;
  }
  if (this->mapGlobalToLocal(*globalV) == kInvalidVertexIdx) {
    return false;
  }
  return this->state_->atoms.getAtom(*globalV) == atom;
}

std::vector<Atom>
Molecule::getAtomsOfType(const int atomType) const
{
  if (this->vertices_.empty()) {
    return {};
  }
  const AtomTable& atoms = this->requireState().atoms;
  std::vector<Atom> results;
  for (const VertexIdx gv : this->vertices_) {
    if (static_cast<int>(atoms.types[gv]) == atomType) {
      results.push_back(atoms.getAtom(gv));
    }
  }
  return results;
}

std::vector<Atom>
Molecule::getAtomsOfDegree(const int degree) const
{
  if (this->vertices_.empty() || degree < 0) {
    return {};
  }
  const UniverseState& st = this->requireState();
  const BondGraph& g = *st.graph;
  std::vector<int> localDegrees(this->vertices_.size(), 0);
  const GlobalToLocalMap* const globalToLocal = this->ensureGlobalToLocal();
  for (const EdgeIdx ge : this->edges_) {
    const VertexIdx gu = g.edgeFrom[ge];
    const VertexIdx gv = g.edgeTo[ge];
    if (gu == gv) {
      continue;
    }
    const VertexIdx lu = this->lookupLocal(globalToLocal, gu);
    const VertexIdx lv = this->lookupLocal(globalToLocal, gv);
    if (lu != kInvalidVertexIdx) {
      ++localDegrees[lu];
    }
    if (lv != kInvalidVertexIdx) {
      ++localDegrees[lv];
    }
  }

  std::vector<Atom> results;
  for (size_t i = 0; i < this->vertices_.size(); ++i) {
    if (localDegrees[i] == degree) {
      results.push_back(st.atoms.getAtom(this->vertices_[i]));
    }
  }
  return results;
}

std::vector<VertexIdx>
Molecule::getVertexIdxsConnectedTo(const VertexIdx localIdx) const
{
  this->validateLocalIndex(localIdx);
  if (this->edges_.empty()) {
    return {};
  }
  const std::span<const LocalAdjEntry> entries =
    this->ensureLocalAdjCsr().entriesOf(localIdx);
  std::vector<VertexIdx> results;
  results.reserve(entries.size());
  for (const LocalAdjEntry& entry : entries) {
    if (entry.neighbor != kInvalidVertexIdx) {
      results.push_back(entry.neighbor);
    }
  }
  return results;
}

std::vector<Atom>
Molecule::getAtomsConnectedTo(const AtomId atomId) const
{
  const VertexIdx localIdx = this->getIdxByAtomId(atomId);
  const std::vector<VertexIdx> neighbors =
    this->getVertexIdxsConnectedTo(localIdx);
  std::vector<Atom> results;
  results.reserve(neighbors.size());
  for (const VertexIdx nbLocal : neighbors) {
    results.push_back(this->getAtomByVertexIdx(nbLocal));
  }
  return results;
}

std::vector<Atom>
Molecule::getConnectedAtoms(const Atom& atom) const
{
  return this->getAtomsConnectedTo(atom.getId());
}

EdgeList
Molecule::getEdges() const
{
  EdgeList result;
  if (this->edges_.empty()) {
    return result;
  }
  const BondGraph& g = *this->requireState().graph;
  const bool hasTypes = g.hasEdgeTypes();
  result.from.reserve(this->edges_.size());
  result.to.reserve(this->edges_.size());
  result.type.reserve(this->edges_.size());
  const GlobalToLocalMap* const globalToLocal = this->ensureGlobalToLocal();
  for (const EdgeIdx ge : this->edges_) {
    const VertexIdx lu = this->lookupLocal(globalToLocal, g.edgeFrom[ge]);
    const VertexIdx lv = this->lookupLocal(globalToLocal, g.edgeTo[ge]);
    if (lu == kInvalidVertexIdx || lv == kInvalidVertexIdx) {
      throw std::runtime_error(
        "Molecule edge references vertex outside molecule.");
    }
    result.from.push_back(lu);
    result.to.push_back(lv);
    result.type.push_back(hasTypes ? g.edgeTypes[ge] : -1);
  }
  return result;
}

BondList
Molecule::getBonds() const
{
  BondList result;
  if (this->edges_.empty()) {
    return result;
  }
  const UniverseState& st = this->requireState();
  const BondGraph& g = *st.graph;
  const AtomTable& atoms = st.atoms;
  const bool hasTypes = g.hasEdgeTypes();
  result.from.reserve(this->edges_.size());
  result.to.reserve(this->edges_.size());
  result.type.reserve(this->edges_.size());
  for (const EdgeIdx ge : this->edges_) {
    result.from.push_back(atoms.ids[g.edgeFrom[ge]]);
    result.to.push_back(atoms.ids[g.edgeTo[ge]]);
    result.type.push_back(hasTypes ? g.edgeTypes[ge] : -1);
  }
  return result;
}

std::vector<EdgeIdx>
Molecule::getIncidentEdgeIds(const VertexIdx localIdx) const
{
  this->validateLocalIndex(localIdx);
  if (this->edges_.empty()) {
    return {};
  }
  const std::span<const LocalAdjEntry> entries =
    this->ensureLocalAdjCsr().entriesOf(localIdx);
  std::vector<EdgeIdx> results;
  results.reserve(entries.size());
  for (const LocalAdjEntry& entry : entries) {
    results.push_back(entry.localEdge);
  }
  return results;
}

std::vector<EdgeIdx>
Molecule::getEdgeIdsFromTo(const VertexIdx localA, const VertexIdx localB) const
{
  this->validateLocalIndex(localA);
  this->validateLocalIndex(localB);
  if (this->edges_.empty()) {
    return {};
  }
  const std::span<const LocalAdjEntry> entries =
    this->ensureLocalAdjCsr().entriesOf(localA);
  std::vector<EdgeIdx> results;
  for (const LocalAdjEntry& entry : entries) {
    if (entry.neighbor == localB) {
      results.push_back(entry.localEdge);
    }
  }
  return results;
}

const Molecule::LocalAdjCsr&
Molecule::ensureLocalAdjCsr() const
{
  {
    std::lock_guard<std::mutex> lock(this->cacheMutex_);
    if (this->localAdjCsr_ != nullptr) {
      return *this->localAdjCsr_;
    }
  }

  auto csr = std::make_unique<LocalAdjCsr>();
  const size_t nV = this->vertices_.size();
  csr->offsets.assign(nV + 1, 0);
  if (nV > 0 && !this->edges_.empty()) {
    const BondGraph& g = *this->requireState().graph;
    const GlobalToLocalMap* const globalToLocal = this->ensureGlobalToLocal();

    std::vector<std::tuple<VertexIdx, VertexIdx, EdgeIdx>> localEdges;
    localEdges.reserve(this->edges_.size());
    for (size_t le = 0; le < this->edges_.size(); ++le) {
      const EdgeIdx ge = this->edges_[le];
      const VertexIdx lu = this->lookupLocal(globalToLocal, g.edgeFrom[ge]);
      const VertexIdx lv = this->lookupLocal(globalToLocal, g.edgeTo[ge]);
      if (lu == kInvalidVertexIdx && lv == kInvalidVertexIdx) {
        continue;
      }
      localEdges.emplace_back(lu, lv, static_cast<EdgeIdx>(le));
      if (lu != kInvalidVertexIdx) {
        ++csr->offsets[static_cast<size_t>(lu) + 1];
      }
      if (lv != kInvalidVertexIdx && lv != lu) {
        ++csr->offsets[static_cast<size_t>(lv) + 1];
      }
    }
    std::partial_sum(
      csr->offsets.begin(), csr->offsets.end(), csr->offsets.begin());

    csr->entries.resize(csr->offsets[nV]);
    std::vector<uint32_t> writePos = csr->offsets;
    for (const std::tuple<VertexIdx, VertexIdx, EdgeIdx>& edge : localEdges) {
      const VertexIdx lu = std::get<0>(edge);
      const VertexIdx lv = std::get<1>(edge);
      const EdgeIdx localEdge = std::get<2>(edge);
      if (lu != kInvalidVertexIdx) {
        csr->entries[writePos[lu]++] = LocalAdjEntry{ lv, localEdge };
      }
      if (lv != kInvalidVertexIdx && lv != lu) {
        csr->entries[writePos[lv]++] = LocalAdjEntry{ lu, localEdge };
      }
    }
  }

  std::lock_guard<std::mutex> lock(this->cacheMutex_);
  if (this->localAdjCsr_ == nullptr) {
    this->localAdjCsr_ = std::move(csr);
  }
  return *this->localAdjCsr_;
}

Molecule::LocalCsr
Molecule::buildLocalCsr(const bool includeSelfLoops) const
{
  const size_t nV = this->vertices_.size();
  LocalCsr csr;
  csr.offsets.assign(nV + 1, 0);
  if (nV == 0 || this->edges_.empty()) {
    return csr;
  }

  const BondGraph& g = *this->requireState().graph;
  std::vector<std::pair<VertexIdx, VertexIdx>> localEdges;
  localEdges.reserve(this->edges_.size());
  const GlobalToLocalMap* const globalToLocal = this->ensureGlobalToLocal();
  for (const EdgeIdx ge : this->edges_) {
    const VertexIdx lu = this->lookupLocal(globalToLocal, g.edgeFrom[ge]);
    const VertexIdx lv = this->lookupLocal(globalToLocal, g.edgeTo[ge]);
    if (lu == kInvalidVertexIdx || lv == kInvalidVertexIdx ||
        (!includeSelfLoops && lu == lv)) {
      continue;
    }
    localEdges.emplace_back(lu, lv);
    ++csr.offsets[static_cast<size_t>(lu) + 1];
    if (lu != lv) {
      ++csr.offsets[static_cast<size_t>(lv) + 1];
    }
  }
  std::partial_sum(csr.offsets.begin(), csr.offsets.end(), csr.offsets.begin());

  csr.neighbors.resize(csr.offsets[nV]);
  std::vector<uint32_t> writePos = csr.offsets;
  for (const std::pair<VertexIdx, VertexIdx>& edge : localEdges) {
    csr.neighbors[writePos[edge.first]++] = edge.second;
    if (edge.first != edge.second) {
      csr.neighbors[writePos[edge.second]++] = edge.first;
    }
  }
  return csr;
}

int
Molecule::getPathLength(const VertexIdx localFrom,
                        const VertexIdx localTo,
                        const int maxLength) const
{
  this->validateLocalIndex(localFrom);
  this->validateLocalIndex(localTo);
  if (localFrom == localTo || maxLength == 0) {
    return 0;
  }
  if (this->edges_.empty()) {
    return 0;
  }

  const size_t nV = this->vertices_.size();
  const LocalCsr csr = this->buildLocalCsr(/*includeSelfLoops=*/false);

  std::vector<uint8_t> visited(nV, 0);
  std::vector<VertexIdx> frontier = { localFrom };
  visited[localFrom] = 1;

  int depth = 0;
  while (!frontier.empty()) {
    if (maxLength >= 0 && depth >= maxLength) {
      return 0;
    }
    ++depth;
    std::vector<VertexIdx> nextFrontier;
    for (const VertexIdx curr : frontier) {
      for (const VertexIdx nb : csr.neighborsOf(curr)) {
        if (nb == localTo) {
          return depth;
        }
        if (visited[nb] == 0) {
          visited[nb] = 1;
          nextFrontier.push_back(nb);
        }
      }
    }
    frontier = std::move(nextFrontier);
  }

  return 0;
}

std::vector<Atom>
Molecule::getChainEnds(const int crossLinkerType,
                       const bool closePrimaryLoop) const
{
  if (this->getNrOfAtoms() == 0) {
    return {};
  }
  if (this->getNrOfAtoms() == 1) {
    if (this->getNrOfBonds() > 0 && closePrimaryLoop) {
      return { this->getAtomByVertexIdx(0), this->getAtomByVertexIdx(0) };
    }
    return { this->getAtomByVertexIdx(0) };
  }

  std::vector<Atom> endsOfChain = this->getAtomsOfDegree(1);

  if (this->type_ == MoleculeType::PRIMARY_LOOP ||
      ((endsOfChain.size() == 1 || endsOfChain.empty()) &&
       this->type_ == MoleculeType::UNDEFINED)) {
    const std::vector<Atom> crossLinks = this->getAtomsOfType(crossLinkerType);
    if (crossLinks.empty()) {
      return {};
    }
    RUNTIME_EXP_IFN(crossLinks.size() == 1 ||
                      (crossLinks.size() == 2 &&
                       crossLinks[0].getId() == crossLinks[1].getId()),
                    "For a primary loop, expected exactly one crosslink, got " +
                      std::to_string(crossLinks.size()) + " in molecule " +
                      this->getKey() + ".");
    return closePrimaryLoop
             ? std::vector<Atom>({ crossLinks[0], crossLinks[0] })
             : std::vector<Atom>({ crossLinks[0] });
  }

  RUNTIME_EXP_IFN(endsOfChain.size() == 2,
                  "Expected to find the two ends of the chain of type " +
                    std::to_string(static_cast<int>(this->type_)) +
                    " as atoms of degree 1, but found " +
                    std::to_string(endsOfChain.size()) +
                    " atoms with degree 1 in molecule " + this->getKey() + ".");
  if (endsOfChain[0].getId() > endsOfChain[1].getId()) {
    return { endsOfChain[1], endsOfChain[0] };
  }
  return { endsOfChain[0], endsOfChain[1] };
}

std::vector<VertexIdx>
Molecule::getVerticesLinedUp(const int crossLinkerType,
                             const bool closeLoop) const
{
  std::vector<VertexIdx> results;
  const size_t nrOfAtoms = this->vertices_.size();
  if (nrOfAtoms == 0) {
    return results;
  }
  if (nrOfAtoms == 1) {
    results.push_back(0);
    return results;
  }

  if (this->isOrdered_ &&
      (!this->closesLoop_ || this->type_ != MoleculeType::PRIMARY_LOOP ||
       crossLinkerType == this->orderedForCrosslinkerType_)) {
    results.reserve(nrOfAtoms + (closeLoop && this->closesLoop_ ? 1 : 0));
    results.resize(nrOfAtoms);
    std::iota(results.begin(), results.end(), VertexIdx{ 0 });
    if (closeLoop && this->closesLoop_) {
      results.push_back(0);
    }
    return results;
  }

  results.reserve(nrOfAtoms);
  const std::vector<Atom> chainEnds = this->getChainEnds(crossLinkerType);
  VertexIdx vertexIdToStartWith = 0;
  if (!chainEnds.empty()) {
    vertexIdToStartWith = this->getIdxByAtomId(chainEnds[0].getId());
  }

  const LocalCsr csr = this->buildLocalCsr(/*includeSelfLoops=*/true);

  const std::span<const VertexIdx> connections =
    csr.neighborsOf(vertexIdToStartWith);
  results.push_back(vertexIdToStartWith);
  bool loopFound = false;
  for (const VertexIdx connection : connections) {
    VertexIdx currentCenter = connection;
    results.push_back(currentCenter);
    VertexIdx lastCenter = vertexIdToStartWith;
    std::span<const VertexIdx> subConnections = csr.neighborsOf(currentCenter);
    while (!subConnections.empty()) {
      if (subConnections.size() == 1) {
        break;
      }
      RUNTIME_EXP_IFN(
        subConnections.size() == 2,
        "Failed to align all atoms on one strand, as a functionality of " +
          std::to_string(subConnections.size()) +
          " was found and 1 or 2 expected.");

      const size_t subConnectionDirection =
        (subConnections[0] == lastCenter) ? 1 : 0;
      if (subConnections[subConnectionDirection] == vertexIdToStartWith) {
        loopFound = true;
        break;
      }
      lastCenter = currentCenter;
      currentCenter = subConnections[subConnectionDirection];
      results.push_back(currentCenter);
      subConnections = csr.neighborsOf(currentCenter);
    }
    if (loopFound) {
      assert(this->type_ == MoleculeType::UNDEFINED ||
             this->type_ == MoleculeType::PRIMARY_LOOP);
      break;
    }
  }

  RUNTIME_EXP_IFN(results.size() == nrOfAtoms,
                  "Failed to align all atoms on one strand: Lined up " +
                    std::to_string(results.size()) + " instead of " +
                    std::to_string(nrOfAtoms) + " atoms.");

  if (closeLoop && loopFound) {
    results.push_back(results[0]);
  }

  return results;
}

std::vector<Atom>
Molecule::getAtomsLinedUp(const int crossLinkerType,
                          const bool assumedCoordinates,
                          const bool closeLoop) const
{
  const std::vector<VertexIdx> vertices =
    this->getVerticesLinedUp(crossLinkerType, closeLoop);
  if (!assumedCoordinates) {
    std::vector<Atom> results;
    results.reserve(vertices.size());
    for (const VertexIdx localIdx : vertices) {
      results.push_back(this->getAtomByVertexIdx(localIdx));
    }
    return results;
  }

  const AtomTable& atoms = this->requireState().atoms;
  const Eigen::VectorXd coordinates =
    this->getAssumedVertexCoordinates(this->getBox(), vertices);
  std::vector<Atom> results;
  results.reserve(vertices.size());
  for (size_t i = 0; i < vertices.size(); ++i) {
    const VertexIdx gv = this->vertices_[vertices[i]];
    const Eigen::Index base = static_cast<Eigen::Index>(i) * 3;
    results.emplace_back(atoms.ids[gv],
                         static_cast<int>(atoms.types[gv]),
                         coordinates[base],
                         coordinates[base + 1],
                         coordinates[base + 2],
                         0,
                         0,
                         0);
  }
  return results;
}

Eigen::VectorXd
Molecule::getAssumedVertexCoordinates(const Box& box) const
{
  const size_t nV = this->vertices_.size();
  if (nV == 0) {
    return Eigen::VectorXd(0);
  }

  const AtomTable& atoms = this->requireState().atoms;
  const LocalCsr csr = this->buildLocalCsr(/*includeSelfLoops=*/false);
  return computeAssumedCoordinatesBfs(
    nV,
    box,
    [&csr](const VertexIdx v) -> std::span<const VertexIdx> {
      return csr.neighborsOf(v);
    },
    [this, &atoms](const VertexIdx v) -> Eigen::Vector3d {
      return atoms.position(this->vertices_[v]);
    });
}

Eigen::VectorXd
Molecule::getAssumedVertexCoordinates(
  const Box& box,
  const std::span<const VertexIdx> localVertices) const
{
  if (localVertices.empty()) {
    return Eigen::VectorXd(0);
  }
  const UniverseState& st = this->requireState();
  std::vector<VertexIdx> globalVertices;
  globalVertices.reserve(localVertices.size());
  for (const VertexIdx lv : localVertices) {
    this->validateLocalIndex(lv);
    globalVertices.push_back(this->vertices_[lv]);
  }
  return st.graph->computeAssumedCoordinatesForOrderedVertices(
    st.atoms.coords, box, globalVertices);
}

double
Molecule::computeTotalMass() const
{
  if (this->vertices_.empty()) {
    return 0.0;
  }
  const UniverseState& st = this->requireState();
  double totalWeight = 0.0;
  for (const VertexIdx gv : this->vertices_) {
    const int type = static_cast<int>(st.atoms.types[gv]);
    const std::map<int, double>::const_iterator it = st.massPerType.find(type);
    if (it != st.massPerType.end()) {
      totalWeight += it->second;
    }
  }
  return totalWeight;
}

std::vector<double>
Molecule::computeBondLengths() const
{
  std::vector<double> lengths;
  lengths.reserve(this->edges_.size());
  if (this->edges_.empty()) {
    return lengths;
  }
  const UniverseState& st = this->requireState();
  const AtomTable& atoms = st.atoms;
  const BondGraph& g = *st.graph;
  const Box& box = st.box;
  for (const EdgeIdx ge : this->edges_) {
    Eigen::Vector3d distance =
      atoms.position(g.edgeTo[ge]) - atoms.position(g.edgeFrom[ge]);
    box.handlePBC(distance);
    lengths.push_back(distance.norm());
  }
  return lengths;
}

double
Molecule::computeTotalLength() const
{
  const std::vector<double> bondLens = this->computeBondLengths();
  return std::accumulate(bondLens.begin(), bondLens.end(), 0.0);
}

Eigen::Vector3d
Molecule::computeEndToEndVector() const
{
  if (this->getNrOfAtoms() < 2) {
    return Eigen::Vector3d::Zero();
  }

  const std::vector<Atom> endNodes = this->getChainEnds();
  if (endNodes.size() == 2) {
    return endNodes[0].vectorToUnwrapped(endNodes[1], this->getBox());
  }

  throw std::runtime_error(
    "Cannot compute end-to-end vector for Molecule with " +
    std::to_string(endNodes.size()) + " end(s) in molecule " + this->getKey() +
    ".");
}

double
Molecule::computeEndToEndDistance() const
{
  return this->computeEndToEndVector().norm();
}

Eigen::Vector3d
Molecule::computeEndToEndVectorWithDerivedImageFlags(
  const int crossLinkerType) const
{
  const std::vector<VertexIdx> vertices =
    this->getVerticesLinedUp(crossLinkerType, /*closeLoop=*/true);
  if (vertices.size() <= 1) {
    return Eigen::Vector3d::Zero();
  }

  const Eigen::VectorXd coordinates =
    this->getAssumedVertexCoordinates(this->getBox(), vertices);

  const Eigen::Vector3d distance =
    coordinates.segment<3>(
      static_cast<Eigen::Index>(3 * (vertices.size() - 1))) -
    coordinates.segment<3>(0);
  if (vertices.front() == vertices.back() && distance.norm() < 1e-10) {
    return Eigen::Vector3d::Zero();
  }

  return distance;
}

double
Molecule::computeEndToEndDistanceWithDerivedImageFlags(
  const int crossLinkerType) const
{
  return this->computeEndToEndVectorWithDerivedImageFlags(crossLinkerType)
    .norm();
}

double
Molecule::computeSquaredRadiusOfGyration() const
{
  const size_t nAtoms = this->vertices_.size();
  if (nAtoms == 0) {
    return 0.0;
  }

  const UniverseState& st = this->requireState();
  if (st.massPerType.empty()) {
    throw std::runtime_error(
      "Cannot compute radius of gyration without masses.");
  }

  const AtomTable& atoms = st.atoms;
  const Box& box = st.box;
  // Throws if a mass is missing, i.e., must not happen in the parallel loops
  Eigen::VectorXd masses(static_cast<Eigen::Index>(nAtoms));
  std::ranges::transform(
    this->vertices_, masses.begin(), [&](const VertexIdx gv) {
      return massOfType(st.massPerType, static_cast<int>(atoms.types[gv]));
    });

  double sumX = 0.0;
  double sumY = 0.0;
  double sumZ = 0.0;
  double totalMass = 0.0;

#ifdef OPENMP_FOUND
#pragma omp parallel for reduction(                                            \
    + : sumX, sumY, sumZ, totalMass) if (nAtoms > 500)
#endif
  for (size_t i = 0; i < nAtoms; ++i) {
    const VertexIdx gv = this->vertices_[i];
    const double mass = masses[static_cast<Eigen::Index>(i)];
    const Eigen::Vector3d pos = atoms.unwrappedPosition(gv, box);
    sumX += mass * pos[0];
    sumY += mass * pos[1];
    sumZ += mass * pos[2];
    totalMass += mass;
  }

  if (totalMass <= 0.0) {
    throw std::runtime_error(
      "Cannot compute radius of gyration with non-positive total mass.");
  }

  const Eigen::Vector3d centerOfMass(
    sumX / totalMass, sumY / totalMass, sumZ / totalMass);
  const double invTotalMass = 1.0 / totalMass;

  double rg2 = 0.0;
#ifdef OPENMP_FOUND
#pragma omp parallel for reduction(+ : rg2) if (nAtoms > 500)
#endif
  for (size_t i = 0; i < nAtoms; ++i) {
    const VertexIdx gv = this->vertices_[i];
    const double mass = masses[static_cast<Eigen::Index>(i)];
    const Eigen::Vector3d diff =
      atoms.unwrappedPosition(gv, box) - centerOfMass;
    rg2 += invTotalMass * mass * diff.squaredNorm();
  }

  return rg2;
}

double
Molecule::computeSquaredRadiusOfGyrationWithDerivedImageFlags() const
{
  const std::vector<VertexIdx> vertices = this->getVerticesLinedUp();
  if (vertices.size() <= 1) {
    return 0.0;
  }

  const UniverseState& st = this->requireState();
  if (st.massPerType.empty()) {
    throw std::runtime_error(
      "Cannot compute radius of gyration without masses.");
  }

  const AtomTable& atoms = st.atoms;
  const Eigen::VectorXd assumedCoordinates =
    this->getAssumedVertexCoordinates(st.box, vertices);

  const Eigen::Index nVertices = static_cast<Eigen::Index>(vertices.size());
  Eigen::VectorXd masses(nVertices);
  std::ranges::transform(
    vertices, masses.begin(), [&](const VertexIdx localIdx) {
      return massOfType(
        st.massPerType,
        static_cast<int>(atoms.types[this->vertices_[localIdx]]));
    });
  const double totalMass = masses.sum();
  if (totalMass <= 0.0) {
    throw std::runtime_error(
      "Cannot compute radius of gyration with non-positive total mass.");
  }

  const auto positions = assumedCoordinates.reshaped(3, nVertices);
  const Eigen::Vector3d centerOfMass = (positions * masses) / totalMass;
  return (positions.colwise() - centerOfMass)
           .colwise()
           .squaredNorm()
           .dot(masses) /
         totalMass;
}

Eigen::Vector3d
Molecule::getOverallBondSum(const int crossLinkerType,
                            const bool closeLoop) const
{
  const std::vector<VertexIdx> alignedVertices =
    this->getVerticesLinedUp(crossLinkerType, closeLoop);
  if (alignedVertices.size() <= 1) {
    return Eigen::Vector3d::Zero();
  }
  const Box& box = this->getBox();
  const Eigen::VectorXd alignedCoordinates =
    this->getAssumedVertexCoordinates(box, alignedVertices);
  const Eigen::Index nBonds =
    static_cast<Eigen::Index>(alignedVertices.size()) - 1;
  Eigen::VectorXd distances =
    alignedCoordinates.tail(3 * nBonds) - alignedCoordinates.head(3 * nBonds);
  box.handlePBC(distances);
  return distances.reshaped(3, nBonds).rowwise().sum();
}

Eigen::Vector3d
Molecule::getOverallBondSumFromTo(const AtomId atomIdFrom,
                                  const AtomId atomIdTo,
                                  const int crossLinkerType,
                                  const bool requireOrder) const
{
  const VertexIdx vertexIdFrom = this->getIdxByAtomId(atomIdFrom);
  const VertexIdx vertexIdTo = this->getIdxByAtomId(atomIdTo);
  const std::vector<VertexIdx> alignedVertices =
    this->getVerticesLinedUp(crossLinkerType, true);

  if (vertexIdFrom == vertexIdTo && alignedVertices.size() == 1) {
    return Eigen::Vector3d::Zero();
  }

  const Box& box = this->getBox();
  const Eigen::VectorXd alignedCoordinates =
    this->getAssumedVertexCoordinates(box, alignedVertices);
  Eigen::Vector3d result = Eigen::Vector3d::Zero();
  bool recording = false;
  for (size_t i = 0; i < alignedVertices.size(); ++i) {
    if (recording) {
      Eigen::Vector3d distance =
        alignedCoordinates.segment<3>(static_cast<Eigen::Index>(i * 3)) -
        alignedCoordinates.segment<3>(static_cast<Eigen::Index>((i - 1) * 3));
      box.handlePBC(distance);
      result += distance;

      if ((alignedVertices[i] == vertexIdFrom && !requireOrder) ||
          alignedVertices[i] == vertexIdTo) {
        return result * (alignedVertices[i] == vertexIdTo ? 1.0 : -1.0);
      }
    }

    if (alignedVertices[i] == vertexIdFrom ||
        (alignedVertices[i] == vertexIdTo && !requireOrder)) {
      recording = true;
    }
  }

  SHOULD_NOT_REACH_HERE(
    "Did not find both vertices (" + std::to_string(vertexIdFrom) + " and " +
    std::to_string(vertexIdTo) +
    ") to compute overall bond sum for in molecule " +
    pylimer_tools::utils::join(
      alignedVertices.begin(), alignedVertices.end(), std::string(", ")) +
    "." + (requireOrder ? " Order of atoms is required." : ""));
}

size_t
Molecule::getNrOfBondsFromTo(const AtomId atomIdFrom,
                             const AtomId atomIdTo,
                             const int crossLinkerType,
                             const bool requireOrder) const
{
  const std::vector<VertexIdx> alignedVertices =
    this->getVerticesLinedUp(crossLinkerType, true);
  const VertexIdx vertexIdFrom = this->getIdxByAtomId(atomIdFrom);
  const VertexIdx vertexIdTo = this->getIdxByAtomId(atomIdTo);
  if (vertexIdFrom == vertexIdTo && alignedVertices.size() == 1) {
    return 0;
  }
  bool recording = false;
  size_t result = 0;
  for (const VertexIdx alignedVertex : alignedVertices) {
    if (recording) {
      result += 1;

      if ((alignedVertex == vertexIdFrom && !requireOrder) ||
          alignedVertex == vertexIdTo) {
        return result;
      }
    }

    if (alignedVertex == vertexIdFrom ||
        (alignedVertex == vertexIdTo && !requireOrder)) {
      recording = true;
    }
  }

  SHOULD_NOT_REACH_HERE(
    "Did not find both vertices (" + std::to_string(vertexIdFrom) + " and " +
    std::to_string(vertexIdTo) + ") to count bonds between in molecule " +
    pylimer_tools::utils::join(
      alignedVertices.begin(), alignedVertices.end(), std::string(", ")) +
    "." + (requireOrder ? " Order of atoms is required." : ""));
}

} // namespace pylimer_tools::entities
