#include "Molecule.h"
#include "../utils/GraphUtils.h"
#include "../utils/StringUtils.h"
#include "Atom.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cassert>
#include <charconv>
#include <iostream>
#include <numeric>
#include <utility>
extern "C"
{
#include <igraph/igraph.h>
}
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::entities {

Molecule::Molecule(const Box& parentBox,
                   const igraph_t* inGraph,
                   const MoleculeType type,
                   const std::map<int, double>& atomMassPerType)
{
  this->parent = parentBox;
  this->initializeFromGraph(inGraph);
  this->typeOfThisMolecule = type;
  this->massPerType = atomMassPerType;
};

Molecule::Molecule(const Box& parentBox,
                   igraph_t& graphToAdopt,
                   std::unordered_map<long int, long int>&& idToVertexIdx,
                   const MoleculeType type,
                   const std::map<int, double>& atomMassPerType,
                   const bool hasCustomAttributes)
  : parent(parentBox)
  , typeOfThisMolecule(type)
  , size(static_cast<int>(igraph_vcount(&graphToAdopt)))
  , keyInitialized(false)
  , massPerType(atomMassPerType)
  , atomIdToVertexIdx(std::move(idToVertexIdx))
{
  this->adoptGraph(graphToAdopt);
  this->atomsHaveCustomAttributes = hasCustomAttributes;
}

void
Molecule::clearCaches() const
{
  this->keyInitialized = false;
  this->key.clear();
}

/**
 * @brief Utility method to initialise the molecule, reading all info from the
 * graph
 *
 * @param inGraph
 */
void
Molecule::initializeFromGraph(const igraph_t* inGraph)
{
  GraphMutator mutator = this->getMutableGraph();
  igraph_destroy(mutator);
  igraph_copy(mutator, inGraph);
  this->size = static_cast<int>(igraph_vcount(mutator));
  // construct atomIdToVertexIdx map; key is computed lazily in getKey()
  if (!igraph_cattribute_has_attr(mutator, IGRAPH_ATTRIBUTE_VERTEX, "id")) {
    throw std::runtime_error("Molecule's graph does not have attribute id");
  }
  igraph_vector_t allIds;
  igraph_vector_init(&allIds, this->size);
  if (igraph_cattribute_VANV(mutator, "id", igraph_vss_all(), &allIds)) {
    igraph_vector_destroy(&allIds);
    throw std::runtime_error(
      "Molecule's graph's attribute id is not accessible.");
  }
  std::vector<long int> ids;
  pylimer_tools::utils::igraphVectorTToStdVector(&allIds, ids);
  igraph_vector_destroy(&allIds);
  if (ids.empty() && this->size > 0) {
    throw std::runtime_error(
      "Molecule's graph's attribute id was not queried.");
  }
  this->atomIdToVertexIdx.clear();
  this->atomIdToVertexIdx.reserve(ids.size());
  for (size_t i = 0; i < ids.size(); ++i) {
    this->atomIdToVertexIdx[ids[i]] = static_cast<long int>(i);
  }
  this->key.clear();
  this->keyInitialized = false;
  // detect whether the graph has more than the standard attributes
  this->atomsHaveCustomAttributes = this->checkIfAtomsHaveCustomAttributes();
};

// rule of five:
Molecule::~Molecule() = default;

// copy constructor
Molecule::Molecule(const Molecule& src)
  : AtomGraphParent(src)
  , parent(src.parent)
  , typeOfThisMolecule(src.typeOfThisMolecule)
  , size(src.size)
  , key(src.key)
  , keyInitialized(src.keyInitialized)
  , massPerType(src.massPerType)
  , atomIdToVertexIdx(src.atomIdToVertexIdx)
{
}

// move constructor
Molecule::Molecule(Molecule&& other) noexcept
  : AtomGraphParent(std::move(other))
  , parent(other.parent)
  , typeOfThisMolecule(other.typeOfThisMolecule)
  , size(other.size)
  , key(std::move(other.key))
  , keyInitialized(other.keyInitialized)
  , massPerType(std::move(other.massPerType))
  , atomIdToVertexIdx(std::move(other.atomIdToVertexIdx))
{
  other.clearCaches();
  other.size = 0;
}

// copy/move assignment operator
Molecule&
Molecule::operator=(Molecule src)
{
  std::swap(this->parent, src.parent);
  std::swap(this->typeOfThisMolecule, src.typeOfThisMolecule);
  std::swap(this->atomsHaveCustomAttributes, src.atomsHaveCustomAttributes);
  std::swap(this->size, src.size);
  std::swap(this->key, src.key);
  std::swap(this->keyInitialized, src.keyInitialized);
  std::swap(this->massPerType, src.massPerType);
  std::swap(this->atomIdToVertexIdx, src.atomIdToVertexIdx);
  this->swapGraph(src);

  return *this;
};

// other operators
bool
Molecule::operator==(const Molecule& ref) const
{
  igraph_t difference;
  igraph_difference(&difference, &this->getGraph(), &ref.getGraph());
  igraph_integer_t ecount = igraph_ecount(&difference);
  igraph_destroy(&difference);
  if (ecount != 0) {
    return false;
  }
  std::vector<Atom> thisAtoms = this->getAtoms();
  std::vector<Atom> otherAtoms = ref.getAtoms();
  if (thisAtoms.size() != otherAtoms.size()) {
    return false;
  }
  for (size_t i = 0; i < otherAtoms.size(); ++i) {
    if (thisAtoms[i] != otherAtoms[i]) {
      return false;
    }
  }
  return this->massPerType == ref.massPerType &&
         this->typeOfThisMolecule == ref.typeOfThisMolecule &&
         this->parent == ref.parent;
}

std::vector<double>
Molecule::computeBondLengths() const
{
  return AtomGraphParent::computeBondLengths(this->parent);
}

double
Molecule::computeTotalLength() const
{
  const std::vector<double> bondLens = this->computeBondLengths();
  return std::accumulate(bondLens.begin(), bondLens.end(), 0.0);
}

double
Molecule::computeEndToEndDistance() const
{
  return this->computeEndToEndVector().norm();
}

Eigen::Vector3d
Molecule::computeEndToEndVector() const
{
  if (this->getNrOfAtoms() < 2) {
    return Eigen::Vector3d::Zero();
  }

  std::vector<Atom> endNodes = this->getChainEnds();

  // we only compute an end-to-end distance if we have exactly two ends.
  // this is clearly not optimal, but at least unambiguous
  if (endNodes.size() == 2) {
    // TODO: this is more intensive than needed
    // check whether the compiler optimizes this or not
    const Atom& atom1 = endNodes[0];
    const Atom& atom2 = endNodes[1];
    return atom1.vectorToUnwrapped(atom2, this->parent);
  }

  throw std::runtime_error(
    "Cannot compute end-to-end vector for Molecule with " +
    std::to_string(endNodes.size()) + " end(s) in molecule " + this->getKey() +
    ".");
}

double
Molecule::computeEndToEndDistanceWithDerivedImageFlags(
  const int crossLinkerType) const
{
  return this->computeEndToEndVectorWithDerivedImageFlags(crossLinkerType)
    .norm();
}

Eigen::Vector3d
Molecule::computeEndToEndVectorWithDerivedImageFlags(
  const int crossLinkerType) const
{
  const std::vector<igraph_integer_t> vertices =
    this->getVerticesLinedUp(crossLinkerType, /*closeLoop=*/true);
  if (vertices.empty() || vertices.size() == 1) {
    return Eigen::Vector3d::Zero();
  }

  Eigen::VectorXd coordinates =
    Eigen::VectorXd(static_cast<Eigen::Index>(vertices.size() * 3));
  this->getAssumedVertexCoordinates(coordinates, this->parent, vertices);

  Eigen::Vector3d distance =
    coordinates.segment(static_cast<Eigen::Index>(3 * (vertices.size() - 1)),
                        3) -
    coordinates.segment(0, 3);
  // For closed loops within the same periodic box, floating-point accumulation
  // along the loop can leave ~1e-15 residual; clamp to exact zero so
  // non-winding primary loops are excluded consistently.
  if (vertices.front() == vertices.back() && distance.norm() < 1e-10) {
    return Eigen::Vector3d::Zero();
  }

  return distance;
}

/**
 * @brief compute the weight of this molecule
 *
 * @return double the total weight
 */
double
Molecule::computeTotalMass() const
{
  const std::vector<int> presentTypes = this->getPropertyValues<int>("type");
  const double totalWeight = std::accumulate(
    presentTypes.begin(),
    presentTypes.end(),
    0.0,
    [&massPerType = this->massPerType](const double val, const int type) {
      const std::map<int, double>::const_iterator it = massPerType.find(type);
      return val + (it != massPerType.end() ? it->second : 0.0);
    });
  return totalWeight;
}

long int
Molecule::getAtomIdByIdx(const igraph_integer_t vertexId) const
{
  return static_cast<long int>(VAN(&this->getGraph(), "id", vertexId));
};

igraph_integer_t
Molecule::getIdxByAtomId(const long int atomId) const
{
  if (!pylimer_tools::utils::map_has_key(this->atomIdToVertexIdx, atomId)) {
    throw std::invalid_argument("Molecule cannot return vertex idx of this "
                                "atom: an atom with this id (" +
                                std::to_string(atomId) + ") does not exist");
  }
  return this->atomIdToVertexIdx.at(atomId);
};

bool
Molecule::containsAtom(const Atom& atom) const
{
  if (!pylimer_tools::utils::map_has_key(this->atomIdToVertexIdx,
                                         atom.getId())) {
    return false;
  }
  return this->getAtomByVertexIdx(this->getIdxByAtomId(atom.getId())) == atom;
}

/**
 * @brief Get the nr of atoms in the molecule
 *
 * @return int
 */
int
Molecule::getLength() const
{
  return this->size;
};

/**
 * @brief Get the nr of atoms in the molecule
 *
 * @return int
 */
int
Molecule::getNrOfAtoms() const
{
  return this->size;
  // return this->getNrOfVertices();
}

int
Molecule::getNrOfBonds() const
{
  return this->getNrOfEdges();
}

/**
 * @brief Get the type of the molecule
 *
 * @return MoleculeType
 */
MoleculeType
Molecule::getType() const
{
  return this->typeOfThisMolecule;
};

const Box&
Molecule::getBox() const
{
  return this->parent;
}

double
Molecule::computeRadiusOfGyration() const
{
  double meanX = 0.0, meanY = 0.0, meanZ = 0.0;
  // would be faster to just query the attributes.
  // But the OOP interface is just too tempting
  // as long as there are no external additional performance demands
  std::vector<Atom> allAtoms = this->getAtoms();
  if (allAtoms.empty()) {
    return 0.0;
  }
  double multiplier = 1. / static_cast<double>(allAtoms.size());
  double totalMass = 0.0;

  if (this->massPerType.empty()) {
    throw std::runtime_error(
      "Cannot compute radius of gyration without masses.");
  }

  // TODO: might want to use the raw values, use std::accumulate or
  // std::reduce
#pragma omp parallel for reduction(                                            \
    + : meanX, meanY, meanZ, totalMass) if (allAtoms.size() > 500)
  for (const Atom& a : allAtoms) {
    meanX += this->massPerType.at(a.getType()) * a.getUnwrappedX(this->parent);
    // meanNx += a.getNX();
    meanY += this->massPerType.at(a.getType()) * a.getUnwrappedY(this->parent);
    // meanNy += a.getNY();
    meanZ += this->massPerType.at(a.getType()) * a.getUnwrappedZ(this->parent);
    // meanNz += a.getNZ();
    totalMass += this->massPerType.at(a.getType());
  }

  Atom virtualCenterAtom = Atom(
    0, 0, meanX * multiplier, meanY * multiplier, meanZ * multiplier, 0, 0, 0);

  double correctingFactor = 1. / totalMass;

  // reduce to the mean
  auto innerReduction = [&virtualCenterAtom,
                         correctingFactor,
                         &massPerType = this->massPerType,
                         box = this->parent](const double val,
                                             const Atom a) -> double {
    double dist = a.distanceToUnwrapped(virtualCenterAtom, box);
    return val + (correctingFactor * massPerType.at(a.getType()) * dist * dist);
  };
  double Rg2 =
    std::accumulate(allAtoms.begin(), allAtoms.end(), 0., innerReduction);

  return Rg2;
}

double
Molecule::computeRadiusOfGyrationWithDerivedImageFlags() const
{
  const std::vector<igraph_integer_t> vertices = this->getVerticesLinedUp();
  if (vertices.size() == 0 || vertices.size() == 1) {
    return 0.0;
  }

  if (this->massPerType.empty()) {
    throw std::runtime_error(
      "Cannot compute radius of gyration without masses.");
  }

  double multiplier = 1. / (static_cast<double>(vertices.size()));

  // compute the mean position based on the
  // image flags of the first atom
  // Atom lastAtom = this->getAtomByVertexIdx(vertices[0]);
  std::vector<int> atomTypes = this->getPropertyValues<int>("type", vertices);
  Eigen::VectorXd assumedCoordinates =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(vertices.size() * 3));
  this->getAssumedVertexCoordinates<Eigen::VectorXd>(
    assumedCoordinates, this->parent, vertices);
  double totalMass = 0.0;
  Eigen::Vector3d meanCoords = Eigen::Vector3d::Zero();
  // find mean position
  for (size_t i = 0; i < vertices.size(); ++i) {
    double localMultiplier = multiplier * this->massPerType.at(atomTypes[i]);

    totalMass += this->massPerType.at(atomTypes[i]);
    meanCoords += localMultiplier * assumedCoordinates.segment(
                                      static_cast<Eigen::Index>(3 * i), 3);
  }

  // use it to compute the r_g
  double Rg2 = 0.0;

  multiplier = 1. / totalMass;
  for (size_t i = 0; i < vertices.size(); ++i) {
    double localMultiplier = multiplier * this->massPerType.at(atomTypes[i]);
    Eigen::Vector3d distanceFromMean =
      assumedCoordinates.segment(static_cast<Eigen::Index>(3 * i), 3) -
      meanCoords;
    Rg2 += localMultiplier * distanceFromMean.squaredNorm();
  }

  return Rg2;
};

const std::string&
Molecule::getKey() const
{
  if (!this->keyInitialized) {
    std::vector<long int> ids;
    ids.reserve(this->atomIdToVertexIdx.size());
    for (const std::pair<const long int, long int>& entry :
         this->atomIdToVertexIdx) {
      ids.push_back(entry.first);
    }
    std::sort(ids.begin(), ids.end());
    this->key.clear();
    this->key.reserve(ids.size() * 8);
    char buf[32];
    for (size_t i = 0; i < ids.size(); ++i) {
      if (i > 0) {
        this->key.push_back('-');
      }
      const std::to_chars_result res =
        std::to_chars(buf, buf + sizeof(buf), ids[i]);
      this->key.append(buf, res.ptr);
    }
    this->keyInitialized = true;
  }
  return this->key;
}

std::vector<Atom>
Molecule::getAtoms() const
{
  std::vector<Atom> results;
  const size_t nrOfAtoms = static_cast<size_t>(this->getNrOfAtoms());
  results.reserve(nrOfAtoms);
  for (size_t i = 0; i < nrOfAtoms; ++i) {
    results.push_back(
      this->getAtomByVertexIdx(static_cast<igraph_integer_t>(i)));
  }

  return results;
};

/**
 * @brief Get the atoms at the end of each chain, and/or, in case of a primary
 * loop, two times the crosslink.
 *
 * This method does not handle branched structures.
 *
 * @param crossLinkerType
 * @return std::vector<Atom, Atom>
 */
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
    } else {
      return { this->getAtomByVertexIdx(0) };
    }
  }
  std::vector<pylimer_tools::entities::Atom> endsOfChain =
    this->getAtomsOfDegree(1);

  if (this->getType() == MoleculeType::PRIMARY_LOOP ||
      ((endsOfChain.size() == 1 || endsOfChain.size() == 0) &&
       this->getType() == MoleculeType::UNDEFINED)) {
    std::vector<pylimer_tools::entities::Atom> crossLinks =
      this->getAtomsOfType(crossLinkerType);
    if (crossLinks.empty()) {
      // can happen e.g. in "free" primary loops.
      // we could alternatively select a random atom,
      // e.g. the one with the lowest id
      return {};
    }
    // otherwise, primary loop,
    // but with crosslink, which will be the start of the loop.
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
                    std::to_string(this->getType()) +
                    " as atoms of degree 1, but found " +
                    std::to_string(endsOfChain.size()) +
                    " atoms with degree 1 in molecule " + this->getKey() + ".");
  if (endsOfChain[0].getId() > endsOfChain[1].getId()) {
    return { endsOfChain[1], endsOfChain[0] };
  }
  return { endsOfChain[0], endsOfChain[1] };
}

/**
 * @brief Get the overall offset in terms of boxes (for PBC)
 *
 * The offset is computed as if computing the vector of the first to the last
 * atom (coords of last minus coords of first).
 *
 * NOTE: even for primary loops, it is possible that this is not equal to
 * zero.
 * @param crossLinkerType
 * @param closeLoop
 * @return Eigen::Vector3d
 */
Eigen::Vector3d
Molecule::getOverallBondSum(const int crossLinkerType,
                            const bool closeLoop) const
{
  std::vector<igraph_integer_t> alignedVertices =
    this->getVerticesLinedUp(crossLinkerType, closeLoop);
  Eigen::VectorXd alignedCoordinates = Eigen::VectorXd::Zero(
    static_cast<Eigen::Index>(3 * alignedVertices.size()));
  this->getAssumedVertexCoordinates(
    alignedCoordinates, this->parent, alignedVertices);
  Eigen::Vector3d result = Eigen::Vector3d::Zero();
  for (Eigen::Index i = 1;
       i < static_cast<Eigen::Index>(alignedVertices.size());
       ++i) {
    Eigen::Vector3d distance = alignedCoordinates.segment(i * 3, 3) -
                               alignedCoordinates.segment((i - 1) * 3, 3);
    this->parent.handlePBC(distance);
    result += distance;
  }
  return result;
};

/**
 * @brief Get the overall offset in terms of boxes (for PBC)
 *
 * The offset is computed as if computing the vector of the first to the last
 * atom (coords of last minus coords of first).
 *
 * NOTE: even for primary loops, it is possible that this is not equal to
 * zero.
 * @param atomIdFrom
 * @param atomIdTo
 * @param crossLinkerType
 * @param requireOrder
 * @return Eigen::Vector3d
 */
Eigen::Vector3d
Molecule::getOverallBondSumFromTo(const size_t atomIdFrom,
                                  const size_t atomIdTo,
                                  const int crossLinkerType,
                                  const bool requireOrder) const
{
  igraph_integer_t vertexIdFrom =
    this->atomIdToVertexIdx.at(static_cast<long int>(atomIdFrom));
  igraph_integer_t vertexIdTo =
    this->atomIdToVertexIdx.at(static_cast<long int>(atomIdTo));
  std::vector<igraph_integer_t> alignedVertices =
    this->getVerticesLinedUp(crossLinkerType, true);

  if (vertexIdFrom == vertexIdTo && alignedVertices.size() == 1) {
    return Eigen::Vector3d::Zero();
  }

  Eigen::VectorXd alignedCoordinates = Eigen::VectorXd::Zero(
    static_cast<Eigen::Index>(3 * alignedVertices.size()));
  this->getAssumedVertexCoordinates(
    alignedCoordinates, this->parent, alignedVertices);
  Eigen::Vector3d result = Eigen::Vector3d::Zero();
  bool recording = false;
  for (size_t i = 0; i < alignedVertices.size(); ++i) {
    if (recording) {
      Eigen::Vector3d distance =
        alignedCoordinates.segment(static_cast<Eigen::Index>(i * 3), 3) -
        alignedCoordinates.segment(static_cast<Eigen::Index>((i - 1) * 3), 3);
      this->parent.handlePBC(distance);
      result += distance;

      if ((alignedVertices[i] == vertexIdFrom && !requireOrder) ||
          alignedVertices[i] == vertexIdTo) {
        return result * (alignedVertices[i] == vertexIdFrom ? -1. : 1.);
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
};

size_t
Molecule::getNrOfBondsFromTo(const size_t atomIdFrom,
                             const size_t atomIdTo,
                             const int crossLinkerType,
                             const bool requireOrder) const
{
  std::vector<igraph_integer_t> alignedVertices =
    this->getVerticesLinedUp(crossLinkerType, true);
  const igraph_integer_t vertexIdFrom =
    this->atomIdToVertexIdx.at(static_cast<long int>(atomIdFrom));
  const igraph_integer_t vertexIdTo =
    this->atomIdToVertexIdx.at(static_cast<long int>(atomIdTo));
  bool recording = false;
  size_t result = 0;
  for (igraph_integer_t alignedVertex : alignedVertices) {
    if (recording) {
      result += 1;

      if ((alignedVertex == vertexIdFrom && !requireOrder) ||
          alignedVertex == vertexIdTo) {
        return result;
      }
    }

    if (alignedVertex == static_cast<igraph_integer_t>(vertexIdFrom) ||
        (alignedVertex == static_cast<igraph_integer_t>(vertexIdTo) &&
         !requireOrder)) {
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

/**
 * @brief Get the ids of the vertices in order of the chain, starting from one
 * end to the other
 *
 * @param crossLinkerType
 * @param closeLoop
 * @return std::vector<long int>
 */
std::vector<igraph_integer_t>
Molecule::getVerticesLinedUp(const int crossLinkerType,
                             const bool closeLoop) const
{
  std::vector<igraph_integer_t> results;
  const size_t nrOfAtoms = static_cast<size_t>(this->getNrOfAtoms());
  results.reserve(nrOfAtoms);

  if (nrOfAtoms == 1) {
    results.push_back(0);
    return results;
  }
  if (nrOfAtoms == 0) {
    return results;
  }

  std::vector<Atom> chainEnds = this->getChainEnds(crossLinkerType);
  long int vertexIdToStartWith = 0;
  // chainEnds may be empty e.g. for "free" primary loops
  if (!chainEnds.empty()) {
    vertexIdToStartWith = this->getIdxByAtomId(chainEnds[0].getId());
  }

  std::vector<igraph_integer_t> connections =
    this->getVertexIdxsConnectedTo(vertexIdToStartWith);
  results.push_back(vertexIdToStartWith);
  bool loopFound = false;
  for (long int connection : connections) {
    long int currentCenter = connection;
    results.push_back(currentCenter);
    long int lastCenter = vertexIdToStartWith;
    std::vector<igraph_integer_t> subConnections =
      this->getVertexIdxsConnectedTo(currentCenter);
    while (subConnections.size() > 0) {
      if (subConnections.size() == 1) {
        break;
      }
      // we assume a functionality of 2 for ordinary strands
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
      subConnections = this->getVertexIdxsConnectedTo(currentCenter);
    }
    if (loopFound) {
      assert(this->getType() == MoleculeType::UNDEFINED ||
             this->getType() == MoleculeType::PRIMARY_LOOP);
      break;
    }
  }

  RUNTIME_EXP_IFN(static_cast<int>(results.size()) == this->getNrOfAtoms(),
                  "Failed to align all atoms on one strand: Lined up " +
                    std::to_string(results.size()) + " instead of " +
                    std::to_string(this->getNrOfAtoms()) + " atoms.");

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
  std::vector<igraph_integer_t> vertices =
    this->getVerticesLinedUp(crossLinkerType, closeLoop);
  if (!assumedCoordinates) {
    return this->verticesToAtoms(vertices);
  } else {
    std::vector<pylimer_tools::entities::Atom> results;
    results.reserve(vertices.size());
    std::vector<double> coordinates =
      pylimer_tools::utils::initializeWithValue(vertices.size() * 3, 0.0);
    this->getAssumedVertexCoordinates<std::vector<double>>(
      coordinates, this->parent, vertices);
    for (size_t i = 0; i < vertices.size(); ++i) {
      long int vertex = vertices[i];
      results.push_back(pylimer_tools::entities::Atom(
        this->getAtomIdByIdx(vertex),
        this->getPropertyValue<int>("type", vertex),
        coordinates[3 * i],
        coordinates[3 * i + 1],
        coordinates[3 * i + 2],
        0,
        0,
        0));
    }
    return results;
  }
};

} // namespace pylimer_tools::entities
