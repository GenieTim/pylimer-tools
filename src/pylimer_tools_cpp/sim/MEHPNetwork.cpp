#include "MEHPNetwork.h"
#include "MEHPNetworkInternal.h"

#include "../calc/UniverseStats.h"
#include "../topo/Decomposition.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cmath>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace pylimer_tools::sim::mehp {

using detail::computeSpringStiffness;
using detail::getNrOfInteriorAtoms;

namespace {

  /**
   * @brief Vectorized, negated `MEHPNetwork::distanceIsWithinTolerance()` of
   * one distance per spring. Springs without links are never beyond.
   */
  Eigen::ArrayXb findSpringsBeyondTolerance(const MEHPNetwork& net,
                                            const Eigen::ArrayXd& distances,
                                            const double tolerance)
  {
    return net.springIndexA >= 0 && net.springIndexB >= 0 &&
           !(distances <= tolerance * net.springContourLength.array().max(1.0));
  }

  /**
   * @brief Determine strand activity mask from a per-spring boolean activity
   * mask, requiring active tension at both strand ends and rejecting dangling
   * ends.
   */
  Eigen::ArrayXb computeActiveStrandsFromActiveSprings(
    const MEHPNetwork& net,
    const Eigen::ArrayXb& activeSprings)
  {
    Eigen::ArrayXb result = Eigen::ArrayXb::Constant(
      static_cast<Eigen::Index>(net.nrOfStrands), false);

    auto areSameEntanglement = [&net](const size_t linkA,
                                      const size_t linkB) -> bool {
      if (linkA == linkB) {
        return true;
      }
      for (const size_t sIdx : net.strandIndicesOfLink[linkA]) {
        if (net.isEntanglementStrand(sIdx)) {
          const std::vector<size_t>& links = net.linkIndicesOfStrand[sIdx];
          if (links.size() == 2 && (links[0] == linkB || links[1] == linkB)) {
            return true;
          }
        }
      }
      return false;
    };

    for (size_t strandIdx = 0; strandIdx < net.nrOfStrands; ++strandIdx) {
      const std::vector<size_t>& strandSprings =
        net.springIndicesOfStrand[strandIdx];
      const std::vector<size_t>& strandLinks =
        net.linkIndicesOfStrand[strandIdx];
      if (strandSprings.empty()) {
        continue;
      }
      if (strandSprings.size() == 1) {
        result[static_cast<Eigen::Index>(strandIdx)] =
          activeSprings[static_cast<Eigen::Index>(strandSprings[0])];
        continue;
      }

      const bool anyActive =
        std::any_of(strandSprings.begin(),
                    strandSprings.end(),
                    [&activeSprings](const size_t spIdx) {
                      return activeSprings[static_cast<Eigen::Index>(spIdx)];
                    });
      if (!anyActive) {
        continue;
      }

      bool isActive0 =
        activeSprings[static_cast<Eigen::Index>(strandSprings.front())];
      bool isActiveN =
        activeSprings[static_cast<Eigen::Index>(strandSprings.back())];

      if (!isActive0 && strandLinks.size() >= 2) {
        const size_t crossLink0 = strandLinks[0];
        const size_t entLink0 = strandLinks[1];
        if (!net.linkIsEntanglement[static_cast<Eigen::Index>(crossLink0)] &&
            net.linkIsEntanglement[static_cast<Eigen::Index>(entLink0)]) {
          for (const size_t sOther : net.strandIndicesOfLink[crossLink0]) {
            if (sOther == strandIdx ||
                net.linkIndicesOfStrand[sOther].size() < 2) {
              continue;
            }
            if ((net.linkIndicesOfStrand[sOther][0] == crossLink0 &&
                 areSameEntanglement(net.linkIndicesOfStrand[sOther][1],
                                     entLink0)) ||
                (net.linkIndicesOfStrand[sOther].back() == crossLink0 &&
                 areSameEntanglement(
                   net.linkIndicesOfStrand
                     [sOther][net.linkIndicesOfStrand[sOther].size() - 2],
                   entLink0))) {
              isActive0 = true;
            }
          }
        }
      }

      if (!isActiveN && strandLinks.size() >= 2) {
        const size_t crossLinkN = strandLinks.back();
        const size_t entLinkN = strandLinks[strandLinks.size() - 2];
        if (!net.linkIsEntanglement[static_cast<Eigen::Index>(crossLinkN)] &&
            net.linkIsEntanglement[static_cast<Eigen::Index>(entLinkN)]) {
          for (const size_t sOther : net.strandIndicesOfLink[crossLinkN]) {
            if (sOther == strandIdx ||
                net.linkIndicesOfStrand[sOther].size() < 2) {
              continue;
            }
            if ((net.linkIndicesOfStrand[sOther][0] == crossLinkN &&
                 areSameEntanglement(net.linkIndicesOfStrand[sOther][1],
                                     entLinkN)) ||
                (net.linkIndicesOfStrand[sOther].back() == crossLinkN &&
                 areSameEntanglement(
                   net.linkIndicesOfStrand
                     [sOther][net.linkIndicesOfStrand[sOther].size() - 2],
                   entLinkN))) {
              isActiveN = true;
            }
          }
        }
      }

      if (!strandLinks.empty() && strandLinks.front() != strandLinks.back()) {
        if (net.strandIndicesOfLink[strandLinks.front()].size() == 1) {
          isActive0 = false;
        }
        if (net.strandIndicesOfLink[strandLinks.back()].size() == 1) {
          isActiveN = false;
        }
      }

      result[static_cast<Eigen::Index>(strandIdx)] = isActive0 && isActiveN;
    }

    return result;
  }

} // namespace

// =============================================================================
// Metadata Extraction & Averages
// =============================================================================

void
MEHPNetwork::extractUniverseMetadata(const pylimer_tools::entities::Universe& u)
{
  this->universeNrOfAtoms = u.getNrOfAtoms();
  if (u.getNrOfBonds() > 0) {
    const pylimer_tools::utils::BondLengthStats bondStats =
      pylimer_tools::calc::computeBondLengthStats(u);
    this->defaultBondLength = bondStats.meanBondLength;
    this->defaultR02 = bondStats.meanSquaredBondLength;
  } else {
    this->defaultBondLength = 0.0;
    this->defaultR02 = 1.0;
  }
  this->clusterSizes.clear();
  this->atomIdToClusterIdx.clear();

  if (this->universeNrOfAtoms == 0) {
    return;
  }

  const pylimer_tools::topo::ComponentDecomposition comps =
    pylimer_tools::topo::computeConnectedComponents(u.graph());
  this->clusterSizes = comps.compSizes;
  for (size_t linkIdx = 0; linkIdx < this->nrOfLinks; ++linkIdx) {
    const long int atomId =
      this->oldAtomIds[static_cast<Eigen::Index>(linkIdx)];
    if (atomId >= 0) {
      if (const std::optional<pylimer_tools::entities::VertexIdx> v =
            u.tryGetIdxByAtomId(
              static_cast<pylimer_tools::entities::AtomId>(atomId));
          v.has_value()) {
        this->atomIdToClusterIdx[atomId] = comps.compOfVertex[v.value()];
      }
    }
  }
}

void
MEHPNetwork::extractSelfMetadata()
{
  const double inferredAtoms = std::round(this->inferNrOfAtomsFromNetwork());
  this->universeNrOfAtoms = static_cast<size_t>(std::max(0.0, inferredAtoms));
  this->clusterSizes.clear();
  this->atomIdToClusterIdx.clear();

  if (this->universeNrOfAtoms == 0 || this->nrOfLinks == 0) {
    return;
  }

  std::vector<bool> linkVisited(this->nrOfLinks, false);
  std::vector<bool> strandVisited(this->nrOfStrands, false);
  std::vector<size_t> nodeLinks;

  for (size_t startLink = 0; startLink < this->nrOfLinks; ++startLink) {
    if (linkVisited[startLink] ||
        this->linkIsEntanglement[static_cast<Eigen::Index>(startLink)]) {
      continue;
    }

    const double clusterAtomCount = this->collectChemicalCluster(
      startLink, linkVisited, strandVisited, nodeLinks);
    for (const size_t linkIdx : nodeLinks) {
      const long int atomId =
        this->oldAtomIds[static_cast<Eigen::Index>(linkIdx)];
      if (atomId >= 0) {
        this->atomIdToClusterIdx[atomId] = this->clusterSizes.size();
      }
    }
    this->clusterSizes.push_back(
      static_cast<size_t>(std::max(0.0, std::round(clusterAtomCount))));
  }
}

double
MEHPNetwork::collectChemicalCluster(const size_t startLink,
                                    std::vector<bool>& linkVisited,
                                    std::vector<bool>& strandVisited,
                                    std::vector<size_t>& nodeLinks) const
{
  nodeLinks.clear();
  linkVisited[startLink] = true;
  nodeLinks.push_back(startLink);
  double nAtoms = 0.0;

  for (size_t head = 0; head < nodeLinks.size(); ++head) {
    const size_t currLink = nodeLinks[head];
    nAtoms +=
      static_cast<double>(1 + this->getNrOfOmittedAtomsAtLink(currLink));

    for (const size_t sIdx : this->strandIndicesOfLink[currLink]) {
      if (strandVisited[sIdx] || this->springIndicesOfStrand[sIdx].empty() ||
          this->isEntanglementStrand(sIdx)) {
        continue;
      }
      strandVisited[sIdx] = true;
      nAtoms +=
        this->strandContourLength[static_cast<Eigen::Index>(sIdx)] - 1.0;

      for (const size_t endLink : { this->linkIndicesOfStrand[sIdx].front(),
                                    this->linkIndicesOfStrand[sIdx].back() }) {
        if (!linkVisited[endLink] &&
            !this->linkIsEntanglement[static_cast<Eigen::Index>(endLink)]) {
          linkVisited[endLink] = true;
          nodeLinks.push_back(endLink);
        }
      }
    }
  }
  return nAtoms;
}

void
MEHPNetwork::omitAtomsAtLink(const size_t linkIdx, const size_t nrOfAtoms)
{
  const Eigen::Index lIdx = static_cast<Eigen::Index>(linkIdx);
  this->nrOfOmittedAtoms += nrOfAtoms;
  if (!this->linkIsEntanglement[lIdx]) {
    this->omittedAtomsAtNode[this->oldAtomIds[lIdx]] += nrOfAtoms;
  }
}

size_t
MEHPNetwork::getNrOfOmittedAtomsAtLink(const size_t linkIdx) const
{
  const std::unordered_map<long int, size_t>::const_iterator omitted =
    this->omittedAtomsAtNode.find(
      this->oldAtomIds[static_cast<Eigen::Index>(linkIdx)]);
  return (omitted != this->omittedAtomsAtNode.end()) ? omitted->second : 0;
}

void
MEHPNetwork::recordStrandBreaking(const std::vector<size_t>& springIndices)
{
  std::vector<bool> strandVisited(this->nrOfStrands, false);
  std::vector<size_t> endLinks;
  for (const size_t springIdx : springIndices) {
    const size_t strandIdx = static_cast<size_t>(
      this->strandIndexOfSpring[static_cast<Eigen::Index>(springIdx)]);
    // each strand only once; entanglements are not chemical bonds
    if (strandVisited[strandIdx] || this->isEntanglementStrand(strandIdx)) {
      continue;
    }
    strandVisited[strandIdx] = true;

    const size_t nrOfStrandAtoms = getNrOfInteriorAtoms(*this, strandIdx);
    const size_t endA = this->linkIndicesOfStrand[strandIdx].front();
    const size_t endB = this->linkIndicesOfStrand[strandIdx].back();
    // without knowledge of where it broke, half stays on either side
    this->omitAtomsAtLink(endA, nrOfStrandAtoms - nrOfStrandAtoms / 2);
    this->omitAtomsAtLink(endB, nrOfStrandAtoms / 2);
    for (const size_t endLink : { endA, endB }) {
      if (!this->linkIsEntanglement[static_cast<Eigen::Index>(endLink)]) {
        endLinks.push_back(endLink);
      }
    }
  }

  if (this->clusterSizes.empty() || endLinks.empty()) {
    return;
  }

  // collect the pieces of the clusters which had a strand break
  std::vector<bool> linkVisited(this->nrOfLinks, false);
  std::map<size_t, std::vector<std::pair<double, std::vector<size_t>>>> pieces;
  std::vector<size_t> nodeLinks;
  for (const size_t endLink : endLinks) {
    if (linkVisited[endLink]) {
      continue;
    }
    const std::unordered_map<long int, size_t>::const_iterator cluster =
      this->atomIdToClusterIdx.find(
        this->oldAtomIds[static_cast<Eigen::Index>(endLink)]);
    if (cluster == this->atomIdToClusterIdx.end()) {
      continue;
    }
    const double nAtoms = this->collectChemicalCluster(
      endLink, linkVisited, strandVisited, nodeLinks);
    pieces[cluster->second].emplace_back(nAtoms, std::move(nodeLinks));
  }

  // the largest piece keeps the cluster, the others become new ones
  for (auto& [clusterIdx, clusterPieces] : pieces) {
    std::stable_sort(
      clusterPieces.begin(),
      clusterPieces.end(),
      [](const auto& a, const auto& b) { return a.first > b.first; });
    for (size_t i = 1; i < clusterPieces.size(); ++i) {
      const size_t pieceSize = std::min(
        this->clusterSizes[clusterIdx],
        static_cast<size_t>(std::max(0.0, std::round(clusterPieces[i].first))));
      this->clusterSizes[clusterIdx] -= pieceSize;
      for (const size_t linkIdx : clusterPieces[i].second) {
        this->atomIdToClusterIdx[this->oldAtomIds[static_cast<Eigen::Index>(
          linkIdx)]] = this->clusterSizes.size();
      }
      this->clusterSizes.push_back(pieceSize);
    }
  }
}

double
MEHPNetwork::inferNrOfAtomsFromNetwork() const
{
  double nAtoms = static_cast<double>(this->nrOfNodes + this->nrOfOmittedAtoms);
  for (size_t s = 0; s < this->nrOfStrands; ++s) {
    if (!this->isEntanglementStrand(s)) {
      nAtoms += this->strandContourLength[static_cast<Eigen::Index>(s)] - 1.0;
    }
  }
  return nAtoms;
}

void
MEHPNetwork::recomputeMeanContourLengths()
{
  this->meanSpringContourLength =
    (this->nrOfSprings > 0 && this->springContourLength.size() > 0)
      ? this->springContourLength.mean()
      : 0.0;
  this->meanStrandContourLength =
    (this->nrOfStrands > 0 && this->strandContourLength.size() > 0)
      ? this->strandContourLength.mean()
      : 0.0;
}

// =============================================================================
// Vector, Length & Stress Evaluation
// =============================================================================

void
MEHPNetwork::evaluateSpringVectorsInto(const Eigen::VectorXd& u,
                                       const bool is2D,
                                       Eigen::VectorXd& outVectors) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(this->nrOfSprings);
  outVectors.resize(3 * nSpringsE);
  if (this->nrOfSprings == 0) {
    return;
  }

#pragma omp parallel for schedule(static) if (nSpringsE > kMinSpringsForOpenMP)
  for (Eigen::Index s = 0; s < nSpringsE; ++s) {
    const Eigen::Index idxA = static_cast<Eigen::Index>(this->springIndexA[s]);
    const Eigen::Index idxB = static_cast<Eigen::Index>(this->springIndexB[s]);
    if (idxA < 0 || idxB < 0) {
      outVectors.segment<3>(3 * s).setZero();
      continue;
    }
    outVectors.segment<3>(3 * s) =
      (this->coordinates.segment<3>(3 * idxB) + u.segment<3>(3 * idxB)) -
      (this->coordinates.segment<3>(3 * idxA) + u.segment<3>(3 * idxA)) +
      this->springBoxOffset.segment<3>(3 * s);
  }

  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(outVectors);
  }
  if (is2D) {
    outVectors.reshaped(3, nSpringsE).row(2).setZero();
  }
}

Eigen::VectorXd
MEHPNetwork::evaluateSpringVectors(const Eigen::VectorXd& u,
                                   const bool is2D) const
{
  Eigen::VectorXd vectors;
  this->evaluateSpringVectorsInto(u, is2D, vectors);
  return vectors;
}

Eigen::Vector3d
MEHPNetwork::evaluateSpringVector(const Eigen::VectorXd& u,
                                  const size_t springIdx,
                                  const bool is2D) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  INVALIDARG_EXP_IFN(springIdx < this->nrOfSprings,
                     "Spring index out of range in evaluateSpringVector.");

  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  const Eigen::Index idxA = static_cast<Eigen::Index>(this->springIndexA[sE]);
  const Eigen::Index idxB = static_cast<Eigen::Index>(this->springIndexB[sE]);
  if (idxA < 0 || idxB < 0) {
    return Eigen::Vector3d::Zero();
  }

  return this->computeSpringVectorUnchecked(u, sE, idxA, idxB, is2D);
}

Eigen::VectorXd
MEHPNetwork::evaluateSpringLengths(const Eigen::VectorXd& u,
                                   const bool is2D) const
{
  const Eigen::VectorXd springVecs = this->evaluateSpringVectors(u, is2D);
  if (this->nrOfSprings == 0) {
    return Eigen::VectorXd::Zero(0);
  }
  return springVecs.reshaped(3, static_cast<Eigen::Index>(this->nrOfSprings))
    .colwise()
    .norm()
    .transpose();
}

Eigen::Vector3d
MEHPNetwork::evaluateSpringVectorFrom(const Eigen::VectorXd& u,
                                      const size_t springIdx,
                                      const size_t linkIdx,
                                      const bool is2D) const
{
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  const Eigen::Vector3d vec = this->evaluateSpringVector(u, springIdx, is2D);
  if (this->springIndexA[sE] == static_cast<int>(linkIdx)) {
    return vec;
  }
  if (this->springIndexB[sE] == static_cast<int>(linkIdx)) {
    return -vec;
  }
  INVALIDARG_EXP_IFN(false,
                     "Link index is not an endpoint of the specified spring.");
  return vec;
}

Eigen::Vector3d
MEHPNetwork::evaluateSpringVectorTo(const Eigen::VectorXd& u,
                                    const size_t springIdx,
                                    const size_t linkIdx,
                                    const bool is2D) const
{
  return -this->evaluateSpringVectorFrom(u, springIdx, linkIdx, is2D);
}

Eigen::VectorXd
MEHPNetwork::evaluateStrandVectors(const Eigen::VectorXd& u,
                                   const bool is2D) const
{
  const Eigen::VectorXd springVecs = this->evaluateSpringVectors(u, is2D);
  Eigen::VectorXd strandVecs =
    Eigen::VectorXd::Zero(3 * static_cast<Eigen::Index>(this->nrOfStrands));
  for (size_t i = 0; i < this->nrOfSprings; ++i) {
    const Eigen::Index sE = static_cast<Eigen::Index>(i);
    const int strandIdxInt = this->strandIndexOfSpring[sE];
    if (strandIdxInt >= 0) {
      strandVecs.segment<3>(3 * static_cast<Eigen::Index>(strandIdxInt)) +=
        springVecs.segment<3>(3 * sE);
    }
  }
  return strandVecs;
}

Eigen::Vector3d
MEHPNetwork::evaluateStrandVector(const Eigen::VectorXd& u,
                                  const size_t strandIdx,
                                  const bool is2D) const
{
  INVALIDARG_EXP_IFN(strandIdx < this->nrOfStrands,
                     "Strand index out of range in evaluateStrandVector.");
  Eigen::Vector3d total = Eigen::Vector3d::Zero();
  for (const size_t spIdx : this->springIndicesOfStrand[strandIdx]) {
    total += this->evaluateSpringVector(u, spIdx, is2D);
  }
  return total;
}

Eigen::VectorXd
MEHPNetwork::evaluateStrandLengths(const Eigen::VectorXd& u,
                                   const bool is2D) const
{
  const Eigen::VectorXd springLens = this->evaluateSpringLengths(u, is2D);
  Eigen::VectorXd strandLens =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(this->nrOfStrands));
  for (size_t i = 0; i < this->nrOfSprings; ++i) {
    const Eigen::Index sE = static_cast<Eigen::Index>(i);
    const int strandIdxInt = this->strandIndexOfSpring[sE];
    if (strandIdxInt >= 0) {
      strandLens[static_cast<Eigen::Index>(strandIdxInt)] += springLens[sE];
    }
  }
  return strandLens;
}

double
MEHPNetwork::evaluateWeightedSpringLength(const Eigen::VectorXd& u,
                                          const size_t springIdx,
                                          const bool is2D) const
{
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  return this->evaluateSpringVector(u, springIdx, is2D).norm() /
         this->springContourLength[sE];
}

Eigen::Matrix3d
MEHPNetwork::evaluateStressTensor(
  const Eigen::VectorXd& u,
  const double kappa,
  const bool is2D,
  const double oneOverSpringPartitionUpperLimit) const
{
  const Eigen::VectorXd springVectors = this->evaluateSpringVectors(u, is2D);
  const double oneOverVolume = 1.0 / this->vol;
  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(this->nrOfSprings);

  // symmetric, hence only the upper triangle is accumulated
  double xx = 0.0, xy = 0.0, xz = 0.0, yy = 0.0, yz = 0.0, zz = 0.0;
#pragma omp parallel for schedule(static)                                      \
  reduction(+ : xx, xy, xz, yy, yz, zz) if (nSpringsE > kMinSpringsForOpenMP)
  for (Eigen::Index sE = 0; sE < nSpringsE; ++sE) {
    if (this->springIndexA[sE] < 0 || this->springIndexB[sE] < 0) {
      continue;
    }
    const Eigen::Vector3d dist = springVectors.segment<3>(3 * sE);
    const double weight =
      kappa *
      computeSpringStiffness(*this, sE, oneOverSpringPartitionUpperLimit);
    xx += weight * dist[0] * dist[0];
    xy += weight * dist[0] * dist[1];
    xz += weight * dist[0] * dist[2];
    yy += weight * dist[1] * dist[1];
    yz += weight * dist[1] * dist[2];
    zz += weight * dist[2] * dist[2];
  }

  Eigen::Matrix3d stress;
  stress << xx, xy, xz, xy, yy, yz, xz, yz, zz;
  stress *= oneOverVolume;
  return stress;
}

Eigen::Matrix3d
MEHPNetwork::evaluateStressTensorForLinks(
  const std::vector<size_t>& linkIndices,
  const Eigen::VectorXd& u,
  const double kappa,
  const bool is2D,
  const double oneOverSpringPartitionUpperLimit) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
  const double halfOverVolume = 0.5 / this->vol;
  std::vector<size_t> springIndices;

  for (const size_t linkIdx : linkIndices) {
    if (linkIdx >= this->nrOfLinks) {
      continue;
    }
    this->getSpringIndicesOfLinkInto(linkIdx, springIndices);
    for (const size_t spIdx : springIndices) {
      const Eigen::Index sE = static_cast<Eigen::Index>(spIdx);
      const Eigen::Vector3d dist =
        this->evaluateSpringVectorFrom(u, spIdx, linkIdx, is2D);
      const double invContour =
        computeSpringStiffness(*this, sE, oneOverSpringPartitionUpperLimit);
      // getSpringIndicesOfLinkInto visits a self-loop once (non-looping springs
      // are visited once per endpoint), so weight self-loops by 2.0 to match
      // evaluateStressTensor with halfOverVolume = 0.5 / vol.
      const double weight = this->isLoopingSpring(spIdx) ? 2.0 : 1.0;
      stress.noalias() +=
        (weight * kappa * invContour) * (dist * dist.transpose());
    }
  }

  return halfOverVolume * stress;
}

// =============================================================================
// Topology Queries
// =============================================================================

void
MEHPNetwork::getSpringIndicesOfLinkInto(const size_t linkIdx,
                                        std::vector<size_t>& out) const
{
  INVALIDARG_EXP_IFN(linkIdx < this->nrOfLinks,
                     "Link index out of range in getSpringIndicesOfLink.");
  out.clear();
  for (const size_t strandIdx : this->strandIndicesOfLink[linkIdx]) {
    for (const size_t spIdx : this->springIndicesOfStrand[strandIdx]) {
      if (this->isPartOfSpring(linkIdx, spIdx)) {
        out.push_back(spIdx);
      }
    }
  }
}

std::vector<size_t>
MEHPNetwork::getSpringIndicesOfLink(const size_t linkIdx) const
{
  std::vector<size_t> result;
  this->getSpringIndicesOfLinkInto(linkIdx, result);
  return result;
}

std::vector<size_t>
MEHPNetwork::getNeighbourLinkIndices(const size_t linkIdx) const
{
  std::vector<size_t> springIndices;
  this->getSpringIndicesOfLinkInto(linkIdx, springIndices);
  std::vector<size_t> neighbors;
  neighbors.reserve(springIndices.size());
  for (const size_t spIdx : springIndices) {
    neighbors.push_back(this->getOtherLinkOfSpring(spIdx, linkIdx));
  }
  return neighbors;
}

std::vector<size_t>
MEHPNetwork::getEntanglementSpringsAtStrand(const size_t strandIdx) const
{
  INVALIDARG_EXP_IFN(
    strandIdx < this->nrOfStrands,
    "Strand index out of range in getEntanglementSpringsAtStrand.");
  std::vector<size_t> entanglementSprings;
  for (const size_t lIdx : this->linkIndicesOfStrand[strandIdx]) {
    if (!this->linkIsEntanglement[static_cast<Eigen::Index>(lIdx)]) {
      continue;
    }
    for (const size_t otherStrandIdx : this->strandIndicesOfLink[lIdx]) {
      if (otherStrandIdx == strandIdx) {
        continue;
      }
      if (this->isEntanglementStrand(otherStrandIdx)) {
        entanglementSprings.push_back(
          this->springIndicesOfStrand[otherStrandIdx][0]);
      }
    }
  }
  return entanglementSprings;
}

size_t
MEHPNetwork::getOtherLinkOfSpring(const size_t springIdx,
                                  const size_t linkIdx) const
{
  INVALIDARG_EXP_IFN(springIdx < this->nrOfSprings,
                     "Spring index out of range in getOtherLinkOfSpring.");
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  if (this->springIndexA[sE] == static_cast<int>(linkIdx)) {
    return static_cast<size_t>(this->springIndexB[sE]);
  }
  if (this->springIndexB[sE] == static_cast<int>(linkIdx)) {
    return static_cast<size_t>(this->springIndexA[sE]);
  }
  INVALIDARG_EXP_IFN(false,
                     "Link index is not connected to spring in "
                     "getOtherLinkOfSpring.");
  return linkIdx;
}

bool
MEHPNetwork::isPartOfSpring(const size_t linkIdx, const size_t springIdx) const
{
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  return (this->springIndexA[sE] == static_cast<int>(linkIdx)) ||
         (this->springIndexB[sE] == static_cast<int>(linkIdx));
}

bool
MEHPNetwork::isLoopingSpring(const size_t springIdx) const
{
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  return this->springIndexA[sE] >= 0 &&
         this->springIndexA[sE] == this->springIndexB[sE];
}

bool
MEHPNetwork::isLoopingStrand(const size_t strandIdx) const
{
  if (this->linkIndicesOfStrand[strandIdx].empty()) {
    return false;
  }
  return this->linkIndicesOfStrand[strandIdx].front() ==
         this->linkIndicesOfStrand[strandIdx].back();
}

bool
MEHPNetwork::isEntanglementStrand(const size_t strandIdx) const
{
  if (this->springIndicesOfStrand[strandIdx].size() != 1) {
    return false;
  }
  return this->springIsEntanglement[static_cast<Eigen::Index>(
    this->springIndicesOfStrand[strandIdx][0])];
}

bool
MEHPNetwork::distanceIsWithinTolerance(const Eigen::Vector3d& dist,
                                       const double tolerance,
                                       const double contourLength,
                                       const double contourLengthFraction)
{
  return dist.norm() <=
         (tolerance * std::max(contourLengthFraction * contourLength, 1.0));
}

// =============================================================================
// Network Observables & Topological Analysis
// =============================================================================

Eigen::ArrayXb
MEHPNetwork::findActiveSprings(const Eigen::VectorXd& u,
                               const double tolerance,
                               const bool is2D) const
{
  const Eigen::VectorXd springVectors = this->evaluateSpringVectors(u, is2D);
  return findSpringsBeyondTolerance(
    *this,
    springVectors
      .reshaped(Eigen::fix<3>, static_cast<Eigen::Index>(this->nrOfSprings))
      .colwise()
      .norm()
      .transpose(),
    tolerance);
}

Eigen::ArrayXb
MEHPNetwork::findActiveStrands(const Eigen::VectorXd& u,
                               const double tolerance,
                               const bool is2D) const
{
  const Eigen::ArrayXb activeSprings =
    this->findActiveSprings(u, tolerance, is2D);
  return computeActiveStrandsFromActiveSprings(*this, activeSprings);
}

Eigen::ArrayXb
MEHPNetwork::findActiveStrandsInDir(const Eigen::VectorXd& u,
                                    const pylimer_tools::entities::Axis dir,
                                    const double tolerance,
                                    const bool is2D) const
{
  const int dirInt = static_cast<int>(dir);
  INVALIDARG_EXP_IFN(dirInt >= 0 && dirInt <= 2,
                     "Direction must be Axis::X, Axis::Y, or Axis::Z.");
  const Eigen::VectorXd springVectors = this->evaluateSpringVectors(u, is2D);
  const Eigen::ArrayXb activeSprings = findSpringsBeyondTolerance(
    *this,
    springVectors
      .reshaped(Eigen::fix<3>, static_cast<Eigen::Index>(this->nrOfSprings))
      .row(dirInt)
      .cwiseAbs()
      .transpose(),
    tolerance);
  return computeActiveStrandsFromActiveSprings(*this, activeSprings);
}

Eigen::ArrayXb
MEHPNetwork::findActiveLinks(const Eigen::VectorXd& u,
                             const double tolerance,
                             const bool is2D) const
{
  const Eigen::ArrayXb activeStrands =
    this->findActiveStrands(u, tolerance, is2D);
  Eigen::ArrayXb activeLinks =
    Eigen::ArrayXb::Constant(static_cast<Eigen::Index>(this->nrOfLinks), false);
  for (size_t i = 0; i < this->nrOfStrands; ++i) {
    if (activeStrands[static_cast<Eigen::Index>(i)]) {
      for (const size_t lIdx : this->linkIndicesOfStrand[i]) {
        activeLinks[static_cast<Eigen::Index>(lIdx)] = true;
      }
    }
  }
  return activeLinks;
}

Eigen::ArrayXb
MEHPNetwork::findActiveNodes(const Eigen::VectorXd& u,
                             const double tolerance,
                             const bool is2D) const
{
  const Eigen::ArrayXb activeLinks = this->findActiveLinks(u, tolerance, is2D);
  Eigen::ArrayXb activeNodes =
    Eigen::ArrayXb::Constant(static_cast<Eigen::Index>(this->nrOfNodes), false);
  size_t nodeIdx = 0;
  for (size_t i = 0; i < this->nrOfLinks; ++i) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(i);
    if (!this->linkIsEntanglement[lIdx]) {
      activeNodes[static_cast<Eigen::Index>(nodeIdx++)] = activeLinks[lIdx];
    }
  }
  return activeNodes;
}

std::pair<Eigen::ArrayXb, Eigen::ArrayXb>
MEHPNetwork::findSpringsAndLinksClusteredToActive(const Eigen::VectorXd& u,
                                                  const double tolerance,
                                                  const bool is2D) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(this->nrOfLinks * 3),
    "Displacement vector u size must match network nrOfLinks.");

  Eigen::ArrayXb strandIsActive = this->findActiveStrands(u, tolerance, is2D);
  Eigen::ArrayXb springIsActive = Eigen::ArrayXb::Constant(
    static_cast<Eigen::Index>(this->nrOfSprings), false);
  Eigen::ArrayXb linkIsActive =
    Eigen::ArrayXb::Constant(static_cast<Eigen::Index>(this->nrOfLinks), false);
  std::vector<size_t> linkQueue;
  linkQueue.reserve(this->nrOfLinks);

  for (size_t strandIdx = 0; strandIdx < this->nrOfStrands; ++strandIdx) {
    if (strandIsActive[static_cast<Eigen::Index>(strandIdx)]) {
      for (const size_t spIdx : this->springIndicesOfStrand[strandIdx]) {
        springIsActive[static_cast<Eigen::Index>(spIdx)] = true;
      }
    }
  }

  for (size_t linkIdx = 0; linkIdx < this->nrOfLinks; ++linkIdx) {
    for (const size_t strandIdx : this->strandIndicesOfLink[linkIdx]) {
      if (strandIsActive[static_cast<Eigen::Index>(strandIdx)]) {
        linkIsActive[static_cast<Eigen::Index>(linkIdx)] = true;
        linkQueue.push_back(linkIdx);
        break;
      }
    }
  }

  size_t head = 0;
  while (head < linkQueue.size()) {
    const size_t linkIdx = linkQueue[head++];
    // entanglements do not bond: only crosslinks and chain ends connect strands
    if (this->linkIsEntanglement[static_cast<Eigen::Index>(linkIdx)]) {
      continue;
    }
    for (const size_t strandIdx : this->strandIndicesOfLink[linkIdx]) {
      if (!strandIsActive[static_cast<Eigen::Index>(strandIdx)]) {
        strandIsActive[static_cast<Eigen::Index>(strandIdx)] = true;
        for (const size_t spIdx : this->springIndicesOfStrand[strandIdx]) {
          springIsActive[static_cast<Eigen::Index>(spIdx)] = true;
        }
      }
      for (const size_t otherLink : this->linkIndicesOfStrand[strandIdx]) {
        if (!linkIsActive[static_cast<Eigen::Index>(otherLink)]) {
          linkIsActive[static_cast<Eigen::Index>(otherLink)] = true;
          linkQueue.push_back(otherLink);
        }
      }
    }
  }

  return std::make_pair(springIsActive, linkIsActive);
}

std::pair<Eigen::ArrayXb, Eigen::ArrayXb>
MEHPNetwork::findStrandsAndNodesClusteredToActive(const Eigen::VectorXd& u,
                                                  const double tolerance,
                                                  const bool is2D) const
{
  const std::pair<Eigen::ArrayXb, Eigen::ArrayXb> clustered =
    this->findSpringsAndLinksClusteredToActive(u, tolerance, is2D);

  Eigen::ArrayXb strandIsActive = Eigen::ArrayXb::Constant(
    static_cast<Eigen::Index>(this->nrOfStrands), false);
  Eigen::ArrayXb nodeIsActive =
    Eigen::ArrayXb::Constant(static_cast<Eigen::Index>(this->nrOfNodes), false);

  for (size_t i = 0; i < this->nrOfSprings; ++i) {
    const Eigen::Index sE = static_cast<Eigen::Index>(i);
    if (clustered.first[sE] && this->strandIndexOfSpring[sE] >= 0) {
      strandIsActive[this->strandIndexOfSpring[sE]] = true;
    }
  }

  size_t xlinkIdx = 0;
  for (size_t i = 0; i < this->nrOfLinks; ++i) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(i);
    if (this->linkIsEntanglement[lIdx]) {
      continue;
    }
    if (clustered.second[lIdx]) {
      nodeIsActive[static_cast<Eigen::Index>(xlinkIdx)] = true;
    }
    xlinkIdx += 1;
  }

  return std::make_pair(strandIsActive, nodeIsActive);
}

std::vector<int>
MEHPNetwork::getIndicesOfActiveNodes(const Eigen::VectorXd& u,
                                     const double tolerance,
                                     const bool is2D) const
{
  std::vector<int> results;
  results.reserve(this->nrOfNodes);
  const Eigen::ArrayXb strandIsActive =
    this->findActiveStrands(u, tolerance, is2D);

  for (size_t i = 0; i < this->nrOfLinks; ++i) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(i);
    if (this->linkIsEntanglement[lIdx]) {
      continue;
    }
    for (const size_t strandIdx : this->strandIndicesOfLink[i]) {
      if (strandIsActive[static_cast<Eigen::Index>(strandIdx)]) {
        results.push_back(static_cast<int>(i));
        break;
      }
    }
  }
  return results;
}

double
MEHPNetwork::computeActiveWeightFraction(const Eigen::VectorXd& u,
                                         const double tolerance,
                                         const bool is2D) const
{
  if (this->nrOfStrands < 1) {
    return 0.0;
  }
  const Eigen::ArrayXb activeStrands =
    this->findActiveStrands(u, tolerance, is2D);
  if (activeStrands.count() == 0) {
    return 0.0;
  }

  double nActiveAtoms = 0.0;
  Eigen::ArrayXb activeNodes =
    Eigen::ArrayXb::Constant(static_cast<Eigen::Index>(this->nrOfLinks), false);

  for (size_t strandIdx = 0; strandIdx < this->nrOfStrands; ++strandIdx) {
    if (!activeStrands[static_cast<Eigen::Index>(strandIdx)] ||
        this->isEntanglementStrand(strandIdx)) {
      continue;
    }
    nActiveAtoms +=
      this->strandContourLength[static_cast<Eigen::Index>(strandIdx)] - 1.0;
    for (const size_t lIdx : this->linkIndicesOfStrand[strandIdx]) {
      if (!this->linkIsEntanglement[static_cast<Eigen::Index>(lIdx)]) {
        activeNodes[static_cast<Eigen::Index>(lIdx)] = true;
      }
    }
  }
  nActiveAtoms += static_cast<double>(activeNodes.count());

  const double nAtoms = (this->assumeComplete || this->universeNrOfAtoms == 0)
                          ? this->inferNrOfAtomsFromNetwork()
                          : static_cast<double>(this->universeNrOfAtoms);
  if (nAtoms <= 0.0) {
    return 0.0;
  }

  return nActiveAtoms / nAtoms;
}

double
MEHPNetwork::countActiveClusteredAtoms(const Eigen::VectorXd& u,
                                       const double tolerance,
                                       const bool is2D) const
{
  INVALIDARG_EXP_IFN(
    static_cast<Eigen::Index>(this->nrOfLinks * 3) == u.size(),
    "Displacement vector u size must match network nrOfLinks.");
  if (this->nrOfStrands < 1) {
    return 0.0;
  }

  if (this->assumeComplete || this->clusterSizes.empty()) {
    const std::pair<Eigen::ArrayXb, Eigen::ArrayXb> clustered =
      this->findStrandsAndNodesClusteredToActive(u, tolerance, is2D);
    const Eigen::ArrayXb& clusteredStrands = clustered.first;
    const Eigen::ArrayXb& clusteredNodes = clustered.second;

    double nAtomsInClusteredStrands = 0.0;
    for (size_t s = 0; s < this->nrOfStrands; ++s) {
      if (clusteredStrands[static_cast<Eigen::Index>(s)] &&
          !this->isEntanglementStrand(s)) {
        nAtomsInClusteredStrands +=
          this->strandContourLength[static_cast<Eigen::Index>(s)] - 1.0;
      }
    }
    double nOmittedAtomsAtClusteredNodes = 0.0;
    size_t nodeIdx = 0;
    for (size_t i = 0; i < this->nrOfLinks; ++i) {
      const Eigen::Index lIdx = static_cast<Eigen::Index>(i);
      if (this->linkIsEntanglement[lIdx]) {
        continue;
      }
      if (clusteredNodes[static_cast<Eigen::Index>(nodeIdx++)]) {
        nOmittedAtomsAtClusteredNodes +=
          static_cast<double>(this->getNrOfOmittedAtomsAtLink(i));
      }
    }
    return nAtomsInClusteredStrands +
           static_cast<double>(clusteredNodes.count()) +
           nOmittedAtomsAtClusteredNodes;
  }

  RUNTIME_EXP_IFN(this->universeNrOfAtoms >= this->nrOfNodes,
                  "Expected universeNrOfAtoms >= nrOfNodes, got " +
                    std::to_string(this->universeNrOfAtoms) + " < " +
                    std::to_string(this->nrOfNodes) + ".");

  std::vector<bool> clusterIsActive(this->clusterSizes.size(), false);
  const std::vector<int> activeNodeIndices =
    this->getIndicesOfActiveNodes(u, tolerance, is2D);

  for (const int nodeIdx : activeNodeIndices) {
    const long int atomId =
      this->oldAtomIds[static_cast<Eigen::Index>(nodeIdx)];
    const std::unordered_map<long int, size_t>::const_iterator it =
      this->atomIdToClusterIdx.find(atomId);
    if (it != this->atomIdToClusterIdx.end()) {
      clusterIsActive[it->second] = true;
    }
  }

  double nClusteredAtoms = 0.0;
  for (size_t i = 0; i < this->clusterSizes.size(); ++i) {
    if (clusterIsActive[i]) {
      nClusteredAtoms += static_cast<double>(this->clusterSizes[i]);
    }
  }
  return nClusteredAtoms;
}

double
MEHPNetwork::computeSolubleWeightFraction(const Eigen::VectorXd& u,
                                          const double tolerance,
                                          const bool is2D) const
{
  const double nAtoms = (this->assumeComplete || this->universeNrOfAtoms == 0)
                          ? this->inferNrOfAtomsFromNetwork()
                          : static_cast<double>(this->universeNrOfAtoms);
  RUNTIME_EXP_IFN(nAtoms > 0.0,
                  "Expected number of atoms to be positive, got " +
                    std::to_string(nAtoms) + ".");
  const double nActiveClusteredAtoms =
    this->countActiveClusteredAtoms(u, tolerance, is2D);
  return 1.0 - (nActiveClusteredAtoms / nAtoms);
}

double
MEHPNetwork::computeDanglingWeightFraction(const Eigen::VectorXd& u,
                                           const double tolerance,
                                           const bool is2D) const
{
  const double activeFrac =
    this->computeActiveWeightFraction(u, tolerance, is2D);
  const double solubleFrac =
    this->computeSolubleWeightFraction(u, tolerance, is2D);
  RUNTIME_EXP_IFN(APPROX_WITHIN(activeFrac, 0.0, 1.0, 1e-6),
                  "Active weight fraction out of [0, 1]: " +
                    std::to_string(activeFrac) + ".");
  RUNTIME_EXP_IFN(APPROX_WITHIN(solubleFrac, 0.0, 1.0, 1e-6),
                  "Soluble weight fraction out of [0, 1]: " +
                    std::to_string(solubleFrac) + ".");
  return std::max(0.0, 1.0 - activeFrac - solubleFrac);
}

std::unordered_map<long int, int>
MEHPNetwork::getEffectiveFunctionalityOfAtoms(const Eigen::VectorXd& u,
                                              const double tolerance,
                                              const bool is2D) const
{
  std::unordered_map<long int, int> results;
  results.reserve(this->nrOfNodes);

  const Eigen::ArrayXb activeStrands =
    this->findActiveStrands(u, tolerance, is2D);
  std::vector<int> activeStrandsPerLink(this->nrOfLinks, 0);
  for (size_t s = 0; s < this->nrOfStrands; ++s) {
    if (!activeStrands[static_cast<Eigen::Index>(s)] ||
        this->linkIndicesOfStrand[s].empty() || this->isEntanglementStrand(s)) {
      continue;
    }
    activeStrandsPerLink[this->linkIndicesOfStrand[s].front()] += 1;
    activeStrandsPerLink[this->linkIndicesOfStrand[s].back()] += 1;
  }

  for (size_t i = 0; i < this->nrOfLinks; ++i) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(i);
    if (this->linkIsEntanglement[lIdx]) {
      continue;
    }
    const long int key = (this->oldAtomIds[lIdx] >= 0)
                           ? static_cast<long int>(this->oldAtomIds[lIdx])
                           : static_cast<long int>(i);
    results.emplace(key, activeStrandsPerLink[i]);
  }
  return results;
}

double
MEHPNetwork::resolveDefaultB02(const double b02) const
{
  double resolved = b02;
  if (resolved < 0.0) {
    resolved = (this->defaultR02 > 0.0)
                 ? this->defaultR02
                 : (this->defaultBondLength * this->defaultBondLength);
  }
  INVALIDARG_EXP_IFN(std::isfinite(resolved) && resolved > 0.0,
                     "b02 must be finite and strictly positive.");
  return resolved;
}

Eigen::VectorXd
MEHPNetwork::getGammaFactors(const Eigen::VectorXd& u,
                             double b02,
                             const bool is2D) const
{
  b02 = this->resolveDefaultB02(b02);

  if (this->nrOfSprings == 0) {
    return Eigen::VectorXd::Zero(0);
  }
  const Eigen::VectorXd springVectors = this->evaluateSpringVectors(u, is2D);
  const Eigen::Index nSprings = static_cast<Eigen::Index>(this->nrOfSprings);
  const double commonDenominator = 1.0 / b02;

  Eigen::VectorXd gammaFactors =
    (springVectors.reshaped(3, nSprings)
       .colwise()
       .squaredNorm()
       .transpose()
       .array() *
     commonDenominator / this->springContourLength.array())
      .matrix();

  if (!gammaFactors.allFinite()) {
    for (Eigen::Index i = 0; i < nSprings; ++i) {
      RUNTIME_EXP_IFN(std::isfinite(gammaFactors[i]),
                      "Non-finite gamma factor for spring " +
                        std::to_string(i) + ".");
    }
  }
  return gammaFactors;
}

Eigen::VectorXd
MEHPNetwork::getGammaFactorsInDir(const Eigen::VectorXd& u,
                                  double b02,
                                  const pylimer_tools::entities::Axis dir,
                                  const bool is2D) const
{
  const int dirInt = static_cast<int>(dir);
  INVALIDARG_EXP_IFN(dirInt >= 0 && dirInt <= 2,
                     "Direction must be Axis::X, Axis::Y, or Axis::Z.");
  b02 = this->resolveDefaultB02(b02);

  if (this->nrOfSprings == 0) {
    return Eigen::VectorXd::Zero(0);
  }

  const Eigen::VectorXd springVectors = this->evaluateSpringVectors(u, is2D);
  const Eigen::Index nSprings = static_cast<Eigen::Index>(this->nrOfSprings);
  const double commonDenominator = 1.0 / b02;

  return (springVectors.reshaped(3, nSprings)
            .row(static_cast<Eigen::Index>(dirInt))
            .transpose()
            .array()
            .square() *
          commonDenominator / this->springContourLength.array())
    .matrix();
}

double
MEHPNetwork::getGammaFactor(const Eigen::VectorXd& u,
                            double b02,
                            const int nrOfChains,
                            const bool is2D) const
{
  if (this->nrOfSprings == 0) {
    return 0.0;
  }
  const Eigen::VectorXd gammaFactors = this->getGammaFactors(u, b02, is2D);
  const double denom = (nrOfChains < 1) ? static_cast<double>(this->nrOfStrands)
                                        : static_cast<double>(nrOfChains);
  return (denom > 0.0) ? (gammaFactors.sum() / denom) : 0.0;
}

pylimer_tools::entities::Universe
MEHPNetwork::getCrosslinkerVerse(const Eigen::VectorXd& u) const
{
  if (u.size() > 0) {
    INVALIDARG_EXP_IFN(
      u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
      "Displacement vector u size must match network nrOfLinks.");
  }

  pylimer_tools::entities::Universe xlinkUniverse(this->box);
  std::vector<pylimer_tools::entities::AtomId> ids;
  std::vector<int> types;
  std::vector<double> xs;
  std::vector<double> ys;
  std::vector<double> zs;
  ids.reserve(this->nrOfNodes);
  types.reserve(this->nrOfNodes);
  xs.reserve(this->nrOfNodes);
  ys.reserve(this->nrOfNodes);
  zs.reserve(this->nrOfNodes);

  std::vector<pylimer_tools::entities::AtomId> linkToAtomId(this->nrOfLinks,
                                                            -1);
  for (size_t i = 0; i < this->nrOfLinks; ++i) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(i);
    if (this->linkIsEntanglement[lIdx]) {
      continue;
    }
    const double dx = (u.size() > 0) ? u[3 * lIdx + 0] : 0.0;
    const double dy = (u.size() > 0) ? u[3 * lIdx + 1] : 0.0;
    const double dz = (u.size() > 0) ? u[3 * lIdx + 2] : 0.0;
    xs.push_back(this->coordinates[3 * lIdx + 0] + dx);
    ys.push_back(this->coordinates[3 * lIdx + 1] + dy);
    zs.push_back(this->coordinates[3 * lIdx + 2] + dz);

    const pylimer_tools::entities::AtomId atomId =
      (this->oldAtomIds[lIdx] >= 0)
        ? static_cast<pylimer_tools::entities::AtomId>(this->oldAtomIds[lIdx])
        : static_cast<pylimer_tools::entities::AtomId>(i);
    linkToAtomId[i] = atomId;
    ids.push_back(atomId);
    types.push_back(this->oldAtomTypes[lIdx]);
  }

  const std::vector<int> zeros(ids.size(), 0);
  xlinkUniverse.addAtoms(ids, types, xs, ys, zs, zeros, zeros, zeros);

  std::vector<pylimer_tools::entities::AtomId> bondFrom;
  std::vector<pylimer_tools::entities::AtomId> bondTo;
  bondFrom.reserve(this->nrOfStrands);
  bondTo.reserve(this->nrOfStrands);
  for (size_t s = 0; s < this->nrOfStrands; ++s) {
    if (this->linkIndicesOfStrand[s].size() < 2 ||
        this->isEntanglementStrand(s)) {
      continue;
    }
    const size_t linkFrom = this->linkIndicesOfStrand[s].front();
    const size_t linkTo = this->linkIndicesOfStrand[s].back();
    if (this->linkIsEntanglement[static_cast<Eigen::Index>(linkFrom)] ||
        this->linkIsEntanglement[static_cast<Eigen::Index>(linkTo)]) {
      continue;
    }
    bondFrom.push_back(linkToAtomId[linkFrom]);
    bondTo.push_back(linkToAtomId[linkTo]);
  }

  xlinkUniverse.addBonds(bondFrom.size(),
                         bondFrom,
                         bondTo,
                         std::vector<int>(bondFrom.size(), 1),
                         false,
                         false);
  return xlinkUniverse;
}

size_t
MEHPNetwork::getNumIntraChainSlipLinks() const
{
  size_t count = 0;
  for (size_t s = 0; s < this->nrOfStrands; ++s) {
    if (this->isEntanglementStrand(s) ||
        this->linkIndicesOfStrand[s].size() < 4) {
      continue;
    }
    const std::vector<size_t>& links = this->linkIndicesOfStrand[s];
    std::vector<size_t> interior(links.begin() + 1, links.end() - 1);
    std::sort(interior.begin(), interior.end());
    for (size_t k = 1; k < interior.size(); ++k) {
      if (interior[k] == interior[k - 1]) {
        count += 1;
        while (k + 1 < interior.size() && interior[k + 1] == interior[k]) {
          ++k;
        }
      }
    }
  }
  return count;
}

// =============================================================================
// Validation
// =============================================================================

void
MEHPNetwork::validate(const Eigen::VectorXd& u) const
{
  for (size_t dir = 0; dir < 3; ++dir) {
    RUNTIME_EXP_IFN(std::isfinite(this->L[dir]) && this->L[dir] > 0.0,
                    "Box dimension L[" + std::to_string(dir) +
                      "] must be finite and positive.");
    RUNTIME_EXP_IFN(
      APPROX_EQUAL(this->boxHalfs[dir], 0.5 * this->L[dir], 1e-12),
      "Expected boxHalfs to equal 0.5 * L.");
    RUNTIME_EXP_IFN(
      APPROX_EQUAL(this->L[dir], this->box.getL(static_cast<int>(dir)), 1e-12),
      "MEHPNetwork.L must stay synchronized with MEHPNetwork.box.");
  }
  RUNTIME_EXP_IFN(std::isfinite(this->vol) && this->vol > 0.0,
                  "Box volume must be finite and positive.");

  const Eigen::Index nLinksE = static_cast<Eigen::Index>(this->nrOfLinks);
  const Eigen::Index nStrandsE = static_cast<Eigen::Index>(this->nrOfStrands);
  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(this->nrOfSprings);

  RUNTIME_EXP_IFN(this->coordinates.size() == 3 * nLinksE,
                  "Invalid size of coordinates.");
  if (u.size() > 0) {
    RUNTIME_EXP_IFN(u.size() == 3 * nLinksE,
                    "Invalid size of displacements vector u.");
  }
  RUNTIME_EXP_IFN(this->linkIsEntanglement.size() == nLinksE,
                  "Invalid size of linkIsEntanglement.");
  RUNTIME_EXP_IFN(
    static_cast<size_t>((this->linkIsEntanglement == false).count()) ==
      this->nrOfNodes,
    "nrOfNodes must match count of links with !linkIsEntanglement.");
  RUNTIME_EXP_IFN(this->oldAtomIds.size() == nLinksE,
                  "Invalid size of oldAtomIds.");
  RUNTIME_EXP_IFN(this->oldAtomTypes.size() == nLinksE,
                  "Invalid size of oldAtomTypes.");
  RUNTIME_EXP_IFN(this->strandIndicesOfLink.size() == this->nrOfLinks,
                  "Invalid size of strandIndicesOfLink.");
  RUNTIME_EXP_IFN(this->nrOfCrosslinkSwapsEndured.size() == nLinksE,
                  "nrOfCrosslinkSwapsEndured must be sized to nrOfLinks.");

  RUNTIME_EXP_IFN(this->strandContourLength.size() == nStrandsE,
                  "Invalid size of strandContourLength.");
  RUNTIME_EXP_IFN(this->linkIndicesOfStrand.size() == this->nrOfStrands,
                  "Invalid size of linkIndicesOfStrand.");
  RUNTIME_EXP_IFN(this->springIndicesOfStrand.size() == this->nrOfStrands,
                  "Invalid size of springIndicesOfStrand.");

  RUNTIME_EXP_IFN(this->springIndexA.size() == nSpringsE,
                  "Invalid size of springIndexA.");
  RUNTIME_EXP_IFN(this->springIndexB.size() == nSpringsE,
                  "Invalid size of springIndexB.");
  RUNTIME_EXP_IFN(this->springBoxOffset.size() == 3 * nSpringsE,
                  "Invalid size of springBoxOffset.");
  RUNTIME_EXP_IFN(this->springContourLength.size() == nSpringsE,
                  "Invalid size of springContourLength.");
  RUNTIME_EXP_IFN(this->springPartitions.size() == nSpringsE,
                  "Invalid size of springPartitions.");
  RUNTIME_EXP_IFN(this->strandIndexOfSpring.size() == nSpringsE,
                  "Invalid size of strandIndexOfSpring.");
  RUNTIME_EXP_IFN(this->springIsEntanglement.size() == nSpringsE,
                  "Invalid size of springIsEntanglement.");

  for (size_t linkIdx = 0; linkIdx < this->nrOfLinks; ++linkIdx) {
    const std::vector<size_t>& linkStrands = this->strandIndicesOfLink[linkIdx];
    for (size_t j = 0; j < linkStrands.size(); ++j) {
      const size_t strandIdx = linkStrands[j];
      RUNTIME_EXP_IFN(strandIdx < this->nrOfStrands,
                      "Link references out-of-range strand index.");
      RUNTIME_EXP_IFN(
        std::find(linkStrands.begin() + static_cast<std::ptrdiff_t>(j + 1),
                  linkStrands.end(),
                  strandIdx) == linkStrands.end(),
        "Duplicate strand index in strandIndicesOfLink.");
      RUNTIME_EXP_IFN(std::find(this->linkIndicesOfStrand[strandIdx].begin(),
                                this->linkIndicesOfStrand[strandIdx].end(),
                                linkIdx) !=
                        this->linkIndicesOfStrand[strandIdx].end(),
                      "Strand <-> link mapping inconsistency.");
    }
  }

  for (size_t strandIdx = 0; strandIdx < this->nrOfStrands; ++strandIdx) {
    const std::vector<size_t>& links = this->linkIndicesOfStrand[strandIdx];
    const std::vector<size_t>& springs = this->springIndicesOfStrand[strandIdx];
    RUNTIME_EXP_IFN(
      !links.empty() && links.size() == springs.size() + 1,
      "Each strand must have links.size() == springs.size() + 1.");

    const bool isEntStrand = this->isEntanglementStrand(strandIdx);
    if (isEntStrand) {
      const Eigen::Index sp0 = static_cast<Eigen::Index>(springs[0]);
      RUNTIME_EXP_IFN(links.size() == 2,
                      "Entanglement strand must connect exactly two links.");
      RUNTIME_EXP_IFN(
        this->linkIsEntanglement[static_cast<Eigen::Index>(links[0])] &&
          this->linkIsEntanglement[static_cast<Eigen::Index>(links[1])],
        "Entanglement strand endpoints must be entanglement links.");
      RUNTIME_EXP_IFN(
        APPROX_EQUAL(this->springContourLength[sp0], 1.0, 1e-9) &&
          APPROX_EQUAL(
            this->strandContourLength[static_cast<Eigen::Index>(strandIdx)],
            1.0,
            1e-9),
        "Entanglement strand and spring must have contour length 1.0.");
    }

    double sumSubContour = 0.0;
    double sumPartitions = 0.0;
    const double totalN =
      this->strandContourLength[static_cast<Eigen::Index>(strandIdx)];

    for (size_t m = 0; m < springs.size(); ++m) {
      const size_t spIdx = springs[m];
      RUNTIME_EXP_IFN(spIdx < this->nrOfSprings,
                      "Strand references out-of-range spring index.");
      const Eigen::Index spE = static_cast<Eigen::Index>(spIdx);
      RUNTIME_EXP_IFN(this->strandIndexOfSpring[spE] ==
                        static_cast<int>(strandIdx),
                      "Spring <-> strand index mismatch.");
      RUNTIME_EXP_IFN(this->springIndexA[spE] == static_cast<int>(links[m]) &&
                        this->springIndexB[spE] ==
                          static_cast<int>(links[m + 1]),
                      "Spring endpoint ordering along strand is inconsistent.");
      sumSubContour += this->springContourLength[spE];
      sumPartitions += this->springPartitions[spE];
      RUNTIME_EXP_IFN(APPROX_EQUAL(this->springContourLength[spE],
                                   this->springPartitions[spE] * totalN,
                                   1e-6),
                      "springContourLength must equal springPartitions * "
                      "strandContourLength.");
    }
    RUNTIME_EXP_IFN(
      APPROX_EQUAL(sumSubContour, totalN, 1e-6),
      "Sub-spring contour lengths must sum to strandContourLength.");
    RUNTIME_EXP_IFN(APPROX_EQUAL(sumPartitions, 1.0, 1e-6),
                    "Sub-spring partitions along strand must sum to 1.0.");

    if (!isEntStrand) {
      const bool isAllEntangledLoop =
        this->isLoopingStrand(strandIdx) &&
        this->linkIsEntanglement[static_cast<Eigen::Index>(links.front())];
      for (size_t j = 0; j < links.size(); ++j) {
        const Eigen::Index lIdx = static_cast<Eigen::Index>(links[j]);
        const bool expectedEnt =
          isAllEntangledLoop || ((j != 0) && (j + 1 != links.size()));
        RUNTIME_EXP_IFN(this->linkIsEntanglement[lIdx] == expectedEnt,
                        "Polymer strand endpoints must be non-entanglement "
                        "nodes (unless all-entangled loop) and interior "
                        "links must be entanglements.");
        RUNTIME_EXP_IFN(std::find(this->strandIndicesOfLink[links[j]].begin(),
                                  this->strandIndicesOfLink[links[j]].end(),
                                  strandIdx) !=
                          this->strandIndicesOfLink[links[j]].end(),
                        "Strand missing from strandIndicesOfLink.");
      }
    }
  }

  for (size_t i = 0; i < this->nrOfSprings; ++i) {
    const Eigen::Index sE = static_cast<Eigen::Index>(i);
    RUNTIME_EXP_IFN(std::isfinite(this->springContourLength[sE]) &&
                      this->springContourLength[sE] > 0.0,
                    "Spring contour length must be finite and positive.");
    RUNTIME_EXP_IFN(std::isfinite(this->springPartitions[sE]) &&
                      this->springPartitions[sE] > 0.0,
                    "Spring partition must be finite and positive.");
    const int a = this->springIndexA[sE];
    const int b = this->springIndexB[sE];
    if (a < 0 || b < 0) {
      RUNTIME_EXP_IFN(a == -1 && b == -1 && this->strandIndexOfSpring[sE] == -1,
                      "Disabled spring must have -1 indices and strand.");
    } else {
      RUNTIME_EXP_IFN(a < static_cast<int>(this->nrOfLinks) &&
                        b < static_cast<int>(this->nrOfLinks),
                      "Spring link endpoint index out of range.");
      RUNTIME_EXP_IFN(this->strandIndexOfSpring[sE] >= 0 &&
                        this->strandIndexOfSpring[sE] <
                          static_cast<int>(this->nrOfStrands),
                      "Active spring must map to a valid strand.");
    }
  }

  RUNTIME_EXP_IFN(this->coordinates.allFinite(),
                  "Non-finite link coordinate detected.");
  if (u.size() > 0) {
    RUNTIME_EXP_IFN(u.allFinite(), "Non-finite displacement detected.");
  }
  RUNTIME_EXP_IFN(this->springBoxOffset.allFinite(),
                  "Non-finite springBoxOffset detected.");
}

} // namespace pylimer_tools::sim::mehp
