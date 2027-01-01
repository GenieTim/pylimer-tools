#include "MEHPNetwork.h"
#include "MEHPNetworkInternal.h"

#include "../utils/ParallelExceptionGuard.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

namespace pylimer_tools::sim::mehp {

using detail::computeSpringStiffness;
using detail::mergeTwoSpringsWithoutRemoval;

namespace {

  /**
   * @brief Compute minimum allowed sub-spring partition fraction alpha on a
   * strand of total contour length @p strandN.
   */
  double computeMinAlpha(const double strandN,
                         const double oneOverSpringPartitionUpperLimit)
  {
    if (oneOverSpringPartitionUpperLimit > 0.0) {
      return (strandN > 0.0)
               ? (1.0 / (oneOverSpringPartitionUpperLimit * strandN))
               : 1.0;
    }
    return 1e-9;
  }

  /**
   * @brief Contour fraction which equalizes the tension of two adjacent
   * sub-springs with the given squared end-to-end distances.
   */
  double computeIdealPartitionFraction(const double distanceBackSquared,
                                       const double distanceForwardSquared)
  {
    if (distanceBackSquared <= 0.0 && distanceForwardSquared <= 0.0) {
      return 0.5;
    }
    if (distanceBackSquared <= 0.0) {
      return 0.0;
    }
    if (distanceForwardSquared <= 0.0) {
      return 1.0;
    }
    return 1.0 /
           (1.0 + std::sqrt(distanceForwardSquared / distanceBackSquared));
  }

  /**
   * @brief Restrict a partition fraction such that neither sub-spring gets
   * shorter than allowed by @p oneOverSpringPartitionUpperLimit.
   *
   * @param totalL Sum of the two adjacent partitions
   */
  double clampPartitionFraction(const double fraction,
                                const double totalL,
                                const double strandN,
                                const double oneOverSpringPartitionUpperLimit)
  {
    if (oneOverSpringPartitionUpperLimit > 0.0) {
      const double limit =
        (totalL * strandN > 0.0)
          ? std::clamp(1.0 /
                         (oneOverSpringPartitionUpperLimit * totalL * strandN),
                       0.0,
                       0.5)
          : 0.5;
      return std::clamp(fraction, limit, 1.0 - limit);
    }
    return std::clamp(fraction, 1e-12, 1.0 - 1e-12);
  }

  /**
   * @brief Replace the end-to-end distances `d_i` in @p values by the contour
   * lengths `N_i` minimizing `sum(d_i^2 / N_i)` subject to `sum(N_i) =
   * totalLength` and `N_i >= minLength`.
   *
   * The solution is `N_i = max(minLength, d_i * scale)`. Springs below the
   * minimum are pinned to it, which only ever reduces `scale`, until no further
   * spring gets pinned.
   */
  void distributeContourLength(std::vector<double>& values,
                               const double totalLength,
                               const double minLength)
  {
    const double nValues = static_cast<double>(values.size());
    if (totalLength <= nValues * minLength) {
      std::fill(values.begin(), values.end(), totalLength / nValues);
      return;
    }
    double scale = 0.0;
    size_t nPinned = 0;
    bool pinnedMore = true;
    while (pinnedMore) {
      double freeDistance = 0.0;
      size_t nPinnedNow = 0;
      for (const double distance : values) {
        // nothing is pinned in the first pass, where scale is still unknown
        if (scale > 0.0 && distance * scale <= minLength) {
          ++nPinnedNow;
        } else {
          freeDistance += distance;
        }
      }
      if (freeDistance <= 0.0) {
        // all springs have zero length: any distribution is optimal
        std::fill(values.begin(), values.end(), totalLength / nValues);
        return;
      }
      pinnedMore = (scale == 0.0) || (nPinnedNow > nPinned);
      nPinned = nPinnedNow;
      scale =
        (totalLength - static_cast<double>(nPinned) * minLength) / freeDistance;
    }

    for (double& value : values) {
      value = std::max(minLength, value * scale);
    }
  }

  struct CrosslinkHopCandidate
  {
    size_t strandIdx = 0;
    bool atFront = true;
    size_t currentEndSpring = 0;
  };

  /**
   * @brief Collect candidate target branch ends around crosslink @p xlinkIdx,
   * checking both `front()` and `back()` ends independently so primary loops
   * offer both ends as hop targets.
   */
  std::vector<CrosslinkHopCandidate> collectCrosslinkHopCandidates(
    const MEHPNetwork& net,
    const size_t xlinkIdx,
    const size_t srcSpringIdx,
    const size_t srcStrandIdx,
    const double oneOverSpringPartitionUpperLimit,
    const bool respectLoops)
  {
    std::vector<CrosslinkHopCandidate> candidates;
    for (const size_t candStrandIdx : net.strandIndicesOfLink[xlinkIdx]) {
      const std::vector<size_t>& candSprings =
        net.springIndicesOfStrand[candStrandIdx];
      const std::vector<size_t>& candLinks =
        net.linkIndicesOfStrand[candStrandIdx];
      if (net.isEntanglementStrand(candStrandIdx) || candSprings.empty() ||
          candLinks.empty()) {
        continue;
      }
      if (respectLoops && net.isLoopingStrand(candStrandIdx) &&
          candStrandIdx != srcStrandIdx) {
        continue;
      }
      const double tgtN =
        net.strandContourLength[static_cast<Eigen::Index>(candStrandIdx)];
      const double tgtMinAlpha =
        computeMinAlpha(tgtN, oneOverSpringPartitionUpperLimit);
      if (tgtMinAlpha * static_cast<double>(candSprings.size() + 1) >= 1.0) {
        continue;
      }
      if (candLinks.front() == xlinkIdx) {
        const size_t frontSpring = candSprings.front();
        if (frontSpring != srcSpringIdx &&
            net.isPartOfSpring(xlinkIdx, frontSpring)) {
          candidates.push_back(
            CrosslinkHopCandidate{ candStrandIdx, true, frontSpring });
        }
      }
      if (candLinks.back() == xlinkIdx &&
          (candLinks.front() != xlinkIdx || candSprings.size() > 1)) {
        const size_t backSpring = candSprings.back();
        if (backSpring != srcSpringIdx &&
            net.isPartOfSpring(xlinkIdx, backSpring)) {
          candidates.push_back(
            CrosslinkHopCandidate{ candStrandIdx, false, backSpring });
        }
      }
    }
    return candidates;
  }

  /**
   * @brief Return candidate link displacement or zero if displacement vector is
   * omitted.
   */
  Eigen::Vector3d displacementAt(const Eigen::VectorXd* u, const size_t linkIdx)
  {
    if (u == nullptr || u->size() == 0) {
      return Eigen::Vector3d::Zero();
    }
    return u->segment<3>(3 * static_cast<Eigen::Index>(linkIdx));
  }

  /**
   * @brief Split an existing sub-spring cleanly into `existingSpringIdx`
   * `[oldA -> insertedLinkIdx]` and `newSpringIdx` `[insertedLinkIdx -> oldB]`.
   *
   * Updates connectivity arrays, `linkIndicesOfStrand`,
   * `springIndicesOfStrand`, `strandIndicesOfLink`, `springPartitions`,
   * `springContourLength`, and box offsets.
   */
  void insertLinkOntoSubSpring(MEHPNetwork& net,
                               const Eigen::VectorXd& u,
                               const size_t strandIdx,
                               const size_t subSpringPos,
                               const size_t existingSpringIdx,
                               const size_t newSpringIdx,
                               const size_t insertedLinkIdx,
                               const double firstSubSpringPartition,
                               const bool is2D)
  {
    const Eigen::Index dividedE = static_cast<Eigen::Index>(existingSpringIdx);
    const Eigen::Index addedE = static_cast<Eigen::Index>(newSpringIdx);
    const Eigen::Index strandE = static_cast<Eigen::Index>(strandIdx);

    const int partnerBInt = net.springIndexB[dividedE];
    const double oldPartition = net.springPartitions[dividedE];
    const double secondPartition = oldPartition - firstSubSpringPartition;
    RUNTIME_EXP_IFN(firstSubSpringPartition > 0.0 && secondPartition > 0.0,
                    "Split spring partitions must be strictly positive.");

    const Eigen::Vector3d distanceBefore =
      net.evaluateSpringVector(u, existingSpringIdx, is2D);

    net.springIndexB[dividedE] = static_cast<int>(insertedLinkIdx);

    net.springIndexA[addedE] = static_cast<int>(insertedLinkIdx);
    net.springIndexB[addedE] = partnerBInt;

    net.strandIndexOfSpring[addedE] = static_cast<int>(strandIdx);
    net.springIsEntanglement[addedE] = false;
    net.springBoxOffset.segment<3>(3 * addedE) = Eigen::Vector3d::Zero();

    net.springIndicesOfStrand[strandIdx].insert(
      net.springIndicesOfStrand[strandIdx].begin() +
        static_cast<std::ptrdiff_t>(subSpringPos) + 1,
      newSpringIdx);
    net.linkIndicesOfStrand[strandIdx].insert(
      net.linkIndicesOfStrand[strandIdx].begin() +
        static_cast<std::ptrdiff_t>(subSpringPos) + 1,
      insertedLinkIdx);
    pylimer_tools::utils::addIfNotContained(
      net.strandIndicesOfLink[insertedLinkIdx], strandIdx);

    net.realignSlipLinkToImages(
      u, insertedLinkIdx, existingSpringIdx, newSpringIdx, is2D);

    net.springPartitions[dividedE] = firstSubSpringPartition;
    net.springPartitions[addedE] = secondPartition;
    const double strandN = net.strandContourLength[strandE];
    net.springContourLength[dividedE] = firstSubSpringPartition * strandN;
    net.springContourLength[addedE] = secondPartition * strandN;

    const Eigen::Vector3d distanceAfter =
      net.evaluateSpringVector(u, existingSpringIdx, is2D) +
      net.evaluateSpringVector(u, newSpringIdx, is2D);
    if (net.assumeBoxLargeEnough) {
      Eigen::Vector3d diff = distanceAfter - distanceBefore;
      net.box.handlePBC(diff);
      if (is2D) {
        diff[2] = 0.0;
      }
      RUNTIME_EXP_IFN(
        diff.norm() < 1e-7,
        "Splitting a spring must preserve total end-to-end vector.");
    } else {
      RUNTIME_EXP_IFN(
        pylimer_tools::utils::vector_approx_equal(
          distanceBefore, distanceAfter, 1e-7),
        "Splitting a spring must preserve total end-to-end vector.");
    }
  }

  /**
   * @brief Collect unique adjacent link neighbors and attached springs for
   * local reversible slip-link swap energy checks.
   */
  std::vector<size_t> collectLocalNeighborsForLinks(
    const MEHPNetwork& net,
    const std::vector<size_t>& centerLinks)
  {
    std::vector<size_t> neighbors = centerLinks;
    std::vector<size_t> springIndicesBuf;
    for (const size_t linkIdx : centerLinks) {
      net.getSpringIndicesOfLinkInto(linkIdx, springIndicesBuf);
      for (const size_t spIdx : springIndicesBuf) {
        neighbors.push_back(net.getOtherLinkOfSpring(spIdx, linkIdx));
      }
    }
    pylimer_tools::utils::sort_remove_duplicates(neighbors);
    return neighbors;
  }

} // namespace

// =============================================================================
// Slip-Link Insertion & Kinematics
// =============================================================================

double
MEHPNetwork::computeClampedInverseSpringContourLength(
  const bool isPartialSpring,
  const double springContourLen,
  const double strandContourLen,
  const double oneOverSpringPartitionUpperLimit)
{
  if (!isPartialSpring) {
    return (springContourLen > 0.0) ? (1.0 / springContourLen)
                                    : oneOverSpringPartitionUpperLimit;
  }
  if (oneOverSpringPartitionUpperLimit > 0.0) {
    const double upperLimit = oneOverSpringPartitionUpperLimit;
    const double remainingLength = strandContourLen - (1.0 / upperLimit);
    const double lowerLimit = (remainingLength > 0.0)
                                ? std::min(1.0 / remainingLength, upperLimit)
                                : upperLimit;
    const double rawInv =
      (springContourLen > 0.0) ? (1.0 / springContourLen) : upperLimit;
    return std::clamp(rawInv, lowerLimit, upperLimit);
  }
  if (springContourLen > 0.0) {
    const double rawInv = 1.0 / springContourLen;
    if (std::isfinite(rawInv)) {
      return rawInv;
    }
  }
  return std::max(strandContourLen, 1.0);
}

size_t
MEHPNetwork::addSlipLinks(
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  Eigen::VectorXd* u,
  const bool clampAlpha)
{
  return this->addSlipLinks(entanglements.strandIdx1,
                            entanglements.strandIdx2,
                            entanglements.x,
                            entanglements.y,
                            entanglements.z,
                            entanglements.alpha1,
                            entanglements.alpha2,
                            u,
                            clampAlpha);
}

size_t
MEHPNetwork::addSlipLinks(const std::vector<size_t>& strandIdx1,
                          const std::vector<size_t>& strandIdx2,
                          const Eigen::VectorXd& x,
                          const Eigen::VectorXd& y,
                          const Eigen::VectorXd& z,
                          Eigen::VectorXd* u,
                          const bool clampAlpha)
{
  const std::vector<double> halfAlphas(strandIdx1.size(), 0.5);
  return this->addSlipLinks(
    strandIdx1, strandIdx2, x, y, z, halfAlphas, halfAlphas, u, clampAlpha);
}

size_t
MEHPNetwork::addSlipLinks(const std::vector<size_t>& strandIdx1,
                          const std::vector<size_t>& strandIdx2,
                          const Eigen::VectorXd& x,
                          const Eigen::VectorXd& y,
                          const Eigen::VectorXd& z,
                          const std::vector<double>& alpha1,
                          const std::vector<double>& alpha2,
                          Eigen::VectorXd* u,
                          const bool clampAlpha)
{
  const size_t nNewSlipLinks = strandIdx1.size();
  INVALIDARG_EXP_IFN(strandIdx2.size() == nNewSlipLinks &&
                       static_cast<size_t>(x.size()) == nNewSlipLinks &&
                       static_cast<size_t>(y.size()) == nNewSlipLinks &&
                       static_cast<size_t>(z.size()) == nNewSlipLinks &&
                       alpha1.size() == nNewSlipLinks &&
                       alpha2.size() == nNewSlipLinks,
                     "Input vector sizes to addSlipLinks must match.");
  if (u != nullptr) {
    INVALIDARG_EXP_IFN(
      u->size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
      "Displacement vector u must match existing nrOfLinks before "
      "addSlipLinks.");
  }

  for (size_t i = 0; i < nNewSlipLinks; ++i) {
    INVALIDARG_EXP_IFN(strandIdx1[i] < this->nrOfStrands &&
                         strandIdx2[i] < this->nrOfStrands,
                       "Strand index out of range in addSlipLinks.");
    INVALIDARG_EXP_IFN(!this->isEntanglementStrand(strandIdx1[i]) &&
                         !this->isEntanglementStrand(strandIdx2[i]),
                       "Cannot place slip-link on an entanglement coupling "
                       "strand.");
    if (!clampAlpha) {
      INVALIDARG_EXP_IFN(APPROX_WITHIN(alpha1[i], 0.0, 1.0, 1e-9) &&
                           APPROX_WITHIN(alpha2[i], 0.0, 1.0, 1e-9),
                         "Slip-link alpha fraction must lie within [0, 1].");
    }
  }

  if (nNewSlipLinks == 0) {
    return 0;
  }

  const size_t oldNrOfLinks = this->nrOfLinks;
  const size_t oldNrOfSprings = this->nrOfSprings;
  const Eigen::Index newTotalLinksE =
    static_cast<Eigen::Index>(oldNrOfLinks + nNewSlipLinks);
  const Eigen::Index newTotalSpringsE =
    static_cast<Eigen::Index>(oldNrOfSprings + 2 * nNewSlipLinks);

  this->coordinates.conservativeResize(3 * newTotalLinksE);
  this->linkIsEntanglement.conservativeResize(newTotalLinksE);
  this->oldAtomIds.conservativeResize(newTotalLinksE);
  this->oldAtomTypes.conservativeResize(newTotalLinksE);
  this->nrOfCrosslinkSwapsEndured.conservativeResize(newTotalLinksE);
  this->strandIndicesOfLink.resize(oldNrOfLinks + nNewSlipLinks);

  this->linkIsEntanglement.tail(static_cast<Eigen::Index>(nNewSlipLinks)) =
    true;
  this->oldAtomIds.tail(static_cast<Eigen::Index>(nNewSlipLinks)) = -1;
  this->oldAtomTypes.tail(static_cast<Eigen::Index>(nNewSlipLinks)) = 1;
  this->nrOfCrosslinkSwapsEndured.tail(
    static_cast<Eigen::Index>(nNewSlipLinks)) = 0;

  this->springIndexA.conservativeResize(newTotalSpringsE);
  this->springIndexB.conservativeResize(newTotalSpringsE);
  this->springBoxOffset.conservativeResize(3 * newTotalSpringsE);
  this->springBoxOffset.tail(static_cast<Eigen::Index>(6 * nNewSlipLinks))
    .setZero();
  this->springContourLength.conservativeResize(newTotalSpringsE);
  this->springPartitions.conservativeResize(newTotalSpringsE);
  this->strandIndexOfSpring.conservativeResize(newTotalSpringsE);
  this->springIsEntanglement.conservativeResize(newTotalSpringsE);
  this->springIsEntanglement.tail(
    static_cast<Eigen::Index>(2 * nNewSlipLinks)) = false;

  Eigen::VectorXd localU;
  Eigen::VectorXd* activeU = u;
  if (activeU != nullptr) {
    activeU->conservativeResize(3 * newTotalLinksE);
    activeU->tail(static_cast<Eigen::Index>(3 * nNewSlipLinks)).setZero();
  } else {
    localU = Eigen::VectorXd::Zero(3 * newTotalLinksE);
    activeU = &localU;
  }

  this->nrOfLinks += nNewSlipLinks;
  this->nrOfSprings += 2 * nNewSlipLinks;

  size_t nextSpringIdx = oldNrOfSprings;
  for (size_t i = 0; i < nNewSlipLinks; ++i) {
    const size_t newLinkIdx = oldNrOfLinks + i;
    const Eigen::Index iE = static_cast<Eigen::Index>(i);
    Eigen::Vector3d linkPos(x[iE], y[iE], z[iE]);
    this->box.wrapPosition(linkPos);
    this->coordinates.segment<3>(3 * static_cast<Eigen::Index>(newLinkIdx)) =
      linkPos;

    const std::array<size_t, 2> targetStrands = { strandIdx1[i],
                                                  strandIdx2[i] };
    const std::array<double, 2> targetAlphas = { alpha1[i], alpha2[i] };

    for (size_t leg = 0; leg < 2; ++leg) {
      const size_t strandIdx = targetStrands[leg];
      const std::vector<size_t>& strandSprings =
        this->springIndicesOfStrand[strandIdx];
      RUNTIME_EXP_IFN(!strandSprings.empty(),
                      "Target strand has no springs in addSlipLinks.");

      double alpha = targetAlphas[leg];
      if (clampAlpha) {
        const double totalN =
          this->strandContourLength[static_cast<Eigen::Index>(strandIdx)];
        const double epsAlpha =
          (totalN > 0.0) ? std::min(1e-6, 0.25 / std::max(totalN, 1.0)) : 1e-6;
        alpha = std::clamp(alpha, epsAlpha, 1.0 - epsAlpha);
      } else {
        alpha = std::clamp(alpha, 1e-9, 1.0 - 1e-9);
      }

      double summedAlpha = 0.0;
      size_t subSpringPos = strandSprings.size() - 1;
      for (size_t k = 0; k < strandSprings.size(); ++k) {
        const double segAlpha =
          this->springPartitions[static_cast<Eigen::Index>(strandSprings[k])];
        if (summedAlpha + segAlpha >= alpha || k + 1 == strandSprings.size()) {
          subSpringPos = k;
          break;
        }
        summedAlpha += segAlpha;
      }

      const size_t dividedSpringIdx = strandSprings[subSpringPos];
      const double segAlpha =
        this->springPartitions[static_cast<Eigen::Index>(dividedSpringIdx)];
      double localAlpha = alpha - summedAlpha;
      const double minLocal = std::min(1e-7, 0.25 * segAlpha);
      if (clampAlpha || APPROX_WITHIN(localAlpha, 0.0, segAlpha, 1e-9)) {
        localAlpha = std::clamp(localAlpha, minLocal, segAlpha - minLocal);
      }

      const size_t newSpringIdx = nextSpringIdx++;
      insertLinkOntoSubSpring(*this,
                              *activeU,
                              strandIdx,
                              subSpringPos,
                              dividedSpringIdx,
                              newSpringIdx,
                              newLinkIdx,
                              localAlpha,
                              false);
    }
  }

  assert(nextSpringIdx == this->nrOfSprings);
  this->recomputeMeanContourLengths();
  return nNewSlipLinks;
}

size_t
MEHPNetwork::randomlyAddSlipLinks(const size_t nrOfEntanglementsToSample,
                                  const double cutoff,
                                  const size_t minNrOfEntanglements,
                                  const double sameStrandCutoff,
                                  const int crossLinkerType,
                                  const std::string& seed,
                                  Eigen::VectorXd* u,
                                  const bool clampAlpha)
{
  if (nrOfEntanglementsToSample == 0 || this->nrOfStrands == 0) {
    RUNTIME_EXP_IFN(minNrOfEntanglements == 0,
                    "Cannot add the minimum number of slip-links: there is "
                    "nothing to sample.");
    return 0;
  }
  if (u != nullptr) {
    INVALIDARG_EXP_IFN(
      u->size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
      "Displacement vector u size mismatch in randomlyAddSlipLinks.");
  }

  // Collect polymer strands (non-entanglement strands with endpoints)
  std::vector<size_t> includedNetworkStrands;
  includedNetworkStrands.reserve(this->nrOfStrands);
  std::vector<long int> linkToCuNode(this->nrOfLinks, -1);
  std::vector<size_t> cuNodeToLink;

  for (size_t s = 0; s < this->nrOfStrands; ++s) {
    if (this->isEntanglementStrand(s) ||
        this->linkIndicesOfStrand[s].size() < 2) {
      continue;
    }
    const size_t endA = this->linkIndicesOfStrand[s].front();
    const size_t endB = this->linkIndicesOfStrand[s].back();
    if (this->linkIsEntanglement[static_cast<Eigen::Index>(endA)] ||
        this->linkIsEntanglement[static_cast<Eigen::Index>(endB)]) {
      continue;
    }
    includedNetworkStrands.push_back(s);
    if (linkToCuNode[endA] < 0) {
      linkToCuNode[endA] = static_cast<long int>(cuNodeToLink.size());
      cuNodeToLink.push_back(endA);
    }
    if (linkToCuNode[endB] < 0) {
      linkToCuNode[endB] = static_cast<long int>(cuNodeToLink.size());
      cuNodeToLink.push_back(endB);
    }
  }

  if (includedNetworkStrands.empty()) {
    RUNTIME_EXP_IFN(minNrOfEntanglements == 0,
                    "Cannot add the minimum number of slip-links: there are no "
                    "strands to place them on.");
    return 0;
  }

  const size_t nCuNodes = cuNodeToLink.size();
  const size_t nCuStrands = includedNetworkStrands.size();

  CrosslinkerUniverse cu;
  cu.xlinkX.resize(nCuNodes);
  cu.xlinkY.resize(nCuNodes);
  cu.xlinkZ.resize(nCuNodes);
  cu.xlinkTypes.resize(nCuNodes, crossLinkerType);
  std::vector<size_t> nodeDegree(nCuNodes, 0);

  for (size_t cuNode = 0; cuNode < nCuNodes; ++cuNode) {
    const size_t lIdx = cuNodeToLink[cuNode];
    const Eigen::Index lIdxE = static_cast<Eigen::Index>(lIdx);
    const Eigen::Vector3d pos =
      this->coordinates.segment<3>(3 * lIdxE) + displacementAt(u, lIdx);
    cu.xlinkX[cuNode] = pos[0];
    cu.xlinkY[cuNode] = pos[1];
    cu.xlinkZ[cuNode] = pos[2];
    if (lIdxE < this->oldAtomTypes.size()) {
      cu.xlinkTypes[cuNode] = this->oldAtomTypes[lIdxE];
    }
  }

  for (const size_t sIdx : includedNetworkStrands) {
    const size_t cuA = static_cast<size_t>(
      linkToCuNode[this->linkIndicesOfStrand[sIdx].front()]);
    const size_t cuB =
      static_cast<size_t>(linkToCuNode[this->linkIndicesOfStrand[sIdx].back()]);
    nodeDegree[cuA] += 1;
    nodeDegree[cuB] += 1;
  }

  cu.strandFrom.resize(nCuStrands);
  cu.strandTo.resize(nCuStrands);
  cu.beadsInStrand.resize(nCuStrands);
  const double b =
    (this->defaultBondLength > 0.0) ? this->defaultBondLength : 1.0;
  const double b2 = (this->defaultR02 > 0.0) ? this->defaultR02 : (b * b);
  cu.beadDistanceInStrand.assign(nCuStrands, b);
  cu.meanSquaredBeadDistanceInStrand.assign(nCuStrands, b2);

  std::vector<bool> strandIsReversed(nCuStrands, false);
  for (size_t k = 0; k < nCuStrands; ++k) {
    const size_t sIdx = includedNetworkStrands[k];
    const size_t cuA = static_cast<size_t>(
      linkToCuNode[this->linkIndicesOfStrand[sIdx].front()]);
    const size_t cuB =
      static_cast<size_t>(linkToCuNode[this->linkIndicesOfStrand[sIdx].back()]);
    const bool aIsFree =
      (nodeDegree[cuA] == 1 && cu.xlinkTypes[cuA] != crossLinkerType);
    const bool bIsFree =
      (nodeDegree[cuB] == 1 && cu.xlinkTypes[cuB] != crossLinkerType);
    const int nBonds = static_cast<int>(
      std::round(this->strandContourLength[static_cast<Eigen::Index>(sIdx)]));
    const int nFreeEnds = static_cast<int>(aIsFree) + static_cast<int>(bIsFree);
    cu.beadsInStrand[k] = std::max(0, nBonds - 1 + nFreeEnds);
    if (aIsFree && !bIsFree) {
      cu.strandFrom[k] = static_cast<long int>(cuB);
      cu.strandTo[k] = -1;
      strandIsReversed[k] = true;
    } else {
      cu.strandFrom[k] = aIsFree ? -1 : static_cast<long int>(cuA);
      cu.strandTo[k] = bIsFree ? -1 : static_cast<long int>(cuB);
    }
  }

  pylimer_tools::topo::entanglement_detection::StrandPairEntanglements sampled =
    pylimer_tools::topo::entanglement_detection::
      randomlyFindEntanglementsOnDemand(this->box,
                                        cu,
                                        nrOfEntanglementsToSample,
                                        cutoff,
                                        0.0,
                                        minNrOfEntanglements,
                                        sameStrandCutoff,
                                        seed,
                                        false);
  for (size_t e = 0; e < sampled.size(); ++e) {
    const size_t localS1 = sampled.strandIdx1[e];
    const size_t localS2 = sampled.strandIdx2[e];
    if (strandIsReversed[localS1]) {
      sampled.alpha1[e] = 1.0 - sampled.alpha1[e];
    }
    if (strandIsReversed[localS2]) {
      sampled.alpha2[e] = 1.0 - sampled.alpha2[e];
    }
    sampled.strandIdx1[e] = includedNetworkStrands[localS1];
    sampled.strandIdx2[e] = includedNetworkStrands[localS2];
  }

  return this->addSlipLinks(sampled, u, clampAlpha);
}

void
MEHPNetwork::realignSlipLinkToImages(const Eigen::VectorXd& u,
                                     const size_t slipLinkIdx,
                                     const size_t springIdx1,
                                     const size_t springIdx2,
                                     const bool is2D)
{
  const Eigen::Index s1E = static_cast<Eigen::Index>(springIdx1);
  const Eigen::Index s2E = static_cast<Eigen::Index>(springIdx2);
  const Eigen::Index slipE = static_cast<Eigen::Index>(slipLinkIdx);
  INVALIDARG_EXP_IFN(springIdx1 < this->nrOfSprings &&
                       springIdx2 < this->nrOfSprings &&
                       slipLinkIdx < this->nrOfLinks,
                     "Index out of range in realignSlipLinkToImages.");
  INVALIDARG_EXP_IFN(this->springIndexB[s1E] == static_cast<int>(slipLinkIdx) &&
                       this->springIndexA[s2E] == static_cast<int>(slipLinkIdx),
                     "Sub-springs must meet head-to-tail at the slip-link.");

  const Eigen::Vector3d totalOffset =
    this->springBoxOffset.segment<3>(3 * s1E) +
    this->springBoxOffset.segment<3>(3 * s2E);
  const Eigen::Vector3d totalDistanceBefore =
    this->evaluateSpringVector(u, springIdx1, is2D) +
    this->evaluateSpringVector(u, springIdx2, is2D);

  const Eigen::Index srcIdx =
    static_cast<Eigen::Index>(this->springIndexA[s1E]);
  const Eigen::Index dstIdx =
    static_cast<Eigen::Index>(this->springIndexB[s2E]);
  const Eigen::Vector3d sourceCoords =
    this->coordinates.segment<3>(3 * srcIdx) + u.segment<3>(3 * srcIdx);
  const Eigen::Vector3d viaCoords =
    this->coordinates.segment<3>(3 * slipE) + u.segment<3>(3 * slipE);
  const Eigen::Vector3d targetCoords =
    this->coordinates.segment<3>(3 * dstIdx) + u.segment<3>(3 * dstIdx);

  const Eigen::Vector3d aVec = viaCoords - sourceCoords;
  const Eigen::Vector3d bVec = (targetCoords - viaCoords) + totalOffset;

  Eigen::Vector3d bestOffset = Eigen::Vector3d::Zero();
  if (this->box.isOrthogonal()) {
    const size_t nActiveDirs = is2D ? 2 : 3;
    for (size_t dir = 0; dir < nActiveDirs; ++dir) {
      const Eigen::Index d = static_cast<Eigen::Index>(dir);
      const double Ld = this->L[dir];
      const double mStar = (bVec[d] - aVec[d]) / (2.0 * Ld);
      const long int mRound = std::lround(mStar);
      double bestScore = std::numeric_limits<double>::infinity();
      long int bestM = mRound;
      for (long int m = mRound - 1; m <= mRound + 1; ++m) {
        const double off = static_cast<double>(m) * Ld;
        const double v1 = aVec[d] + off;
        const double v2 = bVec[d] - off;
        const double score = v1 * v1 + v2 * v2;
        if (score < bestScore) {
          bestScore = score;
          bestM = m;
        }
      }
      bestOffset[d] = static_cast<double>(bestM) * Ld;
    }
  } else {
    const Eigen::Matrix3d& Hred = this->box.getReducedCellMatrix();
    const Eigen::Matrix3d& HredInv = this->box.getReducedInverseCellMatrix();
    const Eigen::Vector3d mStar = HredInv * (0.5 * (bVec - aVec));
    const Eigen::Array3li mRound(
      std::lround(mStar[0]), std::lround(mStar[1]), std::lround(mStar[2]));
    double bestScore = std::numeric_limits<double>::infinity();
    for (long int d0 = -1; d0 <= 1; ++d0) {
      for (long int d1 = -1; d1 <= 1; ++d1) {
        for (long int d2 = -1; d2 <= 1; ++d2) {
          const Eigen::Vector3d mVec(static_cast<double>(mRound[0] + d0),
                                     static_cast<double>(mRound[1] + d1),
                                     static_cast<double>(mRound[2] + d2));
          const Eigen::Vector3d off = Hred * mVec;
          if (is2D && std::abs(off[2]) > 1e-12) {
            continue;
          }
          const Eigen::Vector3d v1 = aVec + off;
          const Eigen::Vector3d v2 = bVec - off;
          const double score = v1.squaredNorm() + v2.squaredNorm();
          if (score < bestScore) {
            bestScore = score;
            bestOffset = off;
          }
        }
      }
    }
  }

  this->springBoxOffset.segment<3>(3 * s1E) = bestOffset;
  this->springBoxOffset.segment<3>(3 * s2E) = totalOffset - bestOffset;

  const Eigen::Vector3d totalDistanceAfter =
    this->evaluateSpringVector(u, springIdx1, is2D) +
    this->evaluateSpringVector(u, springIdx2, is2D);
  assert(pylimer_tools::utils::vector_approx_equal<Eigen::Vector3d>(
    totalDistanceBefore, totalDistanceAfter, 1e-7));
}

double
MEHPNetwork::updateSpringPartitionAtLink(
  const size_t linkIdx,
  const Eigen::VectorXd& u,
  const double oneOverSpringPartitionUpperLimit,
  const bool is2D)
{
  INVALIDARG_EXP_IFN(linkIdx < this->nrOfLinks,
                     "Link index out of range in updateSpringPartitionAtLink.");
  INVALIDARG_EXP_IFN(
    this->linkIsEntanglement[static_cast<Eigen::Index>(linkIdx)],
    "Only entanglement/slip-links may adjust spring partitions.");

  double residualNorm = 0.0;
  size_t contributions = 0;

  for (const size_t strandIdx : this->strandIndicesOfLink[linkIdx]) {
    const std::vector<size_t>& links = this->linkIndicesOfStrand[strandIdx];
    if (links.size() < 3) {
      continue;
    }
    for (size_t partnerPos = 1; partnerPos + 1 < links.size(); ++partnerPos) {
      if (links[partnerPos] != linkIdx) {
        continue;
      }
      const size_t prevSpringIdx =
        this->springIndicesOfStrand[strandIdx][partnerPos - 1];
      const size_t nextSpringIdx =
        this->springIndicesOfStrand[strandIdx][partnerPos];
      const Eigen::Index prevE = static_cast<Eigen::Index>(prevSpringIdx);
      const Eigen::Index nextE = static_cast<Eigen::Index>(nextSpringIdx);

      const Eigen::Vector3d vecBack =
        this->evaluateSpringVectorFrom(u, prevSpringIdx, linkIdx, is2D);
      const double distanceBack = vecBack.squaredNorm();
      const Eigen::Vector3d vecForward =
        this->evaluateSpringVectorFrom(u, nextSpringIdx, linkIdx, is2D);
      const double distanceForward = vecForward.squaredNorm();

      const double currentS = this->springPartitions[prevE];
      const double nextS = this->springPartitions[nextE];
      const double totalL = currentS + nextS;
      const double strandN =
        this->strandContourLength[static_cast<Eigen::Index>(strandIdx)];

      const double idealValue = clampPartitionFraction(
        computeIdealPartitionFraction(distanceBack, distanceForward),
        totalL,
        strandN,
        oneOverSpringPartitionUpperLimit);

      const double idealM1 = 1.0 - idealValue;
      const double newS = idealValue * totalL;
      const double compS = idealM1 * totalL;

      double localRes = 0.0;
      if (idealValue > 0.0 && idealValue < 1.0 && strandN * totalL > 0.0) {
        const double iv2 = idealValue * idealValue;
        const double im12 = idealM1 * idealM1;
        localRes = std::fma(distanceBack, im12, -distanceForward * iv2) /
                   (im12 * iv2 * strandN * totalL);
      }
      residualNorm += std::abs(localRes);
      contributions += 2;

      this->springPartitions[prevE] = newS;
      this->springPartitions[nextE] = compS;
      this->springContourLength[prevE] = newS * strandN;
      this->springContourLength[nextE] = compS * strandN;
    }
  }

  return (contributions > 0)
           ? (residualNorm / static_cast<double>(contributions))
           : 0.0;
}

void
MEHPNetwork::equilibrateSpringPartitions(
  const Eigen::VectorXd& u,
  const double oneOverSpringPartitionUpperLimit,
  const bool is2D)
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");

  // every spring belongs to exactly one strand, hence strands are independent
  const long long nStrandsSigned = static_cast<long long>(this->nrOfStrands);
  pylimer_tools::utils::ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel if (nStrandsSigned > kMinSpringsForOpenMP / 2)
#endif
  {
    std::vector<double> lengths;
#ifdef OPENMP_FOUND
#pragma omp for schedule(static)
#endif
    for (long long strandIdxSigned = 0; strandIdxSigned < nStrandsSigned;
         ++strandIdxSigned) {
      exceptionGuard.run([&]() {
        const size_t strandIdx = static_cast<size_t>(strandIdxSigned);
        const std::vector<size_t>& links = this->linkIndicesOfStrand[strandIdx];
        const std::vector<size_t>& springs =
          this->springIndicesOfStrand[strandIdx];
        const double strandN =
          this->strandContourLength[static_cast<Eigen::Index>(strandIdx)];
        if (springs.size() < 2 || strandN <= 0.0) {
          return;
        }
        const double minLength = (oneOverSpringPartitionUpperLimit > 0.0)
                                   ? 1.0 / oneOverSpringPartitionUpperLimit
                                   : 1e-12 * strandN;

        // process each run of springs [first, last] connected by slip-links
        for (size_t first = 0, last = 0; first < springs.size();
             first = ++last) {
          while (last + 1 < springs.size() &&
                 this->linkIsEntanglement[static_cast<Eigen::Index>(
                   links[last + 1])]) {
            ++last;
          }
          if (last == first) {
            continue;
          }

          lengths.clear();
          double totalPartition = 0.0;
          for (size_t i = first; i <= last; ++i) {
            lengths.push_back(
              this->evaluateSpringVector(u, springs[i], is2D).norm());
            totalPartition +=
              this->springPartitions[static_cast<Eigen::Index>(springs[i])];
          }
          distributeContourLength(lengths, totalPartition * strandN, minLength);

          for (size_t i = first; i <= last; ++i) {
            const Eigen::Index sE = static_cast<Eigen::Index>(springs[i]);
            this->springContourLength[sE] = lengths[i - first];
            this->springPartitions[sE] = lengths[i - first] / strandN;
          }
        }
      });
    }
  }
  exceptionGuard.rethrowIfException();
}

double
MEHPNetwork::displaceToMeanPosition(
  Eigen::VectorXd& u,
  const bool is2D,
  const double oneOverSpringPartitionUpperLimit) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  if (this->nrOfLinks == 0 || this->nrOfSprings == 0) {
    return 0.0;
  }

  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(this->nrOfSprings);
  const Eigen::Index nLinksE = static_cast<Eigen::Index>(this->nrOfLinks);
  Eigen::Array3Xd objectiveDisp = Eigen::Array3Xd::Zero(3, nLinksE);
  Eigen::ArrayXd weightSum = Eigen::ArrayXd::Zero(nLinksE);
  Eigen::ArrayXd nSpringsPerLink = Eigen::ArrayXd::Zero(nLinksE);

  // The expensive part (stiffness and spring vector) is independent per
  // spring; only the accumulation onto the links is a scatter, which stays
  // serial (and thus bitwise reproducible).
  Eigen::Array3Xd weightedSprings(3, nSpringsE);
  Eigen::ArrayXd springWeights(nSpringsE);
#pragma omp parallel for schedule(static) if (nSpringsE > kMinSpringsForOpenMP)
  for (Eigen::Index s = 0; s < nSpringsE; ++s) {
    const Eigen::Index a = static_cast<Eigen::Index>(this->springIndexA[s]);
    const Eigen::Index b = static_cast<Eigen::Index>(this->springIndexB[s]);
    if (a < 0 || b < 0) {
      springWeights[s] = 0.0;
      weightedSprings.col(s).setZero();
      continue;
    }
    const double w =
      computeSpringStiffness(*this, s, oneOverSpringPartitionUpperLimit);

    const Eigen::Vector3d springVec =
      this->computeSpringVectorUnchecked(u, s, a, b, is2D);
    springWeights[s] = w;
    weightedSprings.col(s) = w * springVec.array();
  }

  for (Eigen::Index s = 0; s < nSpringsE; ++s) {
    const Eigen::Index a = static_cast<Eigen::Index>(this->springIndexA[s]);
    const Eigen::Index b = static_cast<Eigen::Index>(this->springIndexB[s]);
    if (a < 0 || b < 0) {
      continue;
    }
    const double w = springWeights[s];
    objectiveDisp.col(a) += weightedSprings.col(s);
    objectiveDisp.col(b) -= weightedSprings.col(s);
    if (a != b) {
      weightSum[a] += w;
      weightSum[b] += w;
      nSpringsPerLink[a] += 1.0;
      nSpringsPerLink[b] += 1.0;
    }
  }

  weightSum = (weightSum > 0.0).select(weightSum, 1.0);
  nSpringsPerLink = (nSpringsPerLink > 0.0).select(nSpringsPerLink, 1.0);

  const Eigen::Array3Xd remainingDisp =
    objectiveDisp.rowwise() / weightSum.transpose();

  Eigen::Array3Xd backForthDisp = Eigen::Array3Xd::Zero(3, nLinksE);
  for (Eigen::Index s = 0; s < nSpringsE; ++s) {
    const Eigen::Index a = static_cast<Eigen::Index>(this->springIndexA[s]);
    const Eigen::Index b = static_cast<Eigen::Index>(this->springIndexB[s]);
    if (a >= 0 && b >= 0 && a != b) {
      backForthDisp.col(a) += remainingDisp.col(b) / (nSpringsPerLink[a] * 2.0);
      backForthDisp.col(b) += remainingDisp.col(a) / (nSpringsPerLink[b] * 2.0);
    }
  }

  const Eigen::Matrix3Xd finalDisp = remainingDisp + backForthDisp;
  RUNTIME_EXP_IFN(
    finalDisp.allFinite(),
    "Non-finite displacement computed in displaceToMeanPosition.");
  u += finalDisp.reshaped();
  return finalDisp.colwise().norm().maxCoeff();
}

double
MEHPNetwork::displaceToMeanPosition(
  Eigen::VectorXd& u,
  const size_t linkIdx,
  const bool is2D,
  const double oneOverSpringPartitionUpperLimit) const
{
  std::vector<size_t> springIndices;
  this->getSpringIndicesOfLinkInto(linkIdx, springIndices);
  return this->displaceToMeanPosition(
    u, linkIdx, is2D, oneOverSpringPartitionUpperLimit, springIndices);
}

double
MEHPNetwork::displaceToMeanPosition(
  Eigen::VectorXd& u,
  const size_t linkIdx,
  const bool is2D,
  const double oneOverSpringPartitionUpperLimit,
  const std::vector<size_t>& springIndicesOfLink) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  INVALIDARG_EXP_IFN(linkIdx < this->nrOfLinks,
                     "Link index out of range in displaceToMeanPosition.");

  Eigen::Vector3d weightedDisp = Eigen::Vector3d::Zero();
  double weightTotal = 0.0;

  for (const size_t spIdx : springIndicesOfLink) {
    INVALIDARG_EXP_IFN(spIdx < this->nrOfSprings,
                       "Spring index out of range in displaceToMeanPosition.");
    if (this->isLoopingSpring(spIdx)) {
      continue;
    }
    const Eigen::Index sE = static_cast<Eigen::Index>(spIdx);
    const double w =
      computeSpringStiffness(*this, sE, oneOverSpringPartitionUpperLimit);

    weightedDisp += w * this->evaluateSpringVectorFrom(u, spIdx, linkIdx, is2D);
    weightTotal += w;
  }

  if (weightTotal <= 0.0) {
    return 0.0;
  }
  const Eigen::Vector3d delta = weightedDisp / weightTotal;
  u.segment<3>(3 * static_cast<Eigen::Index>(linkIdx)) += delta;
  return delta.norm();
}

void
MEHPNetwork::swapSlipLinksOnSpring(const size_t springIdx,
                                   const Eigen::VectorXd& u,
                                   const bool is2D)
{
  INVALIDARG_EXP_IFN(springIdx < this->nrOfSprings,
                     "Spring index out of range in swapSlipLinksOnSpring.");
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  INVALIDARG_EXP_IFN(!this->springIsEntanglement[sE],
                     "Cannot swap slip-links across an entanglement spring.");
  const size_t link1 = static_cast<size_t>(this->springIndexA[sE]);
  const size_t link2 = static_cast<size_t>(this->springIndexB[sE]);
  INVALIDARG_EXP_IFN(link1 != link2, "Cannot swap slip-link with itself.");
  INVALIDARG_EXP_IFN(
    this->linkIsEntanglement[static_cast<Eigen::Index>(link1)] &&
      this->linkIsEntanglement[static_cast<Eigen::Index>(link2)],
    "Both ends of spring must be slip-links to swap directly.");

  const size_t strandIdx = static_cast<size_t>(this->strandIndexOfSpring[sE]);
  const size_t pos = pylimer_tools::utils::index_of(
    this->springIndicesOfStrand[strandIdx], springIdx);
  RUNTIME_EXP_IFN(
    pos > 0 && pos + 1 < this->springIndicesOfStrand[strandIdx].size(),
    "Swappable sub-spring must lie strictly between two adjacent slip-links.");

  const size_t prevSpringIdx = this->springIndicesOfStrand[strandIdx][pos - 1];
  const size_t nextSpringIdx = this->springIndicesOfStrand[strandIdx][pos + 1];
  const Eigen::Index prevE = static_cast<Eigen::Index>(prevSpringIdx);
  const Eigen::Index nextE = static_cast<Eigen::Index>(nextSpringIdx);

  const Eigen::Vector3d distanceBefore =
    this->evaluateSpringVector(u, prevSpringIdx, is2D) +
    this->evaluateSpringVector(u, springIdx, is2D) +
    this->evaluateSpringVector(u, nextSpringIdx, is2D);

  this->springIndexB[prevE] = static_cast<int>(link2);
  this->springIndexA[nextE] = static_cast<int>(link1);

  this->springBoxOffset.segment<3>(3 * prevE) +=
    this->springBoxOffset.segment<3>(3 * sE);
  this->springBoxOffset.segment<3>(3 * nextE) +=
    this->springBoxOffset.segment<3>(3 * sE);

  std::swap(this->springIndexA[sE], this->springIndexB[sE]);
  this->springBoxOffset.segment<3>(3 * sE) *= -1.0;

  assert(this->linkIndicesOfStrand[strandIdx][pos] == link1);
  assert(this->linkIndicesOfStrand[strandIdx][pos + 1] == link2);
  this->linkIndicesOfStrand[strandIdx][pos] = link2;
  this->linkIndicesOfStrand[strandIdx][pos + 1] = link1;

  const Eigen::Vector3d distanceAfter =
    this->evaluateSpringVector(u, prevSpringIdx, is2D) +
    this->evaluateSpringVector(u, springIdx, is2D) +
    this->evaluateSpringVector(u, nextSpringIdx, is2D);
  Eigen::Vector3d diff = distanceAfter - distanceBefore;
  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(diff);
  }
  if (is2D) {
    diff[2] = 0.0;
  }
  (void)diff;
  assert(diff.norm() < 1e-7);
}

long int
MEHPNetwork::moveSlipLinkFromRailToRail(
  const size_t sourceSpringIdx,
  const size_t targetSpringIdx,
  Eigen::VectorXd& u,
  const double oneOverSpringPartitionUpperLimit,
  const bool is2D)
{
  INVALIDARG_EXP_IFN(
    sourceSpringIdx != targetSpringIdx && sourceSpringIdx < this->nrOfSprings &&
      targetSpringIdx < this->nrOfSprings,
    "Invalid source/target spring indices in moveSlipLinkFromRailToRail.");

  const Eigen::Index srcE = static_cast<Eigen::Index>(sourceSpringIdx);
  const Eigen::Index tgtE = static_cast<Eigen::Index>(targetSpringIdx);
  const size_t srcA = static_cast<size_t>(this->springIndexA[srcE]);
  const size_t srcB = static_cast<size_t>(this->springIndexB[srcE]);
  const bool aIsSlip =
    this->linkIsEntanglement[static_cast<Eigen::Index>(srcA)];
  const bool bIsSlip =
    this->linkIsEntanglement[static_cast<Eigen::Index>(srcB)];
  INVALIDARG_EXP_IFN(
    XOR(aIsSlip, bIsSlip),
    "Source spring must connect exactly one slip-link and one crosslink.");

  const size_t involvedSlipLink = aIsSlip ? srcA : srcB;
  const size_t involvedCrossLink = aIsSlip ? srcB : srcA;
  INVALIDARG_EXP_IFN(this->isPartOfSpring(involvedCrossLink, targetSpringIdx),
                     "Target spring must touch the same crosslink.");

  const size_t srcStrandIdx =
    static_cast<size_t>(this->strandIndexOfSpring[srcE]);
  const size_t tgtStrandIdx =
    static_cast<size_t>(this->strandIndexOfSpring[tgtE]);
  if (this->isEntanglementStrand(srcStrandIdx) ||
      this->isEntanglementStrand(tgtStrandIdx)) {
    return -1;
  }

  const double tgtN =
    this->strandContourLength[static_cast<Eigen::Index>(tgtStrandIdx)];
  const double minAlpha =
    computeMinAlpha(tgtN, oneOverSpringPartitionUpperLimit);
  const size_t tgtSubSpringCount =
    this->springIndicesOfStrand[tgtStrandIdx].size();
  if (minAlpha * static_cast<double>(tgtSubSpringCount + 1) >= 1.0) {
    return -1;
  }

  const std::vector<size_t>& srcSprings =
    this->springIndicesOfStrand[srcStrandIdx];
  RUNTIME_EXP_IFN(srcSprings.size() >= 2,
                  "Source strand must have at least two sub-springs in "
                  "moveSlipLinkFromRailToRail.");
  const size_t otherInvolvedSpring = (srcSprings.front() == sourceSpringIdx)
                                       ? srcSprings[1]
                                       : srcSprings[srcSprings.size() - 2];

  // Merge sourceSpringIdx into otherInvolvedSpring, detaching sourceSpringIdx
  // as a disabled (-1) slot that we immediately reuse for the new sub-spring.
  mergeTwoSpringsWithoutRemoval(
    *this, u, sourceSpringIdx, otherInvolvedSpring, involvedSlipLink, is2D);

  const size_t adjustedTgtStrandIdx = static_cast<size_t>(
    this->strandIndexOfSpring[static_cast<Eigen::Index>(targetSpringIdx)]);

  const bool crosslinkIsStartOfTarget =
    (this->springIndexA[static_cast<Eigen::Index>(targetSpringIdx)] ==
     static_cast<int>(involvedCrossLink));
  const size_t subPos = pylimer_tools::utils::index_of(
    this->springIndicesOfStrand[adjustedTgtStrandIdx], targetSpringIdx);

  const size_t newSpringIdx = sourceSpringIdx;
  const Eigen::Index tgtNewE = static_cast<Eigen::Index>(targetSpringIdx);
  const double oldSegAlpha = this->springPartitions[tgtNewE];
  const double newTgtN =
    this->strandContourLength[static_cast<Eigen::Index>(adjustedTgtStrandIdx)];

  // Ensure space by borrowing `minAlpha` from target strand segments if needed
  const double insertedAlpha = std::min(minAlpha, 0.5 * oldSegAlpha);
  double firstSegAlpha = 0.0;
  if (oldSegAlpha >= 2.0 * minAlpha) {
    firstSegAlpha =
      crosslinkIsStartOfTarget ? minAlpha : (oldSegAlpha - minAlpha);
  } else {
    // Temporarily give the split `insertedAlpha` and rescale remaining segments
    // proportionally so every sub-spring stays >= minAlpha and sums to 1.0.
    firstSegAlpha =
      crosslinkIsStartOfTarget ? insertedAlpha : (oldSegAlpha - insertedAlpha);
  }

  insertLinkOntoSubSpring(*this,
                          u,
                          adjustedTgtStrandIdx,
                          subPos,
                          targetSpringIdx,
                          newSpringIdx,
                          involvedSlipLink,
                          firstSegAlpha,
                          is2D);

  if (oldSegAlpha < 2.0 * minAlpha) {
    // Redistribute surplus above `minAlpha` from larger sibling sub-springs
    const size_t xAdjSpringIdx =
      crosslinkIsStartOfTarget ? targetSpringIdx : newSpringIdx;
    const Eigen::Index xAdjE = static_cast<Eigen::Index>(xAdjSpringIdx);
    const double deficit = minAlpha - this->springPartitions[xAdjE];
    if (deficit > 0.0) {
      double taken = 0.0;
      for (const size_t spIdx :
           this->springIndicesOfStrand[adjustedTgtStrandIdx]) {
        if (spIdx == xAdjSpringIdx) {
          continue;
        }
        const Eigen::Index sE = static_cast<Eigen::Index>(spIdx);
        const double avail = this->springPartitions[sE] - minAlpha;
        if (avail > 0.0) {
          const double take = std::min(avail, deficit - taken);
          this->springPartitions[sE] -= take;
          this->springContourLength[sE] = this->springPartitions[sE] * newTgtN;
          taken += take;
          if (taken >= deficit - 1e-12) {
            break;
          }
        }
      }
      this->springPartitions[xAdjE] += taken;
      this->springContourLength[xAdjE] =
        this->springPartitions[xAdjE] * newTgtN;
    }
  }

  this->recomputeMeanContourLengths();

  if (crosslinkIsStartOfTarget) {
    return static_cast<long int>(targetSpringIdx);
  }
  return static_cast<long int>(newSpringIdx);
}

long int
MEHPNetwork::rotateSlipLinkAroundCrosslink(
  const size_t springIdx,
  Eigen::VectorXd& u,
  const double oneOverSpringPartitionUpperLimit,
  const bool respectLoops,
  const bool is2D)
{
  INVALIDARG_EXP_IFN(
    springIdx < this->nrOfSprings,
    "Spring index out of range in rotateSlipLinkAroundCrosslink.");
  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  const size_t linkA = static_cast<size_t>(this->springIndexA[sE]);
  const size_t linkB = static_cast<size_t>(this->springIndexB[sE]);
  if (linkA == linkB) {
    return -1;
  }

  const bool aIsSlip =
    this->linkIsEntanglement[static_cast<Eigen::Index>(linkA)];
  const bool bIsSlip =
    this->linkIsEntanglement[static_cast<Eigen::Index>(linkB)];
  INVALIDARG_EXP_IFN(XOR(aIsSlip, bIsSlip),
                     "Exactly one end of spring must be a slip-link and one a "
                     "crosslink.");

  const size_t involvedCrossLink = aIsSlip ? linkB : linkA;
  const size_t srcStrandIdx =
    static_cast<size_t>(this->strandIndexOfSpring[sE]);

  const std::vector<CrosslinkHopCandidate> candidates =
    collectCrosslinkHopCandidates(*this,
                                  involvedCrossLink,
                                  springIdx,
                                  srcStrandIdx,
                                  oneOverSpringPartitionUpperLimit,
                                  respectLoops);

  if (candidates.empty()) {
    return -1;
  }

  return this->moveSlipLinkFromRailToRail(springIdx,
                                          candidates.front().currentEndSpring,
                                          u,
                                          oneOverSpringPartitionUpperLimit,
                                          is2D);
}

bool
MEHPNetwork::moveSlipLinkAlongStrand(
  const size_t springIdx,
  Eigen::VectorXd& u,
  const LinkSwappingMode mode,
  const double oneOverSpringPartitionUpperLimit,
  const int nrOfCrosslinkSwapsAllowedPerSliplink,
  const bool is2D)
{
  if (mode == LinkSwappingMode::NO_SWAPPING || springIdx >= this->nrOfSprings) {
    return false;
  }

  const Eigen::Index sE = static_cast<Eigen::Index>(springIdx);
  if (this->springIsEntanglement[sE] || this->strandIndexOfSpring[sE] < 0) {
    return false;
  }

  const size_t partnerA = static_cast<size_t>(this->springIndexA[sE]);
  const size_t partnerB = static_cast<size_t>(this->springIndexB[sE]);
  if (partnerA == partnerB) {
    return false;
  }

  const bool aIsSlip =
    this->linkIsEntanglement[static_cast<Eigen::Index>(partnerA)];
  const bool bIsSlip =
    this->linkIsEntanglement[static_cast<Eigen::Index>(partnerB)];
  if (!aIsSlip && !bIsSlip) {
    return false;
  }

  const size_t strandIdx = static_cast<size_t>(this->strandIndexOfSpring[sE]);
  const double strandN =
    this->strandContourLength[static_cast<Eigen::Index>(strandIdx)];
  const double swappableCutoff =
    (oneOverSpringPartitionUpperLimit > 0.0)
      ? (computeMinAlpha(strandN, oneOverSpringPartitionUpperLimit) + 1e-12)
      : 1e-12;
  if (this->springPartitions[sE] > swappableCutoff) {
    return false;
  }

  const bool involvesCrosslink = (!aIsSlip || !bIsSlip);
  const bool respectLoops = (mode == LinkSwappingMode::ALL_CYCLE ||
                             mode == LinkSwappingMode::ALL_MC_CYCLE ||
                             mode == LinkSwappingMode::ALL_MC_TRY_CYCLE);
  const bool mcMode = (mode == LinkSwappingMode::ALL_MC ||
                       mode == LinkSwappingMode::ALL_MC_CYCLE ||
                       mode == LinkSwappingMode::ALL_MC_TRY ||
                       mode == LinkSwappingMode::ALL_MC_TRY_CYCLE);

  if (!involvesCrosslink) {
    // Two interior slip-links along the same strand
    const size_t pos = pylimer_tools::utils::index_of(
      this->springIndicesOfStrand[strandIdx], springIdx);
    if (pos == 0 || pos + 1 >= this->springIndicesOfStrand[strandIdx].size()) {
      return false;
    }

    if (!mcMode) {
      const size_t prevSpringIdx =
        this->springIndicesOfStrand[strandIdx][pos - 1];
      const size_t nextSpringIdx =
        this->springIndicesOfStrand[strandIdx][pos + 1];
      const Eigen::Index prevE = static_cast<Eigen::Index>(prevSpringIdx);
      const Eigen::Index nextE = static_cast<Eigen::Index>(nextSpringIdx);

      const double denomThis = computeClampedInverseSpringContourLength(
        true,
        this->springContourLength[sE],
        strandN,
        oneOverSpringPartitionUpperLimit);
      const double denomPrev = computeClampedInverseSpringContourLength(
        true,
        this->springContourLength[prevE],
        strandN,
        oneOverSpringPartitionUpperLimit);
      const double denomNext = computeClampedInverseSpringContourLength(
        true,
        this->springContourLength[nextE],
        strandN,
        oneOverSpringPartitionUpperLimit);

      const Eigen::Vector3d vecThis =
        this->evaluateSpringVector(u, springIdx, is2D);
      const Eigen::Vector3d vecPrev =
        this->evaluateSpringVector(u, prevSpringIdx, is2D);
      const Eigen::Vector3d vecNext =
        this->evaluateSpringVector(u, nextSpringIdx, is2D);

      const double forceBefore =
        (-vecPrev * denomPrev + vecThis * denomThis).squaredNorm() +
        (-vecThis * denomThis + vecNext * denomNext).squaredNorm();
      const double forceAfter =
        (vecThis * denomThis + (vecNext + vecThis) * denomNext).squaredNorm() +
        (-vecThis * denomThis - (vecThis + vecPrev) * denomPrev).squaredNorm();
      if (forceAfter > forceBefore) {
        return false;
      }
      this->swapSlipLinksOnSpring(springIdx, u, is2D);
      return true;
    }

    // MC reversible check: test swap, locally relax the pair, keep if stress
    // drops
    const std::vector<size_t> localLinks =
      collectLocalNeighborsForLinks(*this, { partnerA, partnerB });
    const double residualBefore =
      this
        ->evaluateStressTensorForLinks(
          localLinks, u, 1.0, is2D, oneOverSpringPartitionUpperLimit)
        .diagonal()
        .squaredNorm();
    const Eigen::Index partnerAE = static_cast<Eigen::Index>(partnerA);
    const Eigen::Index partnerBE = static_cast<Eigen::Index>(partnerB);
    const Eigen::Vector3d uSavedA = u.segment<3>(3 * partnerAE);
    const Eigen::Vector3d uSavedB = u.segment<3>(3 * partnerBE);

    this->swapSlipLinksOnSpring(springIdx, u, is2D);
    for (int step = 0; step < 3; ++step) {
      this->displaceToMeanPosition(
        u, partnerA, is2D, oneOverSpringPartitionUpperLimit);
      this->displaceToMeanPosition(
        u, partnerB, is2D, oneOverSpringPartitionUpperLimit);
    }

    const double residualAfter =
      this
        ->evaluateStressTensorForLinks(
          localLinks, u, 1.0, is2D, oneOverSpringPartitionUpperLimit)
        .diagonal()
        .squaredNorm();
    if (residualAfter <= residualBefore) {
      return true;
    }

    // Roll back displacements before swapping back
    u.segment<3>(3 * partnerAE) = uSavedA;
    u.segment<3>(3 * partnerBE) = uSavedB;
    this->swapSlipLinksOnSpring(springIdx, u, is2D);
    return false;
  }

  // Slip-link adjacent to crosslink
  if (mode == LinkSwappingMode::SLIPLINKS_ONLY) {
    return false;
  }

  const size_t slipLinkIdx = aIsSlip ? partnerA : partnerB;
  const size_t xlinkIdx = aIsSlip ? partnerB : partnerA;
  const Eigen::Index slipE = static_cast<Eigen::Index>(slipLinkIdx);
  if (nrOfCrosslinkSwapsAllowedPerSliplink >= 0 &&
      this->nrOfCrosslinkSwapsEndured[slipE] >=
        nrOfCrosslinkSwapsAllowedPerSliplink) {
    return false;
  }

  const std::vector<size_t>& sSprings = this->springIndicesOfStrand[strandIdx];
  if (sSprings.size() < 2) {
    return false;
  }
  const size_t otherRailSpring = (sSprings.front() == springIdx)
                                   ? sSprings[1]
                                   : sSprings[sSprings.size() - 2];

  const bool srcAtFront = (sSprings.front() == springIdx);

  // Collect candidate target branches attached to xlinkIdx
  const std::vector<CrosslinkHopCandidate> candidates =
    collectCrosslinkHopCandidates(*this,
                                  xlinkIdx,
                                  springIdx,
                                  strandIdx,
                                  oneOverSpringPartitionUpperLimit,
                                  respectLoops);
  if (candidates.empty()) {
    return false;
  }

  if (!mcMode) {
    Eigen::Vector3d thisVec = this->evaluateSpringVector(u, springIdx, is2D);
    Eigen::Vector3d otherVec =
      this->evaluateSpringVector(u, otherRailSpring, is2D);
    if (slipLinkIdx == partnerA) {
      thisVec *= -1.0;
      otherVec *= -1.0;
    }

    for (const CrosslinkHopCandidate& cand : candidates) {
      const Eigen::Vector3d candVec = this->evaluateSpringVectorFrom(
        u, cand.currentEndSpring, xlinkIdx, is2D);
      const double forceBefore =
        (-otherVec + thisVec).squaredNorm() + (candVec - thisVec).squaredNorm();
      const double forceAfter =
        candVec.squaredNorm() + (-2.0 * thisVec - otherVec).squaredNorm();
      if (forceAfter < forceBefore) {
        const long int newSp =
          this->moveSlipLinkFromRailToRail(springIdx,
                                           cand.currentEndSpring,
                                           u,
                                           oneOverSpringPartitionUpperLimit,
                                           is2D);
        if (newSp >= 0) {
          this->nrOfCrosslinkSwapsEndured[slipE] += 1;
          return true;
        }
      }
    }
    return false;
  }

  const std::vector<size_t> localLinks =
    collectLocalNeighborsForLinks(*this, { slipLinkIdx, xlinkIdx });
  const double residualBefore =
    this
      ->evaluateStressTensorForLinks(
        localLinks, u, 1.0, is2D, oneOverSpringPartitionUpperLimit)
      .diagonal()
      .squaredNorm();
  const Eigen::Index xlinkE = static_cast<Eigen::Index>(xlinkIdx);
  const Eigen::Vector3d uSavedSlip = u.segment<3>(3 * slipE);
  const Eigen::Vector3d uSavedXlink = u.segment<3>(3 * xlinkE);
  const auto saveStrandPartitions =
    [this](const size_t sIdx) -> std::vector<double> {
    std::vector<double> saved;
    saved.reserve(this->springIndicesOfStrand[sIdx].size());
    for (const size_t sp : this->springIndicesOfStrand[sIdx]) {
      saved.push_back(this->springPartitions[static_cast<Eigen::Index>(sp)]);
    }
    return saved;
  };
  const auto restoreStrandPartitions =
    [this](const size_t sIdx, const std::vector<double>& saved) {
      const double totalN =
        this->strandContourLength[static_cast<Eigen::Index>(sIdx)];
      assert(saved.size() == this->springIndicesOfStrand[sIdx].size());
      for (size_t k = 0; k < saved.size(); ++k) {
        const Eigen::Index spE =
          static_cast<Eigen::Index>(this->springIndicesOfStrand[sIdx][k]);
        this->springPartitions[spE] = saved[k];
        this->springContourLength[spE] = saved[k] * totalN;
      }
    };
  const std::vector<double> savedSrcPartitions =
    saveStrandPartitions(strandIdx);

  size_t currentSrcSpringIdx = springIdx;
  for (const CrosslinkHopCandidate& cand : candidates) {
    // Re-resolve endpoint spring index from strandIdx (stable across removals)
    const size_t candSpringIdx =
      cand.atFront ? this->springIndicesOfStrand[cand.strandIdx].front()
                   : this->springIndicesOfStrand[cand.strandIdx].back();
    const std::vector<double> savedCandPartitions =
      saveStrandPartitions(cand.strandIdx);

    const long int newSp =
      this->moveSlipLinkFromRailToRail(currentSrcSpringIdx,
                                       candSpringIdx,
                                       u,
                                       oneOverSpringPartitionUpperLimit,
                                       is2D);
    if (newSp < 0) {
      continue;
    }
    for (int step = 0; step < 3; ++step) {
      this->updateSpringPartitionAtLink(
        slipLinkIdx, u, oneOverSpringPartitionUpperLimit, is2D);
      this->displaceToMeanPosition(
        u, slipLinkIdx, is2D, oneOverSpringPartitionUpperLimit);
      this->displaceToMeanPosition(
        u, xlinkIdx, is2D, oneOverSpringPartitionUpperLimit);
    }
    const double residualAfter =
      this
        ->evaluateStressTensorForLinks(
          localLinks, u, 1.0, is2D, oneOverSpringPartitionUpperLimit)
        .diagonal()
        .squaredNorm();
    if (residualAfter <= residualBefore) {
      this->nrOfCrosslinkSwapsEndured[slipE] += 1;
      return true;
    }

    // Restore pre-trial displacements BEFORE rolling back the topology move so
    // realignSlipLinkToImages sees the pre-trial positions.
    u.segment<3>(3 * slipE) = uSavedSlip;
    u.segment<3>(3 * xlinkE) = uSavedXlink;
    const size_t returnTarget =
      srcAtFront ? this->springIndicesOfStrand[strandIdx].front()
                 : this->springIndicesOfStrand[strandIdx].back();
    const long int restored =
      this->moveSlipLinkFromRailToRail(static_cast<size_t>(newSp),
                                       returnTarget,
                                       u,
                                       oneOverSpringPartitionUpperLimit,
                                       is2D);
    RUNTIME_EXP_IFN(restored >= 0,
                    "Failed to roll back rejected slip-link crosslink hop.");
    currentSrcSpringIdx = static_cast<size_t>(restored);
    restoreStrandPartitions(strandIdx, savedSrcPartitions);
    restoreStrandPartitions(cand.strandIdx, savedCandPartitions);
    this->recomputeMeanContourLengths();

    if (mode != LinkSwappingMode::ALL_MC_TRY &&
        mode != LinkSwappingMode::ALL_MC_TRY_CYCLE) {
      return false;
    }
  }
  return false;
}

size_t
MEHPNetwork::performSlipLinkSwaps(
  Eigen::VectorXd& u,
  const LinkSwappingMode mode,
  const double oneOverSpringPartitionUpperLimit,
  const int nrOfCrosslinkSwapsAllowedPerSliplink,
  const bool is2D)
{
  if (mode == LinkSwappingMode::NO_SWAPPING) {
    return 0;
  }
  size_t totalSwaps = 0;
  for (long int spIdx = static_cast<long int>(this->nrOfSprings) - 1;
       spIdx >= 0;
       --spIdx) {
    if (static_cast<size_t>(spIdx) >= this->nrOfSprings) {
      continue;
    }
    if (this->moveSlipLinkAlongStrand(static_cast<size_t>(spIdx),
                                      u,
                                      mode,
                                      oneOverSpringPartitionUpperLimit,
                                      nrOfCrosslinkSwapsAllowedPerSliplink,
                                      is2D)) {
      totalSwaps += 1;
    }
  }
  return totalSwaps;
}

} // namespace pylimer_tools::sim::mehp
