#include "MEHPNetwork.h"

#include "../calc/UniverseStats.h"
#include "../entities/Atom.h"
#include "../topo/Decomposition.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <optional>
#include <stack>

namespace pylimer_tools::sim::mehp {

namespace {

  /**
   * @brief Synchronize box geometry fields (`box`, `L`, `boxHalfs`, `vol`).
   */
  void populateBoxMetadata(MEHPNetwork& net,
                           const pylimer_tools::entities::Box& box)
  {
    net.box = box;
    net.L[0] = net.box.getLx();
    net.L[1] = net.box.getLy();
    net.L[2] = net.box.getLz();
    for (size_t dir = 0; dir < 3; ++dir) {
      net.boxHalfs[dir] = 0.5 * net.L[dir];
    }
    net.vol = net.box.getVolume();
  }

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
   * @brief Compute clamped inverse contour length `1 / N_part` for spring @p
   * sE.
   */
  double computeSpringStiffness(const MEHPNetwork& net,
                                const Eigen::Index sE,
                                const double oneOverSpringPartitionUpperLimit)
  {
    const int strandIdxInt = net.strandIndexOfSpring[sE];
    const bool isPartial =
      (strandIdxInt >= 0 && !net.springIsEntanglement[sE] &&
       net.springIndicesOfStrand[static_cast<size_t>(strandIdxInt)].size() > 1);
    const double strandN =
      (strandIdxInt >= 0)
        ? net.strandContourLength[static_cast<Eigen::Index>(strandIdxInt)]
        : net.springContourLength[sE];
    return MEHPNetwork::computeClampedInverseSpringContourLength(
      isPartial,
      net.springContourLength[sE],
      strandN,
      oneOverSpringPartitionUpperLimit);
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

  /**
   * @brief Renumber Eigen vector/array entries while preserving disabled (`<
   * 0`) entries.
   */
  template<typename VecType>
  void safeRenumberWithMapping(VecType& v,
                               const std::vector<long int>& newMapping)
  {
    for (Eigen::Index idx = 0; idx < v.size(); ++idx) {
      if (v[idx] < 0) {
        continue;
      }
      v[idx] = pylimer_tools::utils::renumberedValue<typename VecType::Scalar>(
        v[idx], newMapping);
    }
  }

  /**
   * @brief Recompute `strandContourLength[strandIdx]` and all constituent
   * `springPartitions` from the current `springContourLength` values.
   */
  void recomputeStrandPartitionsFromContourLengths(MEHPNetwork& net,
                                                   const size_t strandIdx)
  {
    const Eigen::Index sIdx = static_cast<Eigen::Index>(strandIdx);
    double totalN = 0.0;
    for (const size_t spIdx : net.springIndicesOfStrand[strandIdx]) {
      totalN += net.springContourLength[static_cast<Eigen::Index>(spIdx)];
    }
    net.strandContourLength[sIdx] = totalN;
    for (const size_t spIdx : net.springIndicesOfStrand[strandIdx]) {
      const Eigen::Index spE = static_cast<Eigen::Index>(spIdx);
      net.springPartitions[spE] =
        (totalN > 0.0) ? (net.springContourLength[spE] / totalN) : 1.0;
    }
  }

  /** @brief Number of atoms between the two ends of a strand. */
  size_t getNrOfInteriorAtoms(const MEHPNetwork& net, const size_t strandIdx)
  {
    return static_cast<size_t>(std::max(
      0LL,
      std::llround(
        net.strandContourLength[static_cast<Eigen::Index>(strandIdx)] - 1.0)));
  }

  /**
   * @brief Remove all polymer primary loop strands (along with attached
   * entanglement coupling springs), preserving existing crosslink node indices.
   */
  void removePrimaryLoopStrandsInternal(MEHPNetwork& net)
  {
    std::vector<size_t> springsToRemove;
    for (size_t strandIdx = 0; strandIdx < net.nrOfStrands; ++strandIdx) {
      if (net.isEntanglementStrand(strandIdx) ||
          !net.isLoopingStrand(strandIdx)) {
        continue;
      }
      for (const size_t spIdx : net.springIndicesOfStrand[strandIdx]) {
        springsToRemove.push_back(spIdx);
      }
      pylimer_tools::utils::append(
        springsToRemove, net.getEntanglementSpringsAtStrand(strandIdx));
      net.omitAtomsAtLink(net.linkIndicesOfStrand[strandIdx].front(),
                          getNrOfInteriorAtoms(net, strandIdx));
    }
    if (!springsToRemove.empty()) {
      net.removeSprings(springsToRemove, false, nullptr);
    }
  }

  struct StrandEndpointSummary
  {
    size_t nCrosslinks = 0;
    size_t nDanglingEnds = 0;
    size_t nFreeEnds = 0;
    size_t nrOfOmittedAtoms = 0;
    std::vector<size_t> includedStrandIndices;
    std::vector<size_t> danglingEndPartners;
    std::vector<int> danglingEndTypes;
    std::vector<int> freeEndTypes;
  };

  int getStrandBeadType(const CrosslinkerUniverse& cu,
                        const size_t rawStrandIdx)
  {
    if (rawStrandIdx < cu.strandBeadType.size()) {
      return cu.strandBeadType[rawStrandIdx];
    }
    return 1;
  }

  /**
   * @brief Remove the free chains of a network without entanglements, where
   * they carry no stress. Their atoms remain accounted for in
   * `nrOfOmittedAtoms`.
   */
  void removeFreeChains(MEHPNetwork& net, const int crossLinkerType)
  {
    const auto isFreeEnd = [&](const size_t linkIdx) {
      return net.strandIndicesOfLink[linkIdx].size() == 1 &&
             net.oldAtomTypes[static_cast<Eigen::Index>(linkIdx)] !=
               crossLinkerType;
    };
    std::vector<size_t> springsToRemove;
    for (size_t s = 0; s < net.nrOfStrands; ++s) {
      const size_t endA = net.linkIndicesOfStrand[s].front();
      const size_t endB = net.linkIndicesOfStrand[s].back();
      if (endA != endB && isFreeEnd(endA) && isFreeEnd(endB)) {
        pylimer_tools::utils::append(springsToRemove,
                                     net.springIndicesOfStrand[s]);
        net.nrOfOmittedAtoms += static_cast<size_t>(std::llround(
          net.strandContourLength[static_cast<Eigen::Index>(s)] + 1.0));
      }
    }
    net.removeSprings(springsToRemove, true, nullptr);
  }

  StrandEndpointSummary collectIncludedStrands(const CrosslinkerUniverse& cu,
                                               const bool includeDanglingChains,
                                               const bool includeFreeChains)
  {
    StrandEndpointSummary summary;
    summary.nCrosslinks = cu.xlinkTypes.size();
    const size_t nRawStrands = cu.strandFrom.size();

    INVALIDARG_EXP_IFN(cu.xlinkX.size() == summary.nCrosslinks &&
                         cu.xlinkY.size() == summary.nCrosslinks &&
                         cu.xlinkZ.size() == summary.nCrosslinks,
                       "Crosslinker coordinate arrays in CrosslinkerUniverse "
                       "have mismatched sizes.");
    INVALIDARG_EXP_IFN(
      cu.strandTo.size() == nRawStrands &&
        cu.beadsInStrand.size() == nRawStrands,
      "Strand arrays in CrosslinkerUniverse have mismatched sizes.");

    summary.includedStrandIndices.reserve(nRawStrands);
    for (size_t s = 0; s < nRawStrands; ++s) {
      const long int fromXl = cu.strandFrom[s];
      const long int toXl = cu.strandTo[s];

      if (fromXl >= 0 && toXl >= 0) {
        INVALIDARG_EXP_IFN(static_cast<size_t>(fromXl) < summary.nCrosslinks &&
                             static_cast<size_t>(toXl) < summary.nCrosslinks,
                           "CrosslinkerUniverse strand references out-of-range "
                           "crosslink index.");
        summary.includedStrandIndices.push_back(s);
      } else if (fromXl >= 0 || toXl >= 0) {
        const long int partner = (fromXl >= 0) ? fromXl : toXl;
        INVALIDARG_EXP_IFN(static_cast<size_t>(partner) < summary.nCrosslinks,
                           "CrosslinkerUniverse dangling strand references "
                           "out-of-range crosslink.");
        if (includeDanglingChains) {
          summary.includedStrandIndices.push_back(s);
          summary.danglingEndPartners.push_back(static_cast<size_t>(partner));
          summary.danglingEndTypes.push_back(getStrandBeadType(cu, s));
          summary.nDanglingEnds += 1;
        }
      } else {
        if (!includeFreeChains) {
          summary.nrOfOmittedAtoms +=
            static_cast<size_t>(std::max(0, cu.beadsInStrand[s]));
        } else {
          summary.includedStrandIndices.push_back(s);
          const int bType = getStrandBeadType(cu, s);
          summary.freeEndTypes.push_back(bType);
          summary.freeEndTypes.push_back(bType);
          summary.nFreeEnds += 2;
        }
      }
    }
    return summary;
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
   * @brief Merge `removedSpringIdx` into `keptSpringIdx` around `linkToReduce`
   * without shrinking array capacities (`removedSpringIdx` is detached with
   * `-1` indices ready for `removeSprings`).
   */
  void mergeTwoSpringsWithoutRemoval(MEHPNetwork& net,
                                     const Eigen::VectorXd& u,
                                     const size_t removedSpringIdx,
                                     const size_t keptSpringIdx,
                                     const size_t linkToReduce,
                                     const bool is2D = false)
  {
    const Eigen::Index keptIdx = static_cast<Eigen::Index>(keptSpringIdx);
    const Eigen::Index removedIdx = static_cast<Eigen::Index>(removedSpringIdx);
    const int linkToReduceInt = static_cast<int>(linkToReduce);

    INVALIDARG_EXP_IFN(removedSpringIdx < net.nrOfSprings,
                       "Removed spring index out of bounds.");
    INVALIDARG_EXP_IFN(keptSpringIdx < net.nrOfSprings,
                       "Kept spring index out of bounds.");
    INVALIDARG_EXP_IFN(keptSpringIdx != removedSpringIdx,
                       "Cannot merge a spring with itself.");
    INVALIDARG_EXP_IFN(!net.springIsEntanglement[keptIdx],
                       "Cannot merge entanglement coupling spring.");
    INVALIDARG_EXP_IFN(!net.springIsEntanglement[removedIdx],
                       "Cannot merge entanglement coupling spring.");

    const bool isStrandMerger =
      net.strandIndexOfSpring[keptIdx] != net.strandIndexOfSpring[removedIdx];
    const size_t removedStrandIdx =
      static_cast<size_t>(net.strandIndexOfSpring[removedIdx]);
    const size_t keptStrandIdx =
      static_cast<size_t>(net.strandIndexOfSpring[keptIdx]);

    bool keptIsA = false;
    bool removedIsA = false;
    size_t posKept = 0;
    size_t posRemoved = 0;
    size_t linkPosToErase = 0;

    if (isStrandMerger) {
      INVALIDARG_EXP_IFN(
        XOR(net.springIndexA[keptIdx] == linkToReduceInt,
            net.springIndexB[keptIdx] == linkToReduceInt),
        "Link to reduce must appear on exactly one end of kept spring.");
      INVALIDARG_EXP_IFN(
        XOR(net.springIndexA[removedIdx] == linkToReduceInt,
            net.springIndexB[removedIdx] == linkToReduceInt),
        "Link to reduce must appear on exactly one end of removed spring.");
      keptIsA = net.springIndexA[keptIdx] == linkToReduceInt;
      removedIsA = net.springIndexA[removedIdx] == linkToReduceInt;
    } else {
      const std::vector<size_t>& strandSprings =
        net.springIndicesOfStrand[keptStrandIdx];
      const std::vector<size_t>& strandLinks =
        net.linkIndicesOfStrand[keptStrandIdx];
      posKept = pylimer_tools::utils::index_of(strandSprings, keptSpringIdx);
      posRemoved =
        pylimer_tools::utils::index_of(strandSprings, removedSpringIdx);
      RUNTIME_EXP_IFN(
        posKept < strandSprings.size() && posRemoved < strandSprings.size() &&
          (posKept + 1 == posRemoved || posRemoved + 1 == posKept),
        "Merged springs on the same strand must be adjacent.");
      linkPosToErase = std::max(posKept, posRemoved);
      RUNTIME_EXP_IFN(
        linkPosToErase < strandLinks.size() &&
          strandLinks[linkPosToErase] == linkToReduce,
        "Link to reduce does not match position between merged springs.");
      keptIsA = (posRemoved + 1 == posKept);
      removedIsA = !keptIsA;
    }

    const Eigen::Vector3d totalDistance =
      (keptIsA ? -1.0 : 1.0) *
        net.evaluateSpringVector(u, keptSpringIdx, is2D) +
      (removedIsA ? 1.0 : -1.0) *
        net.evaluateSpringVector(u, removedSpringIdx, is2D);

    const size_t otherEndKept = static_cast<size_t>(
      keptIsA ? net.springIndexB[keptIdx] : net.springIndexA[keptIdx]);
    const size_t otherEndRemoved = static_cast<size_t>(
      removedIsA ? net.springIndexB[removedIdx] : net.springIndexA[removedIdx]);

    net.springContourLength[keptIdx] += net.springContourLength[removedIdx];
    net.springIndexA[keptIdx] =
      static_cast<int>(keptIsA ? otherEndRemoved : otherEndKept);
    net.springIndexB[keptIdx] =
      static_cast<int>(keptIsA ? otherEndKept : otherEndRemoved);
    net.springBoxOffset.segment<3>(3 * keptIdx) +=
      net.springBoxOffset.segment<3>(3 * removedIdx) *
      (keptIsA == removedIsA ? -1.0 : 1.0);

    if (isStrandMerger) {
      std::vector<size_t> removedStrandsLinks =
        net.linkIndicesOfStrand[removedStrandIdx];
      std::vector<size_t> removedStrandsSprings =
        net.springIndicesOfStrand[removedStrandIdx];

      for (const size_t springIdx : removedStrandsSprings) {
        net.strandIndexOfSpring[static_cast<Eigen::Index>(springIdx)] =
          static_cast<int>(keptStrandIdx);
      }

      std::vector<size_t> uniqueRemovedLinks = removedStrandsLinks;
      pylimer_tools::utils::sort_remove_duplicates(uniqueRemovedLinks);
      for (const size_t lIdx : uniqueRemovedLinks) {
        for (size_t& sIdx : net.strandIndicesOfLink[lIdx]) {
          if (sIdx == removedStrandIdx) {
            sIdx = keptStrandIdx;
            break;
          }
        }
        pylimer_tools::utils::sort_remove_duplicates(
          net.strandIndicesOfLink[lIdx]);
      }

      bool invertSpringDirections = false;
      if (!keptIsA && removedIsA) {
        net.linkIndicesOfStrand[keptStrandIdx].pop_back();
        pylimer_tools::utils::append(
          net.linkIndicesOfStrand[keptStrandIdx], removedStrandsLinks, 1);
        pylimer_tools::utils::append(
          net.springIndicesOfStrand[keptStrandIdx], removedStrandsSprings, 1);
      } else if (keptIsA && !removedIsA) {
        removedStrandsLinks.pop_back();
        net.linkIndicesOfStrand[keptStrandIdx][0] = removedStrandsLinks.back();
        pylimer_tools::utils::prepend(
          net.linkIndicesOfStrand[keptStrandIdx], removedStrandsLinks, 0, 1);
        removedStrandsSprings.pop_back();
        pylimer_tools::utils::prepend(net.springIndicesOfStrand[keptStrandIdx],
                                      removedStrandsSprings);
      } else if (keptIsA && removedIsA) {
        net.linkIndicesOfStrand[keptStrandIdx][0] = removedStrandsLinks[1];
        pylimer_tools::utils::prepend_inverse(
          net.linkIndicesOfStrand[keptStrandIdx], removedStrandsLinks, 0, 2);
        pylimer_tools::utils::prepend_inverse(
          net.springIndicesOfStrand[keptStrandIdx],
          removedStrandsSprings,
          0,
          1);
        invertSpringDirections = true;
      } else {
        removedStrandsLinks.pop_back();
        net.linkIndicesOfStrand[keptStrandIdx].pop_back();
        removedStrandsSprings.pop_back();
        pylimer_tools::utils::append_inverse(
          net.linkIndicesOfStrand[keptStrandIdx], removedStrandsLinks);
        pylimer_tools::utils::append_inverse(
          net.springIndicesOfStrand[keptStrandIdx], removedStrandsSprings);
        invertSpringDirections = true;
      }

      if (invertSpringDirections) {
        for (const size_t springIdx : removedStrandsSprings) {
          if (springIdx == removedSpringIdx) {
            continue;
          }
          const Eigen::Index sIdx = static_cast<Eigen::Index>(springIdx);
          std::swap(net.springIndexA[sIdx], net.springIndexB[sIdx]);
          net.springBoxOffset.segment<3>(3 * sIdx) *= -1.0;
        }
      }

      net.linkIndicesOfStrand[removedStrandIdx].clear();
      net.springIndicesOfStrand[removedStrandIdx].clear();
      net.strandContourLength[static_cast<Eigen::Index>(removedStrandIdx)] =
        0.0;
    }

    // Detach removed spring
    net.springIndexA[removedIdx] = -1;
    net.springIndexB[removedIdx] = -1;
    net.strandIndexOfSpring[removedIdx] = -1;

    if (!isStrandMerger) {
      std::vector<size_t>& strandSprings =
        net.springIndicesOfStrand[keptStrandIdx];
      std::vector<size_t>& strandLinks = net.linkIndicesOfStrand[keptStrandIdx];
      strandSprings.erase(strandSprings.begin() +
                          static_cast<std::ptrdiff_t>(posRemoved));
      strandLinks.erase(strandLinks.begin() +
                        static_cast<std::ptrdiff_t>(linkPosToErase));
    }

    if (isStrandMerger) {
      std::erase(net.strandIndicesOfLink[linkToReduce], removedStrandIdx);
    }
    if (std::find(net.linkIndicesOfStrand[keptStrandIdx].begin(),
                  net.linkIndicesOfStrand[keptStrandIdx].end(),
                  linkToReduce) ==
        net.linkIndicesOfStrand[keptStrandIdx].end()) {
      std::erase(net.strandIndicesOfLink[linkToReduce], keptStrandIdx);
    }

    recomputeStrandPartitionsFromContourLengths(net, keptStrandIdx);

    // atoms bonded to a node which disappears move to an end of its strand
    if (isStrandMerger &&
        !net.linkIsEntanglement[static_cast<Eigen::Index>(linkToReduce)]) {
      const std::unordered_map<long int, size_t>::const_iterator omitted =
        net.omittedAtomsAtNode.find(
          net.oldAtomIds[static_cast<Eigen::Index>(linkToReduce)]);
      if (omitted != net.omittedAtomsAtNode.end()) {
        const size_t nrOfAtoms = omitted->second;
        const size_t endLink = net.linkIndicesOfStrand[keptStrandIdx].front();
        net.omittedAtomsAtNode.erase(omitted);
        net.omittedAtomsAtNode[net.oldAtomIds[static_cast<Eigen::Index>(
          endLink)]] += nrOfAtoms;
      }
    }

    const Eigen::Vector3d distanceAfter =
      (keptIsA ? -1.0 : 1.0) * net.evaluateSpringVector(u, keptSpringIdx, is2D);
    const Eigen::Vector3d linkPos =
      net.coordinates.segment<3>(3 * static_cast<Eigen::Index>(linkToReduce)) +
      u.segment<3>(3 * static_cast<Eigen::Index>(linkToReduce));
    const double mergeTol = 1e-7 + 1e-12 * linkPos.norm();
    auto formatDiag = [&]() {
      return "totalDistance=(" + std::to_string(totalDistance[0]) + "," +
             std::to_string(totalDistance[1]) + "," +
             std::to_string(totalDistance[2]) + "), distanceAfter=(" +
             std::to_string(distanceAfter[0]) + "," +
             std::to_string(distanceAfter[1]) + "," +
             std::to_string(distanceAfter[2]) +
             "), kept=" + std::to_string(keptSpringIdx) +
             ", removed=" + std::to_string(removedSpringIdx) +
             ", link=" + std::to_string(linkToReduce) +
             ", strandMerger=" + std::to_string(isStrandMerger) +
             ", keptIsA=" + std::to_string(keptIsA) +
             ", removedIsA=" + std::to_string(removedIsA);
    };
    if (net.assumeBoxLargeEnough) {
      Eigen::Vector3d diff = distanceAfter - totalDistance;
      net.box.handlePBC(diff);
      if (is2D) {
        diff[2] = 0.0;
      }
      RUNTIME_EXP_IFN(
        diff.norm() < mergeTol,
        "Merged spring distance mismatch after merging springs: " +
          formatDiag());
    } else {
      RUNTIME_EXP_IFN(
        pylimer_tools::utils::vector_approx_equal(
          totalDistance, distanceAfter, mergeTol),
        "Merged spring distance mismatch after merging springs: " +
          formatDiag());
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
// Network Builders
// =============================================================================

MEHPNetwork
MEHPNetwork::fromUniverse(
  const pylimer_tools::entities::Universe& universe,
  const pylimer_tools::topo::entanglement_detection::AtomPairEntanglements&
    entanglements,
  const int crossLinkerType,
  const EntanglementMode entanglementMode,
  const bool keep2FunctionalCrosslinkers,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  MEHPNetwork net;
  populateBoxMetadata(net, universe.getBox());
  net.assumeBoxLargeEnough = assumeBoxLargeEnough;
  net.assumeComplete = false;

  const size_t nAtoms = universe.getNrOfAtoms();
  if (nAtoms == 0) {
    net.extractUniverseMetadata(universe);
    net.validate();
    return net;
  }

  std::vector<std::pair<size_t, size_t>> pairsOfAtoms;
  std::vector<long int> pairOfAtom(nAtoms, -1);

  if (entanglementMode != EntanglementMode::NONE) {
    pairsOfAtoms = entanglements.pairsOfAtoms;
    if (entanglements.pairOfAtom.size() == nAtoms) {
      pairOfAtom = entanglements.pairOfAtom;
    } else if (entanglements.pairOfAtom.empty() && !pairsOfAtoms.empty()) {
      for (size_t pairIdx = 0; pairIdx < pairsOfAtoms.size(); ++pairIdx) {
        INVALIDARG_EXP_IFN(
          pairsOfAtoms[pairIdx].first != pairsOfAtoms[pairIdx].second,
          "Entanglement atom pairs cannot pair an atom with itself.");
        const size_t fstV = static_cast<size_t>(
          universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
            pairsOfAtoms[pairIdx].first)));
        const size_t sndV = static_cast<size_t>(
          universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
            pairsOfAtoms[pairIdx].second)));
        INVALIDARG_EXP_IFN(pairOfAtom[fstV] < 0 && pairOfAtom[sndV] < 0,
                           "Duplicate atom in entanglement pairsOfAtoms.");
        pairOfAtom[fstV] = static_cast<long int>(pairIdx);
        pairOfAtom[sndV] = static_cast<long int>(pairIdx);
      }
    } else {
      INVALIDARG_EXP_IFN(
        entanglements.pairOfAtom.size() == nAtoms ||
          (entanglements.pairOfAtom.empty() && pairsOfAtoms.empty()),
        "Entanglement pairOfAtom length must match universe atom count.");
    }
  }

  const pylimer_tools::entities::BondGraph& graph = universe.graph();
  const std::vector<int> vertexDegrees = universe.getVertexDegrees();
  const std::vector<int> atomTypes = universe.getPropertyValues<int>("type");
  const std::vector<pylimer_tools::entities::AtomId> atomIds =
    universe.getPropertyValues<pylimer_tools::entities::AtomId>("id");
  assert(vertexDegrees.size() == nAtoms);
  assert(atomTypes.size() == nAtoms);
  assert(atomIds.size() == nAtoms);

  // Pre-resolve atom pair IDs -> vertex indices once before DFS
  std::vector<std::pair<size_t, size_t>> pairVertices;
  pairVertices.reserve(pairsOfAtoms.size());
  for (size_t pairIdx = 0; pairIdx < pairsOfAtoms.size(); ++pairIdx) {
    INVALIDARG_EXP_IFN(
      pairsOfAtoms[pairIdx].first != pairsOfAtoms[pairIdx].second,
      "Entanglement atom pairs cannot pair an atom with itself.");
    const size_t fstV = static_cast<size_t>(
      universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
        pairsOfAtoms[pairIdx].first)));
    const size_t sndV = static_cast<size_t>(
      universe.getIdxByAtomId(static_cast<pylimer_tools::entities::AtomId>(
        pairsOfAtoms[pairIdx].second)));
    pairVertices.emplace_back(fstV, sndV);
  }

  for (size_t i = 0; i < pairOfAtom.size(); ++i) {
    if (pairOfAtom[i] >= 0) {
      if (static_cast<size_t>(pairOfAtom[i]) >= pairVertices.size()) {
        throw std::out_of_range(
          "Entanglement pair index in pairOfAtom is out of range.");
      }
      INVALIDARG_EXP_IFN(
        vertexDegrees[i] == 2,
        "Only degree-2 strand beads are allowed as entanglement targets.");
      INVALIDARG_EXP_IFN(
        !(keep2FunctionalCrosslinkers && atomTypes[i] == crossLinkerType),
        "A 2-functional crosslinker cannot simultaneously serve as an "
        "entanglement bead when keep2FunctionalCrosslinkers is enabled.");
    }
  }

  // Build starting vertex traversal order:
  // 1) degree > 2 junctions
  // 2) optional degree == 2 crosslinkers when keep2FunctionalCrosslinkers
  // 3) degree == 1 chain ends
  // 4) remaining unentangled degree == 2 vertices (handles isolated cycles)
  // 5) remaining entangled degree == 2 vertices (handles isolated all-entangled
  //    rings)
  std::vector<pylimer_tools::entities::VertexIdx> startingVertices;
  startingVertices.reserve(nAtoms);
  size_t nJunctionsAndEnds = 0;
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] > 2) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
      nJunctionsAndEnds += 1;
    }
  }
  if (keep2FunctionalCrosslinkers) {
    for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
      if (vertexDegrees[vIdx] == 2 && atomTypes[vIdx] == crossLinkerType &&
          pairOfAtom[vIdx] < 0) {
        startingVertices.push_back(
          static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
        nJunctionsAndEnds += 1;
      }
    }
  }
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] == 1 && pairOfAtom[vIdx] < 0) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
      nJunctionsAndEnds += 1;
    }
  }
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] == 2 && pairOfAtom[vIdx] < 0 &&
        !(keep2FunctionalCrosslinkers && atomTypes[vIdx] == crossLinkerType)) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
    }
  }
  for (size_t vIdx = 0; vIdx < nAtoms; ++vIdx) {
    if (vertexDegrees[vIdx] == 2 && pairOfAtom[vIdx] >= 0) {
      startingVertices.push_back(
        static_cast<pylimer_tools::entities::VertexIdx>(vIdx));
    }
  }

  Eigen::VectorXd effectiveCoordinates =
    universe.getUnwrappedVertexCoordinates(net.box);

  std::vector<long int> oldVertexIdToNewLinkId(nAtoms, -1);
  std::vector<bool> vertexVisited(nAtoms, false);
  std::vector<bool> edgeFollowed(universe.getNrOfBonds(), false);

  const size_t estimatedLinks = nJunctionsAndEnds + pairVertices.size() + 16;
  const size_t estimatedSprings = 2 * estimatedLinks;
  std::vector<size_t> springFromVertexIdx;
  std::vector<size_t> springToVertexIdx;
  std::vector<size_t> springContourLen;
  std::vector<Eigen::Vector3d> springBoxOffsets;
  std::vector<Eigen::Vector3d> newLinkPositions;
  std::vector<size_t> newLinkIdxToOldVertexIdx;
  ArrayXArrayXi springIndicesOfStrand;
  ArrayXArrayXi linkIndicesOfStrand;
  springFromVertexIdx.reserve(estimatedSprings);
  springToVertexIdx.reserve(estimatedSprings);
  springContourLen.reserve(estimatedSprings);
  springBoxOffsets.reserve(estimatedSprings);
  newLinkPositions.reserve(estimatedLinks);
  newLinkIdxToOldVertexIdx.reserve(estimatedLinks);
  springIndicesOfStrand.reserve(estimatedSprings);
  linkIndicesOfStrand.reserve(estimatedSprings);

  long int nextLinkIdx = 0;
  long int currentStrandIdx = 0;
  long int currentSpringContourLength = 0;

  for (const pylimer_tools::entities::VertexIdx vIdx : startingVertices) {
    if (vertexVisited[static_cast<size_t>(vIdx)]) {
      continue;
    }
    vertexVisited[static_cast<size_t>(vIdx)] = true;
    std::stack<pylimer_tools::entities::VertexIdx> vertexStack;
    vertexStack.push(vIdx);
    std::stack<size_t> newLinkIdStack;
    std::stack<size_t> addedVertexIdStack;
    Eigen::Vector3d currentPosition =
      effectiveCoordinates.segment<3>(3 * static_cast<Eigen::Index>(vIdx));

    while (!vertexStack.empty()) {
      assert(addedVertexIdStack.size() == newLinkIdStack.size());
      pylimer_tools::entities::VertexIdx currentVertex = vertexStack.top();
      const size_t currentVertexIdx = static_cast<size_t>(currentVertex);

      Eigen::Vector3d distanceToCurrent =
        effectiveCoordinates.segment<3>(
          3 * static_cast<Eigen::Index>(currentVertex)) -
        currentPosition;
      net.box.handlePBC(distanceToCurrent);
      currentPosition += distanceToCurrent;

      const std::span<const pylimer_tools::entities::VertexIdx> neighbors =
        graph.neighbors(currentVertex);
      const std::span<const pylimer_tools::entities::EdgeIdx> incidentEdges =
        graph.incidentEdges(currentVertex);

      if (oldVertexIdToNewLinkId[currentVertexIdx] == -1) {
        bool addNewLink = false;
        bool addSpring = false;
        bool addNewStrand = false;

        if (newLinkIdStack.empty()) {
          if (pairOfAtom[currentVertexIdx] >= 0) {
            const long int rawPIdx = pairOfAtom[currentVertexIdx];
            if (rawPIdx < 0 ||
                static_cast<size_t>(rawPIdx) >= pairVertices.size()) {
              throw std::out_of_range(
                "Entanglement pair index in pairOfAtom is out of range.");
            }
            const size_t pIdx = static_cast<size_t>(rawPIdx);
            const size_t fst = pairVertices[pIdx].first;
            const size_t snd = pairVertices[pIdx].second;
            addNewLink = (entanglementMode == EntanglementMode::SPRING) ||
                         (oldVertexIdToNewLinkId[fst] < 0 &&
                          oldVertexIdToNewLinkId[snd] < 0);
            if (!addNewLink) {
              const long int existingLink = std::max(
                oldVertexIdToNewLinkId[fst], oldVertexIdToNewLinkId[snd]);
              oldVertexIdToNewLinkId[currentVertexIdx] = existingLink;
              currentPosition =
                newLinkPositions[static_cast<size_t>(existingLink)];
              effectiveCoordinates.segment<3>(
                3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
              newLinkIdStack.push(static_cast<size_t>(existingLink));
              addedVertexIdStack.push(currentVertexIdx);
            } else if (entanglementMode == EntanglementMode::MERGED_LINKS) {
              const size_t partnerVertex =
                (fst == currentVertexIdx) ? snd : fst;
              Eigen::Vector3d dist =
                effectiveCoordinates.segment<3>(
                  3 * static_cast<Eigen::Index>(partnerVertex)) -
                currentPosition;
              net.box.handlePBC(dist);
              currentPosition += 0.5 * dist;
            }
          } else {
            addNewLink = true;
          }
        } else if (pairOfAtom[currentVertexIdx] >= 0) {
          const long int rawPIdx = pairOfAtom[currentVertexIdx];
          if (rawPIdx < 0 ||
              static_cast<size_t>(rawPIdx) >= pairVertices.size()) {
            throw std::out_of_range(
              "Entanglement pair index in pairOfAtom is out of range.");
          }
          const size_t pIdx = static_cast<size_t>(rawPIdx);
          const size_t fst = pairVertices[pIdx].first;
          const size_t snd = pairVertices[pIdx].second;
          addNewLink = (entanglementMode == EntanglementMode::SPRING) ||
                       (oldVertexIdToNewLinkId[fst] < 0 &&
                        oldVertexIdToNewLinkId[snd] < 0);
          if (!addNewLink) {
            oldVertexIdToNewLinkId[currentVertexIdx] = std::max(
              oldVertexIdToNewLinkId[fst], oldVertexIdToNewLinkId[snd]);
          }
          // In MERGED_LINKS mode, unify both entangled beads at their midpoint.
          // In SPRING mode, each bead keeps its unwrapped position along its
          // own strand and the compliant entanglement spring bridges the two.
          if (entanglementMode == EntanglementMode::MERGED_LINKS) {
            const size_t partnerVertex = (fst == currentVertexIdx) ? snd : fst;
            Eigen::Vector3d dist =
              effectiveCoordinates.segment<3>(
                3 * static_cast<Eigen::Index>(partnerVertex)) -
              currentPosition;
            net.box.handlePBC(dist);
            currentPosition += dist * (addNewLink ? 0.5 : 1.0);
          }
          effectiveCoordinates.segment<3>(
            3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
          addSpring = true;
        } else if (vertexDegrees[currentVertexIdx] > 2 ||
                   vertexDegrees[currentVertexIdx] == 1 ||
                   (keep2FunctionalCrosslinkers &&
                    vertexDegrees[currentVertexIdx] == 2 &&
                    atomTypes[currentVertexIdx] == crossLinkerType)) {
          addNewLink = true;
          addSpring = true;
          addNewStrand = true;
        }

        if (addSpring) {
          const size_t strandIdx = static_cast<size_t>(currentStrandIdx);
          if (springIndicesOfStrand.size() <= strandIdx) {
            springIndicesOfStrand.push_back(
              std::vector<size_t>{ springFromVertexIdx.size() });
            linkIndicesOfStrand.push_back(
              std::vector<size_t>{ newLinkIdStack.top() });
          } else {
            springIndicesOfStrand[strandIdx].push_back(
              springFromVertexIdx.size());
          }
          springFromVertexIdx.push_back(addedVertexIdStack.top());

          if (oldVertexIdToNewLinkId[currentVertexIdx] >= 0) {
            effectiveCoordinates.segment<3>(
              3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
          }
          springToVertexIdx.push_back(currentVertexIdx);
          linkIndicesOfStrand[strandIdx].push_back(static_cast<size_t>(
            addNewLink ? nextLinkIdx
                       : oldVertexIdToNewLinkId[currentVertexIdx]));

          const Eigen::Vector3d shouldBeDistance =
            currentPosition -
            effectiveCoordinates.segment<3>(
              3 * static_cast<Eigen::Index>(springFromVertexIdx.back()));
          const Eigen::Vector3d targetLinkPos =
            addNewLink ? currentPosition
                       : newLinkPositions[static_cast<size_t>(
                           oldVertexIdToNewLinkId[currentVertexIdx])];
          const Eigen::Vector3d isDistance =
            targetLinkPos -
            newLinkPositions[static_cast<size_t>(
              oldVertexIdToNewLinkId[springFromVertexIdx.back()])];

          const Eigen::Vector3d offset = shouldBeDistance - isDistance;
          springBoxOffsets.emplace_back(offset);
          springContourLen.push_back(
            static_cast<size_t>(currentSpringContourLength));
          currentSpringContourLength = 0;

          if (!addNewLink) {
            newLinkIdStack.push(static_cast<size_t>(
              oldVertexIdToNewLinkId[springToVertexIdx.back()]));
            addedVertexIdStack.push(currentVertexIdx);
          }
        }
        if (addNewStrand) {
          currentStrandIdx += 1;
        }
        if (addNewLink) {
          oldVertexIdToNewLinkId[currentVertexIdx] = nextLinkIdx;
          newLinkIdxToOldVertexIdx.push_back(currentVertexIdx);
          newLinkPositions.push_back(currentPosition);
          effectiveCoordinates.segment<3>(
            3 * static_cast<Eigen::Index>(currentVertex)) = currentPosition;
          newLinkIdStack.push(static_cast<size_t>(nextLinkIdx));
          addedVertexIdStack.push(currentVertexIdx);
          nextLinkIdx += 1;
        }
      }

      bool goDeeper = false;
      for (size_t i = 0; i < neighbors.size(); ++i) {
        const pylimer_tools::entities::VertexIdx neighbor = neighbors[i];
        const pylimer_tools::entities::EdgeIdx edge = incidentEdges[i];
        const size_t neighborIdx = static_cast<size_t>(neighbor);
        const size_t edgeIdx = static_cast<size_t>(edge);

        if (vertexVisited[neighborIdx] && edgeFollowed[edgeIdx]) {
          continue;
        }
        if (!vertexVisited[neighborIdx]) {
          goDeeper = true;
          currentSpringContourLength += 1;
          vertexVisited[neighborIdx] = true;
          edgeFollowed[edgeIdx] = true;
          vertexStack.push(neighbor);
          break;
        }

        // Loop closure onto an already-visited junction vertex
        const size_t strandIdx = static_cast<size_t>(currentStrandIdx);
        if (springIndicesOfStrand.size() <= strandIdx) {
          springIndicesOfStrand.push_back(
            std::vector<size_t>{ springFromVertexIdx.size() });
          linkIndicesOfStrand.push_back(
            std::vector<size_t>{ newLinkIdStack.top() });
        } else {
          springIndicesOfStrand[strandIdx].push_back(
            springFromVertexIdx.size());
        }
        linkIndicesOfStrand[strandIdx].push_back(
          static_cast<size_t>(oldVertexIdToNewLinkId[neighborIdx]));
        springFromVertexIdx.push_back(addedVertexIdStack.top());
        springToVertexIdx.push_back(neighborIdx);
        springContourLen.push_back(
          static_cast<size_t>(currentSpringContourLength + 1));
        edgeFollowed[edgeIdx] = true;

        const Eigen::Vector3d targetPos = effectiveCoordinates.segment<3>(
          3 * static_cast<Eigen::Index>(neighbor));
        Eigen::Vector3d lastStepToTarget = currentPosition - targetPos;
        net.box.handlePBC(lastStepToTarget);
        const Eigen::Vector3d actualTargetPos =
          currentPosition - lastStepToTarget;

        const Eigen::Vector3d shouldBeDistance =
          actualTargetPos -
          effectiveCoordinates.segment<3>(
            3 * static_cast<Eigen::Index>(springFromVertexIdx.back()));
        const Eigen::Vector3d isDistance =
          newLinkPositions[static_cast<size_t>(
            oldVertexIdToNewLinkId[neighborIdx])] -
          newLinkPositions[static_cast<size_t>(
            oldVertexIdToNewLinkId[springFromVertexIdx.back()])];

        springBoxOffsets.emplace_back(shouldBeDistance - isDistance);
        currentStrandIdx += 1;
        currentSpringContourLength = 0;
      }

      if (!goDeeper) {
        if (newLinkIdStack.empty()) {
          break;
        }
        if (oldVertexIdToNewLinkId[static_cast<size_t>(currentVertex)] ==
            static_cast<long int>(newLinkIdStack.top())) {
          newLinkIdStack.pop();
          addedVertexIdStack.pop();
          if (newLinkIdStack.empty()) {
            break;
          }
        }
        while (oldVertexIdToNewLinkId[static_cast<size_t>(currentVertex)] !=
               static_cast<long int>(newLinkIdStack.top())) {
          vertexStack.pop();
          currentVertex = vertexStack.top();
        }
        currentPosition = newLinkPositions[newLinkIdStack.top()];
      }
    }
  }

  const size_t nPolymerSprings = springFromVertexIdx.size();
  if (entanglementMode == EntanglementMode::SPRING) {
    for (const std::pair<size_t, size_t>& pv : pairVertices) {
      const long int newLink1 = oldVertexIdToNewLinkId[pv.first];
      const long int newLink2 = oldVertexIdToNewLinkId[pv.second];
      RUNTIME_EXP_IFN(
        newLink1 >= 0 && newLink2 >= 0,
        "Entanglement bead was not visited during DFS network construction.");
      springFromVertexIdx.push_back(pv.first);
      springToVertexIdx.push_back(pv.second);
      springContourLen.push_back(1);
      springBoxOffsets.emplace_back(
        net.box.getOffset(newLinkPositions[static_cast<size_t>(newLink2)] -
                          newLinkPositions[static_cast<size_t>(newLink1)]));
      linkIndicesOfStrand.push_back(
        { static_cast<size_t>(newLink1), static_cast<size_t>(newLink2) });
      springIndicesOfStrand.push_back({ springFromVertexIdx.size() - 1 });
      currentStrandIdx += 1;
    }
  }

  net.nrOfSprings = springFromVertexIdx.size();
  net.nrOfStrands = springIndicesOfStrand.size();
  net.nrOfLinks = static_cast<size_t>(nextLinkIdx);
  net.springIndicesOfStrand = std::move(springIndicesOfStrand);
  net.linkIndicesOfStrand = std::move(linkIndicesOfStrand);

  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(net.nrOfSprings);
  const Eigen::Index nStrandsE = static_cast<Eigen::Index>(net.nrOfStrands);
  const Eigen::Index nLinksE = static_cast<Eigen::Index>(net.nrOfLinks);

  net.springIndexA = Eigen::ArrayXi(nSpringsE);
  net.springIndexB = Eigen::ArrayXi(nSpringsE);
  net.springBoxOffset = Eigen::VectorXd::Zero(3 * nSpringsE);
  net.springContourLength = Eigen::VectorXd(nSpringsE);
  net.springPartitions = Eigen::VectorXd::Zero(nSpringsE);
  net.strandIndexOfSpring = Eigen::ArrayXi::Constant(nSpringsE, -1);
  net.springIsEntanglement = Eigen::ArrayXb::Constant(nSpringsE, false);
  if (entanglementMode == EntanglementMode::SPRING &&
      net.nrOfSprings > nPolymerSprings) {
    net.springIsEntanglement.tail(
      static_cast<Eigen::Index>(net.nrOfSprings - nPolymerSprings)) = true;
  }

  for (size_t i = 0; i < net.nrOfSprings; ++i) {
    const Eigen::Index sIdx = static_cast<Eigen::Index>(i);
    net.springIndexA[sIdx] =
      static_cast<int>(oldVertexIdToNewLinkId[springFromVertexIdx[i]]);
    net.springIndexB[sIdx] =
      static_cast<int>(oldVertexIdToNewLinkId[springToVertexIdx[i]]);
    net.springContourLength[sIdx] = static_cast<double>(springContourLen[i]);
    net.springBoxOffset.segment<3>(3 * sIdx) = springBoxOffsets[i];
  }

  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    for (const size_t spIdx : net.springIndicesOfStrand[s]) {
      net.strandIndexOfSpring[static_cast<Eigen::Index>(spIdx)] =
        static_cast<int>(s);
    }
  }

  net.strandIndicesOfLink = std::vector<std::vector<size_t>>(net.nrOfLinks);
  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    for (const size_t lIdx : net.linkIndicesOfStrand[s]) {
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[lIdx], s);
    }
  }

  net.coordinates = Eigen::VectorXd::Zero(3 * nLinksE);
  net.linkIsEntanglement = Eigen::ArrayXb::Constant(nLinksE, false);
  net.oldAtomIds =
    Eigen::Array<long int, Eigen::Dynamic, 1>::Constant(nLinksE, -1);
  net.oldAtomTypes = Eigen::ArrayXi::Zero(nLinksE);
  net.nrOfCrosslinkSwapsEndured = Eigen::ArrayXi::Zero(nLinksE);

  for (size_t linkIdx = 0; linkIdx < net.nrOfLinks; ++linkIdx) {
    const Eigen::Index lIdx = static_cast<Eigen::Index>(linkIdx);
    const size_t oldVertexIdx = newLinkIdxToOldVertexIdx[linkIdx];
    const bool isEnt = (pairOfAtom[oldVertexIdx] >= 0);
    net.linkIsEntanglement[lIdx] = isEnt;
    net.oldAtomIds[lIdx] =
      isEnt ? -1L : static_cast<long int>(atomIds[oldVertexIdx]);
    net.oldAtomTypes[lIdx] = atomTypes[oldVertexIdx];
    net.coordinates.segment<3>(3 * lIdx) = newLinkPositions[linkIdx];
  }
  net.nrOfNodes =
    static_cast<size_t>((net.linkIsEntanglement == false).count());

  net.strandContourLength = Eigen::VectorXd::Zero(nStrandsE);
  for (size_t s = 0; s < net.nrOfStrands; ++s) {
    recomputeStrandPartitionsFromContourLengths(net, s);
  }
  net.recomputeMeanContourLengths();
  net.extractUniverseMetadata(universe);
  if (entanglementMode == EntanglementMode::NONE) {
    removeFreeChains(net, crossLinkerType);
  }

  if (removePrimaryLoops) {
    removePrimaryLoopStrandsInternal(net);
  }

  net.validate();
  return net;
}

MEHPNetwork
MEHPNetwork::fromUniverseWithRandomEntanglements(
  const pylimer_tools::entities::Universe& universe,
  const size_t nrOfEntanglementsToSample,
  const double upperSamplingCutoff,
  const double lowerSamplingCutoff,
  const size_t minNrOfEntanglements,
  const double sameStrandCutoff,
  const std::string& seed,
  const int crossLinkerType,
  const EntanglementMode entanglementMode,
  const bool withCrosslinkers,
  const bool filterDanglingAndSoluble,
  const bool keep2FunctionalCrosslinkers,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  pylimer_tools::topo::entanglement_detection::AtomPairEntanglements
    entanglements;
  if (entanglementMode != EntanglementMode::NONE &&
      nrOfEntanglementsToSample > 0) {
    entanglements =
      pylimer_tools::topo::entanglement_detection::randomlyFindEntanglementsV2(
        universe,
        nrOfEntanglementsToSample,
        upperSamplingCutoff,
        lowerSamplingCutoff,
        minNrOfEntanglements,
        sameStrandCutoff,
        seed,
        crossLinkerType,
        withCrosslinkers,
        filterDanglingAndSoluble);
  } else {
    RUNTIME_EXP_IFN(minNrOfEntanglements == 0,
                    "Cannot reach the minimum number of entanglements without "
                    "sampling any.");
  }
  return MEHPNetwork::fromUniverse(universe,
                                   entanglements,
                                   crossLinkerType,
                                   entanglementMode,
                                   keep2FunctionalCrosslinkers,
                                   removePrimaryLoops,
                                   assumeBoxLargeEnough);
}

MEHPNetwork
MEHPNetwork::fromCrosslinkerUniverse(
  const pylimer_tools::entities::Box& box,
  const CrosslinkerUniverse& cu,
  const pylimer_tools::topo::entanglement_detection::StrandPairEntanglements&
    entanglements,
  const EntanglementMode entanglementMode,
  const bool removeDanglingChains,
  const bool includeFreeChains,
  const bool removePrimaryLoops,
  const bool assumeBoxLargeEnough)
{
  MEHPNetwork net;
  populateBoxMetadata(net, box);
  net.assumeBoxLargeEnough = assumeBoxLargeEnough;
  net.assumeComplete = false;

  const size_t nRawStrands = cu.strandFrom.size();
  const bool includeDanglingChains = !removeDanglingChains;
  // free chains may only be left out if they cannot be entangled
  const StrandEndpointSummary summary = collectIncludedStrands(
    cu,
    includeDanglingChains,
    includeFreeChains || entanglementMode != EntanglementMode::NONE);
  net.nrOfOmittedAtoms = summary.nrOfOmittedAtoms;

  const size_t nCrosslinks = summary.nCrosslinks;
  const size_t nDanglingEnds = summary.nDanglingEnds;
  const size_t nFreeEnds = summary.nFreeEnds;
  const size_t nPolymerStrands = summary.includedStrandIndices.size();

  const bool ignoreEntanglements = (entanglementMode == EntanglementMode::NONE);
  const size_t nEntanglements = ignoreEntanglements ? 0 : entanglements.size();
  const bool entanglementsAsSprings =
    (entanglementMode == EntanglementMode::SPRING);

  if (!ignoreEntanglements) {
    INVALIDARG_EXP_IFN(
      entanglements.strandIdx2.size() == nEntanglements &&
        entanglements.alpha1.size() == nEntanglements &&
        entanglements.alpha2.size() == nEntanglements &&
        static_cast<size_t>(entanglements.x.size()) == nEntanglements &&
        static_cast<size_t>(entanglements.y.size()) == nEntanglements &&
        static_cast<size_t>(entanglements.z.size()) == nEntanglements,
      "Inconsistent StrandPairEntanglements vector sizes.");
  }

  std::vector<long int> rawToIncludedStrand(nRawStrands, -1);
  for (size_t idx = 0; idx < nPolymerStrands; ++idx) {
    rawToIncludedStrand[summary.includedStrandIndices[idx]] =
      static_cast<long int>(idx);
  }

  const size_t nNodes = nCrosslinks + nDanglingEnds + nFreeEnds;
  const size_t nEntLinks =
    entanglementsAsSprings ? (2 * nEntanglements) : nEntanglements;
  net.nrOfNodes = nNodes;
  net.nrOfLinks = nNodes + nEntLinks;

  const Eigen::Index nLinksE = static_cast<Eigen::Index>(net.nrOfLinks);
  net.coordinates = Eigen::VectorXd::Zero(3 * nLinksE);
  net.linkIsEntanglement = Eigen::ArrayXb::Constant(nLinksE, false);
  net.oldAtomIds =
    Eigen::Array<long int, Eigen::Dynamic, 1>::Constant(nLinksE, -1);
  net.oldAtomTypes = Eigen::ArrayXi::Ones(nLinksE);
  net.nrOfCrosslinkSwapsEndured = Eigen::ArrayXi::Zero(nLinksE);

  std::iota(net.oldAtomIds.begin(),
            net.oldAtomIds.begin() + static_cast<Eigen::Index>(nNodes),
            0L);

  for (Eigen::Index xl = 0; xl < static_cast<Eigen::Index>(nCrosslinks); ++xl) {
    const size_t xlIdx = static_cast<size_t>(xl);
    Eigen::Vector3d pos(cu.xlinkX[xlIdx], cu.xlinkY[xlIdx], cu.xlinkZ[xlIdx]);
    box.handlePBC(pos);
    net.coordinates.segment<3>(3 * xl) = pos;
    net.oldAtomTypes[xl] = cu.xlinkTypes[xlIdx];
  }

  for (size_t dIdx = 0; dIdx < nDanglingEnds; ++dIdx) {
    const Eigen::Index nodeIdx = static_cast<Eigen::Index>(nCrosslinks + dIdx);
    const Eigen::Index partnerXl =
      static_cast<Eigen::Index>(summary.danglingEndPartners[dIdx]);
    net.coordinates.segment<3>(3 * nodeIdx) =
      net.coordinates.segment<3>(3 * partnerXl);
    net.oldAtomTypes[nodeIdx] = summary.danglingEndTypes[dIdx];
  }

  for (size_t fIdx = 0; fIdx < nFreeEnds; ++fIdx) {
    const Eigen::Index nodeIdx =
      static_cast<Eigen::Index>(nCrosslinks + nDanglingEnds + fIdx);
    net.coordinates.segment<3>(3 * nodeIdx).setZero();
    net.oldAtomTypes[nodeIdx] = summary.freeEndTypes[fIdx];
  }

  struct StrandEntanglementPlacement
  {
    double alpha;
    size_t beadIdx;
    size_t entIdx;
    size_t linkIdx;
    // from the start of the strand to the bead, if `hasContourVectors`
    Eigen::Vector3d contourVector;
  };
  std::vector<std::vector<StrandEntanglementPlacement>> entanglementsOnStrand(
    nPolymerStrands);

  const bool hasSeparatePositions =
    (static_cast<size_t>(entanglements.position1.size()) ==
       3 * nEntanglements &&
     static_cast<size_t>(entanglements.position2.size()) == 3 * nEntanglements);
  const bool hasContourVectors = entanglements.contourVector1.size() > 0 ||
                                 entanglements.contourVector2.size() > 0;
  INVALIDARG_EXP_IFN(
    !hasContourVectors ||
      (static_cast<size_t>(entanglements.contourVector1.size()) ==
         3 * nEntanglements &&
       static_cast<size_t>(entanglements.contourVector2.size()) ==
         3 * nEntanglements),
    "The contour vectors of the entanglements must either be empty or have "
    "three entries per entanglement.");

  for (size_t e = 0; e < nEntanglements; ++e) {
    const size_t rawS1 = entanglements.strandIdx1[e];
    const size_t rawS2 = entanglements.strandIdx2[e];
    INVALIDARG_EXP_IFN(rawS1 < nRawStrands && rawS2 < nRawStrands,
                       "Entanglement strand index out of range.");
    const long int s1 = rawToIncludedStrand[rawS1];
    const long int s2 = rawToIncludedStrand[rawS2];
    INVALIDARG_EXP_IFN(s1 >= 0 && s2 >= 0,
                       "Entanglement references an excluded strand.");

    const double a1 = std::clamp(entanglements.alpha1[e], 0.0, 1.0);
    const double a2 = std::clamp(entanglements.alpha2[e], 0.0, 1.0);
    const size_t k1 =
      (e < entanglements.beadIdx1.size()) ? entanglements.beadIdx1[e] : 0;
    const size_t k2 =
      (e < entanglements.beadIdx2.size()) ? entanglements.beadIdx2[e] : 0;
    const Eigen::Index entE = static_cast<Eigen::Index>(e);
    Eigen::Vector3d contour1 = Eigen::Vector3d::Zero();
    Eigen::Vector3d contour2 = Eigen::Vector3d::Zero();
    if (hasContourVectors) {
      contour1 = entanglements.contourVector1.segment<3>(3 * entE);
      contour2 = entanglements.contourVector2.segment<3>(3 * entE);
    }

    if (!entanglementsAsSprings) {
      const size_t linkIdx = nNodes + e;
      const Eigen::Index linkE = static_cast<Eigen::Index>(linkIdx);
      Eigen::Vector3d mid(
        entanglements.x[entE], entanglements.y[entE], entanglements.z[entE]);
      box.handlePBC(mid);
      net.coordinates.segment<3>(3 * linkE) = mid;
      net.linkIsEntanglement[linkE] = true;
      net.oldAtomIds[linkE] = -1;
      net.oldAtomTypes[linkE] = getStrandBeadType(cu, rawS1);
      entanglementsOnStrand[static_cast<size_t>(s1)].push_back(
        StrandEntanglementPlacement{ a1, k1, e, linkIdx, contour1 });
      entanglementsOnStrand[static_cast<size_t>(s2)].push_back(
        StrandEntanglementPlacement{ a2, k2, e, linkIdx, contour2 });
    } else {
      const size_t link1 = nNodes + 2 * e;
      const size_t link2 = nNodes + 2 * e + 1;
      const Eigen::Index link1E = static_cast<Eigen::Index>(link1);
      const Eigen::Index link2E = static_cast<Eigen::Index>(link2);
      Eigen::Vector3d pos1 =
        hasSeparatePositions
          ? Eigen::Vector3d(entanglements.position1.segment<3>(3 * entE))
          : Eigen::Vector3d(entanglements.x[entE],
                            entanglements.y[entE],
                            entanglements.z[entE]);
      Eigen::Vector3d pos2 =
        hasSeparatePositions
          ? Eigen::Vector3d(entanglements.position2.segment<3>(3 * entE))
          : Eigen::Vector3d(entanglements.x[entE],
                            entanglements.y[entE],
                            entanglements.z[entE]);
      box.handlePBC(pos1);
      box.handlePBC(pos2);
      net.coordinates.segment<3>(3 * link1E) = pos1;
      net.coordinates.segment<3>(3 * link2E) = pos2;
      net.linkIsEntanglement[link1E] = true;
      net.linkIsEntanglement[link2E] = true;
      net.oldAtomIds[link1E] = -1;
      net.oldAtomIds[link2E] = -1;
      net.oldAtomTypes[link1E] = getStrandBeadType(cu, rawS1);
      net.oldAtomTypes[link2E] = getStrandBeadType(cu, rawS2);
      entanglementsOnStrand[static_cast<size_t>(s1)].push_back(
        StrandEntanglementPlacement{ a1, k1, e, link1, contour1 });
      entanglementsOnStrand[static_cast<size_t>(s2)].push_back(
        StrandEntanglementPlacement{ a2, k2, e, link2, contour2 });
    }
  }

  net.nrOfStrands =
    nPolymerStrands + (entanglementsAsSprings ? nEntanglements : 0);
  net.nrOfSprings =
    nPolymerStrands +
    (entanglementsAsSprings ? (3 * nEntanglements) : (2 * nEntanglements));

  const Eigen::Index nStrandsE = static_cast<Eigen::Index>(net.nrOfStrands);
  const Eigen::Index nSpringsE = static_cast<Eigen::Index>(net.nrOfSprings);

  net.strandContourLength = Eigen::VectorXd::Zero(nStrandsE);
  net.springIndicesOfStrand.resize(net.nrOfStrands);
  net.linkIndicesOfStrand.resize(net.nrOfStrands);
  net.strandIndicesOfLink.assign(net.nrOfLinks, std::vector<size_t>());

  net.springIndexA = Eigen::ArrayXi::Zero(nSpringsE);
  net.springIndexB = Eigen::ArrayXi::Zero(nSpringsE);
  net.springContourLength = Eigen::VectorXd::Zero(nSpringsE);
  net.springPartitions = Eigen::VectorXd::Zero(nSpringsE);
  net.springBoxOffset = Eigen::VectorXd::Zero(3 * nSpringsE);
  net.springIsEntanglement = Eigen::ArrayXb::Constant(nSpringsE, false);
  net.strandIndexOfSpring = Eigen::ArrayXi::Constant(nSpringsE, -1);

  size_t handledDanglingIdx = 0;
  size_t handledFreeIdx = 0;
  size_t nextSpringIdx = 0;
  double sumBondLength = 0.0;
  double sumR02 = 0.0;
  size_t countBondStats = 0;

  for (size_t s = 0; s < nPolymerStrands; ++s) {
    const size_t rawS = summary.includedStrandIndices[s];
    const long int rawFrom = cu.strandFrom[rawS];
    const long int rawTo = cu.strandTo[rawS];
    const int nBeads = cu.beadsInStrand[rawS];

    size_t nodeFrom = 0;
    size_t nodeTo = 0;
    double totalBonds = 1.0;
    bool strandIsReversed = false;

    if (rawFrom >= 0 && rawTo >= 0) {
      nodeFrom = static_cast<size_t>(rawFrom);
      nodeTo = static_cast<size_t>(rawTo);
      totalBonds = static_cast<double>(nBeads + 1);
    } else if (rawFrom >= 0 && rawTo < 0) {
      nodeFrom = static_cast<size_t>(rawFrom);
      nodeTo = nCrosslinks + handledDanglingIdx++;
      totalBonds = static_cast<double>(std::max(1, nBeads));
    } else if (rawFrom < 0 && rawTo >= 0) {
      nodeFrom = static_cast<size_t>(rawTo);
      nodeTo = nCrosslinks + handledDanglingIdx++;
      totalBonds = static_cast<double>(std::max(1, nBeads));
      strandIsReversed = true;
    } else {
      nodeFrom = nCrosslinks + nDanglingEnds + handledFreeIdx;
      nodeTo = nodeFrom + 1;
      handledFreeIdx += 2;
      totalBonds = static_cast<double>(std::max(1, nBeads - 1));
    }

    if (rawS < cu.beadDistanceInStrand.size() &&
        cu.beadDistanceInStrand[rawS] > 0.0) {
      sumBondLength += cu.beadDistanceInStrand[rawS];
      countBondStats += 1;
    }
    if (rawS < cu.meanSquaredBeadDistanceInStrand.size() &&
        cu.meanSquaredBeadDistanceInStrand[rawS] > 0.0) {
      sumR02 += cu.meanSquaredBeadDistanceInStrand[rawS];
    }

    std::vector<StrandEntanglementPlacement>& placements =
      entanglementsOnStrand[s];
    if (strandIsReversed) {
      for (StrandEntanglementPlacement& p : placements) {
        p.alpha = 1.0 - p.alpha;
        if (nBeads > 1 && p.beadIdx < static_cast<size_t>(nBeads - 1)) {
          p.beadIdx = static_cast<size_t>(nBeads - 2) - p.beadIdx;
        }
      }
    }
    std::sort(placements.begin(),
              placements.end(),
              [](const StrandEntanglementPlacement& a,
                 const StrandEntanglementPlacement& b) {
                if (std::abs(a.alpha - b.alpha) > 1e-12) {
                  return a.alpha < b.alpha;
                }
                if (a.beadIdx != b.beadIdx) {
                  return a.beadIdx < b.beadIdx;
                }
                return a.entIdx < b.entIdx;
              });

    const size_t kEnt = placements.size();
    const size_t nSubSprings = kEnt + 1;

    net.linkIndicesOfStrand[s].reserve(nSubSprings + 1);
    net.springIndicesOfStrand[s].reserve(nSubSprings);
    net.linkIndicesOfStrand[s].push_back(nodeFrom);
    for (size_t m = 0; m < kEnt; ++m) {
      net.linkIndicesOfStrand[s].push_back(placements[m].linkIdx);
    }
    net.linkIndicesOfStrand[s].push_back(nodeTo);

    for (const size_t lIdx : net.linkIndicesOfStrand[s]) {
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[lIdx], s);
    }

    const Eigen::Vector3d pStart =
      net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * nodeFrom));
    Eigen::Vector3d strandChord =
      net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * nodeTo)) -
      pStart;
    box.handlePBC(strandChord);
    const Eigen::Vector3d pEnd = pStart + strandChord;

    std::vector<Eigen::Vector3d> unwrappedPositions(nSubSprings + 1);
    unwrappedPositions[0] = pStart;
    unwrappedPositions[nSubSprings] = pEnd;
    // Place each entanglement in the periodic image which the contour of the
    // strand runs through: this need not be the one closest to the chord.
    Eigen::Vector3d contourStart = pStart;
    if (hasContourVectors && rawFrom < 0 && rawTo < 0 && kEnt > 0) {
      // the ends of free chains have no position; only the relative one of the
      // entanglements matters
      contourStart = net.coordinates.segment<3>(
                       static_cast<Eigen::Index>(3 * placements[0].linkIdx)) -
                     placements[0].contourVector;
    }
    for (size_t m = 0; m < kEnt; ++m) {
      const Eigen::Vector3d fromStart =
        hasContourVectors ? placements[m].contourVector
                          : Eigen::Vector3d(placements[m].alpha * strandChord);
      const Eigen::Vector3d expectedPos = contourStart + fromStart;
      Eigen::Vector3d diff =
        net.coordinates.segment<3>(
          static_cast<Eigen::Index>(3 * placements[m].linkIdx)) -
        expectedPos;
      box.handlePBC(diff);
      unwrappedPositions[m + 1] = expectedPos + diff;
    }

    std::vector<double> subContourLengths(nSubSprings, 0.0);
    double prevBondPos = 0.0;
    for (size_t m = 0; m < kEnt; ++m) {
      double bondPos = placements[m].alpha * totalBonds;
      if (std::abs(bondPos - std::round(bondPos)) < 1e-7) {
        bondPos = std::round(bondPos);
      }
      const double minAllowed = prevBondPos + 1e-6;
      const double maxAllowed =
        totalBonds - static_cast<double>(kEnt - m) * 1e-6;
      bondPos = std::clamp(bondPos, minAllowed, maxAllowed);
      subContourLengths[m] = bondPos - prevBondPos;
      prevBondPos = bondPos;
    }
    subContourLengths[kEnt] = std::max(1e-6, totalBonds - prevBondPos);

    for (size_t m = 0; m < nSubSprings; ++m) {
      const size_t spIdx = nextSpringIdx++;
      const Eigen::Index spE = static_cast<Eigen::Index>(spIdx);
      const size_t linkA = net.linkIndicesOfStrand[s][m];
      const size_t linkB = net.linkIndicesOfStrand[s][m + 1];

      net.springIndicesOfStrand[s].push_back(spIdx);
      net.strandIndexOfSpring[spE] = static_cast<int>(s);
      net.springIndexA[spE] = static_cast<int>(linkA);
      net.springIndexB[spE] = static_cast<int>(linkB);
      net.springContourLength[spE] = subContourLengths[m];

      const Eigen::Vector3d shouldBeDist =
        unwrappedPositions[m + 1] - unwrappedPositions[m];
      const Eigen::Vector3d isDist =
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * linkB)) -
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * linkA));
      net.springBoxOffset.segment<3>(3 * spE) = shouldBeDist - isDist;
    }

    recomputeStrandPartitionsFromContourLengths(net, s);
  }

  if (entanglementsAsSprings) {
    for (size_t e = 0; e < nEntanglements; ++e) {
      const size_t entStrandIdx = nPolymerStrands + e;
      const size_t spIdx = nextSpringIdx++;
      const Eigen::Index spE = static_cast<Eigen::Index>(spIdx);
      const size_t link1 = nNodes + 2 * e;
      const size_t link2 = nNodes + 2 * e + 1;

      net.linkIndicesOfStrand[entStrandIdx] = { link1, link2 };
      net.springIndicesOfStrand[entStrandIdx] = { spIdx };
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[link1],
                                              entStrandIdx);
      pylimer_tools::utils::addIfNotContained(net.strandIndicesOfLink[link2],
                                              entStrandIdx);

      net.strandIndexOfSpring[spE] = static_cast<int>(entStrandIdx);
      net.springIsEntanglement[spE] = true;
      net.springContourLength[spE] = 1.0;
      net.springPartitions[spE] = 1.0;
      net.strandContourLength[static_cast<Eigen::Index>(entStrandIdx)] = 1.0;
      net.springIndexA[spE] = static_cast<int>(link1);
      net.springIndexB[spE] = static_cast<int>(link2);
      net.springBoxOffset.segment<3>(3 * spE) = box.getOffset(
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * link2)) -
        net.coordinates.segment<3>(static_cast<Eigen::Index>(3 * link1)));
    }
  }

  assert(nextSpringIdx == net.nrOfSprings);
  if (countBondStats > 0) {
    net.defaultBondLength = sumBondLength / static_cast<double>(countBondStats);
    net.defaultR02 = (sumR02 > 0.0)
                       ? (sumR02 / static_cast<double>(countBondStats))
                       : (net.defaultBondLength * net.defaultBondLength);
  }

  net.extractSelfMetadata();
  if (removePrimaryLoops) {
    removePrimaryLoopStrandsInternal(net);
  }
  net.recomputeMeanContourLengths();
  net.validate();
  return net;
}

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
    this->box.handlePBC(linkPos);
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
#pragma omp parallel if (nStrandsSigned > kMinSpringsForOpenMP / 2)
  {
    std::vector<double> lengths;
#pragma omp for schedule(static)
    for (long long strandIdxSigned = 0; strandIdxSigned < nStrandsSigned;
         ++strandIdxSigned) {
      const size_t strandIdx = static_cast<size_t>(strandIdxSigned);
      const std::vector<size_t>& links = this->linkIndicesOfStrand[strandIdx];
      const std::vector<size_t>& springs =
        this->springIndicesOfStrand[strandIdx];
      const double strandN =
        this->strandContourLength[static_cast<Eigen::Index>(strandIdx)];
      if (springs.size() < 2 || strandN <= 0.0) {
        continue;
      }
      const double minLength = (oneOverSpringPartitionUpperLimit > 0.0)
                                 ? 1.0 / oneOverSpringPartitionUpperLimit
                                 : 1e-12 * strandN;

      // process each run of springs [first, last] connected by slip-links
      for (size_t first = 0, last = 0; first < springs.size(); first = ++last) {
        while (
          last + 1 < springs.size() &&
          this
            ->linkIsEntanglement[static_cast<Eigen::Index>(links[last + 1])]) {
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
    }
  }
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

    Eigen::Vector3d springVec =
      (this->coordinates.segment<3>(3 * b) + u.segment<3>(3 * b)) -
      (this->coordinates.segment<3>(3 * a) + u.segment<3>(3 * a)) +
      this->springBoxOffset.segment<3>(3 * s);
    if (this->assumeBoxLargeEnough) {
      this->box.handlePBC(springVec);
    }
    if (is2D) {
      springVec[2] = 0.0;
    }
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

bool
MEHPNetwork::mergeSpringsAtLink(const size_t linkIdx,
                                Eigen::VectorXd& u,
                                const bool removeIfZeroFunctional)
{
  INVALIDARG_EXP_IFN(linkIdx < this->nrOfLinks,
                     "Link index out of range in mergeSpringsAtLink.");
  const std::vector<size_t> springIndices =
    this->getSpringIndicesOfLink(linkIdx);
  if (springIndices.size() != 2) {
    return false;
  }
  if (this->isLoopingSpring(springIndices[0]) ||
      this->isLoopingSpring(springIndices[1])) {
    return false;
  }
  const Eigen::Index s0E = static_cast<Eigen::Index>(springIndices[0]);
  const Eigen::Index s1E = static_cast<Eigen::Index>(springIndices[1]);
  if (this->springIsEntanglement[s0E] || this->springIsEntanglement[s1E]) {
    return false;
  }
  if (!this->linkIsEntanglement[static_cast<Eigen::Index>(linkIdx)] &&
      this->strandIndexOfSpring[s0E] == this->strandIndexOfSpring[s1E]) {
    return false;
  }

  mergeTwoSpringsWithoutRemoval(
    *this, u, springIndices[0], springIndices[1], linkIdx);
  this->removeSprings({ springIndices[0] }, removeIfZeroFunctional, &u);
  return true;
}

size_t
MEHPNetwork::removeLinks(const std::vector<bool>& toRemove, Eigen::VectorXd* u)
{
  INVALIDARG_EXP_IFN(toRemove.size() == this->nrOfLinks,
                     "Removal mask size must match network nrOfLinks.");

  std::vector<size_t> linksToRemove;
  std::vector<size_t> linksWithDirsToRemove;
  for (long int i = static_cast<long int>(this->nrOfLinks) - 1; i >= 0; --i) {
    const size_t linkIdx = static_cast<size_t>(i);
    if (toRemove[linkIdx]) {
      linksToRemove.push_back(linkIdx);
      for (long int dir = 2; dir >= 0; --dir) {
        linksWithDirsToRemove.push_back(linkIdx * 3 + static_cast<size_t>(dir));
      }
    }
  }

  if (linksToRemove.empty()) {
    return 0;
  }

  if (u != nullptr && u->size() > 0) {
    INVALIDARG_EXP_IFN(u->size() == this->coordinates.size(),
                       "Displacement vector u size mismatch in removeLinks.");
    pylimer_tools::utils::removeRows(*u, linksWithDirsToRemove, true, true);
  }

  pylimer_tools::utils::removeRows(
    this->linkIsEntanglement, linksToRemove, true, true);
  pylimer_tools::utils::removeRows(
    this->strandIndicesOfLink, linksToRemove, true, true);
  pylimer_tools::utils::removeRows(this->oldAtomIds, linksToRemove, true, true);
  pylimer_tools::utils::removeRows(
    this->oldAtomTypes, linksToRemove, true, true);
  pylimer_tools::utils::removeRows(
    this->nrOfCrosslinkSwapsEndured, linksToRemove, true, true);
  pylimer_tools::utils::removeRows(
    this->coordinates, linksWithDirsToRemove, true, true);

  const std::vector<long int> newMapping =
    pylimer_tools::utils::getMappingForRenumbering(linksToRemove,
                                                   this->nrOfLinks);
  safeRenumberWithMapping(this->springIndexA, newMapping);
  safeRenumberWithMapping(this->springIndexB, newMapping);
  pylimer_tools::utils::renumberWithMapping(this->linkIndicesOfStrand,
                                            newMapping);

  this->nrOfLinks -= linksToRemove.size();
  this->nrOfNodes =
    static_cast<size_t>((this->linkIsEntanglement == false).count());
  return linksToRemove.size();
}

void
MEHPNetwork::removeLink(const size_t linkIdx, Eigen::VectorXd* u)
{
  INVALIDARG_EXP_IFN(linkIdx < this->nrOfLinks,
                     "Link index out of range in removeLink.");
  INVALIDARG_EXP_IFN(
    this->strandIndicesOfLink[linkIdx].empty(),
    "Connected springs/strands must be removed or unlinked before removeLink.");

  std::vector<bool> toRemove(this->nrOfLinks, false);
  toRemove[linkIdx] = true;
  this->removeLinks(toRemove, u);
}

void
MEHPNetwork::removeLink(const size_t linkIdx, Eigen::VectorXd& u)
{
  this->removeLink(linkIdx, &u);
}

void
MEHPNetwork::removeSpring(const size_t springIdx,
                          const bool removeZeroFunctionalLinks,
                          Eigen::VectorXd* u)
{
  INVALIDARG_EXP_IFN(springIdx < this->nrOfSprings,
                     "Spring index out of range in removeSpring.");
  std::vector<size_t> toRemove;
  const int strandIdxInt =
    this->strandIndexOfSpring[static_cast<Eigen::Index>(springIdx)];
  if (strandIdxInt >= 0) {
    const size_t strandIdx = static_cast<size_t>(strandIdxInt);
    toRemove = this->springIndicesOfStrand[strandIdx];
    pylimer_tools::utils::append(
      toRemove, this->getEntanglementSpringsAtStrand(strandIdx));
  } else {
    toRemove.push_back(springIdx);
  }
  this->removeSprings(toRemove, removeZeroFunctionalLinks, u);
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

// =============================================================================
// Simplification, Pruning, Deformation & Matrix Update Support
// =============================================================================

std::vector<size_t>
MEHPNetwork::findTooLongStrandSprings(const Eigen::VectorXd& u,
                                      const double breakingLength,
                                      const bool is2D,
                                      size_t* outNumBrokenStrands) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  if (outNumBrokenStrands != nullptr) {
    *outNumBrokenStrands = 0;
  }
  if (breakingLength <= 0.0 || this->nrOfStrands == 0) {
    return {};
  }

  std::vector<size_t> springIndicesToDelete;
  size_t nBroken = 0;
  for (size_t strandIdx = 0; strandIdx < this->nrOfStrands; ++strandIdx) {
    for (const size_t springIdx : this->springIndicesOfStrand[strandIdx]) {
      const double weightedLen =
        this->evaluateWeightedSpringLength(u, springIdx, is2D);
      if (weightedLen > breakingLength) {
        nBroken += 1;
        for (const size_t sp : this->springIndicesOfStrand[strandIdx]) {
          springIndicesToDelete.push_back(sp);
        }
        pylimer_tools::utils::append(
          springIndicesToDelete,
          this->getEntanglementSpringsAtStrand(strandIdx));
        break;
      }
    }
  }

  if (outNumBrokenStrands != nullptr) {
    *outNumBrokenStrands = nBroken;
  }
  std::sort(springIndicesToDelete.begin(),
            springIndicesToDelete.end(),
            std::greater<size_t>());
  springIndicesToDelete.erase(
    std::unique(springIndicesToDelete.begin(), springIndicesToDelete.end()),
    springIndicesToDelete.end());
  return springIndicesToDelete;
}

size_t
MEHPNetwork::breakTooLongStrands(const Eigen::VectorXd& u,
                                 const double breakingLength,
                                 const bool is2D)
{
  size_t numBroken = 0;
  const std::vector<size_t> springsToRemove =
    this->findTooLongStrandSprings(u, breakingLength, is2D, &numBroken);
  if (!springsToRemove.empty()) {
    this->recordStrandBreaking(springsToRemove);
    this->removeSprings(springsToRemove, false, nullptr);
  }
  return numBroken;
}

Eigen::ArrayXb
MEHPNetwork::findInactiveSprings(const Eigen::VectorXd& u,
                                 const double tolerance,
                                 const bool is2D,
                                 const bool checkAll) const
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");
  Eigen::ArrayXb result = Eigen::ArrayXb::Constant(
    static_cast<Eigen::Index>(this->nrOfSprings), false);
  if (this->nrOfSprings == 0) {
    return result;
  }

  const Eigen::ArrayXb activeStrands =
    this->findActiveStrands(u, tolerance, is2D);
  for (size_t strandIdx = 0; strandIdx < this->nrOfStrands; ++strandIdx) {
    if (!activeStrands[static_cast<Eigen::Index>(strandIdx)]) {
      for (const size_t spIdx : this->springIndicesOfStrand[strandIdx]) {
        result[static_cast<Eigen::Index>(spIdx)] = true;
      }
      const std::vector<size_t> entSprings =
        this->getEntanglementSpringsAtStrand(strandIdx);
      for (const size_t spIdx : entSprings) {
        result[static_cast<Eigen::Index>(spIdx)] = true;
      }
    }
  }

  if (checkAll) {
    for (size_t i = 0; i < this->nrOfSprings; ++i) {
      const Eigen::Index sIdx = static_cast<Eigen::Index>(i);
      if (this->strandIndexOfSpring[sIdx] < 0) {
        result[sIdx] = true;
      } else if (this->springIsEntanglement[sIdx]) {
        const Eigen::Vector3d vec = this->evaluateSpringVector(u, i, is2D);
        if (distanceIsWithinTolerance(
              vec, tolerance, this->springContourLength[sIdx])) {
          result[sIdx] = true;
        }
      }
    }
  }

  return result;
}

std::vector<BrokenSpringInfo>
MEHPNetwork::removeSpringsAndCollectMatrixUpdates(
  const std::vector<size_t>& springIndicesToRemove,
  const double kappa)
{
  std::vector<BrokenSpringInfo> updates;
  if (springIndicesToRemove.empty()) {
    return updates;
  }

  std::vector<size_t> sortedDesc = springIndicesToRemove;
  std::sort(sortedDesc.begin(), sortedDesc.end(), std::greater<size_t>());
  sortedDesc.erase(std::unique(sortedDesc.begin(), sortedDesc.end()),
                   sortedDesc.end());

  updates.reserve(sortedDesc.size());
  for (const size_t spIdx : sortedDesc) {
    INVALIDARG_EXP_IFN(spIdx < this->nrOfSprings,
                       "Spring index out of range in "
                       "removeSpringsAndCollectMatrixUpdates.");
    const Eigen::Index sE = static_cast<Eigen::Index>(spIdx);
    const int idxAInt = this->springIndexA[sE];
    const int idxBInt = this->springIndexB[sE];
    if (idxAInt < 0 || idxBInt < 0 || idxAInt == idxBInt) {
      continue;
    }
    const size_t idxA = static_cast<size_t>(idxAInt);
    const size_t idxB = static_cast<size_t>(idxBInt);
    const double mult = kappa / this->springContourLength[sE];
    updates.push_back(BrokenSpringInfo{ idxA, idxB, mult });
  }

  this->removeSprings(sortedDesc, false, nullptr);
  return updates;
}

void
MEHPNetwork::removeSprings(const std::vector<size_t>& springIndicesToRemove,
                           const bool removeZeroFunctionalLinksFlag,
                           Eigen::VectorXd* u)
{
  if (springIndicesToRemove.empty()) {
    return;
  }

  std::vector<size_t> sortedSprings = springIndicesToRemove;
  std::sort(sortedSprings.begin(), sortedSprings.end(), std::greater<size_t>());
  sortedSprings.erase(std::unique(sortedSprings.begin(), sortedSprings.end()),
                      sortedSprings.end());

  INVALIDARG_EXP_IFN(sortedSprings.front() < this->nrOfSprings,
                     "Spring index out of bounds in removeSprings.");

  std::vector<size_t> strandsToDelete;
  for (const size_t spIdx : sortedSprings) {
    const int strandIdxInt =
      this->strandIndexOfSpring[static_cast<Eigen::Index>(spIdx)];
    if (strandIdxInt >= 0) {
      strandsToDelete.push_back(static_cast<size_t>(strandIdxInt));
    }
  }
  for (size_t strandIdx = 0; strandIdx < this->nrOfStrands; ++strandIdx) {
    if (this->linkIndicesOfStrand[strandIdx].empty()) {
      strandsToDelete.push_back(strandIdx);
    }
  }
  std::sort(
    strandsToDelete.begin(), strandsToDelete.end(), std::greater<size_t>());
  strandsToDelete.erase(
    std::unique(strandsToDelete.begin(), strandsToDelete.end()),
    strandsToDelete.end());

  for (const size_t strandIdx : strandsToDelete) {
    for (const size_t spIdx : this->springIndicesOfStrand[strandIdx]) {
      INVALIDARG_EXP_IFN(
        std::binary_search(sortedSprings.begin(),
                           sortedSprings.end(),
                           spIdx,
                           std::greater<size_t>()),
        "Spring " + std::to_string(spIdx) + " of strand " +
          std::to_string(strandIdx) +
          " must be removed alongside all other springs of the strand.");
    }
  }

  for (const size_t strandIdx : strandsToDelete) {
    for (const size_t linkIdx : this->linkIndicesOfStrand[strandIdx]) {
      std::erase(this->strandIndicesOfLink[linkIdx], strandIdx);
    }
  }

  pylimer_tools::utils::removeRows(
    this->springContourLength, sortedSprings, true, true);
  pylimer_tools::utils::removeRows(
    this->springPartitions, sortedSprings, true, true);
  pylimer_tools::utils::removeRows(
    this->strandIndexOfSpring, sortedSprings, true, true);
  pylimer_tools::utils::removeRows(
    this->springIsEntanglement, sortedSprings, true, true);
  pylimer_tools::utils::removeRows(
    this->springIndexA, sortedSprings, true, true);
  pylimer_tools::utils::removeRows(
    this->springIndexB, sortedSprings, true, true);

  std::vector<size_t> toDeleteWithDirs;
  toDeleteWithDirs.reserve(sortedSprings.size() * 3);
  for (const size_t i : sortedSprings) {
    toDeleteWithDirs.push_back(i * 3 + 2);
    toDeleteWithDirs.push_back(i * 3 + 1);
    toDeleteWithDirs.push_back(i * 3);
  }
  pylimer_tools::utils::removeRows(
    this->springBoxOffset, toDeleteWithDirs, true, true);

  pylimer_tools::utils::removeRows(
    this->linkIndicesOfStrand, strandsToDelete, true, true);
  pylimer_tools::utils::removeRows(
    this->springIndicesOfStrand, strandsToDelete, true, true);
  pylimer_tools::utils::removeRows(
    this->strandContourLength, strandsToDelete, true, true);

  const std::vector<long int> newStrandMapping =
    pylimer_tools::utils::getMappingForRenumbering(strandsToDelete,
                                                   this->nrOfStrands);
  pylimer_tools::utils::renumberWithMapping(this->strandIndicesOfLink,
                                            newStrandMapping);
  safeRenumberWithMapping(this->strandIndexOfSpring, newStrandMapping);
  this->nrOfStrands -= strandsToDelete.size();

  const std::vector<long int> newSpringMapping =
    pylimer_tools::utils::getMappingForRenumbering(sortedSprings,
                                                   this->nrOfSprings);
  pylimer_tools::utils::renumberWithMapping(this->springIndicesOfStrand,
                                            newSpringMapping);
  this->nrOfSprings -= sortedSprings.size();

  if (removeZeroFunctionalLinksFlag) {
    this->removeZeroFunctionalLinks(u);
  }
  this->recomputeMeanContourLengths();
}

size_t
MEHPNetwork::removeInactiveLinks(Eigen::VectorXd& u,
                                 const double tolerance,
                                 const bool is2D)
{
  const size_t nLinksBefore = this->nrOfLinks;
  const Eigen::ArrayXb springIsToDelete =
    this->findInactiveSprings(u, tolerance, is2D, false);
  const size_t toDeleteCount = static_cast<size_t>(springIsToDelete.count());
  std::vector<size_t> springIndicesToDelete;
  springIndicesToDelete.reserve(toDeleteCount);
  for (size_t i = static_cast<size_t>(springIsToDelete.size()); i > 0; --i) {
    if (springIsToDelete[static_cast<Eigen::Index>(i - 1)]) {
      springIndicesToDelete.push_back(i - 1);
    }
  }
  this->removeSprings(springIndicesToDelete, false, &u);
  this->unlinkBifunctionalLinks(u, false);
  this->removeZeroFunctionalLinks(u);
  return nLinksBefore - this->nrOfLinks;
}

size_t
MEHPNetwork::unlinkBifunctionalLinks(Eigen::VectorXd& u,
                                     const bool entanglementsOnly)
{
  size_t numRemoved = 0;
  std::vector<size_t> removedSprings;
  std::vector<size_t> springIndices;
  for (long int linkIdx = static_cast<long int>(this->nrOfLinks) - 1;
       linkIdx >= 0;
       --linkIdx) {
    const size_t lIdx = static_cast<size_t>(linkIdx);
    const Eigen::Index lIdxE = static_cast<Eigen::Index>(linkIdx);
    if (entanglementsOnly && !this->linkIsEntanglement[lIdxE]) {
      continue;
    }
    this->getSpringIndicesOfLinkInto(lIdx, springIndices);
    if (springIndices.size() == 2 && !this->isLoopingSpring(springIndices[0]) &&
        !this->isLoopingSpring(springIndices[1])) {
      const Eigen::Index s0E = static_cast<Eigen::Index>(springIndices[0]);
      const Eigen::Index s1E = static_cast<Eigen::Index>(springIndices[1]);
      if (this->springIsEntanglement[s0E] || this->springIsEntanglement[s1E]) {
        continue;
      }
      if (!this->linkIsEntanglement[lIdxE] &&
          this->strandIndexOfSpring[s0E] == this->strandIndexOfSpring[s1E]) {
        continue;
      }
      mergeTwoSpringsWithoutRemoval(
        *this, u, springIndices[0], springIndices[1], lIdx);
      removedSprings.push_back(springIndices[0]);
      numRemoved += 1;
    }
  }

  if (!removedSprings.empty()) {
    std::sort(
      removedSprings.begin(), removedSprings.end(), std::greater<size_t>());
    this->removeSprings(removedSprings, true, &u);
  }
  return numRemoved;
}

size_t
MEHPNetwork::removeZeroFunctionalLinks(Eigen::VectorXd& u)
{
  return this->removeZeroFunctionalLinks(&u);
}

size_t
MEHPNetwork::removeZeroFunctionalLinks(Eigen::VectorXd* u)
{
  std::vector<bool> toRemove(this->nrOfLinks, false);
  for (size_t linkIdx = 0; linkIdx < this->nrOfLinks; ++linkIdx) {
    if (this->strandIndicesOfLink[linkIdx].empty()) {
      toRemove[linkIdx] = true;
    }
  }
  return this->removeLinks(toRemove, u);
}

size_t
MEHPNetwork::simplify(Eigen::VectorXd& u,
                      const StructureSimplificationMode mode,
                      const double tolerance,
                      const bool is2D,
                      const double breakingLength)
{
  INVALIDARG_EXP_IFN(
    u.size() == static_cast<Eigen::Index>(3 * this->nrOfLinks),
    "Displacement vector u size must match network nrOfLinks.");

  size_t totalChanges = 0;
  if (breakingLength > 0.0) {
    totalChanges += this->breakTooLongStrands(u, breakingLength, is2D);
  }

  if (mode == StructureSimplificationMode::NO_SIMPLIFICATION) {
    return totalChanges;
  }
  if (mode == StructureSimplificationMode::X1F_X2F_THEN_INACTIVE) {
    RUNTIME_EXP(
      "StructureSimplificationMode::X1F_X2F_THEN_INACTIVE is not implemented; "
      "use INACTIVE_THEN_X2F instead.");
  }

  size_t removedInLoop = 0;
  do {
    removedInLoop = 0;
    if (mode == StructureSimplificationMode::INACTIVE_ONLY ||
        mode == StructureSimplificationMode::INACTIVE_THEN_X2F) {
      const Eigen::ArrayXb inactiveSprings =
        this->findInactiveSprings(u, tolerance, is2D, false);
      const size_t nInactive = static_cast<size_t>(inactiveSprings.count());
      if (nInactive > 0) {
        std::vector<size_t> toDelete;
        toDelete.reserve(nInactive);
        for (size_t i = static_cast<size_t>(inactiveSprings.size()); i > 0;
             --i) {
          if (inactiveSprings[static_cast<Eigen::Index>(i - 1)]) {
            toDelete.push_back(i - 1);
          }
        }
        this->removeSprings(toDelete, true, &u);
        removedInLoop += nInactive;
      }
      removedInLoop += this->removeZeroFunctionalLinks(u);
    }

    if (mode == StructureSimplificationMode::X2F_ONLY ||
        mode == StructureSimplificationMode::INACTIVE_THEN_X2F) {
      removedInLoop += this->unlinkBifunctionalLinks(u, false);
      removedInLoop += this->removeZeroFunctionalLinks(u);
    }

    totalChanges += removedInLoop;
  } while (removedInLoop > 0);

  return totalChanges;
}

void
MEHPNetwork::deformTo(const pylimer_tools::entities::Box& targetBox,
                      Eigen::VectorXd& u)
{
  this->box.adjustPositionsTo(this->coordinates, targetBox);
  if (u.size() > 0) {
    INVALIDARG_EXP_IFN(
      u.size() == this->coordinates.size(),
      "Displacement vector u size must match coordinates size in deformTo.");
    this->box.adjustVectorsTo(u, targetBox);
  }
  this->box.adjustVectorsTo(this->springBoxOffset, targetBox);
  populateBoxMetadata(*this, targetBox);
}

void
MEHPNetwork::deformTo(const pylimer_tools::entities::Box& targetBox)
{
  Eigen::VectorXd emptyU;
  this->deformTo(targetBox, emptyU);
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

  Eigen::Vector3d vec =
    (this->coordinates.segment<3>(3 * idxB) + u.segment<3>(3 * idxB)) -
    (this->coordinates.segment<3>(3 * idxA) + u.segment<3>(3 * idxA)) +
    this->springBoxOffset.segment<3>(3 * sE);

  if (this->assumeBoxLargeEnough) {
    this->box.handlePBC(vec);
  }
  if (is2D) {
    vec[2] = 0.0;
  }
  return vec;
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
      if (this->isLoopingSpring(spIdx)) {
        continue;
      }
      const Eigen::Index sE = static_cast<Eigen::Index>(spIdx);
      const Eigen::Vector3d dist =
        this->evaluateSpringVectorFrom(u, spIdx, linkIdx, is2D);
      const double invContour =
        computeSpringStiffness(*this, sE, oneOverSpringPartitionUpperLimit);
      stress.noalias() += (kappa * invContour) * (dist * dist.transpose());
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
