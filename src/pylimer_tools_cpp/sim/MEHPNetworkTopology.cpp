#include "MEHPNetwork.h"
#include "MEHPNetworkInternal.h"

#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include <algorithm>
#include <cmath>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::sim::mehp {

using detail::mergeTwoSpringsWithoutRemoval;
using detail::populateBoxMetadata;
using detail::recomputeStrandPartitionsFromContourLengths;

namespace {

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

} // namespace

namespace detail {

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
                                     const bool is2D)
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

} // namespace detail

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

} // namespace pylimer_tools::sim::mehp
