#include "CrosslinkerUniverseStats.h"
#include "../topo/EntanglementDetector.h"
#include "ParallelExceptionGuard.h"
#include "utilityMacros.h"
#include <algorithm>
#include <limits>
#include <random>
#include <string>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::utils {

namespace {

  std::vector<uint64_t> resolveStrandSeeds(
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu)
  {
    const size_t nStrands = cu.strandFrom.size();
    if (cu.strandSeeds.size() == nStrands) {
      return cu.strandSeeds;
    }
    std::mt19937 rng(0);
    std::uniform_int_distribution<uint64_t> seedDist(
      0, std::numeric_limits<uint64_t>::max());
    std::vector<uint64_t> seeds(nStrands);
    for (size_t s = 0; s < nStrands; ++s) {
      seeds[s] = seedDist(rng);
    }
    return seeds;
  }

  double bondLength(const pylimer_tools::entities::Box& box,
                    const Eigen::Vector3d& rFrom,
                    const Eigen::Vector3d& rTo)
  {
    Eigen::Vector3d delta = rTo - rFrom;
    box.handlePBC(delta);
    return delta.norm();
  }

  /**
   * @brief The number of bonds of a strand that computeBondLengthStats
   *        accounts for.
   */
  size_t nrOfBondsInStrand(const long int from,
                           const long int to,
                           const int nBeads)
  {
    if (nBeads == 0) {
      return (from >= 0 && to >= 0) ? 1 : 0;
    }
    if (from >= 0 && to >= 0) {
      return static_cast<size_t>(nBeads) + 1;
    }
    if (from >= 0 || to >= 0) {
      return static_cast<size_t>(nBeads);
    }
    return static_cast<size_t>(nBeads) - 1;
  }

  StrandCategory categoryOfStrand(
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
    const size_t strandIdx)
  {
    const long int from = cu.strandFrom[strandIdx];
    const long int to = cu.strandTo[strandIdx];
    if (from >= 0 && to >= 0) {
      return (from == to) ? StrandCategory::PRIMARY_LOOP
                          : StrandCategory::NETWORK_STRAND;
    }
    if (from >= 0 || to >= 0) {
      return StrandCategory::DANGLING_CHAIN;
    }
    return StrandCategory::FREE_CHAIN;
  }

  bool isStrandInCategory(
    const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
    const size_t strandIdx,
    const StrandCategory category)
  {
    if (category == StrandCategory::ALL) {
      return true;
    }
    const StrandCategory actual = categoryOfStrand(cu, strandIdx);
    if (category == StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS) {
      return actual == StrandCategory::NETWORK_STRAND ||
             actual == StrandCategory::PRIMARY_LOOP;
    }
    return actual == category;
  }

  void checkStrandEnds(const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
                       const size_t strandIdx)
  {
    const long int nXlinks = static_cast<long int>(cu.xlinkTypes.size());
    INVALIDARG_EXP_IFN(cu.strandFrom[strandIdx] < nXlinks &&
                         cu.strandTo[strandIdx] < nXlinks,
                       "Strand " + std::to_string(strandIdx) +
                         " refers to a crosslinker that does not exist.");
  }

} // namespace

void
validateCrosslinkerUniverse(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu)
{
  const size_t nXlinks = cu.xlinkTypes.size();
  INVALIDARG_EXP_IFN(cu.xlinkX.size() == nXlinks &&
                       cu.xlinkY.size() == nXlinks &&
                       cu.xlinkZ.size() == nXlinks,
                     "xlink_types, xlink_x, xlink_y and xlink_z must have the "
                     "same length.");
  const size_t nStrands = cu.strandFrom.size();
  INVALIDARG_EXP_IFN(cu.strandTo.size() == nStrands &&
                       cu.beadsInStrand.size() == nStrands &&
                       cu.strandBeadType.size() == nStrands,
                     "strand_from, strand_to, beads_in_strand and "
                     "strand_bead_type must have the same length.");
  INVALIDARG_EXP_IFN(
    (cu.beadDistanceInStrand.empty() ||
     cu.beadDistanceInStrand.size() == nStrands) &&
      (cu.meanSquaredBeadDistanceInStrand.empty() ||
       cu.meanSquaredBeadDistanceInStrand.size() == nStrands) &&
      (cu.strandSeeds.empty() || cu.strandSeeds.size() == nStrands),
    "bead_distance_in_strand, mean_squared_bead_distance_in_strand and "
    "strand_seeds must be empty or have one entry per strand.");
  for (size_t s = 0; s < nStrands; ++s) {
    checkStrandEnds(cu, s);
    INVALIDARG_EXP_IFN(cu.beadsInStrand[s] >= 0,
                       "Strand " + std::to_string(s) +
                         " has a negative number of beads.");
  }
}

StrandCategory
classifyStrand(const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
               const size_t strandIdx)
{
  // only the requested strand is checked: callers loop over this function
  INVALIDARG_EXP_IFN(strandIdx < cu.strandFrom.size() &&
                       strandIdx < cu.strandTo.size(),
                     "Strand index out of range.");
  checkStrandEnds(cu, strandIdx);
  return categoryOfStrand(cu, strandIdx);
}

BondLengthStats
computeBondLengthStats(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
  const int nMcSteps,
  const pylimer_tools::sim::ChainEquilibrationMode equilibrationMode)
{
  validateCrosslinkerUniverse(cu);
  BondLengthStats stats;
  const size_t nStrands = cu.strandFrom.size();
  if (nStrands == 0) {
    return stats;
  }

  const std::vector<uint64_t> seeds = resolveStrandSeeds(cu);

  // The strands are independent: realize them in parallel (in blocks, to keep
  // the memory use bounded), store every bond length at a fixed position, and
  // accumulate serially afterwards to get results that do not depend on the
  // number of threads.
  constexpr size_t kStrandsPerBlock = 8192;
  double sumB = 0.0;
  double sumB2 = 0.0;
  std::vector<size_t> bondOffset;
  std::vector<double> bondLengths;
  ParallelExceptionGuard exceptionGuard;

  for (size_t blockStart = 0; blockStart < nStrands;
       blockStart += kStrandsPerBlock) {
    const size_t blockEnd = std::min(nStrands, blockStart + kStrandsPerBlock);
    bondOffset.assign(blockEnd - blockStart + 1, 0);
    for (size_t s = blockStart; s < blockEnd; ++s) {
      bondOffset[s - blockStart + 1] =
        bondOffset[s - blockStart] + nrOfBondsInStrand(cu.strandFrom[s],
                                                       cu.strandTo[s],
                                                       cu.beadsInStrand[s]);
    }
    bondLengths.resize(bondOffset.back());

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic, 16) if (blockEnd - blockStart >= 64)
#endif
    for (size_t s = blockStart; s < blockEnd; ++s) {
      exceptionGuard.run([&]() {
        const long int from = cu.strandFrom[s];
        const long int to = cu.strandTo[s];
        const int nBeads = cu.beadsInStrand[s];
        double* out = bondLengths.data() + bondOffset[s - blockStart];

        if (nBeads == 0) {
          if (from >= 0 && to >= 0) {
            const size_t fromIdx = static_cast<size_t>(from);
            const size_t toIdx = static_cast<size_t>(to);
            const Eigen::Vector3d rFrom(
              cu.xlinkX[fromIdx], cu.xlinkY[fromIdx], cu.xlinkZ[fromIdx]);
            const Eigen::Vector3d rTo(
              cu.xlinkX[toIdx], cu.xlinkY[toIdx], cu.xlinkZ[toIdx]);
            *out = bondLength(box, rFrom, rTo);
          }
          return;
        }

        const Eigen::VectorXd coords = pylimer_tools::topo::
          entanglement_detection::sampleStrandBeadsOnDemand(
            box, cu, s, seeds[s], nMcSteps, equilibrationMode);

        if (from >= 0 && to >= 0) {
          const size_t fromIdx = static_cast<size_t>(from);
          const size_t toIdx = static_cast<size_t>(to);
          const Eigen::Vector3d rFrom(
            cu.xlinkX[fromIdx], cu.xlinkY[fromIdx], cu.xlinkZ[fromIdx]);
          const Eigen::Vector3d rTo(
            cu.xlinkX[toIdx], cu.xlinkY[toIdx], cu.xlinkZ[toIdx]);
          *out++ = bondLength(box, rFrom, coords.segment<3>(0));
          for (int i = 0; i < nBeads - 1; ++i) {
            *out++ = bondLength(
              box, coords.segment<3>(3 * i), coords.segment<3>(3 * (i + 1)));
          }
          *out++ = bondLength(box, coords.segment<3>(3 * (nBeads - 1)), rTo);
        } else if (from >= 0 || to >= 0) {
          const size_t anchor = static_cast<size_t>(from >= 0 ? from : to);
          const Eigen::Vector3d rAnchor(
            cu.xlinkX[anchor], cu.xlinkY[anchor], cu.xlinkZ[anchor]);
          *out++ = bondLength(box, rAnchor, coords.segment<3>(0));
          for (int i = 0; i < nBeads - 1; ++i) {
            *out++ = bondLength(
              box, coords.segment<3>(3 * i), coords.segment<3>(3 * (i + 1)));
          }
        } else {
          for (int i = 0; i < nBeads - 1; ++i) {
            *out++ = bondLength(
              box, coords.segment<3>(3 * i), coords.segment<3>(3 * (i + 1)));
          }
        }
      });
    }
    exceptionGuard.rethrowIfException();

    for (const double len : bondLengths) {
      if (stats.nrOfBonds == 0) {
        stats.minBondLength = len;
        stats.maxBondLength = len;
      } else {
        stats.minBondLength = std::min(stats.minBondLength, len);
        stats.maxBondLength = std::max(stats.maxBondLength, len);
      }
      stats.nrOfBonds += 1;
      sumB += len;
      sumB2 += len * len;
    }
  }

  if (stats.nrOfBonds > 0) {
    const double invN = 1.0 / static_cast<double>(stats.nrOfBonds);
    stats.meanBondLength = sumB * invN;
    stats.meanSquaredBondLength = sumB2 * invN;
  }
  return stats;
}

EndToEndStats
summarizeEndToEndDistances(const std::vector<double>& distances)
{
  EndToEndStats stats;
  double sumR = 0.0;
  double sumR2 = 0.0;
  for (const double dist : distances) {
    if (dist < 0.0) {
      continue;
    }
    stats.nrOfStrands += 1;
    stats.nrOfZeroLength += (dist == 0.0) ? 1 : 0;
    sumR += dist;
    sumR2 += dist * dist;
  }

  if (stats.nrOfStrands > 0) {
    const double invN = 1.0 / static_cast<double>(stats.nrOfStrands);
    stats.meanEndToEndDistance = sumR * invN;
    stats.meanSquaredEndToEndDistance = sumR2 * invN;
  }
  return stats;
}

EndToEndStats
computeEndToEndStats(
  const pylimer_tools::entities::Box& box,
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
  const StrandCategory category,
  const int nMcSteps,
  const pylimer_tools::sim::ChainEquilibrationMode equilibrationMode)
{
  validateCrosslinkerUniverse(cu);
  EndToEndStats stats;
  const size_t nStrands = cu.strandFrom.size();
  if (nStrands == 0) {
    return stats;
  }

  const std::vector<uint64_t> seeds = resolveStrandSeeds(cu);

  // strands are independent: compute the distances in parallel, then
  // accumulate serially in strand order (thread-count independent results)
  std::vector<double> distances(nStrands, -1.0); // < 0: not in category

  ParallelExceptionGuard exceptionGuard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic, 64) if (nStrands >= 64)
#endif
  for (size_t s = 0; s < nStrands; ++s) {
    exceptionGuard.run([&]() {
      if (!isStrandInCategory(cu, s, category)) {
        return;
      }
      const long int from = cu.strandFrom[s];
      const long int to = cu.strandTo[s];
      const int nBeads = cu.beadsInStrand[s];
      double dist = 0.0;

      if (from >= 0 && to >= 0) {
        if (from != to) {
          const size_t fromIdx = static_cast<size_t>(from);
          const size_t toIdx = static_cast<size_t>(to);
          const Eigen::Vector3d rFrom(
            cu.xlinkX[fromIdx], cu.xlinkY[fromIdx], cu.xlinkZ[fromIdx]);
          const Eigen::Vector3d rTo(
            cu.xlinkX[toIdx], cu.xlinkY[toIdx], cu.xlinkZ[toIdx]);
          Eigen::Vector3d delta = rTo - rFrom;
          box.handlePBC(delta);
          dist = delta.norm();
        }
      } else if (from >= 0 || to >= 0) {
        if (nBeads >= 1) {
          const size_t anchor = static_cast<size_t>(from >= 0 ? from : to);
          const Eigen::Vector3d rAnchor(
            cu.xlinkX[anchor], cu.xlinkY[anchor], cu.xlinkZ[anchor]);
          const Eigen::VectorXd coords = pylimer_tools::topo::
            entanglement_detection::sampleStrandBeadsOnDemand(
              box, cu, s, seeds[s], nMcSteps, equilibrationMode);
          Eigen::Vector3d eeVec = coords.segment<3>(0) - rAnchor;
          box.handlePBC(eeVec);
          for (int i = 0; i < nBeads - 1; ++i) {
            Eigen::Vector3d step =
              coords.segment<3>(3 * (i + 1)) - coords.segment<3>(3 * i);
            box.handlePBC(step);
            eeVec += step;
          }
          dist = eeVec.norm();
        }
      } else {
        if (nBeads >= 2) {
          const Eigen::VectorXd coords = pylimer_tools::topo::
            entanglement_detection::sampleStrandBeadsOnDemand(
              box, cu, s, seeds[s], nMcSteps, equilibrationMode);
          Eigen::Vector3d eeVec = Eigen::Vector3d::Zero();
          for (int i = 0; i < nBeads - 1; ++i) {
            Eigen::Vector3d step =
              coords.segment<3>(3 * (i + 1)) - coords.segment<3>(3 * i);
            box.handlePBC(step);
            eeVec += step;
          }
          dist = eeVec.norm();
        }
      }

      distances[s] = dist;
    });
  }
  exceptionGuard.rethrowIfException();

  return summarizeEndToEndDistances(distances);
}

std::map<int, int>
countAtomTypes(const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu)
{
  validateCrosslinkerUniverse(cu);
  std::map<int, int> counts;
  for (const int xlinkType : cu.xlinkTypes) {
    counts[xlinkType] += 1;
  }
  const size_t nStrands = cu.beadsInStrand.size();
  for (size_t s = 0; s < nStrands; ++s) {
    const int nBeads = cu.beadsInStrand[s];
    if (nBeads > 0) {
      counts[cu.strandBeadType[s]] += nBeads;
    }
  }
  return counts;
}

std::map<int, size_t>
countAtomsByDegree(const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu)
{
  validateCrosslinkerUniverse(cu);
  std::map<int, size_t> degreeCounts;
  const size_t nCrosslinks = cu.xlinkTypes.size();
  std::vector<int> xlinkDegrees(nCrosslinks, 0);

  const size_t nStrands = cu.strandFrom.size();
  for (size_t s = 0; s < nStrands; ++s) {
    const long int from = cu.strandFrom[s];
    const long int to = cu.strandTo[s];
    const int nBeads = cu.beadsInStrand[s];

    if (from >= 0 && to >= 0) {
      if (!(nBeads == 0 && from == to)) {
        xlinkDegrees[static_cast<size_t>(from)] += 1;
        xlinkDegrees[static_cast<size_t>(to)] += 1;
      }
      if (nBeads > 0) {
        degreeCounts[2] += static_cast<size_t>(nBeads);
      }
    } else if (from >= 0 || to >= 0) {
      const size_t anchor = static_cast<size_t>(from >= 0 ? from : to);
      if (nBeads >= 1) {
        xlinkDegrees[anchor] += 1;
        degreeCounts[1] += 1;
        if (nBeads > 1) {
          degreeCounts[2] += static_cast<size_t>(nBeads - 1);
        }
      }
    } else {
      if (nBeads == 1) {
        degreeCounts[0] += 1;
      } else if (nBeads >= 2) {
        degreeCounts[1] += 2;
        if (nBeads > 2) {
          degreeCounts[2] += static_cast<size_t>(nBeads - 2);
        }
      }
    }
  }

  for (size_t i = 0; i < nCrosslinks; ++i) {
    degreeCounts[xlinkDegrees[i]] += 1;
  }
  return degreeCounts;
}

std::map<int, double>
determineEffectiveFunctionalityPerType(
  const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu)
{
  std::map<int, double> degreeSumByType;
  std::map<int, int> countByType = countAtomTypes(cu);
  for (const auto& [type, count] : countByType) {
    degreeSumByType[type] = 0.0;
  }

  const size_t nCrosslinks = cu.xlinkTypes.size();
  std::vector<int> xlinkDegrees(nCrosslinks, 0);

  const size_t nStrands = cu.strandFrom.size();
  for (size_t s = 0; s < nStrands; ++s) {
    const long int from = cu.strandFrom[s];
    const long int to = cu.strandTo[s];
    const int nBeads = cu.beadsInStrand[s];
    const int beadType = cu.strandBeadType[s];

    if (from >= 0 && to >= 0) {
      if (!(nBeads == 0 && from == to)) {
        xlinkDegrees[static_cast<size_t>(from)] += 1;
        xlinkDegrees[static_cast<size_t>(to)] += 1;
      }
      if (nBeads > 0) {
        degreeSumByType[beadType] += static_cast<double>(2 * nBeads);
      }
    } else if (from >= 0 || to >= 0) {
      const size_t anchor = static_cast<size_t>(from >= 0 ? from : to);
      if (nBeads >= 1) {
        xlinkDegrees[anchor] += 1;
        degreeSumByType[beadType] += static_cast<double>(1 + 2 * (nBeads - 1));
      }
    } else {
      if (nBeads >= 2) {
        degreeSumByType[beadType] += static_cast<double>(2 + 2 * (nBeads - 2));
      }
    }
  }

  for (size_t i = 0; i < nCrosslinks; ++i) {
    degreeSumByType[cu.xlinkTypes[i]] += static_cast<double>(xlinkDegrees[i]);
  }

  for (const auto& [type, count] : countByType) {
    if (count > 0) {
      degreeSumByType[type] /= static_cast<double>(count);
    }
  }
  return degreeSumByType;
}

std::vector<int>
computeStrandBondCounts(const pylimer_tools::sim::mehp::CrosslinkerUniverse& cu,
                        const StrandCategory category)
{
  validateCrosslinkerUniverse(cu);
  std::vector<int> bondCounts;
  const size_t nStrands = cu.strandFrom.size();
  bondCounts.reserve(nStrands);

  for (size_t s = 0; s < nStrands; ++s) {
    if (!isStrandInCategory(cu, s, category)) {
      continue;
    }
    const long int from = cu.strandFrom[s];
    const long int to = cu.strandTo[s];
    const int nBeads = cu.beadsInStrand[s];
    if (from >= 0 && to >= 0) {
      bondCounts.push_back(nBeads + 1);
    } else if (from >= 0 || to >= 0) {
      bondCounts.push_back(nBeads);
    } else {
      bondCounts.push_back(std::max(0, nBeads - 1));
    }
  }
  return bondCounts;
}

} // namespace pylimer_tools::utils
