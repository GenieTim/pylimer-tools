#pragma once

#include "TopologyCalc.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace pylimer_tools::topo {

/**
 * @brief Inclusive integer lattice-shift bounds `(nx, ny, nz)` whose periodic
 *        copy of one bounding box can overlap another bounding box.
 */
struct PeriodicShiftRange
{
  long int nxMin = 0;
  long int nxMax = 0;
  long int nyMin = 0;
  long int nyMax = 0;
  long int nzMin = 0;
  long int nzMax = 0;
};

/**
 * @brief Compute the apex-perturbation magnitude scaled to a loop's bounding
 *        box diagonal.
 */
[[nodiscard]] inline double
computeFanShiftMag(const Eigen::Vector3d& aabbMin,
                   const Eigen::Vector3d& aabbMax)
{
  return std::max(1e-5 * 0.5 * (aabbMax - aabbMin).norm(), 1e-5);
}

/**
 * @brief Test whether two 3D axis-aligned bounding boxes overlap within @p pad.
 */
[[nodiscard]] inline bool
aabbOverlaps(const Eigen::Vector3d& minA,
             const Eigen::Vector3d& maxA,
             const Eigen::Vector3d& minB,
             const Eigen::Vector3d& maxB,
             const double pad)
{
  return !((maxA.array() + pad < minB.array()).any() ||
           (maxB.array() + pad < minA.array()).any());
}

/**
 * @brief Whether two periodic images of the same point coincide, given the
 *        displacement between them, i.e., a lattice vector up to rounding.
 */
[[nodiscard]] inline bool
isSameLatticeImage(const Eigen::Matrix3d& HInv,
                   const Eigen::Vector3d& displacement)
{
  return ((HInv * displacement).array().abs() < 0.5).all();
}

/**
 * @brief Enumerate integer lattice shifts `(nx, ny, nz)` such that
 *        `[minB, maxB] + H * (nx, ny, nz)` may overlap `[minA, maxA]` expanded
 *        by @p pad.
 */
[[nodiscard]] inline PeriodicShiftRange
computePeriodicShiftRange(const Eigen::Vector3d& minA,
                          const Eigen::Vector3d& maxA,
                          const Eigen::Vector3d& minB,
                          const Eigen::Vector3d& maxB,
                          const Eigen::Matrix3d& HInv,
                          const Eigen::Matrix3d& absHInv,
                          const double pad)
{
  const Eigen::Vector3d diffMin = (minA - maxB).array() - pad;
  const Eigen::Vector3d diffMax = (maxA - minB).array() + pad;
  const Eigen::Vector3d diffCenter = 0.5 * (diffMin + diffMax);
  const Eigen::Vector3d diffHalf = 0.5 * (diffMax - diffMin);
  const Eigen::Vector3d fracCenter = HInv * diffCenter;
  const Eigen::Vector3d fracHalf = absHInv * diffHalf;

  return PeriodicShiftRange{
    static_cast<long int>(std::floor(fracCenter[0] - fracHalf[0] - 1e-6)),
    static_cast<long int>(std::ceil(fracCenter[0] + fracHalf[0] + 1e-6)),
    static_cast<long int>(std::floor(fracCenter[1] - fracHalf[1] - 1e-6)),
    static_cast<long int>(std::ceil(fracCenter[1] + fracHalf[1] + 1e-6)),
    static_cast<long int>(std::floor(fracCenter[2] - fracHalf[2] - 1e-6)),
    static_cast<long int>(std::ceil(fracCenter[2] + fracHalf[2] + 1e-6))
  };
}

/**
 * @brief Compute half-open polygon segment index ranges `[begin, end)` for each
 *        contiguous strand stored in a cycle polygon.
 */
[[nodiscard]] inline std::vector<std::pair<size_t, size_t>>
computeSubFanSegRanges(const std::vector<size_t>& segStrandIdx,
                       const size_t nStrands)
{
  std::vector<std::pair<size_t, size_t>> ranges(nStrands, { 0, 0 });
  for (size_t i = 0; i < segStrandIdx.size(); ++i) {
    const size_t k = segStrandIdx[i];
    if (ranges[k].second == 0 && ranges[k].first == 0 && i > 0) {
      ranges[k].first = i;
    }
    ranges[k].second = i + 1;
  }
  return ranges;
}

/**
 * @brief Result of evaluating a triangulated fan disk using up to five
 *        deterministic interior-apex perturbations to minimize boundary grazes.
 */
template<typename HitT>
struct FanEvalResult
{
  std::vector<HitT> hits;
  int netLk = 0;
  size_t firstAttemptUnsignedCount = 0;
  size_t grazeCount = std::numeric_limits<size_t>::max();
};

/**
 * @brief Evaluate @p evalApex across the 5 deterministic interior-apex
 *        perturbations around @p diskCentroid, stopping early on the first
 *        zero-graze evaluation and otherwise keeping the minimum-graze result.
 *
 * @p evalApex must have signature:
 *   `void(const Eigen::Vector3d& apex, std::vector<HitT>& outHits, int&
 * outNetLk, size_t& outUnsignedCount, size_t& outGrazeCount)`
 */
template<typename HitT, typename EvalApexFn>
[[nodiscard]] inline FanEvalResult<HitT>
evaluateFanWithPerturbations(const Eigen::Vector3d& diskCentroid,
                             const double shiftMag,
                             EvalApexFn&& evalApex)
{
  const std::array<Eigen::Vector3d, 5>& apexDirs = getFanApexPerturbationDirs();
  FanEvalResult<HitT> best;

  for (size_t attempt = 0; attempt < apexDirs.size(); ++attempt) {
    const Eigen::Vector3d apex = diskCentroid + shiftMag * apexDirs[attempt];
    std::vector<HitT> hits;
    int netLk = 0;
    size_t unsignedCount = 0;
    size_t grazeCount = 0;
    evalApex(apex, hits, netLk, unsignedCount, grazeCount);

    if (attempt == 0) {
      best.firstAttemptUnsignedCount = unsignedCount;
    }
    if (grazeCount == 0) {
      best.hits = std::move(hits);
      best.netLk = netLk;
      best.grazeCount = 0;
      break;
    }
    if (grazeCount < best.grazeCount) {
      best.hits = std::move(hits);
      best.netLk = netLk;
      best.grazeCount = grazeCount;
    }
  }

  return best;
}

/**
 * @brief AABB-culled signed intersection test between one fan triangle
 *        `(apex, v0, v1)` and a segment `(q0, q1)`.
 */
[[nodiscard]] inline bool
evaluateFanTriangleVsSegment(const Eigen::Vector3d& apex,
                             const Eigen::Vector3d& v0,
                             const Eigen::Vector3d& v1,
                             const Eigen::Vector3d& q0,
                             const Eigen::Vector3d& q1,
                             const Eigen::Vector3d& triMin,
                             const Eigen::Vector3d& triMax,
                             Eigen::Vector3d& outHitPt,
                             int& outSign,
                             bool& outGrazed,
                             const double eps = 1e-8)
{
  const Eigen::Vector3d segMin = q0.cwiseMin(q1);
  const Eigen::Vector3d segMax = q0.cwiseMax(q1);
  if (!aabbOverlaps(triMin, triMax, segMin, segMax, 1e-6)) {
    outSign = 0;
    outGrazed = false;
    return false;
  }
  return segmentIntersectsTriangleSigned(
    q0, q1, apex, v0, v1, outHitPt, outSign, outGrazed, eps);
}

/**
 * @brief Cancel opposite-sign hit pairs by greedily removing the nearest
 *        majority-sign hit to each minority-sign hit in Euclidean distance.
 */
template<typename HitT, typename GetPtFn, typename GetSignFn>
[[nodiscard]] inline std::vector<HitT>
cancelOppositeSignHits(const std::vector<HitT>& hits,
                       const int netLk,
                       GetPtFn&& getPt,
                       GetSignFn&& getSign)
{
  if (netLk == 0) {
    return {};
  }

  const int targetSign = (netLk > 0) ? 1 : -1;
  std::vector<HitT> majorityHits;
  std::vector<HitT> minorityHits;
  for (const HitT& hit : hits) {
    if (getSign(hit) == targetSign) {
      majorityHits.push_back(hit);
    } else {
      minorityHits.push_back(hit);
    }
  }

  for (const HitT& minHit : minorityHits) {
    if (majorityHits.empty()) {
      break;
    }
    const Eigen::Vector3d minPt = getPt(minHit);
    size_t closestIdx = 0;
    double closestDistSq = std::numeric_limits<double>::infinity();
    for (size_t k = 0; k < majorityHits.size(); ++k) {
      const double dSq = (getPt(majorityHits[k]) - minPt).squaredNorm();
      if (dSq < closestDistSq) {
        closestDistSq = dSq;
        closestIdx = k;
      }
    }
    majorityHits.erase(majorityHits.begin() +
                       static_cast<std::ptrdiff_t>(closestIdx));
  }

  return majorityHits;
}

} // namespace pylimer_tools::topo
