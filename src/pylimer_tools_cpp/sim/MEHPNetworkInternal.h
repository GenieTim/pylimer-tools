#ifndef MEHP_NETWORK_INTERNAL_H
#define MEHP_NETWORK_INTERNAL_H

#include "../entities/Box.h"
#include "MEHPForceEvaluator.h"
#include "MEHPNetwork.h"
#include <Eigen/Core>
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace pylimer_tools::sim::mehp::detail {

/**
 * @brief Synchronize box geometry fields (`box`, `L`, `boxHalfs`, `vol`).
 */
inline void
populateBoxMetadata(MEHPNetwork& net, const pylimer_tools::entities::Box& box)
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
 * @brief Compute clamped inverse contour length `1 / N_part` for spring @p
 * sE.
 */
inline double
computeSpringStiffness(const MEHPNetwork& net,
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
 * @brief Whether the contour lengths of partial springs are to be clamped for
 * energies, forces and stresses. Custom evaluators never are bypassed.
 */
[[nodiscard]] inline bool
usesClampedContourLengths(const MEHPForceEvaluator* const forceEvaluator,
                          const double oneOverSpringPartitionUpperLimit)
{
  return oneOverSpringPartitionUpperLimit > 0.0 &&
         dynamic_cast<const HookeanForceEvaluator*>(forceEvaluator) != nullptr;
}

/** @brief Hookean energy of all springs with clamped contour lengths. */
[[nodiscard]] inline double
computeClampedHookeanEnergy(const MEHPNetwork& net,
                            const Eigen::VectorXd& springVectors,
                            const double kappa,
                            const double oneOverSpringPartitionUpperLimit)
{
  double weightedSquaredLengths = 0.0;
  for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
       ++s) {
    weightedSquaredLengths +=
      springVectors.segment<3>(3 * s).squaredNorm() *
      computeSpringStiffness(net, s, oneOverSpringPartitionUpperLimit);
  }
  return 0.5 * kappa * weightedSquaredLengths;
}

/**
 * @brief Sum the forces of Hookean springs with clamped contour lengths for
 * each link.
 *
 * @param forces Overwritten by the forces (`3 * nrOfLinks`)
 */
void
computeClampedHookeanForces(const MEHPNetwork& net,
                            const Eigen::VectorXd& u,
                            double kappa,
                            bool is2D,
                            double oneOverSpringPartitionUpperLimit,
                            Eigen::VectorXd& forces);

/**
 * @brief Recompute `strandContourLength[strandIdx]` and all constituent
 * `springPartitions` from the current `springContourLength` values.
 */
inline void
recomputeStrandPartitionsFromContourLengths(MEHPNetwork& net,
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
inline size_t
getNrOfInteriorAtoms(const MEHPNetwork& net, const size_t strandIdx)
{
  return static_cast<size_t>(std::max(
    0LL,
    std::llround(net.strandContourLength[static_cast<Eigen::Index>(strandIdx)] -
                 1.0)));
}

/**
 * @brief Magnitude up to which the entries of the right-hand side of the force
 * balance are mere round-off, i.e., up to which the links collapse to a point.
 *
 * @param maxDiagonal Largest entry on the diagonal of the system matrix
 * @param coordinateScale Magnitude of the link coordinates
 */
[[nodiscard]] inline double
computeZeroRhsTolerance(const double maxDiagonal,
                        const double coordinateScale = 1.0)
{
  const double scale = maxDiagonal * std::max(1.0, coordinateScale);
  return (scale > 0.0 && std::isfinite(scale)) ? (1e-15 * scale) : 0.0;
}

/** @brief Largest absolute entry, or zero if there is none. */
template<typename Derived>
[[nodiscard]] double
maxAbsCoeffOrZero(const Eigen::DenseBase<Derived>& values)
{
  return values.size() > 0 ? values.derived().cwiseAbs().maxCoeff() : 0.0;
}

/**
 * @brief Whether all entries are finite and at most `zeroRhsTol` in magnitude.
 */
template<typename Derived>
[[nodiscard]] bool
isEffectivelyZeroRhs(const Eigen::MatrixBase<Derived>& rhs,
                     const double zeroRhsTol)
{
  return rhs.allFinite() && !(rhs.array().abs() > zeroRhsTol).any();
}

/**
 * @brief Merge `removedSpringIdx` into `keptSpringIdx` around `linkToReduce`
 * without shrinking array capacities (`removedSpringIdx` is detached with
 * `-1` indices ready for `removeSprings`).
 */
void
mergeTwoSpringsWithoutRemoval(MEHPNetwork& net,
                              const Eigen::VectorXd& u,
                              const size_t removedSpringIdx,
                              const size_t keptSpringIdx,
                              const size_t linkToReduce,
                              const bool is2D = false);

} // namespace pylimer_tools::sim::mehp::detail

#endif // MEHP_NETWORK_INTERNAL_H
