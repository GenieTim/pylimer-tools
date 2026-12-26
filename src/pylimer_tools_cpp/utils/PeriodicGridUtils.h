#pragma once

#include "../entities/Box.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace pylimer_tools::utils {

/**
 * @brief Compute safe 3D periodic grid dimensions bounded by `maxCells`.
 */
[[nodiscard]] inline std::array<size_t, 3>
computePeriodicGridDims(const Eigen::Array3d& perpL,
                        const double targetCellSize,
                        const size_t maxCells) noexcept
{
  const size_t safeMaxCells = std::max<size_t>(1, maxCells);
  const double maxCellsD = static_cast<double>(safeMaxCells);

  Eigen::Array3d rawBuckets = Eigen::Array3d::Ones();
  for (Eigen::Index d = 0; d < 3; ++d) {
    const double ratio =
      (targetCellSize > 0.0) ? (perpL[d] / targetCellSize) : maxCellsD;
    rawBuckets[d] = (std::isfinite(ratio) && ratio >= 1.0)
                      ? std::floor(ratio)
                      : (ratio < 1.0 ? 1.0 : maxCellsD);
  }

  const double rawProd = rawBuckets[0] * rawBuckets[1] * rawBuckets[2];
  if (!std::isfinite(rawProd) || rawProd > maxCellsD ||
      (rawBuckets > maxCellsD).any()) {
    const Eigen::Array3d logL = perpL.max(1e-12).log();
    const double meanLogL = logL.mean();
    const double targetPerAxis = std::cbrt(maxCellsD);
    for (Eigen::Index d = 0; d < 3; ++d) {
      const double scaled = std::isfinite(rawProd)
                              ? (rawBuckets[d] / std::cbrt(rawProd / maxCellsD))
                              : (targetPerAxis * std::exp(logL[d] - meanLogL));
      rawBuckets[d] = std::clamp(std::floor(scaled), 1.0, maxCellsD);
    }
  }

  std::array<size_t, 3> dims = {
    std::max<size_t>(1, static_cast<size_t>(rawBuckets[0])),
    std::max<size_t>(1, static_cast<size_t>(rawBuckets[1])),
    std::max<size_t>(1, static_cast<size_t>(rawBuckets[2]))
  };

  while (dims[0] > safeMaxCells / dims[1] ||
         (dims[0] * dims[1]) > safeMaxCells / dims[2]) {
    size_t maxAxis = 0;
    if (dims[1] > dims[maxAxis]) {
      maxAxis = 1;
    }
    if (dims[2] > dims[maxAxis]) {
      maxAxis = 2;
    }
    if (dims[maxAxis] <= 1) {
      break;
    }
    const size_t axisA = (maxAxis + 1) % 3;
    const size_t axisB = (maxAxis + 2) % 3;
    if (dims[axisA] <= safeMaxCells / dims[axisB]) {
      const size_t otherProd = dims[axisA] * dims[axisB];
      const size_t bound = std::max<size_t>(1, safeMaxCells / otherProd);
      if (dims[maxAxis] > 2 * bound && dims[maxAxis] > 64) {
        dims[maxAxis] = std::max<size_t>(1, dims[maxAxis] / 2);
      } else {
        dims[maxAxis] -= 1;
      }
    } else {
      dims[maxAxis] = std::max<size_t>(1, dims[maxAxis] / 2);
    }
  }

  return dims;
}

/**
 * @brief Whether a stencil of half-width @p halfSpan covers the whole periodic
 *        axis of @p nCells cells (so every cell must be visited exactly once).
 */
[[nodiscard]] constexpr bool
isFullStencilAxis(const long int halfSpan, const long int nCells) noexcept
{
  return 2 * halfSpan + 1 >= nCells;
}

struct PeriodicStencilSpan
{
  std::array<long int, 3> halfSpan{ 1, 1, 1 };
  std::array<bool, 3> fullAxis{ false, false, false };
};

/**
 * @brief Compute per-axis periodic stencil half-spans and full-axis flags
 *        for a given cutoff and perpendicular grid dimensions.
 */
[[nodiscard]] inline PeriodicStencilSpan
computePeriodicStencilSpan(const Eigen::Array3d& perpL,
                           const std::array<size_t, 3>& dims,
                           const double cutoff) noexcept
{
  PeriodicStencilSpan span;
  for (size_t d = 0; d < 3; ++d) {
    const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
    const long int nB = static_cast<long int>(dims[d]);
    const double bucketWidth = perpL[dIdx] / static_cast<double>(dims[d]);
    const double neededCells = std::ceil(cutoff / bucketWidth);
    const double maxCellsD = static_cast<double>(dims[d]);
    long int hs = 1;
    if (!std::isfinite(neededCells) || neededCells >= maxCellsD) {
      hs = nB;
    } else {
      hs = static_cast<long int>(neededCells);
      if (std::fma(static_cast<double>(hs), bucketWidth, -cutoff) < 0.0 &&
          hs < nB) {
        hs += 1;
      }
      hs = std::max<long int>(1, hs);
    }
    span.halfSpan[d] = hs;
    span.fullAxis[d] = isFullStencilAxis(hs, nB);
  }
  return span;
}

/**
 * @brief Wrap an integer cell index into `[0, n)` with fast neighbor branches.
 */
[[nodiscard]] inline size_t
wrapCellIndex(const long int idx, const size_t n) noexcept
{
  if (n <= 1) {
    return 0;
  }
  const long int m = static_cast<long int>(n);
  if (idx >= 0 && idx < m) {
    return static_cast<size_t>(idx);
  }
  if (idx >= -m && idx < 0) {
    return static_cast<size_t>(idx + m);
  }
  if (idx >= m && (idx - m) < m) {
    return static_cast<size_t>(idx - m);
  }
  const long int rem = idx % m;
  return static_cast<size_t>(rem < 0 ? rem + m : rem);
}

/**
 * @brief Wrap a fractional coordinate into `[0.0, 1.0)`, guarding against 1.0
 *        due to floating-point rounding on negative sub-ulp values.
 */
[[nodiscard]] inline double
wrapUnitInterval(double f) noexcept
{
  f -= std::floor(f);
  return (f >= 1.0 || f < 0.0) ? 0.0 : f;
}

/**
 * @brief Wrap a coordinate relative to `origin` into `[0.0, L)`.
 */
[[nodiscard]] inline double
wrapPeriodicCoord(const double x,
                  const double origin,
                  const double L,
                  const double invL) noexcept
{
  double w = x - origin;
  w -= L * std::floor(w * invL);
  return (w >= L || w < 0.0) ? 0.0 : w;
}

struct AxisCellRange
{
  std::array<long int, 3> lo{};
  std::array<long int, 3> hi{};
  std::array<bool, 3> fullAxis{};
};

/**
 * @brief Compute per-axis cell index ranges `[lo, hi]` covering
 *        `[rel - halfExtents, rel + halfExtents]` along perpendicular normals.
 */
[[nodiscard]] inline AxisCellRange
computeNormalExtentCellRange(const Eigen::Vector3d& rel,
                             const Eigen::Vector3d& halfExtents,
                             const Eigen::Array3d& perpL,
                             const Eigen::Array3d& cellWidth,
                             const std::array<size_t, 3>& nCells,
                             const bool useFmaGuard,
                             const bool collapseFullAxis = true) noexcept
{
  AxisCellRange range;
  for (size_t d = 0; d < 3; ++d) {
    const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
    const long int nB = static_cast<long int>(nCells[d]);
    if (collapseFullAxis && (!std::isfinite(halfExtents[dIdx]) ||
                             2.0 * halfExtents[dIdx] >= perpL[dIdx])) {
      range.lo[d] = 0;
      range.hi[d] = nB - 1;
      range.fullAxis[d] = true;
      continue;
    }

    long int minIdx = static_cast<long int>(
      std::floor((rel[dIdx] - halfExtents[dIdx]) / cellWidth[dIdx]));
    if (useFmaGuard &&
        std::fma(-static_cast<double>(minIdx), cellWidth[dIdx], rel[dIdx]) <
          halfExtents[dIdx]) {
      minIdx -= 1;
    }

    long int maxIdx = static_cast<long int>(
      std::floor((rel[dIdx] + halfExtents[dIdx]) / cellWidth[dIdx]));
    if (useFmaGuard &&
        std::fma(static_cast<double>(maxIdx + 1), cellWidth[dIdx], -rel[dIdx]) <
          halfExtents[dIdx]) {
      maxIdx += 1;
    }

    if (collapseFullAxis && (maxIdx - minIdx + 1 >= nB)) {
      range.lo[d] = 0;
      range.hi[d] = nB - 1;
      range.fullAxis[d] = true;
    } else {
      range.lo[d] = minIdx;
      range.hi[d] = maxIdx;
      range.fullAxis[d] = false;
    }
  }
  return range;
}

/**
 * @brief Cached periodic 3D grid geometry using X-fastest flat indexing.
 */
struct PeriodicGridGeometry
{
  Eigen::Vector3d origin = Eigen::Vector3d::Zero();
  Eigen::Matrix3d HredInv = Eigen::Matrix3d::Identity();
  Eigen::Array3d perpL = Eigen::Array3d::Ones();
  std::array<size_t, 3> nCells = { 1, 1, 1 };
  size_t totalCells = 1;
  Eigen::Array3d cellWidth = Eigen::Array3d::Ones();
  Eigen::Array3d nCellsD = Eigen::Array3d::Ones();
  Eigen::Array3d invL = Eigen::Array3d::Ones();
  Eigen::Array3d invCellWidth = Eigen::Array3d::Ones();
  bool isOrthogonal = true;

  PeriodicGridGeometry() = default;

  PeriodicGridGeometry(const pylimer_tools::entities::Box& box,
                       const std::array<size_t, 3>& cellDims) noexcept
    : origin(box.getOrigin())
    , HredInv(box.getReducedInverseCellMatrix())
    , perpL(box.getReducedPerpendicularThicknesses())
    , nCells({ std::max<size_t>(1, cellDims[0]),
               std::max<size_t>(1, cellDims[1]),
               std::max<size_t>(1, cellDims[2]) })
    , totalCells(this->nCells[0] * this->nCells[1] * this->nCells[2])
    , cellWidth(Eigen::Array3d::Ones())
    , nCellsD(static_cast<double>(this->nCells[0]),
              static_cast<double>(this->nCells[1]),
              static_cast<double>(this->nCells[2]))
    , invL(Eigen::Array3d::Ones())
    , invCellWidth(Eigen::Array3d::Ones())
    , isOrthogonal(box.isOrthogonal())
  {
    const Eigen::Array3d boxL = box.getL();
    this->invL = Eigen::Array3d(1.0 / boxL[0], 1.0 / boxL[1], 1.0 / boxL[2]);
    this->cellWidth = this->perpL / this->nCellsD;
    this->invCellWidth = this->nCellsD * (1.0 / this->perpL);
  }

  [[nodiscard]] size_t flatIndex(const size_t x,
                                 const size_t y,
                                 const size_t z) const noexcept
  {
    return x + (y + z * this->nCells[1]) * this->nCells[0];
  }

  [[nodiscard]] Eigen::Array3d wrappedFractional(
    const Eigen::Vector3d& pos) const noexcept
  {
    const Eigen::Array3d raw = (this->HredInv * (pos - this->origin)).array();
    return Eigen::Array3d(wrapUnitInterval(raw[0]),
                          wrapUnitInterval(raw[1]),
                          wrapUnitInterval(raw[2]));
  }

  [[nodiscard]] size_t cellIndexTriclinic(
    const Eigen::Vector3d& pos) const noexcept
  {
    const Eigen::Array3d frac = this->wrappedFractional(pos);
    std::array<size_t, 3> t{};
    for (size_t d = 0; d < 3; ++d) {
      const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
      const long int raw =
        static_cast<long int>(std::floor(frac[dIdx] * this->nCellsD[dIdx]));
      t[d] = static_cast<size_t>(std::clamp<long int>(
        raw, 0, static_cast<long int>(this->nCells[d]) - 1));
    }
    return this->flatIndex(t[0], t[1], t[2]);
  }

  [[nodiscard]] size_t cellIndexFromWrappedOrthogonal(
    const double wx,
    const double wy,
    const double wz) const noexcept
  {
    const size_t ix = std::min<size_t>(
      static_cast<size_t>(wx * this->invCellWidth[0]), this->nCells[0] - 1);
    const size_t iy = std::min<size_t>(
      static_cast<size_t>(wy * this->invCellWidth[1]), this->nCells[1] - 1);
    const size_t iz = std::min<size_t>(
      static_cast<size_t>(wz * this->invCellWidth[2]), this->nCells[2] - 1);
    return this->flatIndex(ix, iy, iz);
  }

  [[nodiscard]] size_t cellIndexOrthogonal(const double x,
                                           const double y,
                                           const double z) const noexcept
  {
    const double fx = wrapUnitInterval((x - this->origin[0]) * this->invL[0]);
    const double fy = wrapUnitInterval((y - this->origin[1]) * this->invL[1]);
    const double fz = wrapUnitInterval((z - this->origin[2]) * this->invL[2]);
    const size_t ix = std::min<size_t>(
      static_cast<size_t>(fx * this->nCellsD[0]), this->nCells[0] - 1);
    const size_t iy = std::min<size_t>(
      static_cast<size_t>(fy * this->nCellsD[1]), this->nCells[1] - 1);
    const size_t iz = std::min<size_t>(
      static_cast<size_t>(fz * this->nCellsD[2]), this->nCells[2] - 1);
    return this->flatIndex(ix, iy, iz);
  }

  [[nodiscard]] AxisCellRange fractionalCellRange(
    const Eigen::Vector3d& fracCenter,
    const Eigen::Vector3d& fracHalf) const noexcept
  {
    AxisCellRange range;
    for (size_t d = 0; d < 3; ++d) {
      const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
      const long int nB = static_cast<long int>(this->nCells[d]);
      if (!std::isfinite(fracHalf[dIdx]) || 2.0 * fracHalf[dIdx] >= 1.0) {
        range.lo[d] = 0;
        range.hi[d] = nB - 1;
        range.fullAxis[d] = true;
        continue;
      }
      const double nCd = this->nCellsD[dIdx];
      const long int minIdx = static_cast<long int>(
        std::floor((fracCenter[dIdx] - fracHalf[dIdx]) * nCd));
      const long int maxIdx = static_cast<long int>(
        std::floor((fracCenter[dIdx] + fracHalf[dIdx]) * nCd));
      if (maxIdx - minIdx + 1 >= nB) {
        range.lo[d] = 0;
        range.hi[d] = nB - 1;
        range.fullAxis[d] = true;
      } else {
        range.lo[d] = minIdx;
        range.hi[d] = maxIdx;
        range.fullAxis[d] = false;
      }
    }
    return range;
  }

  [[nodiscard]] AxisCellRange normalExtentCellRange(
    const Eigen::Vector3d& rel,
    const Eigen::Vector3d& halfExtents,
    const bool useFmaGuard,
    const bool collapseFullAxis = true) const noexcept
  {
    return computeNormalExtentCellRange(rel,
                                        halfExtents,
                                        this->perpL,
                                        this->cellWidth,
                                        this->nCells,
                                        useFmaGuard,
                                        collapseFullAxis);
  }
};

}
