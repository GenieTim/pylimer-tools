#include "EigenNeighbourList.h"
#include "../utils/StringUtils.h"
#include "../utils/utilityMacros.h"
#include "Box.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

namespace pylimer_tools {
namespace entities {
  EigenNeighbourList::EigenNeighbourList(
    const Eigen::Ref<const Eigen::VectorXd>& coordinates,
    const Box& boxGeometry,
    const double cutoffDistance,
    const double scalingParam)
  {
    this->initialize(coordinates, boxGeometry, cutoffDistance, scalingParam);
  }

  bool EigenNeighbourList::operator==(const EigenNeighbourList& other) const
  {
    if (!APPROX_EQUAL(cutoff, other.cutoff, 1e-12) ||
        !APPROX_EQUAL(scalingFactor, other.scalingFactor, 1e-12) ||
        !APPROX_EQUAL(actualCutoff, other.actualCutoff, 1e-12) ||
        totalNrOfBuckets != other.totalNrOfBuckets || box != other.box) {
      return false;
    }

    if (!bucketWidths.isApprox(other.bucketWidths) ||
        (nrOfBuckets != other.nrOfBuckets).any() ||
        (defaultHalfSpan != other.defaultHalfSpan).any()) {
      return false;
    }

    return flatBuckets == other.flatBuckets &&
           bucketOffsets == other.bucketOffsets;
  }

  bool EigenNeighbourList::operator!=(const EigenNeighbourList& other) const
  {
    return !(*this == other);
  }

  void EigenNeighbourList::initialize(
    const Eigen::Ref<const Eigen::VectorXd>& coordinates,
    const Box& newBox,
    const double newCutoff,
    const double newScalingFactor)
  {
    INVALIDARG_EXP_IFN(std::isfinite(newCutoff) && newCutoff > 0.0,
                       "Cutoff must be finite and larger than zero");
    INVALIDARG_EXP_IFN(std::isfinite(newScalingFactor) &&
                         newScalingFactor > 0.0,
                       "Scaling factor must be finite and larger than zero");
    INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                       "Coordinates must be in three");

    constexpr size_t maxAllowedBuckets = 2000000;
    constexpr double maxBucketsD = static_cast<double>(maxAllowedBuckets);

    this->actualCutoff = newCutoff / newScalingFactor;
    this->cutoff = newCutoff;
    this->scalingFactor = newScalingFactor;
    this->box = newBox;

    const Eigen::Array3d perpL = this->box.getReducedPerpendicularThicknesses();
    Eigen::Array3d rawBuckets = Eigen::Array3d::Ones();
    for (int d = 0; d < 3; ++d) {
      const double ratio = (this->actualCutoff > 0.0)
                             ? (perpL[d] / this->actualCutoff)
                             : maxBucketsD;
      rawBuckets[d] = (std::isfinite(ratio) && ratio >= 1.0)
                        ? std::floor(ratio)
                        : (ratio < 1.0 ? 1.0 : maxBucketsD);
    }

    const double rawProd = rawBuckets[0] * rawBuckets[1] * rawBuckets[2];
    if (!std::isfinite(rawProd) || rawProd > maxBucketsD ||
        (rawBuckets > maxBucketsD).any()) {
      // Dynamically coarsen bucket grid to stay within safe memory budget
      const Eigen::Array3d logL = perpL.max(1e-12).log();
      const double meanLogL = logL.mean();
      const double targetPerAxis = std::cbrt(maxBucketsD);
      for (int d = 0; d < 3; ++d) {
        const double scaled =
          std::isfinite(rawProd)
            ? (rawBuckets[d] / std::cbrt(rawProd / maxBucketsD))
            : (targetPerAxis * std::exp(logL[d] - meanLogL));
        rawBuckets[d] = std::clamp(std::floor(scaled), 1.0, maxBucketsD);
      }
    }

    for (int d = 0; d < 3; ++d) {
      this->nrOfBuckets[d] = static_cast<long int>(rawBuckets[d]);
    }
    while (static_cast<size_t>(this->nrOfBuckets[0]) >
             maxAllowedBuckets / static_cast<size_t>(this->nrOfBuckets[1]) ||
           (static_cast<size_t>(this->nrOfBuckets[0]) *
            static_cast<size_t>(this->nrOfBuckets[1])) >
             maxAllowedBuckets / static_cast<size_t>(this->nrOfBuckets[2])) {
      Eigen::Index maxAxis = 0;
      this->nrOfBuckets.maxCoeff(&maxAxis);
      this->nrOfBuckets[maxAxis] =
        std::max<long int>(1, this->nrOfBuckets[maxAxis] - 1);
    }

    this->totalNrOfBuckets = static_cast<size_t>(this->nrOfBuckets[0]) *
                             static_cast<size_t>(this->nrOfBuckets[1]) *
                             static_cast<size_t>(this->nrOfBuckets[2]);

    this->bucketWidths = perpL / this->nrOfBuckets.cast<double>();

    for (int d = 0; d < 3; ++d) {
      const double axisCutoff = this->cutoff;
      const double neededCells = std::ceil(axisCutoff / this->bucketWidths[d]);
      const double maxCells = static_cast<double>(this->nrOfBuckets[d]);
      if (!std::isfinite(neededCells) || neededCells >= maxCells) {
        this->defaultHalfSpan[d] = this->nrOfBuckets[d];
      } else {
        long int halfSpan = static_cast<long int>(neededCells);
        if (std::fma(static_cast<double>(halfSpan),
                     this->bucketWidths[d],
                     -axisCutoff) < 0.0 &&
            halfSpan < this->nrOfBuckets[d]) {
          halfSpan += 1;
        }
        this->defaultHalfSpan[d] = std::max<long int>(1, halfSpan);
      }
    }

    this->resetCoordinates(coordinates);
  }

  void EigenNeighbourList::resetCoordinates(
    const Eigen::Ref<const Eigen::VectorXd>& newCoordinates)
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before resetting coordinates.");
    INVALIDARG_EXP_IFN(newCoordinates.size() % 3 == 0,
                       "Coordinates must be in three");
    const Eigen::Index numAtoms = newCoordinates.size() / 3;
    INVALIDARG_EXP_IFN(
      numAtoms <= static_cast<Eigen::Index>(std::numeric_limits<int>::max()),
      "Number of atoms exceeds 32-bit neighbour index limit.");
    INVALIDARG_EXP_IFN(newCoordinates.allFinite(),
                       "Coordinates must have finite entries.");

    const size_t nAtomsSz = static_cast<size_t>(numAtoms);
    this->atomBucketsScratch.resize(nAtomsSz);
    this->bucketOffsets.assign(this->totalNrOfBuckets + 1, 0);

    for (Eigen::Index i = 0; i < numAtoms; ++i) {
      const bucket_idx_t bucketIndex = this->getBucketIndexForTriplet(
        this->getBucketTripletForCoordinates(newCoordinates.segment<3>(3 * i)));
      assert(bucketIndex >= 0 &&
             static_cast<size_t>(bucketIndex) < this->totalNrOfBuckets);
      const size_t bucketU = static_cast<size_t>(bucketIndex);
      this->atomBucketsScratch[static_cast<size_t>(i)] = bucketIndex;
      this->bucketOffsets[bucketU + 1] += 1;
    }

    for (size_t b = 0; b < this->totalNrOfBuckets; ++b) {
      this->bucketOffsets[b + 1] += this->bucketOffsets[b];
    }

    this->bucketCursorScratch.assign(
      this->bucketOffsets.begin(),
      this->bucketOffsets.begin() +
        static_cast<std::ptrdiff_t>(this->totalNrOfBuckets));
    this->flatBuckets.resize(nAtomsSz);
    for (Eigen::Index i = 0; i < numAtoms; ++i) {
      const size_t bucketU =
        static_cast<size_t>(this->atomBucketsScratch[static_cast<size_t>(i)]);
      const size_t pos = this->bucketCursorScratch[bucketU]++;
      this->flatBuckets[pos] = static_cast<int>(i);
    }
  }

  bool EigenNeighbourList::checkIfCoordinatesAreCurrent(
    const Eigen::Ref<const Eigen::VectorXd>& newCoordinates) const
  {
    if (!this->isInitialized()) {
      return newCoordinates.size() == 0;
    }
    if (newCoordinates.size() % 3 != 0 || !newCoordinates.allFinite()) {
      return false;
    }
    const Eigen::Index numAtoms = newCoordinates.size() / 3;
    if (static_cast<size_t>(numAtoms) != this->flatBuckets.size() ||
        this->bucketOffsets.size() != this->totalNrOfBuckets + 1) {
      return false;
    }

    std::vector<size_t> cursor(
      this->bucketOffsets.begin(),
      this->bucketOffsets.begin() +
        static_cast<std::ptrdiff_t>(this->totalNrOfBuckets));
    for (Eigen::Index i = 0; i < numAtoms; ++i) {
      const bucket_idx_t bucketIndex = this->getBucketIndexForTriplet(
        this->getBucketTripletForCoordinates(newCoordinates.segment<3>(3 * i)));
      if (bucketIndex < 0 ||
          static_cast<size_t>(bucketIndex) >= this->totalNrOfBuckets) {
        return false;
      }
      const size_t bucketU = static_cast<size_t>(bucketIndex);
      const size_t pos = cursor[bucketU];
      if (pos >= this->bucketOffsets[bucketU + 1] ||
          this->flatBuckets[pos] != static_cast<int>(i)) {
        return false;
      }
      cursor[bucketU] = pos + 1;
    }
    return true;
  }

  void EigenNeighbourList::validateWhyNotIncluded(
    const Eigen::Ref<const Eigen::Vector3d>& sourceCoords,
    const Eigen::Ref<const Eigen::Vector3d>& targetCoords) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before validating.");
    this->validateWhyNotIncluded(sourceCoords, targetCoords, this->cutoff);
  }

  void EigenNeighbourList::validateWhyNotIncluded(
    const Eigen::Ref<const Eigen::Vector3d>& sourceCoords,
    const Eigen::Ref<const Eigen::Vector3d>& targetCoords,
    const double newCutoff) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before validating.");
    INVALIDARG_EXP_IFN(std::isfinite(newCutoff) && newCutoff > 0.0,
                       "Expected finite cutoff > 0., got " +
                         std::to_string(newCutoff) + ".");
    INVALIDARG_EXP_IFN(sourceCoords.allFinite() && targetCoords.allFinite(),
                       "Source and target coordinates must be finite.");

    const Eigen::Array3li baseTriplet =
      this->getBucketTripletForCoordinates(sourceCoords);
    const bucket_idx_t baseBucketIndex =
      this->getBucketIndexForTriplet(baseTriplet);

    const Eigen::Array3li targetTriplet =
      this->getBucketTripletForCoordinates(targetCoords);
    const bucket_idx_t targetBucketIndex =
      this->getBucketIndexForTriplet(targetTriplet);

    const bool isDefault = APPROX_EQUAL(newCutoff, this->cutoff, 1e-12);
    const BucketSpan stencil =
      isDefault ? this->computeDefaultBucketSpan(sourceCoords)
                : this->computeBucketSpanForExtents(
                    sourceCoords, this->computeQueryHalfExtents(newCutoff));

    bool foundSource = false;
    bool foundTarget = false;
    std::vector<bucket_idx_t> bucketIdxs;
    bucketIdxs.reserve(
      static_cast<size_t>(stencil.span[0] * stencil.span[1] * stencil.span[2]));

    const long int nB0 = this->nrOfBuckets[0];
    const long int nB1 = this->nrOfBuckets[1];
    const long int nB2 = this->nrOfBuckets[2];
    const long int nB0x1 = nB0 * nB1;

    for (long int kz = 0; kz < stencil.span[2]; ++kz) {
      const long int nz =
        stencil.fullAxis[2]
          ? kz
          : this->normalizeBucketIndex(stencil.start[2] + kz,
                                       static_cast<size_t>(nB2));
      for (long int ky = 0; ky < stencil.span[1]; ++ky) {
        const long int ny =
          stencil.fullAxis[1]
            ? ky
            : this->normalizeBucketIndex(stencil.start[1] + ky,
                                         static_cast<size_t>(nB1));
        for (long int kx = 0; kx < stencil.span[0]; ++kx) {
          const long int nx =
            stencil.fullAxis[0]
              ? kx
              : this->normalizeBucketIndex(stencil.start[0] + kx,
                                           static_cast<size_t>(nB0));
          const bucket_idx_t bucketIndex = nx + ny * nB0 + nz * nB0x1;
          bucketIdxs.push_back(bucketIndex);
          foundSource = foundSource || (baseBucketIndex == bucketIndex);
          foundTarget = foundTarget || (targetBucketIndex == bucketIndex);
        }
      }
    }

    if (!foundTarget || !foundSource) {
      if (isDefault) {
        std::cerr << "Used default neighbour cutoff's list" << std::endl;
      } else {
        std::cerr << "With source indices " << baseTriplet
                  << ", got stencil start " << stencil.start << " and span "
                  << stencil.span << " but not target " << targetTriplet
                  << std::endl;
      }
    }
    if (!foundSource) {
      std::cerr << "Couldn't find source bucket " << baseBucketIndex
                << " in list: "
                << pylimer_tools::utils::join(
                     bucketIdxs.begin(), bucketIdxs.end(), std::string(", "))
                << std::endl;
    }
    if (!foundTarget) {
      std::cerr << "Target bucket " << targetBucketIndex
                << " was not found in list: "
                << pylimer_tools::utils::join(
                     bucketIdxs.begin(), bucketIdxs.end(), std::string(", "))
                << std::endl;
    }
    if (foundSource && foundTarget) {
      std::cout << "Target coords should actually be included." << std::endl;
    }
  }

  Eigen::ArrayXi EigenNeighbourList::getIndicesCloseToCoordinates(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying neighbours.");
    return this->getIndicesCloseToCoordinates(coordinates, this->cutoff);
  }

  Eigen::ArrayXi EigenNeighbourList::getIndicesCloseToCoordinates(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates,
    const double newCutoff) const
  {
    Eigen::ArrayXi result = Eigen::ArrayXi(64);
    const int num =
      this->getIndicesCloseToCoordinates(result, coordinates, newCutoff);
    result.conservativeResize(num);
    return result;
  }

  long int EigenNeighbourList::getNumBinnedCoordinates() const
  {
    return static_cast<long int>(this->flatBuckets.size());
  }

  int EigenNeighbourList::getIndicesCloseToCoordinates(
    Eigen::ArrayXi& result,
    const Eigen::Ref<const Eigen::Vector3d>& coordinates) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying neighbours.");
    return this->getIndicesCloseToCoordinates(
      result, coordinates, this->cutoff, true);
  }

  template<typename SliceFn>
  void EigenNeighbourList::forEachStencilSlice(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates,
    const double upperCutoff,
    const bool isDefault,
    SliceFn&& onSlice) const
  {
    if (this->totalNrOfBuckets < 2) {
      if (this->totalNrOfBuckets == 1) {
        onSlice(size_t{ 0 }, size_t{ 1 });
      }
      return;
    }

    const BucketSpan stencil =
      isDefault ? this->computeDefaultBucketSpan(coordinates)
                : this->computeBucketSpanForExtents(
                    coordinates, this->computeQueryHalfExtents(upperCutoff));

    const long int nB0 = this->nrOfBuckets[0];
    const long int nB1 = this->nrOfBuckets[1];
    const long int nB2 = this->nrOfBuckets[2];
    const long int nB0x1 = nB0 * nB1;

    const long int spanX = stencil.span[0];
    const long int wrappedStartX =
      stencil.fullAxis[0] ? 0
                          : this->normalizeBucketIndex(
                              stencil.start[0], static_cast<size_t>(nB0));
    const bool xSingleContiguous =
      stencil.fullAxis[0] || (wrappedStartX + spanX <= nB0);

    for (long int kz = 0; kz < stencil.span[2]; ++kz) {
      const long int nz =
        stencil.fullAxis[2]
          ? kz
          : this->normalizeBucketIndex(stencil.start[2] + kz,
                                       static_cast<size_t>(nB2));
      const long int zOffset = nz * nB0x1;
      for (long int ky = 0; ky < stencil.span[1]; ++ky) {
        const long int ny =
          stencil.fullAxis[1]
            ? ky
            : this->normalizeBucketIndex(stencil.start[1] + ky,
                                         static_cast<size_t>(nB1));
        const size_t yzOffset = static_cast<size_t>(ny * nB0 + zOffset);
        if (xSingleContiguous) {
          const size_t b0 = yzOffset + static_cast<size_t>(wrappedStartX);
          onSlice(b0, b0 + static_cast<size_t>(spanX));
        } else {
          const size_t b0 = yzOffset + static_cast<size_t>(wrappedStartX);
          const size_t bMid = yzOffset + static_cast<size_t>(nB0);
          const size_t remX = static_cast<size_t>(wrappedStartX + spanX - nB0);
          onSlice(b0, bMid);
          onSlice(yzOffset, yzOffset + remX);
        }
      }
    }
  }

  int EigenNeighbourList::getHigherIndicesWithinCutoff(
    Eigen::ArrayXi& result,
    const Eigen::Ref<const Eigen::VectorXd>& coordinates,
    const int source,
    const double queryCutoff) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying neighbours.");
    INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                       "Coordinates must be in three");
    const Eigen::Index srcBase = 3 * static_cast<Eigen::Index>(source);
    INVALIDARG_EXP_IFN(source >= 0 && srcBase + 2 < coordinates.size(),
                       "Source index out of bounds for coordinates.");
    INVALIDARG_EXP_IFN(std::isfinite(queryCutoff) && queryCutoff > 0.0,
                       "Expected finite upper cutoff > 0., got " +
                         std::to_string(queryCutoff) + ".");
    const Eigen::Vector3d sourceCoords = coordinates.segment<3>(srcBase);
    INVALIDARG_EXP_IFN(sourceCoords.allFinite(),
                       "Query coordinates must be finite.");

    if (result.size() < 64) {
      result.conservativeResize(64);
    }

    const bool isDefault = APPROX_EQUAL(queryCutoff, this->cutoff, 1e-12);
    const double cutoff2 = queryCutoff * queryCutoff;
    int actualNumNeighbours = 0;

    this->forEachStencilSlice(
      sourceCoords,
      queryCutoff,
      isDefault,
      [&](const size_t firstBucket, const size_t lastBucketExcl) {
        const size_t atomStart = this->bucketOffsets[firstBucket];
        const size_t atomEnd = this->bucketOffsets[lastBucketExcl];
        for (size_t pos = atomStart; pos < atomEnd; ++pos) {
          const int candidate = this->flatBuckets[pos];
          if (candidate > source) {
            const Eigen::Index candBase =
              3 * static_cast<Eigen::Index>(candidate);
            Eigen::Vector3d dist =
              sourceCoords - coordinates.segment<3>(candBase);
            this->box.handlePBC(dist);
            if (dist.squaredNorm() < cutoff2) {
              if (actualNumNeighbours >= result.size()) {
                result.conservativeResize(result.size() * 2);
              }
              result[actualNumNeighbours] = candidate;
              actualNumNeighbours += 1;
            }
          }
        }
      });

    return actualNumNeighbours;
  }

  int EigenNeighbourList::getHigherIndicesWithinCutoff(
    Eigen::ArrayXi& result,
    Eigen::Matrix3Xd& outDistances,
    Eigen::ArrayXd& outDistancesSq,
    const Eigen::Ref<const Eigen::VectorXd>& coordinates,
    const int source,
    const double queryCutoff) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying neighbours.");
    INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                       "Coordinates must be in three");
    const Eigen::Index srcBase = 3 * static_cast<Eigen::Index>(source);
    INVALIDARG_EXP_IFN(source >= 0 && srcBase + 2 < coordinates.size(),
                       "Source index out of bounds for coordinates.");
    INVALIDARG_EXP_IFN(std::isfinite(queryCutoff) && queryCutoff > 0.0,
                       "Expected finite upper cutoff > 0., got " +
                         std::to_string(queryCutoff) + ".");
    const Eigen::Vector3d sourceCoords = coordinates.segment<3>(srcBase);
    INVALIDARG_EXP_IFN(sourceCoords.allFinite(),
                       "Query coordinates must be finite.");

    if (result.size() < 64) {
      result.conservativeResize(64);
    }
    if (outDistances.cols() < result.size()) {
      outDistances.conservativeResize(3, result.size());
    }
    if (outDistancesSq.size() < result.size()) {
      outDistancesSq.conservativeResize(result.size());
    }

    const bool isDefault = APPROX_EQUAL(queryCutoff, this->cutoff, 1e-12);
    const double cutoff2 = queryCutoff * queryCutoff;
    int actualNumNeighbours = 0;

    this->forEachStencilSlice(
      sourceCoords,
      queryCutoff,
      isDefault,
      [&](const size_t firstBucket, const size_t lastBucketExcl) {
        const size_t atomStart = this->bucketOffsets[firstBucket];
        const size_t atomEnd = this->bucketOffsets[lastBucketExcl];
        for (size_t pos = atomStart; pos < atomEnd; ++pos) {
          const int candidate = this->flatBuckets[pos];
          if (candidate > source) {
            const Eigen::Index candBase =
              3 * static_cast<Eigen::Index>(candidate);
            Eigen::Vector3d dist =
              sourceCoords - coordinates.segment<3>(candBase);
            this->box.handlePBC(dist);
            const double distSq = dist.squaredNorm();
            if (distSq < cutoff2) {
              if (actualNumNeighbours >= result.size()) {
                const Eigen::Index newCap = result.size() * 2;
                result.conservativeResize(newCap);
                outDistances.conservativeResize(3, newCap);
                outDistancesSq.conservativeResize(newCap);
              }
              result[actualNumNeighbours] = candidate;
              outDistances.col(actualNumNeighbours) = dist;
              outDistancesSq[actualNumNeighbours] = distSq;
              actualNumNeighbours += 1;
            }
          }
        }
      });

    return actualNumNeighbours;
  }

  int EigenNeighbourList::getIndicesCloseToCoordinates(
    Eigen::ArrayXi& result,
    const Eigen::Ref<const Eigen::Vector3d>& coordinates,
    const double upperCutoff,
    const bool expectDefault) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying neighbours.");
    INVALIDARG_EXP_IFN(std::isfinite(upperCutoff) && upperCutoff > 0.0,
                       "Expected finite upper cutoff > 0., got " +
                         std::to_string(upperCutoff) + ".");
    INVALIDARG_EXP_IFN(coordinates.allFinite(),
                       "Query coordinates must be finite.");

    const bool isDefault = APPROX_EQUAL(upperCutoff, this->cutoff, 1e-12);
    if (!isDefault) {
      INVALIDARG_EXP_IFN(!expectDefault,
                         "Expected default cutoff, but did not get it");
    }

    if (this->totalNrOfBuckets < 2) {
      const Eigen::Index nResults =
        static_cast<Eigen::Index>(this->flatBuckets.size());
      if (result.size() < nResults) {
        result.conservativeResize(nResults);
      }
      if (nResults > 0) {
        result.head(nResults) = Eigen::ArrayXi::LinSpaced(
          nResults, 0, static_cast<int>(nResults - 1));
      }
      return static_cast<int>(nResults);
    }

    if (result.size() < 64) {
      result.conservativeResize(64);
    }

    int resultsIdx = 0;
    this->forEachStencilSlice(
      coordinates,
      upperCutoff,
      isDefault,
      [&](const size_t firstBucket, const size_t lastBucketExcl) {
        const size_t atomStart = this->bucketOffsets[firstBucket];
        const size_t atomEnd = this->bucketOffsets[lastBucketExcl];
        const int sliceCount = static_cast<int>(atomEnd - atomStart);
        if (sliceCount <= 0) {
          return;
        }
        if (resultsIdx + sliceCount > result.size()) {
          result.conservativeResize(std::max<Eigen::Index>(
            result.size() * 2,
            static_cast<Eigen::Index>(resultsIdx + sliceCount)));
        }
        std::copy_n(this->flatBuckets.data() + atomStart,
                    static_cast<size_t>(sliceCount),
                    result.data() + resultsIdx);
        resultsIdx += sliceCount;
      });

    return resultsIdx;
  }

  size_t EigenNeighbourList::getBucketForCoordinates(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates) const
  {
    return static_cast<size_t>(this->getBucketIndexForTriplet(
      this->getBucketTripletForCoordinates(coordinates)));
  }

  std::span<const int> EigenNeighbourList::getBucketContents(
    const size_t bucket) const
  {
    assert(bucket < this->totalNrOfBuckets);
    return std::span<const int>(
      this->flatBuckets.data() + this->bucketOffsets[bucket],
      this->bucketOffsets[bucket + 1] - this->bucketOffsets[bucket]);
  }

  void EigenNeighbourList::getBucketsWithMinDistances(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates,
    const double maxDistance,
    std::vector<std::pair<size_t, double>>& result) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying buckets.");
    INVALIDARG_EXP_IFN(maxDistance > 0.0, "Expected a distance > 0.");
    result.clear();

    const BucketSpan stencil = this->computeBucketSpanForExtents(
      coordinates, this->computeQueryHalfExtents(maxDistance));
    const Eigen::Array3d frac = this->getWrappedFractional(coordinates);

    // per axis: the bucket indices and their squared distance along the normal
    // of the lattice planes
    std::array<std::vector<std::pair<long int, double>>, 3> axes;
    for (size_t d = 0; d < 3; ++d) {
      const Eigen::Index dIdx = static_cast<Eigen::Index>(d);
      const long int nB = this->nrOfBuckets[dIdx];
      const double position = frac[dIdx] * static_cast<double>(nB);
      axes[d].reserve(static_cast<size_t>(stencil.span[dIdx]));
      for (long int k = 0; k < stencil.span[dIdx]; ++k) {
        const long int idx =
          stencil.fullAxis[d]
            ? k
            : this->normalizeBucketIndex(stencil.start[dIdx] + k,
                                         static_cast<size_t>(nB));
        // distance from `position` to [idx, idx + 1] on a circle of length nB
        double offset = position - static_cast<double>(idx);
        offset -= std::floor(offset / static_cast<double>(nB)) *
                  static_cast<double>(nB);
        const double gap =
          offset <= 1.0
            ? 0.0
            : std::min(offset - 1.0, static_cast<double>(nB) - offset) *
                this->bucketWidths[dIdx];
        axes[d].emplace_back(idx, gap * gap);
      }
    }

    const Eigen::Matrix3d cell = this->box.getReducedCellMatrix();
    const bool isOrthogonal = cell.isDiagonal();
    const double maxDistanceSq = maxDistance * maxDistance;
    const long int nB0 = this->nrOfBuckets[0];
    const long int nB0x1 = nB0 * this->nrOfBuckets[1];
    for (const auto& [z, gapZ] : axes[2]) {
      for (const auto& [y, gapY] : axes[1]) {
        for (const auto& [x, gapX] : axes[0]) {
          // the distance to each pair of lattice planes is a lower bound, their
          // squares only add up if the planes are perpendicular
          const double minDistanceSq =
            isOrthogonal ? gapX + gapY + gapZ : std::max({ gapX, gapY, gapZ });
          if (minDistanceSq < maxDistanceSq) {
            result.emplace_back(static_cast<size_t>(x + y * nB0 + z * nB0x1),
                                minDistanceSq);
          }
        }
      }
    }
  }

  std::vector<std::vector<coordinate_idx_t>>
  EigenNeighbourList::getNeighbourBuckets() const
  {
    std::vector<std::vector<coordinate_idx_t>> result(this->totalNrOfBuckets);
    if (!this->isInitialized()) {
      return result;
    }
    for (size_t b = 0; b < this->totalNrOfBuckets; ++b) {
      const size_t start = this->bucketOffsets[b];
      const size_t end = this->bucketOffsets[b + 1];
      result[b].reserve(end - start);
      for (size_t pos = start; pos < end; ++pos) {
        result[b].push_back(
          static_cast<coordinate_idx_t>(this->flatBuckets[pos]));
      }
    }
    return result;
  }

  Eigen::VectorXi EigenNeighbourList::getNeighbourBucketSizes() const
  {
    Eigen::VectorXi sizes =
      Eigen::VectorXi::Zero(static_cast<Eigen::Index>(this->totalNrOfBuckets));
    if (!this->isInitialized()) {
      return sizes;
    }
    for (size_t b = 0; b < this->totalNrOfBuckets; ++b) {
      sizes[static_cast<Eigen::Index>(b)] =
        static_cast<int>(this->bucketOffsets[b + 1] - this->bucketOffsets[b]);
    }
    return sizes;
  }

  Eigen::Vector3d EigenNeighbourList::getCentralCoordinatesOfBucket(
    const int bucketIndex) const
  {
    INVALIDARG_EXP_IFN(bucketIndex >= 0 && static_cast<size_t>(bucketIndex) <
                                             this->totalNrOfBuckets,
                       "Bucket index out of range.");
    const Eigen::Array3li coeffs = this->tripletFromIndex(bucketIndex);
    const Eigen::Vector3d fracCenter =
      ((coeffs.cast<double>() + 0.5) / this->nrOfBuckets.cast<double>())
        .matrix();
    const Eigen::Vector3d results =
      this->box.getOrigin() + (this->box.getReducedCellMatrix() * fracCenter);

#ifndef NDEBUG
    Eigen::Array3li verifyCoeffs =
      this->getBucketTripletForCoordinates(results);
    this->normalizeTriplet(verifyCoeffs);
    const bucket_idx_t verifyBucketIdx = this->getBucketIndexForTriplet(coeffs);
    assert(verifyBucketIdx == bucketIndex);
    assert((verifyCoeffs == coeffs).all());
#endif
    return results;
  }

  std::vector<bucket_idx_t>
  EigenNeighbourList::getCombinedBucketIndicesForCoordinates(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates,
    const double newCutoff,
    const bool sort) const
  {
    RUNTIME_EXP_IFN(
      this->isInitialized(),
      "EigenNeighbourList must be initialized before querying buckets.");
    INVALIDARG_EXP_IFN(std::isfinite(newCutoff) && newCutoff > 0.0,
                       "Expected finite cutoff > 0., got " +
                         std::to_string(newCutoff) + ".");
    INVALIDARG_EXP_IFN(coordinates.allFinite(),
                       "Query coordinates must be finite.");

    const BucketSpan stencil = this->computeBucketSpanForExtents(
      coordinates, this->computeQueryHalfExtents(newCutoff));

    std::vector<bucket_idx_t> res;
    res.reserve(
      static_cast<size_t>(stencil.span[0] * stencil.span[1] * stencil.span[2]));

    const long int nB0 = this->nrOfBuckets[0];
    const long int nB1 = this->nrOfBuckets[1];
    const long int nB2 = this->nrOfBuckets[2];
    const long int nB0x1 = nB0 * nB1;

    for (long int kz = 0; kz < stencil.span[2]; ++kz) {
      const long int nz =
        stencil.fullAxis[2]
          ? kz
          : this->normalizeBucketIndex(stencil.start[2] + kz,
                                       static_cast<size_t>(nB2));
      for (long int ky = 0; ky < stencil.span[1]; ++ky) {
        const long int ny =
          stencil.fullAxis[1]
            ? ky
            : this->normalizeBucketIndex(stencil.start[1] + ky,
                                         static_cast<size_t>(nB1));
        for (long int kx = 0; kx < stencil.span[0]; ++kx) {
          const long int nx =
            stencil.fullAxis[0]
              ? kx
              : this->normalizeBucketIndex(stencil.start[0] + kx,
                                           static_cast<size_t>(nB0));
          res.push_back(nx + ny * nB0 + nz * nB0x1);
        }
      }
    }

    if (sort) {
      std::sort(res.begin(), res.end());
    }
    return res;
  }

  //////////////////////////////////////////////////////////
  // protected:
  //////////////////////////////////////////////////////////
  bucket_idx_t EigenNeighbourList::normalizeBucketIndex(
    const long int bucketIndex,
    const size_t axisNrOfBuckets) const
  {
    const long int nB = static_cast<long int>(axisNrOfBuckets);
    if (bucketIndex >= 0 && bucketIndex < nB) {
      return bucketIndex;
    }
    if (bucketIndex >= -nB && bucketIndex < 0) {
      return bucketIndex + nB;
    }
    if (bucketIndex >= nB && bucketIndex < 2 * nB) {
      return bucketIndex - nB;
    }
    long int rem = bucketIndex % nB;
    if (rem < 0) {
      rem += nB;
    }
    return rem;
  }

  void EigenNeighbourList::normalizeTriplet(Eigen::Array3li& triplet) const
  {
    for (int d = 0; d < 3; ++d) {
      triplet[d] = this->normalizeBucketIndex(
        triplet[d], static_cast<size_t>(this->nrOfBuckets[d]));
    }
  }

  Eigen::Array3li EigenNeighbourList::tripletFromIndex(
    const bucket_idx_t index) const
  {
    const bucket_idx_t nB0x1 = this->nrOfBuckets[0] * this->nrOfBuckets[1];
    const bucket_idx_t bucketIndexZ = index / nB0x1;
    const bucket_idx_t bucketIndexY =
      (index - bucketIndexZ * nB0x1) / this->nrOfBuckets[0];
    const bucket_idx_t bucketIndexX =
      index - bucketIndexZ * nB0x1 - bucketIndexY * this->nrOfBuckets[0];
    return Eigen::Array3li(bucketIndexX, bucketIndexY, bucketIndexZ);
  }

  bucket_idx_t EigenNeighbourList::getBucketIndexForTriplet(
    Eigen::Array3li ind) const
  {
    this->normalizeTriplet(ind);
    return ind[0] + ind[1] * this->nrOfBuckets[0] +
           ind[2] * this->nrOfBuckets[0] * this->nrOfBuckets[1];
  }

  Eigen::Array3d EigenNeighbourList::getWrappedFractional(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates) const
  {
    Eigen::Array3d frac = (this->box.getReducedInverseCellMatrix() *
                           (coordinates - this->box.getOrigin()))
                            .array();
    frac -= frac.floor();
    return frac;
  }

  Eigen::Array3li EigenNeighbourList::getBucketTripletForCoordinates(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates) const
  {
    const Eigen::Array3d frac = this->getWrappedFractional(coordinates);
    const Eigen::Array3li idx =
      (frac * this->nrOfBuckets.cast<double>()).floor().cast<long int>();
    return idx.cwiseMax(0).cwiseMin(this->nrOfBuckets - 1);
  }

  //////////////////////////////////////////////////////////
  // private:
  //////////////////////////////////////////////////////////
  Eigen::Vector3d EigenNeighbourList::computeQueryHalfExtents(
    const double queryCutoff) const
  {
    return Eigen::Vector3d::Constant(queryCutoff);
  }

  EigenNeighbourList::BucketSpan
  EigenNeighbourList::computeBucketSpanForExtents(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates,
    const Eigen::Vector3d& halfExtents) const
  {
    const Eigen::Array3d perpL = this->box.getReducedPerpendicularThicknesses();
    const Eigen::Array3d frac = this->getWrappedFractional(coordinates);
    const Eigen::Array3d rel = frac * perpL;

    BucketSpan result;
    for (int d = 0; d < 3; ++d) {
      const long int nB = this->nrOfBuckets[d];
      if (!std::isfinite(halfExtents[d]) || 2.0 * halfExtents[d] >= perpL[d]) {
        result.fullAxis[static_cast<size_t>(d)] = true;
        result.start[d] = 0;
        result.span[d] = nB;
        continue;
      }
      long int minIdx = static_cast<long int>(
        std::floor((rel[d] - halfExtents[d]) / this->bucketWidths[d]));
      if (std::fma(-static_cast<double>(minIdx),
                   this->bucketWidths[d],
                   rel[d]) < halfExtents[d]) {
        minIdx -= 1;
      }
      long int maxIdx = static_cast<long int>(
        std::floor((rel[d] + halfExtents[d]) / this->bucketWidths[d]));
      if (std::fma(static_cast<double>(maxIdx + 1),
                   this->bucketWidths[d],
                   -rel[d]) < halfExtents[d]) {
        maxIdx += 1;
      }
      const long int rawSpan = maxIdx - minIdx + 1;
      if (rawSpan >= nB) {
        result.fullAxis[static_cast<size_t>(d)] = true;
        result.start[d] = 0;
        result.span[d] = nB;
      } else {
        result.fullAxis[static_cast<size_t>(d)] = false;
        result.start[d] = minIdx;
        result.span[d] = rawSpan;
      }
    }
    return result;
  }

  EigenNeighbourList::BucketSpan EigenNeighbourList::computeDefaultBucketSpan(
    const Eigen::Ref<const Eigen::Vector3d>& coordinates) const
  {
    const Eigen::Array3li centerTriplet =
      this->getBucketTripletForCoordinates(coordinates);

    BucketSpan result;
    for (int d = 0; d < 3; ++d) {
      const long int halfSpan = this->defaultHalfSpan[d];
      const long int nB = this->nrOfBuckets[d];
      if (halfSpan >= nB || 2 * halfSpan + 1 >= nB) {
        result.fullAxis[static_cast<size_t>(d)] = true;
        result.start[d] = 0;
        result.span[d] = nB;
      } else {
        result.fullAxis[static_cast<size_t>(d)] = false;
        result.start[d] = centerTriplet[d] - halfSpan;
        result.span[d] = 2 * halfSpan + 1;
      }
    }
    return result;
  }
}
}
