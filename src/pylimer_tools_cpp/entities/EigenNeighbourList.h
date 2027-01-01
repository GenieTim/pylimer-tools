#pragma once

#include "../utils/ExtraEigenTypes.h"
#include "../utils/PeriodicGridUtils.h"
#include "Box.h"
#include <Eigen/Dense>
#include <array>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace pylimer_tools {
namespace entities {

  typedef long int bucket_idx_t;
  typedef long int coordinate_idx_t;

  /**
   * @brief An implementation of a neighbour list using binning, using Eigen for
   * performance
   *
   */
  class EigenNeighbourList
  {
  public:
    /**
     * @brief Construct an uninitialized EigenNeighbourList
     */
    EigenNeighbourList() = default;

    /**
     * @brief Construct and initialize an EigenNeighbourList
     *
     * @param coordinates Flat 3N vector of atom coordinates
     * @param boxGeometry Simulation box geometry (including optional simple
     * shear)
     * @param cutoffDistance Default cutoff distance (> 0)
     * @param scalingParam Bucket subdivision scaling factor (> 0)
     */
    EigenNeighbourList(const Eigen::Ref<const Eigen::VectorXd>& coordinates,
                       const Box& boxGeometry,
                       double cutoffDistance,
                       double scalingParam = 1.);

    /**
     * @brief Check whether this neighbour list has been initialized
     *
     * @return bool True if initialized with a box and cutoff
     */
    [[nodiscard]] bool isInitialized() const noexcept
    {
      return this->totalNrOfBuckets > 0;
    }

    /**
     * @brief Return the simulation box geometry used by this neighbour list
     */
    [[nodiscard]] const Box& getBox() const noexcept { return this->box; }

    /**
     * @brief Return the configured default cutoff distance
     */
    [[nodiscard]] double getCutoff() const noexcept { return this->cutoff; }

    /**
     * @brief Equality operator to compare two EigenNeighbourList instances
     *
     * @param other The other EigenNeighbourList to compare with
     * @return bool True if the two instances are equal
     */
    bool operator==(const EigenNeighbourList& other) const;

    /**
     * @brief Initialize or re-initialize the neighbour list with a new box,
     * cutoff, and coordinates
     *
     * @param coordinates Flat 3N vector of atom coordinates
     * @param newBox Simulation box geometry
     * @param newCutoff Default cutoff distance (> 0)
     * @param newScalingFactor Bucket subdivision scaling factor (> 0)
     */
    void initialize(const Eigen::Ref<const Eigen::VectorXd>& coordinates,
                    const Box& newBox,
                    double newCutoff,
                    double newScalingFactor = 1.);

    /**
     * @brief Re-bin with a new set of coordinates
     *
     * @param newCoordinates Flat 3N vector of atom coordinates
     */
    void resetCoordinates(
      const Eigen::Ref<const Eigen::VectorXd>& newCoordinates);

    /**
     * @brief Check whether the stored buckets match the given coordinates
     *
     * @param newCoordinates Flat 3N vector of atom coordinates
     * @return bool True if every coordinate is binned in its expected bucket
     */
    bool checkIfCoordinatesAreCurrent(
      const Eigen::Ref<const Eigen::VectorXd>& newCoordinates) const;

    /**
     * @brief Diagnostic helper that logs why targetCoords was or was not
     * included in the default-cutoff neighbour buckets of sourceCoords
     *
     * @param sourceCoords Query source coordinates
     * @param targetCoords Target coordinates to check
     */
    void validateWhyNotIncluded(
      const Eigen::Ref<const Eigen::Vector3d>& sourceCoords,
      const Eigen::Ref<const Eigen::Vector3d>& targetCoords) const;

    /**
     * @brief Diagnostic helper that logs why targetCoords was or was not
     * included in the neighbour buckets of sourceCoords for `newCutoff`
     *
     * @param sourceCoords Query source coordinates
     * @param targetCoords Target coordinates to check
     * @param newCutoff Positive cutoff distance to test
     */
    void validateWhyNotIncluded(
      const Eigen::Ref<const Eigen::Vector3d>& sourceCoords,
      const Eigen::Ref<const Eigen::Vector3d>& targetCoords,
      double newCutoff) const;

    /**
     * @brief Get the indices close to given coordinates using the default
     * cutoff
     *
     * @param coordinates Query coordinates
     * @return Eigen::ArrayXi Candidate neighbour indices (unfiltered by exact
     * distance)
     */
    Eigen::ArrayXi getIndicesCloseToCoordinates(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates) const;

    /**
     * @brief Get the indices close to given coordinates within `newCutoff`
     *
     * @param coordinates Query coordinates
     * @param newCutoff Positive cutoff distance
     * @return Eigen::ArrayXi Candidate neighbour indices (unfiltered by exact
     * distance)
     */
    Eigen::ArrayXi getIndicesCloseToCoordinates(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      double newCutoff) const;

    /**
     * @brief Get the number of coordinates currently stored/binned
     *
     * @return long int
     */
    long int getNumBinnedCoordinates() const;

    /**
     * @brief Get candidate indices close to `coordinates` using the default
     * cutoff, writing into `result` (upsized if needed)
     *
     * @param result Output array to write candidate indices into
     * @param coordinates Query coordinates
     * @return int Number of valid entries written to `result`
     */
    int getIndicesCloseToCoordinates(
      Eigen::ArrayXi& result,
      const Eigen::Ref<const Eigen::Vector3d>& coordinates) const;

    /**
     * @brief Get the indices of coordinates close to the given coordinates
     *
     * This function is O(1) for bounded density systems.
     *
     * NOTE: The resulting list is not distance-filtered, i.e., it may contain
     * indices that have a distance >= upperCutoff, and may include the query
     * atom itself.
     *
     * The results are written to `result`, which is upsized if needed (never
     * downsized); the returned int is the number of valid entries written.
     *
     * @param result Output array to write candidate indices into
     * @param coordinates Query coordinates
     * @param upperCutoff Positive cutoff distance
     * @param expectDefault If true, throws if upperCutoff != default cutoff
     * @return int Number of valid entries written to `result`
     */
    int getIndicesCloseToCoordinates(
      Eigen::ArrayXi& result,
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      double upperCutoff,
      bool expectDefault = false) const;

    /**
     * @brief The number of indices that getIndicesCloseToCoordinates() returns
     * for the same arguments, without collecting them
     */
    int countIndicesCloseToCoordinates(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      const double upperCutoff) const;

    /**
     * @brief Get neighbour indices strictly higher than `source` whose PBC
     * distance to `source` is strictly less than `queryCutoff`
     * (`dist.squaredNorm() < queryCutoff * queryCutoff`)
     *
     * @param result Output array to write matching indices into
     * @param coordinates Flat 3N vector of atom coordinates
     * @param source Source atom index
     * @param queryCutoff Positive cutoff distance
     * @return int Number of valid entries written to `result`
     */
    int getHigherIndicesWithinCutoff(
      Eigen::ArrayXi& result,
      const Eigen::Ref<const Eigen::VectorXd>& coordinates,
      const int source,
      const double queryCutoff) const;

    /**
     * @brief Get neighbour indices strictly higher than `source` whose PBC
     * distance to `source` is strictly less than `queryCutoff`, along with
     * their PBC-wrapped displacement vectors (`source - candidate`) and
     * squared distances.
     *
     * @param result Output array to write matching indices into
     * @param outDistances Output 3xK matrix of PBC-wrapped displacement vectors
     * @param outDistancesSq Output array of squared distances
     * @param coordinates Flat 3N vector of atom coordinates
     * @param source Source atom index
     * @param queryCutoff Positive cutoff distance
     * @return int Number of valid entries written
     */
    int getHigherIndicesWithinCutoff(
      Eigen::ArrayXi& result,
      Eigen::Matrix3Xd& outDistances,
      Eigen::ArrayXd& outDistancesSq,
      const Eigen::Ref<const Eigen::VectorXd>& coordinates,
      const int source,
      const double queryCutoff) const;

    /**
     * @brief The number of buckets the coordinates are binned in
     */
    [[nodiscard]] size_t getTotalNrOfBuckets() const noexcept
    {
      return this->totalNrOfBuckets;
    }

    /**
     * @brief The number of buckets along each reduced lattice axis
     */
    [[nodiscard]] const Eigen::Array3li& getNrOfBuckets() const noexcept
    {
      return this->nrOfBuckets;
    }

    /**
     * @brief The default stencil half-span along each reduced lattice axis
     */
    [[nodiscard]] const Eigen::Array3li& getDefaultHalfSpan() const noexcept
    {
      return this->defaultHalfSpan;
    }

    /**
     * @brief Read-only view of the flat CSR atom-index array grouped by bucket
     */
    [[nodiscard]] std::span<const int> getFlatBuckets() const noexcept
    {
      return this->flatBuckets;
    }

    /**
     * @brief Read-only view of the CSR bucket offset array (size B + 1)
     */
    [[nodiscard]] std::span<const size_t> getBucketOffsets() const noexcept
    {
      return this->bucketOffsets;
    }

    /**
     * @brief The bucket in which the given coordinates are binned
     *
     * @param coordinates Physical 3D coordinates
     * @return size_t Linear bucket index in [0, getTotalNrOfBuckets())
     */
    [[nodiscard]] size_t getBucketForCoordinates(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates) const;

    /**
     * @brief The indices binned in one bucket
     *
     * @param bucket Linear bucket index in [0, getTotalNrOfBuckets())
     */
    [[nodiscard]] std::span<const int> getBucketContents(size_t bucket) const;

    /**
     * @brief Find every bucket which may hold points closer than `maxDistance`
     * to `coordinates`, together with a lower bound on that distance
     *
     * @param coordinates Query coordinates
     * @param maxDistance Positive distance
     * @param result Cleared, then filled with one pair of (bucket index,
     * squared lower bound of the PBC distance to any point of the bucket) each
     */
    void getBucketsWithMinDistances(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      double maxDistance,
      std::vector<std::pair<size_t, double>>& result) const;

    /**
     * @brief For debugging/test purposes: The actual buckets
     *
     * @return std::vector<std::vector<coordinate_idx_t>>
     */
    std::vector<std::vector<coordinate_idx_t>> getNeighbourBuckets() const;

    /**
     * @brief Get the number of atoms in each bucket
     *
     * @return Eigen::VectorXi
     */
    Eigen::VectorXi getNeighbourBucketSizes() const;

    /**
     * @brief Get the physical coordinates of the center of a bucket
     *
     * @param bucketIndex Linear bucket index in [0, totalNrOfBuckets)
     * @return Eigen::Vector3d
     */
    Eigen::Vector3d getCentralCoordinatesOfBucket(int bucketIndex) const;

    /**
     * @brief Get all unique bucket indices overlapping the query cutoff box
     * around `coordinates`
     *
     * @param coordinates Query coordinates
     * @param newCutoff Positive cutoff distance
     * @param sort Whether to sort the returned bucket indices
     * @return std::vector<bucket_idx_t>
     */
    std::vector<bucket_idx_t> getCombinedBucketIndicesForCoordinates(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      double newCutoff,
      bool sort = false) const;

#ifdef CEREALIZABLE
    template<class Archive>
    void serialize(Archive& ar)
    {
      ar(bucketWidths,
         nrOfBuckets,
         totalNrOfBuckets,
         cutoff,
         scalingFactor,
         actualCutoff,
         box,
         defaultHalfSpan,
         flatBuckets,
         bucketOffsets);
      if constexpr (Archive::is_loading::value) {
        if (this->totalNrOfBuckets > 0) {
          this->gridGeom = pylimer_tools::utils::PeriodicGridGeometry(
            this->box,
            { static_cast<size_t>(this->nrOfBuckets[0]),
              static_cast<size_t>(this->nrOfBuckets[1]),
              static_cast<size_t>(this->nrOfBuckets[2]) });
          this->reducedCellIsOrthogonal_ =
            this->box.getReducedCellMatrix().isDiagonal();
        } else {
          this->gridGeom = pylimer_tools::utils::PeriodicGridGeometry();
          this->reducedCellIsOrthogonal_ = false;
        }
      }
    }
#endif

  protected:
    /**
     * @brief Do "PBC" with a bucket index in one direction
     *
     * @param bucketIndex Raw bucket index along an axis
     * @param axisNrOfBuckets Number of buckets along that axis (> 0)
     * @return bucket_idx_t Normalized bucket index in [0, axisNrOfBuckets)
     */
    bucket_idx_t normalizeBucketIndex(long int bucketIndex,
                                      size_t axisNrOfBuckets) const;

    /**
     * @brief Wrap a bucket triplet into [0, nrOfBuckets) along each axis
     *
     * @param triplet Triplet to normalize in-place
     */
    void normalizeTriplet(Eigen::Array3li& triplet) const;

    /**
     * @brief Decompose the one index into a triplet of indices
     *
     * @param index
     * @return Eigen::Array3li
     */
    Eigen::Array3li tripletFromIndex(bucket_idx_t index) const;

    /**
     * @brief Get one index, normalized, given a triplet of indices
     *
     * @param ind
     * @return bucket_idx_t
     */
    bucket_idx_t getBucketIndexForTriplet(Eigen::Array3li ind) const;

    /**
     * @brief Fractional coordinates in the reduced cell, wrapped into [0, 1)
     *
     * @param coordinates Physical 3D coordinates
     */
    [[nodiscard]] Eigen::Array3d getWrappedFractional(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates) const;

    /**
     * @brief Map physical coordinates to an unnormalized bucket triplet
     * (accounting for box origin and reduced triclinic lattice)
     *
     * @param coordinates Physical 3D coordinates
     * @return Eigen::Array3li
     */
    Eigen::Array3li getBucketTripletForCoordinates(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates) const;

  private:
    struct BucketSpan
    {
      Eigen::Array3li start = Eigen::Array3li::Zero();
      Eigen::Array3li span = Eigen::Array3li::Zero();
      std::array<bool, 3> fullAxis = { false, false, false };
    };

    Eigen::Vector3d computeQueryHalfExtents(double queryCutoff) const;

    BucketSpan computeBucketSpanForExtents(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      const Eigen::Vector3d& halfExtents) const;

    BucketSpan computeDefaultBucketSpan(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates) const;

    template<typename SliceFn>
    void forEachStencilSlice(
      const Eigen::Ref<const Eigen::Vector3d>& coordinates,
      double upperCutoff,
      bool isDefault,
      SliceFn&& onSlice) const;

    // the width of the buckets in each dimension (double)
    Eigen::Array3d bucketWidths = Eigen::Array3d::Zero();
    // the number of buckets in each dimension (integer)
    Eigen::Array3li nrOfBuckets = Eigen::Array3li::Zero();

    // the total number of buckets (integer)
    size_t totalNrOfBuckets = 0;

    double cutoff = 1.0;
    double scalingFactor = 1.0;
    double actualCutoff = 1.0;

    pylimer_tools::entities::Box box;
    pylimer_tools::utils::PeriodicGridGeometry gridGeom;
    bool reducedCellIsOrthogonal_ = false;

    Eigen::Array3li defaultHalfSpan = Eigen::Array3li::Zero();
    std::vector<int> flatBuckets;
    std::vector<size_t> bucketOffsets;
    std::vector<bucket_idx_t> atomBucketsScratch;
    std::vector<size_t> bucketCursorScratch;
    std::vector<uint32_t> threadBucketCountsScratch;
  };
}
}
