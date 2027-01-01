#pragma once

#include "../utils/utilityMacros.h"
#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

namespace pylimer_tools::entities {

/**
 * @brief Simple shear planes specifying the displaced coordinate axis followed
 * by the gradient coordinate axis.
 */
enum class ShearPlane : int
{
  XY = 0, //!< x displaced along y (LAMMPS xy, legacy shearDirection = 0)
  YZ = 1, //!< y displaced along z (LAMMPS yz, legacy shearDirection = 1)
  ZX = 2, //!< z displaced along x (legacy shearDirection = 2)
  XZ = 3, //!< x displaced along z (LAMMPS xz)
  YX = 4, //!< y displaced along x
  ZY = 5  //!< z displaced along y
};

/**
 * @brief Cartesian coordinate axis.
 */
enum class Axis : int
{
  X = 0,
  Y = 1,
  Z = 2
};

/**
 * @brief Simulation box supporting orthorhombic, LAMMPS triclinic, and general
 * 3D parallelepiped periodic cells with exact Voronoi minimum-image PBC.
 */
class Box
{
private:
  // Primary geometric state: origin r0 and right-handed cell matrix H = [a, b,
  // c]
  Eigen::Array3d loCoords = Eigen::Array3d::Zero();
  Eigen::Matrix3d cellMatrix = Eigen::Matrix3d::Identity();

  // Cached derived geometry updated by recomputeBoxProperties()
  Eigen::Matrix3d cellMatrixInv = Eigen::Matrix3d::Identity();
  Eigen::Matrix3d reducedCellMatrix = Eigen::Matrix3d::Identity();
  Eigen::Matrix3d reducedCellMatrixInv = Eigen::Matrix3d::Identity();
  Eigen::Array3d reducedPerpThickness = Eigen::Array3d::Ones();
  std::array<Eigen::Vector3d, 13> voronoiVectors{};
  std::array<double, 13> voronoiHalfNormSq{};
  double safeInscribedRadiusSq = 0.249999;

  Eigen::Array3d L = Eigen::Array3d::Ones();
  double volume = 1.0;
  Eigen::Array3d oneOverL = Eigen::Array3d::Ones();
  Eigen::Array3d hiCoords = Eigen::Array3d::Ones();
  bool orthogonal = true;

  static std::pair<Eigen::Index, Eigen::Index> getShearPlaneAxes(
    const ShearPlane plane)
  {
    switch (plane) {
      case ShearPlane::XY:
        return { 0, 1 };
      case ShearPlane::YZ:
        return { 1, 2 };
      case ShearPlane::ZX:
        return { 2, 0 };
      case ShearPlane::XZ:
        return { 0, 2 };
      case ShearPlane::YX:
        return { 1, 0 };
      case ShearPlane::ZY:
        return { 2, 1 };
      default:
        throw std::invalid_argument("Unsupported ShearPlane value.");
    }
  }

  static void computeGramSchmidt(const Eigen::Matrix3d& basis,
                                 Eigen::Matrix3d& ortho,
                                 Eigen::Matrix3d& mu,
                                 Eigen::Array3d& normSq);

  void populateVoronoiVectors();

  [[nodiscard]] Eigen::Vector3d computeTriclinicOffsetSingle(
    const Eigen::Vector3d& diff) const;

  [[nodiscard]] inline Eigen::Vector3d computeMinimumImageOffsetSingle(
    const Eigen::Vector3d& diff) const
  {
    if (this->orthogonal) {
      return -(this->L * (diff.array() * this->oneOverL).rint()).matrix();
    }
    return this->computeTriclinicOffsetSingle(diff);
  }

  [[nodiscard]] Eigen::VectorXd computeMinimumImageOffsets(
    const Eigen::Ref<const Eigen::VectorXd>& distanceVec) const;

  [[nodiscard]] bool hasPosDiag() const
  {
    return (this->cellMatrix.diagonal().array() > 0.0).all();
  }

  [[nodiscard]] bool isUpperTriangularWithPosDiag() const
  {
    return this->hasPosDiag() && this->cellMatrix.isUpperTriangular(0.0);
  }

  [[nodiscard]] bool isLowerTriangularWithPosDiag() const
  {
    return this->hasPosDiag() && this->cellMatrix.isLowerTriangular(0.0);
  }

  static void polarDecomposition(const Eigen::Matrix3d& H,
                                 Eigen::Matrix3d& R,
                                 Eigen::Matrix3d& U);

protected:
  [[nodiscard]] inline double minImageDistance(const double dcoord,
                                               const int coord) const
  {
    return dcoord -
           (this->L[coord] * std::nearbyint(dcoord * this->oneOverL[coord]));
  }

  /**
   * @brief Wrap contiguous x, y, z, x, y, z, ... distances in an orthogonal
   * box.
   *
   * Works on blocks of 12 doubles, i.e., a multiple of both the 3 dimensions
   * and the SIMD width, such that the box lengths' pattern is the same for
   * every block.
   */
  inline void wrapOrthogonal(Eigen::Map<Eigen::ArrayXd> coords) const
  {
    constexpr Eigen::Index blockSize = 12;
    using Block = Eigen::Array<double, blockSize, 1>;
    const Block blockL = this->L.replicate<blockSize / 3, 1>();
    const Block blockOneOverL = this->oneOverL.replicate<blockSize / 3, 1>();

    const Eigen::Index blockedSize =
      coords.size() - (coords.size() % blockSize);
    for (Eigen::Index i = 0; i < blockedSize; i += blockSize) {
      Eigen::Map<Block> block(coords.data() + i);
      block -= blockL * (block * blockOneOverL).rint();
    }
    for (Eigen::Index i = blockedSize; i < coords.size(); ++i) {
      coords[i] = this->minImageDistance(coords[i], static_cast<int>(i % 3));
    }
  }

  void recomputeBoxProperties();

public:
  /// Number of vectors from which batch operations run in parallel.
  static constexpr Eigen::Index kMinVectorsForOpenMP = 100000;

  explicit Box(double Lx = 1.0, double Ly = 1.0, double Lz = 1.0);

  Box(double xLo, double xHi, double yLo, double yHi, double zLo, double zHi);

  Box(double xLo,
      double xHi,
      double yLo,
      double yHi,
      double zLo,
      double zHi,
      double xy,
      double xz,
      double yz);

  explicit Box(const Eigen::Matrix3d& cellMat,
               const Eigen::Vector3d& origin = Eigen::Vector3d::Zero());

  [[nodiscard]] static Box fromCellMatrix(
    const Eigen::Matrix3d& cellMat,
    const Eigen::Vector3d& origin = Eigen::Vector3d::Zero());

  [[nodiscard]] static Box fromLatticeVectors(
    const Eigen::Vector3d& a,
    const Eigen::Vector3d& b,
    const Eigen::Vector3d& c,
    const Eigen::Vector3d& origin = Eigen::Vector3d::Zero());

  [[nodiscard]] static Eigen::Matrix3d simpleShearDeformationGradient(
    double shearMagnitude,
    ShearPlane plane = ShearPlane::XY);

  Box(const Box& other) = default;
  Box& operator=(const Box& other) = default;
  Box(Box&& other) noexcept = default;
  Box& operator=(Box&& other) noexcept = default;
  ~Box() = default;

  inline bool operator==(const Box& rhs) const
  {
    return (this->loCoords == rhs.loCoords).all() &&
           (this->cellMatrix == rhs.cellMatrix);
  }

  void applySimpleShear(double shearMagnitude, int newShearDirection = 0);

  void applySimpleShear(double shearMagnitude, ShearPlane plane);

  void applyDeformationGradient(const Eigen::Matrix3d& F);

  [[nodiscard]] Box deformedBy(const Eigen::Matrix3d& F) const;

  [[nodiscard]] Box withSimpleShear(double shearMagnitude,
                                    ShearPlane plane = ShearPlane::XY) const;

  [[nodiscard]] Eigen::Matrix3d getDeformationGradientTo(
    const Box& newBox) const
  {
    return newBox.cellMatrix * this->cellMatrixInv;
  }

  [[nodiscard]] Box getLammpsTiltReducedBox() const;

  [[nodiscard]] double getVolume() const { return this->volume; }

  [[nodiscard]] double getL(const int i) const
  {
    INVALIDARG_EXP_IFN(i >= 0, "Box dimension index must be non-negative.");
    return this->L[i % 3];
  }
  [[nodiscard]] Eigen::Array3d getL() const { return this->L; }
  [[nodiscard]] double getLowL(const int i) const
  {
    INVALIDARG_EXP_IFN(i >= 0, "Box dimension index must be non-negative.");
    return this->loCoords[i % 3];
  }
  [[nodiscard]] Eigen::Array3d getLowL() const { return this->loCoords; }
  [[nodiscard]] double getHighL(const int i) const
  {
    INVALIDARG_EXP_IFN(i >= 0, "Box dimension index must be non-negative.");
    return this->hiCoords[i % 3];
  }
  [[nodiscard]] Eigen::Array3d getHighL() const { return this->hiCoords; }

  [[nodiscard]] double getLx() const { return this->L[0]; }
  [[nodiscard]] double getLy() const { return this->L[1]; }
  [[nodiscard]] double getLz() const { return this->L[2]; }

  [[nodiscard]] double getLowX() const { return this->loCoords[0]; }
  [[nodiscard]] double getLowY() const { return this->loCoords[1]; }
  [[nodiscard]] double getLowZ() const { return this->loCoords[2]; }

  [[nodiscard]] double getHighX() const { return this->hiCoords[0]; }
  [[nodiscard]] double getHighY() const { return this->hiCoords[1]; }
  [[nodiscard]] double getHighZ() const { return this->hiCoords[2]; }

  [[nodiscard]] double getTiltXY() const { return this->cellMatrix(0, 1); }
  [[nodiscard]] double getTiltXZ() const { return this->cellMatrix(0, 2); }
  [[nodiscard]] double getTiltYZ() const { return this->cellMatrix(1, 2); }

  [[nodiscard]] const Eigen::Matrix3d& getCellMatrix() const noexcept
  {
    return this->cellMatrix;
  }
  [[nodiscard]] const Eigen::Matrix3d& getInverseCellMatrix() const noexcept
  {
    return this->cellMatrixInv;
  }
  [[nodiscard]] const Eigen::Matrix3d& getReducedCellMatrix() const noexcept
  {
    return this->reducedCellMatrix;
  }
  [[nodiscard]] const Eigen::Matrix3d& getReducedInverseCellMatrix()
    const noexcept
  {
    return this->reducedCellMatrixInv;
  }
  [[nodiscard]] Eigen::Vector3d getOrigin() const
  {
    return this->loCoords.matrix();
  }
  [[nodiscard]] Eigen::Vector3d getLatticeVector(const int i) const
  {
    INVALIDARG_EXP_IFN(i >= 0 && i < 3,
                       "Lattice vector index must be 0, 1, or 2.");
    return this->cellMatrix.col(i);
  }
  [[nodiscard]] Eigen::Array3d getEdgeLengths() const
  {
    return this->cellMatrix.colwise().norm().transpose().array();
  }
  [[nodiscard]] Eigen::Array3d getPerpendicularThicknesses() const
  {
    return 1.0 / this->cellMatrixInv.rowwise().norm().array();
  }
  [[nodiscard]] const Eigen::Array3d& getReducedPerpendicularThicknesses()
    const noexcept
  {
    return this->reducedPerpThickness;
  }
  [[nodiscard]] double getMinPerpendicularThickness() const
  {
    return this->reducedPerpThickness.minCoeff();
  }
  [[nodiscard]] const std::array<Eigen::Vector3d, 13>& getVoronoiVectors()
    const noexcept
  {
    return this->voronoiVectors;
  }
  [[nodiscard]] const std::array<double, 13>& getVoronoiHalfNormSq()
    const noexcept
  {
    return this->voronoiHalfNormSq;
  }
  [[nodiscard]] double getSafeInscribedRadiusSq() const noexcept
  {
    return this->safeInscribedRadiusSq;
  }

  [[nodiscard]] bool isOrthogonal() const noexcept { return this->orthogonal; }
  [[nodiscard]] bool isTriclinic() const noexcept { return !this->orthogonal; }
  [[nodiscard]] bool isLammpsTriclinic() const
  {
    return this->isUpperTriangularWithPosDiag();
  }

  [[nodiscard]] double getShearMagnitude() const;

  [[nodiscard]] int getShearDirection() const;

  [[nodiscard]] bool isSheared() const noexcept { return !this->orthogonal; }

  [[nodiscard]] Eigen::Vector3d toFractional(const Eigen::Vector3d& point) const
  {
    return this->cellMatrixInv * (point - this->loCoords.matrix());
  }

  [[nodiscard]] Eigen::Vector3d fromFractional(
    const Eigen::Vector3d& frac) const
  {
    return this->loCoords.matrix() + (this->cellMatrix * frac);
  }

  [[nodiscard]] Eigen::Vector3d getImageOffset(const int nx,
                                               const int ny,
                                               const int nz) const
  {
    if (this->orthogonal) {
      return Eigen::Vector3d(static_cast<double>(nx) * this->L[0],
                             static_cast<double>(ny) * this->L[1],
                             static_cast<double>(nz) * this->L[2]);
    }
    return this->cellMatrix * Eigen::Vector3d(static_cast<double>(nx),
                                              static_cast<double>(ny),
                                              static_cast<double>(nz));
  }

  /**
   * @brief Wrap a 3D point position into the primary cell lo + H * [0, 1)^3,
   * in-place.
   */
  inline void wrapPosition(Eigen::Vector3d& pos) const
  {
    if (this->orthogonal) {
      for (Eigen::Index d = 0; d < 3; ++d) {
        const double n = std::floor((pos[d] - this->loCoords[d]) / this->L[d]);
        double wrapped = pos[d] - (n * this->L[d]);
        // round-off may leave the result just outside of [lo, hi)
        if (wrapped < this->loCoords[d]) {
          wrapped += this->L[d];
        }
        if (wrapped >= this->hiCoords[d]) {
          wrapped = this->loCoords[d];
        }
        pos[d] = wrapped;
      }
      return;
    }
    Eigen::Array3d frac = this->toFractional(pos).array();
    const auto isOutside = [&frac]() {
      return (frac < 0.0 || frac >= 1.0).any();
    };
    if (!isOutside()) {
      return;
    }
    pos -= this->cellMatrix * frac.floor().matrix();
    frac = this->toFractional(pos).array();
    // Round-off may leave points next to a face just outside of the cell: move
    // them onto the lower face, or as little as needed inside from it.
    const double roundOff = 4.0 * std::numeric_limits<double>::epsilon() *
                            (this->cellMatrixInv.cwiseAbs() *
                             (this->cellMatrix.cwiseAbs().rowwise().sum() +
                              this->loCoords.abs().matrix()))
                              .maxCoeff();
    for (int attempt = 0; attempt < 4 && isOutside(); ++attempt) {
      frac = (frac < 0.0 || frac >= 1.0).select(attempt * roundOff, frac);
      pos = this->fromFractional(frac.matrix());
      frac = this->toFractional(pos).array();
    }
  }

  /**
   * @brief Compute the periodic lattice offset required to wrap each 3D
   * distance vector into the Voronoi / Wigner-Seitz minimum-image cell.
   *
   * @return An `Eigen::Vector3d` (without heap allocation) if the size of
   * @p distanceVec is known to be 3 at compile time, an `Eigen::VectorXd`
   * otherwise.
   */
  template<typename Derived>
  [[nodiscard]] auto getOffset(
    const Eigen::MatrixBase<Derived>& distanceVec) const
  {
    if constexpr (Derived::SizeAtCompileTime == 3) {
      return this->computeMinimumImageOffsetSingle(distanceVec);
    } else {
      return this->computeMinimumImageOffsets(distanceVec);
    }
  }

  [[nodiscard]] bool isValidOffset(
    const Eigen::Ref<const Eigen::VectorXd>& offset,
    double precision = 1e-5) const;

  inline void wrapCoordinatesWithImageFlags(const double ux,
                                            const double uy,
                                            const double uz,
                                            double& wx,
                                            double& wy,
                                            double& wz,
                                            int& nx,
                                            int& ny,
                                            int& nz) const
  {
    const Eigen::Vector3d u(ux, uy, uz);
    const Eigen::Vector3d frac =
      this->orthogonal ? ((u.array() - this->loCoords) / this->L).matrix()
                       : this->toFractional(u);
    nx = static_cast<int>(std::floor(frac[0]));
    ny = static_cast<int>(std::floor(frac[1]));
    nz = static_cast<int>(std::floor(frac[2]));
    const Eigen::Vector3d w = u - this->getImageOffset(nx, ny, nz);
    wx = w[0];
    wy = w[1];
    wz = w[2];
  }

  /**
   * @brief Linearly map displacement/bond vectors v -> H_new * H_old^{-1} * v.
   */
  template<typename VectorType>
  void adjustVectorsTo(VectorType& vectors, const Box& newBox) const
  {
    INVALIDARG_EXP_IFN(
      vectors.size() % 3 == 0,
      "Expect coordinates to be in order x, y, z, repeatedly.");
    if (vectors.size() == 0) {
      return;
    }

    const Eigen::Index nVecs = static_cast<Eigen::Index>(vectors.size() / 3);
    auto applyLinear = [&](auto mat) {
      if (this->orthogonal && newBox.orthogonal) {
        const Eigen::Array3d scale = (newBox.L / this->L);
        // in-place, one pass
#pragma omp parallel for schedule(static) if (nVecs > kMinVectorsForOpenMP)
        for (Eigen::Index col = 0; col < nVecs; ++col) {
          mat.col(col).array() *= scale;
        }
      } else {
        const Eigen::Matrix3d F = this->getDeformationGradientTo(newBox);
#pragma omp parallel for schedule(static) if (nVecs > kMinVectorsForOpenMP)
        for (Eigen::Index col = 0; col < nVecs; ++col) {
          const Eigen::Vector3d transformed = F * mat.col(col);
          mat.col(col) = transformed;
        }
      }
    };

    if constexpr (std::is_base_of_v<Eigen::MatrixBase<std::decay_t<VectorType>>,
                                    std::decay_t<VectorType>>) {
      applyLinear(vectors.reshaped(3, nVecs));
    } else {
      applyLinear(Eigen::Map<Eigen::Matrix3Xd>(vectors.data(), 3, nVecs));
    }
  }

  /**
   * @brief Affinely map point positions r -> r0_new + F * (r - r0_old).
   */
  template<typename VectorType>
  void adjustPositionsTo(VectorType& positions, const Box& newBox) const
  {
    INVALIDARG_EXP_IFN(
      positions.size() % 3 == 0,
      "Expect coordinates to be in order x, y, z, repeatedly.");
    if (positions.size() == 0) {
      return;
    }

    const Eigen::Index nVecs = static_cast<Eigen::Index>(positions.size() / 3);

    auto applyAffine = [&](auto mat) {
      if (this->orthogonal && newBox.orthogonal) {
        const Eigen::Array3d scale = newBox.L / this->L;
        const Eigen::Array3d shiftArr =
          newBox.loCoords - (scale * this->loCoords);
        const bool hasShift = (shiftArr != 0.0).any();
        // in-place, scaling and shift fused in a single pass
        // (scale * x + shift is the same operation sequence as scaling and
        // then shifting)
#pragma omp parallel for schedule(static) if (nVecs > kMinVectorsForOpenMP)
        for (Eigen::Index col = 0; col < nVecs; ++col) {
          if (hasShift) {
            mat.col(col).array() = mat.col(col).array() * scale + shiftArr;
          } else {
            mat.col(col).array() *= scale;
          }
        }
      } else {
        const Eigen::Matrix3d F = this->getDeformationGradientTo(newBox);
        const Eigen::Vector3d originShift =
          newBox.loCoords.matrix() - (F * this->loCoords.matrix());
        const bool hasShift = originShift.squaredNorm() > 0.0;
#pragma omp parallel for schedule(static) if (nVecs > kMinVectorsForOpenMP)
        for (Eigen::Index col = 0; col < nVecs; ++col) {
          const Eigen::Vector3d transformed = F * mat.col(col);
          if (hasShift) {
            mat.col(col) = transformed + originShift;
          } else {
            mat.col(col) = transformed;
          }
        }
      }
    };

    if constexpr (std::is_base_of_v<Eigen::MatrixBase<std::decay_t<VectorType>>,
                                    std::decay_t<VectorType>>) {
      applyAffine(positions.reshaped(3, nVecs));
    } else {
      applyAffine(Eigen::Map<Eigen::Matrix3Xd>(positions.data(), 3, nVecs));
    }
  }

  template<typename VectorType>
  void adjustCoordinatesTo(VectorType& coords, const Box& newBox) const
  {
    this->adjustPositionsTo(coords, newBox);
  }

  /**
   * @brief Wrap each 3D distance vector into the Voronoi / Wigner-Seitz
   * minimum-image cell, in-place.
   *
   * @param distances a contiguous container of doubles, in order x, y, z,
   * repeatedly
   */
  template<typename VectorType>
  inline void handlePBC(VectorType& distances) const
  {
    if constexpr (requires { requires VectorType::SizeAtCompileTime == 3; }) {
      distances += this->computeMinimumImageOffsetSingle(distances);
    } else {
      if constexpr (requires { VectorType::InnerStrideAtCompileTime; }) {
        static_assert(VectorType::IsVectorAtCompileTime &&
                        VectorType::InnerStrideAtCompileTime == 1,
                      "Require distances to be contiguous to handle PBC.");
      }
      INVALIDARG_EXP_IFN(
        distances.size() % 3 == 0,
        "Require distances to be a multiple of 3 to handle PBC.");
      const Eigen::Index size = static_cast<Eigen::Index>(distances.size());
      if (this->orthogonal) {
        this->wrapOrthogonal({ distances.data(), size });
        return;
      }
      Eigen::Map<Eigen::Matrix3Xd> mat(distances.data(), 3, size / 3);
      const Eigen::Index nCols = mat.cols();
#pragma omp parallel for schedule(static) if (nCols > kMinVectorsForOpenMP)
      for (Eigen::Index col = 0; col < nCols; ++col) {
        const Eigen::Vector3d diff = mat.col(col);
        mat.col(col) += this->computeMinimumImageOffsetSingle(diff);
      }
    }
  }

  /**
   * @brief Interpolate smoothly (with linear volume evolution) between this box
   * and @p other.
   */
  [[nodiscard]] Box interpolate(const Box& other, double f) const;

  [[nodiscard]] Box getBoundingBox() const
  {
    if (this->orthogonal) {
      return { *this };
    }
    const Eigen::Vector3d lo =
      this->loCoords.matrix() + this->cellMatrix.cwiseMin(0.0).rowwise().sum();
    const Eigen::Vector3d hi =
      this->loCoords.matrix() + this->cellMatrix.cwiseMax(0.0).rowwise().sum();
    return { lo[0], hi[0], lo[1], hi[1], lo[2], hi[2] };
  }
};

} // namespace pylimer_tools::entities
