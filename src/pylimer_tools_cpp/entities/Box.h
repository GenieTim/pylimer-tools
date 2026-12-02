#pragma once

#include "../utils/utilityMacros.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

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
  Eigen::Array3d boxHalfs = Eigen::Array3d::Constant(0.5);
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
                                 Eigen::Array3d& normSq)
  {
    mu.setIdentity();
    for (Eigen::Index i = 0; i < 3; ++i) {
      ortho.col(i) = basis.col(i);
      for (Eigen::Index j = 0; j < i; ++j) {
        const double coeff = basis.col(i).dot(ortho.col(j)) / normSq[j];
        mu(i, j) = coeff;
        ortho.col(i) -= coeff * ortho.col(j);
      }
      normSq[i] = ortho.col(i).squaredNorm();
    }
  }

  void populateVoronoiVectors()
  {
    static constexpr std::array<std::array<int, 3>, 13> kVoronoiTriplets = { {
      { 1, 0, 0 },
      { 0, 1, 0 },
      { 0, 0, 1 },
      { 1, 1, 0 },
      { 1, -1, 0 },
      { 1, 0, 1 },
      { 1, 0, -1 },
      { 0, 1, 1 },
      { 0, 1, -1 },
      { 1, 1, 1 },
      { 1, 1, -1 },
      { 1, -1, 1 },
      { 1, -1, -1 },
    } };
    double minVecNormSq = std::numeric_limits<double>::infinity();
    for (size_t idx = 0; idx < 13; ++idx) {
      const std::array<int, 3>& t = kVoronoiTriplets[idx];
      const Eigen::Vector3d w =
        static_cast<double>(t[0]) * this->reducedCellMatrix.col(0) +
        static_cast<double>(t[1]) * this->reducedCellMatrix.col(1) +
        static_cast<double>(t[2]) * this->reducedCellMatrix.col(2);
      const double normSq = w.squaredNorm();
      this->voronoiVectors[idx] = w;
      this->voronoiHalfNormSq[idx] = 0.5 * normSq;
      minVecNormSq = std::min(minVecNormSq, normSq);
    }
    this->safeInscribedRadiusSq = 0.249999 * minVecNormSq;
  }

  [[nodiscard]] Eigen::Vector3d computeMinimumImageOffsetSingle(
    const Eigen::Vector3d& diff) const
  {
    if (this->orthogonal) {
      return -(this->L * (diff.array() * this->oneOverL).rint()).matrix();
    }
    const Eigen::Vector3d n =
      (this->reducedCellMatrixInv * diff).array().rint().matrix();
    Eigen::Vector3d offset = -this->reducedCellMatrix * n;
    Eigen::Vector3d v = diff + offset;
    if (v.squaredNorm() <= this->safeInscribedRadiusSq) {
      return offset;
    }
    bool improved = true;
    for (int pass = 0; pass < 16 && improved; ++pass) {
      improved = false;
      for (size_t m = 0; m < 13; ++m) {
        const Eigen::Vector3d& w = this->voronoiVectors[m];
        const double halfNormSq = this->voronoiHalfNormSq[m];
        const double dot = v.dot(w);
        if (std::abs(dot) > halfNormSq * (1.0 + 1e-12)) {
          const double q = std::rint(dot / (2.0 * halfNormSq));
          if (q != 0.0) {
            v -= q * w;
            offset -= q * w;
            improved = true;
          }
        }
      }
    }
    return offset;
  }

  [[nodiscard]] bool isUpperTriangularWithPosDiag() const
  {
    return this->cellMatrix(1, 0) == 0.0 && this->cellMatrix(2, 0) == 0.0 &&
           this->cellMatrix(2, 1) == 0.0 && this->cellMatrix(0, 0) > 0.0 &&
           this->cellMatrix(1, 1) > 0.0 && this->cellMatrix(2, 2) > 0.0;
  }

  [[nodiscard]] bool isLowerTriangularWithPosDiag() const
  {
    return this->cellMatrix(0, 1) == 0.0 && this->cellMatrix(0, 2) == 0.0 &&
           this->cellMatrix(1, 2) == 0.0 && this->cellMatrix(0, 0) > 0.0 &&
           this->cellMatrix(1, 1) > 0.0 && this->cellMatrix(2, 2) > 0.0;
  }

  static void polarDecomposition(const Eigen::Matrix3d& H,
                                 Eigen::Matrix3d& R,
                                 Eigen::Matrix3d& U)
  {
    const Eigen::JacobiSVD<Eigen::Matrix3d> svd(
      H, Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d uMat = svd.matrixU();
    const Eigen::Matrix3d vMat = svd.matrixV();
    Eigen::Vector3d sVec = svd.singularValues();
    if ((uMat * vMat.transpose()).determinant() < 0.0) {
      uMat.col(2) = -uMat.col(2);
      sVec[2] = -sVec[2];
    }
    R = uMat * vMat.transpose();
    U = vMat * sVec.asDiagonal() * vMat.transpose();
  }

protected:
  [[nodiscard]] inline double minImageDistance(const double dcoord,
                                               const int coord) const
  {
    return dcoord -
           (this->L[coord] * std::nearbyint(dcoord * this->oneOverL[coord]));
  }

  template<typename Derived>
  inline void minImageDistance(Eigen::MatrixBase<Derived>& coords) const
  {
    auto reshapedCoords = coords.reshaped(3, coords.size() / 3);
    reshapedCoords -=
      ((reshapedCoords.array().colwise() * this->oneOverL).rint().colwise() *
       this->L)
        .matrix();
  }

  template<typename VectorType>
  inline VectorType minImageDistancesStdContainer(VectorType& coords) const
  {
    INVALIDARG_EXP_IFN(
      coords.size() % 3 == 0,
      "Expect coordinates to be in order x, y, z, repeatedly.");
    if (this->orthogonal) {
      for (size_t i = 0; i < coords.size(); ++i) {
        coords[i] = this->minImageDistance(coords[i], static_cast<int>(i % 3));
      }
      return coords;
    }
    Eigen::Map<Eigen::Matrix3Xd> mat(
      coords.data(), 3, static_cast<Eigen::Index>(coords.size() / 3));
    for (Eigen::Index col = 0; col < mat.cols(); ++col) {
      const Eigen::Vector3d diff = mat.col(col);
      mat.col(col) = diff + this->computeMinimumImageOffsetSingle(diff);
    }
    return coords;
  }

  void recomputeBoxProperties()
  {
    INVALIDARG_EXP_IFN(this->loCoords.allFinite() &&
                         this->cellMatrix.allFinite(),
                       "Box origin and cell matrix must have finite entries.");
    this->volume = this->cellMatrix.determinant();
    INVALIDARG_EXP_IFN(
      std::isfinite(this->volume) && this->volume > 0.0,
      "Box cell matrix must be right-handed with positive volume.");
    this->cellMatrixInv = this->cellMatrix.inverse();
    INVALIDARG_EXP_IFN(this->cellMatrixInv.allFinite(),
                       "Box cell matrix must be invertible.");

    bool allOffDiagZero = true;
    for (Eigen::Index i = 0; i < 3; ++i) {
      for (Eigen::Index j = 0; j < 3; ++j) {
        if (i != j && this->cellMatrix(i, j) != 0.0) {
          allOffDiagZero = false;
          break;
        }
      }
      if (!allOffDiagZero) {
        break;
      }
    }
    const bool posDiag = this->cellMatrix(0, 0) > 0.0 &&
                         this->cellMatrix(1, 1) > 0.0 &&
                         this->cellMatrix(2, 2) > 0.0;
    this->orthogonal = allOffDiagZero && posDiag;

    const bool upperTri = this->cellMatrix(1, 0) == 0.0 &&
                          this->cellMatrix(2, 0) == 0.0 &&
                          this->cellMatrix(2, 1) == 0.0;
    const bool lowerTri = this->cellMatrix(0, 1) == 0.0 &&
                          this->cellMatrix(0, 2) == 0.0 &&
                          this->cellMatrix(1, 2) == 0.0;
    if ((upperTri || lowerTri) && posDiag) {
      this->L = this->cellMatrix.diagonal().array();
    } else {
      for (Eigen::Index col = 0; col < 3; ++col) {
        this->L[col] = this->cellMatrix.col(col).norm();
      }
    }
    this->boxHalfs = 0.5 * this->L;
    this->oneOverL = 1.0 / this->L;
    this->hiCoords = this->loCoords + this->L;

    if (this->orthogonal) {
      this->reducedCellMatrix = this->cellMatrix;
      this->reducedCellMatrixInv = this->cellMatrixInv;
      this->reducedPerpThickness = this->L;
      this->populateVoronoiVectors();
      return;
    }

    // 3D LLL lattice basis reduction followed by greedy Minkowski shortening
    Eigen::Matrix3d B = this->cellMatrix;
    Eigen::Matrix3d ortho = Eigen::Matrix3d::Zero();
    Eigen::Matrix3d mu = Eigen::Matrix3d::Identity();
    Eigen::Array3d normSq = Eigen::Array3d::Zero();
    computeGramSchmidt(B, ortho, mu, normSq);

    constexpr double delta = 0.99;
    Eigen::Index k = 1;
    int lllIter = 0;
    while (k < 3 && lllIter < 500) {
      ++lllIter;
      for (Eigen::Index j = k - 1; j >= 0; --j) {
        const double q = std::round(mu(k, j));
        if (q != 0.0) {
          B.col(k) -= q * B.col(j);
          computeGramSchmidt(B, ortho, mu, normSq);
        }
      }
      if (normSq[k] >= (delta - mu(k, k - 1) * mu(k, k - 1)) * normSq[k - 1]) {
        ++k;
      } else {
        B.col(k).swap(B.col(k - 1));
        computeGramSchmidt(B, ortho, mu, normSq);
        k = (k > 1) ? (k - 1) : 1;
      }
    }

    bool shortened = true;
    for (int pass = 0; pass < 100 && shortened; ++pass) {
      shortened = false;
      for (int c0 = -1; c0 <= 1; ++c0) {
        for (int c1 = -1; c1 <= 1; ++c1) {
          for (int c2 = -1; c2 <= 1; ++c2) {
            const int nActive =
              (c0 != 0 ? 1 : 0) + (c1 != 0 ? 1 : 0) + (c2 != 0 ? 1 : 0);
            if (nActive < 2) {
              continue;
            }
            const Eigen::Vector3d candidate =
              static_cast<double>(c0) * B.col(0) +
              static_cast<double>(c1) * B.col(1) +
              static_cast<double>(c2) * B.col(2);
            const double candSq = candidate.squaredNorm();
            const std::array<int, 3> coeffs = { c0, c1, c2 };
            Eigen::Index worstIdx = -1;
            double worstSq = 0.0;
            for (Eigen::Index j = 0; j < 3; ++j) {
              if (coeffs[static_cast<size_t>(j)] != 0) {
                const double sq = B.col(j).squaredNorm();
                if (sq > worstSq) {
                  worstSq = sq;
                  worstIdx = j;
                }
              }
            }
            if (worstIdx >= 0 && candSq < (1.0 - 1e-12) * worstSq) {
              B.col(worstIdx) = candidate;
              shortened = true;
            }
          }
        }
      }
    }

    for (Eigen::Index i = 0; i < 2; ++i) {
      for (Eigen::Index j = i + 1; j < 3; ++j) {
        if (B.col(j).squaredNorm() < B.col(i).squaredNorm()) {
          B.col(i).swap(B.col(j));
        }
      }
    }
    if (B.determinant() < 0.0) {
      B.col(2) = -B.col(2);
    }

    this->reducedCellMatrix = B;
    this->reducedCellMatrixInv = B.inverse();
    for (Eigen::Index d = 0; d < 3; ++d) {
      this->reducedPerpThickness[d] =
        1.0 / this->reducedCellMatrixInv.row(d).norm();
    }
    this->populateVoronoiVectors();
  }

public:
  explicit Box(const double Lx = 1.0,
               const double Ly = 1.0,
               const double Lz = 1.0)
  {
    INVALIDARG_EXP_IFN(std::isfinite(Lx) && std::isfinite(Ly) &&
                         std::isfinite(Lz) && Lx > 0.0 && Ly > 0.0 && Lz > 0.0,
                       "The box must be instantiated with positive lengths.");
    this->loCoords.setZero();
    this->cellMatrix = Eigen::DiagonalMatrix<double, 3>(Lx, Ly, Lz);
    this->recomputeBoxProperties();
  }

  Box(const double xLo,
      const double xHi,
      const double yLo,
      const double yHi,
      const double zLo,
      const double zHi)
  {
    INVALIDARG_EXP_IFN(std::isfinite(xLo) && std::isfinite(xHi) &&
                         std::isfinite(yLo) && std::isfinite(yHi) &&
                         std::isfinite(zLo) && std::isfinite(zHi) &&
                         xHi > xLo && yHi > yLo && zHi > zLo,
                       "The box must be instantiated with positive lengths.");
    this->loCoords = Eigen::Array3d(xLo, yLo, zLo);
    this->cellMatrix =
      Eigen::DiagonalMatrix<double, 3>(xHi - xLo, yHi - yLo, zHi - zLo);
    this->recomputeBoxProperties();
  }

  Box(const double xLo,
      const double xHi,
      const double yLo,
      const double yHi,
      const double zLo,
      const double zHi,
      const double xy,
      const double xz,
      const double yz)
  {
    INVALIDARG_EXP_IFN(
      std::isfinite(xLo) && std::isfinite(xHi) && std::isfinite(yLo) &&
        std::isfinite(yHi) && std::isfinite(zLo) && std::isfinite(zHi) &&
        std::isfinite(xy) && std::isfinite(xz) && std::isfinite(yz) &&
        xHi > xLo && yHi > yLo && zHi > zLo,
      "The triclinic box must have finite bounds, finite tilts, and positive "
      "lengths.");
    this->loCoords = Eigen::Array3d(xLo, yLo, zLo);
    this->cellMatrix << (xHi - xLo), xy, xz, 0.0, (yHi - yLo), yz, 0.0, 0.0,
      (zHi - zLo);
    this->recomputeBoxProperties();
  }

  explicit Box(const Eigen::Matrix3d& cellMat,
               const Eigen::Vector3d& origin = Eigen::Vector3d::Zero())
  {
    this->loCoords = origin.array();
    this->cellMatrix = cellMat;
    this->recomputeBoxProperties();
  }

  [[nodiscard]] static Box fromCellMatrix(
    const Eigen::Matrix3d& cellMat,
    const Eigen::Vector3d& origin = Eigen::Vector3d::Zero())
  {
    return Box(cellMat, origin);
  }

  [[nodiscard]] static Box fromLatticeVectors(
    const Eigen::Vector3d& a,
    const Eigen::Vector3d& b,
    const Eigen::Vector3d& c,
    const Eigen::Vector3d& origin = Eigen::Vector3d::Zero())
  {
    Eigen::Matrix3d H;
    H.col(0) = a;
    H.col(1) = b;
    H.col(2) = c;
    return Box(H, origin);
  }

  [[nodiscard]] static Eigen::Matrix3d simpleShearDeformationGradient(
    const double shearMagnitude,
    const ShearPlane plane = ShearPlane::XY)
  {
    INVALIDARG_EXP_IFN(std::isfinite(shearMagnitude),
                       "Shear magnitude must be finite.");
    Eigen::Matrix3d F = Eigen::Matrix3d::Identity();
    const std::pair<Eigen::Index, Eigen::Index> axes = getShearPlaneAxes(plane);
    F(axes.first, axes.second) = shearMagnitude;
    return F;
  }

  Box(const Box& other) = default;
  Box& operator=(const Box& other) = default;
  Box(Box&& other) noexcept = default;
  Box& operator=(Box&& other) noexcept = default;

  inline bool operator==(const Box& rhs) const
  {
    return (this->loCoords == rhs.loCoords).all() &&
           (this->cellMatrix == rhs.cellMatrix);
  }

  inline bool operator!=(const Box& rhs) const { return !(*this == rhs); }

  void applySimpleShear(const double shearMagnitude,
                        const int newShearDirection = 0)
  {
    INVALIDARG_EXP_IFN(std::isfinite(shearMagnitude),
                       "Shear magnitude must be finite.");
    if (newShearDirection < 0 || newShearDirection > 2) {
      this->cellMatrix =
        Eigen::DiagonalMatrix<double, 3>(this->L[0], this->L[1], this->L[2]);
      this->recomputeBoxProperties();
      return;
    }
    INVALIDARG_EXP_IFN(
      this->cellMatrix(0, 0) > 0.0 && this->cellMatrix(1, 1) > 0.0 &&
        this->cellMatrix(2, 2) > 0.0,
      "applySimpleShear requires positive diagonal box lengths; use "
      "applyDeformationGradient() for rotated or general boxes.");
    const Eigen::Array3d diagL = this->cellMatrix.diagonal().array();
    this->cellMatrix =
      Eigen::DiagonalMatrix<double, 3>(diagL[0], diagL[1], diagL[2]);
    const Eigen::Index d = newShearDirection;
    const Eigen::Index nextD = (d + 1) % 3;
    this->cellMatrix(d, nextD) = shearMagnitude * diagL[nextD];
    this->recomputeBoxProperties();
  }

  void applySimpleShear(const double shearMagnitude, const ShearPlane plane)
  {
    INVALIDARG_EXP_IFN(std::isfinite(shearMagnitude),
                       "Shear magnitude must be finite.");
    INVALIDARG_EXP_IFN(
      this->cellMatrix(0, 0) > 0.0 && this->cellMatrix(1, 1) > 0.0 &&
        this->cellMatrix(2, 2) > 0.0,
      "applySimpleShear requires positive diagonal box lengths; use "
      "applyDeformationGradient() for rotated or general boxes.");
    const Eigen::Array3d diagL = this->cellMatrix.diagonal().array();
    this->cellMatrix =
      Eigen::DiagonalMatrix<double, 3>(diagL[0], diagL[1], diagL[2]);
    const std::pair<Eigen::Index, Eigen::Index> axes = getShearPlaneAxes(plane);
    this->cellMatrix(axes.first, axes.second) =
      shearMagnitude * diagL[axes.second];
    this->recomputeBoxProperties();
  }

  void applyDeformationGradient(const Eigen::Matrix3d& F)
  {
    INVALIDARG_EXP_IFN(F.allFinite(),
                       "Deformation gradient F must have finite entries.");
    const double detF = F.determinant();
    INVALIDARG_EXP_IFN(
      std::isfinite(detF) && detF > 0.0,
      "Deformation gradient F must have positive determinant.");
    this->cellMatrix = F * this->cellMatrix;
    this->loCoords = (F * this->loCoords.matrix()).array();
    this->recomputeBoxProperties();
  }

  [[nodiscard]] Box deformedBy(const Eigen::Matrix3d& F) const
  {
    Box copy(*this);
    copy.applyDeformationGradient(F);
    return copy;
  }

  [[nodiscard]] Box withSimpleShear(
    const double shearMagnitude,
    const ShearPlane plane = ShearPlane::XY) const
  {
    return this->deformedBy(
      simpleShearDeformationGradient(shearMagnitude, plane));
  }

  [[nodiscard]] Eigen::Matrix3d getDeformationGradientTo(
    const Box& newBox) const
  {
    return newBox.cellMatrix * this->cellMatrixInv;
  }

  [[nodiscard]] Box getLammpsTiltReducedBox() const
  {
    RUNTIME_EXP_IFN(this->isLammpsTriclinic(),
                    "getLammpsTiltReducedBox requires an upper-triangular "
                    "LAMMPS triclinic box.");
    const double lx = this->cellMatrix(0, 0);
    const double ly = this->cellMatrix(1, 1);
    const double lz = this->cellMatrix(2, 2);
    double xy = this->cellMatrix(0, 1);
    double xz = this->cellMatrix(0, 2);
    double yz = this->cellMatrix(1, 2);

    xy -= std::round(xy / lx) * lx;
    const double myz = std::round(yz / ly);
    yz -= myz * ly;
    xz -= myz * xy;
    xz -= std::round(xz / lx) * lx;

    return Box(this->loCoords[0],
               this->loCoords[0] + lx,
               this->loCoords[1],
               this->loCoords[1] + ly,
               this->loCoords[2],
               this->loCoords[2] + lz,
               xy,
               xz,
               yz);
  }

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
    return Eigen::Array3d(this->cellMatrix.col(0).norm(),
                          this->cellMatrix.col(1).norm(),
                          this->cellMatrix.col(2).norm());
  }
  [[nodiscard]] Eigen::Array3d getPerpendicularThicknesses() const
  {
    return Eigen::Array3d(1.0 / this->cellMatrixInv.row(0).norm(),
                          1.0 / this->cellMatrixInv.row(1).norm(),
                          1.0 / this->cellMatrixInv.row(2).norm());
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

  [[nodiscard]] bool isOrthogonal() const noexcept { return this->orthogonal; }
  [[nodiscard]] bool isTriclinic() const noexcept { return !this->orthogonal; }
  [[nodiscard]] bool isLammpsTriclinic() const
  {
    return this->isUpperTriangularWithPosDiag();
  }

  [[nodiscard]] double getShearMagnitude() const
  {
    const int dir = this->getShearDirection();
    if (dir < 0) {
      return 0.0;
    }
    const Eigen::Index d = dir;
    const Eigen::Index nextD = (d + 1) % 3;
    return this->cellMatrix(d, nextD) / this->cellMatrix(nextD, nextD);
  }

  [[nodiscard]] int getShearDirection() const
  {
    if (this->orthogonal || this->cellMatrix(0, 0) <= 0.0 ||
        this->cellMatrix(1, 1) <= 0.0 || this->cellMatrix(2, 2) <= 0.0) {
      return -1;
    }
    if (this->cellMatrix(0, 2) != 0.0 || this->cellMatrix(1, 0) != 0.0 ||
        this->cellMatrix(2, 1) != 0.0) {
      return -1;
    }
    int activeDir = -1;
    for (int d = 0; d < 3; ++d) {
      const Eigen::Index nextD = (d + 1) % 3;
      if (this->cellMatrix(d, nextD) != 0.0) {
        if (activeDir != -1) {
          return -1;
        }
        activeDir = d;
      }
    }
    return activeDir;
  }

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
    return this->cellMatrix * Eigen::Vector3d(static_cast<double>(nx),
                                              static_cast<double>(ny),
                                              static_cast<double>(nz));
  }

  template<typename T>
  inline std::vector<T> minImageDistances(std::vector<T>& coords) const
  {
    return this->minImageDistancesStdContainer(coords);
  }

  template<typename T, size_t N>
  inline std::array<T, N> minImageDistances(std::array<T, N>& coords) const
  {
    return this->minImageDistancesStdContainer(coords);
  }

  template<typename Derived>
  inline void minImageDistances(Eigen::MatrixBase<Derived>& coords) const
  {
    INVALIDARG_EXP_IFN(
      coords.size() % 3 == 0,
      "Expect coordinates to be in order x, y, z, repeatedly.");
    if (this->orthogonal) {
      this->minImageDistance(coords);
      return;
    }
    auto mat = coords.reshaped(3, coords.size() / 3);
    for (Eigen::Index col = 0; col < mat.cols(); ++col) {
      const Eigen::Vector3d diff = mat.col(col);
      mat.col(col) = diff + this->computeMinimumImageOffsetSingle(diff);
    }
  }

  /**
   * @brief Compute the periodic lattice offset required to wrap each 3D
   * distance vector into the Voronoi / Wigner-Seitz minimum-image cell.
   */
  [[nodiscard]] Eigen::VectorXd getOffset(
    const Eigen::Ref<const Eigen::VectorXd>& distanceVec) const
  {
    INVALIDARG_EXP_IFN(
      distanceVec.size() % 3 == 0,
      "Expect coordinates to be in order x, y, z, repeatedly.");
    const Eigen::Index nVecs = distanceVec.size() / 3;
    Eigen::VectorXd offset(distanceVec.size());
    if (nVecs == 0) {
      return offset;
    }
    if (this->orthogonal) {
      offset.reshaped(3, nVecs) =
        -((distanceVec.reshaped(3, nVecs).array().colwise() * this->oneOverL)
            .rint()
            .colwise() *
          this->L)
           .matrix();
      return offset;
    }

    const auto distMat = distanceVec.reshaped(3, nVecs);
    auto offsetMat = offset.reshaped(3, nVecs);
    const Eigen::Matrix3Xd nMat =
      (this->reducedCellMatrixInv * distMat).array().rint().matrix();
    offsetMat = -this->reducedCellMatrix * nMat;
    for (Eigen::Index col = 0; col < nVecs; ++col) {
      Eigen::Vector3d v = distMat.col(col) + offsetMat.col(col);
      if (v.squaredNorm() <= this->safeInscribedRadiusSq) {
        continue;
      }
      Eigen::Vector3d colOff = offsetMat.col(col);
      bool improved = true;
      for (int pass = 0; pass < 16 && improved; ++pass) {
        improved = false;
        for (size_t m = 0; m < 13; ++m) {
          const Eigen::Vector3d& w = this->voronoiVectors[m];
          const double halfNormSq = this->voronoiHalfNormSq[m];
          const double dot = v.dot(w);
          if (std::abs(dot) > halfNormSq * (1.0 + 1e-12)) {
            const double q = std::rint(dot / (2.0 * halfNormSq));
            if (q != 0.0) {
              v -= q * w;
              colOff -= q * w;
              improved = true;
            }
          }
        }
      }
      offsetMat.col(col) = colOff;
    }
    return offset;
  }

  [[nodiscard]] bool isValidOffset(
    const Eigen::Ref<const Eigen::VectorXd>& offset,
    const double precision = 1e-5) const
  {
    if (offset.size() % 3 != 0 || !std::isfinite(precision) ||
        precision <= 0.0) {
      return false;
    }
    const Eigen::Index nVecs = offset.size() / 3;
    if (nVecs == 0) {
      return true;
    }
    if (!offset.allFinite()) {
      return false;
    }
    if (this->orthogonal) {
      const auto reshapedOffset = offset.reshaped(3, nVecs).array();
      const auto multiples = reshapedOffset.colwise() / this->L;
      return ((reshapedOffset.abs() <= precision) ||
              ((multiples - multiples.round()).abs() < precision))
        .all();
    }

    const auto offsetMat = offset.reshaped(3, nVecs);
    const Eigen::Matrix3Xd frac = this->reducedCellMatrixInv * offsetMat;
    const Eigen::Matrix3Xd fracRound = frac.array().round().matrix();
    const double precSq = precision * precision;
    for (Eigen::Index col = 0; col < nVecs; ++col) {
      if (offsetMat.col(col).squaredNorm() <= precSq) {
        continue;
      }
      if (!((frac.col(col) - fracRound.col(col)).cwiseAbs().maxCoeff() <
            precision)) {
        return false;
      }
    }
    return true;
  }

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
        mat.array().colwise() *= (newBox.L / this->L);
      } else {
        const Eigen::Matrix3d F = this->getDeformationGradientTo(newBox);
        mat = (F * mat).eval();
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
    const Eigen::Matrix3d F = this->getDeformationGradientTo(newBox);
    const Eigen::Vector3d originShift =
      newBox.loCoords.matrix() - (F * this->loCoords.matrix());

    auto applyAffine = [&](auto mat) {
      if (this->orthogonal && newBox.orthogonal) {
        mat.array().colwise() *= (newBox.L / this->L);
      } else {
        mat = (F * mat).eval();
      }
      if (originShift.squaredNorm() > 0.0) {
        mat.colwise() += originShift;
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

  template<typename VectorType>
  inline void handlePBC(VectorType& distances) const
  {
    INVALIDARG_EXP_IFN(
      distances.size() % 3 == 0,
      "Require distances to be a multiple of 3 to handle PBC.");
    if (distances.size() == 0) {
      return;
    }
    if (this->orthogonal) {
      this->minImageDistances(distances);
      return;
    }
    const Eigen::Index nVecs = static_cast<Eigen::Index>(distances.size() / 3);
    if constexpr (std::is_base_of_v<Eigen::MatrixBase<std::decay_t<VectorType>>,
                                    std::decay_t<VectorType>>) {
      auto mat = distances.reshaped(3, nVecs);
      for (Eigen::Index col = 0; col < nVecs; ++col) {
        const Eigen::Vector3d diff = mat.col(col);
        mat.col(col) = diff + this->computeMinimumImageOffsetSingle(diff);
      }
    } else {
      Eigen::Map<Eigen::Matrix3Xd> mat(distances.data(), 3, nVecs);
      for (Eigen::Index col = 0; col < nVecs; ++col) {
        const Eigen::Vector3d diff = mat.col(col);
        mat.col(col) = diff + this->computeMinimumImageOffsetSingle(diff);
      }
    }
  }

  /**
   * @brief Interpolate smoothly (with linear volume evolution) between this box
   * and @p other.
   */
  [[nodiscard]] Box interpolate(const Box& other, const double f) const
  {
    INVALIDARG_EXP_IFN(std::isfinite(f) && f >= 0.0 && f <= 1.0,
                       "Interpolation factor f must lie in [0, 1].");
    if (f == 0.0) {
      return *this;
    }
    if (f == 1.0) {
      return other;
    }

    const bool bothUpper = this->isUpperTriangularWithPosDiag() &&
                           other.isUpperTriangularWithPosDiag();
    const bool bothLower = this->isLowerTriangularWithPosDiag() &&
                           other.isLowerTriangularWithPosDiag();
    if (bothUpper || bothLower) {
      const double lx0 = this->cellMatrix(0, 0);
      const double ly0 = this->cellMatrix(1, 1);
      const double lz0 = this->cellMatrix(2, 2);
      const double lx1 = other.cellMatrix(0, 0);
      const double ly1 = other.cellMatrix(1, 1);
      const double lz1 = other.cellMatrix(2, 2);
      const double newLx = (1.0 - f) * lx0 + f * lx1;
      const double newLy = ((lx0 * ly0 * (1.0 - f)) + (lx1 * ly1 * f)) / newLx;
      const double newLz =
        ((this->volume * (1.0 - f)) + (other.volume * f)) / (newLx * newLy);

      Eigen::Matrix3d newH =
        ((1.0 - f) * this->cellMatrix) + (f * other.cellMatrix);
      newH(0, 0) = newLx;
      newH(1, 1) = newLy;
      newH(2, 2) = newLz;

      const Eigen::Array3d newDiag(newLx, newLy, newLz);
      const Eigen::Array3d oldDiag(lx0, ly0, lz0);
      const Eigen::Array3d otherDiag(lx1, ly1, lz1);
      const Eigen::Array3d newLo = (((1.0 - f) * (this->loCoords / oldDiag)) +
                                    (f * (other.loCoords / otherDiag))) *
                                   newDiag;
      return Box(newH, newLo.matrix());
    }

    const double targetVol = ((1.0 - f) * this->volume) + (f * other.volume);
    const Eigen::Matrix3d hLin =
      ((1.0 - f) * this->cellMatrix) + (f * other.cellMatrix);
    const double detLin = hLin.determinant();
    Eigen::Matrix3d newH;
    if (std::isfinite(detLin) && detLin > 1e-8 * targetVol) {
      newH = std::cbrt(targetVol / detLin) * hLin;
    } else {
      Eigen::Matrix3d r0, u0, r1, u1;
      polarDecomposition(this->cellMatrix, r0, u0);
      polarDecomposition(other.cellMatrix, r1, u1);
      const Eigen::AngleAxisd relAngleAxis(r0.transpose() * r1);
      const Eigen::Matrix3d rInterp =
        r0 * Eigen::AngleAxisd(f * relAngleAxis.angle(), relAngleAxis.axis())
               .toRotationMatrix();
      const Eigen::Matrix3d uInterp = ((1.0 - f) * u0) + (f * u1);
      const Eigen::Matrix3d hRaw = rInterp * uInterp;
      newH = std::cbrt(targetVol / hRaw.determinant()) * hRaw;
    }
    const Eigen::Vector3d newLo =
      (((1.0 - f) * this->loCoords) + (f * other.loCoords)).matrix();
    return Box(newH, newLo);
  }

  [[nodiscard]] Box getBoundingBox() const
  {
    if (this->orthogonal) {
      return { *this };
    }
    Eigen::Vector3d lo = this->loCoords.matrix();
    Eigen::Vector3d hi = this->loCoords.matrix();
    for (Eigen::Index col = 0; col < 3; ++col) {
      lo += this->cellMatrix.col(col).cwiseMin(0.0);
      hi += this->cellMatrix.col(col).cwiseMax(0.0);
    }
    return { lo[0], hi[0], lo[1], hi[1], lo[2], hi[2] };
  }

#ifdef CEREALIZABLE
  template<class Archive>
  void save(Archive& ar) const
  {
    ar(loCoords, cellMatrix);
  }

  template<class Archive>
  void load(Archive& ar)
  {
    ar(loCoords, cellMatrix);
    this->recomputeBoxProperties();
  }
#endif // CEREALIZABLE
};

} // namespace pylimer_tools::entities
