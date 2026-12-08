#include "Box.h"

#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/SVD>

namespace pylimer_tools::entities {

void
Box::computeGramSchmidt(const Eigen::Matrix3d& basis,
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

void
Box::populateVoronoiVectors()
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

Eigen::Vector3d
Box::computeMinimumImageOffsetSingle(const Eigen::Vector3d& diff) const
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

void
Box::polarDecomposition(const Eigen::Matrix3d& H,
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

void
Box::recomputeBoxProperties()
{
  INVALIDARG_EXP_IFN(this->loCoords.allFinite() && this->cellMatrix.allFinite(),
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
          const Eigen::Vector3d candidate = static_cast<double>(c0) * B.col(0) +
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

Box::Box(const double Lx, const double Ly, const double Lz)
{
  INVALIDARG_EXP_IFN(std::isfinite(Lx) && std::isfinite(Ly) &&
                       std::isfinite(Lz) && Lx > 0.0 && Ly > 0.0 && Lz > 0.0,
                     "The box must be instantiated with positive lengths.");
  this->loCoords.setZero();
  this->cellMatrix = Eigen::DiagonalMatrix<double, 3>(Lx, Ly, Lz);
  this->recomputeBoxProperties();
}

Box::Box(const double xLo,
         const double xHi,
         const double yLo,
         const double yHi,
         const double zLo,
         const double zHi)
{
  INVALIDARG_EXP_IFN(std::isfinite(xLo) && std::isfinite(xHi) &&
                       std::isfinite(yLo) && std::isfinite(yHi) &&
                       std::isfinite(zLo) && std::isfinite(zHi) && xHi > xLo &&
                       yHi > yLo && zHi > zLo,
                     "The box must be instantiated with positive lengths.");
  this->loCoords = Eigen::Array3d(xLo, yLo, zLo);
  this->cellMatrix =
    Eigen::DiagonalMatrix<double, 3>(xHi - xLo, yHi - yLo, zHi - zLo);
  this->recomputeBoxProperties();
}

Box::Box(const double xLo,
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

Box::Box(const Eigen::Matrix3d& cellMat, const Eigen::Vector3d& origin)
{
  this->loCoords = origin.array();
  this->cellMatrix = cellMat;
  this->recomputeBoxProperties();
}

Box
Box::fromCellMatrix(const Eigen::Matrix3d& cellMat,
                    const Eigen::Vector3d& origin)
{
  return Box(cellMat, origin);
}

Box
Box::fromLatticeVectors(const Eigen::Vector3d& a,
                        const Eigen::Vector3d& b,
                        const Eigen::Vector3d& c,
                        const Eigen::Vector3d& origin)
{
  Eigen::Matrix3d H = Eigen::Matrix3d::Zero();
  H.col(0) = a;
  H.col(1) = b;
  H.col(2) = c;
  return Box(H, origin);
}

Eigen::Matrix3d
Box::simpleShearDeformationGradient(const double shearMagnitude,
                                    const ShearPlane plane)
{
  INVALIDARG_EXP_IFN(std::isfinite(shearMagnitude),
                     "Shear magnitude must be finite.");
  Eigen::Matrix3d F = Eigen::Matrix3d::Identity();
  const std::pair<Eigen::Index, Eigen::Index> axes = getShearPlaneAxes(plane);
  F(axes.first, axes.second) = shearMagnitude;
  return F;
}

void
Box::applySimpleShear(const double shearMagnitude, const int newShearDirection)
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

void
Box::applySimpleShear(const double shearMagnitude, const ShearPlane plane)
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

void
Box::applyDeformationGradient(const Eigen::Matrix3d& F)
{
  INVALIDARG_EXP_IFN(F.allFinite(),
                     "Deformation gradient F must have finite entries.");
  const double detF = F.determinant();
  INVALIDARG_EXP_IFN(std::isfinite(detF) && detF > 0.0,
                     "Deformation gradient F must have positive determinant.");
  this->cellMatrix = F * this->cellMatrix;
  this->loCoords = (F * this->loCoords.matrix()).array();
  this->recomputeBoxProperties();
}

Box
Box::deformedBy(const Eigen::Matrix3d& F) const
{
  Box copy(*this);
  copy.applyDeformationGradient(F);
  return copy;
}

Box
Box::withSimpleShear(const double shearMagnitude, const ShearPlane plane) const
{
  return this->deformedBy(
    simpleShearDeformationGradient(shearMagnitude, plane));
}

Box
Box::getLammpsTiltReducedBox() const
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

double
Box::getShearMagnitude() const
{
  const int dir = this->getShearDirection();
  if (dir < 0) {
    return 0.0;
  }
  const Eigen::Index d = dir;
  const Eigen::Index nextD = (d + 1) % 3;
  return this->cellMatrix(d, nextD) / this->cellMatrix(nextD, nextD);
}

int
Box::getShearDirection() const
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

Eigen::VectorXd
Box::getOffset(const Eigen::Ref<const Eigen::VectorXd>& distanceVec) const
{
  INVALIDARG_EXP_IFN(distanceVec.size() % 3 == 0,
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

bool
Box::isValidOffset(const Eigen::Ref<const Eigen::VectorXd>& offset,
                   const double precision) const
{
  if (offset.size() % 3 != 0 || !std::isfinite(precision) || precision <= 0.0) {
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

Box
Box::interpolate(const Box& other, const double f) const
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
  Eigen::Matrix3d newH = Eigen::Matrix3d::Zero();
  if (std::isfinite(detLin) && detLin > 1e-8 * targetVol) {
    newH = std::cbrt(targetVol / detLin) * hLin;
  } else {
    Eigen::Matrix3d r0 = Eigen::Matrix3d::Zero();
    Eigen::Matrix3d u0 = Eigen::Matrix3d::Zero();
    Eigen::Matrix3d r1 = Eigen::Matrix3d::Zero();
    Eigen::Matrix3d u1 = Eigen::Matrix3d::Zero();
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

} // namespace pylimer_tools::entities
