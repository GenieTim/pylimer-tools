#include "MEHPForceEvaluator.h"
#include "../utils/utilityMacros.h"
#include "MEHPNetwork.h"
#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace pylimer_tools::sim::mehp {

namespace {

  constexpr double X_C = 0.99999;
  constexpr double X_C2 = X_C * X_C;
  constexpr double DENOM_C = (1.0 - X_C2) * (1.0 + (0.5 * X_C2));
  constexpr double BETA_C = (3.0 * X_C) / DENOM_C;
  constexpr double DBETA_C =
    (3.0 * (1.0 + (0.5 * X_C2) + (1.5 * X_C2 * X_C2))) / (DENOM_C * DENOM_C);

  [[nodiscard]] double getEnergyC()
  {
    static const double energyC = std::log1p(0.5 * X_C2) - std::log1p(-X_C2);
    return energyC;
  }

  void validateSpringVec(const Eigen::Vector3d& springVec)
  {
    INVALIDARG_EXP_IFN(springVec.allFinite(),
                       "Spring vector must have finite components.");
  }

  void validateContourLength(const double contourLength)
  {
    INVALIDARG_EXP_IFN(std::isfinite(contourLength) && contourLength > 0.0,
                       "Spring contour length must be finite and positive.");
  }

  void validateNetworkAndSpringVectors(const MEHPNetwork& net,
                                       const Eigen::VectorXd& springVectors,
                                       const double* const grad)
  {
    INVALIDARG_EXP_IFN(
      springVectors.size() == static_cast<Eigen::Index>(3 * net.nrOfSprings),
      "springVectors size (" + std::to_string(springVectors.size()) +
        ") does not match 3 * net.nrOfSprings (" +
        std::to_string(3 * net.nrOfSprings) + ").");
    INVALIDARG_EXP_IFN(springVectors.allFinite(),
                       "All springVectors entries must be finite.");
    INVALIDARG_EXP_IFN(
      net.springContourLength.size() ==
        static_cast<Eigen::Index>(net.nrOfSprings),
      "net.springContourLength size does not match net.nrOfSprings.");
    INVALIDARG_EXP_IFN(
      net.springIndexA.size() == static_cast<Eigen::Index>(net.nrOfSprings) &&
        net.springIndexB.size() == static_cast<Eigen::Index>(net.nrOfSprings),
      "net.springIndexA / springIndexB sizes do not match net.nrOfSprings.");
    INVALIDARG_EXP_IFN(
      net.springContourLength.allFinite() &&
        (net.springContourLength.array() > 0.0).all(),
      "All spring contour lengths must be finite and positive.");
    if (grad != nullptr) {
      for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
           ++s) {
        const int a = net.springIndexA[s];
        const int b = net.springIndexB[s];
        INVALIDARG_EXP_IFN(
          a >= 0 && static_cast<size_t>(a) < net.nrOfLinks && b >= 0 &&
            static_cast<size_t>(b) < net.nrOfLinks,
          "Spring endpoint link index out of range [0, net.nrOfLinks).");
      }
    }
  }

  [[nodiscard]] double computeNonGaussianSpringEnergyScalar(
    const double r,
    const double contourLength,
    const double kappa,
    const double oneOverl)
  {
    if (r <= 0.0 || kappa == 0.0) {
      return 0.0;
    }
    const double x = (r * oneOverl) / contourLength;
    if (x <= X_C) {
      const double x2 = x * x;
      return kappa * contourLength * (std::log1p(0.5 * x2) - std::log1p(-x2));
    }
    const double dx = x - X_C;
    return kappa * contourLength *
           (getEnergyC() + (BETA_C * dx) + (0.5 * DBETA_C * dx * dx));
  }

  [[nodiscard]] std::pair<double, double> computeNonGaussianEnergyAndForceOverR(
    const double r,
    const double contourLength,
    const double kappa,
    const double oneOverl)
  {
    if (r <= 0.0 || kappa == 0.0) {
      return { 0.0, 0.0 };
    }
    const double x = (r * oneOverl) / contourLength;
    double energy = 0.0;
    double fOverR = 0.0;
    if (x <= X_C) {
      const double x2 = x * x;
      energy = kappa * contourLength * (std::log1p(0.5 * x2) - std::log1p(-x2));
      if (x < 1e-8) {
        fOverR = (3.0 * kappa * oneOverl * oneOverl) / contourLength;
      } else {
        const double linv = (3.0 * x) / ((1.0 - x2) * (1.0 + (0.5 * x2)));
        fOverR = (kappa * oneOverl * linv) / r;
      }
    } else {
      const double dx = x - X_C;
      energy = kappa * contourLength *
               (getEnergyC() + (BETA_C * dx) + (0.5 * DBETA_C * dx * dx));
      const double linv = BETA_C + (DBETA_C * dx);
      fOverR = (kappa * oneOverl * linv) / r;
    }
    return { energy, fOverR };
  }

  [[nodiscard]] double langevinInvDerivative(const double x)
  {
    const double ax = std::abs(x);
    if (ax > X_C) {
      return DBETA_C;
    }
    const double x2 = ax * ax;
    const double denom = (1.0 - x2) * (1.0 + (0.5 * x2));
    return (3.0 * (1.0 + (0.5 * x2) + (1.5 * x2 * x2))) / (denom * denom);
  }

  template<typename SpringEnergyFn, typename SpringForceFn>
  [[nodiscard]] double evaluateNetworkEnergyAndGradientImpl(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const bool is2D,
    double* const grad,
    SpringEnergyFn&& springEnergyFn,
    SpringForceFn&& springForceFn)
  {
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    assert(springVectors.size() == 3 * nSprings);
    assert(net.springContourLength.size() == nSprings);
    if (grad != nullptr) {
      assert(net.springIndexA.size() == nSprings);
      assert(net.springIndexB.size() == nSprings);
      std::fill(grad, grad + (3 * net.nrOfLinks), 0.0);
    }

    double totalEnergy = 0.0;
    if (grad == nullptr) {
      for (Eigen::Index s = 0; s < nSprings; ++s) {
        const double contourLength = net.springContourLength[s];
        const Eigen::Vector3d springVec(springVectors[3 * s],
                                        springVectors[3 * s + 1],
                                        is2D ? 0.0 : springVectors[3 * s + 2]);
        totalEnergy += springEnergyFn(springVec, contourLength);
      }
      return totalEnergy;
    }

    for (Eigen::Index s = 0; s < nSprings; ++s) {
      const double contourLength = net.springContourLength[s];
      const Eigen::Vector3d springVec(springVectors[3 * s],
                                      springVectors[3 * s + 1],
                                      is2D ? 0.0 : springVectors[3 * s + 2]);
      const std::pair<double, Eigen::Vector3d> energyAndForce =
        springForceFn(springVec, contourLength);
      totalEnergy += energyAndForce.first;
      const Eigen::Vector3d& force = energyAndForce.second;
      const size_t a = static_cast<size_t>(net.springIndexA[s]);
      const size_t b = static_cast<size_t>(net.springIndexB[s]);
      assert(a < net.nrOfLinks && b < net.nrOfLinks);
      grad[3 * a] -= force[0];
      grad[3 * a + 1] -= force[1];
      grad[3 * b] += force[0];
      grad[3 * b + 1] += force[1];
      if (!is2D) {
        grad[3 * a + 2] -= force[2];
        grad[3 * b + 2] += force[2];
      }
    }
    return totalEnergy;
  }

  template<typename SpringForceFn>
  [[nodiscard]] Eigen::Matrix3d evaluateStressTensorImpl(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const double volume,
    const bool is2D,
    SpringForceFn&& springForceFn)
  {
    INVALIDARG_EXP_IFN(std::isfinite(volume) && volume > 0.0,
                       "Volume must be finite and positive.");
    validateNetworkAndSpringVectors(net, springVectors, nullptr);
    Eigen::Matrix3d stress = Eigen::Matrix3d::Zero();
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    if (nSprings == 0) {
      return stress;
    }
    const auto springMat = springVectors.reshaped(3, nSprings);
    for (Eigen::Index s = 0; s < nSprings; ++s) {
      const Eigen::Vector3d springVec(
        springMat(0, s), springMat(1, s), is2D ? 0.0 : springMat(2, s));
      const Eigen::Vector3d force =
        springForceFn(springVec, net.springContourLength[s]);
      stress.noalias() += springVec * force.transpose();
    }
    if (is2D) {
      stress.row(2).setZero();
      stress.col(2).setZero();
    }
    stress /= volume;
    return stress;
  }

} // namespace

double
langevin_inv(const double x)
{
  if (x < 0.0) {
    return -langevin_inv(-x);
  }
  if (x > X_C) {
    return BETA_C + (DBETA_C * (x - X_C));
  }
  const double x2 = x * x;
  return (3.0 * x) / ((1.0 - x2) * (1.0 + (0.5 * x2)));
}

double
csch(const double x)
{
  if (x == 0.0) {
    return std::numeric_limits<double>::infinity();
  }
  return 1.0 / std::sinh(x);
}

Eigen::Matrix3d
MEHPForceEvaluator::evaluateSpringStiffness(const Eigen::Vector3d& springVec,
                                            const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  const double h = 1e-6 * std::max(1.0, springVec.norm());
  Eigen::Matrix3d stiffness = Eigen::Matrix3d::Zero();
  for (Eigen::Index col = 0; col < 3; ++col) {
    Eigen::Vector3d drPlus = springVec;
    Eigen::Vector3d drMinus = springVec;
    drPlus[col] += h;
    drMinus[col] -= h;
    const Eigen::Vector3d fPlus =
      this->evaluateSpringForce(drPlus, contourLength);
    const Eigen::Vector3d fMinus =
      this->evaluateSpringForce(drMinus, contourLength);
    stiffness.col(col) = (fPlus - fMinus) / (2.0 * h);
  }
  return stiffness;
}

double
MEHPForceEvaluator::evaluateStressContribution(const Eigen::Vector3d& springVec,
                                               const size_t i,
                                               const size_t j,
                                               const double contourLength) const
{
  INVALIDARG_EXP_IFN(i < 3 && j < 3,
                     "Stress tensor indices must be in [0, 2].");
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  const Eigen::Vector3d force =
    this->evaluateSpringForce(springVec, contourLength);
  return springVec[static_cast<Eigen::Index>(i)] *
         force[static_cast<Eigen::Index>(j)];
}

double
MEHPForceEvaluator::evaluateNetworkEnergyAndGradient(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad) const
{
  validateNetworkAndSpringVectors(net, springVectors, grad);
  return this->evaluateNetworkEnergyAndGradientUnchecked(
    net, springVectors, is2D, grad);
}

double
MEHPForceEvaluator::evaluateNetworkEnergyAndGradientUnchecked(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad) const
{
  return evaluateNetworkEnergyAndGradientImpl(
    net,
    springVectors,
    is2D,
    grad,
    [this](const Eigen::Vector3d& springVec,
           const double contourLength) -> double {
      return this->evaluateSpringEnergy(springVec, contourLength);
    },
    [this](const Eigen::Vector3d& springVec,
           const double contourLength) -> std::pair<double, Eigen::Vector3d> {
      return { this->evaluateSpringEnergy(springVec, contourLength),
               this->evaluateSpringForce(springVec, contourLength) };
    });
}

Eigen::Matrix3d
MEHPForceEvaluator::evaluateStressTensor(const MEHPNetwork& net,
                                         const Eigen::VectorXd& springVectors,
                                         const double volume,
                                         const bool is2D) const
{
  return evaluateStressTensorImpl(
    net,
    springVectors,
    volume,
    is2D,
    [this](const Eigen::Vector3d& springVec,
           const double contourLength) -> Eigen::Vector3d {
      return this->evaluateSpringForce(springVec, contourLength);
    });
}

HookeanForceEvaluator::HookeanForceEvaluator(const double kappaVal)
  : kappa(kappaVal)
{
  INVALIDARG_EXP_IFN(std::isfinite(kappaVal) && kappaVal >= 0.0,
                     "Spring constant kappa must be finite and non-negative.");
}

double
HookeanForceEvaluator::evaluateSpringEnergy(const Eigen::Vector3d& springVec,
                                            const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  return 0.5 * this->kappa * springVec.squaredNorm() / contourLength;
}

Eigen::Vector3d
HookeanForceEvaluator::evaluateSpringForce(const Eigen::Vector3d& springVec,
                                           const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  return (this->kappa / contourLength) * springVec;
}

Eigen::Matrix3d
HookeanForceEvaluator::evaluateSpringStiffness(const Eigen::Vector3d& springVec,
                                               const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  return (this->kappa / contourLength) * Eigen::Matrix3d::Identity();
}

double
HookeanForceEvaluator::evaluateStressContribution(
  const Eigen::Vector3d& springVec,
  const size_t i,
  const size_t j,
  const double contourLength) const
{
  INVALIDARG_EXP_IFN(i < 3 && j < 3,
                     "Stress tensor indices must be in [0, 2].");
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  return (this->kappa / contourLength) *
         springVec[static_cast<Eigen::Index>(i)] *
         springVec[static_cast<Eigen::Index>(j)];
}

double
HookeanForceEvaluator::evaluateNetworkEnergyAndGradient(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad) const
{
  validateNetworkAndSpringVectors(net, springVectors, grad);
  return this->evaluateNetworkEnergyAndGradientUnchecked(
    net, springVectors, is2D, grad);
}

double
HookeanForceEvaluator::evaluateNetworkEnergyAndGradientUnchecked(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad) const
{
  const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
  assert(springVectors.size() == 3 * nSprings);
  assert(net.springContourLength.size() == nSprings);
  if (nSprings == 0 || this->kappa == 0.0) {
    if (grad != nullptr) {
      std::fill(grad, grad + (3 * net.nrOfLinks), 0.0);
    }
    return 0.0;
  }
  if (grad == nullptr) {
    const auto springMat = springVectors.reshaped(3, nSprings);
    if (is2D) {
      return 0.5 * this->kappa *
             (springMat.topRows<2>().colwise().squaredNorm().array() /
              net.springContourLength.transpose().array())
               .sum();
    }
    return 0.5 * this->kappa *
           (springMat.colwise().squaredNorm().array() /
            net.springContourLength.transpose().array())
             .sum();
  }
  return evaluateNetworkEnergyAndGradientImpl(
    net,
    springVectors,
    is2D,
    grad,
    [](const Eigen::Vector3d& /* springVec */,
       const double /* contourLength */) -> double { return 0.0; },
    [kappaVal = this->kappa](
      const Eigen::Vector3d& springVec,
      const double contourLength) -> std::pair<double, Eigen::Vector3d> {
      const double kOverN = kappaVal / contourLength;
      const double energy = 0.5 * kOverN * springVec.squaredNorm();
      const Eigen::Vector3d force = kOverN * springVec;
      return { energy, force };
    });
}

Eigen::Matrix3d
HookeanForceEvaluator::evaluateStressTensor(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const double volume,
  const bool is2D) const
{
  if (this->kappa == 0.0) {
    INVALIDARG_EXP_IFN(std::isfinite(volume) && volume > 0.0,
                       "Volume must be finite and positive.");
    validateNetworkAndSpringVectors(net, springVectors, nullptr);
    return Eigen::Matrix3d::Zero();
  }
  return evaluateStressTensorImpl(
    net,
    springVectors,
    volume,
    is2D,
    [kappaVal = this->kappa](const Eigen::Vector3d& springVec,
                             const double contourLength) -> Eigen::Vector3d {
      return (kappaVal / contourLength) * springVec;
    });
}

NonGaussianSpringForceEvaluator::NonGaussianSpringForceEvaluator(
  const double kappaVal,
  const double lVal)
  : kappa(kappaVal)
  , l(lVal)
  , oneOverl(lVal > 0.0 ? (1.0 / lVal) : 1.0)
{
  INVALIDARG_EXP_IFN(std::isfinite(kappaVal) && kappaVal >= 0.0,
                     "Spring constant kappa must be finite and non-negative.");
  INVALIDARG_EXP_IFN(std::isfinite(lVal) && lVal > 0.0,
                     "Kuhn segment length l must be finite and positive.");
}

double
NonGaussianSpringForceEvaluator::evaluateSpringEnergy(
  const Eigen::Vector3d& springVec,
  const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  return computeNonGaussianSpringEnergyScalar(
    springVec.norm(), contourLength, this->kappa, this->oneOverl);
}

Eigen::Vector3d
NonGaussianSpringForceEvaluator::evaluateSpringForce(
  const Eigen::Vector3d& springVec,
  const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  const double r = springVec.norm();
  if (r <= 0.0 || this->kappa == 0.0) {
    return Eigen::Vector3d::Zero();
  }
  const double x = (r * this->oneOverl) / contourLength;
  const double fOverR =
    (x < 1e-8)
      ? ((3.0 * this->kappa * this->oneOverl * this->oneOverl) / contourLength)
      : ((this->kappa * this->oneOverl * langevin_inv(x)) / r);
  return fOverR * springVec;
}

Eigen::Matrix3d
NonGaussianSpringForceEvaluator::evaluateSpringStiffness(
  const Eigen::Vector3d& springVec,
  const double contourLength) const
{
  validateSpringVec(springVec);
  validateContourLength(contourLength);
  if (this->kappa == 0.0) {
    return Eigen::Matrix3d::Zero();
  }
  const double r = springVec.norm();
  const double x = (r * this->oneOverl) / contourLength;
  if (r <= 0.0 || x < 1e-8) {
    return ((3.0 * this->kappa * this->oneOverl * this->oneOverl) /
            contourLength) *
           Eigen::Matrix3d::Identity();
  }
  const double fr = this->kappa * this->oneOverl * langevin_inv(x);
  const double dlinvDx = langevinInvDerivative(x);
  const double dfDr =
    this->kappa * ((this->oneOverl * this->oneOverl) / contourLength) * dlinvDx;
  const Eigen::Vector3d rHat = springVec / r;
  const Eigen::Matrix3d rHatOuter = rHat * rHat.transpose();
  return ((fr / r) * (Eigen::Matrix3d::Identity() - rHatOuter)) +
         (dfDr * rHatOuter);
}

double
NonGaussianSpringForceEvaluator::evaluateNetworkEnergyAndGradient(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad) const
{
  validateNetworkAndSpringVectors(net, springVectors, grad);
  return this->evaluateNetworkEnergyAndGradientUnchecked(
    net, springVectors, is2D, grad);
}

double
NonGaussianSpringForceEvaluator::evaluateNetworkEnergyAndGradientUnchecked(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad) const
{
  const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
  assert(springVectors.size() == 3 * nSprings);
  assert(net.springContourLength.size() == nSprings);
  if (nSprings == 0 || this->kappa == 0.0) {
    if (grad != nullptr) {
      std::fill(grad, grad + (3 * net.nrOfLinks), 0.0);
    }
    return 0.0;
  }
  return evaluateNetworkEnergyAndGradientImpl(
    net,
    springVectors,
    is2D,
    grad,
    [kappaVal = this->kappa, oneOverlVal = this->oneOverl](
      const Eigen::Vector3d& springVec, const double contourLength) -> double {
      return computeNonGaussianSpringEnergyScalar(
        springVec.norm(), contourLength, kappaVal, oneOverlVal);
    },
    [kappaVal = this->kappa, oneOverlVal = this->oneOverl](
      const Eigen::Vector3d& springVec,
      const double contourLength) -> std::pair<double, Eigen::Vector3d> {
      const double r = springVec.norm();
      if (r <= 0.0) {
        return { 0.0, Eigen::Vector3d::Zero() };
      }
      const std::pair<double, double> ef =
        computeNonGaussianEnergyAndForceOverR(
          r, contourLength, kappaVal, oneOverlVal);
      return { ef.first, ef.second * springVec };
    });
}

Eigen::Matrix3d
NonGaussianSpringForceEvaluator::evaluateStressTensor(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const double volume,
  const bool is2D) const
{
  if (this->kappa == 0.0) {
    INVALIDARG_EXP_IFN(std::isfinite(volume) && volume > 0.0,
                       "Volume must be finite and positive.");
    validateNetworkAndSpringVectors(net, springVectors, nullptr);
    return Eigen::Matrix3d::Zero();
  }
  return evaluateStressTensorImpl(
    net,
    springVectors,
    volume,
    is2D,
    [kappaVal = this->kappa, oneOverlVal = this->oneOverl](
      const Eigen::Vector3d& springVec,
      const double contourLength) -> Eigen::Vector3d {
      const double r = springVec.norm();
      if (r <= 0.0) {
        return Eigen::Vector3d::Zero();
      }
      const double x = (r * oneOverlVal) / contourLength;
      const double fOverR =
        (x < 1e-8)
          ? ((3.0 * kappaVal * oneOverlVal * oneOverlVal) / contourLength)
          : ((kappaVal * oneOverlVal * langevin_inv(x)) / r);
      return fOverR * springVec;
    });
}

} // namespace pylimer_tools::sim::mehp
