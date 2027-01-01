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

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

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

  [[nodiscard]] std::pair<double, Eigen::Vector3d> computeHookeanEnergyAndForce(
    const Eigen::Vector3d& springVec,
    const double contourLength,
    const double kappa)
  {
    const double kOverN = kappa / contourLength;
    return { 0.5 * kOverN * springVec.squaredNorm(), kOverN * springVec };
  }

  [[nodiscard]] std::pair<double, Eigen::Vector3d>
  computeNonGaussianEnergyAndForce(const Eigen::Vector3d& springVec,
                                   const double contourLength,
                                   const double kappa,
                                   const double oneOverl)
  {
    const double r = springVec.norm();
    if (r <= 0.0) {
      return { 0.0, Eigen::Vector3d::Zero() };
    }
    const std::pair<double, double> energyAndForceOverR =
      computeNonGaussianEnergyAndForceOverR(r, contourLength, kappa, oneOverl);
    return { energyAndForceOverR.first,
             energyAndForceOverR.second * springVec };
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

  [[nodiscard]] Eigen::Matrix3d computeNonGaussianSpringStiffnessImpl(
    const Eigen::Vector3d& springVec,
    const double contourLength,
    const double kappa,
    const double oneOverl)
  {
    if (kappa == 0.0) {
      return Eigen::Matrix3d::Zero();
    }
    const double r = springVec.norm();
    const double x = (r * oneOverl) / contourLength;
    if (r <= 0.0 || x < 1e-8) {
      return ((3.0 * kappa * oneOverl * oneOverl) / contourLength) *
             Eigen::Matrix3d::Identity();
    }
    const double fr = kappa * oneOverl * langevin_inv(x);
    const double dlinvDx = langevinInvDerivative(x);
    const double dfDr =
      kappa * ((oneOverl * oneOverl) / contourLength) * dlinvDx;
    const Eigen::Vector3d rHat = springVec / r;
    const Eigen::Matrix3d rHatOuter = rHat * rHat.transpose();
    return ((fr / r) * (Eigen::Matrix3d::Identity() - rHatOuter)) +
           (dfDr * rHatOuter);
  }

  void validateNetworkForHessian(const MEHPNetwork& net,
                                 const Eigen::VectorXd& u,
                                 const Eigen::VectorXd* const v)
  {
    const Eigen::Index expectedLinksDof =
      static_cast<Eigen::Index>(3 * net.nrOfLinks);
    INVALIDARG_EXP_IFN(u.size() == expectedLinksDof,
                       "u size (" + std::to_string(u.size()) +
                         ") does not match 3 * net.nrOfLinks (" +
                         std::to_string(expectedLinksDof) + ").");
    INVALIDARG_EXP_IFN(u.allFinite(), "All u entries must be finite.");
    if (v != nullptr) {
      INVALIDARG_EXP_IFN(v->size() == expectedLinksDof,
                         "v size (" + std::to_string(v->size()) +
                           ") does not match 3 * net.nrOfLinks (" +
                           std::to_string(expectedLinksDof) + ").");
      INVALIDARG_EXP_IFN(v->allFinite(), "All v entries must be finite.");
    }
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    INVALIDARG_EXP_IFN(
      net.springContourLength.size() == nSprings,
      "net.springContourLength size does not match net.nrOfSprings.");
    INVALIDARG_EXP_IFN(
      net.springIndexA.size() == nSprings &&
        net.springIndexB.size() == nSprings,
      "net.springIndexA / springIndexB sizes do not match net.nrOfSprings.");
    INVALIDARG_EXP_IFN(
      net.springContourLength.allFinite() &&
        (net.springContourLength.array() > 0.0).all(),
      "All spring contour lengths must be finite and positive.");
    INVALIDARG_EXP_IFN(
      net.coordinates.size() == expectedLinksDof,
      "net.coordinates size does not match 3 * net.nrOfLinks.");
    INVALIDARG_EXP_IFN(
      net.springBoxOffset.size() == 3 * nSprings,
      "net.springBoxOffset size does not match 3 * net.nrOfSprings.");
    for (Eigen::Index s = 0; s < nSprings; ++s) {
      const int a = net.springIndexA[s];
      const int b = net.springIndexB[s];
      INVALIDARG_EXP_IFN(
        a >= 0 && static_cast<size_t>(a) < net.nrOfLinks && b >= 0 &&
          static_cast<size_t>(b) < net.nrOfLinks,
        "Spring endpoint link index out of range [0, net.nrOfLinks).");
    }
  }

  [[nodiscard]] inline Eigen::Vector3d computeSpringVecInline(
    const MEHPNetwork& net,
    const Eigen::VectorXd& u,
    const Eigen::Index s,
    const Eigen::Index a,
    const Eigen::Index b,
    const bool is2D)
  {
    return net.computeSpringVectorUnchecked(u, s, a, b, is2D);
  }

  /** @brief How to loop over the springs of a network. */
  enum class Execution
  {
    /**
     * In the calling thread, without any parallel region. Required as soon as
     * overridable methods are called: Python overrides need the GIL, which the
     * calling thread may hold while waiting for the others.
     */
    SEQUENTIAL,
    /**
     * With several threads if it is worth it. Only for callbacks which cannot
     * throw.
     */
    PARALLEL
  };

  using ThreadBuffers = std::vector<Eigen::VectorXd>;

  /**
   * @brief Scratch of `sumOverSprings` for what is evaluated in every solver
   * iteration; kept, as large allocations are slow.
   */
  [[nodiscard]] ThreadBuffers& getReusedThreadBuffers()
  {
    thread_local ThreadBuffers buffers;
    return buffers;
  }

  /**
   * @brief Sum the contributions of all springs to `out`.
   *
   * @param nEntries Size of `out`, which is overwritten
   * @param buffers Scratch for one copy of `out` per thread
   * @param addSprings Adds the contributions of the springs in the range
   * [begin, end) to the array it gets passed, and returns their contribution to
   * the returned sum
   */
  template<Execution execution = Execution::PARALLEL, typename AddSpringsFn>
  double sumOverSprings(const Eigen::Index nSprings,
                        const Eigen::Index nEntries,
                        double* const out,
                        [[maybe_unused]] ThreadBuffers& buffers,
                        AddSpringsFn&& addSprings)
  {
#ifdef OPENMP_FOUND
    const int nThreads = (execution == Execution::PARALLEL)
                           ? std::min(omp_get_max_threads(), 8)
                           : 1;
    if (nSprings > kMinSpringsForOpenMP / 2 && nThreads > 1) {
      double total = 0.0;
      if (buffers.size() < static_cast<size_t>(nThreads)) {
        buffers.resize(static_cast<size_t>(nThreads));
      }
      for (Eigen::VectorXd& buffer : buffers) {
        if (buffer.size() < nEntries) {
          buffer.resize(nEntries);
        }
      }
#pragma omp parallel num_threads(nThreads) reduction(+ : total)
      {
        // one chunk per buffer, also if there are fewer threads than requested
#pragma omp for schedule(static)
        for (int t = 0; t < nThreads; ++t) {
          double* const local = buffers[static_cast<size_t>(t)].data();
          std::fill_n(local, nEntries, 0.0);
          total += addSprings(
            nSprings * t / nThreads, nSprings * (t + 1) / nThreads, local);
        }
#pragma omp for schedule(static)
        for (Eigen::Index i = 0; i < nEntries; ++i) {
          double sum = 0.0;
          for (int t = 0; t < nThreads; ++t) {
            sum += buffers[static_cast<size_t>(t)][i];
          }
          out[i] = sum;
        }
      }
      return total;
    }
#endif
    std::fill_n(out, nEntries, 0.0);
    return addSprings(0, nSprings, out);
  }

  template<typename StiffnessFn>
  [[nodiscard]] Eigen::VectorXd evaluateNetworkHessianVectorProductImpl(
    const MEHPNetwork& net,
    const Eigen::VectorXd& v,
    const bool is2D,
    StiffnessFn&& stiffnessFn)
  {
    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    Eigen::VectorXd w = Eigen::VectorXd::Zero(3 * nLinks);
    if (nLinks == 0 || nSprings == 0) {
      return w;
    }

    sumOverSprings(
      nSprings,
      3 * nLinks,
      w.data(),
      getReusedThreadBuffers(),
      [&](const Eigen::Index begin,
          const Eigen::Index end,
          double* const target) -> double {
        for (Eigen::Index s = begin; s < end; ++s) {
          const Eigen::Index a = static_cast<Eigen::Index>(net.springIndexA[s]);
          const Eigen::Index b = static_cast<Eigen::Index>(net.springIndexB[s]);
          if (a == b) {
            continue;
          }
          const Eigen::Vector3d dv(v[3 * b] - v[3 * a],
                                   v[3 * b + 1] - v[3 * a + 1],
                                   is2D ? 0.0 : (v[3 * b + 2] - v[3 * a + 2]));
          const Eigen::Matrix3d K = stiffnessFn(s, a, b);
          const Eigen::Vector3d fPrime = K * dv;
          target[3 * a] -= fPrime[0];
          target[3 * a + 1] -= fPrime[1];
          target[3 * b] += fPrime[0];
          target[3 * b + 1] += fPrime[1];
          if (!is2D) {
            target[3 * a + 2] -= fPrime[2];
            target[3 * b + 2] += fPrime[2];
          }
        }
        return 0.0;
      });
    return w;
  }

  template<typename StiffnessFn>
  [[nodiscard]] std::vector<Eigen::Matrix3d> evaluateNetworkBlockDiagonalImpl(
    const MEHPNetwork& net,
    const bool is2D,
    StiffnessFn&& stiffnessFn)
  {
    std::vector<Eigen::Matrix3d> diag(net.nrOfLinks, Eigen::Matrix3d::Zero());
    const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
    if (net.nrOfLinks == 0 || nSprings == 0) {
      return diag;
    }

    sumOverSprings(nSprings,
                   9 * static_cast<Eigen::Index>(net.nrOfLinks),
                   diag.front().data(),
                   getReusedThreadBuffers(),
                   [&](const Eigen::Index begin,
                       const Eigen::Index end,
                       double* const target) -> double {
                     for (Eigen::Index s = begin; s < end; ++s) {
                       const Eigen::Index a =
                         static_cast<Eigen::Index>(net.springIndexA[s]);
                       const Eigen::Index b =
                         static_cast<Eigen::Index>(net.springIndexB[s]);
                       if (a == b) {
                         continue;
                       }
                       Eigen::Matrix3d K = stiffnessFn(s, a, b);
                       if (is2D) {
                         K.row(2).setZero();
                         K.col(2).setZero();
                       }
                       Eigen::Map<Eigen::Matrix3d>(target + 9 * a) += K;
                       Eigen::Map<Eigen::Matrix3d>(target + 9 * b) += K;
                     }
                     return 0.0;
                   });
    return diag;
  }

  /**
   * @brief Accumulate the contributions of all springs to a small sum.
   *
   * @param addSpring Adds the contribution of a spring to the sum it gets
   * passed
   */
  template<Execution execution, typename SumType, typename AddSpringFn>
  void reduceOverSprings(const Eigen::Index nSprings,
                         SumType& sum,
                         const AddSpringFn& addSpring)
  {
#ifdef OPENMP_FOUND
    if constexpr (execution == Execution::PARALLEL) {
#pragma omp parallel for schedule(static)                                      \
  reduction(+ : sum) if (nSprings > kMinSpringsForOpenMP)
      for (Eigen::Index s = 0; s < nSprings; ++s) {
        addSpring(s, sum);
      }
      return;
    }
#endif
    for (Eigen::Index s = 0; s < nSprings; ++s) {
      addSpring(s, sum);
    }
  }

  template<Execution execution, typename SpringEnergyFn, typename SpringForceFn>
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
    }

    if (grad == nullptr) {
      double totalEnergy = 0.0;
      reduceOverSprings<execution>(
        nSprings, totalEnergy, [&](const Eigen::Index s, double& sum) {
          const Eigen::Vector3d springVec(springVectors[3 * s],
                                          springVectors[3 * s + 1],
                                          is2D ? 0.0
                                               : springVectors[3 * s + 2]);
          sum += springEnergyFn(springVec, net.springContourLength[s]);
        });
      return totalEnergy;
    }

    return sumOverSprings<execution>(
      nSprings,
      static_cast<Eigen::Index>(3 * net.nrOfLinks),
      grad,
      getReusedThreadBuffers(),
      [&](const Eigen::Index begin,
          const Eigen::Index end,
          double* const target) -> double {
        double energy = 0.0;
        for (Eigen::Index s = begin; s < end; ++s) {
          const Eigen::Vector3d springVec(springVectors[3 * s],
                                          springVectors[3 * s + 1],
                                          is2D ? 0.0
                                               : springVectors[3 * s + 2]);
          const std::pair<double, Eigen::Vector3d> energyAndForce =
            springForceFn(springVec, net.springContourLength[s]);
          const Eigen::Vector3d& force = energyAndForce.second;
          const size_t a = static_cast<size_t>(net.springIndexA[s]);
          const size_t b = static_cast<size_t>(net.springIndexB[s]);
          assert(a < net.nrOfLinks && b < net.nrOfLinks);
          target[3 * a] -= force[0];
          target[3 * a + 1] -= force[1];
          target[3 * b] += force[0];
          target[3 * b + 1] += force[1];
          if (!is2D) {
            target[3 * a + 2] -= force[2];
            target[3 * b + 2] += force[2];
          }
          energy += energyAndForce.first;
        }
        return energy;
      });
  }

  /**
   * @brief Evaluate the energy, the link gradient and the summed tension per
   * link with one evaluation per spring.
   *
   * @param springForceFn Returns the energy and the force of a spring
   */
  template<typename SpringForceFn>
  [[nodiscard]] double evaluateNetworkEnergyGradientAndTensionImpl(
    const MEHPNetwork& net,
    const Eigen::VectorXd& springVectors,
    const bool is2D,
    double* const grad,
    double* const linkTension,
    SpringForceFn&& springForceFn)
  {
    const Eigen::Index nLinks = static_cast<Eigen::Index>(net.nrOfLinks);
    // per link: the three components of the gradient, then the tension
    Eigen::VectorXd gradientAndTension(4 * nLinks);
    const double totalEnergy = sumOverSprings(
      static_cast<Eigen::Index>(net.nrOfSprings),
      4 * nLinks,
      gradientAndTension.data(),
      getReusedThreadBuffers(),
      [&](const Eigen::Index begin,
          const Eigen::Index end,
          double* const target) -> double {
        double energy = 0.0;
        for (Eigen::Index s = begin; s < end; ++s) {
          const Eigen::Vector3d springVec(springVectors[3 * s],
                                          springVectors[3 * s + 1],
                                          is2D ? 0.0
                                               : springVectors[3 * s + 2]);
          const std::pair<double, Eigen::Vector3d> energyAndForce =
            springForceFn(springVec, net.springContourLength[s]);
          energy += energyAndForce.first;
          const Eigen::Index a = static_cast<Eigen::Index>(net.springIndexA[s]);
          const Eigen::Index b = static_cast<Eigen::Index>(net.springIndexB[s]);
          // a looping spring exerts no net force
          if (a == b) {
            continue;
          }
          const Eigen::Vector3d& force = energyAndForce.second;
          const double magnitude = force.norm();
          Eigen::Map<Eigen::Vector3d>(target + 4 * a) -= force;
          Eigen::Map<Eigen::Vector3d>(target + 4 * b) += force;
          target[4 * a + 3] += magnitude;
          target[4 * b + 3] += magnitude;
        }
        return energy;
      });
    const auto perLink = gradientAndTension.reshaped(4, nLinks);
    if (grad != nullptr) {
      Eigen::Map<Eigen::Matrix3Xd>(grad, 3, nLinks) = perLink.topRows<3>();
    }
    Eigen::Map<Eigen::RowVectorXd>(linkTension, nLinks) = perLink.row(3);
    return totalEnergy;
  }

  template<Execution execution, typename SpringForceFn>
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
    reduceOverSprings<execution>(
      nSprings, stress, [&](const Eigen::Index s, Eigen::Matrix3d& sum) {
        const Eigen::Vector3d springVec(
          springMat(0, s), springMat(1, s), is2D ? 0.0 : springMat(2, s));
        const Eigen::Vector3d force =
          springForceFn(springVec, net.springContourLength[s]);
        sum.noalias() += springVec * force.transpose();
      });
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
  return evaluateNetworkEnergyAndGradientImpl<Execution::SEQUENTIAL>(
    net,
    springVectors,
    is2D,
    grad,
    [this](const Eigen::Vector3d& springVec, const double contourLength) {
      return this->evaluateSpringEnergy(springVec, contourLength);
    },
    [this](const Eigen::Vector3d& springVec,
           const double contourLength) -> std::pair<double, Eigen::Vector3d> {
      return { this->evaluateSpringEnergy(springVec, contourLength),
               this->evaluateSpringForce(springVec, contourLength) };
    });
}

double
MEHPForceEvaluator::evaluateNetworkEnergyGradientAndTension(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad,
  double* const linkTension) const
{
  validateNetworkAndSpringVectors(
    net, springVectors, grad != nullptr ? grad : linkTension);
  // Subclasses may override the network-level evaluation, hence, the energy and
  // the gradient must not be recomputed from the individual springs.
  const double totalEnergy = this->evaluateNetworkEnergyAndGradientUnchecked(
    net, springVectors, is2D, grad);
  if (linkTension == nullptr) {
    return totalEnergy;
  }
  // Sequential loop keeps custom Python subclasses safe from GIL deadlocks.
  std::fill_n(linkTension, net.nrOfLinks, 0.0);
  for (Eigen::Index s = 0; s < static_cast<Eigen::Index>(net.nrOfSprings);
       ++s) {
    const size_t a = static_cast<size_t>(net.springIndexA[s]);
    const size_t b = static_cast<size_t>(net.springIndexB[s]);
    // a looping spring exerts no net force
    if (a == b) {
      continue;
    }
    const Eigen::Vector3d springVec(springVectors[3 * s],
                                    springVectors[3 * s + 1],
                                    is2D ? 0.0 : springVectors[3 * s + 2]);
    const double magnitude =
      this->evaluateSpringForce(springVec, net.springContourLength[s]).norm();
    linkTension[a] += magnitude;
    linkTension[b] += magnitude;
  }
  return totalEnergy;
}

Eigen::Matrix3d
MEHPForceEvaluator::evaluateStressTensor(const MEHPNetwork& net,
                                         const Eigen::VectorXd& springVectors,
                                         const double volume,
                                         const bool is2D) const
{
  return evaluateStressTensorImpl<Execution::SEQUENTIAL>(
    net,
    springVectors,
    volume,
    is2D,
    [this](const Eigen::Vector3d& springVec, const double contourLength) {
      return this->evaluateSpringForce(springVec, contourLength);
    });
}

Eigen::VectorXd
MEHPForceEvaluator::evaluateNetworkHessianVectorProduct(
  const MEHPNetwork& net,
  const Eigen::VectorXd& u,
  const Eigen::VectorXd& v,
  const bool is2D) const
{
  validateNetworkForHessian(net, u, &v);
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  }
  const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);
  const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
  Eigen::VectorXd w =
    Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  for (Eigen::Index s = 0; s < nSprings; ++s) {
    const Eigen::Index a = static_cast<Eigen::Index>(net.springIndexA[s]);
    const Eigen::Index b = static_cast<Eigen::Index>(net.springIndexB[s]);
    if (a == b) {
      continue;
    }
    const Eigen::Vector3d springVec(springVectors[3 * s],
                                    springVectors[3 * s + 1],
                                    is2D ? 0.0 : springVectors[3 * s + 2]);
    const Eigen::Matrix3d K =
      this->evaluateSpringStiffness(springVec, net.springContourLength[s]);
    const Eigen::Vector3d dv(v[3 * b] - v[3 * a],
                             v[3 * b + 1] - v[3 * a + 1],
                             is2D ? 0.0 : (v[3 * b + 2] - v[3 * a + 2]));
    const Eigen::Vector3d fPrime = K * dv;
    w[3 * a] -= fPrime[0];
    w[3 * a + 1] -= fPrime[1];
    w[3 * b] += fPrime[0];
    w[3 * b + 1] += fPrime[1];
    if (!is2D) {
      w[3 * a + 2] -= fPrime[2];
      w[3 * b + 2] += fPrime[2];
    }
  }
  return w;
}

std::vector<Eigen::Matrix3d>
MEHPForceEvaluator::evaluateNetworkBlockDiagonal(const MEHPNetwork& net,
                                                 const Eigen::VectorXd& u,
                                                 const bool is2D) const
{
  validateNetworkForHessian(net, u, nullptr);
  std::vector<Eigen::Matrix3d> diag(net.nrOfLinks, Eigen::Matrix3d::Zero());
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0) {
    return diag;
  }
  const Eigen::VectorXd springVectors = net.evaluateSpringVectors(u, is2D);
  const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
  for (Eigen::Index s = 0; s < nSprings; ++s) {
    const Eigen::Index a = static_cast<Eigen::Index>(net.springIndexA[s]);
    const Eigen::Index b = static_cast<Eigen::Index>(net.springIndexB[s]);
    if (a == b) {
      continue;
    }
    const Eigen::Vector3d springVec(springVectors[3 * s],
                                    springVectors[3 * s + 1],
                                    is2D ? 0.0 : springVectors[3 * s + 2]);
    Eigen::Matrix3d K =
      this->evaluateSpringStiffness(springVec, net.springContourLength[s]);
    if (is2D) {
      K.row(2).setZero();
      K.col(2).setZero();
    }
    diag[static_cast<size_t>(a)].noalias() += K;
    diag[static_cast<size_t>(b)].noalias() += K;
  }
  return diag;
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
  return evaluateNetworkEnergyAndGradientImpl<Execution::PARALLEL>(
    net,
    springVectors,
    is2D,
    grad,
    [](const Eigen::Vector3d& /* springVec */,
       const double /* contourLength */) -> double { return 0.0; },
    [kappaVal = this->kappa](const Eigen::Vector3d& springVec,
                             const double contourLength) {
      return computeHookeanEnergyAndForce(springVec, contourLength, kappaVal);
    });
}

double
HookeanForceEvaluator::evaluateNetworkEnergyGradientAndTension(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad,
  double* const linkTension) const
{
  if (linkTension == nullptr) {
    return this->evaluateNetworkEnergyAndGradient(
      net, springVectors, is2D, grad);
  }
  validateNetworkAndSpringVectors(net, springVectors, linkTension);
  return evaluateNetworkEnergyGradientAndTensionImpl(
    net,
    springVectors,
    is2D,
    grad,
    linkTension,
    [kappaVal = this->kappa](const Eigen::Vector3d& springVec,
                             const double contourLength) {
      return computeHookeanEnergyAndForce(springVec, contourLength, kappaVal);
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
  return evaluateStressTensorImpl<Execution::PARALLEL>(
    net,
    springVectors,
    volume,
    is2D,
    [kappaVal = this->kappa](const Eigen::Vector3d& springVec,
                             const double contourLength) -> Eigen::Vector3d {
      return (kappaVal / contourLength) * springVec;
    });
}

Eigen::VectorXd
HookeanForceEvaluator::evaluateNetworkHessianVectorProduct(
  const MEHPNetwork& net,
  const Eigen::VectorXd& u,
  const Eigen::VectorXd& v,
  const bool is2D) const
{
  validateNetworkForHessian(net, u, &v);
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || this->kappa == 0.0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  }
  return evaluateNetworkHessianVectorProductImpl(
    net,
    v,
    is2D,
    [kappaVal = this->kappa, &net](const Eigen::Index s,
                                   const Eigen::Index /* a */,
                                   const Eigen::Index /* b */) {
      return (kappaVal / net.springContourLength[s]) *
             Eigen::Matrix3d::Identity();
    });
}

std::vector<Eigen::Matrix3d>
HookeanForceEvaluator::evaluateNetworkBlockDiagonal(const MEHPNetwork& net,
                                                    const Eigen::VectorXd& u,
                                                    const bool is2D) const
{
  validateNetworkForHessian(net, u, nullptr);
  std::vector<Eigen::Matrix3d> diag(net.nrOfLinks, Eigen::Matrix3d::Zero());
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || this->kappa == 0.0) {
    return diag;
  }
  const Eigen::Index nSprings = static_cast<Eigen::Index>(net.nrOfSprings);
  std::vector<double> scalarDiag(net.nrOfLinks, 0.0);
  sumOverSprings(
    nSprings,
    static_cast<Eigen::Index>(net.nrOfLinks),
    scalarDiag.data(),
    getReusedThreadBuffers(),
    [&](const Eigen::Index begin,
        const Eigen::Index end,
        double* const target) -> double {
      for (Eigen::Index s = begin; s < end; ++s) {
        const Eigen::Index a = static_cast<Eigen::Index>(net.springIndexA[s]);
        const Eigen::Index b = static_cast<Eigen::Index>(net.springIndexB[s]);
        if (a != b) {
          const double kOverN = this->kappa / net.springContourLength[s];
          target[a] += kOverN;
          target[b] += kOverN;
        }
      }
      return 0.0;
    });
  for (size_t i = 0; i < net.nrOfLinks; ++i) {
    const double d = scalarDiag[i];
    diag[i](0, 0) = d;
    diag[i](1, 1) = d;
    diag[i](2, 2) = is2D ? 0.0 : d;
  }
  return diag;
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
  return computeNonGaussianSpringStiffnessImpl(
    springVec, contourLength, this->kappa, this->oneOverl);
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
  return evaluateNetworkEnergyAndGradientImpl<Execution::PARALLEL>(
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
      const Eigen::Vector3d& springVec, const double contourLength) {
      return computeNonGaussianEnergyAndForce(
        springVec, contourLength, kappaVal, oneOverlVal);
    });
}

double
NonGaussianSpringForceEvaluator::evaluateNetworkEnergyGradientAndTension(
  const MEHPNetwork& net,
  const Eigen::VectorXd& springVectors,
  const bool is2D,
  double* const grad,
  double* const linkTension) const
{
  if (linkTension == nullptr) {
    return this->evaluateNetworkEnergyAndGradient(
      net, springVectors, is2D, grad);
  }
  validateNetworkAndSpringVectors(net, springVectors, linkTension);
  return evaluateNetworkEnergyGradientAndTensionImpl(
    net,
    springVectors,
    is2D,
    grad,
    linkTension,
    [kappaVal = this->kappa, oneOverlVal = this->oneOverl](
      const Eigen::Vector3d& springVec, const double contourLength) {
      return computeNonGaussianEnergyAndForce(
        springVec, contourLength, kappaVal, oneOverlVal);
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
  return evaluateStressTensorImpl<Execution::PARALLEL>(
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

Eigen::VectorXd
NonGaussianSpringForceEvaluator::evaluateNetworkHessianVectorProduct(
  const MEHPNetwork& net,
  const Eigen::VectorXd& u,
  const Eigen::VectorXd& v,
  const bool is2D) const
{
  validateNetworkForHessian(net, u, &v);
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || this->kappa == 0.0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(3 * net.nrOfLinks));
  }
  return evaluateNetworkHessianVectorProductImpl(
    net,
    v,
    is2D,
    [kappaVal = this->kappa, oneOverlVal = this->oneOverl, &net, &u, is2D](
      const Eigen::Index s, const Eigen::Index a, const Eigen::Index b) {
      const Eigen::Vector3d springVec =
        computeSpringVecInline(net, u, s, a, b, is2D);
      return computeNonGaussianSpringStiffnessImpl(
        springVec, net.springContourLength[s], kappaVal, oneOverlVal);
    });
}

std::vector<Eigen::Matrix3d>
NonGaussianSpringForceEvaluator::evaluateNetworkBlockDiagonal(
  const MEHPNetwork& net,
  const Eigen::VectorXd& u,
  const bool is2D) const
{
  validateNetworkForHessian(net, u, nullptr);
  if (net.nrOfLinks == 0 || net.nrOfSprings == 0 || this->kappa == 0.0) {
    return std::vector<Eigen::Matrix3d>(net.nrOfLinks, Eigen::Matrix3d::Zero());
  }
  return evaluateNetworkBlockDiagonalImpl(
    net,
    is2D,
    [kappaVal = this->kappa, oneOverlVal = this->oneOverl, &net, &u, is2D](
      const Eigen::Index s, const Eigen::Index a, const Eigen::Index b) {
      const Eigen::Vector3d springVec =
        computeSpringVecInline(net, u, s, a, b, is2D);
      return computeNonGaussianSpringStiffnessImpl(
        springVec, net.springContourLength[s], kappaVal, oneOverlVal);
    });
}

} // namespace pylimer_tools::sim::mehp
