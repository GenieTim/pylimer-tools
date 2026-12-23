#pragma once

#include "../entities/Box.h"
#include "../sim/MCSimulator.h"
#include "FastRng.h"
#include "utilityMacros.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <random>
#include <stdexcept>
#include <string>

namespace pylimer_tools {
namespace utils {
  namespace detail {
    /**
     * @brief Reject parameters no step length distribution exists for
     *
     * The tolerance on <b^2> >= <b>^2 covers parameters rounded from <b^2> =
     * <b>^2 (fixed step length).
     */
    inline void validateRandomWalkParameters(
      const int chainLen,
      const double beadDistance,
      const double meanSquaredBeadDistance)
    {
      constexpr double roundingTolerance = 0.02;
      if (chainLen < 0) {
        throw std::invalid_argument("The chain length must not be negative.");
      }
      if (!(beadDistance >= 0.) || !std::isfinite(meanSquaredBeadDistance) ||
          !(meanSquaredBeadDistance >=
            pylimer_tools::utils::square(beadDistance) *
              (1. - roundingTolerance))) {
        throw std::invalid_argument(
          "The mean squared bead distance (" +
          std::to_string(meanSquaredBeadDistance) +
          ") must be at least the square of the mean bead distance (" +
          std::to_string(beadDistance) + ").");
      }
    }

    /**
     * @brief Sample one step: a uniformly random direction, with a length from
     * a normal distribution with mean beadDistance and standard deviation
     * stepStd. A negative length is a step in the opposite direction.
     */
    template<typename Rng>
      requires std::uniform_random_bit_generator<Rng>
    inline void sampleRandomSphereStep(Rng& rng,
                                       FastNormalSampler& normalSampler,
                                       const double beadDistance,
                                       const bool hasStepSizeVariance,
                                       const double stepStd,
                                       double& dx,
                                       double& dy,
                                       double& dz)
    {
      double u1 = 0.0;
      double u2 = 0.0;
      double s = 0.0;
      do {
        u1 = uniformMinusOneToOne(rng);
        u2 = uniformMinusOneToOne(rng);
        s = u1 * u1 + u2 * u2;
      } while (s >= 1.0);

      const double stepSize =
        hasStepSizeVariance ? normalSampler.sample(rng, beadDistance, stepStd)
                            : beadDistance;
      const double factor = 2.0 * stepSize * std::sqrt(1.0 - s);
      dx = u1 * factor;
      dy = u2 * factor;
      dz = stepSize * (1.0 - 2.0 * s);
    }
  }

  /**
   * @brief Do a random walk of certain length in-place into a flat buffer.
   *
   * Every step has an isotropic direction and a normally distributed length
   * r ~ N(<b>, <b^2> - <b>^2), such that the mean squared step length is <b^2>.
   * Negative r (possible if the variance is large compared to <b>^2) reverse
   * the step, i.e., the mean distance |r| is then somewhat larger than <b>. If
   * <b^2> = <b>^2 (up to rounding), the step length is fixed.
   *
   * @tparam Rng Uniform random bit generator type.
   * @param out Output buffer of size 3 * chainLen.
   * @param chainLen Number of beads to generate.
   * @param beadDistance Mean step length between consecutive beads.
   * @param meanSquaredBeadDistance Mean squared step length between beads.
   * @param rng Random number generator.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline void doRandomWalkChainInto(double* const out,
                                    const int chainLen,
                                    const double beadDistance,
                                    const double meanSquaredBeadDistance,
                                    Rng& rng)
  {
    detail::validateRandomWalkParameters(
      chainLen, beadDistance, meanSquaredBeadDistance);
    if (chainLen == 0) {
      return;
    }

    const double variance =
      meanSquaredBeadDistance - pylimer_tools::utils::square(beadDistance);
    const bool hasStepSizeVariance = variance > 1e-15;
    const double stepStd = hasStepSizeVariance ? std::sqrt(variance) : 0.0;
    FastNormalSampler normalSampler;

    double posX = 0.0;
    double posY = 0.0;
    double posZ = 0.0;

    for (int i = 0; i < chainLen; ++i) {
      double dx = 0.0;
      double dy = 0.0;
      double dz = 0.0;
      detail::sampleRandomSphereStep(rng,
                                     normalSampler,
                                     beadDistance,
                                     hasStepSizeVariance,
                                     stepStd,
                                     dx,
                                     dy,
                                     dz);
      posX += dx;
      posY += dy;
      posZ += dz;
      assert(std::isfinite(posX) && std::isfinite(posY) && std::isfinite(posZ));

      const int base = 3 * i;
      out[base + 0] = posX;
      out[base + 1] = posY;
      out[base + 2] = posZ;
    }
  }

  /**
   * @brief Do a random walk of certain length from a certain starting point
   *
   * @param chainLen the number of atoms to generate
   * @param beadDistance
   * @param meanSquaredBeadDistance
   * @param rng
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline Eigen::VectorXd doRandomWalkChain(const int chainLen,
                                           const double beadDistance,
                                           const double meanSquaredBeadDistance,
                                           Rng& rng)
  {
    detail::validateRandomWalkParameters(
      chainLen, beadDistance, meanSquaredBeadDistance);
    if (chainLen == 0) {
      return Eigen::VectorXd(0);
    }

    Eigen::VectorXd coordinates(3 * chainLen);
    doRandomWalkChainInto(
      coordinates.data(), chainLen, beadDistance, meanSquaredBeadDistance, rng);
    return coordinates;
  }

  inline Eigen::VectorXd doRandomWalkChain(
    const int chainLen,
    const double beadDistance = 1.0,
    const double meanSquaredBeadDistance = 1.0,
    std::string seed = "")
  {
    std::mt19937 rng = [&]() {
      if (seed.empty()) {
        std::random_device rd;
        return std::mt19937(rd());
      } else {
        std::seed_seq seed2(seed.begin(), seed.end());
        return std::mt19937(seed2);
      }
    }();

    return doRandomWalkChain(
      chainLen, beadDistance, meanSquaredBeadDistance, rng);
  }

  /**
   * @brief Do a Brownian-bridge random walk between two endpoints in-place.
   *
   * @tparam Rng Uniform random bit generator type.
   * @param out Output buffer of size 3 * (includeEnds ? chainLen + 2 :
   * chainLen).
   * @param box Simulation box for PBC.
   * @param from Starting endpoint position.
   * @param to Target endpoint position.
   * @param chainLen Number of interior beads between from and to.
   * @param beadDistance Mean step length between consecutive beads.
   * @param meanSquaredBeadDistance Mean squared step length between beads.
   * @param rng Random number generator.
   * @param includeEnds Whether to write endpoints into out.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline void doRandomWalkChainFromToInto(
    double* const out,
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance,
    const double meanSquaredBeadDistance,
    Rng& rng,
    const bool includeEnds = false)
  {
    detail::validateRandomWalkParameters(
      chainLen, beadDistance, meanSquaredBeadDistance);
    Eigen::Vector3d dist = to - from;
    box.handlePBC(dist);

    if (chainLen == 0) {
      if (includeEnds) {
        out[0] = from.x();
        out[1] = from.y();
        out[2] = from.z();
        out[3] = from.x() + dist.x();
        out[4] = from.y() + dist.y();
        out[5] = from.z() + dist.z();
      }
      return;
    }

    const int nBonds = chainLen + 1;
    const double variance =
      meanSquaredBeadDistance - pylimer_tools::utils::square(beadDistance);
    const bool hasStepSizeVariance = variance > 1e-15;
    const double stepStd = hasStepSizeVariance ? std::sqrt(variance) : 0.0;
    FastNormalSampler normalSampler;

    double sumX = 0.0;
    double sumY = 0.0;
    double sumZ = 0.0;

    // Sweep 1: sample nBonds steps and record partial sums for interior beads
    for (int k = 1; k <= nBonds; ++k) {
      double dx = 0.0;
      double dy = 0.0;
      double dz = 0.0;
      detail::sampleRandomSphereStep(rng,
                                     normalSampler,
                                     beadDistance,
                                     hasStepSizeVariance,
                                     stepStd,
                                     dx,
                                     dy,
                                     dz);
      sumX += dx;
      sumY += dy;
      sumZ += dz;

      if (k <= chainLen) {
        const int base = 3 * (includeEnds ? k : k - 1);
        out[base + 0] = sumX;
        out[base + 1] = sumY;
        out[base + 2] = sumZ;
      }
    }

    // Sweep 2: apply Brownian bridge linear drift and shift by from
    const double invNBonds = 1.0 / static_cast<double>(nBonds);
    const double driftX = (dist.x() - sumX) * invNBonds;
    const double driftY = (dist.y() - sumY) * invNBonds;
    const double driftZ = (dist.z() - sumZ) * invNBonds;

    if (includeEnds) {
      out[0] = from.x();
      out[1] = from.y();
      out[2] = from.z();
      const int endBase = 3 * (chainLen + 1);
      out[endBase + 0] = from.x() + dist.x();
      out[endBase + 1] = from.y() + dist.y();
      out[endBase + 2] = from.z() + dist.z();
    }

    for (int k = 1; k <= chainLen; ++k) {
      const int base = 3 * (includeEnds ? k : k - 1);
      const double kd = static_cast<double>(k);
      out[base + 0] += from.x() + kd * driftX;
      out[base + 1] += from.y() + kd * driftY;
      out[base + 2] += from.z() + kd * driftZ;
    }
  }

  /**
   * @brief Do a random walk of certain length to add a chain from one to
   * another atom
   *
   * @param box the simulation box for PBC
   * @param from the atom to start the random walk from
   * @param to the atom to end the random walk at
   * @param chainLen the number of atoms to add in between from and to
   * @param beadDistance the distance between beads
   * @param meanSquaredBeadDistance the mean squared distance between beads
   * @param rng the random number generator
   * @param includeEnds whether to include the first and the last positions
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline Eigen::VectorXd doRandomWalkChainFromTo(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance,
    const double meanSquaredBeadDistance,
    Rng& rng,
    const bool includeEnds = false)
  {
    detail::validateRandomWalkParameters(
      chainLen, beadDistance, meanSquaredBeadDistance);
    const int nOutBeads = chainLen + (includeEnds ? 2 : 0);
    Eigen::VectorXd coordinates(3 * nOutBeads);
    doRandomWalkChainFromToInto(coordinates.data(),
                                box,
                                from,
                                to,
                                chainLen,
                                beadDistance,
                                meanSquaredBeadDistance,
                                rng,
                                includeEnds);
    return coordinates;
  }

  inline Eigen::VectorXd doRandomWalkChainFromTo(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance = 1.0,
    const double meanSquaredBeadDistance = 1.0,
    std::string seed = "")
  {
    std::mt19937 rng = [&]() {
      if (seed.empty()) {
        std::random_device rd;
        return std::mt19937(rd());
      } else {
        std::seed_seq seed2(seed.begin(), seed.end());
        return std::mt19937(seed2);
      }
    }();
    return doRandomWalkChainFromTo(
      box, from, to, chainLen, beadDistance, meanSquaredBeadDistance, rng);
  }

  /**
   * @brief Do a random walk of certain length to add a chain from one to
   * another atom, with some MC steps to equilibrate the bond lengths
   *
   * @param box the box in which to perform the random walk
   * @param from the atom to start the random walk from
   * @param to the atom to end the random walk at
   * @param chainLen the number of atoms to add in between from and to
   * @param beadDistance
   * @param meanSquaredBeadDistance
   * @param rng the random number generator
   * @param numIterations
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline Eigen::VectorXd doRandomWalkChainFromToMC(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance,
    const double meanSquaredBeadDistance,
    Rng& rng,
    const int numIterations)
  {
    detail::validateRandomWalkParameters(
      chainLen, beadDistance, meanSquaredBeadDistance);
    if (chainLen == 0) {
      return Eigen::VectorXd(0);
    }

    // first, do a random walk already for initial guesses
    Eigen::VectorXd coordinates(3 * (chainLen + 2));
    doRandomWalkChainFromToInto(coordinates.data(),
                                box,
                                from,
                                to,
                                chainLen,
                                beadDistance,
                                meanSquaredBeadDistance,
                                rng,
                                true);

    // then, do some MC steps to equilibrate the bond lengths
    pylimer_tools::sim::equilibrateChainWithMC(
      coordinates.data(),
      static_cast<size_t>(chainLen + 2),
      meanSquaredBeadDistance,
      rng,
      true,
      true,
      static_cast<size_t>(std::max(0, numIterations)));

    // omit first and last positions
    return coordinates.segment(3, 3 * chainLen);
  }

  inline Eigen::VectorXd doRandomWalkChainFromToMC(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance = 1.0,
    const double meanSquaredBeadDistance = 1.0,
    std::string seed = "",
    const int numIterations = 10000)
  {
    std::mt19937 rng = [&]() {
      if (seed.empty()) {
        std::random_device rd;
        return std::mt19937(rd());
      } else {
        std::seed_seq seed2(seed.begin(), seed.end());
        return std::mt19937(seed2);
      }
    }();
    return doRandomWalkChainFromToMC(box,
                                     from,
                                     to,
                                     chainLen,
                                     beadDistance,
                                     meanSquaredBeadDistance,
                                     rng,
                                     numIterations);
  }

  /**
   * @brief Do a random walk of certain length to add a chain from one to
   * another atom
   *
   * @param box
   * @param from the atom to start the random walk from
   * @param to the atom to end the random walk at
   * @param chainLen the number of atoms to add in between from and to
   * @param includeEnds
   */
  inline Eigen::VectorXd doLinearWalkChainFromTo(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const bool includeEnds = false)
  {
    if (chainLen < 0) {
      throw std::invalid_argument("The chain length must not be negative.");
    }
    Eigen::Vector3d dist = to - from;
    box.handlePBC(dist);

    Eigen::VectorXd results(3 * (chainLen + 2));
    auto resMat = results.reshaped(3, chainLen + 2);
    resMat.colwise() = from;
    resMat.noalias() +=
      dist * Eigen::RowVectorXd::LinSpaced(chainLen + 2, 0.0, 1.0);

    if (includeEnds) {
      return results;
    }
    // omit first and last positions
    return results.segment(3, results.size() - 6);
  }
}
}