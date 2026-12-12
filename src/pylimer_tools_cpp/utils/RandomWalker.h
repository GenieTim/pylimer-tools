#pragma once

#include "../entities/Box.h"
#include "../sim/MCSimulator.h"
#include <Eigen/Dense>
#include <cassert>
#include <iostream>
#include <random>
#include <string>
#ifndef M_PI
#define M_PI 3.1415926535897932384626433
#endif

namespace pylimer_tools {
namespace utils {
  /**
   * @brief Do a random walk of certain length from a certain starting point
   *
   * @param from the atom to start the random walk from
   * @param chainLen the number of atoms to add in between from and to
   * @param beadDistance
   * @param meanSquaredBeadDistance
   * @param rng
   */
  inline Eigen::VectorXd doRandomWalkChain(const int chainLen,
                                           const double beadDistance,
                                           const double meanSquaredBeadDistance,
                                           std::mt19937& rng)
  {
    // bond directions uniform on the sphere: the azimuth and the *cosine* of
    // the polar angle are uniformly distributed
    std::uniform_real_distribution<double> azimuthDistribution(0, 2 * M_PI);
    std::uniform_real_distribution<double> cosPolarDistribution(-1., 1.);
    const double variance = meanSquaredBeadDistance - SQUARE(beadDistance);
    const bool hasStepSizeVariance = variance > 1e-15;
    std::normal_distribution<double> stepSizeDistribution =
      std::normal_distribution<double>(
        beadDistance, hasStepSizeVariance ? std::sqrt(variance) : 1.0);

    Eigen::VectorXd coordinates(3 * chainLen);
    auto coordsMat = coordinates.reshaped(3, chainLen);

    Eigen::Vector3d lastPosition = Eigen::Vector3d::Zero();

    double stepSize = beadDistance;

    for (int i = 0; i < chainLen; ++i) {
      const double cosAlpha = cosPolarDistribution(rng);
      const double sinAlpha = std::sqrt(1. - cosAlpha * cosAlpha);
      const double beta = azimuthDistribution(rng);

      // TODO: adjust step size according to mean squared bead distance
      if (hasStepSizeVariance) {
        stepSize = stepSizeDistribution(rng);
      }

      // coordinate system conversion: confirmation e.g. in
      // https://math.stackexchange.com/a/1385150/738831 or
      // https://en.wikipedia.org/wiki/Spherical_coordinate_system
      const Eigen::Vector3d displacement(stepSize * std::cos(beta) * sinAlpha,
                                         stepSize * std::sin(beta) * sinAlpha,
                                         stepSize * cosAlpha);
      coordsMat.col(i) = lastPosition + displacement;

#ifndef NDEBUG
      assert(APPROX_EQUAL(displacement.norm(), std::abs(stepSize), 1e-10));
#endif

      lastPosition = coordsMat.col(i);
      assert(!lastPosition.hasNaN());
    }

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
  inline Eigen::VectorXd doRandomWalkChainFromTo(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance,
    const double meanSquaredBeadDistance,
    std::mt19937& rng,
    const bool includeEnds = false)
  {
    Eigen::Vector3d dist = to - from;
    box.handlePBC(dist);

    // include the first and the last positions
    Eigen::VectorXd coordinates = doRandomWalkChain(
      chainLen + 2, beadDistance, meanSquaredBeadDistance, rng);
    auto coordsMat = coordinates.reshaped(3, chainLen + 2);
    // the walk's first position is already one step away from its origin:
    // shift it onto `from`, so that the chain has exactly chainLen + 1 bonds
    const Eigen::Vector3d walkStart = coordsMat.col(0);
    coordsMat.colwise() += from - walkStart;

    assert(coordinates.size() == 3 * (chainLen + 2));

    // at this point, it was a "normal" random walk,
    // but now, we need to close the Brownian bridge
    // note that the bond size gets a bit destroyed
    // inspiration:
    // https://medium.com/@christopher.tabori/bridging-the-gap-an-introduction-to-brownian-bridge-simulations-10655b0baf02
    const Eigen::Vector3d bridgeShift =
      (from + dist) - coordsMat.col(chainLen + 1);
    coordsMat.noalias() +=
      bridgeShift * Eigen::RowVectorXd::LinSpaced(chainLen + 2, 0.0, 1.0);

    if (includeEnds) {
      return coordinates;
    }
    // omit first and last positions
    return coordinates.segment(3, coordinates.size() - 6);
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
  inline Eigen::VectorXd doRandomWalkChainFromToMC(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance,
    const double meanSquaredBeadDistance,
    std::mt19937& rng,
    const int numIterations)
  {
    // first, do a random walk already for initial guesses
    Eigen::VectorXd coordinates =
      doRandomWalkChainFromTo(box,
                              from,
                              to,
                              chainLen,
                              beadDistance,
                              meanSquaredBeadDistance,
                              rng,
                              true);

    // then, do some MC steps to equilibrate the bond lengths
    pylimer_tools::sim::equilibrateChainWithMC(
      coordinates,
      meanSquaredBeadDistance,
      rng,
      true,
      true,
      static_cast<size_t>(numIterations));

    // omit first and last positions
    return coordinates.segment(3, coordinates.size() - 6);
  }

  inline Eigen::VectorXd doRandomWalkChainFromToMC(
    const pylimer_tools::entities::Box& box,
    const Eigen::Vector3d& from,
    const Eigen::Vector3d& to,
    const int chainLen,
    const double beadDistance = 1.0,
    const double meanSquaredBeadDistance = 1.0,
    std::string seed = "",
    const int numIterations = 1000)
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