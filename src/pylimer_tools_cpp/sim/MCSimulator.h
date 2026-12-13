
#pragma once

#include "../utils/FastRng.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Dense>
#include <cmath>
#include <numeric>
#include <random>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace pylimer_tools {
namespace sim {

  /**
   * @brief Equilibrate a chain's bond lengths in-place via Metropolis Monte
   * Carlo.
   *
   * @tparam Rng Uniform random bit generator type.
   * @param coords Flat pointer to bead coordinates of length 3 * nBeads.
   * @param nBeads Number of beads in the chain.
   * @param meanSquaredBeadDistance Target mean squared bond length.
   * @param rng Random number generator.
   * @param fixFirst Whether the first bead is held fixed.
   * @param fixLast Whether the last bead is held fixed.
   * @param nSteps Maximum number of MC sweeps.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline void equilibrateChainWithMC(double* const coords,
                                     const size_t nBeads,
                                     const double meanSquaredBeadDistance,
                                     Rng& rng,
                                     const bool fixFirst = false,
                                     const bool fixLast = false,
                                     const size_t nSteps = 1000)
  {
    if (nBeads <= 1 || nSteps == 0) {
      return;
    }
    const size_t nBeadsToMove = nBeads - (fixFirst ? 1 : 0) - (fixLast ? 1 : 0);
    if (nBeadsToMove == 0) {
      return;
    }

    int numLastStepsAccepted = 0;
    int iterations = 0;

    const double normalisationFactorInExponential =
      -3. / (2. * meanSquaredBeadDistance);
    double stepSize = std::cbrt(meanSquaredBeadDistance) * 0.5;

    auto sampleTrialMove = [&](double& dx, double& dy, double& dz) -> double {
      dx = stepSize * pylimer_tools::utils::uniformMinusHalfToHalf(rng);
      dy = stepSize * pylimer_tools::utils::uniformMinusHalfToHalf(rng);
      dz = stepSize * pylimer_tools::utils::uniformMinusHalfToHalf(rng);
      return dx * dx + dy * dy + dz * dz;
    };

    auto tryAccept = [&](double* const bead,
                         const double dx,
                         const double dy,
                         const double dz,
                         const double deltaBondLen2) -> void {
      // Metropolis acceptance criterion:
      // P_new / P_old = exp(normalisationFactorInExponential * deltaBondLen2).
      // Since normalisationFactorInExponential < 0, if deltaBondLen2 <= 0 the
      // move is accepted unconditionally without evaluating exp() or RNG.
      if (deltaBondLen2 <= 0.0 ||
          std::exp(normalisationFactorInExponential * deltaBondLen2) >
            pylimer_tools::utils::uniform01(rng)) {
        bead[0] += dx;
        bead[1] += dy;
        bead[2] += dz;
        numLastStepsAccepted += 1;
      }
    };

    do {
      iterations += 1;
      numLastStepsAccepted = 0;

      if (!fixFirst) {
        double dx = 0.0;
        double dy = 0.0;
        double dz = 0.0;
        const double d2 = sampleTrialMove(dx, dy, dz);
        const double ux = coords[0] - coords[3];
        const double uy = coords[1] - coords[4];
        const double uz = coords[2] - coords[5];
        const double deltaBondLen2 = 2.0 * (ux * dx + uy * dy + uz * dz) + d2;
        tryAccept(coords, dx, dy, dz, deltaBondLen2);
      }

      for (size_t i = 1; i + 1 < nBeads; ++i) {
        double* const c = coords + 3 * i;
        double dx = 0.0;
        double dy = 0.0;
        double dz = 0.0;
        const double d2 = sampleTrialMove(dx, dy, dz);
        const double ux = 2.0 * c[0] - c[-3] - c[3];
        const double uy = 2.0 * c[1] - c[-2] - c[4];
        const double uz = 2.0 * c[2] - c[-1] - c[5];
        const double deltaBondLen2 = 2.0 * ((ux * dx + uy * dy + uz * dz) + d2);
        tryAccept(c, dx, dy, dz, deltaBondLen2);
      }

      if (!fixLast) {
        double* const c = coords + 3 * (nBeads - 1);
        double dx = 0.0;
        double dy = 0.0;
        double dz = 0.0;
        const double d2 = sampleTrialMove(dx, dy, dz);
        const double ux = c[0] - c[-3];
        const double uy = c[1] - c[-2];
        const double uz = c[2] - c[-1];
        const double deltaBondLen2 = 2.0 * (ux * dx + uy * dy + uz * dz) + d2;
        tryAccept(c, dx, dy, dz, deltaBondLen2);
      }

      const double acceptanceRatio = static_cast<double>(numLastStepsAccepted) /
                                     static_cast<double>(nBeadsToMove);
      // dynamic step to target acceptance of 50%
      stepSize *= (1. + (acceptanceRatio - 0.5) / 10.);
    } while (static_cast<size_t>(iterations) < nSteps && stepSize > 1e-5);

#ifndef NDEBUG
    // validate bond lengths
    for (size_t i = 1; i < nBeads; ++i) {
      const double* const curr = coords + 3 * i;
      const double* const prev = coords + 3 * (i - 1);
      const double dx = curr[0] - prev[0];
      const double dy = curr[1] - prev[1];
      const double dz = curr[2] - prev[2];
      const double bondLen2 = dx * dx + dy * dy + dz * dz;
      RUNTIME_EXP_IFN(bondLen2 < 8. * meanSquaredBeadDistance,
                      "Invalid bond length after equilibration got " +
                        std::to_string(bondLen2) + " at index " +
                        std::to_string(i) + ".");
    }
#endif
  }

  /**
   * @brief Equilibrate a chain's bond lengths via Metropolis Monte Carlo.
   *
   * @tparam Rng Uniform random bit generator type.
   * @param coordinates Flat Eigen vector of bead coordinates (size 3 * nBeads).
   * @param meanSquaredBeadDistance Target mean squared bond length.
   * @param rng Random number generator.
   * @param fixFirst Whether the first bead is held fixed.
   * @param fixLast Whether the last bead is held fixed.
   * @param nSteps Maximum number of MC sweeps.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline void equilibrateChainWithMC(Eigen::VectorXd& coordinates,
                                     const double meanSquaredBeadDistance,
                                     Rng& rng,
                                     const bool fixFirst = false,
                                     const bool fixLast = false,
                                     const size_t nSteps = 1000)
  {
    INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                       "Coordinates must have a multiple of 3 elements");
    const size_t nBeads = static_cast<size_t>(coordinates.size() / 3);
    equilibrateChainWithMC(coordinates.data(),
                           nBeads,
                           meanSquaredBeadDistance,
                           rng,
                           fixFirst,
                           fixLast,
                           nSteps);
  }

}
}
