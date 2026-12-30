#pragma once

#include "./SpectralUtils.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <limits>
#include <vector>

namespace pylimer_tools::calc {

/**
 * @brief Checks if Metal GPU acceleration is available on this system.
 */
bool
isMetalAvailable();

/**
 * @brief Computes Chebyshev moments for Kernel Polynomial Method (KPM)
 * directly on Apple Silicon GPU using Metal compute kernels for SpMV,
 * vector recurrence, and dot product reductions.
 *
 * Uses the Chebyshev product identity $T_{2k}(x) = 2 T_k(x)^2 - 1$ and
 * $T_{2k+1}(x) = 2 T_k(x) T_{k+1}(x) - T_1(x)$ to evaluate $M$ moments in
 * $\lfloor M/2 \rfloor$ SpMM steps. The kernels run in float32, but zero row
 * sums of the matrix are preserved exactly.
 *
 * @param mat The symmetric, compressed connectivity matrix
 * @param numMoments Number of Chebyshev moments
 * @param numRandomVectors Number of random vectors for stochastic trace
 * estimation
 * @param makeStartVector Generator of the (normalised) random vectors
 * @param c Spectral shift parameter
 * @param w Spectral scale parameter
 * @param batchSize Batch size for multi-RHS block SpMM (1, 4, or 8; default 4)
 * @return Chebyshev moments averaged over the random vectors (not damped)
 */
Eigen::VectorXd
computeChebyshevMomentsKPMMetal(const Eigen::SparseMatrix<double>& mat,
                                size_t numMoments,
                                size_t numRandomVectors,
                                const StartVectorGenerator& makeStartVector,
                                double c,
                                double w,
                                size_t batchSize = 4);

/**
 * @brief Ritz values of `runLanczosMetal` up to this fraction of the largest
 * diagonal entry are numerical zeros in float32.
 */
inline constexpr double METAL_LANCZOS_ZERO_TOLERANCE =
  4.0 * static_cast<double>(std::numeric_limits<float>::epsilon());

/**
 * @brief Runs the Lanczos iterations of Stochastic Lanczos Quadrature (SLQ) on
 * the Apple Silicon GPU, batched and in float32.
 *
 * Zero row sums of the matrix are preserved exactly, but eigenvalues below
 * about 1e-6 times the largest diagonal entry are not resolved in float32.
 *
 * @param mat The symmetric, compressed connectivity matrix
 * @param numRandomVectors Number of start vectors
 * @param makeStartVector Generator of the (deflated) start vectors
 * @param numSteps Maximum number of Lanczos steps per vector
 * @return The Lanczos coefficients of each start vector
 */
std::vector<LanczosCoefficients>
runLanczosMetal(const Eigen::SparseMatrix<double>& mat,
                size_t numRandomVectors,
                const StartVectorGenerator& makeStartVector,
                size_t numSteps);

} // namespace pylimer_tools::calc
