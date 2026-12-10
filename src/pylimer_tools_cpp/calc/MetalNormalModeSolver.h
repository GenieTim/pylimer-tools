#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <vector>

namespace pylimer_tools::calc {

/**
 * @brief Computes Jackson damping kernel for KPM
 */
Eigen::VectorXd
computeJacksonKernel(size_t numMoments);

/**
 * @brief Checks if Metal GPU acceleration is available on this system.
 */
bool
isMetalAvailable();

/**
 * @brief Computes Chebyshev moments for Kernel Polynomial Method (KPM)
 * directly on Apple Silicon GPU using Metal compute kernels for SpMV,
 * vector recurrence, and parallel dot product reductions.
 *
 * Uses the Chebyshev product identity $T_{2k}(x) = 2 T_k(x)^2 - 1$ and
 * $T_{2k+1}(x) = 2 T_k(x) T_{k+1}(x) - T_1(x)$ to evaluate $M$ moments in
 * $\lfloor M/2 \rfloor$ SpMM steps.
 *
 * @param mat The assembled connectivity matrix
 * @param numMoments Number of Chebyshev moments
 * @param numRandomVectors Number of random vectors for stochastic trace
 * estimation
 * @param c Spectral shift parameter
 * @param w Spectral scale parameter
 * @param batchSize Batch size for multi-RHS block SpMM (1, 4, or 8; default 4)
 * @return Damped Chebyshev moments vector
 */
Eigen::VectorXd
computeChebyshevMomentsKPMMetal(const Eigen::SparseMatrix<double>& mat,
                                size_t numMoments,
                                size_t numRandomVectors,
                                double c,
                                double w,
                                size_t batchSize = 4);

/**
 * @brief Computes Stochastic Lanczos Quadrature (SLQ) spectral nodes and
 * weights on Apple Silicon GPU using batched Metal Lanczos iterations in
 * float32, with tridiagonal eigensolve in float64 on CPU.
 *
 * @param mat The assembled connectivity matrix
 * @param initialVectors Pre-deflated initial random vectors (prepared in
 * float64 on CPU)
 * @param numSteps Maximum number of Lanczos steps per vector
 * @param outLambdaNodes Output vector receiving positive Ritz eigenvalues
 * @param outDeltaN Output vector receiving quadrature weights
 */
void
computeSLQMetal(const Eigen::SparseMatrix<double>& mat,
                const std::vector<Eigen::VectorXd>& initialVectors,
                size_t numSteps,
                std::vector<double>& outLambdaNodes,
                std::vector<double>& outDeltaN);

} // namespace pylimer_tools::calc
