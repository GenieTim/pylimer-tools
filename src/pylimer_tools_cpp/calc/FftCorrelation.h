#pragma once

#include "../utils/ParallelExceptionGuard.h"
#include "../utils/utilityMacros.h"
#include <Eigen/Core>
#include <algorithm>
#include <bit>
#include <complex>
#include <cstddef>
#include <limits>
#include <numeric>
#include <unsupported/Eigen/FFT>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::calc {

/** Number of frames up to which the direct summation is used instead */
inline constexpr size_t kFftThreshold = 32;

inline Eigen::Index
computeValidatedFftLength(const size_t numFrames)
{
  // Largest power of two representable by Eigen::FFT's int sizes is 2^30
  RUNTIME_EXP_IFN(numFrames <= (size_t{ 1 } << 29),
                  "Trajectory is too long for the FFT");
  return static_cast<Eigen::Index>(std::bit_ceil(2 * numFrames));
}

/**
 * @brief Sum of the (zero-padded) power spectra of the components of many 3D
 * vectors.
 *
 * @param numFrames Number of frames
 * @param numVectors Number of vectors per frame
 * @param fillBlock Called as `fillBlock(firstVector, blockSize, series)`, from
 * several threads; writes component c of vector `firstVector + i` in frame t to
 * `series(t, 3 * i + c)`
 * @param outSquaredNorms If given, receives the sum of the squared norms of all
 * vectors, per frame
 */
template<typename FillBlock>
Eigen::VectorXd
accumulatePowerSpectrum(const Eigen::Index numFrames,
                        const Eigen::Index numVectors,
                        const FillBlock& fillBlock,
                        Eigen::VectorXd* const outSquaredNorms = nullptr)
{
  const Eigen::Index fftLen =
    computeValidatedFftLength(static_cast<size_t>(numFrames));
  Eigen::VectorXd powerSum = Eigen::VectorXd::Zero(fftLen);
  if (outSquaredNorms != nullptr) {
    outSquaredNorms->setZero(numFrames);
  }

  // Gather a few vectors per pass over the frames, as each frame is usually
  // stored separately
  constexpr Eigen::Index kVectorsPerBlock = 16;
  const Eigen::Index numBlocks =
    (numVectors + kVectorsPerBlock - 1) / kVectorsPerBlock;

  utils::ParallelExceptionGuard guard;
#ifdef OPENMP_FOUND
  const int nThreads = std::min(omp_get_max_threads(),
                                static_cast<int>(std::min<Eigen::Index>(
                                  numBlocks, std::numeric_limits<int>::max())));
#pragma omp parallel if (numBlocks > 1) num_threads(nThreads)
#endif
  {
    Eigen::FFT<double> fft;
    Eigen::VectorXcd timeBuf;
    Eigen::VectorXcd freqBuf;
    Eigen::VectorXd localNorms;
    Eigen::VectorXd localPower;
    Eigen::MatrixXd series;
    bool hasScratch = false;
    guard.run([&]() {
      timeBuf.setZero(fftLen);
      freqBuf.resize(fftLen);
      localNorms.setZero(numFrames);
      localPower.setZero(fftLen);
      series.resize(numFrames, 3 * kVectorsPerBlock);
      hasScratch = true;
    });

#ifdef OPENMP_FOUND
#pragma omp for schedule(static)
#endif
    for (Eigen::Index block = 0; block < numBlocks; ++block) {
      guard.run([&]() {
        if (!hasScratch) {
          return;
        }
        const Eigen::Index firstVector = block * kVectorsPerBlock;
        const Eigen::Index blockSize =
          std::min(kVectorsPerBlock, numVectors - firstVector);
        const Eigen::Index numCols = 3 * blockSize;
        fillBlock(firstVector, blockSize, series);
        if (outSquaredNorms != nullptr) {
          localNorms += series.leftCols(numCols).rowwise().squaredNorm();
        }

        // Transform two real series a, b at once: the real part of the
        // autocorrelation of a + ib is the sum of both autocorrelations
        for (Eigen::Index q = 0; q < numCols; q += 2) {
          timeBuf.head(numFrames).real() = series.col(q);
          if (q + 1 < numCols) {
            timeBuf.head(numFrames).imag() = series.col(q + 1);
          } else {
            timeBuf.head(numFrames).imag().setZero();
          }
          fft.fwd(freqBuf, timeBuf);
          localPower += freqBuf.cwiseAbs2();
        }
      });
    }

#ifdef OPENMP_FOUND
#pragma omp critical(pylimer_fft_power_reduce)
#endif
    if (hasScratch) {
      powerSum += localPower;
      if (outSquaredNorms != nullptr) {
        *outSquaredNorms += localNorms;
      }
    }
  }
  guard.rethrowIfException();

  return powerSum;
}

/** The autocorrelation sums over all origins, at the lags [0, numFrames) */
inline Eigen::VectorXd
correlationSumsFromPower(const Eigen::VectorXd& powerSum,
                         const Eigen::Index numFrames)
{
  const Eigen::VectorXcd powerComplex = powerSum.cast<std::complex<double>>();
  Eigen::VectorXcd corr(powerSum.size());
  Eigen::FFT<double> fft;
  fft.inv(corr, powerComplex);
  return corr.head(numFrames).real();
}

/**
 * @brief Autocorrelation per lag, averaged over all origins and divided by
 * `normFactor`; see `accumulatePowerSpectrum` for `fillBlock`.
 */
template<typename FillBlock>
Eigen::VectorXd
computeAutocorrelationFFT(const Eigen::Index numFrames,
                          const Eigen::Index numVectors,
                          const FillBlock& fillBlock,
                          const double normFactor)
{
  const Eigen::ArrayXd sums = correlationSumsFromPower(
    accumulatePowerSpectrum(numFrames, numVectors, fillBlock), numFrames);
  const Eigen::ArrayXd originsPerLag =
    Eigen::ArrayXd::LinSpaced(numFrames, static_cast<double>(numFrames), 1.0);
  return sums / originsPerLag / normFactor;
}

/**
 * @brief Mean squared displacement per lag, averaged over all origins and
 * vectors. To keep the precision, `fillBlock` (see `accumulatePowerSpectrum`)
 * should provide the displacements since the first frame.
 */
template<typename FillBlock>
Eigen::VectorXd
computeMSDFFT(const Eigen::Index numFrames,
              const Eigen::Index numVectors,
              const FillBlock& fillBlock)
{
  Eigen::VectorXd squaredNorms;
  const Eigen::VectorXd powerSum =
    accumulatePowerSpectrum(numFrames, numVectors, fillBlock, &squaredNorms);
  const Eigen::VectorXd sums = correlationSumsFromPower(powerSum, numFrames);

  const size_t M = static_cast<size_t>(numFrames);
  std::vector<double> prefix(M + 1, 0.0);
  std::partial_sum(
    squaredNorms.begin(), squaredNorms.end(), prefix.begin() + 1);

  Eigen::VectorXd msd = Eigen::VectorXd::Zero(numFrames);
  for (size_t tau = 1; tau < M; ++tau) {
    const Eigen::Index tauIdx = static_cast<Eigen::Index>(tau);
    const double normSum = prefix[M - tau] + (prefix[M] - prefix[tau]);
    const double denom =
      static_cast<double>(M - tau) * static_cast<double>(numVectors);
    msd(tauIdx) = std::max(0.0, normSum - 2.0 * sums(tauIdx)) / denom;
  }
  return msd;
}

/** As `computeMSDFFT`, for one (nodes x 3) matrix per frame */
inline Eigen::VectorXd
computeTimeAveragedMSDFFT(const std::vector<Eigen::MatrixXd>& trajectory,
                          const Eigen::Index numFrames,
                          const Eigen::Index numNodes)
{
  return computeMSDFFT(numFrames,
                       numNodes,
                       [&trajectory, numFrames](const Eigen::Index firstNode,
                                                const Eigen::Index blockSize,
                                                Eigen::MatrixXd& series) {
                         const Eigen::MatrixXd& frame0 = trajectory[0];
                         for (Eigen::Index t = 0; t < numFrames; ++t) {
                           const Eigen::MatrixXd& frame =
                             trajectory[static_cast<size_t>(t)];
                           for (Eigen::Index c = 0; c < 3; ++c) {
                             for (Eigen::Index i = 0; i < blockSize; ++i) {
                               series(t, 3 * i + c) = frame(firstNode + i, c) -
                                                      frame0(firstNode + i, c);
                             }
                           }
                         }
                       });
}

/** As `computeMSDFFT`, for frames of the form (x0, y0, z0, x1, ...) */
inline Eigen::VectorXd
computeTimeAveragedMSDFFT(const std::vector<Eigen::VectorXd>& frames)
{
  if (frames.empty() || frames[0].size() == 0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(frames.size()));
  }
  return computeMSDFFT(
    static_cast<Eigen::Index>(frames.size()),
    frames[0].size() / 3,
    [&frames](const Eigen::Index firstVector,
              const Eigen::Index blockSize,
              Eigen::MatrixXd& series) {
      for (size_t t = 0; t < frames.size(); ++t) {
        series.row(static_cast<Eigen::Index>(t)).head(3 * blockSize) =
          (frames[t] - frames[0]).segment(3 * firstVector, 3 * blockSize);
      }
    });
}

/**
 * @brief Autocorrelation averaged over the vectors, for frames of the form
 * (x0, y0, z0, x1, ...)
 */
inline Eigen::VectorXd
computeVectorAutocorrelationFFT(const std::vector<Eigen::VectorXd>& frames)
{
  if (frames.empty() || frames[0].size() == 0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(frames.size()));
  }
  const Eigen::Index numVectors = frames[0].size() / 3;
  return computeAutocorrelationFFT(
    static_cast<Eigen::Index>(frames.size()),
    numVectors,
    [&frames](const Eigen::Index firstVector,
              const Eigen::Index blockSize,
              Eigen::MatrixXd& series) {
      for (size_t t = 0; t < frames.size(); ++t) {
        series.row(static_cast<Eigen::Index>(t)).head(3 * blockSize) =
          frames[t].segment(3 * firstVector, 3 * blockSize);
      }
    },
    static_cast<double>(numVectors));
}

/** Autocorrelation of a single vector, given as one column per frame */
inline Eigen::VectorXd
computeVectorSeriesAutocorrelationFFT(const Eigen::Matrix3Xd& series,
                                      const double normFactor)
{
  return computeAutocorrelationFFT(
    series.cols(),
    1,
    [&series](const Eigen::Index /* firstVector */,
              const Eigen::Index /* blockSize */,
              Eigen::MatrixXd& out) { out.leftCols(3) = series.transpose(); },
    normFactor);
}

} // namespace pylimer_tools::calc
