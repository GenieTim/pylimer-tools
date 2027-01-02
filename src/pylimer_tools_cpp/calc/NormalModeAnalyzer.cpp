#include "./NormalModeAnalyzer.h"

#include "../entities/Universe.h"
#include "../utils/AMGSolver.h"
#include "../utils/ExtraEigenTypes.h"
#include "../utils/GraphLaplacianUtils.h"
#include "../utils/ParallelExceptionGuard.h"
#include "../utils/utilityMacros.h"
#ifdef __APPLE__
#include "./AccelerateSparseShiftSolve.h"
#endif
#ifdef OPENMP_FOUND
#include <omp.h>
#endif
#include "./EigenSparseShiftSolve.h"
#include "./SpectralUtils.h"
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <Eigen/QR>
#include <Eigen/Sparse>
#include <Spectra/SymEigsShiftSolver.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <unsupported/Eigen/FFT>

#include <iostream>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <random>
#include <sstream>
#include <unordered_map>
#include <vector>
#ifdef EIGEN_USE_LAPACKE
#include <complex>
#define lapack_complex_float std::complex<float>
#define lapack_complex_double std::complex<double>
#endif

#ifdef USE_CUDA
#include <cuda_runtime.h>
#include <cusolverDn.h>
#endif

#ifdef USE_METAL
#include "MetalNormalModeSolver.h"
#endif

namespace pylimer_tools::calc {

namespace {

  /** Bounds on the spectrum of a symmetric sparse matrix */
  struct MatrixBounds
  {
    double scale = 0.0; ///< The infinity norm, max_i sum_j |A_ij|
    double lower = 0.0; ///< Gershgorin, min_i(a_ii - r_i)
    double upper = 0.0; ///< Gershgorin, max_i(a_ii + r_i)

    /** Threshold, relative to the scale, below which eigenvalues are zero */
    [[nodiscard]] double getZeroTolerance() const
    {
      return this->scale > 0.0 ? 1e-12 * this->scale : 1e-12;
    }

    [[nodiscard]] bool mayBeIndefinite() const
    {
      return this->lower < -this->getZeroTolerance();
    }
  };

  MatrixBounds computeMatrixBounds(const Eigen::SparseMatrix<double>& mat)
  {
    if (mat.rows() == 0) {
      return {};
    }
    MatrixBounds bounds = { 0.0,
                            std::numeric_limits<double>::infinity(),
                            -std::numeric_limits<double>::infinity() };
    for (Eigen::Index col = 0; col < mat.outerSize(); ++col) {
      double diag = 0.0;
      double offDiagSum = 0.0;
      for (Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it) {
        if (it.row() == col) {
          diag = it.value();
        } else {
          offDiagSum += std::abs(it.value());
        }
      }
      bounds.scale = std::max(bounds.scale, std::abs(diag) + offDiagSum);
      bounds.lower = std::min(bounds.lower, diag - offDiagSum);
      bounds.upper = std::max(bounds.upper, diag + offDiagSum);
    }
    return bounds;
  }

  /**
   * @brief Analytical eigenvalues of an unpinned unit-weight dimer, linear
   * chain, or ring; returns std::nullopt otherwise.
   */
  std::optional<Eigen::ArrayXd> tryAnalyticalChainOrRingEigenvalues(
    const size_t numNodes,
    const std::vector<size_t>& localDeg,
    const size_t numInternalEdges,
    const bool allUnitWeights)
  {
    if (!allUnitWeights || numNodes < 2) {
      return std::nullopt;
    }
    if (numNodes == 2 && numInternalEdges == 1) {
      Eigen::ArrayXd evals(2);
      evals << 0.0, 2.0;
      return evals;
    }
    size_t deg1Count = 0;
    size_t deg2Count = 0;
    for (const size_t d : localDeg) {
      if (d == 1) {
        ++deg1Count;
      } else if (d == 2) {
        ++deg2Count;
      }
    }
    const bool isChain = numInternalEdges == numNodes - 1 && deg1Count == 2 &&
                         deg2Count == numNodes - 2;
    const bool isRing = numInternalEdges == numNodes && deg2Count == numNodes;
    if (!isChain && !isRing) {
      return std::nullopt;
    }
    const double mD = static_cast<double>(numNodes);
    const Eigen::ArrayXd modes = Eigen::ArrayXd::LinSpaced(
      static_cast<Eigen::Index>(numNodes), 0.0, mD - 1.0);
    return 4.0 * (modes * std::numbers::pi / (isChain ? 2.0 * mD : mD))
                   .sin()
                   .square();
  }

  void sortEigenpairs(const Eigen::VectorXd& rawEvals,
                      const Eigen::MatrixXd& rawEvecs,
                      const bool includeEigenvectors,
                      Eigen::VectorXd& outEvals,
                      Eigen::MatrixXd& outEvecs)
  {
    std::vector<Eigen::Index> order(static_cast<size_t>(rawEvals.size()));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(),
              order.end(),
              [&rawEvals](const Eigen::Index a, const Eigen::Index b) {
                return rawEvals[a] < rawEvals[b];
              });
    outEvals = rawEvals(order);
    if (includeEigenvectors) {
      outEvecs = rawEvecs(Eigen::placeholders::all, order);
    }
  }

  /**
   * View of node indices, to index Eigen objects with. A std::vector works as
   * well, but is copied into the expression, which is slow for small
   * components.
   */
  Eigen::Map<const Eigen::ArrayXst> asIndices(const std::vector<size_t>& nodes)
  {
    return { nodes.data(), static_cast<Eigen::Index>(nodes.size()) };
  }

  Eigen::ArrayXd dctIII(const std::vector<double>& coeffs)
  {
    const size_t q = coeffs.size();
    if (q == 0) {
      return Eigen::ArrayXd(0);
    }
    if (q == 1) {
      return Eigen::ArrayXd::Constant(1, coeffs[0]);
    }

    const Eigen::Index qIdx = static_cast<Eigen::Index>(q);
    const Eigen::Index nFft = 2 * qIdx;
    Eigen::VectorXcd input = Eigen::VectorXcd::Zero(nFft);
    const double angleScale = -std::numbers::pi / static_cast<double>(nFft);
    for (size_t r = 0; r < q; ++r) {
      input[static_cast<Eigen::Index>(r)] =
        coeffs[r] * std::polar(1.0, angleScale * static_cast<double>(r));
    }

    thread_local Eigen::FFT<double> fft;
    Eigen::VectorXcd spectrum(nFft);
    fft.fwd(spectrum, input);
    return spectrum.head(qIdx).real().array();
  }

  Eigen::MatrixXd orthonormalizeAgainstTwo(const Eigen::MatrixXd& Q1,
                                           const Eigen::MatrixXd& Q2,
                                           Eigen::MatrixXd& W,
                                           const double relTol)
  {
    const Eigen::Index nRows = W.rows();
    const Eigen::Index wCols = W.cols();
    if (wCols == 0) {
      return Eigen::MatrixXd(nRows, 0);
    }

    const Eigen::VectorXd origNorms = W.colwise().norm();
    for (int pass = 0; pass < 2; ++pass) {
      if (Q1.cols() > 0) {
        W.noalias() -= Q1 * (Q1.transpose() * W);
      }
      if (Q2.cols() > 0) {
        W.noalias() -= Q2 * (Q2.transpose() * W);
      }
    }

    Eigen::MatrixXd filtered(nRows, wCols);
    Eigen::Index kept = 0;
    for (Eigen::Index j = 0; j < wCols; ++j) {
      const double nrm = W.col(j).norm();
      if (origNorms[j] > 1e-15 && nrm > relTol * origNorms[j] && nrm > 1e-14) {
        filtered.col(kept) = W.col(j) / nrm;
        ++kept;
      }
    }
    if (kept == 0) {
      return Eigen::MatrixXd(nRows, 0);
    }

    Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(filtered.leftCols(kept));
    qr.setThreshold(relTol);
    const Eigen::Index rank = qr.rank();
    if (rank == 0) {
      return Eigen::MatrixXd(nRows, 0);
    }
    Eigen::MatrixXd result = Eigen::MatrixXd::Identity(nRows, rank);
    result.applyOnTheLeft(qr.householderQ().setLength(qr.nonzeroPivots()));
    return result;
  }

  void orthonormalizePairWithImage(const Eigen::MatrixXd& X,
                                   const Eigen::MatrixXd& AX,
                                   Eigen::MatrixXd& P,
                                   Eigen::MatrixXd& AP,
                                   Eigen::MatrixXd& outPOrth,
                                   Eigen::MatrixXd& outAPOrth,
                                   const double relTol)
  {
    const Eigen::Index nRows = P.rows();
    const Eigen::Index pCols = P.cols();
    if (pCols == 0) {
      outPOrth.resize(nRows, 0);
      outAPOrth.resize(nRows, 0);
      return;
    }

    outPOrth.resize(nRows, pCols);
    outAPOrth.resize(nRows, pCols);
    Eigen::Index keptCount = 0;

    for (Eigen::Index j = 0; j < pCols; ++j) {
      Eigen::VectorXd col = P.col(j);
      Eigen::VectorXd aCol = AP.col(j);
      const double origNorm = col.norm();
      if (origNorm <= 1e-15) {
        continue;
      }

      for (int pass = 0; pass < 2; ++pass) {
        if (X.cols() > 0) {
          const Eigen::VectorXd coeffs = X.transpose() * col;
          col.noalias() -= X * coeffs;
          aCol.noalias() -= AX * coeffs;
        }
        if (keptCount > 0) {
          const Eigen::Ref<const Eigen::MatrixXd> prevP =
            outPOrth.leftCols(keptCount);
          const Eigen::Ref<const Eigen::MatrixXd> prevAP =
            outAPOrth.leftCols(keptCount);
          const Eigen::VectorXd coeffs = prevP.transpose() * col;
          col.noalias() -= prevP * coeffs;
          aCol.noalias() -= prevAP * coeffs;
        }
      }

      const double newNorm = col.norm();
      if (newNorm > relTol * origNorm && newNorm > 1e-14) {
        const double invNorm = 1.0 / newNorm;
        outPOrth.col(keptCount) = col * invNorm;
        outAPOrth.col(keptCount) = aCol * invNorm;
        ++keptCount;
      }
    }

    outPOrth.conservativeResize(nRows, keptCount);
    outAPOrth.conservativeResize(nRows, keptCount);
  }

  /**
   * @brief Shift-invert operator on the orthogonal complement of the (already
   * known) orthonormal eigenvectors in `locked`.
   */
  template<class Op>
  class DeflatedShiftInvertOp
  {
  public:
    using Scalar = double;

    DeflatedShiftInvertOp(const Eigen::SparseMatrix<double>& mat,
                          const Eigen::MatrixXd& locked)
      : op_(mat)
      , locked_(locked)
    {
    }

    [[nodiscard]] Eigen::Index rows() const { return op_.rows(); }
    [[nodiscard]] Eigen::Index cols() const { return op_.cols(); }
    void set_shift(const double sigma) { op_.set_shift(sigma); }

    void perform_op(const double* const xIn, double* const yOut) const
    {
      if (locked_.cols() == 0) {
        op_.perform_op(xIn, yOut);
        return;
      }
      Eigen::VectorXd x = Eigen::Map<const Eigen::VectorXd>(xIn, cols());
      for (int pass = 0; pass < 2; ++pass) {
        x.noalias() -= locked_ * (locked_.transpose() * x);
      }
      Eigen::Map<Eigen::VectorXd> y(yOut, rows());
      op_.perform_op(x.data(), yOut);
      for (int pass = 0; pass < 2; ++pass) {
        y.noalias() -= locked_ * (locked_.transpose() * y);
      }
    }

  private:
    Op op_;
    const Eigen::MatrixXd& locked_;
  };

  constexpr Eigen::Index kSpectraMaxIterations = 1000;
  constexpr double kSpectraTolerance = 1e-10;

  template<class Op>
  bool spectraShiftInvert(const Eigen::SparseMatrix<double>& mat,
                          const Eigen::MatrixXd& locked,
                          const size_t nev,
                          const size_t ncv,
                          const double sigma,
                          const bool includeEigenvectors,
                          Eigen::VectorXd& outEvals,
                          Eigen::MatrixXd& outEvecs)
  {
    try {
      DeflatedShiftInvertOp<Op> op(mat, locked);
      Spectra::SymEigsShiftSolver<DeflatedShiftInvertOp<Op>> eigs(
        op,
        static_cast<Eigen::Index>(nev),
        static_cast<Eigen::Index>(ncv),
        sigma);
      eigs.init();
      // selects by the magnitude of 1 / (lambda - sigma), sorts by lambda
      eigs.compute(Spectra::SortRule::LargestMagn,
                   kSpectraMaxIterations,
                   kSpectraTolerance,
                   Spectra::SortRule::SmallestAlge);
      if (eigs.info() != Spectra::CompInfo::Successful) {
        return false;
      }
      outEvals = eigs.eigenvalues();
      if (includeEigenvectors) {
        outEvecs = eigs.eigenvectors();
      }
      return true;
    } catch (const std::exception&) {
      return false;
    }
  }

  /**
   * @brief The `nev` eigenpairs closest to `sigma`, sorted; false if not
   * possible. The orthonormal eigenvectors in `locked` are left out.
   *
   * Can miss copies of degenerate eigenvalues.
   */
  bool shiftInvert(const Eigen::SparseMatrix<double>& mat,
                   const size_t nev,
                   const size_t ncv,
                   const double sigma,
                   const bool includeEigenvectors,
                   Eigen::VectorXd& outEvals,
                   Eigen::MatrixXd& outEvecs,
                   const Eigen::MatrixXd& locked = Eigen::MatrixXd())
  {
#ifdef __APPLE__
    if (spectraShiftInvert<AccelerateShiftInvertOp>(mat,
                                                    locked,
                                                    nev,
                                                    ncv,
                                                    sigma,
                                                    includeEigenvectors,
                                                    outEvals,
                                                    outEvecs)) {
      return true;
    }
#endif
    return spectraShiftInvert<EigenShiftInvertOp>(
      mat, locked, nev, ncv, sigma, includeEigenvectors, outEvals, outEvecs);
  }

  /** Counts eigenvalues by the inertia of the shifted matrix. */
  class EigenvalueCounter
  {
  public:
    explicit EigenvalueCounter(const Eigen::SparseMatrix<double>& mat,
                               const double scale)
      : shifted_(mat)
      , scale_(scale)
    {
      ldlt_.analyzePattern(shifted_.matrix());
    }

    /** The number of eigenvalues (with multiplicity) below `sigma`. */
    [[nodiscard]] size_t countBelow(const double sigma)
    {
      const std::optional<size_t> count = tryCountBelow(sigma);
      RUNTIME_EXP_IFN(count.has_value(),
                      "Counting the eigenvalues below " +
                        std::to_string(sigma) +
                        " failed: the matrix cannot be factorized");
      return *count;
    }

    /** As `countBelow`, but empty if the matrix cannot be factorized. */
    [[nodiscard]] std::optional<size_t> tryCountBelow(const double sigma)
    {
      const double pertScale = std::max(this->scale_, 1e-30);
      constexpr std::array<double, 4> perturbations = {
        0.0, 1.234567e-8, -2.345678e-8, 5.678901e-7
      };
      for (const double pert : perturbations) {
        shifted_.setShift(sigma + pert * pertScale);
        ldlt_.factorize(shifted_.matrix());
        if (ldlt_.info() == Eigen::Success) {
          return static_cast<size_t>((ldlt_.vectorD().array() < 0.0).count());
        }
      }
      return std::nullopt;
    }

  private:
    pylimer_tools::utils::ShiftedMatrix shifted_;
    double scale_;
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt_;
  };

  /** The number of negative eigenvalues, empty if it cannot be determined */
  std::optional<size_t> tryCountNegative(const MatrixBounds& bounds,
                                         EigenvalueCounter& counter)
  {
    return bounds.mayBeIndefinite()
             ? counter.tryCountBelow(-bounds.getZeroTolerance())
             : std::optional<size_t>(0);
  }

  std::optional<size_t> tryCountNegative(const Eigen::SparseMatrix<double>& mat,
                                         const MatrixBounds& bounds)
  {
    if (!bounds.mayBeIndefinite()) {
      return 0;
    }
    EigenvalueCounter counter(mat, bounds.scale);
    return tryCountNegative(bounds, counter);
  }

  /**
   * @brief Random +-1 start vectors: vector `r` holds the draws
   * [r n, (r + 1) n) of one `seed`ed engine, independent of the thread count.
   */
  class RademacherVectors
  {
  public:
    RademacherVectors(const uint64_t seed,
                      const size_t numVectors,
                      const Eigen::Index n)
    {
      std::mt19937_64 rng(seed);
      engines_.reserve(numVectors);
      for (size_t r = 0; r < numVectors; ++r) {
        engines_.push_back(rng);
        if (r + 1 < numVectors) {
          rng.discard(static_cast<unsigned long long>(n));
        }
      }
    }

    void fill(const size_t r, const double value, Eigen::VectorXd& out) const
    {
      std::mt19937_64 rng = engines_[r];
      for (Eigen::Index i = 0; i < out.size(); ++i) {
        out[i] = (rng() & 1ULL) != 0 ? value : -value;
      }
    }

  private:
    std::vector<std::mt19937_64> engines_;
  };

  /**
   * @brief The lowest eigenpairs of a symmetric sparse matrix (including
   * negative eigenvalues when present), sorted; false if they could not be
   * obtained.
   *
   * A single Lanczos run can miss copies of degenerate eigenvalues. Therefore,
   * compare with the number of eigenvalues below the largest one found, and
   * search the missing ones orthogonal to those already known.
   */
  bool computeLowestByShiftInvert(const Eigen::SparseMatrix<double>& mat,
                                  const size_t nrOfEigenvalues,
                                  const bool includeEigenvectors,
                                  Eigen::VectorXd& outEvals,
                                  Eigen::MatrixXd& outEvecs)
  {
    const size_t n = static_cast<size_t>(mat.rows());
    const Eigen::Index numRequested =
      static_cast<Eigen::Index>(nrOfEigenvalues);
    const MatrixBounds bounds = computeMatrixBounds(mat);
    const double scale = bounds.scale;
    if (scale == 0.0) {
      outEvals = Eigen::VectorXd::Zero(numRequested);
      if (includeEigenvectors) {
        outEvecs =
          Eigen::MatrixXd::Identity(static_cast<Eigen::Index>(n), numRequested);
      }
      return true;
    }

    const double zeroTol = bounds.getZeroTolerance();
    EigenvalueCounter counter(mat, scale);

    double sigma = -1e-5 * scale;
    // if unknown, assume that there are negative eigenvalues
    if (tryCountNegative(bounds, counter).value_or(1) > 0) {
      sigma =
        bounds.lower - std::max(1e-5 * scale, 1e-3 * std::abs(bounds.lower));
    }

    Eigen::VectorXd evals;
    Eigen::MatrixXd evecs;
    if (!shiftInvert(mat,
                     nrOfEigenvalues,
                     std::min(2 * nrOfEigenvalues + 1, n),
                     sigma,
                     true,
                     evals,
                     evecs)) {
      return false;
    }

    size_t numMissingBefore = std::numeric_limits<size_t>::max();
    while (true) {
      // copies of the largest eigenvalue itself are interchangeable
      const double largest = evals[numRequested - 1];
      if (largest - sigma <= zeroTol) {
        break;
      }
      const double limit =
        largest - std::max(zeroTol, 1e-8 * std::max(std::abs(largest), scale));
      const size_t numFound =
        static_cast<size_t>((evals.array() < limit).count());
      const std::optional<size_t> numExisting = counter.tryCountBelow(limit);
      if (!numExisting.has_value()) {
        return false;
      }
      if (*numExisting <= numFound) {
        break;
      }
      const size_t numMissing = *numExisting - numFound;
      const size_t numKnown = static_cast<size_t>(evals.size());
      // every round finds at least one of them, else give up
      if (numMissing >= numMissingBefore || numKnown + numMissing >= n) {
        return false;
      }
      numMissingBefore = numMissing;

      Eigen::VectorXd newEvals;
      Eigen::MatrixXd newEvecs;
      if (!shiftInvert(
            mat,
            numMissing,
            std::min(std::max<size_t>(2 * numMissing + 1, 20), n - numKnown),
            sigma,
            true,
            newEvals,
            newEvecs,
            evecs)) {
        return false;
      }
      // DeflatedShiftInvertOp maps span(evecs) to mu = 0; numerical noise can
      // turn mu ~ -1e-16 into a spurious lambda = sigma + 1 / mu < sigma.
      // Filter out any eigenpairs outside the matrix spectrum or lying in
      // span(evecs), and re-orthogonalize accepted eigenvectors.
      const double upperBound =
        bounds.upper + std::max(zeroTol, 1e-6 * std::max(scale, 1.0));
      Eigen::VectorXd validEvals(newEvals.size());
      Eigen::MatrixXd validEvecs(evecs.rows(), newEvals.size());
      Eigen::Index numValid = 0;
      for (Eigen::Index j = 0; j < newEvals.size(); ++j) {
        const double lambda = newEvals[j];
        if (!std::isfinite(lambda) || lambda <= sigma || lambda > upperBound) {
          continue;
        }
        Eigen::VectorXd vec = newEvecs.col(j);
        for (int pass = 0; pass < 2; ++pass) {
          vec.noalias() -= evecs * (evecs.transpose() * vec);
          if (numValid > 0) {
            const Eigen::Ref<const Eigen::MatrixXd> accepted =
              validEvecs.leftCols(numValid);
            vec.noalias() -= accepted * (accepted.transpose() * vec);
          }
        }
        const double vecNorm = vec.norm();
        if (vecNorm <= 0.5) {
          continue;
        }
        validEvals[numValid] = lambda;
        validEvecs.col(numValid) = vec / vecNorm;
        ++numValid;
      }
      if (numValid == 0) {
        return false;
      }

      Eigen::VectorXd allEvals(evals.size() + numValid);
      allEvals << evals, validEvals.head(numValid);
      Eigen::MatrixXd allEvecs(evecs.rows(), allEvals.size());
      allEvecs << evecs, validEvecs.leftCols(numValid);
      sortEigenpairs(allEvals, allEvecs, true, evals, evecs);
    }

    outEvals = evals.head(numRequested);
    if (includeEigenvectors) {
      evecs.conservativeResize(Eigen::NoChange, numRequested);
      outEvecs = std::move(evecs);
    }
    return true;
  }

  /** Sums of the absolute off-diagonal entries of each row */
  Eigen::VectorXd offDiagonalRowSums(const Eigen::SparseMatrix<double>& mat)
  {
    Eigen::VectorXd sums = Eigen::VectorXd::Zero(mat.rows());
    for (Eigen::Index col = 0; col < mat.outerSize(); ++col) {
      for (Eigen::SparseMatrix<double>::InnerIterator it(mat, col); it; ++it) {
        if (it.row() != col) {
          sums[col] += std::abs(it.value());
        }
      }
    }
    return sums;
  }

  NormalModeSpectrum makeApproximateSpectrum(
    const std::vector<double>& eigenvalues,
    const std::vector<double>& weights,
    const Eigen::SparseMatrix<double>& mat)
  {
    return NormalModeSpectrum(
      Eigen::Map<const Eigen::VectorXd>(
        eigenvalues.data(), static_cast<Eigen::Index>(eigenvalues.size())),
      Eigen::Map<const Eigen::VectorXd>(
        weights.data(), static_cast<Eigen::Index>(weights.size())),
      std::nullopt,
      false,
      computeMatrixBounds(mat).getZeroTolerance());
  }

  /**
   * @brief Appends the Gauss quadrature of Lanczos runs to the spectrum.
   *
   * @param runs The Lanczos runs, one per start vector
   * @param totalWeight Number of modes represented by each start vector
   * @param zeroTolerance Ritz values up to this value are numerical zeros
   * @param outLambda Receives the Ritz values
   * @param outWeight Receives their weights, `totalWeight * q_{0j}^2`, averaged
   * over the runs with a non-vanishing start vector
   */
  void appendRitzQuadrature(std::vector<LanczosCoefficients> runs,
                            const double totalWeight,
                            const double zeroTolerance,
                            std::vector<double>& outLambda,
                            std::vector<double>& outWeight)
  {
    std::vector<std::vector<double>> firstRows(runs.size());
    bool allConverged = true;
    pylimer_tools::utils::ParallelExceptionGuard guard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic) reduction(&& : allConverged)
#endif
    for (size_t r = 0; r < runs.size(); ++r) {
      bool converged = false;
      guard.run([&]() {
        converged =
          solveTridiagonalFirstRow(runs[r].alpha, runs[r].beta, firstRows[r]);
      });
      allConverged = allConverged && converged;
    }
    guard.rethrowIfException();
    RUNTIME_EXP_IFN(allConverged,
                    "The eigenvalues of the Lanczos matrix did not converge");

    const size_t numUsed = static_cast<size_t>(std::count_if(
      runs.begin(), runs.end(), [](const LanczosCoefficients& run) {
        return !run.alpha.empty();
      }));
    if (numUsed == 0) {
      return;
    }
    const double weightPerRun = totalWeight / static_cast<double>(numUsed);
    for (size_t r = 0; r < runs.size(); ++r) {
      for (size_t j = 0; j < runs[r].alpha.size(); ++j) {
        const double lambda = runs[r].alpha[j];
        if (lambda > zeroTolerance) {
          const double q0 = firstRows[r][j];
          outLambda.push_back(lambda);
          outWeight.push_back(weightPerRun * q0 * q0);
        }
      }
    }
  }

  /** Whether to run on Metal; throws if Metal is required but unavailable. */
  bool useMetalBackend(const ComputeBackend backend, const Eigen::Index n)
  {
    // For small networks, the overhead of dispatching to the GPU outweighs its
    // throughput: the measured break-even on an M3 Pro is at 7000 to 9000
    // nodes with 12 threads. With a single one, e.g., in a pool of worker
    // processes, Metal is about 4 times faster for 6000 nodes already. The
    // break-even hardly depends on the number of vectors, moments or steps,
    // since both backends scale with them.
#ifdef OPENMP_FOUND
    const Eigen::Index nrOfThreads = omp_get_max_threads();
#else
    const Eigen::Index nrOfThreads = 1;
#endif
    const Eigen::Index metalAutoMinNodes =
      std::clamp<Eigen::Index>(850 * nrOfThreads, 3000, 10000);
    // decide this first, as checking the availability compiles the shaders
    if (backend == ComputeBackend::CPU ||
        (backend == ComputeBackend::AUTO && n < metalAutoMinNodes)) {
      return false;
    }
#ifdef USE_METAL
    const bool available = isMetalAvailable();
#else
    const bool available = false;
#endif
    INVALIDARG_EXP_IFN(backend != ComputeBackend::METAL || available,
                       "ComputeBackend::METAL was requested, but Metal is not "
                       "available; use AUTO or CPU.");
    return available;
  }

} // namespace

// ============================================================================
// MARK: NormalModeSpectrum
// ============================================================================

NormalModeSpectrum::NormalModeSpectrum(
  Eigen::VectorXd eigenvalues,
  std::optional<Eigen::VectorXd> weights,
  std::optional<Eigen::MatrixXd> eigenvectors,
  const bool isComplete,
  const std::optional<double> zeroTolerance)
  : eigenvalues_(std::move(eigenvalues))
  , isComplete_(isComplete)
{
  double tol = 1e-12;
  if (zeroTolerance.has_value()) {
    INVALIDARG_EXP_IFN(*zeroTolerance >= 0.0 && std::isfinite(*zeroTolerance),
                       "zeroTolerance must be finite and non-negative.");
    tol = *zeroTolerance;
  } else {
    const double maxAbsEig = this->eigenvalues_.size() > 0
                               ? this->eigenvalues_.cwiseAbs().maxCoeff()
                               : 0.0;
    tol = maxAbsEig > 0.0 ? 1e-12 * maxAbsEig : 1e-12;
  }
  this->eigenvalues_ =
    (this->eigenvalues_.array().abs() < tol).select(0.0, this->eigenvalues_);

  if (weights.has_value()) {
    INVALIDARG_EXP_IFN(weights->size() == this->eigenvalues_.size(),
                       "Weights size must match eigenvalues size.");
    this->weights_ = std::move(*weights);
  } else {
    this->weights_ = Eigen::VectorXd::Ones(this->eigenvalues_.size());
  }

  if (eigenvectors.has_value()) {
    INVALIDARG_EXP_IFN(
      eigenvectors->cols() == this->eigenvalues_.size(),
      "Eigenvector matrix column count must match eigenvalues size.");
    this->eigenvectors_ = std::move(*eigenvectors);
    this->hasEigenvectors_ = true;
  }
}

const Eigen::VectorXd&
NormalModeSpectrum::getEigenvalues() const
{
  return this->eigenvalues_;
}

const Eigen::VectorXd&
NormalModeSpectrum::getWeights() const
{
  return this->weights_;
}

std::optional<Eigen::MatrixXd>
NormalModeSpectrum::getEigenvectors() const
{
  if (!this->hasEigenvectors_) {
    return std::nullopt;
  }
  return this->eigenvectors_;
}

bool
NormalModeSpectrum::isComplete() const
{
  return this->isComplete_;
}

size_t
NormalModeSpectrum::getNumModes() const
{
  return static_cast<size_t>(this->eigenvalues_.size());
}

size_t
NormalModeSpectrum::getNumZeroModes() const
{
  return static_cast<size_t>((this->eigenvalues_.array() == 0.0).count());
}

Eigen::ArrayXd
NormalModeSpectrum::stressAutocorrelation(
  const Eigen::Ref<const Eigen::ArrayXd>& t) const
{
  Eigen::ArrayXd result = Eigen::ArrayXd::Zero(t.size());
  for (Eigen::Index i = 0; i < this->eigenvalues_.size(); ++i) {
    const double lambda = this->eigenvalues_[i];
    if (lambda <= 0.0 || !std::isfinite(lambda)) {
      continue;
    }
    const double w = this->weights_[i];
    if (w == 0.0 || !std::isfinite(w)) {
      continue;
    }
    result += w * (-2.0 * lambda * t).exp();
  }
  RUNTIME_EXP_IFN(result.allFinite(),
                  "Stress autocorrelation is not fully finite.");
  return result;
}

std::pair<Eigen::ArrayXd, Eigen::ArrayXd>
NormalModeSpectrum::evaluateModuli(
  const Eigen::Ref<const Eigen::ArrayXd>& omega,
  const bool computeStorage,
  const bool computeLoss) const
{
  const Eigen::Index nFreq = omega.size();
  Eigen::ArrayXd storage =
    computeStorage ? Eigen::ArrayXd::Zero(nFreq) : Eigen::ArrayXd();
  Eigen::ArrayXd loss =
    computeLoss ? Eigen::ArrayXd::Zero(nFreq) : Eigen::ArrayXd();

  Eigen::ArrayXd r(nFreq);
  Eigen::ArrayXd r2(nFreq);
  Eigen::ArrayXd invDenom(nFreq);

  for (Eigen::Index i = 0; i < this->eigenvalues_.size(); ++i) {
    const double lambda = this->eigenvalues_[i];
    if (lambda <= 0.0 || !std::isfinite(lambda)) {
      continue;
    }
    const double w = this->weights_[i];
    if (w == 0.0 || !std::isfinite(w)) {
      continue;
    }
    const double invTwoLambda = 0.5 / lambda;
    r = omega * invTwoLambda;
    r2 = r.square();
    invDenom = w / (1.0 + r2);
    if (computeStorage) {
      storage += r2 * invDenom;
    }
    if (computeLoss) {
      loss += r * invDenom;
    }
  }

  if (computeStorage) {
    RUNTIME_EXP_IFN(storage.allFinite(),
                    "Storage modulus is not fully finite.");
  }
  if (computeLoss) {
    RUNTIME_EXP_IFN(loss.allFinite(), "Loss modulus is not fully finite.");
  }
  return { std::move(storage), std::move(loss) };
}

Eigen::ArrayXd
NormalModeSpectrum::storageModulus(
  const Eigen::Ref<const Eigen::ArrayXd>& omega) const
{
  return this->evaluateModuli(omega, true, false).first;
}

Eigen::ArrayXd
NormalModeSpectrum::lossModulus(
  const Eigen::Ref<const Eigen::ArrayXd>& omega) const
{
  return this->evaluateModuli(omega, false, true).second;
}

std::pair<Eigen::ArrayXd, Eigen::ArrayXd>
NormalModeSpectrum::moduli(const Eigen::Ref<const Eigen::ArrayXd>& omega) const
{
  return this->evaluateModuli(omega, true, true);
}

// ============================================================================
// MARK: NormalModeAnalyzer Construction
// ============================================================================

NormalModeAnalyzer::NormalModeAnalyzer(const std::vector<size_t>& springFrom,
                                       const std::vector<size_t>& springTo,
                                       const std::vector<double>& weights,
                                       const size_t numNodes)
{
  this->assembledConnectivityMatrix_ =
    pylimer_tools::utils::assembleGraphLaplacian(
      springFrom, springTo, weights, numNodes);
}

NormalModeAnalyzer
NormalModeAnalyzer::fromMatrix(const Eigen::SparseMatrix<double>& matrix)
{
  INVALIDARG_EXP_IFN(matrix.rows() == matrix.cols(),
                     "Connectivity matrix must be square.");
  NormalModeAnalyzer analyzer;
  analyzer.assembledConnectivityMatrix_ = matrix;
  analyzer.assembledConnectivityMatrix_.makeCompressed();
  INVALIDARG_EXP_IFN(analyzer.assembledConnectivityMatrix_.coeffs().allFinite(),
                     "Connectivity matrix must contain only finite entries.");
  INVALIDARG_EXP_IFN(pylimer_tools::utils::isSymmetricSparseMatrix(
                       analyzer.assembledConnectivityMatrix_),
                     "Connectivity matrix must be symmetric.");
  return analyzer;
}

NormalModeAnalyzer
NormalModeAnalyzer::fromUniverse(
  const pylimer_tools::entities::Universe& universe,
  const std::vector<std::pair<size_t, size_t>>& entanglements)
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  size_t nAtoms = 0;
  pylimer_tools::utils::extractUniverseEdges(
    universe, springFrom, springTo, nAtoms);

  const auto vertexOf = [&universe](const size_t atomId) -> size_t {
    const std::optional<pylimer_tools::entities::VertexIdx> vertex =
      universe.tryGetIdxByAtomId(
        static_cast<pylimer_tools::entities::AtomId>(atomId));
    INVALIDARG_EXP_IFN(vertex.has_value(),
                       "Entangled atom with ID " + std::to_string(atomId) +
                         " does not exist in the universe.");
    return static_cast<size_t>(*vertex);
  };
  for (const std::pair<size_t, size_t>& pair : entanglements) {
    springFrom.push_back(vertexOf(pair.first));
    springTo.push_back(vertexOf(pair.second));
  }

  return NormalModeAnalyzer(springFrom, springTo, {}, nAtoms);
}

void
NormalModeAnalyzer::NullSpace::project(Eigen::Ref<Eigen::VectorXd> v) const
{
  for (size_t c = 0; c < this->components.size(); ++c) {
    if (this->isFloating[c] == 0) {
      continue;
    }
    auto component = v(asIndices(this->components[c]));
    const double mean = component.mean();
    component.array() -= mean;
  }
}

NormalModeAnalyzer::NullSpace
NormalModeAnalyzer::computeNullSpace(const Eigen::SparseMatrix<double>& mat)
{
  NullSpace result;
  pylimer_tools::utils::computeConnectedComponents(
    mat, result.components, &result.labels);
  result.isFloating.assign(result.components.size(), 1);

  for (Eigen::Index col = 0; col < mat.outerSize(); ++col) {
    if (rowSumOrZero(mat, col) != 0.0) {
      result.isFloating[result.labels[static_cast<size_t>(col)]] = 0;
    }
  }
  result.numZeroModes = static_cast<size_t>(
    std::count(result.isFloating.begin(), result.isFloating.end(), char{ 1 }));
  return result;
}

size_t
NormalModeAnalyzer::getNumConnectedComponents() const
{
  std::vector<std::vector<size_t>> components;
  pylimer_tools::utils::computeConnectedComponents(
    this->assembledConnectivityMatrix_, components);
  return components.size();
}

// ============================================================================
// MARK: Exact Solvers
// ============================================================================

void
NormalModeAnalyzer::solveLowModesAMGLOBPCG(
  const Eigen::SparseMatrix<double>& mat,
  const size_t numModes,
  const bool includeEigenvectors,
  Eigen::VectorXd& outEvals,
  Eigen::MatrixXd& outEvecs)
{
  const Eigen::Index n = mat.rows();
  INVALIDARG_EXP_IFN(mat.rows() == mat.cols(),
                     "Matrix must be square for AMG_LOBPCG");
  INVALIDARG_EXP_IFN(numModes > 0, "numModes must be greater than 0");
  INVALIDARG_EXP_IFN(numModes <= static_cast<size_t>(n),
                     "numModes must not exceed matrix size");

  if (n == 0) {
    outEvals = Eigen::VectorXd::Zero(0);
    if (includeEigenvectors) {
      outEvecs = Eigen::MatrixXd::Zero(0, 0);
    }
    return;
  }

  // 1. Identify connected components and exact constant nullspace modes
  const NullSpace nullSpace = computeNullSpace(mat);
  const Eigen::VectorXd diag = mat.diagonal();
  const double avgDiag = diag.size() > 0 ? diag.mean() : 0.0;

  const size_t numNullModes = nullSpace.numZeroModes;
  // the normalised constant modes, into the leading columns
  const auto writeNullModes = [&nullSpace](const size_t count,
                                           Eigen::MatrixXd& vectors) {
    Eigen::Index col = 0;
    for (size_t c = 0; c < nullSpace.components.size() &&
                       col < static_cast<Eigen::Index>(count);
         ++c) {
      if (nullSpace.isFloating[c] == 0) {
        continue;
      }
      const std::vector<size_t>& nodes = nullSpace.components[c];
      vectors.col(col)(asIndices(nodes))
        .setConstant(1.0 / std::sqrt(static_cast<double>(nodes.size())));
      ++col;
    }
  };
  if (numModes <= numNullModes) {
    RUNTIME_EXP_IFN(
      tryCountNegative(mat, computeMatrixBounds(mat)).value_or(1) == 0,
      "AMG_LOBPCG does not support indefinite matrices with negative "
      "eigenvalues; use a different solver.");
    outEvals = Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numModes));
    if (includeEigenvectors) {
      outEvecs = Eigen::MatrixXd::Zero(n, static_cast<Eigen::Index>(numModes));
      writeNullModes(numModes, outEvecs);
    }
    return;
  }

  const size_t kTarget = numModes - numNullModes;
  const size_t nEff = static_cast<size_t>(n) - numNullModes;
  const double resScale = avgDiag > 0.0 ? avgDiag : 1.0;
  const double convTol = 1e-8;

  const auto projectNullspace = [&nullSpace](Eigen::MatrixXd& M) {
    for (Eigen::Index col = 0; col < M.cols(); ++col) {
      nullSpace.project(M.col(col));
    }
  };

  pylimer_tools::utils::AMGConfig amgCfg;
  amgCfg.smoother = pylimer_tools::utils::AMGSmootherType::CHEBYSHEV;
  amgCfg.smoothingSteps = 2;
  pylimer_tools::utils::AMGSolver amg(amgCfg);
  amg.compute(mat);

  Eigen::MatrixXd lockedVecs(n, static_cast<Eigen::Index>(kTarget));
  Eigen::VectorXd lockedVals(static_cast<Eigen::Index>(kTarget));
  size_t lockedCount = 0;

  std::mt19937_64 rng(1337);
  std::normal_distribution<double> normalDist(0.0, 1.0);

  Eigen::MatrixXd carryVecs(n, 0);
  const Eigen::MatrixXd emptyMat(n, 0);

  auto projectNullAndLocked = [&](Eigen::MatrixXd& M) {
    projectNullspace(M);
    if (lockedCount > 0) {
      const Eigen::Ref<const Eigen::MatrixXd> L =
        lockedVecs.leftCols(static_cast<Eigen::Index>(lockedCount));
      for (int pass = 0; pass < 2; ++pass) {
        M.noalias() -= L * (L.transpose() * M);
        projectNullspace(M);
      }
    }
  };

  while (lockedCount < kTarget) {
    const size_t remNeeded = kTarget - lockedCount;
    const size_t remDim = nEff - lockedCount;
    const size_t chunkReq =
      (nEff <= 48) ? remNeeded : std::min<size_t>(20, remNeeded);
    const size_t guard =
      (remDim > chunkReq) ? std::min<size_t>(4, remDim - chunkReq) : 0;
    const size_t bAct = std::min(chunkReq + guard, remDim);

    Eigen::MatrixXd XInit(n, static_cast<Eigen::Index>(bAct));
    const Eigen::Index carryCols =
      std::min(carryVecs.cols(), static_cast<Eigen::Index>(bAct));
    if (carryCols > 0) {
      XInit.leftCols(carryCols) = carryVecs.leftCols(carryCols);
    }
    for (Eigen::Index col = carryCols; col < static_cast<Eigen::Index>(bAct);
         ++col) {
      for (Eigen::Index row = 0; row < n; ++row) {
        XInit(row, col) = normalDist(rng);
      }
    }

    projectNullAndLocked(XInit);
    Eigen::MatrixXd X =
      orthonormalizeAgainstTwo(emptyMat, emptyMat, XInit, 1e-12);
    int fillAttempts = 0;
    while (static_cast<size_t>(X.cols()) < bAct && fillAttempts < 8) {
      ++fillAttempts;
      const Eigen::Index missing = static_cast<Eigen::Index>(bAct) - X.cols();
      Eigen::MatrixXd extra(n, missing);
      for (Eigen::Index col = 0; col < missing; ++col) {
        for (Eigen::Index row = 0; row < n; ++row) {
          extra(row, col) = normalDist(rng);
        }
      }
      projectNullAndLocked(extra);
      const Eigen::MatrixXd extraOrth =
        orthonormalizeAgainstTwo(X, emptyMat, extra, 1e-12);
      if (extraOrth.cols() > 0) {
        Eigen::MatrixXd combined(n, X.cols() + extraOrth.cols());
        combined << X, extraOrth;
        X.swap(combined);
      }
    }

    Eigen::Index mAct = X.cols();
    if (mAct == 0) {
      break;
    }
    size_t lockCountThisChunk = std::min(chunkReq, static_cast<size_t>(mAct));

    Eigen::MatrixXd AX(n, mAct);
    AX.noalias() = mat * X;
    Eigen::MatrixXd H0(mAct, mAct);
    H0.noalias() = X.transpose() * AX;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es0(H0);
    RUNTIME_EXP_IFN(es0.info() == Eigen::Success,
                    "AMG_LOBPCG initial Rayleigh-Ritz eigensolve failed");
    Eigen::MatrixXd XTemp(n, mAct);
    Eigen::MatrixXd AXTemp(n, mAct);
    XTemp.noalias() = X * es0.eigenvectors();
    AXTemp.noalias() = AX * es0.eigenvectors();
    X.swap(XTemp);
    AX.swap(AXTemp);
    Eigen::VectorXd Lambda = es0.eigenvalues();

    Eigen::MatrixXd P(n, 0);
    Eigen::MatrixXd AP(n, 0);

    // Pre-allocated scratch buffers hoisted outside the iteration loop
    const Eigen::Index maxSubspace = 3 * mAct;
    Eigen::MatrixXd R(n, mAct);
    Eigen::VectorXd resNorms(mAct);
    Eigen::MatrixXd RAct(n, mAct);
    Eigen::MatrixXd WAct(n, mAct);
    Eigen::MatrixXd POrth;
    Eigen::MatrixXd APOrth;
    Eigen::MatrixXd QBuf(n, maxSubspace);
    Eigen::MatrixXd AQBuf(n, maxSubspace);
    Eigen::MatrixXd HBuf(maxSubspace, maxSubspace);
    Eigen::MatrixXd XNew(n, mAct);
    Eigen::MatrixXd AXNew(n, mAct);
    Eigen::MatrixXd PNew(n, mAct);
    Eigen::MatrixXd APNew(n, mAct);
    Eigen::MatrixXd HRef(mAct, mAct);
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> rrSolver;
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> esRef;
    std::vector<Eigen::Index> unconvCols;
    unconvCols.reserve(static_cast<size_t>(mAct));

    const size_t maxIters = 600;
    for (size_t iter = 0; iter < maxIters; ++iter) {
      R.noalias() = AX - X * Lambda.asDiagonal();
      resNorms = R.colwise().norm();

      unconvCols.clear();
      bool chunkConverged = true;
      for (Eigen::Index j = 0; j < mAct; ++j) {
        const double thresh = convTol * std::max(std::abs(Lambda[j]), resScale);
        if (resNorms[j] > thresh) {
          unconvCols.push_back(j);
          if (static_cast<size_t>(j) < lockCountThisChunk) {
            chunkConverged = false;
          }
        }
      }
      if (chunkConverged) {
        break;
      }

      const Eigen::Index nUnconv = static_cast<Eigen::Index>(unconvCols.size());
      RAct = R(Eigen::placeholders::all, unconvCols);

      WAct.resize(n, nUnconv);
      amg.applyVcycle(RAct, WAct);
      projectNullAndLocked(WAct);

      orthonormalizePairWithImage(X, AX, P, AP, POrth, APOrth, 1e-10);
      if (POrth.cols() > 0) {
        // Re-project POrth to prevent catastrophic cancellation from
        // amplifying tiny nullspace or locked components back to O(1).
        projectNullAndLocked(POrth);
        POrth = orthonormalizeAgainstTwo(X, emptyMat, POrth, 1e-10);
        if (POrth.cols() > 0) {
          APOrth.resize(n, POrth.cols());
          APOrth.noalias() = mat * POrth;
        } else {
          APOrth.resize(n, 0);
        }
      }

      Eigen::MatrixXd WOrth = orthonormalizeAgainstTwo(X, POrth, WAct, 1e-12);
      if (WOrth.cols() > 0) {
        projectNullAndLocked(WOrth);
        WOrth = orthonormalizeAgainstTwo(X, POrth, WOrth, 1e-10);
      }

      const Eigen::Index wCols = WOrth.cols();
      const Eigen::Index pCols = POrth.cols();
      if (wCols == 0 && pCols == 0) {
        break;
      }

      const Eigen::Index d = mAct + wCols + pCols;
      Eigen::Ref<Eigen::MatrixXd> Q = QBuf.leftCols(d);
      Eigen::Ref<Eigen::MatrixXd> AQ = AQBuf.leftCols(d);
      Q.leftCols(mAct) = X;
      AQ.leftCols(mAct) = AX;

      if (wCols > 0) {
        Q.middleCols(mAct, wCols) = WOrth;
        AQ.middleCols(mAct, wCols).noalias() = mat * WOrth;
      }
      if (pCols > 0) {
        Q.rightCols(pCols) = POrth;
        AQ.rightCols(pCols) = APOrth;
      }

      Eigen::Ref<Eigen::MatrixXd> H = HBuf.topLeftCorner(d, d);
      H.noalias() = Q.transpose() * AQ;
      rrSolver.compute(H);
      RUNTIME_EXP_IFN(rrSolver.info() == Eigen::Success,
                      "AMG_LOBPCG Rayleigh-Ritz eigensolve failed");

      const Eigen::Ref<const Eigen::MatrixXd> C =
        rrSolver.eigenvectors().leftCols(mAct);
      XNew.noalias() = Q * C;
      AXNew.noalias() = AQ * C;
      Lambda = rrSolver.eigenvalues().head(mAct);

      const Eigen::Index wpCols = wCols + pCols;
      PNew.noalias() = Q.rightCols(wpCols) * C.bottomRows(wpCols);
      APNew.noalias() = AQ.rightCols(wpCols) * C.bottomRows(wpCols);

      X.swap(XNew);
      AX.swap(AXNew);
      P.swap(PNew);
      AP.swap(APNew);

      if ((iter + 1) % 25 == 0) {
        projectNullAndLocked(X);
        X = orthonormalizeAgainstTwo(emptyMat, emptyMat, X, 1e-12);
        mAct = X.cols();
        lockCountThisChunk =
          std::min(lockCountThisChunk, static_cast<size_t>(mAct));
        if (mAct == 0) {
          break;
        }
        AX.noalias() = mat * X;
        HRef.noalias() = X.transpose() * AX;
        esRef.compute(HRef);
        if (esRef.info() == Eigen::Success) {
          XTemp.noalias() = X * esRef.eigenvectors();
          AXTemp.noalias() = AX * esRef.eigenvectors();
          X.swap(XTemp);
          AX.swap(AXTemp);
          Lambda = esRef.eigenvalues();
        } else {
          Lambda = (X.array() * AX.array()).colwise().sum().transpose();
        }
        P.resize(n, 0);
        AP.resize(n, 0);
      }
    }

    if (mAct == 0 || lockCountThisChunk == 0) {
      break;
    }

    // the recurrence for AX drifts, hence recompute it and allow some slack
    const Eigen::MatrixXd residual =
      mat * X.leftCols(static_cast<Eigen::Index>(lockCountThisChunk)) -
      X.leftCols(static_cast<Eigen::Index>(lockCountThisChunk)) *
        Lambda.head(static_cast<Eigen::Index>(lockCountThisChunk)).asDiagonal();
    for (size_t j = 0; j < lockCountThisChunk; ++j) {
      const double limit =
        10.0 * convTol *
        std::max(std::abs(Lambda[static_cast<Eigen::Index>(j)]), resScale);
      RUNTIME_EXP_IFN(residual.col(static_cast<Eigen::Index>(j)).norm() <=
                        limit,
                      "AMG_LOBPCG did not converge; use a different solver.");
    }

    const Eigen::Index lockIdx = static_cast<Eigen::Index>(lockedCount);
    const Eigen::Index lockNum = static_cast<Eigen::Index>(lockCountThisChunk);
    lockedVals.segment(lockIdx, lockNum) = Lambda.head(lockNum);
    lockedVecs.middleCols(lockIdx, lockNum) = X.leftCols(lockNum);
    lockedCount += lockCountThisChunk;

    const Eigen::Index carryCount =
      mAct - static_cast<Eigen::Index>(lockCountThisChunk);
    if (carryCount > 0) {
      carryVecs = X.rightCols(carryCount);
    } else {
      carryVecs.resize(n, 0);
    }
  }

  RUNTIME_EXP_IFN(lockedCount == kTarget,
                  "AMG_LOBPCG could not compute all requested modes.");

  // Combine analytical zero modes and locked positive modes
  const Eigen::Index totalModes = static_cast<Eigen::Index>(numModes);
  Eigen::VectorXd rawEvals(totalModes);
  Eigen::MatrixXd rawEvecs;
  if (includeEigenvectors) {
    rawEvecs = Eigen::MatrixXd::Zero(n, totalModes);
  }

  rawEvals.head(static_cast<Eigen::Index>(numNullModes)).setZero();
  rawEvals.tail(lockedVals.size()) = lockedVals;
  if (includeEigenvectors) {
    writeNullModes(numNullModes, rawEvecs);
    rawEvecs.rightCols(lockedVecs.cols()) = lockedVecs;
  }

  sortEigenpairs(rawEvals, rawEvecs, includeEigenvectors, outEvals, outEvecs);
}

void
NormalModeAnalyzer::computeLowestEigenpairs(
  const Eigen::SparseMatrix<double>& mat,
  const size_t nrOfEigenvalues,
  const NormalModeSolver solver,
  const bool includeEigenvectors,
  Eigen::VectorXd& outEvals,
  Eigen::MatrixXd& outEvecs)
{
  INVALIDARG_EXP_IFN(nrOfEigenvalues > 0,
                     "nrOfEigenvalues must be greater than 0");
  const size_t n = static_cast<size_t>(mat.rows());
  INVALIDARG_EXP_IFN(nrOfEigenvalues < n,
                     "nrOfEigenvalues must be less than matrix size");

  constexpr size_t kMaxDenseSize = 5000;
  const auto computeLowestDense = [&]() {
    const Eigen::Index numRequested =
      static_cast<Eigen::Index>(nrOfEigenvalues);
    computeAllEigenvaluesDense(
      mat, includeEigenvectors, false, outEvals, outEvecs);
    outEvals.conservativeResize(numRequested);
    if (includeEigenvectors) {
      outEvecs.conservativeResize(Eigen::NoChange, numRequested);
    }
  };

  if (solver == NormalModeSolver::AMG_LOBPCG) {
    solveLowModesAMGLOBPCG(
      mat, nrOfEigenvalues, includeEigenvectors, outEvals, outEvecs);
    return;
  }
  if (n <= kMaxDenseSize && (n <= 256 || nrOfEigenvalues >= n / 4)) {
    computeLowestDense();
    return;
  }
  const bool possiblyIndefinite = computeMatrixBounds(mat).mayBeIndefinite();

  bool triedAmg = false;
  if (!possiblyIndefinite && n > kMaxDenseSize && nrOfEigenvalues <= 256 &&
      nrOfEigenvalues < n / 4) {
    triedAmg = true;
    try {
      solveLowModesAMGLOBPCG(
        mat, nrOfEigenvalues, includeEigenvectors, outEvals, outEvecs);
      return;
    } catch (const std::runtime_error&) {
      // AUTO falls back to shift-invert
    }
  }

  if (computeLowestByShiftInvert(
        mat, nrOfEigenvalues, includeEigenvectors, outEvals, outEvecs)) {
    return;
  }
  if (n <= kMaxDenseSize) {
    computeLowestDense();
  } else if (!triedAmg && !possiblyIndefinite) {
    solveLowModesAMGLOBPCG(
      mat, nrOfEigenvalues, includeEigenvectors, outEvals, outEvecs);
  } else {
    throw std::runtime_error(
      "Failed to compute the lowest eigenpairs for large sparse matrix.");
  }
}

void
NormalModeAnalyzer::computeAllEigenvaluesDense(
  const Eigen::SparseMatrix<double>& mat,
  const bool includeEigenvectors,
  const bool forceEigenSolver,
  Eigen::VectorXd& outEvals,
  Eigen::MatrixXd& outEvecs)
{
  const Eigen::Index nRows = mat.rows();
  if (nRows == 0) {
    outEvals = Eigen::VectorXd::Zero(0);
    outEvecs = Eigen::MatrixXd::Zero(0, 0);
    return;
  }

  Eigen::MatrixXd matDense = Eigen::MatrixXd(mat);

#ifndef EIGEN_USE_LAPACKE
  (void)forceEigenSolver;
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(
    matDense,
    includeEigenvectors ? Eigen::DecompositionOptions::ComputeEigenvectors
                        : Eigen::DecompositionOptions::EigenvaluesOnly);
  outEvals = solver.eigenvalues();
  if (includeEigenvectors) {
    outEvecs = solver.eigenvectors();
  }
#else
  if (forceEigenSolver) {
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(
      matDense,
      includeEigenvectors ? Eigen::DecompositionOptions::ComputeEigenvectors
                          : Eigen::DecompositionOptions::EigenvaluesOnly);
    outEvals = solver.eigenvalues();
    if (includeEigenvectors) {
      outEvecs = solver.eigenvectors();
    }
    return;
  }

  Eigen::VectorXd eigenvaluesMemory = Eigen::VectorXd::Zero(nRows);
  const lapack_int size = static_cast<lapack_int>(nRows);

  if (includeEigenvectors) {
    const int info = LAPACKE_dsyevd(
      Eigen::MatrixXd::IsRowMajor ? LAPACK_ROW_MAJOR : LAPACK_COL_MAJOR,
      'V',
      'U',
      size,
      matDense.data(),
      size,
      eigenvaluesMemory.data());
    RUNTIME_EXP_IFN(info == 0,
                    "Error in LAPACKE_dsyevd. Exit code " +
                      std::to_string(info) + ".");
    outEvals = std::move(eigenvaluesMemory);
    outEvecs.swap(matDense);
  } else {
    Eigen::MatrixXd dummyZ = Eigen::MatrixXd::Zero(nRows, 1);
    const lapack_int ldz = 1;
    const lapack_int il = 0;
    const lapack_int iu = 0;
    const double abstol = 0.0;
    lapack_int M = 0;
    Eigen::Vector<lapack_int, Eigen::Dynamic> support =
      Eigen::Vector<lapack_int, Eigen::Dynamic>::Zero(nRows * 2);

    const int info = LAPACKE_dsyevr(
      Eigen::MatrixXd::IsRowMajor ? LAPACK_ROW_MAJOR : LAPACK_COL_MAJOR,
      'N',
      'A',
      'U',
      size,
      matDense.data(),
      size,
      0,
      0,
      il,
      iu,
      abstol,
      &M,
      eigenvaluesMemory.data(),
      dummyZ.data(),
      ldz,
      support.data());
    RUNTIME_EXP_IFN(info == 0,
                    "Error in LAPACKE_dsyevr. Exit code " +
                      std::to_string(info) + ".");
    outEvals = std::move(eigenvaluesMemory);
  }
#endif
}

void
NormalModeAnalyzer::computeAllEigenvaluesSparseSlicing(
  const Eigen::SparseMatrix<double>& mat,
  const bool includeEigenvectors,
  Eigen::VectorXd& outEvals,
  Eigen::MatrixXd& outEvecs)
{
  const Eigen::Index n = mat.rows();
  if (n == 0) {
    outEvals = Eigen::VectorXd::Zero(0);
    outEvecs = Eigen::MatrixXd::Zero(0, 0);
    return;
  }
  if (n == 1) {
    outEvals = Eigen::VectorXd::Constant(1, mat.coeff(0, 0));
    if (includeEigenvectors) {
      outEvecs = Eigen::MatrixXd::Identity(1, 1);
    }
    return;
  }

  if (n <= 30 || includeEigenvectors) {
    computeAllEigenvaluesDense(
      mat, includeEigenvectors, false, outEvals, outEvecs);
    return;
  }

  // Gershgorin interval and matrix scale
  const MatrixBounds bounds = computeMatrixBounds(mat);
  const double scale = bounds.scale;
  const double zeroTol = bounds.getZeroTolerance();
  const double aLower = std::min(0.0, bounds.lower) - 1e-7 * scale;
  const double bUpper = std::max(0.0, bounds.upper) + 0.02 * scale;

  EigenvalueCounter counter(mat, scale);
  // the zero modes are known exactly, and are the lowest ones only when the
  // matrix has no negative eigenvalues
  const size_t numZeroModes = computeNullSpace(mat).numZeroModes;
  // if unknown, assume that there are negative eigenvalues
  const size_t numNegative = tryCountNegative(bounds, counter).value_or(1);
  const auto isResolved = [zeroTol](const double a, const double b) -> bool {
    const double mid = std::abs(a + b) / 2.0;
    return (b - a) < std::max(zeroTol, 1e-10 * mid);
  };

  struct Slice
  {
    double a;
    double b;
    size_t countA;
    size_t countB;
  };

  const size_t totalCount = static_cast<size_t>(n);
  std::vector<Slice> stack;
  stack.push_back({ aLower, bUpper, 0, totalCount });

  std::vector<double> eigenvaluesList;
  eigenvaluesList.reserve(totalCount);

  const size_t targetSliceSize =
    std::min(static_cast<size_t>(50), static_cast<size_t>(n));

  while (!stack.empty()) {
    const Slice slice = stack.back();
    stack.pop_back();

    const size_t k = slice.countB - slice.countA;
    if (k == 0) {
      continue;
    }

    if (numNegative == 0 && slice.countA == 0 && k == numZeroModes) {
      eigenvaluesList.insert(eigenvaluesList.end(), k, 0.0);
      continue;
    }

    if (isResolved(slice.a, slice.b)) {
      const double mid = (slice.a + slice.b) / 2.0;
      for (size_t i = 0; i < k; ++i) {
        eigenvaluesList.push_back(mid);
      }
      continue;
    }

    // Lanczos does not resolve the multiplicity of a degenerate eigenvalue
    if (k > 3 && k <= targetSliceSize && (slice.b - slice.a) > 1e-6 * scale) {
      const double sigma = (slice.a + slice.b) / 2.0;
      const size_t ncv = std::min(2 * k + 2, static_cast<size_t>(n));

      Eigen::VectorXd evals;
      Eigen::MatrixXd dummyEvecs;
      if (shiftInvert(mat, k, ncv, sigma, false, evals, dummyEvecs)) {
        std::vector<double> inSlice;
        for (Eigen::Index i = 0; i < evals.size(); ++i) {
          if (evals[i] >= slice.a && evals[i] < slice.b) {
            inSlice.push_back(evals[i]);
          }
        }
        if (inSlice.size() == k) {
          eigenvaluesList.insert(
            eigenvaluesList.end(), inSlice.begin(), inSlice.end());
          continue;
        }
      }
    }

    const double mid = (slice.a + slice.b) / 2.0;
    // round-off must not make the counts of nested intervals inconsistent
    const size_t countMid =
      std::clamp(counter.countBelow(mid), slice.countA, slice.countB);
    stack.push_back({ mid, slice.b, countMid, slice.countB });
    stack.push_back({ slice.a, mid, slice.countA, countMid });
  }

  std::ranges::sort(eigenvaluesList);
  outEvals = Eigen::Map<Eigen::VectorXd>(
    eigenvaluesList.data(), static_cast<Eigen::Index>(eigenvaluesList.size()));
  if (numNegative == 0) {
    // in case they were not separated from the slowest other modes
    outEvals.head(static_cast<Eigen::Index>(numZeroModes)).setZero();
  } else {
    outEvals = (outEvals.array().abs() <= zeroTol).select(0.0, outEvals);
  }
}

void
NormalModeAnalyzer::computeAllEigenvaluesCUDA(
  const Eigen::SparseMatrix<double>& mat,
  const bool includeEigenvectors,
  Eigen::VectorXd& outEvals,
  Eigen::MatrixXd& outEvecs)
{
  const Eigen::Index nRows = mat.rows();
  if (nRows == 0) {
    outEvals = Eigen::VectorXd::Zero(0);
    if (includeEigenvectors) {
      outEvecs = Eigen::MatrixXd::Zero(0, 0);
    }
    return;
  }

#ifdef USE_CUDA
  Eigen::MatrixXd matDense = Eigen::MatrixXd(mat);

  cusolverDnHandle_t cusolverH = nullptr;
  double* d_A = nullptr;
  double* d_W = nullptr;
  int* d_info = nullptr;
  double* d_work = nullptr;

  struct CudaCleanup
  {
    cusolverDnHandle_t& h;
    double*& A;
    double*& W;
    int*& info;
    double*& work;
    ~CudaCleanup()
    {
      if (work)
        cudaFree(work);
      if (info)
        cudaFree(info);
      if (W)
        cudaFree(W);
      if (A)
        cudaFree(A);
      if (h)
        cusolverDnDestroy(h);
    }
  } cleanup{ cusolverH, d_A, d_W, d_info, d_work };

  cusolverStatus_t cusolverStatus = cusolverDnCreate(&cusolverH);
  RUNTIME_EXP_IFN(cusolverStatus == CUSOLVER_STATUS_SUCCESS,
                  "cuSOLVER initialization failed");

  cudaError_t cudaStat =
    cudaMalloc((void**)&d_A, sizeof(double) * nRows * nRows);
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess, "cudaMalloc failed for d_A");
  cudaStat = cudaMalloc((void**)&d_W, sizeof(double) * nRows);
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess, "cudaMalloc failed for d_W");
  cudaStat = cudaMalloc((void**)&d_info, sizeof(int));
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess, "cudaMalloc failed for d_info");

  cudaStat = cudaMemcpy(d_A,
                        matDense.data(),
                        sizeof(double) * nRows * nRows,
                        cudaMemcpyHostToDevice);
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess, "cudaMemcpy failed to device");

  const cusolverEigMode_t jobz =
    includeEigenvectors ? CUSOLVER_EIG_MODE_VECTOR : CUSOLVER_EIG_MODE_NOVECTOR;
  int lwork = 0;
  cusolverStatus = cusolverDnDsyevd_bufferSize(
    cusolverH, jobz, CUBLAS_FILL_MODE_LOWER, nRows, d_A, nRows, d_W, &lwork);
  RUNTIME_EXP_IFN(cusolverStatus == CUSOLVER_STATUS_SUCCESS,
                  "cuSOLVER buffer size calculation failed");

  cudaStat = cudaMalloc((void**)&d_work, sizeof(double) * lwork);
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess, "cudaMalloc failed for d_work");

  cusolverStatus = cusolverDnDsyevd(cusolverH,
                                    jobz,
                                    CUBLAS_FILL_MODE_LOWER,
                                    nRows,
                                    d_A,
                                    nRows,
                                    d_W,
                                    d_work,
                                    lwork,
                                    d_info);
  RUNTIME_EXP_IFN(cusolverStatus == CUSOLVER_STATUS_SUCCESS,
                  "cuSOLVER dsyevd failed");

  cudaStat = cudaDeviceSynchronize();
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess, "cudaDeviceSynchronize failed");

  outEvals = Eigen::VectorXd::Zero(nRows);
  cudaStat = cudaMemcpy(
    outEvals.data(), d_W, sizeof(double) * nRows, cudaMemcpyDeviceToHost);
  RUNTIME_EXP_IFN(cudaStat == cudaSuccess,
                  "cudaMemcpy failed to host (eigenvalues)");

  if (includeEigenvectors) {
    outEvecs = Eigen::MatrixXd::Zero(nRows, nRows);
    cudaStat = cudaMemcpy(outEvecs.data(),
                          d_A,
                          sizeof(double) * nRows * nRows,
                          cudaMemcpyDeviceToHost);
    RUNTIME_EXP_IFN(cudaStat == cudaSuccess,
                    "cudaMemcpy failed to host (eigenvectors)");
  }

  int info = 0;
  cudaStat = cudaMemcpy(&info, d_info, sizeof(int), cudaMemcpyDeviceToHost);
  RUNTIME_EXP_IFN(
    info == 0, "cuSOLVER dsyevd info return non-zero: " + std::to_string(info));
#else
  computeAllEigenvaluesDense(
    mat, includeEigenvectors, false, outEvals, outEvecs);
#endif
}

void
NormalModeAnalyzer::solveMatrix(const Eigen::SparseMatrix<double>& mat,
                                const NormalModeSolver solver,
                                const bool includeEigenvectors,
                                Eigen::VectorXd& outEvals,
                                Eigen::MatrixXd& outEvecs)
{
  const Eigen::Index n = mat.rows();
  if (n == 0) {
    outEvals = Eigen::VectorXd::Zero(0);
    if (includeEigenvectors) {
      outEvecs = Eigen::MatrixXd::Zero(0, 0);
    }
    return;
  }
  // The time of the dense solver only depends on the size, that of the sparse
  // slicing also on the degeneracy of the eigenvalues. For 6100 nodes on an M3
  // Pro, dense takes 11 s with one thread and 5.5 s with all. Slicing takes 19
  // s for a network of strands of equal length, but only 3 s with
  // entanglements.
  constexpr size_t kAutoDenseFullSpectrumThreshold = 5000;
  if (solver == NormalModeSolver::CUDA) {
    computeAllEigenvaluesCUDA(mat, includeEigenvectors, outEvals, outEvecs);
  } else if (solver == NormalModeSolver::AMG_LOBPCG) {
    INVALIDARG_EXP_IFN(n <= 256,
                       "AMG_LOBPCG computes full spectra up to 256 nodes only; "
                       "pass num_modes or use another solver.");
    solveLowModesAMGLOBPCG(
      mat, static_cast<size_t>(n), includeEigenvectors, outEvals, outEvecs);
  } else if (solver == NormalModeSolver::SPARSE_SLICING ||
             (solver == NormalModeSolver::AUTO && !includeEigenvectors &&
              static_cast<size_t>(n) > kAutoDenseFullSpectrumThreshold)) {
    computeAllEigenvaluesSparseSlicing(
      mat, includeEigenvectors, outEvals, outEvecs);
  } else {
    computeAllEigenvaluesDense(mat,
                               includeEigenvectors,
                               (solver == NormalModeSolver::DENSE_EIGEN),
                               outEvals,
                               outEvecs);
  }
}

NormalModeSpectrum
NormalModeAnalyzer::solveExact(const NormalModeSolver solver,
                               const bool computeEigenvectors,
                               const bool decomposeComponents,
                               const std::optional<size_t> numModes) const
{
  RUNTIME_EXP_IFN(this->assembledConnectivityMatrix_.rows() ==
                    this->assembledConnectivityMatrix_.cols(),
                  "Expected square matrix");

  const Eigen::Index nRows = this->assembledConnectivityMatrix_.rows();
  const double zeroTol =
    computeMatrixBounds(this->assembledConnectivityMatrix_).getZeroTolerance();
#ifndef USE_CUDA
  INVALIDARG_EXP_IFN(solver != NormalModeSolver::CUDA,
                     "NormalModeSolver::CUDA requires a build with USE_CUDA.");
#endif
  if (numModes.has_value()) {
    INVALIDARG_EXP_IFN(*numModes > 0, "numModes must be greater than 0");
    INVALIDARG_EXP_IFN(*numModes <= static_cast<size_t>(nRows),
                       "numModes must not exceed matrix size");
    if (*numModes < static_cast<size_t>(nRows)) {
      INVALIDARG_EXP_IFN(solver == NormalModeSolver::AUTO ||
                           solver == NormalModeSolver::AMG_LOBPCG,
                         "Only AUTO and AMG_LOBPCG can compute a partial "
                         "spectrum (num_modes < size).");
      Eigen::VectorXd evals;
      Eigen::MatrixXd evecs;
      computeLowestEigenpairs(this->assembledConnectivityMatrix_,
                              *numModes,
                              solver,
                              computeEigenvectors,
                              evals,
                              evecs);
      return NormalModeSpectrum(
        std::move(evals),
        std::nullopt,
        computeEigenvectors ? std::optional<Eigen::MatrixXd>(std::move(evecs))
                            : std::nullopt,
        false,
        zeroTol);
    }
  }

  if (nRows == 0) {
    return NormalModeSpectrum(
      Eigen::VectorXd::Zero(0),
      std::nullopt,
      computeEigenvectors
        ? std::optional<Eigen::MatrixXd>(Eigen::MatrixXd::Zero(0, 0))
        : std::nullopt,
      true,
      zeroTol);
  }

  if (!decomposeComponents) {
    Eigen::VectorXd evals;
    Eigen::MatrixXd evecs;
    solveMatrix(this->assembledConnectivityMatrix_,
                solver,
                computeEigenvectors,
                evals,
                evecs);
    return NormalModeSpectrum(
      std::move(evals),
      std::nullopt,
      computeEigenvectors ? std::optional<Eigen::MatrixXd>(std::move(evecs))
                          : std::nullopt,
      true,
      zeroTol);
  }

  // --- Component-by-Component Decomposition ---
  std::vector<std::vector<size_t>> componentNodes;
  pylimer_tools::utils::computeConnectedComponents(
    this->assembledConnectivityMatrix_, componentNodes);

  std::vector<double> allEigenvalues;
  allEigenvalues.reserve(static_cast<size_t>(nRows));
  Eigen::MatrixXd finalEvecs;
  if (computeEigenvectors) {
    finalEvecs = Eigen::MatrixXd::Zero(nRows, nRows);
  }
  Eigen::Index colOffset = 0;
  std::vector<Eigen::Index> localIdxBuffer(static_cast<size_t>(nRows), -1);

  for (const std::vector<size_t>& comp : componentNodes) {
    const size_t M = comp.size();
    if (M == 1) {
      if (computeEigenvectors) {
        finalEvecs(static_cast<Eigen::Index>(comp[0]), colOffset) = 1.0;
        colOffset++;
      }
      allEigenvalues.push_back(this->assembledConnectivityMatrix_.coeff(
        static_cast<Eigen::Index>(comp[0]),
        static_cast<Eigen::Index>(comp[0])));
      continue;
    }

    std::vector<size_t> localDeg;
    size_t numInternalEdges = 0;
    bool allUnitWeights = true;
    const Eigen::SparseMatrix<double> subMat = extractComponentSubmatrix(
      comp,
      localIdxBuffer,
      computeEigenvectors ? nullptr : &localDeg,
      computeEigenvectors ? nullptr : &numInternalEdges,
      computeEigenvectors ? nullptr : &allUnitWeights);

    if (!computeEigenvectors) {
      const std::optional<Eigen::ArrayXd> analytical =
        tryAnalyticalChainOrRingEigenvalues(
          M, localDeg, numInternalEdges, allUnitWeights);
      if (analytical.has_value()) {
        allEigenvalues.insert(
          allEigenvalues.end(), analytical->begin(), analytical->end());
        continue;
      }
    }

    Eigen::VectorXd subEvals;
    Eigen::MatrixXd subEvecs;
    solveMatrix(subMat, solver, computeEigenvectors, subEvals, subEvecs);

    allEigenvalues.insert(
      allEigenvalues.end(), subEvals.begin(), subEvals.end());
    if (computeEigenvectors) {
      finalEvecs(asIndices(comp), Eigen::seqN(colOffset, subEvals.size())) =
        subEvecs;
      colOffset += subEvals.size();
    }
  }

  if (computeEigenvectors) {
    std::vector<Eigen::Index> order(static_cast<size_t>(nRows));
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(),
              order.end(),
              [&allEigenvalues](const Eigen::Index a, const Eigen::Index b) {
                return allEigenvalues[static_cast<size_t>(a)] <
                       allEigenvalues[static_cast<size_t>(b)];
              });
    Eigen::VectorXd finalEvals =
      Eigen::Map<const Eigen::VectorXd>(allEigenvalues.data(), nRows)(order);

    // In-place column permutation: new column i <- old column order[i]
    std::vector<bool> visited(static_cast<size_t>(nRows), false);
    Eigen::VectorXd tmpCol(nRows);
    for (Eigen::Index i = 0; i < nRows; ++i) {
      if (visited[static_cast<size_t>(i)] ||
          order[static_cast<size_t>(i)] == i) {
        visited[static_cast<size_t>(i)] = true;
        continue;
      }
      Eigen::Index cur = i;
      tmpCol = finalEvecs.col(cur);
      while (true) {
        visited[static_cast<size_t>(cur)] = true;
        const Eigen::Index nxt = order[static_cast<size_t>(cur)];
        if (nxt == i) {
          finalEvecs.col(cur) = tmpCol;
          break;
        }
        finalEvecs.col(cur) = finalEvecs.col(nxt);
        cur = nxt;
      }
    }
    return NormalModeSpectrum(std::move(finalEvals),
                              std::nullopt,
                              std::move(finalEvecs),
                              true,
                              zeroTol);
  }

  std::sort(allEigenvalues.begin(), allEigenvalues.end());
  Eigen::VectorXd finalEvals = Eigen::Map<Eigen::VectorXd>(
    allEigenvalues.data(), static_cast<Eigen::Index>(allEigenvalues.size()));
  return NormalModeSpectrum(
    std::move(finalEvals), std::nullopt, std::nullopt, true, zeroTol);
}

// ============================================================================
// MARK: KPM & Approximate Spectral Methods
// ============================================================================

std::pair<double, double>
NormalModeAnalyzer::getSpectralScalingParameters() const
{
  const Eigen::Index n = this->assembledConnectivityMatrix_.rows();
  const Eigen::VectorXd diagonal =
    this->assembledConnectivityMatrix_.diagonal();
  const Eigen::VectorXd radius =
    offDiagonalRowSums(this->assembledConnectivityMatrix_);

  // Guaranteed bounds. Lower: Gershgorin (0 for Laplacians). Upper: the smaller
  // of Gershgorin and the Anderson-Morley edge bound max_{uv} (r_u + r_v), with
  // r the off-diagonal row sums, shifted by the largest excess |a_ii| - r_i.
  double lower = 0.0;
  double gershgorin = 0.0;
  double excess = 0.0;
  double edgeBound = 0.0;
  for (Eigen::Index col = 0; col < n; ++col) {
    lower = std::min(lower, diagonal[col] - radius[col]);
    gershgorin = std::max(gershgorin, std::abs(diagonal[col]) + radius[col]);
    excess = std::max(excess, std::abs(diagonal[col]) - radius[col]);
    for (Eigen::SparseMatrix<double>::InnerIterator it(
           this->assembledConnectivityMatrix_, col);
         it;
         ++it) {
      if (it.row() != col && it.value() != 0.0) {
        edgeBound = std::max(edgeBound, radius[col] + radius[it.row()]);
      }
    }
  }
  const double upper = std::min(gershgorin, excess + edgeBound);
  if (upper - lower <= 0.0) {
    return { 0.0, 1.0 };
  }
  return { 0.5 * (upper + lower),
           (upper - lower) / (2.0 * (1.0 - kSpectralMargin)) };
}

Eigen::VectorXd
computeJacksonKernel(const size_t numMoments)
{
  const Eigen::Index numMomentsIdx = static_cast<Eigen::Index>(numMoments);
  const double mD = static_cast<double>(numMoments);
  const double denom = std::tan(std::numbers::pi / (mD + 1.0));
  const Eigen::ArrayXd m =
    Eigen::ArrayXd::LinSpaced(numMomentsIdx, 0.0, mD - 1.0);
  const Eigen::ArrayXd angle = std::numbers::pi * m / (mD + 1.0);
  return ((mD - m + 1.0) * angle.cos() + angle.sin() / denom) / (mD + 1.0);
}

Eigen::VectorXd
NormalModeAnalyzer::computeChebyshevMoments(const KPMConfig& config,
                                            const NullSpace* deflate) const
{
  INVALIDARG_EXP_IFN(config.numMoments > 0,
                     "numMoments must be greater than 0");
  INVALIDARG_EXP_IFN(config.numRandomVectors > 0,
                     "numRandomVectors must be greater than 0");
  INVALIDARG_EXP_IFN(config.batchSize > 0, "batchSize must be greater than 0");

  const Eigen::Index n = this->assembledConnectivityMatrix_.rows();
  const size_t numMoments = config.numMoments;
  const bool metal = useMetalBackend(config.backend, n);
  if (n == 0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numMoments));
  }

  const std::pair<double, double> scaling =
    this->getSpectralScalingParameters();
  const double c = scaling.first;
  const double w = scaling.second;
  const RademacherVectors randomVectors(
    config.seed, config.numRandomVectors, n);
  const StartVectorGenerator makeStartVector =
    [&randomVectors, deflate, n](const size_t r, Eigen::VectorXd& out) {
      randomVectors.fill(r, 1.0 / std::sqrt(static_cast<double>(n)), out);
      if (deflate != nullptr) {
        deflate->project(out);
      }
    };

  Eigen::VectorXd moments;
  if (metal) {
#ifdef USE_METAL
    moments =
      computeChebyshevMomentsKPMMetal(this->assembledConnectivityMatrix_,
                                      numMoments,
                                      config.numRandomVectors,
                                      makeStartVector,
                                      c,
                                      w,
                                      config.batchSize);
#endif
  } else {
    Eigen::MatrixXd perVecMoments =
      Eigen::MatrixXd::Zero(static_cast<Eigen::Index>(numMoments),
                            static_cast<Eigen::Index>(config.numRandomVectors));

    pylimer_tools::utils::ParallelExceptionGuard guard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic)
#endif
    for (size_t r = 0; r < config.numRandomVectors; ++r) {
      guard.run([&]() {
        const Eigen::Index rIdx = static_cast<Eigen::Index>(r);
        Eigen::VectorXd uPrev(n);
        makeStartVector(r, uPrev);
        const double mu0 = uPrev.squaredNorm();
        perVecMoments(0, rIdx) = mu0;
        if (numMoments == 1) {
          return;
        }

        Eigen::VectorXd y = this->assembledConnectivityMatrix_ * uPrev;
        Eigen::VectorXd uCurr = (y - c * uPrev) / w;
        const double mu1 = uPrev.dot(uCurr);
        perVecMoments(1, rIdx) = mu1;
        Eigen::VectorXd uNext(n);

        // Chebyshev product identity:
        // mu_{2k}   = 2 <u_k, u_k>     - mu_0
        // mu_{2k+1} = 2 <u_k, u_{k+1}> - mu_1
        for (size_t k = 1; 2 * k < numMoments; ++k) {
          perVecMoments(static_cast<Eigen::Index>(2 * k), rIdx) =
            2.0 * uCurr.squaredNorm() - mu0;
          if (2 * k + 1 < numMoments) {
            y.noalias() = this->assembledConnectivityMatrix_ * uCurr;
            uNext = (2.0 / w) * (y - c * uCurr) - uPrev;
            perVecMoments(static_cast<Eigen::Index>(2 * k + 1), rIdx) =
              2.0 * uCurr.dot(uNext) - mu1;
            uPrev.swap(uCurr);
            uCurr.swap(uNext);
          }
        }
      });
    }
    guard.rethrowIfException();
    moments = perVecMoments.rowwise().mean();
  }

  RUNTIME_EXP_IFN(moments.allFinite(), "Chebyshev moments are not finite.");
  return moments;
}

Eigen::VectorXd
NormalModeAnalyzer::chebyshevMoments(const KPMConfig& config) const
{
  Eigen::VectorXd moments = this->computeChebyshevMoments(config, nullptr);
  moments.array() *= computeJacksonKernel(config.numMoments).array();
  return moments;
}

Eigen::ArrayXd
NormalModeAnalyzer::densityOfStates(
  const Eigen::Ref<const Eigen::ArrayXd>& lambdaGrid,
  const KPMConfig& config) const
{
  const Eigen::Index n = this->assembledConnectivityMatrix_.rows();
  if (n == 0) {
    return Eigen::ArrayXd::Zero(lambdaGrid.size());
  }

  const std::pair<double, double> scaling = getSpectralScalingParameters();
  const double c = scaling.first;
  const double w = scaling.second;
  const Eigen::VectorXd mu = chebyshevMoments(config);

  // outside of (-1, 1), there are no eigenvalues
  Eigen::ArrayXd x = (lambdaGrid - c) / w;
  const Eigen::Array<bool, Eigen::Dynamic, 1> isOutside = x.abs() >= 1.0;
  x = isOutside.select(0.0, x);

  // Clenshaw recurrence for mu_0 + 2 sum_{m > 0} mu_m T_m(x)
  Eigen::ArrayXd next = Eigen::ArrayXd::Zero(x.size());
  Eigen::ArrayXd afterNext = Eigen::ArrayXd::Zero(x.size());
  for (Eigen::Index m = mu.size() - 1; m > 0; --m) {
    afterNext = 2.0 * (mu[m] + x * next) - afterNext;
    next.swap(afterNext);
  }
  const Eigen::ArrayXd sum = mu[0] + x * next - afterNext;
  const Eigen::ArrayXd dos = static_cast<double>(n) * sum.max(0.0) /
                             (w * std::numbers::pi * (1.0 - x.square()).sqrt());
  return isOutside.select(0.0, dos);
}

Eigen::SparseMatrix<double>
NormalModeAnalyzer::extractComponentSubmatrix(
  const std::vector<size_t>& compNodes,
  std::vector<Eigen::Index>& localIdxBuffer,
  std::vector<size_t>* outLocalDeg,
  size_t* outNumInternalEdges,
  bool* outAllUnitWeights) const
{
  const size_t M = compNodes.size();
  for (size_t i = 0; i < M; ++i) {
    localIdxBuffer[compNodes[i]] = static_cast<Eigen::Index>(i);
  }

  if (outLocalDeg != nullptr) {
    outLocalDeg->assign(M, 0);
  }
  if (outNumInternalEdges != nullptr) {
    *outNumInternalEdges = 0;
  }
  if (outAllUnitWeights != nullptr) {
    *outAllUnitWeights = true;
  }

  const Eigen::Index mIdx = static_cast<Eigen::Index>(M);
  Eigen::SparseMatrix<double> subMat(mIdx, mIdx);
  Eigen::Index totalNnz = 0;
  for (const size_t u : compNodes) {
    totalNnz +=
      this->assembledConnectivityMatrix_.col(static_cast<Eigen::Index>(u))
        .nonZeros();
  }
  subMat.resizeNonZeros(totalNnz);

  int* const outerPtr = subMat.outerIndexPtr();
  int* const innerPtr = subMat.innerIndexPtr();
  double* const valPtr = subMat.valuePtr();
  Eigen::Index nnzIdx = 0;

  const bool checkDiag =
    (outAllUnitWeights != nullptr && outLocalDeg != nullptr);
  std::vector<double> diagVals;
  if (checkDiag) {
    diagVals.assign(M, 0.0);
  }
  std::vector<std::pair<int, double>> colSortScratch;

  for (size_t i = 0; i < M; ++i) {
    const size_t u = compNodes[i];
    outerPtr[i] = static_cast<int>(nnzIdx);
    const Eigen::Index colStart = nnzIdx;
    int prevRow = -1;
    bool needsSort = false;
    for (Eigen::SparseMatrix<double>::InnerIterator it(
           this->assembledConnectivityMatrix_, static_cast<Eigen::Index>(u));
         it;
         ++it) {
      const size_t v = static_cast<size_t>(it.row());
      const Eigen::Index lv = localIdxBuffer[v];
      const int lvInt = static_cast<int>(lv);
      if (lvInt < prevRow) {
        needsSort = true;
      }
      prevRow = lvInt;
      innerPtr[nnzIdx] = lvInt;
      valPtr[nnzIdx] = it.value();
      ++nnzIdx;
      if (v == u) {
        if (checkDiag) {
          diagVals[i] = it.value();
        }
      } else if (v > u) {
        if (outNumInternalEdges != nullptr) {
          (*outNumInternalEdges)++;
        }
        if (outLocalDeg != nullptr) {
          (*outLocalDeg)[i]++;
          (*outLocalDeg)[static_cast<size_t>(lv)]++;
        }
        if (outAllUnitWeights != nullptr &&
            std::abs(it.value() - (-1.0)) > 1e-9) {
          *outAllUnitWeights = false;
        }
      }
    }
    if (needsSort) {
      const Eigen::Index colCount = nnzIdx - colStart;
      colSortScratch.clear();
      colSortScratch.reserve(static_cast<size_t>(colCount));
      for (Eigen::Index k = colStart; k < nnzIdx; ++k) {
        colSortScratch.emplace_back(innerPtr[k], valPtr[k]);
      }
      std::sort(colSortScratch.begin(), colSortScratch.end());
      for (Eigen::Index k = 0; k < colCount; ++k) {
        innerPtr[colStart + k] = colSortScratch[static_cast<size_t>(k)].first;
        valPtr[colStart + k] = colSortScratch[static_cast<size_t>(k)].second;
      }
    }
  }
  outerPtr[M] = static_cast<int>(nnzIdx);

  // unit weights additionally require no pinning: diagonal equal to the degree
  if (checkDiag) {
    for (size_t i = 0; i < M; ++i) {
      if (std::abs(diagVals[i] - static_cast<double>((*outLocalDeg)[i])) >
          1e-9) {
        *outAllUnitWeights = false;
        break;
      }
    }
  }
  return subMat;
}

void
NormalModeAnalyzer::runDeflatedSLQ(const size_t numSteps,
                                   const size_t numRandomVectors,
                                   const uint64_t seed,
                                   const NullSpace& nullSpace,
                                   const std::vector<char>& isComponentActive,
                                   const std::vector<DeflatedMode>& deflated,
                                   const ComputeBackend backend,
                                   std::vector<double>& lambdaNodes,
                                   std::vector<double>& deltaN) const
{
  const Eigen::Index n = this->assembledConnectivityMatrix_.rows();
  const bool metal = useMetalBackend(backend, n);

  // the number of modes represented by the start vectors
  size_t numModes = 0;
  for (size_t c = 0; c < nullSpace.components.size(); ++c) {
    if (isComponentActive[c] != 0) {
      numModes +=
        nullSpace.components[c].size() - (nullSpace.isFloating[c] != 0 ? 1 : 0);
    }
  }
  numModes -= deflated.size();
  if (numModes == 0 || numSteps == 0 || numRandomVectors == 0) {
    return;
  }
  const double totalWeight = static_cast<double>(numModes);

  const RademacherVectors randomVectors(seed, numRandomVectors, n);
  const StartVectorGenerator makeStartVector = [&](const size_t r,
                                                   Eigen::VectorXd& v) {
    randomVectors.fill(r, 1.0, v);
    for (size_t i = 0; i < static_cast<size_t>(n); ++i) {
      if (isComponentActive[nullSpace.labels[i]] == 0) {
        v[static_cast<Eigen::Index>(i)] = 0.0;
      }
    }
    nullSpace.project(v);
    for (const DeflatedMode& mode : deflated) {
      auto component = v(asIndices(nullSpace.components[mode.component]));
      const double coefficient = mode.vector.dot(component);
      component -= coefficient * mode.vector;
    }
  };

  const double scale = maxAbsColumnSum(this->assembledConnectivityMatrix_);
  if (scale <= 0.0) {
    return;
  }
  double relativeZeroTolerance = 64.0 * std::numeric_limits<double>::epsilon();
  std::vector<LanczosCoefficients> runs;
  if (metal) {
#ifdef USE_METAL
    relativeZeroTolerance = METAL_LANCZOS_ZERO_TOLERANCE;
    runs = runLanczosMetal(this->assembledConnectivityMatrix_,
                           numRandomVectors,
                           makeStartVector,
                           numSteps);
#endif
  } else {
    const size_t maxSteps = std::min(numSteps, static_cast<size_t>(n));
    runs.resize(numRandomVectors);

    pylimer_tools::utils::ParallelExceptionGuard guard;
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(dynamic)
#endif
    for (size_t r = 0; r < numRandomVectors; ++r) {
      guard.run([&]() {
        Eigen::VectorXd q(n);
        makeStartVector(r, q);
        const double normV = q.norm();
        if (normV < 1e-13) {
          return;
        }
        q /= normV;
        Eigen::VectorXd qPrev = Eigen::VectorXd::Zero(n);
        Eigen::VectorXd w(n);
        std::vector<double>& alpha = runs[r].alpha;
        std::vector<double>& beta = runs[r].beta;
        alpha.reserve(maxSteps);
        beta.reserve(maxSteps);

        for (size_t j = 0; j < maxSteps; ++j) {
          w.noalias() = this->assembledConnectivityMatrix_ * q;
          if (j > 0) {
            w -= beta.back() * qPrev;
          }
          const double a = q.dot(w);
          alpha.push_back(a);
          w -= a * q;
          if (j + 1 < maxSteps) {
            const double b = w.norm();
            if (!(b > 1e-13 * scale)) {
              break;
            }
            beta.push_back(b);
            qPrev.swap(q);
            q = w / b;
          }
        }
      });
    }
    guard.rethrowIfException();
  }

  appendRitzQuadrature(std::move(runs),
                       totalWeight,
                       relativeZeroTolerance * scale,
                       lambdaNodes,
                       deltaN);
}

void
NormalModeAnalyzer::computeEffectiveSpectrumHybrid(
  const HybridConfig& config,
  std::vector<double>& lambdaNodes,
  std::vector<double>& deltaN) const
{
  constexpr size_t kMaxDenseComponentSize = 64;
  const Eigen::Index n = this->assembledConnectivityMatrix_.rows();
  if (n == 0) {
    return;
  }

  const NullSpace nullSpace =
    computeNullSpace(this->assembledConnectivityMatrix_);
  std::vector<char> isComponentActive(nullSpace.components.size(), 0);

  // max-heap, keeping the globally lowest modes of the large components
  const auto isLower = [](const DeflatedMode& a, const DeflatedMode& b) {
    return a.eigenvalue < b.eigenvalue;
  };
  std::vector<DeflatedMode> deflated;
  std::vector<Eigen::Index> localIdxBuffer(static_cast<size_t>(n), -1);

  for (size_t c = 0; c < nullSpace.components.size(); ++c) {
    const std::vector<size_t>& nodes = nullSpace.components[c];
    const size_t compSize = nodes.size();
    const bool isFloating = nullSpace.isFloating[c] != 0;
    const bool isSmall = compSize <= kMaxDenseComponentSize;
    isComponentActive[c] = isSmall ? 0 : 1;

    // the constant zero mode of a floating component is not a relaxation mode
    const auto isConstantMode =
      [isFloating](const Eigen::Ref<const Eigen::VectorXd>& v) {
        return isFloating && (v.array() - v.mean()).matrix().norm() < 0.5;
      };

    if (isSmall) {
      const Eigen::SparseMatrix<double> subMat =
        this->extractComponentSubmatrix(nodes, localIdxBuffer);
      const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> es(
        Eigen::MatrixXd(subMat), Eigen::ComputeEigenvectors);
      RUNTIME_EXP_IFN(es.info() == Eigen::Success,
                      "Dense eigensolve of a component failed");
      for (Eigen::Index j = 0; j < es.eigenvalues().size(); ++j) {
        if (!isConstantMode(es.eigenvectors().col(j))) {
          lambdaNodes.push_back(es.eigenvalues()[j]);
          deltaN.push_back(1.0);
        }
      }
      continue;
    }

    std::vector<size_t> localDeg;
    size_t numInternalEdges = 0;
    bool allUnitWeights = true;
    const Eigen::SparseMatrix<double> subMat = this->extractComponentSubmatrix(
      nodes, localIdxBuffer, &localDeg, &numInternalEdges, &allUnitWeights);

    const std::optional<Eigen::ArrayXd> analytical =
      tryAnalyticalChainOrRingEigenvalues(
        compSize, localDeg, numInternalEdges, allUnitWeights);
    if (analytical.has_value()) {
      isComponentActive[c] = 0;
      for (Eigen::Index j = 1; j < analytical->size(); ++j) {
        lambdaNodes.push_back((*analytical)[j]);
        deltaN.push_back(1.0);
      }
      continue;
    }

    if (config.numExactLowModes == 0) {
      continue;
    }

    const MatrixBounds compBounds = computeMatrixBounds(subMat);
    const double compZeroTol = compBounds.getZeroTolerance();
    // negative modes are not relaxation modes, so request that many more
    const size_t compNumNeg = tryCountNegative(subMat, compBounds).value_or(0);

    // shift-invert with multiplicity recovery: much faster than LOBPCG here
    Eigen::VectorXd evals;
    Eigen::MatrixXd evecs;
    const size_t extraZero = isFloating ? 1 : 0;
    const size_t numRequested =
      std::min(config.numExactLowModes + extraZero + compNumNeg, compSize - 2);
    bool gotLowModes =
      computeLowestByShiftInvert(subMat, numRequested, true, evals, evecs);
    if (!gotLowModes) {
      try {
        solveLowModesAMGLOBPCG(subMat, numRequested, true, evals, evecs);
        gotLowModes = true;
      } catch (const std::runtime_error&) {
        gotLowModes = false;
      }
    }
    if (!gotLowModes) {
      continue; // SLQ then covers the whole component
    }
    for (Eigen::Index j = 0; j < evals.size(); ++j) {
      if (isConstantMode(evecs.col(j)) || evals[j] <= compZeroTol) {
        continue;
      }
      if (deflated.size() >= config.numExactLowModes) {
        if (evals[j] >= deflated.front().eigenvalue) {
          continue;
        }
        std::ranges::pop_heap(deflated, isLower);
        deflated.pop_back();
      }
      deflated.push_back({ evals[j], c, evecs.col(j) });
      std::ranges::push_heap(deflated, isLower);
    }
  }

  for (const DeflatedMode& mode : deflated) {
    lambdaNodes.push_back(mode.eigenvalue);
    deltaN.push_back(1.0);
  }

  this->runDeflatedSLQ(config.numSteps,
                       config.numRandomVectors,
                       config.seed,
                       nullSpace,
                       isComponentActive,
                       deflated,
                       config.backend,
                       lambdaNodes,
                       deltaN);
}

NormalModeSpectrum
NormalModeAnalyzer::solveApprox() const
{
  // The Lanczos basis of the exact low modes has about twice as many vectors as
  // there are modes; for very large networks, compute fewer of them
  constexpr size_t kMaxBasisSize = size_t{ 4 } << 30; // bytes
  const size_t maxNumVectors =
    kMaxBasisSize / (sizeof(double) * std::max<size_t>(1, this->getSize()));
  HybridConfig config;
  config.numExactLowModes =
    std::min(config.numExactLowModes, maxNumVectors / 2);
  return this->solveApprox(config);
}

NormalModeSpectrum
NormalModeAnalyzer::solveApprox(const SLQConfig& config) const
{
  INVALIDARG_EXP_IFN(config.numSteps > 0, "numSteps must be greater than 0");
  INVALIDARG_EXP_IFN(config.numRandomVectors > 0,
                     "numRandomVectors must be greater than 0");

  const NullSpace nullSpace =
    computeNullSpace(this->assembledConnectivityMatrix_);
  std::vector<double> lambdaNodes;
  std::vector<double> deltaN;
  this->runDeflatedSLQ(config.numSteps,
                       config.numRandomVectors,
                       config.seed,
                       nullSpace,
                       std::vector<char>(nullSpace.components.size(), 1),
                       {},
                       config.backend,
                       lambdaNodes,
                       deltaN);

  return makeApproximateSpectrum(
    lambdaNodes, deltaN, this->assembledConnectivityMatrix_);
}

NormalModeSpectrum
NormalModeAnalyzer::solveApprox(const HybridConfig& config) const
{
  INVALIDARG_EXP_IFN(config.numSteps > 0, "numSteps must be greater than 0");
  INVALIDARG_EXP_IFN(config.numRandomVectors > 0,
                     "numRandomVectors must be greater than 0");
  // validate the backend also if no component needs SLQ
  useMetalBackend(config.backend, this->assembledConnectivityMatrix_.rows());

  std::vector<double> lambdaNodes;
  std::vector<double> deltaN;
  this->computeEffectiveSpectrumHybrid(config, lambdaNodes, deltaN);

  return makeApproximateSpectrum(
    lambdaNodes, deltaN, this->assembledConnectivityMatrix_);
}

Eigen::ArrayXd
NormalModeAnalyzer::evaluateChebyshevSumAtQuadratureNodes(
  const Eigen::VectorXd& mu,
  const size_t numQuadraturePoints)
{
  INVALIDARG_EXP_IFN(numQuadraturePoints > 0,
                     "numQuadraturePoints must be greater than 0");
  if (mu.size() == 0) {
    return Eigen::ArrayXd::Zero(static_cast<Eigen::Index>(numQuadraturePoints));
  }

  std::vector<double> coeffs(numQuadraturePoints, 0.0);
  coeffs[0] = mu[0];
  const size_t twoQ = 2 * numQuadraturePoints;
  const size_t numMoments = static_cast<size_t>(mu.size());
  for (size_t m = 1; m < numMoments; ++m) {
    const size_t s = m / twoQ;
    const size_t p = m % twoQ;
    const double sign = (s % 2 == 0) ? 1.0 : -1.0;
    const double term = 2.0 * sign * mu[static_cast<Eigen::Index>(m)];
    if (p == 0) {
      coeffs[0] += term;
    } else if (p < numQuadraturePoints) {
      coeffs[p] += term;
    } else if (p > numQuadraturePoints) {
      coeffs[twoQ - p] -= term;
    }
  }

  return dctIII(coeffs);
}

NormalModeSpectrum
NormalModeAnalyzer::solveApprox(const KPMConfig& config) const
{
  INVALIDARG_EXP_IFN(config.numMoments > 0,
                     "numMoments must be greater than 0");
  INVALIDARG_EXP_IFN(config.numRandomVectors > 0,
                     "numRandomVectors must be greater than 0");
  INVALIDARG_EXP_IFN(config.numQuadraturePoints > 0,
                     "numQuadraturePoints must be greater than 0");

  const Eigen::Index n = this->assembledConnectivityMatrix_.rows();
  if (n == 0) {
    return NormalModeSpectrum(
      Eigen::VectorXd::Zero(0), Eigen::VectorXd::Zero(0), std::nullopt, false);
  }

  const NullSpace nullSpace =
    computeNullSpace(this->assembledConnectivityMatrix_);
  const double numNonZeroModes =
    static_cast<double>(static_cast<size_t>(n) - nullSpace.numZeroModes);
  if (numNonZeroModes == 0.0) {
    return NormalModeSpectrum(
      Eigen::VectorXd::Zero(0), Eigen::VectorXd::Zero(0), std::nullopt, false);
  }

  // the zero modes are deflated: their Jackson-broadened peak would otherwise
  // appear as slow modes
  const auto [c, w] = this->getSpectralScalingParameters();
  Eigen::VectorXd mu = this->computeChebyshevMoments(config, &nullSpace);
  mu.array() *= computeJacksonKernel(config.numMoments).array();

  const size_t qCount = config.numQuadraturePoints;
  const Eigen::ArrayXd sums = evaluateChebyshevSumAtQuadratureNodes(mu, qCount);

  std::vector<double> lambdaNodes;
  std::vector<double> deltaN;
  lambdaNodes.reserve(qCount);
  deltaN.reserve(qCount);

  const double qCountD = static_cast<double>(qCount);
  // width of the Jackson kernel at lambda = 0
  const double resolution = std::numbers::pi *
                            std::sqrt(std::max(0.0, w * w - c * c)) /
                            static_cast<double>(config.numMoments);
  // the interval is centred on [0, max] up to the margin, unless the matrix
  // may have negative eigenvalues
  const bool isNonNegative = c - (1.0 - kSpectralMargin) * w > -1e-9 * w;
  const double foldLimit = isNonNegative ? w - c : resolution;
  double totalWeight = 0.0;
  for (size_t k = 1; k <= qCount; ++k) {
    const double thetaK =
      (static_cast<double>(k) - 0.5) * std::numbers::pi / qCountD;
    const double lamK = c + w * std::cos(thetaK);
    const double dn = std::max(0.0, sums[static_cast<Eigen::Index>(k - 1)]);
    totalWeight += dn;
    // weight broadened below zero is folded back; anything further below zero
    // belongs to negative eigenvalues, which do not contribute
    if (lamK != 0.0 && lamK >= -foldLimit) {
      lambdaNodes.push_back(std::abs(lamK));
      deltaN.push_back(dn);
    }
  }

  RUNTIME_EXP_IFN(totalWeight > 0.0, "KPM yields an empty spectrum.");
  for (double& weight : deltaN) {
    weight *= numNonZeroModes / totalWeight;
  }
  return makeApproximateSpectrum(
    lambdaNodes, deltaN, this->assembledConnectivityMatrix_);
}

} // namespace pylimer_tools::calc
