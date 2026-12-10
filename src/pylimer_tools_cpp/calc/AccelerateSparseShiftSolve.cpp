#ifdef __APPLE__

// Avoid header symbol conflict between Eigen's lapacke.h and Apple Accelerate.h
#undef EIGEN_USE_LAPACKE

#include "./AccelerateSparseShiftSolve.h"

#include <Accelerate/Accelerate.h>
#include <Eigen/AccelerateSupport>
#include <Eigen/Sparse>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <vector>

#ifndef M_PI
#define M_PI 3.1415926535897932384626433
#endif

namespace pylimer_tools::calc {

struct AccelerateShiftInvertOp::Impl
{
  Eigen::Index n = 0;
  Eigen::SparseMatrix<double> shifted = Eigen::SparseMatrix<double>();
  Eigen::VectorXd origDiag = Eigen::VectorXd();
  std::vector<double*> diagValPtrs = {};

  Eigen::AccelerateLLT<Eigen::SparseMatrix<double>> llt =
    Eigen::AccelerateLLT<Eigen::SparseMatrix<double>>();
  Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>> ldlt =
    Eigen::AccelerateLDLT<Eigen::SparseMatrix<double>>();
  Eigen::AccelerateLDLTTPP<Eigen::SparseMatrix<double>> ldltTpp =
    Eigen::AccelerateLDLTTPP<Eigen::SparseMatrix<double>>();

  bool lltAnalyzed = false;
  bool ldltAnalyzed = false;
  bool ldltTppAnalyzed = false;

  enum class ActiveFactor
  {
    NONE,
    LLT,
    LDLT,
    LDLT_TPP
  };
  ActiveFactor active = ActiveFactor::NONE;
};

AccelerateShiftInvertOp::AccelerateShiftInvertOp(
  const Eigen::SparseMatrix<double>& mat)
  : impl_(std::make_unique<Impl>())
{
  if (mat.rows() != mat.cols()) {
    throw std::invalid_argument("AccelerateShiftInvertOp: matrix must be "
                                "square");
  }
  impl_->n = mat.rows();
  impl_->shifted = mat;
  for (Eigen::Index i = 0; i < impl_->n; ++i) {
    impl_->shifted.coeffRef(i, i) += 0.0;
  }
  impl_->shifted.makeCompressed();
  impl_->origDiag = impl_->shifted.diagonal();
  impl_->diagValPtrs.assign(static_cast<size_t>(impl_->n), nullptr);

  for (Eigen::Index col = 0; col < impl_->shifted.outerSize(); ++col) {
    for (Eigen::SparseMatrix<double>::InnerIterator it(impl_->shifted, col); it;
         ++it) {
      if (it.row() == col) {
        impl_->diagValPtrs[static_cast<size_t>(col)] = &it.valueRef();
        break;
      }
    }
  }
}

AccelerateShiftInvertOp::~AccelerateShiftInvertOp() = default;

AccelerateShiftInvertOp::AccelerateShiftInvertOp(
  AccelerateShiftInvertOp&&) noexcept = default;

AccelerateShiftInvertOp&
AccelerateShiftInvertOp::operator=(AccelerateShiftInvertOp&&) noexcept =
  default;

Eigen::Index
AccelerateShiftInvertOp::rows() const
{
  return impl_->n;
}

Eigen::Index
AccelerateShiftInvertOp::cols() const
{
  return impl_->n;
}

void
AccelerateShiftInvertOp::set_shift(const double sigma)
{
  for (Eigen::Index i = 0; i < impl_->n; ++i) {
    *impl_->diagValPtrs[static_cast<size_t>(i)] = impl_->origDiag[i] - sigma;
  }

  if (sigma < 0.0) {
    if (!impl_->lltAnalyzed) {
      impl_->llt.analyzePattern(impl_->shifted);
      impl_->lltAnalyzed = true;
    }
    if (impl_->llt.info() == Eigen::Success) {
      impl_->llt.factorize(impl_->shifted);
      if (impl_->llt.info() == Eigen::Success) {
        impl_->active = Impl::ActiveFactor::LLT;
        return;
      }
    }
  }

  if (!impl_->ldltAnalyzed) {
    impl_->ldlt.analyzePattern(impl_->shifted);
    impl_->ldltAnalyzed = true;
  }
  if (impl_->ldlt.info() == Eigen::Success) {
    impl_->ldlt.factorize(impl_->shifted);
    if (impl_->ldlt.info() == Eigen::Success) {
      impl_->active = Impl::ActiveFactor::LDLT;
      return;
    }
  }

  if (!impl_->ldltTppAnalyzed) {
    impl_->ldltTpp.analyzePattern(impl_->shifted);
    impl_->ldltTppAnalyzed = true;
  }
  if (impl_->ldltTpp.info() == Eigen::Success) {
    impl_->ldltTpp.factorize(impl_->shifted);
    if (impl_->ldltTpp.info() == Eigen::Success) {
      impl_->active = Impl::ActiveFactor::LDLT_TPP;
      return;
    }
  }

  impl_->active = Impl::ActiveFactor::NONE;
  throw std::runtime_error(
    "AccelerateShiftInvertOp: factorization failed for shift");
}

void
AccelerateShiftInvertOp::perform_op(const double* x_in, double* y_out) const
{
  if (impl_->n == 0) {
    return;
  }
  Eigen::VectorXd rhs = Eigen::Map<const Eigen::VectorXd>(x_in, impl_->n);
  Eigen::VectorXd sol(impl_->n);

  switch (impl_->active) {
    case Impl::ActiveFactor::LLT:
      sol = impl_->llt.solve(rhs);
      if (impl_->llt.info() != Eigen::Success) {
        throw std::runtime_error("AccelerateShiftInvertOp: LLT solve failed");
      }
      break;
    case Impl::ActiveFactor::LDLT:
      sol = impl_->ldlt.solve(rhs);
      if (impl_->ldlt.info() != Eigen::Success) {
        throw std::runtime_error("AccelerateShiftInvertOp: LDLT solve failed");
      }
      break;
    case Impl::ActiveFactor::LDLT_TPP:
      sol = impl_->ldltTpp.solve(rhs);
      if (impl_->ldltTpp.info() != Eigen::Success) {
        throw std::runtime_error(
          "AccelerateShiftInvertOp: LDLTTPP solve failed");
      }
      break;
    default:
      throw std::runtime_error(
        "AccelerateShiftInvertOp: perform_op called before set_shift");
  }

  std::copy_n(sol.data(), impl_->n, y_out);
}

size_t
accelerateInertiaCountLessThan(const Eigen::SparseMatrix<double>& mat,
                               const double shift,
                               bool& ok)
{
  (void)mat;
  (void)shift;
  // Apple Accelerate's SparseOpaqueFactorization (wrapped by
  // Eigen::AccelerateLDLT) does not expose the diagonal matrix D entries or an
  // inertia query, so Sylvester inertia counting is not available directly
  // from AccelerateLDLT.
  ok = false;
  return 0;
}

namespace {

  struct ThreadLocalFFTSetupD
  {
    FFTSetupD setup = nullptr;
    vDSP_Length maxLog2N = 0;

    ~ThreadLocalFFTSetupD()
    {
      if (setup != nullptr) {
        vDSP_destroy_fftsetupD(setup);
        setup = nullptr;
      }
    }

    FFTSetupD getForLog2N(const vDSP_Length log2N)
    {
      if (setup == nullptr || log2N > maxLog2N) {
        if (setup != nullptr) {
          vDSP_destroy_fftsetupD(setup);
        }
        const vDSP_Length allocLog2N = std::max<vDSP_Length>(log2N, 14);
        setup = vDSP_create_fftsetupD(allocLog2N, kFFTRadix2);
        maxLog2N = (setup != nullptr) ? allocLog2N : 0;
      }
      return setup;
    }
  };

} // namespace

bool
accelerateDCTIII(const std::vector<double>& coeffs, std::vector<double>& out)
{
  const size_t q = coeffs.size();
  if (q == 0) {
    out.clear();
    return true;
  }
  if (q == 1) {
    out.assign(1, coeffs[0]);
    return true;
  }

  thread_local ThreadLocalFFTSetupD setupCache;

  const bool isPowerOfTwo = (q & (q - 1)) == 0;
  if (isPowerOfTwo) {
    const size_t nFft = 2 * q;
    vDSP_Length log2N = 0;
    size_t tmp = nFft;
    while (tmp > 1) {
      tmp >>= 1;
      ++log2N;
    }

    const FFTSetupD setup = setupCache.getForLog2N(log2N);
    if (setup == nullptr) {
      return false;
    }

    std::vector<double> realBuf(nFft, 0.0);
    std::vector<double> imagBuf(nFft, 0.0);
    const double angleScale = -M_PI / static_cast<double>(nFft);
    for (size_t r = 0; r < q; ++r) {
      const double angle = angleScale * static_cast<double>(r);
      realBuf[r] = coeffs[r] * std::cos(angle);
      imagBuf[r] = coeffs[r] * std::sin(angle);
    }

    DSPDoubleSplitComplex split{ realBuf.data(), imagBuf.data() };
    vDSP_fft_zipD(setup, &split, 1, log2N, kFFTDirection_Forward);

    out.resize(q);
    for (size_t j = 0; j < q; ++j) {
      out[j] = realBuf[j];
    }
    return true;
  }

  // General size Q via Bluestein's chirp-z transform on a power-of-2 vDSP FFT
  size_t nFft = 1;
  vDSP_Length log2N = 0;
  const size_t minFft = 2 * q - 1;
  while (nFft < minFft) {
    nFft <<= 1;
    ++log2N;
  }

  const FFTSetupD setup = setupCache.getForLog2N(log2N);
  if (setup == nullptr) {
    return false;
  }

  std::vector<double> aReal(nFft, 0.0);
  std::vector<double> aImag(nFft, 0.0);
  std::vector<double> bReal(nFft, 0.0);
  std::vector<double> bImag(nFft, 0.0);

  const uint64_t mod4Q = 4ULL * static_cast<uint64_t>(q);
  const double thetaBase = M_PI / (2.0 * static_cast<double>(q));

  for (size_t r = 0; r < q; ++r) {
    const uint64_t ru = static_cast<uint64_t>(r);
    const uint64_t idx = (ru * ru + ru) % mod4Q;
    const double angle = -thetaBase * static_cast<double>(idx);
    aReal[r] = coeffs[r] * std::cos(angle);
    aImag[r] = coeffs[r] * std::sin(angle);
  }

  bReal[0] = 1.0;
  bImag[0] = 0.0;
  for (size_t k = 1; k < q; ++k) {
    const uint64_t ku = static_cast<uint64_t>(k);
    const uint64_t idx = (ku * ku) % mod4Q;
    const double angle = thetaBase * static_cast<double>(idx);
    const double cVal = std::cos(angle);
    const double sVal = std::sin(angle);
    bReal[k] = cVal;
    bImag[k] = sVal;
    bReal[nFft - k] = cVal;
    bImag[nFft - k] = sVal;
  }

  DSPDoubleSplitComplex splitA{ aReal.data(), aImag.data() };
  DSPDoubleSplitComplex splitB{ bReal.data(), bImag.data() };
  vDSP_fft_zipD(setup, &splitA, 1, log2N, kFFTDirection_Forward);
  vDSP_fft_zipD(setup, &splitB, 1, log2N, kFFTDirection_Forward);

  for (size_t i = 0; i < nFft; ++i) {
    const double ar = aReal[i];
    const double ai = aImag[i];
    const double br = bReal[i];
    const double bi = bImag[i];
    aReal[i] = ar * br - ai * bi;
    aImag[i] = ar * bi + ai * br;
  }

  vDSP_fft_zipD(setup, &splitA, 1, log2N, kFFTDirection_Inverse);

  out.resize(q);
  const double invNFft = 1.0 / static_cast<double>(nFft);
  for (size_t j = 0; j < q; ++j) {
    const uint64_t ju = static_cast<uint64_t>(j);
    const uint64_t idx = (ju * ju) % mod4Q;
    const double angle = -thetaBase * static_cast<double>(idx);
    const double wr = std::cos(angle);
    const double wi = std::sin(angle);
    out[j] = (aReal[j] * wr - aImag[j] * wi) * invNFft;
  }
  return true;
}

} // namespace pylimer_tools::calc

#endif // __APPLE__
