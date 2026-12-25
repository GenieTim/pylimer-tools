/**
Copyright (c) 2010 Jorge Ramirez

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
 */

#include "Correlator.h"
#include "../utils/utilityMacros.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace pylimer_tools::calc {
/////////////////////////////////////////
// Correlator class
/////////////////////////////////////////
Correlator::Correlator(const unsigned int numcorrin,
                       const unsigned int pin,
                       const unsigned int min)
{
  setsize(numcorrin, pin, min);
}

void
Correlator::setsize(const unsigned int numcorrin,
                    const unsigned int pin,
                    const unsigned int min)
{
  INVALIDARG_EXP_IFN(numcorrin > 0 && pin > 0 && min > 0,
                     "numcorrelators, p, and m must all be positive.");
  INVALIDARG_EXP_IFN(numcorrin < INT_MAX && pin < INT_MAX && min < INT_MAX,
                     "Arguments must be able to cast to integers.");
  INVALIDARG_EXP_IFN(static_cast<uint64_t>(numcorrin) *
                         static_cast<uint64_t>(pin) <=
                       static_cast<uint64_t>(INT_MAX),
                     "numcorrelators * p overflows integer limit.");
  INVALIDARG_EXP_IFN(
    numcorrin == 1 || (min >= 2 && pin >= min),
    "For multi-level correlators (numcorrelators > 1), require m >= 2 and "
    "p >= m.");
  INVALIDARG_EXP_IFN(numcorrin == 1 || pin % min == 0,
                     "For multi-level correlators (numcorrelators > 1), p must "
                     "be a multiple of m.");
  numcorrelators = numcorrin;
  p = pin;
  m = min;
  dmin = p / m;

  length = numcorrelators * p;

  const Eigen::Index nCorrIdx = static_cast<Eigen::Index>(numcorrelators);
  const Eigen::Index pIdx = static_cast<Eigen::Index>(p);

  // Initialize shift slots to NaN to distinguish empty slots from any valid
  // finite signal values (including large negative numbers)
  shift = MatrixXdRowMajor::Constant(
    nCorrIdx, pIdx, std::numeric_limits<double>::quiet_NaN());
  correlation = MatrixXdRowMajor::Zero(nCorrIdx, pIdx);
  ncorrelation = MatrixXuli::Zero(nCorrIdx, pIdx);
  accumulator = Eigen::VectorXd::Zero(nCorrIdx);
  naccumulator = VectorXui::Zero(nCorrIdx);
  insertindex = VectorXui::Zero(nCorrIdx);

  kmax = 0;
  accval = 0.0;
}

void
Correlator::reset()
{
  setsize(numcorrelators, p, m);
}

void
Correlator::add(const double w)
{
  INVALIDARG_EXP_IFN(std::isfinite(w),
                     "Correlator input value must be finite.");
  this->addToLevel(w, 0);
}

void
Correlator::addToLevel(const double w, const unsigned int k)
{
  /// If we exceed the correlator size, the value is discarded
  if (k >= numcorrelators) {
    return;
  }
  if (k > kmax) {
    kmax = k;
  }

  const Eigen::Index kIdx = static_cast<Eigen::Index>(k);

  /// Insert new value in shift array
  shift(kIdx, static_cast<Eigen::Index>(insertindex[kIdx])) = w;

  /// Add to average value
  if (k == 0) {
    accval += w;
  }

  /// Add to accumulator and, if needed, add to next correlator
  accumulator[kIdx] += w;
  ++naccumulator[kIdx];
  if (naccumulator[kIdx] == m) {
    addToLevel(accumulator[kIdx] / static_cast<double>(m), k + 1);
    accumulator[kIdx] = 0.0;
    naccumulator[kIdx] = 0;
  }

  /// Calculate correlation function
  const unsigned int ind1 = insertindex[kIdx];
  const Eigen::Index ind1Idx = static_cast<Eigen::Index>(ind1);
  RUNTIME_EXP_IFN(k < numcorrelators,
                  "Cannot evaluate correlator outside its bounds.");
  RUNTIME_EXP_IFN(ind1 < p, "Cannot evaluate correlator outside its bounds.");
  // lag j pairs the new value (at ind1) with the slot at (ind1 - j) mod p.
  // The first correlator uses all lags, subsequent ones start at dmin.
  // Rows are contiguous (row-major), and the wrap-around is split into two
  // branch-free segments so that the compiler can vectorize them.
  const unsigned int jStart = (k == 0) ? 0 : dmin;
  const double newValue = shift(kIdx, ind1Idx);
  const double* shiftRow = shift.data() + kIdx * static_cast<Eigen::Index>(p);
  double* corrRow = correlation.data() + kIdx * static_cast<Eigen::Index>(p);
  unsigned long int* nCorrRow =
    ncorrelation.data() + kIdx * static_cast<Eigen::Index>(p);
  const auto accumulateRange =
    [&](const unsigned int jLo, const unsigned int jHi, const long ind2Offset) {
      // ind2 = ind2Offset - j
      for (unsigned int j = jLo; j < jHi; ++j) {
        const double other = shiftRow[ind2Offset - static_cast<long>(j)];
        const bool valid = !std::isnan(other);
        corrRow[j] += valid ? newValue * other : 0.0;
        nCorrRow[j] += valid ? 1UL : 0UL;
      }
    };
  // segment without wrap-around: j <= ind1
  const unsigned int jSplit = std::min(ind1 + 1, p);
  if (jStart < jSplit) {
    accumulateRange(jStart, jSplit, static_cast<long>(ind1));
  }
  // segment with wrap-around: j > ind1
  accumulateRange(std::max(jStart, jSplit),
                  p,
                  static_cast<long>(ind1) + static_cast<long>(p));

  ++insertindex[kIdx];
  if (insertindex[kIdx] == p) {
    insertindex[kIdx] = 0;
  }
}

void
Correlator::addBatch(const Eigen::Ref<const Eigen::VectorXd>& values)
{
  INVALIDARG_EXP_IFN(values.allFinite(),
                     "Correlator batch values must all be finite.");
  for (Eigen::Index i = 0; i < values.size(); ++i) {
    add(values(i));
  }
}

Correlator::Result
Correlator::evaluate(const bool subtractSquaredMean) const
{
  Result result;
  result.times.resize(static_cast<Eigen::Index>(length));
  result.correlation.resize(static_cast<Eigen::Index>(length));
  Eigen::Index im = 0;

  const double mean = subtractSquaredMean ? this->getMean() : 0.0;
  const double aux = mean * mean;

  double scale = 1.0;
  // include level kmax
  for (unsigned int k = 0; k <= kmax && k < numcorrelators; ++k) {
    const Eigen::Index kIdx = static_cast<Eigen::Index>(k);
    // The first correlator covers all lags, subsequent ones start at dmin.
    for (unsigned int i = (k == 0) ? 0 : dmin; i < p; ++i) {
      const Eigen::Index iIdx = static_cast<Eigen::Index>(i);
      if (ncorrelation(kIdx, iIdx) > 0) {
        result.times[im] = static_cast<double>(i) * scale;
        result.correlation[im] =
          correlation(kIdx, iIdx) /
            static_cast<double>(ncorrelation(kIdx, iIdx)) -
          aux;
        ++im;
      }
    }
    scale *= static_cast<double>(m);
  }

  result.times.conservativeResize(im);
  result.correlation.conservativeResize(im);
  return result;
}

unsigned long int
Correlator::getNumSamples() const
{
  return (ncorrelation.rows() > 0 && ncorrelation.cols() > 0)
           ? ncorrelation(0, 0)
           : 0;
}

double
Correlator::getMean() const
{
  const unsigned long int n = getNumSamples();
  return n > 0 ? accval / static_cast<double>(n) : 0.0;
}

/////////////////////////////////////////
// BatchedCorrelator class
/////////////////////////////////////////
BatchedCorrelator::BatchedCorrelator(const size_t numSignalsIn,
                                     const unsigned int numcorrin,
                                     const unsigned int pin,
                                     const unsigned int min)
{
  setsize(numSignalsIn, numcorrin, pin, min);
}

void
BatchedCorrelator::setsize(const size_t numSignalsIn,
                           const unsigned int numcorrin,
                           const unsigned int pin,
                           const unsigned int min)
{
  INVALIDARG_EXP_IFN(numSignalsIn > 0, "numSignals must be positive.");
  INVALIDARG_EXP_IFN(numcorrin > 0 && pin > 0 && min > 0,
                     "numcorrelators, p, and m must all be positive.");
  INVALIDARG_EXP_IFN(numcorrin < INT_MAX && pin < INT_MAX && min < INT_MAX,
                     "Arguments must be able to cast to integers.");
  INVALIDARG_EXP_IFN(static_cast<uint64_t>(numcorrin) *
                         static_cast<uint64_t>(pin) <=
                       static_cast<uint64_t>(INT_MAX),
                     "numcorrelators * p overflows integer limit.");
  INVALIDARG_EXP_IFN(
    numcorrin == 1 || (min >= 2 && pin >= min),
    "For multi-level correlators (numcorrelators > 1), require m >= 2 and "
    "p >= m.");
  INVALIDARG_EXP_IFN(numcorrin == 1 || pin % min == 0,
                     "For multi-level correlators (numcorrelators > 1), p must "
                     "be a multiple of m.");

  const size_t totalSlots =
    static_cast<size_t>(numcorrin) * static_cast<size_t>(pin);
  const size_t maxElements =
    std::min<size_t>(
      std::min<size_t>(
        std::numeric_limits<size_t>::max(),
        static_cast<size_t>(std::numeric_limits<Eigen::Index>::max())),
      static_cast<size_t>(std::numeric_limits<ptrdiff_t>::max())) /
    sizeof(double);
  INVALIDARG_EXP_IFN(numSignalsIn <= maxElements / totalSlots,
                     "numcorrelators * p * numSignals overflows size limits.");

  numSignals = numSignalsIn;
  numcorrelators = numcorrin;
  p = pin;
  m = min;
  dmin = p / m;
  length = numcorrelators * p;

  const Eigen::Index nCorrIdx = static_cast<Eigen::Index>(numcorrelators);
  const Eigen::Index pIdx = static_cast<Eigen::Index>(p);
  const Eigen::Index lengthIdx = static_cast<Eigen::Index>(length);
  const Eigen::Index nSigIdx = static_cast<Eigen::Index>(numSignals);

  shift = MatrixXdRowMajor::Zero(lengthIdx, nSigIdx);
  correlation = MatrixXdRowMajor::Zero(lengthIdx, nSigIdx);
  accumulator = MatrixXdRowMajor::Zero(nCorrIdx, nSigIdx);
  levelScratch = MatrixXdRowMajor::Zero(nCorrIdx, nSigIdx);
  validLagScratch.clear();
  validLagScratch.reserve(static_cast<size_t>(p));

  accval = Eigen::VectorXd::Zero(nSigIdx);
  naccumulator = VectorXui::Zero(nCorrIdx);
  insertindex = VectorXui::Zero(nCorrIdx);
  ncorrelation = MatrixXuli::Zero(nCorrIdx, pIdx);
  slotPopulated.assign(totalSlots, 0);

  kmax = 0;
}

void
BatchedCorrelator::reset()
{
  setsize(numSignals, numcorrelators, p, m);
}

void
BatchedCorrelator::add(const Eigen::Ref<const Eigen::VectorXd>& values)
{
  INVALIDARG_EXP_IFN(values.size() == static_cast<Eigen::Index>(numSignals),
                     "BatchedCorrelator input length must match numSignals.");
  INVALIDARG_EXP_IFN(values.allFinite(),
                     "BatchedCorrelator input values must all be finite.");
  this->addToLevel(values.data(), 0);
}

void
BatchedCorrelator::addBatch(const Eigen::Ref<const MatrixXdRowMajor>& values)
{
  INVALIDARG_EXP_IFN(values.cols() == static_cast<Eigen::Index>(numSignals),
                     "BatchedCorrelator batch column count must match "
                     "numSignals.");
  INVALIDARG_EXP_IFN(values.allFinite(),
                     "BatchedCorrelator batch values must all be finite.");
  const Eigen::Index nSteps = values.rows();
  for (Eigen::Index i = 0; i < nSteps; ++i) {
    this->addToLevel(values.row(i).data(), 0);
  }
}

void
BatchedCorrelator::addToLevel(const double* values, const unsigned int k)
{
  if (k >= numcorrelators) {
    return;
  }
  if (k > kmax) {
    kmax = k;
  }

  const Eigen::Index nCorrIdx = static_cast<Eigen::Index>(numcorrelators);
  const Eigen::Index nSigIdx = static_cast<Eigen::Index>(numSignals);
  if (levelScratch.rows() != nCorrIdx || levelScratch.cols() != nSigIdx) {
    levelScratch.resize(nCorrIdx, nSigIdx);
  }
  if (validLagScratch.capacity() < static_cast<size_t>(p)) {
    validLagScratch.reserve(static_cast<size_t>(p));
  }

  const Eigen::Index kIdx = static_cast<Eigen::Index>(k);
  const unsigned int ind1 = insertindex[kIdx];
  const size_t levelBase = static_cast<size_t>(k) * static_cast<size_t>(p);
  const size_t shiftRowIdx = levelBase + static_cast<size_t>(ind1);

  double* newRow = shift.data() + shiftRowIdx * numSignals;
  std::copy_n(values, numSignals, newRow);
  slotPopulated[shiftRowIdx] = 1;

  const Eigen::Map<const Eigen::VectorXd> valuesVec(values, nSigIdx);
  if (k == 0) {
    accval += valuesVec;
  }

  accumulator.row(kIdx) += valuesVec.transpose();
  ++naccumulator[kIdx];
  if (naccumulator[kIdx] == m) {
    const double invM = 1.0 / static_cast<double>(m);
    levelScratch.row(kIdx) = accumulator.row(kIdx) * invM;
    accumulator.row(kIdx).setZero();
    naccumulator[kIdx] = 0;
    addToLevel(levelScratch.data() + static_cast<size_t>(k) * numSignals,
               k + 1);
  }

  // Recursion completes before validLagScratch is populated, so a single
  // scratch vector of capacity p suffices across all levels.
  const unsigned int jStart = (k == 0) ? 0 : dmin;
  validLagScratch.clear();
  for (unsigned int j = jStart; j < p; ++j) {
    const unsigned int ind2 = (j <= ind1) ? (ind1 - j) : (ind1 + p - j);
    if (slotPopulated[levelBase + static_cast<size_t>(ind2)] != 0) {
      validLagScratch.emplace_back(j, ind2);
      ncorrelation(kIdx, static_cast<Eigen::Index>(j)) += 1UL;
    }
  }

  const size_t nValidLags = validLagScratch.size();
  constexpr size_t kBlockSize = 1024;
  const size_t nBlocks = (numSignals + kBlockSize - 1) / kBlockSize;
  const double* shiftBase = shift.data();
  double* corrBase = correlation.data();

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (numSignals >= 8192)
#endif
  for (size_t block = 0; block < nBlocks; ++block) {
    const size_t sBegin = block * kBlockSize;
    const size_t sEnd = std::min(numSignals, sBegin + kBlockSize);
    for (size_t lagIdx = 0; lagIdx < nValidLags; ++lagIdx) {
      const std::pair<unsigned int, unsigned int>& pair =
        validLagScratch[lagIdx];
      double* corrRow =
        corrBase + (levelBase + static_cast<size_t>(pair.first)) * numSignals;
      const double* otherRow =
        shiftBase + (levelBase + static_cast<size_t>(pair.second)) * numSignals;
      for (size_t s = sBegin; s < sEnd; ++s) {
        corrRow[s] += newRow[s] * otherRow[s];
      }
    }
  }

  ++insertindex[kIdx];
  if (insertindex[kIdx] == p) {
    insertindex[kIdx] = 0;
  }
}

Eigen::VectorXd
BatchedCorrelator::getTimes() const
{
  Eigen::VectorXd times(static_cast<Eigen::Index>(length));
  Eigen::Index im = 0;
  this->forEachPopulatedLag([&](const double time,
                                const unsigned long int,
                                const Eigen::Index) { times[im++] = time; });
  times.conservativeResize(im);
  return times;
}

BatchedCorrelator::Result
BatchedCorrelator::evaluate(const bool subtractSquaredMean) const
{
  Result result;
  result.times = this->getTimes();
  result.correlation.resize(result.times.size(),
                            static_cast<Eigen::Index>(numSignals));

  Eigen::Index im = 0;
  this->forEachPopulatedLag(
    [&](const double, const unsigned long int count, const Eigen::Index row) {
      result.correlation.row(im++) =
        correlation.row(row) * (1.0 / static_cast<double>(count));
    });
  if (subtractSquaredMean) {
    const Eigen::RowVectorXd meanSq = this->getMeans().cwiseAbs2().transpose();
    result.correlation.rowwise() -= meanSq;
  }
  return result;
}

Correlator::Result
BatchedCorrelator::evaluateMean(const bool subtractSquaredMean) const
{
  Correlator::Result result;
  result.times = this->getTimes();
  result.correlation.resize(result.times.size());

  const double meanSq =
    subtractSquaredMean ? this->getMeans().cwiseAbs2().mean() : 0.0;
  Eigen::Index im = 0;
  this->forEachPopulatedLag(
    [&](const double, const unsigned long int count, const Eigen::Index row) {
      result.correlation[im++] =
        correlation.row(row).mean() / static_cast<double>(count) - meanSq;
    });
  return result;
}

unsigned long int
BatchedCorrelator::getNumSamples() const
{
  return (ncorrelation.rows() > 0 && ncorrelation.cols() > 0)
           ? ncorrelation(0, 0)
           : 0;
}

Eigen::VectorXd
BatchedCorrelator::getMeans() const
{
  const unsigned long int n = getNumSamples();
  if (n == 0) {
    return Eigen::VectorXd::Zero(static_cast<Eigen::Index>(numSignals));
  }
  return accval / static_cast<double>(n);
}

} // namespace pylimer_tools::calc
