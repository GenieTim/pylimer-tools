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
#ifndef CORRELATOR_H
#define CORRELATOR_H

#include "../utils/CerealUtils.h"
#include <Eigen/Dense>
#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace pylimer_tools::calc {
typedef Eigen::
  Matrix<unsigned long int, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>
    MatrixXuli;
typedef Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>
  MatrixXdRowMajor;
typedef Eigen::Matrix<unsigned int, Eigen::Dynamic, 1> VectorXui;

////////////////////////////////////////////////////
/// Standard Scalar Correlator f(tau)=<A(t)A(t+tau)>
class Correlator
{

protected:
  /** Where the coming values are stored */
  MatrixXdRowMajor shift;
  /** Array containing the actual calculated correlation function */
  MatrixXdRowMajor correlation;
  /** Number of values accumulated in cor */
  MatrixXuli ncorrelation;

  /** Accumulator in each correlator */
  Eigen::VectorXd accumulator;
  /** Index that controls accumulation in each correlator */
  VectorXui naccumulator;
  /** Index pointing at the position at which the current value is inserted */
  VectorXui insertindex;

  /** Number of Correlators */
  unsigned int numcorrelators;

  /** Minimum distance between points for correlators k>0; dmin = p/m */
  unsigned int dmin;

  /*  SCHEMATIC VIEW OF EACH CORRELATOR
                                                  p=N
          <----------------------------------------------->
          _________________________________________________
          |0|1|2|3|.|.|.| | | | | | | | | | | | | | | |N-1|
          -------------------------------------------------
          */

  /** Add a value to correlator level k */
  void addToLevel(double w, unsigned int k);

  /** Length of result arrays */
  unsigned int length;
  /** Maximum correlator attained during simulation */
  unsigned int kmax;

public:
  /** Points per correlator */
  unsigned int p;
  /** Number of points over which to average; p mod m must be 0 */
  unsigned int m;

  /** Accumulated result of incoming values **/
  double accval;

  /** Constructor */
  Correlator(unsigned int numcorrin = 32,
             unsigned int pin = 16,
             unsigned int min = 2);

  /** Set size of correlator */
  void setsize(unsigned int numcorrin = 32,
               unsigned int pin = 16,
               unsigned int min = 2);

  /** Reset accumulated state while keeping current (numcorrelators, p, m) */
  void reset();

  /** Add a scalar observation */
  void add(double w);

  /** Add a batch of scalar observations */
  void addBatch(const Eigen::Ref<const Eigen::VectorXd>& values);

  /** Lag times and the correlation function values at these lags */
  struct Result
  {
    Eigen::VectorXd times;
    Eigen::VectorXd correlation;
  };

  /**
   * @brief Evaluate the correlation function from all data added so far.
   *
   * @param subtractSquaredMean Subtract <A>^2 (the squared sample mean) from
   * every value. This does not normalize by C(0).
   */
  [[nodiscard]] Result evaluate(bool subtractSquaredMean = false) const;

  /** Return the lag times of all populated lags */
  Eigen::VectorXd getTimes() const { return this->evaluate().times; }

  /** Return <A(t)A(t+tau)> at all populated lags */
  Eigen::VectorXd getCorrelation() const
  {
    return this->evaluate().correlation;
  }

  /** Number of correlator levels configured */
  unsigned int getNumCorrelators() const { return numcorrelators; }

  /** Total number of samples added at level 0 */
  unsigned long int getNumSamples() const;

  /** Running sample mean at level 0 */
  double getMean() const;

#ifdef CEREALIZABLE
  static Correlator fromString(const std::string& in)
  {
    Correlator c;
    pylimer_tools::utils::deserializeFromString(c, in);
    return c;
  }
#endif

  /** serialize this object */
  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(
      // private...
      shift,
      correlation,
      ncorrelation,
      accumulator,
      naccumulator,
      insertindex,
      numcorrelators,
      dmin,
      length,
      kmax,
      // ...and public members
      p,
      m,
      accval);
  }
};

////////////////////////////////////////////////////
/// Batched multi-tau scalar correlator operating on numSignals synchronized
/// signals simultaneously with signal index contiguous in memory.
class BatchedCorrelator
{
protected:
  /** Number of synchronized scalar signals */
  size_t numSignals = 1;
  /** Number of correlator levels */
  unsigned int numcorrelators = 0;
  /** Minimum distance between points for correlators k > 0; dmin = p / m */
  unsigned int dmin = 0;
  /** Total number of lag slots (numcorrelators * p) */
  unsigned int length = 0;
  /** Maximum correlator level attained so far */
  unsigned int kmax = 0;

  /** Ring buffer of past values, shape (numcorrelators * p, numSignals) */
  MatrixXdRowMajor shift;
  /** Accumulated products per lag, shape (numcorrelators * p, numSignals) */
  MatrixXdRowMajor correlation;
  /** Block-average accumulators, shape (numcorrelators, numSignals) */
  MatrixXdRowMajor accumulator;
  /** Preallocated per-level scratch buffer (not serialized) */
  MatrixXdRowMajor levelScratch;
  /** Preallocated valid-lag scratch buffer (not serialized) */
  std::vector<std::pair<unsigned int, unsigned int>> validLagScratch;

  /** Running sum of level-0 observations per signal */
  Eigen::VectorXd accval;
  /** Shared sample counter inside current block for each level */
  VectorXui naccumulator;
  /** Shared ring-buffer write index for each level */
  VectorXui insertindex;
  /** Shared populated sample count, shape (numcorrelators, p) */
  MatrixXuli ncorrelation;
  /** Shared slot-populated flags, length numcorrelators * p */
  std::vector<uint8_t> slotPopulated;

  /** Add one vector of length numSignals to correlator level k */
  void addToLevel(const double* values, unsigned int k);

  /**
   * Call fn(lagTime, sampleCount, rowInCorrelation) for all populated lags, in
   * order of increasing time
   */
  template<typename Fn>
  void forEachPopulatedLag(Fn&& fn) const
  {
    double scale = 1.0;
    for (unsigned int k = 0; k <= kmax && k < numcorrelators; ++k) {
      for (unsigned int i = (k == 0) ? 0 : dmin; i < p; ++i) {
        const unsigned long int count = ncorrelation(
          static_cast<Eigen::Index>(k), static_cast<Eigen::Index>(i));
        if (count > 0) {
          fn(static_cast<double>(i) * scale,
             count,
             static_cast<Eigen::Index>(k) * static_cast<Eigen::Index>(p) +
               static_cast<Eigen::Index>(i));
        }
      }
      scale *= static_cast<double>(m);
    }
  }

public:
  /** Points per correlator level */
  unsigned int p = 0;
  /** Averaging factor between consecutive levels; p mod m must be 0 */
  unsigned int m = 0;

  /** Constructor */
  explicit BatchedCorrelator(size_t numSignals = 1,
                             unsigned int numcorrin = 32,
                             unsigned int pin = 16,
                             unsigned int min = 2);

  /** Set dimensions and reset accumulated state */
  void setsize(size_t numSignals,
               unsigned int numcorrin = 32,
               unsigned int pin = 16,
               unsigned int min = 2);

  /** Reset accumulated state while keeping current dimensions */
  void reset();

  /** Add a single synchronized observation vector of length numSignals */
  void add(const Eigen::Ref<const Eigen::VectorXd>& values);

  /** Add a batch of observations of shape (nSteps, numSignals) */
  void addBatch(const Eigen::Ref<const MatrixXdRowMajor>& values);

  /** Lag times and correlation matrix of shape (nLags, numSignals) */
  struct Result
  {
    Eigen::VectorXd times;
    MatrixXdRowMajor correlation;
  };

  /**
   * @brief Evaluate per-signal correlation functions for all populated lags.
   *
   * @param subtractSquaredMean Subtract each signal's squared sample mean
   * <A_s>^2 from its correlation curve.
   */
  [[nodiscard]] Result evaluate(bool subtractSquaredMean = false) const;

  /**
   * @brief Evaluate the ensemble mean correlation across all signals at each
   * populated lag.
   *
   * @param subtractSquaredMean Subtract each signal's squared sample mean
   * <A_s>^2 before averaging across signals.
   */
  [[nodiscard]] Correlator::Result evaluateMean(
    bool subtractSquaredMean = false) const;

  /** Return the lag times of all populated lags */
  [[nodiscard]] Eigen::VectorXd getTimes() const;

  /** Return correlation matrix of shape (nLags, numSignals) */
  [[nodiscard]] MatrixXdRowMajor getCorrelation() const
  {
    return this->evaluate().correlation;
  }

  /** Number of synchronized signals configured */
  [[nodiscard]] size_t getNumSignals() const { return numSignals; }

  /** Number of correlator levels configured */
  [[nodiscard]] unsigned int getNumCorrelators() const
  {
    return numcorrelators;
  }

  /** Total number of samples added at level 0 */
  [[nodiscard]] unsigned long int getNumSamples() const;

  /** Running sample mean per signal at level 0 */
  [[nodiscard]] Eigen::VectorXd getMeans() const;

#ifdef CEREALIZABLE
  static BatchedCorrelator fromString(const std::string& in)
  {
    BatchedCorrelator c;
    pylimer_tools::utils::deserializeFromString(c, in);
    return c;
  }
#endif

  /** Serialize this object */
  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(numSignals,
       numcorrelators,
       dmin,
       length,
       kmax,
       shift,
       correlation,
       accumulator,
       accval,
       naccumulator,
       insertindex,
       ncorrelation,
       slotPopulated,
       p,
       m);
  }
};

} // namespace pylimer_tools::calc
#endif
