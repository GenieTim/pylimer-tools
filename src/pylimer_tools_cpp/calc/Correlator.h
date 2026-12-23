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
#include <string>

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
    // Archives contain the former result buffers (t, f, npcorr); they are
    // derived data and are written empty and ignored when read.
    Eigen::VectorXd unusedTimes;
    Eigen::VectorXd unusedValues;
    unsigned int unusedCount = 0;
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
      unusedTimes,
      unusedValues,
      unusedCount,
      accval);
  }
};

} // namespace pylimer_tools::calc
#endif
