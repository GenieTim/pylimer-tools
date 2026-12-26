#ifndef OUTPUT_SUPPORTING_SIM_H
#define OUTPUT_SUPPORTING_SIM_H

#include "../calc/Correlator.h"
#include "../utils/CerealUtils.h"
#include "../utils/VectorUtils.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#ifdef CEREALIZABLE
#include <cereal/types/polymorphic.hpp>
#endif

namespace pylimer_tools::sim {

#define COMPUTED_INT_VALUES                                                    \
  X(STEP, "Step")                                                              \
  X(NUM_SHIFT, "numShift")                                                     \
  X(NUM_RELOC, "numReloc")                                                     \
  X(NUM_ATOMS, "numAtoms")                                                     \
  X(NUM_EXTRA_ATOMS, "numExtraAtoms")                                          \
  X(NUM_BONDS, "numBonds")                                                     \
  X(NUM_EXTRA_BONDS, "numExtraBonds")                                          \
  X(NUM_BONDS_TO_FORM, "numBondsToForm")

#define NUM_COMPUTABLE_INT_VALUES 8

/**
 * @brief Integer quantities that can be computed and output by a simulation.
 */
enum class ComputedIntValues
{
#define X(name, str) name,
  COMPUTED_INT_VALUES
#undef X
};

inline constexpr std::array<std::string_view, NUM_COMPUTABLE_INT_VALUES>
  ComputedIntValuesNames = {
#define X(name, str) str,
    COMPUTED_INT_VALUES
#undef X
  };

#define COMPUTED_DOUBLE_VALUES                                                 \
  X(TIMESTEP, "TimeStep")                                                      \
  X(TIME, "Time")                                                              \
  X(VOLUME, "Volume")                                                          \
  X(PRESSURE, "Pressure")                                                      \
  X(TEMPERATURE, "Temperature")                                                \
  X(STRESS_XX, "Stress[0,0]")                                                  \
  X(STRESS_YY, "Stress[1,1]")                                                  \
  X(STRESS_ZZ, "Stress[2,2]")                                                  \
  X(STRESS_XY, "Stress[0,1]")                                                  \
  X(STRESS_YZ, "Stress[1,2]")                                                  \
  X(STRESS_XZ, "Stress[0,2]")                                                  \
  X(STRESS_NXY, "Stress[0,0]-Stress[1,1]")                                     \
  X(STRESS_NYZ, "Stress[1,1]-Stress[2,2]")                                     \
  X(STRESS_NXZ, "Stress[0,0]-Stress[2,2]")                                     \
  X(GAMMA, "Gamma")                                                            \
  X(RESIDUAL, "Residual")                                                      \
  X(MEAN_B, "<b>")                                                             \
  X(MAX_B, "max(b)")                                                           \
  X(MSD, "MSD")

#define NUM_COMPUTABLE_DOUBLE_VALUES 19

/**
 * @brief Floating-point quantities that can be computed and output by a
 * simulation.
 *
 * Stress and pressure quantities (`PRESSURE`, `STRESS_XX`, `STRESS_YY`,
 * `STRESS_ZZ`, `STRESS_XY`, `STRESS_YZ`, `STRESS_XZ`, `STRESS_NXY`,
 * `STRESS_NYZ`, `STRESS_NXZ`) are derived from `getStressTensor()`, with
 * `PRESSURE` equal to \f$\frac{1}{3}\operatorname{tr}(\mathbf{S})\f$ and normal
 * stress differences `S[i,i] - S[j,j]`. Note the simulator sign conventions:
 * `DPDSimulator` returns the LAMMPS pressure tensor \f$\mathbf{P} =
 * -\boldsymbol{\sigma}\f$ (positive in compression, negative in tension),
 * whereas `MEHPSimulator` returns the Cauchy virial stress
 * \f$+\boldsymbol{\sigma}\f$ (positive in tension).
 */
enum class ComputedDoubleValues
{
#define X(name, str) name,
  COMPUTED_DOUBLE_VALUES
#undef X
};

inline constexpr std::array<std::string_view, NUM_COMPUTABLE_DOUBLE_VALUES>
  ComputedDoubleValuesNames = {
#define X(name, str) str,
    COMPUTED_DOUBLE_VALUES
#undef X
  };

constexpr size_t
toIndex(const ComputedIntValues val)
{
  return static_cast<size_t>(val);
}

constexpr size_t
toIndex(const ComputedDoubleValues val)
{
  return static_cast<size_t>(val);
}

struct OutputConfiguration
{
  std::vector<ComputedIntValues> intValues = {};
  std::vector<ComputedDoubleValues> doubleValues = {};
  /**
   * @brief Output file path, or `""` / `"stdio"` to write to `std::cout`.
   */
  std::string filename = "";
  int outputEvery = 10;
  /**
   * @brief use every: for autocorrelation/averaging, how often to include
   * values
   */
  int useEvery = 1;
  /**
   * @brief Whether to append to the file or truncate it
   *
   * This does not need to be persisted, as when restarting, the output will
   * append anyway.
   */
  bool append = false;

  OutputConfiguration() {}

  template<class Archive>
  void serialize(Archive& ar)
  {
    ar(intValues, doubleValues, filename, outputEvery, useEvery);
  }
};

class OutputSupportingSimulation
{
protected:
  ////////////////////////////////////////////////////////////////
  // output configurations
  std::vector<OutputConfiguration> outputConfigs = {};
  std::vector<OutputConfiguration> outputAverageConfigs = {};
  std::vector<OutputConfiguration> outputAutoCorrelationConfigs = {};
  ////////////////////////////////////////////////////////////////
  // restart configurations
  int outputRestartEvery = 0;
  std::string restartOutputFile = "";
  ////////////////////////////////////////////////////////////////
  // output speedups
  std::array<int, NUM_COMPUTABLE_DOUBLE_VALUES> doubleValueRequiredEvery;
  std::array<int, NUM_COMPUTABLE_INT_VALUES> intValueRequiredEvery;
  int requireStressTensorEvery = 0;
  int requireBondLenEvery = 0;
  std::string outputBuffer = "";
  bool doAverage = false;
  ////////////////////////////////////////////////////////////////
  // output streams
  std::vector<std::shared_ptr<std::ostream>> outputStreams = {};
  std::vector<int> outputFileStreams = {};
  ////////////////////////////////////////////////////////////////
  // computation state
  std::vector<pylimer_tools::calc::Correlator> autocorrelators = {};
  std::vector<Eigen::ArrayXi> msdMeasuredIndices = {};
  std::vector<Eigen::VectorXd> msdOrigins = {};
  std::vector<size_t> msdOriginTimesteps = {};
  // sums of the sampled values, and the number of samples per average config,
  // since the last output of that config
  std::vector<double> runningAverages = {};
  std::vector<long int> averageSampleCounts = {};

  /**
   * @brief Open all files required for output
   *
   */
  void prepareAllOutputs();

  /**
   * @brief Close all files required for output
   *
   */
  void closeAllOutputs();

  /**
   * @brief RAII guard that opens all configured output streams on construction
   *        and flushes/closes them on scope exit (including exception unwind).
   */
  class ScopedOutputSession
  {
  public:
    explicit ScopedOutputSession(OutputSupportingSimulation& sim)
      : sim_(sim)
    {
      this->sim_.prepareAllOutputs();
    }
    ~ScopedOutputSession() { this->sim_.closeAllOutputs(); }
    ScopedOutputSession(const ScopedOutputSession&) = delete;
    ScopedOutputSession& operator=(const ScopedOutputSession&) = delete;

  private:
    OutputSupportingSimulation& sim_;
  };

  int openFilesOutputHeader(const std::vector<OutputConfiguration>& configs,
                            const std::string& prefix = "",
                            size_t streamIdx = 0);

  inline bool requiresDEvaluation(const ComputedDoubleValues val,
                                  const long int currentStep) const
  {
    const bool requiresEval =
      (this->doubleValueRequiredEvery[toIndex(val)] > 0) &&
      ((currentStep % this->doubleValueRequiredEvery[toIndex(val)]) == 0);
    // if (requiresEval) {
    //   std::cout << "Requiring evaluating " <<
    //   ComputedDoubleValuesNames[toIndex(val)]
    //             << " at step " << currentStep << std::endl;
    // }
    return requiresEval;
  }

  inline bool requiresIEvaluation(const ComputedIntValues val,
                                  const long int currentStep) const
  {
    return (this->intValueRequiredEvery[toIndex(val)] > 0) &&
           ((currentStep % this->intValueRequiredEvery[toIndex(val)]) == 0);
  }

  /**
   * @brief Check whether any configured output or restart file is due at the
   * given simulation step.
   */
  bool needsOutputAtStep(const long int step) const
  {
    if (!this->hasOutputsOrRestart()) {
      return false;
    }
    if (this->needsFullStateAtStep(step)) {
      return true;
    }
    for (const OutputConfiguration& oc : this->outputConfigs) {
      if (oc.outputEvery > 0 && (step % oc.outputEvery) == 0) {
        return true;
      }
    }
    const auto sampledOrOutputAt = [step](const OutputConfiguration& oc) {
      return (oc.useEvery > 0 && (step % oc.useEvery) == 0) ||
             (oc.outputEvery > 0 && (step % oc.outputEvery) == 0);
    };
    return std::any_of(this->outputAverageConfigs.begin(),
                       this->outputAverageConfigs.end(),
                       sampledOrOutputAt) ||
           std::any_of(this->outputAutoCorrelationConfigs.begin(),
                       this->outputAutoCorrelationConfigs.end(),
                       sampledOrOutputAt);
  }

  /**
   * @brief Check whether particle coordinates are required on the host at the
   * given simulation step (for restart, bond lengths, or MSD outputs).
   */
  bool needsCoordinatesAtStep(const long int step) const
  {
    if (this->needsFullStateAtStep(step)) {
      return true;
    }
    if (this->requireBondLenEvery > 0 &&
        (step % this->requireBondLenEvery) == 0) {
      return true;
    }
    return this->requiresDEvaluation(ComputedDoubleValues::MSD, step);
  }

  /**
   * @brief Check whether the full simulation state is required on the host at
   * the given simulation step (for restart output).
   */
  bool needsFullStateAtStep(const long int step) const
  {
    return this->outputRestartEvery > 0 &&
           (step % this->outputRestartEvery) == 0;
  }

  /**
   * @brief Iterate all possible output configurations, handle them
   *
   * @param currentStep
   */
  void handleOutput(const long int currentStep);

  // static OutputSupportingSimulation readRestartFile(std::string filename)
  // {
  //   throw std::runtime_error(
  //     "Cannot read restart file on abstract base class.");
  // };

  /**
   * @brief Output the passed values
   *
   * @param oc
   * @param intValues
   * @param doubleValues
   * @param streamIdx
   */
  void doOutputValues(
    const OutputConfiguration& oc,
    const std::array<long int, NUM_COMPUTABLE_INT_VALUES>& intValues,
    const std::array<double, NUM_COMPUTABLE_DOUBLE_VALUES>& doubleValues,
    const size_t streamIdx = 0);

  /**
   * @brief Recompute how often each quantity is needed across all configured
   * step, average, and autocorrelation outputs.
   */
  void updateValuesRequiredEvery();

  /**
   * @brief Count total number of scalar running averages required across all
   * configured average outputs, accounting for multi-origin MSD columns.
   *
   * @param configs
   * @return size_t
   */
  size_t countRequiredAverages(
    const std::vector<OutputConfiguration>& configs) const;

public:
  virtual ~OutputSupportingSimulation() = default;

  OutputSupportingSimulation()
  {
    this->doubleValueRequiredEvery.fill(0);
    this->intValueRequiredEvery.fill(0);
    this->outputBuffer.reserve(600);
  }

  bool hasOutputs() const
  {
    return !outputConfigs.empty() || !outputAverageConfigs.empty() ||
           !outputAutoCorrelationConfigs.empty();
  }

  bool hasOutputsOrRestart() const
  {
    return this->hasOutputs() || this->outputRestartEvery > 0;
  }

#ifdef CEREALIZABLE
  virtual void writeRestartFile(const std::string& filename) = 0;
#endif

  /**
   *
   * @param vals the output configurations whose output to validate and truncate
   */
  static void validateAndTruncateOutputFiles(
    const std::vector<OutputConfiguration>& vals);

  /**
   * @brief Configure the simulation to compute and output autocorrelation
   * functions using a multi-tau correlator.
   *
   * @param vals the autocorrelation output configurations
   * @param numcorrin number of multi-tau correlator levels
   * @param pin number of points stored per correlator level
   * @param min averaging/decimation factor between consecutive correlator
   * levels
   */
  void configAutoCorrelatorOutput(const std::vector<OutputConfiguration>& vals,
                                  const unsigned int numcorrin = 32,
                                  const unsigned int pin = 16,
                                  const unsigned int min = 2);

  /**
   * @brief Configure block averages
   *
   * Each output line holds the mean of the values sampled every useEvery
   * steps since the previous output of this configuration (or since it was
   * configured), so a first window shorter than outputEvery is averaged over
   * the samples it actually contains.
   *
   * @param configs the configuration for the output and computation of the
   * averages
   */
  void configAverageOutput(const std::vector<OutputConfiguration>& configs);

  /**
   *
   * @param vals the configuration for the output and computation per step
   */
  void configStepOutput(const std::vector<OutputConfiguration>& vals);

  /**
   *
   * @param outputFile the file-path to which the restart file should be written
   * @param outputEvery how often to write the restart file; 0 disables it
   */
  void configRestartOutput(const std::string& outputFile,
                           const int outputEvery);

#ifdef CEREALIZABLE
  template<class Archive>
  void serialize(Archive& ar, std::uint32_t const version)
  {
    ar(
      // output configurations
      outputConfigs,
      outputAverageConfigs,
      outputAutoCorrelationConfigs);

    ar(
      // restart configurations - meta!
      outputRestartEvery,
      restartOutputFile,
      // output speedups – could also recompute instead ?!?
      doubleValueRequiredEvery,
      intValueRequiredEvery,
      requireStressTensorEvery,
      requireBondLenEvery,
      outputBuffer,
      doAverage,
      // output streams – here, it gets dangerous!
      outputFileStreams,
      // outputStreams,
      // computation state
      autocorrelators,
      msdMeasuredIndices,
      msdOrigins,
      msdOriginTimesteps,
      runningAverages);
    // older versions stored pre-scaled partial sums and no sample counts: with
    // averageSampleCounts left empty, prepareAllOutputs() starts new windows
    if (version > 2) {
      ar(averageSampleCounts);
    }
  }
#endif

  virtual double getCurrentTime(double currentStep) const = 0;
  virtual double getTemperature() const = 0;
  virtual double getGamma() const = 0;
  virtual double getTimestep() const = 0;
  virtual double getVolume() const = 0;
  virtual double getResidual() const = 0;
  virtual Eigen::Matrix3d getStressTensor() const = 0;
  virtual Eigen::VectorXd getBondLengths() const = 0;
  virtual Eigen::VectorXd getCoordinates() const = 0;
  virtual long int getNumRelocations() const = 0;
  virtual long int getNumShifts() const = 0;
  virtual long int getNumBondsToForm() const = 0;
  virtual size_t getNumAtoms() const = 0;
  virtual size_t getNumBonds() const = 0;
  virtual size_t getNumExtraAtoms() const = 0;
  virtual size_t getNumExtraBonds() const = 0;
  virtual size_t getNumParticles() const = 0;
};
}

#ifdef CEREALIZABLE
CEREAL_CLASS_VERSION(pylimer_tools::sim::OutputSupportingSimulation, 3);
#endif
#endif
