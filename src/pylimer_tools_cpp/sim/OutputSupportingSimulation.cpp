#include "OutputSupportingSimulation.h"
#include <array>
#include <charconv>

namespace pylimer_tools::sim {

namespace {
  std::string formatDouble(const double val)
  {
    // 15 significant digits need at most 22 characters, hence cannot fail
    std::array<char, 32> buf{};
    const std::to_chars_result res = std::to_chars(
      buf.data(), buf.data() + buf.size(), val, std::chars_format::general, 15);
    return std::string(buf.data(), res.ptr);
  }
} // namespace

void
OutputSupportingSimulation::prepareAllOutputs()
{
  this->outputStreams.clear();
  this->outputFileStreams.clear();

  // output headers
  std::cout.flush();
  this->openFilesOutputHeader(this->outputConfigs);

  // prepare averages
  const int numAverages = this->openFilesOutputHeader(
    this->outputAverageConfigs, "OutputStep\t", this->outputConfigs.size());
  if (this->runningAverages.size() != static_cast<size_t>(numAverages) ||
      this->averageSampleCounts.size() != this->outputAverageConfigs.size()) {
    // e.g. if startMeasuringMSDForAtoms was called after configAverageOutput,
    // or after loading an old restart file: start new averaging windows
    this->runningAverages.assign(static_cast<size_t>(numAverages), 0.0);
    this->averageSampleCounts.assign(this->outputAverageConfigs.size(), 0);
  }
  this->doAverage = numAverages > 0;

  // prepare autocorrelation
  this->openFilesOutputHeader(this->outputAutoCorrelationConfigs,
                              "Step\t",
                              this->outputConfigs.size() +
                                this->outputAverageConfigs.size());
}
void
OutputSupportingSimulation::closeAllOutputs()
{
  // finish up
  std::cout.flush();
  this->outputStreams.clear();
  this->outputFileStreams.clear();
}
/**
 * @brief Open the specified files, and write the headers
 *
 * @param configs
 * @return int
 */
int
OutputSupportingSimulation::openFilesOutputHeader(
  const std::vector<OutputConfiguration>& configs,
  const std::string& prefix,
  size_t streamIdx)
{
  INVALIDARG_EXP_IFN(streamIdx == this->outputStreams.size(),
                     "The stream idx " + std::to_string(streamIdx) +
                       " hints at an invalid state.");
  size_t numComputes = 0;
  this->outputStreams.reserve(streamIdx + configs.size());
  std::string thisFileOutputBuffer = "";
  thisFileOutputBuffer.reserve(80 * 20);
  for (const OutputConfiguration& oc : configs) {
    bool shouldWriteHeader = true;
    if (oc.filename != "" && oc.filename != "stdio") {
      // always append, as the truncation happened already
      // (`this->validateAndTruncateOutputFiles`)
      const auto fileStream = std::make_shared<std::ofstream>(
        oc.filename, std::ios::out | std::ios::app);
      RUNTIME_EXP_IFN(fileStream->is_open(),
                      "The file " + oc.filename + " could not be opened.");
      fileStream->seekp(0, std::ios::end);
      shouldWriteHeader = (fileStream->tellp() <= 0);
      this->outputStreams.push_back(fileStream);
      this->outputFileStreams.push_back(static_cast<int>(streamIdx));
    } else {
      this->outputStreams.push_back(
        std::shared_ptr<std::ostream>(&std::cout, [](void*) {}));
    }

    thisFileOutputBuffer = prefix;

    for (const ComputedIntValues val : oc.intValues) {
      switch (val) {
        default:
          numComputes += 1;
          thisFileOutputBuffer += ComputedIntValuesNames[toIndex(val)] + "\t";
      }
    }
    for (const ComputedDoubleValues val : oc.doubleValues) {
      switch (val) {
        case ComputedDoubleValues::MSD:
          RUNTIME_EXP_IFN(this->msdOrigins.size() ==
                            this->msdOriginTimesteps.size(),
                          "MSD origins and origin timesteps are out of sync.");
          for (size_t i = 0; i < this->msdOrigins.size(); ++i) {
            thisFileOutputBuffer +=
              "MSD" + std::to_string(i) + "_" +
              std::to_string(this->msdOriginTimesteps[i]) + "\t";
          }
          numComputes += this->msdOrigins.size();
          break;
        default:
          numComputes += 1;
          thisFileOutputBuffer +=
            ComputedDoubleValuesNames[toIndex(val)] + "\t";
      }
    }

    if (shouldWriteHeader) {
      if (!thisFileOutputBuffer.empty()) {
        thisFileOutputBuffer.pop_back(); // remove trailing tab
      }

      (*this->outputStreams[streamIdx]) << thisFileOutputBuffer << std::endl;
    }
    streamIdx += 1;
    thisFileOutputBuffer.clear();
  }
  return static_cast<int>(numComputes);
}
void
OutputSupportingSimulation::handleOutput(const long int currentStep)
{
  if (!this->hasOutputsOrRestart()) {
    return;
  }

  // "lazily" compute the values we need, others less lazily when they are
  // computationally inexpensive
  const std::array<long int, NUM_COMPUTABLE_INT_VALUES> intvalues = {
    currentStep,
    this->requiresIEvaluation(ComputedIntValues::NUM_SHIFT, currentStep)
      ? this->getNumShifts()
      : 0,
    this->requiresIEvaluation(ComputedIntValues::NUM_RELOC, currentStep)
      ? this->getNumRelocations()
      : 0,
    this->requiresIEvaluation(ComputedIntValues::NUM_ATOMS, currentStep)
      ? static_cast<long int>(this->getNumAtoms())
      : 0,
    this->requiresIEvaluation(ComputedIntValues::NUM_EXTRA_ATOMS, currentStep)
      ? static_cast<long int>(this->getNumExtraAtoms())
      : 0,
    this->requiresIEvaluation(ComputedIntValues::NUM_BONDS, currentStep)
      ? static_cast<long int>(this->getNumBonds())
      : 0,
    this->requiresIEvaluation(ComputedIntValues::NUM_EXTRA_BONDS, currentStep)
      ? static_cast<long int>(this->getNumExtraBonds())
      : 0,
    this->requiresIEvaluation(ComputedIntValues::NUM_BONDS_TO_FORM, currentStep)
      ? this->getNumBondsToForm()
      : 0,
  };

  const Eigen::Matrix3d stressTensor =
    ((this->requireStressTensorEvery > 0) &&
     (currentStep % this->requireStressTensorEvery) == 0)
      ? this->getStressTensor()
      : Eigen::Matrix3d::Zero();
  const double pressure = stressTensor.trace() / 3.;
  const bool evalBondLengths = (this->requireBondLenEvery > 0) &&
                               ((currentStep % this->requireBondLenEvery) == 0);
  const Eigen::VectorXd bondLengths =
    evalBondLengths ? this->getBondLengths() : Eigen::VectorXd();

  // assemble all computed values into an easy-to-access array
  const std::array<double, NUM_COMPUTABLE_DOUBLE_VALUES> doublevalues = {
    { this->getTimestep(),
      this->requiresDEvaluation(ComputedDoubleValues::TIME, currentStep)
        ? this->getCurrentTime(static_cast<double>(currentStep))
        : 0.,
      this->requiresDEvaluation(ComputedDoubleValues::VOLUME, currentStep)
        ? this->getVolume()
        : 0.,
      pressure, // + kineticPressureTerm,
      this->requiresDEvaluation(ComputedDoubleValues::TEMPERATURE, currentStep)
        ? this->getTemperature()
        : 0.,
      stressTensor(0, 0),
      stressTensor(1, 1),
      stressTensor(2, 2),
      stressTensor(0, 1),
      stressTensor(1, 2),
      stressTensor(0, 2),
      stressTensor(0, 0) - stressTensor(1, 1),
      stressTensor(1, 1) - stressTensor(2, 2),
      stressTensor(0, 0) - stressTensor(2, 2),
      this->requiresDEvaluation(ComputedDoubleValues::GAMMA, currentStep)
        ? this->getGamma()
        : 0.,
      this->requiresDEvaluation(ComputedDoubleValues::RESIDUAL, currentStep)
        ? this->getResidual()
        : 0.,
      (this->requiresDEvaluation(ComputedDoubleValues::MEAN_B, currentStep) &&
       bondLengths.size() > 0)
        ? bondLengths.mean()
        : 0.0,
      (this->requiresDEvaluation(ComputedDoubleValues::MAX_B, currentStep) &&
       bondLengths.size() > 0)
        ? bondLengths.maxCoeff()
        : 0.0,
      0. }
  };
  size_t streamIdx = 0;
  for (streamIdx = 0; streamIdx < this->outputConfigs.size(); ++streamIdx) {
    if (currentStep % this->outputConfigs[streamIdx].outputEvery == 0) {
      this->doOutputValues(
        this->outputConfigs[streamIdx], intvalues, doublevalues, streamIdx);
      outputBuffer.clear();
    }
  }

  // compute averages
  if (doAverage) {
    bool hasCoordinates = false;
    Eigen::VectorXd relCoords;
    size_t averagesIdx = 0;
    for (size_t configIdx = 0; configIdx < this->outputAverageConfigs.size();
         ++configIdx) {
      const OutputConfiguration& oc = this->outputAverageConfigs[configIdx];
      const size_t previousAverageIdx = averagesIdx;
      if ((currentStep % oc.useEvery) == 0) {
        this->averageSampleCounts[configIdx] += 1;
        for (const ComputedIntValues val : oc.intValues) {
          RUNTIME_EXP_IFN(averagesIdx < this->runningAverages.size(),
                          "Running averages buffer is out of sync.");
          switch (val) {
            default:
              runningAverages[averagesIdx] +=
                static_cast<double>(intvalues[toIndex(val)]);
              averagesIdx += 1;
              break;
          }
        }
        for (const ComputedDoubleValues val : oc.doubleValues) {
          switch (val) {
            case ComputedDoubleValues::MSD:
              RUNTIME_EXP_IFN(
                this->msdOrigins.size() == this->msdMeasuredIndices.size(),
                "MSD origins and measured indices are out of sync.");
              if (!this->msdMeasuredIndices.empty()) {
                RUNTIME_EXP_IFN(
                  averagesIdx + this->msdMeasuredIndices.size() <=
                    this->runningAverages.size(),
                  "Running averages buffer is out of sync with MSD origins.");
                if (!hasCoordinates) {
                  relCoords = this->getCoordinates();
                  hasCoordinates = true;
                }
                for (size_t msdIdx = 0;
                     msdIdx < this->msdMeasuredIndices.size();
                     ++msdIdx) {
                  assert(this->msdOrigins[msdIdx].size() ==
                         this->msdMeasuredIndices[msdIdx].size());
                  const double result =
                    (this->msdOrigins[msdIdx] -
                     relCoords(this->msdMeasuredIndices[msdIdx]))
                      .squaredNorm() /
                    (static_cast<double>(
                       this->msdMeasuredIndices[msdIdx].size()) /
                     3.);
                  runningAverages[averagesIdx + msdIdx] += result;
                }
                averagesIdx += this->msdMeasuredIndices.size();
              }
              break;
            default:
              RUNTIME_EXP_IFN(averagesIdx < this->runningAverages.size(),
                              "Running averages buffer is out of sync.");
              runningAverages[averagesIdx] += doublevalues[toIndex(val)];
              averagesIdx += 1;
              break;
          }
        }
      } else {
        averagesIdx += oc.intValues.size();
        for (const ComputedDoubleValues val : oc.doubleValues) {
          averagesIdx +=
            (val == ComputedDoubleValues::MSD) ? this->msdOrigins.size() : 1;
        }
      }

      // check (and if, output) averages
      if (currentStep % oc.outputEvery == 0) {
        // output & start again
        assert(streamIdx < this->outputStreams.size());
        outputBuffer +=
          std::to_string(intvalues[toIndex(ComputedIntValues::STEP)]);
        // a window may hold fewer than outputEvery / useEvery samples, e.g.
        // if the averaging was configured in the middle of a run
        const double numSamples =
          static_cast<double>(this->averageSampleCounts[configIdx]);
        for (size_t i = previousAverageIdx; i < averagesIdx; ++i) {
          outputBuffer += "\t" + formatDouble(runningAverages[i] / numSamples);
          runningAverages[i] = 0.;
        }
        this->averageSampleCounts[configIdx] = 0;
        (*(this->outputStreams[streamIdx])) << outputBuffer << std::endl;
        outputBuffer.clear();
      }

      streamIdx += 1;
    }
  }

  // do autocorrelation
  streamIdx = this->outputConfigs.size() + this->outputAverageConfigs.size();
  size_t autocorrelator_idx = 0;
  for (const OutputConfiguration& oc : this->outputAutoCorrelationConfigs) {
    const size_t autocorrelator_idx_before = autocorrelator_idx;
    if ((currentStep % oc.useEvery) == 0) {
      for (const ComputedDoubleValues cv : oc.doubleValues) {
        assert(autocorrelator_idx < this->autocorrelators.size());
        RUNTIME_EXP_IFN(std::isfinite(doublevalues[toIndex(cv)]),
                        "Expect output quantities to be finite, found " +
                          formatDouble(doublevalues[toIndex(cv)]) +
                          " for property " +
                          ComputedDoubleValuesNames[toIndex(cv)] + ".");
        this->autocorrelators[autocorrelator_idx].add(
          doublevalues[toIndex(cv)]);
        autocorrelator_idx += 1;
      }
    } else {
      autocorrelator_idx += oc.doubleValues.size();
    }
    if (currentStep % oc.outputEvery == 0 && !oc.doubleValues.empty()) {
      assert(streamIdx < this->outputStreams.size());
      outputBuffer +=
        "# TimeStep " +
        std::to_string(intvalues[toIndex(ComputedIntValues::STEP)]) + "\n";
      std::vector<pylimer_tools::calc::Correlator::Result> results;
      results.reserve(oc.doubleValues.size());
      for (size_t offset = 0; offset < oc.doubleValues.size(); ++offset) {
        results.push_back(
          this->autocorrelators[autocorrelator_idx_before + offset].evaluate());
        RUNTIME_EXP_IFN(results.back().times.size() ==
                          results.front().times.size(),
                        "Autocorrelation states are inconsistent.");
      }
      const Eigen::Index nrOfLags = results.front().times.size();
      RUNTIME_EXP_IFN(nrOfLags > 0, "Expected more than 0 correlator results.");

      for (Eigen::Index output_idx = 0; output_idx < nrOfLags; ++output_idx) {
        outputBuffer += formatDouble(results.front().times[output_idx] *
                                     static_cast<double>(oc.useEvery));
        for (const pylimer_tools::calc::Correlator::Result& result : results) {
          outputBuffer += "\t" + formatDouble(result.correlation[output_idx]);
        }
        outputBuffer += "\n";
      }
      (*(this->outputStreams[streamIdx])) << outputBuffer << std::flush;
      outputBuffer.clear();
    }

    streamIdx += 1;
  }

  // potentially write restart file
#ifdef CEREALIZABLE
  if (this->outputRestartEvery > 0 &&
      currentStep % this->outputRestartEvery == 0) {
    this->writeRestartFile(this->restartOutputFile);
  }
#endif

  if (currentStep % 50 == 0) {
    std::flush(std::cout);
  }
}
void
OutputSupportingSimulation::doOutputValues(
  const OutputConfiguration& oc,
  const std::array<long int, NUM_COMPUTABLE_INT_VALUES>& intValues,
  const std::array<double, NUM_COMPUTABLE_DOUBLE_VALUES>& doubleValues,
  const size_t streamIdx)
{
  assert(streamIdx < this->outputStreams.size());
  assert(doubleValues.size() == NUM_COMPUTABLE_DOUBLE_VALUES);
  for (const ComputedIntValues val : oc.intValues) {
    RUNTIME_EXP_IFN(std::isfinite(static_cast<double>(intValues[toIndex(val)])),
                    "Expect output quantities to be finite, found " +
                      std::to_string(intValues[toIndex(val)]) +
                      " for property " + ComputedIntValuesNames[toIndex(val)] +
                      ".");
    switch (val) {
      default:
        outputBuffer += std::to_string(intValues[toIndex(val)]) + "\t";
    }
  }
  for (const ComputedDoubleValues val : oc.doubleValues) {
    RUNTIME_EXP_IFN(std::isfinite(doubleValues[toIndex(val)]),
                    "Expect output quantities to be finite, found " +
                      formatDouble(doubleValues[toIndex(val)]) +
                      " for property " +
                      ComputedDoubleValuesNames[toIndex(val)] + ".");
    switch (val) {
      case ComputedDoubleValues::MSD: {
        // compute MSD
        if (!this->msdMeasuredIndices.empty()) {
          const Eigen::VectorXd relCoords = this->getCoordinates();
          for (size_t msdIdx = 0; msdIdx < this->msdMeasuredIndices.size();
               ++msdIdx) {
            assert(this->msdOrigins.size() > msdIdx);
            assert(this->msdOrigins[msdIdx].size() ==
                   this->msdMeasuredIndices[msdIdx].size());
            assert(relCoords.size() >
                   this->msdMeasuredIndices[msdIdx].maxCoeff());
            const Eigen::ArrayXi& nIndices = this->msdMeasuredIndices[msdIdx];
            assert(nIndices.size() > 0);
            assert(nIndices.size() == this->msdOrigins[msdIdx].size());
            assert(nIndices.minCoeff() >= 0 &&
                   nIndices.maxCoeff() < relCoords.size());
            const double result =
              (this->msdOrigins[msdIdx] - relCoords(nIndices)).squaredNorm() /
              (static_cast<double>(this->msdMeasuredIndices[msdIdx].size()) /
               3.);
            outputBuffer += formatDouble(result) + "\t";
          }
        }
        break;
      }
      default:
        outputBuffer += //"(" + std::to_string(toIndex(val)) + ")" +
          formatDouble(doubleValues[toIndex(val)]) + "\t";
    }
  }
  if (!outputBuffer.empty()) {
    outputBuffer.pop_back(); // remove last "\t"
    outputBuffer += "\n";
    // output the buffer, clear it
    (*(this->outputStreams[streamIdx])) << outputBuffer;
    outputBuffer.clear();
  }
}
void
OutputSupportingSimulation::updateValuesRequiredEvery()
{
  this->doubleValueRequiredEvery.fill(0);
  this->intValueRequiredEvery.fill(0);
  this->requireStressTensorEvery = 0;
  this->requireBondLenEvery = 0;

  const std::array<const std::vector<OutputConfiguration>*, 3> allConfigSets = {
    &this->outputConfigs,
    &this->outputAverageConfigs,
    &this->outputAutoCorrelationConfigs
  };
  for (const std::vector<OutputConfiguration>* const configSet :
       allConfigSets) {
    for (const OutputConfiguration& c : *configSet) {
      for (const ComputedDoubleValues v : c.doubleValues) {
        const size_t idx = toIndex(v);
        if (this->doubleValueRequiredEvery[idx] == 0) {
          this->doubleValueRequiredEvery[idx] = c.useEvery;
        } else {
          this->doubleValueRequiredEvery[idx] =
            std::gcd(c.useEvery, this->doubleValueRequiredEvery[idx]);
        }
      }
      for (const ComputedIntValues i : c.intValues) {
        const size_t idx = toIndex(i);
        if (this->intValueRequiredEvery[idx] == 0) {
          this->intValueRequiredEvery[idx] = c.useEvery;
        } else {
          this->intValueRequiredEvery[idx] =
            std::gcd(c.useEvery, this->intValueRequiredEvery[idx]);
        }
      }
    }
  }
  const std::array<ComputedDoubleValues, 10> stressTensorRequiringValues = {
    ComputedDoubleValues::STRESS_XX,  ComputedDoubleValues::STRESS_YY,
    ComputedDoubleValues::STRESS_ZZ,  ComputedDoubleValues::STRESS_XY,
    ComputedDoubleValues::STRESS_YZ,  ComputedDoubleValues::STRESS_XZ,
    ComputedDoubleValues::STRESS_NXY, ComputedDoubleValues::STRESS_NYZ,
    ComputedDoubleValues::STRESS_NXZ, ComputedDoubleValues::PRESSURE
  };
  for (const ComputedDoubleValues v : stressTensorRequiringValues) {
    const int reqEvery = this->doubleValueRequiredEvery[toIndex(v)];
    if (this->requireStressTensorEvery == 0) {
      this->requireStressTensorEvery = reqEvery;
    } else {
      this->requireStressTensorEvery =
        std::gcd(this->requireStressTensorEvery, reqEvery);
    }
  }
  // similarly for the bond length
  this->requireBondLenEvery = std::gcd(
    this->doubleValueRequiredEvery[toIndex(ComputedDoubleValues::MAX_B)],
    this->doubleValueRequiredEvery[toIndex(ComputedDoubleValues::MEAN_B)]);
}
size_t
OutputSupportingSimulation::countRequiredAverages(
  const std::vector<OutputConfiguration>& configs) const
{
  size_t numAverages = 0;
  for (const OutputConfiguration& c : configs) {
    numAverages += c.intValues.size();
    for (const ComputedDoubleValues v : c.doubleValues) {
      numAverages +=
        (v == ComputedDoubleValues::MSD) ? this->msdOrigins.size() : 1;
    }
  }
  return numAverages;
}
void
OutputSupportingSimulation::validateAndTruncateOutputFiles(
  const std::vector<OutputConfiguration>& vals)
{
  for (size_t i = 0; i < vals.size(); ++i) {
    if (!vals[i].filename.empty() && vals[i].filename != "stdio") {
      // empty the file
      std::ofstream file;
      file.open(vals[i].filename.c_str(),
                std::ofstream::out |
                  (vals[i].append ? std::ofstream::app : std::ofstream::trunc));
      if (!file.is_open() || file.fail()) {
        file.close();
        throw std::invalid_argument("The file " + vals[i].filename +
                                    " could not be opened.");
      }
      file.close();
    }
  }
}
void
OutputSupportingSimulation::configAutoCorrelatorOutput(
  const std::vector<OutputConfiguration>& vals,
  const unsigned int numcorrin,
  const unsigned int pin,
  const unsigned int min)
{
  size_t num_values_to_correlate = 0;
  for (size_t i = 0; i < vals.size(); ++i) {
    INVALIDARG_EXP_IFN(vals[i].intValues.size() == 0,
                       "Correlation of integer values is not supported yet.");
    INVALIDARG_EXP_IFN(vals[i].useEvery > 0 && vals[i].outputEvery > 0,
                       "Require useEvery and outputEvery to be positive");
    INVALIDARG_EXP_IFN(vals[i].outputEvery >= vals[i].useEvery,
                       "Require useEvery to be smaller than output every");
    for (const ComputedDoubleValues cv : vals[i].doubleValues) {
      INVALIDARG_EXP_IFN(cv != ComputedDoubleValues::MSD,
                         "Autocorrelation of MSD is not supported.");
    }
    num_values_to_correlate += vals[i].doubleValues.size();
  }
  this->validateAndTruncateOutputFiles(vals);
  this->autocorrelators.clear();
  this->autocorrelators.reserve(num_values_to_correlate);
  this->outputAutoCorrelationConfigs = vals;
  this->updateValuesRequiredEvery();
  for (size_t i = 0; i < num_values_to_correlate; ++i) {
    pylimer_tools::calc::Correlator correlator =
      pylimer_tools::calc::Correlator(numcorrin, pin, min);
    this->autocorrelators.push_back(correlator);
  }
}
void
OutputSupportingSimulation::configAverageOutput(
  const std::vector<OutputConfiguration>& configs)
{
  for (const OutputConfiguration& c : configs) {
    INVALIDARG_EXP_IFN(c.useEvery > 0 && c.outputEvery > 0,
                       "Require useEvery and outputEvery to be positive");
    INVALIDARG_EXP_IFN(c.outputEvery >= c.useEvery,
                       "Require useEvery to be smaller than output every");
    INVALIDARG_EXP_IFN(c.outputEvery % c.useEvery == 0,
                       "Output every must be a multiple of useEvery");
  }

  this->validateAndTruncateOutputFiles(configs);
  this->outputAverageConfigs = configs;
  this->updateValuesRequiredEvery();

  const size_t numAverages = this->countRequiredAverages(configs);
  this->runningAverages = std::vector<double>(numAverages, 0.);
  this->averageSampleCounts.assign(configs.size(), 0);
  this->doAverage = numAverages > 0;
}
void
OutputSupportingSimulation::configStepOutput(
  const std::vector<OutputConfiguration>& vals)
{
  for (size_t i = 0; i < vals.size(); ++i) {
    INVALIDARG_EXP_IFN(vals[i].outputEvery > 0,
                       "Require outputEvery to be positive");
  }

  this->validateAndTruncateOutputFiles(vals);
  this->outputConfigs = vals;
  for (OutputConfiguration& oc : this->outputConfigs) {
    oc.useEvery = oc.outputEvery;
  }
  this->updateValuesRequiredEvery();
}
void
OutputSupportingSimulation::configRestartOutput(const std::string& outputFile,
                                                const int outputEvery)
{
  INVALIDARG_EXP_IFN(outputEvery >= 0,
                     "Require the restart output interval to be positive, or 0 "
                     "to disable restart files.");
  INVALIDARG_EXP_IFN(outputEvery == 0 || !outputFile.empty(),
                     "Require a file name to write restart files to.");
  this->outputRestartEvery = outputEvery;
  this->restartOutputFile = outputFile;
}
}
