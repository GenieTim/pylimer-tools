#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::utils {

template<unsigned int S>
class PerformanceTimer
{

private:
  std::array<std::string, S> sectionNames{};
  std::array<double, S> sectionMean_mus{};
  std::array<double, S> sectionVariance_mus{};
  std::array<uint64_t, S> sectionNumMeasurements{};
  int currentSection = -1;
  std::chrono::time_point<std::chrono::steady_clock> startTime{};

  static constexpr size_t col1width = 30;
  static constexpr size_t col2width = 10;
  static constexpr size_t col3width = 15;
  static constexpr size_t col4width = 15;
  static constexpr size_t col5width = 12;
  static constexpr size_t unitwidth = 5;

  static std::string formatNumberWithUnit(const double value,
                                          const std::string_view unit,
                                          const size_t width,
                                          const bool fixedTwo)
  {
    const size_t numWidth = width - unitwidth - 1;
    const std::string unitStr = std::format("[{}]", unit);
    if (fixedTwo) {
      return std::format(
        "{:>{}.2f} {:<{}}", value, numWidth, unitStr, unitwidth);
    }
    return std::format("{:>{}.5g} {:<{}}", value, numWidth, unitStr, unitwidth);
  }

  static void appendLine(std::string& out)
  {
    out.append(col1width + col2width + col3width + col4width + col5width, '-');
    out.push_back('\n');
  }

  static void appendHeader(std::string& out)
  {
    out += std::format("{:<{}}{:<{}}{:<{}}{:<{}}{:<{}}\n",
                       "Section",
                       col1width,
                       "Num",
                       col2width,
                       "Mean time",
                       col3width,
                       "Std time",
                       col4width,
                       "[%] of total",
                       col5width);
    appendLine(out);
  }

  static std::pair<std::string_view, double> formatTime(const double us_time)
  {
    if (us_time >= 3.6e9) {
      return { "h", 1.0 / 3.6e9 };
    }
    if (us_time >= 1e6) {
      return { "s", 1e-6 };
    }
    if (us_time >= 1e3) {
      return { "ms", 1e-3 };
    }
    if (us_time > 0.0 && us_time < 1.0) {
      return { "ns", 1e3 };
    }
    return { "us", 1.0 };
  }

  void appendSection(std::string& out,
                     const unsigned int idx,
                     const double total) const
  {
    const std::pair<std::string_view, double> timeConversion =
      formatTime(total);
    const std::string_view unit = timeConversion.first;
    const double conversionFactor = timeConversion.second;

    const double sectionTime_mus =
      static_cast<double>(this->sectionNumMeasurements[idx]) *
      this->sectionMean_mus[idx];
    const double pct = (total > 0.0) ? (100.0 * sectionTime_mus / total) : 0.0;

    out += std::format(
      "{:<{}}{:<{}}{}{}{}\n",
      this->sectionNames[idx],
      col1width,
      this->sectionNumMeasurements[idx],
      col2width,
      formatNumberWithUnit(
        this->sectionMean_mus[idx] * conversionFactor, unit, col3width, false),
      formatNumberWithUnit(std::sqrt(this->sectionVariance_mus[idx]) *
                             conversionFactor,
                           unit,
                           col4width,
                           false),
      formatNumberWithUnit(pct, "%", col5width, true));
  }

public:
  /**
   * @brief Set the section name
   *
   * @param idx
   * @param name
   */
  void registerSection(const unsigned int idx, std::string name)
  {
    if (idx >= S) {
      throw std::out_of_range("Section index out of bounds");
    }
    this->sectionNames[idx] = std::move(name);
  }

  /**
   * @brief Set all section names
   *
   * @param sections
   */
  void registerSections(const std::array<std::string_view, S>& sections)
  {
    std::ranges::copy(sections, this->sectionNames.begin());
  }

  /**
   * @brief Switch measurement context to the specified section
   *
   * @param idx
   */
  void section(const unsigned int idx)
  {
    this->stop();
    this->start(idx);
  }

  /**
   * @brief Stop and record the currently running measurement.
   *
   * Does nothing if no measurement is currently running
   */
  void stop()
  {
    if (this->currentSection == -1) {
      // first need to start measurement
      return;
    }
    const std::chrono::time_point<std::chrono::steady_clock> end =
      std::chrono::steady_clock::now();
    const std::chrono::steady_clock::duration duration = end - this->startTime;
    const double usD =
      std::chrono::duration<double, std::micro>(duration).count();
    const size_t secIdx = static_cast<size_t>(this->currentSection);
    const double numMeasurementsBefore =
      static_cast<double>(this->sectionNumMeasurements[secIdx]);
    this->sectionNumMeasurements[secIdx] += 1;
    const double denominator =
      1.0 / static_cast<double>(this->sectionNumMeasurements[secIdx]);
    // record the new variance/standard deviation
    // see e.g.
    // https://math.stackexchange.com/questions/102978/incremental-computation-of-standard-deviation#comment241843_103025
    const double diff = usD - this->sectionMean_mus[secIdx];
    // (a single measurement has no deviation)
    this->sectionVariance_mus[secIdx] =
      numMeasurementsBefore > 0.0
        ? (((numMeasurementsBefore - 1.0) / numMeasurementsBefore) *
           this->sectionVariance_mus[secIdx]) +
            denominator * (diff * diff)
        : 0.0;

    // record the new average microseconds
    this->sectionMean_mus[secIdx] =
      (this->sectionMean_mus[secIdx]) * (numMeasurementsBefore * denominator) +
      usD * denominator;

    this->currentSection = -1;
  }

  /**
   * @brief Start measuring, discarding anything that may have been already
   * started
   *
   * @param sectionIdx the section, if any
   * @throws std::out_of_range if there is no such section
   */
  void start(const unsigned int sectionIdx = 0)
  {
    if (sectionIdx >= S) {
      throw std::out_of_range("Section index out of bounds");
    }
    this->currentSection = static_cast<int>(sectionIdx);
    this->startTime = std::chrono::steady_clock::now();
  }

  /**
   * @brief Output the results of all the measurements
   *
   */
  void output() const
  {
    std::string out;
    out.reserve((S + 5) * (col1width + col2width + col3width + col4width +
                           col5width + 1));
    appendHeader(out);

    double total = 0.0;
    uint64_t numMeasurements = 0;
    for (unsigned int i = 0; i < S; ++i) {
      total += this->sectionMean_mus[i] *
               static_cast<double>(this->sectionNumMeasurements[i]);
      numMeasurements += this->sectionNumMeasurements[i];
    }

    for (unsigned int i = 0; i < S; ++i) {
      this->appendSection(out, i, total);
    }
    appendLine(out);
    out.push_back('\n');

    const std::pair<std::string_view, double> totalTimeConversion =
      formatTime(total);

#ifdef OPENMP_FOUND
    out += std::format("OpenMP: {} threads.\n", omp_get_max_threads());
#endif
    out += std::format("Total: {:.5g} {} for {} measurements.\n",
                       total * totalTimeConversion.second,
                       totalTimeConversion.first,
                       numMeasurements);
    std::cout << out << std::flush;
  }
};
}
