#pragma once

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>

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
  std::array<int, S> sectionNumMeasurements{};
  int currentSection = -1;
  std::chrono::time_point<std::chrono::steady_clock> startTime{};

  static constexpr int col1width = 30;
  static constexpr int col2width = 10;
  static constexpr int col3width = 15;
  static constexpr int col4width = 15;
  static constexpr int col5width = 12;
  static constexpr int unitwidth = 5;

  template<typename T>
  void printNumberRightWithWidth(std::ostream& out,
                                 T t,
                                 const std::string& unit,
                                 const int width,
                                 const int precision) const
  {
    out << std::right << std::setw(width - unitwidth) << std::setfill(' ')
        << std::setprecision(precision) << t;
    // add unit
    out << std::left << std::setw(unitwidth) << std::setfill(' ')
        << (" [" + unit + "]");
  }

  template<typename T>
  void printLeftWithWidth(std::ostream& out, T t, const int width) const
  {
    out << std::left << std::setw(width) << std::setfill(' ') << t;
  }

  void printLine(std::ostream& out) const
  {
    out << std::left
        << std::setw(col1width + col2width + col3width + col4width + col5width)
        << std::setfill('-') << "-";
    out << '\n';
  }

  void printHeader(std::ostream& out) const
  {
    this->printLeftWithWidth(out, "Section", col1width);
    this->printLeftWithWidth(out, "Num", col2width);
    this->printLeftWithWidth(out, "Mean time", col3width);
    this->printLeftWithWidth(out, "Std time", col4width);
    this->printLeftWithWidth(out, "[%] of total", col5width);
    out << '\n';
    this->printLine(out);
  }

  std::pair<std::string, double> formatTime(const double us_time) const
  {
    std::string unit = "µs";
    double conversionFactor = 1.;
    if (us_time > 1e9) {
      unit = "h";
      conversionFactor = 1. / (1e6 * 60 * 60);
    } else if (us_time > 1e6) {
      unit = "s";
      conversionFactor = 1. / 1e6;
    } else if (us_time > 1e3) {
      unit = "ms";
      conversionFactor = 1. / 1e3;
    }

    return std::make_pair(unit, conversionFactor);
  }

  void printSection(std::ostream& out,
                    const unsigned int idx,
                    const double total) const
  {
    const std::pair<std::string, double> timeConversion =
      this->formatTime(total);
    const std::string unit = timeConversion.first;
    const double conversionFactor = timeConversion.second;

    this->printLeftWithWidth(out, this->sectionNames[idx], this->col1width);
    this->printLeftWithWidth(
      out, this->sectionNumMeasurements[idx], this->col2width);
    this->printNumberRightWithWidth(out,
                                    this->sectionMean_mus[idx] *
                                      conversionFactor,
                                    unit,
                                    this->col3width,
                                    5);
    this->printNumberRightWithWidth(out,
                                    std::sqrt(this->sectionVariance_mus[idx]) *
                                      conversionFactor,
                                    unit,
                                    this->col4width,
                                    5);
    const double sectionTime_mus =
      static_cast<double>(this->sectionNumMeasurements[idx]) *
      this->sectionMean_mus[idx];
    const double pct = (total > 0.0) ? (100.0 * sectionTime_mus / total) : 0.0;
    this->printNumberRightWithWidth(out, pct, "%", this->col5width, 2);
    out << '\n';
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
    this->sectionNames[idx] = name;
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
    const long int us =
      (std::chrono::duration_cast<std::chrono::microseconds>(duration)).count();
    const size_t secIdx = static_cast<size_t>(this->currentSection);
    const double numMeasurementsBefore =
      static_cast<double>(this->sectionNumMeasurements[secIdx]);
    this->sectionNumMeasurements[secIdx] += 1;
    const double denominator =
      1. / static_cast<double>(this->sectionNumMeasurements[secIdx]);
    // record the new variance/standard deviation
    // see e.g.
    // https://math.stackexchange.com/questions/102978/incremental-computation-of-standard-deviation#comment241843_103025
    const double usD = static_cast<double>(us);
    const double diff = usD - this->sectionMean_mus[secIdx];
    // (a single measurement has no deviation)
    this->sectionVariance_mus[secIdx] =
      numMeasurementsBefore > 0
        ? (((numMeasurementsBefore - 1) / (numMeasurementsBefore)) *
           this->sectionVariance_mus[secIdx]) +
            denominator * (diff * diff)
        : 0.;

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
    // format separately: std::cout must not inherit the fill and precision
    std::ostringstream out;
    this->printHeader(out);

    double total = 0.0;
    long int numMeasurements = 0;
    for (unsigned int i = 0; i < S; ++i) {
      total += this->sectionMean_mus[i] *
               static_cast<double>(this->sectionNumMeasurements[i]);
      numMeasurements += this->sectionNumMeasurements[i];
    }

    for (unsigned int i = 0; i < S; ++i) {
      this->printSection(out, i, total);
    }
    this->printLine(out);

    out << "\n";

    const std::pair<std::string, double> totalTimeConversion =
      this->formatTime(total);
    // std::pair<double, std::string> meanTimeConversion =
    // this->formatTime(total/(static_cast<double>(numMeasurements)));

#ifdef OPENMP_FOUND
    out << "OpenMP: " << omp_get_max_threads() << " threads.\n";
#endif
    out << "Total: " << std::setprecision(5)
        << (total * totalTimeConversion.second) << " "
        << totalTimeConversion.first << " for " << numMeasurements
        << " measurements.\n";
    std::cout << out.str() << std::flush;
  }
};
}
