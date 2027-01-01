
#pragma once

#include "../utils/StringUtils.h"
#include <atomic>
#include <cerrno>
#include <chrono>
#include <fcntl.h>
#include <filesystem>
#include <fstream> // std::ifstream
#include <random>
#include <stdexcept>
#include <string>
#include <system_error>
#include <vector>
#ifdef _WIN32
#include <io.h>
#include <sys/stat.h>
#else
#include <unistd.h>
#endif

namespace pylimer_tools {
namespace utils {
  inline std::string makeTempCsvFilePath()
  {
    static std::atomic<size_t> counter{ 0 };
    const std::filesystem::path tempDir =
      std::filesystem::temp_directory_path();
    const long long timestamp =
      std::chrono::steady_clock::now().time_since_epoch().count();
    std::random_device rd;
    std::mt19937 rng(rd());
    constexpr size_t maxAttempts = 10000;
    for (size_t attempt = 0; attempt < maxAttempts; ++attempt) {
      const unsigned int randVal = rng();
      const size_t id = counter.fetch_add(1, std::memory_order_relaxed);
      const std::filesystem::path candidate =
        tempDir / ("pylimer_csv_" + std::to_string(timestamp) + "_" +
                   std::to_string(randVal) + "_" + std::to_string(id) + ".tmp");
      const std::string candidateStr = candidate.string();
#ifdef _WIN32
      const int fd = ::_open(candidateStr.c_str(),
                             _O_CREAT | _O_EXCL | _O_WRONLY,
                             _S_IREAD | _S_IWRITE);
#else
      const int fd =
        ::open(candidateStr.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0600);
#endif
      if (fd >= 0) {
#ifdef _WIN32
        ::_close(fd);
#else
        ::close(fd);
#endif
        return candidateStr;
      }
      if (errno != EEXIST) {
        throw std::runtime_error(
          "Failed to create temporary CSV file '" + candidateStr +
          "': " + std::generic_category().message(errno) + ".");
      }
    }
    throw std::runtime_error(
      "Failed to create unique temporary CSV file after maximum attempts.");
  }

  inline std::vector<std::string> splitCSV(const std::string& filePath,
                                           const std::string& delimiter)
  {
    if (!std::filesystem::exists(filePath)) {
      throw std::invalid_argument("File to read (" + filePath +
                                  ") does not exist.");
    }

    std::vector<std::string> results;

    std::string line;
    std::ifstream file;
    file.open(filePath);

    if (!file.is_open()) {
      throw std::invalid_argument("File to read (" + filePath +
                                  "): failed to open.");
    }

    std::ofstream outputFile;
    // reports any write that failed since the file has been opened
    const auto closeOutputFile = [&outputFile, &results]() {
      if (!outputFile.is_open()) {
        return;
      }
      outputFile.close();
      if (outputFile.fail()) {
        throw std::runtime_error("Failed to write temporary CSV file '" +
                                 results.back() + "'.");
      }
    };

    int previousLen = -1;
    std::string shortenedLine;
    std::vector<std::string> tokenizerResults;
    tokenizerResults.reserve(16);

    try {
      while (std::getline(file, line)) {
        // omit comment
        shortenedLine = pylimer_tools::utils::truncateAtFirst(line, "#");
        shortenedLine = pylimer_tools::utils::trim(shortenedLine);
        const int newLength = pylimer_tools::utils::split(
          tokenizerResults, shortenedLine, delimiter);
        if (newLength != previousLen ||
            (!tokenizerResults.empty() && tokenizerResults[0] == "Step")) {
          // todo: also check for headers with same length?!?
          previousLen = newLength;
          closeOutputFile();
          results.push_back(makeTempCsvFilePath());
          outputFile.open(results.back());
          if (!outputFile.is_open()) {
            throw std::runtime_error("Failed to open temporary CSV file '" +
                                     results.back() + "' for writing.");
          }
        }
        outputFile << shortenedLine << "\n";
      }
      if (file.bad()) {
        throw std::runtime_error("I/O error while reading '" + filePath + "'.");
      }
      closeOutputFile();
    } catch (...) {
      // the caller does not get to know the files, and cannot remove them
      outputFile.close();
      for (const std::string& tempFile : results) {
        std::error_code ignoredError;
        std::filesystem::remove(tempFile, ignoredError);
      }
      throw;
    }

    return results;
  }
}
}
