
#pragma once

#include "../utils/StringUtils.h"
#include <atomic>
#include <chrono>
#include <cstdio>
#include <filesystem>
#include <fstream> // std::ifstream
#include <random>
#include <stdexcept>
#include <string>
#include <vector>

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
    const unsigned int randVal = rd();
    constexpr size_t maxAttempts = 10000;
    for (size_t attempt = 0; attempt < maxAttempts; ++attempt) {
      const size_t id = counter.fetch_add(1, std::memory_order_relaxed);
      const std::filesystem::path candidate =
        tempDir / ("pylimer_csv_" + std::to_string(timestamp) + "_" +
                   std::to_string(randVal) + "_" + std::to_string(id) + ".tmp");
      const std::string candidateStr = candidate.string();
      std::FILE* const fp = std::fopen(candidateStr.c_str(), "wx");
      if (fp != nullptr) {
        std::fclose(fp);
        return candidateStr;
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
    std::string currentTempFile;
    int previousLen = -1;
    std::string shortenedLine = "";
    std::vector<std::string> tokenzierResults;
    tokenzierResults.reserve(16);

    while (std::getline(file, line)) {
      // omit comment
      shortenedLine = pylimer_tools::utils::truncateAtFirst(line, "#");
      shortenedLine = pylimer_tools::utils::trim(shortenedLine);
      int newLength =
        pylimer_tools::utils::split(tokenzierResults, shortenedLine, delimiter);
      if (newLength != previousLen ||
          (!tokenzierResults.empty() && tokenzierResults[0] == "Step")) {
        // todo: also check for headers with same length?!?
        previousLen = newLength;
        if (outputFile.is_open()) {
          outputFile.close();
        }
        currentTempFile = makeTempCsvFilePath();
        results.push_back(currentTempFile);
        outputFile.open(currentTempFile);
      }
      outputFile << shortenedLine << "\n";
    }

    if (outputFile.is_open()) {
      outputFile.close();
    }

    return results;
  }
}
}
