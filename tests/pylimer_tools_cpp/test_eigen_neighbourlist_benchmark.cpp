#include "../../src/pylimer_tools_cpp/entities/EigenNeighbourList.h"
#include "../../src/pylimer_tools_cpp/utils/utilityMacros.h"
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <iostream>
#include <random>
#include <string>
#include <vector>

namespace pe = pylimer_tools::entities;

void
runBenchmarkWithConfig(const double neighbourBinSize = 1.0,
                       const double cutoff = 1.0,
                       const double scalingFactor = 1.0,
                       const double density = 3.,
                       const double scatter = 5.)
{
  const double boxLen = 12.5;
  const pe::Box box = pe::Box(boxLen, boxLen, boxLen);
  const int numAtoms = static_cast<int>(density * box.getVolume());
  std::mt19937 gen(42);
  std::vector<Eigen::VectorXd> stepCoordinates;
  stepCoordinates.reserve(50);
  for (int step = 0; step < 50; ++step) {
    stepCoordinates.push_back(Eigen::VectorXd::Random(3 * numAtoms) * boxLen *
                              scatter);
  }
  std::vector<size_t> ids;
  ids.reserve(static_cast<size_t>(numAtoms));
  for (int i = 0; i < numAtoms; ++i) {
    ids.push_back(static_cast<size_t>(i));
  }
  std::shuffle(ids.begin(), ids.end(), gen);

  const std::string benchmarkName =
    "EigenNeighList_con_" + std::to_string(neighbourBinSize) + "_scal_" +
    std::to_string(scalingFactor) + "_query_" + std::to_string(cutoff) +
    "_rho_" + std::to_string(density) + "_s_" + std::to_string(scatter);
  BENCHMARK(benchmarkName.c_str())
  {
    pe::EigenNeighbourList neighbourlist = pe::EigenNeighbourList(
      stepCoordinates[0], box, neighbourBinSize, scalingFactor);

    double meanNrOfNeighs = 0.0;
    Eigen::ArrayXi neighbors = Eigen::ArrayXi(static_cast<int>(
      numAtoms * (std::ceil((3.1 * cutoff) * (3.1 * cutoff) * (3.1 * cutoff)) /
                  box.getVolume())));
    for (int step = 0; step < 50; ++step) {
      const Eigen::VectorXd& coords =
        stepCoordinates[static_cast<size_t>(step)];
      neighbourlist.resetCoordinates(coords);
      for (const size_t i : ids) {
        const int numNeighbors = neighbourlist.getHigherIndicesWithinCutoff(
          neighbors, coords, static_cast<int>(i), cutoff);
        meanNrOfNeighs +=
          static_cast<double>(numNeighbors) / static_cast<double>(numAtoms);
      }
    }
    return meanNrOfNeighs;
  };
}

TEST_CASE("Eigen Neighbourlist Benchmark",
          "[!benchmark][EigenNeighbourList][long]")
{
  std::cout << "Running test \"Eigen Neighbourlist Benchmark\"" << std::endl;
  runBenchmarkWithConfig(1.0, 1.0, 1.0, 3.0, 2.5);
  runBenchmarkWithConfig(1.0, 1.0, 2.0, 3.0, 2.5);
  runBenchmarkWithConfig(1.0, 1.0, 3.0, 3.0, 2.5);
  REQUIRE(true);
}
