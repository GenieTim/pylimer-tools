#include "../../src/pylimer_tools_cpp/entities/Box.h"
#include <Eigen/Dense>
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_test_macros.hpp>
#include <string>

namespace pe = pylimer_tools::entities;

TEST_CASE("Box PBC benchmark", "[!benchmark][Box][BoxBenchmark]")
{
  const pe::Box box(11.3, 17.9, 23.1);

  // as in a neighbour search: many distances, wrapped one at a time
  const Eigen::Index nCandidates = 4096;
  const Eigen::VectorXd coordinates =
    Eigen::VectorXd::LinSpaced(3 * nCandidates, 0.0, 23.0);
  const Eigen::Vector3d source(1.0, 2.0, 3.0);

  BENCHMARK("handlePBC, Vector3d in cutoff scan (N=4096)")
  {
    int nWithinCutoff = 0;
    for (Eigen::Index i = 0; i < nCandidates; ++i) {
      Eigen::Vector3d distance = source - coordinates.segment<3>(3 * i);
      box.handlePBC(distance);
      nWithinCutoff += distance.squaredNorm() < 9.0 ? 1 : 0;
    }
    return nWithinCutoff;
  };

  BENCHMARK("getOffset, Vector3d (N=4096)")
  {
    Eigen::Vector3d sum = Eigen::Vector3d::Zero();
    for (Eigen::Index i = 0; i < nCandidates; ++i) {
      const Eigen::Vector3d distance = source - coordinates.segment<3>(3 * i);
      sum += box.getOffset(distance);
    }
    return sum;
  };

  // The cost is independent of the values, so wrapping repeatedly in-place is
  // fine
  for (const Eigen::Index nVectors : { 1, 10, 100000 }) {
    Eigen::VectorXd distances =
      Eigen::VectorXd::LinSpaced(3 * nVectors, -23.0, 23.0);
    BENCHMARK("handlePBC, VectorXd (N=" + std::to_string(nVectors) + " x 3)")
    {
      box.handlePBC(distances);
      return distances[0];
    };
  }
}
