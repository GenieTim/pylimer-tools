#include "../../src/pylimer_tools_cpp/utils/VectorUtils.h"
#include <Eigen/Dense>
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_test_macros.hpp>

namespace pu = pylimer_tools::utils;

TEST_CASE("VectorUtils Eigen operations benchmark",
          "[!benchmark][VectorUtils][EigenBenchmark]")
{
  const Eigen::Index nSegments = 100000;
  const Eigen::VectorXd vec =
    Eigen::VectorXd::LinSpaced(3 * nSegments, -10.0, 10.0);

  BENCHMARK("segmentwise_norm (N=100k x 3)")
  {
    return pu::segmentwise_norm(vec, 3);
  };

  BENCHMARK("segmentwise_norm_max (N=100k x 3)")
  {
    return pu::segmentwise_norm_max(vec, 3);
  };

  BENCHMARK("segmentwise_norm_mean (N=100k x 3)")
  {
    return pu::segmentwise_norm_mean(vec, 3);
  };

  BENCHMARK("all_components_finite (N=300k)")
  {
    return pu::all_components_finite(vec);
  };
}
