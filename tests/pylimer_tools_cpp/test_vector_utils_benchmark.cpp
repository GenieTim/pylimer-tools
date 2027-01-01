#include <Eigen/Dense>
#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_test_macros.hpp>
#include <vector>

TEST_CASE("VectorUtils Eigen operations benchmark",
          "[!benchmark][VectorUtils][EigenBenchmark]")
{
  const Eigen::Index nSegments = 100000;
  const Eigen::VectorXd vec =
    Eigen::VectorXd::LinSpaced(3 * nSegments, -10.0, 10.0);

  BENCHMARK("segmentwise_norm (N=100k x 3)")
  {
    std::vector<double> results(static_cast<size_t>(nSegments));
    Eigen::VectorXd::Map(results.data(), nSegments) =
      vec.reshaped(3, nSegments).colwise().norm();
    return results;
  };

  BENCHMARK("segmentwise_norm_mean (N=100k x 3)")
  {
    return vec.reshaped(3, nSegments).colwise().norm().mean();
  };
}
