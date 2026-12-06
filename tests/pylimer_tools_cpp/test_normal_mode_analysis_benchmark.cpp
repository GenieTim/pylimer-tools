#include "../../src/pylimer_tools_cpp/calc/NormalModeAnalyzer.h"
#ifdef USE_METAL
#include "../../src/pylimer_tools_cpp/calc/MetalNormalModeSolver.h"
#endif

#include <catch2/benchmark/catch_benchmark_all.hpp>
#include <catch2/catch_test_macros.hpp>
#include <vector>

namespace pc = pylimer_tools::calc;

TEST_CASE("NormalModeAnalyzer benchmark", "[!benchmark][NormalModeAnalyzer]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = 1000;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    const size_t cross = (i * 37 + 17) % n;
    if (cross != i) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo);

  BENCHMARK("solveExact (eigenvalues only)")
  {
    return nma.solveExact(pc::NormalModeSolver::AUTO, false).getNumModes();
  };

  BENCHMARK("solveExact (with eigenvectors)")
  {
    return nma.solveExact(pc::NormalModeSolver::AUTO, true).getNumModes();
  };
}

TEST_CASE("NormalModeAnalyzer Metal vs CPU KPM benchmark",
          "[!benchmark][NormalModeAnalyzer][Metal]")
{
#ifdef USE_METAL
  if (!pc::isMetalAvailable()) {
    SKIP("Metal GPU backend is not available on this device.");
  }
#endif
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = 2000;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    const size_t cross = (i * 37 + 17) % n;
    if (cross != i) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo);

  BENCHMARK(
    "Metal GPU KPM Sequential (B=1, 2000 nodes, 256 moments, 16 vectors)")
  {
    const pc::KPMConfig cfg{ 256, 16, 2048, 1, pc::ComputeBackend::METAL };
    return nma.chebyshevMoments(cfg).size();
  };

  BENCHMARK("Metal GPU KPM Multi-RHS Block-SpMM (B=4, 2000 nodes, 256 moments, "
            "16 vectors)")
  {
    const pc::KPMConfig cfg{ 256, 16, 2048, 4, pc::ComputeBackend::METAL };
    return nma.chebyshevMoments(cfg).size();
  };

  BENCHMARK("Metal GPU KPM Multi-RHS Block-SpMM (B=8, 2000 nodes, 256 moments, "
            "16 vectors)")
  {
    const pc::KPMConfig cfg{ 256, 16, 2048, 8, pc::ComputeBackend::METAL };
    return nma.chebyshevMoments(cfg).size();
  };
}
