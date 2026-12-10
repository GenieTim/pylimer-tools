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

  BENCHMARK("CPU KPM (2000 nodes, 256 moments, 16 vectors)")
  {
    const pc::KPMConfig cfg{ 256, 16, 2048, 4, pc::ComputeBackend::CPU };
    return nma.chebyshevMoments(cfg).size();
  };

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

TEST_CASE("NormalModeAnalyzer large-scale KPM, SLQ, and AMG_LOBPCG benchmarks",
          "[!benchmark][NormalModeAnalyzer][Metal]")
{
  std::vector<size_t> springFrom;
  std::vector<size_t> springTo;
  const size_t n = 10000;
  for (size_t i = 0; i < n; ++i) {
    springFrom.push_back(i);
    springTo.push_back((i + 1) % n);
    const size_t cross = (i * 137 + 29) % n;
    if (cross != i) {
      springFrom.push_back(i);
      springTo.push_back(cross);
    }
  }

  pc::NormalModeAnalyzer nma(springFrom, springTo);

  BENCHMARK("CPU KPM + DCT-III (10000 nodes, 512 moments, 16 vectors)")
  {
    const pc::KPMConfig cfg{ 512, 16, 2048, 4, pc::ComputeBackend::CPU };
    return nma.solveApprox(cfg).getNumModes();
  };

#ifdef USE_METAL
  if (pc::isMetalAvailable()) {
    BENCHMARK("Metal KPM B=8 + DCT-III (10000 nodes, 512 moments, 16 vectors)")
    {
      const pc::KPMConfig cfg{ 512, 16, 2048, 8, pc::ComputeBackend::METAL };
      return nma.solveApprox(cfg).getNumModes();
    };
  }
#endif

  BENCHMARK("CPU SLQ (10000 nodes, 150 steps, 16 vectors)")
  {
    const pc::SLQConfig cfg{ 150, 16, pc::ComputeBackend::CPU };
    return nma.solveApprox(cfg).getNumModes();
  };

#ifdef USE_METAL
  if (pc::isMetalAvailable()) {
    BENCHMARK("Metal SLQ (10000 nodes, 150 steps, 16 vectors)")
    {
      const pc::SLQConfig cfg{ 150, 16, pc::ComputeBackend::METAL };
      return nma.solveApprox(cfg).getNumModes();
    };
  }
#endif

  BENCHMARK("AMG_LOBPCG low modes (10000 nodes, 20 modes)")
  {
    return nma.solveExact(pc::NormalModeSolver::AMG_LOBPCG, false, false, 20)
      .getNumModes();
  };

  BENCHMARK("Spectra shift-invert low modes (10000 nodes, 20 modes)")
  {
    return nma
      .solveExact(pc::NormalModeSolver::SPARSE_SLICING, false, false, 20)
      .getNumModes();
  };
}
