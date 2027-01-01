#pragma once

#include <Eigen/SparseCore>
#include <cstddef>
#include <cstdint>

namespace pylimer_tools::sim::mehp {

struct CoopBenchmarkResult
{
  double timeCoop2_ms = 0.0;
  double timeCoop4_ms = 0.0;
  double timeCoop8_ms = 0.0;
  double speedupCoop2Vs8 = 0.0;
  double speedupCoop4Vs8 = 0.0;
};

CoopBenchmarkResult
benchmarkCoopWidthsMetal(const Eigen::SparseMatrix<double>& scalarA,
                         int numRepetitions = 100);

/**
 * @brief Benchmark pure SpMV execution time (in milliseconds) for 3D Block-SpMV
 * vs Full SpMV over multiple repetitions directly on GPU.
 */
struct SpmvBenchmarkResult
{
  double time3D_ms = 0.0;
  double timeFull_ms = 0.0;
  double speedup = 0.0;
  size_t memory3D_bytes = 0;
  size_t memoryFull_bytes = 0;
  double bandwidthReductionRatio = 0.0;
};

SpmvBenchmarkResult
benchmarkSpMVMetal(const Eigen::SparseMatrix<double>& scalarA,
                   const Eigen::SparseMatrix<double>& fullA,
                   int numRepetitions = 100);

struct HybridBenchmarkResult
{
  double timeCoop2_ms = 0.0;
  double timeCoop8_ms = 0.0;
  double timeHybrid_ms = 0.0;
  double speedupHybridVs8 = 0.0;
  uint32_t numLowDegreeRows = 0;
  uint32_t numHighDegreeRows = 0;
};

HybridBenchmarkResult
benchmarkHybridSpMVMetal(const Eigen::SparseMatrix<double>& scalarA,
                         int numRepetitions = 100);

} // namespace pylimer_tools::sim::mehp
