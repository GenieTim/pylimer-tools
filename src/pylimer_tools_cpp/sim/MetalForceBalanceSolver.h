#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <vector>

// All functions may be called concurrently: every call works on GPU buffers of
// its own. Failing GPU commands raise a std::runtime_error.
namespace pylimer_tools::sim::mehp {

/**
 * @brief Checks if Metal GPU acceleration is available on this system.
 */
bool
isMetalAvailable();

/**
 * @brief Solves the sparse linear equation system Ax = b on Apple Silicon GPU
 * using the Conjugate Gradient (CG) method implemented with Metal compute
 * kernels and optional GPU-resident Jacobi diagonal preconditioning.
 *
 * If b.size() == A.rows() * 3, automatically invokes the fused Multi-RHS 3D
 * Block-SpMV solver treating A as an N x N scalar network Laplacian.
 *
 * @param A Symmetric positive (semi-)definite coefficient matrix
 * @param b Right-hand side vector
 * @param tolerance Relative residual tolerance
 * @param maxIterations Maximum number of iterations
 * @param iterationsDone Output count of iterations performed
 * @param initialX Optional initial guess vector
 * @param projectZeroModes Whether to periodically project out center-of-mass
 * translational zero modes
 * @param useJacobi Whether to apply GPU-resident Jacobi (diagonal scaling)
 * preconditioning
 * @return Solution vector x
 */
Eigen::VectorXd
solveSLEMetalCG(const Eigen::SparseMatrix<double>& A,
                const Eigen::VectorXd& b,
                double tolerance,
                int maxIterations,
                int& iterationsDone,
                const Eigen::VectorXd& initialX = Eigen::VectorXd(),
                bool projectZeroModes = false,
                bool useJacobi = true,
                bool enableCpuFallback = true);

/**
 * @brief Multi-RHS 3D Block Conjugate Gradient solver using an N x N scalar
 * Laplacian and 3 RHS components (x, y, z) per node with GPU-resident Jacobi
 * preconditioning. Fused 3-RHS SpMM achieves 3x matrix memory bandwidth
 * reduction. Supports pinned reference node (eliminating rigid translation and
 * COM projection passes) and robust CPU double-precision fallback on
 * ill-conditioned systems.
 */
Eigen::VectorXd
solveSLEMetalCG3D(const Eigen::SparseMatrix<double>& scalarA,
                  const Eigen::VectorXd& b,
                  double tolerance,
                  int maxIterations,
                  int& iterationsDone,
                  const Eigen::VectorXd& initialX = Eigen::VectorXd(),
                  bool projectZeroModes = false,
                  bool useJacobi = true,
                  int pinnedNode = -1,
                  bool enableCpuFallback = true);

/**
 * @brief Multi-RHS 3D Block CG solver with algebraically pinned reference node.
 * Eliminates the translational zero mode L1=0, improves condition number,
 * cuts required CG iterations by 20-30%, and eliminates all center-of-mass
 * projection passes.
 */
Eigen::VectorXd
solveSLEMetalCG3DPinned(const Eigen::SparseMatrix<double>& scalarA,
                        const Eigen::VectorXd& b,
                        double tolerance,
                        int maxIterations,
                        int& iterationsDone,
                        const Eigen::VectorXd& initialX = Eigen::VectorXd(),
                        size_t pinnedNode = 0,
                        bool useJacobi = true,
                        bool enableCpuFallback = true);

/**
 * @brief Multiplies an N x N scalar matrix with a 3N dense vector (interpreted
 * as N float3 vectors) on GPU using the fused 3-RHS SpMM kernel.
 */
Eigen::VectorXd
spmvMetal3D(const Eigen::SparseMatrix<double>& scalarA,
            const Eigen::VectorXd& x);

/**
 * @brief Exact float64 OpenMP-parallel 3D SpMM on CPU for mixed-precision
 * iterative refinement and residual verification.
 */
Eigen::VectorXd
computeScalarMatrixVector3D_f64(const Eigen::SparseMatrix<double>& scalarA,
                                const Eigen::VectorXd& x);

/**
 * @brief Multiplies an N x N scalar matrix with a 3N dense vector on GPU
 * using specified cooperative width (2, 4, or 8 threads per row, or 0 for
 * adaptive).
 */
Eigen::VectorXd
spmvMetal3DCoop(const Eigen::SparseMatrix<double>& scalarA,
                const Eigen::VectorXd& x,
                uint32_t coopWidth = 0);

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
 * @brief Multiplies a sparse matrix with a dense vector on GPU.
 */
Eigen::VectorXd
spmvMetal(const Eigen::SparseMatrix<double>& A, const Eigen::VectorXd& x);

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

/**
 * @brief Data structure for GPU spring strain and inactivity evaluation.
 */
struct SpringRelaxationData
{
  const int* springIndexA = nullptr;
  const int* springIndexB = nullptr;
  const double* springBoxOffset = nullptr;     // 3 * numSprings doubles
  const double* springContourLength = nullptr; // numSprings doubles
  size_t numSprings = 0;
  double breakingThreshold = 0.0;
  double inactiveCutoff = 0.0;
  bool is2D = false;
  /**
   * Springs follow the minimum-image convention, in which a spring from a link
   * to itself has no length. The lengths of all other springs are evaluated
   * without wrapping, i.e. they are upper bounds in this mode.
   */
  bool assumeBoxLargeEnough = false;
};

/**
 * @brief Evaluation result for GPU spring strain and inactivity check.
 */
struct SpringEvaluationResult
{
  uint32_t numBroken = 0;
  uint32_t numInactive = 0;
  uint32_t totalFlagged = 0;
  std::vector<uint32_t> springFlags; // bit 0 = broken, bit 1 = inactive
};

/**
 * @brief Evaluates spring strains and inactivity on GPU for the given (3N)
 * coordinates. Springs with negative link indices are never flagged.
 */
SpringEvaluationResult
evaluateSpringStrainAndInactivityMetal(const Eigen::VectorXd& coordinates,
                                       const SpringRelaxationData& springData);

/**
 * @brief Multiplies an N x N scalar matrix with a 3N dense vector on GPU
 * using degree-aware hybrid queue: low-degree rows (degree <= 3, e.g. linear
 * chains) dispatched to coop2 kernel; high-degree rows (crosslinkers)
 * dispatched to coop8/coop16.
 */
Eigen::VectorXd
spmvMetal3DHybrid(const Eigen::SparseMatrix<double>& scalarA,
                  const Eigen::VectorXd& x,
                  uint32_t highCoopWidth = 8);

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

/**
 * @brief Zero-copy combined SLE solve and spring strain/inactivity evaluation
 * executed entirely on the GPU within a single command stream without copying
 * dense coordinates to the host unless flagged springs require host processing.
 */
struct GpuRelaxationStepResult
{
  int solverIterations = 0;
  uint32_t numBroken = 0;
  uint32_t numInactive = 0;
  uint32_t totalFlagged = 0;
  std::vector<uint32_t> springFlags;
  /**
   * Whether the relative residual of the solution, evaluated in float64 after
   * a possible CPU fallback, fulfils the requested tolerance.
   */
  bool converged = false;
  Eigen::VectorXd solutionCoordinates;
};

GpuRelaxationStepResult
runGpuRelaxationStep(const Eigen::SparseMatrix<double>& scalarA,
                     const Eigen::VectorXd& b,
                     double tolerance,
                     int maxIterations,
                     const SpringRelaxationData& springData,
                     const Eigen::VectorXd& initialX = Eigen::VectorXd(),
                     bool projectZeroModes = false,
                     bool useJacobi = true,
                     int pinnedNode = -1,
                     bool enableCpuFallback = true);

} // namespace pylimer_tools::sim::mehp
