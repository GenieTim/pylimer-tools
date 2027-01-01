#include "MetalForceBalanceSolver.h"
#include "../utils/BlockJacobiCg.h"
#include "../utils/MetalContext.h"
#include "../utils/SparseLDLTSolver.h"
#include "../utils/utilityMacros.h"
#include "MEHPNetworkInternal.h"
#include "MetalForceBalanceShaders.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <simd/simd.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::sim::mehp {

using pylimer_tools::utils::commitAndWait;

#pragma pack(push, 4)
struct CGState
{
  float rho;
  float alpha;
  float beta;
  float initial_rho;
  float tolSq;
  uint32_t converged;
  uint32_t iter;
  uint32_t maxIters;
};
#pragma pack(pop)

// 16-byte aligned state struct for independent per-axis 3D PCG.
// Uses simd_float4 / simd_uint4 so host and MSL layouts match identically.
struct alignas(16) CGState3D
{
  simd_float4 rho;
  simd_float4 initial_rho;
  simd_float4 alpha;
  simd_float4 beta;
  simd_uint4 activeMask;
  uint32_t iter;
  uint32_t maxIters;
  uint32_t converged;
  float tolSq;
};
static_assert(sizeof(CGState3D) == 96,
              "CGState3D must be 96 bytes to match MSL layout");

/**
 * @brief Shared device, queue and compute pipelines; immutable once constructed
 * and hence safe to use from concurrent solves.
 */
class MetalFBSBackend
{
public:
  static const MetalFBSBackend& instance()
  {
    static const MetalFBSBackend backend;
    return backend;
  }

  bool isAvailable() const { return available; }
  id<MTLDevice> getDevice() const { return device; }
  id<MTLCommandQueue> getQueue() const { return queue; }

  // 1D pipelines
  id<MTLComputePipelineState> getSpmvCoopPipe() const { return pipeSpmvCoop; }
  id<MTLComputePipelineState> getSpmvCoopStatelessPipe() const
  {
    return pipeSpmvCoopStateless;
  }
  id<MTLComputePipelineState> getDotPipe() const { return pipeDot; }
  id<MTLComputePipelineState> getCgInitResPDot1DPipe() const
  {
    return pipeCgInitResPDot1D;
  }
  id<MTLComputePipelineState> getCgInitState1DPipe() const
  {
    return pipeCgInitState1D;
  }
  id<MTLComputePipelineState> getPcgJacobiDot1DPipe() const
  {
    return pipePcgJacobiDot1D;
  }
  id<MTLComputePipelineState> getPcgUpdateP1DPipe() const
  {
    return pipePcgUpdateP1D;
  }
  id<MTLComputePipelineState> getCgAlphaPipe() const { return pipeCgAlpha; }
  id<MTLComputePipelineState> getCgUpdateXRPipe() const
  {
    return pipeCgUpdateXR;
  }
  id<MTLComputePipelineState> getCgBetaPipe() const { return pipeCgBeta; }

  // 3D float4 stateless SpMM pipelines
  id<MTLComputePipelineState> getSpmm3rhs1tStatelessF4Pipe() const
  {
    return pipeSpmm3rhs1tStatelessF4;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop2StatelessF4Pipe() const
  {
    return pipeSpmm3rhsCoop2StatelessF4;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop4StatelessF4Pipe() const
  {
    return pipeSpmm3rhsCoop4StatelessF4;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop8StatelessF4Pipe() const
  {
    return pipeSpmm3rhsCoop8StatelessF4;
  }
  id<MTLComputePipelineState> getAdaptiveSpmm3rhsStatelessF4Pipe(
    double avgEntriesPerRow,
    uint32_t& coopWidth) const
  {
    if (avgEntriesPerRow <= 8.0) {
      coopWidth = 1;
      return pipeSpmm3rhs1tStatelessF4;
    }
    coopWidth = 4;
    return pipeSpmm3rhsCoop4StatelessF4;
  }

  // Hybrid degree-aware stateless float4 getters
  id<MTLComputePipelineState> getSpmm3rhsHybridLowCoop2StatelessF4Pipe() const
  {
    return pipeSpmm3rhsHybridLowCoop2StatelessF4;
  }
  id<MTLComputePipelineState> getSpmm3rhsHybridHighCoop8StatelessF4Pipe() const
  {
    return pipeSpmm3rhsHybridHighCoop8StatelessF4;
  }
  id<MTLComputePipelineState> getSpmm3rhsHybridHighCoop16StatelessF4Pipe() const
  {
    return pipeSpmm3rhsHybridHighCoop16StatelessF4;
  }

  // Fused 3D PCG float4 pipelines
  id<MTLComputePipelineState> getSpmm3rhs1tDotF4Pipe() const
  {
    return pipeSpmm3rhs1tDotF4;
  }
  id<MTLComputePipelineState> getSpmm3rhsCoop4DotF4Pipe() const
  {
    return pipeSpmm3rhsCoop4DotF4;
  }
  id<MTLComputePipelineState> getCgAlpha3DPipe() const { return pipeCgAlpha3D; }
  id<MTLComputePipelineState> getCgUpdateXRJacobiDot3DF4Pipe() const
  {
    return pipeCgUpdateXRJacobiDot3DF4;
  }
  id<MTLComputePipelineState> getCgBeta3DPipe() const { return pipeCgBeta3D; }
  id<MTLComputePipelineState> getPcgUpdateP3DF4Pipe() const
  {
    return pipePcgUpdateP3DF4;
  }
  id<MTLComputePipelineState> getCgInitResPDot3DF4Pipe() const
  {
    return pipeCgInitResPDot3DF4;
  }
  id<MTLComputePipelineState> getCgInitState3DPipe() const
  {
    return pipeCgInitState3D;
  }

  // Jacobi extraction
  id<MTLComputePipelineState> getExtractInvDiagPipe() const
  {
    return pipeExtractInvDiag;
  }

  // COM projection pipelines
  id<MTLComputePipelineState> getComReduce3DF4Pipe() const
  {
    return pipeComReduce3DF4;
  }
  id<MTLComputePipelineState> getComFinalize3DF4Pipe() const
  {
    return pipeComFinalize3DF4;
  }
  id<MTLComputePipelineState> getComProject3DF4Pipe() const
  {
    return pipeComProject3DF4;
  }
  id<MTLComputePipelineState> getComReduce3DPackedPipe() const
  {
    return pipeComReduce3DPacked;
  }
  id<MTLComputePipelineState> getComProject3DPackedPipe() const
  {
    return pipeComProject3DPacked;
  }
  id<MTLComputePipelineState> getComReduce1DPipe() const
  {
    return pipeComReduce1D;
  }
  id<MTLComputePipelineState> getComFinalize1DPipe() const
  {
    return pipeComFinalize1D;
  }
  id<MTLComputePipelineState> getComProject1DPipe() const
  {
    return pipeComProject1D;
  }

  // Spring evaluation pipeline (float4 coords)
  id<MTLComputePipelineState> getEvalSpringsF4Pipe() const
  {
    return pipeEvalSpringsF4;
  }

private:
  bool available = false;
  id<MTLDevice> device = nil;
  id<MTLCommandQueue> queue = nil;

  // 1D pipelines
  id<MTLComputePipelineState> pipeSpmvCoop = nil;
  id<MTLComputePipelineState> pipeSpmvCoopStateless = nil;
  id<MTLComputePipelineState> pipeDot = nil;
  id<MTLComputePipelineState> pipeCgInitResPDot1D = nil;
  id<MTLComputePipelineState> pipeCgInitState1D = nil;
  id<MTLComputePipelineState> pipePcgJacobiDot1D = nil;
  id<MTLComputePipelineState> pipePcgUpdateP1D = nil;
  id<MTLComputePipelineState> pipeCgAlpha = nil;
  id<MTLComputePipelineState> pipeCgUpdateXR = nil;
  id<MTLComputePipelineState> pipeCgBeta = nil;

  // 3D stateless float4 pipelines
  id<MTLComputePipelineState> pipeSpmm3rhs1tStatelessF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop2StatelessF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop4StatelessF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop8StatelessF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridLowCoop2StatelessF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridHighCoop8StatelessF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsHybridHighCoop16StatelessF4 = nil;

  // Fused 3D PCG float4 pipelines
  id<MTLComputePipelineState> pipeSpmm3rhs1tDotF4 = nil;
  id<MTLComputePipelineState> pipeSpmm3rhsCoop4DotF4 = nil;
  id<MTLComputePipelineState> pipeCgAlpha3D = nil;
  id<MTLComputePipelineState> pipeCgUpdateXRJacobiDot3DF4 = nil;
  id<MTLComputePipelineState> pipeCgBeta3D = nil;
  id<MTLComputePipelineState> pipePcgUpdateP3DF4 = nil;
  id<MTLComputePipelineState> pipeCgInitResPDot3DF4 = nil;
  id<MTLComputePipelineState> pipeCgInitState3D = nil;

  // Shared helper pipelines
  id<MTLComputePipelineState> pipeExtractInvDiag = nil;
  id<MTLComputePipelineState> pipeComReduce3DF4 = nil;
  id<MTLComputePipelineState> pipeComFinalize3DF4 = nil;
  id<MTLComputePipelineState> pipeComProject3DF4 = nil;
  id<MTLComputePipelineState> pipeComReduce3DPacked = nil;
  id<MTLComputePipelineState> pipeComProject3DPacked = nil;
  id<MTLComputePipelineState> pipeComReduce1D = nil;
  id<MTLComputePipelineState> pipeComFinalize1D = nil;
  id<MTLComputePipelineState> pipeComProject1D = nil;
  id<MTLComputePipelineState> pipeEvalSpringsF4 = nil;

  MetalFBSBackend()
  {
    @autoreleasepool {
      const pylimer_tools::utils::MetalContext& ctx =
        pylimer_tools::utils::MetalContext::instance();
      if (!ctx.isAvailable()) {
        return;
      }
      device = ctx.getDevice();
      queue = ctx.getQueue();

      NSError* error = nil;
      id<MTLLibrary> library = [device
        newLibraryWithSource:
          [NSString stringWithUTF8String:detail::metalForceBalanceShaders]
                     options:nil
                       error:&error];
      if (!library) {
        std::cerr << "Failed to compile Metal force balance shaders: " <<
          [[error localizedDescription] UTF8String] << std::endl;
        return;
      }

      bool allCreated = true;
      const auto make = [&](NSString* name) {
        id<MTLComputePipelineState> pipeline =
          pylimer_tools::utils::makeComputePipeline(device, library, name);
        allCreated = allCreated && (pipeline != nil);
        return pipeline;
      };

      pipeSpmvCoop = make(@"csr_spmv_coop8");
      pipeSpmvCoopStateless = make(@"csr_spmv_coop8_stateless");
      pipeDot = make(@"dot_product");
      pipeCgInitResPDot1D = make(@"cg_init_residual_p_dot_1d");
      pipeCgInitState1D = make(@"cg_init_state_1d");
      pipePcgJacobiDot1D = make(@"pcg_apply_jacobi_and_dot_1d");
      pipePcgUpdateP1D = make(@"pcg_update_p_1d");
      pipeCgAlpha = make(@"cg_compute_alpha");
      pipeCgUpdateXR = make(@"cg_update_x_r");
      pipeCgBeta = make(@"cg_compute_beta");

      pipeSpmm3rhs1tStatelessF4 = make(@"csr_spmm_3rhs_1t_stateless_f4");
      pipeSpmm3rhsCoop2StatelessF4 = make(@"csr_spmm_3rhs_coop2_stateless_f4");
      pipeSpmm3rhsCoop4StatelessF4 = make(@"csr_spmm_3rhs_coop4_stateless_f4");
      pipeSpmm3rhsCoop8StatelessF4 = make(@"csr_spmm_3rhs_coop8_stateless_f4");
      pipeSpmm3rhsHybridLowCoop2StatelessF4 =
        make(@"csr_spmm_3rhs_hybrid_low_coop2_stateless_f4");
      pipeSpmm3rhsHybridHighCoop8StatelessF4 =
        make(@"csr_spmm_3rhs_hybrid_high_coop8_stateless_f4");
      pipeSpmm3rhsHybridHighCoop16StatelessF4 =
        make(@"csr_spmm_3rhs_hybrid_high_coop16_stateless_f4");

      pipeSpmm3rhs1tDotF4 = make(@"csr_spmm_3rhs_1t_dot_f4");
      pipeSpmm3rhsCoop4DotF4 = make(@"csr_spmm_3rhs_coop4_dot_f4");
      pipeCgAlpha3D = make(@"cg_compute_alpha_3d");
      pipeCgUpdateXRJacobiDot3DF4 = make(@"cg_update_xr_jacobi_dot_3d_f4");
      pipeCgBeta3D = make(@"cg_compute_beta_3d");
      pipePcgUpdateP3DF4 = make(@"pcg_update_p_3d_f4");
      pipeCgInitResPDot3DF4 = make(@"cg_init_residual_p_dot_3d_f4");
      pipeCgInitState3D = make(@"cg_init_state_3d");

      pipeExtractInvDiag = make(@"extract_inv_diagonal");
      pipeComReduce3DF4 = make(@"com_reduce_3d_f4");
      pipeComFinalize3DF4 = make(@"com_finalize_3d_f4");
      pipeComProject3DF4 = make(@"com_project_3d_f4");
      pipeComReduce3DPacked = make(@"com_reduce_3d_packed");
      pipeComProject3DPacked = make(@"com_project_3d_packed");
      pipeComReduce1D = make(@"com_reduce_1d");
      pipeComFinalize1D = make(@"com_finalize_1d");
      pipeComProject1D = make(@"com_project_1d");
      pipeEvalSpringsF4 = make(@"evaluate_springs_strain_and_inactivity_f4");

      available = allCreated;
    }
  }
};

/**
 * @brief View the first `size` entries of a shared buffer of floats.
 */
[[nodiscard]] static Eigen::Map<Eigen::VectorXf>
mapFloats(const id<MTLBuffer> buffer, const Eigen::Index size)
{
  return Eigen::Map<Eigen::VectorXf>(static_cast<float*>([buffer contents]),
                                     size);
}

/**
 * @brief The mutable buffers and matrix cache of one solve at a time.
 */
class MetalFBSWorkspace
{
public:
  explicit MetalFBSWorkspace(const MetalFBSBackend& sharedBackend)
    : backend(sharedBackend)
  {
  }

  id<MTLBuffer> getBufLowDegreeRows() const { return bufLowDegreeRows; }
  id<MTLBuffer> getBufHighDegreeRows() const { return bufHighDegreeRows; }
  uint32_t getNumLowDegreeRows() const { return numLowDegreeRows; }
  uint32_t getNumHighDegreeRows() const { return numHighDegreeRows; }

  id<MTLBuffer> newSharedBuffer(const size_t bytes) const
  {
    return pylimer_tools::utils::makeSharedBuffer(backend.getDevice(), bytes);
  }

  id<MTLBuffer> newPrivateBuffer(const size_t bytes) const
  {
    return pylimer_tools::utils::makePrivateBuffer(backend.getDevice(), bytes);
  }

  static size_t growCapacity(const size_t required, const size_t current)
  {
    return std::max(required, current + (current / 2));
  }

  struct MatrixFingerprint
  {
    Eigen::Index rows = 0;
    Eigen::Index cols = 0;
    Eigen::Index nnz = 0;
    uint64_t h1 = 0;
    uint64_t h2 = 0;

    bool operator==(const MatrixFingerprint&) const = default;
  };

  static uint64_t mixHash64(uint64_t k)
  {
    k ^= k >> 33;
    k *= 0xff51afd7ed558ccdULL;
    k ^= k >> 33;
    k *= 0xc4ceb9fe1a85ec53ULL;
    k ^= k >> 33;
    return k;
  }

  static MatrixFingerprint computeMatrixFingerprint(
    const Eigen::SparseMatrix<double>& A)
  {
    MatrixFingerprint fp;
    fp.rows = A.rows();
    fp.cols = A.cols();
    fp.nnz = A.nonZeros();

    uint64_t h1 = 0xcbf29ce484222325ULL;
    uint64_t h2 = 0x9e3779b97f4a7c15ULL;

    const Eigen::Index outerCount = A.outerSize() + 1;
    const Eigen::SparseMatrix<double>::StorageIndex* const outerPtr =
      A.outerIndexPtr();
    for (Eigen::Index i = 0; i < outerCount; ++i) {
      const uint64_t v = static_cast<uint64_t>(outerPtr[i]);
      h1 ^= v;
      h1 *= 0x100000001b3ULL;
      h2 = mixHash64(h2 ^ (v + 0x9e3779b97f4a7c15ULL));
    }

    const Eigen::Index nnz = fp.nnz;
    const Eigen::SparseMatrix<double>::StorageIndex* const innerPtr =
      A.innerIndexPtr();
    const double* const valPtr = A.valuePtr();
    for (Eigen::Index i = 0; i < nnz; ++i) {
      const uint64_t col = static_cast<uint64_t>(innerPtr[i]);
      double val = valPtr[i];
      if (val == 0.0) {
        val = 0.0; // canonicalize -0.0
      }
      const uint64_t bits = std::bit_cast<uint64_t>(val);
      h1 ^= col;
      h1 *= 0x100000001b3ULL;
      h1 ^= bits;
      h1 *= 0x100000001b3ULL;
      h2 = mixHash64(h2 ^ bits ^ (col * 0xbf58476d1ce4e5b9ULL));
    }

    fp.h1 = h1;
    fp.h2 = h2;
    return fp;
  }

  void invalidateMatrixCache()
  {
    cachedMatrixValid = false;
    cachedInvDiagValid = false;
    cachedHybridValid = false;
  }

  void ensureMatrixBuffers(size_t numRows, size_t nnz)
  {
    size_t reqRowPtr = numRows + 1;
    if (!bufRowPtr || capRowPtr < reqRowPtr) {
      size_t newCap = growCapacity(reqRowPtr, capRowPtr);
      bufRowPtr = newSharedBuffer(newCap * sizeof(uint32_t));
      capRowPtr = newCap;
      invalidateMatrixCache();
    }

    if (!bufColIdx || capColIdx < nnz) {
      size_t newCap = growCapacity(nnz, capColIdx);
      bufColIdx = newSharedBuffer(newCap * sizeof(uint32_t));
      capColIdx = newCap;
      invalidateMatrixCache();
    }

    if (!bufValues || capValues < nnz) {
      size_t newCap = growCapacity(nnz, capValues);
      bufValues = newSharedBuffer(newCap * sizeof(float));
      capValues = newCap;
      invalidateMatrixCache();
    }

    if (!bufInvDiag || capInvDiag < numRows) {
      size_t newCap = growCapacity(numRows, capInvDiag);
      bufInvDiag = newPrivateBuffer(newCap * sizeof(float));
      capInvDiag = newCap;
      cachedInvDiagValid = false;
    }
  }

  bool uploadMatrixIfChanged(const Eigen::SparseMatrix<double>& A)
  {
    if (!A.isCompressed()) {
      Eigen::SparseMatrix<double> compressed = A;
      compressed.makeCompressed();
      return uploadMatrixIfChanged(compressed);
    }
    const size_t numRows = static_cast<size_t>(A.rows());
    const size_t nnz = static_cast<size_t>(A.nonZeros());
    ensureMatrixBuffers(numRows, nnz);

    const MatrixFingerprint fp = computeMatrixFingerprint(A);
    if (cachedMatrixValid && fp == cachedMatrixFp) {
      return false;
    }

    uint32_t* const rowPtrsMem = static_cast<uint32_t*>([bufRowPtr contents]);
    const Eigen::SparseMatrix<double>::StorageIndex* const outerPtr =
      A.outerIndexPtr();
    std::copy_n(outerPtr, numRows + 1, rowPtrsMem);

    uint32_t* const colIdxMem = static_cast<uint32_t*>([bufColIdx contents]);
    float* const valuesMem = static_cast<float*>([bufValues contents]);
    const Eigen::SparseMatrix<double>::StorageIndex* const innerPtr =
      A.innerIndexPtr();
    const double* const valPtr = A.valuePtr();
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (nnz > 16384)
#endif
    for (size_t i = 0; i < nnz; ++i) {
      colIdxMem[i] = static_cast<uint32_t>(innerPtr[i]);
      valuesMem[i] = static_cast<float>(valPtr[i]);
    }

    cachedMatrixFp = fp;
    cachedMatrixValid = true;
    cachedInvDiagValid = false;
    cachedHybridValid = false;
    return true;
  }

  bool encodeExtractInvDiagIfNeeded(id<MTLComputeCommandEncoder> enc,
                                    uint32_t numRows,
                                    bool useJacobi)
  {
    if (!useJacobi || (cachedMatrixValid && cachedInvDiagValid)) {
      return false;
    }
    [enc setComputePipelineState:backend.getExtractInvDiagPipe()];
    [enc setBuffer:bufRowPtr offset:0 atIndex:0];
    [enc setBuffer:bufColIdx offset:0 atIndex:1];
    [enc setBuffer:bufValues offset:0 atIndex:2];
    [enc setBuffer:bufInvDiag offset:0 atIndex:3];
    [enc setBytes:&numRows length:sizeof(uint32_t) atIndex:4];
    [enc dispatchThreads:MTLSizeMake(numRows, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(std::min(numRows, 256u), 1, 1)];
    return true;
  }

  void markInvDiagValid() { cachedInvDiagValid = true; }

  // 1D tightly-packed float vector buffers
  void ensureCommonVectorBuffers1D(size_t N)
  {
    if (!bufB || capN < N) {
      size_t newCap = growCapacity(N, capN);
      bufB = newSharedBuffer(newCap * sizeof(float));
      bufX = newSharedBuffer(newCap * sizeof(float));
      capN = newCap;
    }
  }

  void ensureCgBuffers1D(size_t N, size_t numTgs)
  {
    ensureCommonVectorBuffers1D(N);
    if (!bufR || capCgVectors < N) {
      size_t newCap = growCapacity(N, capCgVectors);
      bufR = newPrivateBuffer(newCap * sizeof(float));
      bufP = newPrivateBuffer(newCap * sizeof(float));
      bufAp = newPrivateBuffer(newCap * sizeof(float));
      bufZ = newPrivateBuffer(newCap * sizeof(float));
      capCgVectors = newCap;
    }
    if (!bufPartial || capPartial < numTgs) {
      size_t newCap = growCapacity(numTgs, capPartial);
      bufPartial = newPrivateBuffer(newCap * sizeof(float));
      capPartial = newCap;
    }
    if (!bufCGState) {
      bufCGState = newSharedBuffer(sizeof(CGState));
    }
  }

  // 3D 16-byte aligned float4 vector buffers
  void ensureCommonVectorBuffers3D(size_t numNodes)
  {
    if (!bufB4 || capNodes4 < numNodes) {
      size_t newCap = growCapacity(numNodes, capNodes4);
      bufB4 = newSharedBuffer(newCap * sizeof(simd_float4));
      bufX4 = newSharedBuffer(newCap * sizeof(simd_float4));
      capNodes4 = newCap;
    }
  }

  void ensureCgBuffers3D(size_t numNodes, size_t numTgs)
  {
    ensureCommonVectorBuffers3D(numNodes);
    if (!bufR4 || capCgVectors4 < numNodes) {
      size_t newCap = growCapacity(numNodes, capCgVectors4);
      bufR4 = newPrivateBuffer(newCap * sizeof(simd_float4));
      bufP4 = newPrivateBuffer(newCap * sizeof(simd_float4));
      bufAp4 = newPrivateBuffer(newCap * sizeof(simd_float4));
      capCgVectors4 = newCap;
    }
    if (!bufPartial4 || capPartial4 < numTgs) {
      size_t newCap = growCapacity(numTgs, capPartial4);
      bufPartial4 = newPrivateBuffer(newCap * sizeof(simd_float4));
      capPartial4 = newCap;
    }
    if (!bufCGState3D) {
      bufCGState3D = newSharedBuffer(sizeof(CGState3D));
    }
  }

  void uploadVector3D(id<MTLBuffer> buf4, const Eigen::VectorXd& vec)
  {
    const size_t numNodes = static_cast<size_t>(vec.size() / 3);
    simd_float4* const dst = static_cast<simd_float4*>([buf4 contents]);
    const double* const src = vec.data();
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (numNodes > 8192)
#endif
    for (size_t i = 0; i < numNodes; ++i) {
      dst[i] = simd_make_float4(static_cast<float>(src[3 * i + 0]),
                                static_cast<float>(src[3 * i + 1]),
                                static_cast<float>(src[3 * i + 2]),
                                0.0f);
    }
  }

  void uploadCoordinates3D(const Eigen::VectorXd& coordinates)
  {
    const size_t numNodes = static_cast<size_t>(coordinates.size() / 3);
    // Metal buffers cannot be empty
    ensureCommonVectorBuffers3D(std::max<size_t>(numNodes, 1));
    uploadVector3D(bufX4, coordinates);
  }

  Eigen::VectorXd downloadVector3D(id<MTLBuffer> buf4,
                                   const size_t numNodes) const
  {
    Eigen::VectorXd out(static_cast<Eigen::Index>(numNodes * 3));
    const simd_float4* const src =
      static_cast<const simd_float4*>([buf4 contents]);
    double* const dst = out.data();
#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (numNodes > 8192)
#endif
    for (size_t i = 0; i < numNodes; ++i) {
      const simd_float4 v = src[i];
      dst[3 * i + 0] = static_cast<double>(v.x);
      dst[3 * i + 1] = static_cast<double>(v.y);
      dst[3 * i + 2] = static_cast<double>(v.z);
    }
    return out;
  }

  void ensureComBuffers(size_t numTgs)
  {
    if (!bufComPartial || capComPartial < numTgs) {
      size_t newCap = growCapacity(numTgs, capComPartial);
      bufComPartial = newPrivateBuffer(newCap * sizeof(simd_float4));
      capComPartial = newCap;
    }
    if (!bufComResult) {
      bufComResult = newPrivateBuffer(sizeof(simd_float4));
    }
  }

  void ensureSpringBuffers(size_t numSprings)
  {
    if (!bufSpringIndexA || capSprings < numSprings) {
      size_t newCap = growCapacity(numSprings, capSprings);
      bufSpringIndexA = newSharedBuffer(newCap * sizeof(uint32_t));
      bufSpringIndexB = newSharedBuffer(newCap * sizeof(uint32_t));
      bufSpringBoxOffset = newSharedBuffer(newCap * 3 * sizeof(float));
      bufSpringContour = newSharedBuffer(newCap * sizeof(float));
      bufSpringFlags = newSharedBuffer(newCap * sizeof(uint32_t));
      capSprings = newCap;
    }
    if (!bufFlaggedCounters) {
      bufFlaggedCounters = newSharedBuffer(3 * sizeof(uint32_t));
    }
  }

  // Matrix getters
  id<MTLBuffer> getBufRowPtr() const { return bufRowPtr; }
  id<MTLBuffer> getBufColIdx() const { return bufColIdx; }
  id<MTLBuffer> getBufValues() const { return bufValues; }
  id<MTLBuffer> getBufInvDiag() const { return bufInvDiag; }

  // 1D getters
  id<MTLBuffer> getBufB() const { return bufB; }
  id<MTLBuffer> getBufX() const { return bufX; }
  id<MTLBuffer> getBufR() const { return bufR; }
  id<MTLBuffer> getBufP() const { return bufP; }
  id<MTLBuffer> getBufAp() const { return bufAp; }
  id<MTLBuffer> getBufZ() const { return bufZ; }
  id<MTLBuffer> getBufCGState() const { return bufCGState; }
  id<MTLBuffer> getBufPartial() const { return bufPartial; }

  // 3D float4 getters
  id<MTLBuffer> getBufB4() const { return bufB4; }
  id<MTLBuffer> getBufX4() const { return bufX4; }
  id<MTLBuffer> getBufR4() const { return bufR4; }
  id<MTLBuffer> getBufP4() const { return bufP4; }
  id<MTLBuffer> getBufAp4() const { return bufAp4; }
  id<MTLBuffer> getBufPartial4() const { return bufPartial4; }
  id<MTLBuffer> getBufCGState3D() const { return bufCGState3D; }

  // COM getters
  id<MTLBuffer> getBufComPartial() const { return bufComPartial; }
  id<MTLBuffer> getBufComResult() const { return bufComResult; }

  // Relaxation getters
  id<MTLBuffer> getBufSpringIndexA() const { return bufSpringIndexA; }
  id<MTLBuffer> getBufSpringIndexB() const { return bufSpringIndexB; }
  id<MTLBuffer> getBufSpringBoxOffset() const { return bufSpringBoxOffset; }
  id<MTLBuffer> getBufSpringContour() const { return bufSpringContour; }
  id<MTLBuffer> getBufSpringFlags() const { return bufSpringFlags; }
  id<MTLBuffer> getBufFlaggedCounters() const { return bufFlaggedCounters; }

  void encodeComProjection3D(id<MTLComputeCommandEncoder> enc,
                             id<MTLBuffer> bufTarget4,
                             const uint32_t numNodes)
  {
    encodeComProjection(enc,
                        bufTarget4,
                        numNodes,
                        backend.getComReduce3DF4Pipe(),
                        backend.getComFinalize3DF4Pipe(),
                        backend.getComProject3DF4Pipe(),
                        sizeof(simd_float4));
  }

  void encodeComProjection1D(id<MTLComputeCommandEncoder> enc,
                             id<MTLBuffer> bufTarget,
                             const uint32_t N)
  {
    if (N % 3 == 0) {
      encodeComProjection(enc,
                          bufTarget,
                          N / 3,
                          backend.getComReduce3DPackedPipe(),
                          backend.getComFinalize3DF4Pipe(),
                          backend.getComProject3DPackedPipe(),
                          sizeof(simd_float4));
    } else {
      encodeComProjection(enc,
                          bufTarget,
                          N,
                          backend.getComReduce1DPipe(),
                          backend.getComFinalize1DPipe(),
                          backend.getComProject1DPipe(),
                          sizeof(float));
    }
  }

  void ensureHybridBuffers(size_t numRows)
  {
    if (!bufLowDegreeRows || capHybridRows < numRows) {
      size_t newCap = growCapacity(numRows, capHybridRows);
      bufLowDegreeRows = newSharedBuffer(newCap * sizeof(uint32_t));
      bufHighDegreeRows = newSharedBuffer(newCap * sizeof(uint32_t));
      capHybridRows = newCap;
    }
  }

  void classifyDegrees(const Eigen::SparseMatrix<double>& scalarA)
  {
    if (cachedMatrixValid && cachedHybridValid) {
      return;
    }
    size_t numNodes = static_cast<size_t>(scalarA.rows());
    ensureHybridBuffers(numNodes);
    uint32_t* lowMem = static_cast<uint32_t*>([bufLowDegreeRows contents]);
    uint32_t* highMem = static_cast<uint32_t*>([bufHighDegreeRows contents]);
    uint32_t lowCount = 0;
    uint32_t highCount = 0;
    for (size_t i = 0; i < numNodes; ++i) {
      size_t deg = static_cast<size_t>(scalarA.outerIndexPtr()[i + 1] -
                                       scalarA.outerIndexPtr()[i]);
      if (deg <= 3) {
        lowMem[lowCount++] = static_cast<uint32_t>(i);
      } else {
        highMem[highCount++] = static_cast<uint32_t>(i);
      }
    }
    numLowDegreeRows = lowCount;
    numHighDegreeRows = highCount;
    cachedHybridValid = cachedMatrixValid;
  }

  void encodeHybridSpmm3rhsStatelessF4(id<MTLComputeCommandEncoder> enc,
                                       id<MTLBuffer> inBufX4,
                                       id<MTLBuffer> outBufY4,
                                       uint32_t highCoopWidth = 8)
  {
    if (numLowDegreeRows > 0) {
      [enc
        setComputePipelineState:backend
                                  .getSpmm3rhsHybridLowCoop2StatelessF4Pipe()];
      [enc setBuffer:bufLowDegreeRows offset:0 atIndex:0];
      [enc setBuffer:bufRowPtr offset:0 atIndex:1];
      [enc setBuffer:bufColIdx offset:0 atIndex:2];
      [enc setBuffer:bufValues offset:0 atIndex:3];
      [enc setBuffer:inBufX4 offset:0 atIndex:4];
      [enc setBuffer:outBufY4 offset:0 atIndex:5];
      [enc setBytes:&numLowDegreeRows length:sizeof(uint32_t) atIndex:6];
      uint32_t threads = numLowDegreeRows * 2;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, 256u), 1, 1)];
    }

    if (numHighDegreeRows > 0) {
      id<MTLComputePipelineState> pHigh;
      uint32_t effectiveHighWidth = highCoopWidth;
      if (highCoopWidth == 16 &&
          backend.getSpmm3rhsHybridHighCoop16StatelessF4Pipe()) {
        pHigh = backend.getSpmm3rhsHybridHighCoop16StatelessF4Pipe();
      } else {
        effectiveHighWidth = 8;
        pHigh = backend.getSpmm3rhsHybridHighCoop8StatelessF4Pipe();
      }
      [enc setComputePipelineState:pHigh];
      [enc setBuffer:bufHighDegreeRows offset:0 atIndex:0];
      [enc setBuffer:bufRowPtr offset:0 atIndex:1];
      [enc setBuffer:bufColIdx offset:0 atIndex:2];
      [enc setBuffer:bufValues offset:0 atIndex:3];
      [enc setBuffer:inBufX4 offset:0 atIndex:4];
      [enc setBuffer:outBufY4 offset:0 atIndex:5];
      [enc setBytes:&numHighDegreeRows length:sizeof(uint32_t) atIndex:6];
      uint32_t threads = numHighDegreeRows * effectiveHighWidth;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, 256u), 1, 1)];
    }
  }

private:
  /** Subtract the mean of the `count` elements of the target buffer. */
  void encodeComProjection(id<MTLComputeCommandEncoder> enc,
                           id<MTLBuffer> bufTarget,
                           const uint32_t count,
                           id<MTLComputePipelineState> reducePipe,
                           id<MTLComputePipelineState> finalizePipe,
                           id<MTLComputePipelineState> projectPipe,
                           const size_t bytesPerSimdSum)
  {
    const uint32_t tg_size = 256;
    const uint32_t num_tgs = (count + tg_size - 1) / tg_size;
    const size_t simdScratchBytes = bytesPerSimdSum * 8;

    [enc setComputePipelineState:reducePipe];
    [enc setBuffer:bufTarget offset:0 atIndex:0];
    [enc setBuffer:bufComPartial offset:0 atIndex:1];
    [enc setBytes:&count length:sizeof(uint32_t) atIndex:2];
    [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
    [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

    [enc setComputePipelineState:finalizePipe];
    [enc setBuffer:bufComPartial offset:0 atIndex:0];
    [enc setBuffer:bufComResult offset:0 atIndex:1];
    [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
    [enc setBytes:&count length:sizeof(uint32_t) atIndex:3];
    [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
    [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

    [enc setComputePipelineState:projectPipe];
    [enc setBuffer:bufTarget offset:0 atIndex:0];
    [enc setBuffer:bufComResult offset:0 atIndex:1];
    [enc setBytes:&count length:sizeof(uint32_t) atIndex:2];
    [enc dispatchThreads:MTLSizeMake(count, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(std::min(count, tg_size), 1, 1)];
  }

  const MetalFBSBackend& backend;

  // Matrix buffers (bufInvDiag is GPU-only private)
  id<MTLBuffer> bufRowPtr = nil;
  id<MTLBuffer> bufColIdx = nil;
  id<MTLBuffer> bufValues = nil;
  id<MTLBuffer> bufInvDiag = nil;

  // Hybrid degree buffers
  id<MTLBuffer> bufLowDegreeRows = nil;
  id<MTLBuffer> bufHighDegreeRows = nil;
  size_t capHybridRows = 0;
  uint32_t numLowDegreeRows = 0;
  uint32_t numHighDegreeRows = 0;

  // 1D tightly-packed float buffers (scratch buffers are GPU-only private)
  id<MTLBuffer> bufB = nil;
  id<MTLBuffer> bufX = nil;
  id<MTLBuffer> bufR = nil;
  id<MTLBuffer> bufP = nil;
  id<MTLBuffer> bufAp = nil;
  id<MTLBuffer> bufZ = nil;
  id<MTLBuffer> bufPartial = nil;
  id<MTLBuffer> bufCGState = nil;

  // 3D 16-byte aligned float4 buffers (scratch buffers are GPU-only private)
  id<MTLBuffer> bufB4 = nil;
  id<MTLBuffer> bufX4 = nil;
  id<MTLBuffer> bufR4 = nil;
  id<MTLBuffer> bufP4 = nil;
  id<MTLBuffer> bufAp4 = nil;
  id<MTLBuffer> bufPartial4 = nil;
  id<MTLBuffer> bufCGState3D = nil;

  // COM buffers (GPU-only private)
  id<MTLBuffer> bufComPartial = nil;
  id<MTLBuffer> bufComResult = nil;

  // Relaxation buffers
  id<MTLBuffer> bufSpringIndexA = nil;
  id<MTLBuffer> bufSpringIndexB = nil;
  id<MTLBuffer> bufSpringBoxOffset = nil;
  id<MTLBuffer> bufSpringContour = nil;
  id<MTLBuffer> bufSpringFlags = nil;
  id<MTLBuffer> bufFlaggedCounters = nil;

  // Tracked capacities
  size_t capRowPtr = 0;
  size_t capColIdx = 0;
  size_t capValues = 0;
  size_t capInvDiag = 0;
  size_t capN = 0;
  size_t capCgVectors = 0;
  size_t capPartial = 0;
  size_t capNodes4 = 0;
  size_t capCgVectors4 = 0;
  size_t capPartial4 = 0;
  size_t capComPartial = 0;
  size_t capSprings = 0;

  // Matrix fingerprint cache state
  MatrixFingerprint cachedMatrixFp = {};
  bool cachedMatrixValid = false;
  bool cachedInvDiagValid = false;
  bool cachedHybridValid = false;
};

/**
 * @brief Hands every solve a workspace of its own, while consecutive solves
 * keep reusing the buffers and the uploaded matrix of the previous one.
 */
class MetalFBSWorkspacePool
{
public:
  struct Release
  {
    void operator()(MetalFBSWorkspace* workspace) const
    {
      MetalFBSWorkspacePool::instance().release(
        std::unique_ptr<MetalFBSWorkspace>(workspace));
    }
  };
  using Lease = std::unique_ptr<MetalFBSWorkspace, Release>;

  static MetalFBSWorkspacePool& instance()
  {
    static MetalFBSWorkspacePool pool;
    return pool;
  }

  [[nodiscard]] Lease acquire()
  {
    {
      const std::lock_guard<std::mutex> lock(mutex);
      if (!idle.empty()) {
        Lease lease(idle.back().release());
        idle.pop_back();
        return lease;
      }
    }
    return Lease(new MetalFBSWorkspace(MetalFBSBackend::instance()));
  }

private:
  // bounds the GPU memory kept after a burst of concurrent solves
  static constexpr size_t kMaxIdleWorkspaces = 2;

  MetalFBSWorkspacePool() { idle.reserve(kMaxIdleWorkspaces); }

  void release(std::unique_ptr<MetalFBSWorkspace> workspace)
  {
    const std::lock_guard<std::mutex> lock(mutex);
    if (idle.size() < kMaxIdleWorkspaces) {
      idle.push_back(std::move(workspace));
    }
  }

  std::mutex mutex;
  std::vector<std::unique_ptr<MetalFBSWorkspace>> idle;
};

bool
isMetalAvailable()
{
  return MetalFBSBackend::instance().isAvailable();
}

Eigen::VectorXd
computeScalarMatrixVector3D_f64(const Eigen::SparseMatrix<double>& scalarA,
                                const Eigen::VectorXd& x)
{
  const Eigen::Index numNodes = scalarA.rows();
  RUNTIME_EXP_IFN(scalarA.cols() == numNodes,
                  "scalarA must be square in computeScalarMatrixVector3D_f64");
  RUNTIME_EXP_IFN(x.size() == 3 * numNodes,
                  "Vector x size must equal 3 * scalarA.rows()");

  Eigen::VectorXd y(3 * numNodes);
  if (numNodes == 0 || scalarA.nonZeros() == 0) {
    y.setZero();
    return y;
  }

  Eigen::SparseMatrix<double> compressedStorage;
  const Eigen::SparseMatrix<double>* src = &scalarA;
  if (!scalarA.isCompressed()) {
    compressedStorage = scalarA;
    compressedStorage.makeCompressed();
    src = &compressedStorage;
  }

  const Eigen::SparseMatrix<double>::StorageIndex* const outerPtr =
    src->outerIndexPtr();
  const Eigen::SparseMatrix<double>::StorageIndex* const innerPtr =
    src->innerIndexPtr();
  const double* const valPtr = src->valuePtr();
  const double* const xPtr = x.data();
  double* const yPtr = y.data();

#ifdef OPENMP_FOUND
#pragma omp parallel for schedule(static) if (src->nonZeros() > 16384)
#endif
  for (Eigen::Index row = 0; row < numNodes; ++row) {
    double sx = 0.0;
    double sy = 0.0;
    double sz = 0.0;
    const Eigen::SparseMatrix<double>::StorageIndex start = outerPtr[row];
    const Eigen::SparseMatrix<double>::StorageIndex end = outerPtr[row + 1];
    for (Eigen::SparseMatrix<double>::StorageIndex k = start; k < end; ++k) {
      const double v = valPtr[k];
      const Eigen::Index c3 = static_cast<Eigen::Index>(innerPtr[k]) * 3;
      sx += v * xPtr[c3 + 0];
      sy += v * xPtr[c3 + 1];
      sz += v * xPtr[c3 + 2];
    }
    const Eigen::Index r3 = row * 3;
    yPtr[r3 + 0] = sx;
    yPtr[r3 + 1] = sy;
    yPtr[r3 + 2] = sz;
  }
  return y;
}

// ============================================================================
// Multi-RHS 3D Block Conjugate Gradient Solver (Fused float4 + Per-Axis PCG)
// ============================================================================

namespace {

  /** Coordinates and iteration count of a float32 CG run on the GPU. */
  struct GpuCgRun
  {
    Eigen::VectorXd x;
    int iterations = 0;
  };

  struct SolveOutcome
  {
    Eigen::VectorXd x;
    int iterations = 0;
    /** Whether x fulfils the tolerance, as evaluated in float64. */
    bool converged = false;
  };

  [[nodiscard]] double relativeResidual(const Eigen::SparseMatrix<double>& A,
                                        const Eigen::MatrixXd& b,
                                        const Eigen::MatrixXd& x)
  {
    return (b - A * x).norm() / b.norm();
  }

  /**
   * @brief Float64 rescue of a solution `x` the GPU could not converge.
   *
   * @param x Best solution so far, one column per right-hand side; replaced if
   * a better one is found
   * @param iterationsDone Incremented by the iterations needed on the CPU
   * @return Whether x fulfils the tolerance
   */
  bool polishOnCpu(const Eigen::SparseMatrix<double>& A,
                   const Eigen::MatrixXd& b,
                   const double tolerance,
                   const int maxIterations,
                   const bool projectZeroModes,
                   Eigen::MatrixXd& x,
                   int& iterationsDone)
  {
    // direct solves of large 3D polymer networks suffer from O(N^2) fill-in
    constexpr Eigen::Index kMaxRowsForDirectSolve = 5000;
    // what to expect from a successful direct solve, even if the requested
    // tolerance is beyond the reach of float64
    constexpr double kDirectSolveResidual = 1e-10;

    if (!x.allFinite()) {
      x.setZero();
    }

    if (A.rows() <= kMaxRowsForDirectSolve) {
      pylimer_tools::utils::SparseLDLTSolver directSolver;
      if (directSolver.compute(A)) {
        Eigen::MatrixXd xDirect = directSolver.solve(b);
        if (projectZeroModes) {
          xDirect.rowwise() -= xDirect.colwise().mean().eval();
        }
        // (nearly) singular matrices can be factorized "successfully"
        const double residual = relativeResidual(A, b, xDirect);
        if (residual <= std::max(tolerance, kDirectSolveResidual)) {
          x = std::move(xDirect);
          return residual <= tolerance;
        }
      }
    }

    if (b.cols() == 3) {
      const Eigen::MatrixX3d b3 = b;
      Eigen::MatrixX3d x3 = x;
      const pylimer_tools::utils::BlockCgResult cgRes =
        pylimer_tools::utils::solveBlockJacobiCg<3>(
          A, b3, x3, tolerance, maxIterations, 1e-15);
      iterationsDone += static_cast<int>(cgRes.iterations);
      if (x3.allFinite()) {
        x = x3;
      }
    } else {
      Eigen::ConjugateGradient<Eigen::SparseMatrix<double>,
                               Eigen::Lower | Eigen::Upper,
                               Eigen::DiagonalPreconditioner<double>>
        cg;
      cg.setTolerance(tolerance);
      cg.setMaxIterations(maxIterations);
      cg.compute(A);
      if (cg.info() == Eigen::Success) {
        const Eigen::MatrixXd xCg = cg.solveWithGuess(b, x);
        iterationsDone += static_cast<int>(cg.iterations());
        if (xCg.allFinite()) {
          x = xCg;
        }
      }
    }
    return relativeResidual(A, b, x) <= tolerance;
  }

  /**
   * @brief Fused float4 Jacobi-preconditioned 3D CG with independent per-axis
   * scalars, zero setup roundtrips, and private GPU scratch buffers.
   *
   * The workspace must already hold the matrix.
   */
  GpuCgRun runGpuCg3D(MetalFBSWorkspace& ws,
                      const Eigen::SparseMatrix<double>& scalarA,
                      const Eigen::VectorXd& b,
                      const double tolerance,
                      const int maxIterations,
                      const Eigen::VectorXd& initialX,
                      const bool projectZeroModes,
                      const bool useJacobi)
  {
    const uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
    const uint32_t N = numNodes * 3;
    const MetalFBSBackend& backend = MetalFBSBackend::instance();

    @autoreleasepool {
      id<MTLCommandQueue> queue = backend.getQueue();
      const uint32_t tg_size = 256;
      const uint32_t num_tgs_vec = (numNodes + tg_size - 1) / tg_size;
      const size_t nnz = static_cast<size_t>(scalarA.nonZeros());
      const double avgEntriesPerRow =
        static_cast<double>(nnz) / static_cast<double>(numNodes);
      const bool useCoop4 = avgEntriesPerRow > 8.0;
      const uint32_t num_tgs_spmm =
        useCoop4 ? ((numNodes + 63) / 64) : num_tgs_vec;

      id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
      id<MTLBuffer> bufColIdx = ws.getBufColIdx();
      id<MTLBuffer> bufValues = ws.getBufValues();
      id<MTLBuffer> bufInvDiag = ws.getBufInvDiag();

      ws.ensureCgBuffers3D(numNodes, num_tgs_spmm);
      if (projectZeroModes) {
        ws.ensureComBuffers(num_tgs_vec);
      }
      id<MTLBuffer> bufB4 = ws.getBufB4();
      id<MTLBuffer> bufX4 = ws.getBufX4();
      id<MTLBuffer> bufR4 = ws.getBufR4();
      id<MTLBuffer> bufP4 = ws.getBufP4();
      id<MTLBuffer> bufAp4 = ws.getBufAp4();
      id<MTLBuffer> bufPartial4 = ws.getBufPartial4();
      id<MTLBuffer> bufState = ws.getBufCGState3D();

      ws.uploadVector3D(bufB4, b);
      const uint32_t hasInitialX =
        (static_cast<uint32_t>(initialX.size()) == N) ? 1u : 0u;
      if (hasInitialX != 0u) {
        ws.uploadVector3D(bufX4, initialX);
      }

      const uint32_t useJacobiU = useJacobi ? 1u : 0u;
      const uint32_t maxItersU = static_cast<uint32_t>(maxIterations);
      const double gpuFloat32Tol = std::max(tolerance, 1e-5);
      const float tolSq = static_cast<float>(gpuFloat32Tol * gpuFloat32Tol);
      const size_t simdScratchBytes = sizeof(simd_float4) * 8;

      id<MTLComputePipelineState> pSpmmDot =
        useCoop4 ? backend.getSpmm3rhsCoop4DotF4Pipe()
                 : backend.getSpmm3rhs1tDotF4Pipe();
      id<MTLComputePipelineState> pSpmmStateless =
        useCoop4 ? backend.getSpmm3rhsCoop4StatelessF4Pipe()
                 : backend.getSpmm3rhs1tStatelessF4Pipe();

      CGState3D* const statePtr = static_cast<CGState3D*>([bufState contents]);
      // Reset host-visible loop counters before batch 0 (GPU initializes full
      // CGState3D inside cg_init_state_3d at the start of batch 0).
      statePtr->iter = 0u;
      statePtr->maxIters = maxItersU;
      statePtr->converged = 0u;

      uint32_t batchSize = 25;
      bool isFirstBatch = true;

      // Batched GPU iteration loop (setup fused into batch 0, no redundant
      // buffer barriers inside the serial compute command encoder)
      while (statePtr->converged == 0u && statePtr->iter < statePtr->maxIters) {
        const uint32_t iterBase = statePtr->iter;
        const uint32_t remaining = statePtr->maxIters - iterBase;
        const uint32_t itersInBatch = std::min(batchSize, remaining);

        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

        bool encodedExtractInvDiag = false;
        if (isFirstBatch) {
          // 0a. Extract inverse diagonal on GPU if dirty
          encodedExtractInvDiag =
            ws.encodeExtractInvDiagIfNeeded(enc, numNodes, useJacobi);

          // 0b. If warm-started, compute Ap = A * x0
          if (hasInitialX != 0u) {
            [enc setComputePipelineState:pSpmmStateless];
            [enc setBuffer:bufRowPtr offset:0 atIndex:0];
            [enc setBuffer:bufColIdx offset:0 atIndex:1];
            [enc setBuffer:bufValues offset:0 atIndex:2];
            [enc setBuffer:bufX4 offset:0 atIndex:3];
            [enc setBuffer:bufAp4 offset:0 atIndex:4];
            [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
            [enc dispatchThreadgroups:MTLSizeMake(num_tgs_spmm, 1, 1)
                threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
          }

          // 0c. Fused initial r = b - Ap (or b), p = invD * r, dot(r, p)
          [enc setComputePipelineState:backend.getCgInitResPDot3DF4Pipe()];
          [enc setBuffer:bufX4 offset:0 atIndex:0];
          [enc setBuffer:bufB4 offset:0 atIndex:1];
          [enc setBuffer:bufAp4 offset:0 atIndex:2];
          [enc setBuffer:bufR4 offset:0 atIndex:3];
          [enc setBuffer:bufP4 offset:0 atIndex:4];
          [enc setBuffer:bufInvDiag offset:0 atIndex:5];
          [enc setBuffer:bufPartial4 offset:0 atIndex:6];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:7];
          [enc setBytes:&useJacobiU length:sizeof(uint32_t) atIndex:8];
          [enc setBytes:&hasInitialX length:sizeof(uint32_t) atIndex:9];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs_vec, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

          // 0d. Reduce initial rho and initialize CGState3D on GPU
          [enc setComputePipelineState:backend.getCgInitState3DPipe()];
          [enc setBuffer:bufPartial4 offset:0 atIndex:0];
          [enc setBuffer:bufState offset:0 atIndex:1];
          [enc setBytes:&num_tgs_vec length:sizeof(uint32_t) atIndex:2];
          [enc setBytes:&maxItersU length:sizeof(uint32_t) atIndex:3];
          [enc setBytes:&tolSq length:sizeof(float) atIndex:4];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        }

        for (uint32_t step = 0; step < itersInBatch; ++step) {
          // Step 1: Fused 3-RHS SpMM + per-axis dot(p, Ap)
          [enc setComputePipelineState:pSpmmDot];
          [enc setBuffer:bufRowPtr offset:0 atIndex:0];
          [enc setBuffer:bufColIdx offset:0 atIndex:1];
          [enc setBuffer:bufValues offset:0 atIndex:2];
          [enc setBuffer:bufP4 offset:0 atIndex:3];
          [enc setBuffer:bufAp4 offset:0 atIndex:4];
          [enc setBuffer:bufPartial4 offset:0 atIndex:5];
          [enc setBuffer:bufState offset:0 atIndex:6];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:7];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs_spmm, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

          // Step 2: Independent per-axis alpha = rho / pAp
          [enc setComputePipelineState:backend.getCgAlpha3DPipe()];
          [enc setBuffer:bufPartial4 offset:0 atIndex:0];
          [enc setBuffer:bufState offset:0 atIndex:1];
          [enc setBytes:&num_tgs_spmm length:sizeof(uint32_t) atIndex:2];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

          // Step 3: Fused x += alpha*p, r -= alpha*Ap, z = invD*r, dot(r, z)
          [enc
            setComputePipelineState:backend.getCgUpdateXRJacobiDot3DF4Pipe()];
          [enc setBuffer:bufX4 offset:0 atIndex:0];
          [enc setBuffer:bufR4 offset:0 atIndex:1];
          [enc setBuffer:bufP4 offset:0 atIndex:2];
          [enc setBuffer:bufAp4 offset:0 atIndex:3];
          [enc setBuffer:bufInvDiag offset:0 atIndex:4];
          [enc setBuffer:bufPartial4 offset:0 atIndex:5];
          [enc setBuffer:bufState offset:0 atIndex:6];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:7];
          [enc setBytes:&useJacobiU length:sizeof(uint32_t) atIndex:8];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs_vec, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

          // Step 4: Independent per-axis beta and convergence check
          [enc setComputePipelineState:backend.getCgBeta3DPipe()];
          [enc setBuffer:bufPartial4 offset:0 atIndex:0];
          [enc setBuffer:bufState offset:0 atIndex:1];
          [enc setBytes:&num_tgs_vec length:sizeof(uint32_t) atIndex:2];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

          // Step 5: p = invD * r + beta * p
          [enc setComputePipelineState:backend.getPcgUpdateP3DF4Pipe()];
          [enc setBuffer:bufP4 offset:0 atIndex:0];
          [enc setBuffer:bufR4 offset:0 atIndex:1];
          [enc setBuffer:bufInvDiag offset:0 atIndex:2];
          [enc setBuffer:bufState offset:0 atIndex:3];
          [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:4];
          [enc setBytes:&useJacobiU length:sizeof(uint32_t) atIndex:5];
          [enc dispatchThreads:MTLSizeMake(numNodes, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(
                                    std::min(numNodes, tg_size), 1, 1)];

          // Center-of-Mass Projection every 64 iterations (matches batchSize)
          if (projectZeroModes && ((iterBase + step + 1) % 64 == 0)) {
            ws.encodeComProjection3D(enc, bufX4, numNodes);
          }
        }

        [enc endEncoding];
        commitAndWait(cmd);

        if (encodedExtractInvDiag) {
          ws.markInvDiagValid();
        }
        if (isFirstBatch) {
          isFirstBatch = false;
          batchSize = 64;
        }
      }

      if (projectZeroModes) {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        ws.encodeComProjection3D(enc, bufX4, numNodes);
        [enc endEncoding];
        commitAndWait(cmd);
      }

      return { ws.downloadVector3D(bufX4, numNodes),
               static_cast<int>(statePtr->iter) };
    }
  }

  /** @brief Linear system whose matrix and solution are of the order of one. */
  struct NormalizedSystem
  {
    Eigen::SparseMatrix<double> matrix;
    Eigen::VectorXd rhs;
    Eigen::VectorXd initialX;
    /** Factor from the solution of this system to that of the original one */
    double solutionScale = 1.0;
  };

  /**
   * @brief Normalize a linear system, or return nothing if it already is.
   *
   * The kernels work in float32 and compare squared residuals to absolute
   * thresholds, hence, e.g. small spring constants would stop the iteration
   * right away. The scales are powers of two, such that scaling is exact.
   */
  std::optional<NormalizedSystem> normalizeSystem(
    const Eigen::SparseMatrix<double>& A,
    const Eigen::VectorXd& b,
    const Eigen::VectorXd& initialX,
    const double maxDiagonal)
  {
    const double maxSolution = detail::maxAbsCoeffOrZero(b) / maxDiagonal;
    if (!std::isnormal(maxDiagonal) || !std::isnormal(maxSolution)) {
      return std::nullopt;
    }
    const int matrixExponent = std::ilogb(maxDiagonal);
    const int solutionExponent = std::ilogb(maxSolution);
    if (matrixExponent == 0 && solutionExponent == 0) {
      return std::nullopt;
    }
    return NormalizedSystem{ A * std::ldexp(1.0, -matrixExponent),
                             b * std::ldexp(1.0,
                                            -matrixExponent - solutionExponent),
                             initialX * std::ldexp(1.0, -solutionExponent),
                             std::ldexp(1.0, solutionExponent) };
  }

  /**
   * @brief Solve for the coordinates, which are left in the workspace's
   * float4 coordinate buffer, too.
   */
  SolveOutcome solveInWorkspace3D(MetalFBSWorkspace& ws,
                                  const Eigen::SparseMatrix<double>& scalarA,
                                  const Eigen::VectorXd& b,
                                  const double tolerance,
                                  const int maxIterations,
                                  const Eigen::VectorXd& initialX,
                                  const bool projectZeroModes,
                                  const bool useJacobi,
                                  const int pinnedNode,
                                  const bool enableCpuFallback)
  {
    const Eigen::Index numNodes = scalarA.rows();
    const Eigen::Index numCoords = 3 * numNodes;
    INVALIDARG_EXP_IFN(b.size() == numCoords,
                       "b must have 3 entries per row of the matrix");

    if (numNodes == 0) {
      return { Eigen::VectorXd::Zero(0), 0, true };
    }
    const Eigen::VectorXd diagonal = scalarA.diagonal();
    const double maxDiagonal = detail::maxAbsCoeffOrZero(diagonal);
    if (detail::isEffectivelyZeroRhs(
          b, detail::computeZeroRhsTolerance(maxDiagonal))) {
      ws.uploadCoordinates3D(Eigen::VectorXd::Zero(numCoords));
      return { Eigen::VectorXd::Zero(numCoords), 1, true };
    }

    if (const std::optional<NormalizedSystem> system =
          normalizeSystem(scalarA, b, initialX, maxDiagonal);
        system.has_value()) {
      SolveOutcome outcome = solveInWorkspace3D(ws,
                                                system->matrix,
                                                system->rhs,
                                                tolerance,
                                                maxIterations,
                                                system->initialX,
                                                projectZeroModes,
                                                useJacobi,
                                                pinnedNode,
                                                enableCpuFallback);
      outcome.x *= system->solutionScale;
      ws.uploadCoordinates3D(outcome.x);
      return outcome;
    }

    // Pinned Reference Node: algebraically pin node r to fix rigid translation
    if (pinnedNode >= 0 &&
        static_cast<size_t>(pinnedNode) < static_cast<size_t>(scalarA.rows())) {
      size_t r = static_cast<size_t>(pinnedNode);
      Eigen::Vector3d xr = Eigen::Vector3d::Zero();
      if (initialX.size() >= static_cast<Eigen::Index>(3 * (r + 1))) {
        xr = initialX.segment<3>(static_cast<Eigen::Index>(3 * r));
      }

      Eigen::VectorXd b_pinned = b;
      std::vector<Eigen::Triplet<double>> pinnedTriplets;
      pinnedTriplets.reserve(static_cast<size_t>(scalarA.nonZeros()));

      for (int k = 0; k < scalarA.outerSize(); ++k) {
        for (Eigen::SparseMatrix<double>::InnerIterator it(scalarA, k); it;
             ++it) {
          size_t row = static_cast<size_t>(it.row());
          size_t col = static_cast<size_t>(it.col());
          if (row == r || col == r) {
            if (row == r && col == r) {
              pinnedTriplets.emplace_back(
                static_cast<int>(row), static_cast<int>(col), 1.0);
            } else if (col == r) {
              b_pinned.segment<3>(static_cast<Eigen::Index>(3 * row)) -=
                it.value() * xr;
            }
          } else {
            pinnedTriplets.emplace_back(
              static_cast<int>(row), static_cast<int>(col), it.value());
          }
        }
      }
      b_pinned.segment<3>(static_cast<Eigen::Index>(3 * r)) = 1.0 * xr;

      Eigen::SparseMatrix<double> scalarA_pinned(scalarA.rows(),
                                                 scalarA.cols());
      scalarA_pinned.setFromTriplets(pinnedTriplets.begin(),
                                     pinnedTriplets.end());
      scalarA_pinned.makeCompressed();

      // Solve the pinned SPD system without COM projection passes
      return solveInWorkspace3D(ws,
                                scalarA_pinned,
                                b_pinned,
                                tolerance,
                                maxIterations,
                                initialX,
                                /*projectZeroModes=*/false,
                                useJacobi,
                                /*pinnedNode=*/-1,
                                enableCpuFallback);
    }

    ws.uploadMatrixIfChanged(scalarA);
    GpuCgRun run = runGpuCg3D(ws,
                              scalarA,
                              b,
                              tolerance,
                              maxIterations,
                              initialX,
                              projectZeroModes,
                              useJacobi);
    SolveOutcome outcome{ std::move(run.x), run.iterations, false };

    const double bNorm = b.norm();
    Eigen::VectorXd r = b - computeScalarMatrixVector3D_f64(scalarA, outcome.x);
    double relRes = r.norm() / bNorm;
    bool coordinatesNeedUpload = false;

    // Mixed-precision iterative refinement when tolerance is tighter than
    // float32 floor (~1e-5).
    if (tolerance < 1e-5) {
      constexpr int kMaxRefineSteps = 6;
      for (int step = 0;
           step < kMaxRefineSteps && relRes > tolerance &&
           std::isfinite(relRes) && outcome.iterations < maxIterations;
           ++step) {
        const double rNorm = r.norm();
        const GpuCgRun defect =
          runGpuCg3D(ws,
                     scalarA,
                     r / rNorm,
                     std::clamp(tolerance / relRes, 1e-5, 1e-2),
                     maxIterations - outcome.iterations,
                     Eigen::VectorXd(),
                     projectZeroModes,
                     useJacobi);
        coordinatesNeedUpload = true;
        outcome.iterations += defect.iterations;
        Eigen::VectorXd candidate = outcome.x + rNorm * defect.x;
        Eigen::VectorXd candidateR =
          b - computeScalarMatrixVector3D_f64(scalarA, candidate);
        const double candidateRelRes = candidateR.norm() / bNorm;
        if (!(candidateRelRes < relRes)) {
          break;
        }
        const bool isStagnating = candidateRelRes >= relRes * 0.95;
        outcome.x = std::move(candidate);
        r = std::move(candidateR);
        relRes = candidateRelRes;
        if (isStagnating) {
          break;
        }
      }
    }
    outcome.converged = relRes <= tolerance;

    // Fallback to CPU double-precision solver on ill-conditioned systems when
    // GPU did not reach requested tolerance (checked in exact float64)
    if (enableCpuFallback && !outcome.converged) {
      const Eigen::MatrixXd bCols = b.reshaped<Eigen::RowMajor>(numNodes, 3);
      Eigen::MatrixXd xCols = outcome.x.reshaped<Eigen::RowMajor>(numNodes, 3);
      outcome.converged = polishOnCpu(scalarA,
                                      bCols,
                                      tolerance,
                                      maxIterations,
                                      projectZeroModes,
                                      xCols,
                                      outcome.iterations);
      outcome.x = xCols.reshaped<Eigen::RowMajor>();
      coordinatesNeedUpload = true;
    }

    if (coordinatesNeedUpload) {
      ws.uploadCoordinates3D(outcome.x);
    }
    return outcome;
  }

} // namespace

Eigen::VectorXd
solveSLEMetalCG3D(const Eigen::SparseMatrix<double>& scalarA,
                  const Eigen::VectorXd& b,
                  double tolerance,
                  int maxIterations,
                  int& iterationsDone,
                  const Eigen::VectorXd& initialX,
                  bool projectZeroModes,
                  bool useJacobi,
                  int pinnedNode,
                  bool enableCpuFallback)
{
  RUNTIME_EXP_IFN(MetalFBSBackend::instance().isAvailable(),
                  "Metal GPU backend is not available on this device");
  const MetalFBSWorkspacePool::Lease lease =
    MetalFBSWorkspacePool::instance().acquire();
  SolveOutcome outcome = solveInWorkspace3D(*lease,
                                            scalarA,
                                            b,
                                            tolerance,
                                            maxIterations,
                                            initialX,
                                            projectZeroModes,
                                            useJacobi,
                                            pinnedNode,
                                            enableCpuFallback);
  iterationsDone = outcome.iterations;
  return std::move(outcome.x);
}

// ============================================================================
// General / 1D Solvers (tightly-packed float buffers, fused setup)
// ============================================================================

Eigen::VectorXd
solveSLEMetalCG(const Eigen::SparseMatrix<double>& A,
                const Eigen::VectorXd& b,
                double tolerance,
                int maxIterations,
                int& iterationsDone,
                const Eigen::VectorXd& initialX,
                bool projectZeroModes,
                bool useJacobi,
                bool enableCpuFallback)
{
  // Check if A is an N x N scalar Laplacian for a 3N vector b
  if (b.size() == A.rows() * 3 && A.rows() > 0) {
    return solveSLEMetalCG3D(A,
                             b,
                             tolerance,
                             maxIterations,
                             iterationsDone,
                             initialX,
                             projectZeroModes,
                             useJacobi,
                             /*pinnedNode=*/-1,
                             enableCpuFallback);
  }

  Eigen::Index n = b.size();
  if (n == 0) {
    iterationsDone = 0;
    return Eigen::VectorXd::Zero(0);
  }
  const Eigen::VectorXd diagonal = A.diagonal();
  const double maxDiagonal = detail::maxAbsCoeffOrZero(diagonal);
  if (detail::isEffectivelyZeroRhs(
        b, detail::computeZeroRhsTolerance(maxDiagonal))) {
    iterationsDone = 1;
    return Eigen::VectorXd::Zero(n);
  }

  if (const std::optional<NormalizedSystem> system =
        normalizeSystem(A, b, initialX, maxDiagonal);
      system.has_value()) {
    return system->solutionScale * solveSLEMetalCG(system->matrix,
                                                   system->rhs,
                                                   tolerance,
                                                   maxIterations,
                                                   iterationsDone,
                                                   system->initialX,
                                                   projectZeroModes,
                                                   useJacobi,
                                                   enableCpuFallback);
  }

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(),
                  "Metal GPU backend is not available on this device");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;

    const uint32_t N = static_cast<uint32_t>(n);
    const uint32_t tg_size = 256;
    const uint32_t num_tgs = (N + tg_size - 1) / tg_size;
    const size_t simdScratchBytes = sizeof(float) * 8;

    ws.uploadMatrixIfChanged(A);
    id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdx = ws.getBufColIdx();
    id<MTLBuffer> bufValues = ws.getBufValues();
    id<MTLBuffer> bufInvDiag = ws.getBufInvDiag();

    ws.ensureCgBuffers1D(N, num_tgs);
    if (projectZeroModes) {
      ws.ensureComBuffers(num_tgs);
    }
    id<MTLBuffer> bufB = ws.getBufB();
    id<MTLBuffer> bufX = ws.getBufX();
    id<MTLBuffer> bufR = ws.getBufR();
    id<MTLBuffer> bufP = ws.getBufP();
    id<MTLBuffer> bufAp = ws.getBufAp();
    id<MTLBuffer> bufZ = ws.getBufZ();
    id<MTLBuffer> bufPartial = ws.getBufPartial();
    id<MTLBuffer> bufState = ws.getBufCGState();

    mapFloats(bufB, N) = b.cast<float>();
    const uint32_t hasInitialX = (initialX.size() == n) ? 1u : 0u;
    if (hasInitialX != 0u) {
      mapFloats(bufX, N) = initialX.cast<float>();
    }

    const uint32_t useJacobiU = useJacobi ? 1u : 0u;
    const uint32_t maxItersU = static_cast<uint32_t>(maxIterations);
    const uint32_t totalSpmvThreads = N * 8;
    const double gpuFloat32Tol = std::max(tolerance, 1e-5);
    const float tolSq = static_cast<float>(gpuFloat32Tol * gpuFloat32Tol);

    CGState* const statePtr = static_cast<CGState*>([bufState contents]);
    statePtr->iter = 0u;
    statePtr->maxIters = maxItersU;
    statePtr->converged = 0u;

    uint32_t batchSize = 25;
    bool isFirstBatch = true;

    while (statePtr->converged == 0u && statePtr->iter < statePtr->maxIters) {
      const uint32_t iterBase = statePtr->iter;
      const uint32_t remaining = statePtr->maxIters - iterBase;
      const uint32_t itersInBatch = std::min(batchSize, remaining);

      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];

      bool encodedExtractInvDiag = false;
      if (isFirstBatch) {
        encodedExtractInvDiag =
          ws.encodeExtractInvDiagIfNeeded(enc, N, useJacobi);

        if (hasInitialX != 0u) {
          [enc setComputePipelineState:backend.getSpmvCoopStatelessPipe()];
          [enc setBuffer:bufRowPtr offset:0 atIndex:0];
          [enc setBuffer:bufColIdx offset:0 atIndex:1];
          [enc setBuffer:bufValues offset:0 atIndex:2];
          [enc setBuffer:bufX offset:0 atIndex:3];
          [enc setBuffer:bufAp offset:0 atIndex:4];
          [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
          [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        }

        [enc setComputePipelineState:backend.getCgInitResPDot1DPipe()];
        [enc setBuffer:bufX offset:0 atIndex:0];
        [enc setBuffer:bufB offset:0 atIndex:1];
        [enc setBuffer:bufAp offset:0 atIndex:2];
        [enc setBuffer:bufR offset:0 atIndex:3];
        [enc setBuffer:bufP offset:0 atIndex:4];
        [enc setBuffer:bufInvDiag offset:0 atIndex:5];
        [enc setBuffer:bufPartial offset:0 atIndex:6];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:7];
        [enc setBytes:&useJacobiU length:sizeof(uint32_t) atIndex:8];
        [enc setBytes:&hasInitialX length:sizeof(uint32_t) atIndex:9];
        [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

        [enc setComputePipelineState:backend.getCgInitState1DPipe()];
        [enc setBuffer:bufPartial offset:0 atIndex:0];
        [enc setBuffer:bufState offset:0 atIndex:1];
        [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
        [enc setBytes:&maxItersU length:sizeof(uint32_t) atIndex:3];
        [enc setBytes:&tolSq length:sizeof(float) atIndex:4];
        [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
      }

      for (uint32_t step = 0; step < itersInBatch; ++step) {
        [enc setComputePipelineState:backend.getSpmvCoopPipe()];
        [enc setBuffer:bufRowPtr offset:0 atIndex:0];
        [enc setBuffer:bufColIdx offset:0 atIndex:1];
        [enc setBuffer:bufValues offset:0 atIndex:2];
        [enc setBuffer:bufP offset:0 atIndex:3];
        [enc setBuffer:bufAp offset:0 atIndex:4];
        [enc setBuffer:bufState offset:0 atIndex:5];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:6];
        [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

        [enc setComputePipelineState:backend.getDotPipe()];
        [enc setBuffer:bufP offset:0 atIndex:0];
        [enc setBuffer:bufAp offset:0 atIndex:1];
        [enc setBuffer:bufPartial offset:0 atIndex:2];
        [enc setBuffer:bufState offset:0 atIndex:3];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:4];
        [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

        [enc setComputePipelineState:backend.getCgAlphaPipe()];
        [enc setBuffer:bufPartial offset:0 atIndex:0];
        [enc setBuffer:bufState offset:0 atIndex:1];
        [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

        [enc setComputePipelineState:backend.getCgUpdateXRPipe()];
        [enc setBuffer:bufX offset:0 atIndex:0];
        [enc setBuffer:bufR offset:0 atIndex:1];
        [enc setBuffer:bufP offset:0 atIndex:2];
        [enc setBuffer:bufAp offset:0 atIndex:3];
        [enc setBuffer:bufState offset:0 atIndex:4];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(N, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(N, tg_size), 1, 1)];

        if (useJacobi) {
          [enc setComputePipelineState:backend.getPcgJacobiDot1DPipe()];
          [enc setBuffer:bufInvDiag offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufZ offset:0 atIndex:2];
          [enc setBuffer:bufPartial offset:0 atIndex:3];
          [enc setBuffer:bufState offset:0 atIndex:4];
          [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        } else {
          [enc setComputePipelineState:backend.getDotPipe()];
          [enc setBuffer:bufR offset:0 atIndex:0];
          [enc setBuffer:bufR offset:0 atIndex:1];
          [enc setBuffer:bufPartial offset:0 atIndex:2];
          [enc setBuffer:bufState offset:0 atIndex:3];
          [enc setBytes:&N length:sizeof(uint32_t) atIndex:4];
          [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
          [enc dispatchThreadgroups:MTLSizeMake(num_tgs, 1, 1)
              threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];
        }

        [enc setComputePipelineState:backend.getCgBetaPipe()];
        [enc setBuffer:bufPartial offset:0 atIndex:0];
        [enc setBuffer:bufState offset:0 atIndex:1];
        [enc setBytes:&num_tgs length:sizeof(uint32_t) atIndex:2];
        [enc setThreadgroupMemoryLength:simdScratchBytes atIndex:0];
        [enc dispatchThreadgroups:MTLSizeMake(1, 1, 1)
            threadsPerThreadgroup:MTLSizeMake(tg_size, 1, 1)];

        [enc setComputePipelineState:backend.getPcgUpdateP1DPipe()];
        [enc setBuffer:bufP offset:0 atIndex:0];
        [enc setBuffer:useJacobi ? bufZ : bufR offset:0 atIndex:1];
        [enc setBuffer:bufState offset:0 atIndex:2];
        [enc setBytes:&N length:sizeof(uint32_t) atIndex:3];
        [enc dispatchThreads:MTLSizeMake(N, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(N, tg_size), 1, 1)];

        if (projectZeroModes && ((iterBase + step + 1) % 25 == 0)) {
          ws.encodeComProjection1D(enc, bufX, N);
        }
      }

      [enc endEncoding];
      commitAndWait(cmd);

      if (encodedExtractInvDiag) {
        ws.markInvDiagValid();
      }
      if (isFirstBatch) {
        isFirstBatch = false;
        batchSize = 64;
      }
    }

    if (projectZeroModes) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      ws.encodeComProjection1D(enc, bufX, N);
      [enc endEncoding];
      commitAndWait(cmd);
    }

    iterationsDone = static_cast<int>(statePtr->iter);
    Eigen::VectorXd res = mapFloats(bufX, N).cast<double>();

    if (enableCpuFallback && !(relativeResidual(A, b, res) <= tolerance)) {
      Eigen::MatrixXd xCols = res;
      polishOnCpu(A,
                  b,
                  tolerance,
                  maxIterations,
                  projectZeroModes,
                  xCols,
                  iterationsDone);
      res = xCols.col(0);
    }

    return res;
  }
}

// ============================================================================
// End-to-End GPU Relaxation Evaluation
// ============================================================================

namespace {

  /** Evaluate the springs between the float4 coordinates held by workspace. */
  SpringEvaluationResult evaluateSpringsInWorkspace(
    MetalFBSWorkspace& ws,
    const uint32_t numNodes,
    const SpringRelaxationData& springData)
  {
    SpringEvaluationResult result;
    result.springFlags.resize(springData.numSprings, 0);
    if (springData.numSprings == 0 || (springData.breakingThreshold <= 0.0 &&
                                       springData.inactiveCutoff <= 0.0)) {
      return result;
    }

    const MetalFBSBackend& backend = MetalFBSBackend::instance();
    @autoreleasepool {
      id<MTLCommandQueue> queue = backend.getQueue();
      uint32_t S = static_cast<uint32_t>(springData.numSprings);

      ws.ensureSpringBuffers(S);
      id<MTLBuffer> bufCoords4 = ws.getBufX4();
      id<MTLBuffer> bufIdxA = ws.getBufSpringIndexA();
      id<MTLBuffer> bufIdxB = ws.getBufSpringIndexB();
      id<MTLBuffer> bufBoxOffset = ws.getBufSpringBoxOffset();
      id<MTLBuffer> bufContour = ws.getBufSpringContour();
      id<MTLBuffer> bufFlags = ws.getBufSpringFlags();
      id<MTLBuffer> bufCounters = ws.getBufFlaggedCounters();

      uint32_t* idxAMem = static_cast<uint32_t*>([bufIdxA contents]);
      uint32_t* idxBMem = static_cast<uint32_t*>([bufIdxB contents]);
      float* boxOffsetMem = static_cast<float*>([bufBoxOffset contents]);
      float* contourMem = static_cast<float*>([bufContour contents]);

      for (size_t s = 0; s < springData.numSprings; ++s) {
        idxAMem[s] = static_cast<uint32_t>(springData.springIndexA[s]);
        idxBMem[s] = static_cast<uint32_t>(springData.springIndexB[s]);
        const bool hasNoLength =
          springData.assumeBoxLargeEnough &&
          springData.springIndexA[s] == springData.springIndexB[s];
        for (size_t dir = 0; dir < 3; ++dir) {
          boxOffsetMem[3 * s + dir] =
            hasNoLength
              ? 0.0f
              : static_cast<float>(springData.springBoxOffset[3 * s + dir]);
        }
        contourMem[s] = static_cast<float>(springData.springContourLength[s]);
      }

      uint32_t* countersMem = static_cast<uint32_t*>([bufCounters contents]);
      countersMem[0] = 0;
      countersMem[1] = 0;
      countersMem[2] = 0;

      float breakingThreshold =
        static_cast<float>(springData.breakingThreshold);
      float inactiveCutoff = static_cast<float>(springData.inactiveCutoff);

      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:backend.getEvalSpringsF4Pipe()];
      [enc setBuffer:bufCoords4 offset:0 atIndex:0];
      [enc setBuffer:bufIdxA offset:0 atIndex:1];
      [enc setBuffer:bufIdxB offset:0 atIndex:2];
      [enc setBuffer:bufBoxOffset offset:0 atIndex:3];
      [enc setBuffer:bufContour offset:0 atIndex:4];
      [enc setBuffer:bufFlags offset:0 atIndex:5];
      [enc setBuffer:bufCounters offset:0 atIndex:6];
      uint32_t is2DUint = springData.is2D ? 1u : 0u;
      [enc setBytes:&breakingThreshold length:sizeof(float) atIndex:7];
      [enc setBytes:&inactiveCutoff length:sizeof(float) atIndex:8];
      [enc setBytes:&S length:sizeof(uint32_t) atIndex:9];
      [enc setBytes:&is2DUint length:sizeof(uint32_t) atIndex:10];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:11];

      uint32_t tg_size = 256;
      [enc dispatchThreads:MTLSizeMake(S, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(S, tg_size), 1, 1)];

      [enc endEncoding];
      commitAndWait(cmd);

      result.numBroken = countersMem[0];
      result.numInactive = countersMem[1];
      result.totalFlagged = countersMem[2];

      if (result.totalFlagged > 0) {
        const uint32_t* const flagsMem =
          static_cast<const uint32_t*>([bufFlags contents]);
        std::copy_n(
          flagsMem, springData.numSprings, result.springFlags.begin());
      }

      return result;
    }
  }

} // namespace

SpringEvaluationResult
evaluateSpringStrainAndInactivityMetal(const Eigen::VectorXd& coordinates,
                                       const SpringRelaxationData& springData)
{
  INVALIDARG_EXP_IFN(coordinates.size() % 3 == 0,
                     "coordinates must have 3 entries per node");
  RUNTIME_EXP_IFN(MetalFBSBackend::instance().isAvailable(),
                  "Metal GPU backend is not available on this device");

  const MetalFBSWorkspacePool::Lease lease =
    MetalFBSWorkspacePool::instance().acquire();
  lease->uploadCoordinates3D(coordinates);
  return evaluateSpringsInWorkspace(
    *lease, static_cast<uint32_t>(coordinates.size() / 3), springData);
}

Eigen::VectorXd
spmvMetal3DCoop(const Eigen::SparseMatrix<double>& scalarA,
                const Eigen::VectorXd& x,
                uint32_t coopWidth)
{
  uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
  uint32_t N = numNodes * 3;
  RUNTIME_EXP_IFN(static_cast<size_t>(x.size()) == static_cast<size_t>(N),
                  "Vector x size must equal scalarA.rows() * 3 for 3D SpMV");
  if (numNodes == 0) {
    return Eigen::VectorXd::Zero(0);
  }

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(), "Metal backend unavailable");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;
    uint32_t tg_size = 256;

    ws.uploadMatrixIfChanged(scalarA);
    id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdx = ws.getBufColIdx();
    id<MTLBuffer> bufValues = ws.getBufValues();

    ws.ensureCommonVectorBuffers3D(numNodes);
    id<MTLBuffer> bufX4 = ws.getBufX4();
    id<MTLBuffer> bufOut4 = ws.getBufB4();

    ws.uploadVector3D(bufX4, x);

    id<MTLComputePipelineState> pipe = nil;
    uint32_t width = coopWidth;
    if (width == 0) {
      double avgEntries =
        static_cast<double>(scalarA.nonZeros()) / static_cast<double>(numNodes);
      pipe = backend.getAdaptiveSpmm3rhsStatelessF4Pipe(avgEntries, width);
    } else if (width == 1) {
      pipe = backend.getSpmm3rhs1tStatelessF4Pipe();
    } else if (width == 2) {
      pipe = backend.getSpmm3rhsCoop2StatelessF4Pipe();
    } else if (width == 4) {
      pipe = backend.getSpmm3rhsCoop4StatelessF4Pipe();
    } else {
      width = 8;
      pipe = backend.getSpmm3rhsCoop8StatelessF4Pipe();
    }

    uint32_t totalSpmvThreads = numNodes * width;
    id<MTLCommandBuffer> cmd = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:pipe];
    [enc setBuffer:bufRowPtr offset:0 atIndex:0];
    [enc setBuffer:bufColIdx offset:0 atIndex:1];
    [enc setBuffer:bufValues offset:0 atIndex:2];
    [enc setBuffer:bufX4 offset:0 atIndex:3];
    [enc setBuffer:bufOut4 offset:0 atIndex:4];
    [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
    [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(totalSpmvThreads, tg_size), 1, 1)];
    [enc endEncoding];
    commitAndWait(cmd);

    return ws.downloadVector3D(bufOut4, numNodes);
  }
}

Eigen::VectorXd
spmvMetal3D(const Eigen::SparseMatrix<double>& scalarA,
            const Eigen::VectorXd& x)
{
  return spmvMetal3DCoop(scalarA, x, 0);
}

Eigen::VectorXd
spmvMetal(const Eigen::SparseMatrix<double>& A, const Eigen::VectorXd& x)
{
  uint32_t N = static_cast<uint32_t>(A.rows());
  RUNTIME_EXP_IFN(static_cast<size_t>(x.size()) == static_cast<size_t>(N),
                  "Vector x size must equal A.rows()");
  if (N == 0) {
    return Eigen::VectorXd::Zero(0);
  }

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(), "Metal backend unavailable");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;
    uint32_t tg_size = 256;

    ws.uploadMatrixIfChanged(A);
    id<MTLBuffer> bufRowPtr = ws.getBufRowPtr();
    id<MTLBuffer> bufColIdx = ws.getBufColIdx();
    id<MTLBuffer> bufValues = ws.getBufValues();

    ws.ensureCommonVectorBuffers1D(N);
    id<MTLBuffer> bufX = ws.getBufX();
    id<MTLBuffer> bufOut = ws.getBufB();

    mapFloats(bufX, N) = x.cast<float>();

    uint32_t totalSpmvThreads = N * 8;
    id<MTLCommandBuffer> cmd = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    [enc setComputePipelineState:backend.getSpmvCoopStatelessPipe()];
    [enc setBuffer:bufRowPtr offset:0 atIndex:0];
    [enc setBuffer:bufColIdx offset:0 atIndex:1];
    [enc setBuffer:bufValues offset:0 atIndex:2];
    [enc setBuffer:bufX offset:0 atIndex:3];
    [enc setBuffer:bufOut offset:0 atIndex:4];
    [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
    [enc dispatchThreads:MTLSizeMake(totalSpmvThreads, 1, 1)
      threadsPerThreadgroup:MTLSizeMake(
                              std::min(totalSpmvThreads, tg_size), 1, 1)];
    [enc endEncoding];
    commitAndWait(cmd);

    return mapFloats(bufOut, N).cast<double>();
  }
}

Eigen::VectorXd
solveSLEMetalCG3DPinned(const Eigen::SparseMatrix<double>& scalarA,
                        const Eigen::VectorXd& b,
                        double tolerance,
                        int maxIterations,
                        int& iterationsDone,
                        const Eigen::VectorXd& initialX,
                        size_t pinnedNode,
                        bool useJacobi,
                        bool enableCpuFallback)
{
  return solveSLEMetalCG3D(scalarA,
                           b,
                           tolerance,
                           maxIterations,
                           iterationsDone,
                           initialX,
                           /*projectZeroModes=*/false,
                           useJacobi,
                           static_cast<int>(pinnedNode),
                           enableCpuFallback);
}

Eigen::VectorXd
spmvMetal3DHybrid(const Eigen::SparseMatrix<double>& scalarA,
                  const Eigen::VectorXd& x,
                  uint32_t highCoopWidth)
{
  Eigen::Index numNodesIndex = scalarA.rows();
  uint32_t numNodes = static_cast<uint32_t>(numNodesIndex);
  uint32_t N = numNodes * 3;
  RUNTIME_EXP_IFN(static_cast<size_t>(x.size()) == static_cast<size_t>(N),
                  "Vector x size must equal scalarA.rows() * 3 for 3D SpMV");
  if (numNodes == 0)
    return Eigen::VectorXd::Zero(0);
  if (!scalarA.isCompressed()) {
    Eigen::SparseMatrix<double> compressed = scalarA;
    compressed.makeCompressed();
    return spmvMetal3DHybrid(compressed, x, highCoopWidth);
  }

  const MetalFBSBackend& backend = MetalFBSBackend::instance();
  RUNTIME_EXP_IFN(backend.isAvailable(), "Metal GPU backend is not available");

  @autoreleasepool {
    id<MTLCommandQueue> queue = backend.getQueue();
    const MetalFBSWorkspacePool::Lease lease =
      MetalFBSWorkspacePool::instance().acquire();
    MetalFBSWorkspace& ws = *lease;

    ws.uploadMatrixIfChanged(scalarA);
    ws.classifyDegrees(scalarA);

    ws.ensureCommonVectorBuffers3D(numNodes);
    id<MTLBuffer> bufIn4 = ws.getBufB4();
    id<MTLBuffer> bufOut4 = ws.getBufX4();

    ws.uploadVector3D(bufIn4, x);

    id<MTLCommandBuffer> cmd = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
    ws.encodeHybridSpmm3rhsStatelessF4(enc, bufIn4, bufOut4, highCoopWidth);
    [enc endEncoding];
    commitAndWait(cmd);

    return ws.downloadVector3D(bufOut4, numNodes);
  }
}

GpuRelaxationStepResult
runGpuRelaxationStep(const Eigen::SparseMatrix<double>& scalarA,
                     const Eigen::VectorXd& b,
                     double tolerance,
                     int maxIterations,
                     const SpringRelaxationData& springData,
                     const Eigen::VectorXd& initialX,
                     bool projectZeroModes,
                     bool useJacobi,
                     int pinnedNode,
                     bool enableCpuFallback)
{
  RUNTIME_EXP_IFN(MetalFBSBackend::instance().isAvailable(),
                  "Metal GPU backend is not available on this device");
  const MetalFBSWorkspacePool::Lease lease =
    MetalFBSWorkspacePool::instance().acquire();

  SolveOutcome outcome = solveInWorkspace3D(*lease,
                                            scalarA,
                                            b,
                                            tolerance,
                                            maxIterations,
                                            initialX,
                                            projectZeroModes,
                                            useJacobi,
                                            pinnedNode,
                                            enableCpuFallback);
  // Evaluates the float4 coordinates left in the leased workspace (no roundtrip
  // to the CPU; returns immediately when no thresholds are active).
  SpringEvaluationResult evalRes = evaluateSpringsInWorkspace(
    *lease, static_cast<uint32_t>(scalarA.rows()), springData);

  GpuRelaxationStepResult stepResult;
  stepResult.solverIterations = outcome.iterations;
  stepResult.converged = outcome.converged;
  stepResult.numBroken = evalRes.numBroken;
  stepResult.numInactive = evalRes.numInactive;
  stepResult.totalFlagged = evalRes.totalFlagged;
  stepResult.springFlags = std::move(evalRes.springFlags);
  stepResult.solutionCoordinates = std::move(outcome.x);

  return stepResult;
}

} // namespace pylimer_tools::sim::mehp
