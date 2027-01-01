#include "MetalForceBalanceBenchmarks.h"
#include "../../src/pylimer_tools_cpp/sim/MetalForceBalanceShaders.h"
#include "../../src/pylimer_tools_cpp/utils/MetalContext.h"
#include "../../src/pylimer_tools_cpp/utils/utilityMacros.h"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#import <simd/simd.h>

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <vector>

namespace pylimer_tools::sim::mehp {

namespace {

  using pylimer_tools::utils::commitAndWait;
  using pylimer_tools::utils::makeComputePipeline;
  using pylimer_tools::utils::makeSharedBuffer;
  using pylimer_tools::utils::MetalContext;

  struct BenchmarkPipelines
  {
    id<MTLComputePipelineState> spmvCoop8Stateless = nil;
    id<MTLComputePipelineState> spmm3rhs1tStatelessF4 = nil;
    id<MTLComputePipelineState> spmm3rhsCoop2StatelessF4 = nil;
    id<MTLComputePipelineState> spmm3rhsCoop4StatelessF4 = nil;
    id<MTLComputePipelineState> spmm3rhsCoop8StatelessF4 = nil;
    id<MTLComputePipelineState> spmm3rhsHybridLowCoop2StatelessF4 = nil;
    id<MTLComputePipelineState> spmm3rhsHybridHighCoop8StatelessF4 = nil;
    bool available = false;

    static const BenchmarkPipelines& instance()
    {
      static const BenchmarkPipelines pipes;
      return pipes;
    }

  private:
    BenchmarkPipelines()
    {
      MetalContext& ctx = MetalContext::instance();
      if (!ctx.isAvailable()) {
        return;
      }
      @autoreleasepool {
        id<MTLDevice> device = ctx.getDevice();
        NSString* source =
          [NSString stringWithUTF8String:detail::metalForceBalanceShaders];
        NSError* error = nil;
        id<MTLLibrary> library = [device newLibraryWithSource:source
                                                      options:nil
                                                        error:&error];
        if (!library) {
          return;
        }
        spmvCoop8Stateless =
          makeComputePipeline(device, library, @"csr_spmv_coop8_stateless");
        spmm3rhs1tStatelessF4 = makeComputePipeline(
          device, library, @"csr_spmm_3rhs_1t_stateless_f4");
        spmm3rhsCoop2StatelessF4 = makeComputePipeline(
          device, library, @"csr_spmm_3rhs_coop2_stateless_f4");
        spmm3rhsCoop4StatelessF4 = makeComputePipeline(
          device, library, @"csr_spmm_3rhs_coop4_stateless_f4");
        spmm3rhsCoop8StatelessF4 = makeComputePipeline(
          device, library, @"csr_spmm_3rhs_coop8_stateless_f4");
        spmm3rhsHybridLowCoop2StatelessF4 = makeComputePipeline(
          device, library, @"csr_spmm_3rhs_hybrid_low_coop2_stateless_f4");
        spmm3rhsHybridHighCoop8StatelessF4 = makeComputePipeline(
          device, library, @"csr_spmm_3rhs_hybrid_high_coop8_stateless_f4");
        available = spmvCoop8Stateless && spmm3rhs1tStatelessF4 &&
                    spmm3rhsCoop2StatelessF4 && spmm3rhsCoop4StatelessF4 &&
                    spmm3rhsCoop8StatelessF4 &&
                    spmm3rhsHybridLowCoop2StatelessF4 &&
                    spmm3rhsHybridHighCoop8StatelessF4;
      }
    }
  };

  struct CsrBuffers
  {
    id<MTLBuffer> rowPtr = nil;
    id<MTLBuffer> colIdx = nil;
    id<MTLBuffer> values = nil;
  };

  CsrBuffers uploadCompressedCsr(id<MTLDevice> device,
                                 const Eigen::SparseMatrix<double>& matrix)
  {
    Eigen::SparseMatrix<double> compressedStorage;
    const Eigen::SparseMatrix<double>* src = &matrix;
    if (!matrix.isCompressed()) {
      compressedStorage = matrix;
      compressedStorage.makeCompressed();
      src = &compressedStorage;
    }
    const size_t numRows = static_cast<size_t>(src->rows());
    const size_t nnz = static_cast<size_t>(src->nonZeros());

    CsrBuffers buffers;
    buffers.rowPtr = makeSharedBuffer(
      device, std::max<size_t>(1, numRows + 1) * sizeof(uint32_t));
    buffers.colIdx =
      makeSharedBuffer(device, std::max<size_t>(1, nnz) * sizeof(uint32_t));
    buffers.values =
      makeSharedBuffer(device, std::max<size_t>(1, nnz) * sizeof(float));

    uint32_t* const rowMem = static_cast<uint32_t*>([buffers.rowPtr contents]);
    std::copy_n(src->outerIndexPtr(), numRows + 1, rowMem);

    uint32_t* const colMem = static_cast<uint32_t*>([buffers.colIdx contents]);
    float* const valMem = static_cast<float*>([buffers.values contents]);
    const Eigen::SparseMatrix<double>::StorageIndex* const innerPtr =
      src->innerIndexPtr();
    const double* const valPtr = src->valuePtr();
    for (size_t i = 0; i < nnz; ++i) {
      colMem[i] = static_cast<uint32_t>(innerPtr[i]);
      valMem[i] = static_cast<float>(valPtr[i]);
    }
    return buffers;
  }

  void uploadVector3D(id<MTLBuffer> buf, const Eigen::VectorXd& vec)
  {
    const Eigen::Index numNodes = vec.size() / 3;
    simd_float4* const dst = static_cast<simd_float4*>([buf contents]);
    for (Eigen::Index i = 0; i < numNodes; ++i) {
      dst[i] = simd_make_float4(static_cast<float>(vec[3 * i + 0]),
                                static_cast<float>(vec[3 * i + 1]),
                                static_cast<float>(vec[3 * i + 2]),
                                0.0f);
    }
  }

  void encodeHybridDispatch(id<MTLComputeCommandEncoder> enc,
                            const BenchmarkPipelines& pipes,
                            const CsrBuffers& csr,
                            id<MTLBuffer> bufLowRows,
                            uint32_t numLowRows,
                            id<MTLBuffer> bufHighRows,
                            uint32_t numHighRows,
                            id<MTLBuffer> bufIn4,
                            id<MTLBuffer> bufOut4)
  {
    if (numLowRows > 0) {
      [enc setComputePipelineState:pipes.spmm3rhsHybridLowCoop2StatelessF4];
      [enc setBuffer:bufLowRows offset:0 atIndex:0];
      [enc setBuffer:csr.rowPtr offset:0 atIndex:1];
      [enc setBuffer:csr.colIdx offset:0 atIndex:2];
      [enc setBuffer:csr.values offset:0 atIndex:3];
      [enc setBuffer:bufIn4 offset:0 atIndex:4];
      [enc setBuffer:bufOut4 offset:0 atIndex:5];
      [enc setBytes:&numLowRows length:sizeof(uint32_t) atIndex:6];
      const uint32_t threads = numLowRows * 2;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, 256u), 1, 1)];
    }
    if (numHighRows > 0) {
      [enc setComputePipelineState:pipes.spmm3rhsHybridHighCoop8StatelessF4];
      [enc setBuffer:bufHighRows offset:0 atIndex:0];
      [enc setBuffer:csr.rowPtr offset:0 atIndex:1];
      [enc setBuffer:csr.colIdx offset:0 atIndex:2];
      [enc setBuffer:csr.values offset:0 atIndex:3];
      [enc setBuffer:bufIn4 offset:0 atIndex:4];
      [enc setBuffer:bufOut4 offset:0 atIndex:5];
      [enc setBytes:&numHighRows length:sizeof(uint32_t) atIndex:6];
      const uint32_t threads = numHighRows * 8;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, 256u), 1, 1)];
    }
  }

} // namespace

CoopBenchmarkResult
benchmarkCoopWidthsMetal(const Eigen::SparseMatrix<double>& scalarA,
                         int numRepetitions)
{
  CoopBenchmarkResult res;
  const uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
  const uint32_t N = numNodes * 3;
  if (numNodes == 0) {
    return res;
  }
  const BenchmarkPipelines& pipes = BenchmarkPipelines::instance();
  if (!pipes.available) {
    return res;
  }

  const Eigen::VectorXd x = Eigen::VectorXd::Random(N);
  @autoreleasepool {
    MetalContext& ctx = MetalContext::instance();
    id<MTLDevice> device = ctx.getDevice();
    id<MTLCommandQueue> queue = ctx.getQueue();
    const uint32_t tgSize = 256;

    const CsrBuffers csr = uploadCompressedCsr(device, scalarA);
    id<MTLBuffer> bufX4 =
      makeSharedBuffer(device, numNodes * sizeof(simd_float4));
    id<MTLBuffer> bufAp4 =
      makeSharedBuffer(device, numNodes * sizeof(simd_float4));
    uploadVector3D(bufX4, x);

    const auto measureWidth = [&](id<MTLComputePipelineState> pipe,
                                  const uint32_t width) -> double {
      const uint32_t threads = numNodes * width;
      for (int i = 0; i < 5; ++i) {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:pipe];
        [enc setBuffer:csr.rowPtr offset:0 atIndex:0];
        [enc setBuffer:csr.colIdx offset:0 atIndex:1];
        [enc setBuffer:csr.values offset:0 atIndex:2];
        [enc setBuffer:bufX4 offset:0 atIndex:3];
        [enc setBuffer:bufAp4 offset:0 atIndex:4];
        [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(threads, tgSize), 1, 1)];
        [enc endEncoding];
        commitAndWait(cmd);
      }

      const std::chrono::high_resolution_clock::time_point t0 =
        std::chrono::high_resolution_clock::now();
      for (int i = 0; i < numRepetitions; ++i) {
        id<MTLCommandBuffer> cmd = [queue commandBuffer];
        id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
        [enc setComputePipelineState:pipe];
        [enc setBuffer:csr.rowPtr offset:0 atIndex:0];
        [enc setBuffer:csr.colIdx offset:0 atIndex:1];
        [enc setBuffer:csr.values offset:0 atIndex:2];
        [enc setBuffer:bufX4 offset:0 atIndex:3];
        [enc setBuffer:bufAp4 offset:0 atIndex:4];
        [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
        [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(std::min(threads, tgSize), 1, 1)];
        [enc endEncoding];
        commitAndWait(cmd);
      }
      const std::chrono::high_resolution_clock::time_point t1 =
        std::chrono::high_resolution_clock::now();
      return std::chrono::duration<double, std::milli>(t1 - t0).count();
    };

    res.timeCoop2_ms = measureWidth(pipes.spmm3rhsCoop2StatelessF4, 2);
    res.timeCoop4_ms = measureWidth(pipes.spmm3rhsCoop4StatelessF4, 4);
    res.timeCoop8_ms = measureWidth(pipes.spmm3rhsCoop8StatelessF4, 8);
    res.speedupCoop2Vs8 = res.timeCoop8_ms / std::max(res.timeCoop2_ms, 1e-6);
    res.speedupCoop4Vs8 = res.timeCoop8_ms / std::max(res.timeCoop4_ms, 1e-6);
    return res;
  }
}

SpmvBenchmarkResult
benchmarkSpMVMetal(const Eigen::SparseMatrix<double>& scalarA,
                   const Eigen::SparseMatrix<double>& fullA,
                   int numRepetitions)
{
  SpmvBenchmarkResult result;
  const uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
  const uint32_t N = numNodes * 3;
  const size_t nnz3D = static_cast<size_t>(scalarA.nonZeros());
  const size_t nnzFull = static_cast<size_t>(fullA.nonZeros());

  result.memory3D_bytes = sizeof(uint32_t) * (numNodes + 1) +
                          (sizeof(uint32_t) + sizeof(float)) * nnz3D;
  result.memoryFull_bytes =
    sizeof(uint32_t) * (N + 1) + (sizeof(uint32_t) + sizeof(float)) * nnzFull;
  result.bandwidthReductionRatio =
    static_cast<double>(result.memoryFull_bytes) /
    static_cast<double>(result.memory3D_bytes);

  const BenchmarkPipelines& pipes = BenchmarkPipelines::instance();
  if (!pipes.available || numNodes == 0) {
    return result;
  }

  @autoreleasepool {
    MetalContext& ctx = MetalContext::instance();
    id<MTLDevice> device = ctx.getDevice();
    id<MTLCommandQueue> queue = ctx.getQueue();
    const uint32_t tgSize = 256;

    const CsrBuffers csr3D = uploadCompressedCsr(device, scalarA);
    id<MTLBuffer> bufX4 =
      makeSharedBuffer(device, numNodes * sizeof(simd_float4));
    id<MTLBuffer> bufAp4 =
      makeSharedBuffer(device, numNodes * sizeof(simd_float4));
    uploadVector3D(bufX4, Eigen::VectorXd::Ones(N));

    const double avgEntries3D =
      static_cast<double>(nnz3D) / static_cast<double>(numNodes);
    const uint32_t width3D = (avgEntries3D <= 8.0) ? 1u : 4u;
    id<MTLComputePipelineState> pipe3D = (avgEntries3D <= 8.0)
                                           ? pipes.spmm3rhs1tStatelessF4
                                           : pipes.spmm3rhsCoop4StatelessF4;

    {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:pipe3D];
      [enc setBuffer:csr3D.rowPtr offset:0 atIndex:0];
      [enc setBuffer:csr3D.colIdx offset:0 atIndex:1];
      [enc setBuffer:csr3D.values offset:0 atIndex:2];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
      for (int w = 0; w < 25; ++w) {
        id<MTLBuffer> inBuf = (w % 2 == 0) ? bufX4 : bufAp4;
        id<MTLBuffer> outBuf = (w % 2 == 0) ? bufAp4 : bufX4;
        [enc setBuffer:inBuf offset:0 atIndex:3];
        [enc setBuffer:outBuf offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(numNodes * width3D, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
      }
      [enc endEncoding];
      commitAndWait(cmd);
    }

    const std::chrono::high_resolution_clock::time_point start3D =
      std::chrono::high_resolution_clock::now();
    id<MTLCommandBuffer> cmd3D = [queue commandBuffer];
    id<MTLComputeCommandEncoder> enc3D = [cmd3D computeCommandEncoder];
    [enc3D setComputePipelineState:pipe3D];
    [enc3D setBuffer:csr3D.rowPtr offset:0 atIndex:0];
    [enc3D setBuffer:csr3D.colIdx offset:0 atIndex:1];
    [enc3D setBuffer:csr3D.values offset:0 atIndex:2];
    [enc3D setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLBuffer> inBuf = (rep % 2 == 0) ? bufX4 : bufAp4;
      id<MTLBuffer> outBuf = (rep % 2 == 0) ? bufAp4 : bufX4;
      [enc3D setBuffer:inBuf offset:0 atIndex:3];
      [enc3D setBuffer:outBuf offset:0 atIndex:4];
      [enc3D dispatchThreads:MTLSizeMake(numNodes * width3D, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
    }
    [enc3D endEncoding];
    commitAndWait(cmd3D);
    const std::chrono::high_resolution_clock::time_point end3D =
      std::chrono::high_resolution_clock::now();
    const double gpuStart3D = [cmd3D GPUStartTime];
    const double gpuEnd3D = [cmd3D GPUEndTime];
    result.time3D_ms =
      (gpuEnd3D > gpuStart3D)
        ? ((gpuEnd3D - gpuStart3D) * 1000.0)
        : std::chrono::duration<double, std::milli>(end3D - start3D).count();

    const CsrBuffers csrFull = uploadCompressedCsr(device, fullA);
    id<MTLBuffer> bufX = makeSharedBuffer(device, N * sizeof(float));
    id<MTLBuffer> bufAp = makeSharedBuffer(device, N * sizeof(float));
    Eigen::Map<Eigen::VectorXf>(static_cast<float*>([bufX contents]), N)
      .setOnes();

    {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:pipes.spmvCoop8Stateless];
      [enc setBuffer:csrFull.rowPtr offset:0 atIndex:0];
      [enc setBuffer:csrFull.colIdx offset:0 atIndex:1];
      [enc setBuffer:csrFull.values offset:0 atIndex:2];
      [enc setBytes:&N length:sizeof(uint32_t) atIndex:5];
      for (int w = 0; w < 25; ++w) {
        id<MTLBuffer> inBuf = (w % 2 == 0) ? bufX : bufAp;
        id<MTLBuffer> outBuf = (w % 2 == 0) ? bufAp : bufX;
        [enc setBuffer:inBuf offset:0 atIndex:3];
        [enc setBuffer:outBuf offset:0 atIndex:4];
        [enc dispatchThreads:MTLSizeMake(N * 8, 1, 1)
          threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
      }
      [enc endEncoding];
      commitAndWait(cmd);
    }

    const std::chrono::high_resolution_clock::time_point startFull =
      std::chrono::high_resolution_clock::now();
    id<MTLCommandBuffer> cmdFull = [queue commandBuffer];
    id<MTLComputeCommandEncoder> encFull = [cmdFull computeCommandEncoder];
    [encFull setComputePipelineState:pipes.spmvCoop8Stateless];
    [encFull setBuffer:csrFull.rowPtr offset:0 atIndex:0];
    [encFull setBuffer:csrFull.colIdx offset:0 atIndex:1];
    [encFull setBuffer:csrFull.values offset:0 atIndex:2];
    [encFull setBytes:&N length:sizeof(uint32_t) atIndex:5];
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLBuffer> inBuf = (rep % 2 == 0) ? bufX : bufAp;
      id<MTLBuffer> outBuf = (rep % 2 == 0) ? bufAp : bufX;
      [encFull setBuffer:inBuf offset:0 atIndex:3];
      [encFull setBuffer:outBuf offset:0 atIndex:4];
      [encFull dispatchThreads:MTLSizeMake(N * 8, 1, 1)
         threadsPerThreadgroup:MTLSizeMake(tgSize, 1, 1)];
    }
    [encFull endEncoding];
    commitAndWait(cmdFull);
    const std::chrono::high_resolution_clock::time_point endFull =
      std::chrono::high_resolution_clock::now();
    const double gpuStartFull = [cmdFull GPUStartTime];
    const double gpuEndFull = [cmdFull GPUEndTime];
    result.timeFull_ms =
      (gpuEndFull > gpuStartFull)
        ? ((gpuEndFull - gpuStartFull) * 1000.0)
        : std::chrono::duration<double, std::milli>(endFull - startFull)
            .count();

    result.speedup = result.timeFull_ms / result.time3D_ms;
    return result;
  }
}

HybridBenchmarkResult
benchmarkHybridSpMVMetal(const Eigen::SparseMatrix<double>& scalarA,
                         int numRepetitions)
{
  HybridBenchmarkResult res;
  const uint32_t numNodes = static_cast<uint32_t>(scalarA.rows());
  const uint32_t N = numNodes * 3;
  if (numNodes == 0) {
    return res;
  }

  const BenchmarkPipelines& pipes = BenchmarkPipelines::instance();
  RUNTIME_EXP_IFN(pipes.available, "Metal GPU backend is not available");

  @autoreleasepool {
    MetalContext& ctx = MetalContext::instance();
    id<MTLDevice> device = ctx.getDevice();
    id<MTLCommandQueue> queue = ctx.getQueue();

    Eigen::SparseMatrix<double> compressedStorage;
    const Eigen::SparseMatrix<double>* src = &scalarA;
    if (!scalarA.isCompressed()) {
      compressedStorage = scalarA;
      compressedStorage.makeCompressed();
      src = &compressedStorage;
    }

    const CsrBuffers csr = uploadCompressedCsr(device, *src);
    id<MTLBuffer> bufLowRows = makeSharedBuffer(
      device, std::max<size_t>(1, numNodes) * sizeof(uint32_t));
    id<MTLBuffer> bufHighRows = makeSharedBuffer(
      device, std::max<size_t>(1, numNodes) * sizeof(uint32_t));
    uint32_t* const lowMem = static_cast<uint32_t*>([bufLowRows contents]);
    uint32_t* const highMem = static_cast<uint32_t*>([bufHighRows contents]);
    uint32_t lowCount = 0;
    uint32_t highCount = 0;
    const Eigen::SparseMatrix<double>::StorageIndex* const outerPtr =
      src->outerIndexPtr();
    for (uint32_t i = 0; i < numNodes; ++i) {
      const size_t deg = static_cast<size_t>(outerPtr[i + 1] - outerPtr[i]);
      if (deg <= 3) {
        lowMem[lowCount++] = i;
      } else {
        highMem[highCount++] = i;
      }
    }
    res.numLowDegreeRows = lowCount;
    res.numHighDegreeRows = highCount;

    id<MTLBuffer> bufIn4 =
      makeSharedBuffer(device, numNodes * sizeof(simd_float4));
    id<MTLBuffer> bufOut4 =
      makeSharedBuffer(device, numNodes * sizeof(simd_float4));
    uploadVector3D(bufIn4, Eigen::VectorXd::Ones(N));

    for (int rep = 0; rep < 5; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      encodeHybridDispatch(enc,
                           pipes,
                           csr,
                           bufLowRows,
                           lowCount,
                           bufHighRows,
                           highCount,
                           bufIn4,
                           bufOut4);
      [enc endEncoding];
      commitAndWait(cmd);
    }

    const uint32_t tgSize = 256;
    const std::chrono::high_resolution_clock::time_point start2 =
      std::chrono::high_resolution_clock::now();
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:pipes.spmm3rhsCoop2StatelessF4];
      [enc setBuffer:csr.rowPtr offset:0 atIndex:0];
      [enc setBuffer:csr.colIdx offset:0 atIndex:1];
      [enc setBuffer:csr.values offset:0 atIndex:2];
      [enc setBuffer:bufIn4 offset:0 atIndex:3];
      [enc setBuffer:bufOut4 offset:0 atIndex:4];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
      const uint32_t threads = numNodes * 2;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, tgSize), 1, 1)];
      [enc endEncoding];
      commitAndWait(cmd);
    }
    const std::chrono::high_resolution_clock::time_point end2 =
      std::chrono::high_resolution_clock::now();
    res.timeCoop2_ms =
      std::chrono::duration<double, std::milli>(end2 - start2).count() /
      numRepetitions;

    const std::chrono::high_resolution_clock::time_point start8 =
      std::chrono::high_resolution_clock::now();
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      [enc setComputePipelineState:pipes.spmm3rhsCoop8StatelessF4];
      [enc setBuffer:csr.rowPtr offset:0 atIndex:0];
      [enc setBuffer:csr.colIdx offset:0 atIndex:1];
      [enc setBuffer:csr.values offset:0 atIndex:2];
      [enc setBuffer:bufIn4 offset:0 atIndex:3];
      [enc setBuffer:bufOut4 offset:0 atIndex:4];
      [enc setBytes:&numNodes length:sizeof(uint32_t) atIndex:5];
      const uint32_t threads = numNodes * 8;
      [enc dispatchThreads:MTLSizeMake(threads, 1, 1)
        threadsPerThreadgroup:MTLSizeMake(std::min(threads, tgSize), 1, 1)];
      [enc endEncoding];
      commitAndWait(cmd);
    }
    const std::chrono::high_resolution_clock::time_point end8 =
      std::chrono::high_resolution_clock::now();
    res.timeCoop8_ms =
      std::chrono::duration<double, std::milli>(end8 - start8).count() /
      numRepetitions;

    const std::chrono::high_resolution_clock::time_point startH =
      std::chrono::high_resolution_clock::now();
    for (int rep = 0; rep < numRepetitions; ++rep) {
      id<MTLCommandBuffer> cmd = [queue commandBuffer];
      id<MTLComputeCommandEncoder> enc = [cmd computeCommandEncoder];
      encodeHybridDispatch(enc,
                           pipes,
                           csr,
                           bufLowRows,
                           lowCount,
                           bufHighRows,
                           highCount,
                           bufIn4,
                           bufOut4);
      [enc endEncoding];
      commitAndWait(cmd);
    }
    const std::chrono::high_resolution_clock::time_point endH =
      std::chrono::high_resolution_clock::now();
    res.timeHybrid_ms =
      std::chrono::duration<double, std::milli>(endH - startH).count() /
      numRepetitions;

    res.speedupHybridVs8 =
      (res.timeHybrid_ms > 0.0) ? (res.timeCoop8_ms / res.timeHybrid_ms) : 1.0;
    return res;
  }
}

} // namespace pylimer_tools::sim::mehp
